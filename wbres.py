"""wbres.py - what is actually loaded in this workspace, and how to reach it.

Why this exists. P00 listed the tables of one dataset, the CDR, and four topics were written off or parked because the
data they needed "was not there". It was: the biospecimen table, the variant annotation table, the CHEL environmental
linkage and the HealthKit release are separate resources of the same workspace. So discovery starts from the
workspace's own resource list, and every topic cell asks this module instead of guessing.

Everything here is a metadata call and scans no data: `wb resource list`, the BigQuery API's list_tables and get_table
(not INFORMATION_SCHEMA, which bills a minimum per query and silently looks in the wrong region), and one shallow
`gcloud storage ls` per bucket. Buckets are never walked: `~/workspace` mounts hold millions of files.

No project ID, bucket or table name is written here or in the topic cells. Names are matched by pattern at run time.
"""
import json
import os
import re
import subprocess

import pandas as pd

import aou_core as C

RES_COLS = ["resource", "kind", "project", "dataset", "table", "uri", "status"]
TAB_COLS = ["resource", "project", "dataset", "table", "rows", "n_columns", "status"]
COL_COLS = ["resource", "project", "dataset", "table", "column", "type"]
LS_COLS = ["resource", "folder", "entry", "entries"]
LS_CAP = 3000                 # stop reading a listing here: a folder of per-person files has hundreds of thousands
# A genomics release keeps nothing at the top. In CDR v9 the auxiliary files - the ancestry calls, the QC flags,
# the manifests - sit six levels down: <bucket>/v9/wgs/short_read/snpindel/aux/ancestry/. Topic 36 read INDEX twice
# in its own workspace, on 2026-12-24, on listings that stopped at /wgs and then at /wgs/short_read, whose only
# entries are two folders. These are the folder names worth following, and only these: the release's own
# scaffolding, each holding a handful of subfolders, never the per-participant files.
DEEPER_RX = r"^(v[0-9][a-z0-9_]*|pooled|wgs|srwgs|short_?reads?|long_?reads?|snp_?indels?|"
DEEPER_RX += r"structural_?variants?|microarrays?|multiomics|aux|auxiliary|qc|ancestry|ancestries"
# What CDR v9 keeps under snpindel/aux/, read off that bucket on 2026-12-24. Each holds a handful of files, and
# three of them are what parked topics were waiting for: local_ancestry_inference (36), pgx (19), mitochondria (20).
DEEPER_RX += r"|admixture_?estimates|clinvar|cmrg|hla_?variants|local_?ancestry_?inference|"
DEEPER_RX += r"mitochondria|pca|pgx|phasing|relatedness|vat"
# One rung further again, read off topic 19's workspace on 2026-12-25. The star-allele calls are not files in
# pgx/: that folder holds high_concordance/ and low_concordance/, and the calls are inside those. Local ancestry
# splits the same way, into global/ and local/ under local_ancestry_inference/v9/. Both listings stopped on the
# folder and showed no file, which is the fifth time a walk has halted one rung above the answer, so these four
# names join the list. DEEP_DEPTH already covered the levels; only the names were missing.
DEEPER_RX += r"|high_?concordance|low_?concordance|global|local)$"
# The bulk callsets - vds, acaf_threshold, exome, vcf, plink, hail.mt, cram, idat - are NOT followed. Their names in
# a listing already say the callset is there, and opening one costs thousands of entries for nothing.
#
# Not following them is not the same as not being able to read them, and three verdict files confused the two:
# "the variant data needs Hail on Dataproc" is true of the VDS and false of one locus. A variant common enough to
# sit in acaf_threshold can be read from that callset's per-chromosome VCF through its tabix index
# (bcftools view -r <chrom>:<pos>-<pos>), or from the PLINK triplets with --from-bp/--to-bp, and that returns the
# GENOTYPE - which separates heterozygotes from homozygotes, where cb_variant_to_person gives only carrier status.
# On an ordinary app, no cluster. Pass --billing-project: these buckets are requester-pays (commit c99b701).
# Whoever does it checks REF and ALT against the data and the allele frequency against the expected one: a gene on
# the minus strand reports its transcript change flipped, and nothing downstream would show it. Unverified in a
# workspace - it is one listing and one command away.
#
# Nine levels, because a release nests its own version inside the asset folder, and the deepest path this bucket
# is known to use counts every rung of it:
#   /  v9  wgs  short_read  snpindel  aux  local_ancestry_inference  v9  <the files>
# Each of the three runs that read INDEX for topic 36 stopped one rung above the answer, so the depth is set from
# the longest real path, not from the next guess. The descent is gated on the names above, never on depth alone.
DEEP_DEPTH = 9
PERSON_RX = r"^(participant_id|.*_person_id)$"


# ------------------------------------------------------------------------------- the workspace's own list
def _run(cmd, timeout=180):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd[:3])} failed: {(r.stderr or r.stdout).strip()[:300]}")
    return r.stdout


def _flat(x, out=None):
    """Every scalar in a nested JSON object, by lower-case key, first one wins. The CLI's JSON field names are not in
    the documentation that could be read, so nothing depends on where in the object a name sits."""
    out = {} if out is None else out
    if isinstance(x, dict):
        for k, v in x.items():
            if isinstance(v, (dict, list)):
                _flat(v, out)
            elif v is not None:
                out.setdefault(str(k).lower().replace("_", ""), str(v))
    elif isinstance(x, list):
        for v in x:
            _flat(v, out)
    return out


def parse_location(text):
    """(project, dataset, table, uri) from what `wb resource resolve` prints: project.dataset, project.dataset.table
    or gs://bucket/path."""
    t = str(text or "").strip().strip('"').replace("`", "")
    if t.startswith("gs://"):
        return "", "", "", t
    p = t.replace(":", ".").split(".")
    if len(p) in (2, 3) and all(re.fullmatch(r"[A-Za-z0-9_\-]+", x) for x in p):
        return p[0], p[1], (p[2] if len(p) == 3 else ""), ""
    return "", "", "", ""


def _raw_list():
    fake = C.CFG.get("wb_override")
    if fake:
        return fake["resources"]
    try:
        d = json.loads(_run(["wb", "resource", "list", "--format=JSON"]))
        if isinstance(d, dict):
            d = next((v for v in d.values() if isinstance(v, list)), [d])
        return d
    except Exception as exc:
        print(f"NOTE: the JSON resource list was not usable ({type(exc).__name__}: {str(exc)[:160]}); reading the "
              "text listing instead.")
    rows = []
    for line in _run(["wb", "resource", "list"]).splitlines():
        w = line.split()
        if len(w) >= 2 and re.fullmatch(r"[A-Z][A-Z_]+", w[1]) and w[0].upper() not in ("ID", "NAME"):
            rows.append({"id": w[0], "resourceType": w[1]})
    return rows


def list_resources():
    """One row per workspace resource, with where it lives. A resource that cannot be resolved stays in the table
    with a status, because a silent gap here is the mistake this module exists to prevent."""
    rows = []
    for item in _raw_list():
        f = _flat(item)
        rid = f.get("id") or f.get("name") or f.get("resourceid") or "(unnamed)"
        if re.fullmatch(r"[0-9a-f]{8}-[0-9a-f-]{27}", rid) and f.get("name"):
            rid = f["name"]                         # a UUID in "id": the name is what the CLI and the user know
        kind = (f.get("resourcetype") or f.get("type") or "").upper()
        proj, ds, tb = f.get("projectid", ""), f.get("datasetid", ""), f.get("datatableid", "") or f.get("tableid", "")
        uri = f"gs://{f['bucketname']}/{f.get('objectname', '')}" if f.get("bucketname") else ""
        status = "ok"
        if "GIT" in kind or "NOTEBOOK" in kind or "INSTANCE" in kind:
            status = "not data"
        elif f.get("stewardshiptype", "").upper().startswith("CONTROLLED") or rid == str(C.CFG.get("own_bucket")):
            status = "made in this workspace, not listed"
        elif not ((proj and ds) or uri):
            proj, ds, tb, uri = parse_location(None if C.CFG.get("wb_override") else C.resolve_resource(rid))
            status = "ok" if (ds or uri) else "NOT RESOLVED: open it in the workspace's Resources tab"
        rows.append(dict(zip(RES_COLS, (rid, kind, proj, ds, tb, uri, status))))
    d = pd.DataFrame(rows, columns=RES_COLS)
    cdr = (C.CFG.get("cdr") or "").split(".")
    if len(cdr) == 2 and not ((d["project"] == cdr[0]) & (d["dataset"] == cdr[1])).any():
        d.loc[len(d)] = ["(the CDR set in the runner)", "BQ_DATASET", cdr[0], cdr[1], "", "", "ok"]
    return d


# ------------------------------------------------------------------------------- tables, columns, folders
def _fields(schema, prefix=""):
    out = []
    for f in schema or []:
        name = prefix + f.name
        out.append((name, f.field_type + ("[]" if f.mode == "REPEATED" else "")))
        if f.field_type in ("RECORD", "STRUCT"):
            out += _fields(f.fields, name + ".")
    return out


def _tables(project, dataset, only=""):
    """[(table, rows, [(column, type)], status)]. The API calls are free."""
    fake = C.CFG.get("wb_override")
    if fake:
        t = fake["tables"].get(f"{project}.{dataset}")
        if t is None:
            raise RuntimeError("404 not found")
        return [(k, v[0], v[1], "ok") for k, v in t.items() if not only or k == only]
    cl = C._client()
    names = [only] if only else [t.table_id for t in cl.list_tables(f"{project}.{dataset}")]
    out = []
    for n in names:
        try:
            t = cl.get_table(f"{project}.{dataset}.{n}")
            out.append((n, t.num_rows, _fields(t.schema), "ok" if t.table_type == "TABLE" else t.table_type))
        except Exception as exc:
            out.append((n, None, [], f"no access: {type(exc).__name__}"))
    return out


def other_datasets(projects, known):
    """Datasets visible in the same projects that are not workspace resources. Being refused is a normal answer."""
    if C.CFG.get("wb_override"):
        return [], []
    found, notes = [], []
    for p in projects:
        try:
            found += [(p, d.dataset_id) for d in C._client().list_datasets(p) if (p, d.dataset_id) not in known]
        except Exception as exc:
            notes.append(f"{type(exc).__name__}")
    return found, notes


def safe_name(name):
    """A file name with every long number replaced. Genomic folders hold one file per participant with the research ID
    in its name, so a raw listing would print identifiers."""
    return re.sub(r"[0-9]{5,}", "#", str(name))


def ls(uri):
    """Entries directly under one gs:// path, at most LS_CAP of them."""
    fake = C.CFG.get("wb_override")
    if fake:
        return list(fake.get("ls", {}).get(uri.rstrip("/"), []))
    proj = os.environ.get("GOOGLE_CLOUD_PROJECT") or os.environ.get("GOOGLE_PROJECT")
    cmd = ["gcloud", "storage", "ls", uri.rstrip("/") + "/"] + ([f"--billing-project={proj}"] if proj else [])
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out = []
    try:
        for line in p.stdout:
            if line.strip():
                out.append(line.strip())
            if len(out) >= LS_CAP:
                return out
        if p.wait(timeout=60) != 0 and not out:
            raise RuntimeError(p.stderr.read().strip()[:200])
        return out
    finally:
        if p.poll() is None:
            p.kill()


def list_folder(resource, uri, depth=2, deep_depth=DEEP_DEPTH, max_folders=40):
    """The first `depth` levels under a bucket path, and below those only the folders DEEPER_RX names, to
    `deep_depth`. Names are made safe and repeated patterns counted once."""
    rows, todo = [], [(uri.rstrip("/"), 1)]
    base = uri.rstrip("/")
    while todo:
        path, level = todo.pop(0)
        try:
            found = ls(path)
        except Exception as exc:
            if level == 1:
                raise
            # One subfolder that cannot be read must not hide the ones that can.
            rows.append(dict(zip(LS_COLS, (resource, safe_name(path[len(base):]),
                                           f"(not readable: {safe_name(str(exc)[:80])})", 0))))
            continue
        # `gcloud storage ls` prints the folder it is listing as a header line ending in ":", which is not an entry.
        names = pd.Series([e.rstrip("/").split("/")[-1] + ("/" if e.endswith("/") else "")
                           for e in found if e.rstrip("/") != path and e.rstrip("/") != path + ":"
                           and not e.endswith(":")], dtype=object)
        for entry, n in names.map(safe_name).value_counts(sort=False).items():
            rows.append(dict(zip(LS_COLS, (resource, safe_name(path[len(base):]) or "/", entry, int(n)))))
        if level < depth:
            todo += [(f"{path}/{n.rstrip('/')}", level + 1) for n in names if n.endswith("/")][:max_folders]
        elif level < deep_depth:
            # Past the shallow levels, follow only the release's own scaffolding: what is inside wgs/short_read is
            # the point of looking at all, and what is inside a per-participant folder is never worth a listing.
            todo += [(f"{path}/{n.rstrip('/')}", level + 1) for n in names
                     if n.endswith("/") and re.match(DEEPER_RX, n.rstrip("/"), re.I)][:max_folders]
    return rows


# ------------------------------------------------------------------------------- the probe, and its saved result
def probe(verbose=True):
    """List every resource, its tables, columns and folders, save it (no participant data) and return it."""
    res = list_resources()
    data = ~res["status"].isin(["not data", "made in this workspace, not listed"])
    tabs, cols, files = [], [], []
    done = set()
    for i, r in res.loc[data].iterrows():
        if r["dataset"]:
            key = (r["project"], r["dataset"], r["table"])
            if key in done:
                continue
            done.add(key)
            try:
                got = _tables(*key)
            except Exception as exc:
                res.loc[i, "status"] = f"NOT READABLE: {type(exc).__name__}: {str(exc)[:120]}"
                continue
            for n, rows, fields, status in got:
                tabs.append((r["resource"], key[0], key[1], n, rows, len(fields), status))
                cols += [(r["resource"], key[0], key[1], n, c, t) for c, t in fields]
        elif r["uri"]:
            try:
                files += list_folder(r["resource"], r["uri"])
            except Exception as exc:
                # The gcloud error names this workspace's service account and other projects' bucket names. Jonathan
                # sends these tables out of the Workbench, so only the kind of failure is kept.
                why = str(exc).lower()
                res.loc[i, "status"] = "NOT LISTED: " + (
                    "no permission for this bucket from this workspace" if "permission" in why or "403" in why else
                    "the bucket or path does not exist" if "not found" in why or "404" in why else
                    "could not be listed")
    out = {"resources": res, "tables": pd.DataFrame(tabs, columns=TAB_COLS),
           "columns": pd.DataFrame(cols, columns=COL_COLS), "folders": pd.DataFrame(files, columns=LS_COLS)}
    out["tables"]["rows"] = pd.to_numeric(out["tables"]["rows"], errors="coerce").astype(float)
    for k, d in out.items():
        C.save_state(d, f"wb_{k}", internal=False)
    if verbose:
        print(f"{len(res)} workspace resources, {len(tabs)} tables, {len(files)} folder entries.")
    return out


def load(refresh=False):
    """The saved probe, or a new one when this workspace has none yet."""
    names = ("resources", "tables", "columns", "folders")
    if not refresh:
        got = {k: C.load_state(f"wb_{k}", internal=False, required=False) for k in names}
        if all(v is not None for v in got.values()):
            return got
    return probe()


# ------------------------------------------------------------------------------- what the topic cells ask
class Table(dict):
    """One table: resource, project, dataset, table, rows, columns {name: type}."""
    @property
    def fq(self):
        return f"`{self['project']}.{self['dataset']}.{self['table']}`"

    @property
    def label(self):
        return f"{self['dataset']}.{self['table']}"

    def col(self, *patterns, types=None):
        """The first column matching the patterns, tried in order."""
        for rx in patterns:
            for c, t in self["columns"].items():
                if re.search(rx, c, re.I) and "." not in c and (types is None or t.upper() in types):
                    return c
        return None

    @property
    def person(self):
        c = self.col(r"^person_id$", r"^research_id$", PERSON_RX)
        return None if c is None or self["columns"][c].endswith("[]") else c

    def day(self, col):
        """SQL for a calendar day from a column that may be a DATE, a TIMESTAMP or text."""
        return f"SAFE_CAST(SUBSTR(CAST({col} AS STRING), 1, 10) AS DATE)"


def find(rx, exclude=None, refresh=False):
    """Tables whose resource, dataset or table name matches the pattern, outside the CDR first, biggest first."""
    d = load(refresh)
    t = d["tables"]
    if not len(t):
        return []
    text = t["resource"].astype(str) + "|" + t["dataset"].astype(str) + "|" + t["table"].astype(str)
    hit = text.str.contains(rx, case=False, regex=True)
    if exclude:
        hit &= ~t["table"].astype(str).str.contains(exclude, case=False, regex=True)
    cdr = (C.CFG.get("cdr") or "").split(".")[-1]
    t = t.loc[hit].assign(_in=t["dataset"].eq(cdr)).sort_values(["_in", "rows"], ascending=[True, False])
    c = d["columns"]
    out = []
    for _, r in t.iterrows():
        g = c.loc[c["project"].eq(r["project"]) & c["dataset"].eq(r["dataset"]) & c["table"].eq(r["table"])]
        out.append(Table(resource=r["resource"], project=r["project"], dataset=r["dataset"], table=r["table"],
                         rows=r["rows"], columns=dict(zip(g["column"], g["type"]))))
    return out


def show_tables(tid, title, tables, note=None):
    """The tables a cell found, printed the same way everywhere."""
    C.show(tid, title, pd.DataFrame([{"dataset": t["dataset"], "table": t["table"], "rows": t["rows"],
                                      "person_column": t.person or "", "columns": len(t["columns"])}
                                     for t in tables] or [{"status": "nothing loaded matches"}]),
           counts=["rows"], note=note)


def show_columns(tid, t):
    C.show(tid, f"Columns of {t.label}", pd.DataFrame(
        [{"column": c, "type": ty} for c, ty in t["columns"].items()]), counts=[], max_rows=200)
