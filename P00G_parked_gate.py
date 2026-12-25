##### BEGIN P00G: the first cell to run for a parked topic, in the workspace that was meant to have its data #####
# Free. It queries nothing. Set TOPIC to a parked topic (15, 19, 20, 24, 36 or 37) with STAGE = "parked", and this
# cell decides by itself what happens next:
#
#   GO        every asset that topic was waiting for is loaded here -> the runner goes straight on and runs the
#             topic's own cell in the same pass. Nothing to decide and nothing to paste.
#   INDEX     something is missing, but this workspace holds things that could be it under another name -> the
#             tables below ARE the index: every dataset, the near-name matches for each missing asset, and the
#             biggest tables with a person column. A person reads them before anything else happens.
#   DROPPED   none of the assets is here and no name anywhere in this workspace comes close -> the topic is
#             dropped without asking, and the verdict is written into its own VERDICT.md with the evidence.
#
# The drop writes a dated block into topics/<folder>/VERDICT.md in the clone and prints the commit command. It
# deletes nothing: a notebook cell that removes files is how a morning's work disappears, and `git diff` has to be
# able to show what a machine decided.
#
# It never drops on silence. If the resource probe found nothing at all - an unmounted bucket, a workspace whose
# listing failed - the verdict is INCONCLUSIVE, because "I could not see it" and "it is not there" are the same
# sentence to a regular expression and are not the same fact. That confusion is what cost 2026-12-24.
import datetime as _dt
from pathlib import Path

import pandas as pd

import aou_core as C
import genocore as G
import topicmap as T
import wbres as W

TOPIC = str(globals().get("TOPIC", "")).strip()
C.begin("P00G", f"parked topic {TOPIC}: is its data in this workspace?")
OUT = {}

if TOPIC not in T.NEEDS:
    raise SystemExit(f"STOPPED: set TOPIC to one of the parked topics {', '.join(T.PARKED)} "
                     f"(or any topic in topicmap.NEEDS). TOPIC was {TOPIC!r}.")
NEEDS, WHAT = T.NEEDS[TOPIC]


def p_check():
    """What this topic needs, and whether this workspace has it."""
    d = W.load()
    assets = G.find_assets()
    OUT["assets"], OUT["tables"], OUT["folders"] = assets, d["tables"], d["folders"]
    OUT["blind"] = not len(d["tables"]) and not len(d["folders"])
    present = set(assets["asset"]) if len(assets) else set()
    # A BigQuery table and a folder of VCFs are both "present", and only one of them a counting cell can read.
    # Local ancestry ships as per-chromosome files, so this distinction decides whether the cell can run at all.
    as_table = set(assets.loc[assets["kind"].eq("table"), "asset"]) if len(assets) else set()
    rows = [{"asset": a, "present_here": "yes" if a in present else "no",
             "readable_in_bigquery": "yes" if a in as_table else
                                     ("files only, and this topic's cell reads files"
                                      if a in present and a in T.READS_FILES.get(TOPIC, ()) else
                                      "files only" if a in present else ""),
             "where": ", ".join(sorted(set(assets.loc[assets["asset"].eq(a), "where"].astype(str)))[:3])
                      if a in present else ""}
            for a in NEEDS] or [{"asset": "(the CDR's clinical tables only)", "present_here": "yes",
                                 "readable_in_bigquery": "yes", "where": ""}]
    C.show("1", f"What topic {TOPIC} needs, and what is loaded here", pd.DataFrame(rows), counts=[],
           note=f"{WHAT}. Matched on the names of datasets, tables and bucket folders in this workspace's own "
                f"resource list (genocore.ASSETS). " +
                (T.BEYOND_BIGQUERY[TOPIC] + " is needed on top of these, whatever this table says."
                 if TOPIC in T.BEYOND_BIGQUERY else ""))
    OUT["missing"] = [a for a in NEEDS if a not in present]
    # An asset this topic's own cell reads as files is not a blocker for it, however it ships.
    reads_files = T.READS_FILES.get(TOPIC, ())
    OUT["files_only"] = [a for a in NEEDS if a in present and a not in as_table and a not in reads_files]
C.part("1 what it needs", p_check)


def p_index():
    """When something is missing: what this workspace holds instead, so a person can see it under its own name."""
    if OUT.get("blind") or not (OUT.get("missing") or OUT.get("files_only")):
        return
    t, f = OUT["tables"], OUT["folders"]
    if len(t):
        ds = (t.groupby(["resource", "dataset"]).agg(tables=("table", "nunique"), rows=("rows", "sum"))
              .reset_index().sort_values("rows", ascending=False))
        C.show("2", "Every dataset this workspace can see", ds, counts=[], max_rows=60,
               note="The asset may be here under a name nobody guessed. This is the list to read before "
                    "accepting that it is not.")
    hits = []
    for a in OUT["missing"]:
        words = T.KEYWORDS.get(a, ())
        if len(t) and words:
            txt = (t["resource"].astype(str) + "|" + t["dataset"].astype(str) + "|" + t["table"].astype(str)).str.lower()
            for _, r in t.loc[txt.str.contains("|".join(words), regex=True)].iterrows():
                hits.append({"missing_asset": a, "kind": "table", "where": f'{r["dataset"]}.{r["table"]}',
                             "rows": r["rows"]})
        if len(f) and words:
            txf = (f["resource"].astype(str) + "|" + f["folder"].astype(str) + "|" + f["entry"].astype(str)).str.lower()
            for _, r in f.loc[txf.str.contains("|".join(words), regex=True)].iterrows():
                hits.append({"missing_asset": a, "kind": "file", "where": f'{r["folder"]}/{r["entry"]}',
                             "rows": pd.NA})
    h = pd.DataFrame(hits).drop_duplicates() if hits else pd.DataFrame(columns=["missing_asset", "kind", "where"])
    OUT["near"] = h
    C.show("3", "Anything here whose NAME is close to what is missing", h if len(h) else
           pd.DataFrame([{"missing_asset": ", ".join(OUT["missing"]), "kind": "nothing matched", "where": ""}]),
           counts=[], max_rows=40,
           note="A wider search than the asset patterns, on purpose: a hit is a reason to look, not the asset.")
    if len(t):
        person = t.loc[t["rows"].notna()].copy()
        person = person.sort_values("rows", ascending=False).head(25)
        C.show("4", "The biggest tables in this workspace", person[["dataset", "table", "rows", "n_columns"]],
               counts=[], max_rows=25)
C.part("2 index what is here", p_index)


def p_decide():
    """GO, INDEX or DROPPED - and for a drop, write it into the topic's own record."""
    missing, near = OUT.get("missing", []), OUT.get("near", pd.DataFrame())
    if OUT.get("blind"):
        verdict, why = "INCONCLUSIVE", ("the resource probe listed no table and no folder at all, so nothing was "
                                        "checked: mount the bucket and run STAGE \"resources\" again")
    elif not missing and not OUT.get("files_only"):
        verdict, why = "GO", "every asset this topic was waiting for is loaded in this workspace"
    elif not missing:
        # Everything is here, but not in a form this cell can query. Saying GO would run it and print an empty
        # denominator, which reads as "nobody" instead of "not readable from here".
        verdict, why = "INDEX", (f"{', '.join(OUT['files_only'])} is here as FILES, not as a BigQuery table: "
                                 f"loading it, or reading it with Hail, comes before any counting cell")
    elif len(missing) < len(NEEDS):
        # Part of what it needs IS here. A workspace that holds two of a topic's three assets is a workspace
        # someone built for work like this, and the third may be loaded under a name nobody guessed. Never drop
        # on a partial match: print the index and let a person look.
        verdict, why = "INDEX", (f"{len(NEEDS) - len(missing)} of {len(NEEDS)} assets are here; "
                                 f"{', '.join(missing)} is not, under the names this repo knows")
    elif len(near):
        verdict, why = "INDEX", (f"{', '.join(missing)} not found under the names this repo knows, but "
                                 f"{len(near)} loaded name(s) are close enough to read table 3 first")
    else:
        verdict, why = "DROPPED", (f"nothing this topic needs is loaded here ({', '.join(missing)}) and no "
                                   f"dataset, table or folder name in this workspace comes close")
    C.show("5", f"Decision for topic {TOPIC}", pd.DataFrame([{"topic": TOPIC, "verdict": verdict, "because": why}]),
           counts=[], note="GO runs the topic's own cell next, in this same run. INDEX stops and leaves the tables "
                           "above for a person. DROPPED is written into the topic's VERDICT.md; nothing is deleted.")
    print(f"P00G: topic {TOPIC}: {verdict} - {why}")

    if verdict == "GO":
        cell = T.TOPIC_CELLS.get(TOPIC)
        if cell:
            C.STATE["run_next"] = cell        # the runner picks this up and runs it in the same pass
            print(f"P00G: running {cell} next.")
        else:
            print(f"P00G: topic {TOPIC} has no cell written yet. Its VERDICT.md says what to build; the data is "
                  f"here, so build it.")
    if verdict == "DROPPED":
        # The clone this code was loaded from, which is where the topic folders are. A test points this
        # somewhere else so that running the suite never writes a verdict into the real repo.
        repo = Path(C.CFG.get("record_root") or Path(C.__file__).resolve().parent)
        rec = repo / "topics" / T.FOLDERS.get(TOPIC, TOPIC) / "VERDICT.md"
        stamp = _dt.date.today().isoformat()
        block = (f"\n## DROPPED automatically, {stamp}, by P00G in this workspace\n\n"
                 f"`P00G_parked_gate.py` ran here and found **none** of what this topic needs: "
                 f"**{', '.join(missing)}** - not one of them, not partially. "
                 f"No dataset, table or bucket folder in this workspace has a name close to any of them, and the "
                 f"probe did list the workspace's contents, so this is an absence that was looked for and not a "
                 f"listing that failed.\n\n"
                 f"The question is not wrong - it is unanswerable with what this workspace holds. If the data is "
                 f"loaded later, run `STAGE = \"parked\"` with `TOPIC = \"{TOPIC}\"` again and this block is the "
                 f"only thing standing in the way.\n")
        try:
            with rec.open("a") as fh:
                fh.write(block)
            print(f"P00G: wrote the drop into {rec}")
            print(f"P00G: commit it with:  cd {repo} && git add {rec.relative_to(repo)} && "
                  f"git commit -m 'Topic {TOPIC}: dropped automatically, its data is not in this workspace'")
        except OSError as exc:
            print(f"P00G: could not write {rec} ({type(exc).__name__}). The decision above still stands; record it "
                  f"by hand.")
C.part("3 decide", p_decide)
C.end()
##### END P00G #####
