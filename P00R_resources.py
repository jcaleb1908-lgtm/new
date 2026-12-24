##### BEGIN P00R workspace resources #####
# What this workspace holds, all of it, not only the CDR. Run it alone with STAGE = "resources": it scans no data and
# takes a minute or two. P00 ends with the same cell, so a full probe can no longer miss a separately loaded dataset.
import pandas as pd

import aou_core as C
import genocore as G
import wbres as W

C.begin("P00R", "workspace resources", create=RUN_CONTROL.get("new_run", False))
OUT = {}


def p_resources():
    """Every resource, every table with its row count, and the top of every data folder."""
    OUT.update(W.probe())
    res, tabs = OUT["resources"], OUT["tables"]
    cdr = (C.CFG.get("cdr") or ".").split(".")
    t = res.assign(location=res["dataset"].where(res["dataset"].ne(""), res["uri"].map(
        lambda u: "a bucket" if u else "")), same_project_as_the_cdr=res["project"].eq(cdr[0]).map(
            {True: "yes", False: "no"}).where(res["project"].ne(""), ""))
    n = tabs.groupby("resource").size()
    t["tables"] = t["resource"].map(n).fillna(0).astype(int)
    C.show("1", "Everything loaded in this workspace",
           t[["resource", "kind", "location", "tables", "same_project_as_the_cdr", "status"]], counts=[], max_rows=200,
           note="From `wb resource list`. A status other than ok is a gap in this list, not an absent dataset.")
    known = set(zip(res["project"], res["dataset"]))
    more, notes = W.other_datasets(sorted({p for p in res["project"] if p}), known)
    if more:
        C.show("2", "Datasets visible in the same projects but not added to this workspace",
               pd.DataFrame({"dataset": sorted({d for _, d in more})}), counts=[], max_rows=300,
               note="Add one from the workspace's data collections before relying on it.")
    elif notes:
        print(f"Datasets outside the resource list could not be listed ({', '.join(sorted(set(notes)))}). That is "
              "expected: this account may read the loaded datasets without being allowed to list their project.")
C.part("1 resources", p_resources)


def p_tables():
    """The tables of each dataset. The CDR's columns are saved but not printed; the others are printed in full."""
    tabs, cols, files = OUT["tables"], OUT["columns"], OUT["folders"]
    C.show("3", "Tables in every loaded dataset", 
           tabs[["dataset", "table", "rows", "n_columns", "status"]].rename(columns={"n_columns": "columns"}),
           counts=["rows"], max_rows=400)
    cdr = (C.CFG.get("cdr") or "").split(".")[-1]
    new = cols.loc[cols["dataset"].ne(cdr)]
    if len(new):
        C.show("4", "Columns of every table outside the CDR", new[["dataset", "table", "column", "type"]], counts=[],
               max_rows=600)
    odd = cols.loc[cols["dataset"].eq(cdr) & cols["table"].str.contains(r"variant|flanker|activity_summary|sleep_daily|"
                                                                       r"note_nlp|^specimen", case=False, regex=True)]
    if len(odd):
        C.show("5", "Columns of the CDR tables the topic cells lean on", odd[["table", "column", "type"]], counts=[],
               max_rows=300)
    if len(files):
        C.show("6", "Each data folder: two levels, and the release layout deeper", files, counts=["entries"], max_rows=400,
               note=f"Long numbers in a name are shown as #, because a per-participant file carries the research ID. "
                    f"At most {W.LS_CAP:,} entries are read per folder.")
C.part("2 tables and folders", p_tables)


def p_match():
    """Which of the assets the topics need are here, and where."""
    t = G.find_assets()
    C.show("7", "What the topics need, and where it was found", t, counts=[], max_rows=200,
           note="Matched on resource, dataset, table and folder names. A match has to be opened before it is trusted, "
                "and an asset with no row may still be here under a name the pattern does not know: read tables 1, 3 "
                "and 6 before calling anything absent.")
C.part("3 assets", p_match)
C.end()
##### END P00R #####
