"""Offline test for topic 19: the star-allele reader, on synthetic files.

No All of Us data, and no network. The fixture is a real directory tree in the shape the v9 release uses -
<root>/wgs/short_read/snpindel/aux/pgx/{high,low}_concordance/<gene>_cohort_results.tsv - with real tab-separated
files in it, because the point is that `pgx19` reads the layout and the columns that were read off the bucket on
2026-12-25, not a mock of them. What the suite checks:

  * the catalogue finds every file, maps each to its gene, and maps CYP2D6's v9 name
    (cyp2d6_cohort_foxtrot_results.tsv) to the same gene as v8's cyp2d6_cohort_results.tsv;
  * each gene is paired with a CPIC drug family that exists in pmcore.RX, so a cell cannot pair a gene with a
    family nobody defined;
  * read_calls returns person_id as a string, keeps CYP2D6's extra columns, and renames an older research_id key;
  * phenotypes classify into actionable / neutral / unrecognised, and a spelling the classifier does not know
    lands in 'unrecognised' rather than being folded into 'neutral';
  * concordance_shape tells the three cases apart - a gene in both folders (the split cuts participants), every
    gene in one folder and called cohort-wide (the split is a verdict on the gene), and a gene called in a small
    subset - which is the question the real file names could not answer;
  * and no function here returns anything that would print a person_id.

Usage: python topics/19-cpic-local-ancestry/code/test_synthetic.py
"""
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, REPO)
import pandas as pd  # noqa: E402
import pgx19 as Q    # noqa: E402
import pmcore as P   # noqa: E402

N = 600
PEOPLE = [str(2_000_000 + i) for i in range(N)]
PHENOS = ["Normal Metabolizer", "Poor Metabolizer", "Intermediate Metabolizer", "Ultrarapid Metabolizer",
          "Indeterminate", "Chartreuse Metabolizer"]
FAILED = []


def check(name, ok, detail=""):
    print(("  ok   " if ok else "  FAIL ") + name + (f"  [{detail}]" if detail and not ok else ""))
    if not ok:
        FAILED.append(name)


def write_tsv(path, gene, people, extra=False, key="person_id"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cols = [key, "gene", "genotype", "phenotype"] + (["activity_score", "copy_number", "cyrius_filter"]
                                                     if extra else [])
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for i, pid in enumerate(people):
            row = [pid, gene, "*1/*2", PHENOS[i % len(PHENOS)]] + (["1.0", "2", "PASS"] if extra else [])
            fh.write("\t".join(row) + "\n")


def build(root, shape):
    """shape: 'per_gene', 'per_participant' (a gene under both folders) or 'subset'."""
    pgx = Q.pgx_root(root)
    hi, lo = f"{pgx}/high_concordance", f"{pgx}/low_concordance"
    write_tsv(f"{hi}/cyp2d6_cohort_foxtrot_results.tsv", "CYP2D6", PEOPLE, extra=True)
    write_tsv(f"{hi}/tpmt_cohort_results.tsv", "TPMT", PEOPLE)
    write_tsv(f"{lo}/dpyd_cohort_results.tsv", "DPYD", PEOPLE)
    write_tsv(f"{lo}/slco1b1_cohort_results.tsv", "SLCO1B1", PEOPLE)
    if shape == "per_participant":
        write_tsv(f"{hi}/cyp2c19_cohort_results.tsv", "CYP2C19", PEOPLE[:400])
        write_tsv(f"{lo}/cyp2c19_cohort_results.tsv", "CYP2C19", PEOPLE[400:])
    elif shape == "subset":
        write_tsv(f"{lo}/cyp2c19_cohort_results.tsv", "CYP2C19", PEOPLE[:50])
    else:
        write_tsv(f"{lo}/cyp2c19_cohort_results.tsv", "CYP2C19", PEOPLE)
    return pgx


def main():
    tmp = tempfile.mkdtemp(prefix="pgx19_")
    try:
        root = os.path.join(tmp, "v9")
        build(root, "per_gene")

        print("\ncatalogue")
        cat = Q.catalogue(root)
        check("every file is listed", len(cat) == 5, f"{len(cat)}")
        check("CYP2D6's v9 foxtrot name maps to CYP2D6", "CYP2D6" in set(cat["gene"]))
        check("folders are kept", set(cat["folder"]) == {"high_concordance", "low_concordance"})
        named = {"CYP2C19", "CYP2D6", "SLCO1B1", "DPYD", "TPMT"}
        check("all five genes topic 19 names are found", named <= set(cat["gene"]),
              str(sorted(named - set(cat["gene"]))))
        fams = [f for f in cat["rx_family"] if f]
        check("every gene maps to a CPIC family that exists in pmcore.RX",
              bool(fams) and all(f in P.RX for f in fams), str([f for f in fams if f not in P.RX]))
        check("v8's plain cyp2d6 name maps to the same gene",
              Q.GENE_OF.get("cyp2d6") == "CYP2D6")

        print("\nread_calls")
        d6 = Q.read_calls(cat.loc[cat["gene"].eq("CYP2D6"), "uri"].iloc[0])
        check("person_id is a string", d6["person_id"].map(type).eq(str).all())
        check("all people are read", d6["person_id"].nunique() == N, f"{d6['person_id'].nunique()}")
        check("CYP2D6 keeps copy_number and cyrius_filter",
              {"copy_number", "cyrius_filter", "activity_score"} <= set(d6.columns))
        alt = os.path.join(tmp, "alt.tsv")
        write_tsv(alt, "TPMT", PEOPLE[:10], key="research_id")
        check("an older research_id key is renamed to person_id",
              "person_id" in Q.read_calls(alt).columns)

        print("\nclassify_phenotype")
        cls = Q.classify_phenotype(d6["phenotype"])
        counts = cls.value_counts().to_dict()
        check("actionable, neutral and unrecognised all occur",
              {"actionable", "neutral", "unrecognised"} <= set(counts), str(counts))
        check("a phenotype the classifier does not know is 'unrecognised', not 'neutral'",
              Q.classify_phenotype(pd.Series(["Chartreuse Metabolizer"])).iloc[0] == "unrecognised")
        check("'Normal Metabolizer' is neutral",
              Q.classify_phenotype(pd.Series(["Normal Metabolizer"])).iloc[0] == "neutral")
        check("'Poor Metabolizer' is actionable",
              Q.classify_phenotype(pd.Series(["Poor Metabolizer"])).iloc[0] == "actionable")
        check("the three classes partition the rows", sum(counts.values()) == len(d6))

        print("\nconcordance_shape")
        for shape, want in (("per_gene", "per gene:"), ("per_participant", "per participant"),
                            ("subset", "per gene, with gaps")):
            r2 = os.path.join(tmp, "s_" + shape)
            build(r2, shape)
            c2, by = Q.catalogue(r2), {}
            for _, r in c2.iterrows():
                by.setdefault(r["folder"], {})[r["gene"]] = set(Q.read_calls(r["uri"])["person_id"])
            got = Q.concordance_shape(by)
            check(f"{shape} is told apart", got["verdict"].startswith(want), got["verdict"])

        print("\ndisclosure")
        check("catalogue carries no person column",
              not any("person" in c for c in cat.columns))
        shp = Q.concordance_shape({"high_concordance": {"TPMT": set(PEOPLE)}})
        check("concordance_shape returns gene names and sizes, never person_ids",
              all(not isinstance(v, (set, list)) or all(x in Q.GENE_OF.values() or x.isupper() for x in v)
                  for v in shp.values()), str(shp))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    print()
    if FAILED:
        print(f"FAILED ({len(FAILED)}): " + "; ".join(FAILED))
        sys.exit(1)
    print("OK - the star-allele reader handles the v9 layout, both file-naming generations, the three concordance "
          "shapes and an unknown phenotype spelling, and nothing it returns carries a person_id.")


if __name__ == "__main__":
    main()
