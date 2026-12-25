"""A synthetic workspace for the offline suites: the resources, tables and columns wbres would find, in the shape
`wb resource list --format=JSON` and the BigQuery API return them. Names imitate the real kind; nothing is copied."""

DATE, STR, INT = "DATE", "STRING", "INT64"
SRC = "testproject"
OTHER = "otherproject"             # the off-cycle datasets need not sit in the CDR's own project


def _ds(name, project, dataset):
    return {"id": name, "resourceType": "BQ_DATASET", "stewardshipType": "REFERENCED",
            "attributes": {"projectId": project, "datasetId": dataset}}


VAT = [("vid", STR), ("gene_symbol", STR), ("dbsnp_rsid", STR + "[]"), ("clinvar_classification", STR + "[]"),
       ("aa_change", STR), ("gvs_all_ac", INT), ("gvs_all_sc", INT), ("gvs_afr_sc", INT)]


def workspace(biospecimen="flags", chel="annual", person_variants=True):
    bio = ([("person_id", INT), ("pst_plasma_availability", STR), ("serum_availability", STR),
            ("dna_availability", STR), ("sample_collection_date", DATE)] if biospecimen == "flags" else
           [("person_id", INT), ("sample_id", STR), ("sample_type", STR), ("collection_date", "TIMESTAMP")])
    cdr = {
        "person": (30_000, [("person_id", INT)]),
        "specimen": (9_000, [("specimen_id", INT), ("person_id", INT), ("specimen_concept_id", INT),
                             ("specimen_type_concept_id", INT), ("specimen_date", DATE)]),
        "observation": (1_000_000, [("person_id", INT)]),
        "activity_summary": (500_000, [("person_id", INT), ("date", DATE), ("steps", INT)]),
        "ds_activity_summary": (500_000, [("person_id", INT), ("date", DATE)]),
        "sleep_daily_summary": (400_000, [("person_id", INT), ("sleep_date", DATE)]),
        "flanker": (97_000, [("person_id", INT), ("date", DATE), ("score", INT)]),
        "ds_flanker_outcomes": (82_791, [("person_id", INT), ("score", "FLOAT64"), ("accuracy", "FLOAT64")]),
        "ds_emorecog_outcomes": (108_320, [("person_id", INT), ("score", "FLOAT64")]),
        "ds_gradcpt_outcomes": (88_836, [("person_id", INT), ("score", "FLOAT64")]),
        "ds_delaydiscounting_outcomes": (88_461, [("person_id", INT), ("score", "FLOAT64")]),
        "ds_flanker_metadata": (12, [("name", STR)])}
    if person_variants:
        cdr["cb_variant_to_person"] = (5_000, [("vid", STR), ("person_ids", INT + "[]")])
    env = [("person_id", INT), ("hex3", STR), ("mean_pm25", "FLOAT64"), ("mean_summer_temp", "FLOAT64")]
    env.append(("exposure_date", DATE) if chel == "daily" else ("year", INT))
    return {
        "resources": [
            _ds("test-cdr", SRC, "C2025Q4R6"), _ds("biospecimen_release", OTHER, "offcycle_aou_biospecimen"),
            _ds("healthkit_release", OTHER, "offcycle_healthkit"), _ds("chel_release", OTHER, "offcycle_chel_hex"),
            _ds("nlp_release", OTHER, "offcycle_nlp"), _ds("la_release", OTHER, "aou_local_ancestry"),
            _ds("locked_release", OTHER, "no_access_here"),
            {"id": "variant_annotation_table", "resourceType": "BQ_TABLE", "stewardshipType": "REFERENCED",
             "projectId": OTHER, "datasetId": "genomics_tables", "dataTableId": "annotations"},
            {"id": "genomics-folder", "resourceType": "GCS_OBJECT", "stewardshipType": "REFERENCED",
             "bucketName": "fake-data-bucket", "objectName": "v0/wgs"},
            {"id": "my_runs", "resourceType": "GCS_BUCKET", "stewardshipType": "CONTROLLED", "bucketName": "fake-own"},
            {"id": "new", "resourceType": "GIT_REPO", "gitRepoUrl": "https://example.org/x.git"}],
        "tables": {
            f"{SRC}.C2025Q4R6": cdr,
            f"{OTHER}.offcycle_aou_biospecimen": {"aou_sample_biospecimen": (60_000, bio)},
            f"{OTHER}.offcycle_healthkit": {
                "hk_activity": (90_000, [("person_id", INT), ("start_datetime", "TIMESTAMP"), ("value", "FLOAT64")]),
                "hk_device": (7, [("device_name", STR)])},
            f"{OTHER}.offcycle_chel_hex": {"chel_linkage": (30_000, env)},
            f"{OTHER}.offcycle_nlp": {"note_nlp": (100_000, [("person_id", INT), ("note_nlp_concept_id", INT)])},
            f"{OTHER}.aou_local_ancestry": {"flare_participant_manifest": (18_000, [("person_id", INT)])},
            f"{OTHER}.genomics_tables": {"annotations": (1_000_000, VAT), "unrelated": (5, [("x", STR)])}},
        # A release's own layout: what matters sits four levels down, under wgs/short_read, and a listing that
        # stops at wgs finds only cram files. The ancestry folder below is what topic 36 goes looking for.
        "ls": {
            "gs://fake-data-bucket/v0/wgs": ["gs://fake-data-bucket/v0/wgs/cram/", "gs://fake-data-bucket/v0/wgs/short_read/",
                                             "gs://fake-data-bucket/v0/wgs/README"],
            "gs://fake-data-bucket/v0/wgs/cram": [f"gs://fake-data-bucket/v0/wgs/cram/wgs_{i}.cram"
                                                  for i in range(1234567, 1234600)],
            # short_read holds no files of its own, as in CDR v9: the auxiliary data is two folders further down.
            "gs://fake-data-bucket/v0/wgs/short_read": ["gs://fake-data-bucket/v0/wgs/short_read/snpindel/",
                                                        "gs://fake-data-bucket/v0/wgs/short_read/structural_variants/"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/vcf/"],
            # The folders CDR v9 keeps under aux/: global ancestry and local ancestry are different folders, and
            # a run that finds the first has not found the second.
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/ancestry/",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/mitochondria/",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/pgx/",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/qc/"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/ancestry": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/ancestry/eigenvalues.txt"],
            # The release nests its own version inside the asset folder, so the files are one rung below the name.
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0": [
                f"gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/"
                f"flare_chr{i}.vcf.bgz" for i in range(1, 23)] + [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/global/",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/local/",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/readme.txt"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/global": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/global/"
                "global_ancestry_fractions.tsv"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/local": [
                f"gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/local_ancestry_inference/v0/local/"
                f"flare_chr{i}.vcf.bgz" for i in range(1, 23)],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/mitochondria": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/mitochondria/chrM_haplogroups.tsv"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/pgx": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/pgx/high_concordance/",
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/pgx/low_concordance/"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/pgx/high_concordance": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/pgx/high_concordance/"
                "pgx_star_alleles.tsv"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/pgx/low_concordance": [
                "gs://fake-data-bucket/v0/wgs/short_read/snpindel/aux/pgx/low_concordance/"
                "pgx_star_alleles.tsv"],
            "gs://fake-data-bucket/v0/wgs/short_read/snpindel/vcf": [
                f"gs://fake-data-bucket/v0/wgs/short_read/snpindel/vcf/chr{i}.vcf.gz" for i in range(1, 23)]}}


def answer(label, params, pid, t0, rng):
    """Rows for the queries the discovery-driven cells send. None when the label is not one of them."""
    import numpy as np
    import pandas as pd
    n = len(pid)
    prm = {p.name: p.value for p in params}
    pick = lambda f: rng.random(n) < f  # noqa: E731
    if label in ("biospecimen metadata", "biospecimen availability"):
        s = pick(0.45)
        kinds = (["plasma", "serum", "dna"] if label.endswith("metadata") else
                 ["pst_plasma_availability", "serum_availability", "dna_availability"])
        d = pd.DataFrame({"person_id": pid[s], "sample_type": rng.choice(kinds, s.sum()),
                          "collection_date": t0[s] + pd.to_timedelta(rng.integers(-1800, 200, s.sum()), "D")})
        return d.assign(n_rows=2) if label.endswith("metadata") else d.assign(flag="Yes")
    if label.startswith("days with data"):
        s = pick(0.4)
        m = [pd.DataFrame({"person_id": pid[s], "month": (t0[s] - pd.DateOffset(months=k)).to_period("M").to_timestamp(),
                           "days": rng.integers(5, 28, s.sum())}) for k in range(0, 72, 6)]
        return pd.concat(m, ignore_index=True)
    if label == "variants in TTR, LDLR and APOB":
        r = [("18-1-G-A", "TTR", '["rs76992529"]', '["likely_pathogenic","pathogenic"]', '"p.Val142Ile"', 700, 640),
             ("18-2-G-A", "TTR", "null", '["conflicting_classifications_of_pathogenicity"]', '"p.X"', 900, 10),
             ("2-1-C-T", "APOB", '["rs5742904"]', '["pathogenic"]', '"p.Arg3527Gln"', 300, 4)]
        r += [(f"19-{i}-C-T", "LDLR", "null", '["pathogenic"]', '"p.Y"', int(i % 30) + 1, 0) for i in range(60)]
        return pd.DataFrame(r, columns=["vid", "gene", "rsid", "clinvar", "protein", "carriers", "carriers_afr"])
    if label == "NOTCH3 variants":
        # Positions are taken from reference/NOTCH3_EGFr.tsv itself, so this fixture cannot drift from the file the
        # cell reads: one variant inside the first repeat, one inside a late repeat, one past the last one.
        import os
        dom = pd.read_csv(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                       "reference", "NOTCH3_EGFr.tsv"), sep="\t", comment="#")
        early = int(dom.loc[dom["egfr"].eq(1), "start_aa"].iloc[0]) + 2
        late = int(dom.loc[dom["egfr"].eq(20), "start_aa"].iloc[0]) + 1
        outside = int(dom["end_aa"].max()) + 40
        r = [(f"19-a-C-T", f'"p.Arg{early}Cys"', '["rs1"]', '["pathogenic"]', "null", 400),      # the exposure, 1-6
             (f"19-b-G-A", f'"p.Cys{early + 4}Tyr"', "null", "null", "null", 150),               # the exposure, 1-6
             (f"19-c-G-A", f'"p.Arg{late}Cys"', "null", "null", "null", 900),                   # the exposure, 7-34
             (f"19-d-C-G", f'"p.Arg{outside}Cys"', "null", "null", "null", 300),                # cysteine, outside
             (f"19-e-A-G", f'"p.Arg{early + 8}His"', "null", "null", "null", 2_000),            # missense, no cysteine
             (f"19-f-C-T", f'"p.Arg{early + 12}Ter"', "null", "null", "null", 60),              # truncating
             (f"19-g-CA-C", f'"p.Cys{early + 20}fs"', "null", "null", "null", 25),              # truncating
             (f"19-h-C-T", '"c.1234+5G>A"', "null", "null", "null", 5_000)]                     # not classifiable
        return pd.DataFrame(r, columns=["vid", "protein", "rsid", "clinvar", "consequence", "carriers"])
    if label in ("carriers by person", "NOTCH3 carriers by person"):
        return pd.concat([pd.DataFrame({"vid": v, "person_id": pid[pick(0.03 if v.startswith("18") or
                                                                        v.startswith("19-a") else 0.0005)]})
                          for v in prm["vids"]], ignore_index=True)
    if label.startswith("environment shape"):
        return pd.DataFrame({"n_rows": [n], "persons": [n], "time_points": [2]})
    if label.startswith("people linked"):
        return pd.DataFrame({"person_id": pid[pick(0.8)]})
    if label == "local ancestry participants":
        return pd.DataFrame({"person_id": pid[pick(0.6)]})
    if label == "people with a cognitive assessment" or label.startswith("people in "):
        # Each task is sat by an overlapping subset, so the pooled denominator must be bigger than any one of them.
        s = pick(0.2 if label.endswith("flanker_outcomes") or label.endswith("assessment") else 0.12)
        return pd.DataFrame({"person_id": pid[s], "first_assessment": t0[s] + pd.Timedelta(days=400)})
    return None
