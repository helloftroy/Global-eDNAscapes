#!/usr/bin/env python3
"""Coverage project R138: download sets of unpaired FAIRe amplicon runs for the primer sets that have paired material.

Why: per-genus amplicon bias is set by the primer set, so once a primer set has paired samples (R136: 16S V4-V5
515Y/926R 554 site-days, 18S V9 82), any study using those primers can be placed on the shared states (R137, place()).
This lists every candidate amplicon run (FAIRe strict snapshot; 2016+, surface or depth not given, at sea; R121/R122)
by primer set and writes download sets for the main ones.

Marker / region / primers per run: as build_paired_amplicons.py (FAIRe assay rows, then the ENA experiment title and
library name where they name a marker; ENA metadata cached in data/external/paired_amplicons/ena_amplicon_runs.csv).
Primer-set rules (region from the text, or the primer names):
  amplicon_16s_v4v5  16S or 16S+18S, region V4-V5 or primers 515*/926*   (515Y/926R also amplifies 18S V4-V5)
  amplicon_18s_v9    18S, region V9 or primers 1389F/1510R
  amplicon_16s_v4    16S, region V4 or primers 515*/806*                 (no paired set of its own yet: R136, 19 site-days)
Kept: Illumina, paired layout, fastq links and MD5s in ENA; not already in paired_16s / paired_18s / biogoship_16s.
Outputs: data/external/<set>/{samples.csv, reads/runs.csv} (external layout, full files), copied to external_lists/<set>;
data/external/paired_amplicons/amplicon_primer_sets.csv (all runs by primer set); summary_amplicon_sets.txt.
Usage: ~/miniforge3/bin/python3 scripts/build_amplicon_sets.py
"""

import re

import pandas as pd

import build_paired_amplicons as bp

SETS = {
    "amplicon_16s_v4v5": lambda d: d["marker"].isin(["16S", "16S+18S"])
    & (d["region"].eq("V4-V5") | d["primers"].str.contains(r"515[^/;]*/[^;]*926", na=False)),
    "amplicon_18s_v9": lambda d: d["marker"].eq("18S")
    & (d["region"].eq("V9") | d["primers"].str.contains(r"1389[^/;]*/[^;]*1510", na=False)),
    "amplicon_16s_v4": lambda d: d["marker"].eq("16S")
    & (d["region"].eq("V4") | d["primers"].str.contains(r"515[^/;]*/[^;]*806", na=False)),
}


def main():
    say = bp.say
    runs, meta, A = bp.faire_runs()
    A = bp.ena_resolve(A, bp.OUT / "ena_amplicon_runs.csv")
    A["primers"] = A["primers"].fillna("")
    A["region"] = A["region"].fillna("")
    A["set"] = ""
    for name, rule in SETS.items():
        A.loc[(A["set"] == "") & rule(A), "set"] = name
    have = set()
    for s in ["paired_16s", "paired_18s", "biogoship_16s"]:
        have |= set(pd.read_csv(bp.EXT / s / "reads" / "runs.csv", dtype=str)["run_accession"])
    ok = (A["instrument_model"].str.contains("Illumina|NextSeq|HiSeq|NovaSeq|MiSeq", na=False)
          & A["library_layout"].eq("PAIRED") & A["fastq_ftp"].notna() & A["fastq_md5"].notna()
          & (A["fastq_ftp"].str.count(";") == 1))  # fmt: skip
    A["status"] = "kept"
    A.loc[A["run_accession"].isin(have), "status"] = "in paired / biogoship_16s set"
    A.loc[~ok & (A["status"] == "kept"), "status"] = "not Illumina paired / no links"
    A["bytes_total"] = A["fastq_bytes"].map(lambda v: sum(int(x) for x in str(v).split(";") if x.isdigit()))
    A.to_csv(bp.OUT / "amplicon_primer_sets.csv", index=False,
             columns=["run_accession", "internal_study_id", "samp_name", "lat", "lon", "date", "depth_tier", "marker",
                      "region", "primers", "source", "set", "status", "bytes_total"])  # fmt: skip

    T = A.assign(primer_set=A["marker"] + " " + A["region"]).groupby("primer_set").agg(
        runs=("run_accession", "nunique"), studies=("internal_study_id", "nunique"))
    T = T.sort_values("runs", ascending=False)
    say("All candidate amplicon runs by marker + region (top 15):\n" + T.head(15).to_string())
    S = A[A["set"] != ""].groupby(["set", "status"]).agg(
        runs=("run_accession", "nunique"), studies=("internal_study_id", "nunique"),
        samples=("samp_name", "nunique"), GB=("bytes_total", lambda x: round(x.sum() / 1e9, 1)))
    say("Download sets (kept = to download):\n" + S.to_string())

    cols = ["sample_id", "section", "run_accession", "experiment_accession", "sample_accession", "library_layout",
            "instrument_model", "read_count", "base_count", "n_files", "bytes_total", "fastq_ftp", "fastq_bytes",
            "fastq_md5", "resolved_by", "sample_title"]  # fmt: skip
    for name in SETS:
        D = A[(A["set"] == name) & (A["status"] == "kept")].drop_duplicates("run_accession").copy()
        D["sample_id"] = D["run_accession"]
        D["section"] = "AMP_" + D["internal_study_id"].astype(str)
        D["n_files"] = 2
        D["resolved_by"] = "FAIRe primer set (R138)"
        D["sample_title"] = D["internal_study_id"] + "|" + D["samp_name"]
        D["experiment_accession"] = ""
        d = bp.EXT / name
        (d / "reads").mkdir(parents=True, exist_ok=True)
        D.reindex(columns=cols).to_csv(d / "reads" / "runs.csv", index=False)
        D[["sample_id", "internal_study_id", "samp_name", "lat", "lon", "date", "depth_tier", "marker", "region",
           "primers"]].to_csv(d / "samples.csv", index=False)  # fmt: skip
        lists = bp.CODE / "external_lists" / name
        (lists / "reads").mkdir(parents=True, exist_ok=True)
        for f in ["samples.csv", "reads/runs.csv"]:
            (lists / f).write_bytes((d / f).read_bytes())
        lat = pd.to_numeric(D["lat"], errors="coerce")
        say(f"{name}: {len(D):,} runs, {D['internal_study_id'].nunique()} studies, "
            f"{D['bytes_total'].sum() / 1e9:,.1f} GB, lat {lat.min():.1f} to {lat.max():.1f}, "
            f"years {str(D['date'].astype(str).min())[:4]}-{str(D['date'].astype(str).max())[:4]}")
    (bp.OUT / "summary_amplicon_sets.txt").write_text("\n".join(bp.LOG) + "\n")


if __name__ == "__main__":
    main()
