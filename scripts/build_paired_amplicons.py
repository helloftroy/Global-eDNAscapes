#!/usr/bin/env python3
"""Coverage project R136: FAIRe amplicon runs (16S / 18S) that have a metagenome from the same water, by primer set.

Why: per-genus amplicon bias is set mostly by the protocol (marker, region, primers), so a correction learned from
paired samples of one primer set carries to any study using it (user, 2026-12-17). This lists, per primer set, the
paired material we can download.

Inputs (FAIRe strict snapshot 2026-12-04 and the R121/R122 candidate tables):
  data/external/faire_candidates/samples.csv   candidate samples (2016+, surface or depth not given, at sea)
  data/external/faire_candidates/ena_runs.csv  ENA metadata of their runs (strategy, source, fastq links)
  <snapshot>/experimentRunMetadata.csv         run -> sample, assay_name
  <snapshot>/projectMetadata.csv               assay rows: target_gene, target_subfragment, primer names
Run classes:
  metagenome  ENA library_strategy WGS / WGA / OTHER, source METAGENOMIC, Illumina, paired, >= 1 M read pairs
              (build_faire_metagenome_set.py rules)
  amplicon    ENA library_strategy AMPLICON; marker from the run's assay_name, else from its study's assay rows when
              the study has one marker only (faire_marker_classes.R16 / R18); a run of a 16S+18S study whose assay name
              names neither is "unresolved"
Primer set: marker + region (V4, V4-V5, V3-V4, V9, ...) from target_subfragment, assay name and primer names of the
study's matching assay rows; primer names kept alongside.
Marker, region and primers are read first from the ENA experiment title and library name of each amplicon run
(ENA portal API, cached in OUT/ena_amplicon_runs.csv; e.g. "16SV4V5 amplification ... (515F-Y/926R primers)"), and only
where ENA names no marker from FAIRe. A run whose ENA text names both 16S and 18S (one-step primers such as 515Y/926R
amplify both) is marker "16S+18S".
Our own metagenome sets add pairs from ENA directly: Tara Pacific (amplicon runs of the same ENA sample as the
metagenome) and EMO BON (amplicon runs whose sample title equals the metagenome's, "_metag" swapped for the marker; blanks dropped; EMO BON
metagenomes not in our set are added to paired_metagenomes).
Pairing: a site-day (lat, lon rounded to 0.01 deg, about 1 km, and the sampling date) with at least one metagenome run
and one amplicon run; "same sample" when both runs belong to one FAIRe sample.
Outputs (data/external/paired_amplicons/): pairs.csv (one row per site-day x amplicon run), primer_sets.csv,
summary.txt; download sets in the external layout for cluster/download_reads.sbatch: data/external/paired_16s,
paired_18s (amplicon runs, full files) and paired_metagenomes, each also copied to this repo's external_lists/
(versioned; cluster/env.sh puts them in place on the cluster) (metagenome runs of the pairs not already in
biogoship_public / tara_pacific / emo_bon / jgi_flinkstrom / faire_metagenomes); Bio-GO-SHIP's own 16S runs
(biogoship_16s, R122) are left out of paired_16s.
Usage: ~/miniforge3/bin/python3 scripts/build_paired_amplicons.py
"""

import os
import re
import sys
from pathlib import Path

import io
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

CODE = Path(__file__).resolve().parents[1]  # this repo (Global-eDNAscapes): code and docs
# Data and the shared model code stay in the Bio-GO-SHIP working tree next to this repo (BGS_REPO to override)
REPO = Path(os.environ.get("BGS_REPO", CODE.parent / "biogoship_granite_kegg")).resolve()
sys.path[:0] = [str(CODE / "scripts"), str(CODE / "figures")]
import _code_first  # noqa: E402,F401  (this repo's modules before old copies)
from faire_marker_classes import MISSING, OTHER, R16, R18, SNAP  # noqa: E402

EXT = REPO / "data" / "external"
CAND = EXT / "faire_candidates"
OUT = EXT / "paired_amplicons"
USED = ["biogoship_public", "tara_pacific", "emo_bon", "jgi_flinkstrom", "faire_metagenomes"]
REGION = re.compile(r"V\d(?:\s*-?\s*V\d|\s*-\s*\d)?", re.I)
ENA = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = ("run_accession,sample_accession,study_accession,sample_title,library_strategy,library_source,library_name,"
          "experiment_title,library_layout,instrument_model,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5,"
          "collection_date,lat,lon")
# Studies whose ENA / FAIRe text names no region or primers, filled from what we know (source in the comment)
KNOWN = {"PRJNA656268": ("V4-V5", "515Y/926R")}  # Bio-GO-SHIP 16S: R122 / amplicon_16s.py primer table
SUFFIX = re.compile(r"_(16S|18S|COI|ITS\d?|12S|nifH|rbcL|23S)$", re.I)
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def marker_of(text):
    t = str(text)
    a, b = bool(R16.search(t)), bool(R18.search(t))
    return "16S" if a and not b else "18S" if b and not a else "16S+18S" if a and b else ""


def norm_region(m):
    d = re.findall(r"\d", m)
    return f"V{d[0]}" if len(d) == 1 else f"V{d[0]}-V{d[1]}"


def region_of(texts):
    """Most common hypervariable-region label in the assay texts (V4-V5, V4, V9, ...); '' if none."""
    found = [norm_region(m) for t in texts for m in REGION.findall(str(t))]
    return pd.Series(found).value_counts().index[0] if found else ""


def ena(data):
    """POST to the ENA portal search; returns a DataFrame (retries on network errors)."""
    body = urllib.parse.urlencode({**data, "fields": FIELDS, "format": "tsv", "limit": 0}).encode()
    for k in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(ENA, data=body), timeout=300) as r:
                t = r.read().decode()
            return pd.read_csv(io.StringIO(t), sep="\t", dtype=str) if t.strip() else pd.DataFrame()
        except Exception as e:  # noqa: BLE001
            print(f"  ENA retry {k + 1}: {e}", flush=True)
            time.sleep(10 * (k + 1))
    raise RuntimeError("ENA query failed")


def ena_runs(accs, kind="run"):
    out = []
    accs = sorted(set(accs))
    for i in range(0, len(accs), 300):
        d = {"result": "read_run", "includeAccessions": ",".join(accs[i:i + 300])}
        if kind == "sample":
            d["includeAccessionType"] = "sample"
        out.append(ena(d))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def ena_text_marker(df):
    """marker, region, primers from ENA experiment title + library name."""
    t = (df["experiment_title"].fillna("") + " | " + df["library_name"].fillna("")).str.replace("16SV", "16S V")
    mk = t.map(marker_of)
    # a marker suffix on the library name or sample title (Bio-GO-SHIP "_16S" / "_nifH", EMO BON "_18S" / "_COI")
    # decides; other genes -> "other"
    suf = df["library_name"].fillna("").str.extract(SUFFIX)[0].fillna(
        df["sample_title"].fillna("").str.extract(SUFFIX)[0]).fillna("").str.upper()
    mk = pd.Series(np.where(suf.isin(["16S", "18S"]), suf, np.where(suf != "", "other", mk)), index=mk.index)
    mk = mk.where((mk != "") | ~t.str.contains(OTHER), "other")
    region = t.map(lambda x: norm_region(REGION.findall(x)[0]) if REGION.findall(x) else "")
    primers = t.str.extract(r"\(([^)]*primers?[^)]*)\)", flags=re.I)[0].fillna("").str.replace(r"\s*primers?", "", regex=True)
    return mk, region, primers


def own_set_pairs():
    """Amplicon runs paired with our Tara Pacific and EMO BON metagenomes, from ENA."""
    rows = []
    tp = pd.read_csv(EXT / "tara_pacific" / "reads" / "runs.csv", dtype=str)
    t = ena_runs(tp["sample_accession"], "sample")
    t = t[t["library_strategy"] == "AMPLICON"].merge(
        tp[["sample_accession", "run_accession"]].rename(columns={"run_accession": "meta_runs"}), on="sample_accession")
    t["set"], t["same_sample"] = "tara_pacific", True
    rows.append(t)
    em = ena({"result": "read_run", "query": 'sample_title="EMOBON*"'})
    em = em[~em["sample_title"].str.contains("BLANK", case=False, na=False)]
    em["stem"] = em["sample_title"].str.replace(r"_(16S|18S|ITS|COI|12S|metag)$", "", regex=True)
    amp, wgs = em[em["library_strategy"] == "AMPLICON"], em[em["library_strategy"] != "AMPLICON"]
    wg = wgs.groupby("stem")["run_accession"].agg(";".join).rename("meta_runs")
    e = amp.join(wg, on="stem", how="inner")
    e["set"], e["same_sample"] = "emo_bon", False  # separate ENA samples of one filter
    rows.append(e)
    say(f"ENA, own sets: Tara Pacific {len(t):,} amplicon runs on {t['sample_accession'].nunique()} metagenome samples; "
        f"EMO BON {len(amp):,} amplicon runs, {len(e):,} with a metagenome of the same filter "
        f"({wgs['run_accession'].nunique()} EMO BON metagenome runs in ENA)")
    return pd.concat(rows, ignore_index=True), wgs


def assay_rows():
    cols = ["internal_study_id", "assay_name", "target_gene", "target_subfragment", "pcr_primer_name_forward",
            "pcr_primer_name_reverse"]
    p = pd.read_csv(SNAP / "projectMetadata.csv", dtype=str, usecols=cols).fillna("")
    p = p[p[cols[1:]].apply(lambda r: any(v and not MISSING.match(v) for v in r), axis=1)]
    p["text"] = p[cols[1:]].agg(" | ".join, axis=1)
    p["marker"] = p["text"].map(marker_of)
    return p


def primer_set(study_rows, marker):
    """Region and primer names of a study's assay rows for one marker."""
    r = study_rows[study_rows["marker"].str.contains(marker[:3])]
    if r.empty:
        return "", ""
    region = region_of(list(r["target_subfragment"]) + list(r["assay_name"]) + list(r["target_gene"]))
    names = sorted({f"{a}/{b}" for a, b in zip(r["pcr_primer_name_forward"], r["pcr_primer_name_reverse"])
                    if (a and not MISSING.match(a)) or (b and not MISSING.match(b))})  # fmt: skip
    return region, "; ".join(names)[:120]


def faire_runs():
    s = pd.read_csv(CAND / "samples.csv", low_memory=False, dtype={"date": str})
    s = s.drop_duplicates(["internal_study_id", "samp_name"])
    e = pd.read_csv(SNAP / "experimentRunMetadata.csv", dtype=str,
                    usecols=["internal_study_id", "samp_name", "assay_name", "seq_run_id"])  # fmt: skip
    e = e[e["seq_run_id"].str.match(r"^[SED]RR\d+$", na=False)].drop_duplicates("seq_run_id")
    r = pd.read_csv(CAND / "ena_runs.csv", low_memory=False, dtype=str).drop_duplicates("run_accession")
    runs = e.merge(r, left_on="seq_run_id", right_on="run_accession", how="inner")
    runs = runs.merge(s[["internal_study_id", "samp_name", "lat", "lon", "date", "depth_tier", "already_used"]],
                      on=["internal_study_id", "samp_name"], how="inner")  # fmt: skip
    rc = pd.to_numeric(runs["read_count"], errors="coerce")
    meta = (runs["library_strategy"].isin(["WGS", "WGA", "OTHER"]) & runs["library_source"].eq("METAGENOMIC")
            & runs["instrument_model"].str.contains("Illumina|NextSeq|HiSeq|NovaSeq|MiSeq", na=False)
            & runs["library_layout"].eq("PAIRED") & (rc >= 1e6))  # fmt: skip
    amp = runs["library_strategy"].eq("AMPLICON")
    say(f"Candidate runs with ENA metadata: {len(runs):,}; metagenome {meta.sum():,}, amplicon {amp.sum():,}")

    # marker per amplicon run, then primer set per study x marker
    A = runs[amp].copy()
    rows = assay_rows()
    study_marker = rows[rows["marker"] != ""].groupby("internal_study_id")["marker"].agg(
        lambda m: "16S+18S" if ("16S+18S" in set(m) or {"16S", "18S"} <= set(m)) else m.iloc[0])
    A["marker"] = A["assay_name"].map(marker_of)
    fill = A["marker"].isin(["", "16S+18S"])
    A.loc[fill, "marker"] = A.loc[fill, "internal_study_id"].map(study_marker).fillna("")
    A.loc[A["marker"] == "16S+18S", "marker"] = "unresolved"
    A.loc[A["marker"] == "", "marker"] = "unknown"
    A["source"] = "FAIRe"
    by_study = dict(tuple(rows.groupby("internal_study_id")))
    ps = {}
    for (sid, mk), _ in A[A["marker"].isin(["16S", "18S"])].groupby(["internal_study_id", "marker"]):
        ps[(sid, mk)] = primer_set(by_study.get(sid, rows.iloc[:0]), mk)
    A["region"] = [ps.get((a, b), ("", ""))[0] for a, b in zip(A["internal_study_id"], A["marker"])]
    A["primers"] = [ps.get((a, b), ("", ""))[1] for a, b in zip(A["internal_study_id"], A["marker"])]
    say("Amplicon runs by marker (FAIRe text): " + ", ".join(f"{k} {v:,}" for k, v in A["marker"].value_counts().items()))
    return runs, meta, A


def ena_resolve(A, cache):
    """Marker / region / primers from ENA text where it names a marker (cached)."""
    have = pd.read_csv(cache, dtype=str) if cache.exists() else pd.DataFrame(columns=FIELDS.split(","))
    need = sorted(set(A["run_accession"]) - set(have["run_accession"]))
    if need:
        say(f"ENA: fetching {len(need):,} amplicon runs' titles")
        have = pd.concat([have, ena_runs(need)], ignore_index=True).drop_duplicates("run_accession")
        have.to_csv(cache, index=False)
    h = have.set_index("run_accession").reindex(A["run_accession"])
    mk, region, primers = ena_text_marker(h.reset_index())
    mk, region, primers = mk.to_numpy(), region.to_numpy(), primers.to_numpy()
    use = mk != ""
    A = A.copy()
    st = h["study_accession"].to_numpy()
    for acc, (reg, prim) in KNOWN.items():
        k = (st == acc) & (mk == "16S")
        region[k], primers[k] = reg, prim
    A.loc[use, "marker"] = mk[use]
    A.loc[use & (region != ""), "region"] = region[use & (region != "")]
    A.loc[use & (primers != ""), "primers"] = primers[use & (primers != "")]
    A.loc[use, "source"] = "ENA title"
    say(f"  ENA title names the marker for {use.sum():,} of {len(A):,}; after: "
        + ", ".join(f"{k} {v:,}" for k, v in A["marker"].value_counts().items()))
    return A

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    runs, meta, A = faire_runs()

    # site-days
    def site_day(d):
        return (d["lat"].astype(float).round(2).astype(str) + "," + d["lon"].astype(float).round(2).astype(str)
                + "," + d["date"].astype(str).str[:10])  # fmt: skip
    M = runs[meta].copy()
    M["site_day"], A["site_day"] = site_day(M), site_day(A)
    M["sample"] = M["internal_study_id"] + "|" + M["samp_name"]
    A["sample"] = A["internal_study_id"] + "|" + A["samp_name"]
    mg = M.groupby("site_day").agg(meta_runs=("run_accession", list), meta_studies=("internal_study_id", lambda x: sorted(set(x))),
                                   meta_samples=("sample", set))  # fmt: skip
    P = A[A["site_day"].isin(mg.index)].copy()
    P = ena_resolve(P, OUT / "ena_amplicon_runs.csv")
    P = P.join(mg, on="site_day")
    P["same_sample"] = [smp in ms for smp, ms in zip(P["sample"], P["meta_samples"])]
    P["same_study"] = [sid in st for sid, st in zip(P["internal_study_id"], P["meta_studies"])]
    P["n_meta_runs"] = P["meta_runs"].str.len()
    P["meta_runs"] = P["meta_runs"].str.join(";")
    P["meta_studies"] = P["meta_studies"].str.join(";")
    keep = ["site_day", "lat", "lon", "date", "depth_tier", "internal_study_id", "samp_name", "run_accession",
            "marker", "region", "primers", "same_sample", "same_study", "meta_studies", "meta_runs", "n_meta_runs",
            "already_used"]  # fmt: skip
    own, em_wgs = own_set_pairs()
    mk, region, primers = ena_text_marker(own)
    own = own.assign(marker=mk.replace("", "unknown"), region=region, primers=primers, source="ENA own set",
                     internal_study_id=own["set"] + ":" + own["study_accession"], samp_name=own["sample_title"],
                     date=own["collection_date"].str[:10], depth_tier="surface", already_used=True,
                     same_study=True, meta_studies=own["set"], n_meta_runs=own["meta_runs"].str.count(";") + 1)
    own["site_day"] = (pd.to_numeric(own["lat"], errors="coerce").round(2).astype(str) + ","
                       + pd.to_numeric(own["lon"], errors="coerce").round(2).astype(str) + "," + own["date"].astype(str))
    own = own[~own["run_accession"].isin(P["run_accession"])]
    P = pd.concat([P, own.reindex(columns=P.columns.union(own.columns))], ignore_index=True)
    keep.insert(9, "source")
    P["date"] = P["date"].astype(str)
    P[keep].sort_values(["marker", "region", "internal_study_id", "site_day"]).to_csv(OUT / "pairs.csv", index=False)
    say(f"Site-days with a metagenome: {M['site_day'].nunique():,}; with an amplicon run: {A['site_day'].nunique():,}; "
        f"with both: {P['site_day'].nunique():,} ({P['run_accession'].nunique():,} amplicon runs)")

    # per primer set
    P["lat_f"] = P["lat"].astype(float)
    g = P.groupby(["marker", "region"])
    T = pd.DataFrame({
        "paired_site_days": g["site_day"].nunique(),
        "same_sample_site_days": P[P["same_sample"]].groupby(["marker", "region"])["site_day"].nunique(),
        "amplicon_runs": g["run_accession"].nunique(),
        "amplicon_studies": g["internal_study_id"].nunique(),
        "metagenome_studies": g["meta_studies"].agg(lambda x: len(set(";".join(x).split(";")))),
        "lat_min": g["lat_f"].min().round(1), "lat_max": g["lat_f"].max().round(1),
        "years": g["date"].agg(lambda x: f"{str(min(x))[:4]}-{str(max(x))[:4]}"),
        "primers": g["primers"].agg(lambda x: "; ".join(pd.Series([v for v in x if v]).value_counts().index[:3])),
    }).fillna({"same_sample_site_days": 0}).astype({"same_sample_site_days": int})
    T = T.sort_values("paired_site_days", ascending=False)
    T.to_csv(OUT / "primer_sets.csv")
    say("Paired material per primer set:\n" + T.drop(columns="primers").to_string())
    say("Primer names per set (top 3):\n" + T["primers"].to_string())
    st = P.groupby(["internal_study_id", "marker", "region"]).agg(
        site_days=("site_day", "nunique"), same_sample=("same_sample", "mean"), meta_studies=("meta_studies", "first"),
        lat=("lat_f", "median"), years=("date", lambda x: f"{str(min(x))[:4]}-{str(max(x))[:4]}"),
        used=("already_used", "first")).sort_values("site_days", ascending=False)  # fmt: skip
    st.round(2).to_csv(OUT / "studies.csv")
    say("Studies (amplicon side), largest first:\n" + st.head(30).round(2).to_string())

    # download sets in the external layout
    used = set()
    for u in USED:
        f = EXT / u / "reads" / "runs.csv"
        if f.exists():
            used |= set(pd.read_csv(f, dtype=str)["run_accession"])
    cols = ["sample_id", "section", "run_accession", "experiment_accession", "sample_accession", "library_layout",
            "instrument_model", "read_count", "base_count", "n_files", "bytes_total", "fastq_ftp", "fastq_bytes",
            "fastq_md5", "resolved_by", "sample_title"]  # fmt: skip
    em_wgs = em_wgs.assign(internal_study_id="emo_bon:" + em_wgs["study_accession"], samp_name=em_wgs["sample_title"],
                           date=em_wgs["collection_date"].str[:10], depth_tier="surface")
    allmeta = pd.concat([M, em_wgs.reindex(columns=M.columns)], ignore_index=True)
    want = set(";".join(P["meta_runs"].astype(str)).split(";"))
    have16 = set(pd.read_csv(EXT / "biogoship_16s" / "reads" / "runs.csv", dtype=str)["run_accession"])  # R122 set
    for name, D in [("paired_16s", P[P["marker"].isin(["16S", "16S+18S"]) & ~P["run_accession"].isin(have16)]),
                    ("paired_18s", P[P["marker"].isin(["18S", "16S+18S"])]),
                    ("paired_metagenomes", allmeta[allmeta["run_accession"].isin(want) & ~allmeta["run_accession"].isin(used)])]:  # fmt: skip
        D = D.drop_duplicates("run_accession")
        D = D[D["fastq_ftp"].notna() & D["fastq_md5"].notna()].copy()
        D["sample_id"] = D["run_accession"]
        D["section"] = "PAIRED_" + D["internal_study_id"].astype(str).str.replace(":", "_")
        D["n_files"] = D["fastq_ftp"].str.count(";") + 1
        D["bytes_total"] = D["fastq_bytes"].map(lambda v: sum(int(x) for x in str(v).split(";") if x.isdigit()))
        D["resolved_by"] = "paired site-day (R136)"
        D["sample_title"] = D["internal_study_id"] + "|" + D["samp_name"]
        D["experiment_accession"] = ""
        d = EXT / name
        (d / "reads").mkdir(parents=True, exist_ok=True)
        D.reindex(columns=cols).to_csv(d / "reads" / "runs.csv", index=False)
        D[["sample_id", "internal_study_id", "samp_name", "lat", "lon", "date", "depth_tier"]
          + [c for c in ["marker", "region", "site_day"] if c in D]].to_csv(d / "samples.csv", index=False)  # fmt: skip
        lists = CODE / "external_lists" / name  # versioned copy; cluster/env.sh copies it into the data tree
        (lists / "reads").mkdir(parents=True, exist_ok=True)
        for f in ["samples.csv", "reads/runs.csv"]:
            (lists / f).write_bytes((d / f).read_bytes())
        say(f"{name}: {len(D):,} runs, {D['bytes_total'].sum() / 1e9:,.1f} GB in full "
            f"(median {D['bytes_total'].median() / 1e9:.2f} GB) -> {d.relative_to(REPO)}")
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
