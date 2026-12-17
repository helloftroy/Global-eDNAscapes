#!/usr/bin/env python3
"""Coverage project R131: the 16S test with the other cruises' KO model (user, 2026-12-17).

R129 trained Granite only on the 440 I07N-2018 / I09N-2016 pairs (16S amplicon run + KO-pipeline metagenome of the
same sample), too few tiles for any target to transfer. Here the KO-pipeline genus targets of every other Bio-GO-SHIP
cruise in the main model's sample set carry the model, and the paired tiles test what 16S adds.

Targets: the R129 genus set (prokaryote genera in >= 90% of the pairs on both sides, GTDB suffixes dropped,
singlem_check.base), CLR over that set, pseudocount half a read. Other cruises: KO-pipeline genus read counts
(data/targets/taxa/genus_counts.tsv), libraries mapped to samples as in build_ko_targets.py, shares averaged per
sample. Paired tiles: the R129 16S and KO tables (amplicon_granite_test). Tile-averaged targets; no technical
correction on the main runs (it is a metagenome read-depth term; R129 treated both sides alike), plus one sensitivity
run where the other cruises' KO targets are technically corrected (main_model.setup "ya").
Model: Granite embedding, scaling and 64-component PCA fitted on the training tiles, first 32 PCs, ridge with the
penalty per target chosen by leave-cruise-out over the training tiles' cruises (local training tiles count as one
group per cruise).
Designs (test tiles: the paired I07N / I09N tiles, 5 latitude blocks pooled over both cruises as R129 "blocks"):
  others -> KO          train on the other cruises' KO only (I07N-2018 and I09N-2016 left out entirely), score each
                        paired tile against its KO targets; also against its 16S targets (raw)
  others + KO           plus the paired tiles of the other 4 blocks with their KO targets (the reference: what local
                        KO data add)
  others + 16S offset   plus the other 4 blocks with their 16S targets moved to the KO scale by a per-genus offset
                        (mean KO - 16S over those tiles), scored against KO: does 16S stand in for local KO?
  others + 16S raw      the same without the offset
Scores per genus: R2 pooled over the paired tiles, and within cruise (each cruise's own mean removed).
Outputs: data/results/amplicon_transfer/{scores.csv, genus_r2.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/amplicon_transfer_test.py
"""

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

CODE = Path(__file__).resolve().parents[1]  # this repo (Global-eDNAscapes): code and docs
# Data and the shared model code stay in the Bio-GO-SHIP working tree next to this repo (BGS_REPO to override)
REPO = Path(os.environ.get("BGS_REPO", CODE.parent / "biogoship_granite_kegg")).resolve()
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
sys.path[:0] = [str(CODE / "scripts"), str(CODE / "figures")]
import _code_first  # noqa: E402,F401  (this repo's modules before old copies)
import amplicon_granite_test as ag  # noqa: E402
import build_ko_targets as bk  # noqa: E402
import main_model as mm  # noqa: E402
from singlem_check import base  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "amplicon_transfer"
TEST_CRUISES = ("I07N-2018", "I09N-2016")
N_BLOCKS = 5
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def ko_genus_all(ks):
    """KO-pipeline prokaryote genus shares (named genera, base names) per main-model sample, and prokaryote read totals."""
    c = pd.read_csv(ag.TX / "genus_counts.tsv", sep="\t", index_col=0)
    c = c.loc[:, c.columns.str.split(";").str[0].isin(ag.PROK)]
    saved = sys.argv
    sys.argv = [saved[0]]
    link = bk.library_samples(c.index, bk.parse_args())
    sys.argv = saved
    key = link["sample_key"].reindex(c.index)
    c = c[key.isin(ks.index).to_numpy()]
    key = key[c.index]
    tot = c.sum(1)
    g = c.columns.str.split(";").str[-1].str.strip()
    ok = (g != "") & ~g.str.contains(r"_X+$") & ~g.str.lower().str.startswith(ag.BAD)
    c = c.loc[:, ok]
    c.columns = g[ok].map(base)
    c = c.T.groupby(level=0).sum().T
    sh = c.div(c.sum(1), axis=0).groupby(key.to_numpy()).mean()
    return sh, tot.groupby(key.to_numpy()).sum().loc[sh.index]


def paired_tables():
    """R129's paired genus tables (16S and KO shares, base names), the shared genus set and the read totals."""
    P = ag.pairs()
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    amp = pd.read_csv(ag.EXT / "biogoship_16s" / "amplicon" / "genus_shares.csv.gz", index_col=0)
    ko = ag.ko_counts(P["library"].unique())
    P = P[P["run_accession"].isin(amp.index) & P["library"].isin(ko.index) & P["sample_key"].isin(ks.index)]
    P = P.drop_duplicates("sample_key")
    ko_tot = ko.loc[P["library"]].sum(1).to_numpy()
    a = amp.loc[P["run_accession"]].drop(columns="unassigned", errors="ignore").set_axis(P["sample_key"].to_numpy())
    a = a.T.groupby(a.columns.map(base)).sum().T
    kg = ko.loc[P["library"]].set_axis(P["sample_key"].to_numpy())
    gname = kg.columns.str.split(";").str[-1].str.strip()
    okg = (gname != "") & ~gname.str.contains(r"_X+$") & ~gname.str.lower().str.startswith(ag.BAD)
    kg = kg.loc[:, okg]
    kg.columns = gname[okg].map(base)
    kg = kg.T.groupby(level=0).sum().T
    a_sh, k_sh = a.div(a.sum(1), axis=0), kg.div(kg.sum(1), axis=0)
    both = a_sh.columns[(a_sh > 0).mean() >= ag.MIN_PREV].intersection(k_sh.columns[(k_sh > 0).mean() >= ag.MIN_PREV])
    rm_ = __import__("rank_matched")
    A = pd.read_csv(rm_.AMP / "asv_table.tsv.gz", sep="\t", index_col=0)
    n16 = A.reindex(columns=P["run_accession"]).sum(0).to_numpy()
    return P, ks, a_sh, k_sh, both, ko_tot, n16


def setup(name, table, fs, ks):
    path = OUT / "targets" / f"{name}.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    table.round(6).rename_axis("sample_key").to_csv(path)
    mm.TARGETS[name] = path
    return mm.setup(name, fs, ks)


def fit_predict(e_tr, y_tr, g_tr, e_te):
    sc = StandardScaler().fit(e_tr)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(e_tr))
    z_tr, z_te = pca.transform(sc.transform(e_tr))[:, :32], pca.transform(sc.transform(e_te))[:, :32]
    s2 = StandardScaler().fit(z_tr)
    p, _ = mm.ridge(s2.transform(z_tr), y_tr, s2.transform(z_te), "cv", g_tr)
    return p


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    P, ks, a_sh, k_sh, both, ko_tot, n16 = paired_tables()
    say(f"Pairs: {len(P)}; genera in >= {ag.MIN_PREV:.0%} of the pairs on both sides: {len(both)}")
    sh, tot = ko_genus_all(ks)
    other = sh.index[~ks.loc[sh.index, "cruise"].isin(TEST_CRUISES)]
    miss = both.difference(sh.columns)
    if len(miss):
        say(f"  {len(miss)} genera absent from the other cruises' KO table, left out: {', '.join(miss)}")
    G = both.intersection(sh.columns)
    prev = (sh.loc[other, G] > 0).mean()
    say(f"Other cruises: {len(other)} samples, {ks.loc[other, 'cruise'].nunique()} cruises; the {len(G)} genera are "
        f"present in a median {prev.median():.3f} (min {prev.min():.3f}, {prev.idxmin()}) of their samples")
    fs = features()
    d_oth = setup("ko_other", ag.clr(sh.loc[other, G], 0.5 / tot.loc[other].to_numpy()), fs, ks.loc[other])
    ks2 = ks.loc[P["sample_key"]]
    d16 = setup("pair_16s", ag.clr(a_sh[G], 0.5 / n16), fs, ks2)
    dko = setup("pair_ko", ag.clr(k_sh[G], 0.5 / ko_tot), fs, ks2)
    assert (d16["unit"].index == dko["unit"].index).all()
    y16, yko, cr = d16["y"], dko["y"], dko["cr"]
    lat = dko["unit"]["sample_lat"].to_numpy()
    blocks = pd.qcut(lat, N_BLOCKS, labels=False).astype(str)
    say(f"Training tiles from the other cruises: {len(d_oth['y'])} ({', '.join(f'{c} {n}' for c, n in pd.Series(d_oth['cr']).value_counts().items())}); "
        f"paired test tiles {len(yko)} ({', '.join(f'{c} {n}' for c, n in pd.Series(cr).value_counts().items())})")

    runs = {}
    for label, yo in [("others -> KO", d_oth["y"]), ("others (tech-corrected) -> KO", d_oth["ya"])]:
        p = fit_predict(d_oth["emb"], yo, d_oth["cr"], dko["emb"])
        runs[label] = (p, yko)
        if label == "others -> KO":
            runs["others -> 16S"] = (p, y16)
    local = {
        "others + KO": lambda tr: yko[tr],
        "others + 16S offset": lambda tr: y16[tr] + (yko[tr] - y16[tr]).mean(0),
        "others + 16S raw": lambda tr: y16[tr],
    }
    for label, ytr in local.items():
        pred = np.full_like(yko, np.nan)
        for b in np.unique(blocks):
            te, tr = np.where(blocks == b)[0], np.where(blocks != b)[0]
            e = np.vstack([d_oth["emb"], dko["emb"][tr]])
            y = np.vstack([d_oth["y"], ytr(tr)])
            g = np.concatenate([d_oth["cr"], cr[tr]])
            pred[te] = fit_predict(e, y, g, dko["emb"][te])
        runs[label] = (pred, yko)

    rows, feat = [], []
    for name, (p, y) in runs.items():
        pooled, within = ag.scores(y, p, cr)
        rows.append({"test": name, "genera": y.shape[1], "tiles": len(y), "median_r2_pooled": np.median(pooled),
                     "median_r2_within_cruise": np.median(within), "explained_pooled": mm.explained(y, p)})  # fmt: skip
        by = {c: ag.scores(y[cr == c], p[cr == c], cr[cr == c])[0] for c in np.unique(cr)}
        for c, v in by.items():
            rows[-1][f"median_r2_{c}"] = np.median(v)
        feat += [{"test": name, "genus": f, "r2_pooled": a_, "r2_within": b_}
                 for f, a_, b_ in zip(dko["kos"], pooled, within)]  # fmt: skip
    T = pd.DataFrame(rows)
    say(T.round(3).to_string(index=False))
    F = pd.DataFrame(feat)
    wide = F.pivot(index="genus", columns="test", values="r2_pooled").sort_values("others + KO", ascending=False)
    say("Per genus, pooled R2:\n" + wide.round(3).to_string())
    T.round(5).to_csv(OUT / "scores.csv", index=False)
    F.round(5).to_csv(OUT / "genus_r2.csv", index=False)
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
