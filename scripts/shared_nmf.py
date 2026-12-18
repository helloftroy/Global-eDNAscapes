#!/usr/bin/env python3
"""Coverage project R137: a shared NMF for metagenomes and 16S amplicons (state merging, first test).

Model (Hellinger NMF, Frobenius loss, as the paper's states):
  metagenome rows   X_mg ~= W H                    (the reference: KO-pipeline prokaryote genus shares)
  16S rows          X_16 ~= a * W H diag(d)        on the genera 16S measures (mask), others ignored
  paired samples    one W row for both halves: [X_mg | X_16] ~= W [H | a H diag(d)]
X = square root of genus shares (renormalised over the genera in the model; for 16S over its measured genera).
d (one value per genus, per amplicon protocol) is the 16S bias; a (one per paired sample) absorbs the different share
normalisation of the two halves. Fitted by multiplicative updates (weighted, masked), H rows scaled to sum 1.
An unpaired 16S study is then placed on the states with H and d fixed: non-negative least squares of its X on
H diag(d) over the measured genera; weights scaled to fractions.

Data: KO-pipeline genus shares of every main-model sample (base names, named prokaryote genera;
amplicon_transfer_test.ko_genus_all); 16S genus shares of the 440 I07N / I09N pairs (amplicon_granite_test, base
names). Genera: >= 0.1% of reads in >= 25% of the metagenome samples (the paper's joint_nmf rule), no "other".
16S measures a genus if it detects it in >= 5% of the training 16S samples.

Test (each paired cruise in turn = an "unpaired 16S study"): fit on all metagenomes except the test cruise, plus the
other cruise's pairs; place the test cruise's 16S with H, d fixed and its own metagenomes with H fixed; compare their
state fractions per sample (Pearson r per state, mean absolute error, same dominant state).
Baselines on the same H: 16S with d = 1 (no correction), and d from the median per-genus share ratio of the training
pairs (the R134 offset). Reliable-genera row: shared d, placed with only the
genera whose 16S and metagenome sqrt shares correlate r >= 0.5 across the training pairs. Ceiling row: the test metagenomes placed with only the genera 16S measures. Seeds: nndsvda plus random inits, to show how stable the states and scores are.
Outputs: data/results/shared_nmf/{scores.csv, d_<cruise>.csv, H_<cruise>.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/shared_nmf.py [--k 5] [--seeds 3]
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from sklearn.decomposition import NMF

CODE = Path(__file__).resolve().parents[1]  # this repo (Global-eDNAscapes): code and docs
# Data and the shared model code stay in the Bio-GO-SHIP working tree next to this repo (BGS_REPO to override)
REPO = Path(os.environ.get("BGS_REPO", CODE.parent / "biogoship_granite_kegg")).resolve()
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
sys.path[:0] = [str(CODE / "scripts"), str(CODE / "figures")]
import _code_first  # noqa: E402,F401  (this repo's modules before old copies)
import amplicon_transfer_test as at  # noqa: E402

OUT = REPO / "data" / "results" / "shared_nmf"
EPS = 1e-12
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def sqrt_shares(sh, cols):
    x = sh.reindex(columns=cols).fillna(0.0)
    x = x.div(x.sum(1).replace(0, np.nan), axis=0).fillna(0.0)
    return np.sqrt(x.to_numpy())


def fit_shared(Xm, Xp_m, Xp_16, mask, k, seed, iters=1500):
    """Xm: metagenome-only rows; Xp_m, Xp_16: paired rows (metagenome half, 16S half); mask: genera 16S measures.
    Returns H (k x G, rows sum 1), d (G; 1 where not measured), W for all metagenome rows and pairs."""
    Xall = np.vstack([Xm, Xp_m])
    init = "nndsvda" if seed is None else "random"
    nmf = NMF(k, init=init, random_state=0 if seed is None else seed, max_iter=400, beta_loss="frobenius", solver="cd")
    W = nmf.fit_transform(Xall) + 1e-6
    H = nmf.components_ + 1e-6
    nm = len(Xm)
    d = np.ones(Xm.shape[1])
    a = np.ones(len(Xp_m))
    M = mask.astype(float)[None, :]
    for _ in range(iters):
        Wm, Wp = W[:nm], W[nm:]
        Hd = H * d
        # W: metagenome rows (only the metagenome part), pairs (both halves)
        num_m = Xm @ H.T
        den_m = Wm @ H @ H.T + EPS
        P16 = (a[:, None] * (Wp @ Hd)) * M
        num_p = Xp_m @ H.T + (a[:, None] * (Xp_16 * M)) @ Hd.T
        den_p = Wp @ H @ H.T + (a[:, None] * P16) @ Hd.T + EPS
        W = np.vstack([Wm * num_m / den_m, Wp * num_p / den_p])
        Wm, Wp = W[:nm], W[nm:]
        # H: metagenome part from all rows, 16S part from pairs (through d, a)
        WpA = Wp * a[:, None]
        num_h = Wm.T @ Xm + Wp.T @ Xp_m + (WpA.T @ (Xp_16 * M)) * d
        den_h = Wm.T @ (Wm @ H) + Wp.T @ (Wp @ H) + (WpA.T @ ((WpA @ (H * d)) * M)) * d + EPS
        H = H * num_h / den_h
        s = H.sum(1, keepdims=True)
        H, W = H / s, W * s.T
        Wp = W[nm:]
        # d (measured genera) and a (pairs)
        WH = Wp @ H
        aWH = a[:, None] * WH
        num_d = (aWH * Xp_16).sum(0)
        den_d = (aWH * aWH * d).sum(0) + EPS
        d = np.where(mask, d * num_d / den_d, 1.0)
        WHd = WH * d * M
        a = a * ((WHd * Xp_16).sum(1) + EPS) / ((WHd * WHd).sum(1) * a + EPS)
    return H, d, W


def place(X, B, cols=None):
    """Fractions by NNLS of rows of X on B (k x G), optionally over a column subset."""
    if cols is not None:
        X, B = X[:, cols], B[:, cols]
    w = np.array([nnls(B.T, x)[0] for x in X])
    return w / np.maximum(w.sum(1, keepdims=True), EPS)


def compare(wk, w16):
    r = [np.corrcoef(wk[:, j], w16[:, j])[0, 1] if wk[:, j].std() > 0 and w16[:, j].std() > 0 else np.nan
         for j in range(wk.shape[1])]  # fmt: skip
    return dict(r=np.array(r), mae=np.abs(wk - w16).mean(0), dominant=float((wk.argmax(1) == w16.argmax(1)).mean()),
                mean_mg=wk.mean(0), mean_16=w16.mean(0))  # fmt: skip


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--seeds", type=int, default=3, help="random inits besides nndsvda")
    a_ = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    P, ks, a_sh, k_sh, both, ko_tot, n16 = at.paired_tables()
    sh, tot = at.ko_genus_all(ks)
    cr_all = ks.loc[sh.index, "cruise"]
    G = sh.columns[((sh >= 0.001).mean() >= 0.25).to_numpy()]
    say(f"Metagenome samples {len(sh):,} ({cr_all.nunique()} cruises); genera >= 0.1% in >= 25%: {len(G)}; "
        f"pairs {len(P)}; their reads on these genera: metagenome median {k_sh.reindex(columns=G).sum(1).median():.3f}, "
        f"16S median {a_sh.reindex(columns=G).fillna(0).sum(1).median():.3f}")
    pk = P["sample_key"].to_numpy()
    pcr = ks.loc[pk, "cruise"].to_numpy()
    rows = []
    for test in np.unique(pcr):
        tr_p, te_p = pk[pcr != test], pk[pcr == test]
        mg_tr = sh.index[(cr_all != test).to_numpy() & ~sh.index.isin(tr_p)]
        det = (a_sh.loc[tr_p].reindex(columns=G).fillna(0) > 0).mean()
        mask = (det >= 0.05).to_numpy()
        Xm = sqrt_shares(sh.loc[mg_tr], G)
        Xp_m = sqrt_shares(sh.loc[tr_p], G)
        Xp_16 = sqrt_shares(a_sh.loc[tr_p].reindex(columns=G[mask]).reindex(columns=G), G)
        Xt_m, Xt_16 = sqrt_shares(sh.loc[te_p], G), sqrt_shares(a_sh.loc[te_p].reindex(columns=G[mask]).reindex(columns=G), G)
        # R134-style offset on the training pairs: sqrt of the median share ratio metagenome / 16S
        km, am = sh.loc[tr_p].reindex(columns=G).fillna(0), a_sh.loc[tr_p].reindex(columns=G).fillna(0)
        ratio = (km / am).where((km > 0) & (am > 0))
        d_med = np.sqrt(ratio.median().fillna(1.0).to_numpy())
        say(f"\nTest cruise {test}: training = {len(mg_tr):,} metagenome-only samples + {len(tr_p)} pairs; "
            f"test = {len(te_p)} pairs; 16S measures {mask.sum()} of {len(G)} genera")
        for seed in [None] + list(range(1, a_.seeds + 1)):
            H, d, _ = fit_shared(Xm, Xp_m, Xp_16, mask, a_.k, seed)
            wk = place(Xt_m, H)
            m_idx = np.where(mask)[0]
            # per-genus agreement of 16S and metagenome across the training pairs (Pearson r of sqrt shares)
            rel = np.array([np.corrcoef(Xp_m[:, g], Xp_16[:, g])[0, 1] if mask[g] and Xp_16[:, g].std() > 0 else np.nan
                            for g in range(len(G))])  # fmt: skip
            good = np.where(mask & (rel >= 0.5))[0]
            if seed is None:
                rs = pd.Series(rel[mask], index=G[mask]).sort_values()
                say(f"  16S vs metagenome per genus across training pairs: median r {np.nanmedian(rel[mask]):.3f}; "
                    f">= 0.5 for {len(good)} of {mask.sum()}; worst: " + ", ".join(f"{g} {v:.2f}" for g, v in rs.head(6).items()))
            for label, dd, cols in [("shared NMF d", d, m_idx), ("median-ratio d", 1 / d_med, m_idx),
                                    ("no correction", np.ones(len(G)), m_idx), ("shared NMF d, genera r >= 0.5", d, good),
                                    ("metagenome, 16S genera only", None, m_idx)]:  # fmt: skip
                # 16S model: X_16 ~= W H diag(d); the median-ratio offset multiplies 16S shares by ratio, i.e. d = 1/sqrt.
                # Last row: the metagenome itself placed with only the genera 16S measures (the vocabulary ceiling)
                w16 = place(Xt_m, H, cols) if dd is None else place(Xt_16, H * dd, cols)
                c = compare(wk, w16)
                rows.append({"test_cruise": test, "seed": "nndsvda" if seed is None else seed, "method": label,
                             "k": a_.k, "median_r": float(np.nanmedian(c["r"])), "mean_mae": float(c["mae"].mean()),
                             "dominant": c["dominant"], **{f"r_s{j + 1}": c["r"][j] for j in range(a_.k)},
                             **{f"mae_s{j + 1}": c["mae"][j] for j in range(a_.k)},
                             **{f"mean_mg_s{j + 1}": c["mean_mg"][j] for j in range(a_.k)},
                             **{f"mean_16_s{j + 1}": c["mean_16"][j] for j in range(a_.k)}})  # fmt: skip
            if seed is None:
                pd.DataFrame({"genus": G, "measured_by_16s": mask, "d_shared": d, "d_median_ratio": 1 / d_med}).round(5)\
                    .to_csv(OUT / f"d_{test}.csv", index=False)
                Hd = pd.DataFrame(H.T, index=G, columns=[f"s{j + 1}" for j in range(a_.k)])
                Hd.round(6).rename_axis("genus").to_csv(OUT / f"H_{test}.csv")
                top = {c_: ", ".join(Hd[c_].sort_values(ascending=False).index[:4]) for c_ in Hd}
                say("  states (nndsvda), top genera: " + " | ".join(f"{c_}: {v}" for c_, v in top.items()))
                lr = np.log(d[mask]), np.log(1 / d_med[mask])
                say(f"  d: shared vs median-ratio, Pearson r of log d over measured genera {np.corrcoef(*lr)[0, 1]:.3f}; "
                    f"log d spread (SD) shared {lr[0].std():.2f}, median-ratio {lr[1].std():.2f}")
    T = pd.DataFrame(rows)
    T.round(4).to_csv(OUT / "scores.csv", index=False)
    show = ["test_cruise", "seed", "method", "median_r", "mean_mae", "dominant"] + [f"r_s{j + 1}" for j in range(a_.k)]
    say("\nAll fits:\n" + T[show].round(3).to_string(index=False))
    agg = T.groupby(["test_cruise", "method"])[["median_r", "mean_mae", "dominant"]].agg(["mean", "min", "max"])
    say("\nOver seeds (mean, min, max):\n" + agg.round(3).to_string())
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
