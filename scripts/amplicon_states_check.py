#!/usr/bin/env python3
"""Coverage project R134: do 16S amplicon samples land on the same NMF community states as their paired metagenomes?
The 440 I07N/I09N pairs (amplicon_granite_test.pairs), 16S genus shares and KO-pipeline genus shares (exact GTDB
names), each projected onto the paper's five Hellinger states (singlem_granite_test.paper_states method, prokaryote
rows); 16S also after a per-genus offset (median log KO/16S ratio) learned on the other cruise. Prints only.
Usage: ~/miniforge3/bin/python3 scripts/amplicon_states_check.py
"""
import sys
from pathlib import Path
sys.argv = sys.argv[:1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy.optimize import nnls
import amplicon_granite_test as ag
import singlem_granite_test as sg

P = ag.pairs()
ks = pd.read_csv(ag.REPO / "data/targets/ko_samples.csv").set_index("sample_key")
amp = pd.read_csv(ag.EXT / "biogoship_16s/amplicon/genus_shares.csv.gz", index_col=0)
ko = ag.ko_counts(P["library"].unique())
P = P[P["run_accession"].isin(amp.index) & P["library"].isin(ko.index) & P["sample_key"].isin(ks.index)].drop_duplicates("sample_key")
cr = ks.loc[P["sample_key"], "cruise"].to_numpy()
a = amp.loc[P["run_accession"]].drop(columns="unassigned", errors="ignore").set_axis(P["sample_key"].to_numpy())
kg = ko.loc[P["library"]].set_axis(P["sample_key"].to_numpy())
g = kg.columns.str.split(";").str[-1].str.strip()
keep = np.asarray(g != ""); kg = kg.loc[:, keep]; kg.columns = g[keep]
kg = kg.T.groupby(level=0).sum().T
a = a.T.groupby(level=0).sum().T
a_sh, k_sh = a.div(a.sum(1), axis=0), kg.div(kg.sum(1), axis=0)

H = pd.read_csv(sg.PAPER_H, index_col="genus")
H = H[H.index.str.split(";").str[0].isin(sg.PROK)]; H.index = H.index.str.split(";").str[1]; H = H.groupby(level=0).sum()

def proj(sh):
    on = sh.columns.intersection(H.index)
    cov = sh[on].sum(1)
    X = np.sqrt(sh[on].div(cov, axis=0).fillna(0).to_numpy())
    w = np.array([nnls(H.loc[on].to_numpy(), x)[0] for x in X]); w = w / np.maximum(w.sum(1, keepdims=True), 1e-12)
    return pd.DataFrame(w, index=sh.index, columns=H.columns), on, cov

wk, onk, covk = proj(k_sh)
w16, on16, cov16 = proj(a_sh)
print(f"pairs {len(P)}; state genera present: KO {len(onk)}, 16S {len(on16)} of {len(H)}; read share on them: KO median {covk.median():.3f}, 16S median {cov16.median():.3f}")
# H mass covered by the 16S-detected genera, per state
print("share of each state's profile (sum of squared loadings) on genera 16S detects:", " ".join(f"{(H.loc[on16, c]**2).sum() / (H[c]**2).sum():.3f}" for c in H))

def report(w, label):
    r = [np.corrcoef(wk[c], w[c])[0, 1] for c in H]
    mae = (w - wk).abs().mean()
    dom = (w.idxmax(1) == wk.idxmax(1)).mean()
    print(f"{label:34s} r " + " ".join(f"{v:.3f}" for v in r) + " | mean frac " + " ".join(f"{v:.3f}" for v in w.mean())
          + f" | MAE " + " ".join(f"{v:.3f}" for v in mae) + f" | same dominant state {dom:.3f}")
print(f"{'KO (reference)':34s} mean frac " + " ".join(f"{v:.3f}" for v in wk.mean()))
report(w16, "16S raw")
# per-genus offset (median log ratio KO/16S over genera both detect), learned on the OTHER cruise
both = a_sh.columns.intersection(k_sh.columns).intersection(H.index)
corr = pd.DataFrame(index=a_sh.index, columns=a_sh.columns, dtype=float)
w16o = []
for c in np.unique(cr):
    tr, te = cr != c, cr == c
    lr = np.log(k_sh.loc[tr, both] + 1e-6) - np.log(a_sh.loc[tr, both] + 1e-6)
    m = ((k_sh.loc[tr, both] > 0) & (a_sh.loc[tr, both] > 0))
    off = lr.where(m).median()
    adj = a_sh.loc[te, both] * np.exp(off.fillna(0))
    w16o.append(proj(adj.div(adj.sum(1), axis=0))[0])
report(pd.concat(w16o).loc[wk.index], "16S + offset from other cruise")
for c in np.unique(cr):
    m = cr == c
    print(c, int(m.sum()), "pairs; 16S raw r per state:", " ".join(f"{np.corrcoef(wk[s][m], w16[s][m])[0,1]:.3f}" for s in H))
