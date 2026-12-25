#!/usr/bin/env python3
"""R123: helpers for cluster/amplicon_16s.sbatch (16S rRNA amplicons -> ASVs -> GTDB genera, for the metabarcoding <->
metagenome harmonization test on Bio-GO-SHIP's own 16S runs). R139: also 18S (MARKER=18S: V9 and other 18S primer
sets -> ASVs -> PR2 genera). Standard library + pandas only (runs in the amplicon env).

  primers <runlist.tsv> <out.tsv> [16S|18S]
                                      R139: per run, which known primer pair the reads start with (first 2,000 read
                                      pairs; primer allowed to start within the first 8 bases). Sets mix studies with
                                      different primers, so each run gets its own pair. Ties (within 0.01 of the best
                                      share) go to the primer that starts earliest, then the longest (1389F vs 1391F,
                                      515F-Y vs its short form). Writes <out.tsv> (per run: chosen pair, shares) and
                                      <out>.runs.tsv (run, R1, R2, FWD, REV) for runs where both primers are found in
                                      >= 50 % of reads; exits non-zero if no run qualifies
  sintax-pr2 <SSU_UTAX.fasta.gz> <out.fa>  PR2 UTAX fasta -> SINTAX headers k,d,p,c,o,f,g,s (PR2 5.x has 9 ranks: the
                                      subdivision is dropped from the header and kept, with the full lineage of each
                                      genus, in <out>.lineage.tsv)
  tables18 <workdir> <outdir>         18S: ASV table + PR2 and SILVA classifications -> eukaryote genus shares per run
  sintax-gtdb <ssu_all.fna.gz> <out.fa>   GTDB SSU fasta -> SINTAX headers (;tax=d:..,p:..,..,g:..,s:..;)
  sintax-silva <trainset.fa.gz> <out.fa>  DADA2 SILVA toGenus trainset -> SINTAX headers (d..g)
  tables <workdir> <outdir>           ASV table + both classifications -> genus shares per run (GTDB genus at
                                      confidence >= CUTOFF; chloroplast, mitochondria and eukaryote ASVs per SILVA
                                      removed and counted), read counts per step, summary
"""

import gzip
import re
import sys
from pathlib import Path

import pandas as pd

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]", "W": "[AT]", "K": "[GT]", "M": "[AC]",
         "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]", "I": "[ACGT]"}  # fmt: skip
FWD = {"515F-Y (Parada)": "GTGYCAGCMGCCGCGGTAA", "515F (Caporaso)": "GTGCCAGCMGCCGCGGTAA", "341F": "CCTACGGGNGGCWGCAG",
       "27F": "AGAGTTTGATYMTGGCTCAG", "515F-Y short": "GTGYCAGCMGCCGCGG"}  # fmt: skip
REV = {"926R (Parada)": "CCGYCAATTYMTTTRAGTTT", "806R-B (Apprill)": "GGACTACNVGGGTWTCTAAT", "806R (Caporaso)": "GGACTACHVGGGTWTCTAAT",
       "785R": "GACTACHVGGGTATCTAATCC", "907R": "CCGTCAATTCMTTTRAGTTT", "1492R": "GGTTACCTTGTTACGACTT"}  # fmt: skip
# R139: 18S primer sets (V9: 1389F/1510R, Amaral-Zettler 2009 and Stoeck 2010; 1391F/EukBr, EMP; 1380F; V4:
# TAReuk454FWD1/TAReukREV3, Stoeck 2010; V1-V2: SSU_F04/SSU_R22, Fonseca 2010) plus 515F-Y/926R, which also amplifies
# 18S V4-V5 (Parada 2016)
FWD18 = {"1389F (V9)": "TTGTACACACCGCCC", "1391F (V9)": "GTACACACCGCCCGTC", "1380F (V9)": "CCCTGCCHTTTGTACACAC",
         "TAReuk454FWD1 (V4)": "CCAGCASCYGCGGTAATTCC", "SSU_F04 (V1-V2)": "GCTTGTCTCAAAGATTAAGCC",
         "515F-Y (Parada)": FWD["515F-Y (Parada)"]}  # fmt: skip
REV18 = {"1510R (V9)": "CCTTCYGCAGGTTCACCTAC", "EukBr (V9)": "TGATCCTTCTGCAGGTTCACCTAC", "TAReukREV3 (V4)": "ACTTTCGTTCTTGATYRA",
         "SSU_R22 (V1-V2)": "CCTGCTGCCTTCCTTRGA", "926R (Parada)": REV["926R (Parada)"]}  # fmt: skip
CUTOFF = 0.8
PHYLUM_SYN = {"Marinimicrobia_(SAR406_clade)": "Fidelibacterota", "SAR324_clade(Marine_group_B)": "SAR324", "Dadabacteria": "Desulfobacterota",
              "Cyanobacteria": "Cyanobacteriota", "Proteobacteria": "Pseudomonadota", "Actinobacteriota": "Actinomycetota",
              "Crenarchaeota": "Thermoproteota", "Firmicutes": "Bacillota", "Chloroflexi": "Chloroflexota"}  # fmt: skip
RANKS = ["d", "p", "c", "o", "f", "g", "s"]


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def heads(path, n=5000):
    out = []
    with opener(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                out.append(line.strip())
                if len(out) >= n:
                    break
    return out


def primers(runlist, out, marker="16S"):
    fw, rv = (FWD18, REV18) if marker == "18S" else (FWD, REV)
    runs = pd.read_csv(runlist, sep="\t", header=None, names=["run", "r1", "r2"])
    pats = {k: re.compile("^(.{0,8}?)" + "".join(IUPAC[c] for c in v)) for k, v in {**fw, **rv}.items()}

    def score(seqs, names):
        out = {}
        for k in names:
            m = [pats[k].match(x) for x in seqs]
            hit = [len(x.group(1)) for x in m if x]
            out[k] = (len(hit) / max(len(seqs), 1), sum(hit) / len(hit) if hit else 9.0)
        return out

    def pick(sc, d):
        best = max(v[0] for v in sc.values())
        tied = [k for k in sc if sc[k][0] >= best - 0.01]
        return min(tied, key=lambda k: (round(sc[k][1]), -len(d[k])))

    rows = []
    for _, r in runs.iterrows():
        s1, s2 = heads(r["r1"], 2000), heads(r["r2"], 2000)
        a, b = score(s1, fw), score(s2, rv)
        f, v = pick(a, fw), pick(b, rv)
        swapped = max(score(s1, rv).values())[0] > b[v][0]
        rows.append({"run": r["run"], "r1": r["r1"], "r2": r["r2"], "fwd_name": f, "fwd": fw[f], "fwd_share": round(a[f][0], 3),
                     "rev_name": v, "rev": rv[v], "rev_share": round(b[v][0], 3), "swapped": swapped,
                     "ok": a[f][0] >= 0.5 and b[v][0] >= 0.5})  # fmt: skip
    T = pd.DataFrame(rows)
    T.drop(columns=["r1", "r2"]).to_csv(out, sep="\t", index=False)
    T[T["ok"]][["run", "r1", "r2", "fwd", "rev"]].to_csv(Path(out).with_suffix(".runs.tsv"), sep="\t", header=False, index=False)
    print(f"primer pairs per run ({marker}; both primers in >= 50 % of reads = ok):")
    print(T.groupby(["fwd_name", "rev_name", "ok"]).size().rename("runs").to_string())
    if T["swapped"].any():
        print(f"WARNING: {int(T['swapped'].sum())} runs have a reverse primer more often in R1 (mixed orientation?)")
    sys.exit(0 if T["ok"].any() else "no run has a known primer pair in >= 50% of reads: already trimmed? set FWD/REV")


def clean(x):
    return re.sub(r"[,:;\s]+", "_", x.strip())


def sintax_gtdb(src, out):
    n = 0
    with opener(src) as fh, open(out, "w") as o:
        for line in fh:
            if line.startswith(">"):
                acc, rest = line[1:].split(" ", 1)
                tax = rest.split(" [")[0].strip().split(";")
                lab = ",".join(f"{t[0]}:{clean(t[3:])}" for t in tax if len(t) > 3 and t[0] in RANKS)
                o.write(f">{acc};tax={lab};\n")
                n += 1
            else:
                o.write(line)
    print(f"{out}: {n:,} GTDB SSU sequences")


def sintax_silva(src, out):
    n = 0
    with opener(src) as fh, open(out, "w") as o:
        for line in fh:
            if line.startswith(">"):
                tax = [t for t in line[1:].strip().split(";") if t]
                n += 1
                o.write(f">silva{n};tax=" + ",".join(f"{RANKS[i]}:{clean(t)}" for i, t in enumerate(tax[:6])) + ";\n")
            else:
                o.write(line)
    print(f"{out}: {n:,} SILVA sequences")


def sintax_pr2(src, out):
    """PR2 UTAX headers (>acc;tax=k:..,d:..,...;) -> SINTAX k,d,p,c,o,f,g,s by position: 9 ranks (PR2 5.x: domain,
    supergroup, division, subdivision, class, order, family, genus, species) drop the subdivision; 8 ranks (4.x) map
    directly. Full lineage per genus -> <out>.lineage.tsv."""
    n, lin = 0, {}
    with opener(src) as fh, open(out, "w") as o:
        for line in fh:
            if line.startswith(">"):
                acc, tax = line[1:].strip().rstrip(";").split(";tax=", 1)
                v = [clean(re.sub(r"^[a-z]+:", "", t)) for t in tax.split(",")]  # 5.x: d:, sg:, dv:, sd:, ...
                full = v
                if len(v) == 9:
                    v = v[:3] + v[4:]
                lab = ",".join(f"{k}:{x}" for k, x in zip("kdpcofgs", v) if x)
                o.write(f">{acc};tax={lab};\n")
                if len(v) >= 7:
                    lin.setdefault(v[6], "|".join(full[: len(full) - 1]))
                n += 1
            else:
                o.write(line)
    pd.Series(lin, name="lineage").rename_axis("genus").to_csv(f"{out}.lineage.tsv", sep="\t")
    print(f"{out}: {n:,} PR2 sequences, {len(lin):,} genera")


def read_sintax(path):
    """vsearch --sintax --tabbedout: label, tax with confidences, strand, tax at cutoff."""
    rows = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        asv = f[0].split(";")[0]
        d = {}
        for part in (f[1].split(",") if len(f) > 1 and f[1] else []):
            m = re.match(r"([a-z]):(.+)\(([\d.]+)\)", part)
            if m:
                d[m.group(1)], d[m.group(1) + "_conf"] = m.group(2), float(m.group(3))
        rows[asv] = d
    return pd.DataFrame.from_dict(rows, orient="index")


def tables(work, outdir):
    work, outdir = Path(work), Path(outdir)
    A = pd.read_csv(work / "asv_table.tsv", sep="\t", index_col=0)
    A.index = A.index.str.split(";").str[0]
    G, S = read_sintax(work / "sintax_gtdb.tsv"), read_sintax(work / "sintax_silva.tsv")
    for c in ("d", "o", "f", "d_conf"):
        S[c] = S.get(c, pd.Series(index=S.index, dtype=object))
    organelle = S["o"].eq("Chloroplast") | S["f"].eq("Mitochondria")
    euk = S["d"].eq("Eukaryota")
    kind = pd.Series("prokaryote", index=A.index)
    kind[kind.index.isin(S.index[organelle])] = "organelle"
    kind[kind.index.isin(S.index[euk])] = "eukaryote"
    G = G.reindex(A.index)
    G["kind"] = kind
    # R124: GTDB's SSU file lacks 16S for some abundant marine lineages (e.g. Actinomarina, mostly MAGs), and SINTAX
    # then places them in an unrelated genus at the cutoff (ASV_5: SILVA Actinomarina 1.00, GTDB "Vibrio" 0.80). A GTDB
    # genus is kept only if its phylum agrees with a confident SILVA phylum (names compared with GTDB suffixes dropped
    # and the clear synonyms mapped), or SILVA has no confident phylum.
    norm = lambda v: v.fillna("").str.replace(r"_[A-Z]+$", "", regex=True).replace(PHYLUM_SYN)  # noqa: E731
    sp = S.reindex(A.index)
    sp_p = norm(sp.get("p", pd.Series(index=A.index, dtype=object))).where(sp.get("p_conf", 0) >= CUTOFF, "")
    G["phylum_conflict"] = (sp_p != "") & G["p"].notna() & (norm(G["p"]) != sp_p)
    genus = G["g"].where((G.get("g_conf", 0) >= CUTOFF) & kind.eq("prokaryote") & ~G["phylum_conflict"])
    G["genus"] = genus
    G.to_csv(outdir / "asv_taxonomy.tsv", sep="\t")
    tot = A.sum()
    by_kind = A.groupby(kind).sum().T
    P = A[kind.eq("prokaryote")]
    gen = P.groupby(genus.reindex(P.index).fillna("unassigned")).sum()
    shares = (gen / P.sum()).T
    shares.to_csv(outdir / "genus_shares.csv.gz")
    steps = pd.read_csv(work / "read_steps.tsv", sep="\t", index_col="run")
    steps["mapped_to_asvs"] = tot.reindex(steps.index)
    steps = steps.join(by_kind)
    steps.to_csv(outdir / "read_steps.tsv", sep="\t")
    pr = P.sum()
    L = [f"{A.shape[1]} runs, {A.shape[0]:,} ASVs; reads per run median (10-90%):"]
    for c in steps.columns:
        v = steps[c].astype(float)
        L.append(f"  {c:<20} {v.median():>9,.0f} ({v.quantile(.1):,.0f}-{v.quantile(.9):,.0f})")
    L.append(f"share of mapped reads: prokaryote {by_kind.get('prokaryote', 0).sum() / tot.sum():.3f}, organelle "
             f"{by_kind.get('organelle', 0).sum() / tot.sum():.3f}, eukaryote {by_kind.get('eukaryote', 0).sum() / tot.sum():.3f}")
    un = shares.get("unassigned", pd.Series(0, index=shares.index))
    pw = A.sum(1) / A.sum().sum()
    L.append(f"GTDB phylum contradicting a confident SILVA phylum (genus dropped): {int(G['phylum_conflict'].sum()):,} ASVs, "
             f"{pw[G['phylum_conflict']].sum():.3f} of mapped reads, {pw[G['phylum_conflict'] & (G.get('g_conf', 0) >= CUTOFF)].sum():.3f} "
             "of them with a GTDB genus at the cutoff")
    L.append(f"prokaryote reads at a GTDB genus (confidence >= {CUTOFF}): median {1 - un.median():.3f}; "
             f"genera {int((gen.drop('unassigned', errors='ignore').sum(1) > 0).sum()):,}; runs with < 5,000 prokaryote reads {(pr < 5000).sum()}")
    top = shares.drop(columns="unassigned", errors="ignore").mean().nlargest(12)
    L.append("top genera (mean share): " + ", ".join(f"{g} {v:.3f}" for g, v in top.items()))
    txt = "\n".join(L)
    (outdir / "summary.txt").write_text(txt + "\n")
    print(txt)


def tables18(work, outdir, pr2_db):
    """18S: eukaryote genus shares per run. PR2 names the ASVs; SILVA flags prokaryote 16S that the primers also
    amplify (Bacteria / Archaea at domain confidence >= CUTOFF) and plastid / mitochondrial 16S. PR2 placeholder genera
    (names ending _X, _XX, ...: unnamed lineages) count as unassigned at genus, like any genus below the cutoff."""
    work, outdir = Path(work), Path(outdir)
    A = pd.read_csv(work / "asv_table.tsv", sep="\t", index_col=0)
    A.index = A.index.str.split(";").str[0]
    P, S = read_sintax(work / "sintax_pr2.tsv").reindex(A.index), read_sintax(work / "sintax_silva.tsv").reindex(A.index)
    for D, cols in ((P, ("k", "g", "k_conf", "g_conf")), (S, ("d", "o", "f", "d_conf"))):
        for c in cols:
            if c not in D:
                D[c] = pd.Series(index=D.index, dtype=float if c.endswith("conf") else object)
    kind = pd.Series("unassigned", index=A.index)
    kind[P["k"].eq("Eukaryota") & (P["k_conf"] >= CUTOFF)] = "eukaryote"
    kind[S["d"].isin(["Bacteria", "Archaea"]) & (S["d_conf"] >= CUTOFF) & kind.ne("eukaryote")] = "prokaryote"
    kind[P["k"].fillna("").str.match(r"Eukaryota_(plas|mito|apic|nucl)")] = "organelle"
    kind[S["o"].eq("Chloroplast") | S["f"].eq("Mitochondria")] = "organelle"
    g = P["g"].where((P["g_conf"] >= CUTOFF) & kind.eq("eukaryote"))
    g = g.where(~g.fillna("").str.contains(r"_X+$"))
    lin = pd.read_csv(f"{pr2_db}.lineage.tsv", sep="\t", index_col=0)["lineage"]
    P["kind"], P["genus"], P["lineage"] = kind, g, g.map(lin)
    P.to_csv(outdir / "asv_taxonomy.tsv", sep="\t")
    tot = A.sum()
    by_kind = A.groupby(kind).sum().T
    E = A[kind.eq("eukaryote")]
    gen = E.groupby(g.reindex(E.index).fillna("unassigned")).sum()
    shares = (gen / E.sum()).T
    shares.to_csv(outdir / "genus_shares.csv.gz")
    steps = pd.read_csv(work / "read_steps.tsv", sep="\t", index_col="run")
    steps["mapped_to_asvs"] = tot.reindex(steps.index)
    steps = steps.join(by_kind)
    steps.to_csv(outdir / "read_steps.tsv", sep="\t")
    pw = A.sum(1) / A.sum().sum()
    metaz = P["lineage"].fillna("").str.contains("Metazoa")
    L = [f"{A.shape[1]} runs, {A.shape[0]:,} ASVs; reads per run median (10-90%):"]
    for c in steps.columns:
        v = steps[c].astype(float)
        L.append(f"  {c:<20} {v.median():>9,.0f} ({v.quantile(.1):,.0f}-{v.quantile(.9):,.0f})")
    L.append("share of mapped reads: " + ", ".join(f"{k} {by_kind.get(k, pd.Series(0)).sum() / tot.sum():.3f}"
                                                  for k in ["eukaryote", "prokaryote", "organelle", "unassigned"]))
    un = shares.get("unassigned", pd.Series(0, index=shares.index))
    L.append(f"eukaryote reads at a named PR2 genus (confidence >= {CUTOFF}): median {1 - un.median():.3f}; genera "
             f"{int((gen.drop('unassigned', errors='ignore').sum(1) > 0).sum()):,}; Metazoa (named genera) "
             f"{pw[metaz].sum():.3f} of mapped reads; runs with < 5,000 eukaryote reads {(E.sum() < 5000).sum()}")
    top = shares.drop(columns="unassigned", errors="ignore").mean().nlargest(12)
    L.append("top genera (mean share): " + ", ".join(f"{k} {v:.3f}" for k, v in top.items()))
    txt = "\n".join(L)
    (outdir / "summary.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    cmd, *args = sys.argv[1:]
    {"primers": primers, "sintax-gtdb": sintax_gtdb, "sintax-silva": sintax_silva, "sintax-pr2": sintax_pr2,
     "tables": tables, "tables18": tables18}[cmd](*args)
