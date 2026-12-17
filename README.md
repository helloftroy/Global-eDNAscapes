# Global eDNAscapes

Where should the ocean be sampled next, and can satellite embeddings (Granite) predict microbial community
composition across studies, metagenomes and amplicons? This repo is the coverage-project work that started inside the
Bio-GO-SHIP × Granite paper repo (`biogoship_granite_kegg`) on 2026-12-02 and moved here on 2026-12-17.

## Read first

| File | What it holds |
|---|---|
| [PROJECT.md](PROJECT.md) | The handoff: the question, decisions so far, definitions, status table |
| [RESULTS.md](RESULTS.md) | Every result with exact numbers (R106 onwards; new results from R131) |
| [HARMONIZATION.md](HARMONIZATION.md) | 16S ↔ metagenome harmonization: decisions, alternatives, how to change them |
| [COVERAGE_FIGURES.md](COVERAGE_FIGURES.md) | Figures and their scripts |
| [CLUSTER.md](CLUSTER.md) | How to run the jobs on Morrill (HPC2), job order and status |

## Layout

- `scripts/`, `figures/`: the coverage-project scripts (copied from `biogoship_granite_kegg` on 2026-12-17; the old
  copies there are frozen). `figures/output/` holds this project's figures.
- `cluster/`: SLURM jobs; `cluster/env.sh` hooks into the Bio-GO-SHIP tree (see CLUSTER.md).
- **Data are not in this repo.** They stay in the Bio-GO-SHIP working tree next to this one
  (`../biogoship_granite_kegg/data/...`, or set `BGS_REPO`). Scripts read and write `data/...` there and import the
  shared model code (`main_model.py`, `water_mass_test.py` and others) from it. `scripts/_code_first.py` makes this
  repo's own modules win over same-named old copies.

## Running locally

```bash
cd ~/multimodal_seusmbol/Global-eDNAscapes
OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/singlem_granite_test.py --source otu
```
