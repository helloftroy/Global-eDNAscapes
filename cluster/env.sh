#!/usr/bin/env bash
# Shared setup for every job of this repo. Submit jobs from this repo's root (cd there before sbatch).
#
# Code and docs live here (CODE_ROOT). Data, logs written by the jobs, conda environments and the shared model code stay
# in the Bio-GO-SHIP working tree next to this repo (BGS_REPO; default ../biogoship_granite_kegg). This file sources that
# tree's cluster/env.sh, which activates the Python environment and cd's into the Bio-GO-SHIP tree, so relative data
# paths (data/external/..., logs/...) keep working unchanged. Python scripts are called as "${CODE_ROOT}"/scripts/x.py.
#
# The job's own .out / .err files go to logs/ under this repo (the #SBATCH --output paths are relative to the submit
# directory); run lists and other logs that the jobs write go to logs/ in the Bio-GO-SHIP tree, as before.

CODE_ROOT="${CODE_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
if [ ! -f "${CODE_ROOT}/scripts/_code_first.py" ]; then
  echo "Run this from the Global-eDNAscapes repo root (cd there before sbatch)." >&2
  exit 1
fi
BGS_REPO="${BGS_REPO:-$(cd "${CODE_ROOT}/.." && pwd)/biogoship_granite_kegg}"
if [ ! -f "${BGS_REPO}/cluster/env.sh" ]; then
  echo "Bio-GO-SHIP working tree not found at ${BGS_REPO}; set BGS_REPO." >&2
  exit 1
fi
export CODE_ROOT BGS_REPO
mkdir -p "${CODE_ROOT}/logs"
export SLURM_SUBMIT_DIR="${BGS_REPO}"
source "${BGS_REPO}/cluster/env.sh"
echo "Code: ${CODE_ROOT} ($(git -C "${CODE_ROOT}" log -1 --format=%h 2> /dev/null || echo '?')) | data: ${REPO_ROOT}"

# Read-set lists kept in this repo (external_lists/<set>/{samples.csv, reads/runs.csv}, R136 on): copied into the
# Bio-GO-SHIP data tree on every job start, so download / profiling jobs find them where they look (data/external/<set>).
# This repo is the source of truth for these sets; edit the lists here, not in the data tree.
if [ -d "${CODE_ROOT}/external_lists" ]; then
  for d in "${CODE_ROOT}"/external_lists/*/; do
    s="$(basename "${d}")"
    mkdir -p "${BGS_REPO}/data/external/${s}/reads"
    cp "${d}samples.csv" "${BGS_REPO}/data/external/${s}/samples.csv" 2> /dev/null || true
    cp "${d}reads/runs.csv" "${BGS_REPO}/data/external/${s}/reads/runs.csv" 2> /dev/null || true
  done
fi
