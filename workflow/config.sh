# Paths and resources for every workflow step. Edit ROOT (working data) and TOOLS (conda environments);
# everything else is derived. Sourced by all workflow scripts.
REPO=${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
ROOT=${ROOT:-$REPO/run}            # downloads (deleted after use), extracted tables, results
TOOLS=${TOOLS:-$REPO/tools}        # micromamba binary and environments (HDF5 1.14, sra-tools)
export RAYON_NUM_THREADS=${RAYON_NUM_THREADS:-30}
NICE=${NICE:-19}
MAMBA=$TOOLS/bin/micromamba
H5ENV=$TOOLS/mamba/envs/h5
SRAENV=$TOOLS/mamba/envs/sra
BIN=$REPO/target/release
CENSUS_VERSION=2025-11-08
