#!/bin/bash
# Installs HDF5 1.14 and sra-tools into a private micromamba prefix and builds the Rust binaries.
# HDF5 >= 1.14 is required for H5Dchunk_iter (one-pass chunk table, see src/fastcsr.rs).
set -euo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$TOOLS"
if [ ! -x "$MAMBA" ]; then
  (cd "$TOOLS" && curl -sL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
fi
[ -d "$H5ENV" ] || "$MAMBA" create -y -q -r "$TOOLS/mamba" -n h5 -c conda-forge "hdf5=1.14.6=nompi*"
[ -d "$SRAENV" ] || "$MAMBA" create -y -q -r "$TOOLS/mamba" -n sra -c conda-forge -c bioconda "sra-tools=3.4.1"
cd "$REPO"
HDF5_DIR=$H5ENV RUSTFLAGS="-C link-args=-Wl,-rpath,$H5ENV/lib" cargo build --release --features h5_114
ldd "$BIN/igx" | grep -q "$H5ENV/lib/libhdf5" && echo "build OK (HDF5 from $H5ENV)"
