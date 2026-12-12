#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ $# != 3 ]]; then
  echo "usage: run.sh <msa.fasta> <out.nwk> <threads>" >&2
  exit 2
fi
if [[ ! -x "$here/branchweaver" || "$here/main.cpp" -nt "$here/branchweaver" || "$here/ml.hpp" -nt "$here/branchweaver" || "$here/input.hpp" -nt "$here/branchweaver" || "$here/rates.hpp" -nt "$here/branchweaver" || "$here/bme.hpp" -nt "$here/branchweaver" ]]; then
  bash "$here/build.sh"
fi
export OMP_NUM_THREADS="$3"
exec "$here/branchweaver" "$1" "$2" "$3"
