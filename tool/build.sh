#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
tmp="$here/branchweaver.build.$$"
trap 'rm -f -- "$tmp"' EXIT
g++ -O3 -DNDEBUG -std=c++17 -fopenmp -fno-math-errno "$here/main.cpp" -o "$tmp"
mv -f -- "$tmp" "$here/branchweaver"
