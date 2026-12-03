#!/usr/bin/env bash
set -euo pipefail

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/fourfold-nine-two.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT

"${PYTHON_BIN:-python3}" "$here/build_models.py" "$scratch/models.txt"
"${CXX:-c++}" -std=c++17 -O3 "$here/verify_frames.cpp" -o "$scratch/verify_frames"
"$scratch/verify_frames" "$scratch/models.txt"
