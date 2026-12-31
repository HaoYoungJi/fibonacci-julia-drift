#!/bin/sh
set -eu
out=$(mktemp -d "$PWD/diagnostics.XXXXXX")
echo "Writing to $out"
cd verification/earlier/drift32
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(
python3 -B model.py
python3 -B pf.py 8 3 60
python3 -B pf.py 10 3 80
python3 -B pf.py 12 4 96
) >"$out/interpolation.log" 2>&1
clang++ -O3 -std=c++17 -ffp-contract=fast initial.cpp -o "$out/initial"
"$out/initial" > "$out/initial.log"
