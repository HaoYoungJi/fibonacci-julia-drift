#!/bin/sh
# Run in this directory. Writes trajectories and logs for the local platform.
set -eu
workdir=$(mktemp -d)
python3 prepare.py
for tag in a b; do
    if [ "$tag" = a ]; then flag=fast; pre=2048; else flag=off; pre=8192; fi
    clang++ -O3 "-ffp-contract=$flag" -std=c++17 walk.cpp -o "$workdir/walk"
    for l in 32 64 128 256 512; do
        if [ "$l" -ge 256 ]; then n=160000; else n=80000; fi
        if [ "$tag" = a ]; then seed=$((417031+l*100)); else seed=$((752277+l*1100)); fi
        "$workdir/walk" "$l" "$tag" "$n" "$pre" 6 300 "$seed" "$tag$l.txt"
    done >"run_$tag.log"
    cat "run_$tag.log"
done
clang++ -O3 -std=c++17 validate.cpp -o "$workdir/validate"
"$workdir/validate" >roundtrip.log
python3 check_trap.py >traps.log
python3 summary.py
