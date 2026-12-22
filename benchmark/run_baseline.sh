#!/bin/bash
# Run the charge flipping baseline on every entry, 4 at a time.
# usage: run_baseline.sh <benchmark folder> <results folder> [data folder for the no-data control]
bench=$1; out=$2; here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out/lines"
ls "$bench/entries" | xargs -P 4 -I{} bash -c "[ -s '$out/lines/{}.txt' ] || OMP_NUM_THREADS=1 python3 '$here/baseline_charge_flipping.py' '$bench' '$out/xyz' {} ${3:+--data '$3'} > '$out/lines/{}.txt'"
cat "$out"/lines/*.txt > "$out/all.txt"
