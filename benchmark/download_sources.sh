#!/bin/bash
# Fetch the published CIF and measured-intensity (HKL) files for the benchmark
# entries from the Crystallography Open Database, into ./cod/.
# usage: bash download_sources.sh [list of COD ids, default pilot/cod_ids.txt]
# Then: python3 build.py cod pilot $(cat pilot/cod_ids.txt)   rebuilds pilot/ from these files.
list=${1:-pilot/cod_ids.txt}
mkdir -p cod
get() {
  for t in 1 2 3 4; do
    curl -s --http1.1 --max-time 40 "$1" -o "$2.part" && [ -s "$2.part" ] && mv "$2.part" "$2" && return 0
    sleep 1
  done
  rm -f "$2.part"; return 1
}
while read -r id; do
  [ -z "$id" ] && continue
  for ext in hkl cif; do
    [ -s "cod/$id.$ext" ] || get "https://www.crystallography.net/cod/$id.$ext" "cod/$id.$ext" || echo "failed: $id.$ext"
  done
done < "$list"
