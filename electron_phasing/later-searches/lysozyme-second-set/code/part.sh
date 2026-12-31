#!/bin/bash
# fetch one chunk into place
C=268435456; T=10518755848; i=$1; a=$((i*C)); b=$((a+C-1)); [ $b -ge $T ] && b=$((T-1)); p=/home/user/ly/raw/p$i
for t in 1 2 3 4 5 6; do curl -sSL -r $a-$b -o $p https://zenodo.org/api/records/15527919/files/ED-MS_microED_lysozyme_datasets.zip/content; [ "$(stat -c%s $p)" = $((b-a+1)) ] && { dd if=$p of=/home/user/ly/raw/ly.zip bs=4M seek=$a oflag=seek_bytes conv=notrunc status=none; rm $p; echo ok $i; exit; }; sleep $((t*10)); done; echo FAIL $i
