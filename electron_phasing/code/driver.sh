#!/bin/bash
# process every converted crystal, 2 at a time, until both conversions have ended
cd /home/user/ed; one(){ r=$1; [ -s frames/$r/f_0001.raw ] && python code/smv.py frames/$r; code/proc.sh $r >> proc/log.txt 2>/dev/null; }; export -f one
while :; do
 l=""; for d in frames/*/meta.json; do r=$(basename $(dirname $d)); [ ! -s frames/$r/meta.mdoc ] || [ -e proc/$r/claimed ] || { mkdir -p proc/$r; touch proc/$r/claimed; l="$l $r"; }; done
 [ -n "$l" ] && echo $l | tr ' ' '\n' | xargs -P 2 -I{} bash -c 'one {}'
 [ -z "$l" ] && { pgrep -f 'convert.py|mdoc.py' >/dev/null || break; sleep 5; }
done
