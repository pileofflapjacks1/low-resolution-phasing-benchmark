#!/bin/bash
cd /home/user/ed; mkdir -p pr2
while :; do l=""; for d in fr2/*/meta.json; do r=$(basename $(dirname $d)); [ -e pr2/$r/claimed ] || { mkdir -p pr2/$r; touch pr2/$r/claimed; l="$l $r"; }; done
 [ -n "$l" ] && echo $l | tr ' ' '\n' | xargs -P 2 -I{} bash -c 'code/proc2.sh {} >> pr2/log.txt 2>&1'
 [ -z "$l" ] && { pgrep -f "convert.py -" >/dev/null || break; sleep 5; }
done
