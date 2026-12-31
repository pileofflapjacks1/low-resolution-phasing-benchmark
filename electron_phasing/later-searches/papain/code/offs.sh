# offs.sh run base : shift all spot labels by one step along each axis, refine, compare rotation residuals (no structure)
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/pap/pr/$1; mkdir -p off
python - $2 <<'P'
import sys; from dials.array_family import flex
import itertools
t=flex.reflection_table.from_file(sys.argv[1]+'.refl')
for d in ((0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),(0,0,2),(0,0,-2)):
    u=t.copy(); u['miller_index']=flex.miller_index([(h+d[0],k+d[1],l+d[2]) for h,k,l in t['miller_index']]); u.as_file('off/o_%d_%d_%d.refl'%d)
P
one(){ f=$2; n=$(basename $f .refl); dials.refine $1.expt $f scan_varying=False beam.fix=all detector.fix=distance crystal.unit_cell.fix=all output.experiments=off/$n.r.expt output.reflections=off/$n.r.refl output.log=off/$n.log > off/$n.out 2>&1; echo "$n $(grep -A6 'RMSDs by exp' off/$n.out | tail -2 | head -1 | tr -d ' ')"; }
export -f one; ls off/o_*[0-9].refl | xargs -P 4 -n 1 bash -c "one $2 \$0" | sort -t'|' -k7 -n
