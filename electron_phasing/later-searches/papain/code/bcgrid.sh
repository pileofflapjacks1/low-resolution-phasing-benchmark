# bcgrid.sh run "xs" "ys" : index with shifted beam centres; report indexed count and rmsds, best first
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; r=$1; W=/home/user/pap/pr/$r/grid; mkdir -p $W; cd $W
one(){ r=$1;x=$2;y=$3;n=g_${x}_$y; dials.import /home/user/pap/img/$r/${r}_*.img goniometer.axis=-0.9993,0.0373,0 beam.probe=electron slow_fast_beam_centre=$y,$x distance=1245 geometry.detector.panel.trusted_range=-1,65534 output.experiments=i$n.expt output.log=$n.il >/dev/null 2>&1
timeout 45 dials.index i$n.expt ../strong.refl unit_cell=42.3,49.3,101,90,90,90 space_group=P212121 detector.fix=distance beam.fix=all max_lattices=1 output.experiments=$n.expt output.reflections=$n.refl output.log=$n.log > $n.out 2>&1; echo "$x $y $(grep -A5 '% indexed' $n.out | tail -3 | head -1 | tr -d ' ' | cut -d'|' -f3-6)" "$(grep -A6 'RMSDs by exp' $n.out | tail -2 | head -1 | tr -d ' ' | cut -d'|' -f3-6)"; }
export -f one; for y in $3; do for x in $2; do echo $r $x $y; done; done | xargs -P 4 -L 1 bash -c 'one $0 $1 $2' | python3 -I -c "
import sys
R=[(l,l.split()[2].split('|'),l.split()[3].split('|')) for l in sys.stdin if l.count('|')>5]; R=[(int(a[0]),float(b[-1]),l) for l,a,b in R]; m=max(r[0] for r in R)
print(''.join(r[2] for r in sorted(R,key=lambda r:(r[0]<.95*m,r[1]))[:${4:-8}]),end='')"
