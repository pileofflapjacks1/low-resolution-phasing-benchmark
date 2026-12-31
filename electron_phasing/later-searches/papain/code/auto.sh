. /home/user/ed/code/env.sh; export GAIN=19 IW=8 OMP_NUM_THREADS=1; cd /home/user/pap
for r in ${@:-p01 p02 p03 p04 p05 p06 p07 p08 p09 p10 p11 p12}; do
 n=0; while [ ! -f img/$r/done ]; do sleep 5; n=$((n+1)); [ $n -gt 700 ] && exit; done
 python code/bs.py $r; bash code/go.sh $r; (cd pr/$r && python ../../code/p1.py); bash code/geo4.sh $r p1 2>&1 | grep -E "geo|rror" | head -3
 python -W ignore code/asg.py $r geo.expt a1; bash code/geo4.sh $r a1 2>&1 | grep -E "geo|rror" | head -3
 bash code/int3.sh $r 3; python -W ignore code/exp.py L_$r.pkl pr/$r 2>&1 | tail -n 1; echo "== end $r"
done
