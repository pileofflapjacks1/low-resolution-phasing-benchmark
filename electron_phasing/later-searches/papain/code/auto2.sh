. /home/user/ed/code/env.sh; export GAIN=19 IW=8 OMP_NUM_THREADS=1; cd /home/user/pap
for r in "$@"; do
 n=0; while [ ! -f img/$r/done ]; do sleep 5; n=$((n+1)); [ $n -gt 700 ] && exit; done
 [ -f bs_$r.mask ] || python code/bs.py $r; [ -f pr/$r/m.expt ] || bash code/go.sh $r
 timeout 170 bash code/bcgrid.sh $r "1012 1019 1025 1031 1038 1050" "1030 1042" 3 > pr/$r/grid.txt; head -2 pr/$r/grid.txt; read X Y _ < pr/$r/grid.txt
 (cd pr/$r && cp grid/g_${X}_$Y.expt m.expt && cp grid/g_${X}_$Y.refl m.refl && python ../../code/p1.py); bash code/geo4.sh $r p1 2>&1 | grep -E "geo|rror" | head -3
 python -W ignore code/asg.py $r geo.expt a1; bash code/geo4.sh $r a1 2>&1 | grep -E "geo|rror" | head -3
 bash code/int3.sh $r 3; python -W ignore code/exp.py L_$r.pkl pr/$r 2>&1 | tail -n 1; /usr/bin/env -i PATH=/usr/local/bin:/usr/bin:/bin PYTHONPATH=/home/user/ed/authors/SSpence-main python3 -W ignore code/ref.py L_$r.pkl; echo "== end $r"
done
