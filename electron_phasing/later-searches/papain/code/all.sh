# all.sh name : go, P1, geometry, integration
cd /home/user/pap/pr/$1; . /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1 IW=8; [ -f m.expt ] || exit; python ../../code/p1.py; bash ../../code/geo3.sh $1 p1 2>&1 | grep -E " (t|geo) |rror"; bash ../../code/int3.sh $1 ${2:-2}
