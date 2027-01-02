# d_all.sh nn : from found spots to spot table, cubic cell kept
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1 IW=${IW:-4} GAIN=${GAIN:-8.7}; r=$1; cd /home/user/gr/pr/$r || exit; cp m.expt p1.expt; cp m.refl p1.refl
bash ../../code/d_geo4.sh $r p1 2>&1 | grep -E "geo|rror" | head -3
python -W ignore ../../code/d_asg.py $r geo.expt a1; bash ../../code/d_geo4.sh $r a1 2>&1 | grep -E "geo|rror" | head -3
bash ../../code/d_int3.sh $r 2; cd /home/user/gr; python -W ignore code/d_exp.py L_$r.pkl pr/$r 2>&1 | tail -n 1; echo "== end $r"
