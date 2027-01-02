cd /home/user/gr/code; . /home/user/pk/code/env2.sh; G=/home/user/gr
python3 -W ignore simtab.py $G/sim2.pkl 28 8 0.5 2; python3 -W ignore resolve.py $G/sim2.pkl $G/sim2r.pkl | grep -v ^c; python3 -W ignore prep.py $G/sim2r.pkl $G/w/sim2 | tail -1
for s in "" s; do python3 -W ignore fixbase.py $G/w/sim2$s.pkl 'I 2 3' $G/w/sim2${s}f.pkl; done
for k in 0 1; do python3 -W ignore lk.py sim2f.pkl $G/sim2.pkl.pdb $k | head -5; done
python3 -W ignore srch.py $G/w/sim2f.pkl 'I 2 3' $G/w/sim2_a.npz 71 4096
python3 -W ignore cmp4.py $G/w/sim2f.pkl $G/sim2.pkl.pdb $G/w/sim2_a.npz sig
echo FINISHED
