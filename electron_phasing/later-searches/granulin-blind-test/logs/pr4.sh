cd /home/user/gr/code; . /home/user/pk/code/env2.sh; G=/home/user/gr
python3 -W ignore simstrong.py $G/sim3.pkl 28 8 0.5 3; python3 -W ignore resolve.py $G/sim3.pkl $G/sim3r.pkl | grep -v ^c; python3 -W ignore prep.py $G/sim3r.pkl $G/w/sim3 | tail -1
for s in "" s; do python3 -W ignore fixbase.py $G/w/sim3$s.pkl 'I 2 3' $G/w/sim3${s}f.pkl; done
for k in 0 1; do python3 -W ignore lk.py sim3f.pkl $G/sim3.pkl.pdb $k | head -5; done
python3 -W ignore srch.py $G/w/sim3f.pkl 'I 2 3' $G/w/sim3_a.npz 71 4096
python3 -W ignore cmp4.py $G/w/sim3f.pkl $G/sim3.pkl.pdb $G/w/sim3_a.npz sig
echo FINISHED
