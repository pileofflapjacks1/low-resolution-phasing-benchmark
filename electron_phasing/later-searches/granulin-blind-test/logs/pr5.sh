cd /home/user/gr/code; . /home/user/pk/code/env2.sh; G=/home/user/gr
python3 -W ignore simtab.py $G/sim4.pkl 45 10 0.2 4; python3 -W ignore resolve.py $G/sim4.pkl $G/sim4r.pkl | grep -v ^c; python3 -W ignore prep.py $G/sim4r.pkl $G/w/sim4 | tail -1
for s in "" s; do python3 -W ignore fixbase.py $G/w/sim4$s.pkl 'I 2 3' $G/w/sim4${s}f.pkl; done
for k in 0 1; do python3 -W ignore lk.py sim4f.pkl $G/sim4.pkl.pdb $k | head -5; done
python3 -W ignore srch.py $G/w/sim4f.pkl 'I 2 3' $G/w/sim4_a.npz 71 4096
python3 -W ignore cmp4.py $G/w/sim4f.pkl $G/sim4.pkl.pdb $G/w/sim4_a.npz sig
echo FINISHED
