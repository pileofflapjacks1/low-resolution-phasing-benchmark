# one.sh run : weights and strength from a single crystal (diagnostic, after the headline was seen)
cd /home/user/pap; . /home/user/pk/code/env2.sh; export CELL=42.56,49.61,101.75 NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -c "
import pickle; L=pickle.load(open('L2.pkl','rb')); k=int('$1'[1:])-1; pickle.dump([L[k]],open('one_$1.pkl','wb'))"
python3 -W ignore code/prepL.py one_$1.pkl w1_$1.pkl 3.0 1400 all > w1_$1.log 2>&1; python3 -W ignore code/g2.py $PWD/w1_$1.pkl@$PWD/placed12.pdb > z1_$1.log 2>&1; rm -f w1_$1.pkl one_$1.pkl
