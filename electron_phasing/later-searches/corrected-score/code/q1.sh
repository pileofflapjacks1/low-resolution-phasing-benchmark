. /home/user/pk/code/env2.sh; cd /home/user/sc; W=/home/user/sc/w; g=/home/user/gr
r(){ python3 -W ignore rank.py "$@" > w/rank_$1.txt 2>&1; }
r lysozyme $W/lys_a.pkl $W/lysF.pkl /home/user/ly/placedS.pdb P43212
r sim4 $g/w/sim4_a.pkl $g/w/sim4f.pkl $g/sim4.pkl.pdb 'I 2 3' 0 0
while [ ! -f $W/pkB2F.pkl ]; do sleep 3; done; sleep 5; r pkB2 $W/pkB2_a.pkl $W/pkB2F.pkl /home/user/feas/7skx.pdb P43212
while [ ! -f $W/papF.pkl ]; do sleep 3; done; sleep 5; r papain $W/pap_a.pkl $W/papF.pkl /home/user/pap/placed12.pdb P212121
while [ ! -f $W/pkAF.pkl ]; do sleep 3; done; sleep 5; r pkA $W/pkA_a.pkl $W/pkAF.pkl /home/user/feas/7skx.pdb P43212
echo done > w/q1.done
