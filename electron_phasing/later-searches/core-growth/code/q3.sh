cd /home/user/cg; . /home/user/pk/code/env2.sh
F="peel 64 1600 8192 total"; G="set=.7,.95,.5,150,1024 fin"; K="/home/user/pk/q7f3000.pkl /home/user/pk/sv/ref.pdb"
for k in A B; do timeout 1500 python3 -W ignore ctl.py $K $k 866 21 > e_prok_$k.txt 2>&1; done
for n in 11 12 13 14 15 16; do for N in 24 20; do t=t_${N}_$n; timeout 1200 python3 -W ignore beam5.py crambin:$t crambin $F 1 $G > e_$t.txt 2>&1; done; done
timeout 2400 python3 -W ignore beam5.py $K $F 11 $G scr > e_prokscr.txt 2>&1
echo done > q3.done
