. /home/user/pk/code/env2.sh; cd /home/user/sc; W=/home/user/sc/w; rm -f $W/h1*.done
python3 -W ignore aukb.py pkB1 $W/pkB1 > $W/pkB1.log 2>&1; for s in "" s; do python3 -W ignore /home/user/cg/fixbase.py $W/pkB1$s.pkl P43212 $W/pkB1${s}F.pkl >> $W/pkB1.log 2>&1; done; echo d > $W/h1p.done
for s in 91 92; do python3 -W ignore srchG.py $W/pkB1_a.pkl $W/pkB1F.pkl P43212 $W/A_pkB1_$s.npz $s 4096 > $W/A_pkB1_$s.txt 2>&1; done; echo d > $W/h1r.done
python3 -W ignore srchG.py $W/pkB1_a.pkl x P43212 $W/A_pkB1_S91.npz 91 4096 scr ws=$W/pkB1sF.pkl > $W/A_pkB1_S91.txt 2>&1; echo d > $W/h1s.done
