while [ ! -f /home/user/sc/w/q5.done ]; do sleep 5; done; . /home/user/pk/code/env2.sh; cd /home/user/sc; W=/home/user/sc/w
python3 -W ignore srchG.py $W/pkB2_a.pkl x P43212 $W/A_pkB2_S91.npz 91 4096 scr ws=$W/pkB2sF.pkl > $W/A_pkB2_S91.txt 2>&1
python3 -W ignore srchG.py $W/pkB2_a.pkl $W/pkB2F.pkl P43212 $W/A_pkB2_92.npz 92 4096 > $W/A_pkB2_92.txt 2>&1
echo done > w/q6.done
