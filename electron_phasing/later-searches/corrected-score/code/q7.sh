while [ ! -f /home/user/sc/w/q6.done ]; do sleep 5; done; . /home/user/pk/code/env2.sh; cd /home/user/sc; W=/home/user/sc/w
python3 -W ignore srchG.py $W/f0.15_a.pkl x 'I 2 3' $W/A_f015_S91.npz 91 4096 scr ws=$W/f0.15s.pkl > $W/A_f015_S91.txt 2>&1; echo done > w/q7.done
