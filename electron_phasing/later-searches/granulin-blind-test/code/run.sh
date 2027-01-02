cd /home/user/gr/code; . /home/user/pk/code/env2.sh; G=/home/user/gr
while [ ! -s $G/w/realsf.pkl ]; do sleep 3; done; sleep 5; sha256sum $G/w/realf.pkl $G/w/realsf.pkl > $G/w/weights.sha
python3 -W ignore srch.py $G/w/realf.pkl 'I 2 3' $G/w/ans71.npz 71 16384 > $G/w/s71.txt 2>&1
python3 -W ignore srch.py $G/w/realf.pkl 'I 2 3' $G/w/ans72.npz 72 16384 > $G/w/s72.txt 2>&1
python3 -W ignore srch.py $G/w/realsf.pkl 'I 2 3' $G/w/ansS71.npz 71 16384 > $G/w/sS71.txt 2>&1
echo done > $G/w/done
