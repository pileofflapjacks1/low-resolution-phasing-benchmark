cd /home/user/cg; . /home/user/pk/code/env2.sh
for s in lys pap pkA pkB2; do python3 -W ignore auk.py $s ap/$s 2>&1 | grep -v "local crossing" > ap/$s.log; done; echo done > ap/done
