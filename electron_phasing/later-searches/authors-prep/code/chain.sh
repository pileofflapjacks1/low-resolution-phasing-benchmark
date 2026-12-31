A=/home/user/cg/ap
until grep -q END $A/s52.txt; do sleep 3; done
n=$(grep starts $A/s52.txt | tail -1 | awk '{print $5}'); [ "$n" -lt 4096 ] && n=4096
python3 -W ignore srch.py $A/lyssF.pkl P43212 $A/ansS51.npz 51 $n full > $A/sS51.txt 2>&1; echo END >> $A/sS51.txt
for s in 61 62; do python3 -W ignore srch.py $A/pkAF.pkl P43212 $A/ansA$s.npz $s 4096 > $A/sA$s.txt 2>&1; echo END >> $A/sA$s.txt; done
python3 -W ignore srch.py $A/pkAsF.pkl P43212 $A/ansAS61.npz 61 4096 full > $A/sAS61.txt 2>&1; echo END >> $A/sAS61.txt
