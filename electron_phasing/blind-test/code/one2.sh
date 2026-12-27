cd /home/user/pk; python code/cal.py $1 $2 | tail -1 >/dev/null; python code/tri.py $1; bash code/geo3.sh $1 p1 | grep -E " (t|geo) |rror"
