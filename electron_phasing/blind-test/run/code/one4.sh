. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/ly; n=$1; [ -f pr/$n/m.expt ] || exit; rm -f pr/$n/{q?,geo,t,pos,a?}.*
R(){ dials.refine $1.expt $1.refl scan_varying=False beam.fix=all detector.fix=distance $3 output.experiments=$2.expt output.reflections=$2.refl output.log=q.log > $2.out 2>&1; }
(python code/el2.py $n; cd pr/$n; R e0 q0 crystal.fix=cell; for i in 1 2; do python ../../code/asg.py $n q$((i-1)).expt a$i; R a$i q$i crystal.fix=cell; done; python ../../code/asg.py $n q2.expt a3
python - <<P
from dxtbx.model.experiment_list import ExperimentListFactory as E; from cctbx import sgtbx
e=E.from_json_file('a3.expt',check_format=False); e[0].crystal.set_space_group(sgtbx.space_group_info('P1').group()); e.as_file('a3.expt')
P
R a3 q3; python ../../code/asg.py $n q3.expt a4 ) 2>&1 | grep assigned > pr/$n/c.txt; bash code/geo3.sh $n a4 2>/dev/null | grep -E " (t|geo) " > pr/$n/g.txt; echo "$(cut -d' ' -f2- pr/$n/c.txt | tr '\n' ' ') | $(tail -1 pr/$n/g.txt | cut -c1-190)"
