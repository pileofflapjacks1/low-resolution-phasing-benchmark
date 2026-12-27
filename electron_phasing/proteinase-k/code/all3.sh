. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/pk; s=indexed; [ $1 = lam09 ] && s=ml
python code/ell.py $1 0.0063 -0.0033 $s; bash code/geo3.sh $1 el | grep -E " geo"
cd pr/$1; python - <<P
from dials.array_family import flex; from dxtbx.model.experiment_list import ExperimentListFactory as E
P
read SB SM < <(python /home/user/pk/code/sig.py . 2>sig.txt); dials.integrate geo.expt geo.refl prediction.d_min=2.4 nproc=2 significance_filter.enable=False background.algorithm=simple output.report=None sigma_b=$SB sigma_m=$SM > integ.out 2>&1; echo $1 $SB $SM $(cat sig.txt) $(ls -s integrated.refl)
