. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/pk/pr/$1; read SB SM < <(python /home/user/pk/code/sig.py . 2>sig.txt)
dials.integrate refined.expt refined.refl prediction.d_min=1.8 nproc=2 significance_filter.enable=False background.algorithm=simple output.report=None sigma_b=$SB sigma_m=$SM > integ.out 2>&1; echo $1 $SB $SM $(cat sig.txt); ls -s integrated.refl
