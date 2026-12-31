# int3.sh name : integrate with the frozen box rule
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/pap/pr/$1
read SB SM < <(python -W ignore /home/user/pap/code/sig3.py . 2>sig.txt); timeout 900 dials.integrate geo.expt geo.refl prediction.d_min=2.2 nproc=${2:-2} significance_filter.enable=False background.algorithm=simple output.report=None sigma_b=$SB sigma_m=$SM lookup.mask=/home/user/pap/bs_$1.mask > integ.out 2>&1; echo $1 $SB $SM $(cat sig.txt) $(ls -s integrated.refl) $(grep -iE "sorry|error" integ.out | head -2)
