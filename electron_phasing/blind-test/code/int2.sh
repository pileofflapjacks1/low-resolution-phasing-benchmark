cd /home/user/pk/pr/$1; MK=""; case $1 in w*) python - <<P
import numpy as np,pickle
from dials.array_family import flex
from dxtbx.model.experiment_list import ExperimentListFactory as E
from scipy.ndimage import binary_dilation,uniform_filter
im=E.from_json_file('geo.expt')[0].imageset; a=np.median([im.get_raw_data(i)[0].as_numpy_array().astype(np.float32) for i in range(5,75,10)],0); a=uniform_filter(a,5)
b=a<0.35*np.median(a[1150:1250,:900]) ; y,x=np.mgrid[:2048,:2048]; b&=(abs(y-1015)<130)&(x<1450); b=binary_dilation(b,iterations=8); print('$1 masked',b.mean(),np.median(a[1150:1250,:900]),np.median(a[1000:1030,:800])); pickle.dump((flex.bool(np.ascontiguousarray(~b)),),open('beamstop.mask','wb'))
P
MK="lookup.mask=beamstop.mask";; esac
read SB SM < <(python -W ignore /home/user/pk/code/sig2.py . 2>sig.txt); timeout 900 dials.integrate geo.expt geo.refl prediction.d_min=2.4 nproc=1 significance_filter.enable=False background.algorithm=simple output.report=None sigma_b=$SB sigma_m=$SM $MK > integ.out 2>&1; echo $1 $SB $SM $(cat sig.txt) $(ls -s integrated.refl) $(grep -iE "sorry|error" integ.out | head -2)
