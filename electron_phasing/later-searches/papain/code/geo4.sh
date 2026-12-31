# geo4.sh run : static refinement, cut to frames that carry spots (>=8 fitted spots per 6 frames), then orientation following the rotation
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/pap/pr/$1; I=${2:-p1}; rm -f t.* pos.* geo.* ts.*
dials.refine $I.expt $I.refl scan_varying=False beam.fix=all detector.fix=distance output.experiments=t.expt output.reflections=t.refl output.log=t.log > t.out 2>&1
R=$(python - <<P
from dials.array_family import flex; import numpy as np
from dxtbx.model.experiment_list import ExperimentListFactory as E
N=E.from_json_file('t.expt',check_format=False)[0].scan.get_num_images(); u=flex.reflection_table.from_file('t.refl'); u=u.select(u.get_flags(u.flags.used_in_refinement)); z=np.array(u['xyzobs.px.value'])[:,2]; c=np.histogram(z,np.arange(0,N+6,6))[0]; g=np.where(c>=8)[0]; print('%d,%d'%(g[0]*6+1,min(N,(g[-1]+1)*6)))
P
); dials.slice_sequence t.expt t.refl image_range=$R output.experiments_filename=ts.expt output.reflections_filename=ts.refl > ts.out 2>&1
S="scan_varying=True refinement.parameterisation.auto_reduction.action=fix beam.fix=wavelength beam.force_static=False detector.fix=all crystal.orientation.smoother.interval_width_degrees=${IW:-8}"
dials.refine ts.expt ts.refl $S crystal.fix=cell output.experiments=geo.expt output.reflections=geo.refl output.log=geo.log > geo.out 2>&1
python - <<P
from dxtbx.model.experiment_list import ExperimentListFactory as E; import numpy as np,re
for f in ('t','geo'):
    e=E.from_json_file(f+'.expt',check_format=False)[0]; l=[x for x in open(f+'.out') if re.match(r'\|\s+0 \|\s+\d+ \|\s+[\d.]+ \|\s+[\d.]+ \|\s+[\d.]+ \|',x)]
    print('$1',f,'frames $R',l[-1].strip(),'cell',np.round(e.crystal.get_unit_cell().parameters(),2))
P
