. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/pap/pr/$1; I=${2:-indexed}
# beam held, detector shift only in the static step; then detector held while beam and orientation follow the rotation
dials.refine $I.expt $I.refl scan_varying=False beam.fix=all detector.fix=distance output.experiments=t.expt output.reflections=t.refl output.log=t.log > t.out 2>&1
dials.refine t.expt t.refl scan_varying=True refinement.parameterisation.auto_reduction.action=fix beam.fix=wavelength beam.force_static=False detector.fix=all crystal.unit_cell.force_static=False crystal.orientation.smoother.interval_width_degrees=${IW:-5} output.experiments=pos.expt output.reflections=pos.refl output.log=pos.log > pos.out 2>&1
dials.refine t.expt t.refl scan_varying=True refinement.parameterisation.auto_reduction.action=fix beam.fix=wavelength beam.force_static=False detector.fix=all crystal.fix=cell crystal.orientation.smoother.interval_width_degrees=${IW:-5} output.experiments=geo.expt output.reflections=geo.refl output.log=geo.log > geo.out 2>&1
python - <<P
from dxtbx.model.experiment_list import ExperimentListFactory as E; import numpy as np,re
for f in ('t','pos','geo'):
    e=E.from_json_file(f+'.expt',check_format=False)[0]; b=e.beam; s=np.array([b.get_s0_at_scan_point(i) for i in range(b.num_scan_points)]) if b.num_scan_points else np.array([b.get_s0()]); d=np.degrees(s[:,:2]/39.87); l=[x for x in open(f+'.out') if re.match(r'\|\s+0 \|\s+\d+ \|\s+[\d.]+ \|\s+[\d.]+ \|\s+[\d.]+ \|',x)]
    print('$1',f,l[-1].strip(),'beam tilt deg',d.min(0).round(2),d.max(0).round(2),'cell',np.round(e.crystal.get_unit_cell().parameters()[:3],2))
P
