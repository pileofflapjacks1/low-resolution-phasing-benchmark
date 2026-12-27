#!/bin/bash
# second (linear-mode) set: one crystal from converted frames to integrated spots; cell held at the value found from set 1
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/ed; r=$1
[ -f fr2/$r/meta.mdoc ] || python -c "
import json; t=json.load(open('fr2/$r/meta.json'))['name'][:-4].split('_')[-1]; open('fr2/$r/meta.mdoc','w').write('RotationRate = 0.033671\nDegreesPerSecond = 1.000025\nTiltAngle = %s\nCameraLength = 961.06\nSource = filename\n'%t)"
[ -f fr2/$r/f_0001.raw ] && python code/smv.py fr2/$r; python code/recentre.py fr2/$r; mkdir -p pr2/$r; cd pr2/$r
[ -s refined.expt ] || {
dials.import ../../fr2/$r/f_*.img geometry.goniometer.axis=0.999263,-0.0383878,0 geometry.beam.probe=electron geometry.detector.panel.trusted_range=-500,65535 geometry.detector.panel.pedestal=800 >imp.out 2>&1
dials.find_spots imported.expt gain=60 d_min=1.6 d_max=25 nproc=1 min_spot_size=3 max_separation=5 >sp.out 2>&1
dials.index imported.expt strong.refl unit_cell=41.4,18.7,22.6,90,90.5,90 space_group=P21 detector.fix=distance beam.fix=wavelength max_lattices=1 minimum_angular_separation=5 disable_unit_cell_volume_sanity_check=True >index.out 2>&1
[ -s indexed.expt ] || { dials.search_beam_position imported.expt strong.refl >sb.out 2>&1; [ -s optimised.expt ] && dials.index optimised.expt strong.refl unit_cell=41.4,18.7,22.6,90,90.5,90 space_group=P21 detector.fix=distance beam.fix=wavelength max_lattices=1 minimum_angular_separation=5 disable_unit_cell_volume_sanity_check=True >index2.out 2>&1; [ -s index2.out ] && cp index2.out index.out; }
[ -s indexed.expt ] || { dials.index imported.expt strong.refl unit_cell=41.4,18.7,22.6,90,90.5,90 space_group=P21 detector.fix=distance beam.fix=wavelength max_lattices=1 indexing.method=real_space_grid_search minimum_angular_separation=5 disable_unit_cell_volume_sanity_check=True >index3.out 2>&1; cp index3.out index.out; }
[ -s indexed.expt ] || { echo $r NOINDEX $(grep Saved sp.out); exit 0; }
python ../../code/fixcell.py indexed.expt fixed.expt
O="detector.fix=orientation beam.fix=wavelength crystal.fix=cell"
dials.refine fixed.expt indexed.refl scan_varying=False $O output.experiments=s.expt output.reflections=s.refl output.log=s.log >s.out 2>&1
dials.refine s.expt s.refl scan_varying=True $O beam.force_static=False crystal.orientation.smoother.interval_width_degrees=5 >ref.out 2>&1 || { cp s.expt refined.expt; cp s.refl refined.refl; echo $r static; }
}
SM=$(python -c "
from dials.array_family import flex; import numpy as np
r=flex.reflection_table.from_file('refined.refl'); r=r.select(r.get_flags(r.flags.used_in_refinement)); d=np.array(r['xyzcal.px'])[:,2]-np.array(r['xyzobs.px.value'])[:,2]; print('%.3f'%min(.35,max(.1,.197*1.48*np.median(abs(d)))))")
dials.integrate refined.expt refined.refl prediction.d_min=1.8 nproc=1 significance_filter.enable=False background.algorithm=simple output.report=None sigma_b=0.0045 sigma_m=$SM > integ.out 2>&1
echo $r sm $SM $(grep Saved sp.out) "$(grep -A5 "% indexed" index.out | tail -3|head -1)" "$(grep -A6 "RMSDs by exp" ref.out | tail -2 | head -1)" $(ls -s integrated.refl)
[ -s integrated.refl ] && { ../../code/geo2.sh $r; rm -f ../../fr2/$r/f_*.img; }
