#!/bin/bash
# re-refine geometry only, cell held at the known value (no images needed)
. /home/user/ed/code/env.sh; cd /home/user/ed/pr2/$1; T=/home/user/ed/code/tie.phil; O="detector.fix=distance beam.fix=wavelength"
python ../../code/fixcell.py indexed.expt fixed.expt
dials.refine fixed.expt indexed.refl $T scan_varying=False $O output.experiments=gs.expt output.reflections=gs.refl output.log=gs.log >gs.out 2>&1
dials.refine gs.expt gs.refl scan_varying=True $O crystal.unit_cell.force_static=True beam.force_static=False crystal.orientation.smoother.interval_width_degrees=5 output.experiments=geo.expt output.reflections=geo.refl output.log=geo.log >geo.out 2>&1
echo $1 "$(grep -A6 "RMSDs by exp" gs.out | tail -2 | head -1)" "$(grep -A6 "RMSDs by exp" geo.out | tail -2 | head -1)" $(python -c "
from dxtbx.model.experiment_list import ExperimentListFactory as E
e=E.from_json_file('geo.expt',check_format=False)[0]; print([round(x,2) for x in e.crystal.get_unit_cell().parameters()],round(e.detector[0].get_distance(),1),'scan points',e.crystal.num_scan_points)")
