#!/bin/bash
# usage: proc.sh run [min_sep] ; full DIALS processing of one crystal, known cell only as a target
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; r=$1; mkdir -p /home/user/ed/proc/$r; cd /home/user/ed/proc/$r
A="geometry.goniometer.axis=0.999263,-0.0383878,0 geometry.beam.probe=electron geometry.detector.panel.trusted_range=-1,65535"
[ -s imported.expt ] || dials.import ../../frames/$r/f_*.img $A > import.out 2>&1
[ -s strong.refl ] || dials.find_spots imported.expt gain=30 d_min=1.3 d_max=25 nproc=1 min_spot_size=2 max_separation=5 > spots.out 2>&1
[ -s indexed.expt ] || dials.index imported.expt strong.refl unit_cell=40.96,18.65,22.52,90,90.77,90 space_group=P21 detector.fix=distance beam.fix=all max_lattices=1 minimum_angular_separation=5 > index.out 2>&1
[ -s indexed.expt ] || { echo $r NOINDEX $(grep "Saved" spots.out); exit; }
[ -s refined.expt ] || dials.refine indexed.expt indexed.refl scan_varying=True detector.fix=distance beam.fix=all crystal.unit_cell.force_static=True crystal.orientation.smoother.interval_width_degrees=5 > refine.out 2>&1
[ -s refined.expt ] || { cp indexed.expt refined.expt; cp indexed.refl refined.refl; echo "$r static"; }
[ -s integrated.refl ] || dials.integrate refined.expt refined.refl prediction.d_min=1.8 nproc=1 significance_filter.enable=False background.algorithm=simple output.report=None > integ.out 2>&1
echo $r $(grep "Saved" spots.out) $(grep "Unit cell" index.out | tail -1) $(grep -A4 "RMSDs by exp" refine.out | tail -1) $(ls -s integrated.refl)
