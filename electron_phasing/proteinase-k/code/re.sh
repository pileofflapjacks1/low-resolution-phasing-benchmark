. /home/user/ed/code/env.sh; cd /home/user/pk/pr/$1; O="detector.fix=distance beam.fix=wavelength"
dials.refine $2.expt $2.refl scan_varying=False $O output.experiments=s.expt output.reflections=s.refl output.log=s.log > s.out 2>&1
dials.refine s.expt s.refl scan_varying=True $O crystal.unit_cell.force_static=True beam.force_static=False crystal.orientation.smoother.interval_width_degrees=5 > ref.out 2>&1
echo $1 "$(grep -A6 "RMSDs by exp" ref.out | tail -2 | head -1)" $(grep "Unit cell" s.log | tail -1)
