. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; cd /home/user/pk/pr/$1
for v in "fixcell crystal.fix=cell detector.fix=distance beam.force_static=False" "fixbeam detector.fix=distance beam.force_static=True crystal.unit_cell.force_static=True" "fixall crystal.fix=cell detector.fix=all beam.force_static=False"; do set -- $v; t=$1; shift
dials.refine s.expt s.refl scan_varying=True beam.fix=wavelength $* crystal.orientation.smoother.interval_width_degrees=5 output.experiments=$t.expt output.reflections=$t.refl output.log=$t.log > $t.out 2>&1
echo $PWD $t "$(grep -A6 "RMSDs by exp" $t.out | tail -2 | head -1)" $(dials.show $t.expt | grep "Unit cell" | tail -1) dist $(dials.show $t.expt | grep "distance:" | head -1); done
