#!/bin/bash
# one lamella: images -> integrated spots (depositors' import settings)
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; r=$1; NP=${2:-2}; cd /home/user/pk
[ -d raw/$r ] || (cd raw; unzip -q -n ../zip/$r.zip)
mkdir -p pr/$r; cd pr/$r
[ -s strong.refl ] || { dials.import ../../raw/$r/*.mrc panel.pedestal=-17 fast_slow_beam_centre=1015,1024 goniometer.axis=1,0,0 beam.probe=electron > imp.out 2>&1; dials.find_spots imported.expt nproc=$NP d_min=2.0 d_max=40 > sp.out 2>&1; }
C="unit_cell=67.7,67.7,102.5,90,90,90 space_group=P43212"
dials.index imported.expt strong.refl $C detector.fix=distance beam.fix=wavelength max_lattices=1 > index.out 2>&1
[ -s indexed.expt ] || { dials.search_beam_position imported.expt strong.refl > sb.out 2>&1; dials.index optimised.expt strong.refl $C detector.fix=distance beam.fix=wavelength > index.out 2>&1; }
O="detector.fix=distance beam.fix=wavelength"
dials.refine indexed.expt indexed.refl scan_varying=False $O output.experiments=s.expt output.reflections=s.refl output.log=s.log > s.out 2>&1
dials.refine s.expt s.refl scan_varying=True $O crystal.unit_cell.force_static=True beam.force_static=False crystal.orientation.smoother.interval_width_degrees=5 > ref.out 2>&1
read SB SM < <(python /home/user/pk/code/sig.py . 2>sig.txt)
dials.integrate refined.expt refined.refl prediction.d_min=1.8 nproc=$NP significance_filter.enable=False background.algorithm=simple output.report=None sigma_b=$SB sigma_m=$SM > integ.out 2>&1
echo $r sb $SB sm $SM $(cat sig.txt) $(grep Saved sp.out) "| $(grep -A5 "% indexed" index.out | tail -3 | tr -s ' \n' ' ')" "| $(grep -A6 "RMSDs by exp" ref.out | tail -2 | head -1)" $(ls -s integrated.refl); dials.show integrated.expt | grep "Unit cell" 
[ -s integrated.refl ] && rm -rf /home/user/pk/raw/$r
