#!/bin/bash
# try2.sh run gain : one linear-mode crystal, test settings
. /home/user/ed/code/env.sh; cd /home/user/ed; r=$1; [ -f fr2/$r/meta.mdoc ] || python -c "
import json; t=json.load(open('fr2/$r/meta.json'))['name'][:-4].split('_')[-1]; open('fr2/$r/meta.mdoc','w').write('RotationRate = 0.016835\nDegreesPerSecond = 0.500012\nTiltAngle = %s\nCameraLength = 961.06\n'%t)"
[ -f fr2/$r/f_0001.raw ] && python code/smv.py fr2/$r; python code/recentre.py fr2/$r; mkdir -p t2/$r; cd t2/$r
dials.import ../../fr2/$r/f_*.img geometry.goniometer.axis=0.999263,-0.0383878,0 geometry.beam.probe=electron geometry.detector.panel.trusted_range=-500,65535 geometry.detector.panel.pedestal=800 >imp 2>&1
dials.find_spots imported.expt gain=$2 d_min=1.6 d_max=25 nproc=1 min_spot_size=3 max_separation=5 2>&1 | grep Saved
dials.index imported.expt strong.refl unit_cell=41.4,18.7,22.6,90,90.5,90 space_group=P21 detector.fix=distance beam.fix=all max_lattices=1 minimum_angular_separation=5 >index.out 2>&1; grep "Unit cell" index.out | tail -1; grep -A4 "RMSDs by exp" index.out | tail -1;grep -A5 "% indexed" index.out | tail -2 ; tail -1 index.out
