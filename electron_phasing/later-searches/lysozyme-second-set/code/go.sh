# go.sh name [cx cy] : import, spots, index
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; n=$1; mkdir -p /home/user/ly/pr/$n; cd /home/user/ly/pr/$n; BC=${2:-1042,1031}
dials.import /home/user/ly/img/$n/${n}_*.img goniometer.axis=-0.9993,0.0373,0 beam.probe=electron slow_fast_beam_centre=$BC distance=1245 geometry.detector.panel.trusted_range=-1,65534 output.experiments=im.expt > im.out 2>&1
dials.find_spots im.expt nproc=2 d_min=1.9 d_max=30 min_spot_size=4 gain=20 lookup.mask=/home/user/ly/bs_$1.mask output.reflections=strong.refl > sp.out 2>&1; grep Saved sp.out
timeout 100 dials.index im.expt strong.refl unit_cell=78,78,38,90,90,90 space_group=P43212 detector.fix=distance beam.fix=all max_lattices=1 output.experiments=m.expt output.reflections=m.refl > m.out 2>&1; echo $n "$(grep -A5 '% indexed' m.out | tail -3 | head -1 | tr -d ' ')" "$(grep -A6 'RMSDs by exp' m.out | tail -2 | head -1 | tr -d ' ')" $(grep 'Unit cell' m.out | tail -1 | cut -c1-60) "$(tail -1 m.out)"
