# ax.sh dir "images" "import opts" : try the four axis directions, keep the one with best static fit
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; mkdir -p /home/user/pk/pr/$1; cd /home/user/pk/pr/$1; 
i=0; for a in 1,0,0 -1,0,0 0,1,0 0,-1,0; do i=$((i+1)); dials.import $2 $3 goniometer.axis=$a beam.probe=electron output.experiments=i$i.expt output.log=i.log > i$i.out 2>&1; done
dials.find_spots i1.expt nproc=1 d_min=2.2 d_max=35 $4 > sp.out 2>&1
for i in 1 2 3 4; do rm -f x$i.expt; timeout 60 dials.index i$i.expt strong.refl unit_cell=68,68,105,90,90,90 space_group=P43212 detector.fix=distance beam.fix=all max_lattices=1 output.experiments=x$i.expt output.reflections=x$i.refl output.log=x$i.log > x$i.out 2>&1; echo $1 ax$i "$(grep Saved sp.out | head -1)" "$(grep -A5 '% indexed' x$i.out | tail -3 | head -1)" "$(grep -A6 'RMSDs by exp' x$i.out | tail -2 | head -1)" $(grep 'Unit cell' x$i.out | tail -1); done
