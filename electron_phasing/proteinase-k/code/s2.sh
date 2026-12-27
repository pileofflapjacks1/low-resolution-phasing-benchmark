# s2.sh name "images" "import opts" "spot opts" "index opts" axis: import, find spots, index
. /home/user/ed/code/env.sh; export OMP_NUM_THREADS=1; mkdir -p /home/user/pk/pr/$1; cd /home/user/pk/pr/$1
dials.import $2 $3 goniometer.axis=$6 beam.probe=electron output.experiments=im.expt output.log=i.log > im.out 2>&1
dials.find_spots im.expt nproc=1 d_min=2.2 d_max=35 $4 > sp.out 2>&1
for v in a b; do [ $v = a ] && o="$5" || o="$5 image_range=20,60"
rm -f $v.expt; timeout 80 dials.index im.expt strong.refl unit_cell=67,67,105,90,90,90 space_group=P43212 detector.fix=distance beam.fix=all max_lattices=1 joint_indexing=False output.experiments=$v.expt output.reflections=$v.refl output.log=$v.log $o > $v.out 2>&1; echo $1 $v "$(grep Saved sp.out | head -1)" "$(grep -A5 '% indexed' $v.out | tail -3 | head -1)" "$(grep -A6 'RMSDs by exp' $v.out | tail -2 | head -1)" $(grep 'Unit cell' $v.out | tail -1) $(tail -1 $v.out | cut -c1-100); done
