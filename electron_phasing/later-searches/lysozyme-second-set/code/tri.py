import sys; from dials.array_family import flex; from dxtbx.model.experiment_list import ExperimentListFactory as E; from cctbx import sgtbx
r=sys.argv[1]; e=E.from_json_file('pr/%s/el.expt'%r,check_format=False); e[0].crystal.set_space_group(sgtbx.space_group_info('P1').group()); e.as_file('pr/%s/p1.expt'%r); flex.reflection_table.from_file('pr/%s/el.refl'%r).as_file('pr/%s/p1.refl'%r)
