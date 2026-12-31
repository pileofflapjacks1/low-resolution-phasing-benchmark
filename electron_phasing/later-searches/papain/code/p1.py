import sys; from dials.array_family import flex; from dxtbx.model.experiment_list import ExperimentListFactory as E; from cctbx import sgtbx
e=E.from_json_file('m.expt',check_format=False); e[0].crystal.set_space_group(sgtbx.space_group_info('P1').group()); e.as_file('p1.expt'); flex.reflection_table.from_file('m.refl').as_file('p1.refl')
