import sys,os; os.chdir('/home/user/pap/pr/'+sys.argv[1])
from dials.array_family import flex; import numpy as np
from dxtbx.model.experiment_list import ExperimentListFactory as E
e=E.from_json_file('geo.expt',check_format=False)[0]; print(np.round(e.crystal.get_unit_cell().parameters(),2)); c=e.crystal
U=np.array([c.get_U_at_scan_point(i) for i in range(c.num_scan_points)]).reshape(-1,3,3); print('wander',[round(float(np.degrees(np.arccos(np.clip((np.trace(U[0].T@u)-1)/2,-1,1)))),2) for u in U[::10]])
u=flex.reflection_table.from_file('geo.refl'); u=u.select(u.get_flags(u.flags.used_in_refinement)); d=np.array(u['xyzobs.px.value'])-np.array(u['xyzcal.px']); z=np.array(u['xyzcal.px'])[:,2]
for a in range(0,int(z.max())+1,15): m=(z>=a)&(z<a+15); print(a,m.sum(),d[m].mean(0).round(2),d[m].std(0).round(2))
