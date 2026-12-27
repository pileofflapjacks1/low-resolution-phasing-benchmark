"""write per-crystal DIALS files in one common indexing, variance on the true-count scale"""
import sys,json,os
from dials.array_family import flex
from dxtbx.model.experiment_list import ExperimentListFactory
from cctbx import sgtbx
flip=json.load(open('/home/user/ed/flip.json')); op=sgtbx.change_of_basis_op('h,-k,-l') if 0 else sgtbx.change_of_basis_op('x,-y,-z')
for r,s in flip.items():
    e=ExperimentListFactory.from_json_file('/home/user/ed/proc/%s/integrated.expt'%r,check_format=False); t=flex.reflection_table.from_file('/home/user/ed/proc/%s/integrated.refl'%r); d='/home/user/ed/re/'+r; os.makedirs(d,exist_ok=True)
    t['intensity.sum.variance']=t['intensity.sum.variance']*55.
    if s<0:
        h=t['miller_index']; a=h.as_vec3_double(); x,y,z=a.parts(); t['miller_index']=flex.miller_index(x.iround(),(-y).iround(),(-z).iround()); e[0].crystal=e[0].crystal.change_basis(op)
    e.as_file(d+'/integrated.expt'); t.as_msgpack_file(d+'/integrated.refl')
    # check prediction: |s0+R A h| = |s0|
    import numpy as np; c=e[0].crystal; from scitbx import matrix
    i=len(t)//2; h=matrix.col(t['miller_index'][i]); n=c.num_scan_points; A=matrix.sqr(c.get_A_at_scan_point(int(t['xyzcal.px'][i][2])) if n else c.get_A()); q=matrix.col(e[0].goniometer.get_rotation_axis()).axis_and_angle_as_r3_rotation_matrix(t['xyzcal.mm'][i][2])*A*h; s0=matrix.col(e[0].beam.get_s0()); print(r,s,'%.1e'%((s0+q).length()-s0.length()),end='; ')
