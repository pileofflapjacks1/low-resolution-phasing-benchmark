"""cal.py run src : distance + elliptical pixel size from holding the cell at 68.1,68.1,104; writes el.expt/el.refl"""
import sys,os,numpy as np,subprocess
from dials.array_family import flex; from dxtbx.model.experiment_list import ExperimentListFactory as E; from cctbx import uctbx
r,src=sys.argv[1:3]; C=np.array([78.5,78.5,37.8]); os.chdir('/home/user/ly/pr/'+r)
e=E.from_json_file(src+'.expt',check_format=False); t=flex.reflection_table.from_file(src+'.refl')
def setdet(e,ax,ay,D):
    p=e[0].detector[0]; cx,cy=p.get_beam_centre_px(e[0].beam.get_s0()); p.set_pixel_size((ax,ay)); p.set_frame((1,0,0),(0,-1,0),(-cx*ax,cy*ay,-D))
q=e[0].detector[0]; D=q.get_distance(); cell=np.array(e[0].crystal.get_unit_cell().parameters()[:3]); D*=(np.prod(C)/np.prod(cell))**(1/3)
px=q.get_pixel_size()[0]; ax=ay=px; e[0].crystal.set_unit_cell(uctbx.unit_cell(tuple(C)+(90,90,90))) if hasattr(e[0].crystal,'set_unit_cell') else None
from scitbx import matrix
A0=np.array(e[0].crystal.get_U()).reshape(3,3); B=np.array(uctbx.unit_cell(tuple(C)+(90,90,90)).fractionalization_matrix()).reshape(3,3).T
e[0].crystal.set_A(tuple((A0@B).ravel()))
for k in range(6):
    setdet(e,ax,ay,D); t.centroid_px_to_mm(e); e.as_file('c0.expt'); t.as_file('c0.refl')
    subprocess.run('dials.refine c0.expt c0.refl scan_varying=False beam.fix=all detector.fix=distance crystal.fix=cell output.experiments=c1.expt output.reflections=c1.refl > cal.out 2>&1',shell=True)
    e=E.from_json_file('c1.expt',check_format=False); u=flex.reflection_table.from_file('c1.refl'); u=u.select(u.get_flags(u.flags.used_in_refinement)); o=np.array(u['xyzobs.px.value'])[:,:2]; c=np.array(u['xyzcal.px'])[:,:2]; bc=np.array(e[0].detector[0].get_beam_centre_px(e[0].beam.get_s0()))
    X=np.c_[c-bc,np.ones(len(c))]; M=np.linalg.lstsq(X,o-c,rcond=None)[0]; res=o-c-X@M
    print(r,k,'D %.1f'%D,'n',len(u),'rms px %.2f %.2f -> affine %.2f %.2f'%(*np.sqrt(((o-c)**2).mean(0)),*np.sqrt((res**2).mean(0))),'aff x1e4',np.round(M[:2].T.ravel()*1e4,1),'ax/ay %.4f'%(ax/ay)) if k in(0,5) else 0
    # observed stretched by (1+Mxx): pixel smaller
    ax*=1-M[0,0]; ay*=1-M[1,1]; g=(ax*ay)**.5/px; ax/=g; ay/=g; D/=g
setdet(e,ax,ay,D); t.centroid_px_to_mm(e); e.as_file('el.expt'); t.as_file('el.refl')
