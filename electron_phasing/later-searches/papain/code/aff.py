"""aff.py run [ratio angle_deg D] : static refinement with tetragonal cell, then affine residual of spot positions (detector distortion)"""
import sys,os,numpy as np,subprocess
from dials.array_family import flex; from dxtbx.model.experiment_list import ExperimentListFactory as E
r=sys.argv[1]; os.chdir('/home/user/pap/pr/'+r); e=E.from_json_file('m.expt',check_format=False); t=flex.reflection_table.from_file('m.refl'); p=e[0].detector[0]
bc=np.array(p.get_beam_centre_px(e[0].beam.get_s0())); D=1245.; M=np.eye(2)*.016
for k in range(5):
    fx=np.array([M[0,0],M[1,0]]); sl=np.array([M[0,1],M[1,1]])   # mm per px along fast / slow (y down)
    # general affine cannot be held by pixel sizes alone: use panel axes (nearly orthogonal)
    px,py=np.linalg.norm(fx),np.linalg.norm(sl); f=fx/px; s=sl/py; s=s-f*(f@s); s/=np.linalg.norm(s); o=-(fx*bc[0]+sl*bc[1])
    p=e[0].detector[0]; p.set_pixel_size((px,py)); p.set_frame((f[0],-f[1],0),(s[0],-s[1],0),(o[0],-o[1],-D)); t.centroid_px_to_mm(e); e.as_file('c0.expt'); t.as_file('c0.refl')
    subprocess.run('dials.refine c0.expt c0.refl scan_varying=%s beam.fix=all detector.fix=all crystal.unit_cell.force_static=True crystal.orientation.smoother.interval_width_degrees=8 output.experiments=c1.expt output.reflections=c1.refl > cal.out 2>&1'%(k>0),shell=True)
    e2=E.from_json_file('c1.expt',check_format=False); u=flex.reflection_table.from_file('c1.refl'); u=u.select(u.get_flags(u.flags.used_in_refinement)); o_=np.array(u['xyzobs.px.value']); c_=np.array(u['xyzcal.px']); d=o_[:,:2]-c_[:,:2]
    X=np.c_[c_[:,:2]-bc,np.ones(len(d))]; A=np.linalg.lstsq(X,d,rcond=None)[0]; rs=d-X@A
    print(r,k,len(d),'rms',np.sqrt((d**2).mean(0)).round(2),'after affine',np.sqrt((rs**2).mean(0)).round(2),'phi rms fr',(o_[:,2]-c_[:,2]).std().round(3),'aff x1e4',(A[:2].T.ravel()*1e4).round(1),'shift',A[2].round(2),'cell',np.round(e2[0].crystal.get_unit_cell().parameters()[:3],2),flush=True)
    M=M@np.linalg.inv(np.eye(2)+A[:2].T); bc=bc+A[2]; e=E.from_json_file('m.expt',check_format=False); 
    e[0].crystal.set_A(e2[0].crystal.get_A()) if k==0 else None
np.save('aff.npy',np.r_[M.ravel(),bc])
