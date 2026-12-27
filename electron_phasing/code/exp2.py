"""exp2.py out.pkl dirs.. : second set export. Intensities from integration, geometry from the restrained-cell refinement (geo.expt), beam wobble folded into the orientation."""
import sys,pickle,numpy as np
from dials.array_family import flex
from dxtbx.model.experiment_list import ExperimentListFactory
sys.path.insert(0,'/home/user/ed/code')
def rot(ax,p): x,y,z=ax; C=np.array([[0,-z,y],[z,0,-x],[-y,x,0]]); return np.eye(3)+np.sin(p)*C+(1-np.cos(p))*C@C
out=[]
for d in sys.argv[2:]:
    e=ExperimentListFactory.from_json_file(d+'/geo.expt',check_format=False)[0]; r=flex.reflection_table.from_file(d+'/integrated.refl'); r=r.select(r.get_flags(r.flags.integrated_sum)); c=e.crystal; n=c.num_scan_points
    I=np.array(r['intensity.sum.value']); nf=np.array(r['num_pixels.foreground']).astype(float); nb=np.maximum(np.array(r['num_pixels.background_used']).astype(float),5); V=(115*np.clip(I,0,None)+nf*np.array(r['background.mse'])*(1+nf/nb))/55.
    h=np.array(r['miller_index']); fr=np.array(r['xyzcal.px'])[:,2]; phi=np.array(r['xyzcal.mm'])[:,2]; ax=np.array(e.goniometer.get_rotation_axis()); st,w=e.scan.get_oscillation()
    As=np.array([c.get_A_at_scan_point(i) for i in range(n)]).reshape(-1,3,3) if n else np.array(c.get_A()).reshape(1,3,3).repeat(296,0); b=e.beam; s0=np.array([b.get_s0_at_scan_point(i) for i in range(b.num_scan_points)]) if b.num_scan_points else np.array(b.get_s0())[None].repeat(len(As),0); m=s0.mean(0); m*=np.linalg.norm(s0[0])/np.linalg.norm(m)
    for i in range(len(As)):
        v=np.cross(s0[i],m)/(m@m); a=np.linalg.norm(v); T=rot(v/a,np.arcsin(a)) if a>1e-12 else np.eye(3); R=rot(ax,np.radians(st+i*w)); As[i]=R.T@T@R@As[i]
    k=np.linalg.norm(m); f=np.clip(fr,0,len(As)-1).astype(int); S0=np.zeros(len(h)); DD=np.zeros(len(h))
    for j in range(len(h)):
        q0=As[f[j]]@h[j]; p=phi[j]
        for t in range(3):
            q=rot(ax,p)@q0; S=(k*k-((m+q)**2).sum())/(2*k); D=-(m+q)@np.cross(ax,q)/k
            if t==0: S0[j]=S
            DD[j]=D
            if abs(D)<.01: break
            p-=np.clip(S/D,-.01,.01)
        phi[j]=p
    part=np.where(abs(DD)<.015,0.,np.array(r['partiality']));   # near the spindle: no usable crossing
    ok=r.get_flags(r.flags.integrated_prf)
    out.append(dict(run='L'+d.split('/')[-1],h=h,I=I,V=V,Ip=I,Vp=V,prf=np.array(ok),phi=phi,frame=fr,part=part,A=As,axis=ax,s0=m,osc=(st,w),cell=c.get_unit_cell().parameters(),sig_m=e.profile.sigma_m() if e.profile else .12)); print(d,len(I),'S before %.1e'%np.median(abs(S0)),'I/s %.1f'%np.median(I/np.sqrt(V*55)))
pickle.dump(out,open(sys.argv[1],'wb'))
