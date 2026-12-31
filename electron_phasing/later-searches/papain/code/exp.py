"""exp.py out.pkl dirs.. : intensities + geometry at exact crossing; beam wobble folded into the orientation"""
import sys,pickle,numpy as np
from dials.array_family import flex
from dxtbx.model.experiment_list import ExperimentListFactory
def rot(ax,p): x,y,z=ax; C=np.array([[0,-z,y],[z,0,-x],[-y,x,0]]); return np.eye(3)+np.sin(p)*C+(1-np.cos(p))*C@C
def job(d):
    d,tag=(d.split(':')+[''])[:2]; e=ExperimentListFactory.from_json_file(d+'/integrated%s.expt'%tag,check_format=False)[0]; r=flex.reflection_table.from_file(d+'/integrated%s.refl'%tag); r=r.select(r.get_flags(r.flags.integrated_sum)); g=ExperimentListFactory.from_json_file(d+'/geo%s.expt'%tag,check_format=False)[0]; c=g.crystal; n=c.num_scan_points; a0=e.scan.get_array_range()[0]
    I=np.array(r['intensity.sum.value']); nf=np.array(r['num_pixels.foreground']).astype(float); nb=np.maximum(np.array(r['num_pixels.background_used']).astype(float),5); bgv=nf*np.array(r['background.mse'])*(1+nf/nb); G=float(g0) if (g0:=__import__("os").environ.get("GAIN")) else 60.; V=G*np.clip(I,0,None)+bgv; I=I/(G if G<60 else 1); V=V/(G if G<60 else 1)**2
    h=np.array(r['miller_index']); fr=np.array(r['xyzcal.px'])[:,2]-a0; phi=np.array(r['xyzcal.mm'])[:,2]; ax=np.array(e.goniometer.get_rotation_axis()); st,w=e.scan.get_oscillation(); N=e.scan.get_num_images()
    As=np.array([c.get_A_at_scan_point(i) for i in range(n)]).reshape(-1,3,3); b=g.beam; s0=np.array([b.get_s0_at_scan_point(i) for i in range(b.num_scan_points)]) if b.num_scan_points else np.array(b.get_s0())[None].repeat(len(As),0); m=s0.mean(0); m*=np.linalg.norm(s0[0])/np.linalg.norm(m)
    for i in range(len(As)):
        v=np.cross(s0[i],m)/(m@m); a=np.linalg.norm(v); T=rot(v/a,np.arcsin(a)) if a>1e-12 else np.eye(3); R=rot(ax,np.radians(st+i*w)); As[i]=R.T@T@R@As[i]
    k=np.linalg.norm(m); f=np.clip(fr,0,len(As)-1).astype(int); q0=np.einsum('nij,nj->ni',As[f],h.astype(float)); S0=np.zeros(len(h)); par=(q0@ax)[:,None]*ax; per=q0-par; cr=np.cross(ax,per); x=phi.copy()
    for t in range(4):
        q=par+per*np.cos(x)[:,None]+cr*np.sin(x)[:,None]; S=(k*k-((m+q)**2).sum(1))/(2*k); D=-((m+q)*np.cross(ax,q)).sum(1)/k
        if t==0: S0=S.copy()
        x=np.where(abs(D)>.01,x-np.clip(S/np.where(abs(D)>.01,D,1),-.01,.01),x)
    ok=(np.array(r['partiality'])>.9)&(abs(D)>.015)&(fr>1.5)&(fr<N-1.5)&(V>0); res=np.linalg.norm(q0,axis=1)
    print(d,tag,len(I),'kept',ok.sum(),'S before %.1e'%np.median(abs(S0)),'I/s by shell',[round(float(np.median((I/np.sqrt(V))[ok&(res>a)&(res<=b_)])),1) for a,b_ in ((0,.2),(.2,.3333),(.3333,.4),(.4,.5))],'cell',np.round(c.get_unit_cell().parameters()[:3],2),flush=True)
    return dict(run=d.split('/')[-1]+tag,h=h[ok],I=I[ok],V=V[ok],bgv=bgv[ok],phi=x[ok],frame=fr[ok],A=As[f][ok],axis=ax,s0=m,cell=c.get_unit_cell().parameters(),q=res[ok],D=D[ok],sig_m=e.profile.sigma_m() if e.profile else .2)
pickle.dump([job(d) for d in sys.argv[2:]],open(sys.argv[1],'wb'))
