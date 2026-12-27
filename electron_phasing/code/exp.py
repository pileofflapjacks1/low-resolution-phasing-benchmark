import sys,glob,pickle,numpy as np
from dials.array_family import flex
from dxtbx.model.experiment_list import ExperimentListFactory
out=[]; LIN='pr2' in sys.argv[2]
for d in sys.argv[2:]:
    e=ExperimentListFactory.from_json_file(d+'/integrated.expt',check_format=False)[0]; r=flex.reflection_table.from_file(d+'/integrated.refl')
    ok=r.get_flags(r.flags.integrated_sum); r=r.select(ok); p=r.get_flags(r.flags.integrated_prf)
    I=np.array(r['intensity.sum.value']);V=np.array(r['intensity.sum.variance'])
    if LIN: nf=np.array(r['num_pixels.foreground']).astype(float); nb=np.maximum(np.array(r['num_pixels.background_used']).astype(float),5); V=(115*np.clip(I,0,None)+nf*np.array(r['background.mse'])*(1+nf/nb))/55.   # detector noise from each spot's own box
    prf='intensity.prf.value' in r
    Ip=np.array(r['intensity.prf.value']) if prf else I*0; Vp=np.array(r['intensity.prf.variance']) if prf else V*0
    h=np.array(r['miller_index']); xyz=np.array(r['xyzcal.mm']); fr=np.array(r['xyzcal.px'])[:,2]; part=np.array(r['partiality']); q=np.array(r['qe']) if 'qe' in r else 1
    c=e.crystal; n=c.num_scan_points; As=np.array([c.get_A_at_scan_point(i) for i in range(n)]) if n else np.array([c.get_A()]*2)
    ax=np.array(e.goniometer.get_rotation_axis()); s0=np.array(e.beam.get_s0()); S=np.array(e.goniometer.get_setting_rotation()).reshape(3,3)
    out.append(dict(run=d.split('/')[-1],h=h,I=I,V=V,Ip=Ip,Vp=Vp,prf=np.array(p),phi=xyz[:,2],frame=fr,part=part,A=As,axis=ax,s0=s0,osc=e.scan.get_oscillation(),cell=c.get_unit_cell().parameters(),sig_m=getattr(e.profile,'sigma_m',lambda:0)() if e.profile else 0))
    s=I/np.sqrt(V+1e-9); print(d,len(I),'prf',p.count(True),'I/s',np.median(s).round(2),'part',np.percentile(part,[5,50]).round(2),np.round(out[-1]['cell'],2),'sig_m',round(out[-1]['sig_m'],3),n)
pickle.dump(out,open(sys.argv[1],'wb'))
