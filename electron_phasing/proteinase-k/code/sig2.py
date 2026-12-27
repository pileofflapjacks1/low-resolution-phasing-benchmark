import sys,numpy as np
from dxtbx.model.experiment_list import ExperimentListFactory as E; p=E.from_json_file(sys.argv[1]+'/geo.expt',check_format=False)[0].detector[0]; PX=p.get_pixel_size()[0]; DD=p.get_distance()
from dials.array_family import flex
r=flex.reflection_table.from_file((sys.argv[1]+'/strong.refl' if __import__('os').path.exists(sys.argv[1]+'/strong.refl') else '/home/user/pk/pr/lam11/strong.refl')); sb=r['shoebox']; q=np.array(r['intensity.sum.value']); idx=np.argsort(-q)[len(sb)//8:max(len(sb)*3//4,1)][:5000:2]; vx=[];nz=[]
for i in idx:
    s=sb[int(i)]; d=s.data.as_numpy_array().astype(float); m=(s.mask.as_numpy_array()&5)==5; d=np.where(m,d-np.min(d[m]) if m.any() else 0,0); w=d.sum()
    if w<=0: continue
    z,y,x=np.mgrid[tuple(slice(0,n) for n in d.shape)]; mx=(d*x).sum()/w;my=(d*y).sum()/w; vx.append(((d*((x-mx)**2+(y-my)**2)).sum()/w/2)**.5); nz.append(((d*(z-(d*z).sum()/w)**2).sum()/w)**.5)
sp=np.median(vx); t=flex.reflection_table.from_file(sys.argv[1]+'/geo.refl'); t=t.select(t.get_flags(t.flags.used_in_refinement)); dz=np.array(t['xyzcal.px'])[:,2]-np.array(t['xyzobs.px.value'])[:,2]
sb_=np.degrees((sp+.4)*PX/DD); sm=min(.4,max(.06,.64*.25*np.median(nz))); print('%.5f %.3f'%(sb_,sm)); print('spot sigma px %.2f, spot sigma in rotation %.2f frames, sigma of angle residual %.2f frames'%(sp,np.mean(nz),1.48*np.median(abs(dz))),file=sys.stderr)
