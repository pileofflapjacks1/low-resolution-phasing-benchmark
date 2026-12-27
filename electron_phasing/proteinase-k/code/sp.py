import sys,pickle,numpy as np
from dials.array_family import flex
out={}
for r in ('lam01','lam07'):
    t=flex.reflection_table.from_file('pr/%s/refined.refl'%r); t=t.select(t.get_flags(t.flags.used_in_refinement)); g=flex.reflection_table.from_file('pr/%s/integrated.refl'%r); sel=g.get_flags(g.flags.integrated_sum)
    d={(tuple(h),e,round(z/6)):(i,p) for h,e,z,i,p in zip(g['miller_index'],g['entering'],g['xyzcal.px'].parts()[2],g['intensity.sum.value'],g['partiality'])}
    a=[];b=[]
    for h,e,z,i in zip(t['miller_index'],t['entering'],t['xyzcal.px'].parts()[2],t['intensity.sum.value']):
        for dz in (0,1,-1):
            v=d.get((tuple(h),e,round(z/6)+dz))
            if v: a.append((*h,i,v[0],v[1],z)); break
    a=np.array(a); out[r]=a; print(r,len(a),'spotfinder vs integrated: cc',np.corrcoef(a[:,3],a[:,4])[0,1].round(3),'log cc',np.corrcoef(np.log(a[:,3].clip(1)),np.log(a[:,4].clip(1)))[0,1].round(3),'ratio pct',np.percentile(a[:,4]/a[:,3],[5,25,50,75,95]).round(2))
    print('flags: overloaded',g.get_flags(g.flags.overloaded).count(True),'not summed',sel.count(False)); I=g['intensity.sum.value'].as_numpy_array(); print('I pct',np.percentile(I,[1,25,50,90,99,99.9]).round())
    bb=g['bbox'].parts(); print('box px',np.median(np.array(bb[1])-np.array(bb[0])),np.median(np.array(bb[3])-np.array(bb[2])),'frames',np.percentile(np.array(bb[5])-np.array(bb[4]),[5,50,95]))
    s=flex.reflection_table.from_file('pr/%s/strong.refl'%r); sb=s['shoebox']; mx=np.array([max(sb[i].data) for i in range(0,len(sb),20)]); print('spot peak pct',np.percentile(mx,[50,90,99,100]))
pickle.dump(out,open('sp.pkl','wb'))
