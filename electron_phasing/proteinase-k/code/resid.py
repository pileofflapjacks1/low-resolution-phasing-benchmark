import numpy as np,sys
from dials.array_family import flex
M=[]
for r in sys.argv[2:]:
    t=flex.reflection_table.from_file('pr/%s/%s.refl'%(r,sys.argv[1])); t=t.select(t.get_flags(t.flags.used_in_refinement)); o=np.array(t['xyzobs.px.value']);c=np.array(t['xyzcal.px']); d=(o-c)[:,:2]; x=(c[:,:2]-1020); A=np.c_[np.ones(len(x)),x]; k=np.linalg.lstsq(A,d,rcond=None)[0]; M.append(k[1:]); print(r,len(d),'rms',np.sqrt((d**2).mean(0)).round(2),'frames',np.sqrt(((o-c)[:,2]**2).mean()).round(2),'left matrix %',(100*k[1:]).round(2).tolist())
print('mean ex ey',np.diag(np.mean(M,0)).round(5))
