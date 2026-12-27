import sys; sys.path[:0]=['/home/user/ly/code']; import glob; from axis import *
for f in sorted(glob.glob('/home/user/ly/pr/r*/s.npz')):
    r=f.split('/')[-2]; q,z=load(r); R=[]
    s=best(rotq(q,z,np.radians(219.5),.9),TL); t0=TL[s.argmax()]
    L=np.concatenate([t0+np.random.default_rng(1).normal(size=(4000,3))*1.0])
    for w in np.arange(.80,1.005,.02):
        for az in (217,219,221): R.append((float(best(rotq(q,z,np.radians(az),w),L).max()),round(w,2),az))
    R.sort(reverse=True); print(r,len(q),'frames %d'%(z.max()+1),'coarse %.2f'%s.max(),[(round(a,3),b,c) for a,b,c in R[:3]],flush=True)
