import sys,numpy as np,glob; from scipy.ndimage import uniform_filter; from scipy.optimize import minimize
for n in sys.argv[1:]:
    F=sorted(glob.glob('/home/user/pap/img/%s/*.img'%n)); b=np.load('/home/user/pap/bs_%s.npy'%n); out=[]
    for part in np.array_split(F,3):
        m=np.median([np.frombuffer(open(f,'rb').read()[512:],'<u2').reshape(2048,2048).astype(np.float32) for f in part[::4]],0); m=uniform_filter(m.astype(float),7); Y,X=np.mgrid[:2048:3,:2048:3]; g=np.log(m[::3,::3]+1); ok=~b[::3,::3]
        def c(p):
            r=np.hypot(Y-p[1],X-p[0]); w=ok&(r>130)&(r<420); i=(r[w]-130)/6; k=i.astype(int); fr=i-k; z=g[w]; N=50; s=np.bincount(k,z,N);t=np.maximum(np.bincount(k,minlength=N),1); mu=s/t; mu2=np.interp(i,np.arange(N)+.5,mu); return ((z-mu2)**2).mean()
        r=min((minimize(c,p,method='Nelder-Mead',options=dict(initial_simplex=np.array([p,(p[0]+12,p[1]),(p[0],p[1]+12)]))) for p in ((1031.,1042.),(1015.,1035.),(1050.,1050.))),key=lambda a:a.fun); out.append((r.x.round(1).tolist(),round(r.fun*1e5,1)))
    print(n,out,flush=True)
