import sys; G='/home/user/gr/w/'; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beam5 import *
for f in sys.argv[1:]:
    P=pickle.load(open(f,'rb')); W=P['W']; t=P['tri']; o=ordering(P,1024); m=np.zeros(P['nu'],bool); m[o]=True; m=m[t].all(1); m&=(t[:,0]!=t[:,1])&(t[:,1]!=t[:,2]); w=W[m]; a=abs(w); c=w.real/a; n=np.sqrt((a**2).sum()/2); T=[(int((a>=l).sum()),round(float(w[(a>=l)].real.sum()/np.sqrt((a[a>=l]**2).sum()/2)),1)) for l in (.3,1,3)]; 
    # leading eigen-like check: top 40 reflections by weight
    o2=o[:200]; m2=np.zeros(P['nu'],bool); m2[o2]=True; m2=m2[t].all(1); w2=W[m2]; print(f.split('/')[-1],'zero-phase score in the 1,024: %.1f'%(w.real.sum()/n),'by size',T,'best 200 reflections %.1f of %d links'%(w2.real.sum()/np.sqrt((abs(w2)**2).sum()/2),m2.sum()),flush=True)
