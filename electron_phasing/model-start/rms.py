import sys,numpy as np
def ca(f): return {int(l[22:26]):[float(l[30+8*i:38+8*i]) for i in range(3)] for l in open(f) if l[:4]=='ATOM' and l[12:16].strip()=='CA' and l[16] in ' A'}
R=ca('/home/user/ed/ref/pdb9pis.ent')
for f in sys.argv[1:]:
    M=ca(f);k=sorted(set(R)&set(M)); a=np.array([R[i] for i in k]);b=np.array([M[i] for i in k]);a-=a.mean(0);b-=b.mean(0);u,s,v=np.linalg.svd(b.T@a); d=np.sign(np.linalg.det(u@v)); q=b@(u@np.diag([1,1,d])@v); print(f,len(k),'CA rmsd %.2f A, median %.2f'%(np.sqrt(((q-a)**2).sum(1).mean()),np.median(np.linalg.norm(q-a,axis=1))))
