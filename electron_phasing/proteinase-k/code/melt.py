import sys; A=sys.argv[1:]; sys.argv=['x']; sys.path[:0]=['/home/user/pk/code']; from search import *
fn,n,ref=A[0],int(A[1]),A[2]; P=pickle.load(open(fn,'rb')); phi,Fc,ok=truth(P,2.91,ref); o=ordering(P,n); E=Eng(P,o); C=Cor(P,o,phi,Fc); t=time.time()
for f in map(float,A[3:]):
    x=E.run(np.repeat(np.exp(1j*phi[o])[:,None],32,1),np.full(300,f*E.loc),1); y=E.run(E.rand(5),np.full(300,f*E.loc),2)
    print(n,'T',f,'true start: score %.0f cc %.2f'%(energies(E,x).mean(),np.mean([C.one(x[:,i]) for i in range(32)])),'random start: score %.0f'%energies(E,y).mean(),'cc max %.2f'%max(C.one(y[:,i]) for i in range(32)),'%.0fs'%(time.time()-t),flush=True)
