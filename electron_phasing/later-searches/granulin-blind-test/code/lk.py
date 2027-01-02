import sys; sys.path[:0]=['/home/user/cg','/home/user/ed/code']; import pickle,numpy as np
import truth as T; from dyn import bmat,fe; import gemmi
P=pickle.load(open('/home/user/gr/w/'+sys.argv[1],'rb')); ops=[(np.array(q.rot)/24.,np.array(q.tran)/24.) for q in gemmi.SpaceGroup('I 2 3').operations()]; cell,_,x,e,oc,b=T.model(sys.argv[2]); B,V=bmat(cell); f=x@B; M=np.array([[0,1,0],[1,0,0],[0,0,-1]])
H=P['Hu']@M.T if int(sys.argv[3]) else P['Hu']; s2=(np.linalg.norm(H@B.T,axis=1)/2)**2; F=np.zeros(len(H),complex); ff={k:fe(k,s2) for k in set(e)}
for i in range(0,len(f),200):
    A=np.array([ff[k] for k in e[i:i+200]]).T*oc[i:i+200]*np.exp(-np.outer(s2,b[i:i+200]))
    for R,t in ops: F+=(A*np.exp(-2j*np.pi*(H@(f[i:i+200]@R.T+t).T))).sum(1)
p=np.angle(F); W=P['W']; t=P['tri']; s=P['sgn']; th=(s*p[t]).sum(1); v=W*np.exp(1j*th)
def S(m,n): m=m&(abs(W)>0); print(n,m.sum(),'strength %.1f sine %.1f'%(v[m].real.sum()/np.sqrt((abs(W[m])**2).sum()/2),v[m].imag.sum()/np.sqrt((abs(W[m])**2).sum()/2)),'share of weight^2 %.2f'%((abs(W[m])**2).sum()/(abs(W)**2).sum()))
d=(t[:,0]==t[:,1])|(t[:,1]==t[:,2])|(t[:,0]==t[:,2]); S(d|True,'all'); S(d,'same family twice'); S(~d,'three families')
r=np.argsort(np.argsort(-P['F'])); top=(r[t]<1331).all(1); S(~d&top,'three families, strongest 1331')
a=abs(W); 
for lo,hi in ((0,.02),(.02,.1),(.1,.3),(.3,1),(1,3),(3,99)): S(~d&(a>=lo)&(a<hi),'size %g-%g'%(lo,hi))
i=np.argsort(-a)[:8]; print(np.c_[t[i],s[i],a[i].round(2),P['F'][t[i]].round()]); print('F',np.percentile(P['F'],[50,99,100]))
