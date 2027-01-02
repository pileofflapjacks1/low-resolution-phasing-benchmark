"""cmp4.py weights model.pdb answer.npz [sig] : SAVED answer against a structure placed in I23, over 2 indexings x 2 hands (I23 has one origin). cc is over the search reflections"""
import sys,pickle,numpy as np,gemmi; sys.path[:0]=['/home/user/cg','/home/user/ed/code']; import truth as T; from dyn import bmat,fe
P=pickle.load(open(sys.argv[1],'rb')); d=np.load(sys.argv[3]); o=d['o']; z=d['Z']; H0=P['Hu'][o]; Fo=P['F'][o]; ops=[(np.array(q.rot)/24.,np.array(q.tran)/24.) for q in gemmi.SpaceGroup('I 2 3').operations()]; cell,_,x,e,oc,b=T.model(sys.argv[2]); B,V=bmat(cell); f=x@B
eps=sum((H0@R==H0).all(1)*1. for R,t in ops); inv=sum(((H0@R)==-H0).all(1) for R,t in ops)>0; w=1/eps/np.where(inv,2,1)
def fc(H):
    s2=(np.linalg.norm(H@B.T,axis=1)/2)**2; F=np.zeros(len(H),complex); ff={k:fe(k,s2) for k in set(e)}
    for i in range(0,len(f),200):
        A=np.array([ff[k] for k in e[i:i+200]]).T*oc[i:i+200]*np.exp(-np.outer(s2,b[i:i+200]))
        for R,t in ops: F+=(A*np.exp(-2j*np.pi*(H@(f[i:i+200]@R.T+t).T))).sum(1)
    return F
M=np.array([[0,1,0],[1,0,0],[0,0,-1]]); out=[]
for k,H in enumerate((H0,H0@M.T)):
    F=fc(H); n=np.sqrt((w*Fo**2).sum()*(w*abs(F)**2).sum())
    for c in (0,1):
        G=F.conj() if c else F; cc=lambda p:(w*Fo*(p*G.conj()).real).sum()/n; q=z[:,0]; ww=w*Fo*abs(F); pe=(ww*np.degrees(abs(np.angle(q*G.conj())))).sum()/ww.sum(); out.append((cc(q),k,c,pe,G))
        print('indexing',k,'hand',c,'amplitude agreement %.2f'%np.corrcoef(Fo,abs(F))[0,1],'winner map cc %.3f phase error %.1f'%(cc(q),pe),'ceiling %.2f'%cc(np.exp(1j*np.angle(G))),'right in best 64:',sum(cc(z[:,i])>.5 for i in range(64)))
print('BEST %.3f'%max(a[0] for a in out))
if 'sig' in sys.argv:
    from beam5 import *; m=np.zeros(P['nu'],bool); m[o]=True; m=m[P['tri']].all(1); W=P['W'][m]; E=Eng(P,o); h=cal(E); lo=h(.95); r=d['es']
    for a,k,c,pe,G in out:
        p=np.zeros(P['nu']); p[o]=np.angle(G); s=(W*np.exp(1j*(P['sgn'][m]*p[P['tri'][m]]).sum(1))).sum()/np.sqrt((abs(W)**2).sum()/2); q=E.quench(E.run(np.repeat(np.exp(1j*np.angle(G))[:,None],32,1),np.linspace(h(.85),lo,300),1),lo,2); e1=energies(E,q); print('SIGNAL indexing',k,'hand',c,'strength %.1f sine part %.1f | settled %.0f, starts median %.0f sd %.1f, LEAD %.1f'%(s.real,s.imag,np.median(e1),np.median(r),r.std(),(np.median(e1)-np.median(r))/r.std()))
