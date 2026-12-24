from paths import *
import numpy as np,sys,time
# usage: solve.py prep.npz DATA forms(all|0,1..) nstart niter beta seed
f,DS,FM,ns,ni,beta,seed=sys.argv[1:8]; ns=int(ns);ni=int(ni);beta=float(beta)
z=np.load(f); info=z['info']; sel=np.ones(len(info),bool) if FM=='all' else np.isin(info[:,0],[int(x) for x in FM.split(',')])
rng=np.random.default_rng(int(seed)); N=sel.sum()
truth=(z['S1'] if DS in('S1','S2') else z['S3'])[sel]
b=abs(z['M'] if DS=='M' else truth[slice(None)] if False else (z['M'][sel] if DS=='M' else truth)) if DS!='M' else abs(z['M'][sel])
if DS=='S2': b=abs(b*(1+.10*rng.standard_normal(N)))
Q=z['Q'][np.r_[sel,sel]]; C=z['C']
if FM!='all':
    ev,V=np.linalg.eigh((Q.T@Q).astype(float)); k=ev>ev[-1]*1e-4; V=V[:,k]/np.sqrt(ev[k]); Q=(Q@V).astype(np.float32); C=(C@V).astype(np.float32)
print('data',N,'free params',Q.shape[1],'data/param %.2f'%(N/Q.shape[1]))
if len(sys.argv)>8 and 'shuffle' in sys.argv[8]:
    s2=info[sel,1]; W=info[sel,2]; e=b/W
    for g in np.unique(info[sel,0]):
        ii=np.where(info[sel,0]==g)[0]; ii=ii[np.argsort(s2[ii])]
        for j in range(0,len(ii),40): k=ii[j:j+40]; e[k]=e[rng.permutation(k)]
    b=e*W
b=b.astype(np.float32)[:,None]; tr=truth[:,None]; fr=info[sel,0]
def PB(x): c=Q.T@x; return Q@c,c
def PA(x):
    r=np.sqrt(x[:N]**2+x[N:]**2)+1e-12; s=b/r; return np.concatenate([x[:N]*s,x[N:]*s])
def stats(y,c):
    rho=C@c; rho=rho-rho.mean(0); y=y*np.where((rho**3).sum(0)<0,-1,1); u=y[:N]+1j*y[N:]; k=(b*abs(u)).sum(0)/(abs(u)**2).sum(0)
    R=abs(k*abs(u)-b).sum(0)/b.sum(); dp=abs(np.angle(u/tr)); return R,np.degrees((dp*b).sum(0)/b.sum()),[np.degrees((dp*b)[fr==g].sum(0)/b[fr==g].sum()) for g in np.unique(fr)],u
ph=2*np.pi*rng.random((N,ns)); x=np.concatenate([b*np.cos(ph),b*np.sin(ph)]).astype(np.float32)
x=PB(x)[0]; t0=time.time()
for i in range(ni+1):
    a=PA(x); y,c=PB(2*a-x)
    if i%max(1,ni//8)==0:
        R,E,_,_=stats(y,c); print('it %5d %4.0fs R min/med %.3f %.3f  phase err min/med %.1f %.1f  n<60: %d'%(i,time.time()-t0,R.min(),np.median(R),E.min(),np.median(E),(E<60).sum()),flush=True)
    x=x+beta*(y-a)
x=PA(x)
for i in range(60): y,c=PB(x); x=PA(y)
R,E,P,u=stats(y,c); o=np.argsort(R)
print('final sorted by misfit (misfit:phase err)',' '.join('%.3f:%.0f'%(R[j],E[j]) for j in o)); print('best by misfit, per form',[int(q[o[0]]) for q in P])
s2=info[sel,1]
for lo,hi in ((0,1/36),(1/36,1/16),(1/16,1/12.25),(1/12.25,1/9.)):
    k=(s2>=lo)&(s2<=hi); print('  shell %.1f-%.1f A: phase err of best %.0f'%(lo**-.5 if lo else 99,hi**-.5,np.degrees(np.average(abs(np.angle(u[k,o[0]]/truth[k])),weights=b[k,0]))))
if len(sys.argv)<=8: np.savez(WORK+'best_%s_%s_s%s.npz'%(DS,FM,seed),u=u[:,o[0]],b=b[:,0],sel=sel)
# reference: misfit when started at model phases
x=PA(np.concatenate([truth.real,truth.imag])[:,None].astype(np.float32))
for i in range(200): y,c=PB(x); x=PA(y)
R,E,_,_=stats(y,c); print('from model phases: misfit %.3f phase err %.1f'%(R[0],E[0]))
