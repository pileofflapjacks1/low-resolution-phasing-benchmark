"""srchG.py a.pkl weights.pkl SG out seed maxstarts [scr] [full] [ka=.5] [ns=1500] : least-squares search from random phases; no known structure is read"""
import sys; t0=__import__('time').time(); av=sys.argv; apk,wpk,sg,out,seed,N=av[1],av[2],av[3],av[4],int(av[5]),int(av[6]); kw=dict(x.split('=') for x in av[7:] if '=' in x); ka=float(kw.get('ka',.5)); ns=int(kw.get('ns',1500)); scr='scr' in av; from lsq import *
P,o,E,S=load(apk,wpk,scr) if not scr else load(apk,kw['ws'],True); h=cal(E); hi,lo=h(.4),h(.95); H=P['Hu'][o]; F=P['F'][o]; ops=[np.array(q.rot)/24. for q in gemmi.SpaceGroup(sg).operations()]; eps=sum((H@R==H).all(1)*1. for R in ops); inv=sum(((H@R)==-H).all(1) for R in ops)>0; w=F**2/eps/np.where(inv,2,1); w=w/w.sum()
OR={'P43212':[(0,0,0),(1,1,0),(0,0,1),(1,1,1)],'P212121':list(np.ndindex(2,2,2)),'I 2 3':[(0,0,0)]}[sg]; sh=np.array([np.cos(np.pi*(H@np.array(v))).round() for v in OR])
def prune(S,keep):
    K=S.args[2]**2+S.args[3]**2; rp=S.args[4]; ri=np.repeat(np.arange(S.nr),np.diff(rp)); x=S.args[7][ri]*K; k=np.sort(x)[::-1]; th=k[np.searchsorted(np.cumsum(k)/k.sum(),keep)]; m=x>=th
    S.args[0],S.args[1],S.args[2],S.args[3]=np.ascontiguousarray(S.args[0].reshape(-1,3)[m]),np.ascontiguousarray(S.args[1].reshape(-1,3)[m]),S.args[2][m].copy(),S.args[3][m].copy(); S.args[4]=np.searchsorted(ri[m],np.arange(S.nr+1)).astype(np.int64); S.ne=int(m.sum())
import copy; S2=copy.copy(S); S2.args=list(S.args); prune(S2,.95)
def agree(a,B): return ((sh*(w*a.conj()))@B).real.max(0)
Ts=np.r_[np.linspace(.6*hi,lo,ns),np.linspace(lo,.03*lo,100)]
def job(s): z,L,V=S2.anneal(E.rand(s)[:,:16],Ts,.3,ka,s); z,L,V=S.anneal(z,np.linspace(.3*lo,.03*lo,40),.3,ka,s+1); return L,V,z.astype(np.complex64)
e=np.zeros(0); z=None; es=[]
with get_context('fork').Pool(4) as p:
    for b in range(N//1024):
        for L,V,y in p.imap(job,[seed*10**6+10*(64*b+i) for i in range(64)],chunksize=1): x=G(L,V); es.append(np.c_[x,L,V]); e=np.r_[e,x]; z=y if z is None else np.c_[z,y]; k=np.argsort(-e)[:64]; e,z=e[k],z[:,k]
        g=agree(z[:,0],z)>=.7; A=np.concatenate(es)[:,0]; r=e[~g]; lead=(e[0]-r.max())/A.std() if len(r) else 99.; R=g[:8].sum()>=3 or lead>=3
        print(apk.split('/')[-1],wpk.split('/')[-1],'SCRAMBLED' if scr else '','seed',seed,'starts',len(A),'best 8',e[:8].round().astype(int),'median %.0f sd %.1f'%(np.median(A),A.std()),'same: %d of 8, %d of 64, lead %.1f'%(g[:8].sum(),g.sum(),lead),'RECOGNISED' if R else 'not recognised','all-equal %.2f'%(w*z[:,0].real).sum(),round(time.time()-t0),'s',flush=True)
        np.savez(out,e=e,Z=z,o=o,es=np.concatenate(es),rec=R)
        if R and 'full' not in av: break
