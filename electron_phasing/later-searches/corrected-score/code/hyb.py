"""hyb.py (version B: old search from random phases, then a short least-squares polish and least-squares ranking of EVERY start) ; arguments as srchG.py a.pkl weights.pkl SG out seed maxstarts [scr] [full] [ka=.5] [ns=1500] : least-squares search from random phases; no known structure is read"""
import sys; t0=__import__('time').time(); av=sys.argv; apk,wpk,sg,out,seed,N=av[1],av[2],av[3],av[4],int(av[5]),int(av[6]); kw=dict(x.split('=') for x in av[7:] if '=' in x); ka=float(kw.get('ka',.5)); ns=int(kw.get('ns',1500)); scr='scr' in av; from lsq import *
P,o,E,S=load(apk,wpk,scr) if not scr else load(apk,kw['ws'],True); PS=pickle.load(open(kw['ws'],'rb')) if scr else P; h=cal(E if not scr else Eng(PS,o)); hi,lo=h(.4),h(.95); H=P['Hu'][o]; F=P['F'][o]; ops=[np.array(q.rot)/24. for q in gemmi.SpaceGroup(sg).operations()]; eps=sum((H@R==H).all(1)*1. for R in ops); inv=sum(((H@R)==-H).all(1) for R in ops)>0; w=F**2/eps/np.where(inv,2,1); w=w/w.sum()
OR={'P43212':[(0,0,0),(1,1,0),(0,0,1),(1,1,1)],'P212121':list(np.ndindex(2,2,2)),'I 2 3':[(0,0,0)]}[sg]; sh=np.array([np.cos(np.pi*(H@np.array(v))).round() for v in OR])
def agree(a,B): return ((sh*(w*a.conj()))@B).real.max(0)
Tr=np.r_[np.full(60,lo),np.linspace(lo,.03*lo,60)]; Ts=np.r_[np.linspace(hi,lo,ns),np.linspace(lo,.03*lo,100)]
ET=Eng(PS,o) if scr else E
def job(s):
    y=ET.quench(ET.run(ET.rand(s),np.linspace(hi,lo,1500),s),lo,s+1); r=[S.anneal(y[:,i:i+16],Tr,.3,ka,s+2+i) for i in (0,16)]; return np.r_[r[0][1],r[1][1]],np.r_[r[0][2],r[1][2]],np.c_[r[0][0],r[1][0]].astype(np.complex64)

e=np.zeros(0); z=None; es=[]
with get_context('fork').Pool(4) as p:
    for b in range(N//1024):
        for L,V,y in p.imap(job,[seed*10**6+10*(32*b+i) for i in range(32)],chunksize=1): x=G(L,V); es.append(np.c_[x,L,V]); e=np.r_[e,x]; z=y if z is None else np.c_[z,y]; k=np.argsort(-e)[:64]; e,z=e[k],z[:,k]
        g=agree(z[:,0],z)>=.7; A=np.concatenate(es)[:,0]; r=e[~g]; lead=(e[0]-r.max())/A.std() if len(r) else 99.; R=g[:8].sum()>=3 or lead>=3
        print(wpk.split('/')[-1],'SCRAMBLED' if scr else '','seed',seed,'starts',len(A),'best 8',e[:8].round().astype(int),'median %.0f sd %.1f'%(np.median(A),A.std()),'same: %d of 8, %d of 64, lead %.1f'%(g[:8].sum(),g.sum(),lead),'RECOGNISED' if R else 'not recognised','all-equal %.2f'%(w*z[:,0].real).sum(),round(time.time()-t0),'s',flush=True)
        np.savez(out,e=e,Z=z,o=o,es=np.concatenate(es),rec=R)
        if R and 'full' not in av: break
