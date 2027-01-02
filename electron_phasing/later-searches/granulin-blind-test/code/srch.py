"""srch.py weights SG out seed maxstarts [full] : no known structure is read"""
import sys,time; t0=time.time(); sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beam5 import *; import gemmi
fn,sg,out,seed,N=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]); P=pickle.load(open(fn,'rb')); o=ordering(P,1024); o=o[np.isin(o,P['tri'][abs(P['W'])>0])]; E=Eng(P,o); h=cal(E); hi,lo=h(.4),h(.95); H=P['Hu'][o]; F=P['F'][o]
ops=[np.array(q.rot)/24. for q in gemmi.SpaceGroup(sg).operations()]; eps=sum((H@R==H).all(1)*1. for R in ops); inv=sum(((H@R)==-H).all(1) for R in ops)>0; w=F**2/eps/np.where(inv,2,1); sh=[np.cos(np.pi*(H@np.array(v))).round() for v in (((0,0,0),(1,1,0),(0,0,1),(1,1,1)) if sg=='P43212' else ((0,0,0),))]; assert sg in ('P43212','I 2 3')
agree=lambda a,b: max((w*(a.conj()*b).real*x).sum() for x in sh)/w.sum()
def job(s): z=E.quench(E.run(E.rand(s),np.linspace(hi,lo,1500),s),lo,s+1); return energies(E,z),z.astype(np.complex64)
e=np.zeros(0); z=None; es=[]
with get_context('fork').Pool(4) as p:
    for b in range(N//1024):
        for x,y in p.imap(job,[seed*10**6+10*(32*b+i) for i in range(32)],chunksize=1): es.append(x); e=np.r_[e,x]; z=y if z is None else np.c_[z,y]; k=np.argsort(-e)[:64]; e,z=e[k],z[:,k]
        ag=np.array([agree(z[:,0],z[:,i]) for i in range(64)]); g=ag>=.7; A=np.concatenate(es); r=e[~g]; lead=(e[0]-r.max())/A.std() if len(r) else 99.; R=g[:8].sum()>=3 or lead>=3
        print(fn.split('/')[-1],'seed',seed,'starts',len(A),'best 8',e[:8].round().astype(int),'median %.0f sd %.1f'%(np.median(A),A.std()),'same: %d of 8, %d of 64, lead %.1f'%(g[:8].sum(),g.sum(),lead),'RECOGNISED' if R else 'not recognised',round(time.time()-t0),'s',flush=True)
        if R and 'full' not in sys.argv: break
T0=np.ones(len(o)); print('winner against all-phases-zero: %.2f'%agree(z[:,0],T0)); np.savez(out,e=e,Z=z,o=o,es=A,rec=R)
