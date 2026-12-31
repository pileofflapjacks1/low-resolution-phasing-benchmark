"""few.py weights.pkl out.npz [scr=no early stop] : no known structure is read"""
import sys,time; t0=time.time(); sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beam5 import *
fn,out=sys.argv[1:3]; ns='scr' in sys.argv; P=pickle.load(open(fn,'rb')); o=ordering(P,1024); o=o[np.isin(o,P['tri'][abs(P['W'])>0])]; E=Eng(P,o); h=cal(E); hi,lo=h(.4),h(.95)
def job(s): z=E.quench(E.run(E.rand(s),np.linspace(hi,lo,1500),s),lo,s+1); return energies(E,z),z.astype(np.complex64)
F=P['F'][o]; H=P['Hu'][o]; agree=lambda a,b: float(cc(H,F*a,F*b)[0]); e=np.zeros(0); z=None; es=[]
def rec():
    ag=np.array([agree(z[:,0],z[:,i]) for i in range(64)]); g=ag>=.7; r=e[~g]; lead=(e[0]-r.max())/np.concatenate(es).std() if len(r) else 99.; return g[:8].sum(),g.sum(),lead
with get_context('fork').Pool(4) as p:
    for b in range(8):
        for x,y in p.imap(job,[43*10**6+10*(16*b+i) for i in range(16)],chunksize=1): es.append(x); e=np.r_[e,x]; z=y if z is None else np.c_[z,y]; k=np.argsort(-e)[:64]; e,z=e[k],z[:,k]
        a,c,l=rec(); R=a>=3 or l>=3
        if R and not ns: break
A=np.concatenate(es); np.savez(out,e=e,Z=z,o=o,es=A,rec=R); print('SEARCH',fn.split('/')[-1],'n',len(o),'starts',len(A),'best %.0f median %.0f sd %.1f'%(e[0],np.median(A),A.std()),'same in best 8: %d, best 64: %d, lead %.1f sd'%(a,c,l),'RECOGNISED' if R else 'not recognised',round(time.time()-t0),'s',flush=True)
