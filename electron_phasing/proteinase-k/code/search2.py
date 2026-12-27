"""search.py weights.pkl nref starts/32 seed [scr] [judge.pdb]"""
import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; from vec import Eng,energies
from multiprocessing import get_context
import time
class Cor:
    """map correlation over the allowed P43212 origins (0 or 1/2,1/2,0; plus 0,0,1/2 combinations)"""
    def __init__(s,P,o,phi,Fc): s.F=P['F'][o]; s.t=np.exp(1j*phi[o]); s.H=P['Hu'][o]; s.sh=[np.cos(2*np.pi*(s.H@np.array(v))).round() for v in ((0,0,0),(.5,.5,0),(0,0,.5),(.5,.5,.5))]; s.Fc=Fc[o]; s.mu=mult(P)[o]
    def one(s,p,fom=None): a=s.mu*s.F*s.Fc*(p*s.t.conj()).real; n=np.sqrt((s.mu*s.F**2).sum()*(s.mu*s.Fc**2).sum()); return max((a*x).sum() for x in s.sh)/n
    def err(s,p): return min(float(np.average(np.degrees(abs(np.angle(p*s.t.conj()*x))),weights=s.F)) for x in s.sh)
def mult(P):
    from feas import ops
    H=P['Hu']; return np.array([len({tuple(sg*(h@R)) for R,t in ops('P43212') for sg in (1,-1)}) for h in H])
def job(a):
    s,sw=a; E=G['E']; z=E.run(E.rand(s),np.linspace(1.5,.5,sw)*E.loc,s); z=E.quench(z,.45*E.loc,s+1); return energies(E,z),z
G={}
if __name__=='__main__':
    fn,n,ns,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); scr='scr' in sys.argv; ref=[a for a in sys.argv if a.endswith('.pdb')]; ref=ref[0] if ref else 'sv/ref.pdb'
    P=pickle.load(open(fn,'rb')); P=scramble(P,5) if scr else P; dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,Fc,ok=truth(P,dm*.97,ref); o=ordering(P,n); G['E']=E=Eng(P,o); C=Cor(P,o,phi,Fc); t=time.time()
    x=E.quench(E.run(np.repeat(np.exp(1j*phi[o])[:,None],32,1),np.full(150,.3*E.loc),1),.3*E.loc,2); e=energies(E,x); i=e.argmax(); print(sys.argv[1:],'from true phases: score %.0f cc %.2f (max possible %.2f)'%(e[i],C.one(x[:,i]),C.one(C.t)),flush=True)
    with get_context('fork').Pool(4) as p: R=p.map(job,[(seed*1000+10*s,1500) for s in range(ns)],chunksize=1)
    e=np.concatenate([r[0] for r in R]);X=np.concatenate([r[1] for r in R],1); q=np.argsort(-e); np.savez(fn[:-4]+('_scr' if scr else '')+'_hot_n%d_s%d.npz'%(n,seed),e=e[q[:16]],X=X[:,q[:16]],o=o); print(len(e),'starts: top',e[q[:8]].round().tolist(),'median %.0f'%np.median(e),'| cc of top 8',[round(C.one(X[:,k]),2) for k in q[:8]],'mirror of winner %.2f'%C.one(X[:,q[0]].conj()),'| phase error of winner %.0f'%C.err(X[:,q[0]]),'| best cc of any',round(max(C.one(X[:,k]) for k in range(len(e))),2),round(time.time()-t),'s',flush=True)
