"""blind.py weights nref starts/32 seed [scr] : same search as search2.py, no structure is read. Reports score gap and agreement among the top starts"""
import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; from vec import Eng,energies; from multiprocessing import get_context; import time; from feas import ops
def job(a):
    s,sw=a; E=G['E']; z=E.run(E.rand(s),np.linspace(1.5,.5,sw)*E.loc,s); z=E.quench(z,.45*E.loc,s+1); return energies(E,z),z
G={}
if __name__=='__main__':
    os.chdir('/home/user/ly'); fn,n,ns,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); scr='scr' in sys.argv; P=pickle.load(open(fn,'rb')); P=scramble(P,5) if scr else P; o=ordering(P,n); G['E']=Eng(P,o); t=time.time()
    with get_context('fork').Pool(4) as p: R=p.map(job,[(seed*1000+10*s,1500) for s in range(ns)],chunksize=1)
    e=np.concatenate([r[0] for r in R]);X=np.concatenate([r[1] for r in R],1); q=np.argsort(-e); np.savez(fn[:-4]+('_scr' if scr else '')+'_n%d_s%d.npz'%(n,seed),e=e[q[:16]],X=X[:,q[:16]],o=o,med=np.median(e))
    H=P['Hu'][o]; mu=np.array([len({tuple(sg*(h@R)) for R,_ in ops('P43212') for sg in (1,-1)}) for h in H]); w=mu*P['F'][o]**2; sh=[np.cos(2*np.pi*(H@np.array(v))).round() for v in ((0,0,0),(.5,.5,0),(0,0,.5),(.5,.5,.5))]
    C=np.array([[max((w*(X[:,a]*X[:,b].conj()).real*s).sum() for s in sh)/w.sum() for a in q[:8]] for b in q[:8]]); best=max(((C[i]>=.7).sum() for i in range(8)))
    print(sys.argv[1:],len(e),'starts: top',e[q[:8]].round(1).tolist(),'median %.1f gap %.4f'%(np.median(e),(e.max()-np.median(e))/np.median(e)),'| agreement with the winner',C[0].round(2).tolist(),'largest group %d of 8'%best,'%.0fs'%(time.time()-t))
