"""fin.py WEIGHTS sym(P43212|crambin) starts seed out.npz [scr] : ordinary search, no known structure is read"""
import sys,time; t0=time.time(); sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; import beam5; from beam5 import *; from search2 import mult
fn,sym,N,seed,out=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),sys.argv[5]; P=load(fn,'scr' in sys.argv); o=ordering(P,1024); E=Eng(P,o); h=cal(E); hi,lo=h(.4),h(.95)
def job(s): z=E.quench(E.run(E.rand(s),np.linspace(hi,lo,1500),s),lo,s+1); return energies(E,z),z.astype(np.complex64)
F=P['F'][o]; H=P['Hu'][o]
if sym=='P43212':
    mu=mult(P)[o]; sh=[np.cos(2*np.pi*(H@np.array(v))).round() for v in ((0,0,0),(.5,.5,0),(0,0,.5),(.5,.5,.5))]; w=mu*F**2; agree=lambda a,b: max((w*(a.conj()*b).real*x).sum() for x in sh)/w.sum()
else: agree=lambda a,b: float(cc(H,F*a,F*b)[0])
best=None; es=[]
with get_context('fork').Pool(4) as p:
    for j,(e,z) in enumerate(p.imap(job,[seed*10**6+10*i for i in range(N//32)],chunksize=1)):
        es.append(e)
        if best is not None: ee=np.r_[best[0],e]; zz=np.c_[best[1],z]
        else: ee,zz=e,z
        k=np.argsort(-ee)[:64]; best=(ee[k],zz[:,k])
        if j%64==63: print((j+1)*32,'starts, best',round(float(best[0][0])),round(time.time()-t0),'s',flush=True)
e,z=best; es=np.concatenate(es); np.savez(out,e=e,Z=z,o=o,es=es); ag=np.array([agree(z[:,0],z[:,i]) for i in range(64)]); g=ag>=.7; r=e[~g]
print('RESULT',fn.split('/')[-1],'scrambled' if 'scr' in sys.argv else 'real','starts',len(es),'best 8',e[:8].round(),'median %.0f sd %.1f'%(np.median(es),es.std()),'| agreement of best 8 with winner',ag[:8].round(2),'| same answer: %d of best 8, %d of best 64'%(g[:8].sum(),g.sum()),'| best outside group %.0f'%(r.max() if len(r) else np.nan),'| lead over best outside group %.1f sd'%((e[0]-(r.max() if len(r) else np.nan))/es.std()),'| RECOGNISED' if g[:8].sum()>=3 or (len(r) and (e[0]-r.max())/es.std()>=3) else '| NOT RECOGNISED',round(time.time()-t0),'s',flush=True)
