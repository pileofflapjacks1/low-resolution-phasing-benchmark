from core import *; from multiprocessing import Pool; from scipy.stats import qmc
import os
src=sys.argv[1]; N='193l,8dz7,1aki,2fbb'.split(','); S=Set(N,'193l','rot_lyso9.npz',src)
RL=np.load('rot_lyso9.npz'); trueO=None
def grid(n):
    a,b,c=qmc.Sobol(3,seed=1).random(n).T; return Rot.from_quat(np.stack([np.sqrt(1-a)*np.sin(2*np.pi*b),np.sqrt(1-a)*np.cos(2*np.pi*b),np.sqrt(a)*np.sin(2*np.pi*c),np.sqrt(a)*np.cos(2*np.pi*c)],1)).as_matrix()
sp=3.; X0=outline(S.xyz,19000,20,sp)
from pack import Form
import pack
def tgrid(f,h):
    n=[max(4,int(np.ceil(l/h/2))*2) for l in f['cell'].parameters[:3]]; g=np.stack(np.meshgrid(*[np.arange(k)/k for k in n],indexing='ij'),-1).reshape(-1,3)
    # one representative per allowed-origin class
    key={}; 
    for j,x in enumerate(g):
        k=min(tuple(np.rint(((x+o)%1)*np.array(n)).astype(int)%np.array(n)) for o in f['org']); key.setdefault(k,j)
    return g[sorted(key.values())]
TG=[tgrid(f,3.) for f in S.F]; LIM=[10.,12.,15.]
E=[]
for f,t in zip(S.F,TG):
    k=f['s2']<=1/100.; H=f['H'][k]; E.append((k,H,[np.exp(2j*np.pi*((t@r.T+tr)@H.T)).astype(np.complex64) for r,tr in f['ops']],f['b'][k]/f['W'][k],f['W'][k],f['s2'][k]))
def ev(O,full=False):
    out=[]
    for f,Q,(k,H,ph,b,w,s2),t in zip(S.F,S.Q,E,TG):
        Y=X0@(Q@O).T@f['fr'].T; F=0
        for (r,_),p in zip(f['ops'],ph): F=F+p*np.exp(2j*np.pi*((H@r)@Y.T)).sum(1)[None,:].astype(np.complex64)
        a=abs(F); row=[]
        for d in LIM:
            m=s2<=1/d**2
            if m.sum()<8: row.append(0.); continue
            A=a[:,m]; B=b[m]; A=A-A.mean(1,keepdims=True); B=B-B.mean(); c=(A@B)/np.sqrt((A*A).sum(1)*(B*B).sum()); row.append(c if full else c.max())
        out.append(row)
    return out if full else np.array(out)
if __name__=='__main__':
    print('refl per form at 10/12/15',[[int((e[5]<=1/d**2).sum()) for d in LIM] for e in E],'centres',[len(t) for t in TG])
    # true facing in common frame
    fs,_=None,None
    T0=np.array([ (min(((S.Q[i].T@(f['orth']@r@f['fr'])@f['R']) for r,_ in f['ops']),key=lambda M:0)) for i,f in enumerate(S.F)])
    from forms import load
    with contextlib.redirect_stdout(io.StringIO()): g,_=load(['4lzt'],'193l',5.)
    tO=g[0]['R']; full=ev(tO,True)
    for i,f in enumerate(S.F):
        M=f['orth']; tt=max(((M@r@f['fr'],f['fr']@(M@(r@f['fr']@f['t']+t))) for r,t in f['ops']),key=lambda q:np.trace((S.Q[i]@tO).T@(q[0]@f['R'])))[1]
        dist=np.min([np.linalg.norm((((TG[i]-tt+o+.5)%1)-.5)@M.T,axis=1) for o in f['org']],0); near=dist<3
        print(N[i],'true facing: best cc near true centre',[round(float(c[near].max()),2) if np.ndim(c) else None for c in full[i]],'rank share',[round(float((c>c[near].max()).mean()),3) if np.ndim(c) else None for c in full[i]],'max',[round(float(c.max()),2) if np.ndim(c) else None for c in full[i]])
    O=np.concatenate([tO[None],grid(2048)]); t0=time.time()
    with Pool(4) as p: r=np.array(p.map(ev,O,chunksize=16))
    a=np.degrees(np.arccos(np.clip((np.einsum('kij,ij->k',O,tO)-1)/2,-1,1))); print('%.0fs'%(time.time()-t0))
    for j,d in enumerate(LIM):
        for nm,s in (('sum',r[:,:,j].sum(1)),('2fbb',r[:,3,j])):
            o=np.argsort(-s); print('d>%g'%d,nm,'truth %.2f rank %d'%(s[0],(s>s[0]).sum()),'best',[(int(a[i]),round(float(s[i]),2)) for i in o[:12]],'near(<25) best rank',min(int(np.where(o==i)[0][0]) for i in np.where((a<25)&(a>0))[0]))
