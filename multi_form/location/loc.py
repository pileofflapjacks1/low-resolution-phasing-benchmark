import os,sys; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import *
import pack; from pack import *
sys.path.insert(0,ROTATION)
z0=np.load(WORK+'prep_3.0.npz'); INF=z0['info']; FORM=INF[:,0].astype(int); S2=INF[:,1]; W=INF[:,2]; NF=6
def amplitudes(src):
    """amplitudes put on one scale using the data only"""
    edges=np.quantile(S2,np.linspace(0,1,13)); edges[0]=0; out=np.empty(len(S2)); L=[]
    I_=[];n_=[]
    for i,f in enumerate(FM):
        k=FORM==i; c=f['cell']
        if src=='S3': I=(abs(z0['S3'][k])/W[k])**2
        else:
            from rot import intens; cc,sg,H,d,I0=intens(forms[i]); asu=gemmi.ReciprocalAsu(sg); ops=sg.operations(); acc={}
            for h,v,dd in zip(H,I0,d):
                h=list(map(int,h))
                if dd>=2.99 and np.isfinite(v) and not ops.is_systematically_absent(h): acc.setdefault(tuple(asu.to_asu(h,ops)[0]),[]).append(max(v,0))
            I=np.array([np.mean(acc[tuple(h)]) for h in f['H']])
        ro=[r for r,_ in f['ops']]; eps=np.array([sum(np.allclose(h@r,h) for r in ro) for h in f['H']]); b=np.clip(np.digitize(S2[k],edges)-1,0,11)
        m=np.array([ (I/eps)[b==j].mean() if (b==j).sum()>8 else np.nan for j in range(12)]); x=np.array([S2[k][b==j].mean() if (b==j).any() else np.nan for j in range(12)]); L.append((np.log(m/len(ro)),x)); I_.append(I)
    prof=np.nanmean([l-np.nanmean(l[5:]) for l,_ in L],0); xs=np.nanmean([x for _,x in L],0)
    for i,f in enumerate(FM):
        k=FORM==i; l,x=L[i]; g=np.isfinite(l); out[k]=np.sqrt(np.maximum(I_[i],0)*np.exp(np.interp(S2[k],xs[g],(prof-l)[g])))
    return out*W*np.exp(15*S2/4)*1.
class Res:
    """everything at one resolution"""
    def __init__(s,d,amp,X,sp=None):
        s.d=d; keep=S2<=1/d**2+1e-9; s.b=amp[keep].astype(np.float32); s.b=s.b/np.sqrt((s.b**2).mean()); s.f=FORM[keep]; s.H=[f['H'][keep[FORM==i]] for i,f in enumerate(FM)]; s.w=[f['W'][keep[FORM==i]] for i,f in enumerate(FM)]
        s.tr=(z0['S3'][keep]).astype(np.complex64); s.X=X; s.s2=S2[keep]; s.term=[]
        for i,f in enumerate(FM):
            Y=X@s.rot(i).T@f['fr'].T; s.term.append([(s.w[i][:,None]*np.exp(2j*np.pi*((s.H[i]@r)@Y.T+(s.H[i]@t)[:,None]))).astype(np.complex64) for r,t in f['ops']])
    def rot(s,i): return RR[i]
    def T(s,i,t):
        f=FM[i]; u=f['fr']@t; o=0
        for (r,_),A in zip(f['ops'],s.term[i]): o=o+A*np.exp(2j*np.pi*(s.H[i]@(r@u)))[:,None].astype(np.complex64)
        return o
    def basis(s,ts,use):
        T=np.concatenate([s.T(i,ts[i]) for i in use]); A=np.concatenate([T.real,T.imag]); 
        if A.shape[0]<A.shape[1]: ev,U=np.linalg.eigh(A@A.T); k=ev>ev[-1]*1e-3; Q=U[:,k]; return Q,(A.T@Q)/ev[k]
        ev,V=np.linalg.eigh(A.T@A); k=ev>ev[-1]*1e-3; C=V[:,k]/np.sqrt(ev[k]); return A@C,C
    def solve(s,ts,use,rng,ns=12,ni=120,nf=25):
        m=np.isin(s.f,use); idx=np.concatenate([np.where(s.f==i)[0] for i in use]); b=s.b[idx][:,None]; N=len(b); Q,C=s.basis(ts,use)
        def PA(x): q=b/(np.sqrt(x[:N]**2+x[N:]**2)+1e-9); return np.concatenate([x[:N]*q,x[N:]*q])
        ph=2*np.pi*rng.random((N,ns)); x=np.concatenate([b*np.cos(ph),b*np.sin(ph)]).astype(np.float32); x=Q@(Q.T@x)
        for _ in range(ni): a=PA(x); x=x+.5*(Q@(Q.T@(2*a-x))-a)
        x=PA(x)
        for _ in range(nf): c=Q.T@x; y=Q@c; x=PA(y)
        a=np.sqrt(y[:N]**2+y[N:]**2); k=(a*b).sum(0)/(a*a).sum(0); R=abs(k*a-b).sum(0)/b.sum(); return R,C@c,y[:N]+1j*y[N:],idx
    def err(s,u,idx,i):
        """phase error of form i, over sign and allowed origin shifts"""
        m=s.f[idx]==i; u=u[m]; tr=s.tr[idx][m]; b=s.b[idx][m]; H=s.H[i]; dph=np.angle(u/tr); best=[]
        for sg in (0,np.pi):
            v=[(b*abs(np.angle(np.exp(1j*(dph+sg+2*np.pi*(H@o)))))).sum()/b.sum() for o in s.shifts(i,dph+sg,b)]; best.append(np.degrees(min(v)))
        return best
    def shifts(s,i,dph,b):
        o=[np.array(x)/2 for x in np.ndindex(2,2,2)]; o=[x for x in o if all(np.allclose((r-np.eye(3))@x%1%1,0) or np.allclose(((r-np.eye(3))@x+1e-9)%1,0,atol=1e-6) for r,_ in FM[i]['ops'])]
        ax={5:[0,1,2],4:[1]}.get(i)
        if ax:
            g=np.arange(0,1,1/ (24 if i==5 else 36)); S=np.zeros((len(g)**len(ax),3)); S[:,ax]=np.stack(np.meshgrid(*[g]*len(ax),indexing='ij'),-1).reshape(-1,len(ax)); r=[]
            for q in (o if i==4 else [np.zeros(3)]):
                c=((b*np.exp(1j*dph))@np.exp(2j*np.pi*s.H[i]@(S+q).T)).real; r+=[S[j]+q for j in np.argsort(-c)[:2]]
            return r
        return o
    def total(s,u,idx,use):
        e=np.array([s.err(u,idx,i) for i in use]); w=np.array([s.b[idx][s.f[idx]==i].sum() for i in use]); return float(((e*w[:,None]).sum(0)/w.sum()).min())
    def tf(s,i,rho,cand):
        """amplitude correlation of form i with density rho at every candidate centre"""
        f=FM[i]; U=cand@f['fr'].T; F=0
        for (r,_),A in zip(f['ops'],s.term[i]): F=F+(A@rho)[None,:]*np.exp(2j*np.pi*(U@(s.H[i]@r).T)).astype(np.complex64)
        a=abs(F); b=s.b[s.f==i]; a=a-a.mean(1,keepdims=True); b=b-b.mean(); return (a@b)/np.sqrt((a*a).sum(1)*(b*b).sum())
RR=[f['R'] for f in FM]
def set_rot(O):
    for i in range(NF): RR[i]=Qn[i]@O
def best_equiv(i,O=None):
    """symmetry copy of the step-1 rotation nearest the true one, for scoring only"""
    f=FM[i]; M=np.array(f['cell'].orth.mat)
    return max(((M@r@f['fr'],M@(r@f['fr']@f['t']+t)) for r,t in f['ops']),key=lambda q:np.trace((Qn[i]@FM[5]['R']).T@(q[0]@f['R'])))[1]
