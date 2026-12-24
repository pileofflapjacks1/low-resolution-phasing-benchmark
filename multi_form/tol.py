from paths import *
import gemmi,numpy as np,sys,time
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot
D=DATA; dmin=3.0; forms=['193l','8dz7','1aki','2fbb','1ps5','4lzt']
z=np.load(WORK+'prep_3.0.npz'); info=z['info']; b=abs(z['M']).astype(np.float32); truth=z['S3']; N=len(b)
def poly(p):
    st=gemmi.read_structure(D+p+'.cif'); st.remove_alternative_conformations(); st.remove_hydrogens(); st.remove_ligands_and_waters(); return st
rp=poly('193l')[0]['A'].get_polymer(); xyz=np.array([a.pos.tolist() for r in rp for a in r]); c0=xyz.mean(0)
def outline(kind):
    s=dmin/2; half=42; m=np.arange(-int(half/s),int(half/s)+1)*s; G=np.stack(np.meshgrid(m,m,m,indexing='ij'),-1).reshape(-1,3)
    if kind=='ellipsoid':
        w,V=np.linalg.eigh(np.cov((xyz-c0).T)); q=(((G@V)**2)/w).sum(1); return G[np.argsort(q)[:int(22100/s**3)]]
    fw,vol={'exact':(10,1.),'fair':(15,1.),'realistic':(20,1.2)}[kind]
    st=.75; ax=np.arange(-half,half+st/2,st); g=np.zeros((len(ax),)*3); np.add.at(g,tuple(np.rint((xyz-c0+half)/st).astype(int).T),1)
    g=gaussian_filter(g,fw/2.3548/st); return G[np.argsort(-RGI((ax,)*3,g)(G))[:int(22100*vol/s**3)]]
FM=[]
for i,p in enumerate(forms):
    st=poly(p); bl=gemmi.as_refln_blocks(gemmi.cif.read(D+p+'-sf.ent'))[0]; sg=bl.spacegroup; ops=sg.operations(); H=bl.make_miller_array(); d=bl.make_d_array(); L=bl.column_labels()
    F=bl.make_float_array('F_meas_au') if 'F_meas_au' in L else bl.make_float_array('intensity_meas') if 'intensity_meas' in L else np.nanmean(np.stack([bl.make_float_array('pdbx_I_plus'),bl.make_float_array('pdbx_I_minus')]),0)
    H=H[(d>=dmin)&(d<=1000)&np.isfinite(F)]; asu=gemmi.ReciprocalAsu(sg)
    H=np.array(sorted({tuple(asu.to_asu(list(map(int,h)),ops)[0]) for h in H if not ops.is_systematically_absent(list(map(int,h)))}))
    k=info[:,0]==i; assert k.sum()==len(H)
    sup=gemmi.calculate_superposition(st[0]['A'].get_polymer(),rp,gemmi.PolymerType.PeptideL,gemmi.SupSelect.CaP)
    R=np.array(sup.transform.mat.tolist()); t=R@c0+np.array(sup.transform.vec.tolist())
    fr=np.array(st.cell.frac.mat); free={'4lzt':np.eye(3),'1ps5':np.array([[0,1.,0]])}.get(p)
    FM.append(dict(H=H,k=k,W=info[k,2],R=R,t=t,fr=fr,ops=[(np.array(o.rot)/24.,np.array(o.tran)/24.) for o in ops],free=free,cell=st.cell))
def build(f,G,R,t,sub=slice(None)):
    H=f['H'][sub]; X=(G@R.T+t)@f['fr'].T; T=np.zeros((len(H),len(G)),np.complex64)
    for r,tr in f['ops']:
        a=(2*np.pi*((H@r)@X.T+(H@tr)[:,None])).astype(np.float32); T.real+=np.cos(a); T.imag+=np.sin(a)
    return T*f['W'][sub][:,None].astype(np.float32)
def setup(G,P):
    T=np.concatenate([build(f,G,*p) for f,p in zip(FM,P)]); A=np.concatenate([T.real,T.imag]); del T
    ev,V=np.linalg.eigh(A.T@A); k=ev>ev[-1]*1e-4; C=V[:,k]/np.sqrt(ev[k]); return (A@C),C
def solve(Q,rng,ns=16,ni=300):
    bb=b[:,None]
    PA=lambda x:(lambda s:np.concatenate([x[:N]*s,x[N:]*s]))(bb/(np.sqrt(x[:N]**2+x[N:]**2)+1e-9))
    ph=2*np.pi*rng.random((N,ns)); x=np.concatenate([bb*np.cos(ph),bb*np.sin(ph)]).astype(np.float32); x=Q@(Q.T@x); r0=x[:,0].copy()
    for i in range(ni): a=PA(x); x=x+.5*(Q@(Q.T@(2*a-x))-a)
    x=PA(x)
    for i in range(60): c=Q.T@x; y=Q@c; x=PA(y)
    m=np.sqrt(y[:N]**2+y[N:]**2); kk=(bb*m).sum(0)/(m*m).sum(0); return y,c,abs(kk*m-bb).sum(0)/b.sum(),r0
def score(y):
    """phase error up to overall sign and free origin shifts"""
    u=y[:N]+1j*y[N:]; best=None
    for sgn in(1,-1):
        tot=0; per=[]
        for f in FM:
            k=f['k']; w=b[k]; dphi=np.angle(sgn*u[k]/truth[k]); e=lambda s:float((w*abs(np.angle(np.exp(1j*(dphi+s))))).sum())
            if f['free'] is not None:
                Hf=f['H']@f['fr']@f['free'].T; g=np.arange(-6,6.1,1.); S=np.stack(np.meshgrid(*[g]*Hf.shape[1],indexing='ij'),-1).reshape(-1,Hf.shape[1])
                co=(w*np.exp(1j*dphi))@np.exp(2j*np.pi*Hf@S.T); s=S[np.argmax(co.real)]
                v=min(e(0),minimize(lambda s:e(2*np.pi*Hf@s),s,method='Nelder-Mead',options=dict(maxiter=80)).fun)
            else: v=e(0)
            tot+=v; per.append(np.degrees(v/w.sum()))
        if best is None or tot<best[0]: best=(tot,per)
    return np.degrees(best[0]/b.sum()),best[1]
def refine(G,rho,P,ncyc=4):
    out=[]; lowres=None
    for f,(R,t) in zip(FM,P):
        k=f['k']; idx=np.where(np.ones(k.sum(),bool))[0]; idx=idx[::max(1,len(idx)//900)]; o=b[k][idx]
        def amp(x): 
            T=build(f,G,Rot.from_rotvec(x[:3]/20).as_matrix()@R,t+x[3:],idx); return abs(T@rho)
        x=np.zeros(6); a=amp(x); kk=(a@o)/(a@a); cur=((kk*a-o)**2).sum(); lam=1e-2
        for c in range(ncyc):
            J=np.stack([(amp(x+.15*e)-a)/.15*kk for e in np.eye(6)],1); r=o-kk*a; M=J.T@J; ok=False
            for _ in range(3):
                dx=np.linalg.solve(M+lam*np.diag(np.diag(M)),J.T@r); dx*=min(1,2/np.linalg.norm(dx)); an=amp(x+dx); kn=(an@o)/(an@an); new=((kn*an-o)**2).sum()
                if new<cur: x=x+dx;gain=(cur-new)/cur;a,kk,cur=an,kn,new;lam=max(lam/5,1e-4);ok=True;break
                lam*=10
            if not ok or gain<.002: break
        out.append((Rot.from_rotvec(x[:3]/20).as_matrix()@R,t+x[3:]))
    return out
def perr(P):
    """rigid-body error of forms relative to form 1 (common motion removed)"""
    def rel(q,q0): return q0[0].T@q[0], q0[0].T@(q[1])
    A=[];B=[]
    p0,t0=P[0],(FM[0]['R'],FM[0]['t']); E=t0[0].T@p0[0]; s=t0[0].T@(p0[1]-t0[1])
    for f,p in list(zip(FM,P))[1:]:
        dR=f['R'].T@p[0]@E.T; A.append(np.degrees(np.arccos(np.clip((np.trace(dR)-1)/2,-1,1))))
        v=f['R'].T@(p[1]-f['t'])-dR@s
        if f['free'] is not None:
            n=f['free']@f['R']; v=v-n.T@(n@v)
        B.append(np.linalg.norm(v))
    return '%.1f deg %.1f A'%(np.mean(A),np.mean(B))
if __name__=='__main__':
    for job in sys.argv[1:]:
        kind,ang,sh,seed,nref=job.split(','); ang,sh=float(ang),float(sh); rng=np.random.default_rng(1000+int(seed)); G=outline(kind); P=[]
        for f in FM:
            a=rng.normal(size=3);a/=np.linalg.norm(a);v=rng.normal(size=3);v/=np.linalg.norm(v); P.append((Rot.from_rotvec(a*np.radians(ang)).as_matrix()@f['R'],f['t']+sh*v))
        for r in range(int(nref)+1):
            t0=time.time(); Q,C=setup(G,P); y,c,R,r0=solve(Q,rng); o=np.argsort(R); s=[score(y[:,j]) for j in o[:4]]
            print('%-10s rot %4.1f shift %.1f draw %s round %d | misfit %.3f phase err BEST %.0f next %s | per form %s | random level %.0f | position err %s | %.0fs'%(kind,ang,sh,seed,r,R[o[0]],s[0][0],[int(q[0]) for q in s[1:]],[int(q) for q in s[0][1]],score(r0)[0],perr(P),time.time()-t0),flush=True)
            if r<int(nref): P=refine(G,C@c[:,o[0]],P)
