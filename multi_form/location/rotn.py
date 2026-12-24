"""Cross-rotation between crystal forms from intensities only. rot.py M|S1|S3 (M measured; S simulated controls)"""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import *
import warnings; warnings.filterwarnings('ignore')
import gemmi,numpy as np,sys,time,os
from scipy.special import sph_harm_y,spherical_jn
from scipy.ndimage import map_coordinates,maximum_filter
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot
D=DATA; forms=['4lzt','193l','8dz7','1aki','2fbb','1ps5']
def intens(p):
    b=gemmi.as_refln_blocks(gemmi.cif.read(D+p+'-sf.ent'))[0]; L=b.column_labels(); H=b.make_miller_array(); g=lambda n:b.make_float_array(n).astype(float)
    I=g('F_meas_au')**2 if 'F_meas_au' in L else g('intensity_meas') if 'intensity_meas' in L else np.nanmean(np.stack([g('pdbx_I_plus'),g('pdbx_I_minus')]),0)
    return b.cell,b.spacegroup,H,b.make_d_array(),I
def coefs(cell,sg,H,d,I,dmin,rs,lmax):
    ops=sg.operations(); asu=gemmi.ReciprocalAsu(sg); k=(d>=dmin)&(d<=10)&np.isfinite(I); acc={}
    for h,i in zip(H[k],I[k]):
        h=list(map(int,h))
        if not ops.is_systematically_absent(h): acc.setdefault(tuple(asu.to_asu(h,ops)[0]),[]).append(i)
    h=np.array(list(acc)); I=np.array([np.mean(v) for v in acc.values()]); s=np.sqrt([cell.calculate_1_d2(list(map(int,x))) for x in h]); eps=np.array([ops.epsilon_factor_without_centering(list(map(int,x))) for x in h])
    I=I/eps; o=np.argsort(s); E2=np.empty(len(I))
    for q in np.array_split(o,max(5,len(o)//150)): E2[q]=I[q]/I[q].mean()
    E2=np.minimum(E2,10)-1; W=np.array(cell.frac.mat); rots=[np.array(x.rot)/24. for x in ops.sym_ops]
    a=np.zeros((len(rs),lmax+1,2*lmax+1),complex)
    hh=np.concatenate([h@R for R in rots]); c=np.tile(E2,len(rots)); hh,ix=np.unique(np.rint(hh).astype(int),axis=0,return_index=True); c=c[ix]
    x=hh@W; sn=np.linalg.norm(x,axis=1); th=np.arccos(np.clip(x[:,2]/sn,-1,1)); ph=np.arctan2(x[:,1],x[:,0])
    sr=np.linspace(sn.min(),sn.max(),400)
    for l in range(4,lmax+1,2):
        J=spherical_jn(l,2*np.pi*np.outer(sr,rs)); u=(sn-sr[0])/(sr[1]-sr[0]); i=np.minimum(u.astype(int),398); f=(u-i)[:,None]; j=J[i]*(1-f)+J[i+1]*f; j*=c[:,None]
        for m in range(0,l+1):
            v=(-1)**(l//2)*(np.conj(sph_harm_y(l,m,th,ph))@j); a[:,l,lmax+m]=v; a[:,l,lmax-m]=(-1)**m*np.conj(v)
    return a/np.sqrt((abs(a)**2*(rs**2)[:,None,None]).sum())
_W={}
def wig(l):
    if l not in _W:
        m=np.arange(-l,l+1); s=.5*np.sqrt(l*(l+1)-m[:-1]*(m[:-1]+1)); Jy=np.diag(s/1j,-1)+np.diag(-s/1j,1); e,V=np.linalg.eigh(Jy); _W[l]=(m,e,V)
    return _W[l]
def dl(l,b): m,e,V=wig(l); return ((V*np.exp(-1j*b*e))@V.conj().T).real
class Pair:
    """C(R): R turns frame of b into frame of a"""
    def __init__(s,a,b,rs,lmax):
        s.L=lmax; s.K={l:np.einsum('nm,nk,n->mk',a[:,l,lmax-l:lmax+l+1].conj(),b[:,l,lmax-l:lmax+l+1],rs**2) for l in range(4,lmax+1,2)}
    def grid(s,n=72):
        N=2*n; beta=(np.arange(n+1))*np.pi/n; G=np.empty((n+1,N,N),np.float32)
        for i,b in enumerate(beta):
            F=np.zeros((N,N),complex)
            for l,K in s.K.items(): m=np.arange(-l,l+1)%N; F[np.ix_(m,m)]+=K*dl(l,b)
            G[i]=np.fft.fft2(F).real
        s.sd=np.sqrt(np.average(G**2,axis=0,weights=np.sin(beta)+1e-9).mean()); s.G=np.pad(G/s.sd,((0,0),(0,1),(0,1)),mode='wrap'); s.n=n; return s
    def look(s,R):
        e=Rot.from_matrix(R).as_euler('ZYZ'); al,be,ga=e.T if e.ndim>1 else e[:,None]; f=s.n/np.pi
        return map_coordinates(s.G,[be*f,(al%(2*np.pi))*f,(ga%(2*np.pi))*f],order=1,mode='nearest')
    def exact(s,R):
        al,be,ga=Rot.from_matrix(R).as_euler('ZYZ'); t=0
        for l,K in s.K.items(): m=np.arange(-l,l+1); t+=(np.exp(-1j*m*al)@(K*dl(l,be))@np.exp(-1j*m*ga)).real
        return t/s.sd
def ang(R): return np.degrees(np.arccos(np.clip((np.trace(R,axis1=-2,axis2=-1)-1)/2,-1,1)))
def symm(cell,sg): A=np.array(cell.orth.mat);B=np.array(cell.frac.mat); return np.array([A@(np.array(o.rot)/24.)@B for o in sg.operations().sym_ops])
def err(R,T,Sa,Sb): return min(ang(sa@T@sb.T@R.T) for sa in Sa for sb in Sb)
def joint(pairs,S,nf=6,npk=400,beam=400):
    """rotations Q_n (frame of 4lzt -> frame n); pairs[(i,j)] i<j: R turns j frame into i frame = Q_i Q_j^T"""
    cand=[None]
    for n in range(1,nf):
        P=pairs[0,n]; G=P.G[:,:-1,:-1]; pk=np.argwhere((G==maximum_filter(G,5,mode=('nearest','wrap','wrap')))&(G>2.0)); v=G[tuple(pk.T)]; o=np.argsort(-v)[:6*npk]
        e=pk[o][:,[1,0,2]]*np.pi/P.n; R=Rot.from_euler('ZYZ',e).as_matrix().transpose(0,2,1); keep=[]; seen=np.empty((0,3,3))
        for r in R:
            if len(seen)==0 or ang(np.einsum('kij,lj->kil',seen,r)).min()>4: keep.append(r); seen=np.concatenate([seen,S[n]@r])
            if len(keep)==npk: break
        cand.append(np.array(keep))
    best=[]
    for start in range(1,nf):
        order=[start]+[n for n in range(1,nf) if n!=start]; B=[({0:np.eye(3),start:q},pairs[0,start].look(q.T[None])[0]) for q in cand[start]]
        for n in order[1:]:
            new=[]
            c=cand[n]; s0=pairs[0,n].look(c.transpose(0,2,1))
            for st,sc in B:
                t=s0.copy()
                for i in st:
                    if i==0: continue
                    t+= pairs[i,n].look(np.einsum('ij,kjl->kil',st[i],c.transpose(0,2,1))) if i<n else pairs[n,i].look(np.einsum('kij,jl->kil',c,st[i].T))
                for k in np.argsort(-t)[:12]: new.append((sc+t[k],st,n,c[k]))
            new.sort(key=lambda q:-q[0]); B=[({**st,n:q},sc) for sc,st,n,q in new[:beam]]
        best+=B[:60]
    best.sort(key=lambda q:-q[1]); out=[]
    for st,sc in best:
        if all(any(min(ang(S[n]@st[n]@o[n].T))>6 for n in range(1,nf)) for o,_ in out): out.append((st,sc))
        if len(out)>=25: break
    return out
def refine(st,pairs,nf=6):
    f=lambda x:-sum(P.exact(Q(x,i)@Q(x,j).T) for (i,j),P in pairs.items()); Q=lambda x,n:np.eye(3) if n==0 else Rot.from_rotvec(x[3*n-3:3*n]).as_matrix()@st[n]
    x=np.zeros(3*nf-3)
    for h in (.04,.015):
        r=minimize(f,x,method='Powell',options=dict(maxiter=3,xtol=.002,ftol=1e-5,direc=np.eye(3*nf-3)*h)); x=r.x
    return {n:Q(x,n) for n in range(nf)},-r.fun
def truth():
    m=[]
    for p in forms: st=gemmi.read_structure(D+p+'.cif'); st.remove_alternative_conformations(); m.append(st[0]['A'].get_polymer())
    def sup(q,sel=None):
        A=[];B=[]
        for x,y in zip(m[0],q):
            if sel is None or sel(x.seqid.num):
                a,b=x.find_atom('CA','*'),y.find_atom('CA','*')
                if a and b: A.append(a.pos.tolist());B.append(b.pos.tolist())
        A,B=np.array(A),np.array(B); return Rot.align_vectors(B-B.mean(0),A-A.mean(0))[0].as_matrix()
    beta=lambda n:40<=n<=88
    return [sup(q) for q in m],[sup(q,beta) for q in m],[sup(q,lambda n:not beta(n)) for q in m]
