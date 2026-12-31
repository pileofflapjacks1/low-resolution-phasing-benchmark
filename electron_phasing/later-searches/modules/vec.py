"""vec.py : fast search with 32 copies side by side"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *; import ctypes
R_=32; _l=ctypes.CDLL('/home/user/ed/sweep.so'); _tab=np.load('/home/user/ed/sig2tab.npy')
class Eng:
    def __init__(s,P,o):
        s.P=P;s.o=o; a=compactn(P,o); s.n=len(o); s.cen=P['cen'][o].astype(np.uint8); s.a=[a[0].astype(np.int64),a[1].astype(np.int32),a[2].astype(np.int32)]+[x.astype(np.float32) for x in a[3:6]]+[a[6].real.astype(np.float32),a[6].imag.astype(np.float32)]; s.full=a
        p=np.asarray(a[0]); s.loc=float(np.median([abs(a[6][p[i]:p[i+1]]).max(initial=0) for i in range(s.n//4)])); s.f0=float(np.sqrt((abs(a[6])**2).sum()/2/s.n))
    def rand(s,seed): 
        r=np.random.default_rng(seed); z=np.exp(2j*np.pi*r.random((s.n,R_))); c=s.cen>0; z[c]=np.sign(r.random((c.sum(),R_))-.5); return z
    def run(s,z,T,seed,gam=None):
        T=np.asarray(T,np.float32); T=np.ascontiguousarray(np.repeat(T[:,None],R_,1) if T.ndim==1 else T); X=np.ascontiguousarray(z.real,np.float32).copy();Y=np.ascontiguousarray(z.imag,np.float32).copy(); g=np.zeros(len(T),np.float32) if gam is None else np.asarray(gam,np.float32)
        p=lambda x:x.ctypes.data_as(ctypes.c_void_p); _l.sweep(s.n,p(s.cen),*[p(x) for x in s.a],p(X),p(Y),len(T),p(T),p(g),p(_tab),ctypes.c_uint64(seed)); return X+1j*Y
    def q(s,z):   # score of each copy
        _,o1,o2,s0,s1,s2,W=s.full; i=np.repeat(np.arange(s.n),np.diff(s.full[0])); out=np.zeros(z.shape[1])
        for r in range(z.shape[1]): c=z[:,r]; a=c[i];b=c[o1];d=c[o2]; f=lambda v,g:v.real+1j*g*v.imag; out[r]=(W*f(a,s0)*f(b,s1)*f(d,s2)).real.sum()/3
        return out
    def phi(s,z1): f=np.zeros(s.P['nu']); f[s.o]=np.angle(z1); return f
    def quench(s,z,T,seed): return s.run(z,np.linspace(T,.03*T,80),seed)
def data(h,n):
    if h[0]=='t':
        from sspence.response import convert
        N,k=map(int,h[2:].split('_')); r=np.random.default_rng(k); tb=[]
        for q in 'AB': T=pickle.load(open('/home/user/ed/out/tab_%s.pkl'%q,'rb')); T['names']=np.array([q+str(m) for m in T['names']]); T['free']=T['free']|~np.isin(T['scan'],r.permutation(20)[:N//2]); tb.append(T)
        d,t=convert(tb,None,cell=tb[0]['cell']); P=topack(d,t); o=d['order'][:n]; return P,o[np.isin(o,P['tri'][abs(P['W'])>0])]
    P=pickle.load(open('/home/user/ed/out/%s.pkl'%h,'rb')); return P,ordering(P,n)
def energies(E,z):
    X=np.ascontiguousarray(z.real,np.float32);Y=np.ascontiguousarray(z.imag,np.float32); out=np.zeros(R_); p=lambda x:x.ctypes.data_as(ctypes.c_void_p); _l.energy(E.n,*[p(x) for x in E.a],p(X),p(Y),p(out)); return out
def pt(E,Tlo,Thi,rounds,k,seed,z=None,log=None):
    """parallel tempering: 32 copies on a geometric temperature ladder, neighbour swaps after every k sweeps"""
    T=Tlo*(Thi/Tlo)**(np.arange(R_)/(R_-1)); z=E.rand(seed) if z is None else z; acc=np.zeros(R_-1); best=(-1e9,None); rng=np.random.default_rng(seed)
    for t in range(rounds):
        z=E.run(z,np.tile(T,(k,1)),seed*7919+t); e=energies(E,z)
        for i in range(t%2,R_-1,2):
            if rng.random()<np.exp(min(0,(e[i+1]-e[i])*(1/T[i]-1/T[i+1]))): z[:,[i,i+1]]=z[:,[i+1,i]]; e[[i,i+1]]=e[[i+1,i]]; acc[i]+=1
        if e[0]>best[0]: best=(e[0],z[:,0].copy())
        if log and t%log==0: log_(E,t,e,z,acc/(t+1))
    return best,z,acc/rounds
def log_(E,t,e,z,acc):
    print(t,'E0 %.0f'%e[0],'min acc %.2f'%acc.min(),'cc of 4 coldest',[truecc(E.P,E.phi(z[:,r]),E.o) for r in range(4)],flush=True)
class Judge:
    """uses the known structure, for development only"""
    def __init__(s,P,o): s.H=P['Hu'][o]; s.F=P['F'][o]; s.T=fc('/home/user/ed/ref/pdb9pis.ent',s.H)
    def __call__(s,z): return np.array([cc(s.H,s.F*np.exp(1j*np.angle(z[:,r])),s.T)[0] for r in range(z.shape[1])])
def dwell(E,Tr,sweeps,seed):
    z=E.run(E.rand(seed),np.full(sweeps,Tr*E.loc),seed); return E.quench(z,Tr*E.loc,seed+1)
