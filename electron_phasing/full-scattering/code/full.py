"""full.py : many-beam rocking-curve intensities. dpsi/dt = 2 pi i (diag(S) + U/2K) psi"""
import sys,os; os.environ['OMP_NUM_THREADS']='1'; sys.path[:0]=['/home/user/pk/code','/home/user/fs']; from gate import *; import time
os.chdir('/home/user/fs')
from multiprocessing import get_context
K=1/.0251; GAMMA=1+200/511.0
def gam(T,n=12): t=T*np.linspace(.1,3.5,n); w=t*np.exp(-2*t/T); return t,w/w.sum()
x_=np.linspace(-1,1,25); GR=.0004*np.sinh(x_*3.0)          # rocking positions in S (1/A), dense at the crossing, out to +-.004
GW=np.gradient(GR); YN=np.random.default_rng(0).permutation(np.sort(np.random.default_rng(1).normal(size=25)))
class Full:
    def __init__(s,P,phi):
        s.P=P; s.H=P['H']; s.Hf=s.H.astype(float); s.N=np.abs(s.H).max(0); s.tab=-np.ones(2*(2*s.N)+1,int); s.tab[tuple((s.H+2*s.N).T)]=np.arange(len(s.H)); s.ph=np.exp(1j*(P['s']*phi[P['uidx']]+2*np.pi*P['d'])); s.uh=P['u'][P['uidx']]; s.phi=phi
    def withphase(s,phi): return s.uh*np.exp(1j*(s.P['s']*phi[s.P['uidx']]+2*np.pi*s.P['d']))
    def beams(s,j,nb):
        O=s.P['OB']; c=O['ci'][j]; k0=s.P['k0s'][c]; ax=s.P['axs'][c]; ax2=s.P['ax2s'][c]; q=s.Hf@O['AR'][j].T; k=k0+q; S=(K*K-(k**2).sum(1))/(2*K); D=-(k*np.cross(ax,q)).sum(1)/K; E=-(k*np.cross(ax2,q)).sum(1)/K; g=O['hi'][j]
        E=E-D*E[g]/D[g]; i=np.where(abs(S)<.012)[0]; i=i[i!=g]; dd=s.H[g]-s.H[i]; r=s.tab[tuple((dd+2*s.N).T)]; ug=np.where(r>=0,s.uh[r],0); wt=s.uh[i]*ug/(abs(S[i])+3e-4)+.15*(s.uh[i]**2+ug**2)/(abs(S[i])+3e-4)
        i=i[np.argsort(-wt)[:nb-2]]; return np.r_[g,i],S,D,E
    def run(s,j,sets,Ts,moss,nb=50,scale=1.):
        """sets: list of complex u arrays over H; returns [set][mos][T] integrated intensity, in u^2 units per unit thickness... divided by the angle factor"""
        b,S,D,E=s.beams(j,nb); n=len(b)+1; HH=np.vstack([[0,0,0],s.H[b]]); d=HH[:,None]-HH[None]; ok=(abs(d)<=2*s.N).all(-1); r=np.where(ok,s.tab[tuple((np.where(ok[...,None],d,0)+2*s.N).transpose(2,0,1))],-1); Sb=np.r_[0,S[b]];Db=np.r_[0,D[b]];Eb=np.r_[0,E[b]]; Sb[1]=0; out=np.zeros((len(sets),len(moss),len(Ts)))
        for a,U in enumerate(sets):
            M=np.where(r>=0,U[r],0)*scale; M=(M+M.conj().T)/2
            for m,mo in enumerate(moss):
                diag=Sb[None]+np.outer(GR/Db[1],Db)+np.outer(YN*mo,Eb); A=np.repeat(M[None],len(GR),0); A[:,np.arange(n),np.arange(n)]=diag; w,v=np.linalg.eigh(A); c=v[:,1,:]*v[:,0,:].conj()
                for t_,T in enumerate(Ts): t,wt=gam(T); I=abs(np.einsum('pk,pkt->pt',c,np.exp(2j*np.pi*w[...,None]*t)))**2; out[a,m,t_]=(I@wt)@GW
        return out
def load(fn,ref,seed=1):
    P=pickle.load(open(fn,'rb')); phi,Fc,ok=truth(P,2.9,ref); return P,phi,ok
