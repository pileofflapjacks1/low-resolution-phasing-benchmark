"""omit test: residues lo2-hi2 are deleted from the model; are they in the map?  density (in sigma) at the true atoms of the deleted part"""
from post import *
def atoms(lo,hi):
    x=[]
    for l in open('/home/user/ed/ref/pdb9pis.ent'):
        if l[:4]=='ATOM' and l[76:78].strip()!='H' and l[16] in ' A' and l[21]=='A' and lo<=int(l[22:26])<=hi: x.append([float(l[30+8*i:38+8*i]) for i in range(3)])
    return np.array(x)@np.linalg.inv(np.linalg.inv(Bm)).T if False else np.array(x)@Bm   # fractional
def dens(m,J,x):
    H=J.H; X=J.F*m; _,s=cc(H,X,J.T); X=X*np.exp(2j*np.pi*(H@np.array(s))); w=np.where((H[:,1]==0),1.,2.); sd=np.sqrt(2*(abs(X)**2).sum()); 
    # both y mates through full sum
    H2=np.vstack([H,H*[-1,1,-1]]); X2=np.concatenate([X,X*np.exp(1j*np.pi*(H[:,1]%2))]); k=np.ones(len(H2)); k[len(H):]=(H[:,1]!=0)&((H[:,0]!=0)|(H[:,2]!=0)); 
    r=(k*X2*np.exp(-2j*np.pi*(x@H2.T)*SG)).real.sum(1); g=np.random.default_rng(0).random((4000,3)); b=(k*X2*np.exp(-2j*np.pi*(g@H2.T)*SG)).real.sum(1); return ((r-b.mean())/b.std()).mean()
SG=-1
def fulltest(P,o,mod,L,lo2,hi2,T=2.5,seed=3):
    J=Judge(P,o);E=Eng(P,o);Es=Eng(scramble(P,5),o); f=phases(P,mod,*L[0][1:]); fld=prior(P,f)[0][o]; m0=fom(fld,P['cen'][o]); m,_=sample(E,T,fld,500,150,seed); ms,_=sample(Es,T,fld,500,150,seed); x=atoms(lo2,hi2)
    for n,a in (('model',m0),('combined',m),('scrambled',ms),('true',J.T/abs(J.T))): print('   %-9s err %.1f cc %.3f density at left-out atoms %.2f, all atoms %.2f'%(n,werr(a,J),mapcc(a,J),dens(a,J,x),dens(a,J,atoms(1,46))),flush=True)
if __name__=='__main__':
    # place with the whole model, then delete residues lo-hi before phasing, and test the map there
    half,fn=sys.argv[1:3]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%half,'rb')); x,e,b,r=read(fn); L=place(P,(x,e,b,r),nrot=4000,ntop=16,seed=1); print(half,fn,'fit %.3f, next different %.3f'%(L[0][0],[l[0] for l in L if l[0]<L[0][0]-.01][0]),flush=True)
    for a in sys.argv[3:]:
        lo,hi=map(int,a.split('-')); k=(r<lo)|(r>hi); print('  left out',a,(~k).sum(),'of',len(k),'atoms'); fulltest(P,ordering(P,1024),(x[k],e[k],b[k],r[k]),L,lo or 1,hi or 46)
