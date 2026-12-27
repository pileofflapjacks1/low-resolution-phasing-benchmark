"""development: how much of the right answer must be supplied before the rest follows (20 crystals)"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *; import fast
from sspence.response import convert
from multiprocessing import Pool
h=sys.argv[1]; T=pickle.load(open('/home/user/ed/out/tab_%s.pkl'%h,'rb')); d,t=convert([T]); P=topack(d,t); o=d['order'][:1024]; arr=compactn(P,o); F=np.angle(fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])); tr=np.exp(1j*F[o]); C=P['cen'][o]; big=1e4
def one(a):
    kind,x,s=a; r=np.random.default_rng(s); z=np.where(C,np.sign(r.random(1024)-.5),np.exp(2j*np.pi*r.random(1024))).astype(complex)
    if kind=='top': k=np.arange(x)
    if kind=='rand': k=r.permutation(1024)[:x]
    if kind=='noisy': k=np.arange(1024); 
    z[k]=tr[k]
    if kind=='noisy': z=np.where(C,np.where(r.random(1024)<x/200,-1,1)*tr,tr*np.exp(1j*np.radians(x)*r.normal(size=1024)))
    z=fast.heat(1024,C,*arr,np.r_[np.linspace(1.9,1.2,600),np.linspace(1.2,.05,100)],z,s); f=np.zeros(P['nu']); f[o]=np.angle(z); return score(P,f,o),truecc(P,f,o)
for kind,xs in (('top',(32,64,128,256,512)),('rand',(128,256,512)),('noisy',(50,60,70,80,90))):
    with Pool(3) as p:
        for x in xs: R=p.map(one,[(kind,x,s) for s in range(6)]); print(kind,x,[(round(a),b) for a,b in R],flush=True)
