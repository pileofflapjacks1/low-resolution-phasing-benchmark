import os,sys; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import *
import pack; from pack import *
src=sys.argv[1] if len(sys.argv)>1 else 'S3'
z0=np.load(WORK+'prep_3.0.npz'); S2=z0['info'][:,1]; FO=z0['info'][:,0]; amp=abs(z0['M'] if src=='M' else z0['S3'])/z0['info'][:,2]
X=shape(20000); f=FM[5]; k=FO==5; H=f['H'];s2=S2[k];o=amp[k]; hc=H@f['fr']
q=np.load(WORK+'face.npz')['q']; R=Rot.from_quat(q).as_matrix(); a=np.degrees(np.arccos(np.clip((np.einsum('kij,ij->k',R,R[0])-1)/2,-1,1)))
dy=[min(x,1e9) for x in a]
for lo in(15,12,10,8):
    j=s2<=1/lo**2; P=hc[j]; oo=o[j]; cc=np.empty(len(R))
    for i,r in enumerate(R):
        c=abs(np.exp(2j*np.pi*(X@(r.T@P.T))).sum(0)); cc[i]=np.corrcoef(c,oo)[0,1]
    t=np.argsort(-cc); print(src,'d>%d n=%d truth cc %.2f rank %d; best cc %.2f; top angles'%(lo,j.sum(),cc[0],(cc>cc[0]).sum(),cc.max()),[(int(a[i]),round(cc[i],2)) for i in t[:14]],flush=True)
# packing selectivity at the true facing
pack.X0=shape(17500); O=trueO()
for p,g,qq in zip(forms,F,Qn):
    ov,_=g.overlap(pack.X0@(qq@O).T); print(p,'share of centres with clash <2,5,10%%: %s'%[round(float((ov<x).mean()),4) for x in(.02,.05,.1)],'grid',g.dim,'clash at true centre %.3f'%ov[np.argmin(np.linalg.norm(((g.T/g.dim-(FM[forms.index(p)]['fr']@FM[forms.index(p)]['t'])+.5)%1-.5)@g.orth.T,axis=1))])
