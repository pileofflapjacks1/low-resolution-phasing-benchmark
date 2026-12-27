"""rebuild the triplet weights with a factor on each three-beam path"""
from lik import *
def rebuild(P,fac):
    B=P['OB']; nu=P['nu']; val=B['g'][B['jj']]*B['C']*fac*np.exp(1j*B['ph']); tri=np.stack([B['fa'],B['fq'],B['fg']],1); sgn=np.stack([B['sa'],B['sq'],B['sG']],1)
    o=np.argsort(tri,1); tri=np.take_along_axis(tri,o,1);sgn=np.take_along_axis(sgn,o,1); f=sgn[:,0]<0; val[f]=val[f].conj(); sgn[f]*=-1
    code=((tri[:,0].astype(np.int64)*nu+tri[:,1])*nu+tri[:,2])*4+(sgn[:,1]>0)*2+(sgn[:,2]>0); uc,ix,inv=np.unique(code,return_index=True,return_inverse=True)
    W=np.zeros(len(uc),complex); np.add.at(W,inv,val); pw=np.zeros(len(uc)); np.add.at(pw,inv,np.abs(B['C']*fac)**2/B['v'][B['jj']])
    Q=dict(P); Q.update(tri=tri[ix],sgn=sgn[ix],W=W,pw=pw); return Q
def zt(P,o,phi):
    ins=np.zeros(P['nu'],bool); ins[o]=True; m=ins[P['tri']].all(1); W=P['W'][m]; return score(P,phi,o)/np.sqrt((abs(W)**2).sum()/2)
def truekappa(P,lab,o):
    B=P['OB']; J=Judge(P,o); f=np.zeros(P['nu']); f[o]=np.angle(J.T); ins=np.zeros(P['nu'],bool); ins[o]=True; m=ins[B['fa']]&ins[B['fq']]&ins[B['fg']]
    z=B['C']*np.exp(1j*(B['sa']*f[B['fa']]+B['sq']*f[B['fq']]+B['sG']*f[B['fg']]+B['ph'])); z[~m]=0; w=B['w']; e=B['e']; n=len(e); jj=B['jj']; K=lab.max()+1; M=np.zeros((n,K)); np.add.at(M,(jj,lab),z.real); A=(M*w[:,None]).T@M; return np.linalg.solve(A+1e-9*np.eye(K),(M*w[:,None]).T@e)
def freekappa(P):
    """phase-free: excess residual variance per crystal against predicted modulation variance"""
    B=P['OB']; jj=B['jj']; n=len(B['e']); iv=np.bincount(jj,abs(B['C'])**2,n)/2; ci=B['ci']; K=ci.max()+1; k=np.zeros(K)
    base=B['v']-.3*iv
    for c in range(K):
        m=ci==c; w=1/(base[m]+.3*iv[m])**2; A=np.c_[base[m],iv[m]]; x=np.linalg.lstsq(A*np.sqrt(w)[:,None],B['e'][m]**2*np.sqrt(w),rcond=None)[0]; k[c]=np.sqrt(max(x[1],0))
    return k
if __name__=='__main__':
    h=sys.argv[1]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%h,'rb')); o=ordering(P,1024); J=Judge(P,o); f=np.zeros(P['nu']); f[o]=np.angle(J.T); B=P['OB']; ci=B['ci'][B['jj']]
    print('original z %.1f'%zt(P,o,f), 'rebuilt same %.1f'%zt(rebuild(P,1.),o,f))
    kt=truekappa(P,B['ci'][B['jj']],o); kf=freekappa(P); print('true kappa',kt.round(2)); print('free kappa',kf.round(2),'corr',np.corrcoef(kt,kf)[0,1].round(2))
    aC=abs(B['C']); 
    for nm,fac in (('true crystal kappa',np.clip(kt,0,None)[ci]),('free crystal kappa',kf[ci]),('cap |C| at median',np.minimum(1,np.median(aC)/aC)),('cap |C| at 90%',np.minimum(1,np.quantile(aC,.9)/aC)),('free kappa + cap 90%',kf[ci]*np.minimum(1,np.quantile(aC,.9)/aC))):
        Q=rebuild(P,fac); print(nm,'truth z %.1f'%zt(Q,o,f),flush=True)
