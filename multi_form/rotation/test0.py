from rot import *
rng=np.random.default_rng(0); L=12; rs=np.array([5.,8.])
# check conventions: random band-limited real function, b = a rotated
a=np.zeros((2,L+1,2*L+1),complex)
for l in range(4,L+1,2):
    for m in range(l+1): v=rng.normal(size=2)+1j*rng.normal(size=2)*(m>0); a[:,l,L+m]=v; a[:,l,L-m]=(-1)**m*v.conj()
R=Rot.from_rotvec([.7,-.4,1.1]).as_matrix(); al,be,ga=Rot.from_matrix(R).as_euler('ZYZ'); b=np.zeros_like(a)
for l in range(4,L+1,2): m=np.arange(-l,l+1); Dm=np.exp(-1j*m*al)[:,None]*dl(l,be)*np.exp(-1j*m*ga); b[:,l,L-l:L+l+1]=a[:,l,L-l:L+l+1]@Dm.T
def ev(c,x): th=np.arccos(x[2]);ph=np.arctan2(x[1],x[0]); return sum(c[0,l,L+m]*sph_harm_y(l,m,th,ph) for l in range(4,L+1,2) for m in range(-l,l+1)).real
x=rng.normal(size=3);x/=np.linalg.norm(x); print('b(Rx)=a(x)?',ev(b,R@x),ev(a,x)); P=Pair(b,a,rs,L).grid(72); print('peak at R: exact',P.exact(R),'look',P.look(R[None])[0],'max grid',P.G.max(),'at R^T',P.exact(R.T))
T,Tb,Ta=truth(); print('truth definition spread (deg, whole vs beta / alpha domain):',[(round(float(ang(x@y.T)),1),round(float(ang(x@z.T)),1)) for x,y,z in zip(T,Tb,Ta)])
