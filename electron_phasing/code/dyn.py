"""Many-beam simulation of rotation electron diffraction. Conventions:
potential V(r)=sum U_g exp(2 pi i g.r), wave exp(2 pi i k.r), S_g=(K^2-|k0+g|^2)/(2K)."""
import numpy as np
LAM=0.0251; K=1/LAM; GAMMA=1+200/511.0
# Peng et al. 5-gaussian electron scattering factors (elastic, s up to 2)
EF={'C':([0.0893,0.2563,0.7570,1.0487,0.3575],[0.2465,1.7100,6.4094,18.6113,50.2523]),
    'N':([0.1022,0.3219,0.7982,0.8197,0.1715],[0.2451,1.7481,6.1925,17.3894,48.1431]),
    'O':([0.0974,0.2921,0.6910,0.6990,0.2039],[0.2067,1.3815,4.6943,12.7105,32.4726]),
    'S':([0.2497,0.5628,1.3899,2.1865,0.7715],[0.2681,1.6711,7.0267,19.5377,50.3888])}
def fe(el,s2):
    a,b=EF[el]; return sum(x*np.exp(-y*s2) for x,y in zip(a,b))
def bmat(cell):
    a,b,c,al,be,ga=cell; al,be,ga=np.radians([al,be,ga])
    v=np.sqrt(1-np.cos(al)**2-np.cos(be)**2-np.cos(ga)**2+2*np.cos(al)*np.cos(be)*np.cos(ga))
    M=np.array([[a,b*np.cos(ga),c*np.cos(be)],[0,b*np.sin(ga),c*(np.cos(al)-np.cos(be)*np.cos(ga))/np.sin(ga)],[0,0,c*v/np.sin(ga)]])
    return np.linalg.inv(M).T, abs(np.linalg.det(M))   # reciprocal basis columns: q=B h
def hkls(B,d):
    q=1/d; n=[int(q*np.linalg.norm(np.linalg.inv(B).T[:,i]))+1 for i in range(3)]
    H=np.stack(np.meshgrid(*[np.arange(-m,m+1) for m in n],indexing='ij'),-1).reshape(-1,3)
    return H[np.linalg.norm(H@B.T,axis=1)<=q]
def structure_factors(H,B,xyz,els,Biso):
    s2=(np.linalg.norm(H@B.T,axis=1)/2)**2; F=np.zeros(len(H),complex)
    for e in set(els):
        x=xyz[els==e]; F+=fe(e,s2)*np.exp(-2j*np.pi*(H@x.T)).sum(1)
    return F*np.exp(-Biso*s2)
def rotv(axis,phi):
    x,y,z=axis; C=np.array([[0,-z,y],[z,0,-x],[-y,x,0]]); return np.eye(3)+np.sin(phi)*C+(1-np.cos(phi))*C@C
