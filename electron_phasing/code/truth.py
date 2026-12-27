"""Structure factors of the deposited model; used ONLY to judge finished maps."""
import numpy as np
from dyn import *
def model(fn):
    x=[];e=[];b=[];o=[];cell=None
    for l in open(fn):
        if l.startswith('CRYST1'): cell=[float(l[6+9*i:15+9*i]) for i in range(3)]+[float(l[33+7*i:40+7*i]) for i in range(3)]; sg=l[55:66]
        if l[:6] in('ATOM  ','HETATM') and l[76:78].strip() in EF: x.append([float(l[30+8*i:38+8*i]) for i in range(3)]);e.append(l[76:78].strip());o.append(float(l[54:60]));b.append(float(l[60:66]))
    return cell,sg,np.array(x),np.array(e),np.array(o),np.array(b)
def fc(fn,H):
    cell,sg,x,e,o,b=model(fn); B,V=bmat(cell); f=x@B   # fractional = B^T x
    f=np.vstack([f,f*[-1,1,-1]+[0,.5,0]]); e=np.r_[e,e];o=np.r_[o,o];b=np.r_[b,b]; s2=(np.linalg.norm(H@B.T,axis=1)/2)**2; F=np.zeros(len(H),complex)
    for i in range(0,len(f),50):
        s=slice(i,i+50); F+=(np.array([fe(k,s2) for k in e[s]]).T*o[s]*np.exp(-np.outer(s2,b[s]))*np.exp(-2j*np.pi*(H@f[s].T))).sum(1)
    return F
