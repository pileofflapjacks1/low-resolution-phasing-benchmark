"""aj.py : judge the authors' program on halves A and B; the deposited models are used only here."""
import sys; sys.path.insert(0,'/home/user/ed/code'); from truth import *; from pipe import cc
def L(p): z=np.load(p,allow_pickle=False); return z
def vs(p,ent,n=None):
    z=L(p); H=z['hkl'].astype(int); X=z['amplitude']*np.exp(1j*z['phi']); T=fc(ent,H); 
    if n is not None: k=z['confidence'].argsort()[::-1][:n]; H,X,T=H[k],X[k],T[k]
    r=lambda A:round(float(cc(H,X,A)[0]),3); amp=np.corrcoef(abs(X),abs(T))[0,1]; return dict(same=r(T),mirror=r(T.conj()),ampcorr=round(amp,3),phase_only=round(float(cc(H,np.exp(1j*np.angle(X)),np.exp(1j*np.angle(T)))[0]),3),n=len(H))
R='/home/user/ed/ref/'
if __name__=='__main__':
    for d in sys.argv[1:]:
        for a in('measured','shuffle'):
            for e in('pdb1ejg.ent','pdb9pis.ent'): print(d,a,e,vs('%s/%s.npz'%(d,a),R+e))
