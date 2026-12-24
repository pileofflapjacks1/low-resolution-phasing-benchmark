import os,sys; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import *
import pack; from pack import *
pack.X0=shape(17500)
def grid(n): # quasi-uniform rotations
    from scipy.stats import qmc; u=qmc.Sobol(3,seed=1,scramble=True).random(n); a,b,c=u.T
    return np.stack([np.sqrt(1-a)*np.sin(2*np.pi*b),np.sqrt(1-a)*np.cos(2*np.pi*b),np.sqrt(a)*np.sin(2*np.pi*c),np.sqrt(a)*np.cos(2*np.pi*c)],1)
if __name__=='__main__':
    q=np.concatenate([[Rot.from_matrix(trueO()).as_quat()],grid(4096)]); t=time.time()
    with Pool(4) as p: r=np.array(p.map(one,q,chunksize=32))
    np.savez(WORK+'face.npz',q=q,r=r); print('%.0fs'%(time.time()-t))
    ov=r[:,::2]; se=r[:,1::2]; print('forms',forms); print('truth: clash',ov[0].round(3),'self',se[0].round(3)); S=ov.sum(1)+(se).sum(1)
    R=Rot.from_quat(q).as_matrix(); a=ang=np.degrees(np.arccos(np.clip((np.einsum('kij,ij->k',R,R[0])-1)/2,-1,1)))
    o=np.argsort(S); print('rank of truth',(S<S[0]).sum(),'S truth %.3f'%S[0]); print('best',[(round(S[i],3),int(a[i])) for i in o[:25]]); print('within 15 deg ranks',[(int(np.where(o==i)[0][0]),int(a[i])) for i in np.where(a<18)[0]])
