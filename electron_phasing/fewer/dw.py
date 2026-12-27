from vec import *; import time
from multiprocessing import Pool
h=sys.argv[1]; sw=int(sys.argv[2]); Ts=[float(x) for x in sys.argv[3].split(',')]; n=int(sys.argv[5]) if len(sys.argv)>5 else 1024; P,o=data(h,n); E=Eng(P,o); J=Judge(P,o)
def one(a): T,s=a; z=dwell(E,T,sw,s); return T,energies(E,z),J(z)
if __name__=='__main__':
    t=time.time()
    with Pool(4) as p: R=p.map(one,[(T,s) for T in Ts for s in range(int(sys.argv[4]))])
    for T in Ts:
        e=np.concatenate([r[1] for r in R if r[0]==T]); c=np.concatenate([r[2] for r in R if r[0]==T]); i=e.argmax(); print(h,n,'T/loc',T,'sweeps',sw,'solved %d of %d'%((c>.4).sum(),len(c)),'top score %.0f cc %.2f | median %.0f'%(e[i],c[i],np.median(e)),'best wrong %.0f'%e[c<.4].max(),'best right %.0f'%(e[c>.4].max() if (c>.4).any() else 0),flush=True)
    print(round(time.time()-t),'s')
