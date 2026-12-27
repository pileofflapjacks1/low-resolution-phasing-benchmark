from vec import *; import time
from multiprocessing import Pool
h=sys.argv[1]; P,o=data(h,1024); E=Eng(P,o); J=Judge(P,o); chunk=int(sys.argv[3]); nch=int(sys.argv[4])
def one(T):
    z=E.rand(int(T*1000)); out=[]
    for c in range(nch): z=E.run(z,np.full(chunk,T*E.loc),c*31+int(T*1000)); out.append((c+1)*chunk) ; out.append(int((J(z)>.3).sum()))
    return T,out
if __name__=='__main__':
    t=time.time()
    with Pool(4) as p:
        for T,out in p.imap(one,[float(x) for x in sys.argv[2].split(',')]): print(h,'T/loc',T,'(sweeps, lanes with cc>0.3):',list(zip(out[::2],out[1::2])),flush=True)
    print(round(time.time()-t),'s')
