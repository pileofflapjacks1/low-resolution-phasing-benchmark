"""scan: coupled copies, gamma ramped from 0 over the run at fixed T, then cooled with the coupling kept"""
from cpl import *; import time
from multiprocessing import Pool
h=sys.argv[1]; sw=int(sys.argv[2]); P,o=data(h,1024); E=Eng(P,o); J=Judge(P,o); pins=pin(E)
def one(a):
    T,g,s=a; z=E.rand(s); z[pins]=1.; E.cen[pins]=2; gam=g*E.loc/32*np.r_[np.linspace(0,1,sw),np.ones(100)]; Tl=np.r_[np.full(sw,T),np.linspace(T,.05,100)]*E.loc; z=E.run(z,Tl,s,gam)
    return T,g,energies(E,z),J(z),float(np.mean(abs(z.mean(1))))
if __name__=='__main__':
    jobs=[(T,g,100+i) for i,(T,g) in enumerate([(T,g) for T in map(float,sys.argv[3].split(',')) for g in map(float,sys.argv[4].split(','))])]; t=time.time()
    with Pool(4) as p:
        for T,g,e,c,a in p.imap(one,jobs): i=e.argmax(); print(h,'T',T,'gamma',g,'solved %d of 32'%(c>.4).sum(),'top %.0f cc %.2f'%(e[i],c[i]),'cc max %.2f'%c.max(),'agreement %.2f'%a,round(time.time()-t),'s',flush=True)
