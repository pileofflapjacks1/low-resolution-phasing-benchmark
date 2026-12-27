"""coupled copies: origin pinned by three phases chosen from indices and connectivity only, consensus pull gamma"""
from vec import *; import time
def pin(E):
    H=E.P['Hu'][E.o]; deg=np.diff(E.full[0]); o=np.argsort(-deg); c=E.cen>0; pick=[]
    a=[i for i in o if c[i] and H[i,0]%2==1 and H[i,2]%2==0]; b=[i for i in o if c[i] and H[i,2]%2==1 and H[i,0]%2==0]; d=[i for i in o if (not c[i]) and abs(H[i,1])==1]
    return [a[0],b[0],d[0]]
def coupled(E,T,g,sweeps,seed,pins):
    z=E.rand(seed); z[pins]=1.; cen=E.cen.copy(); E.cen[pins]=2
    gam=g*E.loc/32*np.minimum(1,np.arange(sweeps)/(sweeps/2)); z=E.run(z,np.full(sweeps,T*E.loc),seed,gam); z=E.quench(z,T*E.loc,seed+1); E.cen[:]=cen; return z
if __name__=='__main__':
    from multiprocessing import Pool
    h=sys.argv[1]; sw=int(sys.argv[2]); T=float(sys.argv[3]); gs=[float(x) for x in sys.argv[4].split(',')]; P,o=data(h,1024); E=Eng(P,o); J=Judge(P,o); pins=pin(E); print(h,'pinned',P['Hu'][o][pins].tolist(),flush=True)
    def one(a): g,s=a; z=coupled(E,T,g,sw,s,pins) if g>=0 else coupled(E,T,-g,sw,s,pins); a=float(np.mean(abs(z.mean(1)))); return g,energies(E,z),J(z),a
    t=time.time()
    with Pool(4) as p:
        for g,e,c,a in p.imap(one,[(g,11+i) for i,g in enumerate(gs)]): i=e.argmax(); print(h,'T',T,'gamma',g,'solved %d of 32'%(c>.4).sum(),'top %.0f cc %.2f median %.0f'%(e[i],c[i],np.median(e)),'cc range %.2f-%.2f'%(c.min(),c.max()),'agreement %.2f'%a,flush=True)
    print(round(time.time()-t),'s')
