"""development on set 1 halves: place a model, start the search from its phases, compare before / after / scrambled"""
import pickle,time; from mr import *; from vec import *; from rew import rebuild
def scramble(P,seed):
    B=P['OB']; r=np.random.default_rng(seed); z=B['e']/np.sqrt(B['v']); fam=B['fam']
    k=np.lexsort((r.random(len(z)),fam)); o=np.argsort(fam,kind='stable'); y=np.empty(len(z)); y[o]=z[k]; e=y*np.sqrt(B['v']); w=1/(B['v']+e*e/8); mu=B['mu']; g=w*e; g-=w*mu*(np.bincount(fam,mu*g,P['nu'])/np.maximum(np.bincount(fam,w*mu*mu,P['nu']),1e-30))[fam]; Q=dict(P);Q['OB']=dict(B,g=g); return rebuild(Q,1.)
def go(E,f,T,sw=600,seed=1):
    z=np.repeat(np.exp(1j*np.angle(f[E.o]))[:,None],32,1); c=E.cen>0; z[c]=np.where(z[c].real>=0,1.,-1.); return E.quench(E.run(z,np.full(sw,T*E.loc),seed),T*E.loc,seed+1)
def err(z,J,P,o):   # mean phase error after best origin, amplitude weighted
    H=J.H; X=J.F*np.exp(1j*np.angle(z)); _,s=cc(H,X,J.T); return float(np.average(np.degrees(abs(np.angle(z*J.T.conj()*np.exp(2j*np.pi*(H@np.array(s)))))),weights=J.F))
if __name__=='__main__':
    half=sys.argv[1]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%half,'rb')); o=ordering(P,1024); J=Judge(P,o); E=Eng(P,o); Ps=scramble(P,5); Es=Eng(Ps,o)
    for n in sys.argv[2:]:
        fn,lo,hi=n.split(':'); mod=read(fn,int(lo),int(hi)); L=place(P,mod,nrot=8000,ntop=24); keep=[]
        for l in L:   # distinct placements
            f=phases(P,mod,*l[1:]); z=np.exp(1j*np.angle(f[o]))
            if all(cc(J.H,J.F*z,J.F*y)[0]<.8 for _,y,_ in keep): keep.append((l[0],z,f))
            if len(keep)==4: break
        for c0,z,f in keep:
            s=f"{half} {n} fit {c0:.3f} Q {E.q(z[:,None])[0]:.0f} start cc {J(z[:,None])[0]:.2f} err {err(z,J,P,o):.0f}"
            for T in (.3,.5):
                q=go(E,f,T); e=energies(E,q); i=e.argmax(); s+=f" | T{T}: Q {e[i]:.0f} cc {J(q[:,[i]])[0]:.2f} err {err(q[:,i],J,P,o):.0f}"
            q=go(Es,f,.5); e=energies(Es,q); i=e.argmax(); s+=f" | scrambled Q {e[i]:.0f} cc {J(q[:,[i]])[0]:.2f}"; print(s,flush=True)
