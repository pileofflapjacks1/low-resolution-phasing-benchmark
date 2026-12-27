"""full Gaussian likelihood vs the linear score, evaluated on given phase sets (development)"""
from vec import *
class Lik:
    def __init__(s,P,o):
        B=P['OB']; ins=np.zeros(P['nu'],bool); ins[o]=True; m=ins[B['fa']]&ins[B['fq']]&ins[B['fg']]; s.B={k:B[k][m] if len(B[k])==len(m) else B[k] for k in ('fa','fq','fg','sa','sq','sG','ph','C','jj')}; s.w=B['w']; s.e=B['e']; s.g=B['g']; s.n=len(B['e']); print('paths inside',m.sum(),'of',len(m))
    def m(s,phi):
        b=s.B; z=b['C']*np.exp(1j*(b['sa']*phi[b['fa']]+b['sq']*phi[b['fq']]+b['sG']*phi[b['fg']]+b['ph'])); return np.bincount(b['jj'],z.real,s.n)
    def parts(s,phi):
        m=s.m(phi); return dict(lin=round(float((s.g*m).sum())),linw=round(float((s.w*s.e*m).sum())),quad=round(float(-.5*(s.w*m*m).sum())))
if __name__=='__main__':
    h=sys.argv[1]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%h,'rb')); o=ordering(P,1024); E=Eng(P,o); J=Judge(P,o); Lk=Lik(P,o)
    ph=lambda zz:E.phi(zz)
    tf=np.angle(J.T); f=np.zeros(P['nu']); f[o]=tf; print('truth Q %.0f'%score(P,f,o),Lk.parts(f)); f[o]=-tf; print('mirror',Lk.parts(f))
    z=np.repeat(np.exp(1j*tf)[:,None],32,1); z=E.quench(E.run(z,np.full(100,.3*E.loc),1),.3*E.loc,2); e=energies(E,z); i=e.argmax(); print('relaxed truth Q %.0f cc %.2f'%(e[i],J(z)[i]),Lk.parts(ph(z[:,i])))
    for s_ in range(2):
        z=dwell(E,.4,1500,s_); e=energies(E,z); c=J(z)
        for r in np.argsort(-e)[:5]: print('wrong Q %.0f cc %.2f'%(e[r],c[r]),Lk.parts(ph(z[:,r])))
    r=np.random.default_rng(0); f=np.zeros(P['nu']); f[o]=r.random(1024)*6.283; print('random',Lk.parts(f))
