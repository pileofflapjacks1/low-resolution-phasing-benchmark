"""gate.py weights.pkl [n]: true-phase score against random spread; mirror; scrambled. 7SKX is only the judge"""
import sys; sys.path[:0]=['/home/user/pk/code','/home/user/ed/code','/home/user/feas','/home/user/mod']; import pickle,numpy as np,os; os.chdir('/home/user/pk')
from feas import Crystal; from pipe4 import ordering; from t2 import scramble
def truth(P,dmin,fn='/home/user/feas/7skx.ent'):
    z=Crystal(fn,'P212121',dmin,200); d={tuple(h):i for i,h in enumerate(z.Hu)}; ix=np.array([d.get(tuple(h),-1) for h in P['Hu']]); return np.where(ix>=0,z.phi[ix],0.),np.where(ix>=0,abs(z.F[ix]),0.),ix>=0
def zs(P,phi,o):
    i=np.zeros(P['nu'],bool);i[o]=True;m=i[P['tri']].all(1);W=P['W'][m]; t=np.exp(1j*(P['sgn'][m]*phi[P['tri'][m]]).sum(1)); s=np.sqrt((abs(W)**2).sum()/2); return (W*t).real.sum()/s,(W*t).imag.sum()/s,m.sum()
if __name__=='__main__':
    P=pickle.load(open(sys.argv[1],'rb')); dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,Fc,ok=truth(P,dm*.97); P['W']=np.where(ok[P['tri']].all(1),P['W'],0); print('known for',ok.mean().round(3),'amplitude cc measured-known %.2f'%np.corrcoef(P['F'][ok&P['good']],Fc[ok&P['good']])[0,1])
    S=scramble(P,5)
    for n in map(int,sys.argv[2:] or ['1024']):
        o=ordering(P,n); so=ordering(S,n); cen=P['cen']
        print(sys.argv[1],'n',n,'true z %.1f (quadrature %.1f), terms %d'%zs(P,phi,o),'| mirror z %.1f'%zs(P,-phi,o)[0],'| scrambled z %.1f'%zs(S,phi,so)[0],'| true minus-density z %.1f'%zs(P,phi+np.pi*~cen,o)[0],flush=True)
        W=P['W']; i=np.zeros(P['nu'],bool);i[o]=True; m=i[P['tri']].all(1)
