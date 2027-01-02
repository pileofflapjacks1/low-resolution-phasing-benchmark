"""ncpol.py seed : the same longer cooling for half 1 without series c5"""
import sys; from lsq import *; N='/home/user/sc/nc/'; s=sys.argv[1]
P,o,E,S=load(N+'h1x_a.pkl',N+'h1xF.pkl'); h=cal(E); lo=h(.95); d=np.load(N+'A%s.npz'%s); z=np.repeat(d['Z'][:,:1],16,1).astype(complex); z,L,V=S.anneal(z,np.r_[np.linspace(1.8*lo,lo,2000),np.linspace(lo,.03*lo,150)],.3,.5,6); g=G(L,V); i=g.argmax(); print('G start %.0f cooled %.0f median %.0f'%(d['e'][0],g.max(),np.median(g))); np.savez(N+'pol%s.npz'%s,e=np.array([g.max()]),Z=np.repeat(z[:,i:i+1],64,1),o=o,es=np.zeros(1),rec=True)
