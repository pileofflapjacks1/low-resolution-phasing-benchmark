import sys; G='/home/user/gr/w/'; w=sys.argv[1]; ans=sys.argv[2]; pdb=sys.argv[3]; ix=sys.argv[4]; sys.argv=['lk',w,pdb,ix]; exec(open('/home/user/gr/code/lk.py').read().split('def S(m,n)')[0])
d=np.load(G+ans); o=d['o']; z=d['Z'][:,0]; m=np.zeros(P['nu'],bool); m[o]=True; m=m[t].all(1)&(t[:,0]!=t[:,1])&(t[:,1]!=t[:,2]); q=np.zeros(P['nu']); q[o]=np.angle(z)
f=lambda ph:(W[m]*np.exp(1j*(s[m]*ph[t[m]]).sum(1))).real
A=f(q);B_=f(p); a=abs(W[m]); print('answer score',A.sum(),'right',B_.sum(),'links',m.sum(),'max possible',a.sum())
for lo,hi in ((0,.1),(.1,.3),(.3,1),(1,3),(3,99)): k=(a>=lo)&(a<hi); print('size',lo,hi,'n',k.sum(),'answer %.0f right %.0f max %.0f'%(A[k].sum(),B_[k].sum(),a[k].sum()))
u=np.bincount(t[m].ravel(),np.repeat(np.where(A>0,A,A),3),P['nu']); i=np.argsort(-u)[:8]; print('reflections carrying it',[(tuple(int(c) for c in P['Hu'][j]),round(u[j]),round(float(P['F'][j])),bool(P['cen'][j]),round(float(abs(F)[j]/np.median(abs(F))),1)) for j in i])
print('phases of answer: mean cos',np.cos(q[o]).mean().round(2),'cen share +',(np.cos(q[o][P['cen'][o]])>0).mean().round(2)); fr=np.bincount(t[m][:,0],a,P['nu'])+np.bincount(t[m][:,1],a,P['nu'])+np.bincount(t[m][:,2],a,P['nu']); print('share of all weight by top 1,3,10 reflections',np.sort(fr)[::-1][[0,1,2,9]]/a.sum())
