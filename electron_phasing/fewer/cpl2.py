from cpl import *
h=sys.argv[1]; P,o=data(h,1024); E=Eng(P,o); J=Judge(P,o); pins=pin(E); H=P['Hu'][o]; tf=np.angle(J.T)
# move the true answer to the pinned origin
a,b,c=pins; sx=0.5 if np.cos(tf[a])<0 else 0; sz=0.5 if np.cos(tf[b])<0 else 0; f=tf+np.pi*2*(H[:,0]*sx+H[:,2]*sz); sy=-f[c]/(2*np.pi*H[c,1]); f=f+2*np.pi*H[:,1]*sy
print('pinned phases of shifted truth (deg)',np.degrees(np.angle(np.exp(1j*f[pins]))).round(1))
z=np.repeat(np.exp(1j*f)[:,None],32,1); cen=E.cen.copy(); E.cen[pins]=2
for g in ():
    gam=np.full(1000,g*E.loc/32); w=E.run(z,np.full(1000,.55*E.loc),3,gam); print('from truth, T .55 gamma',g,'cc median %.2f'%np.median(J(w)),'agreement %.2f'%np.mean(abs(w.mean(1))),flush=True)
for T in (.7,.8,.9):
    for g in (3,10):
        gam=np.full(800,g*E.loc/32); w=E.run(z,np.full(800,T*E.loc),3,gam); print('from truth T',T,'gamma',g,'cc median %.2f'%np.median(J(w)),'agreement %.2f'%np.mean(abs(w.mean(1))),flush=True)
