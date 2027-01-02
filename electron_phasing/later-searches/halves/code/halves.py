"""halves.py : half 1 against half 2, no structure read. Map correlation on reflections searched in both, best of the four origins of P43212"""
import pickle,numpy as np; W='/home/user/sc/w/'
def get(h,f,scr=False):
    P=pickle.load(open(W+'pkB%d%sF.pkl'%(h,'s' if scr else ''),'rb')); d=np.load(W+f); o=d['o']; off=P['off'][o]; z=d['Z']*np.exp(-2j*np.pi*off)[:,None]; return {tuple(k):i for i,k in enumerate(P['Hu'][o])},P['Hu'][o],P['F'][o],z
def cc(a,b,mir=False):
    k=[x for x in a[0] if x in b[0]]; i=[a[0][x] for x in k]; j=[b[0][x] for x in k]; H=np.array(k); w=a[2][i]*b[2][j]; n=np.sqrt((a[2][i]**2).sum()*(b[2][j]**2).sum()); z1=a[3][i]; z2=b[3][j][:,:1]; z2=z2.conj() if mir else z2
    c=np.array([((w*(-1.)**(H@np.array(v)))[:,None]*(z1*z2.conj()).real).sum(0)/n for v in ((0,0,0),(1,1,0),(0,0,1),(1,1,1))]); b0=c.max(0); q=c[:,0].argmax(); pe=(w*np.degrees(abs(np.angle(z1[:,0]*z2[:,0].conj()*(-1.)**(H@np.array(((0,0,0),(1,1,0),(0,0,1),(1,1,1))[q])))))).sum()/w.sum(); return b0,len(k),pe,np.corrcoef(a[2][i],b[2][j])[0,1]
if __name__=='__main__':
    import sys,os
    for f1 in ('A_pkB1_91.npz','A_pkB1_92.npz','pol1_91.npz','pol1_92.npz'):
        for f2 in ('A_pkB2_91.npz','A_pkB2_92.npz','pol91.npz','pol92.npz'):
            if os.path.exists(W+f1):
                a,b=get(1,f1),get(2,f2); c,n,pe,r=cc(a,b); print(f1,f2,'shared',n,'amplitudes agree %.2f'%r,'MAPS AGREE %.3f'%c[0],'mean phase difference %.0f deg'%pe,'mirror %.3f'%cc(a,b,True)[0][0],'next starts',np.round(c[1:8],2))
    if os.path.exists(W+'A_pkB1_S91.npz'):
        a,b=get(1,'A_pkB1_S91.npz',True),get(2,'pol92.npz'); c=cc(a,b)[0]; print('scrambled half 1, 64 answers, against half 2: best-score %.3f, largest %.3f, mean %.3f'%(c[0],c.max(),c.mean()))
