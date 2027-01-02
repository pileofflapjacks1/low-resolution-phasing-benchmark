"""nchalves.py : half 1 without c5 against half 2"""
import halves as h,pickle,numpy as np,os
N='../nc/'; N='/home/user/sc/nc/'
def get(f,w='h1xF'):
    P=pickle.load(open(N+w+'.pkl','rb')); d=np.load(N+f); o=d['o']; return {tuple(k):i for i,k in enumerate(P['Hu'][o])},P['Hu'][o],P['F'][o],d['Z']*np.exp(-2j*np.pi*P['off'][o])[:,None]
for f in ('A321','A322','pol321','pol322'):
    for g in (('pol91','pol92') if f[0]=='p' else ('A_pkB2_91','A_pkB2_92')):
        a,b=get(f+'.npz'),h.get(2,g+'.npz'); c,n,pe,r=h.cc(a,b); print(f,g,'shared',n,'MAPS AGREE %.3f'%c[0],'phase difference %.0f'%pe,'mirror %.3f'%h.cc(a,b,True)[0][0])
if os.path.exists(N+'S321.npz'):
    c=h.cc(get('S321.npz','h1xsF'),h.get(2,'pol92.npz'))[0]; print('scrambled: mean %.3f largest %.3f'%(c.mean(),c.max()))
