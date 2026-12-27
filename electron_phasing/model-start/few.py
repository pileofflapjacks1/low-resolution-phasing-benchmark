"""how few crystals: keep only the interference terms of N random crystals (amplitudes and scales from all 20 of the half, so slightly optimistic)"""
from post import *
half,fn=sys.argv[1:3]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%half,'rb')); mod=read(fn); L=place(P,mod,nrot=5000,ntop=12); f=phases(P,mod,*L[0][1:]); ci=P['OB']['ci'][P['OB']['jj']]
for N in map(int,sys.argv[3:]):
    for rep in range(3):
        k=np.random.default_rng(10*N+rep).permutation(ci.max()+1)[:N]; S=rebuild(P,np.isin(ci,k)*1.); o=ordering(S,1024); J=Judge(S,o); E=Eng(S,o); fld=prior(S,f)[0][o]; m0=fom(fld,S['cen'][o]); m,_=sample(E,2.5,fld,400,120,3); print(half,N,'crystals: model %.1f deg cc %.3f -> combined %.1f deg cc %.3f'%(werr(m0,J),mapcc(m0,J),werr(m,J),mapcc(m,J)),flush=True)
