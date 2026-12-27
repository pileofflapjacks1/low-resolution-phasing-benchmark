import numpy as np,time; from phase import three
r=np.random.default_rng(1)
for _ in range(5):
    Sg,Sh=r.normal(0,.002,2);u=abs(r.normal(0,.0003,3));ph=r.uniform(0,6);t=r.uniform(200,3000,4)
    A=np.array([[0,u[1],u[0]*np.exp(1j*ph)],[u[1],Sh,u[2]],[u[0]*np.exp(-1j*ph),u[2],Sg]]); e,W=np.linalg.eigh(A); I=np.mean([abs((W[2]*W[0].conj()*np.exp(2j*np.pi*x*e)).sum())**2 for x in t])
    print(I,three(t,np.ones(4)/4,Sg,Sh,u[0],u[1],u[2],ph))
