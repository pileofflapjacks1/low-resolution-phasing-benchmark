"""Counting (first-moment) prediction for the margin against globally wrong structures.
Random wrong structure: normalised E'_h ~ complex Gaussian, independent of the truth.
P(R<=r) ~ exp(-M I(r)), I = Cramer rate with observed amplitudes a ~ Rayleigh held fixed.
Balance: N*s = (M-3N)*I(r)  ->  I(r*) = s/(3(rho-1)),  s = log(#basins per atom)."""
import numpy as np
x=np.linspace(1e-4,6,3000); w=2*x*np.exp(-x*x); w/=w.sum()   # Rayleigh, <x^2>=1
abar=(w*x).sum()
def lam(th):   # E_a ln E_x exp(-th|x-a|)
    K=np.exp(-th*np.abs(x[:,None]-x[None,:]))   # a rows, x cols
    return (w*np.log(K@w)).sum()
ths=np.concatenate([np.linspace(0,5,60),np.linspace(5.5,400,300)])
L=np.array([lam(t) for t in ths])
def I(r): return np.max(-ths*r*abar-L)
rs=np.linspace(0.005,0.5,200); Is=np.array([I(r) for r in rs])
print("r  I(r):"," ".join("%.2f:%.3f"%(r,I(r)) for r in [0.01,0.02,0.05,0.1,0.15,0.2,0.25,0.3,0.4]))
obs={1.2:[.009,.016,.014,.017],1.5:[.045,.056,.046,.056],2.0:[.095,.100,.101,.107],2.5:[.135,.138,.147,.151],3.0:[.162,.169,.170,.179],4.0:[.205,.217,.230,.238]}
print("implied s = 3(rho-1) I(r_obs), using median over sizes; and with M instead of M-3N")
for rho,v in obs.items():
    r=np.median(v); print(rho,"r_obs %.3f  s=%.2f   s_noRefine=%.2f"%(r,3*(rho-1)*I(r),3*rho*I(r)))
for s in [2.0,2.5,3.0,3.5]:
    print("s=%.1f predicted r:"%s," ".join("%.1f:%.3f"%(rho,np.interp(s/(3*(rho-1)),Is[::-1],rs[::-1])) for rho in obs))
