"""information per phase, by sampling observations, for each candidate; no search. args: label:name:ncr:deg:dmin:frac"""
import simrun as run
from feas import *
for a in sys.argv[1:]:
    lab,nm,nc,deg,dm,fr=a.split(':'); f,sg,kv=run.SETS[nm]; z=Crystal(f,sg,float(dm),kv); nc_=min(int(nc),16); P=simulate(z,nc_,float(deg),float(dm),.5,1,frac=float(fr)); N=z.keep.sum(); raw=P['pw'].sum()/2/float(fr)*int(nc)/nc_; M=P['nobs']/float(fr)*int(nc)/nc_/N
    print(f"{lab}: {nc}x{deg} deg, {dm} A, V {z.V:.0f}, phases {N}, obs {P['nobs']/float(fr)*int(nc)/nc_:.0f}, mult {M:.1f}, info/obs {raw/(M*N):.3f}, info per phase {raw/N*(1-1/M):.2f}",flush=True)
