"""authors' own preparation, run on ONLY the given crystals, from the exported arrays (no other crystal, no structure)"""
import sys,os,pickle,json,time; sys.path[:0]=['/home/user/ed/authors/SSpence-main','/home/user/ed/code']; import numpy as np
from sspence.scans import Sweep; from sspence.transforms import cell_from_real_matrix; from sspence.baseline import calibrate; from sspence.experiment import angular_response; from sspence.response import convert,shuffle; from joint import topack
R='/home/user/ed/'
def sweep(c,s,name,gain=1.):
    d=object.__new__(Sweep); g=np.array([1,s,s]); d.name=d.crystal=name; A=c['A'].reshape(-1,3,3)@np.diag(g); h=np.rint(c['h']*g).astype(int); ax=c['axis']/np.linalg.norm(c['axis']); s0=c['s0']; w0,w1=c['osc']; z=(np.degrees(c['phi'])-w0)/w1
    fr=np.clip(z.astype(int),0,len(A)-1); q=np.einsum('nij,nj->ni',A[fr],h); p=c['phi']; co,si=np.cos(p)[:,None],np.sin(p)[:,None]; q=q*co+np.cross(ax,q)*si+ax*(q@ax)[:,None]*(1-co); s1=q+s0; lp=np.abs(s1@np.cross(ax,s0))/np.linalg.norm(s1,axis=1)/np.linalg.norm(s0)
    ok=(c['V']>0)&(c['part']>1e-6); f=lp/np.maximum(c['part'],1e-6); d.hkl=h[ok]; d.iobs=(c['I']*f)[ok]; d.sigma=(np.sqrt(np.maximum(c['V'],0)*gain)*f)[ok]; d.zcal=z[ok]; d.peak=100*c['part'][ok]; d.frame_width=None
    axes=np.linalg.inv(A[len(A)//2]).T; axes=np.linalg.inv(A[len(A)//2]); d.cell=cell_from_real_matrix(axes.T); d.A=A[len(A)//2]; d.k=np.linalg.norm(s0); d.wavelength=1/d.k; d.coeff=float(np.sqrt(1+(0.0242631023867/d.wavelength)**2))/(np.pi*d.cell.volume)/(2*d.k)
    d.starting_angle=w0; d.oscillation_range=w1; d.zcal_angle_origin=0.; d.s0=s0; d.axis=ax; x,y,zz=ax; d.axis_cross=np.array([[0.,-zz,y],[zz,0.,-x],[-y,x,0.]]); d.axis_cross2=d.axis_cross@d.axis_cross; d.axis_eye=d.fixed_rotation=d.setting_rotation=np.eye(3); d.A_at_scan_points=A if len(A)>1 else None; d.mosaic=float(np.median(c['sig_m'])); return d
from sspence.inputs import contents,common_cell; from sspence.symmetry import SymMap
def weights(runs,src=(R+'out.pkl',),flips=(R+'flip.json',),jobs=4,scr=None):
    D={};fl={}
    for s in src: D.update({c['run']:c for c in pickle.load(open(s,'rb'))})
    for s in flips: fl.update(json.load(open(s)))
    S=[sweep(D[r],fl[r],'s%04d'%i,55.) for i,r in enumerate(runs)]; sym=SymMap('P1211'); at,sf=contents('C202H315N55O64S6',2); cell=common_cell([d.cell.parameters for d in S],sym); spec=dict(space_group=sym.sg.xhm(),cell=cell,d_min=2.0,composition=at,sfac=sf)
    a,ix,th=calibrate(S,spec); t=time.time(); a=angular_response(a,S,ix,th,2.0,jobs); return a
def pack(a,scr=None): d,t=convert([a],None if scr is None else [shuffle(a,170001818+scr,1)],cell=a['cell']); P=topack(d,t); return P
