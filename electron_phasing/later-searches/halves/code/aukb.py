"""auk.py SET out : authors' preparation from our later spot tables (one orientation matrix per spot). No structure is read."""
import sys; sys.path.insert(0,'/home/user/cg'); from auw import *; import sspence.baseline
SETS=dict(pkA=('/home/user/pk/g1.pkl',None,'P43212',(68.1,68.1,104.),dict(C=1234,N=345,O=650,S=14),8),
 pkB2=('/home/user/pk/gC.pkl','w3 w32 w33 a4 a7 a9 b2 b7 d5'.split(),'P43212',None,dict(C=1234,N=345,O=650,S=14),8),
 pkB1=('/home/user/pk/gC.pkl','w1 w12 w13 d4 c5 a3 a6 a8 b6'.split(),'P43212',None,dict(C=1234,N=345,O=650,S=14),8),
 pap=('/home/user/pap/L2.pkl',None,'P212121',(42.56,49.61,101.75),dict(C=1048,N=289,O=308,S=7),4),
 lys=('/home/user/ly/L2.pkl',None,'P43212',(78.2,78.2,38.4),dict(C=613,N=193,O=185,S=10),8))
def sweep2(x,name):
    d=object.__new__(Sweep); d.name=d.crystal=name; f=np.floor(x['frame']).astype(int); n=int(np.ceil(x['frame'].max()))+2; A=np.full((n,3,3),np.nan)
    A[f]=x['A']; have=np.flatnonzero(np.isfinite(A[:,0,0])); 
    for i in range(3):
        for j in range(3): A[:,i,j]=np.interp(np.arange(n),have,A[have,i,j])
    w1,w0=np.polyfit(x['frame'],np.degrees(np.unwrap(x['phi']) if 0 else x['phi']),1); ax=x['axis']/np.linalg.norm(x['axis']); s0=x['s0']; k=np.linalg.norm(s0); p=x['phi']; z=(np.degrees(p)-w0)/w1
    h=np.rint(x['h']).astype(int); q=np.einsum('nij,nj->ni',x['A'],h); co,si=np.cos(p)[:,None],np.sin(p)[:,None]; q=q*co+np.cross(ax,q)*si+ax*(q@ax)[:,None]*(1-co); s1=q+s0; lp=np.abs(s1@np.cross(ax,s0))/np.linalg.norm(s1,axis=1)/k
    d.hkl=h; d.iobs=x['I']*lp; d.sigma=np.sqrt(x['V'])*lp; d.zcal=z; d.peak=np.full(len(h),100.); d.frame_width=None; M=A[n//2]; d.A=M; d.cell=cell_from_real_matrix(np.linalg.inv(M).T); d.k=k; d.wavelength=1/k
    d.coeff=float(np.sqrt(1+(0.0242631023867/d.wavelength)**2))/(np.pi*d.cell.volume)/(2*k); d.starting_angle=w0; d.oscillation_range=w1; d.zcal_angle_origin=0.; d.s0=s0; d.axis=ax; a,b,c=ax; d.axis_cross=np.array([[0.,-c,b],[c,0.,-a],[-b,a,0.]]); d.axis_cross2=d.axis_cross@d.axis_cross; d.axis_eye=d.fixed_rotation=d.setting_rotation=np.eye(3); d.A_at_scan_points=A; d.mosaic=float(min(.4,max(.03,x['sig_m'])))
    res=np.median(np.abs((k*k-(s1**2).sum(1))/(2*k))); print(name,x['run'],len(h),'osc %.4f start %.2f'%(w1,w0),'frame misfit %.3f'%np.abs(z-x['frame']).max(),'Ewald residual %.1e'%res,'cell',np.round(d.cell.parameters,2),'mosaic',d.mosaic,flush=True); return d
if __name__=='__main__':
    fn,runs,sg,cell,comp,z=SETS[sys.argv[1]]; X=[x for x in pickle.load(open(fn,'rb')) if runs is None or x['run'] in runs]; S=[sweep2(x,'s%04d'%i) for i,x in enumerate(X)]
    sym=SymMap(sg); at,sf=contents(''.join(k+str(v) for k,v in comp.items()),z); cc_=tuple(cell)+(90.,90.,90.) if cell else common_cell([d.cell.parameters for d in S],sym); spec=dict(space_group=sym.sg.xhm(),cell=cc_,d_min=3.0,composition=at,sfac=sf); t=time.time()
    print('cell',cc_); a,ix,th=calibrate(S,spec); print('calibrated',len(a['y']),'spots',len(a['fe']),'families, thickness',th,round(time.time()-t),'s',flush=True)
    mu=a['base']*a['scale']; o=a['orb']; w=a['w_all']; m=(np.bincount(o,w*mu*a['y'])/np.bincount(o,w*mu*mu))[o]*mu; print('misfit R per series',[round(float(np.abs(a['y']-m)[a['scan']==i].sum()/np.abs(a['y'])[a['scan']==i].sum()),2) for i in range(len(S))],flush=True)
    if 'cal' in sys.argv: sys.exit()
    a=angular_response(a,S,ix,th,3.0,4); pickle.dump(a,open(sys.argv[2]+'_a.pkl','wb')); P=pack(a); P['runs']=[x['run'] for x in X]; pickle.dump(P,open(sys.argv[2]+'.pkl','wb')); Q=pack(a,1); pickle.dump(Q,open(sys.argv[2]+'s.pkl','wb')); print('links',len(P['W']),round(time.time()-t),'s')
