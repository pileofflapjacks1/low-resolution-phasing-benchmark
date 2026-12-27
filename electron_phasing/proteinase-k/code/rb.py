import sys; sys.path[:0]=['/home/user/pk/code']; exec(open('/home/user/pk/code/fc.py').read().split("for nm,a in")[0]); from scipy.optimize import minimize; from scipy.spatial.transform import Rotation as Ro
import subprocess
X0=np.array([list(c.atom.pos) for c in s3[0].all()]); C0=X0.mean(0); at=[c.atom for c in s3[0].all()]
def setp(p):
    Y=(X0-C0)@Ro.from_rotvec(p[:3]).as_matrix().T+C0+p[3:]*30
    for a,y in zip(at,Y): a.pos=gemmi.Position(*y)
def cost(p,k): setp(p); return -np.corrcoef(P['F'][k],abs(fcalc(s3))[k])[0,1]
p=np.zeros(6)
for lo,hi in ((.08,.18),(.08,.25)):
    k=g&(q>lo)&(q<hi); r=minimize(cost,p,args=(k,),method='Nelder-Mead',options=dict(initial_simplex=np.vstack([p,p+np.eye(6)*.03]),maxfev=160)); p=r.x; print('rigid body to 1/%.2f cc %.2f -> rot deg %s shift A %s'%(hi,-r.fun,np.degrees(p[:3]).round(1),(p[3:]*30).round(2)),flush=True)
setp(p); s3.make_mmcif_document().write_file('rb.cif'); s3.write_pdb('rb.pdb'); a=abs(fcalc(s3)); print([(round(1/b,1),round(float(np.corrcoef(P['F'][k],a[k])[0,1]),2)) for u,b in ((.02,.12),(.12,.18),(.18,.24),(.24,.29),(.29,.334)) for k in [g&(q>u)&(q<=b)]])
m=gemmi.Mtz(with_base=True); m.spacegroup=gemmi.SpaceGroup('P 43 21 2'); m.set_cell_for_all(gemmi.UnitCell(*cell)); m.add_dataset('x')
for l,t in (('F','F'),('SIGF','Q'),('FREE','I')): m.add_column(l,t)
k=P['good']&(P['F']>0); m.set_data(np.c_[P['Hu'][k],P['F'][k],P['F'][k]*.08+np.median(P['F'])*.05,(np.random.default_rng(1).random(k.sum())<.05)*1.].astype(np.float32)); m.ensure_asu(); m.write_to_file('p2.mtz')
