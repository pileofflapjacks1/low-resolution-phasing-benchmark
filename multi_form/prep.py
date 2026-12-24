from paths import *
import gemmi,numpy as np,sys
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares
D=DATA; OUT=WORK
dmin=float(sys.argv[1]) if len(sys.argv)>1 else 3.0
forms=['193l','8dz7','1aki','2fbb','1ps5','4lzt']
def poly(p):
    st=gemmi.read_structure(D+p+'.cif'); st.remove_alternative_conformations(); st.remove_hydrogens(); st.remove_ligands_and_waters()
    return st
ref=poly('193l'); rp=ref[0]['A'].get_polymer()
xyz=np.array([a.pos.tolist() for r in rp for a in r]); c0=xyz.mean(0)
# envelope: 10 A FWHM blur, fixed volume
step=0.75; half=36; ax=np.arange(-half,half+step/2,step); n=len(ax); g=np.zeros((n,n,n))
ij=np.rint((xyz-c0+half)/step).astype(int); np.add.at(g,tuple(ij.T),1)
g=gaussian_filter(g,10/2.3548/step); th=np.sort(g.ravel())[::-1][int(22100/step**3)]
s=dmin/2; m=np.arange(-int(half/s),int(half/s)+1)*s; G=np.stack(np.meshgrid(m,m,m,indexing='ij'),-1).reshape(-1,3)
from scipy.interpolate import RegularGridInterpolator as RGI
G=G[RGI((ax,ax,ax),g,bounds_error=False,fill_value=0)(G)>th]; print('grid points',len(G),'vol',len(G)*s**3)
def env_ok(x): return RGI((ax,ax,ax),g,bounds_error=False,fill_value=0)(x)>th
def fcalc(st,cell,sg,H):
    """protein + flat bulk solvent (k=.35,B=45), structure factors at H"""
    st=st.clone(); st.cell=cell; st.spacegroup_hm=sg.hm; st.setup_cell_images()
    dc=gemmi.DensityCalculatorX(); dc.d_min=dmin*.8; dc.rate=2; dc.set_refmac_compatible_blur(st[0]); dc.grid.setup_from(st); dc.put_model_density_on_grid(st[0])
    a=gemmi.transform_map_to_f_phi(dc.grid)
    mk=gemmi.SolventMasker(gemmi.AtomicRadiiSet.Cctbx); gr=gemmi.FloatGrid(); gr.setup_from(st,0.6); mk.put_mask_on_float_grid(gr,st[0]); b=gemmi.transform_map_to_f_phi(gr)
    s2=np.array([cell.calculate_1_d2(list(h)) for h in H])
    Fp=np.array([a.get_value(*map(int,h)) for h in H])*np.exp(dc.blur*s2/4)
    Fm=np.array([b.get_value(*map(int,h)) for h in H])
    return Fp+.35*np.exp(-45*s2/4)*Fm
res={}; T=[]; row=0; info=[]
for p in forms:
    b=gemmi.as_refln_blocks(gemmi.cif.read(D+p+'-sf.ent'))[0]; H=b.make_miller_array(); d=b.make_d_array(); L=b.column_labels()
    if 'F_meas_au' in L: F=b.make_float_array('F_meas_au').astype(float)
    elif 'intensity_meas' in L: F=np.sqrt(np.maximum(b.make_float_array('intensity_meas').astype(float),0))
    else:
        I=np.stack([b.make_float_array('pdbx_I_plus'),b.make_float_array('pdbx_I_minus')]).astype(float); F=np.sqrt(np.maximum(np.nanmean(I,0),0))
    st=poly(p); cell=st.cell; sg=b.spacegroup; ops=sg.operations()
    k=(d>=dmin)&(d<=1000)&np.isfinite(F); H=H[k];F=F[k]
    asu=gemmi.ReciprocalAsu(sg); d_={}
    for h,f in zip(H,F):
        if ops.is_systematically_absent(list(map(int,h))): continue
        d_.setdefault(tuple(asu.to_asu(list(map(int,h)),ops)[0]),[]).append(f)
    H=np.array(sorted(d_)); F=np.array([np.mean(d_[tuple(h)]) for h in H])
    s2=np.array([cell.calculate_1_d2(list(map(int,h))) for h in H])
    own=fcalc(st,cell,sg,H)
    sup=gemmi.calculate_superposition(st[0]['A'].get_polymer(),rp,gemmi.PolymerType.PeptideL,gemmi.SupSelect.CaP)
    rs=ref.clone(); rs[0].transform_pos_and_adp(sup.transform) ; idn=fcalc(rs,cell,sg,H)
    # overall anisotropic scale of measured to own model, and isotropic B of 'idn' to a common B
    Bs=np.array(cell.frac.mat); hc=H@Bs
    q=np.stack([hc[:,0]**2,hc[:,1]**2,hc[:,2]**2,hc[:,0]*hc[:,1],hc[:,0]*hc[:,2],hc[:,1]*hc[:,2]],1)
    def sc(x): return np.exp(np.clip(x[0]+q@x[1:],-20,20))
    fun=lambda x:(F*sc(x)-abs(own))/abs(own).mean()
    x=least_squares(fun,np.r_[np.log(abs(own).sum()/F.sum()),np.zeros(6)],loss='soft_l1').x
    Fs=F*sc(x)
    # equalise own-model B to the reference (flat average intensity fit)
    y=np.polyfit(s2[s2>1/64],np.log((abs(own)**2/np.maximum(abs(idn)**2,1e-9))[s2>1/64]),1); corr=np.exp(-(y[0]*s2+0)/2)
    print(p,sg.hm,'refl',len(H),'R(meas,model)=%.3f'%(abs(Fs-abs(own)).sum()/abs(own).sum()),'R(own,ident)=%.3f'%(abs(abs(own)*corr-abs(idn)).sum()/abs(idn).sum()),
      'phase diff own/ident %.0f'%np.degrees(np.average(abs(np.angle(own/idn)),weights=abs(own))),'dB %.1f'%(2*y[0]))
    sharp=np.exp(+15*s2/4)*corr
    ng=len(G); X=np.asarray(sup.transform.mat.tolist())@ (G+c0).T; X=(X.T+np.array(sup.transform.vec.tolist())); Xf=X@np.array(cell.frac.mat).T+np.array(cell.frac.vec.tolist())
    TT=np.zeros((len(H),ng),complex)
    for o in ops:
        R=np.array(o.rot)/24.; t=np.array(o.tran)/24.
        TT+=np.exp(2j*np.pi*((H@R)@Xf.T+(H@t)[:,None]))
    mult=np.array([len({tuple(np.rint(np.array(h)@(np.array(o.rot)/24.)).astype(int)*e) for o in ops.sym_ops for e in(1,-1)})/(2*len(ops.sym_ops)) for h in H])
    w=np.sqrt(mult)
    vol=np.sqrt(1/ (len(ops)))  # comparable size per crystal
    W=w*vol; T.append(W[:,None]*TT)
    info.append(np.stack([np.full(len(H),len(info)),s2,W],1))
    for nm,v in (('M',Fs*sharp*W),('S1',idn*np.exp(15*s2/4)*W),('S3',own*sharp*W)): res.setdefault(nm,[]).append(v)
T=np.concatenate(T); A=np.concatenate([T.real,T.imag]).astype(np.float64)
print('A',A.shape,'envelope covers atoms',env_ok(xyz-c0).mean())
ev,V=np.linalg.eigh(A.T@A); keep=ev>ev[-1]*1e-4; print('rank',keep.sum(),'of',len(ev),'spectrum pct',np.percentile(ev/ev[-1],[5,25,50,75]))
V=V[:,keep]; Q=(A@V/np.sqrt(ev[keep])).astype(np.float32); sumv=(V/np.sqrt(ev[keep])).sum(0).astype(np.float32)
np.savez(OUT+'prep_%.1f.npz'%dmin,C=(V/np.sqrt(ev[keep])).astype(np.float32),Q=Q,sumv=sumv,info=np.concatenate(info),**{k:np.concatenate(v) for k,v in res.items()})
def proj(z): x=np.r_[z.real,z.imag]; y=Q@(Q.T@x); n=len(z); return y[:n]+1j*y[n:]
inf=np.concatenate(info); S={k:np.concatenate(v) for k,v in res.items()}
for nm,z in (('S1',S['S1']),('S3',S['S3']),('M+model phases',S['M']*np.exp(1j*np.angle(S['S3']))),('random phases',S['M']*np.exp(2j*np.pi*np.random.rand(len(T))))):
    y=proj(z); print('%-16s amplitude misfit of best common density: %.3f  phase err %.1f  vector residual %.3f'%(nm,(abs(abs(y)-abs(z))).sum()/abs(z).sum(),np.degrees(np.average(abs(np.angle(y/z)),weights=abs(z))),np.linalg.norm(y-z)/np.linalg.norm(z)))
