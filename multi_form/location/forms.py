"""load crystal forms: measured intensities, own-model structure factors (for scoring / simulation only), true placements"""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import *
import gemmi,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.spatial.transform import Rotation as Rot
D=DATA
def model(p,chain='A'):
    st=gemmi.read_structure(D+p+'.cif'); st.remove_alternative_conformations(); st.remove_hydrogens(); st.remove_ligands_and_waters(); return st
def raw(p):
    b=gemmi.as_refln_blocks(gemmi.cif.read(D+p+'-sf.ent'))[0]; L=b.column_labels(); g=lambda n:b.make_float_array(n).astype(float)
    if 'F_meas_au' in L: I=g('F_meas_au')**2;n='F_meas_au'
    elif 'F_meas' in L: I=g('F_meas')**2;n='F_meas'
    elif 'intensity_meas' in L: I=g('intensity_meas');n='intensity_meas'
    elif 'F_squared_meas' in L: I=g('F_squared_meas');n='F_squared_meas'
    elif 'pdbx_I_plus' in L: I=np.nanmean(np.stack([g('pdbx_I_plus'),g('pdbx_I_minus')]),0);n='I+-'
    elif 'pdbx_F_plus' in L: I=np.nanmean(np.stack([g('pdbx_F_plus'),g('pdbx_F_minus')]),0)**2;n='F+-'
    else: raise ValueError(L)
    return b.cell,b.spacegroup,b.make_miller_array(),b.make_d_array(),I,n
def fcalc(st,cell,sg,H,dmin,solvent=True):
    st=st.clone(); st.cell=cell; st.spacegroup_hm=sg.hm; st.setup_cell_images(); dc=gemmi.DensityCalculatorX(); dc.d_min=dmin*.8; dc.rate=2; dc.set_refmac_compatible_blur(st[0]); dc.grid.setup_from(st); dc.put_model_density_on_grid(st[0]); a=gemmi.transform_map_to_f_phi(dc.grid)
    s2=np.array([cell.calculate_1_d2(list(map(int,h))) for h in H]); F=np.array([a.get_value(*map(int,h)) for h in H])*np.exp(dc.blur*s2/4)
    if solvent:
        mk=gemmi.SolventMasker(gemmi.AtomicRadiiSet.Cctbx); g=gemmi.FloatGrid(); g.setup_from(st,0.6); mk.put_mask_on_float_grid(g,st[0]); b=gemmi.transform_map_to_f_phi(g); F=F+.35*np.exp(-45*s2/4)*np.array([b.get_value(*map(int,h)) for h in H])
    return F
def atoms(q): return np.array([a.pos.tolist() for r in q for a in r])
def load(names,ref,dmin=3.0,chain='A'):
    rp=model(ref)[0][chain].get_polymer(); c0=atoms(rp).mean(0); out=[]
    for p in names:
        cell,sg,H,d,I,n=raw(p); st=model(p); ops=sg.operations(); asu=gemmi.ReciprocalAsu(sg); acc={}
        for h,v,dd in zip(H,I,d):
            h=list(map(int,h))
            if dd>=dmin and dd<1000 and np.isfinite(v) and not ops.is_systematically_absent(h): acc.setdefault(tuple(asu.to_asu(h,ops)[0]),[]).append(max(v,0))
        H=np.array(sorted(acc)); I=np.array([np.mean(acc[tuple(h)]) for h in H]); s2=np.array([cell.calculate_1_d2(list(map(int,h))) for h in H]); own=fcalc(st,cell,sg,H,dmin)
        o=[(np.array(x.rot)/24.,np.array(x.tran)/24.) for x in ops]; so=[np.array(x.rot)/24. for x in ops.sym_ops]
        eps=np.array([sum(np.allclose(h@r,h) for r in so) for h in H]); mult=np.array([len({tuple(np.rint(h@r*e).astype(int)) for r in so for e in(1,-1)})/(2*len(so)) for h in H])
        s=gemmi.calculate_superposition(st[0][chain].get_polymer(),rp,gemmi.PolymerType.PeptideL,gemmi.SupSelect.CaP); R=np.array(s.transform.mat.tolist()); t=R@c0+np.array(s.transform.vec.tolist())
        f=dict(name=p,cell=cell,sg=sg.hm,H=H,I=I,s2=s2,own=own,ops=o,nsym=len(so),ncen=len(o)//len(so),eps=eps,W=np.sqrt(mult/len(o)),R=R,t=t,fr=np.array(cell.frac.mat),orth=np.array(cell.orth.mat))
        m=s2>1/144; print('%s %s refl %d of %d, column %s, copies/asu %d, corr(F,model) %.2f, rmsd %.2f, cell %s'%(p,sg.hm,len(H),len(gemmi.make_miller_array(cell,sg,dmin)),n,sum(len(c.get_polymer())>50 for c in st[0]),np.corrcoef(np.sqrt(I[m]),abs(own[m]))[0,1],s.rmsd,np.round(cell.parameters,1)))
        out.append(f)
    return out,atoms(rp)-c0
