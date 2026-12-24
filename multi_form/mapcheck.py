"""Independent check with gemmi only: measured 193l amplitudes + recovered phases -> map; density at the deposited atoms."""
from paths import *
import gemmi,numpy as np
z=np.load(WORK+'prep_3.0.npz'); r=np.load(WORK+'best_M_all_s11.npz'); info=z['info']; k=info[:,0]==0
D=DATA; b=gemmi.as_refln_blocks(gemmi.cif.read(D+'193l-sf.ent'))[0]; sg=b.spacegroup; asu=gemmi.ReciprocalAsu(sg)
H=b.make_miller_array(); F=b.make_float_array('F_meas_au').astype(float); d=b.make_d_array(); m=(d>=3)&np.isfinite(F)
o={}
for h,f in zip(H[m],F[m]):
    h=list(map(int,h))
    if not sg.operations().is_systematically_absent(h): o[tuple(asu.to_asu(h,sg.operations())[0])]=f
Hs=sorted(o); assert len(Hs)==k.sum()
st=gemmi.read_structure(D+'193l.cif'); st.remove_ligands_and_waters(); st.remove_hydrogens()
bb=[a.pos for q in st[0]['A'] for a in q if a.name in('N','CA','C','O')]; rng=np.random.default_rng(0)
def go(ph,name):
    a=gemmi.ComplexAsuData(b.cell,sg,np.array(Hs,dtype=np.int32),np.array([o[h] for h in Hs])*np.exp(1j*ph)); g=a.transform_f_phi_to_map(sample_rate=3.); g.normalize()
    v=np.array([g.interpolate_value(p) for p in bb]); w=np.array([g.interpolate_value(gemmi.Position(*(np.array(p.tolist())+rng.normal(0,1,3)*4))) for p in bb])
    print('%-18s mean density at backbone atoms %.2f sigma, at points shifted ~7 A %.2f; backbone above 1 sigma %.0f%%'%(name,v.mean(),w.mean(),100*(v>1).mean())); return np.array(g,copy=True).ravel()
A=go(np.angle(z['S3'][k]),'model phases'); B=go(np.angle(r['u'][k]),'recovered phases'); C=go(np.pi*2*rng.random(len(Hs)),'random phases'); print('map correlation with model-phased map: recovered %.2f random %.2f'%(np.corrcoef(A,B)[0,1],np.corrcoef(A,C)[0,1]))
