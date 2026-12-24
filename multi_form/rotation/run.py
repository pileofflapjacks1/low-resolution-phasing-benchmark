import os,sys; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import *
from rot import *
def simulate(p,ident,cell,sg,H,d):
    st=gemmi.read_structure(D+p+'.cif'); st.remove_alternative_conformations(); st.remove_hydrogens(); st.remove_ligands_and_waters()
    if ident:
        r=gemmi.read_structure(D+'193l.cif'); r.remove_alternative_conformations(); r.remove_hydrogens(); r.remove_ligands_and_waters()
        s=gemmi.calculate_superposition(st[0]['A'].get_polymer(),r[0]['A'].get_polymer(),gemmi.PolymerType.PeptideL,gemmi.SupSelect.CaP); r[0].transform_pos_and_adp(s.transform); r.cell=cell; r.spacegroup_hm=sg.hm; r.setup_cell_images(); st=r
    dc=gemmi.DensityCalculatorX(); dc.d_min=2.4; dc.rate=1.5; dc.set_refmac_compatible_blur(st[0]); dc.grid.setup_from(st); dc.put_model_density_on_grid(st[0]); a=gemmi.transform_map_to_f_phi(dc.grid)
    I=np.full(len(H),np.nan); k=(d>=2.45)&(d<11); s2=np.array([cell.calculate_1_d2(list(map(int,h))) for h in H[k]]); I[k]=np.abs([a.get_value(*map(int,h)) for h in H[k]])**2*np.exp(dc.blur*s2/2); return I
def go(kind,dmin,rout,raw,T,S):
    t=time.time(); rs=np.arange(4.5,rout,min(1.,dmin/3)); lmax=min(60,int(2*np.pi*rout/dmin)//2*2)
    A=[coefs(c,g,H,d,I,dmin,rs,lmax) for c,g,H,d,I in raw]; n=72 if dmin<3.5 else 60
    pairs={(i,j):Pair(A[i],A[j],rs,lmax).grid(n) for i in range(6) for j in range(i+1,6)}
    tz=[P.look((T[i]@T[j].T)[None])[0] for (i,j),P in pairs.items()]; mx=[P.G.max() for P in pairs.values()]
    out=joint(pairs,S); rv=np.array([q[1] for q in out]); contrast=(rv[0]-rv[1])/rv[1:].std()
    st,sc=refine(out[0][0],pairs); ts,tsc=refine({n:T[n] for n in range(6)},pairs)
    np.savez(WORK+'rot_%s_%.1f_%d.npz'%(kind,dmin,rout),**{'q%d'%k:v for k,v in st.items()})
    pe=[err(st[i]@st[j].T,T[i]@T[j].T,S[i],S[j]) for i,j in pairs]; te=[err(ts[i]@ts[j].T,T[i]@T[j].T,S[i],S[j]) for i,j in pairs]
    print('%s d %.1f r %d l %d | top %.1f next %.1f contrast %.1f | pair err mean %.1f max %.1f vs-4lzt %s | true-pair Z mean %.1f (pair max %.1f) | refined from truth: score %.1f err %.1f max %.1f | %.0fs'%(kind,dmin,rout,lmax,rv[0],rv[1],contrast,np.mean(pe),max(pe),np.round(pe[:5],1),np.mean(tz),np.mean(mx),tsc,np.mean(te),max(te),time.time()-t)+' refined top %.1f'%sc,flush=True)
if __name__=='__main__':
    kind=sys.argv[1]; T,_,_=truth(); raw=[intens(p) for p in forms]
    if kind=='X':
        rng=np.random.default_rng(3); r2=[]
        for c,g,H,d,I in raw:
            k=np.where((d<=10.5)&(d>=2.4)&np.isfinite(I))[0]; k=k[np.argsort(d[k])]; I=I.copy()
            for q in np.array_split(k,len(k)//60): I[q]=I[rng.permutation(q)]
            r2.append((c,g,H,d,I))
        raw=r2
    elif kind!='M': raw=[(c,g,H,d,simulate(p,kind=='S1',c,g,H,d)) for p,(c,g,H,d,I) in zip(forms,raw)]
    S=[symm(q[0],q[1]) for q in raw]
    for a in sys.argv[2:]: dm,r=a.split(','); go(kind,float(dm),float(r),raw,T,S)
