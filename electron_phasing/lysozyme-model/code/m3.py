"""m2.py weights.pkl model.pdb [lo hi] : placed / standard refinement / + electron terms / scrambled, P43212"""
import sys; sys.path[:0]=['/home/user/pk/code','/home/user/mod']; from search import *; import gemmi,subprocess
from post import sample,fom; from scipy.interpolate import interp1d; from scipy.special import i1e,i0e
_k=np.linspace(0,60,6001); _a=interp1d(i1e(_k)/i0e(_k),_k,bounds_error=False,fill_value=(0,20))
W='/home/user/ly/ref/'; os.makedirs(W,exist_ok=True)
def fc(P,st):
    st.setup_cell_images(); dc=gemmi.DensityCalculatorE(); dc.d_min=2.8; dc.set_refmac_compatible_blur(st[0]); dc.grid.setup_from(st); dc.put_model_density_on_grid(st[0]); g=gemmi.transform_map_to_f_phi(dc.grid); return np.array([g.get_value(*map(int,h)) for h in P['Hu']]).conj()*np.exp(-2j*np.pi*P['off'])   # to our sign and centric-line convention
def prior(P,f):
    q=np.linalg.norm(P['Hu']@P['B'].T,axis=1); from feas import ops
    eps=sum(((P['Hu']@R)==P['Hu']).all(1)*1. for R,t in ops('P43212')); m=P['good']&(abs(f)>0); b=np.digitize(q,np.quantile(q[m],np.linspace(0,1,13)[1:-1]))
    ev=lambda F:np.sqrt(F**2/eps/np.maximum((np.bincount(b,F**2/eps*m,12)/np.bincount(b,m,12))[b],1e-30)); Eo=ev(P['F']);Ec=ev(abs(f)); s=np.zeros(4); g=b//3
    for k in range(4): j=m&(g==k); s[k]=np.sqrt(np.clip(np.corrcoef(Eo[j]**2,Ec[j]**2)[0,1],0,.9))
    sa=s[g]; k=2*Eo*Ec*sa/(1-sa**2); k=np.where(P['cen'],k/2,k)*m; return np.minimum(k,20)*np.exp(1j*np.angle(f)),s
def field(m,f,cen): m=np.clip(m,0,.995); return np.minimum(np.where(cen,np.arctanh(m),_a(m)),20)*np.exp(1j*np.angle(f))
def wmtz(P,fn):
    m=gemmi.Mtz(with_base=True); m.spacegroup=gemmi.SpaceGroup('P 43 21 2'); m.set_cell_for_all(gemmi.UnitCell(78.5,78.5,37.0,90,90,90)); m.add_dataset('x')
    for l,t in (('F','F'),('SIGF','Q'),('FREE','I')): m.add_column(l,t)
    k=P['good']&(P['F']>0); m.set_data(np.c_[P['Hu'][k],P['F'][k],P['F'][k]*.08+np.median(P['F'])*.05,(np.random.default_rng(1).random(k.sum())<.05)*1.].astype(np.float32)); m.ensure_asu(); m.write_to_file(fn)
def dens(P,o,a,C,xyz):   # density in sigma at atoms, phases a on our convention
    x=max(C.sh,key=lambda s:(C.mu*C.F*C.Fc*(a*C.t.conj()).real*s).sum()); g=gemmi.FloatGrid if 0 else None
    H=P['Hu'][o]; F=(C.F*a*x*np.exp(2j*np.pi*P['off'][o])).conj(); m=gemmi.Mtz(with_base=True); m.spacegroup=gemmi.SpaceGroup('P 43 21 2'); m.set_cell_for_all(gemmi.UnitCell(78.5,78.5,37.0,90,90,90)); m.add_dataset('x'); m.add_column('F','F'); m.add_column('P','P'); m.set_data(np.c_[H,abs(F),np.degrees(np.angle(F))].astype(np.float32)); m.ensure_asu(); gr=m.transform_f_phi_to_map('F','P',sample_rate=3); gr.normalize(); return np.mean([gr.interpolate_value(gemmi.Position(*v)) for v in xyz])
def run(fn,model,lo=0,hi=0,ref='/home/user/ly/ref/judge_r.pdb',seed=3):
    P=pickle.load(open(fn,'rb')); phi,Fc,ok=truth(P,2.91,ref); o=ordering(P,1024); C=Cor(P,o,phi,Fc); cen=P['cen'][o]; st=gemmi.read_structure(model)
    if lo:
        for i in reversed(range(len(st[0][0]))):
            if lo<=st[0][0][i].seqid.num<=hi: del st[0][0][i]
    st.cell=gemmi.UnitCell(78.5,78.5,37.0,90,90,90); tag=os.path.basename(fn)[:-4]+'_'+os.path.basename(model)[:-4]+('_%d_%d'%(lo,hi) if lo else ''); st.write_pdb(W+tag+'.pdb'); wmtz(P,W+tag+'.mtz')
    r=subprocess.run(['/home/user/ref/v/bin/servalcat','--skip_test','refine_xtal_norefmac','--hklin',tag+'.mtz','--labin','F,SIGF,FREE','--model',tag+'.pdb','-s','electron','--ncycle','40','--jellybody','-o',tag+'_r'],cwd=W,capture_output=True,text=True,env=dict(os.environ,CLIBD_MON='/home/user/ref/mon')); open(W+tag+'.log','w').write(r.stdout+r.stderr); l=[z for z in r.stdout.splitlines() if z.split()[:1]==['40']][-1].split()
    m=gemmi.read_mtz_file(W+tag+'_r.mtz'); lab=m.column_labels(); a=m.array; g=lambda f,p:a[:,lab.index(f)]*np.exp(1j*np.radians(a[:,lab.index(p)]))
    # expand to all symmetry mates to look up our own representatives
    from feas import ops,sym; OP=ops('P43212'); Hm=m.make_miller_array().astype(int); _,ku,s2,d2=sym(Hm,OP); _,kp,s1,d1=sym(P['Hu'],OP); D={int(k):i for i,k in enumerate(ku)}; ix=np.array([D.get(int(k),-1) for k in kp])
    def pick(v):   # gemmi convention -> conj to ours; F(H)=phase s*u + 2 pi d
        v=np.nan_to_num(v).conj(); u=np.where(s2>0,v*np.exp(-2j*np.pi*d2),(v*np.exp(-2j*np.pi*d2)).conj()); w=np.where(ix>=0,u[ix],0); w=np.where(s1>0,w,w.conj())*np.exp(2j*np.pi*d1); return w*np.exp(-2j*np.pi*P['off'])
    f0=fc(P,st); f1=pick(g('FC','PHFC')); f2=pick(g('FWT_nofill','PHWT_nofill')); m1=np.where(ix>=0,np.nan_to_num(a[:,lab.index('FOM')])[ix],0); chk=fc(P,gemmi.read_structure(W+tag+'_r.pdb')); k=abs(f1)>0; print(tag,'convention check %.2f'%(abs((f1*chk.conj())[k]).sum() and ((f1*chk.conj())[k].real.sum()/abs((f1*chk.conj())[k]).sum())),'R work/free',l[3],l[4],flush=True)
    E=Eng(P,o); Es=Eng(scramble(P,5),o); p0,sa=prior(P,f0); p0=p0[o]; p1=field(m1,f1,P['cen'])[o]
    rf=gemmi.read_structure(ref); xa=[list(at.pos) for r in rf[0][0] if r.name!='HOH' and (lo or 1)<=r.seqid.num<=(hi or 129) for at in r]
    for n,v in (('placed',lambda:fom(p0,cen)),('refined',lambda:fom(p1,cen)),('refined 2mFo-DFc',lambda:f2[o]/np.maximum(C.F,1e-9)),('placed+electron',lambda:sample(E,2.5,p0,500,150,seed)[0]),('refined+electron',lambda:sample(E,2.5,p1,500,150,seed)[0]),('refined+scrambled',lambda:sample(Es,2.5,p1,500,150,seed)[0]),('true',lambda:C.t)): v=v(); print('  %-18s err %.1f cc %.3f density %.2f'%(n,C.err(v),C.one(v),dens(P,o,v,C,xa)),flush=True)
if __name__=='__main__': os.chdir('/home/user/ly'); run(sys.argv[1],sys.argv[2],*map(int,sys.argv[3:5]))
