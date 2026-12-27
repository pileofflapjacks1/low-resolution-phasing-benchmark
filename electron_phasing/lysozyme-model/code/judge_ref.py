"""refine the moved 193L against the same amplitudes, no electron phase terms"""
from m3 import *
os.chdir('/home/user/ly'); P=pickle.load(open('w4.pkl','rb')); st=gemmi.read_structure('placed.pdb'); st2=st.clone(); c0=gemmi.UnitCell(78.5,78.5,37.77,90,90,90); nc=gemmi.UnitCell(78.5,78.5,37.0,90,90,90)
pos=np.array([list(c.atom.pos) for c in st[0].all()]); m=pos.mean(0); sh=np.array(list(nc.orthogonalize(c0.fractionalize(gemmi.Position(*m)))))-m
for c in st[0].all(): c.atom.pos=gemmi.Position(*(np.array(list(c.atom.pos))+sh))
st.cell=nc; st.write_pdb(W+'judge.pdb'); wmtz(P,W+'judge.mtz')
r=subprocess.run(['/home/user/ref/v/bin/servalcat','--skip_test','refine_xtal_norefmac','--hklin','judge.mtz','--labin','F,SIGF,FREE','--model','judge.pdb','-s','electron','--ncycle','40','--jellybody','-o','judge_r'],cwd=W,capture_output=True,text=True,env=dict(os.environ,CLIBD_MON='/home/user/ref/mon')); print([z for z in (r.stdout+r.stderr).splitlines() if z.split()[:1] in (['0'],['40'])][-2:],(r.stderr)[-400:])
