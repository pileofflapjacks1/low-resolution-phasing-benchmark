"""standard maximum-likelihood refinement (servalcat, electron scattering factors) from the same placement and amplitudes"""
import os,subprocess,gemmi; os.chdir('/home/user/mod'); from omit import *
W='/home/user/ref/w/'; os.makedirs(W,exist_ok=True)
def sigf(P):
    B=P['OB']; n=np.bincount(B['fam'],minlength=P['nu']); w=np.bincount(B['fam'],B['mu']**2/B['v'],P['nu']); r=1/np.sqrt(np.maximum(w,1e-9)); return P['F']*np.clip(.5*r,.02,1.)   # sigma(F)/F = half sigma(I)/I
def wmtz(P,fn):
    m=gemmi.Mtz(with_base=True); m.spacegroup=gemmi.SpaceGroup('P 1 21 1'); m.set_cell_for_all(gemmi.UnitCell(*CELL)); m.add_dataset('x')
    for l,t in (('F','F'),('SIGF','Q'),('FREE','I')): m.add_column(l,t)
    k=P['good']&(P['F']>0); m.set_data(np.c_[P['Hu'][k],P['F'][k],sigf(P)[k],(np.random.default_rng(1).random(k.sum())<.05)*1.].astype(np.float32)); m.write_to_file(fn)
def wpdb(fn_in,R,t,fn,lo=0,hi=0,b0=10.):
    x0=read(fn_in)[0]; i=0; c=np.linalg.inv(Bm).T@np.array([t[0],0,t[1]]); L=[l for l in open(fn_in) if l[:4]=='ATOM' and l[76:78].strip()!='H' and l[16] in ' A']; cnt={}
    for l in L: cnt.setdefault(l[22:26],set()).add(l[12:16].strip())
    out=['CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1 21 1      2\n'%CELL]
    A=np.linalg.inv(Bm)   # fractional = x@Bm or Bm.T@x ; checked in main by structure factors
    for l,x in zip(L,x0@R.T):
        if lo<=int(l[22:26])<=hi: continue
        y=x+shift(t); nm=l[17:20]
        if len(cnt[l[22:26]]-{'OXT'})<=5 and nm not in('GLY','ALA'): nm='ALA'
        out.append(l[:17]+nm+l[20:30]+'%8.3f%8.3f%8.3f%6.2f%6.2f'%(*y,1.,b0)+l[66:].rstrip()+'\n')
    open(fn,'w').writelines(out+['END\n'])
def shift(t): return np.linalg.solve(Bm.T,np.array([t[0],0,t[1]]))
def fmodel(P,rows):
    d={tuple(map(int,h)):v for h,v in rows}; return np.array([d.get(tuple(h),0) for h in P['Hu']])
def refine(P,tag,model,ncyc=40,jelly=True):
    wmtz(P,W+tag+'.mtz'); c=['/home/user/ref/v/bin/servalcat','--skip_test','refine_xtal_norefmac','--hklin',tag+'.mtz','--labin','F,SIGF,FREE','--model',model,'-s','electron','--ncycle',str(ncyc),'-o',tag+'_r']+(['--jellybody'] if jelly else []); r=subprocess.run(c,cwd=W,capture_output=True,text=True); open(W+tag+'.log','w').write(r.stdout+r.stderr)
    m=gemmi.read_mtz_file(W+tag+'_r.mtz'); a=m.array; H=m.make_miller_array(); g=lambda f,p:a[:,m.column_labels().index(f)]*np.exp(1j*np.radians(a[:,m.column_labels().index(p)])); return m,H,g
