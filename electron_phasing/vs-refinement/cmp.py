"""cmp.py dataset model [lo hi]: placed model / standard refinement / electron terms / both. lo-hi = residues deleted after placement, before everything else"""
from stdref import *; from scipy.interpolate import interp1d
_k=np.linspace(0,60,6001); _a=interp1d(i1e(_k)/i0e(_k),_k,bounds_error=False,fill_value=(0,20))
def field(fomv,f,cen): m=np.clip(fomv,0,.995); return np.minimum(np.where(cen,np.arctanh(m),_a(m)),20)*np.exp(1j*np.angle(f))
def main(ds,name,lo=0,hi=0,ncyc=40,jelly=True,arms=('ref','el','both','bothscr')):
    P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%ds,'rb')); o=ordering(P,1024); J=Judge(P,o); fn='m_%s.pdb'%name; pl=W+ds+name+'_pl.pkl'; x,e,b,r=read(fn)
    if not os.path.exists(pl): pickle.dump(place(P,(x,e,b,r),nrot=5000,ntop=60,seed=1)[0],open(pl,'wb'))
    c,R,t=pickle.load(open(pl,'rb')); k=(r<lo)|(r>hi); f0=phases(P,(x[k],e[k],b[k],r[k]),R,t); tag='%s_%s_%d_%d_%d%d'%(ds,name,lo,hi,ncyc,jelly); wpdb(fn,R,t,W+tag+'.pdb',lo,hi)
    m,H,g=refine(P,tag,tag+'.pdb',ncyc,jelly); ix={tuple(h):i for i,h in enumerate(H)}; 
    def pick(v): return np.array([v[ix[tuple(h)]] if tuple(h) in ix else 0 for h in P['Hu']])
    fc=pick(g('FC','PHFC')).conj(); fw=pick(g('FWT_nofill','PHWT_nofill')).conj(); fo=pick(m.array[:,m.column_labels().index('FOM')]); fc[~np.isfinite(fc)]=0; fw[~np.isfinite(fw)]=0; fo=np.nan_to_num(fo)
    xa=atoms(lo or 1,hi or 46); cen=P['cen'][o]; E=Eng(P,o); Es=Eng(scramble(P,5),o); fld0=prior(P,f0)[0][o]; fld1=field(fo,fc,P['cen'])[o]; out=[]
    def rep(n,a): 
        v=(n,werr(a,J),mapcc(a,J),dens(a,J,xa)); out.append(v); print('%-24s %-22s err %.1f cc %.3f density %.2f'%(tag,*v),flush=True)
    rep('placed',fom(fld0,cen)); rep('refined',fom(fld1,cen)); a=fw[o]/np.maximum(J.F,1e-9); rep('refined 2mFo-DFc',a)
    if 'el' in arms: rep('placed+electron',sample(E,2.5,fld0,500,150,3)[0])
    if 'both' in arms: rep('refined+electron',sample(E,2.5,fld1,500,150,3)[0])
    if 'bothscr' in arms: rep('refined+scrambled',sample(Es,2.5,fld1,500,150,3)[0])
    l=[z for z in open(W+tag+'.log') if z.split()[:1]==[str(ncyc)]][-1].split(); print('   R work/free',l[3],l[4]); pickle.dump(out,open(W+tag+'.out','wb')); return out
if __name__=='__main__':
    a=sys.argv; main(a[1],a[2],*map(int,a[3:5]))
