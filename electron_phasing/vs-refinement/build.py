"""stronger standard baseline: fill missing parts with free atoms at difference-map peaks, refine, drop weak ones, repeat (ARP-style). No electron terms."""
from cmp import *
def peaks(mt,f,p,sig):
    gr=mt.transform_f_phi_to_map(f,p,sample_rate=3); gr.normalize(); a=np.array(gr,copy=False); M=np.ones(a.shape,bool)
    for d in np.ndindex(3,3,3):
        if d!=(1,1,1): M&=a>=np.roll(a,[x-1 for x in d],(0,1,2))
    I=np.argwhere(M&(a>sig)); v=a[tuple(I.T)]; o=np.argsort(-v); return gr,[(v[i],gr.get_position(*map(int,I[i]))) for i in o]
def build(ds,name,lo,hi,rounds=6,dmin=2.2):
    P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%ds,'rb')); o=ordering(P,1024); J=Judge(P,o); tag0='%s_%s_%d_%d_401'%(ds,name,lo,hi); cur=W+tag0+'_r.pdb'; mt=gemmi.read_mtz_file(W+tag0+'_r.mtz'); need=round((hi-lo+1)*7.1); best=None
    for q in range(rounds):
        s=gemmi.read_structure(cur); s.remove_hydrogens(); s.setup_entities(); mdl=s[0]
        gd,pk=peaks(mt,'DELFWT','PHDELWT',2.5); gm,_=peaks(mt,'FWT_nofill','PHWT_nofill',50)
        w=[c for c in mdl if c.name=='W']; nw=0
        if w:
            for i in reversed(range(len(w[0]))):
                a=w[0][i][0]
                if gm.interpolate_value(a.pos)<.7 or a.b_iso>60: del w[0][i]
            nw=len(w[0])
        ns=gemmi.NeighborSearch(mdl,s.cell,5).populate(); add=[]
        for v,x in pk:
            if nw+len(add)>=need or len(add)>=need//3+1: break
            if ns.find_atoms(x,'\0',radius=dmin): continue
            if any(s.cell.find_nearest_image(x,y,gemmi.Asu.Any).dist()<dmin for y in add): continue
            add.append(x)
        ch=w[0] if w else mdl.add_chain('W'); n=max([r.seqid.num for r in ch],default=0)
        for x in add:
            n+=1; r=gemmi.Residue(); r.name='HOH'; r.seqid=gemmi.SeqId(str(n)); a=gemmi.Atom(); a.name='O'; a.element=gemmi.Element('O'); a.pos=x; a.b_iso=15; a.occ=1; r.add_atom(a); ch.add_residue(r)
        s.setup_entities(); tag=tag0+'_b%d'%q; s.write_pdb(W+tag+'.pdb'); m,H,g=refine(P,tag,tag+'.pdb',12,True); cur=W+tag+'_r.pdb'; mt=m
        ix={tuple(h):i for i,h in enumerate(H)}; pick=lambda v:np.nan_to_num(np.array([v[ix[tuple(h)]] if tuple(h) in ix else 0 for h in P['Hu']])[o]); fc=pick(g('FC','PHFC')).conj(); fw=pick(g('FWT_nofill','PHWT_nofill')).conj(); fo=pick(m.array[:,m.column_labels().index('FOM')]); a=fom(field(fo,fc,P['cen'][o]),P['cen'][o]); b=fw/np.maximum(J.F,1e-9); xa=atoms(lo,hi); l=[z for z in open(W+tag+'.log') if z.split()[:1]==['12']][-1].split()
        print(tag,'atoms added %d total %d of %d | err %.1f density %.2f | 2mFo-DFc err %.1f density %.2f | R %s %s'%(len(add),len(ch),need,werr(a,J),dens(a,J,xa),werr(b,J),dens(b,J,xa),l[3],l[4]),flush=True)
if __name__=='__main__': build(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
