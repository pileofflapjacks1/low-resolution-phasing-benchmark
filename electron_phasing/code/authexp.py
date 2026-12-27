"""write set-2 (and set-1) crystals for the authors' program from the exported arrays; common indexing, static beam, variances included"""
import sys,json,os,numpy as np
from dials.array_family import flex
src,flipf,outd=sys.argv[1:4]; import pickle; flip=json.load(open(flipf))
for c in pickle.load(open(src,'rb')):
    r=c['run']; p='/home/user/ed/pr2/'+r[1:]; s=flip.get(r); 
    if s is None: continue
    t=flex.reflection_table.from_file(p+'/integrated.refl'); t=t.select(t.get_flags(t.flags.integrated_sum)); assert len(t)==len(c['h']); g=np.array([1,s,s]); h=(c['h']*g).astype(int); t['miller_index']=flex.miller_index([tuple(map(int,x)) for x in h]); t['intensity.sum.variance']=flex.double(c['V']*55.)
    w=np.radians(c['osc'][1]); xyz=np.array(t['xyzcal.px']); xyz[:,2]=(c['phi']-np.radians(c['osc'][0]))/w; t['xyzcal.px']=flex.vec3_double(xyz.astype(float)); 
    for k in ('shoebox',):
        if k in t: del t[k]
    e=json.load(open(p+'/geo.expt')); A=c['A']@np.diag(g); X=e['crystal'][0]; X['A_at_scan_points']=[a.ravel().tolist() for a in A]; R=np.linalg.inv(A[len(A)//2]); X['real_space_a'],X['real_space_b'],X['real_space_c']=[v.tolist() for v in R]; X.pop('B_at_scan_points',None); X.pop('B_covariance',None)
    b=e['beam'][0]; b['direction']=(-c['s0']/np.linalg.norm(c['s0'])).tolist(); b.pop('s0_at_scan_points',None)
    d='/home/user/ed/%s/%s'%(outd,r); os.makedirs(d,exist_ok=True); json.dump(e,open(d+'/integrated.expt','w')); t.as_msgpack_file(d+'/integrated.refl')
print('written')
