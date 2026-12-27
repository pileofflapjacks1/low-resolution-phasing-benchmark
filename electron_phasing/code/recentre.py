"""Second set: replace the per-frame centre (misled by strong spots close to the beam) by one centre per crystal, the median. Works on .raw or .img frames in place, binned pixels."""
import sys,json,numpy as np,os
for d in sys.argv[1:]:
    m=json.load(open(d+'/meta.json')); 
    if m.get('recentred'): continue
    C=np.array(m['centers']); c0=np.median(C,0); s=np.round((np.round(C)-np.round(c0))/2).astype(int); n=0
    for k in range(m['n']):
        if not s[k].any(): continue
        for ext,off in (('raw',0),('img',512)):
            f=d+'/f_%04d.%s'%(k+1,ext)
            if os.path.exists(f):
                b=open(f,'rb').read(); a=np.frombuffer(b,'<u2',offset=off).reshape(1024,1024); open(f,'wb').write(b[:off]+np.roll(a,(s[k][0],s[k][1]),(0,1)).tobytes()); n+=1
    m['recentred']=c0.tolist(); json.dump(m,open(d+'/meta.json','w')); print(d,'frames moved',n,'centre',c0.round(1),'max shift',abs(s).max())
