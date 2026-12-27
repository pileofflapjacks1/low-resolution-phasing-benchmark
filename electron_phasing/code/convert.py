"""Stream movies from the archive; centre direct beam (integer pixels), bin 2x2, write SMV frames + meta."""
import tarfile,sys,subprocess,re,json,os,numpy as np
from concurrent.futures import ThreadPoolExecutor
src,out=sys.argv[1:3]; lim=int(sys.argv[3]) if len(sys.argv)>3 else 10**9
OFF=int(sys.argv[4]) if len(sys.argv)>4 else 0
p=subprocess.Popen(['lbzip2','-dc','-n','2']+([] if src=='-' else [src]),stdout=subprocess.PIPE,bufsize=1<<22); t=tarfile.open(fileobj=p.stdout,mode='r|',bufsize=1<<20); done=0
def center(a):
    g=a[768:1280,768:1280].astype(np.float32); g=g[:512//8*8].reshape(64,8,64,8).sum((1,3)); i=np.unravel_index(g.argmax(),g.shape); y0,x0=768+i[0]*8+4,768+i[1]*8+4
    for r in (24,14,14):
        y,x=int(round(y0)),int(round(x0)); w=a[y-r:y+r+1,x-r:x+r+1].astype(float); w=np.clip(w-np.percentile(w,60),0,None); s=w.sum()
        if s<=0: break
        gy,gx=np.mgrid[-r:r+1,-r:r+1]; y0,x0=y+(w*gy).sum()/s,x+(w*gx).sum()/s
    return y0,x0
for m in t:
    b=os.path.basename(m.name)
    if b.startswith('.') or not m.isfile(): continue
    run=os.path.basename(os.path.dirname(m.name))
    if not run.isalnum(): continue
    d=os.path.join(out,run)
    if os.path.exists(d+'/meta.json'): continue
    if b.endswith('.mdoc'):
        os.makedirs(d,exist_ok=True); open(d+'/meta.mdoc','wb').write(t.extractfile(m).read())
    if b.endswith('.mrc') and m.size>10**8:
        os.makedirs(d,exist_ok=True); f=t.extractfile(m); h=np.frombuffer(f.read(1024),'<i4'); nx,ny,nz,mode=h[:4]; f.read(h[23]); C=[]
        dt={0:'i1',1:'<i2',6:'<u2',2:'<f4'}[int(mode)]; sz=np.dtype(dt).itemsize*nx*ny; raw=[]
        for k in range(nz): 
            a=np.frombuffer(f.read(sz),dt).reshape(ny,nx)+np.int32(OFF); c=center(a); C.append(c); dy,dx=1024-int(round(c[0])),1024-int(round(c[1]))
            if k==50: print('raw percentiles',np.percentile(a[300:1748,300:1748],[0,1,50,99,100]),'corner',a[:200,:200].mean().round(1),a[:200,:200].std().round(1),flush=True)
            a=np.clip(a,0,None); z=np.zeros((ny,nx),np.uint32); z[max(0,dy):ny+min(0,dy),max(0,dx):nx+min(0,dx)]=a[max(0,-dy):ny-max(0,dy),max(0,-dx):nx-max(0,dx)]
            z=z.reshape(ny//2,2,nx//2,2).sum((1,3)).clip(0,65535).astype('<u2'); z.tofile(d+'/f_%04d.raw'%(k+1))
        json.dump(dict(n=int(nz),name=b,offset=OFF,centers=np.array(C).tolist()),open(d+'/meta.json','w')); C=np.array(C)
        print(run,b,nz,mode,'beam',C.mean(0).round(1),'sd',C.std(0).round(1),'max',z.max(),'mean',z.mean().round(2),flush=True); done+=1
        if done>=lim: break
p.kill()
