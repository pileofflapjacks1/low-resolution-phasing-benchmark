"""read chunks in order as they arrive, md5 the whole archive, bin 2x2 and write each member as pNN"""
import os,time,struct,zlib,hashlib,re,numpy as np
D='/home/user/pap/'; T=23231421944; N=(T-1)//268435456+1; H=hashlib.md5(); buf=bytearray()
t=eval(re.search(r"hd=\(('.*?')%\(nx",open('/home/user/ly/conv.py').read(),re.S)[1])
def chunks():
    for i in range(N):
        p=D+'raw/c%d'%i; w=0
        while not os.path.exists(p):
            time.sleep(3); w+=3
            if w>1700: raise SystemExit('no chunk %d'%i)
        with open(p,'rb') as f:
            while b:=f.read(1<<23): H.update(b); yield b
        os.remove(p)
G=chunks()
def need(n):
    while len(buf)<n: buf.extend(next(G))
k=0; log=open(D+'conv.log','w',buffering=1)
while True:
    need(30)
    if buf[:4]!=b'PK\x03\x04': break
    fl,me=struct.unpack('<HH',buf[6:10]); cs,us,n,x=struct.unpack('<IIHH',buf[18:30]); need(30+n+x); nm=bytes(buf[30:30+n]).decode(); del buf[:30+n+x]
    if me==0 and cs==0: continue
    assert me==8 and fl&8,(nm,me,fl)
    k+=1; r='p%02d'%k; os.makedirs(D+'img/'+r,exist_ok=True); d=zlib.decompressobj(-15); o=bytearray(); hd=None; j=0; mean=[]
    while not d.eof:
        if not buf: need(1)
        b=bytes(buf); buf.clear(); o+=d.decompress(b)
        if hd is None and len(o)>=1024:
            hd=struct.unpack('<4i',o[:16]); ns=struct.unpack('<i',o[92:96])[0]; assert hd[3]==2 and ns==0,hd; F=hd[0]*hd[1]*4; del o[:1024]
        while hd and len(o)>=F:
            a=np.frombuffer(bytes(o[:F]),'<f4').reshape(hd[1],hd[0]); del o[:F]; j+=1; mean.append(a.mean()); q=a.reshape(hd[1]//2,2,hd[0]//2,2).sum((1,3))*4
            open(D+'img/%s/%s_%04d.img'%(r,r,j),'wb').write((t%(hd[0]//2,hd[1]//2,(j-1)*.9,(j-1)*.9)).encode().ljust(512)+np.clip(np.rint(q),0,65535).astype('<u2').tobytes())
    buf[:0]=d.unused_data; need(24); assert buf[:4]==b'PK\x07\x08'; del buf[:24]
    print(r,nm.split('/')[-1],hd[:3],j,'mean %.2f to %.2f'%(mean[0],mean[-1]),file=log); open(D+'img/%s/done'%r,'w').close()
for b in G: pass
print('md5',H.hexdigest(),file=log)
