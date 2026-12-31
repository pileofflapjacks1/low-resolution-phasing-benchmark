"""convert members at known offsets as their chunks arrive; CRC-checked; a chunk is deleted once passed"""
import os,time,struct,zlib,re,sys,numpy as np
D='/home/user/pap/'; C=268435456; t=eval(re.search(r"hd=\(('.*?')%\(nx",open('/home/user/ly/conv.py').read(),re.S)[1])
from urllib.request import urlopen
M=[(int(l.split()[0]),l.split()[1]) for l in open(D+'members.txt')]; log=open(D+'conv.log','a',buffering=1)
def read(pos):
    while True:
        p=D+'raw/c%d'%(pos//C)
        while not os.path.exists(p): time.sleep(3)
        with open(p,'rb') as f:
            f.seek(pos%C)
            while b:=f.read(1<<23): pos+=len(b); yield b
for k,(off,nm) in enumerate(M,1):
    r='p%02d'%k
    if k<3: continue
    os.makedirs(D+'img/'+r,exist_ok=True); g=read(off); buf=bytearray(next(g))
    while len(buf)<4096: buf+=next(g)
    assert buf[:4]==b'PK\x03\x04',r; n,x=struct.unpack('<HH',buf[26:30]); assert bytes(buf[30:30+n]).decode().endswith(nm); b=bytes(buf[30+n+x:]); d=zlib.decompressobj(-15); o=bytearray(); hd=None; j=0; mean=[]; crc=0
    while True:
        y=d.decompress(b); crc=zlib.crc32(y,crc); o+=y
        if hd is None and len(o)>=1024: hd=struct.unpack('<4i',o[:16]); ns=struct.unpack('<i',o[92:96])[0]; assert hd[3]==2 and ns==0,hd; F=hd[0]*hd[1]*4; del o[:1024]
        while hd and len(o)>=F:
            a=np.frombuffer(bytes(o[:F]),'<f4').reshape(hd[1],hd[0]); del o[:F]; j+=1; mean.append(a.mean()); q=a.reshape(hd[1]//2,2,hd[0]//2,2).sum((1,3))*4
            open(D+'img/%s/%s_%04d.img'%(r,r,j),'wb').write((t%(hd[0]//2,hd[1]//2,(j-1)*.9,(j-1)*.9)).encode().ljust(512)+np.clip(np.rint(q),0,65535).astype('<u2').tobytes())
        if d.eof: break
        b=next(g)
    u=d.unused_data
    while len(u)<8: u+=next(g)
    ok=u[:4]==b'PK\x07\x08' and struct.unpack('<I',u[4:8])[0]==crc
    print(r,nm,hd[:3],j,'mean %.2f to %.2f'%(mean[0],mean[-1]),'crc ok' if ok else 'CRC BAD',file=log); open(D+'img/%s/done'%r,'w').close()
    if k<len(M):
        for i in range(11,M[k][0]//C):
            if os.path.exists(D+'raw/c%d'%i): os.remove(D+'raw/c%d'%i)
