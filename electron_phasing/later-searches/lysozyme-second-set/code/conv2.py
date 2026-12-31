"""convert member 0 from the contiguous beginning of the zip. conv1.py name end_bytes"""
import struct,zlib,os,sys,numpy as np,re
src=open('/home/user/ly/conv.py').read(); t=eval(re.search(r"hd=\(('.*?')%\(nx",src,re.S)[1]); f=open('/home/user/ly/raw/ly.zip','rb'); f.seek(int(sys.argv[3])); b=f.read(30); n,x=struct.unpack('<HH',b[26:30]); print(f.read(n),flush=True); f.read(x)
name,end=sys.argv[1],int(sys.argv[2]); out='/home/user/ly/img/'+name; os.makedirs(out,exist_ok=True); d=zlib.decompressobj(-15); buf=bytearray(); k=0; F=4096*4096*4; first=True
while f.tell()<end and not d.eof:
    buf+=d.decompress(f.read(min(1<<24,end-f.tell())))
    if first: nz=struct.unpack('<i',buf[8:12])[0]; del buf[:1024]; first=False
    while len(buf)>=F:
        q=np.frombuffer(bytes(buf[:F]),'<f4').reshape(2048,2,2048,2).sum((1,3))*4; del buf[:F]; k+=1
        open('%s/%s_%04d.img'%(out,name,k),'wb').write((t%(2048,2048,(k-1)*.9,(k-1)*.9)).encode().ljust(512)+np.clip(np.rint(q),0,65535).astype('<u2').tobytes())
print(k,'frames of',nz,'finished',d.eof,'end at',f.tell()-len(d.unused_data),d.unused_data[:60],len(buf))
