"""conv.py index name nframes_max : stream one zip member, bin 2x2, write SMV (value = summed counts x4, uint16)"""
import sys,struct,zlib,os,numpy as np
k=int(sys.argv[1]); name=sys.argv[2]; Z='/home/user/ly/raw/ly.zip'; out='/home/user/ly/img/'+name; os.makedirs(out,exist_ok=True)
import zipfile
z=zipfile.ZipFile(Z); L=[i for i in z.infolist() if i.filename.endswith('.mrc')]; i=L[k]; print(i.filename,i.file_size,i.compress_size); f=z.open(i)
h=f.read(1024); nx,ny,nz,mode=struct.unpack('<4i',h[:16]); ns=struct.unpack('<i',h[92:96])[0]; f.read(ns); assert mode==2
mx=[];mean=[]
for n in range(nz):
    a=np.frombuffer(f.read(nx*ny*4),'<f4').reshape(ny,nx); mean.append(a.mean()); b=a.reshape(ny//2,2,nx//2,2).sum((1,3))*4; mx.append(b.max()/4)
    hd=('{\nHEADER_BYTES=  512;\nDIM=2;\nBYTE_ORDER=little_endian;\nTYPE=unsigned_short;\nSIZE1=%d;\nSIZE2=%d;\nPIXEL_SIZE=0.016;\nDISTANCE=960.0;\nPHI=%.3f;\nOSC_START=%.3f;\nOSC_RANGE=0.9;\nTIME=3.0;\nWAVELENGTH=0.02508;\nBEAM_CENTER_X=16.4;\nBEAM_CENTER_Y=16.4;\nDETECTOR_SN=901;\nBIN=1x1;\n}\n'%(nx//2,ny//2,n*.9,n*.9)).encode().ljust(512)
    open('%s/%s_%04d.img'%(out,name,n+1),'wb').write(hd+np.clip(np.rint(b),0,65535).astype('<u2').tobytes())
print(name,nz,'mean first/last',np.round(mean[:3],2),np.round(mean[-3:],2),'max',max(mx),'range of mean',min(mean),max(mean))
