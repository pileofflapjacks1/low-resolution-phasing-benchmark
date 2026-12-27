import struct,numpy as np,glob,sys
f=sorted(glob.glob('raw/lam01/*.mrc'))[150]; d=open(f,'rb').read(); h=struct.unpack('<4i',d[:16]); ext=struct.unpack('<i',d[92:96])[0]; print(f,h,ext); dt={0:'i1',1:'<i2',2:'<f4',6:'<u2'}[h[3]]; a=np.frombuffer(d[1024+ext:],dt)[:h[0]*h[1]].reshape(h[1],h[0]).astype(float); print(np.percentile(a,[0,.1,1,50,99,99.9,100]))
b=np.clip(np.log(np.clip(a+20,1,None)),2,8); b=(b-b.min())/(b.max()-b.min())
open('v.pgm','wb').write(b'P5 1024 1024 255\n'+(b.reshape(1024,2,1024,2).max((1,3))*255).astype('u1').tobytes()); c=a[900:1150,900:1150]; print('centre max',c.max(),np.unravel_index(a[600:1400,600:1400].argmax(),(800,800)))
