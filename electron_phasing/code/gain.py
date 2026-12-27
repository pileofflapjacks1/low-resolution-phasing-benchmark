import numpy as np,sys
for r in sys.argv[1:]:
    a=[np.fromfile('/home/user/ed/frames/%s/f_%04d.img'%(r,k),'<u2',offset=512).reshape(1024,1024).astype(float) for k in (100,101)]
    for w in (150,250,350):
        s=slice(512-w,512-w+16),slice(400,624); x,y=a[0][s],a[1][s]; ok=(x+y)<np.percentile(x+y,99.5); d=(x-y)[ok]; print(r,w,'gain',d.var()/(x+y)[ok].mean(), 'zeros',(x==0).mean())
