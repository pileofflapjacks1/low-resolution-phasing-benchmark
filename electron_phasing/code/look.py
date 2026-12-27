import numpy as np,sys
from PIL import Image
o=[]
for r in sys.argv[2:]:
    fs=[np.fromfile('/home/user/ed/frames/%s/f_%04d.img'%(r,k),'<u2',offset=512).reshape(1024,1024).astype(float) for k in range(100,110)]
    a=sum(fs); print(r,'one frame ring bg mean/var', [(round(fs[0][512-w:512-w+20,300:700].mean(),1),round(fs[0][512-w:512-w+20,300:700].var(),1)) for w in (100,200,300,400)])
    o.append((np.clip(np.sqrt(a[162:862,162:862]/np.percentile(a[300:700,300:700],90)),0,2)*127).astype(np.uint8))
Image.fromarray(np.hstack(o)).save(sys.argv[1])
