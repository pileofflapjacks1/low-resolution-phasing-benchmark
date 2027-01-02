import sys,numpy as np; from PIL import Image
r=sys.argv[1]; k=[int(i) for i in sys.argv[2].split(',')]; R=[np.fromfile('/home/user/gr/img/gv_%s/gv_%s_%04d.img'%(r,r,i),'<u2',offset=512).reshape(2048,2048).astype(float) for i in k]
o=[]
for a in R: b=a.reshape(1024,2,1024,2).max((1,3)); o.append(np.clip((b-np.percentile(b,2))/(np.percentile(b,99.7)-np.percentile(b,2)),0,1)**.6*255)
Image.fromarray(255-np.hstack(o).astype('u1')).save('/tmp/p.png')
a=R[0]; print('row/col profile through the image',[round(a[1000+i:1010+i].mean()) for i in range(-900,1000,200)],np.percentile(a,[0,1,5,50,95,99,99.9]))
