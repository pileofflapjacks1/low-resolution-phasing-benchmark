import sys,numpy as np; r=sys.argv[1]; m=[];v=[]
R=np.stack([np.fromfile('/home/user/gr/img/gv_%s/gv_%s_%04d.img'%(r,r,i),'<u2',offset=512).reshape(2048,2048).astype(float) for i in range(10,20)])
for y in range(50,2000,64):
    for x in range(50,2000,64):
        b=R[:,y:y+16,x:x+16]; d=(b[1:]-b[:-1])/2**.5; m.append(b.mean()); v.append((1.4826*np.median(abs(d-np.median(d))))**2)
m,v=np.array(m),np.array(v); k=(m>320)&(m<1500); 
c=np.polyfit(m[k],v[k],1); print(r,'slope %.2f'%c[0],'zero at %.0f'%(-c[1]/c[0]),'mean',m.mean().round())
