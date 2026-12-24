from jointrrr import *
N='4lzt,1ps5,2pc2,193l,8dz7,1aki,2fbb'.split(','); S=Set(N,'193l','rot_lyso9.npz','S3')
def job(a):
    d,use,seed,st=a; j=J(S,d,S.trueO,use); t=time.time(); b,js,h=j.run(seed,300,start=j.nearest() if st else None); r2=j.r.solve([j.C[i][b[1][i]] if i in use else None for i in range(S.n)],use,np.random.default_rng(0))[0].min()
    return d,use,seed,st,b[0],r2,j.dist(b[1]),j.dist(js),[round(h[k][0],3) for k in (0,20,50,100,200,299)],[h[k][1] for k in(20,100,299)],[len(j.C[i]) for i in use],time.time()-t
if __name__=='__main__':
    jobs=[(d,u,s,st) for d in (10,8) for u in ([3,4,5,6],list(range(7))) for st,ss in ((1,[0]),(0,[1,2,3])) for s in ss]
    with Pool(4) as p:
        for r in p.imap(job,jobs): print('%g A use %s seed %d %s | best R %.3f polished %.3f | centre errors best %s final %s | R trace %s changes %s | cands %s %.0fs'%(r[0],r[1],r[2],'FROM TRUTH' if r[3] else 'random',*r[4:]),flush=True)
