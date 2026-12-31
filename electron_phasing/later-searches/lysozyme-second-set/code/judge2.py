"""judge.py weights.. : ONLY after the claim is written. True-phase score z (both hands, scrambled), measured-known amplitudes, and how close the best starts came"""
import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; import glob; os.chdir('/home/user/ly'); ref='/home/user/ly/placed.pdb'
for f in sys.argv[1:]:
    P=pickle.load(open(f,'rb')); phi,Fc,ok=truth(P,2.9,ref); P['W']=np.where(ok[P['tri']].all(1),P['W'],0); k=ok&P['good']; S=scramble(P,5); print(f,'F cc %.2f'%np.corrcoef(P['F'][k],Fc[k])[0,1])
    for n in (512,1024):
        o=ordering(P,n); print('  n',n,'true z %.1f quad %.1f terms %d'%zs(P,phi,o),'other hand %.1f'%zs(P,-phi,o)[0],'scrambled %.1f'%zs(S,phi,ordering(S,n))[0],end=' ')
        g=f[:-4]+'_n%d_s2.npz'%n
        if os.path.exists(g):
            Z=np.load(g); i=np.zeros(P['nu'],bool);i[o]=True;m=i[P['tri']].all(1); true=(P['W'][m]*np.exp(1j*(P['sgn'][m]*phi[P['tri'][m]]).sum(1))).real.sum(); w=Fc[Z['o']]*P['F'][Z['o']]; H=P['Hu'][Z['o']]; sh=[np.cos(2*np.pi*(H@np.array(v))).round() for v in ((0,0,0),(.5,.5,0),(0,0,.5),(.5,.5,.5))]
            print('score of the true phases %.0f, best found %.0f, median %.0f;'%(true,Z['e'][0],Z['med']),'cc of top 8 with the truth',[round(max((w*(Z['X'][:,a]*np.exp(-1j*s_*phi[Z['o']])).real*s).sum()/w.sum() for s in sh for s_ in (1,-1)),2) for a in range(8)],end='')
        print(flush=True)
