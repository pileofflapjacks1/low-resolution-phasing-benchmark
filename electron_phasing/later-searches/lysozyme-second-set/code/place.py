from rb import *
S=setup(.05,.33); a=minimize(cost,np.r_[np.array([-2.5,-3.3,1.8])/5,.45,.12,-1.03],args=(S,),method='Powell',options=dict(maxfev=250,xtol=.005)); x=a.x; print('cc %.3f'%-a.fun,(x[:3]*5).round(2),x[3:].round(2))
X=(X0-cm)@Ro.from_rotvec(x[:3]*np.pi/36).as_matrix().T+cm+x[3:]; i=0; out=['CRYST1   78.500   78.500   37.770  90.00  90.00  90.00 P 43 21 2     8\n']
for l in open('193l.ent'):
    if l.startswith('ATOM') and l[16] in ' A': out.append(l[:30]+'%8.3f%8.3f%8.3f'%tuple(X[i])+l[54:]); i+=1
open('placed.pdb','w').writelines(out+['END\n'])
