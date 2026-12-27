"""relatives of crambin: chain A, side chains kept where the residue is the same, otherwise cut to CB"""
import sys
T='TTCCPSIVARSNFNVCRLPGTPEALCATYTGCIIIPGATCPGDYAN'
A3=dict(ALA='A',ARG='R',ASN='N',ASP='D',CYS='C',GLN='Q',GLU='E',GLY='G',HIS='H',ILE='I',LEU='L',LYS='K',MET='M',PHE='F',PRO='P',SER='S',THR='T',TRP='W',TYR='Y',VAL='V',PTR='Y')
from difflib import SequenceMatcher
def nw(a,b,g=-4):
    import numpy as np
    S=np.zeros((len(a)+1,len(b)+1)); S[:,0]=np.arange(len(a)+1)*g*.3;S[0]=np.arange(len(b)+1)*g*.3; D=np.zeros(S.shape,int)
    for i in range(1,len(a)+1):
        for j in range(1,len(b)+1): c=[S[i-1,j-1]+(5 if a[i-1]==b[j-1] else -1),S[i-1,j]+g,S[i,j-1]+g]; D[i,j]=int(np.argmax(c)); S[i,j]=max(c)
    i,j=len(a),len(b);P=[]
    while i and j:
        if D[i,j]==0: P.append((i-1,j-1)); i-=1;j-=1
        elif D[i,j]==1: i-=1
        else: j-=1
    return P[::-1]
for p in ('1okh','2plh','3szs'):
    L=[l for l in open(p+'.ent') if l[:4]=='ATOM' and l[21]=='A' and l[16] in ' A']; rs=[];sq=''
    for l in L:
        r=l[22:27]
        if r not in rs: rs.append(r); sq+=A3.get(l[17:20],'X')
    al=dict((rs[j],i) for i,j in nw(T,sq)); idn=sum(T[i]==sq[j] for i,j in nw(T,sq)); out=[]
    for l in L:
        r=l[22:27]
        if r not in al or l[76:78].strip()=='H': continue
        same=T[al[r]]==A3.get(l[17:20],'X')
        if same or l[12:16].strip() in ('N','CA','C','O','CB'): out.append(l[:22]+'%4d '%(al[r]+1)+l[27:])
    open('m_%s.pdb'%p,'w').writelines(out); print(p,'identity %d of 46'%idn,len(al),'residues',len(out),'atoms')
