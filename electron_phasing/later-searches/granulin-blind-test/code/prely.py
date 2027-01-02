"""prep.py table.pkl out : preprint authors' preparation, same code as for lysozyme (auk.py), for granulin: I23, a = 103.3 A, 248 residues of average composition"""
import sys,os; IN,OUT=[os.path.abspath(p) for p in sys.argv[1:3]]; rest=sys.argv[3:]; src=open('/home/user/cg/auk.py').read().replace("if __name__=='__main__':","if 1:")
src=src.replace("SETS=dict(","SETS=dict(gr=(IN,None,'P43212',(77.53,77.53,37.33),dict(C=613,N=193,O=185,S=10),8),"); sys.argv=['auk','gr',OUT]+rest; exec(src)
