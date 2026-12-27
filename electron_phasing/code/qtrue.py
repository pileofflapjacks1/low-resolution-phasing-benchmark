"""Diagnostic (uses the deposited model): score of the true phases in the authors' own weights, against what the search finds."""
import sys,json; from pathlib import Path; sys.path[:0]=['/home/user/ed/authors/SSpence-main','/home/user/ed/code']
import numpy as np
def main(h):
    from sspence import baseline
    from sspence.experiment import build
    import sspence.experiment as X, pickle
    p=Path('/home/user/ed/auth_%s/experiment.json'%h); spec=json.loads(p.read_text()); a=build(spec,p.parent,2); pickle.dump(a,open('/home/user/ed/out/tab_%s.pkl'%h,'wb'))
if __name__=='__main__': main(sys.argv[1])
