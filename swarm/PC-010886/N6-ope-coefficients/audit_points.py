"""Use the direct PDE calculation in audit_pde.py for independent spot checks.
Only the numerical audit uses these routines. No inference from a grid of points.
"""
from pathlib import Path
import sys,time
import sample
import sample_endpoints
from audit_pde import block
from fractions import Fraction as F

def main(cut=35,only=''):
    sample.block=block
    t=time.monotonic()
    todo=sorted(sample_endpoints.tasks(cut),key=lambda t:t[:-1])
    print('Direct two-variable PDE and 70 decimal digits. Low, Ward, even, odd minima.')
    n=0
    for L,x,y,name,i,gap,args in todo:
        if only and name!=only:continue
        print(name,i,'x',x,'y',y,'gap threshold',gap,flush=True)
        sample.check_sign(*args)
        n+=1
    print('PASS direct PDE audit',n,'tests in',round(time.monotonic()-t,2),'seconds')
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 35,*sys.argv[2:])
