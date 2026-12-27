"""Numerical audits of selected high order signs at and above the energy cut.

Use the obligation list only to choose input rows and their parameters.
The Taylor series arithmetic and scalar norm formula are in sample.py.
"""
import contextlib
import io
import sys
import time
from sample import check_sign,F
from verify import original,no_gap

def tasks(minL=35):
    jobs=[]
    with contextlib.redirect_stdout(io.StringIO()):
        original(jobs)
        no_gap(jobs)
    for label,(row,mode,limits,gap) in jobs:
        name,index=label
        L=row[4][0]
        if L<minL or not row[4][2]:continue
        if name in ('ope7u.json','ngope7v.json') or mode in ('clo','cup','cbox','box','affine'):
            a,b,c,d=box=tuple(map(F,row[:4]))
            x,y=F('.51815'),F('1.412625')
            # Dimension strips and noncentral cuts.
            if not a<=x<=b:x=(a+b)/2
            if not c<=y<=d:y=(c+d)/2
            if mode=='affine':
                a,b,c,d=limits[:4]
                w=limits[8:12]
                if sum(bool(t) for t in w)!=1 or w[2] or w[3]:continue
                if w[0]:x=limits[-1]/w[0]
                if w[1]:y=limits[-1]/w[1]
                assert a<=x<=b and c<=y<=d
                # q=0, so the functional must be positive on the OPE rectangle.
                mode='box'
                limits=limits[4:8]
            yield L,x,y,name,str(index),gap,(mode,row[4],box,limits,row[5],[(x,y)],gap)

def main(cut=35):
    t=time.monotonic()
    todo=sorted(tasks(cut),key=lambda t:t[:-1])
    print('minima of low target, raw Ward term (may have either sign in cup or cbox), even and odd tests')
    for _,x,y,name,i,gap,args in todo:
        print(name,i,'x',x,'y',y,'spin2',gap,flush=True)
        check_sign(*args)
    print('PASS',len(todo),'tests in',round(time.monotonic()-t,2),'seconds')
if __name__=='__main__':main(*map(int,sys.argv[1:]))
