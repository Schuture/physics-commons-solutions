"""Reaching a smaller rectangle using extra mixed exclusions and only the odd unitarity bound."""
from tiles import *
from fractions import Fraction as F
def jobs(L):
    for t in tasks(L,'reduce4'):
        if t[0].startswith('reduce') and t[0].split('_')[-1] in ('0','1','6'):
            yield t
            a,b,c,d=map(F,t[1])
            for i,(u,v) in enumerate(((c,(c+d)/2),((c+d)/2,d))):
                yield t[0]+'y'+str(i),(a,b,u,v),*t[2:]
    yield from tasks(L,'reduce4b')
    for i,(c,d) in enumerate(((1.518,1.54),(1.52,1.537),(1.525,1.535))):
        yield f'r4_L{L}b_{i}',(.518,.518225,1.40945,1.4139),(1.0515,1.053,c,d),('elo','eup')
if __name__=='__main__':
    L,n=map(int,sys.argv[1:3])
    batch(L,n,list(jobs(L)))
