"""Find complex zero candidates for the full imaginary-time propagator."""
from helix_powers import generate
from helix_certificate import polynomial
from math import gcd

def coefficients(n,b,steps=None):
    return [f for f in generate(b,n,steps)]

def heat(C,t,endpoint,extra=0):
    # t a rational pair. sum C_j*(t/2)^j/j!
    u,v=t
    m=len(C)-1
    p=[0]*len(C[-1][endpoint])
    h=u**m
    for j in range(m,-1,-1):
        for i,x in enumerate(C[j][endpoint]):
            p[i]+=x*h
        if j:
            h=(h//u)*j*2*v
    return polynomial(p),h

def probe(n,b,steps,times):
    import numpy as np
    print('n,b,steps',n,b,steps)
    C=coefficients(n,b,steps)
    for t in times:
        for e in (1,2):
            p,h=heat(C,t,e)
            r=np.roots([x/p[0] for x in p]); r=1./r[abs(r)>1.e-12]
            print('t',t,'e',e, 'first',np.round(sorted(r,key=abs)[:6],4))
            print('first nonreal',np.round(sorted([z for z in r if z.imag>1.e-5],key=abs)[:2],4))
if __name__=="__main__":
    probe(4,2,240,[(1,8),(1,4),(1,2),(3,4),(1,1),(3,2),(2,1),(3,1),(5,1)])

