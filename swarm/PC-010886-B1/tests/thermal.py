"""Local thermal derivative inequalities. All inequalities are rational.
Only the ratios in the summary are rendered in floating point.
"""
from fractions import Fraction as F
from math import prod
from itertools import product

def log_upper(q):
    z=(q-1)/(q+1)
    return 2*sum(z**(2*j+1)/(2*j+1) for j in range(14))+2*z**29/(29*(1-z*z))

def run(n,edges,expK):
    I=range(n)
    states=list(product((-1,1),repeat=n))
    weights=[prod(q**(a[i]*a[j]) for (i,j),q in zip(edges,expK)) for a in states]
    upper=[log_upper(q) for q in expK]
    total=sum(weights)
    mx=F(0)
    cnt=0
    for f in list(product((0,1),repeat=n))[1:]+[tuple(i+1 for i in I),tuple((i+1)**2 for i in I)]:
        y=[sum(x*t for x,t in zip(f,a)) for a in states]
        zz=sum(w*t*t for w,t in zip(weights,y))/total
        J=(3*zz*zz-sum(w*t**4 for w,t in zip(weights,y))/total)/2
        h=[sum(w*a[i]*t for w,a,t in zip(weights,states,y))/total for i in I]
        s=[h[i]*x for i,x in enumerate(f)]
        for k,(i,j) in enumerate(edges):
            cov=sum(w*a[i]*a[j]*(t*t-zz) for w,a,t in zip(weights,states,y))/total
            assert cov>=0
            s[i]+=upper[k]*cov/2
            s[j]+=upper[k]*cov/2
        lhs=sum(x**3/u**2 for x,u in zip(s,h))
        assert lhs<=J
        mx=max(mx,lhs/J)
        cnt+=1
    print('sites',n,'test vectors',cnt,'max defect-sum over J',float(mx))
    # Conditioning identities at signed fields.
    for f in [tuple([1]*n),tuple(i%3 for i in I),tuple(range(1,n+1))]:
        for fields in [tuple([F(1)]*n),tuple(F(4,3)**(i%4-2) for i in I)]:
            weights_field=[w*prod(z**s for z,s in zip(fields,a)) for w,a in zip(weights,states)]
            y=[sum(x*t for x,t in zip(f,a)) for a in states]
            Y=sum(t*w for t,w in zip(y,weights_field))/sum(weights_field)
            def E(a): return sum(t*w for t,w in zip(a,weights_field))/sum(weights_field)
            Y2=E([(t-Y)**2 for t in y])
            Y3=E([(t-Y)**3 for t in y])
            for j in I:
                spin=[a[j] for a in states]
                m=E(spin)
                h=E([(t-Y)*u for t,u in zip(y,spin)])
                dg=E([(t-Y)**3*(u-m) for t,u in zip(y,spin)])-3*Y2*h
                pure=F(0)
                for b in (1,-1):
                    u=[w*(v==b) for w,v in zip(weights_field,spin)]
                    p=sum(u)/sum(weights_field)
                    mu=sum(t*w for t,w in zip(y,u))/sum(u)
                    var3=sum((t-mu)**3*w for t,w in zip(y,u))/sum(u)
                    pure+=2*b*p*p*var3
                assert -m*Y3-dg/2+pure/2==h**3/(1-m*m)
                assert h>=0 and (1+m*m)>=1
    print('  local third-cumulant derivative, mixed fields and cubic bound PASS')

run(4,[(0,1),(1,2),(2,3),(3,0),(1,3)],list(map(F,['5/4','3/2','7/6','6/5','4/3'])))
run(6,[(0,1),(2,3),(4,5),(0,2),(1,3),(2,4),(3,5)],[F(5,4)]*7)

