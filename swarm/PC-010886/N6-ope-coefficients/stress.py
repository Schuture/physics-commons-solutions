"""Keep the Ward term when bounding the normalized stress tensor coefficient."""
from math import prod
from radial import require,block_jets
from local import lowgrid
from positive import Reject

def ward_controls(L,ke,T,box,degs,fx,fy,te,degree):
    """Lower controls at the same common positive scale as known.low_values."""
    require(degree>0,'Ward degree')
    S,f,_=block_jets(L,2,ke,False)
    N=S*prod(6+c for c in f)
    require(N>0,'Ward scale')
    # (4 r_*)^3 = 6336 - 4480 sqrt(2).
    A,B=T
    X=[[6336*a-8960*b for a,b in zip(r,s)] for r,s in zip(A,B)]
    Y=[[6336*b-4480*a for a,b in zip(r,s)] for r,s in zip(A,B)]
    W=lowgrid(box,degs,(X,Y),fx,fy,degree)
    return [(a*te//N,-((-b*te)//N)) for a,b in W]

def test(mode,bounds,I,E,W):
    from targets import low_signs
    require(len(bounds)==6 and len(I)==len(W) and len(E)==3,'Ward format')
    a,b=bounds[4:]
    require(0<a<=b,'Ward endpoints')
    def check(c):
        p,q=c.numerator,c.denominator
        low=[p*i+q*w for i,(w,_) in zip(I,W)]
        quad=[[(p*x,p*y) for x,y in v] for v in E]
        low_signs('box',bounds[:4],low,quad)
    if mode=='clo':
        if min(v for v,_ in W)<=0:raise Reject('Ward lower')
        check(a)
    elif mode=='cup':
        low_signs('box',bounds[:4],I,E)
        check(b)
    elif mode=='cbox':
        check(a)
        check(b)
    else:raise ValueError(mode)
