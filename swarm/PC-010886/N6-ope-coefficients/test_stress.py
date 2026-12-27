"""Audit the relative scale of the Ward term and the identity by rational comparisons."""
from fractions import Fraction as F
from math import comb,prod
from random import Random
from radial import direct_jets,indices,require,block_jets
from positive import UNIT,make_legs
from known import low_values,exponential
from test_blocks import evaluated
from stress import test
from positive import Reject


def nonnegative(a,b):
    # a + b sqrt(2) >= 0
    if b>=0:
        return a>=0 or 2*b*b>=a*a
    return a>=0 and a*a>=2*b*b


def free_tensor():
    """Free real scalar four point function to third order in r."""
    tab=evaluated(F(1),0,2)
    require(tab[2,0]==F(1,3) and tab[2,2]==F(2,3),'low scalar')
    # 8 r^3 (4 eta^2 - 1) = 8 r^3 (8 P_2/3 + 1/3).
    require(8*tab[2,0]==F(8,3),'free spin zero')
    remaining=F(64,3)-8*tab[2,2]
    require(remaining/4**3==F(1,2)**2,'free spin two')
    a,b=1,0
    for _ in range(3):
        a,b=12*a-16*b,12*b-8*a
    require((a,b)==(6336,-4480) and nonnegative(a,b),'rho cube')
    print('PASS free spin-two coefficient and radial factor',flush=True)


def scale_stress(L,ke,ko,d):
    rng=Random(483961+L)
    box=tuple(map(F,('.5181','.5184','1.412','1.413')))
    cols=[[rng.randrange(-200,200) if i==2 or (m+n)%2 else 0 for m,n in indices(L)]
          for i in range(4)]
    ev,od=make_legs(L,cols)
    I,E,W=low_values(L,box,ev,od,ke,ko,False,degree=d,ward=True)
    C,fac,R=direct_jets(L,2,ke,False)
    N=C*prod(6+c for c in fac)
    require(N>0,'T scale')
    jets=[[sum(t*3**i for i,t in enumerate(r)) for r in M] for M in R]
    def den(k,x,mixed):
        S,f,_=block_jets(L,0,k,mixed)
        return S*prod(2*x+c for c in f)
    def weights(t):
        return [comb(d,i)*t**i*(1-t)**(d-i) for i in range(d+1)]
    for u,v in ((0,0),(0,1),(1,0),(1,1),(F(4,7),F(3,13))):
        x=box[0]+u*(box[1]-box[0])
        y=box[2]+v*(box[3]-box[2])
        t=[a*b for a in weights(u) for b in weights(v)]
        scale=2**L*UNIT**3*exponential()[0]*den(ke,y,False)*den(ko,x,True)
        D=F(0)
        a=b=F(0)
        for m,h,p in zip(ev,(x,(x+y)/2,y),(x*x,x*y,y*y)):
            r=[sum(w*h**i for i,w in enumerate(row)) for row in zip(*m)]
            D+=r[0]
            a+=sum(c*e for c,e in zip(r,jets[0]))*p/N
            b+=sum(c*e for c,e in zip(r,jets[1]))*p/N
        require(sum(l*q for l,q in zip(I,t))<=D*scale,'identity lower')
        # Multiply by 4 r_* three times.
        for _ in range(3):a,b=12*a-16*b,12*b-8*a
        low=sum(l*q for (l,_),q in zip(W,t))
        high=sum(g*q for (_,g),q in zip(W,t))
        require(nonnegative(a*scale-low,b*scale) and nonnegative(high-a*scale,-b*scale),
                'stress relative scale')
    print('PASS Ward and identity controls',L,ke,ko,d,flush=True)


def signs():
    rng=Random(123548)
    bounds=tuple(map(F,('.9','1.2','1.1','1.6','.7','1.3')))
    passed=0
    for k in range(800):
        i,x,y,z,w=[rng.randrange(-100,100) for _ in range(5)]
        a,b,c,d,e,f=bounds
        m=('clo','cup','cbox')[k%3]
        try:
            test(m,bounds,[i],[[(v,v)] for v in (x,y,z)],[(w,w)])
        except Reject:continue
        passed+=1
        for _ in range(8):
            t=a+(b-a)*F(rng.randrange(21),20)
            u=c+(d-c)*F(rng.randrange(21),20)
            q=F(rng.randrange(21),20)
            h={'clo':e*q,'cup':f+q*1000,'cbox':e+(f-e)*q}[m]
            require(w+h*(i+x*t*t+y*t*u+z*u*u)>0,'joint signs')
    require(passed>100,'insufficient examples')
    print('PASS 800 joint sign cases, accepted',passed,flush=True)


if __name__=='__main__':
    free_tensor()
    signs()
    for opts in ((5,8,9,5),(9,12,14,9),(17,22,22,9)):scale_stress(*opts)
