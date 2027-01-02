"""Four-mode exact Fock vs marked determinant, then check the floating experiment.
Integer pair expansions use complex numbers represented as two integers.
"""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
import sympy as S
from collections import defaultdict
from fractions import Fraction as F
from math import comb,factorial as fact,lcm,prod
import numpy as np
from click_experiment import series
assert __debug__

def circuit():
    G=S.eye(4)
    for i,j,x,y,t in [(0,1,3,4,5),(2,3,5,12,13),(0,2,15,8,17),(1,3,7,24,25)]:
        A=S.eye(4)
        A[i,i]=A[j,j]=S.Rational(x,t)
        A[i,j]=S.Rational(y,t)
        A[j,i]=-A[i,j]
        G=A*G
    G=G*S.diag(1,(3+4*S.I)/5,S.I,(5+12*S.I)/13)
    assert (G.H*G).applyfunc(S.expand)==S.eye(4)
    return G

def direct(D,cut,q,k):
    # powers of x^T (scale D) x have Gaussian integer coefficients
    Z=[[(S.re(x),S.im(x)) for x in D.row(i)] for i in range(4)]
    scale=lcm(*(int(y.q) for row in Z for x in row for y in x))
    pair=[]
    for i,row in enumerate(Z):
        for j,(a,b) in enumerate(row):
            c=tuple((i==r)+(j==r) for r in range(4))
            pair.append((c,int(a*scale),int(b*scale)))
    mass=[[F(0)]*(cut+1) for _ in range(16)]
    marks=[[[F(0)]*(cut+1) for _ in range(4)] for _ in range(16)]
    A={(0,0,0,0):(1,0)}
    for t in range(cut+1):
        for x,(a,b) in A.items():
            mask=sum(1<<i for i,y in enumerate(x) if y)
            p=q**t*F((a*a+b*b)*prod(map(fact,x)),((2*scale)**t*fact(t))**2)
            mass[mask][t]+=p
            for i,y in enumerate(x):
                marks[mask][i][t]+=p*comb(y,2)
        assert sum(a[t] for a in mass)==q**t*prod(F(k,2)+l for l in range(t))/fact(t)
        if t==cut: break
        nextA=defaultdict(lambda:[0,0])
        for x,(a,b) in A.items():
            for y,c,d in pair:
                v=nextA[tuple(i+j for i,j in zip(x,y))]
                v[0]+=a*c-b*d
                v[1]+=a*d+b*c
        A=nextA
    return mass,marks

def detseries(D,idx,q,cut):
    # Compute the exact determinant polynomial in z,y, then solve
    # 2 H g' = -H' g where H=det(1-zq D^* A D A) as truncated series in y.
    z,y=S.symbols('z y',real=True)
    h=D.rows
    A=S.eye(h)
    A[idx,idx]=1+y
    H=S.Poly((S.eye(h)-q*z*D.H*A*D*A).det(method='domain-ge'),z,y,domain=S.QQ)
    assert H.nth(0,0)==1
    g=[[F(1),F(0),F(0)]]
    for j in range(1,cut+1):
        g.append([-sum(F(2*j-i,2*j)*F(H.nth(i,u))*g[j-i][l-u]
                       for i in range(1,min(h,j)+1) for u in range(l+1)) for l in range(3)])
    return g

def run():
    U=circuit()
    q=F(1,2)
    cut=8
    cnt=0
    for k in range(1,5):
        D=(U[:,:k]*U[:,:k].T).applyfunc(S.expand_complex)
        mass,marks=direct(D,cut,q,k)
        mx=0
        for B in range(1,16):
            I=[i for i in range(4) if B>>i&1]
            subs=[b for b in range(16) if b & B == b]
            D0=D.extract(I,I)
            d=np.array(D0,dtype=complex)
            g0,w0=series(d[None,:,:],float(q),cut)
            for j,i in enumerate(I):
                g=detseries(D0,j,q,cut)
                for t in range(cut+1):
                    assert g[t][0]==sum(mass[b][t] for b in subs)
                    assert g[t][2]==sum(marks[b][i][t] for b in subs)
                    cnt+=2
            for t in range(cut+1):
                gref=sum(mass[b][t] for b in subs)
                wref=sum(marks[b][j][t] for b in subs for j in I)
                mx=max(mx,abs(float(gref)-g0[0,t]),abs(float(wref)-w0[0,t]))
        assert mx<1e-11
        print('k',k,'direct versus experiment numerical max abs gap %.4g'%mx,flush=True)
    print('Exact unmarked and diagonal-marker comparisons',cnt)
    h,n=3,4
    value=1-F((h+1)*(h+2)*(h+3),(n+h)*(n-1)*(n+h+1))*(comb(n,2)-F(n*(n-1),h+1))
    assert value==F(-8,7)
    print("Signed example m=h=3 k=1 U=I n=4 score",value)
    # C10 identity example, k=1,m=2,nu=24. Lower bound based on pi<22/7.
    lower=2*(1+F(1,5)-F(2,5)*F(11,7)*F(25,24))
    assert lower>1
    print('C10 m=2 identity strict lower bound for e_U',lower)

if __name__=='__main__':run()
