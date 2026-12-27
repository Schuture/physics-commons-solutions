"""Alternative finite compressed count test for (DB11).
All two-site and static blocks are rational. Strict signs even at degeneracy
are obtained by exact symmetric congruence. This checks small pencils only.
"""
from sympy import Matrix,diag,zeros,eye,Rational as Q
def inertia(a):
    """Number strictly negative and dimension of kernel."""
    assert a==a.T
    neg=0
    while a.rows:
        k=next((j for j in range(a.rows) if a[j,j]),None)
        if k is None:
            pair=next(((i,j) for i in range(a.rows) for j in range(i)
                       if a[i,j]), None)
            if pair is None:
                return neg,a.rows
            i,j=pair
            b=eye(a.rows)
            b[i,j]=1
            a=b.T*a*b
            k=j
        a=a.copy()
        a.row_swap(k,0)
        a.col_swap(k,0)
        neg+=1 if a[0,0]<0 else 0
        a=a[1:,1:]-a[1:,:1]*a[:1,1:]/a[0,0]
    return neg,0
def compressed(R,H,J,d):
    z=(eye(R.rows)-d*R).inv()*d
    return J-H.T*z*H

# A fourth-order central tangency plus a pair of equal crossings in one
# direction and one crossing in the other. The off-diagonal coupling
# sends each positive field to a static coordinate in the complement.
T=diag(1+Q(1,1000),1+Q(1,1000),1-Q(1,1000),1+Q(1,1000))
J=T-eye(4)
def change(t):
    p=Q(1,1000)
    M=diag(2*p*t,2*p*t,-2*p*t,p*(1-(1-2*t)**4))
    c=t*Q(1,2000)*diag(1,1,-1,1)
    z=t*diag(p,-p,p,-p)
    return (M+c*(eye(4)+z).inv()*c.T).row_join(c).col_join(c.T.row_join(z))
def trial(ext):
    far=diag(zeros(4),-T,zeros(ext),3*eye(2))
    C=zeros(8,far.rows)
    C[4:,0:4]=eye(4)
    if ext:
        for j in range(4):
            C[4+j,4+j]=Q(1,100)
    B=eye(8)[:,:4]
    V=B.row_join(C)
    G=C*(far-eye(far.rows)).inv()*C.T
    M=diag(T,far)
    base=inertia(M-eye(M.rows))[0]
    for t in (Q(0),Q(1,4),Q(1,2),Q(3,4),Q(1)):
        d=change(t)
        assert max(sum(abs(v) for v in d.row(i)) for i in range(8))<Q(1,100)
        H=compressed(G,B,J,d)
        neg,nz=inertia(M-eye(M.rows)-V.T*d*V)
        assert (neg-base,nz)==(inertia(H)[0]-inertia(J)[0],inertia(H)[1])
        if not ext and t==Q(1,2):
            assert H==zeros(4) and nz==4 and neg-base==-1
        if t==1: assert neg-base==1 and nz==0
        print("extra zero modes, mark, count change, nullity",ext,t,neg-base,nz)
    return G,B
G,B=trial(0)
H,C=trial(7)
d=change(Q(1))
R0=G+B*J.inv()*B.T
R1=H+C*J.inv()*C.T
def norm1(M):
    return max(sum(abs(v) for v in M.col(i)) for i in range(M.cols))
test=norm1((eye(8)-d*R0).inv())*norm1(d*(R1-R0))
assert test<1
print('inverse stability ratio upper',test)
for u in (Q(0),Q(5,13),Q(3,5),Q(12,13),Q(1)):
    v=(1-u*u)**Q(1,2)
    L=(v*B).row_join(u*C)
    JJ=diag(J,J)
    M=compressed(v*v*G+u*u*H,L,JJ,d)
    assert inertia(M)==(inertia(JJ)[0]+1,0)
print('joint inertia conserved at five points')

