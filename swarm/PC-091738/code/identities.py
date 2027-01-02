"""Local operators and a signed minor identity, exactly over Q(i)."""
from itertools import product, combinations
import sympy as s
from fermion import sector

if not __debug__:
    raise RuntimeError('Enable assertions')
kron=s.kronecker_product
zero,eye=s.zeros,s.eye
r=s.Rational


def interactions():
    # Direct Pauli construction, no swaps used for exchange.
    p=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
    def dot(n,i,j):
        return sum([kron(*(z if a in (i,j) else eye(2) for a in range(n)))
                     for z in p],zero(2**n))/4
    # Path 0,1,2,3. Middle sites form the singlet.
    sg=s.Matrix([0,1,-1,0])
    R=kron(eye(2),sg,eye(2))
    L=dot(4,0,1)
    H=dot(4,2,3)
    assert R.T*L*R==R.T*H*R==zero(4)
    assert R.T*L**2*R==R.T*H**2*R==r(3,8)*eye(4)
    assert -R.T*(L*H+H*L)*R==dot(2,0,1)
    # Compute the no-double-occupancy product of hops around the four edges.
    # Include a spectator spin at site 4. Local spin order is 1,2,3,4.
    C=zero(16)
    for k in range(5):
        terms=[sector(5,[(i,(i+1)%4,1)],k,4-k) for i in range(4)]
        A,D,Z=terms[0]
        P=eye(A.rows)-D.applyfunc(lambda x: int(x!=0))
        word=P
        for kin,_,_ in terms:
            word=P*kin*word
        # Change from up/down order to physical site order for a hole at zero.
        W=zero(A.rows,16)
        for b in range(A.rows):
            if D[b,b] or Z[0][b,b]:
                continue
            bits=[int(bool(Z[i][b,b]<0)) for i in range(1,5)]
            inv=sum(bits[i]>bits[j] for i in range(4) for j in range(i+1,4))
            W[b,int(''.join(map(str,bits)),2)]=(-1)**inv
        C+=W.T*word*W
    for b in range(16):
        w=format(b,'04b')
        assert C[int(w[1:3]+w[0]+w[3],2),b]==1
    assert C.T*C==C**3==eye(16)
    R=kron(eye(4),sg)
    assert R.T*(2*eye(16)-C-C.T)*R/2==r(3,2)*eye(4)-2*dot(2,0,1)
    # At -1 on an exterior path, arbitrary links u, v and leaf k.
    u,v,k=s.symbols('u v k')
    nadj=s.Matrix([[0,u,0,0],[u,0,v,0],[0,v,0,k],[0,0,k,0]])
    assert s.cancel((eye(4)-nadj).inv()[0,2]-u*v/((1-u*u)*(1-k*k)-v*v))==0
    # Square loop probability to leading order, including the leaf.
    assert r(1,2)*r(3,4)/(1-r(1,2)**2)==r(1,2)
    print('Pauli exchange, signed projected hops, cyclic compression and Green entry passed.')


def trace(n,m,dt,w):
    # Enumerate exterior powers in the position basis, then evaluate the
    # space-time determinant one minor at a time. Use cyclic operator A0
    # with +F^2 on the last link.
    F=eye(n)*(1-dt/4)
    for i in range(n-1):
        F[i,i+1]=F[i+1,i]=w[i]*dt/2
    sites=range(n)
    sets=[x for j in range(n+1) for x in combinations(sites,j)]
    G=s.Matrix([[F.extract(u,v).det() if len(u)==len(v) else 0 for v in sets] for u in sets])
    DD=s.diag(*[(1+dt)**len(set(u)&set(v)) for u,v in product(sets,repeat=2)])
    L=kron(G,G)*DD*kron(G,G)
    answer=(L**m).trace()
    d=n*m
    shift=s.zeros(m)
    for i in range(m):
        shift[i,(i+1)%m]=1 if i<m-1 else -1
    W=kron(shift,F)
    A=eye(d)-kron(shift,F**2)
    K=-W*A.inv()*kron(eye(m),F)
    assert A.det()==(eye(n)+F**(2*m)).det()
    total=0
    for subset in product([0,1],repeat=d):
        X=[i for i,b in enumerate(subset) if b]
        coeff=A.det()*K.extract(X,X).det()
        B=eye(2**n)
        for j in range(m):
            J={i for i in sites if subset[n*j+i]}
            B=B*G*s.diag(*[int(J<=set(u)) for u in sets])*G
        assert coeff==B.trace()
        total+=dt**len(X)*coeff**2
    assert answer==total
    print(n,'sites,',m,'slices, every signed trace, squared sum and full trace passed.')


if __name__=='__main__':
    interactions()
    trace(2,3,r(1,5),[r(1,10)])
    trace(3,2,r(1,6),[r(1,30),r(1,9)])
