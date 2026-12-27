#!/usr/bin/env python3
"""Small numerical checks for the finite size criterion and added gates."""
from verify_hierarchy import np,pi,X,Z,Id,tensor,configs,unitary,norm,kick
from verify_curvature import core,average
from scipy.linalg import expm
seed=443914
rng=np.random.default_rng(seed)
def orbit(U,A,n):
    P=np.linalg.matrix_power(U,n)
    return P.conj().T@A@P
def chosen(n,j,mat):
    return tensor([mat if i==j else Id for i in range(n)])
def interaction_picture(U,F,A,n):
    v=np.eye(len(U),dtype=complex)
    for k in range(n):
        v=v@orbit(U,F,n-k)
    return v.conj().T@orbit(U,A,n)@v

def finite():
    mx=np.zeros(4)
    for rep in range(12):
        n=5
        h=rng.uniform(-pi,pi,n)
        g=rng.uniform(.04,.16,n)
        J=rng.uniform(.1,.9,n-1)
        u=unitary(h,J,g)
        v=unitary(h[:3],J[:2],g[:3])
        extra=np.eye(4)
        j=1
        A=chosen(3,j,Z)
        B=np.kron(A,extra)
        F=chosen(3,0,kick(.55))
        E=np.kron(F,extra)
        N0=17
        difference=max(norm(orbit(u,B,k)-np.kron(orbit(v,A,k),extra),2) for k in range(N0))
        p=core(u,B)[6]
        q=core(v,A)[6]
        longerr=2*(np.sqrt(p/N0)+np.sqrt(q/N0))
        for N in (1,7,17,171,30723,0):
            dist=norm(average(u,B,N)-np.kron(average(v,A,N),extra),2)
            mx[0]=max(mx[0],dist/(difference+longerr))
            if 0<N<=N0: mx[1]=max(mx[1],dist/difference)
        for k in (2,9,19):
            pert=orbit(E@u,B,k)
            ip=interaction_picture(u,E,B,k)
            assert norm(pert-ip,2)<1e-10
            short=np.kron(orbit(F@v,A,k),extra)
            bound=norm(orbit(u,B,k)-np.kron(orbit(v,A,k),extra),2)+2*sum(
                   norm(orbit(u,E,r)-np.kron(orbit(v,F,r),extra),2) for r in range(1,k+1))
            mx[2]=max(mx[2],norm(pert-short,2)/(bound+1e-14))
        # Near conservation from distance to the infinite mean.
        T=average(u,B,0)
        cr=np.trace(B@orbit(u,B,7)).real/len(u)
        mx[3]=max(mx[3],(1-cr)/(2*norm(T-B,2)**2))
    print("combined box, short box, local update, invariant-component ratios",np.round(mx,7))
    assert max(mx)<1.00001

def scale():
    # Bounds for D^2 exp(-A r) and log cutoff error.
    for c in (3,9,23,120):
        for b in (1,9,80):
            A=2*c+8*b
            for r in (5,10,100):
                lhs=2*c*r*np.log(2)-A*r+2*b*r
                assert lhs<=-5*b*r
                assert 2*sum(np.exp(-b*r*(2**k-1)) for k in range(1,12))<=1
                lam=300*A
                m=r//4
                assert A*r-lam*m/2<=-2*b*r
                assert 2*A*r-np.log(1/m)-lam*m<=-2*b*r
    print("dimension and time range inequalities pass")

if __name__=="__main__":
    print("seed",seed)
    finite()
    scale()
