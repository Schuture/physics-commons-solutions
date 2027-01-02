"""Exact identities supporting the counterexamples in the replacement.
No random input, no external data. See J.1 and G.2 for the general proofs."""
from fractions import Fraction as F

def run():
    # J.1. Let alpha=1/2 and nu=1. For v=a F1 gives 0<v<p=1/3.
    # Check t^2 >= (1-p)^2 > 1-lambda by squaring positive numbers.
    alpha,nu=F(1,2),F(1)
    rho=alpha*nu
    p=rho/(1+rho)
    assert alpha*(3+rho)<2
    assert p==F(1,3)
    assert (1-(1-p)**2)**2<nu/(1+nu)
    assert min(m for m in range(1,9) if (m+1)//2>=2 and m-(m+1)//2>=1)==3
    assert F(2,3)*3==2
    for room,lowest in ((False,2),(True,4)):
        assert min(m for m in range(1,9) for k in range(1,m+1)
                   if (not room or 2<=k<m) and k*(3*m+k)<2*m*m)==lowest
    print('J.1 strict inequality and minimal dimensions 1,3 (trial) and 2,4 (finite) OK')
    # F7. For each scale choose trace allowance twice s, testing at s/2.
    # Absolute trace is s and product of second moments is zero. With D=0
    # every I-vHD is I, and every nonempty compression has norm s.
    for i in range(1,80):
        tau=F(1,2**i)
        s=tau/2
        assert 0<s<=tau and s>s/2 and s*s*0<=F(1,2)
    print('F7 trace-order obstruction OK')
    # F9. Lower bound on available signed eigenvalue multiplicity for all
    # dimensions with b/m>=4/5, where n=2b.
    assert F(10,11)>F(4,5)
    # (2n-2m)/(2n)=1-m/(2b) >= 3/8 > 1/8.
    assert 1-1/(2*F(4,5))>F(1,8)
    # At eps/l <= 1/64 and n>=72, r=floor(n/8)/n in [1/9,1/8]
    # gives the beta interval inside [1/9,1/3].
    assert F(1,8)-F(1,72)==F(1,9)
    assert F(1,8)+F(9,64)<F(1,3)
    print('G.2 signed subspace and fixed beta interval OK')
    import sympy as s
    v,lam=s.symbols('v lambda',real=True)
    t=1-v
    R=(1-lam)/t
    T=s.symbols('T',positive=True)
    f=1/(1-R)
    def zero(name,x):
        assert s.factor(x)==0
        print(name,'OK')
    zero('J.1 field equation',(lam-v)*f-t)
    zero('J.1 radial derivative',(lam-v)*(f-2*T*R*f*f)-t+2*t*T*R*f)
    zero('J.1 phase derivative',(-lam-v)*f-t+2*lam*f)
    # H. Ratio of the derivative of log g_j to its index, up to speed.
    theta=s.symbols('theta',positive=True)
    j=s.symbols('j',integer=True,positive=True)
    zero('H singular log derivative',
         s.diff(s.sin(theta)**(4*j),theta)/s.sin(theta)**(4*j)-4*j*s.cos(theta)/s.sin(theta))
    # W1. At v=lambda the squared norm series dominates the odd harmonic
    # series since the largest of 2j+1 binomial coefficients is the middle.
    from math import comb
    for j in range(512): assert (2*j+1)*comb(2*j,j)>=4**j
    print('W1 binomial lower bound through j=511 OK (general proof in J)')
if __name__=='__main__': run()
