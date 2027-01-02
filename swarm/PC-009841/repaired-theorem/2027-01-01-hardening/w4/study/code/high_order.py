"""Check the supplementary constants, including the otherwise hidden odd degree.
Pure symbolic assertions followed by a numerical comparison if sector files given.
"""
from pathlib import Path
import sympy as s
import sys
assert __debug__

def zero(u): assert s.cancel(u)==0
def factors():
    m,r,b=s.symbols("m r b",positive=True)
    n=r*m; h=b*m; v=r/b
    C=r*(1+r/b); D=C**2/4
    def transfer(l,active):
        # active=0 is flat. For exactly d positive transfer sites count the
        # occupation prefixes using the rising/falling factorial formula
        # for the binomial ratio C(n+d-1,h+l-1)/C(n-1,h-1).
        if not l: return 1
        if not active: return s.ff(n,l)**2/(s.rf(h,l)*s.factorial(l))
        return sum(s.ff(h,d)/s.factorial(d)*s.binomial(l-1,d-1)*
                   (s.rf(n,d)*s.ff(n-h,l-d)/s.rf(h,l))**2 for d in range(1,l+1))
    dt=[s.factor(transfer(l,1)-transfer(l,0)) for l in range(4)]
    zero(dt[1])
    zero(dt[2]-n**2*(h-1)/(h*(h+1)))
    zero(dt[3]/dt[2]-(h*h+h*n*n-2*h*n+2*h-4*n)/((h+1)*(h+2)))
    f1=n+n*n/h
    f2=n*(n-1)/2+(n-1)*n**2/h+transfer(2,0)-f1**2/2
    def order(x): return s.factor(s.limit(s.factor(x/m),m,s.oo))
    f4=order(f2/16+f1/48)
    gamma=order(dt[2]/16)
    delta=order(dt[2]/96+(dt[3]-(2+n*n/h)*dt[2])/64)
    zero(f4+C*(1+3*v+3*v*v)/96)
    zero(gamma-r**2/(16*b))
    zero(delta+r**2*(s.Rational(1,3)+2*v+3*v*v)/(64*b))
    zero((delta-8*C*f4*gamma/D)/D**3-1/(b*C**4))
    print("Exact transfer orders and odd/even leading ratios passed.")

def constants(rho,alpha,top):
    b=rho/(1+rho)
    C=rho*(1+rho/b)
    A=rho*(1+rho/alpha)
    B=rho*(1+rho)
    v=1/(1/A+2/C-2/B)
    kappa=rho**2/(b*C**4)
    lam=B/C*s.sqrt(v/A)
    def H(l):
        return sum((-C)**(l-i)*s.factorial(l)*s.binomial(l,i)*s.factorial2(2*i-1)*
                   v**i/s.factorial(i) for i in range(l+1))
    vals=[]
    for d in range(1,top+1):
        even=kappa**d*H(2*d)/s.factorial(d)
        odd=0 if d==1 else kappa**(d-1)*H(2*d-1)/(rho**2*s.factorial(d-2))
        vals.append(s.factor(lam*(odd+even)))
    return vals

if __name__=="__main__":
    factors()
    exact=constants(s.Integer(1),s.Integer(1),3)
    assert exact==[8*s.sqrt(3)/9,2120*s.sqrt(3)/81,176960*s.sqrt(3)/243]
    print('Exact constants at unit density/full filling',*exact)
    print('Whole-law bounds sqrt(m)*E0, m*E2 before clip, m*E2 including clip',
          *(s.N(v,14) for v in (s.sqrt(exact[0]),s.sqrt(exact[1]),s.sqrt(exact[1])+1/(2*s.sqrt(3)))))
    print("m n h k finite0 target0 finite2 target2 finite4 target4")
    for filename in sys.argv[1:]:
        for line in Path(filename).read_text().splitlines():
            if not line.startswith("INT ") or not line.split()[1].isdigit(): continue
            x=line.split()
            m,n,h,k=map(int,x[1:5])
            assert s.Rational(h,m)==s.Rational(n,n+m)
            expected=constants(s.Rational(n,m),s.Rational(k,m),3)
            print(m,n,h,k,*(val for i,c in zip((7,9,10),expected) for val in (x[i],s.N(c,12))))
