"""Direct W8 spin bounds using trace integrals and the physical coordinates."""
import mpmath as m
m.mp.dps=65
def point(a,h,v):
    q=h*a
    t=1-a
    e=1-q
    p=1-t*e
    rho=p/(t*e)
    u=a/t
    ell=q/e
    def avg(f):
        return m.quad(lambda y:m.exp(-y)*f(ell*y),[0,1,5,m.inf])
    z=avg(lambda T:T*t/(m.exp(T)-t))
    x=u*(1-z)
    P=x/(1+x)
    # Solve (1+alpha/x) C=1+alpha/rho.
    C=((1-z+x)/(1+x))**2
    alpha=(1-C)/(C/x-1/rho)
    nu=rho/alpha
    beta=(1+(2-alpha)*nu)/(1+rho)**2
    assert 0<alpha<=1 and beta>1
    w=x/(x+alpha)
    k=x/(x+p)
    D=1-P**2*v**2
    plus,minus=[m.sqrt((1+y)*(1+w*y))/(1+P*y) for y in [v,-v]]
    g=u*(plus-1)
    l=1-u*(minus-1)
    b=1-g
    j=2*b*l/(b+l)
    def logtrace(T):
        R=t*m.exp(-T)
        I=1-R
        r=R/I
        S=2*T*r**2*g/b
        # Evaluate the ratio with the atom using exponents <=0.
        A=(1-r*g/b)**2
        f0=(1-2*t*j*m.exp(-T*j*A)+t*t*b*l*m.exp(-2*T*b*A))/(I*I)
        return I*(S+m.log(f0))
    G=avg(logtrace)-p*m.log(b*l)
    def f(y): return (1+y)*m.log1p(y)-y
    def bc(y): return f(v)-f(v*y)/y
    left=G-m.log(D)+alpha/2*m.log1p(-w**2*v**2)
    right=left+x*(bc(k)-bc(P)+bc(w)/2)
    scale=D/(a*t*t*e*v**2)
    print('a q/a v alpha nu beta scaled-1 scaled-2',*[m.nstr(y,13) for y in (a,h,v,alpha,nu,beta,scale*left,scale*right)])
    assert min(left,right)<0
for row in [('1e-4','.24','.999'),('.01','.24','.999'),('.02','1.25','.65'),('1e-8','1e4','.99'),('.3','.25','.01'),('.6','.01','.001')]:
    point(*map(m.mpf,row))
