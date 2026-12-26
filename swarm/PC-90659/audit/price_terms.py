"""Check all asymptotic powers for B3 by exact rational arithmetic.
The independent rates.py applies to the formal schedule and the expressions of S.
Here the mode count uses the sharper elementary upper bound by cubes.
"""
from dataclasses import dataclass
from fractions import Fraction as F

@dataclass(frozen=True)
class Rate:
    x:F
    y:F
    def __mul__(self,b): return Rate(self.x+b.x,self.y+b.y)
    def __pow__(self,f): return Rate(self.x*F(f),self.y*F(f))
    def __truediv__(self,b): return self*b**-1
    def __add__(self,b): return min(self,b,key=lambda v:(v.x,-v.y))
    def __str__(self): return f"[{self.x},{self.y}]"
    def small(self): return self.x>0 or (self.x==0 and self.y<0)

def sqrt(r):return r**F(1,2)
def endpoint(tied):
    G,T,u=(8804,8378,5) if tied else (6652,7302,4)
    one,delta,z=Rate(0,0),Rate(1,0),Rate(0,1)
    g=delta**G/z**T
    R=delta**-1
    a=sqrt(g*delta)
    b=delta**2/z
    k=b if tied else delta/sqrt(z)
    W=z**8/(k**2*delta**2)
    M=W*z/delta**2
    d=delta*k*a/(R**2*M*z)
    fee=delta*k*a/(R*z)
    N=z**2*g**2/(k**2*d**3*a)
    theta=z/N
    Q=g**2*N**18*z**2/(k**4*d**3*delta**2)
    nu=delta*a*b**2/(R*d**3*z**2)
    U=sqrt(g)/delta**u
    eps=delta**u
    t=dict(g=g,R=R,a=a,b=b,k=k,W=W,M=M,d=d,fee=fee,N=N,theta=theta,Q=Q,nu=nu,U=U,eps=eps)
    D=d*M
    skin=R*D
    pad=skin+fee
    guard=R*d
    assert all(p.small() for p in (d/a,D/a,W/M,pad/a,guard/(k*a),skin,fee,
              a/Q,Q,U,theta,one/nu,one/N,one/W,one/M,one/R))
    P=z**3/sqrt(W)
    eta=D/a+P
    pf=b+(guard+pad)/(k*a)
    sh=k**2+W/M+d/a+pf
    Db=z**2/b**2
    Dm=Q**3/d**3*Db
    sparse=d**3*Db*nu
    e0=a**2/g
    e1=R*(skin+guard+sparse)/a
    e2=R*sh*z
    e3=R*d/Q
    e4=one/R
    assert P.small()
    t.update(D=D,skin=skin,pad=pad,guard=guard,P=P,eta=eta,pf=pf,sh=sh,Db=Db,Dm=Dm,sparse=sparse,
             inner=e0,bulk=e1,slope=e2,seam=e3,UV=e4)
    h=nu**F(-1,2)
    Kb=(g/k)**2*z/d**3
    mean=Kb/a
    B=g**2*z/(k*d**3)
    uP=N*Dm/nu
    eP=N*uP
    probe=sqrt(N**3*Dm/nu)
    AP=(eP+probe)*N**2
    tail=g**50
    geom=(Dm+one)*tail
    tailE=Dm*(g/a)*(N+one)*(one+mean)*tail
    assert theta*mean==one and (theta*N)==z
    assert all(p.small() for p in (eP,probe,geom))
    t.update(Kb=Kb,mean=mean,B=B,uP=uP,eP=eP,probe=probe,AP=AP,geom=geom,tailE=tailE)
    sector=N**3
    cy=g/(k*Q)
    cv=g
    def flat(c,x):return c*(R+one/x)
    y1,m1,v1=flat(cy,Q),flat(g,Q),flat(cv,D)
    y0=g/k*sqrt(z/(Q*d**3))
    v0=cv*sqrt(R/d**3)
    vlow=cv*sqrt((Q+D)/d**3)
    def probes(c): return N*(N*c*Q*z+N**2*h*flat(c,Q))*sqrt(Dm)
    ya,ma,vhi=probes(cy),probes(g),probes(cv)
    va=sector*vlow+vhi
    rho=eP+(sector*y0)**2+ya
    Ek=eP*Dm**2*Db*Q*N
    Ks=Kb+Ek
    ks=sqrt(N*(pad+Q)*Ks)
    t.update(sector=sector,cy=cy,y1=y1,m1=m1,v1=v1,y0=y0,v0=v0,vlow=vlow,ya=ya,ma=ma,
             vhi=vhi,va=va,rho=rho,Ek=Ek,Ks=Ks,ks=ks)
    terms=[sector**2*m1*y1,ma*ya,sector**2*v1*y1,va*ya,(sector*y0)**2*ks,ks*ya,
           ma,ya*sector*v0,sector**3*v1*y1*y0,y0*v0*ya,va*(sector*y0)**2]
    scale=d**3/g**2
    for i,x in enumerate(terms):t["scaled_form"+str(i+1)]=x*scale
    form=sum(terms[1:],terms[0])
    def surface(x):return x*(one+x/d**3)
    surfQ,surfU=surface(Q+D),surface(U)
    residual=(one+one/eps)*g*surfU*(N**2*sector*y0)**2
    L=U**-2+z**2/U+z
    mover=R*N**4
    groups=dict(norm=rho*B,profile=eta*B,kinetic=Ek,split=eps*B,anomalous=g*AP*surfQ,
                normal=g*AP*surfU,tail=tailE,high=vhi,form=form,residual=residual,
                linear=g*L*(Ks+B+form),mover=g*mover)
    for name,r in groups.items():t["scaled_"+name]=r*scale
    exch=eta+Q**2+R**-3+k+d
    t["exchange"]=exch
    assert all(delta+v==delta for v in [e0,e1,e2,e3,e4,rho,exch]+[scale*r for r in groups.values()])
    assert all(delta==v for v in (e0,e1,e2,e4,scale*Ek,scale*form,scale*B*eta))
    return t
if __name__=="__main__":
    A,B=endpoint(False),endpoint(True)
    print("Each column gives [p,l] for a bound O(delta^p z^l).")
    print("{:20s}{:>22s}{:>22s}".format("term","independent","tied"))
    for k in A:
        print("{:20s}{:>22s}{:>22s}".format(k,str(A[k]),str(B[k])))
    print("Both sets of bounds pass.")
