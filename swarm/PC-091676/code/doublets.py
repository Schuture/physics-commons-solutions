"""Finite close-pair example. Rigorous complex balls throughout.
No project library or archived arrays required.
"""
from flint import arb,acb,ctx
import argparse,json
ctx.threads=1
I=acb(0,1)

def require(v):
    if not v:raise ArithmeticError("inconclusive enclosure")

def project(u):
    a,b=u
    n=abs(a)**2+abs(b)**2
    require(n>0)
    return abs(a)**2/n,a*b.conjugate()/n,abs(b)**2/n

def apply(u,P):
    a,b=u
    r,s,t=P
    return (r*a+s*b,s.conjugate()*a+t*b)

def axpy(u,c,v):
    return (u[0]+c*v[0],u[1]+c*v[1])

def centers(g):
    # g by g rational grid with radius less than 1/4.
    for j in range(g*g):
        z=I+(acb(2*(j%g)-g+1,2*(j//g)-g+1)/(6*g))
        y=arb(2*((13*j+5)%(g*g))-g*g+1)/(g*g)
        yield z,y

def cumulative(g,t,x,split):
    L=2*g*g
    B=[]
    for z,y in centers(g):
        h=z.imag
        a=(-40*h*L).exp()
        w=z+a
        require(abs(z-I)<arb(1)/4 and abs(w-I)<arb(1)/4)
        require(a>0 and all(abs(v-u)>0 for u,P in B for v in (z,w)))
        th=(-4*h*L).exp() if split else arb(0)
        require(th<(-3*L*arb(1)).exp())
        f=(2*h*L*y+2*I*(z*x+2*z*z*t)).exp()
        u=(acb(1),f)
        # Exact divided difference of the two initial kernel vectors.
        diff=(acb(0),f*(I*(th+2*a*(x+2*(z+w)*t))).expm1()/a)
        wedge=diff[1]
        for v,P in B:
            b=-2*I*v.imag
            z0=z-v.conjugate()
            w0=w-v.conjugate()
            Pu=apply(u,P)
            PD=apply(diff,P)
            A,C=axpy(Pu,a,PD)
            wedge=(1+b/z0)*wedge-b/(z0*w0)*(u[0]*C-u[1]*A)
            diff=axpy(axpy(diff,b/w0,PD),-b/(z0*w0),Pu)
            u=axpy(u,b/z0,Pu)
        P=project(u)
        B.append((z,P))
        # After division by a, use P*u = u to suppress cancellation.
        w0=w-z.conjugate()
        n=abs(u[0])**2+abs(u[1])**2
        c=wedge/n
        v=axpy((-c*u[1].conjugate(),c*u[0].conjugate()),1/w0,axpy(u,a,apply(diff,P)))
        B.append((w,project(v)))
    return sum(4*u.imag*P[0] for u,P in B)

def run(g,prec):
    ctx.prec=prec
    L=2*g*g
    # The symmetric grid has exact mean height one.
    mass=sum(8*z.imag for z,y in centers(g))
    require(abs(mass-4*L)<arb(2)**(-10*L-8))
    eps=arb(2)**(-10*L)
    # On |probe-i| = 1/2 each factor has modulus >= 1/11.
    require(2*(eps+eps.sqrt())<arb(11)**(-L))
    rec=[]
    for t in (0,L):
        for split in (False,True):
            a,b=[cumulative(g,t,x,split) for x in (-8*L,8*L)]
            val=b-a
            defect=val if split else 4*L-val
            require(defect.is_finite() and abs(defect)<eps)
            rec.append(dict(T=t//L,changed_phase=split,energy_center=0 if split else 4*L,
                            energy_error_under_2_to=-10*L,band_count=0 if split else L))
    return dict(verified=True,N=L,g=g,bits=prec,central_cells=rec)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--g',type=int,default=4)
    p.add_argument('--prec',type=int,default=4096)
    a=p.parse_args()
    print(json.dumps(run(a.g,a.prec),indent=1))

