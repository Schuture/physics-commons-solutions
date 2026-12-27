"""Outer half-spaces proved using a lower bound on identity plus light terms."""
from flint import fmpq as Q, arb_mat as Mat
from certify import Proof
from basis import radius
from radial import require
from tiles import slot,convert


def entries(p):
    """Four equal-unit entries after Eq. (7)."""
    box=p.box
    require(p.mixed and p.ope is None and p.ends is None and p.direction is None)
    require(Q(1,2)<box.sc-box.sw and box.sc+box.sw<box.ec-box.ew)
    M=p.mod
    Z=p.light()
    D=box.mul(box.den(M.den,'s'),box.den(M.den,'e'))
    I=box.mul(D,box.mul(box.exponent(4*radius(),0,-1),p.identity.entries()))
    return (*Z,Mat([I]))


def gradient(Z,prior):
    """Choose the scale and four slopes. This choice need not be accurate."""
    x,y,z,I=Z
    (r,R),(u,U)=prior
    a=(r+R)/2
    b=(u+U)/2
    center=x+y*a+z*a**2+I*b
    g=[center[0,slot(1,0)],center[0,slot(0,1)],
       (y[0,0]+2*a*z[0,0])*(R-r)/2,I[0,0]*(U-u)/2]
    norm=max(abs(t.mid().fmpq()) for t in g+[center[0,0]])
    require(norm>0,'zero plane')
    scale=Q(2**46)/norm
    return scale,[int((v.mid().fmpq()*scale).round()) for v in g]


def plane(Z,t,prior,scale,g):
    """Find c such that c + g·X < scale*(x+y*r+z*r^2+I*u) on the cube."""
    x,y,z,I=Z
    require(all(m.nrows()==1 and m.ncols()==(t+1)*(t+2)//2 for m in Z))
    require(t>=1 and scale>0 and len(g)==4 and all(type(a) is int for a in g))
    (r,R),(u,U)=prior
    require(0<r<R and 0<u<U)
    # Degree (t,t,2,1) controls of the affine part are its values on
    # the Bernstein lattice of the four coordinates.
    affine=[g[0]*(Q(2*i,t)-1)+g[1]*(Q(2*j,t)-1)
            for i in range(t+1) for j in range(t+1)]
    bounds=[]
    for k,(a,b) in enumerate(((r,r),(r,R),(R,R))):
        h=x+y*((a+b)/2)+z*(a*b)
        for l,w in enumerate((u,U)):
            v=((h+I*w)*scale*convert(t)).entries()
            require(len(v)==len(affine))
            off=g[2]*(k-1)+g[3]*(2*l-1)
            bounds.extend(c.lower().fmpq()-d-off for c,d in zip(v,affine))
    constant=int(min(bounds).floor())-1
    require(all(v>constant for v in bounds),'affine lower bound')
    return [constant,*g]


class Supporting(Proof):
    def base(self):
        # The identity and the light terms enter the affine inequality
        # together. Neither one is required positive separately.
        M=self.mod
        self.identity=sum(self.even(M.unit),Mat(1,self.box.length))
        z=entries(self)
        self.plane=plane(z,self.box.t,self.prior,*gradient(z,self.prior))
        self.pos.check(self.even(M.tail),'state tail even',poly=False)
        a,b,c,d,f=self.weights
        for sign in (-1,1):
            W=M.tail*(c+d*sign-f)
            self.pos.check([W*self.box.axes(M.L,'h')],('state tail odd',sign),poly=False)
