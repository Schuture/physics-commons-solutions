"""Independent checker for one functional, using only python-flint and stdlib."""
from functools import lru_cache
from math import comb
from time import perf_counter
from flint import arb as A, arb_mat as Mat, fmpq as Q, fmpq_poly as P
from radial import require
from basis import kernels, state_tail, sector, radius, basis, derivatives
from tiles import Box
from positive import Positive, NotPositive


def partition(data,N,M):
    """Reorder moment rows to z power first, then q power."""
    def trans(d):
        flat=d.tolist()
        require(len(flat)==(N+1)*(M+1),'array shape')
        return Mat([flat[q*(M+1)+z] for z in range(M+1) for q in range(N+1)])
    return tuple(trans(d) for d in data),N,M


class Model:
    def __init__(self,L,K,spins=None):
        require(1<=L<=49 and L%2==1 and 4<=K<=80,'L or K out of range',L,K)
        self.L=L
        self.K=K
        self.n=len(derivatives(L,1))
        self.m=len(basis(L))
        self.kernels=kernels(L)
        self.tail=state_tail(L,K)
        self.scalar_shift=None
        self.unit=Mat(1,self.m)
        self.unit[0,0]=1
        self.even={}
        self.odd={}
        if spins is None:
            spins=range(K-1)
        for l in spins:
            require(0<=l<K-1 and l not in self.odd,'spin assignment',l)
            even,odd,light=sector(L,K,l)
            if even is not None:
                self.even[l]=even
            self.odd[l]=partition(*odd)
            if l==0:
                den,cols,N,M=light
                self.den=den
                self.sigma=partition(cols,N,M)
                self.epsilon=Mat(cols[0].tolist()[:M+1])

    def residue(self):
        # The quotient of the x^0 coefficient by (q-1/4)^2.
        # Divisibility was checked on exact rational level data in radial.py.
        data,N,M=self.sigma
        transform=Mat([[Q(j-i-1,4**(j-i-2)) if j>=i+2 else Q(0)
                        for j in range(N+1)] for i in range(N-1)])
        def quotient(T):
            return transform*Mat([[T[i,j] for j in range(self.m)] for i in range(N+1)])
        return tuple(quotient(T) for T in data),N-2,0

    def rule(self,alpha):
        """alpha is a list of rational or integral weights."""
        require(len(alpha) in (self.n,5*self.n),'functional length')
        def apply(i,parity):
            a=Mat(self.n,1,alpha[i*self.n:(i+1)*self.n])
            return Mat(self.m,self.L+1,(self.kernels[parity]*a).entries())
        return [apply(i,int(i!=4)) for i in range(len(alpha)//self.n)]


def add(*vs):
    return [sum(xs) for xs in zip(*vs)]


def wedge(y,directions):
    """Restrict a matrix to the cone spanned by the two columns (a,b),(c,d).
    Test the three coefficients separately. Overall sign is immaterial."""
    if directions is None:
        return [y]
    a,b,c,d=directions
    require(a*d-b*c!=0,'degenerate wedge')
    x,h,z=y
    return [[x*(a*a)+h*(a*b)+z*(b*b)],
            [x*(c*c)+h*(c*d)+z*(d*d)],
            [x*(a*c)+h*((a*d+b*c)*Q(1,2))+z*(b*d)]]


class Proof:
    def __init__(self,model,box,alpha,direction=None,verbose=0,ope=None,factored=None,ends=None):
        self.mod=model
        self.box=box
        self.weights=model.rule(alpha)
        self.mixed=len(self.weights)>1
        self.direction=direction
        self.ope=ope
        self.ends=ends
        if ends is not None:
            require(ope is None and direction is not None and self.mixed
                    and len(ends)==2 and 0<ends[0]<ends[1] and box.sc-box.sw>Q(1,2),
                    'combined identity and light')
        if ope is not None:
            which,sgn,val=ope
            require(self.mixed and which in (0,1) and sgn in (-1,1) and val>0,'OPE target')
            require(box.sc-box.sw>Q(1,2),'OPE interior')
        require(self.mixed or direction is None,'single correlator direction')
        self.pos=Positive(box.t)
        self.verbose=verbose
        self.transitions={}
        self.factored=(box.sw+box.ew<=Q(1,1000)) if factored is None else factored
        self.start=self.time=perf_counter()

    def log(self,step):
        if self.verbose:
            t=perf_counter()
            print('check',step,'elapsed',round(t-self.start,4),'step',round(t-self.time,4),
                  'splits',self.pos.splits,'full',self.pos.full,'depth',self.pos.maxdepth,flush=True)
            self.time=t

    def even(self,X):
        L=self.mod.L
        alpha=self.weights
        result=[(X*alpha[0])*self.box.axes(L,'s')]
        if self.mixed:
            a,b,c,d,f=alpha
            result.extend([(X*(c+f))*self.box.axes(L,'h'),(X*b)*self.box.axes(L,'e')])
        return result

    def odd(self,info,l):
        (M,S),N,Z=info
        L=self.mod.L
        if not self.transitions:
            a,b,c,d,f=self.weights
            if self.factored:
                H,G=self.box.factored(L,self.mod.K-1)
                self.odd_weights=(c-f)*H,d*H
            else:
                G=self.box.mixed(L,self.mod.K-1)
                self.odd_weights=c-f,d
            self.big=G.tolist()
        g,d=self.odd_weights
        F=M*g+(S*d if l%2==0 else -(S*d))
        # Repack rows (z^i q^j), with columns h^k (or U^k), to
        # rows z^i and columns q^j h^k (or q^j U^k).
        Y=Mat(Z+1,(N+1)*F.ncols(),F.entries())
        if N not in self.transitions:
            self.transitions[N]=Mat(self.big[:Y.ncols()])
        return Y*self.transitions[N]

    def light(self,shift=None):
        M=self.mod
        box=self.box
        def sub(row,axis):
            return box.substitute(row,axis)
        z=[sub(v,'e') for v in self.even(M.epsilon)]
        if self.mixed:
            raw=self.odd(M.sigma,0)
            den=M.den
            if box.sc-box.sw==Q(1,2):
                self.pos.check([self.odd(M.residue(),0)],'edge-residue')
                raw=Mat(raw.tolist()[1:])
                den=den.right_shift(1)
            sigma=sub(raw,'s')
            den_s=box.den(den,'s')
            den_e=box.den(M.den,'e')
            z=[box.mul(den_s,q) for q in z]
            term=box.mul(den_e,box.mul(box.exponent(4*radius(),1,-1),sigma))
            z[0]=add(z[0],term)
            if shift is None and self.ope is not None:
                shift=self.ope[0],self.ope[2]
            if shift is not None:
                which,val=shift
                k=2*which
                factor=box.exponent(4*radius(),0,-1)
                term=box.mul(box.mul(den_e,den_s),box.mul(factor,self.identity.entries()))
                z[k]=add(z[k],[x/(val*val) for x in term])
        return [Mat([r]) for r in z]

    def check_identity(self):
        self.pos.check([self.identity*(self.ope[1] if self.ope else 1)],'identity')

    def base(self):
        """The shard containing spin zero also tests identity, light and all tails."""
        M=self.mod
        p=self.pos
        unit=self.even(M.unit)
        self.identity=sum(unit,Mat(1,self.box.length))
        if self.ends is None:
            self.check_identity()
        self.log('unit')
        if self.ends is not None:
            # The preceding cover proves 0 < ends[0] <= a <= ends[1].
            # H + I e_1 e_1^t/a^2 is affine in 1/a^2.
            for value in self.ends:
                for v in wedge(self.light(shift=(0,value)),self.direction):
                    p.check(v,'combined-light')
        elif self.mixed:
            for v in wedge(self.light(),self.direction):
                p.check(v,'light')
        else:
            # Light scalar dimension is independent of s in a rectangle.
            e=self.box.ec-Q(1,2)
            w=self.box.ew
            col=self.even(M.epsilon)[0]
            n=col.nrows()-1
            F=P([e-w,e+w])
            G=P([1,1])
            rows=[F**i * G**(n-i) for i in range(n+1)]
            transform=Mat([[f[i] for f in rows] for i in range(n+1)])
            p.check([transform*col],'light-single')
        self.log('light')
        p.check(self.even(M.tail),'tail-even',poly=False)
        if self.mixed:
            a,b,c,d,f=self.weights
            for sign in [-1,1]:
                ans=M.tail*(c+sign*d-f)
                p.check([ans*self.box.axes(M.L,'h')],('tail-odd',sign),poly=False)
        self.log('tail')

    def check(self):
        M=self.mod
        p=self.pos
        if 0 in M.odd:
            self.base()
        for ell,X in M.even.items():
            out=self.even(X)
            if not ell and M.scalar_shift is not None:
                out=[M.scalar_shift*mat for mat in out]
            p.check(out,('even',ell))
        self.log('even')
        if self.mixed:
            for ell,X in M.odd.items():
                out=self.odd(X,ell)
                if not ell and M.scalar_shift is not None:
                    out=M.scalar_shift*out
                p.check([out],('odd',ell))
                if self.verbose>=2:
                    self.log(ell)
        self.log('complete')
        return p
