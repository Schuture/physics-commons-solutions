"""An independent assembly for the short proof. Exact arithmetic.

No code in the main verifier is imported. The angular variable here is
expanded in ordinary powers, not Legendre polynomials. Energies are
polynomials in x=Delta-base. External q powers are represented by lists.
"""
from functools import lru_cache
from math import comb
from flint import fmpq_poly as Poly, fmpq as Q


def ensure(condition,*info):
    if not condition:
        raise ArithmeticError(info)


def legendre_powers(ell):
    """Monomial coefficients of P_ell, via Rodrigues' formula."""
    return Poly([Q((-1)**((ell-i)//2)*comb(ell,(ell-i)//2)*comb(ell+i,ell),2**ell)
                 if (ell-i)%2==0 else Q(0) for i in range(ell+1)])


def operator():
    """Clear the denominators of the radial equation in a polynomial ring
    in r, with coefficients which are rational polynomials of eta."""
    def times(*factors):
        y=[Poly([1])]
        for f in factors:
            z=[Poly() for _ in range(len(y)+len(f)-1)]
            for i,p in enumerate(y):
                for j,u in enumerate(f):
                    z[i+j]+=p*u
            y=z
        return y
    t=Poly([0,1])
    W=[1,-2*t,1]
    V=[1,2*t,1]
    U=[1,0,-1]
    leading=times(U,V,W,W)
    # r d_r
    b=times([0,0,4],U,W,[1-2*t*t,0,1])
    bb=times([0,0,2],W,W,V)
    radial=[a-c for a,c in zip(b,bb)]
    # d_eta, q
    angular=times([0,0,8*t*(1-t*t)],U,W)
    odd=times(U,V,[0,-4*t,8,-4*t])
    ensure(len(b)==len(bb) and leading[0]==1)
    ensure(all(f[0]==0 for f in (radial,angular,odd)))
    return leading,radial,angular,odd


@lru_cache(None)
def transitions(i):
    f,g,h,w=operator()
    def coeff(a,k):
        return a[k] if k<len(a) else Poly()
    out=[]
    for k in range(1,max(map(len,(f,g,h,w)))):
        # Contributions on the RHS from r^(Delta+m) eta^i.
        u=-coeff(f,k).left_shift(i)
        v=-coeff(g,k).left_shift(i)
        a=-coeff(h,k).left_shift(max(0,i-1))*i
        if i>=2:a+=coeff(f,k).left_shift(i-2)*(i*(i-1))
        b=-coeff(w,k).left_shift(i)
        out.append([(j,u[j],v[j],a[j],b[j]) for j in range(max(map(len,(u,v,a,b))))
                    if u[j] or v[j] or a[j] or b[j]])
    return out


def raw_levels(ell,N):
    """Output D_N and D_N times each homogeneous level.

    For a given n, layer[j][p] is the coefficient of eta^j q^p.
    Denominators are simplified by checked polynomial division only.
    """
    D=Poly([ell+1 if ell else Q(1,2),1])
    def gap(n,i):
        return n*(2*D+n-3)+i*(i+1)-ell*(ell+1)
    dens=[Poly([1])]
    for n in range(1,N+1):
        v=dens[-1]*(D+ell+n-1)
        if n%2==0:v*=2*D+n-3
        if n<=ell:v*=D-ell+n-2
        dens.append(v)
    init=legendre_powers(ell)
    ensure(init(1)==1)
    data=[{j:[Poly([init[j]])] for j in range(ell%2,ell+1,2)}]
    for n in range(1,N+1):
        top=n+ell
        y={j:[Poly() for _ in range(n+1)] for j in range(top,-1,-2)}
        for shift in range(1,min(n,len(transitions(0)))+1):
            m=n-shift
            scale,rem=divmod(dens[n],dens[m])
            ensure(not rem)
            for i,source in data[m].items():
                for j,u,v,a,b in transitions(i)[shift-1]:
                    row=y[j]
                    t=(u*gap(m,i)+v*(D+m)+a)*scale
                    w=b*scale
                    for p,c in enumerate(source):
                        if c:
                            if w:row[p+1]+=w*c
                            if t:row[p]+=t*c
        # The angular action lowers eta powers by two with coefficient
        # -j(j-1). Solve the triangular linear system from the top down.
        for j in range(top,-1,-2):
            for p,h in enumerate(y[j]):
                if j+2<=top:h+=y[j+2][p]*((j+2)*(j+1))
                val,rem=divmod(h,gap(n,j))
                ensure(not rem,'triangular solve',ell,n,j,p)
                y[j][p]=val
        data.append(y)
    if ell:
        ensure(dens[N][0]==0 and dens[N][1]>0,'spin denominator')
    else:
        ensure(dens[N][0]==0 and dens[N][1]>0,'scalar denominator')
    for n,layer in enumerate(data):
        scale,rem=divmod(dens[N],dens[n])
        ensure(not rem)
        for j,poly in layer.items():
            layer[j]=vals=[u*scale for u in poly]
            if n%2:ensure(not vals[0],'odd level at zero difference',ell,n,j)
            if ell:
                ensure(not vals[0][0],'conserved threshold',ell,n,j)
            else:
                residue=Poly([u[0] for u in vals])
                ensure(not (residue%(Poly([-1,4])**2)),'free pole',n,j)
    return dens[N],data


@lru_cache(None)
def angular(i,b):
    """The b-th power of (eta^2-1)d^2+2 eta d on eta^i at eta=1."""
    if not b:return 1
    return i*(i+1)*angular(i,b-1)-(i*(i-1)*angular(i-2,b-1) if i>=2 else 0)


def monomials(L):
    return [(a,b) for b in range(L//2+1) for a in range(1+L-2*b)]


def moments(ell,L,K):
    """One entry per E^a J^b. For each, the four lists contain the
    rational and sqrt(2) parts for reflected and alternating channels.
    Their p-th entries are polynomials in x multiplying q^p.
    """
    N=max(K-2-ell,1) if ell else K-1
    D=Poly([ell+1 if ell else Q(1,2),1])
    den,layers=raw_levels(ell,N)
    powers=[(1,0)]
    for _ in range(N):
        a,b=powers[-1]
        powers.append((3*a-4*b,3*b-2*a))
    values=[]
    for b in range(1+L//2):
        terms=[]
        for n,layer in enumerate(layers):
            term=[sum((u[p]*angular(j,b) for j,u in layer.items()),Poly()) for p in range(n+1)]
            terms.append(term)
        for a in range(1+L-2*b):
            same0,same1,opp0,opp1=entry=[[Poly() for p in range(N+1)] for _ in range(4)]
            for n,term in enumerate(terms):
                x0,x1=powers[n]
                sign=(-1)**(ell+n)
                E=D+n
                for p,t in enumerate(term):
                    if t:
                        m=x0*t
                        c=x1*t
                        same0[p]+=m
                        same1[p]+=c
                        opp0[p]+=sign*m
                        opp1[p]+=sign*c
                        term[p]=E*t
            ensure(all(f.degree()<=den.degree()+L for vec in entry for f in vec),'degree')
            values.append(entry)
    ensure(len(values)==len(monomials(L)))
    return den,values


def fundamental(L):
    """F=(1-x)^p exp(v g(x)/sqrt(2)), as x -> v -> Poly(p).
    Solve (1-x)F'=(-p+v sqrt(1-x)/(1+x)) F.
    """
    src=[]
    root=Q(1)
    out=[[Poly([1])]]
    for r in range(L):
        src.append(root-(src[-1] if src else 0))
        root*=Q(2*r-1,2*r+2)
        line=[]
        for i in range(r+2):
            u=out[r][i]*Poly([r,-1]) if i<=r else Poly()
            if i:u+=sum((out[s][i-1]*src[r-s] for s in range(i-1,r+1)),Poly())
            line.append(u/(r+1))
        out.append(line)
    return out


@lru_cache(None)
def fourier(k):
    """Interpolate <m^(2k)> in J with exact values at spins 0..k."""
    ans=Poly()
    mult=Poly([1])
    for j in range(k+1):
        J=j*(j+1)
        y=Q(sum(comb(2*i,i)*comb(2*(j-i),j-i)*(2*i-j)**(2*k)
                for i in range(j+1)),4**j)
        ans+=mult*((y-ans(J))/mult(J))
        mult*=Poly([-J,1])
    return ans


@lru_cache(None)
def combine(i,j):
    # Average (E+m)^i(E-m)^j/(sqrt(2))^(i+j); leave sqrt(2)
    # implicit on terms with an odd energy power.
    n=i+j
    co={}
    for k in range(n//2+1):
        f=Q(sum((-1)**h*comb(i,2*k-h)*comb(j,h)
                for h in range(max(0,2*k-i),min(j,2*k)+1)),2**((n+1)//2))
        if f:
            for b,w in enumerate(fourier(k).coeffs()):
                if w:co[n-2*k,b]=f*w
    return co


@lru_cache(None)
def table(L,parity):
    S=fundamental(L)
    out=[]
    for total in range(parity,L+1,2):
        for s in range(total//2+1):
            r=total-s
            line={m:Poly() for m in monomials(L)}
            for i,u in enumerate(S[r]):
                for j,v in enumerate(S[s]):
                    h=u*v
                    for m,w in combine(i,j).items():
                        line[m]+=w*h
            ensure(all(p.degree()<=L for p in line.values()))
            out.append([line[m] for m in monomials(L)])
    return out


def derivatives(L,alpha,parity):
    """Compute sum of the requested derivatives, still exact."""
    f=table(L,parity)
    ensure(len(alpha)==len(f))
    return [sum((a*c for a,c in zip(alpha,q)),Poly()) for q in zip(*f)]
