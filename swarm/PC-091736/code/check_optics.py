"""Independent high precision regression, no imported candidate functions.
Numerical tests only. Times are in units of tau.
"""
from functools import cache
from itertools import permutations, combinations, product
from math import prod
from argparse import ArgumentParser
import sympy as sy
from mpmath import mp

def show(*a):
    print(*(x if isinstance(x,(str,int)) else mp.nstr(x,12) for x in a),flush=True)

@cache
def visibility(q,n=0):
    # Rodrigues + beta integral, starting with the first nonzero Taylor coefficient.
    start = (mp.j*q)**n / prod(range(1,2*n+2,2))
    acc = term = mp.one
    for t in range(1,200):
        term *= -q*q/(2*t*(2*n+2*t+1))
        acc += term
        if abs(term)<mp.eps:
            break
    else:
        raise ArithmeticError("increase the series limit")
    return start*acc

def pair(delta):
    J = mp.zeros(2)
    scale = delta**4*mp.log(1/delta)
    for w,count in [(delta/2,2),(delta,1)]:
        v = visibility(w).real
        integral = ((mp.atanh(v)+mp.atan(v))/(2*v)-1)/v**4
        slopes = mp.matrix([2*v*visibility(w,n).real for n in [2,4]])
        K = integral * slopes*slopes.T
        J += count*K/9
    return (K[0,0]/scale,J[0,0]/scale,mp.det(J)/(scale*J[1,1]))

def noise(times,a):
    # Direct covariance of phases pinned to time 0.
    return [[t**a+u**a-abs(t-u)**a for u in times] for t in times]

def state(delta,times,a,tangents):
    m = len(times)
    vals = list(permutations(range(m)))
    n = len(vals)
    cov = noise(times,a)
    @cache
    def cost(jumps):
        return mp.fsum(x*y*cov[i][j] for i,x in enumerate(jumps) if x
                       for j,y in enumerate(jumps) if y)/2
    @cache
    def geom(rel):
        # slot i on the left goes to rel[i] on the right
        return mp.exp(-mp.fsum(cost(tuple(int(l==i)-int(l==k) for l in range(m)))
                               for i,k in enumerate(rel)))
    @cache
    def entry(diff):
        z = [delta*x/(m-1) for x in diff]
        base = [visibility(x).real for x in z]
        return [mp.fprod(base)] + [mp.fsum(visibility(x,p)*mp.fprod(base[:i]+base[i+1:])
                                 for i,x in enumerate(z)) for p in tangents]
    mats = [mp.zeros(n) for _ in range(1+len(tangents))]
    att = mp.zeros(n)
    for h,left in enumerate(vals):
        for k,right in enumerate(vals[:h+1]):
            e = geom(tuple(right.index(x) for x in left))
            att[h,k]=att[k,h]=e
            for mat,c in zip(mats,entry(tuple(sorted(x-y for x,y in zip(left,right))))):
                mat[h,k]=e*c/n
                mat[k,h]=mp.conj(mat[h,k])
    return vals,att,mats

def sld_linear(rho,drho,odd):
    # Solve the anticommutator directly on independent real symmetric or
    # imaginary antisymmetric coordinates. No eigenvectors needed.
    n = rho.rows
    coords = list(combinations(range(n),2))
    if not odd:
        coords += [(i,i) for i in range(n)]
    E = mp.zeros(len(coords))
    for k,(r,s) in enumerate(coords):
        basis = mp.zeros(n)
        basis[r,s]=1
        basis[s,r]=-1 if odd else 1
        A = rho*basis + basis*rho
        E[:,k]=mp.matrix([A[i,j] for i,j in coords])
    sol = mp.lu_solve(E,mp.matrix([2*drho[i,j] for i,j in coords]))
    L = mp.zeros(n)
    for (i,j),x in zip(coords,sol):
        L[i,j]=x
        L[j,i]=mp.conj(x)
    assert mp.norm(rho*L+L*rho-2*drho)<mp.power(10,-mp.dps+10)
    return L

def triangle(delta,s,t,a):
    _,_,(rho,*D) = state(delta,[mp.zero,s,s+t],a,(2,3,4))
    J = mp.zeros(3)
    assert mp.cholesky(rho)[5,5]>0
    for i,dot in enumerate(D):
        L = sld_linear(rho,dot,i==1)
        for j,test in enumerate(D):
            J[i,j]=mp.fdot(L,test,conjugate=True).real
    assert max(abs(J[i,1]) for i in (0,2))<mp.eps
    assert mp.almosteq(J[2,0],J[0,2])
    return tuple(1/x for x in ((J**-1)[i,i] for i in range(3)))

def small():
    for value in ("0.01","0.0004","1e-8"):
        result = pair(mp.mpf(value))
        show("pair",value,*result)
        if value=="0.0004":
            assert abs(result[0]/mp.mpf("0.00892053148207")-1)<1e-10
            assert abs(result[2]/mp.mpf("0.0000752044641412")-1)<1e-10
    z = mp.mpf("0.1")
    bis = mp.diff(lambda t: (visibility(-z/2)+t*visibility(-z/2,3))**2
                  *(visibility(z)+t*visibility(z,3)),0,method='quad').imag
    show("bispectrum",bis)
    for a,ref in [(mp.one,("2.47408451531e-10","4.49434098202e-14")),
                  (mp.mpf(5)/3,("5.41410435871e-10","1.05902659208e-13"))]:
        answer = [x*2/27 for x in triangle(z,mp.mpf(".0001"),mp.mpf(".5"),a)[1:]]
        show("triangle per arrival",a,*answer)
        assert all(abs(v/mp.mpf(w)-1)<mp.mpf('1e-10') for v,w in zip(answer,ref))
        for delta in map(mp.mpf,(".08",".01",".001","1e-5")):
            grid = [delta**(p/a) for p in (0,1,2,3,4,7)]
            cases = []
            d = delta**2
            for i,s in enumerate(grid):
                for t in grid[i:]:
                    P,Q,R = triangle(delta,s,t,a)
                    x,y = t**a,s**a
                    cases.append((P*(d+x)/d**2,Q*(d+x)/d**3,R*(d**2+x+d*y)/d**4))
            show("scaled triangle ranges",a,delta,[(min(r),max(r)) for r in zip(*cases)])

@cache
def contrast(m,p):
    # Rational oblique projection onto the low degrees.
    V = sy.Matrix([[sy.Rational(i,m-1)**r for r in range(m)] for i in range(m)])
    coeff = V.inv()
    h = (p+1)//2
    W = sy.diag(*list(coeff[p,:]))
    mat = W * V[:,:h]*coeff[:h,:]
    C = mat-mat.T
    assert C*V[:,:h] == W*V[:,:h]
    T = V.T*C*V
    assert T[p,0] == 1 and all(T[i,j]==0 for i in range(p) for j in range(p-i))
    return C

def upper_orders():
    a = mp.mpf(5)/3
    for m,exps in [(4,(1,2,4,7)),(5,(1,3,5,8))]:
        k = m-1
        C = contrast(m,k)
        vec = mp.matrix([mp.mpf(C[i[0],i[1]]) for i in permutations(range(m))])
        vec /= mp.norm(vec)
        for b in exps:
            for z in map(mp.mpf,(".02","1e-4","1e-6")):
                r = z**b
                D = z**(2*k)+z**(2*((k+1)//2))*r+z**2*r**2
                span = r**(1/a)
                s = min(r,D)**(1/a)/3
                T = [mp.zero]+[s+i*span for i in range(k)]
                _,att,(rho,dot)=state(z,T,a,[2*k])
                # Compute the expectation and the norm of the observable
                # on the columns of an ensemble from a triangular factor.
                dot = dot.apply(mp.re)
                rho = rho.apply(mp.re)
                B = mp.matrix(rho.rows)
                for i,j in product(range(rho.rows),repeat=2):
                    B[i,j]=vec[i]*vec[j]/att[i,j]
                slope = mp.fdot(B,dot)
                sec = mp.norm(B*mp.cholesky(rho,tol=mp.zero))**2
                norm = D+s**a
                row = [slope/z**(2*k),sec/norm,norm*(slope/z**(2*k))**2/sec]
                if m==4:
                    vals,U = mp.eigsy(rho)
                    assert min(vals)>0
                    Tdot = U.T*dot*U
                    L = mp.matrix(Tdot.rows)
                    for i,j in product(range(Tdot.rows),repeat=2):
                        L[i,j]=2*Tdot[i,j]/(vals[i]+vals[j])
                    assert mp.norm(L*mp.diag(vals)+mp.diag(vals)*L-2*Tdot)<mp.mpf("1e-75")
                    row.append(mp.fdot(Tdot,L)*norm/z**(4*k))
                    assert row[-1] >= row[-2]
                show(m,b,z,*row)

def exact():
    for m in range(3,13):
        for p in range(1,m):
            contrast(m,p)
    H = sy.Matrix([[q**p for q in range(1,5)] for p in range(4)])
    show("exact skew constraints m=3..12, weights",str(list(H.inv()[:,0])))

if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("checks",nargs="*",default=["small","exact","high"])
    ap.add_argument("--dps",type=int,default=120)
    options=ap.parse_args()
    mp.dps = options.dps
    for check in options.checks:
        {"small":small,"exact":exact,"high":upper_orders}[check]()
