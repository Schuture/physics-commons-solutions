"""Three-site check of the logarithmic correction and the virtual exchange time scale.

For product trace and symmetric iid fields, one down spin and two down spins
have equal disorder averages. In the one-particle block subtract the middle
diagonal energy. The two end entries are a=h_1-h_2+1/2, b=h_3-h_2+1/2.
For site one, the disorder-averaged loss equals the disorder average of
1-sum_j |U[0,j]|^4 in this block in the Cesaro limit.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from scipy.integrate import quad
from math import log,pi
import sympy as sp

def symbolic():
    a,b=sp.symbols('a b')
    r=sp.Rational(1,2)
    H=sp.Matrix([[a,r,0],[r,0,r],[0,r,b]])
    # The Jacobi matrix has simple spectrum, so its commuting diagonal
    # subspace is spanned by the first three powers. Gram projection.
    G=sp.Matrix(3,3,lambda i,j:sp.trace(H**(i+j)))
    q=sp.Matrix([(H**i)[0,0] for i in range(3)])
    assert sp.simplify(1-(q.T*G.inv()*q)[0]-r/(1+a*a)-excess(a,b))==0
    print("symbolic Gram projection identity passed")

def excess(a,b):
    """One-end plateau correction after the nearest dimer."""
    d=a-b; p=a*b
    disc=d**2*((4*p+5)**2+16*d**2-12)+4*p+8
    num=12*p**2+13*a**2-8*p*b**2-2*p-b**2+2
    return num/(2*(1+a*a)*disc)

def one_sample(a,b):
    H=np.array([[a,.5,0.],[.5,0.,.5],[0.,.5,b]])
    E,U=eigh(H)
    w=U[0,:]**2
    assert abs(1.-w@w-.5/(1+a*a)-excess(a,b))<2.e-10
    omega=E[:,None]-E[None,:]
    return lambda t:1.-w@np.sinc(t*omega/np.pi)@w

def crossover():
    for t in [.1,1.,5.,20.]:
        vals=[]
        for b in [12.,50.,200.,1200.]:
            w=1./(2*b)
            largest=0.
            for y in [-5.,-2.,-.3,0.,.25,1.,3.]:
                v=one_sample(b+w*y,b)(t/w)
                model=.5*(1.-np.sinc(t*np.sqrt(1+y*y)/np.pi))/(1.+y*y)
                largest=max(largest,abs(v-model))
            vals.append(largest)
        assert vals[-1]<2.e-6 and vals[-1]<vals[0]/1000
        print("scaled time",t,"max kernel differences"," ".join("%.4g"%x for x in vals))

def panels(a,b,breaks,nodes):
    x,w=nodes
    ends=np.unique([a]+[z for z in breaks if a<z<b]+[b])
    half=.5*np.diff(ends)
    mid=.5*(ends[:-1]+ends[1:])
    return (mid[:,None]+half[:,None]*x).ravel(),(half[:,None]*w).ravel()

def integral(W,order):
    """Deterministic quadrature of W^2 times the exact disorder-averaged excess.

    Common field integrated out exactly. Split the a,b plane at |a|=|b|.
    Geometric panels resolve both |a| of order 1 and |a-b| of order 1/|b|.
    """
    gauss=leggauss(order)
    pows=2.**np.arange(-2,int(np.log2(2*W))+4)
    t=0.
    B,K=panels(-2*W+.5,2*W+.5,
        [0.,.5, W,-W,2*W-1,-2*W+1]+list(pows)+list(-pows),gauss)
    for b,k in zip(B,K):
        L=max(-abs(b),max(.5,b)-2*W)
        R=min(abs(b),min(.5,b)+2*W)
        if L>=R: continue
        g=2.**np.arange(-3,int(np.log2(4+4*b*b))+3)/(1+abs(b))
        A,J=panels(L,R,[0.,.5,b]+list(pows)+list(-pows)+list(b+g)+list(b-g),gauss)
        width=np.maximum(max(b,.5),A)-np.minimum(min(b,.5),A)
        wt=.25*np.maximum(0.,1.-width/(2*W))
        t+=k*(J@(wt*(excess(A,b)+excess(b,A))))
    return t

def integrate():
    # The log W coefficient in the excess is pi/8 at a single end.
    # Adding its nearest dimer gives slope pi/8 - 1/4 for the total loss.
    print("W   W^2*excess    W^2*(loss-pi/(4W))   log slopes")
    a0=None
    for W in [32.,128.,512.,2048.,8192.,32768.]:
        a=integral(W,18); b=integral(W,26)
        assert abs(a-b)<2.e-6
        def dimer(u):
            return ((2*W-u)*np.arctan(2*W-u)+(2*W+u)*np.arctan(2*W+u)
                    -2*u*np.arctan(u)+np.log1p(u*u)
                    -.5*np.log1p((2*W-u)**2)-.5*np.log1p((2*W+u)**2))/8.
        total=b+dimer(.5)-W*pi/4
        if a0 is None:
            slopes=np.array([0.,0.])
        else:
            slopes=np.array([b-a0,total-t0])/log(W/W0)
        print("%6d  % .9f   % .9f   "%(W,b,total),
              " ".join("% .8f"%s for s in slopes) if a0 is not None else "-")
        a0,t0,W0=b,total,W
    expected=np.array([pi/8,pi/8-.25])
    print("predicted end slopes"," ".join("%.8f"%s for s in expected))
    assert np.max(abs(slopes-expected))<.002

def nearest_cancellation():
    # Test that a translation by O(1/m) costs only the integrable kernel tails
    # in signed integral. The absolute integral has a first-order term.
    for T in [.1,1.2,8.,30.]:
        for m in [30.,70.,150.,300.]:
            kernel=lambda x:(1.-np.sinc(T*np.hypot(x,1)/np.pi))/(1.+x*x)
            a,b=-m/4+.5,m/4+.5
            g=lambda x:kernel(x+1./m)-kernel(x)
            value=quad(g,a,b,limit=3000,epsabs=1.e-10)[0]
            assert abs(value)<200./m**3
    print("signed nearest-neighbor shift bound passed")

if __name__=="__main__":
    symbolic()
    crossover()
    nearest_cancellation()
    integrate()

