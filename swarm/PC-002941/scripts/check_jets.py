"""Non-certified high precision checks for Section 4I. Uses interpolation in
real strength at a fixed unperturbed Bloch angle, including the energy shift.
"""
import mpmath as mp
import numpy as np
mp.mp.dps=85
Q=mp.mpf
def norm(z):return max(abs(x) for x in z)
def P(k,l):
    c=mp.cos(k*l);s=mp.sin(k*l)
    return mp.matrix([[c,s/k],[-s*k,c]])
def vals(k0,w,m,b):
    h=1/Q(3*m)
    L=1-m*h
    def micro(k):
        S=P(k,(h-b)/2)
        U=P(mp.sqrt(k*k-w/b),b) if b else mp.matrix([[1,0],[w,1]])
        return S*U*S
    def trace(k):
        D=micro(k)**m*P(k,L)
        return D[0,0]+D[1,1]-2*mp.cos(k0)
    k=mp.findroot(trace,k0+m*w/(2*k0))
    A=mp.matrix([[0,1],[-k*k,0]])
    D=micro(k)
    S=P(k,L/2)
    M=S*D**m*S
    mu=mp.sqrt(-M[1,0]/M[0,1])
    V=mp.matrix([[1,1],[1j*mu,-1j*mu]])
    Vi=V**(-1)
    out=mp.matrix(2,m)
    for i in range(m):
        g=Vi*S*(D**(m-1-i))*(D*A-A*D)*(D**i)*S*V
        out[0,i]=g[0,1]*mp.exp(1j*k0)
        out[1,i]=mp.im(g[0,0]*mp.exp(-1j*k0))
    return out,mp.acos(D[0,0])

def sample(r,b_ratio):
    m=2*r;h=1/Q(3*m)
    b=h*b_ratio
    k=Q('.135')
    step=Q('1e-7')
    nodes=list(range(-6,7))
    V=mp.matrix([[(step*x)**i for i in range(len(nodes))] for x in nodes])**(-1)
    O=[];U=[];angles=[]
    for z in nodes:
        out,ang=vals(k,z*step,m,b)
        O.append(list(out[0,:]));U.append(list(out[1,:]));angles.append(ang)
    O=V*mp.matrix(O)
    U=V*mp.matrix(U)
    a=(V*mp.matrix(angles))[1]
    assert abs(a-(m*h-1)/(2*k))<Q('1e-38')
    g=O[1:r+1,:]
    t=mp.matrix([i-(m-1)/2 for i in range(m)])
    diag=(U[2,:]*t)[0]
    expected=(m*h-1)*sum(x*x for x in t)
    assert norm(U[1,:])<Q('1.e-34') and abs(k*diag/expected-1)<.05
    S=mp.svd(g,compute_uv=False)
    target=mp.matrix(r,1)
    target[r-1]=1
    d=g.H*(g*g.H)**(-1)*target
    assert norm(g*d-target)<Q('1.e-38')
    # Verify independence via interpolation by two polynomial-exponential systems.
    z=mp.exp(-2j*k*h)
    R=mp.matrix([[z**i*(i**l) for l in range(r)]+[z**(-i)*(i**l) for l in range(r)] for i in range(m)])
    Y=g*(R.T**(-1))
    for j in range(r):
        predicted=Y[0,0]*(-2j*a)**j/mp.factorial(j)
        assert abs(Y[j,j]-predicted)<Q('1.e-32')
    print('r, b/h, rank ratio, derivative leading coefficient ratio, right inverse max',
          r,float(b_ratio),mp.nstr(S[r-1]/S[0],8),mp.nstr(k*diag/expected,9),mp.nstr(norm(d),9))
    print('  micro angle derivative, last pivot error, target error',
          mp.nstr(a,7),mp.nstr(abs(Y[r-1,r-1]-predicted),4),mp.nstr(norm(g*d-target),4))

def estimates():
    # Compare pure phase iterations with and without off-diagonal forcing.
    rng=np.random.default_rng(2941)
    n=16
    z=np.exp(1.2j)
    phase=.36
    for r in [3,4,6]:
        for W in [.08,.04]:
            e=W**r
            v=.05*rng.uniform(-1,1,size=n)
            h=.5*np.roll(v,2)+np.roll(v,-1)
            f=np.exp(1j*(phase+W*h))
            b=v+1j*np.roll(v,-1)
            w=z
            x=z
            y=z
            corr=0.
            G=0.
            for j in range(n):
                a=np.sqrt(1+(e*abs(b[j]))**2)*f[j]
                G+=np.log(abs(np.conjugate(a)+e*np.conjugate(b[j])*w))
                w=(a*w+e*b[j])/(a.conjugate()+e*b[j].conjugate()*w)
                x=x*f[j]**2
                corr=corr*f[j]**2+e*f[j]*(b[j]-b[j].conjugate()*y**2*f[j]**2)
                y=y*f[j]**2
            print('phase test: r, W, first order bound ratio, quadratic error ratio',
                 r,W,abs(w-x)/(e*n),abs(w-x-corr)/(e*n)**2)
            assert abs(w-x)<e*n and abs(w-x-corr)<(e*n)**2
if __name__=='__main__':
    for r in [3,4,5]:
        for b in [0,.5]:sample(r,b)
    estimates()
