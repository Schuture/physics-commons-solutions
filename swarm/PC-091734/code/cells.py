"""Independent checks of the real coordinates and elimination of nonconstant
harmonics in Appendix B. Numerical only. Works with a retained label."""
import numpy as np
from scipy.linalg import expm, norm
from math import cos, sin, sqrt, log, ceil, pi

def skew(x, y):
    return np.outer(x,y)-np.outer(y,x)

s, A, B, t, z = np.eye(5)
Z = skew(A,B)

def L(theta, odd, rho, nlab):
    left = (1+cos(theta))*A+sin(theta)*B
    right = sin(theta)*A-(1+cos(theta))*B
    v = s/sqrt(nlab)+odd*z*sqrt(1-1/nlab)
    return rho*skew(left,v)+skew(right,t)

def direct(nlab,k,zeta,beta,amp,show=False):
    w = .030
    lam = .066
    eta = .32
    speed0 = lam/k*min(1,log(k)/sqrt(nlab))
    n = ceil(2*w/speed0)
    speed = 2*w/n
    gamma = eta*speed*k/log(k)
    rho = sqrt(nlab)*gamma
    g = amp/2*sqrt(pi/(2*k))
    # Complex state in basis s, |+>, |->, |t>, z.
    p = s.astype(complex)
    pr = s.copy()
    worst = 0.
    az = 0.
    def rotate(x,y,r):
        return cos(r)*x-1j*sin(r)*y, cos(r)*y-1j*sin(r)*x
    def phase(j):
        return (1-w)*j+speed*j*j/2
    for j in range(n):
        # Explicit rotations in the original paired cell coordinates.
        phi = phase(j)
        ang = 2*g*cos(zeta*j+beta)
        r0,u,v,b,r1 = p
        a1,a2 = u*np.exp(-1j*phi),v*np.exp(1j*phi)
        pA,pB = (a1+a2)/sqrt(2),(a1-a2)/sqrt(2)
        c0,c1 = 1/sqrt(nlab),(-1)**j*sqrt(1-1/nlab)
        h = c0*r0+c1*r1
        diff,pA = rotate(h,pA,rho*ang)
        p[0] += c0*(diff-h)
        p[4] += c1*(diff-h)
        p[3],pB = rotate(b,pB,ang)
        p[1] = (pA+pB)*np.exp(1j*phi)/sqrt(2)
        p[2] = (pA-pB)*np.exp(-1j*phi)/sqrt(2)
        # Change basis at the next cut and compare to an independent matrix product.
        psi = phase(j+1)-zeta*(j+1)-beta
        a1,a2 = p[1]*np.exp(-1j*psi),p[2]*np.exp(1j*psi)
        pc = np.array([p[0], 1j*(a1+a2)/sqrt(2), (a1-a2)/sqrt(2), 1j*p[3],p[4]])
        delta = 1-w+speed*(j+.5)-zeta
        pr = expm(delta*Z)@(expm(g*L(2*(zeta*j+beta),(-1)**j,rho,nlab))@pr)
        az += g**2*gamma/np.hypot(delta,g)
        worst=max(worst,norm(pr-pc))
    assert worst<2e-8
    print('real reduction',nlab,k,'q',n,'max norm residual','%.3g'%worst,
          'p %.7f ideal %.7f'%(1-abs(p[0])**2,sin(az)**2))

def solve_homological(data,D):
    # Periodic numerical surrogate. zeta=2π*7/44 is separated from resonances
    # through order two. Solve on all non-DC modes present in the samples.
    n = len(data)
    f = np.fft.fft(data,axis=0)
    f[0]=0
    system = np.kron(D.T,D.T)
    for j in range(1,n):
        if norm(f[j])<1e-10:
            f[j]=0
            continue
        f[j]=np.linalg.solve(np.eye(25)-np.exp(2j*pi*j/n)*system,-f[j].ravel()).reshape(5,5)
    out = np.fft.ifft(f,axis=0)
    assert np.max(abs(out.imag))<1e-11
    out=out.real
    assert np.max(abs(out+out.transpose(0,2,1)))<1e-11
    assert np.max(abs(out-D.T@np.roll(out,-1,axis=0)@D+data-data.mean(0)))<1e-11
    return out

def verify_elimination():
    n=44
    delta=.021
    zeta=2*pi*7/n
    D=expm(delta*Z)
    first=np.array([L(2*(zeta*i+.41),(-1)**i,.37,7) for i in range(n)])
    T=solve_homological(first,D)
    X=-D.T@np.roll(T,-1,axis=0)@D
    def bracket(x,y):
        return x@y-y@x
    second=.5*(bracket(X,first)+bracket(X,T)+bracket(first,T))
    S=solve_homological(second,D)
    assert norm(first.mean(0)[-1])+norm(second.mean(0)[-1])<1e-12
    previous=None
    for g in [.04,.02,.01,.005]:
        a,b=0.,0.
        target1=D@expm(g*first.mean(0))
        target2=D@expm(g*first.mean(0)+g*g*second.mean(0))
        for j in range(n):
            h=(j+1)%n
            V=expm(-g*T[h])@D@expm(g*first[j])@expm(g*T[j])
            W=expm(-g*g*S[h])@V@expm(g*g*S[j])
            a=max(a,norm(V-target1))
            b=max(b,norm(W-target2))
        print('g %.3f first %.5g second %.5g'%(g,a,b))
        if previous:
            assert 3.8<previous[0]/a<4.2 and 7.6<previous[1]/b<8.4
        previous=a,b

if __name__=='__main__':
    verify_elimination()
    for args in [(1,256,.992,.57,1.),(17,1201,1.014,2.12,1.72),
                 (737,2667,1.,-2.06,2.),(20001,403,1.006,.11,1.)]:
        direct(*args)
