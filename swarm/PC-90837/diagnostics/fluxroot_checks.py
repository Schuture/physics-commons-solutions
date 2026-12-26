from flux_checks import sector
import numpy as np
def calc(b,n):
    times=np.array([.2,.8,2.,5.,10.])
    M=32
    E0=sector(b,n,0,0)[0][0]
    Z=np.empty((len(times),M+1),complex)
    W=np.empty_like(Z)
    for i,x in enumerate(np.linspace(0,np.pi,M+1)):
        e,f=sector(b,n,0,x)
        v=np.exp(-np.outer(e-E0,times))
        Z[:,i]=f@v
        W[:,i]=v.sum(axis=0)
    print('reality',abs(Z.imag).max())
    for J,l in ((Z,'shift'),(W,'none')):
        C=np.fft.rfft(np.hstack([J.real,J[:,1:-1].real[:,::-1]]),axis=1).real/(M*2)
        for t,c in zip(times,C):
            z=np.where(c>1.e-11*c[0])[0][-1]
            coef=c[:z+1].copy();coef[1:]*=2
            roots=np.polynomial.chebyshev.chebroots(coef)
            print('b,n',b,n,l,'time',t,'coeffs',np.round(c[:4],7),'roots',np.round(roots,3))
if __name__=='__main__':
    for b,n in [(2,4),(2,6),(4,4),(6,4)]:
        calc(b,n)

