"""Exploratory Fourier coefficients of the trace in linear angle coordinates."""
from period_tuning import Spectrum,grid,pi,np
from itertools import product
import collections
def coeff(n,m=32,ell=1):
    a,b=grid(n)
    s=Spectrum(a,b)
    t=np.arange(m)*2*pi/m
    D=[]
    for th in t:
        x=s.m+.5*s.g*np.cos(th)
        D.append(np.linalg.solve(s.H,s.ratio(x,s.m)*s.base(x)))
    D=np.array(D)
    # Fourier integrate derivative perturbation
    j=np.fft.fftfreq(m)*m
    j[0]=1.
    vals=np.fft.fft(D-s.I,axis=0)/ (1j*j[:,None,None])
    alpha=t[:,None,None]*s.I+np.fft.ifft(vals,axis=0).real
    for v in [s.I[0],s.I[-1]]:
        x=alpha@v
        assert np.allclose(np.mean(D,axis=0),s.I)
    gridm=np.array([l for l in product(range(-ell,ell+1),repeat=n) if next((k for k in l if k),1)>0])
    def fc(l):
        r=np.einsum('bj,tjk->btk',l,alpha)
        Dm=np.einsum('tij,btj->bij',D,np.exp(1j*r))/m
        Dmw=np.einsum('tij,btj,t->bij',D,np.exp(1j*r),np.cos(t))*(-.75/n/m)
        R=[]
        for i in range(n):
            A=Dm.copy(); A[:,:,i]=Dmw[:,:,i]
            R.append(np.linalg.det(A))
        return sum(R)
    F=np.concatenate([fc(l) for l in np.array_split(gridm,(len(gridm)+999)//1000)])
    mags=np.abs(F)
    power=mags**2
    inds=np.argsort(-mags)
    table=collections.defaultdict(float)
    net=gridm.sum(axis=1)
    deg=abs(gridm).sum(axis=1)
    for i in range(len(mags)):
        table[(int(deg[i]),int(abs(net[i])))]+=power[i]*n*2
    print(n,'power*n',power.sum()*n*2,'norm1',2*mags.sum(), '\n', sorted([(k,round(float(v),7)) for k,v in table.items() if v>1.e-8]))
    for i in inds[:2*n+14]:
        print(' ',gridm[i],round(F[i].real*n,7),round(F[i].imag*n,7))
for n,l in [(3,3),(5,2),(8,1),(10,1)]:
    coeff(n,32,l)
