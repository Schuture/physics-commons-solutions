"""Small-case tests for the weighted form, improved three-shift bound and constants.
The numerical tests are not certification of continuum estimates."""
import numpy as np
import math
from math import pi, log, exp, ceil
from scipy.linalg import eigvalsh
from polygon_algebra import G_matrix, majorizer
from bounded_product import grouping
rng=np.random.default_rng(328)
def weights():
    top=0.
    for t,us in [(.36,[.1812,.1809,.185,.22]),(.92,[.0409,.065,.12,.16,.18])]:
        for u in us:
            y=np.r_[-1e8,np.linspace(-8,8,50000),np.geomspace(8,1e8,1000)]
            v=majorizer(y,u,t)
            top=max(top,np.max((1+abs(y))*v))
            assert top<350 and max(v)<50
            assert np.max(v*((.017 if t<.4 else .003)+.00005+abs(y)*.00205))<.16
            assert max(v[abs(y)>6]*(1+abs(y[abs(y)>6])))<4
    smallest=10.
    for N in [9,17,33,65]:
        h=pi/N
        G,_=G_matrix(N)
        for x in [.0,.02,.1,.37,.48,.5]:
            z=rng.normal()
            d=.259+x*x+2*np.sqrt(1+.259*h*h)*(x/h)*np.cos(np.arange(2*N)*h-z)
            M=np.diag(d)+G
            a=eigvalsh(M)
            R=rng.normal(size=M.shape)
            R=R+R.T
            J=1+abs(d)
            base=0
            for s,t in [(1,.36),(-1,.92)]:
                u=min(.21,min(s*a[s*a>0])*.98)
                m=majorizer(s*d,u,t)
                A=np.sqrt(m)[:,None]*abs(R)*np.sqrt(m)
                base=max(base,eigvalsh(A)[-1])
                assert max(m*((.017 if s>0 else .003)+ .00005+abs(d)*.00205))<.18
            T=(M+R*.81/base)/np.sqrt(J[:,None]*J)
            smallest=min(smallest,min(abs(eigvalsh(T))))
            for E in [-.003,0,.003,.017]:
                assert min(abs(eigvalsh(T-np.diag(E/J))))>.00005
            for E in [-.001,0,.015]:
                assert min(abs(eigvalsh(T-np.diag(E/J))))>.00205
    print('Maximum sampled J*m and minimum perturbed weighted gap',top,smallest)
def frequency_sums():
    peak=0.;peak2=0.;peak3=0.;peak4=0.
    for N in [17,33,65,129,257,513]:
        h=pi/N
        r=np.sqrt(1+.259*h*h)
        agrid=np.arange(4*N)*(h/2)
        ang=agrid[None,:]
        # Weighted count in theta with the exact two ideal radii.
        for b,c in [(1,1),(1,3),(3,5)]:
            r1=2*r*np.cos(b*h/2);r2=2*r*np.cos(c*h/2)
            for a in [.01,.5,.9999,1.,1.1,1.9,2.99,4.99,5.]:
                for phi in np.array_split(agrid[:,None],max(2,N//12)):
                    u=r1*np.exp(1j*phi)+r2*np.exp(-1j*phi)
                    t=abs(a+np.exp(1j*ang)*u)**2-1
                    val=np.sum(1/(1+abs(t)/h**2),axis=1)
                    peak=max(peak,float(max(val*np.sqrt(a*abs(np.cos(phi[:,0]))))))
        assert peak<1000
        # Concentration near z=-q_i.
        u=2*r*np.cos(h/2)*np.exp(1j*(h/2+np.arange(2*N)*h))
        for z in [0,1,1.9,2,2.11,3,5.1,2*np.exp(1j*h/2)]:
            for m in [2.,5.,np.sqrt(N)]:
                a=abs(z+u)
                peak2=max(peak2,float(np.sum(a[a>=1/m]**(-.5))/N))
        # Weighted count near a short interval in the cosine coordinate.
        x=np.cos(agrid)
        for m in [2.,4.,7.,np.sqrt(N)]:
            for c in [-1.,-.9,-.51,-.09,0.,.05,.7,.9999]:
                idx=(abs(x-c)<=1/m**2)&(abs(x)>=.01/m**2)
                v=np.sum(abs(x[idx])**(-.5))*m/N
                peak3=max(peak3,v)
        # Compare the curvature polynomials and distance to graph.
        for a in [.031,.42,.9,1.0003,2.5,3.1,4.9]:
            k=8*a*x
            c=1-a*a-16*x*x
            P=k*k-c*c
            good=P>.001
            if not good.any():continue
            b=(c/k)[good]
            for d in [-.0000001,.0000001]:
                y=b+d/k[good]
                ok=abs(y)<1
                if ok.any():
                    peak4=max(peak4,float(np.max(abs(np.arccos(b[ok])-np.arccos(y[ok]))*np.sqrt(P[good][ok])/abs(d))))
    assert peak2<40 and peak3<200 and peak4<=2
    print('Theta, first direction, exception and graph-distance ratios',peak,peak2,peak3,peak4)
def block_estimates():
    # Check variance and cardinality on disjoint block pairs.
    for N in [129,257,513]:
        for B in [1,2,4,8]:
            nb=ceil(N/B)
            for match in grouping(N,B):
                assert len(match)<=nb/2
                if N>=50*B: assert len(match)<=.51*N/B
                for subset in match:
                    for j,l in subset:
                        assert abs(.3/(N*np.sin(l*pi/(2*N))))<.2/B
    # Checks of the elementary product estimates and final amplitude.
    assert .5*.4**2<.080001
    assert .4**2*3*2<1
    assert .005**2*4>=1.e-4
    assert 300/np.sqrt(13500)<4
    assert 2/.09<23 and 1.e5/.09<2.e6
    assert 1.25*1.5*math.e*math.sqrt(2)<7.3
    z=1/math.sqrt(2)
    scaled=4*64*.3/(1-z)*exp(1/(2*64**2))+100+2
    assert scaled<400
    print('Normalized amplitude upper bound',scaled)
def constants():
    maxcost=-1.e20
    for L in [13500,2e4,5e4,1e5,2e5,1e7,1e10,1e15]:
        assert 4*(1+3*log(L,2))<L
        assert L-15*log(L)-log(10000)>log(14*L)
        assert 2*log(L)*3 < 3*L+log(.001)
        logM=L/36
        assert 6*log(L)+log(1000)<logM
        assert 7.3**2/(2*math.e*64**2)<.0025
        assert 2*ceil(L)*2**(1/ceil(L))<1.5**2*L
        summation=5+log(30*64*2.e6)+7.5*log(L)+log(2*L)+.0025*L-logM/2
        maxcost=max(maxcost,summation+log(L))
        assert summation<log(1e-12)-log(L)
        assert 200*exp(-min(L,600))*L<1.e-15
    assert 4.e3 < 35*math.sqrt(20250)
    print('Log of expected sum upper bound',maxcost,'limit',log(1.e-12))
    print('Cutoffs, amplitude and degree-margin tests passed.')
if __name__=='__main__':
    weights();frequency_sums();block_estimates();constants()
