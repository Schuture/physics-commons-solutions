"""Numerical checks of the enlarged range and squared offset partition.
Read the list of accepted intervals and check both parameter choices.
"""
from pathlib import Path
from math import exp, sqrt, log, pi, sin, cos
import numpy as np
def widths():
    for i in [0,1]:
        t,c,beta,K,t0,a,ex,ci,w=(
            (56,17,70,8,40,.941,4.81,.951,.01599),
            (76,140,1000,7.8,53.4,.916,4.61,.926,.01999))[i]
        L=2*(t+log(K*sqrt(t)))/3
        coeff=(.716,.71)[i]
        assert t0<L<L+.0001<coeff*t
        assert 2*log(1.e8/pi**2+1)<(ex-4)*t0
        assert a*a/(4*.0452)>ex+.03
        assert (a+.0001)/(1-9*pi**2/10000)<ci
        assert ci+.01/sqrt(t0)<(.953,.93)[i]
        assert (.953,.93)[i]*pi**2*sqrt(coeff)<K
        x=w*pi*pi/(1.00001**2*K**(4/3))
        assert x>(.0098,.0127)[i]
        e=exp(-t)
        assert 2*((.008,.010)[i]-.007*e)/(1+e)/(1+e)>w
        print('log(1/delta), log N0, coefficient of delta^(4/3)/log^(2/3)',t,L,x)
        for L in [t0,t0+.05,t0+.1,t0+.3,t0+.5,t0+2,t0+9,80.,120.,150.,300.]:
            h=pi*exp(-L)
            R=(c*L)**4
            Q=beta*sqrt(R)
            assert R>(2.e11,3.e15)[i] and Q/R<(.00016,2.e-5)[i]
            assert R*h<(2.86e-6,6.4e-8)[i] and L*R*h<(.000115,3.5e-6)[i]
            assert 1+log(2001*R)<L and 1000*R*h<.003
            assert 11/70**2<.0023
            assert 2*.00005**2*exp(L)/.18**2>14*L
            assert 2*.191*(1+L/2+.175)+.3*exp(-2*L)<.203*L<2*L/(2*pi)
            assert 2**(-.25)*(1+L/2)+2<.50*L
            assert .3*exp(-L)+.6*(1+L/2)+4.5*.30*sqrt(2)*.50*L<2*L
            assert 50<2*L
            assert 2.85*.191/sqrt(2)*(1+L/2+3/16)+4.6*.22<.23*L
            assert .203+.23*sqrt(.00002)<.21
            assert .21+.23*pi/2+400*h<.58
            assert .21+.46+400*h*sqrt(R+1)<.68
            assert .0021+.46+400*h*sqrt(R+1)<.47
            assert sqrt(.47*.58)<.525 and sqrt(.68*.58)<.64
            assert 4*L*sqrt(10*h)<2.e-6
            high=(.031,.004)[i]
            assert .525/c+4.e-6<high
            assert 2.001+4.01*.501<10*(8*.999*.249*.249)
            assert 2.001+4.01*.501*300*R*h<2.1*(8*.499*.249*.999)
            assert .499<sin(300*R*h)/(600*R*h)
            assert 8.01e-6+40*R*h*h*Q**2<1.e-5
            assert (R+1)**2*h*h<1.e-10
            mu=(.087,.011)[i]
            assert 2*.64/c*8/7<mu
            err=11*(R+1)**2*h*h*mu+5.e-6*h*4*L
            assert err<(7.9e-12,6.e-16)[i]
            assert 2.25e7*err<(.00018,1.e-6)[i]
            tight=4*L/Q
            loose=(22*R/Q**2+6*L**2/Q)*.2
            assert tight<(5.e-6,4.e-9)[i] and loose<(.00096,4.6e-6)[i]
            far=(.00020,4.e-7)[i]
            assert 2*sqrt(2*tight*loose)<far
            second=sqrt(2.5*L*sqrt(R)*h*3*L*R*h)
            assert second<(5.e-7,1.e-8)[i]
            emb=(.00026,1.e-6)[i]
            assert R**(-.5)+sqrt(2)*4.e6*err+far+second<emb
            wlow=(.00112,2.65e-5)[i]; sig=(.00205,.00005)[i]
            assert (sig*(1-4.e-6)-4.e-6)>(.00204,.00004)[i]
            assert ((.00186,.000039)[i]-emb)/sqrt(2)>wlow
            inv=(1.05,1.01)[i]
            assert (.999-high)*inv>1
            assert 1.e5>(1+inv*high)**2/(wlow-inv*high**2)>1
            if L==t0:
                print('At L',L,'R, Rh, Taylor total, commutator, sums and short estimate',
                      R,R*h,8.01e-6+40*R*h*h*Q**2,2.25e7*err,tight,loose,second)
    assert 1.1*(.01705/64+.00205)<.0026
    assert 1/1.003+.0026<.9999
    assert min(.0127/900**(2/3),.0098/76**(2/3))>.000135
    assert .0098*56**(-2/3)*exp(-26)>3.3e-15
    assert .192*exp(-73/3)/1.001/(201+36*(36.5+log(2)))>3.3e-15
    assert 14*4*1.01/pi*234**(2/3)*exp(-56/3)+2.e-8<7.e-6
    print('All arithmetic checks passed.')
def cuts():
    A={1:[],-1:[]}
    for ln in (Path(__file__).resolve().parents[1]/'output/chords.txt').read_text().splitlines():
        if ln.startswith('Tail'):s=int(ln.split()[2][2:])
        if ln.startswith('Core'):
            l,r=map(int,ln.split()[1].split('..'))
            A[s].append((l*l*1.e-12+(l>0)*1.e-10,r*r*1.e-12))
    peak=0.
    for s,arr in A.items():
        gap=min(a[1]-b[0] for a,b in zip(arr,arr[1:]))
        print('Sign',s,'#boxes, shortest overlap after shrinking in x^2',len(arr),gap)
        assert gap>1.e-7 and all(a[1]<b[0] for a,b in zip(arr,arr[2:]))
        for a,b in zip(arr,arr[1:]):
            u=np.linspace(b[0],a[1],1500)
            ang=pi/2*(u-b[0])/(a[1]-b[0])
            z=np.stack([np.cos(ang),np.sin(ang)])
            assert np.max(abs(np.linalg.norm(z,axis=0)-1))<1.e-14
            peak=max(peak,np.max(np.linalg.norm(np.diff(z,axis=1),axis=0)/np.diff(u)))
    assert sqrt(2)*peak<2.25e7
    print('Sampled derivative bound after taking tensor products',sqrt(2)*peak)
if __name__=='__main__':
    widths()
    cuts()
