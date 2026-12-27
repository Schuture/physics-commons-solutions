"""Small numerical tests of the estimates used to prescribe several complete gaps."""
from math import log, log10, sqrt, cos, sin, acos, pi, exp, ceil
import numpy as np
import sympy as sy
from scipy import linalg as la
from strip_assembly import test,stats,equal
rng=np.random.default_rng(2927149)

def qlists(n):
    h=pi/n
    r=sqrt(1+.259*h*h)
    ang=np.arange(2*n)*h
    e=np.exp(1j*ang)
    mesh=1.e-12*h*h
    v=mesh*(np.rint((r/mesh)*e.real)+1j*np.rint((r/mesh)*e.imag))
    q=np.array([v+np.roll(v,-l) for l in range(n)])
    wt=2/(1+np.arange(n))[:,None]
    return r,h,q,wt

def sample_rows():
    # Short lags at a true crossing, perturbed crossings, and arbitrary points.
    for n in [41,89,193,401]:
        r,h,q,w=qlists(n)
        lo=np.arange(n)
        X=np.cos(lo*h/2)
        angles=(lo*h/2)[:,None]+np.arange(2*n)[None,:]*h
        c=2*r*X
        mx=[0.,0.,0.]
        for i,a in enumerate([.977,1.,1.027]):
            d=sqrt(abs(a*a-1))/h
            pts=[0.,.002,1.,2.,.2,2*r-a,2*r+a]
            for j in range(36):
                l=int(rng.choice(np.r_[np.arange(10),lo[-4:],lo[n//2]]))
                if c[l]/(2*a)>1: continue
                phase=angles[l,0]+acos(c[l]/(2*a))
                pts.append(a*np.exp(1j*phase))
                pts.append(a*np.exp(1j*phase)+h*h*complex(*rng.uniform(-3.,3.,2)))
            for p in pts:
                z=abs(p)
                A=abs(abs(p-q)**2-a*a)/h**2
                for U in [1.,3.,12.]:
                    hit=A<=U
                    test('coarse row',float(np.sum(w*hit)),60*(1+log(n))*sqrt(U))
                    T=max(1.,abs(z*z-a*a)/h**2)
                    if z>=.5:
                        test('one lag cosine count',max(hit.sum(axis=1)-2-9*np.sqrt(U/(z*c))),0.)
                        to=angles-np.angle(p)
                        G=r*X/z+(z*z-a*a)/(4*r*z*X)
                        test('hit equation',float(np.max(X[:,None]*abs(np.cos(to)-G[:,None])*hit)),U*h*h)
                    part=float(np.sum(w*hit))
                    mx[i]=max(mx[i],part)
                    test('compressed row experiment',part,26*sqrt(U)*(1+log(2*T*U)))
                    if a<1 and T<=2 and U<=2:
                        test('lower radius attenuation',part,50/max(1,d)**.01)
                    if z>=.5:
                        for edge in [.1,.25,.5]:
                            value=float(np.sum(w*hit*(X<edge)[:,None]))
                            test('last lag group',value,60*sqrt(U*edge))
                    if n==401 and z>=.5 and T<1.5 and U==1 and d>1.:
                        upper=lo<=n//2
                        test('intermediate group',float(np.sum(w*hit*(upper&(lo>d/2)&(lo<16*d))[:,None])),50.)
        print('polygon',n,'peak sampled row weights for smaller, equal, larger radius',*[round(v,6) for v in mx])

def derivs():
    for rho in [1.e-4,3.e-4,.001,.005,.02]:
        for sign in [-1,1]:
            z=sqrt(1+sign*rho**2)
            for frac in [-1.e-5,0.,1.e-5]:
                B=frac*rho**2
                for l in np.geomspace(.002,1.e5,400):
                    phi=l*rho/2
                    if phi>1.556:break
                    X=cos(phi)
                    H=z*X+B/X
                    if l<=.5 and sign>0:
                        test('forbidden short lags',H,1.+2*rho**2)
                        assert H>=1.+.25*rho*rho
                        continue
                    if H>=1. or l>.5 and l<16:continue
                    f=acos(H)
                    fp=(z-B/X**2)*sin(phi)/sin(f)
                    A=z*z-1+(4-2/X**2)*z*B+B*B/X**4
                    test('derivative identity',abs((fp*fp-1)*sin(f)**2-A),4.e-13)
                    if l<=.5:
                        test('short root at least',.3*rho,f)
                        test('short root upper',f,3*rho)
                        test('short slope lower',.05*l,fp)
                        test('short slope upper',fp,4*l)
                        for U in [1.e-8,1.e-6]:
                            cost=abs(acos(min(1,H+U*rho*rho))-f)
                            test('short inverse tolerance',cost,4*U*rho)
                    elif X>=.6 or abs(B)<=rho**2*X**4/10000:
                        test('long root at least',.4*phi,f)
                        test('long root upper',f,2*phi)
                        test('difference lower',.02/l,abs(f-phi)/rho)
                        test('difference upper',abs(f-phi)/rho,20/l)
                        test('slope gap lower',.04/l**2,abs(fp-1))
                        test('slope gap upper',abs(fp-1),50/l**2)
                        for U in [1.e-8,1.e-6]:
                            cost=abs(acos(min(1,H+U*rho*rho))-f)
                            test('long inverse tolerance',cost,12*U*rho/l)
    for d in [25,80,260,1000,3.e4,3.e5]:
        n=int(900*d)
        h=pi/n
        r=sqrt(1+.259*h**2)
        a=sqrt(1.-(d*h)**2)
        z=r/a
        step=h/2
        # Inverse graph of the short-lag transition, exact formula on a wider interval.
        x=np.linspace(0.,d**1.04,101)
        f=lambda v:np.arccos(np.cos(step*v)/z)/step
        l=f(x)
        curv=step/z*(1-z**-2)*np.cos(step*x)/(1-z**-2*np.cos(step*x)**2)**1.5
        test('inverse curvature lower',.0001*d**(-1.2),min(curv))
        test('inverse curvature upper',max(curv),40/d)
        dx=.017*d
        test('inverse curvature formula',max(abs((f(x+dx)+f(x-dx)-2*l)/dx**2-curv))*d,.001)
        for _ in range(40):
            x0=rng.uniform(0.,d)
            xx=np.arange(ceil(x0),ceil(x0+d**.25))
            yy=f(xx)
            tol=.035*d**(-.91)
            tri=d**.25*(d**.5*max(curv)+4*tol)
            if tri>=.5: continue
            # Correlate the rounding so every test set has a hit.
            offset=yy[0]%1
            k=np.rint(yy-offset)+offset
            j=abs(k-yy)<=tol
            test('collinear hits',np.linalg.matrix_rank(np.stack((xx[j],k[j],np.ones_like(xx[j])))),2)
            test('hits in one piece',sum(j),2+8*sqrt(tol/min(curv)))
    print('Short, long and transition root tests passed.')

def dyadic_sums():
    for d in [5.e2,4.e3,1.e5,1.e6,1.e8,1.e12]:
        for U in np.geomspace(1,d*d/100,14):
            # Numerical majorants including only the d and U dependent factors.
            q=2.**np.arange(0,ceil(np.log2(d/2)))
            t=np.where(q<sqrt(U),1+U/d,(1+(q*q+U)/d)*(1+U/q)/q)
            test('short sum',sum(t),20*sqrt(U)*(1+log(2*U)))
            m=16*d*2.**np.arange(0,ceil(np.log2(1.e5*d)))
            z=(1+d*d/m)*(1+U*m/d**2)/m
            test('long sum',sum(z),20*sqrt(U))
            test('tail group',1/d**2+U/d**2,2*sqrt(U))
        q=d**1.04*2.**np.arange(0,ceil(np.log2(1.e5*d)))
        y=(1+d*d/q)*(1+d**.09*q/d**2)/q
        test('small cost of long range',sum(y),30*d**(-.08))
    for b in [1.,2.,32.,1.e5,1.e10,1.e100]:
        T=2.**np.arange(0,1000)
        v=np.minimum(1.,2*b/np.sqrt(T))*T**.25*(1+np.log(2*T))
        test('sum of square roots',sum(v)**2,1.e6*b**1.25)
    for a in np.arange(0,800,10):
        T=2.**np.arange(a,a+200)
        test('dyadic tail',sum(T**(-.25)*(1+np.log(2*T))),1.e4*2.**(-a*.2))
    print('Dyadic lag and weight sums passed.')

def transfer_weights():
    # A small compressed interaction with both cosines and column shifts.
    for n in [17,33,65]:
        h=pi/n
        r=sqrt(1+.259*h*h)
        v=np.exp(1j*h*np.arange(2*n))*r
        W=np.arange(2*n)
        t=.3*(-1.)**W*np.sign(np.cos(W*h))
        K=(n-1)//2
        t[np.r_[K-1,K+1,-K+1,-K-1]]-=.3
        L=np.fft.ifft(t)
        G=L[(W[:,None]-W)%len(W)]
        for a in [.9,.99,1.,1.04]:
            for _ in range(12):
                xi=h*.5*np.exp(2j*pi*rng.random())
                p=v+xi
                d=abs(abs(p)**2-a*a)/h**2
                A=(p[:,None]*p.conj()[None,:]).real/(abs(p[:,None])*abs(p[None,:]))
                test('shared norm',la.norm(G,2),.6)
                for b in [.3,1.0,2.,11.]:
                    w=1/np.sqrt(1+d/(a*b)**2)
                    w0=1/np.sqrt(1+d)
                    test('change of tolerance',max(w/w0),max(1.,a*b))
                    for w1 in [w,w0]:
                        X=G*w1[:,None]*w1[None,:]
                        test('transverse compression',la.norm(X*A,2),la.norm(X,2))
                        test('change of norm',la.norm(X*A,2),.6*max(w1)**2)
            tmask=np.array([np.roll(v,-i) for i in range(2*n)])
            test('grid indexing',np.max(abs(tmask[0]-v)),2.e-10)
        # Mixing unrelated test matrices with a commuting weight.
        for _ in range(8):
            d=rng.uniform(-5,5,size=n)
            J=1+abs(d)
            A=np.diag(1/np.sqrt(J))
            Z=np.diag(d)+la.circulant(rng.normal(size=n))
            Z=(Z+Z.T)/2
            root=min(la.svdvals(A@Z@A))
            H=rng.normal(size=(n,n))
            H=(H+H.T)/2
            H*=.2*root/(1.e-14+la.norm(H,2))
            x=la.svdvals(A@(Z+H)@A)[-1]
            test('combined lower comparison',.79*root,x)
    print('Two polarizations and changes of weight passed.')

def triples():
    X,y,a=sy.symbols('X y a')
    f=(a*a-y*y)/(8*y*X)-2*X/y
    P=sy.cancel((8*y)**2*X**2*(1-f*f))
    Q=sy.cancel((8*y)**3*X**5*((1-f*f)*((1-X**2)*f.diff(X,2)-X*f.diff(X))+(1-X**2)*f*f.diff(X)**2))
    assert sy.expand(P+256*X**4-32*(a*a+y*y)*X**2+(a*a-y*y)**2)==0
    q=1024*(a*a-4)*X**6+64*(a*a+12)*(y*y-a*a)*X**4+(-48*y**4-32*y*y*a*a+80*a**4)*X**2+(y*y-a*a)**3
    assert sy.expand(Q-q)==0
    print('General radius eliminants checked algebraically.')
    for n in [29,65,113]:
        r,h,k,w=qlists(n)
        A,B,C=k[1],k[3],k[5]
        S=A[:,None]+B[None,:]
        for a in [.997,1.003]:
            high=0.
            for z in [0.,1.+1j,.123,2.1]:
                value=0.
                for i in np.array_split(C,12):
                    J=1+abs(abs(z+S+i[:,None,None])**2-a*a)/h**2
                    value+=np.sum(1/J)
                test('variable radius triple sample',value,100*n**(2.-.001))
                high=max(high,value/n**2)
            print('radius',a,'N',n,'peak sample triples/N^2',round(high,6))

def parameters():
    # All entries here are log10 bounds or scaled ratios.
    M=800
    for logn in [2.8e13,1.e14,1.e17,1.e25]:
        for m in [1,2,int(1.e-6*logn/M)]:
            # Separation threshold within the octave, attenuation in either direction.
            x=m*M
            test('room for all targets',log10(m)+8000*x+1-2*logn,-10.)
            test('upper to lower',log10(m)+135+2*x-4*x,-26.)
            test('lower to upper',135-.75*M,-26.)
            test('joint nonlinear cost',log10(m)+2+2*x-logn/10000.,-26.)
            test('finer mesh lower',log10(1.e-13)-2*logn-2*x,0.)
            assert log10(1.e-13)-2*logn-2*x>=-2.01*logn
            test('transverse shift',log10(5.e18)+2*x-logn,-26.)
            test('energy separation',170*log10(2)+12,8000*x)
    for q in np.linspace(5.e3,1.e6,40):
        test('triangle area scale',10-.25*q,-2.)
        test('hit collinearity power',16-.065*q,-.025*q)
        test('polynomial loss',6+log10(q)-.08*q,-.06*q)
        test('tail on narrow scale',15-.002*q,15-.001*q)
    print('Hierarchy, rounding, width and scale inequalities passed.')

if __name__=='__main__':
    sample_rows()
    derivs()
    dyadic_sums()
    transfer_weights()
    triples()
    parameters()
    for name,(n,r) in sorted(stats.items()):
        print('%-36s %5d  peak ratio %.6g'%(name,n,r))
    print('PASS')

