"""Tests for a shorter period using the negative-cut integral. Floating point only."""
from period_tuning import Spectrum, grid, np, pi
from tilt import tilted
from math import log, exp, sqrt

def quadrature(s):
    # Map y in (0,infty) by tan(pi x/2).
    x,w=np.polynomial.legendre.leggauss(256)
    y=np.tan(.25*pi*(1+x))
    t=y[:,None]**2
    k=np.exp(np.sum(np.log((t+s.z)/np.sqrt((t+s.a)*(t+s.b))),axis=1))
    return (.5*w*(1+y*y)*k)@(1/(t+s.z))


def grid_test(n,r,err,case,rng):
    a,b=grid(n,r)
    if case==0:
        a+=err*rng.uniform(-1,1,n)/n
        b+=err*rng.uniform(-1,1,n)/n
    else:
        a+=err*(-1.)**(np.arange(n)+case)/n
        b+=err*(-1.)**(np.arange(n)+case//2)/n
    s=Spectrum(a,b)
    J,Jinv=s.get_jac()
    j=np.arange(1,n+1)
    short=r==.79
    alpha=1/(j+.5) if short else 1/np.maximum(j,100.)
    row=s.M@alpha/(n*alpha)
    assert min(s.M.sum(axis=1)/n)>(2.02 if short else 1.)
    if short:
        assert min(row)>.62 and row[0]>2.02
        if n>=100:assert min(row[99:])>1.87
        assert np.min(s.z-s.a)*n>=.14
    else:
        assert min(row)>.75
    assert min(np.minimum(s.Ka,s.Kb)*j)>(.19 if short else .20)
    assert Jinv.min()>-1.e-12
    close=np.max(abs(J@Jinv-s.I))
    assert close<1.e-10
    m=2*sum(s.m-s.z)
    assert 0.<m<=(1.2 if short else 4.)*(1+log(n))/n
    x=np.sqrt(a)
    y=np.sqrt(b)
    ell=1/np.sqrt(n*j)
    assert max((y-x)/ell)<(.55 if short else .66)
    if n>1:assert min((x[1:]-y[:-1])/ell[:-1])>(.093 if short else .055)
    integral=quadrature(s)
    B1=s.B.sum(axis=1)
    er=max(abs(1.-integral/B1))
    assert er<1.e-10
    br=max(B1*np.sqrt(s.z)/(1.+.5*m/s.z))
    assert br<1.
    weighted=max(B1/(s.M@alpha))
    if short and n>=1200:assert weighted<.6
    p=np.linalg.norm(Jinv,np.inf)
    assert p<( .6/.19 if short else 1.5/.2)
    mv=0.
    if n<=80:
        for theta in (-1.2,0.,1.2):
            z,v,T,C,dz,logZ=tilted(s,n*theta)
            mv=max(mv,4*n*sum(dz))
            assert max(v)<(9/14 if short else .72)
            assert max(T.sum(axis=1))<(.717*5/7 if short else .77)
            assert 4*n*sum(dz)<(.85 if short else 2.5)
    return [er,br,min(row),weighted,p,mv]


def constants():
    print('Grid constant tests')
    assert .78/(4*1.005)>.19 and .874/(4*1.001)>.20
    assert .78*(1-4/sqrt(40))/2>.14
    assert sum(.4/((k+.4)*(k+.6)) for k in range(25))>2.02
    assert 1/(.34*1.13)<2.61 and 4/(1.34*2.13)<1.41
    for j in range(2,200):
        c=.8*(2.61/(j-.5)+1.41*sum(1/((i+.5)*(j-i)) for i in range(1,j-1)))
        d=.8*(2.61/(j-.5)+2.82*(1+log(j))/j)
        assert c<=d and c<1.4
        if j>=7:assert d<1.4
        if j>=100:assert d<.15
    assert .248/(.438*.562)>1.
    assert 1/(.124*.999)<8.15 and 4/(1.124*1.999)<1.8
    assert .876*(3.6*(1+log(100))/100+6.35/99)<.24
    for b,c,r,t,l,u in [(.79,.005,.80,.093,.55,1.2),(.875,.0005,.876,.055,.66,4.)]:
        height=2*t/(.5*l*(.5*l+t))
        print('r',r,'width, adjacent, flux,min coefficient, m',sqrt(1+c)-sqrt(1-b-c),
              (1-r)/(sqrt(1+c)+sqrt(2-b+c)),height,4*l/height)
        assert sqrt(1+c)-sqrt(1-b-c)<l
        assert (1-r)/(sqrt(1+c)+sqrt(2-b+c))>t
        assert 4*l/height<u
        ds=range(1,6)
        influence=sum(2*(d-sqrt(d*d-r*r))/(d+sqrt(d*d-r*r)) for d in ds)+.5*r*r/((5+.5)*(1-(r/6)**2))
        v=1/(2-(r/(2-r))**2)
        k=.5*(1+sqrt(1-r*r))
        T=influence*(1-k*(1-v))
        print('influence, v, pairing, T and n*Var bound',influence,v,k,T,r*r*v/(1-T))
        if r==.8:
            assert influence<.717 and v<=9/14+1.e-12 and k>.79999
            assert r*r*(9/14)/(1-.717*(5/7))<.85
        else:
            assert influence<.97 and v<.72 and k>.74
            assert .97*(1-.74*.28)<.77
    assert .6*pi/.19<10 and 1.5*pi/.2<25
    print('Weighted B1 estimates')
    for x0,c in [(log(1200),1.2),(50.,4.)]:
        for x in np.linspace(x0,500,4000):
            if c==1.2:
                d=np.array([1,2,100,exp(x)])
                s=d-.655
                q=(d+.5)*np.exp(-x/2)/np.sqrt(s)*(1+c*(1+x)/(2*s))
                assert q[0]<1.12 and max(q[1:3])<.31 and q[3]<1.01
            else:
                d=np.array([1,100,exp(x)])
                s=d-.876
                q=np.maximum(d,100)*np.exp(-x/2)/np.sqrt(s)*(1+c*(1+x)/(2*s))
                assert max(q)<1.1
            if x==x0:print('log n',x,'values',q)
    for n in [2,4,7,14,20]:
        l=np.maximum(0.,np.arange(n+1)-.005)
        u=np.r_[np.arange(n)+.215,np.inf]
        distance=n
        for i in range(n+1):
            for j in range(n+1):
                for k in range(n+1):
                    distance=min(distance,max(l[i]+l[j]+l[k]-n+.185,n-.185-u[i]-u[j]-u[k]))
        print('n=%d gap radius/h=%.9g'%(n,distance))
        assert distance>=.17-1.e-12
    ratios=[]
    for L in np.linspace(log(4.),500,4000):
        x=log(225*L/4)+2*L
        up=log(226*L/4)+2*L
        lam=1-exp(-x)*(.185+3*1.2*(1+x))
        B=.322+3.31*.04/8/sqrt(225*L)
        fail=exp(log(20100)+1.25*up-.322**2*225*L/1.7)
        ratios.append([.97/lam,3*B/lam,fail,.001*226*1.5/.34])
    print('worst center,contrast,failure,width ratios',np.max(ratios,axis=0))
    assert np.max(ratios)<1
    assert 2*(.8**2+1.005**2)<3.31
    assert .322**2*225/1.7>1.25*(2+1/log(4))


if __name__=='__main__':
    constants()
    rng=np.random.default_rng(45923)
    print('small grids: quadrature error, B1/envelope, min weighted M, max B1/M-weight, right inverse norm, n Var (n<=80)')
    for r,err in ((.79,.005),(.875,.0005)):
        for n in [1,4,10,30,80,164,240]+([1200] if r==.79 else []):
            values=np.array([grid_test(n,r,err,case,rng) for case in range(4 if n<300 else 1)])
            values[:,2]*=-1.
            row=values.max(axis=0)
            row[2]*=-1.
            print('r0=%5.3f n=%4d '%(r,n)+' '.join('%.7g'%a for a in row))
