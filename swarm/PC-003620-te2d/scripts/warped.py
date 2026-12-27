"""Adapted from the supplied wg3-lower2d/scripts/warp.py.
Small tests of the estimates for the variable angular mesh.
None of the data here are proof inputs.  The slopes in the illustrations
are much larger than the sufficiently small slope in the theorem.
"""
import math
import numpy as np
import mpmath as mp
from scipy.linalg import eigvalsh, svdvals
from polygon_algebra import G_matrix
pi=np.pi
rng=np.random.default_rng(7789)
A=.3
kappa=.259

def reduction():
    top=0.; n=0; f=0
    # Lattice in width coordinates. Recover a short vector and complete
    # it to a reduced basis by the nearest integer algorithm.
    for h in (.1,.01,.001,.0001):
        for b in (.015,.05):
            gamma=h**(2-b)
            for angle in np.r_[0,pi/4,rng.uniform(0,pi,120)]:
                u=np.array([np.cos(angle),np.sin(angle)])
                v=np.array([-u[1],u[0]])
                for fac in (1.,.2,4.,5.):
                    w1=fac*h**(2+b); w2=h**(1.9999 if fac==4 else 1.6)
                    lattice=gamma*np.array([u/w1,v/w2])
                    r,s=lattice.T
                    for _ in range(50):
                        if r@r>s@s: r,s=s,r
                        m=np.rint((r@s)/(r@r))
                        if m==0: break
                        s=s-r*m
                    assert abs(r@s)<=.501*(r@r) and s@s>=r@r
                    t=np.array([-r[1],r[0]])/(r[0]*s[1]-r[1]*s[0])
                    ll=np.linalg.norm(t)
                    assert ll<=2/math.sqrt(3*(s@s))*(1+1e-10)
                    mm=np.rint(lattice.T@t)
                    assert (np.linalg.norm(lattice.T@t-mm)<1e-9 and mm@mm>=1)
                    if ll<=2:
                        f+=1
                        assert np.linalg.norm(mm)<=2.00001*gamma/min(w1,w2)
                        assert abs(v@mm)<=2.00001*gamma/w2
                        if fac==4 and h<=.0001 and 2*h**(.0001-b)<1:
                            assert np.linalg.norm(mm)<=h**(-2*b)
                    else:
                        n+=1
                        z=rng.uniform(-1e3,1e3,2)
                        B=np.array([r,s]).T
                        error=z-B@np.rint(np.linalg.solve(B,z))
                        top=max(top,np.linalg.norm(error))
                        assert np.linalg.norm(error)<1/math.sqrt(3)
    print('reduced basis, short dual cases and covering cases, max radius',f,n,top)

def dist(x):
    return (x+pi/2)%pi-pi/2
def shape(t,nu,centers,delta,d0):
    q=dist(np.array(t)[...,None]-centers)
    pos=np.argmin(abs(q),axis=-1)
    z=np.take_along_axis(q,pos[...,None],axis=-1)[...,0]
    x=np.minimum(abs(z),delta)
    def integral(x):
        b=np.minimum(x,d0)
        return b*(delta/d0)**nu+delta**nu*(np.maximum(x,d0)**(1-nu)-d0**(1-nu))/(1-nu)
    nu0=integral(delta)/delta-1
    a0=(delta/np.maximum(x,d0))**nu
    a=a0-2*nu0*np.sin(pi*x/delta)**2
    f=t+np.sign(z)*(integral(x)-x-nu0*(x-delta*np.sin(2*pi*x/delta)/(2*pi)))
    assert np.min(a)>=1-3*nu and nu0<=nu/(1-nu)+1e-12
    return f,a,a0
def profile(t,nu,centers,delta,d0):
    return np.maximum(1,(delta/np.maximum(d0,t))**nu)
def ref(mult,nearest,*par):
    l=mult
    for _ in range(60):
        r=min(1.,1/l)
        l=mult/profile(max(nearest,r),*par)
    return l,min(1.,1/l)
def M(y,z):
    # At label t, record the two coefficients of I and R.
    b=2*A/(y*y+A*A-z*z)
    return np.array([1-b*A,b*(y-z)])
def inverse(w):
    return np.array([w[0],-w[1]])
def flip(w):
    return np.roll(w,len(w)//2)
def multiply(w,u):
    return np.array([w[0]*u[0]+w[1]*flip(u[1]), w[0]*u[1]+w[1]*flip(u[0])])
def mat(w):
    return np.diag(w[0])+np.roll(np.diag(w[1]),len(w[0])//2,axis=1)
def norm(X):return svdvals(X)[0]

def factors():
    peak=np.zeros(8); gap={}; hit=0
    for N in (17,65,129):
        h=pi/N; t=np.arange(2*N)*h
        G,_=G_matrix(N)
        R=np.roll(np.eye(2*N),N,axis=1)
        J=G@R/A
        I=np.eye(2*N)
        P=(I+J)/2
        S=I-P
        for nu in (.0005,.01,.035):
            centers=np.array([0.,.45,1.26,2.,2.57])
            delta=.12; d0=.001
            par=(nu,centers,delta,d0)
            f,a,a0=shape(t,*par)
            for t0 in (.0,.003,.06,.35,.89):
                f0=shape(np.array(t0),*par)[0]
                D=abs(dist(centers-t0))
                r=abs(dist(t-t0))
                ar=profile(np.maximum(np.min(D),r),*par)
                idx=r>1e-10
                ratio=np.sin(f[idx]-f0)/np.sin(t[idx]-t0)
                peak[0]=max(peak[0],max(abs(np.log(ratio/ar[idx])))/nu)
                assert peak[0]<20
                for mult in (.03,.26,1.3,8.):
                    l,r0=ref(mult,min(D),*par)
                    ds=l*np.sin(t-t0)
                    d=mult*np.sin(f-f0)/a**2
                    ds[N:]=-ds[:N]; d[N:]=-d[:N]
                    b=profile(max(min(D),r0),*par)
                    assert abs(b*l/mult-1)<1e-10
                    # Discrete spectrum for a sample of small offsets.
                    if l*h<.08:
                        spec=eigvalsh(np.diag(d)+G)
                        margin=min(abs(spec+.16945))-.13045
                        gap[nu]=min(gap.get(nu,1.),margin)
                        if margin<=0: hit+=1
                        if nu<=.0005: assert min(abs(spec+.16945))>.13045-1e-10
                    for z in (-.039,-.21,-.2999):
                        us=M(ds,z); u=M(d,z)
                        w=multiply(u,inverse(us))
                        w[0]-=1
                        # Approximation by functions of the distance to
                        # individual centers. Compare the two row coefficients.
                        proxy=np.zeros_like(w)
                        for center,Dc in zip(centers,D):
                            lc=min(delta,Dc)
                            if lc<=d0:continue
                            s=abs(dist(t-center))
                            c=t-dist(t-center)
                            dc=l*np.sin(c-t0)
                            base=dc*b/profile(lc,*par)
                            y=(np.clip(s,d0,lc)/lc)**(2*nu)
                            proxy+=multiply(M(base*y,z)-M(base,z),inverse(M(dc,z)))
                        peak[1]=max(peak[1],abs(w-proxy).max()/math.sqrt(nu))
                        assert peak[1]<1e6
                        if N==17 or (t0==.003 and mult==1.3):
                            O=np.diag(d)+G-z*I; T=np.diag(ds)+G-z*I
                            V=np.diag(d)+A*R-z*I
                            U=mat(u); Us=mat(us); W=mat(w)+I
                            peak[2]=max(peak[2],norm((P+S@U)@V-O))
                            peak[3]=max(peak[3],norm(W@Us-U)/(1+norm(W)*norm(Us)))
                            peak[4]=max(peak[4],norm(J@W-W@J)/nu)
                            peak[5]=max(peak[5],norm(J@mat(proxy)-mat(proxy)@J)/nu)
                            peak[6]=max(peak[6],norm((P+S@U)@(P+S@mat(inverse(u)))-I))
                            diff=S@U@S-S@W@S@Us@S
                            peak[7]=max(peak[7],norm(diff-S@W@P@Us@S)/(1+norm(W)*norm(Us)))
    assert max(peak[2],peak[3],peak[7])<1e-5 and max(peak[4:6])<1e10
    print('angular factorization, minimum sampled distance to forbidden energies',gap)
    print('larger slope samples entering the forbidden interval',hit)
    print('max sine log error / slope, localization error / sqrt(slope), two identities (second relative),')
    print('commutator and localized commutator / slope, uncorrected compression error and relative identity')
    print(peak)
    ratios=[]
    for N in (33,65,129,257,513,1025):
        i=np.arange(N)
        for c in ((N-1)/2,N/3,2.02,.001):
            for r0 in (1.,3.,20.):
                s=r0+abs(i-c)
                v=abs(np.log(s[:,None]/s[None,:]))/np.maximum(1.,abs(i[:,None]-i[None,:]))
                b=s**(-.5)
                ratios.append(np.max(v@b/b))
    assert max(ratios)<100
    print('max logarithmic kernel weighted row sum',max(ratios))

def high_precision():
    mp.mp.dps=480
    N=10**200+1
    h=mp.pi/N; F=mp.mpf
    d0=h**F('.00004'); D=h**F('.00002')
    nu=F('.001')
    c=nu/(1-nu)*(1-(d0/D)**(1-nu))
    kap=F('.259')
    # Local mesh patch at a single direction. Extend by half turns.
    def shape1(t):
        x=abs(t)
        if x>D:return t,F(1)
        integ=min(x,d0)*(D/d0)**nu+D**nu*(max(d0,x)**(1-nu)-d0**(1-nu))/(1-nu)
        a=(D/max(x,d0))**nu-2*c*mp.sin(mp.pi*x/D)**2
        y=integ-c*(x-D*mp.sin(2*mp.pi*x/D)/(2*mp.pi))
        return mp.sign(t)*y,a
    # Local angular inverse, with a target close to a known node.
    def inv(u,t):
        for _ in range(6):
            y,a=shape1(t)
            t=t+(u-y)/a
        return t
    def xof(xi,t):
        if xi==0:return F(0)
        arg=mp.arg(xi)-mp.pi/2
        ft,a=shape1(t)
        arg=arg-mp.nint((arg-ft)/mp.pi)*mp.pi
        v=inv(arg,t)
        return abs(xi)/(h*shape1(v)[1])
    peaks=np.zeros(9)
    def energy(p):
        return (abs(p)**2-1)/(h*h)
    for t0 in (0,d0/3,d0,d0*3,D*.73,D,2*D):
        t=mp.nint(t0/h)*h
        f,a=shape1(t); e=mp.exp(1j*f); z=h*a
        def vertex(j):
            g,b=shape1(t+h*j)
            ang=g+F(rng.uniform(-1.,1.))*h**F('1.9999')
            radius=mp.sqrt(1+kap*(b*h)**2)+F(rng.uniform(-1.,1.))*(b*h)**2*F('1e-11')
            return radius*mp.exp(1j*ang),b
        vertices={j:vertex(j) for j in range(-31,32)}
        v,_=vertices[0]
        for j,(q,b) in vertices.items():
            peaks[0]=max(peaks[0],float(abs(mp.re(q/e)-1-(kap-j*j)*z*z/2)/z**2))
            peaks[1]=max(peaks[1],float(abs(mp.im(q/e)-j*z)/h**F('1.98')))
            tstar=t+h/3
            fs,B=shape1(tstar)
            x=F('.500001')
            xi=1j*mp.exp(1j*fs)*x*h*B
            real=energy(q+xi)/(b*b)
            ideal=kap+x*x+2*x*mp.sqrt(1+kap*h*h)/h*mp.sin(t+j*h-tstar)
            peaks[2]=max(peaks[2],float(abs(real-ideal)))
        for off in ('0','.0001','.15','-.25','.4999999','-.5000004'):
            off=F(off)
            xi=e*(h**2*F(rng.uniform(-60,60))+1j*z*off)
            p=v+xi
            x=xof(xi,t)
            peaks[3]=max(peaks[3],float(abs(x-abs(off))))
            for i,j in ((1,2),(-1,2),(-1,-2),(-7,4),(13,10),(-15,-12)):
                vi,ai=vertices[i]; vj,aj=vertices[j]
                vk,ak=vertices[i+j]; p2=p-vi-vj
                xi2=p2+vk
                x2=xof(xi2,t)
                peaks[4]=max(peaks[4],float(abs(x2-x)))
                sx=x if off>=0 else -x
                parts=energy(p)/a**2+energy(p2)/ak**2
                val=2*kap+2*(sx-i)*(sx-j)
                peaks[5]=max(peaks[5],float(abs(parts-val)))
                peaks[6]=max(peaks[6],float(F('.3')*ai*aj/(a*ak)*abs(i-j)/(N*abs(mp.sin((i-j)*h/2)))))
                peaks[7]=max(peaks[7],float(abs(xi2-xi)/h**F('1.98')))
                # Reversing the pair returns the same offset.
                peaks[8]=max(peaks[8],float(abs(xi-(xi2-vk-v+vj+vi))/h**2))
    assert peaks[0]<1e-9 and peaks[1]<1 and peaks[2]<1e-8 and peaks[3]<1e-9
    assert peaks[4]<1e-9 and peaks[5]<1e-5 and peaks[6]<.191 and peaks[7]<1 and peaks[8]<1e-10
    print('mesh patch N=10^200+1 with synthetic rounding errors')
    print('parallel and transverse error, energy model, first offset, change in x,')
    print('chord error, coefficient envelope, change in xi, reversal error')
    print(peaks)

def rows():
    mx=np.zeros(7)
    for N in (33,65,129,257):
        h=pi/N; L=np.log(N)
        t=h*np.arange(2*N)
        nu=.03
        centers=np.array([0.,.45,1.26,2.,2.57])
        d0=.006; delta=.12
        f,a,_=shape(t,nu,centers,delta,d0)
        v=(np.sqrt(1+kappa*(a*h)**2)+h**2*rng.uniform(-.02,.02,2*N))*np.exp(1j*(f+h**1.9999*rng.uniform(-1,1,2*N)))
        v[N:]=-v[:N]
        u=np.arange(2*N)[:,None]; l=np.arange(1,N,2)[None,:]
        q=v[:,None]+v[(u+l)%(2*N)]
        co=A/(N*np.sin(l*h/2))*a[:,None]*a[(u+l)%(2*N)]
        B=max(a)
        for p in [0.,.1,.5,1.,1.+.2j,1.3j,3.,v[1],v[5],.5*v[2]]:
            val=abs(abs(p-q)**2-1)/h**2
            for T in (1.,10.,N/2,4*N,N**2):
                z=co*(val<=T)
                mx[0]=max(mx[0],float(z.sum()/L**2/B**4/np.sqrt(T)))
                for k in range(1,int(np.log2(N))+1):
                    m=1<<k
                    J=(m/2<=l[0])&(l[0]<m)
                    mx[1]=max(mx[1],float(z[:,J].sum()/L/B**4/np.sqrt(T)))
            for R in (1.,10.,N):
                count=(co/(1+val)*(1+val>=R)).sum()
                mx[2]=max(mx[2],count*np.sqrt(R)/L**2/B**4)
            # Three-shift orientation perturbation. Use l=1 here.
            if N<=65:
                w=abs(abs(p+q[:,0,None,None]+q[None,:,0,None]+q[None,None,:,0])**2-1)/h**2
                mx[3]=max(mx[3],np.sum(1/(1+w))/N**1.99)
        # In the product use only unaltered locations plus a tangential error.
        if N<=129:
            v=np.sqrt(1+kappa*h*h)*np.exp(1j*(t+h**1.9999*rng.uniform(-1,1,2*N)))
            v[N:]=-v[:N]
            for l1,l2 in ((1,1),(1,3),(3,5)):
                q1=v+np.roll(v,-l1)
                q2=v+np.roll(v,-l2)
                u=q1[:,None]+q2[None,:]
                th=t[:,None]/2+t[None,:]/2+(l1+l2)*h/4
                phi=t[:,None]/2-t[None,:]/2+(l1-l2)*h/4
                ideal=4*np.cos(phi)*np.exp(1j*th)
                mx[4]=max(mx[4],np.max(abs(ideal-u)/h**1.9999))
                for a in (.01,.5,1.3,2.,3.,4.99):
                    ii=(abs(abs(a+u)**2-1)<N**.02*h*h)
                    if np.any(ii):
                        mx[5]=max(mx[5],np.max(abs(abs(a+ideal[ii])**2-1)/h**1.9999))
        # Weight comparison for changing fiber by one cell.
        beta=.001
        shift=h**(2-beta)*(1+1j)
        for p in (0.,1.,1.-1j,3.,1.-shift,10*N):
            J=lambda p:1+abs(abs(p)**2-1)/h**2
            mx[6]=max(mx[6],J(p)/J(p+shift)*h**beta)
    print('row sum ratios, one dyadic row, row tail, triple ratio,')
    print('two angle and hit errors, change of fiber')
    print(mx)
    assert max(mx)<100

def modifications():
    from strip_assembly import equal,test,stats
    from scipy.linalg import eigh
    for N in [17,33,81]:
        G,tm=G_matrix(N)
        J=np.arange(2*N)
        K=(N-1)//2
        h=pi/N
        F=np.exp(1j*h*J[:,None]*J)/np.sqrt(2*N)
        I=np.eye(2*N)
        R=np.roll(I,N,axis=1)
        P=(I+G@R/A)/2
        Q=I-P
        tm1=tm.copy()
        tm1[[K-1,K+1,-K-1,-K+1]]-=.30
        te1=(np.roll(tm1,1)+np.roll(tm1,-1))/2
        t=J*h
        centers=np.array([0,.24,1.,1.7])
        par=(.00001,centers,.08,.003)
        f,a,_=shape(t,*par)
        Fadj=F.conj().T
        for raw,gauge,u in [(tm1,0,.23),(te1,1,.22)]:
            Gv=(F*raw)@Fadj
            for target in [raw,np.where(raw<0,-A,A)]:
                v=np.roll(target,gauge)
                U=(F*v)@Fadj
                C=U-G
                test('finite rank',np.sum(abs(v-tm)>1.e-9),12)
                test('component weight',np.max(abs(C)),5/N)
                for q0 in [.0,.01,.17,.62]:
                    for mult in [.1,.5,1.7]:
                        ds,l0=ref(mult,min(abs(dist(centers-q0))),*par)
                        z0=shape(np.array(q0),*par)[0]
                        d=mult*np.sin(f-z0)/a**2
                        dstar=ds*np.sin(t-q0)
                        d[N:]=-d[:N]; dstar[N:]=-dstar[:N]
                        if h*ds<.09:
                            y=eigvalsh(U+np.diag(d))
                            test('negative sites',abs(np.sum(y<-.259)-(N-1)),0.)
                            test('warped sample edge',np.max(y[y<-.259])+.3,1.e-4)
                            test('warped positive edge',u-.259,np.min(y[y>-.259]))
                        for z in [-.2999,-.259,u-.259]:
                            def op(y):
                                V=np.diag(y-z)+A*R
                                Vi=np.linalg.inv(V)
                                m=mat(M(y,z))
                                B=P+Q@m+C@Vi
                                test('V inverse norm',norm(Vi),1/(A-abs(z)),1.e-8)
                                equal('modified identity',B@V,np.diag(y-z)+U)
                                mi=mat(inverse(M(y,z)))
                                test('M inverse',la_frob(m@mi-I),1.e-10*(1+norm(m)*norm(mi)))
                                return Vi,m,B
                            Vi,Md,B=op(d)
                            Vs,Ms,Bs=op(dstar)
                            W=Md@mat(inverse(M(dstar,z)))
                            H=P+Q@W
                            Jm=P+Q@Ms@mat(inverse(M(d,z)))
                            X=Q@W@P
                            err=X@(Ms-I)+C@(Vi-Vs)-Q@(W-I)@C@Vs
                            test('three errors',la_frob(B-H@Bs-err),1.e-9*(1+norm(H)*norm(Bs)+norm(Md)))
                            test('left inverse residual',la_frob(H@Jm-I-X+X@Ms@mat(inverse(M(d,z)))),1.e-9*(1+norm(H)*norm(Jm)+norm(Md)*norm(Ms)))
                            test('first rank term',norm(C@(Vi-Vs)),la_frob(C@(Vi-Vs)))
                            test('second rank term',norm((W-I)@C),la_frob((W-I)@C))
                            test('intertwining off-diagonal',norm(X),norm((2*P-I)@W-W@(2*P-I))/2)
            # The trial table with high values determined by smooth matching.
            for x in [.1,.34,.5]:
                q0=.812
                f0,a0,_=shape(np.array(q0),*par)
                vx=np.exp(1j*f)*np.sqrt(1+.259*(a*h)**2)
                xi=x*h*a0*1j*np.exp(1j*f0)
                d=(abs(vx+xi)**2-1)/(a*h)**2
                dstar=.259+x*x+2*x*np.sqrt(1+.259*h*h)/h*np.sin(t-q0)
                w=(1+abs(d))**(-.5)
                q=vx+xi
                raw_m=(F*tm1)@Fadj
                if gauge:
                    Us=raw_m*np.cos(np.angle(q[:,None])-np.angle(q))
                else:
                    Us=raw_m
                test('oriented perturbation',norm(Us-Gv),2*norm(raw_m)*np.max(abs(q/abs(q)-np.exp(1j*t))))
                C=Gv+np.diag(d)
                Cs=Gv+np.diag(dstar)
                lo=abs(dist(t-q0))<.78
                Q0=~lo
                def schur(D):
                    L=D[lo][:,lo]; H=D[Q0][:,Q0]; X=D[lo][:,Q0]
                    return L-X@np.linalg.inv(H)@X.conj().T,norm(np.linalg.inv(H))
                s1,c1=schur(C)
                s2,c2=schur(Cs)
                test('Schur estimate',norm(s1-s2),np.max(abs((d-dstar)[lo]))+norm(Gv)**2*(c1+c2))
                d0=d*a*a
                test('normalized diagonal',np.max(.98*(1+abs(d0))/(a*a*(1+abs(d)))),1.)
    for nm,(n,ratio) in sorted(stats.items()):
        print('%-32s %5d tests, maximum ratio %.7g'%(nm,n,ratio))
def la_frob(Y):
    return np.linalg.norm(Y,'fro')
def margins():
    mp.mp.dps=500
    b=mp.mpf('1e-400')
    nu=b*100000
    assert mp.sqrt(nu)<mp.mpf('1e-195')
    assert abs(nu*(mp.mpf('.00004')-mp.mpf('.00002'))/b-2)<mp.mpf('1e-200')
    for power in range(410,510,10):
        l=mp.mpf(10)**power
        z=l-mp.log(mp.pi)
        k=z*b
        assert 10000*mp.log(l)<k
        assert mp.mpf('.000001')*z>10000*k
        assert 400*k+mp.mpf('.00004')*z<mp.mpf('.00005')*z
        assert 20*k-400*k/4<-50*k
        assert mp.mpf('.00002')*z-20*k>3*mp.log(l)
        assert k-(mp.mpf('.001')/8)*l<-10*k
        assert mp.mpf('.01')*z>4000*k
        assert mp.mpf('.00010')*z+10*k<mp.mpf('.00011')*z
    # Quantitative endpoint margins and error powers.
    assert mp.mpf('1e12')*mp.mpf('1e-25')<mp.mpf('1e-8')
    tau=mp.mpf('1e-160')
    assert 1e15*tau<1e-130 and 1e50*tau<1e-100
    assert (1e9*1e11*1e-100)<1e-40
    print('Exponent and normalization tests passed.')
if __name__=='__main__':
    reduction()
    factors()
    high_precision()
    rows()
    modifications()
    margins()
    print('PASS')

