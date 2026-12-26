"""Checks of mixed scalar/tensor carrier terms for the logarithmic refinement."""
from mixed_pilot import np,norm,eye,U,Z,zz,proj,carriers,C4,count,lin,design,add,product
rng=np.random.default_rng(89368)
def R(p):
    m=proj(p)
    return m-(eye-m)/(p@p-1.)
def quad(n,p):
    e=n/norm(n)
    t=e@p
    A=np.outer(e,p)+np.outer(p,e)
    P=np.outer(e,e)
    return np.outer(p,p)-2*t*A+(4*t*t-p@p)*P-(eye-P)
def first(n,p):
    e=n/norm(n)
    f=p-(p@e)*e
    return np.outer(e,f)+np.outer(f,e)
def algebra():
    assert norm(lin(eye)-11*eye)<1.e-9
    assert norm(C4-C4[0,0]*eye)<1.e-9
    assert count==734
    assert all(tuple(np.add(p,q)) not in carriers for p in carriers for q in carriers)
    mx=0.;worst=0.
    for j in range(500):
        k=10**rng.uniform(1.,3.)
        p=rng.normal(size=3)
        p*=k**rng.uniform(-.5,1.)/(3*norm(p))
        e=rng.choice(list(carriers))
        w=k*norm(e)
        L=proj(e)+first(e,p)/w+quad(e,p)/w**2
        err=norm(R(k*e+p)-L)*w**3/(1+norm(p))**3
        worst=max(worst,err)
        S=sum(c**2*quad(np.array(n),p)/norm(n)**2 for n,c in carriers.items())
        pred=3*np.outer(p,p)-(p@p+10)*eye
        mx=max(mx,norm(S-pred)/(1+p@p))
    print('moments order 2,4',lin(eye)[0,0],C4[0,0],'Taylor ratio',worst,'isotropy error',mx)
    assert worst<50 and mx<1.e-11
def quadphase():
    p=np.array([.3,-.61,.19])
    # fixed tiny test profiles for stable cancellation
    for k in (8,16,32,128):
        Q,W,B,S,M=design(.04,k,.2)
        u=.04*.2
        exact={}
        first_order={}
        for n,c in carriers.items():
            h=k*np.array(n)
            for q,m in M.items():
                a=np.array(q)-h
                if norm(a)>5:continue
                # first right tensor carrier, then first right scalar
                x=-h
                v1=u*R(p+q)@m
                v2=m@R(p+x)*u
                y1=u*first(np.array(n),p+a)@m/k
                y2=-m@first(np.array(n),p)*u/k
                add(exact,a,v1+v2)
                add(first_order,a,y1+y2)
        # independent target f_ij*(d/dx_j) plus d_j(f_ij)
        from maxwell_pilot import data
        a=data(.04**2,0)[0]
        target={}
        for i,j in product(range(3),repeat=2):
            if i==j:continue
            for q,aa in a[i].items():
                for z,bb in a[j].items():
                    f=aa*(1j*z[j]*bb)
                    d=1j*f*((z[j]+p[j])*np.outer(eye[i],eye[j])-p[j]*np.outer(eye[j],eye[i]))
                    add(target,np.add(z,q),d)
        err=max(norm(first_order[q]-target[q]) for q in first_order)/.04**4
        er=max(norm(exact[q]-target[q]) for q in exact)/.04**4
        print('carrier k',k,'phase formula %.6g scaled Taylor discrepancy %.6g'%(err,er))
        assert err<1.e-10 and er<10/k
def strings():
    # Zero net carrier, high partial sums only. Against direct shifted products.
    G=np.diag([.1,-.2,.3])+np.full((3,3),.12)
    p=np.array([.6,-.1,.35])
    for k in (16,36,72):
        Z1=np.zeros((3,3))
        Z2=np.zeros((3,3))
        for n,c in carriers.items():
            v=R(p+k*np.array(n))
            Z1+=c*c*v@G@v
        for u,v,w in product(carriers,repeat=3):
            y=tuple(-(np.array(u)+v+w))
            z=tuple(np.array(u)+v)
            if y in carriers and z!=zz:
                A=R(p+k*np.array(u))
                B=R(p+k*np.array(z))
                C=R(p-k*np.array(y))
                Z2+=np.prod([carriers[q] for q in (u,v,w,y)])*C@B@A
        error1=norm(Z1-lin(G));error2=norm(Z2-C4)
        print('k',k,'slow middle error %.5g fourth error %.5g'%(error1,error2))
        assert error1<100/k and error2<1000/k
        for _ in range(200):
            x=rng.normal(size=3)
            x*=rng.uniform(.125,.25)*k/norm(x)
            for j in range(6):
                x+=k*rng.choice(list(carriers))+rng.normal(size=3)*k/1.e4
                assert norm(x)>k/10
def expcheck():
    for h in [100000,150000,1000000]:
        logu=-h/4
        b=620+3*np.log(h)-h/2
        assert b<=1.96*logu
        assert 80*np.log(10)+4.1*logu<-300-h
        assert np.log(1.e10*h)+10*np.log(10)<-.8*logu
        assert (1.96*2-1.8)>2.1
    print('large parameter inequalities PASS')
def dilution():
    # variable outside scalar multiplier can be factored in fast cell response
    for x in range(20):
        C=rng.normal(size=(8,8));C=(C+C.T)*.01
        P0=np.diag([0,0,0,1,1,0,1,0])
        a=1.04
        V=.97
        D=V*(a*np.eye(8)+C)
        h=np.linalg.solve(a*np.eye(8)+P0@C,a*np.eye(8))
        bare=np.linalg.solve(a*np.eye(8)+P0@(D-a*np.eye(8)),a*np.eye(8))
        assert norm(h[:,:3]-bare[:,:3])<1.e-12
    print('mixture scale factor PASS')
if __name__=='__main__':
    algebra();quadphase();strings();expcheck();dilution()
    print('PASS')
