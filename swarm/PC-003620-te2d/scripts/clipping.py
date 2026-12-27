"""Small-size diagnostics for the same-phase correction. No floating point
or extrapolation from this program enters the proof. Normalized area.
"""
import math
import itertools
import numpy as np
from angular_test import data, circ

rng=np.random.default_rng(8768143)
pi=np.pi
tau=2*pi

def setup(n,scale=1.e-6):
    h=pi/n
    rad=math.sqrt(1+.259*h*h)
    unit=np.exp(1j*h*np.arange(2*n))
    z=unit*rad/(scale*h*h)
    v=np.rint(z.real)+1j*np.rint(z.imag)
    v[n:]=-v[:n]
    return unit,v,scale*h*h,h

def phases(n,style):
    if style=='fourth':
        t=1j**rng.integers(0,4,n)
    elif style=='iid':
        t=np.exp(1j*tau*rng.random(n))
    elif style=='coherent':
        t=np.exp(-1j*((n-1)//2+1)*np.arange(n)*pi/n)*1j
    else:
        t=np.ones(n)
    return np.r_[t,t.conj()]

def discrepancy(n,style):
    e,v,g,h=setup(n)
    t,w,*_=data(n)
    G=circ(w-t)
    k=(n-1)//2
    m=np.array([k-1,k+1,-k-1,-k+1])
    eta=phases(n,style)
    theta=tau*(rng.random(32)+1j*rng.random(32))
    # Reduce the phases on vertices first to keep the antipodal property.
    Z=eta[:,None]*np.exp(1j*(v[:,None]*theta.conj()).real)
    S=np.exp(1j*np.outer(m,h*np.arange(2*n)))@Z/math.sqrt(2*n)
    assert np.max(abs(S+S[::-1].conj()))<1.e-10
    i,j=np.triu_indices(2*n)
    use=(j-i!=n)
    i,j=i[use],j[use]
    D=G[0,0]+G[i,(j+n)%(2*n)]@(Z[i]*Z[j])
    residue=.5*G[0,n]*(Z*Z).sum(0)+(1-n)*G[0,0]
    R=residue-.15*(abs(S)**2).sum(0)
    err=max(abs(R-D))
    assert err<2.e-11 and max(abs(residue))<=1.2+1.e-13
    A=n**.4
    V=np.maximum(abs(S)**2-A,0).sum(0)
    capped=residue-.15*np.minimum(abs(S)**2,A).sum(0)
    assert max(abs(capped))<=3*A and max(abs(capped-R-.15*V))<1.e-10
    q=.8*n**.5 * (2*rng.random(len(theta))-1)
    eps=1.4*n**.5*h*h
    # Test scaling with a small slack, and at a tiny contrast by taking logs.
    f=min(.5,eps/(6*A*h*h))
    z=3*f*A*h*h/eps
    assert z<=.5+1.e-12
    Q=(1-z)*q+f*capped
    assert max(abs(Q-q))<=6*f*A and max(h*h*abs(Q))<=eps
    return err

def polycounts(parts,coeffs):
    # Return sparse Fourier coefficients of a product of angular sums.
    p={0j:1.}
    for z,w in zip(parts,coeffs):
        out={}
        for q,c in p.items():
            for x,b in zip(z,w):
                out[x+q]=out.get(x+q,0j)+b*c
        p=out
    return sum(abs(y)**2 for y in p.values())

def sixth():
    vals=[]
    for n in [9,13,29,61]:
        e,v,g,h=setup(n)
        norm=math.sqrt(2*n)
        for style in ['ones','iid','fourth']:
            c=phases(n,style)/norm
            val=polycounts([v]*3,[c]*3)
            assert 1.-1.e-9<val<100*n**.005
            vals.append(round(float(val),5))
    print('Normalized sixth moment for coherent, continuous, fourth-root phases',vals)
    # Two separated intervals. Check the orthogonality step, including
    # every admissible pair of endpoints of an equality of triples.
    n=961
    e,v,g,h=setup(n)
    for k in (4,8):
        P=144
        A=np.arange(P//k)
        B=np.arange(P-3,P)
        c=np.exp(1j*rng.random(len(v))*tau)
        center=np.mean(B)*h
        vals=((v*g)*np.exp(-1j*center)).real
        for i,j in itertools.combinations(A,2):
            err=abs(vals[i]-vals[j])
            assert err>=h*h*(P/(4*k))*(j-i)-2.e-6*h*h-1.e-14
        assert np.ptp(vals[B])<=len(B)**2*h*h
        diff=set((v[B,None]+v[B]).ravel())
        diff={x-y for x in diff for y in diff}
        matches=[abs(int(i-j)) for i in A for j in A if v[i]-v[j] in diff]
        assert max(matches)<=100*k*len(B)**2/P
        def mixed(I,J):
            return polycounts([v[I],v[J],v[J]],[c[I],c[J],c[J]])/(len(I)*len(J)**2)
        m=mixed(A,B)
        assert m<=math.sqrt(mixed(B,A)*mixed(B,B))+1.e-10
        blocks=[A[j:j+3] for j in range(0,len(A),3)]
        assert m<=3*max(mixed(I,B) for I in blocks)
        parts=np.array_split(B,len(B))
        assert m<=len(parts)**3*sum(mixed(A,J)*len(J)**2 for J in parts)/len(B)**2+1.e-12
        print('Separated arcs',len(A),len(B),'largest index difference',max(matches),
              'mixed integral',round(m,6))
    # Narrow and broad cases of the pointwise partition argument.
    for k in (8,1000):
        for l in range(80):
            x=(rng.normal(size=k)+1j*rng.normal(size=k))
            if l%2==1: x[2]*=1.e8
            M=max(abs(x))
            big=np.flatnonzero(abs(x)>=M/(2*k))
            if big[-1]-big[0]<2:
                assert abs(x.sum())<=4*M
            else:
                assert abs(x.sum())**6<=(2*k*k)**6*abs(x[big[0]])**2*abs(x[big[-1]])**4
    k=1000
    for zeta in [.1,1/15,.01,.001]:
        alpha=zeta/4
        s=math.ceil(1.e5/zeta)
        assert 4**6*k*(2/k)**(3+alpha)<.1
        assert 40*math.log2(k)+10-alpha*s/2<-10
        # Recurrence is tested at the smallest induction scale by its
        # exponent and for the first several steps with exact large integers.
        s0=10
        P=2**(2**(s0+10))
        b=P//k**4
        for i in range(s0):
            assert b*2**(2**i)*10**7<=P
            b=(100*k*b*b+P-1)>>(2**(s0+10))
        a=1/3+zeta
        assert (alpha-a+1/3)/2+zeta/100<-.35*zeta
        assert (alpha-2*a+2/3+zeta/2)/2+zeta/100<-.6*zeta
        assert 1/3-a<-.99*zeta and .5-a>.06
    print('Sixth moment partition and exponent tests passed.')

def counts():
    # Compression by the high radial weight and by transverse rectangles.
    for n in (17,53,101):
        unit,v,g,h=setup(n)
        v=v*g
        q=(v[:,None]-v).ravel()
        pts=np.r_[0,1.e-12, v[:8], unit[:8],
                   (rng.normal(size=24)+1j*rng.normal(size=24))*1.2]
        worst=0
        for p in pts:
            J=1+abs(abs(p-q)**2-1)/(h*h)
            worst=max(worst,(1/J).sum()/(2*n))
            for T in [1.,1.5,4.,10.,n*n]:
                cnt=np.sum(J<=T)/(2*n)
                assert cnt<=1000*math.sqrt(T)
                assert (1/J[J>=T]).sum()/(2*n)<=2000/math.sqrt(T)
        print('N',n,'largest pair row with weight 1/J',round(worst,6))
        r0=n**(-1/3)
        r1=r0*r0
        rho=.55
        T=1.7
        for phi in [.0,.27,.38,.5]:
            sine=abs((unit*np.exp(-1j*phi)).imag)
            near=sine<=rho
            assert np.sum(near)<=5*n*rho
            for p in unit[:11]:
                z=p-v[near]
                lens=np.delete(abs(z),np.argmin(abs(z)))
                assert sum(1/np.sqrt(lens))<=20*n*math.sqrt(rho)
                hit=abs(abs(z[:,None]+v[near])**2-1)<=T*h*h
                assert hit.sum()/(2*n)<=100*(rho+math.sqrt(T*rho))
                for ai,zi in enumerate(z):
                    if abs(zi)>1.e-14:
                        assert hit[ai].sum()<=2+7*math.sqrt(T/abs(zi))
            a=np.exp(1j*(phi+.05))
            y=v[~near]*a.conjugate()
            Y=y.real
            for r in [r1,r0/2,r0]:
                hit=abs(Y[:,None]-Y)<=r*r
                assert hit.sum(1).max()<=100*(1+n*r*r/rho)
            m=len(y)
            # With |v_i+v_j-v_k-v_l|<=2r and normal component <=r^2
            # enumerate all candidates. Test the estimate used before l.
            u=y[:,None,None]+y[None,:,None]-y
            w=abs(abs(u)-1)<=2*r1+.001
            sep=abs((y[:,None]*y.conj()).imag)/abs(y[:,None]*y)
            assert np.max(w.sum(2)/(1+n*r1/(sep+1/n)))<100
            assert np.max((1/(sep+1/n)).sum(1))<=20*n*math.log(n)
            t=np.sort(Y)
            b=u[w].real
            lcount=(np.searchsorted(t,b+r1*r1,side='right')-np.searchsorted(t,b-r1*r1))
            assert max(lcount)<=100*(1+n*r1*r1/rho)
            assert sum(lcount)/(4*n*n)<=1.e5*(1+n*r1*math.log(n))
        # The cosine-distance lower bound in the same estimate.
        beta=rng.uniform(0,pi/2,10000)
        b=rng.uniform(-pi,pi,len(beta))
        assert np.min(abs(np.cos(b)-np.cos(beta))-np.sin(beta)*abs(abs(b)-beta)/pi)>-1.e-12
    print('Near rows, transverse projections and quadruple counts passed.')


def torus():
    # This finite torus uses coarser rounding to make fast transforms feasible.
    n=17
    h=pi/n
    side=1024
    e,v,g,h=setup(n,(1/94)/(h*h))
    f=np.fft.fftfreq(side)*side
    grid=f[:,None]+1j*f
    def wave(p,x):
        z=np.zeros((side,side),complex)
        np.add.at(z,(p.real.astype(int)%side,p.imag.astype(int)%side),x)
        return np.fft.ifft2(z,norm='forward')
    def coeff(a):
        return np.fft.fft2(a,norm='forward')
    def total(a):
        return np.mean(abs(a)**2)
    rho=.55
    trans=abs(e.imag)>rho
    T=1.3
    shell=abs(abs(g*grid)**2-1)<=T*h*h
    r=.22
    arc=np.angle(grid)
    p=grid[shell & (arc>=0) & (arc<r)]
    q=grid[shell & (arc>=2*r) & (arc<3*r)]
    x=wave(p,np.exp(1j*rng.random(len(p)))/math.sqrt(len(p)))
    y=wave(q,np.exp(1j*rng.random(len(q)))/math.sqrt(len(q)))
    assert max(abs(total(a)-1) for a in [x,y])<1.e-12
    xy=x*y.conj()
    dif=p[:,None]-q
    det=abs((p[:,None]*q.conj()).imag)*(g*g)
    assert np.min(det)>=r/3
    mult=np.unique(dif,return_counts=True)[1].max()
    assert total(xy)<=mult and mult<100*T*T/r*(h*h/g)**2
    support=(abs(g*grid.real)<=20*r*r)&(abs(g*grid.imag)<=8*r)
    assert np.sum(abs(coeff(xy)[~support])**2)<1.e-20
    for style in ('coherent','fourth','iid'):
        c=phases(n,style)*e**((n-1)//2+1)/math.sqrt(2*n)
        S=wave(v,c)
        St=wave(v[trans],c[trans])
        threshold=n**.4
        def tail(S,A):
            t=abs(S)**2
            B=t*(t>A)
            assert total(B)<=np.mean(t**3)/A
            assert np.mean(B)<=np.mean(t**3)/A**2
            assert np.all(B<=t*t/A+1.e-14)
            return B
        V=tail(S,threshold)
        Vt=tail(St,threshold/4)
        assert np.max(V-4*abs(S-St)**2-4*Vt)<1.e-10
        assert abs(np.mean(V*xy))<=np.sqrt(total(V)*total(xy))
        cv=coeff(Vt)
        l2=np.sqrt(np.sum(abs(cv[support])**2))
        b=np.fft.ifft2(cv*support,norm='forward')/l2
        assert abs(total(b)-1)<1.e-12
        assert abs(np.mean(Vt*b.conj())-l2)<1.e-12
        assert l2*l2<=np.mean(Vt)*total(St*b)+1.e-12
        z=g*v[trans].real
        mass=np.sum(abs(z[:,None]-z)<=40*r*r)/(2*n)
        assert total(St*b)<=mass+1.e-11
        assert abs(np.mean(Vt*xy))<=l2*np.sqrt(mult)
        assert np.mean(Vt*abs(x)**2)<=4/threshold*total(St*St*x)+1.e-12
        # On the high block and full matrix check the positive comparison.
        pts=np.r_[v[:8],np.arange(6),2*v[8:11]]
        diff=pts[:,None]-pts
        s=1/np.sqrt(1+abs(abs(pts*g)**2-1)/(h*h))
        def compress(a):
            return coeff(a)[diff.real.astype(int),diff.imag.astype(int)]*np.outer(s,s)
        four=compress(abs(S)**4)
        two=compress(abs(S)**2)
        res=compress(V)
        assert min(np.linalg.eigvalsh(two-res))>-1.e-11
        assert min(np.linalg.eigvalsh(four/threshold-res))>-1.e-11
        assert min(np.linalg.eigvalsh(res))>-1.e-11
        print('Finite torus',style,'pair multiplicity',mult,'restricted norm %.5f'%l2,
              'weighted fourth power %.5f'%np.linalg.norm(four,2))

def momentblocks():
    # Small cyclic base. Shifts/adjoints for two antipodal choices for
    # each angular direction. Test the block splitting, count, and power.
    n=8
    p=29
    v=np.array([2,3,4,9,10,12,11,1])
    shifts=np.roll
    W=1/np.sqrt(1+abs((np.minimum(np.arange(p),p-np.arange(p))/9.)**2-1)*13.)
    lamb=np.exp(1j*tau*rng.random(n))
    I=np.eye(p)
    def leg(j,sign,side):
        return lamb[j]**(side*sign)*shifts(I,int(side*sign*v[j]),axis=0)
    maxcol=maxop=0.
    for signs in [(1,1,-1,-1),(-1,1,1,-1)]:
        groups=[(2*j,2*j+1) for j in range(4)]
        base=np.empty((2,2,2,2,p,p),complex)
        for ind in itertools.product(range(2),repeat=4):
            T=I
            for a,i in enumerate(ind):
                T=leg(groups[a][i],signs[a],1 if a<2 else -1)@T
            base[ind]=T*W[:,None]*W
        for bit in range(16):
            u=[j for j in range(4) if bit&(1<<j)]
            vlist=[j for j in range(4) if not bit&(1<<j)]
            block=base.transpose(u+[4]+vlist+[5]).reshape(2**len(u)*p,-1)
            ca=[]
            for labels,sg in [(u,1),(vlist,-1)]:
                col=[]
                count=np.zeros(p)
                for inds in itertools.product(range(2),repeat=len(labels)):
                    T=I
                    for a,i in zip(labels,inds):
                        T=leg(groups[a][i],signs[a],sg*(1 if a<2 else -1))@T
                    col.append(W[:,None]*T)
                    count+=abs(T.T)@(W**2)
                col=np.concatenate(col)
                ca.append(col)
                assert abs(np.linalg.norm(col,2)**2-max(count))<1.e-10
                maxcol=max(maxcol,max(count))
            assert np.max(abs(ca[0]@ca[1].conj().T-block))<1.e-12
            a=np.linalg.norm(block,2)
            assert a<=np.linalg.norm(ca[0],2)*np.linalg.norm(ca[1],2)+1.e-12
            maxop=max(maxop,a)
    # Degree-four identity from labeling each distinct index.
    labels=np.array(list(itertools.product(range(4),repeat=n)))
    a=rng.normal(size=n)+1j*rng.normal(size=n)
    direct=sum(a[i]*a[j]*(a[k]*a[l]).conj() for i,j,k,l in itertools.permutations(range(n),4))
    col=[(labels==t)@a for t in range(4)]
    prob=4**4*np.mean(col[0]*col[1]*np.conj(col[2]*col[3]))
    assert abs(prob-direct)<1.e-8
    print('Random-phase block tests, peak squared column norm %.5f, peak split norm %.5f'%(maxcol,maxop))

if __name__=='__main__':
    err=max(discrepancy(n,s) for n in (9,13,29,45,61) for s in ('ones','iid','fourth','coherent'))
    print('Maximum difference in the angular correction identity %.4g'%err)
    sixth()
    counts()
    torus()
    momentblocks()

