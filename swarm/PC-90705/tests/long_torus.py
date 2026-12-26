"""Finite checks for exchange of cuts, dominance, heat traces and momenta."""
from spin import *
from itertools import product
from math import pi
from fk import components, potts
from scipy.linalg import eigh

rng=np.random.default_rng(90402)

def swap():
    print("Parity switch. J, even/odd difference divided by sum, product bound")
    for J in [1,2,3,4,9]:
        # Random positive intervening sums, coupled restrictions on the exteriors.
        K=.2+rng.random((J,4,4))
        R=(K[:,:,None,:,None]*K[:,None,:,None,:])/(K[:,:,None,None,:]*K[:,None,:,:,None])
        C=R.max()
        rho=(C-1)/(C+1)
        ids=np.array(list(product([0,1],repeat=J)))
        weights=np.zeros(len(ids))
        for _ in range(150):
            U=rng.integers(0,4,size=(J,2))
            V=rng.integers(0,4,size=(J,2))
            E=rng.random()**3
            p=np.ones(len(ids))
            for j in range(J):
                p*=K[j,U[j,0],V[j,ids[:,j]]]*K[j,U[j,1],V[j,1-ids[:,j]]]
            weights+=E*p
        d=abs(weights@((-1.)**ids.sum(axis=1)))/weights.sum()
        assert d<=rho**J+1e-12
        print(f'{J:2d}  {d:.9g} <= {rho**J:.9g}')
    # Exponential moment of the number of successes with arbitrary history
    for j in range(8):
        p=.14+.6*rng.random((2**j,))
        if j==0: w=np.ones(1)
        w=np.column_stack([w*(1-p),w*p*rho]).ravel()
        assert w.sum() <= (1-.14*(1-rho))**(j+1)+1e-12

def dominance():
    # Period 4x4. Test single-edge conditionals involving the topology factor.
    n=m=4
    V=[(i,j) for i,j in product(range(4),repeat=2) if (i+j)%2==0]
    edges=[]
    for i,j in product(range(4),repeat=2):
        faces=[((i+x)%4,(j+y)%4) for x,y in [(0,0),(-1,0),(-1,-1),(0,-1)]]
        edges.append([f for f in faces if f in V])
    def genus(flags):
        # H_1 has rank 2 iff a single component contains two independent periods.
        adj={v:[] for v in V}
        for f,(a,b) in zip(flags,edges):
            if f:
                adj[a].append(b)
                adj[b].append(a)
        loc={}
        for v in V:
            if v in loc: continue
            loc[v]=(0,0)
            todo=[v]
            first=None
            while todo:
                a=todo.pop()
                for b in adj[a]:
                    p=tuple(loc[a][i]+(b[i]-a[i]+2)%4-2 for i in range(2))
                    if b not in loc:
                        loc[b]=p
                        todo.append(b)
                    elif p!=loc[b]:
                        w=(p[0]-loc[b][0],p[1]-loc[b][1])
                        if first is not None and w[0]*first[1]!=w[1]*first[0]: return 1
                        first=w
        return 0
    num=0
    for _ in range(500):
        a=rng.integers(0,2,size=len(edges))
        b=np.maximum(a,rng.integers(0,2,size=len(edges)))
        i=rng.integers(len(edges))
        def ratio(x,t):
            x=x.copy()
            x[i]=0
            g=genus(x)
            k=components(V,[e for j,e in enumerate(edges) if x[j]])
            x[i]=1
            h=genus(x)
            l=components(V,[e for j,e in enumerate(edges) if x[j]])
            assert g<=h
            return 2*4.**(l-k+t*(g-h))
        x=ratio(a,1)
        y=ratio(b,0)
        assert x<=y
        num+=int(x<ratio(a,0))
    print(f'500 conditional comparisons, strict topology change {num}')

def trace():
    print("FK and loop estimates on long cylinders")
    for n in [4,6,8]:
        p=potts(n)
        u=np.linalg.eigvalsh(p@p.T)/(2.**n)
        t=np.linalg.eigvalsh(T(n)*2.**n)
        assert abs(u[-1]/t[-1]**2-1)<1e-10
        u/=u[-1]
        t/=t[-1]
        for a in [1,2,3,4,5]:
            m=a*n
            F0=np.sum(u**(m//2))
            F1=np.sum(u**m)
            z=np.sum(t**m)
            assert F0>=z-1e-10 and F0<=4*z+1e-10
            assert 1-1e-10<=F0<=F0**2/F1+1e-10
            assert 1-1e-10<=z<=z**2/np.sum(t**(2*m))+1e-10
            print(f'{n}x{m:2d}   FK-1 {F0-1:.6e}   FK ratio-1 {F0**2/F1-1:.6e}   loop-1 {z-1:.6e}')
        # In the scaling limit momentum is constrained to the light cone.
        # Finite sizes are diagnostic, not assumed to satisfy the exact cone.
        g=marshall(n)
        h=H(n).toarray()*g[:,None]*g[None,:]
        L=T(n,0)
        row=T(n)
        # Simultaneously diagonalize by a generic Hermitian linear combination.
        _,v=eigh(h+.025*row+.187*(L+L.T)+.13j*(L-L.T))
        e=(v.conj().T@h@v).diagonal().real
        d=(v.conj().T@row@v).diagonal().real
        z=(v.conj().T@L@v).diagonal()
        assert min(abs(z))>1-1e-10
        sel=(e-e.min())*n/(pi/2)<10
        P=n*np.angle(z[sel]*np.sign(d[sel]))
        assert np.max(abs(P/(2*pi)-np.rint(P/(2*pi))))<1e-10
        print("   low momenta/(2pi)",sorted(np.rint(P/(2*pi)).astype(int).tolist()))

def modular():
    print('Oscillator and compact-boson characters')
    def logO(t):
        j=np.arange(1,2001)
        return -2*np.log1p(-np.exp(-2*pi*t*j)).sum()
    def logZ(t):
        k=np.arange(-200,201)
        return logO(t)+2*np.log(np.sum(np.exp(-pi*t*k*k)))
    for t in [.5,.2,.1,.05,.025]:
        a=logO(t)-pi/(6*t)+pi*t/6
        b=logZ(t)-pi/(6*t)+pi*t/6
        assert abs(a-np.log(t)-logO(1/t))<1e-11
        assert abs(b-logZ(1/t))<1e-11
        print(f't={t:.3f}   single-tower ratio {np.exp(a):.8f}  full ratio {np.exp(b):.12f}')

if __name__=='__main__':
    swap()
    dominance()
    trace()
    modular()
    print('PASS')
