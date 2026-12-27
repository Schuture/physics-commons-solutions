"""Independent numerical consistency tests for the stack argument. No certified truncation."""
from stack import (np, pi, volume, series_coeff, build_row, star, combined, empty, step,
                   windows, wordvalues, scaled_coefficient, electrostatic, odd_modes)
from scipy.special import j1
from scipy.integrate import quad

def transform(d,r,k,G):
    w=np.sqrt(G*G-k*k)-1j*k
    def f(x):
        b=np.sqrt(r*r-x*x)
        return (2*np.sin(b*G)/G if d==2 else 2*pi*b*j1(G*b)/G)*np.exp(w*x)
    return quad(f,-r,r,epsabs=1.e-12,complex_func=True)[0]

def pair_check(d,pol):
    r=.215;k=.93
    # Independent quadrature in vertical coordinate. Sum to a finite mode number.
    shift=odd_modes(d,4)
    g2=np.sum(shift**2,axis=1)
    a=np.sqrt(g2-k*k)
    F=np.array([transform(d,r,k,g) for g in np.sqrt(g2)])
    m=k**2-shift[:,0]**2 if pol=='E' else k**2
    pair=np.sum(abs(F)**2*m*np.exp(-a)/(2*a))
    ref=series_coeff(d,r,k,pol)[0]
    assert abs(pair/ref-1)<1.e-7
    assert (pair<0 if pol=='E' else pair>0)
    print('pair d,pol,Gamma1,vertical quadrature relative error',d,pol,ref,abs(pair/ref-1))
    for order,ns in [(2,32),(4,128)]:
        vals=[]
        for chi in [.003,-.003]:
            rows,P=build_row(d,order,k,r,chi,pol,ns)
            X=combined(rows,[0,0]);Y=combined(rows,[0,1])
            vals.append((X[0][0,0]-Y[0][0,0])/(2j*k*chi**2*np.exp(2j*k)))
        print('  modes per side, slices, two-row reflection calculation, relative error',
              order,ns,np.mean(vals),abs(np.mean(vals)/ref-1))
    assert abs(np.mean(vals)/ref-1)<.005

def static_check(d):
    r=.226
    print('static field, d=',d,' radius',r)
    for chi in [-.5,1.,7.]:
        for h in ([48,112,208] if d==2 else [20,32,48]):
            aligned,res1=electrostatic(d,r,chi,h,[0,0])
            alt,res2=electrostatic(d,r,chi,h,[0,1])
            val=np.mean(alt-aligned)
            print('  chi %5.2f mesh %d effective %.9g alt %.9g diff %.8g residual %.3g'%(
                 chi,h,1+aligned.mean(),1+alt.mean(),val,max(res1,res2)))
            assert val>0 and 1+aligned.mean()>=min(1.,1+chi)-1.e-10
            assert 1+alt.mean()<=max(1.,1+chi)+1.e-10
        vals=[]
        for H in ([8,16] if d==2 else [3,5]):
            rows,P=build_row(d,H,.06,r,chi,'E',64)
            tab,det=windows(rows,P,2)
            z=tab[:,1,0]
            da=-(z[10]-z[0])/.06
            Cnum=-z/.06-1.
            asym=scaled_coefficient(Cnum)
            print('     sliced H',H,'alt - aligned',da,'S_C(0)',asym,'relative gap difference vs last grid',abs(da/val-1))
            vals.append(da)
            assert da>0. and asym>0.
        assert abs(vals[-1]/val-1)<.35

def transfer_check(d,pol):
    k=.9;chi=3.;r=.226
    s=None
    if pol=='scalar':
        s=(.51,) if d==2 else (.35,-.41)
    rows,P=build_row(d,3,k,r,chi,pol,40,s)
    word=[1,1,0,1,1,0,1,0,0,0,1]
    S=combined(rows,word)
    Tpower=abs(S[2][0,0])**2;Rpower=abs(S[0][0,0])**2
    M=np.eye(2);L=empty(len(rows[0][0]))
    for j,w in enumerate(word):
        R=combined(rows,word[j+1:])
        A=step(L,rows[w],R,P)
        L=star(L,rows[w])
        M=A@M
    invscale=np.diag([1.,P[len(P)//2,0].imag])
    M=np.linalg.inv(invscale)@M@invscale
    print('finite slab',d,pol,'s=',s)
    print('  flux residual',abs(Tpower+Rpower-1),'product det residual',abs(np.linalg.det(M)-1),
          'power identity residual',abs(Tpower-4/(np.sum(M*M)+2)))
    assert abs(Tpower+Rpower-1)<1.e-8
    assert abs(np.linalg.det(M)-1)<1.e-8
    assert abs(Tpower-4/(np.sum(M*M)+2))<1.e-8
    # Exterior pads use vacuum, so the difference from an infinite-tail local table
    # at a central cell should decrease as the agreement length increases.
    left=combined(rows,word[:5]);right=combined(rows,word[6:])
    center=step(left,rows[word[5]],right,P)
    center/=np.sqrt(np.linalg.det(center))
    diffs=[]
    for h in range(5):
        left=combined(rows,word[5-h:5]);right=combined(rows,word[6:6+h])
        m=step(left,rows[word[5]],right,P)
        diffs.append(np.linalg.norm(m/np.sqrt(np.linalg.det(m))-center))
    print('  center errors for vacuum outside radii 0 through 4',np.array(diffs))
    assert diffs[2]<diffs[0]*1.e-2

def uniform_inequalities():
    rng=np.random.default_rng(8753)
    p=rng.uniform(0.,.53,2000); q=rng.uniform(.1,2.,2000)
    # Factor error of static K(k) on shifted exponentially weighted Fourier contour.
    # For each closed mode test the elementary resolvent estimates directly.
    for d in [2,3]:
        G=2*pi*rng.integers(-5,6,(len(p),d-1));G[:,0]=2*pi
        w=rng.uniform(-40,40,len(p))
        def K(z,t):
            a=np.column_stack((G,w+1j*t))
            return (z[:,None,None]**2*np.eye(d)-a[:,:,None]*a[:,None,:])/(np.sum(a*a,axis=1)-z**2)[:,None,None]
        base=K(0*p,0)
        residue=np.max(abs(base@base+base))
        dK=np.linalg.norm(K(p,.05)-base,axis=(1,2))
        print('projection, weight test',d,residue,np.max(dK))
        assert residue<1.e-12 and np.max(dK)<.06
    # Angle inequality in the transfer step, for random small unimodular kicks.
    eps=.0002
    u=rng.normal(size=len(p))+1j*rng.normal(size=len(p))
    h=rng.uniform(-1.,1.,len(p));w=np.exp(20j*q)
    r=np.exp(2j*p)
    alpha=np.sqrt(1+eps**2*(abs(u)**2-h**2))+1j*eps*h
    den=alpha.conj()+eps*u.conj()*w
    t=r*(alpha*w+eps*u)/den
    l1=max(abs(t-r*(w+eps*(u+2j*h*w-u.conj()*w*w))))/eps**2
    b=u.conj()*w
    l2=max(abs(np.log(abs(den))-eps*b.real-eps**2*(.5*abs(u)**2+(1j*h*b-b*b/2).real)))/eps**3
    print('projective approximation error/eps^2',l1,'log remainder/eps^3',l2)
    assert l1<100 and l2<100

if __name__=='__main__':
    uniform_inequalities()
    for dim in (2,3):
        for pol in ('E','scalar'):
            pair_check(dim,pol)
            transfer_check(dim,pol)
        static_check(dim)
    print('All checks passed. Truncation error is not certified.')
