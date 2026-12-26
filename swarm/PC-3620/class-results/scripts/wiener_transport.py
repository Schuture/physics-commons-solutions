"""Small, rescaled checks for the finite-part and tail wave construction.

Frequencies and their sums are stored as exact integer labels.  Carrier
amplitudes and their spatial derivatives are computed in real coordinates.
Only the ODE and integration of its variational equations are numerical.
"""
from itertools import product
import numpy as np
from scipy.integrate import solve_ivp

rng = np.random.default_rng(40179)
norm = np.linalg.norm


def conv(a, b, op):
    out = {}
    for k, x in a.items():
        for l, y in b.items():
            m = tuple(i + j for i, j in zip(k, l))
            out[m] = out.get(m, 0) + op(x, y)
    return out


def star(a, k):
    return a[tuple(-i for i in k)].conjugate().T


def anorm(a):
    return sum(norm(x) for x in a.values())


def jets(a, step, x):
    q = np.array(list(a)) * step
    vals = np.array(list(a.values()))
    osc = np.exp(1j*(q@x))
    return (np.einsum('k,k...->...', osc, vals),
            np.einsum('k,ki,k...->i...', osc, 1j*q, vals),
            -np.einsum('k,ki,kj,k...->ij...', osc, q, q, vals))


def run(b, tail_size=0.0):
    # This small test uses the empirical denominator cutoff J=100, and
    # makes the three distinct transfer length ranges nonempty.
    J = 100.0
    X = (b*J)**(1/3)
    s, T = b*X*X, 1/(b*b*X)
    step = s/12.
    main = np.rint(np.array([[.8,.53,-.1],[-.52,.25,1.04],
                             [-.08,.06,.12]])/step).astype(int)
    # Force a very small total index and a second intermediate total index.
    main = np.vstack((main, main[0]+[1,1,0],
                      main[1]+[20,7,-2], main[0]+[1,0,-2]))
    tail = np.rint(np.array([[.21,-.64,.37],[.48,.8,.94]])/step).astype(int)
    def profile(freq, phase, mass):
        out = {}
        for m, x in zip(freq, phase):
            z = np.exp(1j*x)*mass/(2*len(freq))
            out[tuple(m)] = z
            out[tuple(-m)] = z.conjugate()
        return out
    mu = 1.0 + b
    k = np.sqrt(mu)*np.array([3.,7.,11.])/np.sqrt(179.)
    r = norm(k)
    n = k/r
    P = np.eye(3)-np.outer(n,n)
    f = profile(main,[.42,-.26,1.12,1.4,1.15,-2.7],1-tail_size)
    tailf = profile(tail,[.53,.13],tail_size)
    allf = dict(f, **{}) | tailf
    q = lambda m: step*np.array(m)
    D = lambda m: q(m)@(q(m)+2*k)
    F = {m:z/D(m) for m,z in allf.items()}
    g = {m:q(m)*F[m] for m in f}
    a = {m:(F[m]+star(F,m))/2 for m in f}
    p = {m:(g[m]+star(g,m))/2 for m in f}
    g2 = conv(g,g,np.dot)
    M1 = conv(f,{m:np.outer(k+q(m),u) for m,u in g.items()},
              lambda y,z:y*z/mu)
    M = {m:y*np.eye(3)+M1[m] for m,y in g2.items()}
    all_d = [abs(D(m))/norm(q(m)) for m in set(f)|set(M) if any(m)]
    assert min(all_d)>1/J
    a2 = conv(a,a,np.multiply)
    ap = conv(a,p,np.multiply)
    # Reality and the divergence identity for the quadratic forcing.
    err1 = max(abs((g2[m]-star(g2,m))/(2j)
                   + 2j*q(m)@(ap[m]+k*a2[m])) for m in g2)
    H,B,ch = {},{},{}
    slowdef = []
    counts = [0,0,0]
    for m,y in M.items():
        Q = norm(q(m))
        if Q < X:
            ch[m] = k@y@P/(mu*mu)
        if Q < s:
            H[m] = P@((y+star(M,m))/2)@P
            B[m] = -a2[m]*P
            counts[0] += 1
            # Remaining slow term after the scalar real correction.
            slowdef.append(norm(P@y@P-H[m]+D(m)*B[m]))
        elif Q < X:
            B[m] = -P@y@P/D(m)
            counts[1] += 1
        else:
            B[m] = -y@P/D(m)
            counts[2] += 1
    for m in M:
        if norm(q(m))>=s:
            diff = D(m)*B[m]+M[m]@P
            if m in ch:
                diff -= mu*np.outer(k,ch[m])
            assert norm(diff)<1e-11
    assert all(counts)
    assert err1 < 1e-11 and max(slowdef)<1e4*J*s*(1+np.log(J))**2
    assert anorm(H)<=1e4*(1+np.log(J))**2
    assert b*b*anorm(B)<1e4*X*(1+np.log(J))**2

    e = np.cross(n,[1.,0.,0.])
    e /= norm(e)
    frame = np.array([e,np.cross(n,e),n])
    xv = frame[0]*.14/step + frame[1]*.21/step
    t = min(T*.35,30/step)
    def evolution(tau):
        h,h1,h2 = jets(H,step,xv+n*tau)
        return -1j*b*b/(2*r)*np.array([h,*(np.einsum('ia,apq->ipq',frame,h1)),
               *np.einsum('ia,jb,abpq->ijpq',frame,frame,h2).reshape(9,3,3)])
    def rhs(tau, arr):
        L=evolution(tau)
        z = arr.reshape(7,3)
        dz = L[0]@z.T
        dz = dz.T.copy()
        for i in range(2):
            dz[1+i] += L[1+i]@z[0]
            for j in range(2):
                idx=3+2*i+j
                dz[idx] += (L[4+3*i+j]@z[0] + L[1+i]@z[1+j]
                            +L[1+j]@z[1+i])
        return dz.ravel()
    initial = np.zeros((7,3),complex)
    initial[0] = (frame[0]+1j*frame[1])/np.sqrt(2)
    # Componentwise absolute tolerances keep derivatives resolved.
    atol = 2e-11*np.repeat([1, s,s,s*s,s*s,s*s,s*s],3)
    sol = solve_ivp(rhs, (0,t), initial.ravel(), atol=atol,
                    rtol=2e-10, method='DOP853')
    assert sol.success
    y = sol.y[:,-1].reshape(7,3)
    z = y[0]
    L = evolution(t)
    z1 = np.vstack((y[1:3], L[0]@z))
    z2 = np.zeros((3,3,3),complex)
    z2[:2,:2] = y[3:].reshape(2,2,3)
    for j in range(3):
        z2[j,2] = z2[2,j] = L[0]@z1[j]+L[1+j]@z
    z1 = frame.T@z1
    z2 = np.einsum('ia,jb,ijp->abp',frame,frame,z2)
    x = xv+n*t
    h = jets(H,step,x)[0]
    assert norm(-2j*k@z1+b*b*h@z)<1e-12
    assert abs(norm(z)-1)<1e-8 and abs(k@z)<1e-10
    assert norm(h-h.conj().T)<1e-11
    assert norm(z1)<1e5*b*X and norm(z2)<1e6*(b*X)**2

    # Evaluate the full pointwise residual before cutting off the wave.
    fval = jets(allf,step,x)[0].real
    rho = mu+b*fval
    _,F1,F2 = jets(F,step,x)
    log1,log2 = 1j*k+b*F1,b*F2
    gval = -1j*F1
    assert abs(-np.trace(log2)-log1@log1-rho-b*b*(gval@gval)) < 1e-12
    b0,b1,b2 = (v*b*b for v in jets(B,step,x))
    ch0,ch1,_ = jets(ch,step,x)
    Y = z+b0@z
    Y1 = z1+np.einsum('ab,ib->ia',b0,z1)+b1@z
    Y2 = (z2+np.einsum('ab,ijb->ija',b0,z2)+b2@z+
          np.einsum('iab,jb->ija',b1,z1)+np.einsum('jab,ib->ija',b1,z1))
    # A=uY.  second partials of A divided by u.
    A2 = (Y2+np.einsum('i,ja->ija',log1,Y1)+np.einsum('j,ia->ija',log1,Y1)
          +np.einsum('ij,a->ija',log2+np.outer(log1,log1),Y))
    DD = -np.einsum('ijj->i',A2)
    longitudinal = -1j*b*b*(log1*(ch0@z)+ch1@z+z1@ch0)
    E = Y-DD/mu+longitudinal
    residual = -np.einsum('iia->a',A2)-DD-rho*E
    # Evaluate again with the divided residual, without cancellation
    # between the two free terms of size one.
    res2 = (-np.einsum('iia->a',Y2)-2*(log1@Y1)+b*b*(gval@gval)*Y
            +b*fval*DD/mu-rho*longitudinal)
    assert norm(res2-residual)<1e-12
    assert norm(E-z)<1e5*X and norm(res2)<1e9*b*b*(X+tail_size)
    print('b=%.2g tail=%.3g min denom %.4g counts'% (b,tail_size,min(all_d)),counts)
    print('  current err %.3g slow error/s %.4g |B| b^2/X %.4g'%(
           err1,max(slowdef)/s,b*b*anorm(B)/X))
    print('  Z derivative ratios %.3g %.3g |E-Z| %.4g residual/(b^2 (X+tail)) %.4g'%(
           norm(z1)/(b*X),norm(z2)/(b*X)**2,norm(E-z),norm(res2)/(b*b*(X+tail_size))))


def angular():
    # random directions for the combined avoidance, drop and tail estimates
    n = rng.normal(size=(12000,3))
    n /= norm(n,axis=1)[:,None]
    low = rng.normal(size=(6,3))
    low = np.vstack((low,-low))
    sin = np.array([a+b for a,b in product(low,repeat=2) if norm(a+b)>0])
    tail = rng.normal(size=(35,3))
    tail = np.vstack((tail,-tail))
    J=1e4*(len(low)+1)**2
    r = .72
    cut = 1e-3
    total = np.zeros(len(n))
    for ix, q in enumerate((low,sin,tail)):
        rad=norm(q,axis=1)
        d = abs(rad+2*r*n@(q/rad[:,None]).T)
        if ix < 2:
            total += (np.min(d,axis=1) < 1/J)
        if ix != 1:
            zn = np.minimum(1,(1/(len(q)*100*d))**(4/3)).sum(axis=1)
            total += zn
            if ix==0:
                L = np.where(d>=1/J,1/d,0).mean(axis=1)
                total += L/(100*(1+np.log(J)))
            else:
                d2 = abs(2*rad-(rad+2*r*n@(q/rad[:,None]).T))
                total += (np.minimum(d,d2)<cut).mean(axis=1)/(100*cut)
                total += cut/100*np.where(np.minimum(d,d2)>=cut,
                                           1/(d*d2),0).mean(axis=1)
    print('angular: mean %.4g, admissible fraction %.5f'%
          (total.mean(),np.mean(total<1)))
    assert total.mean()<1 and (total<1).any()


if __name__=='__main__':
    angular()
    for b in (5e-4,2e-4,5e-5,1e-5):
        run(b)
    run(2e-4,.08)
