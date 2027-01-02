"""Untruncated small-matrix checks on energy and the image that preserves a
mask, by overlap and derivative formulae independent of the inequalities."""
from optics import *
from sweep import make
from itertools import product
import mpmath as mp
import json

def subsets(s):
    t = s
    while True:
        yield t
        if not t: break
        t = (t-1)&s

def inversion(values,obs):
    p = values.copy()
    for i in range(obs):
        for t in range(len(p)):
            if t>>i&1: p[t] -= p[t^(1<<i)]
    return p

def evaluate(spec):
    kind,m,k,v,seed,obs = spec
    b,p0 = make(spec)
    n = 1<<obs
    mp.mp.dps = 56
    z = mp.matrix(b.tolist())
    I = mp.eye(m)
    P = mp.diag([int(i<obs) for i in range(m)])
    J = [mp.diag([int(i>=obs or t>>i&1) for i in range(m)]) for t in range(n)]
    B = [p*z*p for p in J]
    pres = []; energy = []
    for a in B:
        c = I-a.H*a
        pres.append(1/mp.sqrt(mp.det(c).real))
        der = a.H*P*a + a.H*a*P
        shape = c**-1 * der
        energy.append(pres[-1]*sum(shape[i,i] for i in range(m)).real/2)
    norm = pres[-1]
    pres = [x/norm for x in pres]
    energy = [x/norm for x in energy]
    p = inversion(pres,obs)
    e = inversion(energy,obs)
    assert abs(1/norm-p0)<2e-12
    assert abs(sum(p)-1)<1e-45
    # For full detection, compare to the mean from the input.
    if m==obs:
        expected = v*k if kind!='unequal' else sum(np.linspace(v/10,v,k))
        assert abs(sum(e)-expected)<1e-9
    cap = 1+(np.sqrt(1+v)+np.sqrt(2*v))**2
    ecost = 0.
    for t in range(n):
        if t and p[t]>mp.mpf('1e-38'):
            ratio = float(e[t]/(p[t]*t.bit_count()))
            assert 1-1e-10<=ratio<=cap+1e-10
            ecost = max(ecost,ratio)
        else:
            assert abs(e[t])<1e-32
    stay = None
    if obs<=4:
        # The projected vector at mask t equals sum_A M_A a^dagger u_A
        # with u_A the vacuum-projected circuit vector (no normalization).
        # Nonzero matrix elements are evaluated by the mixed overlap H.
        h = {(a,c):pres[a&c]*(I-B[c]*B[a].H)**-1 for a in range(n) for c in range(n)}
        stay = 0.
        for t in range(n):
            terms = {a:mp.zeros(m) for a in subsets(t)}
            for a,c in product(terms,repeat=2):
                sign = (-1)**(a.bit_count()+c.bit_count())
                terms[a&c] += sign*(B[c]-z)*J[a]
            cost = mp.mpc(0)
            for a,c in product(terms,repeat=2):
                g = terms[a].H*terms[c]
                cost += sum(g[j,l]*h[a,c][j,l] for j,l in product(range(m),repeat=2))
            assert abs(cost.imag)<1e-41 and cost.real>=-1e-41
            if p[t]>mp.mpf('1e-38'):
                stay = max(stay,float(cost.real/(obs*p[t])))
            else:
                assert abs(cost)<1e-32
        assert stay<(1+2*np.sqrt(2))**2
    return dict(kind=kind,d=m,k=k,nu=v,observed=obs,seed=seed,
                max_per_click=ecost,limit=cap,max_stay_over_mpi=stay)

def jobs():
    id = 97000
    for v in [.25,2.,25.]:
        for kind,d,k,m in [('Haar',4,1,4),('Haar',4,3,4),('identity',3,2,3),
                           ('twin',4,2,4),('cross',4,4,4),('unequal',6,5,4),
                           ('Haar',8,2,8),('twin-rotated',8,4,8),
                           ('unequal',8,8,7)]:
            id += 1
            yield (kind,d,k,v,id,m)

if __name__=='__main__':
    out = [evaluate(z) for z in jobs()]
    (DATA/'forms.json').write_text(json.dumps(out,indent=1)+'\n')
    print('circuits',len(out))
    print('largest energy / bound',max(t['max_per_click']/t['limit'] for t in out))
    print('largest stable squared cost / m pi',max(t['max_stay_over_mpi'] or 0 for t in out))
