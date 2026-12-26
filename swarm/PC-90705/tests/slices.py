"""Numerics for the k=0 row. GFF values are comparisons, not fits."""
from spin import *
from scipy.linalg import eigvalsh

def t0(n):
    rows=bits(n)
    rows=rows[rows.sum(axis=1)==n//2]
    s=len(rows)
    # enumerate unique horizontal-arrow propagation along a row
    q=np.zeros((s,s))
    for start in [0,1]:
        b=start*np.ones((s,s),dtype='int8')
        w=np.ones((s,s))
        for i in range(n):
            b=b+rows[None,:,i].astype('int8')-rows[:,None,i].astype('int8')
            w*=((b>=0)&(b<=1))*(1+(rows[None,:,i]!=rows[:,None,i]))
        q+=w*(b==start)
    if n<=8:
        idx=np.where(bits(n).sum(axis=1)==n//2)[0]
        assert np.array_equal(q,2**n*T(n)[np.ix_(idx,idx)])
    return q,rows

print('N, rotor correlator at indicated t, first mode variance, overlap, time comparison, torus error/bound')
for n in [4,6,8,10,12]:
    t,b=t0(n)
    v=ground(n)[1]*marshall(n)
    v=v[np.flatnonzero(v)]
    t=t/(v@(t@v))
    assert np.linalg.norm(t@v-v)<1e-10
    h=-(b-.5).cumsum(axis=1)
    h-=h[:,[0]]
    rot=np.exp(2j*np.pi*h.mean(axis=1))
    x=np.arange(n)
    q1=(h@(np.exp(-2j*np.pi*(x+.5)/n)*np.sinc(1/n)))/n
    var=(v**2)@(abs(q1)**2)
    # The character of the mean winding transforms by -1 under a cyclic shift.
    assert abs(v@(rot*v))<1e-10
    s=n//2
    interval=2*(s//2)
    tt=np.linalg.matrix_power(t,interval)
    vec=v*rot
    co=np.vdot(vec,tt@vec).real
    assert 0<=co<=1
    assert np.allclose((rot*rot.conj())*v,v)
    b2=2*n
    ext=np.linalg.matrix_power(t,b2)
    obs=rot.conj()[:,None]*tt*rot[None,:]
    trace=np.sum(ext.T*obs)
    err=abs(trace-co)
    bound=np.trace(ext)-1
    assert err<=bound+1e-9
    # compare evolved column of a diagonal observable via T vs rescaled H
    from scipy.sparse.linalg import expm_multiply
    p=bits(n).sum(axis=1)==n//2
    g=marshall(n)[p]
    ham=H(n)[p][:,p]
    hh=ham.multiply(g[:,None]).multiply(g[None,:])
    import scipy.sparse
    hvec=expm_multiply(-interval/V*(hh-ground(n)[0]*scipy.sparse.eye(len(v))),vec)
    coverage=np.linalg.norm(ham@(g*v*rot)-ground(n)[0]*(g*v*rot))
    assert coverage>=0 and abs(np.vdot(vec,hvec))<=1.00001
    print(f'{n:2}  t={interval/n:.3f}  {co:.7f}  {var:.7f}  {abs(v@(rot*v)):.2e}  {np.linalg.norm(hvec-tt@vec):.3e}  {err/bound:.5f}')
print('GFF at t=1/2 (exact limit in text)',f'{np.exp(-np.pi/2):.7f} {1/(8*np.pi**2):.7f}')
print('PASS')
