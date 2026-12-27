"""Check the shifted grid against local seam stencils and record spectral samples."""
from validate import *
for N in [6,8]:
    H=Host(N,registration=.5)
    print('registration shift +0.5/N along three axes',N,'B',H.B)
    k=Kernel(H,3)
    k2=Kernel(H,3,sym=False)
    d=np.max(abs(k.a-k2.a),axis=(1,2))
    print('permutation reduction max diff',d)
    assert max(d)<1.e-11
    testfield(N,2,th=[.125,.35,.15],registration=.5)
    for z in [[.13,.41,.25],[.001,.002,.003],[.249,.248,.249],[.5,0.,0.],[.5,.5,.5]]:
        print('host bands sample',z,H.bands(z))
    print('shifted root sample',k.roots(np.array([[0,0,0]]),[]))

