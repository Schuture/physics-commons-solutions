"""Exploratory calculation only, see README.md."""
from model import *
def central(n,A=.3,steps=32):
    # combine extra and main angular couplings, x=.5, y=0,infinite truncation
    d,act=grid(.5,n)
    def plus(g):
        return act(np.vstack((np.zeros(g.shape[1]),g)))[1:]
    a=.191
    e=a/np.maximum(1,2*np.arange(2*n)-1)
    e[0]=0.
    E=ft.rfft(e)
    def ang(g):
        z=ft.rfft(g,n=2*n,axis=0)
        return ft.irfft(E[:,None]*np.conj(z),axis=0)[:n]
    T=0.
    f=np.zeros((n,1)); f[0]=1
    for _ in range(steps):
        q=A/.30*(ang(f)+plus(f))
        T=float(q[0,0])-A*.6366
        f[1:]=q[1:]/(T+d[2:,None])
    z=ang(f)/f
    return .25+T,f[:,0],z[:,0]*A/.3
if __name__=='__main__':
 for n in [128,2048,65536,524288]:
    for A in [.28,.3,.32]:
        k,f,z=central(n,A)
        print(n,A,'edge',k)
        print('f',np.round(f[:16],5))
        print('z',np.round(z[:16],4))
