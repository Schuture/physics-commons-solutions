from ex import *
x=.5;U,M=matf(x,500)
def eval(A,k,f):
    d0=np.linspace(-.3,.7,51)
    D=U[:,None]+d0
    Dt=U[:,None]+2*k-x-d0
    v=np.sqrt(f(D)); vt=np.sqrt(f(Dt))
    a=v.copy()
    for _ in range(20):
        g=vt*(M@(v*a))
        h=v*(M@(vt*g))
        a=h/np.linalg.norm(h,axis=0)
    top=np.linalg.norm(vt*(M@(v*a)),axis=0)*A
    return top.max(),d0[top.argmax()]
for A in [.29,.30]:
    k=A-.04
    print('base',eval(A,k,lambda d:m(d,A,k+x*x-edges(A,x)[0],.36)))
    for z in [.11,.125,.14,.16]:
        for c in [.5,.55,.60,.65]:
            def ff(d):
                return np.where(d<-.85,0,1./np.where(d<.85,np.maximum(z,np.sqrt(z*z+d*d)*.88-.02),c*d))
            print(z,c,eval(A,k,ff))
