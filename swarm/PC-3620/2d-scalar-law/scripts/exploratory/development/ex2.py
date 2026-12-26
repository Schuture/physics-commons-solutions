from ex import *
for x in [0,.5]:
    for L in [100,400,1500,5000]:
        U,M=matf(x,L)
        for A,k in [(.28,.239),(.29,.249),(.3,.257),(.32,.277)]:
            sgn=1 if x>.25 else -1
            u= (k-edges(A,x)[0]+x*x-.001) if x>.25 else A-k-.001
            v= .36 if x>.25 else 1.1
            d0=np.linspace(0.,.29,18) if x>.25 else -np.linspace(0.,.29,18)
            d=U[:,None]+d0; dt=U[:,None]+2*k-x-d0
            a=m(sgn*d,A,u,v)
            b=m(sgn*dt,A,u,v)
            def step(f):
                return a*(M@(b*(M@f)))*A*A
            f=a/np.linalg.norm(a,axis=0)
            for _ in range(8):
                f=step(f)
                f=f/np.linalg.norm(f,axis=0)
            top=np.linalg.norm(step(f),axis=0)**.5
            print('x,L,A,k',x,L,A,k,'eigen',top.max(),'at',d0[top.argmax()],flush=True)
