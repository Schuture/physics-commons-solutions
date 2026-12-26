from major import *
def matf(x,Dmax):
    step=4 if x==0 else 2
    hmax=int(Dmax//step)
    u=np.arange(-hmax,hmax+1)
    # d1=y+step*n, d2=2k-y-(.5 if x=.5 else 0)+step*n
    # m=(d1+d2-C)/step
    s=np.zeros(4*hmax+1)
    K=int(np.ceil(2*Dmax/(2*(1-x))+10))
    for i in range(-int(np.sqrt(Dmax))-4,int(np.sqrt(Dmax))+5):
        if i==0:continue
        j=np.arange(-K,K+1)
        j=j[(abs(j)>abs(i)) & ((j-i)%2==1)]
        v=np.rint((2*(i-x)*(j-x)+x)/step).astype(int)
        keep=abs(v)<=2*hmax
        np.add.at(s,2*hmax+v[keep],2/np.pi/abs(i-j[keep]))
    ix=np.where(s)[0]
    M=sp.diags([s[i] for i in ix],2*hmax-ix,shape=(len(u),len(u)),format='csc')[:,::-1].tocsr()
    return u*step,M
def objective(M,U,x,A,k,u,sgn,tau,cycles=30):
    C=2*k-x
    d0=np.arange(-.45,.451,.015)
    D=U[:,None]+d0; Dt=U[:,None]+C-d0
    v=np.sqrt(m(sgn*D,A,u,tau))
    vt=np.sqrt(m(sgn*Dt,A,u,tau))
    f=v.copy()
    for _ in range(cycles):
        g=vt*(M@(v*f))
        h=v*(M@(vt*g))
        f=h/np.linalg.norm(h,axis=0)
    top=np.linalg.norm(vt*(M@(v*f)),axis=0)*A
    return top.max(),d0[top.argmax()]
def optim():
    for x in [0,.5]:
        U,M=matf(x,320)
        for A in [.26,.27,.28,.29,.30,.31,.32,.33]:
            z=edges(A,x)
            for k in np.arange(.205,min(.281,A-.039),.01):
                seg=1 if x>.1 else -1
                u=k+x*x-z[0] if seg>0 else z[1]-k-x*x
                fun=lambda t:objective(M,U,x,A,k,u,seg,t,cycles=8)[0]
                res=minimize_scalar(fun,bounds=(.05,2.),method='bounded',options=dict(xatol=.01))
                print(f"{x:.1f} {A:.2f} {k:.3f} m={res.fun:.4f} tau={res.x:.4f}",flush=True)
if __name__=='__main__':optim()
