from spread2 import *
rng=np.random.default_rng(66)
def obj(nf,npred,delta=2.e-6):
 f=np.linspace(.84,2.35,nf) if nf>1 else np.array([1.04])
 u=np.exp(np.linspace(np.log(.028),np.log(1.55),npred)) if npred>1 else np.array([.08])
 z=np.unique(np.r_[-15,-f,0.,u,15])
 x0,w0=roots_legendre(40)
 x=np.hstack([s+(t-s)*(x0+1)*.5 for s,t in zip(z,z[1:])])
 w=np.hstack([w0*(t-s)*.5 for s,t in zip(z,z[1:])])
 Ef=Gram(-f,f)-2*np.outer(K(f),K(f))/np.sqrt(2)
 Ep=Gram(u,u)
 H=Gram(u,-f)
 Q=Gram(x,u)
 A=Gram(x,-f)
 Qw=Q.T*w
 e=(2/(2*np.sinh(u))**1.5)
 t,wt=roots_legendre(24)
 t=(t[:,None]+1)*.5
 def evaluate(v,verbose=False):
    a=v[:nf]/np.sum(v[:nf])
    b=v[nf:]
    g=a@(Ef@a) + 2*b@(H@a) - b@(Ep@b)
    R=(1/3)*np.sqrt(12*delta*e*(Ep@b)*(Qw@((Q@b)**3)))
    U=12*delta*e*(Qw@((A@a)**3))
    z=H@a
    for _ in range(10):
        h=np.sqrt(np.sqrt(U*z)+R)
        z=np.minimum(H@a,h+.5*(Ep@b))
    cost=2*(h@b)
    if verbose:
            print('terms',g,cost,'difference',g-cost)
            print('f',[(round(float(t),4),round(float(z),5)) for t,z in zip(f,a) if z>1e-5])
            print('u',[(round(float(t),4),round(float(z),5)) for t,z in zip(u,b) if z>1e-5])
    return cost-g
 guess=np.r_[np.full(nf,1/nf), np.full(npred,.33/npred)]
 res=minimize(evaluate,guess,method='SLSQP',bounds=[(1e-8,1)]*(nf+npred),
                options=dict(maxiter=120,ftol=1.e-10))
 print(nf,npred,res.message,flush=True)
 evaluate(res.x,True)
if __name__=='__main__':
 for d in (1.5e-6,1.65e-6,1.8e-6):
    obj(8,20,d)
