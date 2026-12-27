"""Explore increasing one spherical coefficient at a time, then Cauchy gains."""
from spread2 import *
def optorder(nf,npred,delta,rev=False):
 f=np.linspace(.74,1.55,nf) if nf>1 else np.array([.94])
 u=np.exp(np.linspace(np.log(.035),np.log(1.55),npred))
 if rev:u=u[::-1]
 z=np.unique(np.r_[-16,-f,0.,u,16])
 x0,w0=roots_legendre(30)
 x=np.hstack([s+(t-s)*(x0+1)*.5 for s,t in zip(z,z[1:])])
 w=np.hstack([w0*(t-s)*.5 for s,t in zip(z,z[1:])])
 Ef=Gram(-f,f)-2*np.outer(K(f),K(f))/np.sqrt(2)
 Ep=Gram(u,u)
 H=Gram(u,-f)
 Q=Gram(x,u)
 A=Gram(x,-f)
 Qw=Q.T*w
 e=(2/(2*np.sinh(u))**1.5)
 t=(np.arange(1,9)[:,None]-.5)/8
 def evaluate(v,verbose=False):
    a=v[:nf]/np.sum(v[:nf])
    b=v[nf:]
    g=a@(Ef@a) + 2*b@(H@a) - b@(Ep@b)
    # K_i(P_before+a P_i), J(P_i,P_before+a P_i ^3)
    w0=np.tril(Ep,-1)@b
    ws=w0[None,:]+t*b[None,:]*np.diag(Ep)
    X=Q*b
    P0=X.cumsum(axis=1)-X
    I0=np.einsum("ij,ji->i",Qw,P0**3)
    I1=3*np.einsum("ij,ji->i",Qw,X*P0**2)
    I2=3*np.einsum("ij,ji->i",Qw,X**2*P0)
    I3=np.einsum("ij,ji->i",Qw,X**3)
    R=np.sqrt(12*delta*e*ws*(I0+t*(I1+t*(I2+t*I3))))
    U=12*delta*e*(Qw@((A@a)**3))
    z=H@a
    for _ in range(10):
        h=np.sqrt(np.sqrt(U*z)+R)
        z=np.minimum(H@a,h+ws)
    cost=2*np.mean(h@b)
    if verbose:
            print('terms',g,cost,'difference',g-cost)
            print('f',[(round(float(t),4),round(float(z),5)) for t,z in zip(f,a) if z>1e-5])
            print('u',[(round(float(t),4),round(float(z),5)) for t,z in zip(u,b) if z>1e-5])
    return cost-g
 guess=np.r_[np.full(nf,1/nf),np.full(npred,.33/npred)]
 res=minimize(evaluate,guess,method='SLSQP',bounds=[(1e-8,1)]*(nf+npred),
                options=dict(maxiter=120,ftol=1.e-9))
 print(nf,npred,delta,rev,res.message,flush=True)
 evaluate(res.x,True)
if __name__=='__main__':
 for d in (1.8e-6,2.3e-6,3.e-6):
    for rev in [False,True]:
        optorder(5,14,d,rev)
