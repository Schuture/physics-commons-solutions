from major import *
import scipy.linalg as la
A=.29; k=.25
n=np.arange(-51,52); diff=n[:,None]-n[None,:]
G=(2*A/pi)*np.cos(pi*(abs(diff)-1)/2)/np.maximum(1,abs(diff))*(abs(diff)%2==1)
s=(-1.)**n
def crit(x,E,p=.35,a=.166):
    D=k+x*x+s*(2*n*x+E)
    inv=m(D,A,a,p)
    M=G+np.diag(D)
    f=np.sqrt(inv)
    # diag 1/m is critical b, set zero m to huge b, drop these
    ix=np.where(inv>1.e-7)[0]
    F=M[ix[:,None],ix]*f[ix,None]*f[None,ix]
    # smallest positive (assumes removed d<0)
    eig=la.eigvalsh(F)
    return eig[eig>0][0]
for x in [.15,.2,.25,.3,.35,.4,.45,.48,.5]:
    for p in [.2,.35,.5,.8,1.2]:
        v=np.min([crit(x,E,p) for E in np.linspace(0,4*x,41)])
        print(x,p,round(v,3))
