# Adapted from provided files/seed/attempt-B/scripts/check_separation.py.  Use actual g and equal periods.
"""Prop. 2 and its converse: plane-wave Maxwell spectrum of a separable tensor medium against the separated problem.
 Uses the general form eps_j=1+sum_i(g_i-g_j)alpha_i(x_i), g=(-1,0,1), equal periods; (1) in NOTES.md is g=(-1,0,1).
 Usage: check_separation.py [plane-wave cutoff M]"""
# Compare the full plane-wave Maxwell Bloch spectrum with the separated 3-parameter problem.
import numpy as np, itertools, sys
from scipy.linalg import eigh
from scipy.optimize import fsolve
g=np.array([-1.,0.,1.])
P=2*np.pi*np.array([1.0,1.0,1.0])            # periods
b=2*np.pi/P
amp=np.array([-.05,-.05,.05])              # alpha_i = amp_i cos(b_i x_i)  (one harmonic)
kap=np.array([0.23,0.31,0.17])               # Bloch vector
def alpha_hat(i,n): return amp[i]/2 if abs(n)==1 else 0.0
M=int(sys.argv[1]) if len(sys.argv)>1 else 4
ms=list(itertools.product(range(-M,M+1),repeat=3)); idx={m:n for n,m in enumerate(ms)}; n=len(ms)
K=np.array([[kap[i]+b[i]*m[i] for i in range(3)] for m in ms])
# E-formulation restricted to nonzero spectrum: use H-formulation  curl eps^{-1} curl H = lam H with transverse basis
epsm=[np.eye(n) for _ in range(3)]
for m in ms:
    for i in range(3):
        for s in (-1,1):
            mm=list(m); mm[i]+=s; mm=tuple(mm)
            if mm in idx:
                for j in range(3): epsm[j][idx[mm],idx[m]]+=(g[i]-g[j])*amp[i]/2
inv=[np.linalg.inv(e) for e in epsm]
# transverse basis
T=np.zeros((n,2,3))
for a in range(n):
    k=K[a]/np.linalg.norm(K[a]); u=np.cross(k,[0.3,0.5,0.81]); u/=np.linalg.norm(u); T[a,0]=u; T[a,1]=np.cross(k,u)
C=np.cross(K[:,None,:],T)     # k x e
H=np.zeros((2*n,2*n))
for j in range(3):
    B=C[:,:,j]                 # n x 2
    for p in range(2):
        for q in range(2):
            H[p*n:(p+1)*n,q*n:(q+1)*n]+=B[:,p][:,None]*inv[j]*B[:,q][None,:]
ev=eigh(H,eigvals_only=True)
print("plane-wave lowest:",np.round(ev[:14],6))
# separated problem: for integers (n1,n2,n3) and polarisation, solve F_i(lam,nu,t)=0 via 1D matrices
Q=12; q=np.arange(-Q,Q+1)
def lev(i,theta,lam,num):
    # eigenvalues mu of -d^2 - theta*lam*alpha_i with Bloch kap_i ; condition theta*c_i = mu_num
    A=np.diag((kap[i]+b[i]*q)**2)+(-theta*lam*amp[i]/2)*(np.eye(2*Q+1,k=1)+np.eye(2*Q+1,k=-1))
    w=np.linalg.eigvalsh(A); return w[num]
def eqs(v,nums):
    lam,nu=v; c=[]
    s1=0;s2=0
    for i in range(3):
        th=g[i]-nu; mu=lev(i,th,lam,nums[i]); s1+=mu/th; s2+=mu
    return [s1, s2-lam]       # sum c_i=0 ; sum (g_i-nu)c_i = lam
sep=[]
for nums in itertools.product(range(3),repeat=3):
    k2=[np.sort((kap[i]+b[i]*q)**2)[nums[i]] for i in range(3)]; lam0=sum(k2)
    # Fresnel roots
    r=np.roots(np.polyadd(np.polyadd(k2[0]*np.poly([g[1],g[2]]),k2[1]*np.poly([g[0],g[2]])),k2[2]*np.poly([g[0],g[1]])))
    for nu0 in np.real(r):
        s,info,ok,msg=fsolve(eqs,[lam0,nu0],args=(nums,),full_output=True,xtol=1e-13)
        if ok==1: sep.append(s[0])
sep=np.sort(sep); print("separated lowest :",np.round(sep[:14],6))
print("max diff of lowest 14:",np.abs(sep[:14]-ev[:14]).max())
assert np.abs(sep[:14]-ev[:14]).max() < 1.e-5
