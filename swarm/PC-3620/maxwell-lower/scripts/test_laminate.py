# Copied for reproducibility from files/seed/attempt-B/scripts/check_laminate.py.
"""Effective tensor of the scalar product laminate eps(y)=prod_i(1+rho_i s(y_i)), s=+-1 on half periods (Lemma 1).
Claim: the corrector of direction j is one-dimensional and the effective tensor is diag(1-rho_j^2).
Test: solve the discrete periodic cell problem div(eps(e_j+grad phi))=0 on an n^3 grid (finite volumes, harmonic face means,
which are exact for layers aligned with the grid) with conjugate gradients, without using the ansatz."""
import numpy as np
from scipy.sparse.linalg import cg, LinearOperator
n=16; rho=np.array([0.5,0.3,0.7]); y=(np.arange(n)+.5)/n; s=np.where(y<.5,1.,-1.)
eps=np.einsum('i,j,k->ijk',1+rho[0]*s,1+rho[1]*s,1+rho[2]*s)
face=[2*eps*np.roll(eps,-1,a)/(eps+np.roll(eps,-1,a)) for a in range(3)]
def flux(u,E): return [face[a]*((np.roll(u,-1,a)-u)*n+E[a]) for a in range(3)]
def div(F): return sum((F[a]-np.roll(F[a],1,a))*n for a in range(3))
A=LinearOperator((n**3,n**3),matvec=lambda v:-div(flux(v.reshape(n,n,n),np.zeros(3))).ravel())
eff=np.zeros((3,3))
for j in range(3):
    E=np.eye(3)[j]; rhs=div(flux(np.zeros((n,n,n)),E)).ravel(); u,info=cg(A,rhs,rtol=1e-12,maxiter=5000); assert info==0
    eff[:,j]=[f.mean() for f in flux(u.reshape(n,n,n),E)]
print("numerical effective tensor\n",np.round(eff,8)); print("claimed diag",1-rho**2); print("max error %.1e"%np.abs(eff-np.diag(1-rho**2)).max())
assert np.abs(eff-np.diag(1-rho**2)).max()<1.e-8
