"""Matched pixel SDP solutions for the slab and TM square comparisons.

Use the normalized objective tr(X) and restore C*b at the end. Find a
small active subspace of the augmented dual matrix, then solve its
Schur-complement equations together with all pixel balances. The
rank assumptions serve only to generate candidates for independent
replay by verify_revision.py in the full coordinates.
"""
from review_checks import (
    load, save, K, slab_geometry, build_2d_tm_dda, solve_dual_certified,
)
from splitter_saddle import encoded
import numpy as np
from scipy.linalg import null_space


def herm(x):
    return .5*(x+x.conj().swapaxes(-1,-2))


def hermitian_basis(k):
    """A real orthonormal basis in the k by k Hermitian matrices."""
    out = []
    for i in range(k):
        for j in range(i,k):
            a = np.zeros((k,k),complex)
            if i==j:
                a[i,i] = 1.
                out.append(a)
            else:
                a[i,j] = a[j,i] = 1./np.sqrt(2.)
                out.append(a.copy())
                a[i,j] *= 1j
                a[j,i] *= -1j
                out.append(a)
    return np.array(out)


def lift(U,s,psi,theta,k):
    """Solve K >= 0, R R^H >= 0, K R = 0 and the affine balances.

    K = [[theta, -z^H/2], [-z/2, Z]]. The real variables are theta
    and the real and imaginary parts of psi. Ki are the derivatives.
    At an optimum the lift can be supported on the kernel of K.
    """
    n = len(s)
    V = np.vstack([np.zeros((1,n)), np.eye(n), 1j*np.eye(n)])
    Ki = np.zeros((len(V),n+1,n+1),complex)
    Ki[0,0,0] = 1.
    Ki[:,1:,1:] = herm(U[None,:,:]*V[:,None,:])
    Ki[:,1:,0] = -.5*s*V.conj()
    Ki[:,0,1:] = Ki[:,1:,0].conj()

    def matrix(eta):
        M = np.einsum("i,ijk->jk",eta,Ki)
        M[1:,1:] -= np.eye(n)
        return M

    eta = np.r_[theta,psi.real,psi.imag]
    _,W = np.linalg.eigh(matrix(eta))
    B,D = W[:,:k],W[:,k:]
    coeff = None
    target = np.zeros(len(V))
    target[0] = 1.
    E = hermitian_basis(k)
    for _ in range(12):
        M = matrix(eta)
        L = herm(D.conj().T@M@D)
        # Q spans the active subspace when F, the Schur complement, is zero.
        Q = B-D@np.linalg.solve(L,D.conj().T@M@B)
        F = herm(B.conj().T@M@Q)
        Fe = np.einsum("kij,ji->k",E,F).real
        J = np.einsum("kij,lji->lk",E,Q.conj().T@Ki@Q).real
        if coeff is None:
            coeff = np.linalg.lstsq(J,target,rcond=None)[0]
        T = np.einsum("k,kij->ij",coeff,E)
        grad = target-J@coeff
        if np.max(abs(grad))<1.e-12 and np.linalg.norm(F)<1.e-12:
            # Separate the mean p from the covariance YY^H in R R^H.
            R = Q@np.linalg.cholesky(T)
            p = R[1:]@R[0].conj()
            Y = R[1:]@null_space(R[:1])
            return eta[1:]@V[1:],p,Y
        A = D.conj().T@Ki@Q
        H = 2*np.einsum('ijk,ljk->il',A.conj(),np.linalg.solve(L,A@T)).real
        system = np.block([[H,-J],[J.T,np.zeros((k*k,k*k))]])
        step = np.linalg.solve(system,-np.r_[grad,Fe])
        eta += step[:len(V)]
        coeff += step[len(V):]
    raise ArithmeticError("Pixel lifting equations did not converge")


def match(U,s,scale,psi,theta,k,global_value):
    psi,p,Y = lift(U,s,psi,theta,k)
    C = (s-U.conj().T@p).conj()*p-np.sum((U.conj().T@Y).conj()*Y,axis=1)
    lower = scale*(np.vdot(p,p).real+np.linalg.norm(Y)**2)
    # A uniform real-power multiplier moves Z into the positive definite cone.
    shift = 1.e-6
    psi -= 1j*shift
    Z = herm(U*psi)-np.eye(len(s))
    z = s*psi.conj()
    margin = np.linalg.eigvalsh(Z)[0]
    upper = .25*scale*np.vdot(z,np.linalg.solve(Z,z)).real
    gap = (upper-lower)/lower
    err = np.max(abs(C))
    if not (err<1.e-9 and margin>1.e-12 and abs(gap)<1.e-6):
        raise ArithmeticError(f"Pixel check failed {err}, {margin}, {gap}")
    print(f"  primal {lower:.11g}, dual {upper:.11g}, ratio {global_value/upper:.9g}, "
          f"Zmin {margin:.3g}, pixel residual {err:.3g}, relative gap {gap:.3g}",flush=True)
    return dict(primal=lower,dual=upper,scale=scale,shift=shift,Zmin_normalized=margin,
                residual=err,relative_gap=gap,ratio=global_value/upper,
                p=encoded(p),Y=encoded(Y),psi_normalized=encoded(psi))


def main():
    below = load("review_threshold.json")
    rows = []
    for r in load("review_slab_duals.json")["rows"]:
        cr,L = r["chi_re"],r["L"]
        chi = cr+1j*r["chi_im"]
        G,s = slab_geometry(L,r["N"])
        U = np.eye(len(s))/chi.conjugate()-G.conj().T
        scale = -K*(1/chi).imag
        psi = (np.array(r['psi_re'])+1j*np.array(r['psi_im']))/scale
        if r["L_over_Ld"]<1:
            fixed = next(x for x in below["slabs_below"] if x["chi_re"]==cr)
            global_value = next(x for x in fixed["loss_sweep"] if x["loss"]==chi.imag)["achieved"]
        else:
            global_value = next(x for x in below["slab_witnesses"] if x["chi_re"]==cr)["A"]
        print(f"Slab chi'={cr:g}, L={L:.8g}")
        pair = match(U,s,scale,psi,r["checked_bound"]/scale,2,global_value)
        rows.append(dict(chi_re=cr,chi_im=chi.imag,L=L,N=r["N"],L_over_Ld=r["L_over_Ld"],**pair))

    fixed = below["square_below"]
    L,n = fixed["L"],int(np.sqrt(fixed["N"]))
    h = L/n
    x = (np.arange(n)+.5)*h-L/2
    xy = np.column_stack([np.repeat(x,n),np.tile(x,n)])
    G,_ = build_2d_tm_dda(xy,h,K,M_th=48)
    s = h*np.exp(1j*K*xy[:,0])
    chi = fixed["chi_re"]+1.e-4j
    I = np.eye(len(s))
    U = I/chi.conjugate()-G.conj().T
    scale = -(K/L)*(1/chi).imag
    point = next(x for x in fixed["loss_sweep"] if x["loss"]==chi.imag)
    seed = complex(*point["psi_normalized"])
    a = solve_dual_certified([U],[s],[np.zeros_like(s)],[-I],I,psi0=seed,max_iter=40)
    print(f"TM square chi'={chi.real:g}, L={L:g}")
    pair = match(U,s,scale,a['psi'],a['bound'],3,point['achieved'])
    sq = dict(chi_re=chi.real,chi_im=chi.imag,L=L,N=len(s),**pair)
    save("review_absorption_lifts.json",dict(slabs=rows,tm_square=sq))


if __name__=="__main__":
    main()
