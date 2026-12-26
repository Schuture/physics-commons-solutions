"""Check the finite real-space TE square under the corrected log barrier.

Use reflection in the dipole axis to reduce the candidate search. Store
currents, lift factors and strictly interior duals in the original basis
for independent replay. The solver is specific to the listed examples.
"""
from review_checks import te_square, K, save
from certified_bounds import barrier_hessian, solve_dual_certified
from splitter_saddle import encoded
import numpy as np
from scipy.linalg import eigh
from scipy.interpolate import RegularGridInterpolator


def herm(A):
    return .5*(A+A.conj().swapaxes(-1,-2))


def parity(nx):
    """Ex is even and Ey is odd in the source symmetry sector."""
    if nx%2:
        raise ValueError("This reflection pairing needs an even grid")
    n = nx*nx
    ids = np.arange(n).reshape(nx,nx)
    side = ids[:,:nx//2].ravel()
    mirror = ids[:,::-1][:,:nx//2].ravel()
    B = np.eye(n)
    q = (B[side]+B[mirror]).T/np.sqrt(2.)
    w = (B[side]-B[mirror]).T/np.sqrt(2.)
    zero = np.zeros_like(q)
    return np.block([[q,zero],[zero,w]]), np.block([[w,zero],[zero,q]])


def paired_multipliers(psi,nx):
    first = psi[:nx*nx//2].reshape(nx,-1)
    return np.tile(np.column_stack([first,first[:,::-1]]).ravel(),2)


def check_curvature(U):
    """Compare both iteration formulas with Tr(Z^-1 Zi Z^-1 Zj) directly."""
    n = len(U)
    V = np.tile(np.eye(n//2),(1,2))
    V = np.vstack((V,1j*V))
    psi = -1j + 1e-4*(np.sin(np.arange(n))+1j*np.cos(np.arange(n)))
    Z = herm(U*psi)
    assert np.linalg.eigvalsh(Z)[0]>0
    invZ = np.linalg.inv(Z)
    M = invZ @ herm(U[None,:,:]*V[:,None,:])
    true = np.einsum("ijk,lkj->il",M,M).real
    def err(old):
        return np.linalg.norm(true-barrier_hessian(V,invZ,U,posted=old))/np.linalg.norm(true)
    assert err(False)<1e-10
    return dict(posted_relative_error=err(True), corrected_relative_error=err(False))


def global_current(Ue,Uo,se,oe):
    """The active dual eigenvector in these cases is in the odd sector.

    At beta>0 let t=alpha/beta. For real H,A and o=i*c*conj(s),
    optimizing the common scale gives beta=c/sqrt(1+t^2). Try the endpoint
    t at which A_odd+t H_odd first becomes singular. Sufficient conditions
    for this endpoint choice are checked by a matching witness below.
    """
    lam,V = eigh(Uo.real,Uo.imag)
    assert lam[0]<0
    t = -1/lam[0]
    beta = (8/K**2)/np.hypot(1,t)
    psi = beta*(t-1j)
    Z = herm(psi*Ue)
    assert np.linalg.eigvalsh(Z)[0]>0
    x = .5*np.linalg.solve(Z,oe+np.conj(psi)*se)
    surplus = (np.vdot(se,x)-np.vdot(x,Ue@x)).imag
    assert surplus>=0
    # V is normalized in the real-power metric. The odd current has no
    # overlap with the source, the objective or the even current globally.
    y = np.sqrt(surplus)*V[:,0]
    return psi,x,y


def local_lift(Ue,Uo,se,oe,psi):
    """Refine the complementary odd subspace of a pixel dual.

    The primal PSD slack is supported in two almost-null directions of
    the odd block. Eliminate their orthogonal complement to make the
    Schur complement F and solve F=0 together with all pixel balances.
    """
    n = len(se)
    M = n//2
    eigenvalues, V = np.linalg.eigh(herm(Uo*psi))
    if not (eigenvalues[1]<1e-6*eigenvalues[2]):
        raise ValueError("The assumed two-dimensional active space needs rechecking")
    B,D = V[:,:2],V[:,2:]
    masks = np.tile(np.eye(M),(1,2))
    v = np.vstack([masks,1j*masks])
    Zi = herm(Uo[None,:,:]*v[:,None,:])
    E = np.array([[[1.,0.],[0.,0.]], [[0.,0.],[0.,1.]],
                  [[0.,1.],[1.,0.]], [[0.,1j],[-1j,0.]]])
    E[2:] /= np.sqrt(2.)
    coeff = None
    for _ in range(8):
        Ze,Zo = herm(Ue*psi),herm(Uo*psi)
        z = oe+psi.conj()*se
        p = .5*np.linalg.solve(Ze,z)
        diff = se-Ue.conj().T@p
        L = D.conj().T@Zo@D
        Q = B-D@np.linalg.solve(L,D.conj().T@Zo@B)
        F = herm(B.conj().T@Zo@Q)
        Fe = np.einsum("lij,ji->l",E,F).real
        J = np.einsum("lij,kji->kl",E,Q.conj().T@Zi@Q).real
        ge = (v @ (diff.conj()*p)).real
        if coeff is None:
            coeff = np.linalg.lstsq(J,ge,rcond=None)[0]
        T = np.einsum("k,kij->ij",coeff,E)
        grad = ge-J@coeff
        S = np.linalg.cholesky(T)
        if np.max(abs(grad))<1e-10 and np.linalg.norm(Fe)<1.e-13:
            return psi,p,Q@S
        # Curvature of the even dual minus Tr(T F) in the odd nullspace.
        W = .5*(diff[:,None]*v.conj().T-Ue@(p[:,None]*v.T))
        H = 2*np.real(W.conj().T@np.linalg.solve(Ze,W))
        Zp = D.conj().T@Zi@Q@S
        for i in range(2):
            Y = Zp[:,:,i].T
            H += 2*np.real(Y.conj().T@np.linalg.solve(L,Y))
        mat = np.block([[H,-J],[J.T,np.zeros((4,4))]])
        step = np.linalg.solve(mat,-np.r_[grad,Fe])
        psi = psi+step[:n]@v
        coeff = coeff+step[n:]
    raise RuntimeError("Pixel lift failed its residual check")


def checked_pair(U,s,o,b,psi,p,Y,global_only):
    """Store an approximate primal solution and an interior dual candidate."""
    if global_only:
        p = p*np.conj(np.vdot(s,p)/np.vdot(p,U@p))
    C = (s-U.conj().T@p).conj()*p-np.sum((U.conj().T@Y).conj()*Y,axis=1)
    if global_only:
        residual = abs(C.sum())/max(1.,abs(np.vdot(s,p)))
    else:
        residual = max(abs(C.reshape(2,-1).sum(axis=0)))
    # The shift is a real-power multiplier. The increase in Z is at least
    # shift*b I in exact arithmetic and restores a positive numerical margin.
    shift = 1.e-13/b
    psi = psi-1j*shift
    Z = herm(U*psi)
    z = o+np.conj(psi)*s
    margin = np.linalg.eigvalsh(Z)[0]
    upper = 1.+.25*np.vdot(z,np.linalg.solve(Z,z)).real
    lower = 1.+np.vdot(o,p).real
    gap = (upper-lower)/lower
    if not (residual<1e-8 and margin>1e-14 and -1.e-7<gap<1e-5):
        raise ArithmeticError(f"Failed bound check {residual}, {margin}, {gap}")
    return dict(primal=lower,dual=upper,relative_gap=gap,shift=shift,Zmin=margin,
                residual=residual,p=encoded(p),Y=encoded(Y),psi=encoded(psi))


def initial_guess(previous,nx):
    """Interpolate a full pixel multiplier onto one half of a finer grid."""
    n = previous["nx"]
    z = np.array(previous["pixel"]["psi"])
    v = (z[0]+1j*z[1])[:n*n].reshape(n,n)
    old = (np.arange(n)+.5)/n
    new = (np.arange(nx)+.5)/nx
    x,y = np.meshgrid(new,new[:nx//2],indexing="ij")
    interp = RegularGridInterpolator((old,old),v,bounds_error=False,fill_value=None)
    return np.tile(interp((x,y)).ravel(),2)


def run_point(nx,loss,previous=None):
    G,s,o = te_square(.8,nx,.03)
    chi = 5.+1j*loss
    b = -(1./chi).imag
    U = np.conj(1/chi)*np.eye(len(s))-G.conj().T
    Q,P = parity(nx)
    Ue,Uo = Q.T@U@Q,P.T@U@P
    se,oe = Q.T@s,Q.T@o
    psi,x,y = global_current(Ue,Uo,se,oe)
    g = checked_pair(U,s,o,b,psi*np.ones(len(s)),Q@x+P@y,np.zeros((len(s),0)),True)

    masks = np.tile(np.eye(nx*nx//2),(1,2))
    zero = np.zeros_like(se)
    if previous is not None and previous["nx"]==nx:
        # Continue the complementary solution in loss on this mesh.
        v = initial_guess(previous,nx)+1j*previous["pixel"]["shift"]
    else:
        options = dict(max_iter=55,barrier_schedule=(1.,1e-1,1e-2,1e-3,1e-4,1e-5,
                                                     1e-6,1e-7,1e-8,1e-9,1e-10,1e-11))
        if previous is not None:
            options = dict(psi0=initial_guess(previous,nx)-.1j,max_iter=25,
                           barrier_schedule=tuple(.04*10.**np.arange(0,-9,-1)))
        out = solve_dual_certified([Ue,Uo],[se,zero],[oe,zero],[np.zeros_like(Ue)]*2,
                                   masks,c0=1.,**options)
        v = out["psi"]
    psi,p,Y = local_lift(Ue,Uo,se,oe,v)
    loc = checked_pair(U,s,o,b,paired_multipliers(psi,nx),Q@p,P@Y,False)
    ratio = g["primal"]/loc["dual"]
    print(f"nx={nx} loss={loss:g} Bg={g['primal']:.8g} Bl={loc['dual']:.8g} "
          f"ratio={ratio:.6g} relative gaps={g['relative_gap']:.3g},{loc['relative_gap']:.3g}",
          flush=True)
    return dict(nx=nx,L=.8,d=.03,chi_re=5.,chi_im=loss,global_balance=g,pixel=loc,
                ratio_low=ratio,ratio_high=g["dual"]/loc["primal"])


def extend(rows,n):
    previous = next(r for r in rows if r["nx"]==8 and r["chi_im"]==.01)
    for loss in (.01,.001,.0001):
        previous = run_point(n,loss,previous)
        rows.append(previous)


def main():
    # Nonuniform multiplier chosen to exercise mixed real/imaginary derivatives.
    G,_,_ = te_square(.8,6,.03)
    U = np.conj(1/(5.+.01j))*np.eye(len(G))-G.conj().T
    Q,_ = parity(6)
    curvature = check_curvature(Q.T@U@Q)
    print(curvature,flush=True)
    rows = [run_point(n,loss) for n in (6,8) for loss in (.01,.001,.0001)]
    for n in (10,12):
        extend(rows,n)
    save("review_te_lifts.json",dict(curvature=curvature,rows=rows))


if __name__=="__main__":
    main()
