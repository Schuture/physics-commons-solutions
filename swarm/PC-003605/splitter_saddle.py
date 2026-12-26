"""Numerical primal/dual checks for the finite disk splitter.

The rank-one radiation direction is isolated before forming each dual
Hessian. This lets us resolve very small errors without subtracting an
order-one squared target norm from an order-one quadratic form. All
complex arrays are saved as separate real and imaginary parts.
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve, null_space


def encoded(a):
    a = np.asarray(a)
    return [a.real.tolist(), a.imag.tolist()]


def refine(blocks, mt, b, k, ell, shell, initial=None):
    """Find a dual stationary point and check its maximizing currents.

    The returned values are for the negative-error QCQP with the sign
    reversed. The global constraint sums all radial entries. The shell
    constraints sum all angular orders at each radial entry.
    """
    U, S, _, O, weights, _, rho = blocks
    n = len(S[0])
    target = 1./np.sqrt(2*mt+1)
    basis = []
    for m, (u,s,w) in enumerate(zip(U,S,weights)):
        a = np.sqrt(2*np.pi*k**2*rho[m])
        d = (target if m<=mt else 0.)-float(m==0)
        # In this R=lambda/4 test, J_m(k*r) is positive for every sample.
        q = np.sqrt(np.diag(O[m]).real)/a
        Q = np.column_stack([q, null_space(q[None,:])])
        assert np.allclose(O[m], a*a*np.outer(q,q), rtol=1e-12, atol=1e-18)
        basis.append((u,s,w,Q,a,d))

    # The real-only multiplier is a useful scale. Let the uniform imaginary
    # multiplier have its own direction since it multiplies W + b I.
    uniform = np.ones(n)
    scale = 2*np.pi*k**2*ell
    if shell:
        zero_mean = null_space(uniform[None,:]).T
        V = scale*np.vstack([1j*b*zero_mean, b*np.eye(n), -1j*uniform])
    else:
        V = scale*np.array([b*uniform, -1j*uniform])
    psi = -1j*uniform*scale if initial is None else initial.copy()

    def evaluate(psi, derivatives=False):
        err = 0.
        C = np.zeros(n,complex)
        currents = []
        zmin = np.inf
        if derivatives:
            hess = np.zeros((len(V),len(V)))
        for u,s,w,Q,a,d in basis:
            ud = u*psi[None,:]
            Z = Q.T @ (.5*(ud+ud.conj().T)) @ Q
            Z[0,0] += a*a
            cf = cho_factor(Z,lower=True)
            if not derivatives:
                zmin = min(zmin, np.linalg.eigvalsh(Z)[0])
            if d == 0.:
                currents.append(np.zeros(n,complex))
                continue
            z = Q.T @ (s*psi.conj())
            z[0] -= 2j*d*a
            y = cho_solve(cf,z*.5)
            p = Q @ y
            currents.append(p)
            err += w*abs(1j*a*y[0]-d)**2
            diff = s-u.conj().T @ p
            C += w*diff.conj()*p
            if derivatives:
                B = .5*Q.T @ (diff[:,None]*V.conj().T-u @ (p[:,None]*V.T))
                hess += 2*w*np.real(B.conj().T @ cho_solve(cf,B))
        value = -err + (psi @ C).real
        if derivatives:
            return value, (V @ C).real, hess
        return value, err, C, zmin, currents

    # Interior Newton, with a diagonal rescaling and backtracking. For a
    # large shell gap a barrier iterate provides a better initial point.
    for it in range(30):
        D, grad, H = evaluate(psi, True)
        sc = 1/np.sqrt(H.diagonal())
        A = H*sc[:,None]*sc[None,:]
        step = -np.linalg.solve(A+1.e-14*np.eye(len(sc)), sc*grad)*sc
        dec = -step @ grad
        if dec < abs(D)*1e-23:
            break
        for length in 2.**(-np.arange(40)):
            trial = psi+length*(step @ V)
            try:
                value = evaluate(trial)[0]
            except np.linalg.LinAlgError:
                continue
            if value <= D-.01*length*dec+1e-10*abs(D):
                psi = trial
                break
        else:
            break

    D, err, C, zmin, p = evaluate(psi)
    residual = np.max(abs(C)) if shell else abs(C.sum())
    rel_gap = abs(D+err)/err
    if not (zmin>0 and err>0 and residual<1e-8 and rel_gap<1e-6):
        raise ValueError(f"unresolved saddle at M_t={mt}, shell={shell}, "
                         f"min eigenvalue={zmin}, balance={residual}, gap={rel_gap}")
    return dict(dual_error=-D, current_error=err, relative_difference=rel_gap,
                max_balance=residual, Zmin=zmin, psi=encoded(psi), currents=encoded(p))

