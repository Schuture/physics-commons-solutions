"""Exact shell reduction and two solvers for the same local Maxwell SDP."""

import math
import time
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from spchol_z import ReducedMatrix, History
from verify import field_order


@dataclass
class Reduced:
    N: int
    A: sp.csr_matrix
    B: sp.csr_matrix
    b: np.ndarray
    c: np.ndarray
    f0: float
    s: complex

    def slater(self):
        d = 1j / self.s
        return np.r_[np.full(len(self.b), d.real), np.full(len(self.b), -d.imag)]


def eliminate(prob):
    """Remove all non-design fields, including their lifted fluctuations.

    A = L_DD - J^T F^{-1}J, b = -J^T F^{-1}xi_Q. Only perimeter
    columns of J are nonzero, so a dense solve on the shell by these
    columns still uses O(N^2) storage for fixed shell width.
    """
    if prob["dim"] != 2 or prob["objective"] != "ldos":
        raise ValueError("the revised benchmark uses 2D dipole power")
    L = prob["Lbg"]
    D, Q = prob["design_idx"], prob["nd_idx"]
    m = len(D)
    F = L[Q][:, Q].tocsc()
    J = L[Q][:, D].tocsc()
    rim = np.flatnonzero(np.diff(J.indptr))
    J = J[:, rim]
    Y = sla.splu(F).solve(np.column_stack((J.toarray(), prob["xi"][Q])))
    U = J.T @ Y
    rr, cc = np.meshgrid(rim, rim, indexing="ij")
    T = U[:, :-1]
    T = (T + T.T) / 2
    S = sp.csr_matrix((T.ravel(), (rr.ravel(), cc.ravel())), shape=(m, m))
    A = (L[D][:, D] - S).tocsr()
    B = (A - prob["sc"] * sp.eye(m, format="csr")).tocsr()
    b = np.zeros(m, complex)
    b[rim] = -U[:, -1]
    c = 1j * b.conj() / prob["P_vac"]
    f0 = float(np.vdot(prob["c_obj"][Q], Y[:, -1]).real)
    A.sort_indices()
    B.sort_indices()
    return Reduced(prob["N"], A, B, b, c, f0, prob["sc"])


class Barrier:
    """Evaluate the Schur objective and gradient without a dense inverse."""

    def __init__(self, p):
        self.p = p
        self.m = len(p.b)
        self.K = ReducedMatrix(p.A, p.B, field_order(p.N))
        self.AH = p.A.conj().T.tocsr()
        self.b2 = np.abs(p.b) ** 2
        self.factors = self.gradients = 0

    def evaluate(self, y, mu):
        p, m = self.p, self.m
        d = y[:m] - 1j * y[m:]
        self.factors += 1
        ok, ld, _, _ = self.K.factor(d)
        if not ok:
            return math.inf, None
        g = -(self.AH @ (y[:m] * p.b)) + 0.5 * ((p.s * d).conj() * p.b - p.c)
        x = self.K.ldl.solve(-g)
        f = float(p.f0 - y[:m] @ self.b2 - np.vdot(g, x).real)
        return f - mu * ld, (d, x, f)

    def derivative(self, state, mu):
        p = self.p
        d, x, _ = state
        self.gradients += 1
        r0 = p.A @ x - p.b
        v = -(r0.conj() * (r0 - p.s * x) + mu * self.K.traces(d))
        return np.concatenate((v.real, v.imag))


def solve_sparse(p, target=1.0e-4, keep=60, inner=1000, verbose=False, mu_end=None):
    """RDLB-LDL on the exactly reduced field problem. No finite rho.

    The barrier schedule is a heuristic. The output is a candidate dual
    vector. A separate verifier establishes feasibility and objective error.
    """
    m = len(p.b)
    oracle = Barrier(p)
    pairs = History(2 * m, keep)
    y = p.slater()
    mu = 0.05
    floor = target / m if mu_end is None else mu_end
    if not 0 < floor <= mu:
        raise ValueError("bad barrier floor")
    history = []
    its = 0
    while True:
        pairs.clear()
        phi, state = oracle.evaluate(y, mu)
        if state is None:
            raise ArithmeticError("no positive barrier iterate")
        grad = oracle.derivative(state, mu)
        stop = "cap"
        for k in range(inner):
            if np.max(abs(grad)) <= max(0.2 * target, 0.01 * mu):
                stop = "gradient"
                break
            v = pairs.direction(grad)
            slope = float(grad @ v)
            if slope >= 0:
                pairs.clear()
                continue
            step = 1.0
            for _ in range(45):
                ty = y + step * v
                tphi, tstate = oracle.evaluate(ty, mu)
                if tphi <= phi + 1.0e-4 * step * slope:
                    break
                step *= 0.5
            else:
                if pairs.used:
                    pairs.clear()
                    continue
                stop = "line search"
                break
            tg = oracle.derivative(tstate, mu)
            pairs.update(ty - y, tg - grad)
            grad, y, phi, state = tg, ty, tphi, tstate
            its += 1
        _, x, f = state
        power = float(p.f0 + np.vdot(p.c, x).real)
        h = dict(
            mu=mu,
            steps=its,
            dual=f,
            trial_power=power,
            stop=stop,
            gradient=float(np.max(abs(grad))),
            internal_gap=abs(f - power) / max(1.0, abs(f)),
        )
        history.append(h)
        if verbose:
            print(h, flush=True)
        if mu <= floor:
            break
        mu = max(floor, mu * 0.2)
    L = oracle.K.ldl
    return dict(
        y=y,
        raw=f,
        status="Candidate",
        iters=its,
        history=history,
        factors=oracle.factors,
        gradients=oracle.gradients,
        nnzH=L.nnz_orig,
        nnzL=L.nnzL,
        max_col=L.max_col,
        target=target,
        keep=keep,
        inner=inner,
        mu_end=floor,
    )


def svec(Z):
    """Real quadratic lift with one (real) homogeneous coordinate."""
    m = len(Z) - 1
    H, g = Z[:m, :m], Z[:m, m]
    W = np.empty((2 * m + 1, 2 * m + 1))
    W[:m, :m] = W[m : 2 * m, m : 2 * m] = H.real
    W[:m, m : 2 * m], W[m : 2 * m, :m] = -H.imag, H.imag
    W[:m, -1] = W[-1, :m] = g.real
    W[m : 2 * m, -1] = W[-1, m : 2 * m] = g.imag
    W[-1, -1] = Z[-1, -1].real
    j, i = np.tril_indices(2 * m + 1)
    v = W[i, j]
    v[i != j] *= math.sqrt(2.0)
    return v


def cone_data(p, polar=False):
    """Clarabel input: b-Ax is the svec of U e e^T + sum y_i F_i - C."""
    if polar:
        from reference import polarization

        G, h, c = polarization(p)
        m = len(h)
        a = np.column_stack((np.eye(m), np.zeros(m)))
        b = np.column_stack((G, -h))
        f0 = 1.0
    else:
        m = len(p.b)
        a = np.column_stack((p.A.toarray(), -p.b))
        b = np.column_stack((p.B.toarray(), -p.b))
        f0, c = p.f0, p.c
    Z = np.zeros((m + 1, m + 1), complex)
    Z[-1, -1] = -f0
    Z[:m, -1], Z[-1, :m] = -c / 2, -c.conj() / 2
    rhs = svec(Z)
    cols = []
    for r in (1.0, -1j):
        for i in range(m):
            X = r * np.outer(a[i].conj(), b[i])
            cols.append(-svec((X + X.conj().T) / 2))
    q = np.zeros(2 * m + 1)
    q[-1] = 1.0
    e = np.zeros_like(rhs)
    e[-1] = -1.0
    op = sp.csc_matrix(np.column_stack(cols + [e]))
    return sp.csc_matrix((len(q), len(q))), q, op, rhs


def solve_clarabel(
    p, tol=1.0e-6, verbose=False, polar=False, merge="clique_graph", compact=True
):
    import clarabel

    t = time.perf_counter()
    P, q, op, rhs = cone_data(p, polar)
    opt = clarabel.DefaultSettings()
    opt.max_threads = 1
    opt.verbose = verbose
    opt.chordal_decomposition_enable = merge != "off"
    opt.chordal_decomposition_merge_method = merge if merge != "off" else "none"
    opt.chordal_decomposition_compact = compact
    opt.tol_gap_abs = opt.tol_gap_rel = opt.tol_feas = tol
    start = time.perf_counter()
    solver = clarabel.DefaultSolver(P, q, op, rhs, [clarabel.PSDTriangleConeT(len(q))], opt)
    result = solver.solve()
    end = time.perf_counter()
    return dict(
        y=np.array(result.x[:-1]),
        raw=float(result.obj_val),
        raw_other=float(result.obj_val_dual),
        status=str(result.status),
        iters=result.iterations,
        r_prim=result.r_prim,
        r_dual=result.r_dual,
        cone=len(q),
        rows=op.shape[0],
        nnz=op.nnz,
        tol=tol,
        model_wall=start - t,
        ipm_wall=end - start,
        polar=polar,
        merge=merge,
        compact=compact,
    )
