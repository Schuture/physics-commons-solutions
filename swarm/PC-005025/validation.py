"""Independent numerical consistency checks on the two reductions and solver kernels.

These tests check implementations. The actual feasibility argument is in
verify.py and does not rely on any residual passing a numerical threshold.
"""

from itertools import product
import json
from study import DATA, SIZES, save

import numpy as np
import scipy.sparse.linalg as sla

from maxwell_qcqp import build_2d_tm_qcqp, eval_binary_design
from reduced import eliminate, Barrier, cone_data
from reference import polarization, herm, slack
from verify import FieldData, lower_bound, require


def original_moments(prob):
    """Numerically map the stored higher-rank moments to the original SDP.

    This checks normalization, indexing and constraint conventions, independently
    of the field Schur assembly. The positive-definiteness test is separate.
    """
    N, n = prob["N"], prob["n"]
    D, Q = prob["design_idx"], prob["nd_idx"]
    m = len(D)
    file = DATA / "study" / f"reference_{N:02d}_1.json"
    record = json.loads(file.read_text())
    with np.load(file.with_suffix(".npz"), allow_pickle=False) as archive:
        T = archive["T"]
    K, h, _ = polarization(prob)
    eta = (np.diag(K @ T) / h).conj()
    Y = np.block([[T, eta[:, None]], [eta.conj()[None, :], np.ones((1, 1))]])
    rhs = np.zeros((n, m + 1), dtype=complex)
    rhs[D, np.arange(m)] = 1
    rhs[:, -1] = prob["xi"]
    lift = np.zeros((n + 1, m + 1), dtype=complex)
    lift[:-1, :] = np.linalg.solve(prob["Lbg"].toarray(), rhs)
    lift[-1, -1] = 1
    X = lift @ Y @ lift.conj().T

    def residual(key, indices):
        return np.column_stack((prob[key][indices].toarray(), -prob["xi"][indices]))

    A, B, E = residual("L0", D), residual("L1", D), residual("Lbg", Q)
    power = np.vdot(prob["c_obj"], X[:-1, -1]).real
    # The raw candidate lower value can be below vacuum on the smallest grid.
    results = dict(
        normalization=abs(X[-1, -1] - 1),
        design=np.max(abs(np.diag(B @ X @ A.conj().T))),
        shell_linear=np.max(abs(E @ X[:, -1])),
        shell_squared=np.max(abs(np.diag(E @ X @ E.conj().T))),
        shell_redundant=abs(np.trace((E @ X)[:, Q]).imag),
        power=abs(power - record["cert"]["moment_lower"]),
    )
    require(max(results.values()) < 1e-9, f"full moment mapping at N={N}: {results}")
    return dict(N=N, **{k: float(v) for k, v in results.items()})


def check_cone(prob, p, y, x, pol, U, expected):
    # Undo svec from first principles and evaluate the real quadratic form.
    _, cost, C, b = cone_data(prob if pol else p, pol)
    z = np.r_[y, U]
    S = b - C @ z
    w = np.r_[x.real, x.imag, 1.0]
    j, i = np.tril_indices(len(w))
    value = np.dot(S, w[i] * w[j] * np.where(i == j, 1.0, np.sqrt(2.0)))
    return max(abs(cost @ z - U), abs(value - expected)) / max(1.0, abs(expected))


def test(N):
    prob = build_2d_tm_qcqp(N)
    D, Q = prob["design_idx"], prob["nd_idx"]
    m = len(D)
    p = eliminate(prob)
    K, h, c = polarization(prob)
    L = prob["Lbg"]
    F = L[Q][:, Q].tocsc()
    G = sla.splu(F)
    J = L[Q][:, D]
    rng = np.random.default_rng(5025 + N)
    x = rng.normal(size=m) + 1j * rng.normal(size=m)
    psi = np.zeros(prob["n"], complex)
    psi[D] = x
    psi[Q] = G.solve(prob["xi"][Q] - J @ x)
    residual = L @ psi - prob["xi"]
    r = residual[D]
    t = (prob["L1"] @ psi - prob["xi"])[D]
    f = np.vdot(prob["c_obj"], psi).real
    red = dict(
        shell=np.max(abs(residual[Q])),
        design_air=np.max(abs(r - (p.A @ x - p.b))),
        design_material=np.max(abs(t - (p.B @ x - p.b))),
        polar_material=np.max(abs(t - (K @ r - h))),
        field_power=abs(f - p.f0 - np.vdot(p.c, x).real),
        polar_power=abs(f - 1 - np.vdot(c, r).real),
        vacuum=np.max(abs(p.A @ prob["E_vac"][D] - p.b)),
    )
    # Slater point plus a small real perturbation to check signs and conjugates.
    oracle = Barrier(p)
    A, B = p.A.toarray(), p.B.toarray()
    y = p.slater() + 1.0e-5 * rng.normal(size=2 * m)
    d = y[:m] - 1j * y[m:]
    U = 3.5
    expected = U - f + np.real(d @ (r.conj() * t))
    if N <= 8:
        red["field_real_cone"] = check_cone(prob, p, y, x, False, U, expected)
        red["polar_real_cone"] = check_cone(prob, p, y, r, True, U, expected)
    H = herm(A.conj().T @ (d[:, None] * B))
    mu = 0.01
    val, state = oracle.evaluate(y, mu)
    require(state is not None, "perturbed Slater point")
    grad = oracle.derivative(state, mu)
    C = oracle.K
    rows, cols = C.ldl.indices, np.repeat(np.arange(m), np.diff(C.ldl.indptr))
    red["H"] = np.max(abs(H[rows, cols] - C.hr - 1j * C.hm))
    inv = np.linalg.inv(H)
    tr = np.diag(B @ inv @ A.conj().T)
    red["trace_relative"] = np.max(abs(C.tr - tr)) / max(1.0, np.max(abs(tr)))
    # Also test the legacy single-contraction convenience API on the same
    # complex, nonsymmetric row products and nontrivial permutation.
    scale = rng.normal(size=m) + 1j * rng.normal(size=m)
    args = []
    for M in (p.A, p.B):
        args.extend((M.indptr, M.indices, M.data.real.copy(), M.data.imag.copy()))
    bc = C.ldl.batch_quad_inv(*args, scale.real.copy(), scale.imag.copy())
    red["batch_relative"] = np.max(abs(bc - (scale * tr).real)) / max(
        1.0, np.max(abs(scale * tr))
    )
    g = -(A.conj().T @ (d * p.b) + B.conj().T @ (d.conj() * p.b) + p.c) / 2
    red["linear_solve"] = np.max(abs(H @ state[1] + g))
    dense = (
        p.f0 - y[:m] @ (abs(p.b) ** 2) + np.vdot(g, inv @ g).real - mu * np.linalg.slogdet(H)[1]
    )
    red["barrier"] = abs(val - dense)
    v = rng.normal(size=2 * m)
    v /= np.linalg.norm(v)
    dt = 2.0e-6
    deriv = (oracle.evaluate(y + dt * v, mu)[0] - oracle.evaluate(y - dt * v, mu)[0]) / (2 * dt)
    diff = abs(deriv - v @ grad) / max(1.0, abs(deriv))
    require(max(red.values()) < 1.0e-9 and diff < 1.0e-6, f"failed test N={N} {red}, {diff}")
    return dict(N=N, **{k: float(v) for k, v in red.items()}, gradient_relative=float(diff))


def rejection_tests():
    import portable

    rec = json.loads((DATA / "study" / "reference_03_1.json").read_text())
    data = portable.green(3)
    T = portable.read_moment(DATA / "study" / "reference_03_1.npz", 9)
    invalid = 0
    for run in (
        lambda: FieldData(2).bound(np.zeros(8)),
        lambda: lower_bound(2, 1.0e4 * np.eye(4)),
        lambda: portable.dual(data, rec["y"], rec["cert"]["lower"] - 1e-6),
        lambda: portable.primal(data, T, rec["cert"]["upper"] + 1e-6),
    ):
        try:
            run()
        except (ArithmeticError, np.linalg.LinAlgError):
            invalid += 1
    require(invalid == 4, "an invalid witness was accepted")
    return invalid


def newton_dual_consistency(prob):
    """Cross-check saved dense Newton dual multipliers across polarization and field forms."""
    N = prob["N"]
    ref = json.loads((DATA / "study" / f"reference_{N:02d}_1.json").read_text())
    nw = json.loads((DATA / "study" / f"newton_{N:02d}_1.json").read_text())
    require(nw["y"] == ref["y"] and nw["cert"]["upper"] == ref["cert"]["upper"], f"newton!=ref N={N}")
    A, h, q = polarization(prob)
    y = np.asarray(nw["y"], dtype=float)
    Z = slack(np.r_[y, 1.0], A, h, q)
    H, g = Z[:-1, :-1], Z[:-1, -1]
    u_polar = float(1.0 + np.vdot(g, np.linalg.solve(H, g)).real)
    p = eliminate(prob)
    _, state = Barrier(p).evaluate(y, 0.0)
    require(state is not None, f"newton dual not strict in field form N={N}")
    u_field = state[2]
    diff = abs(u_polar - u_field) / max(1.0, abs(u_field))
    cert_diff = abs(u_field - nw["cert"]["upper"]) / max(1.0, abs(nw["cert"]["upper"]))
    require(diff < 1e-11 and cert_diff < 1e-11, f"newton dual mismatch N={N}: {diff}, {cert_diff}")
    return dict(N=N, polar_vs_field_rel=float(diff), field_vs_cert_rel=float(cert_diff))


if __name__ == "__main__":
    p = build_2d_tm_qcqp(2)
    values = {
        "".join(map(str, b)): eval_binary_design(p, np.array(b, dtype=bool))[0]
        for b in product(range(2), repeat=4)
    }
    require(
        max(values, key=values.get) == "0000" and abs(values["0000"] - 1) < 1.0e-12,
        "exhaustive binary check",
    )
    cases = [test(n) for n in SIZES]
    record = dict(
        enumeration_N2=values,
        checks=cases,
        lifted_checks=[original_moments(build_2d_tm_qcqp(n)) for n in SIZES],
        newton_dual_checks=[newton_dual_consistency(build_2d_tm_qcqp(n)) for n in SIZES],
        rejected_bad_witnesses=rejection_tests(),
    )
    save(DATA / "supplemental_checks.json", record)
    print(json.dumps(record, indent=2))
