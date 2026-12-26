"""Test 1C. Locate the turning point of the periodic Einstein-scalar branch.

The continuation provides a bracket. Within it, use m = mean(psi) as a
local coordinate and solve the constraints afresh at every root trial.
Only the x-dependent W^x sector is used, as in the original experiment.
"""
import numpy as np
from scipy.linalg import eigvals, eigvalsh, lu_factor, lu_solve
from scipy.optimize import brentq


def spec_ops_1d(N, L=2.0 * np.pi):
    x = np.linspace(0.0, L, N, endpoint=False)
    dx = L / N
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    F = np.fft.fft(np.eye(N), axis=0)
    Finv = np.fft.ifft(np.eye(N), axis=0)
    D1 = (Finv @ (1j * k[:, None] * F)).real
    D2 = (Finv @ (-(k ** 2)[:, None] * F)).real
    return x, k, D1, D2


class FoldProblem:
    """Collocation equations for Test 1C, with the linear momentum solve eliminated."""

    def __init__(self, N):
        self.N = N
        x, _, self.D1, self.D2 = spec_ops_1d(N)
        self.fp2 = (0.4 * np.cos(x))**2
        self.dphi = 0.15 * np.cos(x)
        self.c1 = -0.5 * self.fp2 - 8*np.pi * self.dphi**2
        self.att2 = 2 * 0.15**2   # A_TT^{yz}=A_TT^{zy}=0.15
        # Same shortest-distance profile as the original test, continuous
        # but with a small first-derivative jump at the periodic seam x=0.
        self.g = np.exp(-0.5 * ((x - np.pi) / 0.55)**2)
        self.op = (4.0/3.0) * self.D2 - np.diag(self.fp2)
        self.lu = lu_factor(self.op)

    def evaluate(self, z):
        """Return H, its full derivatives and the fields at z=(psi, lambda)."""
        p, lam = z[:-1], z[-1]
        if np.min(p) <= 0 or lam < 0:
            raise ValueError("Left the positive-psi, nonnegative-lambda test domain")
        Pi = -np.sqrt(0.01 + 2*lam*self.g)
        S = -Pi * self.dphi
        c5 = (2.0/3.0) * (-6.0)**2 - 16*np.pi * (0.5 * Pi**2 + 0.2)
        rhs = 8*np.pi * p**6 * S
        W = lu_solve(self.lu, rhs)
        Wp = self.D1 @ W
        A2 = (8.0/3.0) * Wp**2 + 2*self.fp2 * W**2 + self.att2
        H = 8*(self.D2 @ p) - self.c1*p - c5*p**5 + p**(-7)*A2
        M = self.op @ W - rhs
        # L holds W fixed. J differentiates H(p, W(p,lambda), lambda).
        q = self.c1 + 5*c5*p**4 + 7*p**(-8)*A2
        L = -8*self.D2 + np.diag(q)
        B = (16.0/3.0) * Wp[:, None] * self.D1 + np.diag(4*self.fp2*W)
        Wp_jac = lu_solve(self.lu, np.diag(48*np.pi * p**5 * S))
        J = -L + p[:, None]**(-7) * (B @ Wp_jac)
        dS = -self.dphi * self.g / Pi
        Wlam = lu_solve(self.lu, 8*np.pi * p**6 * dS)
        Hlam = 16*np.pi * p**5 * self.g + p**(-7) * (B @ Wlam)
        return dict(H=H, M=M, J=J, Hlam=Hlam, L=L, W=W, A2=A2, S=S,
                    c5=c5, B=B, Wpsi=Wp_jac)

    def hessian_direction(self, z, fields, u):
        """D_psi^2 H[u,u] for the reduced equation, at fixed lambda."""
        p = z[:-1]
        w1 = fields["Wpsi"] @ u
        w2 = lu_solve(self.lu, 240*np.pi * p**4 * fields["S"] * u**2)
        dA2 = fields["B"] @ w1
        ddA2 = (fields["B"] @ w2 + (16.0/3.0)*(self.D1 @ w1)**2
                + 4*self.fp2*w1**2)
        return ((-20*fields["c5"]*p**3 + 56*p**(-9)*fields["A2"]) * u**2
                - 14*p**(-8)*u*dA2 + p**(-7)*ddA2)

    def bordered(self, fields, normal):
        """Jacobian of (H, <normal,z>), using the grid mean in the psi block."""
        A = np.empty((self.N + 1, self.N + 1))
        A[:-1, :-1] = fields["J"]
        A[:-1, -1] = fields["Hlam"]
        A[-1] = normal
        A[-1, :-1] /= self.N
        return A

    def correct(self, guess, normal, target):
        """Newton solve on a hyperplane, e.g. fixed lambda or fixed mean."""
        z = guess.copy()
        for _ in range(15):
            fields = self.evaluate(z)
            residual = np.r_[fields["H"], inner(normal, z) - target]
            A = self.bordered(fields, normal)
            dz = np.linalg.solve(A, -residual)
            # Guard the equation residual as well as the update. At high
            # N the cancellation in D2 @ psi can cost a few 1e-12.
            if np.max(np.abs(dz)) < 1e-12 and np.max(np.abs(residual)) < 1e-10:
                return z, fields
            z += dz
        raise RuntimeError(f"N={self.N}: Newton corrector did not converge")

    def describe(self, z, fields):
        """Record raw conformal residuals and eigenvalues with least real part."""
        p, lam = z[:-1], z[-1]
        mu_L = eigvalsh(fields["L"])
        ev = eigvals(-fields["J"])
        ev = ev[np.argsort(ev.real)]
        E = np.mean(4*(self.D1 @ p)**2 + 0.5*self.c1*p**2
                    + (fields["c5"]*p**6 + fields["A2"]*p**(-6)) / 6)
        return {
            "lam": float(lam), "psi_mean": float(np.mean(p)),
            "psi_max": float(np.max(p)), "psi_min": float(np.min(p)),
            "vol_ratio": float(np.mean(p**6)), "E_LY": float(E),
            "mu1_L": float(mu_L[0]), "mu2_L": float(mu_L[1]),
            "mu1_S": float(ev[0].real), "mu1_S_imag": float(ev[0].imag),
            "mu2_S_real": float(ev[1].real),
            "P_net": float(np.mean(fields["S"])), "W_mean": float(np.mean(fields["W"])),
            "H_max": float(np.max(np.abs(fields["H"]))),
            "M_max": float(np.max(np.abs(fields["M"]))),
        }

    def trace(self, ds, last_step):
        """Pseudo-arclength predictor and corrector, starting at lambda=0.05."""
        z = np.r_[np.ones(self.N), 0.05]
        tangent = np.r_[np.zeros(self.N), 1.0]
        z, fields = self.correct(z, tangent, 0.05)
        states, samples = [], []
        for step in range(last_step + 1):
            states.append(z)
            samples.append(dict(step=step, **self.describe(z, fields)))
            if step == last_step:
                break
            # The last equation fixes orientation relative to the old tangent.
            t = np.linalg.solve(self.bordered(fields, tangent), np.r_[np.zeros(self.N), 1.0])
            tangent = t / np.sqrt(inner(t, t))
            prediction = z + ds*tangent
            z, fields = self.correct(prediction, tangent, inner(tangent, prediction))
        return states, samples


def inner(a, b):
    return float(np.mean(a[:-1]*b[:-1]) + a[-1]*b[-1])


def midpoint_residuals(p, w, lam):
    """Check the trigonometric interpolants halfway between collocation nodes.

    Differentiate the interpolants and evaluate all prescribed coefficients
    at the new points. Do not solve for W again or interpolate the residual.
    """
    n = len(p)
    x = 2*np.pi*(np.arange(n) + 0.5)/n
    k = np.arange(n//2 + 1)
    phase = np.exp(1j*k*np.pi/n)

    def shifted(y, order=0):
        # irfft takes the real part of the shifted Nyquist coefficient.
        return np.fft.irfft(np.fft.rfft(y)*phase*(1j*k)**order, n=n)

    pm, wm = shifted(p), shifted(w)
    fp2 = (0.4*np.cos(x))**2
    dphi = 0.15*np.cos(x)
    Pi = -np.sqrt(0.01 + 2*lam*np.exp(-0.5*((x-np.pi)/0.55)**2))
    A2 = (8/3)*shifted(w, 1)**2 + 2*fp2*wm**2 + 2*0.15**2
    H = (8*shifted(p, 2) + pm*(0.5*fp2 + 8*np.pi*dphi**2)
         - pm**5*(24 - 16*np.pi*(0.5*Pi**2 + 0.2)) + pm**(-7)*A2)
    M = (4/3)*shifted(w, 2) - fp2*wm + 8*np.pi*pm**6*Pi*dphi
    return {"H_max": float(np.max(np.abs(H))), "M_max": float(np.max(np.abs(M)))}


def refine(problem, states, samples, ds, *, save_fields=False):
    """Bracket the first sign change and root-find in m, not in lambda."""
    idx = next(i for i in range(1, len(samples))
               if samples[i-1]["mu1_S"] > 0 >= samples[i]["mu1_S"])
    z0, z1 = states[idx-1], states[idx]
    m0, m1 = np.mean(z0[:-1]), np.mean(z1[:-1])
    if not m0 < m1:
        raise RuntimeError("Expected increasing mean(psi) on the bracket")
    normal = np.r_[np.ones(problem.N), 0.0]
    rhs_m = np.r_[np.zeros(problem.N), 1.0]

    def at_mean(m):
        # Linear interpolation is only an initial guess for the corrector.
        guess = z0 + (z1-z0)*((m-m0)/(m1-m0))
        return problem.correct(guess, normal, m)

    def eigenvalue(m):
        z, fields = at_mean(m)
        ev = eigvals(-fields["J"])
        first = ev[np.argmin(ev.real)]
        if abs(first.imag) > 1e-8:
            raise RuntimeError("The eigenvalue tracked here must be real")
        return float(first.real)

    def slope(m):
        _, fields = at_mean(m)
        return float(np.linalg.solve(problem.bordered(fields, normal), rhs_m)[-1])

    # The Schur zero defines our estimate. Also check d(lambda)/dm = 0
    # using a bordered solve that does not require an eigensystem.
    m = brentq(eigenvalue, m0, m1, xtol=1e-13, rtol=1e-13)
    m_turn = brentq(slope, m0, m1, xtol=1e-13, rtol=1e-13)
    z, fields = at_mean(m)
    fold = problem.describe(z, fields)
    lam_turn = float(at_mean(m_turn)[0][-1])
    if abs(fold["mu1_S"]) > 1e-8 or abs(m_turn-m) > 1e-9:
        raise RuntimeError("Schur zero and tangent check did not agree")

    # At the root, right null vector u has mean 1. With left null vector
    # l of Euclidean norm 1, lam'' = -(l.H_pp[u,u])/(l.H_lam).
    left, singular, right_t = np.linalg.svd(fields["J"])
    u = right_t[-1] / np.mean(right_t[-1])
    ell = left[:, -1]
    denominator = float(ell @ fields["Hlam"])
    numerator = float(ell @ problem.hessian_direction(z, fields, u))
    curvature = -numerator / denominator
    if singular[-2] < 1e-6 or abs(denominator) < 1e-6 or curvature >= 0:
        raise RuntimeError("Expected a simple maximum on the discrete branch")
    h = 0.001
    left_lam, right_lam = (float(at_mean(m + d)[0][-1]) for d in (-h, h))
    if max(left_lam, right_lam) >= fold["lam"]:
        raise RuntimeError("Neighboring corrected states did not confirm a maximum")
    sampled = max(samples, key=lambda pt: pt["lam"])
    result = {
        "N": problem.N, "ds": ds, "n_points": len(samples),
        "lam_crit": fold["lam"], "psi_max_at_fold": fold["psi_max"],
        "mu1_L_at_fold": fold["mu1_L"], "mu1_S_at_fold": fold["mu1_S"],
        "mu1_S_imag_at_fold": fold["mu1_S_imag"],
        "mu2_S_real_at_fold": fold["mu2_S_real"],
        "H_max_at_fold": fold["H_max"], "M_max_at_fold": fold["M_max"],
        "midpoint_residuals": midpoint_residuals(z[:-1], fields["W"], z[-1]),
        "P_net_at_fold": fold["P_net"], "mean_psi_at_fold": float(m),
        "bracket": [{k: samples[j][k] for k in ("step", "lam", "psi_mean", "mu1_S")}
                    for j in (idx-1, idx)],
        "sampled_max": sampled, "lam_crit_minus_sample": fold["lam"] - sampled["lam"],
        "turning_check": {
            "mean_psi": float(m_turn), "lam": lam_turn,
            "dlam_dm_at_schur_zero": slope(m),
            "two_smallest_singular_values": [float(singular[-1]), float(singular[-2])],
            "abs_left_dot_Hlam": abs(denominator), "abs_left_dot_Hpp": abs(numerator),
            "d2lam_dm2": curvature,
            "h": h, "lam_minus": left_lam, "lam_plus": right_lam,
            "d2lam_dm2_centered": (left_lam - 2*fold["lam"] + right_lam)/h**2,
        },
    }
    if save_fields:
        # The coupled zero mode (u, v) and lowest fixed-W eigenfunction
        # can be checked directly using FFTs on these saved nodal values.
        e = np.linalg.eigh(fields["L"])[1][:, 0]
        result["fields_at_fold"] = {
            "psi": z[:-1].tolist(), "W": fields["W"].tolist(),
            "u": u.tolist(), "v": (fields["Wpsi"] @ u).tolist(),
            "e": (e/np.mean(e)).tolist(),
        }
    return result


def matched_pair(problem, states, samples, m_fold, lam=0.152):
    """Solve again at identical free data, starting on opposite sides of the turn."""
    normal = np.r_[np.zeros(problem.N), 1.0]
    pair = {"N": problem.N, "lam_pair": lam}
    for name, side in (("weak", -1), ("strong", 1)):
        indices = [i for i, pt in enumerate(samples) if side*(pt["psi_mean"]-m_fold) > 0]
        i = min(indices, key=lambda j: abs(samples[j]["lam"]-lam))
        guess = states[i].copy()
        guess[-1] = lam
        z, fields = problem.correct(guess, normal, lam)
        pt = problem.describe(z, fields)
        if abs(pt["lam"] - lam) > 1e-13 or side*pt["mu1_S"] >= 0:
            raise RuntimeError("Could not obtain the two branches at the chosen lambda")
        pt["fields"] = {"psi": z[:-1].tolist(), "W": fields["W"].tolist()}
        pair[name] = pt
    return pair


def run_fold_study():
    """Separate changes in the x grid and in the continuation step."""
    convergence = []
    for N in (32, 64, 96, 128):
        problem = FoldProblem(N)
        states, samples = problem.trace(ds=0.02, last_step=44)
        row = refine(problem, states, samples, ds=0.02, save_fields=(N == 128))
        convergence.append(row)

    pair = matched_pair(problem, states, samples, row["mean_psi_at_fold"])
    # Only the neighborhood of the turn is needed in the step study.
    step_checks = [row]
    for ds in (0.01, 0.005, 0.0025):
        zs, pts = problem.trace(ds, last_step=round(0.30/ds))
        step_checks.append(refine(problem, zs, pts, ds))
    return {
        "periodic_noncf_fold_convergence": convergence,
        "periodic_noncf_fold_step_check": [
            {k: r[k] for k in ("N", "ds", "bracket", "sampled_max", "lam_crit",
                               "lam_crit_minus_sample", "psi_max_at_fold",
                               "mu1_L_at_fold", "mu1_S_at_fold",
                               "H_max_at_fold", "M_max_at_fold")}
            for r in step_checks
        ],
        "matched_pair_example": pair,
        "periodic_noncf_fold_curve_sample": [
            p for p in samples if p["step"] % 4 == 0 or p["step"] in (10, 11)
        ],
    }
