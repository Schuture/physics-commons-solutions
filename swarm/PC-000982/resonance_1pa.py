"""Mean resonant action jump for the local model of solution.md, section 4.

J_r = 0, dJ/dt = eps*(F + 2*eta*Re[(g + B@J)*exp(i*s*chi)]),
dchi/dt = w@J.  F and w are constant and alpha = w@F != 0.
The phase label is the incoming quadratic phase intercept.  The coefficient
of eps*eta**2 is a sum of an action-gradient and a phase-feedback term.
This module does not match a generic Kerr inspiral across a resonance.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import fresnel

BASE = Path(__file__).resolve().parent


def fresnel_I_s(tau: np.ndarray | float, s_alpha: float):
    """Integral of exp(i*s_alpha*u**2/2) from -infinity to tau."""
    if s_alpha == 0:
        raise ValueError("The frequency sweep must be nonzero.")
    k = np.sqrt(abs(s_alpha) / np.pi)
    S, C = fresnel(k * np.asarray(tau))
    val = (0.5 + C + 1j * np.sign(s_alpha) * (0.5 + S)) / k
    return complex(val) if np.ndim(tau) == 0 else val


def _inputs(F, w, g, B, s):
    F, w = (np.atleast_1d(np.asarray(v, float)) for v in (F, w))
    g = np.atleast_1d(np.asarray(g, complex))
    B = np.atleast_2d(np.asarray(B, complex))
    n = F.size
    if F.shape != (n,) or g.shape != (n,) or w.shape != (n,) or B.shape != (n, n):
        raise ValueError("Expected F, w, g of length n and an n by n gradient B.")
    if not all(np.all(np.isfinite(v)) for v in (F, w, g, B)):
        raise ValueError("All coefficients must be finite.")
    if not isinstance(s, (int, np.integer)) or s <= 0 or w @ F == 0:
        raise ValueError("Require a positive harmonic number and a nonzero sweep.")
    return F, w, g, B


def affine_drift(F, w, g, B, s=1):
    """Return coefficients multiplying eps*eta**2 for one positive harmonic.

    B[i,j] = d g_i / d J_j. g and B exclude the bookkeeping factor eta.
    For a finite family, sum over distinct s after combining equal harmonics.
    """
    F, w, g, B = _inputs(F, w, g, B, s)
    alpha = float(w @ F)
    c = w @ g
    h = B @ F
    d = w @ h
    scale = 2 * np.pi / abs(s * alpha)
    action = scale * (B @ g.conj()).real
    phase_h = -(scale / alpha) * (h * c.conjugate()).real
    phase_d = -(scale / alpha) * (g * d.conjugate()).real
    phase = phase_h + phase_d
    return dict(alpha=alpha, c=c, h=h, d=d, action=action, phase_h=phase_h,
                phase_d=phase_d, phase=phase, total=action + phase)


def analytical_jumps_single_mode(
    alpha, beta, g_s, gp_s, omega_grad, omega_hess, F0, Fp0, F0_jac,
    chi0, s=1, g_s_grad=None,
):
    """Original calling convention, restricted to constant F and linear omega.

    The matrix g_s_grad, when supplied, determines all action derivatives,
    including the slope B@F. Otherwise gp_s supplies the slope and the
    action-gradient and total coefficients are unknown (None). The 2s
    term named grad_2s is only the action-gradient contribution. Inputs
    g_s, gp_s and g_s_grad must use the same normalization for eta.
    """
    if any(np.any(np.asarray(v) != 0) for v in (beta, omega_hess, Fp0, F0_jac)):
        raise ValueError("Only constant F and linear detuning are supported.")
    F, w, g, B = _inputs(F0, omega_grad, g_s,
                         np.zeros((np.size(g_s),) * 2) if g_s_grad is None
                         else g_s_grad, s)
    if not np.isclose(alpha, w @ F, rtol=1e-11, atol=0):
        raise ValueError("alpha must equal omega_grad @ F0.")
    a = s * alpha
    phase = np.exp(1j * s * chi0)
    I = np.sqrt(2 * np.pi / abs(a)) * np.exp(1j * np.sign(a) * np.pi / 4)
    c = w @ g
    L2 = (2j / a) * I / np.sqrt(2)
    if g_s_grad is None:
        action = total = grad_h2 = None
        h = np.atleast_1d(np.asarray(gp_s, complex))
        feedback = -(2*np.pi/(alpha*abs(a))) * (h*c.conjugate() + g*(w@h).conjugate()).real
    else:
        D = affine_drift(F, w, g, B, s)
        action, feedback, total = D["action"], D["phase"], D["total"]
        grad_h2 = 2 * np.real((B @ g) * phase**2 * (1j * np.pi / a))
    return dict(
        I_a=I, dJ_05=2 * np.real(g * phase * I),
        dJ_10_grad_DC=action, dJ_10_phase_DC=feedback, dJ_10_DC=total,
        dJ_10_grad_2s=grad_h2,
        dJ_05_eta2_2s=2 * np.real(1j * s * g * c * phase**2 * L2),
        dJ_05_eta2_shift_DC=-(2 / alpha) * np.real(g * c.conjugate() * I),
    )


def test_cases():
    """The first two cases exercise both feedback terms with nonzero c and h."""
    F = np.array([-1., -0.4])
    w = np.array([1.2, -0.7])
    g1 = 0.8 + 0.3j
    g_null = np.array([g1, -w[0]*g1/w[1]])
    b = np.array([0.6-0.2j, -0.3+0.5j])
    b_orth = b - (b @ F) * F/(F @ F)
    return {
        "scalar": ([1.], [1.], [g1], [[0.6-0.2j]], 1),
        "vector": (F, w, [g1, 0.2-0.5j],
                   [[0.6-0.2j, -0.3+0.5j], [0.1+0.4j, 0.7-0.2j]], 2),
        "null_only_at_crossing": ([1., 0.], [1., 0.], [0., 1.],
                                  [[1., 0.], [0., 0.25]], 1),
        "null_everywhere": (F, w, g_null, np.outer(g_null, b), 1),
        "null_orthogonal": (F, w, g_null, np.outer(g_null, b_orth), 1),
    }


def _moment_check(F, w, g, B, s, L, power):
    """Independent finite-window coefficient from the zeroth and second moments.

    For the Gaussian, W = exp[-(tau/T)**2], z = T**(-2)-i*s*alpha/2.
    For the eighth-power taper integrate in panels by Gauss-Legendre.
    """
    F, w, g, B = _inputs(F, w, g, B, s)
    a = s * (w @ F)
    T = L / np.sqrt(abs(a))
    if power == 2:
        z = 1 / T**2 - 0.5j * a
        M0 = np.sqrt(np.pi / z)
        M2 = M0 / (2 * z)
    else:
        nodes, weights = np.polynomial.legendre.leggauss(24)
        # Positive half-line through 2T. Use evenness for the other half.
        n = int(np.ceil(L**2))
        x = ((np.arange(n)[:, None] * 2 + 1 + nodes) * T/n)
        q = (weights * (2*T/n)) * np.exp(-(x/T)**power + 0.5j*a*x*x)
        M0, M2 = np.sum(q), np.sum(q * x*x)
    return np.real((B @ g.conj()) * abs(M0)**2
                   + 1j*s*((B@F) * (w@g).conjugate() * M2*M0.conjugate()
                           - g*(w@B@F).conjugate() * M0*M2.conjugate()))


def paired_ode(F, w, g, B, s=1, *, eps=1e-3, eta=0.004, L=16.,
               nphase=16, power=8, rtol=2e-12, atol=2e-14):
    """Integrate the nonlinear action and phase equations for B and -B.

    The states are u=J/sqrt(eps)-F*tau and psi=chi-chi0-alpha*tau^2/2.
    Average uniformly in the incoming phase and difference opposite slopes.
    This cancels the finite-window mean at order sqrt(eps)*eta^2 before
    dividing by eps*eta^2. The code below uses no jump formula.
    """
    F, w, g, B = _inputs(F, w, g, B, s)
    if eps <= 0 or eta <= 0 or L <= 0 or nphase <= 4*s or nphase % 2 or power not in (2, 8):
        raise ValueError("Require positive eps, eta and L, even nphase > 4s and power 2 or 8.")
    delta = np.sqrt(eps)
    alpha = w @ F
    T = L / np.sqrt(abs(s * alpha))
    limit = (6.5 if power == 2 else 2.) * T
    phases = 2 * np.pi * np.arange(nphase) / nphase
    signs = np.array([1., -1.])[:, None, None]
    shape = (2, nphase, F.size + 1)

    def rhs(tau, state):
        z = state.reshape(shape)
        u, psi = z[..., :-1], z[..., -1]
        theta = s * (phases + 0.5*alpha*tau**2 + psi)
        amp = g + delta * signs * ((F*tau + u) @ B.T)
        out = np.empty_like(z)
        win = np.exp(-(tau/T)**power)
        out[..., :-1] = 2*eta*win * (amp * np.exp(1j*theta)[..., None]).real
        out[..., -1] = u @ w
        return out.ravel()

    sol = solve_ivp(rhs, (-limit, limit), np.zeros(np.prod(shape)), method="DOP853",
                    t_eval=[limit], rtol=rtol, atol=atol, max_step=0.2/np.sqrt(abs(s*alpha)))
    if not sol.success:
        raise RuntimeError(sol.message)
    u = sol.y[:, -1].reshape(shape)[..., :-1]
    # Preserve the individual means in physical action units for inspection.
    mean_jump = delta * u.mean(axis=1)
    D = (mean_jump[0] - mean_jump[1]) / (2 * eps * eta**2)
    return dict(eps=eps, eta=eta, L=L, nphase=nphase, power=power,
                rtol=rtol, atol=atol, mean_jump_plus=mean_jump[0].tolist(),
                mean_jump_minus=mean_jump[1].tolist(), drift=D.tolist())


def _relative(x, ref):
    return float(np.linalg.norm(np.asarray(x) - ref) / np.linalg.norm(ref))


def _pairs(z):
    """Represent a complex scalar or array as (..., real/imaginary) in JSON."""
    return np.stack([np.real(z), np.imag(z)], axis=-1).tolist()


def verify_resonance_matching_ode():
    """Compare direct phase averages, finite-window moments and Abel limits."""
    records = {}
    for name, args in test_cases().items():
        F, w, g, B, s = args
        D = affine_drift(*args)
        target = D["total"]
        print(f"{name}: action={D['action']}, phase={D['phase']}, sum={target}")
        cases = dict(
            inputs=dict(F=np.asarray(F).tolist(), w=np.asarray(w).tolist(),
                        g_re_im=_pairs(g), B_re_im=_pairs(B), s=s),
            alpha=D["alpha"], c_re_im=_pairs(D["c"]), h_re_im=_pairs(D["h"]),
            d_re_im=_pairs(D["d"]),
            **{k: D[k].tolist() for k in ("action", "phase_h", "phase_d", "phase", "total")},
        )
        rows = []
        def run(**kwargs):
            row = paired_ode(*args, **kwargs)
            window = _moment_check(*args, row["L"], row["power"])
            row.update(window_limit=window.tolist(),
                       window_rel=_relative(window, target),
                       ode_rel_window=_relative(row["drift"], window),
                       ode_rel=_relative(row["drift"], target))
            print(f"  L={row['L']:g} eta={row['eta']:g} eps={row['eps']:g}"
                  f" n={row['nphase']} power={row['power']} D={row['drift']}"
                  f" rel={row['ode_rel']:.3g} vs window={row['ode_rel_window']:.3g}")
            return row

        # Holding the window fixed, the leading contamination is even in eta.
        for eta in (0.008, 0.004, 0.002):
            rows.append(run(eta=eta))
        extrap = (4*np.asarray(rows[-1]["drift"]) - rows[-2]["drift"]) / 3
        cases.update(eta_sweep=rows, extrapolated=extrap.tolist(),
                     extrapolated_rel=_relative(extrap, target),
                     extrapolated_rel_window=_relative(extrap, rows[-1]["window_limit"]))
        print(f"  eta -> 0: {extrap}, rel={cases['extrapolated_rel']:.3g}")
        if name in ("scalar", "vector"):
            cases["controls"] = dict(
                window_8=run(L=8., eta=0.002),
                window_12=run(L=12., eta=0.002),
                gaussian=run(L=3., eta=0.002, power=2),
                phase_grid=run(nphase=32, eta=0.002),
                lower_eps=run(eps=2.5e-4, eta=0.002),
                tighter=run(rtol=4e-13, atol=4e-15, eta=0.002),
            )
        records[name] = cases
    return records


if __name__ == "__main__":
    results = verify_resonance_matching_ode()
    (BASE / "data").mkdir(exist_ok=True)
    (BASE / "data/resonance_checks.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n")
