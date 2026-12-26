"""Exact kinetic thermal-ion density response R(zeta_i) and strictly symmetric
passive rational (pole) approximations for the kinetic-Zakharov PDE solver.

For quasineutral beat perturbations (q, Omega) with Boltzmann electrons and
Maxwellian ions at temperature ratio tau = T_i / T_e:
    N_{q,Omega} = -R(zeta_i) * (|E|^2)_{q,Omega},
    R(zeta_i) = [1 + zeta_i Z(zeta_i)] / [tau + 1 + zeta_i Z(zeta_i)],
where zeta_i = Omega / (sqrt(2) * |q| * v_ti), Z(z) = i*sqrt(pi)*wofz(z),
and |E|^2 = W_elec / (n_e * T_e) (with E = E_env / sqrt(16*pi*n_e*T_e)).
"""
import numpy as np
from scipy.special import wofz
from scipy.optimize import least_squares

# Precomputed high-accuracy symmetric passive poles for tau = T_i / T_e = 1.0
# R(z) ≈ sum_{m=1}^{2K} r_m / (z - p_m), with exact R(-z) = R(z)*, Im(p_m) < 0,
# R(0) = 0.5, no 1/z tail, and exact asymptotic z^2 R(z) -> -0.5.
_HALF_POLES_K4 = np.array([
    +0.787324616342 - 0.504346408728j,
    +0.723862713483 - 1.338300309927j,
    +1.207245609569 - 0.450581202249j,
    +1.564119528131 - 0.522255990792j,
], dtype=np.complex128)

_HALF_RES_K4 = np.array([
    -0.014092908081 + 0.004667711379j,
    -0.177148120856 + 0.171294875081j,
    -0.077349877054 + 0.000465896535j,
    -0.100351198435 - 0.176428858896j,
], dtype=np.complex128)


def plasma_Z(z):
    return 1j * np.sqrt(np.pi) * wofz(z)


def R_exact(z, tau=1.0):
    z = np.asarray(z, dtype=np.complex128)
    g = 1.0 + z * plasma_Z(z)
    return g / (tau + g)


def get_poles_tau1_K4():
    p = np.concatenate([_HALF_POLES_K4, -np.conj(_HALF_POLES_K4)])
    r = np.concatenate([_HALF_RES_K4, -np.conj(_HALF_RES_K4)])
    return p, r


def fit_symmetric_poles(tau=1.0, K_pairs=3, seed=7):
    zp = np.concatenate(([0.0], np.geomspace(1e-3, 60.0, 120)))
    f = R_exact(zp, tau)
    wt = 1.0 + 0.5 * np.exp(-(zp / 2.5) ** 2)
    wt_hi = np.where(zp > 4.0, zp ** 2 / 40.0, 0.0)
    rng = np.random.default_rng(seed)
    best = None
    for tr in range(4):
        if tr == 0:
            a0 = np.linspace(0.3, 1.9, K_pairs)
            b0 = np.log(np.geomspace(0.3, 1.2, K_pairs))
            c0 = np.zeros(K_pairs)
            d0 = np.linspace(0.15, -0.15, K_pairs)
        else:
            a0 = np.sort(rng.uniform(0.1, 2.5, K_pairs))
            b0 = rng.uniform(np.log(0.2), np.log(2.0), K_pairs)
            c0 = rng.normal(0.0, 0.3, K_pairs)
            d0 = rng.normal(0.0, 0.3, K_pairs)
        x0 = np.column_stack([a0, b0, c0, d0]).ravel()
        lb = np.tile([0.0, np.log(0.08), -30.0, -30.0], K_pairs)
        ub = np.tile([8.0, np.log(10.0), 30.0, 30.0], K_pairs)

        def res(params):
            x = params.reshape(K_pairs, 4)
            p = x[:, 0] - 1j * np.exp(x[:, 1])
            r = x[:, 2] + 1j * x[:, 3]
            val = np.sum(
                r[None, :] / (zp[:, None] - p[None, :])
                - np.conj(r)[None, :] / (zp[:, None] + np.conj(p)[None, :]),
                axis=1,
            )
            df = (val - f) * wt
            dh = (val - f) * wt_hi
            c1 = 2.0 * np.sum(r.imag)
            c2 = 2.0 * np.sum((r * p).real) + 1.0 / (2.0 * tau)
            c0 = np.sum(-r / p + np.conj(r) / np.conj(p)).real - 1.0 / (1.0 + tau)
            return np.concatenate([df.real, df.imag, dh.real, dh.imag, [100.0 * c1, 100.0 * c2, 100.0 * c0]])

        sol = least_squares(res, x0, bounds=(lb, ub), max_nfev=1500)
        if best is None or sol.cost < best.cost:
            best = sol

    x = best.x.reshape(K_pairs, 4)
    p = x[:, 0] - 1j * np.exp(x[:, 1])
    r = x[:, 2] + 1j * x[:, 3]
    poles = np.concatenate([p, -np.conj(p)])
    residues = np.concatenate([r, -np.conj(r)])
    return poles, residues


def R_rational(z, poles, residues):
    z = np.asarray(z, dtype=np.complex128)
    return np.sum(residues[None, :] / (z[:, None] - poles[None, :]), axis=1)


def verify_poles(poles, residues, tau=1.0):
    zt = np.concatenate(([0.0], np.geomspace(1e-4, 200.0, 1000)))
    ft = R_exact(zt, tau)
    ff = R_rational(zt, poles, residues)
    yi = np.geomspace(1e-3, 10.0, 200)
    fi_e = R_exact(1j * yi, tau).real
    fi_f = R_rational(1j * yi, poles, residues).real
    return dict(
        n_poles=int(len(poles)),
        max_abs_err_real=float(np.max(np.abs(ff - ft))),
        max_im_err_real=float(np.max(np.abs(ff.imag - ft.imag))),
        max_abs_err_imag_axis=float(np.max(np.abs(fi_f - fi_e))),
        R0_fit=float(ff[0].real),
        R0_exact=float(1.0 / (1.0 + tau)),
        c1_tail=float(np.sum(residues).imag),
        c2_tail=float(np.sum(residues * poles).real),
        c2_exact=float(-1.0 / (2.0 * tau)),
        max_pole_im=float(np.max(poles.imag)),
    )


if __name__ == "__main__":
    p, r = get_poles_tau1_K4()
    print("K=4 (8 poles):", verify_poles(p, r, tau=1.0))
