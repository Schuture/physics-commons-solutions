"""Paired harmonic Wilson loops for PC-012516.

Both reduced eigenproblems are diagonalized. Neither phase is inferred from
the other. The harmonic index increases from -M to M. 'shift' is the delay
of the centre of material 1 in units of the period, as in the original
Toeplitz convention. The time-domain cell starts at the other centre.
"""
import numpy as np
from scipy.linalg import eig


def toeplitz_step(v1, v2, frac1, M, shift=0.0):
    """Fourier multiplication matrix for a delayed rectangular pulse."""
    ix = np.arange(-M, M + 1)
    k = ix[:, None] - ix[None, :]
    pulse = frac1 * np.sinc(frac1 * k)
    if shift in (0, 0.5):
        phase = 1 if shift == 0 else np.where(k % 2, -1, 1)
    else:
        phase = np.exp(2j * np.pi * shift * k)
    return (v1 - v2) * pulse * phase + v2 * np.eye(ix.size)


def _pair(K, previous, choice):
    """Use Euclidean unit right vectors and algebraic left rows with L R = 1."""
    lam, left, right = eig(K, left=True, right=True, check_finite=False)
    if previous is None:
        i = choice(lam)
    else:
        i = int(np.argmax(abs(previous @ right)))
    r, l = right[:, i], left[:, i].conj()
    sep = np.min(abs(np.delete(lam, i) - lam[i]))
    return lam[i], l / (l @ r), r, float(sep), lam


def _end_shift(r):
    # Omega -> Omega+G maps the old coefficient r[n+1] to r'[n].
    return np.r_[r[1:], 0j]


def _angle(path, min_sep):
    """Last point is an independent seam test, excluded from the product."""
    z0, _, r0 = path[0]
    zend, _, rend = path[-1]
    seam = _end_shift(r0)
    links = np.array([x[1] @ y[2] for x, y in zip(path[:-2], path[1:-1])]
                     + [path[-2][1] @ seam])
    alignment = float(abs(np.vdot(rend, seam)) / np.linalg.norm(seam))
    closed = alignment >= .99 and abs(zend-z0) <= min_sep / 100
    phase = distance = None
    if closed:
        if np.any(np.abs(links) < 1e-12):
            raise ValueError("unresolved overlap in Wilson loop")
        phase = float(-np.angle(np.prod(links / abs(links))) / np.pi)
        if phase <= -1.0 + 1e-13:
            phase += 2
        distance = min(abs(phase), abs(abs(phase) - 1))
    return {
        "theta_over_pi": phase, "dist_to_quantized": distance,
        "seam_ok": bool(closed),
        "min_step_overlap": float(np.min(abs(links))),
        "closure_overlap": float(abs(links[-1])),
        "endpoint_eigenvalue_error": float(abs(zend - z0)),
        "endpoint_alignment": alignment,
        "end_w2_real": float(zend.real), "end_w2_imag": float(zend.imag),
        "edge_w2_real": float(z0.real), "edge_w2_imag": float(z0.imag),
    }


def _compare(T, M, N_om, alpha, rank, build, model, integrate=False, report_open=False):
    """Independent continuation in both fields. Check that they agree in w^2."""
    G = 2 * np.pi / T
    omegas = np.linspace(-G / 2, G / 2, N_om + 1) - 1j * alpha
    ns = np.arange(-M, M + 1)
    first, magnetic = [], []
    min_sep = min_self = min_den = np.inf
    pair_err = spectrum_err = asym = map_err = 0.0
    connection = []

    def seed(evs):
        eligible = evs.real > (0.02 if model == "E" else 0.1)
        if model == "E":
            eligible &= abs(evs.imag) < 2.0
        ids = np.flatnonzero(eligible)
        return ids[np.argsort(evs[ids].real)[rank]]

    for j, omega in enumerate(omegas):
        d = omega + G * ns
        # K_first=A B and K_H=B A, built independently of their eigensolvers.
        K, KH, A, denom_sv = build(d)
        z, l, r, sep, ev = _pair(K, first[-1][1] if j else None, seed)
        zh, lh, rh, seph, evh = _pair(
            KH, magnetic[-1][1] if j else None, lambda v: np.argmin(abs(v - z)))
        first.append((z, l, r))
        magnetic.append((zh, lh, rh))
        pair_err = max(pair_err, abs(z - zh))
        diffs = abs(ev[:, None] - evh[None, :])
        spectrum_err = max(spectrum_err, diffs.min(axis=0).max(), diffs.min(axis=1).max())
        min_sep = min(min_sep, sep, seph)
        min_self = min(min_self, abs(rh @ rh))
        min_den = min(min_den, denom_sv)
        asym = max(asym, np.linalg.norm(KH.T - KH) / np.linalg.norm(KH))
        v = A @ rh
        if np.linalg.norm(v) > 1e-9:
            map_err = max(map_err, np.linalg.norm(v - r * np.vdot(r, v)) / np.linalg.norm(v))
        if integrate and j < N_om:
            # A=D for Lorentz. Integrate only well-resolved, shifted contours.
            if model != "E" or alpha <= 0:
                raise ValueError("D inverse used only off the real axis")
            connection.append(lh @ (rh / d))

    one, two = _angle(first, min_sep), _angle(magnetic, min_sep)
    seam_ok = one["seam_ok"] and two["seam_ok"]
    if (pair_err > 1e-7 or min_sep < 1e-7 or one["seam_ok"] != two["seam_ok"] or
            (not seam_ok and not report_open)):
        raise ValueError(f"unmatched or open band at alpha={alpha}, M={M}, N={N_om}")
    checks = {
        "max_pair_error": float(pair_err),
        "max_spectrum_set_error": float(spectrum_err),
        "min_w2_separation": float(min_sep),
        "min_abs_hTh": float(min_self),
        "max_H_transpose_residual": float(asym),
        "max_map_residual": float(map_err),
        "min_material_singular_value": float(min_den) if model == "E" else None,
    }
    if integrate and seam_ok:
        correction = float(-G * np.mean(connection).imag / np.pi)
        delta = one["theta_over_pi"] - two["theta_over_pi"]
        checks.update(connection_integral_pi=correction,
                      connection_error_pi=float(abs((delta - correction + 1) % 2 - 1)))
    return {model: one, "H": two, "checks": checks}


def compare_lorentz(T=4., w0_1=1.5, w0_2=2.5, frac1=.5, g=0., sig=0., wp=1.,
                    alpha_cbz=0., M=14, N_om=160, shift=0., band_rank=1, integrate=False,
                    report_open=False):
    W = toeplitz_step(w0_1**2, w0_2**2, frac1, M, shift)
    I = np.eye(2 * M + 1)

    def build(d):
        lorentz = W - np.diag(d*d + 1j*g*d)
        sv = np.linalg.svd(lorentz, compute_uv=False)[-1]
        eps = I + wp**2 * np.linalg.inv(lorentz)
        B = d[:, None] * eps + 1j * sig * I
        return d[:, None] * B, B * d[None, :], np.diag(d), sv

    return _compare(T, M, N_om, alpha_cbz, band_rank, build, "E", integrate, report_open)


def compare_dispersionless(T, eps1, eps2, frac1, g_unif, sig_c, alpha_cbz=0.,
                           M=14, N_om=160, shift=0., band_rank=1):
    eps = toeplitz_step(eps1, eps2, frac1, M, shift)
    loss = 1j * (g_unif * np.eye(2*M + 1) + sig_c * np.linalg.inv(eps))

    def build(d):
        A, B = eps * d[None, :], np.diag(d) + loss
        return A @ B, B @ A, A, np.inf

    return _compare(T, M, N_om, alpha_cbz, band_rank, build, "d")


def zak_lorentz_K2(T, w0_1, w0_2, frac1, g, sig=0., wp=1., alpha_cbz=0.,
                   M=14, N_om=180, shift=0., band_rank=0, field="E"):
    """Original one-field interface, extended to H. Use compare_lorentz for both."""
    ans = compare_lorentz(T, w0_1, w0_2, frac1, g, sig, wp, alpha_cbz,
                          M, N_om, shift, band_rank)[field]
    w = np.sqrt(complex(ans["edge_w2_real"], ans["edge_w2_imag"]))
    return dict(ans, w_edge_real=float(w.real), w_edge_imag=float(w.imag))


def zak_dispersionless_K2(T, eps1, eps2, frac1, g_unif, sig_c, alpha_cbz=0.,
                          M=14, N_om=160, shift=0., band_rank=1, field="d"):
    ans = compare_dispersionless(T, eps1, eps2, frac1, g_unif, sig_c,
                                 alpha_cbz, M, N_om, shift, band_rank)[field]
    k = np.sqrt(complex(ans["edge_w2_real"], ans["edge_w2_imag"]))
    return dict(ans, k_edge_real=float(k.real), k_edge_imag=float(k.imag))


def benchmark_phases():
    """Original cutoff, matched contours, plus one-parameter refinements."""
    rows = []

    def compute(g, kind, M=14, N=160, shift=0.):
        alpha = 0. if kind == "real" else g / 4
        p = compare_lorentz(g=g, alpha_cbz=alpha, M=M, N_om=N, shift=shift,
                            integrate=(N >= 640 and g > 0 and alpha > 0), report_open=(kind == "real"))
        e, h = p["E"], p["H"]
        rec = dict(series=kind, g=g, alpha=alpha, M=M, N_omega=N, shift=shift,
                   seam_ok=e["seam_ok"], theta_E_pi=e["theta_over_pi"], theta_H_pi=h["theta_over_pi"],
                   d_E_pi=e["dist_to_quantized"], d_H_pi=h["dist_to_quantized"],
                   min_link_E=e["min_step_overlap"], min_link_H=h["min_step_overlap"],
                   seam_alignment_E=e["endpoint_alignment"], seam_alignment_H=h["endpoint_alignment"],
                   seam_w2_error=e["endpoint_eigenvalue_error"],
                   edge_w2_real=e["edge_w2_real"], edge_w2_imag=e["edge_w2_imag"],
                   end_w2_real=e["end_w2_real"], end_w2_imag=e["end_w2_imag"],
                   connection_integral_pi=None, connection_error_pi=None)
        rec.update(p["checks"])
        rows.append(rec)
        phase_msg = (f"E={rec['theta_E_pi']:+.9f}  H={rec['theta_H_pi']:+.3e} (pi)"
                     if rec["seam_ok"] else "no phase assigned (endpoint mismatch)")
        print(f"  {kind:9s} g={g:.2f}  alpha={alpha:.4f}  shift={shift}  "
              f"M={M:2} N={N:4}  {phase_msg}")

    for g in [0., .02, .05, .10, .15, .25]:
        compute(g, "main")
        compute(g, "delayed", shift=.5)
        if 0 < g <= .10:
            compute(g, "real")
    # On the real contour the same rank label can trace a different path
    # or fail to return. Store seam diagnostics, suppress any open-loop angle.
    compute(.15, "real", 14, 1280)
    compute(.25, "real")
    compute(.25, "real", 20, 640)
    # Additional grid for the phase comparison between the requested points.
    for i in range(2, 26):
        if i not in [2, 5, 10, 15, 25]:
            compute(i/100, "sweep")
    for g in [.05, .25]:
        for M, N in [(8, 160), (20, 160), (14, 80), (14, 320), (14, 640), (20, 640)]:
            compute(g, "refine", M, N)

    controls = []
    for gu, sc, al in [(0., 0., 0.), (.6, 0., 0.), (.6, 0., .3), (1.2, 0., .6),
                       (0., .6, 0.), (0., .6, .2)]:
        p = compare_dispersionless(1., 1., 3., .5, gu, sc, al)
        controls.append(dict(g_unif=gu, sig_c=sc, alpha=al, **p))
    return {"lorentz": rows, "dispersionless": controls}
