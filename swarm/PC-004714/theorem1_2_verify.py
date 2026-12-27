#!/usr/bin/env python3
"""Numerical checks and non-vacuous NA < 1 pure-spaceplate comparisons for PC-004714."""
from pathlib import Path
import json
import math
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.integrate import quad
from scipy.optimize import brentq

try:
    from .exhibited_devices import bw_theorem1
except ImportError:
    from exhibited_devices import bw_theorem1

OUTPUT = Path(__file__).resolve().parent


def tmm_1d(z_eps, dz, w, c=1.0):
    k0 = w / c
    M = np.eye(2, dtype=np.complex128)
    for eps in z_eps:
        k = k0 * np.sqrt(eps + 0j)
        if abs(k * dz) < 1e-10:
            Mi = np.array([[1.0, dz], [-k**2 * dz, 1.0]], dtype=np.complex128)
        else:
            cs, sn = np.cos(k * dz), np.sin(k * dz)
            Mi = np.array([[cs, sn / k], [-k * sn, cs]], dtype=np.complex128)
        M = Mi @ M
    A = np.column_stack([M @ np.array([1.0, -1j * k0]), np.array([-1.0, -1j * k0])])
    B = np.column_stack([-M @ np.array([1.0, 1j * k0]), np.array([1.0, -1j * k0])])
    return la.solve(A, B)


def rcwa_2d_tm(eps_slices, dz, W, w, M_fourier, c=1.0, bloch=0.0):
    k0 = w / c
    ms = np.arange(-M_fourier, M_fourier + 1)
    nG = len(ms)
    ky = bloch + 2 * np.pi * ms / W
    kz_sq = k0**2 - ky**2 + 0j
    kz = np.sqrt(kz_sq)
    kz = np.where(np.imag(kz) < 0, -kz, kz)
    kz = np.where((np.abs(np.imag(kz)) < 1e-14) & (np.real(kz) < 0), -kz, kz)
    prop_idx = np.where(np.real(kz_sq) > 1e-14)[0]

    def redheffer(SA, SB):
        I = np.eye(nG, dtype=np.complex128)
        D1 = la.solve(I - SB[0] @ SA[3], I)
        D2 = la.solve(I - SA[3] @ SB[0], I)
        return (
            SA[0] + SA[1] @ D1 @ SB[0] @ SA[2],
            SA[1] @ D1 @ SB[1],
            SB[2] @ D2 @ SA[2],
            SB[3] + SB[2] @ D2 @ SA[3] @ SB[1],
        )

    Z = np.zeros((nG, nG), dtype=np.complex128)
    I = np.eye(nG, dtype=np.complex128)
    Stot = (Z, I, I, Z)
    Kz_mat = np.diag(kz)

    for eps_y in eps_slices:
        Ny = len(eps_y)
        ehat = np.fft.fft(eps_y) / Ny
        E = ehat[(ms[:, None] - ms[None, :]) % Ny]
        evals, Wmat = la.eig(k0**2 * E - np.diag(ky**2))
        q = np.sqrt(evals + 0j)
        q = np.where(np.imag(q) < 0, -q, q)
        q = np.where((np.abs(np.imag(q)) < 1e-14) & (np.real(q) < 0), -q, q)
        Pmat = np.diag(np.exp(1j * q * dz))
        Am = Kz_mat @ Wmat + Wmat @ np.diag(q)
        Bm = Kz_mat @ Wmat - Wmat @ np.diag(q)
        M_sys = np.block([[Am, Bm @ Pmat], [Bm @ Pmat, Am]])
        sol = la.solve(M_sys, np.hstack([np.vstack([2 * Kz_mat, Z]), np.vstack([Z, 2 * Kz_mat])]))
        cPL, cML = sol[:nG, :nG], sol[nG:, :nG]
        cPR, cMR = sol[:nG, nG:], sol[nG:, nG:]
        Stot = redheffer(Stot, (
            Wmat @ (cPL + Pmat @ cML) - I,
            Wmat @ (cPR + Pmat @ cMR),
            Wmat @ (Pmat @ cPL + cML),
            Wmat @ (Pmat @ cPR + cMR) - I,
        ))

    kzp = np.real(kz[prop_idx])
    sq = np.sqrt(kzp)
    S11 = (Stot[0][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S12 = (Stot[1][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S21 = (Stot[2][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S22 = (Stot[3][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    return np.block([[S11, S12], [S21, S22]]), ms[prop_idx], kzp


def count_2d_box(k, W, L, neumann=False):
    """q=0 counts of Eq. (8), rounding potential ties outwards."""
    m_max = int(np.ceil(k * W / (2 * np.pi)))
    p_max = int(np.ceil(k * L / np.pi))
    cnt = 0
    for m in range(-m_max, m_max + 1):
        for p in range(0 if neumann else 1, p_max + 1):
            value = (2 * np.pi * m / W)**2 + (np.pi * p / L)**2
            tol = 1e-12 * max(1., k**2)
            cnt += int(value <= k**2 + tol if neumann else value < k**2 - tol)
    return cnt


def sm_bw(R, NA, nmax, vgx_mode="sin"):
    """Shastri et al., arXiv:2201.11340 Eq. (3), Optica 9 Eq. (7).

    Air, minimum index 1, maximum relative permittivity contrast nmax**2-1.
    The two choices of v_gx/c are NA and 1. A nonpositive denominator
    imposes no finite delay-bandwidth constraint. NA=0 is excluded.
    """
    if not (0.0 < NA <= 1.0 and R >= 1.0 and nmax >= 1.0):
        raise ValueError("Use 0 < NA <= 1, R >= 1 and nmax >= 1")
    if vgx_mode not in ("sin", "c"):
        raise ValueError("vgx_mode must be 'sin' or 'c'")
    denominator = R - 1.0 if vgx_mode == "sin" else R * NA - 1.0
    if denominator <= 0.0:
        return np.inf
    return (nmax**2 - 1.0) / (2 * np.sqrt(3.0)) / denominator


def comparison_table():
    """All comparison rows for Section 6.2 (n_max=2, n_min=1, thick-slab limit, NA < 1)."""
    rows = []
    for r in (1, 1.5, 2, 3, 5, 10, 20, 40, 70, 100, 150, 200, 300, 500, 1000):
        row = {"R": r}
        for na, suffix in [(0.5, "NA05"), (0.8, "NA08")]:
            for mode in ["sin", "c"]:
                b = sm_bw(r, na, 2., mode)
                d = r - 1 if mode == "sin" else r * na - 1
                if d > 0:
                    assert np.isclose(b, np.sqrt(3) / (2 * d), rtol=2e-15, atol=0)
                else:
                    assert np.isinf(b)
                row[f"SM_{mode}_{suffix}"] = None if np.isinf(b) else float(b)
        if r > 1:
            row["Thm1_NA05_subW"] = bw_theorem1(r, 0.5, 2.0, 1.0, math.inf, 0.0)
            row["Thm1_NA05_W060"] = bw_theorem1(r, 0.5, 2.0, 1.0, math.inf, 0.60)
            row["Thm1_NA08_subW"] = bw_theorem1(r, 0.8, 2.0, 1.0, math.inf, 0.0)
        else:
            row["Thm1_NA05_subW"] = None
            row["Thm1_NA05_W060"] = None
            row["Thm1_NA08_subW"] = None
        rows.append(row)
    return rows


def fmt(value):
    return "—" if value is None else f"{value:.6f}"


def comparison_markdown(rows):
    out = [
        "| $R$ | SM, $u=s$ (both NA) | SM, $u=1$, NA 0.5 | Thm 1, NA 0.5 (1D / deep sub-$\\lambda$) | Thm 1, NA 0.5 ($W=0.60\\lambda_c$) | SM, $u=1$, NA 0.8 | Thm 1, NA 0.8 (1D / deep sub-$\\lambda$) |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        values = [row[k] for k in (
            "SM_sin_NA05", "SM_c_NA05", "Thm1_NA05_subW", "Thm1_NA05_W060",
            "SM_c_NA08", "Thm1_NA08_subW"
        )]
        out.append(f"| {row['R']} | " + " | ".join(map(fmt, values)) + " |")
    return "\n".join(out)


def sensitivity_rows():
    """Finite-thickness and finite-tolerance Theorem 1 bounds at R=100, nmax=2, nmin=1."""
    rows = []
    for L in [10, 50, 200, 1000]:
        for na in [0.5, 0.8]:
            for eta, eps in [(1.0, 0.0), (0.70, 0.15)]:
                rows.append({
                    "L_over_lamc": L, "NA": na, "eta": eta, "eps": eps,
                    "bw_upper_2d_box": bw_theorem1(100.0, na, 2.0, 1.0, L, 0.0, eta, eps, use_1d_dirichlet=False),
                    "bw_upper_1d_dir": bw_theorem1(100.0, na, 2.0, 1.0, L, 0.0, eta, eps, use_1d_dirichlet=True),
                })
    return rows


def sensitivity_markdown(rows):
    out = [
        "| $L/\\lambda_c$ | NA 0.5, $(\\eta,\\varepsilon)=(1,0)$ | NA 0.5, $(0.70,0.15)$ | NA 0.8, $(1,0)$ | NA 0.8, $(0.70,0.15)$ |",
        "|---:|---:|---:|---:|---:|",
    ]
    for g in range(0, len(rows), 4):
        s = rows[g:g + 4]
        out.append(
            f"| {s[0]['L_over_lamc']} | "
            + " | ".join(f"{r['bw_upper_2d_box']:.6f}" for r in s)
            + " |"
        )
    return "\n".join(out)


def comparison_plot(rows, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, FixedLocator, NullFormatter

    ink, muted = "#152b40", "#415973"
    teal, orange, purple, blue, crimson = "#007668", "#b14c0a", "#665298", "#185195", "#9e2a2b"
    plt.rcParams.update({"font.size": 10, "axes.labelsize": 11,
                         "font.family": "DejaVu Sans", "text.color": ink,
                         "axes.labelcolor": ink, "xtick.color": muted,
                         "ytick.color": muted, "axes.edgecolor": "#a2b4c0",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.4),
                                  gridspec_kw={"width_ratios": [1.22, 1.]})
    fig.subplots_adjust(left=.075, right=.975, wspace=.26, top=.78, bottom=.18)
    fig.text(.03, .933, "Pure spaceplates in air at NA < 1", weight="bold",
             fontsize=17, color=ink)
    fig.text(.03, .873, r"Fractional bandwidth $\Delta\omega/\omega_c$"
             r"     /     $n_{\min}=1$, $n_{\max}=2$, $\eta_{\max}=3$ (thick-slab limit)",
             fontsize=11, color=muted)
    for panel in [ax, ax2]:
        panel.grid(True, color="#dce6eb", linewidth=.8)
        panel.set_axisbelow(True)
        panel.tick_params(direction="out", length=3)

    ax.set_title("A   Dependence on compression", loc="left",
                 fontsize=12, pad=11, weight="bold")
    rr_10 = np.geomspace(10., 1000., 120)
    rr_5 = np.geomspace(5., 1000., 140)
    rr_40 = np.geomspace(40., 1000., 80)

    ax.loglog(rr_10, [bw_theorem1(float(r), 0.5, 2.0, 1.0, math.inf, 0.0) for r in rr_10],
              color=blue, lw=2.3, label=r"Theorem 1, NA 0.5 (1D / deep sub-$\lambda$)")
    ax.loglog(rr_5, [bw_theorem1(float(r), 0.8, 2.0, 1.0, math.inf, 0.0) for r in rr_5],
              color=crimson, lw=2.3, label=r"Theorem 1, NA 0.8 (1D / deep sub-$\lambda$)")
    ax.loglog(rr_40, [bw_theorem1(float(r), 0.5, 2.0, 1.0, math.inf, 0.60) for r in rr_40],
              color=blue, lw=1.6, ls=(0, (4, 2)), alpha=0.8,
              label=r"Theorem 1, NA 0.5 ($W=0.60\lambda_c$)")
    for na, mode, key, color, style, label in [
        (.5, "c", "SM_c_NA05", orange, (0, (6, 2)), r"Shastri et al., $u=1$, NA 0.5"),
        (.8, "c", "SM_c_NA08", purple, (0, (2.5, 1.8)), r"Shastri et al., $u=1$, NA 0.8"),
        (.8, "sin", "SM_sin_NA08", teal, "-", r"Shastri et al., $u=\sin\alpha_m$, NA $>0$"),
    ]:
        ax.loglog(rr_5, [sm_bw(float(r), na, 2., mode) for r in rr_5], color=color, lw=1.8,
                  ls=style, label=label)
        r100 = next(row for row in rows if row["R"] == 100)
        ax.plot(100, r100[key], "o", color=color, ms=4.8, mec="white", mew=.6)
    r100 = next(row for row in rows if row["R"] == 100)
    ax.plot(100, r100["Thm1_NA05_subW"], "s", color=blue, ms=5.2, mec="white", mew=.6)
    ax.plot(100, r100["Thm1_NA08_subW"], "s", color=crimson, ms=5.2, mec="white", mew=.6)
    ax.set_xlim(5, 1000)
    ax.set_ylim(6e-4, 1.05)
    ax.set_xlabel(r"Compression ratio $R$")
    ax.set_ylabel(r"Fractional bandwidth")
    ax.xaxis.set_major_locator(FixedLocator([5, 10, 20, 50, 100, 200, 500, 1000]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.legend(fontsize=8.1, frameon=True, edgecolor="none", facecolor="white",
              framealpha=.92, loc="lower left", handlelength=2.8)

    ax2.set_title(r"B   Dependence on NA at $R=100$", loc="left",
                  fontsize=12, pad=11, weight="bold")
    ss = np.linspace(.3, .95, 160)
    thm_ss = [bw_theorem1(100.0, float(s), 2.0, 1.0, math.inf, 0.0) for s in ss]
    ax2.plot(ss, [sm_bw(100.0, float(s), 2., "c") for s in ss], color=ink, lw=1.9,
             ls=(0, (5, 2)), label=r"Shastri et al., $u=1$")
    ax2.plot(ss, [sm_bw(100.0, float(s), 2., "sin") for s in ss], color=teal, lw=2.0,
             label=r"Shastri et al., $u=\sin\alpha_m$")
    ax2.plot(ss, thm_ss, color=crimson, lw=2.4,
             label=r"Theorem 1 (1D / deep sub-$\lambda$)")
    ax2.set_xlim(.3, .95)
    ax2.set_ylim(.004, .036)
    ax2.set_xlabel(r"Numerical aperture $\mathrm{NA}=\sin\alpha_m$")
    ax2.set_yticks([.005, .01, .015, .02, .025, .03, .035])
    ax2.set_xticks([.3, .4, .5, .6, .7, .8, .9])
    for na, color, dx, dy in [(.5, blue, 8, 5), (.8, crimson, -56, -15)]:
        val = bw_theorem1(100.0, na, 2.0, 1.0, math.inf, 0.0)
        ax2.scatter([na], [val], color=color, marker="s", s=46, edgecolor="white", lw=.8, zorder=4)
        ax2.annotate(f"{val:.6f}", (na, val), xytext=(dx, dy),
                     textcoords="offset points", color=color, weight="bold", fontsize=9.2)
    for na, color, dx, dy in [(.5, orange, -54, -14), (.8, purple, 8, 6)]:
        val = sm_bw(100.0, na, 2.0, "c")
        ax2.scatter([na], [val], color=color, s=42, edgecolor="white", lw=.8, zorder=4)
        ax2.annotate(f"{val:.6f}", (na, val), xytext=(dx, dy),
                     textcoords="offset points", color=color, weight="bold", fontsize=9.2)
    ax2.legend(fontsize=8.3, frameon=True, edgecolor="none", facecolor="white",
               framealpha=.92, loc="upper right")
    fig.text(.03, .033,
             r"$u=v_{gx}/c$. Shastri et al. assume transverse invariance. Theorem 1 permits arbitrary $(y,z)$ variation "
             r"for $W\leq\lambda_2/(1+\mathrm{NA})$ and requires only $|\sin\theta|\leq\mathrm{NA}<1$.",
             fontsize=9.3, color=muted)
    fig.savefig(path, dpi=175, facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)


def add_comparisons(results):
    rows = comparison_table()
    finite = sensitivity_rows()
    results["comparison_parameters"] = {
        "target": "pure spaceplate (F = infinity) at NA < 1",
        "nmax": 2, "nmin": 1,
        "SM_eta_max": 3, "SM_background_index": 1,
        "SM_source": "Shastri et al. arXiv:2201.11340 Eq. (3), Optica 9 Eq. (7)",
        "NA05": 0.5, "NA08": 0.8, "SM_sin": "v_gx/c = NA", "SM_c": "v_gx/c = 1",
        "Thm1_subW": "Revised Theorem 1 thick limit for 1D or deeply subwavelength 2D W <= lam_2/(nmax+NA)",
        "Thm1_W060": "Revised Theorem 1 thick limit for 2D non-diffracting slab with W = 0.60 lam_c",
        "null": "No finite SM constraint or no nontrivial Theorem 1 root on tested range",
    }
    results["comparison_table"] = rows
    results["finite_L_tol_R100"] = finite
    print("\nPure spaceplate at NA < 1, nmax=2, nmin=1 (thick-slab limit)")
    print(comparison_markdown(rows))
    print("\nFinite thickness and finite tolerance at R=100 (2D box count)")
    print(sensitivity_markdown(finite))
    comparison_plot(rows, OUTPUT / "bounds_comparison.png")


def spacetime_identity_checks():
    """Verify Lemma 4 (Eq. A12-A13): c*Tr(Q) - Tr(Y) >= bdry >= -2q/(k(k+q))*max(|rL|,|rR|)
    on both positive-eps and negative-eps asymmetric dispersive 2D inhomogeneous subwavelength slabs."""
    c, w, W, L, Ny, Nz, M_f = 1.0, 2.0, 1.2, 3.0, 64, 6, 12
    ys = np.linspace(0.0, W, Ny, endpoint=False)
    dw, dq = 1e-6, 1e-6

    def make_pos(wv):
        disp = 0.3 / (1.0 - wv**2) + 1.2 / (9.0 - wv**2)
        return [
            2.2 + 0.8 * np.cos(2 * np.pi * ys / W + 1.7 * (s + 0.5) / Nz)
            + 0.5 * np.sin(4 * np.pi * ys / W - 2.3 * (s + 0.5) / Nz) + disp
            for s in range(Nz)
        ]

    def make_neg(wv):
        slices = []
        for s in range(Nz):
            t = (s + 0.5) / Nz
            a0 = 5.0 + 2.0 * np.cos(2 * np.pi * ys / W + t)
            f1 = 1.5 + 0.5 * np.sin(2 * np.pi * ys / W - t)
            slices.append(1.0 - a0 / wv**2 + f1 / (9.0 - wv**2))
        return slices

    out = {"positive_eps": [], "negative_eps": []}
    for key, fn, qs in [("positive_eps", make_pos, [0.0, 0.4, 1.0, 1.6, 1.95]),
                        ("negative_eps", make_neg, [0.0, 0.8, 1.5, 1.9])]:
        for q in qs:
            S0, m0, kz0 = rcwa_2d_tm(fn(w), L / Nz, W, w, M_f, c=c, bloch=q)
            assert len(m0) == 1 and m0[0] == 0
            Spw, _, _ = rcwa_2d_tm(fn(w + dw), L / Nz, W, w + dw, M_f, c=c, bloch=q)
            Smw, _, _ = rcwa_2d_tm(fn(w - dw), L / Nz, W, w - dw, M_f, c=c, bloch=q)
            Spq, _, _ = rcwa_2d_tm(fn(w), L / Nz, W, w, M_f, c=c, bloch=q + dq)
            Smq, _, _ = rcwa_2d_tm(fn(w), L / Nz, W, w, M_f, c=c, bloch=q - dq)
            Q = -1j * S0.conj().T @ ((Spw - Smw) / (2 * dw))
            Y = +1j * S0.conj().T @ ((Spq - Smq) / (2 * dq))
            trQ, trY = float(np.real(np.trace(Q))), float(np.real(np.trace(Y)))
            rL, rR = S0[0, 0], S0[1, 1]
            k, kz = w / c, float(kz0[0])
            bdry = float((q * (q - k) / (k * kz**2)) * (np.imag(np.conj(rL)) + np.imag(np.conj(rR))))
            rhs_bnd = float(-(2 * q / (k * (k + q))) * max(abs(rL), abs(rR)))
            margin = c * trQ - trY - bdry
            assert margin >= -1e-6 and (c * trQ - trY) >= rhs_bnd - 1e-6
            out[key].append({
                "q": q, "sin_theta": q / k, "abs_t": float(abs(S0[1, 0])),
                "cTrQ": c * trQ, "TrY": trY, "bdry": bdry,
                "cTrQ_minus_TrY_minus_bdry": margin, "rhs_lower_bound": rhs_bnd,
            })
        print(f"  2D space-time identity ({key}): min margin = {min(r['cTrQ_minus_TrY_minus_bdry'] for r in out[key]):.6f} >= 0")
    return out


def grazing_vanishing_checks(base, W, L):
    """Verify Proposition 1 numerically: grazing transmission norm tends to 0 at generic frequencies."""
    dz, cutoff = L / len(base), 10
    rows = []
    for w in [1.7, 2.0, 2.2, 2.5, 2.7]:
        m_star = int(math.floor(w * W / (2 * math.pi) + 0.5))
        q_graz = w - 2 * math.pi * m_star / W
        norms = []
        for delta in [1e-2, 1e-4, 1e-6, 1e-8]:
            S, mp, _ = rcwa_2d_tm(base, dz, W, w, cutoff, bloch=q_graz - delta)
            idx = int(np.flatnonzero(mp == m_star)[0])
            Np = len(mp)
            norms.append(float(la.norm(S[Np:, idx])))
        assert norms[-1] < norms[0] / 10.0
        rows.append({"omega": w, "order": m_star, "deltas": [1e-2, 1e-4, 1e-6, 1e-8], "t_col_norms": norms})
    print("  2D grazing transmission vanishing: max norm at delta=1e-8 is",
          f"{max(r['t_col_norms'][-1] for r in rows):.4e}")
    return rows


def endpoint_count(eps_slices, L, W, w, cutoff):
    m = np.arange(-cutoff, cutoff + 1)
    n, ns = len(m), len(eps_slices)
    ky = 2 * np.pi * m / W
    dz = L / ns
    A = np.zeros(((ns + 1) * n, (ns + 1) * n), dtype=complex)
    n_dir = 0
    for i, eps in enumerate(eps_slices):
        ehat = np.fft.fft(eps) / len(eps)
        E = ehat[(m[:, None] - m[None, :]) % len(eps)]
        values, basis = la.eigh(w * w * E - np.diag(ky**2))
        h = np.sqrt(values + 0j)
        if np.min(np.abs(np.sin(h * dz))) < 1e-9:
            raise ValueError("Move this test endpoint off slice resonances")
        n_dir += int(np.sum(np.floor(h.real * dz / np.pi)))
        diag = (basis * (h / np.tan(h * dz))) @ basis.conj().T
        off = -(basis * (h / np.sin(h * dz))) @ basis.conj().T
        pair = slice(i * n, (i + 2) * n)
        A[pair, pair] += np.block([[diag, off], [off, diag]])
    kz = np.sqrt(w * w - ky**2 + 0j)
    A[:n, :n] += np.diag(kz.imag)
    A[-n:, -n:] += np.diag(kz.imag)
    A = (A + A.conj().T) / 2
    spectrum = la.eigvalsh(A)
    assert np.min(abs(spectrum)) > 1e-8
    n_minus = n_dir + int(np.sum(spectrum < 0))
    opened = np.flatnonzero(kz.real > 0)
    indices = np.r_[opened, ns * n + opened]
    G = np.zeros((len(indices), len(A)))
    G[np.arange(len(indices)), indices] = np.tile(np.sqrt(kz[opened].real), 2)
    X = G @ la.solve(A, G.T, assume_a="her")
    Id = np.eye(len(X))
    cayley = -la.solve(Id - 1j * X, Id + 1j * X)
    theta_pi = float(np.sum(np.arctan(la.eigvalsh(X))) / np.pi)
    S, _, _ = rcwa_2d_tm(eps_slices, dz, W, w, cutoff)
    error = float(la.norm(cayley - S))
    assert error < 1e-9
    return {"omega": w, "N_minus": n_minus, "slice_Dirichlet": n_dir,
            "theta_over_pi": theta_pi, "S_difference_Fro": error}


def phase_sweep(base, W, L):
    w1, w2 = 1.4, 2.8
    cutoff = 10
    dz = L / len(base)

    def material(w):
        disp = .25 / (1 - w * w) + 1 / (16 - w * w)
        return [e + disp for e in base]

    lo, hi = material(w1), material(w2)
    emin, emax = float(np.min(lo)), float(np.max(hi))
    ends = [endpoint_count(es, L, W, w, cutoff)
            for es, w in [(lo, w1), (hi, w2)]]
    diagnostic = ((ends[1]["N_minus"] - ends[0]["N_minus"]) +
                  (ends[1]["theta_over_pi"] - ends[0]["theta_over_pi"]))
    i1 = int(np.floor(w1 * W / (2 * np.pi)))
    i2 = int(np.floor(w2 * W / (2 * np.pi)))
    n1, n2 = 2 * i1 + 1, 2 * i2 + 1
    wood = [2 * np.pi * j / W for j in range(i1 + 1, i2 + 1)]
    intervals = [w1] + wood + [w2]
    nn = count_2d_box(w2 * np.sqrt(emax), W, L, neumann=True)
    nd = count_2d_box(w1 * np.sqrt(max(0., emin)), W, L)
    budget = nn - nd + 2 * n2
    sizes = [32, 64, 128, 256, 512]
    conv = [{"steps_per_interval": s, "turns": 0., "max_step_rad": 0.}
            for s in sizes]
    gap = 1e-10
    det_error = 0.
    for j, (left, right) in enumerate(zip(intervals, intervals[1:])):
        left += gap if j > 0 else 0
        right -= gap if j < len(wood) else 0
        x = np.linspace(0, np.pi, sizes[-1] + 1)
        ws = left + (right - left) * .5 * (1 - np.cos(x))
        dets = np.empty_like(ws, dtype=complex)
        for i, w in enumerate(ws):
            S, mp, _ = rcwa_2d_tm(material(w), dz, W, w, cutoff)
            n = len(mp)
            assert n == n1 + 2 * j
            dets[i] = np.linalg.det(S)
            det_t = np.linalg.det(S[n:, :n])
            if abs(det_t) > 1e-10:
                det_error = max(det_error, abs(dets[i] - (-1)**n * det_t / det_t.conjugate()))
        for row in conv:
            sampled = dets[::sizes[-1] // row["steps_per_interval"]]
            delta = np.angle(sampled[1:] / sampled[:-1])
            row["turns"] += float(delta.sum() / (2 * np.pi))
            row["max_step_rad"] = max(row["max_step_rad"], float(max(abs(delta))))
    turns = conv[-1]["turns"]
    assert abs(turns - conv[-2]["turns"]) < 1e-7
    assert abs(turns - diagnostic) < 1e-3 and turns <= budget
    gap_checks = []
    for skip in (1e-6, 1e-8, 1e-10):
        change = 0.
        for w0 in wood:
            for sign in (-1, 1):
                def boundary_det(distance):
                    w = w0 + sign * distance
                    return np.linalg.det(rcwa_2d_tm(material(w), dz, W, w, cutoff)[0])
                change -= sign * np.angle(boundary_det(skip) / boundary_det(gap)) / (2 * np.pi)
        gap_checks.append({"excluded_radius": skip, "turns": float(turns + change)})
    print(f"  Np: {n1}->{n2}, full S grid sweep {turns:.7f} turns, budget {budget}")
    return {"eps_min": emin, "eps_max": emax, "Np1": n1, "Np2": n2,
            "thresholds": wood, "cutoff": cutoff, "slices": len(base),
            "excluded_radius": gap, "phase_convergence": conv,
            "gap_check": gap_checks, "d_arg_over_2pi": turns,
            "NN2_minus_ND1": nn - nd, "bnd_over_2pi": budget,
            "max_det_err_for_abs_det_T_above_1e-10": float(det_error),
            "endpoints": ends, "index_plus_phase_change": diagnostic}


def threshold_checks(base, W, L):
    q, w, cutoff = .17, 2.2, 10
    dz = L / len(base)
    S, m, _ = rcwa_2d_tm(base, dz, W, w, cutoff, bloch=q)
    Sm, mm, _ = rcwa_2d_tm(base, dz, W, w, cutoff, bloch=-q)
    N = len(m)
    assert np.array_equal(m, -mm[::-1])
    flip = np.eye(N)[::-1]
    P = la.block_diag(flip, flip)
    rec_error = float(la.norm(S - P @ Sm.T @ P))
    det_ratio = (-1)**N * np.linalg.det(Sm[N:, :N]) / np.conjugate(np.linalg.det(S[N:, :N]))
    paired_error = float(abs(np.linalg.det(S) - det_ratio))
    assert max(rec_error, paired_error) < 1e-9

    nu = 2 * np.pi * 4 / W + q
    rows = []
    for gap in [1e-4, 1e-6, 1e-8, 1e-10]:
        below, mb, _ = rcwa_2d_tm(base, dz, W, nu - gap, cutoff, bloch=q)
        above, ma, _ = rcwa_2d_tm(base, dz, W, nu + gap, cutoff, bloch=q)
        old = np.flatnonzero(np.isin(ma, mb))
        new = np.flatnonzero(~np.isin(ma, mb))
        assert len(new) == 1 and ma[new[0]] == 4
        old = np.r_[old, old + len(ma)]
        new = np.r_[new, new + len(ma)]
        Sgg = above[np.ix_(new, new)]
        rows.append({"omega_offset": gap,
                     "old_block_difference": float(la.norm(above[np.ix_(old, old)] - below)),
                     "mixed_block_norm": float(la.norm(above[np.ix_(old, new)])),
                     "new_block_hermitian_error": float(la.norm(Sgg - Sgg.conj().T))})
    for key in ("old_block_difference", "mixed_block_norm", "new_block_hermitian_error"):
        assert rows[-1][key] < rows[0][key] / 10

    air = [np.ones_like(base[0])]
    v, ma, kz = rcwa_2d_tm(air, L, W, nu + 1e-8, cutoff, bloch=q)
    j = int(np.flatnonzero(ma == 4)[0])
    ix = [j, len(ma) + j]
    swap = np.array([[0., 1.], [1., 0.]])
    air_error = float(la.norm(v[np.ix_(ix, ix)] - np.exp(1j * kz[j] * L) * swap))
    assert air_error < 1e-8
    return {"q": q, "omega": w, "reciprocity_error": rec_error,
            "paired_determinant_error": paired_error, "threshold": nu,
            "limits": rows, "vacuum_swap_phase_error": air_error}


def spacetime_exact_equality_checks():
    """Verify exact equality (not just positivity) of Eqs. (10), (11)/(A12), (A10),
    (A11), and the Appendix D.2 beta-chord Remark by computing all interior volume
    integrals and evanescent/open boundary sums directly from an O(h^4) P2-FEM
    Bloch Helmholtz field on dispersive asymmetric 2D slabs."""
    Ke_c = np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]], dtype=np.float64) / 3.0
    Me_c = np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]], dtype=np.float64) / 30.0

    def solve_p2(layers_eps, W, w, q, a_vec, M_f=10, n_sub=8):
        ms = np.arange(-M_f, M_f + 1)
        nG = len(ms)
        ky = q + 2.0 * math.pi * ms / W
        kz_sq = w * w - ky * ky
        kz = np.sqrt(kz_sq + 0j)
        kz = np.where(np.imag(kz) < 0, -kz, kz)
        kz = np.where((np.abs(np.imag(kz)) < 1e-14) & (np.real(kz) < 0), -kz, kz)
        prop_idx = np.where(kz_sq > 1e-14)[0]
        Np = len(prop_idx)
        K_y2 = np.diag(ky * ky)
        elems = []
        for eps_y, dz in layers_eps:
            Ny = len(eps_y)
            E = (np.fft.fft(eps_y) / Ny)[(ms[:, None] - ms[None, :]) % Ny]
            h = dz / n_sub
            for _ in range(n_sub):
                elems.append((h, E))
        Ne = len(elems)
        Nnodes = 2 * Ne + 1
        Ntot = Nnodes * nG
        I_nG = np.eye(nG, dtype=np.complex128)
        rr_f, cc_f = np.meshgrid(np.arange(nG), np.arange(nG), indexing="ij")
        rr_flat, cc_flat = rr_f.ravel(), cc_f.ravel()
        r_list, c_list, v_list = [], [], []
        for e, (h, E) in enumerate(elems):
            nodes = (2 * e, 2 * e + 1, 2 * e + 2)
            M_op = K_y2 - (w * w) * E
            for a in range(3):
                r0 = nodes[a] * nG
                for b in range(3):
                    c0 = nodes[b] * nG
                    blk = (Ke_c[a, b] / h) * I_nG + (Me_c[a, b] * h) * M_op
                    r_list.append(r0 + rr_flat); c_list.append(c0 + cc_flat); v_list.append(blk.ravel())
        diag_idx = np.arange(nG)
        last0 = (Nnodes - 1) * nG
        r_list.extend([diag_idx, last0 + diag_idx])
        c_list.extend([diag_idx, last0 + diag_idx])
        v_list.extend([-1j * kz, -1j * kz])
        A = sp.csc_matrix((np.concatenate(v_list), (np.concatenate(r_list), np.concatenate(c_list))), shape=(Ntot, Ntot))
        rhs = np.zeros(Ntot, dtype=np.complex128)
        a_L, a_R = a_vec[:Np], a_vec[Np:]
        for j, idx in enumerate(prop_idx):
            sqk = math.sqrt(float(kz[idx].real))
            rhs[idx] = -2j * sqk * a_L[j]
            rhs[last0 + idx] = -2j * sqk * a_R[j]
        sol = spla.spsolve(A, rhs).reshape(Nnodes, nG)
        b_L = np.array([math.sqrt(float(kz[idx].real)) * sol[0, idx] - a_L[j] for j, idx in enumerate(prop_idx)])
        b_R = np.array([math.sqrt(float(kz[idx].real)) * sol[-1, idx] - a_R[j] for j, idx in enumerate(prop_idx)])
        return np.concatenate([b_L, b_R]), sol, prop_idx, ms, kz, elems

    def check_case(label, W, L, w, q, prof_fn, a_vec):
        Ny, Nz_lay, n_sub, M_f = 64, 6, 8, 10
        ys = np.linspace(0.0, W, Ny, endpoint=False)
        dz = L / Nz_lay
        mk = lambda wv: [(prof_fn(ys, (j + 0.5) / Nz_lay, wv)[0], dz) for j in range(Nz_lay)]
        b0, sol, prop_idx, ms, kz, elems = solve_p2(mk(w), W, w, q, a_vec, M_f=M_f, n_sub=n_sub)
        dw, dq = 1e-6, 1e-6
        bp_w = solve_p2(mk(w + dw), W, w + dw, q, a_vec, M_f=M_f, n_sub=n_sub)[0]
        bm_w = solve_p2(mk(w - dw), W, w - dw, q, a_vec, M_f=M_f, n_sub=n_sub)[0]
        bp_q = solve_p2(mk(w), W, w, q + dq, a_vec, M_f=M_f, n_sub=n_sub)[0]
        bm_q = solve_p2(mk(w), W, w, q - dq, a_vec, M_f=M_f, n_sub=n_sub)[0]
        aQa = float((-1j * np.vdot(b0, (bp_w - bm_w) / (2.0 * dw))).real)
        aYa = float((+1j * np.vdot(b0, (bp_q - bm_q) / (2.0 * dq))).real)
        ky = q + 2.0 * math.pi * ms / W
        int_dz2 = int_dy2 = int_v2 = int_Im_vdy = int_eps_v2 = int_d1 = int_d2 = 0.0
        for lay in range(Nz_lay):
            _, d1_y, d2_y = prof_fn(ys, (lay + 0.5) / Nz_lay, w)
            E_d1 = (np.fft.fft(d1_y) / Ny)[(ms[:, None] - ms[None, :]) % Ny]
            E_d2 = (np.fft.fft(d2_y) / Ny)[(ms[:, None] - ms[None, :]) % Ny]
            for sub in range(n_sub):
                e = lay * n_sub + sub
                h, E = elems[e]
                u = (sol[2 * e], sol[2 * e + 1], sol[2 * e + 2])
                for a in range(3):
                    for b in range(3):
                        K_ab, M_ab = Ke_c[a, b] / h, Me_c[a, b] * h
                        int_dz2 += float(K_ab * np.vdot(u[a], u[b]).real)
                        int_dy2 += float(M_ab * np.vdot(u[a], (ky * ky) * u[b]).real)
                        int_v2 += float(M_ab * np.vdot(u[a], u[b]).real)
                        int_Im_vdy += float(M_ab * np.vdot(u[a], ky * u[b]).real)
                        int_eps_v2 += float(M_ab * np.vdot(u[a], E @ u[b]).real)
                        int_d1 += float(M_ab * w * np.vdot(u[a], E_d1 @ u[b]).real)
                        int_d2 += float(M_ab * np.vdot(u[a], E_d2 @ u[b]).real)
        closed_idx = np.where(w * w - ky * ky < -1e-14)[0]
        Np = len(prop_idx)
        a_L, a_R, b_L, b_R = a_vec[:Np], a_vec[Np:], b0[:Np], b0[Np:]
        evan_A11 = evan_Y = evan_Q = evan_A12 = evan_b = 0.0
        beta = 0.5
        for idx in closed_idx:
            kap, pm = float(kz[idx].imag), float(ky[idx])
            v2s = float(abs(sol[0, idx]) ** 2 + abs(sol[-1, idx]) ** 2)
            evan_A11 += kap * v2s
            evan_Y += (pm / kap) * v2s
            evan_Q += (w / kap) * v2s
            evan_A12 += (pm * (pm - w) / (w * kap)) * v2s
            evan_b += (pm * (pm - beta * w) / (w * kap)) * v2s
        open_A11 = open_Y = open_Q = open_A12 = open_b = 0.0
        for j, idx in enumerate(prop_idx):
            kzm, pm = float(kz[idx].real), float(ky[idx])
            im_ba = float((np.conj(b_L[j]) * a_L[j] + np.conj(b_R[j]) * a_R[j]).imag)
            open_A11 += 2.0 * im_ba
            open_Y += (2.0 * pm / (kzm * kzm)) * im_ba
            open_Q += (2.0 * w / (kzm * kzm)) * im_ba
            open_A12 += (2.0 * pm * (pm - w) / (w * kzm * kzm)) * im_ba
            open_b += (2.0 * pm * (pm - beta * w) / (w * kzm * kzm)) * im_ba
        err_A11 = abs((int_dy2 + int_dz2 - w * w * int_eps_v2 + evan_A11) - open_A11)
        err_Q = abs(2.0 * aQa - (int_d2 + evan_Q + open_Q))
        err_Y = abs(2.0 * aYa - (2.0 * int_Im_vdy + evan_Y + open_Y))
        err_A12 = abs(2.0 * (aQa - aYa) - ((int_dy2 - 2.0 * w * int_Im_vdy + w * w * int_v2 + int_dz2) / w + int_d1 + evan_A12 + open_A12))
        err_beta = abs(2.0 * (aQa - beta * aYa) - ((int_dy2 - 2.0 * beta * w * int_Im_vdy + (beta * w) ** 2 * int_v2 + int_dz2) / w + (1.0 - beta * beta) * w * int_v2 + int_d1 + evan_b + open_b))
        assert max(err_A11, err_Q, err_Y, err_A12, err_beta) < 1e-6
        return {"case": label, "Np": Np, "err_A11": err_A11, "err_Q": err_Q,
                "err_Y": err_Y, "err_Eq11": err_A12, "err_beta05": err_beta}

    def prof_pos(ys, t, w):
        W = 1.2
        base = 2.5 + 0.9 * np.cos(2 * math.pi * ys / W + 2.1 * t) + 0.4 * np.sin(4 * math.pi * ys / W - 1.3 * t)
        f1 = 0.6 + 0.2 * np.sin(2 * math.pi * ys / W + t)
        return (base + f1 / (9.0 - w * w), (base - 1.0) + f1 * (9.0 + w * w) / ((9.0 - w * w) ** 2),
                2.0 * w * base + f1 * 18.0 * w / ((9.0 - w * w) ** 2))

    def prof_neg(ys, t, w):
        W = 1.2
        wp2 = 3.6 + 0.8 * np.cos(2 * math.pi * ys / W + 1.7 * t) + 0.3 * np.sin(4 * math.pi * ys / W)
        f1 = 1.2 + 0.4 * np.sin(2 * math.pi * ys / W - 2.0 * t)
        return (1.0 - wp2 / (w * w) + f1 / (16.0 - w * w), wp2 / (w * w) + f1 * (16.0 + w * w) / ((16.0 - w * w) ** 2),
                2.0 * w + f1 * 32.0 * w / ((16.0 - w * w) ** 2))

    def prof_multi(ys, t, w):
        W = 5.0
        base = 2.2 + 0.8 * np.cos(2 * math.pi * ys / W + 1.5 * t) + 0.5 * np.sin(4 * math.pi * ys / W - 0.9 * t)
        f1 = 0.5 + 0.15 * np.cos(2 * math.pi * ys / W - t)
        return (base + f1 / (12.0 - w * w), (base - 1.0) + f1 * (12.0 + w * w) / ((12.0 - w * w) ** 2),
                2.0 * w * base + f1 * 24.0 * w / ((12.0 - w * w) ** 2))

    a2 = np.array([0.6 + 0.2j, -0.3 + 0.714142842854285j]); a2 /= np.linalg.norm(a2)
    a8 = np.array([0.4 + 0.1j, -0.3 + 0.2j, 0.5 - 0.1j, 0.2 + 0.4j,
                   -0.1 - 0.3j, 0.3 + 0.2j, -0.2 + 0.5j, 0.1 - 0.4j]); a8 /= np.linalg.norm(a8)
    rows = [
        check_case("positive_eps_Np1", 1.2, 2.4, 2.0, 0.75, prof_pos, a2),
        check_case("negative_eps_Np1", 1.2, 2.0, 1.7, 0.65, prof_neg, a2),
        check_case("multi_order_Np4", 5.0, 2.4, 2.2, 0.35, prof_multi, a8),
    ]
    mx = max(max(r["err_A11"], r["err_Q"], r["err_Y"], r["err_Eq11"], r["err_beta05"]) for r in rows)
    print(f"  Exact Lemma 4 / Appendix D volume-integral equalities (3 cases, Np=1 & 4): max |LHS-RHS| = {mx:.3e}")
    return rows


def proposition1_A8_check():
    """Verify exact equality of Proposition 1 / Eq. (A8) along the light line q(k) = k
    of an asymmetric Lorentz-dispersive 2D periodic slab by locating an isolated threshold
    kernel vector v = e^{i k* y} u in ker A^0(c k*, k*) and comparing the finite-difference
    slope d/dk|_u a^0(c k, k)[e^{i k y} u] against the exact negative-definite RHS of (A8)."""
    W, L, Ny, M_f, Nz_lay, n_sub = 2.0, 2.0, 64, 5, 4, 4
    ys = np.linspace(0.0, W, Ny, endpoint=False)
    ls = np.arange(-M_f, M_f + 1)
    nG = len(ls)
    Ke_c = np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]], dtype=np.float64) / 3.0
    Me_c = np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]], dtype=np.float64) / 30.0
    I_nG = np.eye(nG, dtype=np.complex128)

    def prof(t, k):
        base = 2.6 + 0.8 * np.cos(2 * math.pi * ys / W + 1.9 * t) + 0.35 * np.sin(4 * math.pi * ys / W - 1.1 * t)
        f1 = 0.7 + 0.25 * np.sin(2 * math.pi * ys / W + t)
        return base + f1 / (9.0 - k * k), (base - 1.0) + f1 * (9.0 + k * k) / ((9.0 - k * k) ** 2)

    def assemble(k):
        p_l = k + 2.0 * math.pi * ls / W
        h = (L / Nz_lay) / n_sub
        Ne = Nz_lay * n_sub
        Nnodes = 2 * Ne + 1
        Ntot = Nnodes * nG
        A0 = np.zeros((Ntot, Ntot), dtype=np.complex128)
        Mmat = np.zeros((Ntot, Ntot), dtype=np.complex128)
        P2_diag = np.diag(p_l * p_l)
        elems = []
        for lay in range(Nz_lay):
            eps_y, d1_y = prof((lay + 0.5) / Nz_lay, k)
            E = (np.fft.fft(eps_y) / Ny)[(ls[:, None] - ls[None, :]) % Ny]
            E_d1 = (np.fft.fft(d1_y) / Ny)[(ls[:, None] - ls[None, :]) % Ny]
            for sub in range(n_sub):
                e = lay * n_sub + sub
                elems.append((h, E, E_d1))
                nodes = (2 * e, 2 * e + 1, 2 * e + 2)
                M_op = P2_diag - (k * k) * E
                for a in range(3):
                    r0 = nodes[a] * nG
                    for b in range(3):
                        c0 = nodes[b] * nG
                        A0[r0:r0 + nG, c0:c0 + nG] += (Ke_c[a, b] / h) * I_nG + (Me_c[a, b] * h) * M_op
                        Mmat[r0:r0 + nG, c0:c0 + nG] += (Me_c[a, b] * h) * I_nG
        closed = np.where(np.abs(p_l) > k + 1e-12)[0]
        last0 = (Nnodes - 1) * nG
        for idx in closed:
            kap = math.sqrt(float(p_l[idx] ** 2 - k * k))
            A0[idx, idx] += kap
            A0[last0 + idx, last0 + idx] += kap
        return A0, Mmat, p_l, closed, elems

    # Locate the isolated eigenvalue zero crossing in [1.15, 1.20] (eigenvalue index 1)
    k_star = float(brentq(lambda kv: float(la.eigvalsh(*assemble(kv)[:2])[1]), 1.15, 1.20, xtol=1e-13))
    A0, Mmat, p_l, closed, elems = assemble(k_star)
    evals, evecs = la.eigh(A0, Mmat)
    u = evecs[:, 1]
    a0_val = float(np.vdot(u, A0 @ u).real)
    assert abs(evals[1]) < 1e-11 and abs(a0_val) < 1e-11

    dk = 1e-6
    lhs = float(np.vdot(u, (assemble(k_star + dk)[0] - assemble(k_star - dk)[0]) @ u).real / (2.0 * dk))
    u_nodes = u.reshape(-1, nG)
    g_l = 2.0 * math.pi * ls / W
    int_dyu2 = int_dzu2 = int_disp = 0.0
    for e, (h, _, E_d1) in enumerate(elems):
        un = (u_nodes[2 * e], u_nodes[2 * e + 1], u_nodes[2 * e + 2])
        for a in range(3):
            for b in range(3):
                int_dzu2 += float((Ke_c[a, b] / h) * np.vdot(un[a], un[b]).real)
                int_dyu2 += float((Me_c[a, b] * h) * np.vdot(un[a], (g_l * g_l) * un[b]).real)
                int_disp += float((Me_c[a, b] * h) * k_star * np.vdot(un[a], E_d1 @ un[b]).real)
    evan = sum(
        (float(p_l[i]) * (k_star - float(p_l[i])) / (k_star * math.sqrt(float(p_l[i]) ** 2 - k_star * k_star)))
        * float(abs(u_nodes[0, i]) ** 2 + abs(u_nodes[-1, i]) ** 2)
        for i in closed
    )
    grad_term = -(int_dyu2 + int_dzu2) / k_star
    disp_term = -int_disp
    rhs = grad_term + disp_term + evan
    err = abs(lhs - rhs)
    assert lhs < -1.0 and grad_term < 0.0 and disp_term < 0.0 and evan < 0.0 and err < 1e-7
    print(f"  Proposition 1 Eq. (A8) at isolated threshold zero k*={k_star:.6f}: "
          f"LHS={lhs:.8f}, RHS={rhs:.8f}, |err|={err:.3e}")
    return {
        "k_star": k_star, "a0_residual": a0_val,
        "lhs_slope": lhs, "rhs_A8": rhs, "abs_err": err,
        "grad_term": grad_term, "disp_term": disp_term, "evan_term": evan,
    }


def main():
    results = {}

    print("=== 1. 1D Verification (Causal Lorentz-Dispersive & Negative-eps Slabs) ===")
    w1, w2 = 1.9, 2.1
    ws = np.linspace(w1, w2, 2001)
    f_lo, f_hi = 2.0, 2.0
    eps_disp = lambda w: 1.0 + f_lo / (1.0 - w**2) + f_hi / (9.0 - w**2)
    e1, e2 = eps_disp(w1), eps_disp(w2)
    n1, n2 = np.sqrt(max(0.0, e1)), np.sqrt(max(0.0, e2))

    phi_t = np.unwrap([np.angle(tmm_1d([eps_disp(w)], 10.0, w)[1, 0]) for w in ws])
    dphi = phi_t[-1] - phi_t[0]
    bnd = (n2 * w2 - n1 * w1) * 10.0 + 3 * np.pi
    assert dphi <= bnd

    ws_b = np.linspace(w1, w2, 10001)
    phi_b = np.unwrap([np.angle(tmm_1d([eps_disp(w)], 100.0, w)[1, 0]) for w in ws_b])
    dphi_b = phi_b[-1] - phi_b[0]
    bnd_b = (n2 * w2 - n1 * w1) * 100.0 + 3 * np.pi
    assert dphi_b <= bnd_b

    f_s = 0.08
    eps_sw = lambda w: 1.0 + f_s / (1.7**2 - w**2) + f_s / (2.3**2 - w**2)
    es1, es2 = eps_sw(w1), eps_sw(w2)
    phi_sw = np.unwrap([np.angle(tmm_1d([eps_sw(w)], 100.0, w)[1, 0]) for w in ws_b])
    dphi_sw = phi_sw[-1] - phi_sw[0]
    bnd_sw = (np.sqrt(es2) * w2 - np.sqrt(es1) * w1) * 100.0 + 3 * np.pi
    assert dphi_sw <= bnd_sw

    f_lo2, f_hi2 = 4.0, 2.0
    e_n = [1.0 + f_lo2 / (1.0 - w**2) + f_hi2 / (9.0 - w**2) for w in ws]
    phi_n = np.unwrap([np.angle(tmm_1d([e], 1.0, w)[1, 0]) for e, w in zip(e_n, ws)])
    dphi_n = phi_n[-1] - phi_n[0]
    bnd_n = (np.sqrt(max(0.0, max(e_n))) * w2 - np.sqrt(max(0.0, min(e_n))) * w1) * 1.0 + 3 * np.pi
    assert dphi_n <= bnd_n
    results["1d_lorentz"] = {
        "L10_phase": float(dphi), "L10_bound": float(bnd),
        "L100_phase": float(dphi_b), "L100_bound": float(bnd_b),
        "swept_L100_phase": float(dphi_sw), "swept_L100_bound": float(bnd_sw),
        "L10_ratio": float(dphi / bnd), "L100_ratio": float(dphi_b / bnd_b),
        "swept_L100_ratio": float(dphi_sw / bnd_sw), "swept_eps": [float(es1), float(es2)],
        "eps_min": float(e1), "eps_max": float(e2),
        "neg_eps_range": [float(min(e_n)), float(max(e_n))],
        "neg_eps_dphi": float(dphi_n), "neg_eps_bnd": float(bnd_n),
    }

    print("\n=== 2. Exact Wigner-Smith Q_+ = Q - Q_bdry Check (PEC Air Gap) ===")
    w_t, eps_fd, L_gap = 2.0, 1e-7, 0.25
    results["pec"] = []
    for s_th in [0.0, 0.6, 0.9]:
        ky_c = w_t * s_th
        kz_m = lambda w: np.sqrt(w**2 - ky_c**2)
        r_m = lambda w: -np.exp(2j * kz_m(w) * L_gap)
        Q_m = np.imag(np.conj(r_m(w_t)) * (r_m(w_t + eps_fd) - r_m(w_t - eps_fd)) / (2 * eps_fd))
        Qb_m = (w_t / kz_m(w_t)**2) * np.imag(np.conj(r_m(w_t)))
        U_exact = (w_t / kz_m(w_t)) * 4.0 * (0.5 * L_gap - np.sin(2 * kz_m(w_t) * L_gap) / (4 * kz_m(w_t)))
        err = abs((Q_m - Qb_m) - U_exact)
        results["pec"].append(dict(sin=s_th, Q=float(Q_m), Q_bdry=float(Qb_m),
                                   Q_positive=float(U_exact), err=float(err)))
        assert err < 1e-8

    print("\n=== 3. 2D RCWA Convergence Table (W=12, L=2.5, w=2.2) ===")
    W, L, Ny = 12.0, 2.5, 128
    ys = np.linspace(0, W, Ny, endpoint=False)
    def make_eps(Nz):
        return [np.clip(3.0 + 1.5 * np.cos(2 * np.pi * ys / W + 0.7 * (s + 0.5) / Nz * 4)
                        + 1.0 * np.sin(4 * np.pi * ys / W - 0.5 * (s + 0.5) / Nz * 4), 1.0, 6.0)
                for s in range(Nz)]
    S_ref, mp_ref, _ = rcwa_2d_tm(make_eps(20), L / 20, W, 2.2, 18)
    conv_rows = []
    for M_f, Nz in [(6, 4), (8, 4), (10, 8), (12, 8), (14, 12), (16, 16), (18, 20)]:
        S, mp, _ = rcwa_2d_tm(make_eps(Nz), L / Nz, W, 2.2, M_f)
        Np = len(mp)
        T = S[Np:, :Np]
        P_flip = np.zeros((Np, Np))
        for i, m in enumerate(mp):
            P_flip[i, np.where(mp == -m)[0][0]] = 1.0
        P2 = la.block_diag(P_flip, P_flip)
        ue = float(la.norm(S.conj().T @ S - np.eye(2 * Np)))
        re = float(la.norm(S - P2 @ S.T @ P2))
        de = float(abs(np.linalg.det(S) - ((-1)**Np) * np.linalg.det(T) / np.conj(np.linalg.det(T))))
        se = float(la.norm(S - S_ref))
        conv_rows.append({"M_f": M_f, "Nz": Nz, "unit_err": ue, "recip_err": re,
                          "det_err": de, "S_err_vs_ref": se})
    results["rcwa_conv"] = conv_rows

    print("\n=== 4. 2D Space-Time Identity, Grazing Vanishing, and Wood-Anomaly Sweep ===")
    base = make_eps(4)
    results["spacetime_identity"] = spacetime_identity_checks()
    results["spacetime_exact_equalities"] = spacetime_exact_equality_checks()
    results["proposition1_A8_check"] = proposition1_A8_check()
    results["grazing_vanishing"] = grazing_vanishing_checks(base, W, L)
    results["threshold_checks"] = threshold_checks(base, W, L)
    results["2d_lorentz_wood"] = phase_sweep(base, W, L)

    print("\n=== 5. Schur reflection estimate constants ===")
    I_out, _ = quad(lambda x: np.sin(np.pi * x)**2 * (1 / x + 1 / (1 - x)), 0, 1, epsabs=1e-12)
    cin_conv = []
    for n in [100, 200, 400, 800, 1200]:
        u = (np.arange(n) + 0.5) / n
        x = 0.5 * (1.0 - np.cos(np.pi * u))
        wx = 0.5 * np.pi * np.sin(np.pi * u) / n
        psi = np.sin(np.pi * x)
        dpsi = np.pi * np.cos(np.pi * x)
        X, Y = np.meshgrid(x, x, indexing="ij")
        PX, PY = np.meshgrid(psi, psi, indexing="ij")
        WX, WY = np.meshgrid(wx, wx, indexing="ij")
        diff = X - Y
        diag = np.abs(diff) < 1e-13
        ratio = np.where(diag, 1.0, np.log(PX / PY) / np.where(diag, 1.0, diff))
        if np.any(diag):
            ratio[diag] = dpsi / psi
        c_vec = float(np.sum(2 * (PX**2 + PY**2) * ratio**2 * WX * WY) / (16 * np.pi))
        c_scl = float(np.sum((PX + PY)**2 * ratio**2 * WX * WY) / (16 * np.pi))
        cin_conv.append({"n": n, "C_in_scalar": c_scl, "C_in_vector": c_vec})
    results["causal_refl_constants"] = {"I_out": float(I_out), "C_in_conv": cin_conv}

    add_comparisons(results)
    with (OUTPUT / "theorem1_2_results.json").open("w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Saved bounds_comparison.png and theorem1_2_results.json")


if __name__ == "__main__":
    main()
