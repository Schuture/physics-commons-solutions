#!/usr/bin/env python3
"""Numerical checks and pure-spaceplate comparisons for PC-004714."""
from pathlib import Path
import json
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad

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
    m_max = int(np.ceil(k * W / (2*np.pi)))
    p_max = int(np.ceil(k * L / np.pi))
    cnt = 0
    for m in range(-m_max, m_max+1):
        for p in range(0 if neumann else 1, p_max+1):
            value = (2*np.pi*m/W)**2 + (np.pi*p/L)**2
            tol = 1e-12 * max(1., k**2)
            cnt += int(value <= k**2+tol if neumann else value < k**2-tol)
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
    # u/(R*NA-u) = 1/(R-1) for u = NA. Cancel before evaluation
    # so the sine case is independent of NA even in floating point.
    denominator = R - 1.0 if vgx_mode == "sin" else R * NA - 1.0
    if denominator <= 0.0:
        return np.inf
    return (nmax**2 - 1.0) / (2 * np.sqrt(3.0)) / denominator


def bw_2d(R, nmax=2., nmin=1., L_over_lamc=np.inf, eta=1., eps=0.):
    """Root of Eq. (16), using the full scalar propagating spectrum.

    A finite L includes the two box remainders and the endpoint phase
    errors. None means the test gives no nontrivial cutoff on (0, 2).
    """
    if not (R >= 1 and nmax >= nmin >= 0 and L_over_lamc > 0
            and 0 < eta <= 1 and 0 <= eps < np.sqrt(eta)/2):
        raise ValueError("Invalid plate or tolerance parameters")
    delta = np.arcsin(2*eps/np.sqrt(eta))
    inv = 1/(2*np.pi*L_over_lamc)
    # Divide by (pi/4) k_c L. Necessary: a b^2 - h b + g >= 0.
    a = (nmax**2 - nmin**2)/4
    h = (2*R - nmax**2 - nmin**2
         - inv*(2*(nmax+2-nmin) + 4*delta/np.pi))
    g = 4*a + inv*(4*(nmax+2+nmin) + 8*delta/np.pi)
    discriminant = h*h - 4*a*g
    if h <= 0 or discriminant <= 0:
        return None
    root = 2*g/(h + np.sqrt(discriminant))
    if root >= 2:
        return None
    # A slightly wider centered subband would violate the constraint.
    wp, wm = 1 + root/2, 1 - root/2
    rhs = ((np.pi/4)*(nmax**2*wp**2 - nmin**2*wm**2)
           + inv*(np.pi*((nmax+2)*wp+nmin*wm) + 2*wp*delta))
    assert np.isclose((np.pi/2)*R*root, rhs, rtol=1e-12, atol=1e-13)
    return float(root)


def bw_1d_oblique(R):
    """Conservative lossless full-angle 1D comparison of Section 6.2.

    k_y=0.5 k_c must propagate throughout the tested subband, so stop
    at b=1. Larger centered bands would contain that subband.
    """
    from scipy.optimize import brentq
    s = 0.5
    delay = np.sqrt(1 + R**2*s**2/(1-s*s))

    def excess(b):
        x2, x1 = 1+b/2, 1-b/2
        return (delay*b - np.sqrt(4*x2**2-s**2)
                + np.sqrt(max(0., x1**2-s**2)))

    upper = 1.
    if excess(upper) <= 0:
        # The excess is strictly concave on (0, 1). Its derivative
        # tends to -infinity at 1. A negative endpoint can therefore
        # hide two roots. Find the interior maximum before bracketing.
        def scaled_slope(b):
            return ((delay - (2+b)/np.sqrt((2+b)**2 - .25))
                    * np.sqrt((2-b)**2 - 1) - (2-b)/2)
        if scaled_slope(0.) <= 0:
            return None
        upper = brentq(scaled_slope, 0., 1., xtol=1e-15)
        if excess(upper) <= 0:
            return None
    return float(brentq(excess, 0., upper, xtol=1e-15))


def bulk_3d_reference(R):
    """Reproduce the earlier two-polarization bulk estimate only.

    The 3D boundary term is unproved. This function does not certify a
    bandwidth. Only evaluate where there is an endpoint sign change.
    """
    from scipy.optimize import brentq

    def difference(b):
        return 2*R*b - (2/3)*(8*(1+b/2)**3 - (1-b/2)**3)

    if difference(2.) <= 0:
        return None
    return float(brentq(difference, 0., 2., xtol=1e-15))


def comparison_table():
    """All comparison rows for the table and markers in the figure."""
    rows = []
    for r in (1, 1.5, 2, 3, 5, 10, 20, 40, 70, 100, 150, 200, 300, 500, 1000):
        row = {"R": r}
        for na, suffix in [(0.5, "NA05"), (0.8, "NA08")]:
            for mode in ["sin", "c"]:
                b = sm_bw(r, na, 2., mode)
                # Check against the separately simplified air formulas.
                d = r-1 if mode == "sin" else r*na-1
                if d > 0:
                    assert np.isclose(b, np.sqrt(3)/(2*d), rtol=2e-15, atol=0)
                else:
                    assert np.isinf(b)
                row[f"SM_{mode}_{suffix}"] = None if np.isinf(b) else float(b)
        row.update(SP_1D_oblique=bw_1d_oblique(r), SP_2D_fullNA=bw_2d(r))
        rows.append(row)
    return rows


def fmt(value):
    return "—" if value is None else f"{value:.6f}"


def comparison_markdown(rows):
    out = ["| $R$ | SM, $u=s$ (both NA) | SM, $u=1$, NA 0.5 | SM, $u=1$, NA 0.8 | 1D, oblique | 2D, full spectrum |",
           "|---:|---:|---:|---:|---:|---:|"]
    for row in rows:
        values = [row[k] for k in ("SM_sin_NA05", "SM_c_NA05", "SM_c_NA08",
                                   "SP_1D_oblique", "SP_2D_fullNA")]
        out.append(f"| {row['R']} | " + " | ".join(map(fmt, values)) + " |")
    return "\n".join(out)


def sensitivity_rows():
    return [{"L_over_lamc": L, "eta": 1.0, "eps": eps,
             "bw_upper": bw_2d(100, L_over_lamc=L, eps=eps)}
            for L in [10, 50, 200, 1000] for eps in [0., 0.1, 0.2]]


def sensitivity_markdown(rows):
    out = ["| $L/\\lambda_c$ | $\\varepsilon=0$ | $\\varepsilon=0.1$ | $\\varepsilon=0.2$ |",
           "|---:|---:|---:|---:|"]
    for group in range(0, len(rows), 3):
        samples = rows[group:group+3]
        out.append(f"| {samples[0]['L_over_lamc']} | " +
                   " | ".join(f"{r['bw_upper']:.7f}" for r in samples) + " |")
    return "\n".join(out)


def comparison_plot(rows, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, FixedLocator, NullFormatter

    ink, muted = "#152b40", "#415973"
    teal, orange, purple, blue = "#007668", "#b14c0a", "#665298", "#185195"
    plt.rcParams.update({"font.size": 10, "axes.labelsize": 11,
                         "font.family": "DejaVu Sans", "text.color": ink,
                         "axes.labelcolor": ink, "xtick.color": muted,
                         "ytick.color": muted, "axes.edgecolor": "#a2b4c0",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2),
                                  gridspec_kw={"width_ratios": [1.23, 1.]})
    fig.subplots_adjust(left=.078, right=.972, wspace=.27,
                        top=.79, bottom=.175)
    fig.text(.03, .933, "Pure spaceplates in air", weight="bold",
             fontsize=17, color=ink)
    fig.text(.03, .873, r"Fractional bandwidth $\Delta\omega/\omega_c$"
             r"     /     $n_{\min}=1$, $n_{\max}=2$, $\eta_{\max}=3$",
             fontsize=11, color=muted)
    for panel in [ax, ax2]:
        panel.grid(True, color="#dce6eb", linewidth=.8)
        panel.set_axisbelow(True)
        panel.tick_params(direction="out", length=3)
    ax.set_title("A   Dependence on compression", loc="left",
                 fontsize=12, pad=11, weight="bold")
    rr = np.geomspace(5., 1000., 501)
    ax.loglog(rr, [bw_2d(r) for r in rr], color=blue, lw=2.45,
              label="Theorem 1, 2D full spectrum (thick limit)")
    for na, mode, key, color, style, label in [
            (.5, "c", "SM_c_NA05", orange, (0, (6, 2)), r"Shastri et al., $u=1$, NA 0.5"),
            (.8, "c", "SM_c_NA08", purple, (0, (2.5, 1.8)), r"Shastri et al., $u=1$, NA 0.8"),
            (.8, "sin", "SM_sin_NA08", teal, "-", r"Shastri et al., $u=\sin\alpha_m$, NA $>0$")]:
        ax.loglog(rr, [sm_bw(r, na, 2., mode) for r in rr], color=color, lw=1.9,
                  ls=style, label=label)
        r100 = next(row for row in rows if row["R"] == 100)
        ax.plot(100, r100[key], "o", color=color, ms=5, mec="white", mew=.6)
    ax.set_xlim(5, 1000)
    ax.set_ylim(6e-4, 1.05)
    ax.set_xlabel(r"Compression ratio $R$")
    ax.set_ylabel(r"Fractional bandwidth")
    ax.xaxis.set_major_locator(FixedLocator([5, 10, 20, 50, 100, 200, 500, 1000]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.legend(fontsize=8.7, frameon=True, edgecolor="none", facecolor="white",
              framealpha=.9, loc="lower left", handlelength=3)
    ax2.set_title(r"B   Shastri et al. at $R=100$", loc="left",
                  fontsize=12, pad=11, weight="bold")
    ss = np.linspace(.3, 1., 400)
    ax2.plot(ss, [sm_bw(100, s, 2., "c") for s in ss], color=ink, lw=2)
    ax2.plot(ss, [sm_bw(100, s, 2., "sin") for s in ss], color=teal, lw=2.1)
    ax2.set_xlim(.3, 1.)
    ax2.set_ylim(.006, .032)
    ax2.set_xlabel(r"Numerical aperture $\sin\alpha_m$")
    ax2.set_yticks([.01,.015,.02,.025,.03])
    ax2.set_xticks(np.arange(.3, 1.01, .1))
    for na, color in [(.5, orange), (.8, purple)]:
        value = sm_bw(100, na, 2., "c")
        ax2.scatter([na], [value], color=color, s=45, edgecolor="white", lw=.9, zorder=3)
        ax2.annotate(f"{value:.6f}", (na, value), xytext=(9, 7),
                     textcoords="offset points", color=color, weight="bold", fontsize=10)
        ax2.scatter([na], [sm_bw(100, na, 2., "sin")], color=teal,
                    s=36, edgecolor="white", lw=.9, zorder=3)
    ax2.text(.51, .0256, r"$u=1$  (speed $c$)", color=ink, fontsize=11)
    ax2.text(.322, .00948, r"$u=\sin\alpha_m$  " +
             f"{sm_bw(100, .5, 2.):.6f}", color=teal, weight="bold", fontsize=10.5)
    fig.text(.03, .033, r"$u=v_{gx}/c$.   Shastri et al. assume transverse invariance. "
             r"Theorem 1 allows variation in both directions and requires all propagating inputs.",
             fontsize=9.5, color=muted)
    fig.savefig(path, dpi=175, facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)


def add_comparisons(results):
    rows = comparison_table()
    finite = sensitivity_rows()
    results["comparison_parameters"] = {
        "target": "pure spaceplate", "nmax": 2, "nmin": 1,
        "SM_eta_max": 3, "SM_background_index": 1,
        "SM_source": "Shastri et al. arXiv:2201.11340 Eq. (3), Optica 9 Eq. (7)",
        "NA05": 0.5, "NA08": 0.8, "SM_sin": "v_gx/c = NA", "SM_c": "v_gx/c = 1",
        "SP": "eta=1, eps=0, full spectrum, thick limit, 1D comparison uses k_y/k_c=0.5",
        "null": "No finite SM constraint or no nontrivial root on tested subbands"}
    results["comparison_table"] = rows
    results["finite_L_tol_eta1"] = finite
    results["R100_3d_bulk_estimate_only"] = bulk_3d_reference(100.)
    print("\nPure spaceplate, nmax=2, nmin=1")
    print(comparison_markdown(rows))
    print("\nFinite thickness at R=100, eta=1")
    print(sensitivity_markdown(finite))
    print("\nConditional 3D bulk estimate only:", results["R100_3d_bulk_estimate_only"])
    comparison_plot(rows, OUTPUT / "bounds_comparison.png")


def endpoint_count(eps_slices, L, W, w, cutoff):
    """Independent evaluation of the form index and Cayley phase.

    At each endpoint split the Fourier-truncated field into zero-trace
    fields on each slice and the solution interpolating its two traces.
    The two summands are orthogonal for the wave equation's energy form.
    This test uses the same projected material as RCWA, at q=0, c=1.
    """
    m = np.arange(-cutoff, cutoff+1)
    n, ns = len(m), len(eps_slices)
    ky = 2*np.pi*m/W
    dz = L/ns
    A = np.zeros(((ns+1)*n, (ns+1)*n), dtype=complex)
    n_dir = 0
    for i, eps in enumerate(eps_slices):
        ehat = np.fft.fft(eps)/len(eps)
        E = ehat[(m[:, None] - m[None, :]) % len(eps)]
        values, basis = la.eigh(w*w*E - np.diag(ky**2))
        h = np.sqrt(values + 0j)
        if np.min(np.abs(np.sin(h*dz))) < 1e-9:
            raise ValueError("Move this test endpoint off slice resonances")
        n_dir += int(np.sum(np.floor(h.real*dz/np.pi)))
        diag = (basis * (h/np.tan(h*dz))) @ basis.conj().T
        off = -(basis * (h/np.sin(h*dz))) @ basis.conj().T
        pair = slice(i*n, (i+2)*n)
        A[pair, pair] += np.block([[diag, off], [off, diag]])
    kz = np.sqrt(w*w - ky**2 + 0j)
    A[:n, :n] += np.diag(kz.imag)
    A[-n:, -n:] += np.diag(kz.imag)
    A = (A + A.conj().T)/2
    spectrum = la.eigvalsh(A)
    assert np.min(abs(spectrum)) > 1e-8
    n_minus = n_dir + int(np.sum(spectrum < 0))
    opened = np.flatnonzero(kz.real > 0)
    indices = np.r_[opened, ns*n + opened]
    G = np.zeros((len(indices), len(A)))
    G[np.arange(len(indices)), indices] = np.tile(np.sqrt(kz[opened].real), 2)
    X = G @ la.solve(A, G.T, assume_a="her")
    Id = np.eye(len(X))
    cayley = -la.solve(Id - 1j*X, Id + 1j*X)
    theta_pi = float(np.sum(np.arctan(la.eigvalsh(X))) / np.pi)
    S, _, _ = rcwa_2d_tm(eps_slices, dz, W, w, cutoff)
    error = float(la.norm(cayley-S))
    assert error < 1e-9
    return {"omega": w, "N_minus": n_minus, "slice_Dirichlet": n_dir,
            "theta_over_pi": theta_pi, "S_difference_Fro": error}


def phase_sweep(base, W, L):
    """Never unwrap a jump between matrices of different sizes."""
    w1, w2 = 1.4, 2.8
    cutoff = 10
    dz = L/len(base)

    def material(w):
        disp = .25/(1-w*w) + 1/(16-w*w)
        return [e+disp for e in base]

    # The scalar permittivity increases monotonically in this window.
    lo, hi = material(w1), material(w2)
    emin, emax = float(np.min(lo)), float(np.max(hi))
    ends = [endpoint_count(es, L, W, w, cutoff)
            for es, w in [(lo, w1), (hi, w2)]]
    diagnostic = ((ends[1]["N_minus"] - ends[0]["N_minus"]) +
                  (ends[1]["theta_over_pi"] - ends[0]["theta_over_pi"]))
    i1 = int(np.floor(w1*W/(2*np.pi)))
    i2 = int(np.floor(w2*W/(2*np.pi)))
    n1, n2 = 2*i1+1, 2*i2+1
    wood = [2*np.pi*j/W for j in range(i1+1, i2+1)]
    intervals = [w1] + wood + [w2]
    nn = count_2d_box(w2*np.sqrt(emax), W, L, neumann=True)
    nd = count_2d_box(w1*np.sqrt(max(0., emin)), W, L)
    budget = nn - nd + 2*n2  # Eq. (8), in turns
    sizes = [32, 64, 128, 256, 512]
    conv = [{"steps_per_interval": s, "turns": 0., "max_step_rad": 0.}
            for s in sizes]
    gap = 1e-10
    det_error = 0.
    for j, (left, right) in enumerate(zip(intervals, intervals[1:])):
        left += gap if j > 0 else 0
        right -= gap if j < len(wood) else 0
        x = np.linspace(0, np.pi, sizes[-1]+1)
        ws = left + (right-left)*.5*(1-np.cos(x))
        dets = np.empty_like(ws, dtype=complex)
        for i, w in enumerate(ws):
            S, mp, _ = rcwa_2d_tm(material(w), dz, W, w, cutoff)
            n = len(mp)
            assert n == n1+2*j
            dets[i] = np.linalg.det(S)
            det_t = np.linalg.det(S[n:, :n])
            if abs(det_t) > 1e-10:
                det_error = max(det_error, abs(dets[i] - (-1)**n*det_t/det_t.conjugate()))
        for row in conv:
            sampled = dets[::sizes[-1]//row["steps_per_interval"]]
            delta = np.angle(sampled[1:]/sampled[:-1])
            row["turns"] += float(delta.sum()/(2*np.pi))
            row["max_step_rad"] = max(row["max_step_rad"], float(max(abs(delta))))
    turns = conv[-1]["turns"]
    assert abs(turns - conv[-2]["turns"]) < 1e-7
    assert abs(turns - diagnostic) < 1e-3 and turns <= budget
    # Change the excluded neighborhood, reusing the fine-grid winding.
    gap_checks = []
    for skip in (1e-6, 1e-8, 1e-10):
        change = 0.
        for w0 in wood:
            for sign in (-1, 1):
                def boundary_det(distance):
                    w = w0 + sign*distance
                    return np.linalg.det(rcwa_2d_tm(material(w), dz, W, w, cutoff)[0])
                # A left endpoint contributes with a minus sign.
                change -= sign*np.angle(boundary_det(skip)/boundary_det(gap))/(2*np.pi)
        gap_checks.append({"excluded_radius": skip, "turns": float(turns+change)})
    print(f"  Np: {n1}->{n2}, full S grid sweep {turns:.7f} turns, budget {budget}")
    for row in conv:
        print(" ", row)
    print("  Endpoint form diagnostic", diagnostic)
    print("  Excluded neighborhoods", gap_checks)
    return {"eps_min": emin, "eps_max": emax, "Np1": n1, "Np2": n2,
            "thresholds": wood, "cutoff": cutoff, "slices": len(base),
            "excluded_radius": gap, "phase_convergence": conv,
            "gap_check": gap_checks, "d_arg_over_2pi": turns,
            "NN2_minus_ND1": nn-nd, "bnd_over_2pi": budget,
            "max_det_err_for_abs_det_T_above_1e-10": float(det_error),
            "endpoints": ends, "index_plus_phase_change": diagnostic}


def threshold_checks(base, W, L):
    """Check the q,-q identity and the new-port limit, including resonance."""
    q, w, cutoff = .17, 2.2, 10
    dz = L/len(base)
    S, m, _ = rcwa_2d_tm(base, dz, W, w, cutoff, bloch=q)
    Sm, mm, _ = rcwa_2d_tm(base, dz, W, w, cutoff, bloch=-q)
    N = len(m)
    assert np.array_equal(m, -mm[::-1])
    flip = np.eye(N)[::-1]
    P = la.block_diag(flip, flip)
    rec_error = float(la.norm(S - P @ Sm.T @ P))
    det_ratio = (-1)**N*np.linalg.det(Sm[N:, :N])/np.conjugate(np.linalg.det(S[N:, :N]))
    paired_error = float(abs(np.linalg.det(S)-det_ratio))
    assert max(rec_error, paired_error) < 1e-9

    nu = 2*np.pi*4/W + q
    rows = []
    for gap in [1e-4, 1e-6, 1e-8, 1e-10]:
        below, mb, _ = rcwa_2d_tm(base, dz, W, nu-gap, cutoff, bloch=q)
        above, ma, _ = rcwa_2d_tm(base, dz, W, nu+gap, cutoff, bloch=q)
        old = np.flatnonzero(np.isin(ma, mb))
        new = np.flatnonzero(~np.isin(ma, mb))
        assert len(new) == 1 and ma[new[0]] == 4
        old = np.r_[old, old+len(ma)]
        new = np.r_[new, new+len(ma)]
        Sgg = above[np.ix_(new, new)]
        rows.append({"omega_offset": gap,
                     "old_block_difference": float(la.norm(above[np.ix_(old, old)]-below)),
                     "mixed_block_norm": float(la.norm(above[np.ix_(old, new)])),
                     "new_block_hermitian_error": float(la.norm(Sgg-Sgg.conj().T))})
    for key in ("old_block_difference", "mixed_block_norm", "new_block_hermitian_error"):
        assert rows[-1][key] < rows[0][key]/10

    # An empty cell is a threshold resonance with perfect transmission.
    # The opening block tends to a swap, in contrast to generic reflection.
    air = [np.ones_like(base[0])]
    v, ma, kz = rcwa_2d_tm(air, L, W, nu+1e-8, cutoff, bloch=q)
    j = int(np.flatnonzero(ma == 4)[0])
    ix = [j, len(ma)+j]
    swap = np.array([[0., 1.], [1., 0.]])
    air_error = float(la.norm(v[np.ix_(ix, ix)] - np.exp(1j*kz[j]*L)*swap))
    assert air_error < 1e-8
    print("  Paired Bloch reciprocity and determinant errors", rec_error, paired_error)
    print("  At the smallest threshold offset", rows[-1])
    return {"q": q, "omega": w, "reciprocity_error": rec_error,
            "paired_determinant_error": paired_error, "threshold": nu,
            "limits": rows, "vacuum_swap_phase_error": air_error}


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
    print(f"  Causal Lorentz L=10:  eps=[{e1:.3f},{e2:.3f}], dphi={dphi:.3f}, bnd={bnd:.3f}, ratio={dphi/bnd:.4f}")
    assert dphi <= bnd

    ws_b = np.linspace(w1, w2, 10001)
    phi_b = np.unwrap([np.angle(tmm_1d([eps_disp(w)], 100.0, w)[1, 0]) for w in ws_b])
    dphi_b = phi_b[-1] - phi_b[0]
    bnd_b = (n2 * w2 - n1 * w1) * 100.0 + 3 * np.pi
    print(f"  Causal Lorentz L=100: dphi={dphi_b:.3f}, bnd={bnd_b:.3f}, ratio={dphi_b/bnd_b:.4f}")
    assert dphi_b <= bnd_b

    # Equal oscillator strengths on either side of the interval.
    f_s = 0.08
    eps_sw = lambda w: 1.0 + f_s / (1.7**2 - w**2) + f_s / (2.3**2 - w**2)
    es1, es2 = eps_sw(w1), eps_sw(w2)
    print(f"  Symmetric-pole sweep: eps(1.9)={es1:.3f}, eps(2.1)={es2:.3f}, eps_mid={eps_sw(2.0):.3f}")
    phi_sw = np.unwrap([np.angle(tmm_1d([eps_sw(w)], 100.0, w)[1, 0]) for w in ws_b])
    dphi_sw = phi_sw[-1] - phi_sw[0]
    bnd_sw = (np.sqrt(es2) * w2 - np.sqrt(es1) * w1) * 100.0 + 3 * np.pi
    print(f"  Symmetric-pole L=100: dphi={dphi_sw:.3f}, bnd={bnd_sw:.3f}, ratio={dphi_sw/bnd_sw:.4f}")
    assert dphi_sw <= bnd_sw

    # Negative-eps Lorentz slab test
    f_lo2, f_hi2 = 4.0, 2.0
    e_n = [1.0 + f_lo2 / (1.0 - w**2) + f_hi2 / (9.0 - w**2) for w in ws]
    phi_n = np.unwrap([np.angle(tmm_1d([e], 1.0, w)[1, 0]) for e, w in zip(e_n, ws)])
    dphi_n = phi_n[-1] - phi_n[0]
    bnd_n = (np.sqrt(max(0.0, max(e_n))) * w2 - np.sqrt(max(0.0, min(e_n))) * w1) * 1.0 + 3 * np.pi
    print(f"  Negative-eps Lorentz L=1: eps=[{min(e_n):.3f},{max(e_n):.3f}], dphi={dphi_n:.3f}, bnd={bnd_n:.3f}")
    assert dphi_n <= bnd_n
    results["1d_lorentz"] = {
        "L10_phase": float(dphi), "L10_bound": float(bnd),
        "L100_phase": float(dphi_b), "L100_bound": float(bnd_b),
        "swept_L100_phase": float(dphi_sw), "swept_L100_bound": float(bnd_sw),
        "L10_ratio": float(dphi / bnd), "L100_ratio": float(dphi_b / bnd_b),
        "swept_L100_ratio": float(dphi_sw / bnd_sw), "swept_eps": [float(es1), float(es2)],
        "eps_min": float(e1), "eps_max": float(e2),
        "neg_eps_range": [float(min(e_n)), float(max(e_n))], "neg_eps_dphi": float(dphi_n), "neg_eps_bnd": float(bnd_n),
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
        print(f"  PEC gap sin(th)={s_th}: Q={Q_m:.6f}, Qb={Qb_m:.6f}, Q-Qb={Q_m-Qb_m:.6f}, U_exact={U_exact:.6f}, err={err:.2e}")
        results["pec"].append(dict(sin=s_th, Q=float(Q_m), Q_bdry=float(Qb_m),
                                   Q_positive=float(U_exact), err=float(err)))
        assert err < 1e-8

    print("\n=== 3. 2D RCWA Convergence Table (W=12, L=2.5, w=2.2) ===")
    W, L, Ny = 12.0, 2.5, 128
    ys = np.linspace(0, W, Ny, endpoint=False)
    def make_eps(Nz):
        return [np.clip(3.0 + 1.5*np.cos(2*np.pi*ys/W + 0.7*(s+0.5)/Nz*4) + 1.0*np.sin(4*np.pi*ys/W - 0.5*(s+0.5)/Nz*4), 1.0, 6.0) for s in range(Nz)]
    S_ref, mp_ref, _ = rcwa_2d_tm(make_eps(20), L / 20, W, 2.2, 18)
    conv_rows = []
    print(f"  {'M_f':>4s} {'Nz':>4s} | {'unit_err':>9s} {'recip_err':>9s} {'det_err':>9s} {'||S-S_ref||':>11s}")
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
        print(f"  {M_f:4d} {Nz:4d} | {ue:9.2e} {re:9.2e} {de:9.2e} {se:11.2e}")
        conv_rows.append({"M_f": M_f, "Nz": Nz, "unit_err": ue, "recip_err": re, "det_err": de, "S_err_vs_ref": se})
    results["rcwa_conv"] = conv_rows

    print("\n=== 4. 2D Inhomogeneous Lorentz-Dispersive Slab w/ Wood Anomalies ===")
    base = make_eps(4)
    results["threshold_checks"] = threshold_checks(base, W, L)
    results["2d_lorentz_wood"] = phase_sweep(base, W, L)

    print("\n=== 5. Schur reflection estimate constants ===")
    I_out, _ = quad(lambda x: np.sin(np.pi * x)**2 * (1/x + 1/(1-x)), 0, 1, epsabs=1e-12)
    print(f"  I_out = {I_out:.8f},  I_out/(2*pi) = {I_out/(2*np.pi):.8f},  I_out/(2*pi*e) = {I_out/(2*np.pi*np.e):.8f}")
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
        print(f"  cosine-grid n={n:4d}: C_in_scalar={c_scl:.6f}, C_in_vector={c_vec:.6f}")
        cin_conv.append({"n": n, "C_in_scalar": c_scl, "C_in_vector": c_vec})
    results["causal_refl_constants"] = {"I_out": float(I_out), "C_in_conv": cin_conv}
    add_comparisons(results)
    with (OUTPUT / "theorem1_2_results.json").open("w") as f:
        json.dump(results, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Saved bounds_comparison.png and theorem1_2_results.json")


if __name__ == "__main__":
    main()
