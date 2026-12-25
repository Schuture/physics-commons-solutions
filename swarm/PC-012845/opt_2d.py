#!/usr/bin/env python3
"""
Full-wave 2D periodic RCWA optimization of lossless dielectric layers
(h < lambda_0, subwavelength period p < lambda_min, eps in {1, n_max^2} binary)
to maximize excess delay-bandwidth product (tau_av - h/c) * Delta_omega
under |t|^2 >= 0.80 and |tau - tau_av| <= 0.10 * tau_av.

All lengths in units of center vacuum wavelength lam0 = 1 (c = 1, omega = 2*pi*f).
"""
import json
import time
import numpy as np
from scipy.optimize import minimize
from rcwa2d import solve_rcwa, precompute_layers, sweep_spectrum, evaluate_band_metrics


def widths_to_breaks(widths, p, shift=0.0):
    """Convert positive unnormalized widths to breakpoints on [0, p]."""
    w = np.asarray(widths, dtype=np.float64)
    w = np.maximum(w, 1e-4)
    w = w / np.sum(w) * p
    breaks = np.concatenate([[0.0], np.cumsum(w)])
    breaks[-1] = p
    return breaks


def build_layers(x, arch, h, n_max, p_max, p_min=0.40):
    """
    Parameterize binary {1, n_max^2} grating architectures of total thickness h.
    x[0] maps via sigmoid to period p in [p_min, p_max].
    """
    eps_hi = n_max**2
    sig = lambda v: 1.0 / (1.0 + np.exp(-np.clip(v, -12.0, 12.0)))
    p = p_min + (p_max - p_min) * sig(x[0])

    if arch == "1L_2bar_xsym":
        # x-symmetric 2 ridges per period: [air, hi, air, hi, air] symmetric
        # half period has [a0, b0, a1] => full [a0, b0, 2*a1, b0, a0]
        w = np.exp(np.clip(x[1:4], -4.0, 4.0))
        ws = [w[0], w[1], 2.0 * w[2], w[1], w[0]]
        breaks = widths_to_breaks(ws, p)
        layers = [{"d": h, "breaks": breaks, "eps": [1.0, eps_hi, 1.0, eps_hi, 1.0]}]
    elif arch == "1L_2bar_asym":
        # asymmetric 2 ridges: [air, hi, air, hi]
        w = np.exp(np.clip(x[1:5], -4.0, 4.0))
        breaks = widths_to_breaks(w, p)
        layers = [{"d": h, "breaks": breaks, "eps": [1.0, eps_hi, 1.0, eps_hi]}]
    elif arch == "1L_3bar_asym":
        # asymmetric 3 ridges: [air, hi, air, hi, air, hi]
        w = np.exp(np.clip(x[1:7], -4.0, 4.0))
        breaks = widths_to_breaks(w, p)
        layers = [{"d": h, "breaks": breaks, "eps": [1.0, eps_hi, 1.0, eps_hi, 1.0, eps_hi]}]
    elif arch == "1L_4bar_asym":
        # asymmetric 4 ridges: [air, hi, air, hi, air, hi, air, hi]
        w = np.exp(np.clip(x[1:9], -4.0, 4.0))
        breaks = widths_to_breaks(w, p)
        layers = [{"d": h, "breaks": breaks, "eps": [1.0, eps_hi] * 4}]
    elif arch == "3L_sym_2bar":
        # z-symmetric [d1, d2, d1], top/bot same 2-bar asym grating, mid independent 2-bar asym grating
        # x[1]: d1 fraction of h/2 in [0.05, 0.45]
        frac1 = 0.05 + 0.40 * sig(x[1])
        d1 = frac1 * h
        d2 = h - 2.0 * d1
        w1 = np.exp(np.clip(x[2:6], -4.0, 4.0))
        w2 = np.exp(np.clip(x[6:10], -4.0, 4.0))
        # allow cyclic shift of layer 2 relative to layer 1 by shift in [0, 1)
        b1 = widths_to_breaks(w1, p)
        b2 = widths_to_breaks(w2, p)
        lay1 = {"d": d1, "breaks": b1, "eps": [1.0, eps_hi, 1.0, eps_hi]}
        lay2 = {"d": d2, "breaks": b2, "eps": [1.0, eps_hi, 1.0, eps_hi]}
        layers = [lay1, lay2, lay1]
    elif arch == "3L_sym_1bar_shifted":
        # z-symmetric [d1, d2, d1], outer 1-bar grating (with offset), inner uniform or 1-bar
        frac1 = 0.05 + 0.45 * sig(x[1])
        d1 = frac1 * h
        d2 = h - 2.0 * d1
        # outer: [air, hi, air] parameterized by fill and center
        f_out = 0.05 + 0.90 * sig(x[2])
        b1 = [0.0, 0.5 * (1.0 - f_out) * p, 0.5 * (1.0 + f_out) * p, p]
        # inner: [air, hi, air] with independent fill and shift
        f_in = 0.05 + 0.90 * sig(x[3])
        c_in = sig(x[4])  # shift modulo p
        a0 = (c_in - 0.5 * f_in) % 1.0
        a1 = (c_in + 0.5 * f_in) % 1.0
        if a0 < a1:
            b2 = [0.0, a0 * p, a1 * p, p]
            e2 = [1.0, eps_hi, 1.0]
        else:
            b2 = [0.0, a1 * p, a0 * p, p]
            e2 = [eps_hi, 1.0, eps_hi]
        # avoid zero-width intervals
        def clean(b, e):
            nb = [b[0]]; ne = []
            for k in range(len(e)):
                if b[k + 1] - nb[-1] > 1e-4 * p:
                    nb.append(b[k + 1]); ne.append(e[k])
            if len(ne) == 0:
                return [0.0, p], [e[0]]
            nb[-1] = p
            return nb, ne
        b1, e1 = clean(b1, [1.0, eps_hi, 1.0])
        b2, e2 = clean(b2, e2)
        lay1 = {"d": d1, "breaks": b1, "eps": e1}
        lay2 = {"d": d2, "breaks": b2, "eps": e2}
        layers = [lay1, lay2, lay1]
    elif arch == "2L_asym_2bar":
        # asymmetric 2-layer binary grating [d1, d2], each 2 ridges per period
        frac1 = 0.10 + 0.80 * sig(x[1])
        d1 = frac1 * h
        d2 = h - d1
        w1 = np.exp(np.clip(x[2:6], -4.0, 4.0))
        w2 = np.exp(np.clip(x[6:10], -4.0, 4.0))
        layers = [
            {"d": d1, "breaks": widths_to_breaks(w1, p), "eps": [1.0, eps_hi, 1.0, eps_hi]},
            {"d": d2, "breaks": widths_to_breaks(w2, p), "eps": [1.0, eps_hi, 1.0, eps_hi]},
        ]
    elif arch == "3L_asym_2bar":
        # asymmetric 3-layer binary grating [d1, d2, d3], each 2 ridges per period
        wd = np.exp(np.clip(x[1:4], -2.5, 2.5))
        ds = h * wd / np.sum(wd)
        layers = []
        for l in range(3):
            wl = np.exp(np.clip(x[4 + 4 * l:8 + 4 * l], -4.0, 4.0))
            layers.append({"d": float(ds[l]), "breaks": widths_to_breaks(wl, p), "eps": [1.0, eps_hi, 1.0, eps_hi]})
    elif arch == "1L_cont":
        # 1-layer continuous eps(x) in [1, n_max^2] parameterized by 12 Fourier modes (or cosine+sine)
        # x[1:13]: cosine/sine coeffs on 64-pt grid
        Nx = 64
        xs = np.linspace(0.0, 1.0, Nx, endpoint=False)
        u = x[1] * np.ones(Nx)
        for k in range(1, 6):
            u += x[2 * k] * np.cos(2 * np.pi * k * xs) + x[2 * k + 1] * np.sin(2 * np.pi * k * xs)
        eps_g = 1.0 + (eps_hi - 1.0) * sig(u)
        layers = [{"d": h, "eps_grid": eps_g}]
    else:
        raise ValueError(f"Unknown arch {arch}")
    return p, layers


def arch_dim(arch):
    return {
        "1L_2bar_xsym": 4,
        "1L_2bar_asym": 5,
        "1L_3bar_asym": 7,
        "1L_4bar_asym": 9,
        "3L_sym_2bar": 10,
        "3L_sym_1bar_shifted": 5,
        "2L_asym_2bar": 10,
        "3L_asym_2bar": 16,
        "1L_cont": 12,
    }[arch]


def score_design(x, arch, h, n_max, pol, omegas, p_max, p_min=0.40, M=8, T_t=0.81, r_t=0.098):
    p, layers = build_layers(x, arch, h, n_max, p_max, p_min=p_min)
    pc = precompute_layers(layers, M, pol=pol)
    n = len(omegas)
    ts = np.empty(n, dtype=np.complex128)
    for i, w in enumerate(omegas):
        _, ts[i] = solve_rcwa(pc, p, M, w, pol=pol)
    T = np.abs(ts)**2
    # Check if phase unwrapping could be fooled by low T: penalize low T heavily first
    minT = float(np.min(T))
    t_viol = np.maximum(0.0, T_t - T)
    if minT < 0.15:
        return 100.0 + 300.0 * float(np.mean(t_viol**2)) + 200.0 * (T_t - minT)**2, 0.0, minT, 99.0
    phi = np.unwrap(np.angle(ts))
    tau = np.gradient(phi, omegas, edge_order=2)
    dw = float(omegas[-1] - omegas[0])
    tav = float((phi[-1] - phi[0]) / dw)
    dbp = (tav - h) * dw
    rip_arr = np.abs(tau - tav) / max(tav, 1e-6)
    rip = float(np.max(rip_arr))
    r_viol = np.maximum(0.0, rip_arr - r_t)
    # Also slightly penalize extreme excess negative delay
    pen = (120.0 * float(np.mean(t_viol**2)) + 220.0 * float(np.max(t_viol)**2) +
           100.0 * float(np.mean(r_viol**2)) + 200.0 * float(np.max(r_viol)**2))
    # Cap dbp reward if heavily infeasible so optimizer focuses on restoring feasibility first
    if minT < 0.65 or rip > 0.40:
        eff_dbp = min(dbp, 20.0) * 0.3
    else:
        eff_dbp = dbp
    return -eff_dbp + pen, dbp, minT, rip


def search_case(arch, h, n_max, pol, bw_frac, M_coarse=7, n_f_coarse=61,
                n_rand=80, n_local=4, M_polish=12, n_f_polish=161, seed=0):
    """Random screening + multi-start Nelder-Mead polish + fine-grid verification."""
    rng = np.random.default_rng(seed)
    f1, f2 = 1.0 - 0.5 * bw_frac, 1.0 + 0.5 * bw_frac
    p_max = 0.96 / f2  # strictly subwavelength across entire band!
    p_min = max(0.35, 0.55 * p_max)
    ws_c = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, n_f_coarse)
    ws_p = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, n_f_polish)
    ws_v = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, 401)
    dim = arch_dim(arch)

    # 1. Random screening at coarse M
    cands = []
    for k in range(n_rand):
        x = rng.normal(0.0, 1.2, dim)
        x[0] = rng.uniform(-1.5, 2.5)  # bias slightly toward larger p (higher DOS!)
        if arch in ("1L_2bar_asym", "1L_3bar_asym", "1L_4bar_asym"):
            # encourage reasonable fill factors (not all air)
            x[1:] = rng.normal(0.0, 0.9, dim - 1)
            x[2::2] += 0.5  # dielectric bars slightly wider
        elif arch == "1L_cont":
            x[1] = rng.uniform(-0.5, 2.0)
            x[2:] = rng.normal(0.0, 1.5, dim - 2)
        sc, dbp, minT, rip = score_design(x, arch, h, n_max, pol, ws_c, p_max, p_min, M=M_coarse)
        cands.append((sc, x, dbp, minT, rip))
    cands.sort(key=lambda c: c[0])

    best_verified = {"dbp_ex": -1.0}
    # 2. Local Nelder-Mead optimization on top candidates
    for idx in range(min(n_local, len(cands))):
        x0 = cands[idx][1]
        # Stage A: coarse
        res = minimize(lambda z: score_design(z, arch, h, n_max, pol, ws_c, p_max, p_min, M=M_coarse, T_t=0.82, r_t=0.095)[0],
                       x0, method="Nelder-Mead", options={"maxiter": 450, "xatol": 1e-3, "fatol": 1e-3})
        # Stage B: polish at higher M & denser frequency grid
        res = minimize(lambda z: score_design(z, arch, h, n_max, pol, ws_p, p_max, p_min, M=M_polish, T_t=0.805, r_t=0.098)[0],
                       res.x, method="Nelder-Mead", options={"maxiter": 350, "xatol": 5e-4, "fatol": 5e-4})
        p, layers = build_layers(res.x, arch, h, n_max, p_max, p_min)
        # Verify on fine grid at M_polish+4
        M_v = M_polish + 4
        spec = sweep_spectrum(layers, p, M_v, ws_v, pol=pol)
        band = evaluate_band_metrics(spec, h, T_min=0.80, rho=0.10)
        if band["dbp_ex"] > best_verified["dbp_ex"]:
            # Also store serialized layers
            sl = []
            for lay in layers:
                if "breaks" in lay:
                    sl.append({"d": float(lay["d"]), "breaks": [float(v) for v in lay["breaks"]],
                               "eps": [float(v) for v in lay["eps"]]})
                else:
                    sl.append({"d": float(lay["d"]), "eps_grid": [float(v) for v in lay["eps_grid"]]})
            best_verified = {
                **band,
                "arch": arch, "pol": pol, "n_max": n_max, "h_design": h,
                "p": float(p), "bw_target": bw_frac, "M_ver": M_v,
                "x": [float(v) for v in res.x],
                "layers": sl,
                "full_band_minT": float(np.min(spec["T"])),
                "full_band_max_pbal_err": float(np.max(np.abs(spec["power_balance"] - 1.0))),
                "full_band_diff_pow": float(np.max(np.abs(spec["diffraction_power"]))),
            }
    return best_verified


def main():
    t0 = time.time()
    print("=== 2D Periodic RCWA Screening (n_max=3.5 TE, h=0.8 lam0) ===")
    results = []
    configs = [
        # Broad sweep over architectures and bandwidths for Si (n=3.5), h=0.8, TE
        ("1L_2bar_xsym", 0.8, 3.5, "TE", 0.20, 80, 4),
        ("1L_2bar_asym", 0.8, 3.5, "TE", 0.20, 100, 4),
        ("1L_2bar_asym", 0.8, 3.5, "TE", 0.35, 100, 4),
        ("1L_2bar_asym", 0.8, 3.5, "TE", 0.50, 100, 4),
        ("1L_3bar_asym", 0.8, 3.5, "TE", 0.30, 100, 4),
        ("1L_3bar_asym", 0.8, 3.5, "TE", 0.45, 100, 4),
        ("3L_sym_2bar",  0.8, 3.5, "TE", 0.25, 80, 3),
        ("3L_sym_2bar",  0.8, 3.5, "TE", 0.40, 80, 3),
        ("2L_asym_2bar", 0.8, 3.5, "TE", 0.30, 80, 3),
        ("2L_asym_2bar", 0.8, 3.5, "TE", 0.45, 80, 3),
        # Also test thinner Si (h=0.5) and visible TiO2 (n=2.4, h=0.8) and TM!
        ("2L_asym_2bar", 0.5, 3.5, "TE", 0.35, 80, 3),
        ("1L_2bar_asym", 0.5, 3.5, "TE", 0.35, 80, 3),
        ("2L_asym_2bar", 0.8, 3.5, "TM", 0.30, 60, 3),
        ("1L_2bar_asym", 0.8, 2.4, "TE", 0.35, 80, 3),
        ("2L_asym_2bar", 0.8, 2.4, "TE", 0.40, 80, 3),
    ]
    for k, (arch, h, nm, pol, bw, n_rand, n_loc) in enumerate(configs):
        ts = time.time()
        r = search_case(arch, h, nm, pol, bw, M_coarse=6, n_f_coarse=51,
                        n_rand=n_rand, n_local=n_loc, M_polish=10, n_f_polish=121, seed=1000 + k * 37)
        results.append(r)
        tucker = 2.0 * np.pi * h * (nm - 1.0)
        miller = (np.pi / np.sqrt(3.0)) * h * (nm**2 - 1.0)
        print(f"  [{k:2d}] {arch:12s} n={nm} h={h} {pol} bw={bw:.2f}: "
              f"DBP={r['dbp_ex']:6.3f} rad (dw={r.get('dw',0)/(2*np.pi):.3f}, Tmin={r.get('T_min',0):.3f}, rip={r.get('ripple',0):.3f}, p={r.get('p',0):.3f}) "
              f"| /Tuck={r['dbp_ex']/tucker:.2f} /Mill={r['dbp_ex']/miller:.2f} [{time.time()-ts:.1f}s]", flush=True)

    with open("submission/PC-012845/opt_2d_screen.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"Done in {time.time() - t0:.1f}s. Saved submission/PC-012845/opt_2d_screen.json")


if __name__ == "__main__":
    main()
