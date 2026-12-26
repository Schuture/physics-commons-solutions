"""Test broadening kernel SHAPE (Lorentzian vs Gaussian vs Heaviside vs Voigt/exp)
and triad-width combination rule (sum vs L2 vs max vs D_S+wave) on DNS data."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
import numpy as np
from rbwke import helical_vec_batch, build_eta_field, build_slow_k_representatives


def eval_with_kernel(d, closure="edqnm_std", lam=0.36, kernel="lorentz",
                     combine="sum", include_eta_k=True, eta_scale=1.0,
                     eta_override_func=None):
    params = d["params"]
    kmax = d["kmax"]
    Omega = params["Omega"]
    EW_pz = np.array(d["EW_pz"], dtype=float)
    cnt_pz = np.array(d["cnt_pz"], dtype=float)
    E2D_k = np.array(d["E2D_k"], dtype=float)
    Ew_k = np.array(d["Ew_k"], dtype=float)
    cnt_s = np.array(d["cnt_p_slow"], dtype=float)
    qW = np.where(cnt_pz > 0, EW_pz / np.maximum(cnt_pz, 1.0), 0.0)
    E2D_m_arr = np.where(cnt_s > 0, E2D_k / np.maximum(cnt_s, 1.0), 0.0)
    Ew_m_arr = np.where(cnt_s > 0, Ew_k / np.maximum(cnt_s, 1.0), 0.0)

    k1 = np.arange(-kmax, kmax + 1, dtype=float)
    Px, Py, Pz = np.meshgrid(k1, k1, k1, indexing="ij")
    Pm = np.sqrt(Px * Px + Py * Py + Pz * Pz)
    Pperp = np.sqrt(Px * Px + Py * Py)
    wm = (Pm <= kmax) & (Pz != 0)
    px, py, pz, pm, pperp = Px[wm], Py[wm], Pz[wm], Pm[wm], Pperp[wm]
    qp_all = qW[np.rint(pperp).astype(int), np.rint(np.abs(pz)).astype(int)]
    hpx, hpy, hpz = helical_vec_batch(px, py, pz)
    wp_all = -2.0 * Omega * pz / pm
    if eta_override_func is not None:
        eta_p_all = eta_scale * eta_override_func(px, py, pz, pm, pperp)
    else:
        eta_p_all = eta_scale * build_eta_field(px, py, pz, pm, pperp, params, d, closure, lam)

    reps = build_slow_k_representatives(kmax)
    res = {k: np.zeros(kmax) for k in ["T_2D", "T_w", "T_2D_ho", "T_2D_he", "T_w_ho", "T_w_he", "F_2D", "nu_2D", "F_w", "nu_w"]}
    for s in range(1, kmax + 1):
        orbits = reps.get(s, [])
        if not orbits:
            continue
        tot_cnt = sum(c for _, c in orbits)
        E2D_m, Ew_m = E2D_m_arr[s], Ew_m_arr[s]
        acc = {k: 0.0 for k in ["F2_ho", "F2_he", "L2_ho", "L2_he", "Fw_ho", "Fw_he", "Lw_ho", "Lw_he"]}
        for (kxi, kyi), oc in orbits:
            kxv, kyv = float(kxi), float(kyi)
            kn = np.hypot(kxv, kyv)
            ehx, ehy = -kyv / kn, kxv / kn
            qx, qy, qz = -(kxv + px), -(kyv + py), -pz
            qp2 = qx * qx + qy * qy
            qm = np.sqrt(qp2 + qz * qz)
            v = qm <= kmax
            qxv, qyv, qzv, qmv, qpv = qx[v], qy[v], qz[v], qm[v], np.sqrt(qp2[v])
            pxv, pyv, pzv, pmv = px[v], py[v], pz[v], pm[v]
            qp = qp_all[v]
            qq = qW[np.rint(qpv).astype(int), np.rint(np.abs(qzv)).astype(int)]
            nz = (qp > 0) | (qq > 0)
            qxv, qyv, qzv, qmv, qpv = qxv[nz], qyv[nz], qzv[nz], qmv[nz], qpv[nz]
            pxv, pyv, pzv, pmv = pxv[nz], pyv[nz], pzv[nz], pmv[nz]
            qp, qq = qp[nz], qq[nz]
            hpxv, hpyv, hpzv = hpx[v][nz], hpy[v][nz], hpz[v][nz]
            hqxv, hqyv, hqzv = helical_vec_batch(qxv, qyv, qzv)
            wpv = wp_all[v][nz]
            wqv = -2.0 * Omega * qzv / qmv
            ep = eta_p_all[v][nz]
            if eta_override_func is not None:
                eq = eta_scale * eta_override_func(qxv, qyv, qzv, qmv, qpv)
                ek = float(eta_scale * eta_override_func(np.array([kxv]), np.array([kyv]), np.array([0.0]), np.array([kn]), np.array([kn]))[0]) if include_eta_k else 0.0
            else:
                eq = eta_scale * build_eta_field(qxv, qyv, qzv, qmv, qpv, params, d, closure, lam)
                ek = float(eta_scale * build_eta_field(np.array([kxv]), np.array([kyv]), np.array([0.0]), np.array([kn]), np.array([kn]), params, d, closure, lam)[0]) if include_eta_k else 0.0
            if combine == "sum":
                G = ek + ep + eq
            elif combine == "l2":
                G = np.sqrt(ek * ek + ep * ep + eq * eq)
            elif combine == "max":
                G = np.maximum(ek, np.maximum(ep, eq))
            else:
                raise ValueError(combine)

            apx, apy, apz = np.conj(hpxv), np.conj(hpyv), np.conj(hpzv)
            for kind, sq in [("ho", +1), ("he", -1)]:
                aqx, aqy, aqz = (np.conj(hqxv), np.conj(hqyv), np.conj(hqzv)) if sq == 1 else (hqxv, hqyv, hqzv)
                dw = wpv + sq * wqv
                if kernel == "lorentz":
                    L = G / (G * G + dw * dw)
                elif kernel == "gauss":
                    # Same integral pi and peak height 1/G: sqrt(pi/2)/G * exp(-dw^2 / (2 G^2))
                    # Wait: standard exp(-0.5 dw^2 / G^2) normalized to integral_inf = pi: sqrt(pi/2)/G * exp(-0.5 dw^2 / G^2)
                    # Note Lorentz integral is pi, peak 1/G. Match integral pi AND peak 1/G:
                    # int_inf (1/G) exp(-dw^2 / (pi G^2)) dw = pi! (EXACT same peak AND integral as Lorentz!)
                    L = (1.0 / G) * np.exp(-(dw * dw) / (np.pi * G * G))
                elif kernel == "heaviside":
                    # Match integral pi AND peak 1/G: (1/G) on |dw| < pi G / 2
                    L = np.where(np.abs(dw) < 0.5 * np.pi * G, 1.0 / G, 0.0)
                else:
                    raise ValueError(kernel)
                cxx = apy * aqz - apz * aqy
                cxy = apz * aqx - apx * aqz
                cxz = apx * aqy - apy * aqx
                fac_k = 0.5 * (sq * qmv - pmv)
                Me_h = fac_k * (ehx * cxx + ehy * cxy)
                vpx = (-1j * kn) * aqy - sq * qmv * (-aqz * ehy)
                vpy = (-1j * kn) * (-aqx) - sq * qmv * (aqz * ehx)
                vpz = -sq * qmv * (aqx * ehy - aqy * ehx)
                Mp_h = 0.5 * (apx * vpx + apy * vpy + apz * vpz)
                vqx = pmv * (ehy * apz) + (1j * kn) * (-apy)
                vqy = pmv * (-ehx * apz) + (1j * kn) * apx
                vqz = pmv * (ehx * apy - ehy * apx)
                Mq_h = 0.5 * (aqx * vqx + aqy * vqy + aqz * vqz)
                acc[f"F2_{kind}"] += oc * 4.0 * float(np.sum(L * (np.abs(Me_h) ** 2) * qp * qq))
                acc[f"L2_{kind}"] += oc * 4.0 * float(np.sum(L * np.real(Me_h * (np.conj(Mp_h) * qq + np.conj(Mq_h) * qp)) * 2.0))

                Me_w = fac_k * cxz
                wpx = (1j * kn) * (-aqz * ehy) - sq * qmv * aqy
                wpy = (1j * kn) * (aqz * ehx) - sq * qmv * (-aqx)
                wpz = (1j * kn) * (aqx * ehy - aqy * ehx)
                Mp_w = 0.5 * (apx * wpx + apy * wpy + apz * wpz)
                wqx = pmv * (-apy) - (1j * kn) * (ehy * apz)
                wqy = pmv * apx - (1j * kn) * (-ehx * apz)
                wqz = -(1j * kn) * (ehx * apy - ehy * apx)
                Mq_w = 0.5 * (aqx * wqx + aqy * wqy + aqz * wqz)
                acc[f"Fw_{kind}"] += oc * 4.0 * float(np.sum(L * (np.abs(Me_w) ** 2) * qp * qq))
                acc[f"Lw_{kind}"] += oc * 4.0 * float(np.sum(L * np.real(Me_w * (np.conj(Mp_w) * qq + np.conj(Mq_w) * qp)) * 2.0))

        sc = cnt_s[s] / max(tot_cnt, 1)
        idx = s - 1
        for kind in ["ho", "he"]:
            res[f"T_2D_{kind}"][idx] = (acc[f"F2_{kind}"] + acc[f"L2_{kind}"] * E2D_m) * sc
            res[f"T_w_{kind}"][idx] = (acc[f"Fw_{kind}"] + acc[f"Lw_{kind}"] * Ew_m) * sc
        res["F_2D"][idx] = (acc["F2_ho"] + acc["F2_he"]) * sc
        res["nu_2D"][idx] = -0.5 * (acc["L2_ho"] + acc["L2_he"]) / max(tot_cnt, 1)
        res["F_w"][idx] = (acc["Fw_ho"] + acc["Fw_he"]) * sc
        res["nu_w"][idx] = -0.5 * (acc["Lw_ho"] + acc["Lw_he"]) / max(tot_cnt, 1)
        res["T_2D"][idx] = res["T_2D_ho"][idx] + res["T_2D_he"][idx]
        res["T_w"][idx] = res["T_w_ho"][idx] + res["T_w_he"][idx]
    return res


if __name__ == "__main__":
    path = sys.argv[1]
    d = json.load(open(path))
    eps = d["eps_inj"]
    dns_2d = np.array(d["TW2D_k"][1:d["kmax"] + 1])
    dns_w = np.array(d["TWw_k"][1:d["kmax"] + 1])
    print(f"=== Kernel & combination test on {path} ===")
    print(f"DNS: P_W2D/e={d['P_W2D']/eps:+.4f} (ho={d['P_W2D_ho']/eps:+.4f}, he={d['P_W2D_he']/eps:+.4f}) | "
          f"P_Ww/e={d['P_Ww']/eps:+.4f} (ho={d['P_Ww_ho']/eps:+.4f}, he={d['P_Ww_he']/eps:+.4f})")
    tests = [
        ("EDQ lor sum",  dict(closure="edqnm_std", kernel="lorentz", combine="sum")),
        ("EDQ gau sum",  dict(closure="edqnm_std", kernel="gauss", combine="sum")),
        ("EDQ hvs sum",  dict(closure="edqnm_std", kernel="heaviside", combine="sum")),
        ("EDQ lor l2",   dict(closure="edqnm_std", kernel="lorentz", combine="l2")),
        ("EDQ lor max",  dict(closure="edqnm_std", kernel="lorentz", combine="max")),
        ("EDQ lor no_k", dict(closure="edqnm_std", kernel="lorentz", combine="sum", include_eta_k=False)),
        ("LD  lor sum",  dict(closure="linear_damp", kernel="lorentz", combine="sum")),
        ("SWP gau sum",  dict(closure="sweeping", kernel="gauss", combine="sum")),
        ("SWP lor sum",  dict(closure="sweeping", kernel="lorentz", combine="sum")),
        ("WT  lor sum",  dict(closure="wt_galtier", kernel="lorentz", combine="sum")),
    ]
    for nm, kw in tests:
        r = eval_with_kernel(d, **kw)
        c2 = np.dot(dns_2d, r["T_2D"]) / (np.linalg.norm(dns_2d) * np.linalg.norm(r["T_2D"]) + 1e-30)
        cw = np.dot(dns_w, r["T_w"]) / (np.linalg.norm(dns_w) * np.linalg.norm(r["T_w"]) + 1e-30)
        print(f"{nm:14s}: P_W2D/e={r['T_2D'].sum()/eps:+.4f} (ho={r['T_2D_ho'].sum()/eps:+.4f}, he={r['T_2D_he'].sum()/eps:+.4f}, cos={c2:.3f}, kpk={int(np.argmax(r['T_2D'])+1):2d}) | "
              f"P_Ww/e={r['T_w'].sum()/eps:+.4f} (ho={r['T_w_ho'].sum()/eps:+.4f}, he={r['T_w_he'].sum()/eps:+.4f}, cos={cw:.3f}) | min_nu2={r['nu_2D'].min():+.3f}")
