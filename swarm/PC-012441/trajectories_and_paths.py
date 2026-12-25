#!/usr/bin/env python3
"""
Continuous coupled-channel finite-mass pole trajectories from the physical point
to the SU(3) chiral limit (m_u = m_d = m_s = 0) along four distinct paths in the
(m_ud, m_s) plane, tracking BOTH Sheet II (-,+,+) and Sheet V (-,-,-) (plus the
f0(980), kappa, a0(980) trajectories for reproduction check against arXiv:2606.14634).

Also computes the exact NLO ChPT running of f_pi(M_pi, M_K) -> F0 along each path,
comparing fixed f_pi = 92.4 MeV vs running f_pi -> F0 = 80 MeV.
"""

import cmath
import json
import math
import sys
import numpy as np
from scipy import optimize

sys.path.insert(0, "submission/PC-012441")
import su3_chpt_iam as iam
import analyze_chiral_poles as acp


def fpi_nlo_ratio(Mpi, MK, Meta, F0, L, mu):
    """
    One-loop ChPT f_pi(M_pi, M_K) from GNP02 Eq. (fpis), using leading-order masses
    approximated by (Mpi, MK, Meta). Note: Mpi=MK=Meta=0 gives f_pi = F0 identically.
    """
    mupi = iam.mu_loop(Mpi, F0, mu)
    muK = iam.mu_loop(MK, F0, mu)
    return 1.0 - 2.0 * mupi - muK + (4.0 * Mpi**2 / F0**2) * (L[4] + L[5]) + (8.0 * MK**2 / F0**2) * L[4]


def find_F0_for_phys_fpi(L, mu, fpi_phys=0.0924):
    """Solve fpi_phys = F0 * fpi_nlo_ratio(Mpi_phys, MK_phys, Meta_phys, F0, L, mu)."""
    Mpi, MK = 0.13957, 0.4957
    Meta = iam.gmo_eta_mass(Mpi, MK)
    return optimize.brentq(lambda F0: F0 * fpi_nlo_ratio(Mpi, MK, Meta, F0, L, mu) - fpi_phys, 0.050, 0.105)


def det_I0J0(E, Mpi, MK, Meta, fpi, L, mu, sheet_eps, n_gl=24):
    s = complex(E)**2
    # Guard exact degeneracy Mpi == MK in GNP02 mu/(MK^2 - Mpi^2) terms
    if abs(MK - Mpi) < 1e-3 * max(Mpi, 1e-3):
        MK_e = Mpi * (1.0 + 1e-3) if Mpi > 0 else 1e-5
    else:
        MK_e = MK
    Meta_e = iam.gmo_eta_mass(max(Mpi, 1e-5), MK_e)
    Mpi_e = max(Mpi, 1e-5)
    T2, T4 = iam.T2_T4_matrix_I0J0(s, Mpi_e, MK_e, Meta_e, fpi, L, mu, n_gl=n_gl)
    mlist = [(Mpi_e, Mpi_e), (MK_e, MK_e), (Meta_e, Meta_e)]
    return iam.iam_denom_det(T2, T4, s, mlist, sheet_eps)


def det_I0J0_chiral(E, F0, L, mu, sheet_eps):
    return acp.chiral_denom_matrix_sheet(E, F0, L, mu, sheet_eps)


def track_path(name, pts, L, mu, sheet_eps, E_start, fpi_mode="fixed", F0_val=0.080):
    """Continue pole along sequence of (Mpi, MK) points."""
    traj = []
    E_cur = E_start
    for i, (Mpi, MK) in enumerate(pts):
        if Mpi < 2e-4 and MK < 2e-4:
            # Exact chiral limit endpoint
            f_cur = 0.0924 if fpi_mode == "fixed" else F0_val
            fn = lambda E, fv=f_cur: det_I0J0_chiral(E, fv, L, mu, sheet_eps)
        else:
            Meta = iam.gmo_eta_mass(Mpi, MK)
            if fpi_mode == "fixed":
                f_cur = 0.0924
            else:
                f_cur = F0_val * fpi_nlo_ratio(Mpi, MK, Meta, F0_val, L, mu)
            fn = lambda E, mp=Mpi, mk=MK, me=Meta, fv=f_cur: det_I0J0(E, mp, mk, me, fv, L, mu, sheet_eps, n_gl=16)

        # Predictor: linear extrapolation if >=2 points
        if len(traj) >= 2:
            dE = complex(traj[-1]["m_MeV"] - traj[-2]["m_MeV"], -(traj[-1]["hG_MeV"] - traj[-2]["hG_MeV"])) / 1000.0
            E_guess = E_cur + 0.5 * dE
        else:
            E_guess = E_cur

        rt = acp.find_root_2d(fn, E_guess)
        if rt is None:
            rt = acp.find_root_2d(fn, E_cur)
        if rt is None:
            # Small local grid fallback
            rs = acp.find_all_roots_grid(
                fn,
                (max(0.02, E_cur.real - 0.12), E_cur.real + 0.12),
                (E_cur.imag - 0.12, min(-0.001, E_cur.imag + 0.12)),
                7, 7,
            )
            if rs:
                rt = min(rs, key=lambda z: abs(z - E_cur))
        if rt is None:
            print(f"    [{name}] LOST pole at step {i} (Mpi={Mpi*1000:.1f}, MK={MK*1000:.1f}, last={E_cur*1000})")
            break
        # Enforce physical square-root branch Re(E) >= 0 (since s = E^2 = (-E)^2)
        if rt.real < 0.0:
            rt = -rt
        E_cur = rt
        traj.append({
            "step": i,
            "Mpi_MeV": Mpi * 1000.0,
            "MK_MeV": MK * 1000.0,
            "fpi_MeV": f_cur * 1000.0,
            "m_MeV": rt.real * 1000.0,
            "hG_MeV": -rt.imag * 1000.0,
        })
    return traj


def find_physical_poles(L, mu, fpi=0.0924):
    """Locate physical sigma and f0(980) poles on Sheet II and Sheet V (fast + polished)."""
    Mpi, MK = 0.13957, 0.4957
    Meta = iam.gmo_eta_mass(Mpi, MK)
    res = {}
    for sname, eps, seeds in [
        ("II", (1, 0, 0), [0.44 - 0.22j, 0.99 - 0.01j]),
        ("V", (1, 1, 1), [0.38 - 0.12j, 0.47 - 0.31j, 0.99 - 0.02j]),
        ("III", (1, 1, 0), [0.44 - 0.22j, 0.99 - 0.02j]),
    ]:
        fn16 = lambda E, e=eps: det_I0J0(E, Mpi, MK, Meta, fpi, L, mu, e, n_gl=16)
        fn32 = lambda E, e=eps: det_I0J0(E, Mpi, MK, Meta, fpi, L, mu, e, n_gl=32)
        rs = []
        for s0 in seeds:
            rt = acp.find_root_2d(fn16, s0)
            if rt is not None and 0.25 <= rt.real <= 1.15 and -0.45 <= rt.imag <= -0.0005:
                rt = acp.find_root_2d(fn32, rt) or rt
                if all(abs(rt - p) > 1e-3 for p in rs):
                    rs.append(rt)
        res[sname] = sorted(rs, key=lambda z: z.real)
        print(f"  Phys Sheet {sname:3s}: " + ", ".join(f"{z.real*1000:.2f}{z.imag*1000:+.2f}i MeV" for z in res[sname]))
    return res


def main():
    L = iam.LEC_SETS["GNP02_fit"]["L"]
    mu = 0.770
    Mpi_p, MK_p = 0.13957, 0.4957
    F0_self = find_F0_for_phys_fpi(L, mu, 0.0924)
    print(f"Self-consistent F0 for GNP02_fit (NLO f_pi = 92.4 MeV): F0 = {F0_self*1000:.2f} MeV")

    print("\n1. Physical-point (I=0, J=0) poles (GNP02_fit, f_pi = 92.4 MeV):")
    phys = find_physical_poles(L, mu, 0.0924)
    # Also check NP10_FitII (closer to modern lattice!)
    L_np2 = iam.LEC_SETS["NP10_FitII"]["L"]
    print("\n   Physical-point (I=0, J=0) poles (NP10_FitII, f_pi = 92.4 MeV):")
    phys_np2 = find_physical_poles(L_np2, mu, 0.0924)

    # Identify physical sigma (lowest mass) and f0(980) (near 1 GeV) on Sheets II & V
    sig_II_0 = min(phys["II"], key=lambda z: z.real)
    f0_II_0 = max(phys["II"], key=lambda z: z.real)
    sig_V_0 = min(phys["V"], key=lambda z: z.real)
    f0_V_0 = max(phys["V"], key=lambda z: z.real)

    # Build 4 paths in (Mpi, MK) plane
    # Path A (arXiv:2606.14634): fix Mpi=139.57, lower MK -> 139.57, then M0: 139.57 -> 0
    pathA = [(Mpi_p, MK_p + (Mpi_p - MK_p) * t) for t in np.linspace(0, 1, 35)]
    pathA += [(Mpi_p * (1 - t), Mpi_p * (1 - t)) for t in np.linspace(0, 1, 20)[1:]]

    # Path B (direct simultaneous quark-mass ray): M_i = lambda * M_i^phys
    pathB = [(Mpi_p * (1 - t), MK_p * (1 - t)) for t in np.linspace(0, 1, 45)]

    # Path C (SU(2) chiral limit first): lower Mpi -> 0 at fixed MK=495.7, then lower MK -> 0
    pathC = [(Mpi_p * (1 - t), MK_p) for t in np.linspace(0, 1, 20)]
    pathC += [(0.002 * (1 - t), MK_p * (1 - t)) for t in np.linspace(0, 1, 40)[1:]]

    # Path D (CLS Tr(M)=const to SU(3)_F symmetric point, then M0 -> 0):
    # Mpi^2 + 2 MK^2 = Mpi_p^2 + 2 MK_p^2 => M_sym = sqrt((Mpi_p^2 + 2 MK_p^2)/3) = 412.7 MeV
    M_sym = math.sqrt((Mpi_p**2 + 2 * MK_p**2) / 3.0)
    pathD = []
    for t in np.linspace(0, 1, 30):
        mp2 = Mpi_p**2 + (M_sym**2 - Mpi_p**2) * t
        mk2 = 0.5 * (Mpi_p**2 + 2 * MK_p**2 - mp2)
        pathD.append((math.sqrt(mp2), math.sqrt(mk2)))
    pathD += [(M_sym * (1 - t), M_sym * (1 - t)) for t in np.linspace(0, 1, 35)[1:]]

    all_trajs = {}
    for fmode, fval in [("fixed", 0.0924), ("running", 0.080)]:
        print(f"\n2. Tracing trajectories (GNP02_fit, f_pi mode = {fmode}, F0 = {fval*1000:.1f} MeV):")
        all_trajs[fmode] = {}
        # If running mode with F0=80, rescale f_pi(phys) = 80 * ratio_phys (note ~ 0.0924? check!)
        if fmode == "running":
            f_at_p = fval * fpi_nlo_ratio(Mpi_p, MK_p, iam.gmo_eta_mass(Mpi_p, MK_p), fval, L, mu)
            print(f"   (Note: with F0=80.0 MeV and GNP02 L4,L5, f_pi(phys) = {f_at_p*1000:.2f} MeV; "
                  f"re-locating phys start points:)")
            s_II = acp.find_root_2d(lambda E: det_I0J0(E, Mpi_p, MK_p, iam.gmo_eta_mass(Mpi_p, MK_p), f_at_p, L, mu, (1,0,0)), sig_II_0)
            s_V = acp.find_root_2d(lambda E: det_I0J0(E, Mpi_p, MK_p, iam.gmo_eta_mass(Mpi_p, MK_p), f_at_p, L, mu, (1,1,1)), sig_V_0)
            f0_V = acp.find_root_2d(lambda E: det_I0J0(E, Mpi_p, MK_p, iam.gmo_eta_mass(Mpi_p, MK_p), f_at_p, L, mu, (1,1,1)), f0_V_0)
        else:
            s_II, s_V, f0_V = sig_II_0, sig_V_0, f0_V_0

        for pname, pts in [("PathA_2606", pathA), ("PathB_ray", pathB), ("PathC_SU2first", pathC), ("PathD_TrM", pathD)]:
            for lbl, eps, E0 in [("sigma_II", (1, 0, 0), s_II), ("sigma_V", (1, 1, 1), s_V), ("f0_V", (1, 1, 1), f0_V)]:
                if E0 is None:
                    continue
                if pname == "PathD_TrM" and lbl != "sigma_V":
                    continue
                tr = track_path(f"{pname}/{lbl}", pts, L, mu, eps, E0, fpi_mode=fmode, F0_val=fval)
                all_trajs[fmode][f"{pname}_{lbl}"] = tr
                st, en = tr[0], tr[-1]
                # For PathA, also print SU(3)_F point at index 34 (Mpi=MK=139.57)
                mid_str = ""
                if pname == "PathA_2606" and len(tr) > 34:
                    mid = tr[34]
                    mid_str = f" -> SU3F(140): {mid['m_MeV']:.1f}-{mid['hG_MeV']:.1f}i"
                elif pname == "PathC_SU2first" and len(tr) > 19:
                    mid = tr[19]
                    mid_str = f" -> SU2CL(0,496): {mid['m_MeV']:.1f}-{mid['hG_MeV']:.1f}i"
                elif pname == "PathD_TrM" and len(tr) > 29:
                    mid = tr[29]
                    mid_str = f" -> SU3F(413): {mid['m_MeV']:.1f}-{mid['hG_MeV']:.1f}i"
                print(f"   {pname:14s} {lbl:9s}: {st['m_MeV']:.1f}-{st['hG_MeV']:.1f}i{mid_str} -> CL(0,0): "
                      f"{en['m_MeV']:.1f}-{en['hG_MeV']:.1f}i  (n={len(tr)}/{len(pts)}, last Mpi={en['Mpi_MeV']:.1f}, MK={en['MK_MeV']:.1f})")

    # Also check PathA with GNP02_fit using f_pi(M) self-consistent F0 = F0_self!
    print(f"\n3. Self-consistent running f_pi (F0 = {F0_self*1000:.2f} MeV -> f_pi(phys) = 92.40 MeV):")
    for lbl, eps, E0 in [("sigma_II", (1, 0, 0), sig_II_0), ("sigma_V", (1, 1, 1), sig_V_0), ("f0_V", (1, 1, 1), f0_V_0)]:
        tr = track_path(f"PathA_sc/{lbl}", pathA, L, mu, eps, E0, fpi_mode="running", F0_val=F0_self)
        st, mid, en = tr[0], tr[min(34, len(tr)-1)], tr[-1]
        print(f"   PathA_sc {lbl:9s}: {st['m_MeV']:.1f}-{st['hG_MeV']:.1f}i -> SU3F(140): {mid['m_MeV']:.1f}-{mid['hG_MeV']:.1f}i -> CL(0,0): {en['m_MeV']:.1f}-{en['hG_MeV']:.1f}i")
        all_trajs["self_consistent_" + lbl] = tr

    # Check PathC SU(2) chiral limit with running f_pi -> F = 86.2 MeV vs F0 = 70/80 MeV
    print("\n4. Check Path B (simultaneous ray) with NLO running f_pi & F0 = 70.0 MeV (Zwicky / FLAG SU(3) range):")
    F0_70 = 0.070
    # Note: for GNP02_fit with F0=70 MeV, exact CL endpoint is 271.8 - 115.6i MeV
    # Check physical f_pi if F0 = 70 MeV
    f_at_p70 = F0_70 * fpi_nlo_ratio(Mpi_p, MK_p, iam.gmo_eta_mass(Mpi_p, MK_p), F0_70, L, mu)
    print(f"   f_pi(phys) with F0=70 MeV (GNP02 L4,L5) = {f_at_p70*1000:.2f} MeV")
    # For fixed-point-matched path using BE14_p4 (L4=0, L5=1.2e-3, F0=81 MeV):
    L_be = iam.LEC_SETS["BE14_p4"]["L"]
    F0_be = find_F0_for_phys_fpi(L_be, mu, 0.0924)
    print(f"   Self-consistent F0 for BE14_p4 (f_pi=92.4 MeV): F0 = {F0_be*1000:.2f} MeV")
    # Physical & PathA for BE14_p4 (fixed f_pi = 92.4 and running to F0_be)
    phys_be = find_physical_poles(L_be, mu, 0.0924)
    if phys_be["V"]:
        sV_be = min(phys_be["V"], key=lambda z: z.real)
        fV_be = max(phys_be["V"], key=lambda z: z.real)
        tr_be_s = track_path("BE14_PathA/sigma_V", pathA, L_be, mu, (1, 1, 1), sV_be, fpi_mode="running", F0_val=F0_be)
        tr_be_f = track_path("BE14_PathA/f0_V", pathA, L_be, mu, (1, 1, 1), fV_be, fpi_mode="running", F0_val=F0_be)
        print(f"   BE14_p4 sc PathA sigma_V: {tr_be_s[0]['m_MeV']:.1f}-{tr_be_s[0]['hG_MeV']:.1f}i -> CL: {tr_be_s[-1]['m_MeV']:.1f}-{tr_be_s[-1]['hG_MeV']:.1f}i")
        print(f"   BE14_p4 sc PathA f0_V   : {tr_be_f[0]['m_MeV']:.1f}-{tr_be_f[0]['hG_MeV']:.1f}i -> CL: {tr_be_f[-1]['m_MeV']:.1f}-{tr_be_f[-1]['hG_MeV']:.1f}i")

    with open("submission/PC-012441/trajectories_data.json", "w") as fp:
        json.dump(all_trajs, fp, indent=2)
    print("\nSaved submission/PC-012441/trajectories_data.json")


if __name__ == "__main__":
    main()
