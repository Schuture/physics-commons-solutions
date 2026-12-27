#!/usr/bin/env python3
"""
Three-channel scalar IAM poles as the two meson masses vary (GeV).
The output records finite samples, including any incomplete paths. An
endpoint evaluation at (0,0) uses the massless determinant. For the
auxiliary path C the light mass is regulated, as recorded in the data.
"""

from functools import lru_cache
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
import math
import numpy as np
from scipy import optimize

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
    # On the symmetric line use the analytic equal-mass projection.
    # The strictly massless point is evaluated separately.
    T2, T4 = iam.T2_T4_matrix_I0J0(s, Mpi, MK, Meta, fpi, L, mu, n_gl=n_gl)
    mlist = [(Mpi, Mpi), (MK, MK), (Meta, Meta)]
    return iam.iam_denom_det(T2, T4, s, mlist, sheet_eps)


def det_I0J0_chiral(E, F0, L, mu, sheet_eps):
    return acp.chiral_denom_matrix_sheet(E, F0, L, mu, sheet_eps)


def energy(row):
    return complex(row["m_MeV"],-row["hG_MeV"])/1000


def track_path(name, pts, L, mu, sheet_eps, E_start, fpi_mode="fixed",
               F0_val=0.080, n_gl=16, max_step=0.060):
    """Track one lower-half-plane root and report the reason for any stop.

    A step >60 MeV or half-width <0.1 MeV requires a separate analysis
    of pole identity. These are numerical safeguards, not physical bounds.
    """
    traj = []
    E_cur = E_start
    stop = None
    for i, (Mpi, MK) in enumerate(pts):
        Mpi, MK = float(Mpi), float(MK)
        Meta = iam.gmo_eta_mass(Mpi,MK)
        f_cur = F0_val if fpi_mode=="fixed" else F0_val*fpi_nlo_ratio(
            Mpi, MK, Meta, F0_val, L, mu)

        @lru_cache(maxsize=64)
        def fn(E):
            if Mpi==MK==0.:
                return det_I0J0_chiral(E,f_cur,L,mu,sheet_eps)
            return det_I0J0(E,Mpi,MK,Meta,f_cur,L,mu,sheet_eps,n_gl=n_gl)

        # Try nearby seeds only. A successful but remote solve is not
        # taken as evidence that we are still on the original branch.
        predicted = E_cur
        if i >= 2:
            predicted += .5*(E_cur-energy(traj[-2]))
        reason = "no converged root from local seeds"
        candidate = None
        for seed in dict.fromkeys([predicted,E_cur,E_cur-.001j]):
            rt = acp.find_root_2d(fn,seed)
            if rt is None:
                continue
            candidate = acp.coordinates(rt)
            if rt.real <= 0 or rt.imag > -.0001:
                reason = "outside lower quadrant or too close to real axis"
                continue
            if i and abs(rt-E_cur)>max_step:
                reason = "root step above guard"
                continue
            break
        else:
            stop = dict(step=i, Mpi_MeV=1000*Mpi, MK_MeV=1000*MK, reason=reason,
                        rejected_candidate_m_hG_MeV=candidate)
            break
        E_cur = rt
        traj.append(dict(step=i,Mpi_MeV=1000*Mpi,MK_MeV=1000*MK,Meta_MeV=1000*Meta,
                         fpi_MeV=1000*f_cur,m_MeV=1000*rt.real,hG_MeV=-1000*rt.imag,
                         abs_reduced_det=abs(fn(rt))))
    info = dict(samples=len(traj), planned=len(pts), n_gl=n_gl, stop=stop,
                max_abs_det=max((r["abs_reduced_det"] for r in traj),default=None),
                max_step_MeV=max((1000*abs(energy(b)-energy(a))
                                  for a,b in zip(traj,traj[1:])),default=0.))
    print(f"  {name} {len(traj)}/{len(pts)}",end=" ")
    if traj:
        print(f"{energy(traj[0])*1000:.3f} -> {energy(traj[-1])*1000:.3f} MeV,"
              f" max step {info['max_step_MeV']:.3f} MeV")
    if stop:
        print("    stopped:",stop)
    return traj,info


def reverse_check(name,pts,forward,L,mu,eps,mode,F0):
    """Double step count and reverse the direction. At the original
    samples compare the roots, and test n=32 separately at selected nodes.
    """
    fine = []
    for a,b in zip(pts,pts[1:]):
        fine.extend((a,tuple((x+y)/2 for x,y in zip(a,b))))
    fine.append(pts[-1])
    rev,diagnostic = track_path(name+"/backwards",fine[::-1],L,mu,eps,
                                energy(forward[-1]),mode,F0)
    if len(rev)==len(fine):
        errors = [abs(energy(r)-energy(f))*1000
                  for r,f in zip(rev[::-2],forward)]
        diagnostic["max_common_node_difference_MeV"] = max(errors)
        diagnostic["common_nodes"] = len(errors)
    # Independent angular-order comparison, including the largest step.
    jumps = [abs(energy(b)-energy(a)) for a,b in zip(forward,forward[1:])]
    indices = sorted({0,len(forward)//4,len(forward)//2,3*len(forward)//4,
                      int(np.argmax(jumps))+1,len(forward)-2})
    changes = {}
    for k in indices:
        point = forward[k]
        mp,mk = map(float,pts[k])
        mh = iam.gmo_eta_mass(mp,mk)
        f = point["fpi_MeV"]/1000
        fn = lambda E: det_I0J0(E,mp,mk,mh,f,L,mu,eps,n_gl=32)
        E = energy(point)
        r32 = acp.find_root_2d(fn,E)
        assert r32 is not None and r32.imag<0 and r32.real>0
        changes[str(k)] = abs(r32-E)*1000
    diagnostic["angular_16_vs_32_at_forward_nodes_MeV"] = changes
    return diagnostic


def find_physical_poles(L, mu, fpi=0.0924):
    """Locate candidate physical starting roots using specified seeds."""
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

    # Lower and higher mass starting roots. Labels are tracking conventions.
    sig_II_0 = min(phys["II"], key=lambda z: z.real)
    sig_V_0 = min(phys["V"], key=lambda z: z.real)
    f0_V_0 = max(phys["V"], key=lambda z: z.real)

    # Build 4 paths in (Mpi, MK) plane
    # Path A (arXiv:2606.14634): fix Mpi=139.57, lower MK -> 139.57, then M0: 139.57 -> 0
    pathA = [(Mpi_p, MK_p + (Mpi_p - MK_p) * t) for t in np.linspace(0, 1, 35)]
    pathA[-1] = (Mpi_p, Mpi_p)
    pathA += [(Mpi_p * (1 - t), Mpi_p * (1 - t)) for t in np.linspace(0, 1, 20)[1:]]

    # Path B (direct simultaneous quark-mass ray): M_i = lambda * M_i^phys
    pathB = [(Mpi_p * (1 - t), MK_p * (1 - t)) for t in np.linspace(0, 1, 45)]

    # Path C: lower Mpi to 2 MeV at fixed MK, then lower both in proportion.
    pathC = [(0.002 + (Mpi_p - 0.002) * (1 - t), MK_p) for t in np.linspace(0, 1, 20)]
    pathC += [(0.002 * (1 - t), MK_p * (1 - t)) for t in np.linspace(0, 1, 40)[1:]]

    # Path D (CLS Tr(M)=const to SU(3)_F symmetric point, then M0 -> 0):
    # Mpi^2 + 2 MK^2 = Mpi_p^2 + 2 MK_p^2 => M_sym = sqrt((Mpi_p^2 + 2 MK_p^2)/3) = 412.7 MeV
    M_sym = math.sqrt((Mpi_p**2 + 2 * MK_p**2) / 3.0)
    pathD = []
    for t in np.linspace(0, 1, 30):
        mp2 = Mpi_p**2 + (M_sym**2 - Mpi_p**2) * t
        mk2 = 0.5 * (Mpi_p**2 + 2 * MK_p**2 - mp2)
        pathD.append((math.sqrt(mp2), math.sqrt(mk2)))
    pathD[-1] = (M_sym, M_sym)
    pathD += [(M_sym * (1 - t), M_sym * (1 - t)) for t in np.linspace(0, 1, 35)[1:]]

    all_trajs = {}
    checks = dict(max_step_guard_MeV=60, minimum_half_width_MeV=.1,
                  F0_matched_MeV=1000*F0_self, forward={}, backward_refined={},
                  physical_seeds_polished_MeV={label:[acp.coordinates(z) for z in roots]
                                              for label,roots in phys.items()})
    paths = {"PathA_2606":pathA, "PathB_ray":pathB,
             "PathC_SU2first":pathC, "PathD_TrM":pathD}
    seeds = {"sigma_II":((1,0,0),sig_II_0),
             "sigma_V":((1,1,1),sig_V_0),
             # Historical key for the second V root. Its identification
             # here is by the octet endpoint, not a physical f0(980) fit.
             "f0_V":((1,1,1),f0_V_0)}
    for mode,F0 in [("running",.080),("matched",F0_self),("fixed",.0924)]:
        if mode!="matched":
            all_trajs[mode] = {}
        print(f"Forward, {mode}, F0={F0*1000:.4f} MeV")
        for pname,pts in paths.items():
            if mode=="matched" and pname!="PathA_2606":
                continue
            for label,(eps,E0) in seeds.items():
                if pname=="PathD_TrM" and label!="sigma_V":
                    continue
                key = pname+"_"+label
                name = mode+"/"+key
                tr,info = track_path(name,pts,L,mu,eps,E0,mode,F0)
                if mode=="matched":
                    all_trajs["self_consistent_"+label] = tr
                else:
                    all_trajs[mode][key] = tr
                checks["forward"][name] = info
                if pname in ("PathA_2606","PathB_ray"):
                    assert len(tr)==len(pts), name
                    if label!="f0_V" and mode!="fixed":
                        checks["backward_refined"][name] = reverse_check(
                            name,pts,tr,L,mu,eps,mode,F0)
    for filename,data in [("trajectories_data.json",all_trajs),
                          ("trajectory_checks.json",checks)]:
        (HERE/filename).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
        print("Saved",filename)


if __name__ == "__main__":
    main()
