"""
Script 1 for PC-002065 (CeCoIn5 Q-phase):
  1. Exact static bare susceptibility matrices in the coupled Block A = {Sz, Im_dz, Re_dd}
     plus Sdbar and singlet d-wave FFLO across three 2D tight-binding models:
       - ModelA_nodal:   Kato-Batista-Vekhter nodal-nested (Q1 = 2 k_N1)
       - ModelB_hotspot: CeCoIn5 alpha-sheet hot-spot gapped (spin gap = 0.557 t)
       - ModelC_curved:  Curved Fermi surface with 2 k_N > Q1
  2. Verification checks:
       - Exact analytical 2x2 Bogoliubov evaluator vs brute-force 4x4 eigh (< 1e-13).
       - Free-electron 2D Pauli susceptibility limit vs exact complete elliptic integral K(k).
       - Zero-field symmetry check: chi_{Sz, Re_dd}(h=0) = chi_{Im_dz, Re_dd}(h=0) = 0 (< 1e-15).
  3. k-mesh convergence table: Nk = 128, 256, 512, 1024, and 1536 at Q1, plus Nk = 128..1024
     convergence of the uniform q=0 equal-spin triplet eigenvalue lam_PP^NM(0).
  4. SC vs Normal-State No-Go Bounds (Theorem 2):
       - Exact 2x2 non-unitary triplet PDW eigenvalue lam_PP(SC) vs lam_PP(NM) at Q1 and q=0.
       - Preemption threshold ratios R_preempt(h, T) = lam_PP^NM(0) / lam_PP^NM(Q1) across
         Models A, B, C, fields h, and temperatures T.
       - Primary all-momentum normal-state stability bounds (Vt <= Vt_NM(0) for static
         q-independent Vt, as required for any translationally invariant V(k-k') projected
         onto f_-(p)) alongside Q1-only ceiling bounds (Vt(Q1) <= Vt_NM(Q1), reachable only
         for a Q1-peaked kernel with Vt(Q1)/Vt(0) > R_preempt), explicit Q1-peaked small-J
         pairing-dominated onset audit (keeping the normal state at Q1 stable up to h=0.40),
         and Model A high-field all-q linearized ceilings up to h_c2^u = 0.3972.
  5. Wavevector q-scans along [110] (Models A, B, C), full 2D BZ global-maximum audit of
     lam_PP^NM(q), and field evolution of peak wavevectors Q*_SDW(h) vs q*_FFLO(h).
  6. T -> 0 scaling in Model A at Nk = 1024 and T-scaling of R_preempt(T) across Models A, B, C.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json, time
import numpy as np
from scipy.special import ellipk
from scipy.optimize import brentq

sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
s0 = np.eye(2, dtype=complex)
isy = 1j * sy
sd = (sx + sy) / np.sqrt(2)
sdbar = (sx - sy) / np.sqrt(2)

MODELS = {
    "ModelA_nodal":   {"sign_t": +1.0, "tp": 0.0,   "tpp": 0.0,   "mu":  0.749, "desc": "Kato-Batista-Vekhter nodal-nested (Q1 = 2 k_N1)"},
    "ModelB_hotspot": {"sign_t": -1.0, "tp": 0.35,  "tpp": -0.10, "mu": -0.800, "desc": "CeCoIn5 alpha-sheet hot-spot gapped (spin gap = 0.557 t)"},
    "ModelC_curved":  {"sign_t": +1.0, "tp": 0.40,  "tpp": 0.0,   "mu":  0.250, "desc": "Curved FS with 2 k_N > Q1 (off-nodal nesting)"},
}
Q1 = (0.88 * np.pi, 0.88 * np.pi)

def exact_4x4_eigh_check(Nk=64, tp=0.35, tpp=-0.10, mu=-0.80, Delta0=0.4, h=0.20, T=0.015, Q=Q1, sign_t=-1.0):
    """Reference brute-force 4x4 eigh for verifying the fast analytical Bogoliubov evaluator."""
    ks = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing='ij')
    eps_fn = lambda x, y: sign_t*2.0*(np.cos(x)+np.cos(y)) - 4.0*tp*np.cos(x)*np.cos(y) - 2.0*tpp*(np.cos(2*x)+np.cos(2*y)) - mu
    eta_d = lambda x, y: np.cos(x) - np.cos(y)
    h_mat = h * sdbar

    def diag_H(x, y):
        N = x.size
        eps = eps_fn(x, y).ravel()
        D = (Delta0 * eta_d(x, y)).ravel()
        H = np.zeros((N, 4, 4), dtype=complex)
        H[:, :2, :2] = eps[:, None, None] * s0[None] - h_mat[None]
        H[:, 2:, 2:] = -eps[:, None, None] * s0[None] + h_mat.T[None]
        H[:, :2, 2:] = D[:, None, None] * isy[None]
        H[:, 2:, :2] = D[:, None, None] * isy.conj().T[None]
        return np.linalg.eigh(H)

    ek, Uk = diag_H(kx, ky)
    ekQ, UkQ = diag_H(kx + Q[0], ky + Q[1])
    N = ek.shape[0]
    fk = 1.0 / (np.exp(np.clip(ek / T, -500, 500)) + 1.0)
    fkQ = 1.0 / (np.exp(np.clip(ekQ / T, -500, 500)) + 1.0)
    dE = ek[:, :, None] - ekQ[:, None, :]
    df = fk[:, :, None] - fkQ[:, None, :]
    small = np.abs(dE) < 1e-11
    L_ba = np.where(small, fk[:, :, None]*(1.0 - fk[:, :, None])/T, -df / np.where(small, 1.0, dE)).transpose(0, 2, 1)

    px = (kx + 0.5*Q[0]).ravel()
    py = (ky + 0.5*Q[1]).ravel()
    fval = np.sin(px) - np.sin(py)
    f_d = np.cos(px) - np.cos(py)

    M_Sz = np.zeros((N, 4, 4), dtype=complex)
    M_Sz[:, :2, :2] = sz[None]; M_Sz[:, 2:, 2:] = -sz.T[None]
    M_Sdb = np.zeros((N, 4, 4), dtype=complex)
    M_Sdb[:, :2, :2] = sdbar[None]; M_Sdb[:, 2:, 2:] = -sdbar.T[None]

    def make_P(W, fv):
        MPd = np.zeros((N, 4, 4), dtype=complex)
        MP = np.zeros((N, 4, 4), dtype=complex)
        MPd[:, :2, 2:] = fv[:, None, None] * W[None]
        MP[:, 2:, :2] = fv.conj()[:, None, None] * W.conj().T[None]
        return (MPd + MP)/np.sqrt(2), 1j*(MPd - MP)/np.sqrt(2)

    M_Re_dz, M_Im_dz = make_P(sz @ isy, fval)
    M_Re_dd, M_Im_dd = make_P(sd @ isy, fval)
    M_Re_d0, _ = make_P(isy, f_d)

    ops = [M_Sz, M_Im_dz, M_Re_dd, M_Sdb, M_Re_d0]
    UkQ_d = UkQ.conj().transpose(0, 2, 1)
    projs = [np.einsum('nij,njk,nkl->nil', UkQ_d, M, Uk) for M in ops]
    chi = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            chi[i, j] = 0.5 * np.mean(np.sum(L_ba * projs[i] * projs[j].conj(), axis=(1, 2)))
    return chi

def fast_static_blockA(Nk, model, Delta0, h, T, Q):
    """
    Exact analytical Bogoliubov evaluation of the static Block A 3x3 susceptibility matrix:
      basis = [Sz, Im_dz, Re_dd]  (plus scalar chi_Sdbar and chi_singlet_d_FFLO).
    Row-chunked to keep memory < 200 MB even at Nk = 1536.
    """
    sign_t, tp, tpp, mu = model["sign_t"], model["tp"], model["tpp"], model["mu"]
    Qx, Qy = Q
    ks = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    chunk = max(1, min(Nk, 64))
    acc = np.zeros((3, 3), dtype=complex)
    acc_sdb = 0.0
    acc_fflo = 0.0

    def lind(e_a, e_b):
        fa = 1.0 / (np.exp(np.clip(e_a / T, -500, 500)) + 1.0)
        fb = 1.0 / (np.exp(np.clip(e_b / T, -500, 500)) + 1.0)
        dE = e_a - e_b
        small = np.abs(dE) < 1e-11
        return np.where(small, fa*(1.0 - fa)/T, -(fa - fb) / np.where(small, 1.0, dE))

    inv_s2 = 1.0 / np.sqrt(2.0)
    for i0 in range(0, Nk, chunk):
        i1 = min(Nk, i0 + chunk)
        kx = ks[i0:i1, None]
        ky = ks[None, :]
        kxQ = kx + Qx
        kyQ = ky + Qy

        e1 = sign_t*2.0*(np.cos(kx)+np.cos(ky)) - 4.0*tp*np.cos(kx)*np.cos(ky) - 2.0*tpp*(np.cos(2*kx)+np.cos(2*ky)) - mu
        e2 = sign_t*2.0*(np.cos(kxQ)+np.cos(kyQ)) - 4.0*tp*np.cos(kxQ)*np.cos(kyQ) - 2.0*tpp*(np.cos(2*kxQ)+np.cos(2*kyQ)) - mu
        D1 = Delta0 * (np.cos(kx) - np.cos(ky))
        D2 = Delta0 * (np.cos(kxQ) - np.cos(kyQ))
        E1 = np.sqrt(e1*e1 + D1*D1)
        E2 = np.sqrt(e2*e2 + D2*D2)

        E1s = np.where(E1 < 1e-14, 1.0, E1)
        E2s = np.where(E2 < 1e-14, 1.0, E2)
        u1 = np.where(E1 < 1e-14, 1.0, np.sqrt(0.5*(1.0 + e1/E1s)))
        v1 = np.where(E1 < 1e-14, 0.0, np.where(D1 >= 0, 1.0, -1.0)*np.sqrt(np.maximum(0.0, 0.5*(1.0 - e1/E1s))))
        u2 = np.where(E2 < 1e-14, 1.0, np.sqrt(0.5*(1.0 + e2/E2s)))
        v2 = np.where(E2 < 1e-14, 0.0, np.where(D2 >= 0, 1.0, -1.0)*np.sqrt(np.maximum(0.0, 0.5*(1.0 - e2/E2s))))

        f = np.sin(kx + 0.5*Qx) - np.sin(ky + 0.5*Qy)
        fd = np.cos(kx + 0.5*Qx) - np.cos(ky + 0.5*Qy)

        c_pp = u2*u1 + v2*v1
        c_pm = u2*u1 - v2*v1
        s_pp = u2*v1 + v2*u1
        s_pm = u2*v1 - v2*u1

        L21 = [lind( E1 - h,  E2 + h), lind(-E1 - h,  E2 + h), lind( E1 - h, -E2 + h), lind(-E1 - h, -E2 + h)]
        A21 = [
            [1j*c_pp, -1j*s_pm, -1j*s_pm, -1j*c_pp],
            [-f*inv_s2*s_pm, -f*inv_s2*c_pp, -f*inv_s2*c_pp, +f*inv_s2*s_pm],
            [ f*inv_s2*s_pp,  f*inv_s2*c_pm, -f*inv_s2*c_pm,  f*inv_s2*s_pp],
        ]
        L12 = [lind( E1 + h,  E2 - h), lind(-E1 + h,  E2 - h), lind( E1 + h, -E2 - h), lind(-E1 + h, -E2 - h)]
        A12 = [
            [-1j*c_pp, -1j*s_pm, -1j*s_pm, +1j*c_pp],
            [ f*inv_s2*s_pm, -f*inv_s2*c_pp, -f*inv_s2*c_pp, -f*inv_s2*s_pm],
            [ f*inv_s2*s_pp, -f*inv_s2*c_pm, +f*inv_s2*c_pm,  f*inv_s2*s_pp],
        ]
        for i in range(3):
            for j in range(3):
                s_val = 0.0 + 0.0j
                for idx in range(4):
                    s_val += np.sum(L21[idx] * A21[i][idx] * np.conj(A21[j][idx]))
                    s_val += np.sum(L12[idx] * A12[i][idx] * np.conj(A12[j][idx]))
                acc[i, j] += s_val

        L11_00 = lind(E1 - h, E2 - h); L11_01 = lind(-E1 - h, E2 - h)
        L11_10 = lind(E1 - h, -E2 - h); L11_11 = lind(-E1 - h, -E2 - h)
        L22_00 = lind(E1 + h, E2 + h); L22_01 = lind(-E1 + h, E2 + h)
        L22_10 = lind(E1 + h, -E2 + h); L22_11 = lind(-E1 + h, -E2 + h)
        acc_sdb += np.sum((L11_00 + L11_11 + L22_00 + L22_11) * (c_pp**2) +
                          (L11_01 + L11_10 + L22_01 + L22_10) * (s_pm**2))
        acc_fflo += 0.5 * np.sum((fd**2) * ((L11_00 + L11_11 + L22_00 + L22_11) * (s_pp**2) +
                                            (L11_01 + L11_10 + L22_01 + L22_10) * (c_pm**2)))

    norm = 0.5 / (Nk * Nk)
    return acc * norm, float(acc_sdb * norm), float(acc_fflo * norm)

def _coupled_bounds_at_Vt(csc, Vt_cap):
    """Exact Schur-complement J_min, w_PDW^max, and |Delta^t/M|^max at triplet ceiling Vt_cap."""
    v_sp = csc[0, 1:]
    M_pp = np.eye(2) / Vt_cap - csc[1:, 1:]
    eig_pp = np.linalg.eigvalsh(M_pp)
    if eig_pp[0] > 0.0:
        chi_SS_eff_max = float((csc[0, 0] + v_sp @ np.linalg.solve(M_pp, v_sp.conj())).real)
        J_min = 1.0 / chi_SS_eff_max
        V_edge = np.diag([J_min, Vt_cap, Vt_cap])
        sqV = np.sqrt(V_edge)
        _, evecs = np.linalg.eigh(sqV @ csc @ sqV)
        vec = evecs[:, -1]
        w_pdw = float(abs(vec[1])**2 + abs(vec[2])**2)
        op_vec = np.sqrt(np.diag(V_edge)) * vec
        ratio_DM = float(np.sqrt(abs(op_vec[1])**2 + abs(op_vec[2])**2) / max(1e-12, abs(op_vec[0])))
        return J_min, w_pdw, ratio_DM
    return 0.0, 1.0, None

if __name__ == "__main__":
    t_start = time.time()
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(out_dir, exist_ok=True)

    # ===== 1. Exact cross-check: fast analytical vs brute-force 4x4 eigh =====
    print("=== CHECK 1: Fast analytical Bogoliubov vs brute-force 4x4 eigh (Model B, Nk=64) ===")
    chi_ref = exact_4x4_eigh_check(Nk=64, tp=0.35, tpp=-0.10, mu=-0.80, Delta0=0.4, h=0.20, T=0.015, Q=Q1, sign_t=-1.0)
    chi_fast, sdb_fast, fflo_fast = fast_static_blockA(64, MODELS["ModelB_hotspot"], 0.4, 0.20, 0.015, Q1)
    err_3x3 = float(np.max(np.abs(chi_fast - chi_ref[:3, :3])))
    err_sdb = float(abs(sdb_fast - chi_ref[3, 3].real))
    err_fflo = float(abs(fflo_fast - chi_ref[4, 4].real))
    print(f"  max|chi_3x3_fast - eigh| = {err_3x3:.3e}, |Sdbar| = {err_sdb:.3e}, |FFLO| = {err_fflo:.3e}")
    assert err_3x3 < 1e-13 and err_sdb < 1e-13 and err_fflo < 1e-13, "Mismatch!"

    # ===== 2. Analytic Limiting Check: Free 2D square-lattice Pauli susceptibility =====
    mu_test = 0.749
    k_ell = np.sqrt(1.0 - (mu_test / 4.0)**2)
    chi_pauli_exact = float(2.0 * ellipk(k_ell**2) / (2.0 * np.pi**2))
    chi_pauli_num, _, _ = fast_static_blockA(1024, MODELS["ModelA_nodal"], 0.0, 0.0, 0.005, (0.0, 0.0))
    pauli_rel = abs(float(chi_pauli_num[0, 0].real) - chi_pauli_exact) / chi_pauli_exact
    print(f"\n=== CHECK 2: Exact 2D Pauli limit (Delta0=0, h=0, Q=0, T=0.005, Nk=1024) ===")
    print(f"  Exact 2*N(mu=0.749) = {chi_pauli_exact:.6f}, Num = {chi_pauli_num[0,0].real:.6f} (rel err = {pauli_rel:.3e})")

    chi_h0, _, _ = fast_static_blockA(256, MODELS["ModelA_nodal"], 0.4, 0.0, 0.015, Q1)
    print(f"  Zero-field check: |chi_S_Redd| = {abs(chi_h0[0,2]):.3e}, |chi_Imdz_Redd| = {abs(chi_h0[1,2]):.3e}")

    results = {
        "checks": {
            "max_eigh_diff": err_3x3, "sdb_eigh_diff": err_sdb, "fflo_eigh_diff": err_fflo,
            "pauli_exact": chi_pauli_exact, "pauli_num": float(chi_pauli_num[0,0].real), "pauli_rel_err": pauli_rel,
            "h0_chi_S_Redd": float(abs(chi_h0[0,2])), "h0_chi_Imdz_Redd": float(abs(chi_h0[1,2])),
        },
        "convergence": {}, "convergence_q0": {}, "sc_vs_nm": {},
        "Q1_peaked_h40_coupled_onset": {}, "ModelA_highfield_allq_ceilings": [],
        "q_scans": {},
        "bz_max_lam_PP_NM": {}, "T_preempt_ratio": {}, "peak_q_vs_h": {}, "T_scaling_ModelA": [],
    }

    # ===== 3. Nk Convergence Table (128, 256, 512, 1024, and 1536 = one size beyond reported) =====
    print("\n=== Nk CONVERGENCE TABLE AT Q1 (T=0.015, Delta0=0.4, h=0.25, Q1=(0.88pi, 0.88pi)) ===")
    for mname in ["ModelA_nodal", "ModelB_hotspot", "ModelC_curved"]:
        results["convergence"][mname] = []
        print(f"  [{mname}]")
        for Nk in [128, 256, 512, 1024, 1536]:
            t0 = time.time()
            c, sdb, _ = fast_static_blockA(Nk, MODELS[mname], 0.4, 0.25, 0.015, Q1)
            dt = time.time() - t0
            row = {
                "Nk": Nk, "chi_SS": float(c[0,0].real), "chi_Im_dz": float(c[1,1].real),
                "chi_Re_dd": float(c[2,2].real), "chi_S_Imdz": float(abs(c[0,1])),
                "chi_S_Redd": float(abs(c[0,2])), "chi_Imdz_Redd": float(abs(c[1,2])), "dt_s": dt,
            }
            results["convergence"][mname].append(row)
            print(f"    Nk={Nk:4d} ({dt:.2f}s): SS={row['chi_SS']:.6f}, Im_dz={row['chi_Im_dz']:.6f}, Re_dd={row['chi_Re_dd']:.6f}, "
                  f"|S,Im|={row['chi_S_Imdz']:.6f}, |S,Re|={row['chi_S_Redd']:.6f}, |Im,Re|={row['chi_Imdz_Redd']:.6f}")

    print("\n=== Nk CONVERGENCE OF UNIFORM q=0 TRIPLET EIGENVALUE (T=0.015, Delta0=0, h=0.25) ===")
    for mname in ["ModelA_nodal", "ModelB_hotspot", "ModelC_curved"]:
        results["convergence_q0"][mname] = []
        for Nk in [128, 256, 512, 1024]:
            c0, _, _ = fast_static_blockA(Nk, MODELS[mname], 0.0, 0.25, 0.015, (0.0, 0.0))
            lam0 = float(np.linalg.eigvalsh(c0[1:, 1:])[-1])
            results["convergence_q0"][mname].append({"Nk": Nk, "lam_PP_NM_q0": lam0, "Vt_NM_q0": 1.0 / lam0})
        last = results["convergence_q0"][mname]
        print(f"  {mname}: " + ", ".join([f"Nk={r['Nk']}: {r['lam_PP_NM_q0']:.6f} (Vt0={r['Vt_NM_q0']:.6f})" for r in last]))

    # ===== 4. SC vs Normal State across h and Exact All-q & Q1-Only No-Go Bounds (Nk=512) =====
    print("\n=== SC vs NORMAL STATE & EXACT ALL-q vs Q1-ONLY NO-GO BOUNDS (Nk=512, T=0.015, Delta0=0.4) ===")
    for mname in ["ModelA_nodal", "ModelB_hotspot", "ModelC_curved"]:
        results["sc_vs_nm"][mname] = []
        print(f"  [{mname}]")
        for h in [0.0, 0.10, 0.15, 0.20, 0.25, 0.28, 0.30, 0.3116, 0.35]:
            csc, _, _ = fast_static_blockA(512, MODELS[mname], 0.4, h, 0.015, Q1)
            cnm, _, _ = fast_static_blockA(512, MODELS[mname], 0.0, h, 0.015, Q1)
            c0_sc, _, _ = fast_static_blockA(512, MODELS[mname], 0.4, h, 0.015, (0.0, 0.0))
            c0_nm, _, _ = fast_static_blockA(512, MODELS[mname], 0.0, h, 0.015, (0.0, 0.0))

            J_NM = 1.0 / float(cnm[0,0].real)
            lam_pp_nm = float(np.linalg.eigvalsh(cnm[1:, 1:])[-1])
            lam_pp_sc = float(np.linalg.eigvalsh(csc[1:, 1:])[-1])
            lam_pp_nm_q0 = float(np.linalg.eigvalsh(c0_nm[1:, 1:])[-1])
            lam_pp_sc_q0 = float(np.linalg.eigvalsh(c0_sc[1:, 1:])[-1])
            Vt_NM_Q1 = 1.0 / lam_pp_nm
            Vt_NM_q0 = 1.0 / lam_pp_nm_q0
            R_preempt_NM = lam_pp_nm_q0 / lam_pp_nm
            R_preempt_SC = lam_pp_sc_q0 / lam_pp_sc
            R_preempt_cross = lam_pp_nm_q0 / lam_pp_sc

            J_min_allq, w_pdw_allq, r_DM_allq = _coupled_bounds_at_Vt(csc, Vt_NM_q0)
            J_min_Q1, w_pdw_Q1, r_DM_Q1 = _coupled_bounds_at_Vt(csc, Vt_NM_Q1)
            J_pure_SC = 1.0 / float(csc[0,0].real)

            row = {
                "h": h, "chi_SS_SC": float(csc[0,0].real), "chi_SS_NM": float(cnm[0,0].real),
                "chi_Im_SC": float(csc[1,1].real), "chi_Re_SC": float(csc[2,2].real),
                "lam_PP_SC": lam_pp_sc, "lam_PP_NM": lam_pp_nm,
                "lam_PP_SC_q0": lam_pp_sc_q0, "lam_PP_NM_q0": lam_pp_nm_q0,
                "R_preempt_NM": R_preempt_NM, "R_preempt_SC": R_preempt_SC, "R_preempt_cross": R_preempt_cross,
                "chi_S_Im": float(abs(csc[0,1])), "chi_S_Re": float(abs(csc[0,2])), "chi_Im_Re": float(abs(csc[1,2])),
                "J_NM": J_NM, "J_pure_SC": J_pure_SC,
                "Vt_NM_allq": Vt_NM_q0, "J_min_allq": J_min_allq, "w_pdw_max_allq": w_pdw_allq, "ratio_D_over_M_max_allq": r_DM_allq,
                "Vt_NM_Q1": Vt_NM_Q1, "J_min_Q1only": J_min_Q1, "w_pdw_max_Q1only": w_pdw_Q1, "ratio_D_over_M_max_Q1only": r_DM_Q1,
                "SC_exceeds_NM_SS": bool(csc[0,0].real > cnm[0,0].real),
                "SC_exceeds_NM_PP": bool(lam_pp_sc > lam_pp_nm),
            }
            results["sc_vs_nm"][mname].append(row)
            r0_str = f"{r_DM_allq:.3f}" if r_DM_allq is not None else "inf"
            rQ_str = f"{r_DM_Q1:.3f}" if r_DM_Q1 is not None else "inf"
            print(f"    h={h:.4f}: SS(SC/NM)={row['chi_SS_SC']:.4f}/{row['chi_SS_NM']:.4f} | "
                  f"lamPP_Q1(SC/NM)={lam_pp_sc:.4f}/{lam_pp_nm:.4f} | R_pre={R_preempt_NM:.3f} | "
                  f"ALL-q(Vt0={Vt_NM_q0:.3f}): Jmin={J_min_allq:.3f}, w={w_pdw_allq:.3f}, |Dt/M|={r0_str} | "
                  f"Q1-only(VtQ1={Vt_NM_Q1:.3f}): Jmin={J_min_Q1:.3f}, w={w_pdw_Q1:.3f}, |Dt/M|={rQ_str}")

    # ===== 4B. Q1-Peaked Small-Nonzero-J Pairing-Dominated Onset (NM at Q1 stable up to h=0.40) =====
    # Demonstrates explicitly that Theorem 2(b) excludes ONLY pure J=0 triplet condensation for a
    # Q1-peaked kernel: once small nonzero J is allowed, Model B supports a pairing-dominated onset
    # (w_PDW = 0.820..0.946 at fixed Delta0=0.40; 0.843..0.976 at self-consistent Delta_d(h)).
    def _solve_uniform_Dd(model_d, h_val, T_val=0.015, Nk_g=256):
        ks_g = np.linspace(-np.pi, np.pi, Nk_g, endpoint=False)
        kx_g, ky_g = np.meshgrid(ks_g, ks_g, indexing='ij')
        s_g, tp_g, tpp_g, mu_g = model_d["sign_t"], model_d["tp"], model_d["tpp"], model_d["mu"]
        eps_g = s_g*2.0*(np.cos(kx_g)+np.cos(ky_g)) - 4.0*tp_g*np.cos(kx_g)*np.cos(ky_g) - 2.0*tpp_g*(np.cos(2*kx_g)+np.cos(2*ky_g)) - mu_g
        eta_g = np.cos(kx_g) - np.cos(ky_g)
        E0 = np.sqrt(eps_g*eps_g + (0.40*eta_g)**2)
        f0 = 1.0 / (np.exp(np.clip(E0 / 0.005, -500, 500)) + 1.0)
        Vd_m = 1.0 / float(0.5 * np.mean((eta_g*eta_g / E0) * (1.0 - 2.0*f0)))
        D = 0.38
        for _ in range(400):
            E = np.sqrt(eps_g*eps_g + (D*eta_g)**2)
            Es = np.where(E < 1e-14, 1e-14, E)
            f1 = 1.0 / (np.exp(np.clip((E - h_val)/T_val, -500, 500)) + 1.0)
            f2 = 1.0 / (np.exp(np.clip((E + h_val)/T_val, -500, 500)) + 1.0)
            D_new = D * (0.5 * Vd_m * float(np.mean((eta_g*eta_g / Es) * (1.0 - f1 - f2))))
            if abs(D_new - D) < 1e-12:
                D = D_new
                break
            D = 0.7 * D_new + 0.3 * D
        return float(D)

    print("\n=== 4B: Q1-PEAKED COUPLED ONSET WITH SMALL NONZERO J (NM AT Q1 STABLE UP TO h=0.40, Nk=512, T=0.015) ===")
    for mname in ["ModelA_nodal", "ModelB_hotspot", "ModelC_curved"]:
        cnm40, _, _ = fast_static_blockA(512, MODELS[mname], 0.0, 0.40, 0.015, Q1)
        lam_nm40 = float(np.linalg.eigvalsh(cnm40[1:, 1:])[-1])
        Vt_cap40 = 1.0 / lam_nm40
        J_nm40 = 1.0 / float(cnm40[0, 0].real)
        rows_fix = []
        rows_sc = []
        print(f"  [{mname}] Vt_NM(Q1, h=0.40)={Vt_cap40:.5f}, J_NM(Q1, h=0.40)={J_nm40:.5f}")
        for hv in [0.25, 0.28, 0.30, 0.3116, 0.35]:
            csc, _, _ = fast_static_blockA(512, MODELS[mname], 0.40, hv, 0.015, Q1)
            Jmin, w_pdw, rDM = _coupled_bounds_at_Vt(csc, Vt_cap40)
            Jpure = 1.0 / float(csc[0, 0].real)
            rows_fix.append({"h": hv, "Delta_d": 0.40, "J_pure": Jpure, "J_min": Jmin, "w_pdw": w_pdw, "ratio_D_over_M": rDM})
            print(f"    fixed D0=0.40 h={hv:.4f}: J_min={Jmin:.4f} (J_pure={Jpure:.4f}), w_PDW={w_pdw:.4f}, |Dt/M|={rDM:.4f}")
        if mname == "ModelB_hotspot":
            for hv in [0.25, 0.28, 0.30, 0.3116]:
                Dd_h = _solve_uniform_Dd(MODELS[mname], hv, 0.015)
                csc_s, _, _ = fast_static_blockA(512, MODELS[mname], Dd_h, hv, 0.015, Q1)
                Jmin_s, w_pdw_s, rDM_s = _coupled_bounds_at_Vt(csc_s, Vt_cap40)
                rows_sc.append({"h": hv, "Delta_d": Dd_h, "J_min": Jmin_s, "w_pdw": w_pdw_s, "ratio_D_over_M": rDM_s})
                print(f"    SC Dd={Dd_h:.4f} h={hv:.4f}: J_min={Jmin_s:.4f}, w_PDW={w_pdw_s:.4f}, |Dt/M|={rDM_s:.4f}")
        results["Q1_peaked_h40_coupled_onset"][mname] = {
            "lam_PP_NM_Q1_h40": lam_nm40, "Vt_NM_Q1_h40": Vt_cap40, "J_NM_Q1_h40": J_nm40,
            "fixed_Delta0": rows_fix, "selfconsistent_Dd": rows_sc,
        }

    # Temperature sensitivity of Model B Q1-peaked pairing-dominated window (T = 0.020 -> 0.005)
    t_pd_rows = []
    for T_pd in [0.020, 0.015, 0.010, 0.005]:
        cnm40_T = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.40, T_pd, Q1)[0]
        Vt_cap_T = float(1.0 / np.linalg.eigvalsh(cnm40_T[1:, 1:])[-1])
        c0_T = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.25, T_pd, (0.0, 0.0))[0]
        cQ_T = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.25, T_pd, Q1)[0]
        R_pre_T = float(np.linalg.eigvalsh(c0_T[1:, 1:])[-1] / np.linalg.eigvalsh(cQ_T[1:, 1:])[-1])
        J25, w25, _ = _coupled_bounds_at_Vt(fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.40, 0.25, T_pd, Q1)[0], Vt_cap_T)
        J31, w31, _ = _coupled_bounds_at_Vt(fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.40, 0.3116, T_pd, Q1)[0], Vt_cap_T)
        t_pd_rows.append({"T": T_pd, "R_preempt_h0.25": R_pre_T, "Vt_NM_Q1_h40": Vt_cap_T,
                          "h0.25_Jmin": J25, "h0.25_w_pdw": w25, "h0.3116_Jmin": J31, "h0.3116_w_pdw": w31})
    results["Q1_peaked_h40_coupled_onset"]["ModelB_T_sensitivity"] = t_pd_rows
    print("  [ModelB T-sensitivity of Q1-peaked window]: " + ", ".join(
        [f"T={r['T']:.3f}: w={r['h0.25_w_pdw']:.3f}-{r['h0.3116_w_pdw']:.3f} (R_pre={r['R_preempt_h0.25']:.2f})" for r in t_pd_rows]))

    # ===== 4C. Model A High-Field All-q Linearized Ceilings up to h_c2^u = 0.3972 =====
    print("\n=== 4C: MODEL A HIGH-FIELD ALL-q LINEARIZED CEILINGS UP TO h_c2^u = 0.3972 (Nk=512, T=0.015) ===")
    for hv in [0.32, 0.35, 0.39, 0.3972]:
        Dd_h = _solve_uniform_Dd(MODELS["ModelA_nodal"], min(hv, 0.3970), 0.015)
        csc_f, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], 0.40, hv, 0.015, Q1)
        csc_s, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], Dd_h, hv, 0.015, Q1)
        c0_h, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], 0.0, hv, 0.015, (0.0, 0.0))
        Vt0_h = 1.0 / float(np.linalg.eigvalsh(c0_h[1:, 1:])[-1])
        Jf, wf, rf = _coupled_bounds_at_Vt(csc_f, Vt0_h)
        Js, ws, rs = _coupled_bounds_at_Vt(csc_s, Vt0_h)
        row_hf = {
            "h": hv, "Vt_NM_allq_h": Vt0_h, "Delta_d_SC": Dd_h,
            "fixed_D0": {"J_min": Jf, "w_pdw_max": wf, "ratio_D_over_M_max": rf},
            "SC_Dd":    {"J_min": Js, "w_pdw_max": ws, "ratio_D_over_M_max": rs},
        }
        results["ModelA_highfield_allq_ceilings"].append(row_hf)
        print(f"  h={hv:.4f} (Vt0={Vt0_h:.5f}): D0=0.40 -> w={wf:.4f}, |Dt/M|={rf:.4f} | SC Dd={Dd_h:.4f} -> w={ws:.4f}, |Dt/M|={rs:.4f}")

    # ===== 5. Wavevector q-scans along [110] (Models A, B, C; Nk=512, T=0.015) + 2D BZ global max =====
    print("\n=== WAVEVECTOR q-SCANS ALONG [110] (Nk=512, h=0.25, T=0.015) ===")
    qfracs = [0.0, 0.015, 0.03, 0.045, 0.06, 0.08, 0.12, 0.20, 0.30, 0.38, 0.42, 0.44, 0.46, 0.48, 0.50]
    for mname in ["ModelA_nodal", "ModelB_hotspot", "ModelC_curved"]:
        results["q_scans"][mname] = []
        print(f"  [{mname}]")
        for qf in qfracs:
            Q = (2*np.pi*qf, 2*np.pi*qf)
            csc, _, fflo_sc = fast_static_blockA(512, MODELS[mname], 0.4, 0.25, 0.015, Q)
            cnm, _, fflo_nm = fast_static_blockA(512, MODELS[mname], 0.0, 0.25, 0.015, Q)
            lam_sc = float(np.linalg.eigvalsh(csc[1:, 1:])[-1])
            lam_nm = float(np.linalg.eigvalsh(cnm[1:, 1:])[-1])
            row = {"qfrac": qf, "SS_SC": float(csc[0,0].real), "SS_NM": float(cnm[0,0].real),
                   "lam_PP_SC": lam_sc, "lam_PP_NM": lam_nm, "FFLO_NM": float(fflo_nm)}
            results["q_scans"][mname].append(row)
            print(f"    q={qf:.3f}: SS_SC={row['SS_SC']:.4f} (NM={row['SS_NM']:.4f}) | "
                  f"lam_PP_SC={lam_sc:.4f} (NM={lam_nm:.4f}) | FFLO_NM={fflo_nm:.4f}")

    print("\n=== FULL 2D BZ ALL-CHANNEL TRIPLET GLOBAL-MAXIMUM AUDIT (21x21 wedge, f_-/f_+/d_bar, Nk=128, T=0.015) ===")
    def _normal_triplet_4ch(Nk, model, h_v, T_v, Q):
        s_t, tp_m, tpp_m, mu_m = model["sign_t"], model["tp"], model["tpp"], model["mu"]
        ks_g = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
        kx_g, ky_g = np.meshgrid(ks_g, ks_g, indexing='ij')
        Qx_v, Qy_v = Q
        e1 = s_t*2*(np.cos(kx_g)+np.cos(ky_g)) - 4*tp_m*np.cos(kx_g)*np.cos(ky_g) - 2*tpp_m*(np.cos(2*kx_g)+np.cos(2*ky_g)) - mu_m
        e2 = s_t*2*(np.cos(kx_g+Qx_v)+np.cos(ky_g+Qy_v)) - 4*tp_m*np.cos(kx_g+Qx_v)*np.cos(ky_g+Qy_v) - 2*tpp_m*(np.cos(2*(kx_g+Qx_v))+np.cos(2*(ky_g+Qy_v))) - mu_m
        fm_g = np.sin(kx_g + 0.5*Qx_v) - np.sin(ky_g + 0.5*Qy_v)
        fp_g = np.sin(kx_g + 0.5*Qx_v) + np.sin(ky_g + 0.5*Qy_v)
        def pk(ea, eb):
            fa = 1.0 / (np.exp(np.clip(ea / T_v, -500, 500)) + 1.0)
            fb = 1.0 / (np.exp(np.clip(eb / T_v, -500, 500)) + 1.0)
            Esum = ea + eb
            sm = np.abs(Esum) < 1e-11
            return np.where(sm, fa*(1.0 - fa)/T_v, (1.0 - fa - fb) / np.where(sm, 1.0, Esum))
        Kpp = pk(e1 - h_v, e2 - h_v); Kmm = pk(e1 + h_v, e2 + h_v)
        Kpm = 0.5 * (pk(e1 - h_v, e2 + h_v) + pk(e1 + h_v, e2 - h_v))
        return (
            float(max(np.mean(fm_g*fm_g * Kpp), np.mean(fm_g*fm_g * Kmm))),
            float(max(np.mean(fp_g*fp_g * Kpp), np.mean(fp_g*fp_g * Kmm))),
            float(np.mean(fm_g*fm_g * Kpm)),
            float(np.mean(fp_g*fp_g * Kpm)),
        )

    c_4ch_chk, _, _ = fast_static_blockA(128, MODELS["ModelA_nodal"], 0.0, 0.25, 0.015, Q1)
    diff_4ch = abs(float(np.linalg.eigvalsh(c_4ch_chk[1:, 1:])[-1]) - _normal_triplet_4ch(128, MODELS["ModelA_nodal"], 0.25, 0.015, Q1)[0])
    assert diff_4ch < 1e-13
    results["checks"]["bz_4ch_kernel_diff"] = diff_4ch

    q2d = np.linspace(0.0, 0.5, 21)
    for mname, h_list in [
        ("ModelA_nodal",   [0.0, 0.25, 0.40]),
        ("ModelB_hotspot", [0.0, 0.25, 0.3116]),
        ("ModelC_curved",  [0.0, 0.25, 0.35]),
    ]:
        results["bz_max_lam_PP_NM"][mname] = {}
        for h_v in h_list:
            l0 = _normal_triplet_4ch(128, MODELS[mname], h_v, 0.015, (0.0, 0.0))[0]
            max_v = [-1.0]*4; max_q = [None]*4
            sec_fm, sec_q = -1.0, (0.0, 0.0)
            for qx in q2d:
                for qy in q2d:
                    if qy > qx + 1e-9:
                        continue
                    vals = _normal_triplet_4ch(128, MODELS[mname], h_v, 0.015, (2*np.pi*qx, 2*np.pi*qy))
                    for k in range(4):
                        if vals[k] > max_v[k]:
                            max_v[k] = vals[k]; max_q[k] = [float(qx), float(qy)]
                    if (qx > 0 or qy > 0) and vals[0] > sec_fm:
                        sec_fm, sec_q = vals[0], (float(qx), float(qy))
            assert abs(max(max_v) - l0) < 1e-12 and max_q[0] == [0.0, 0.0] and max_q[1] == [0.0, 0.0], \
                f"Global max across all triplet channels not at q=0 for {mname} h={h_v}!"
            results["bz_max_lam_PP_NM"][mname][f"h{h_v:.4f}"] = {
                "global_max_all_ch": max(max_v), "max_fm_eq": max_v[0], "max_fm_q": max_q[0],
                "max_fp_eq": max_v[1], "max_fp_q": max_q[1],
                "max_fm_dbar": max_v[2], "max_fm_dbar_q": max_q[2],
                "max_fp_dbar": max_v[3], "max_fp_dbar_q": max_q[3],
                "max_nonzero_q_fm": sec_fm, "max_nonzero_q": list(sec_q),
            }
            print(f"  {mname:14s} h={h_v:.4f}: max(f-,f+)={max_v[0]:.5f}@(0,0), max_dbar(f-/f+)={max_v[2]:.5f}/{max_v[3]:.5f} (next f- nonzero q: {sec_fm:.5f}@{sec_q})")

    # ===== 5B. T-dependence of R_preempt^NM(T) = lam_PP^NM(0)/lam_PP^NM(Q1) =====
    print("\n=== T-DEPENDENCE OF PREEMPTION RATIO R_preempt^NM(T) (Nk=512, h=0.25) ===")
    for mname in ["ModelA_nodal", "ModelB_hotspot", "ModelC_curved"]:
        results["T_preempt_ratio"][mname] = []
        print(f"  [{mname}]")
        for T_val in [0.04, 0.02, 0.015, 0.01, 0.005]:
            c0, _, _ = fast_static_blockA(512, MODELS[mname], 0.0, 0.25, T_val, (0.0, 0.0))
            cQ, _, _ = fast_static_blockA(512, MODELS[mname], 0.0, 0.25, T_val, Q1)
            l0 = float(np.linalg.eigvalsh(c0[1:, 1:])[-1])
            lQ = float(np.linalg.eigvalsh(cQ[1:, 1:])[-1])
            row = {"T": T_val, "lam_PP_NM_q0": l0, "Vt_NM_q0": 1.0/l0, "lam_PP_NM_Q1": lQ, "Vt_NM_Q1": 1.0/lQ, "R_preempt_NM": l0/lQ}
            results["T_preempt_ratio"][mname].append(row)
            print(f"    T={T_val:.4f}: lam0={l0:.5f} (Vt0={1/l0:.4f}), lamQ1={lQ:.5f} (VtQ1={1/lQ:.4f}), R_preempt={l0/lQ:.4f}")

    # ===== 6. Field evolution of peak wavevectors Q*_SDW(h) vs q*_FFLO(h) =====
    print("\n=== FIELD EVOLUTION OF PEAK WAVEVECTORS Q*_SDW(h) vs q*_FFLO(h) (Nk=256, T=0.015) ===")
    for mname in ["ModelA_nodal", "ModelB_hotspot"]:
        results["peak_q_vs_h"][mname] = []
        print(f"  [{mname}]")
        for h in [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35]:
            q_fflo_grid = np.linspace(0.0, 0.12, 25)
            vals_110 = [fast_static_blockA(256, MODELS[mname], 0.0, h, 0.015, (2*np.pi*q, 2*np.pi*q))[2] for q in q_fflo_grid]
            vals_100 = [fast_static_blockA(256, MODELS[mname], 0.0, h, 0.015, (2*np.pi*q, 0.0))[2] for q in q_fflo_grid]
            q_sdw_grid = np.linspace(0.40, 0.50, 21)
            vals_sdw = [fast_static_blockA(256, MODELS[mname], 0.4, h, 0.015, (2*np.pi*q, 2*np.pi*q))[0][0,0].real for q in q_sdw_grid]
            row = {"h": h, "q_FFLO_110": float(q_fflo_grid[np.argmax(vals_110)]), "chi_FFLO_110": float(max(vals_110)),
                   "q_FFLO_100": float(q_fflo_grid[np.argmax(vals_100)]), "chi_FFLO_100": float(max(vals_100)),
                   "Q_SDW_110": float(q_sdw_grid[np.argmax(vals_sdw)]), "chi_SDW_max": float(max(vals_sdw))}
            results["peak_q_vs_h"][mname].append(row)
            print(f"    h={h:.2f}: q*_FFLO[110]={row['q_FFLO_110']:.3f}, q*_FFLO[100]={row['q_FFLO_100']:.3f} | Q*_SDW[110]={row['Q_SDW_110']:.3f}")

    # ===== 7. T -> 0 Scaling in Model A (Nk=1024) =====
    print("\n=== T -> 0 SCALING IN MODEL A AT h=0.25, Q1=(0.88pi, 0.88pi), Nk=1024 ===")
    for T in [0.08, 0.04, 0.02, 0.01, 0.005, 0.0025]:
        c, _, _ = fast_static_blockA(1024, MODELS["ModelA_nodal"], 0.4, 0.25, T, Q1)
        row = {"T": T, "chi_SS": float(c[0,0].real), "chi_Im_dz": float(c[1,1].real),
               "chi_Re_dd": float(c[2,2].real), "chi_S_Im": float(abs(c[0,1])), "chi_S_Re": float(abs(c[0,2]))}
        results["T_scaling_ModelA"].append(row)
        print(f"    T={T:.4f}: SS={row['chi_SS']:.6f}, Im_dz={row['chi_Im_dz']:.6f}, Re_dd={row['chi_Re_dd']:.6f}, "
              f"|S,Im|={row['chi_S_Im']:.6f}, |S,Re|={row['chi_S_Re']:.6f}")

    out_path = os.path.join(out_dir, "script1_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} successfully in {time.time()-t_start:.1f}s.")
