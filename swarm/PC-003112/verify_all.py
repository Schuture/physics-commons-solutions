"""Check PC-003112 without importing a search routine or conic solver.

Run python3 -u verify_all.py from this folder. Add --also-iv to repeat
the original four-height interval calculation as well as the integer proof.
The analytic implications are in solution.md.
"""
import argparse
from pathlib import Path
import os, sys, json, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"

import numpy as np
import scipy.linalg as la
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import rho95_exact
import polyhedra as ph
import geometry as geo
import cert_core as cc
import lemma4_exact
import rational_checks

def verify_elementary_identities():
    """Numerical sanity checks of the analytic lemmas (AsymP2, triangle+slice, 2^{m-1}-flip)."""
    rng = np.random.default_rng(12345)
    # 1. Check 2-line eta(xi) >= 1/2
    max_err_half = 0.0
    for _ in range(40):
        m = int(rng.integers(2, 9))
        vs = rng.normal(size=(m, 3)); vs /= la.norm(vs, axis=1, keepdims=True)
        Es = [rng.uniform(0.1, 2.0) * (cc.I2 + vs[k, 0]*cc.SX + vs[k, 1]*cc.SY + vs[k, 2]*cc.SZ) for k in range(m)]
        Sm = la.inv(la.sqrtm(sum(Es))); Es = [Sm @ E @ Sm for E in Es]
        a = np.array([0.5 * np.trace(E).real for E in Es])
        Pk = [E / (2 * a[k]) for k, E in enumerate(Es)]
        rv = rng.normal(size=3); rv /= la.norm(rv)
        xi = 0.5 * (cc.I2 + float(rng.choice([0.0, rng.uniform(), 1.0])) * (rv[0]*cc.SX + rv[1]*cc.SY + rv[2]*cc.SZ))
        q = np.array([np.trace(xi @ E).real for E in Es])
        for l in range(m):
            got = a[l] * Pk[l] + sum(a[k] * q[l] * (cc.I2 - Pk[k]) for k in range(m))
            tgt = 0.5 * Es[l] + 0.5 * q[l] * cc.I2
            max_err_half = max(max_err_half, float(la.norm(got - tgt)))
    assert max_err_half < 1e-13

    # 2. Check Asymmetric Protocol 2 algebraic identity
    mu, ec, h = 0.20, 0.40, 0.15
    z = 0.2 - 0.1j
    A0 = (cc.A_of(z) - (h*h/3)*cc.B_BLK - mu*mu*cc.B_BLK) / (1.0 + ec*ec)
    max_err_asym = 0.0
    for r in np.linspace(0.0, mu * ec, 15):
        t = r / mu
        term1 = np.block([[A0, r*(cc.C_BLK + z*cc.B_BLK)], [r*(cc.C_BLK.conj().T + np.conj(z)*cc.B_BLK), r*r*cc.B_BLK]])
        term2 = np.kron(np.array([[1, 0], [0, 0]], complex), t*t*A0 + mu*mu*cc.B_BLK)
        term3 = np.kron(np.array([[1, 0], [0, 0]], complex), (ec*ec - t*t)*A0)
        tgt = np.block([[cc.A_of(z) - (h*h/3)*cc.B_BLK, r*(cc.C_BLK + z*cc.B_BLK)], [r*(cc.C_BLK.conj().T + np.conj(z)*cc.B_BLK), r*r*cc.B_BLK]])
        max_err_asym = max(max_err_asym, float(la.norm(term1 + term2 + term3 - tgt)))
    assert max_err_asym < 1e-14

    # 3. Check Cholesky triangle + geometric slice decomposition
    zs = [0.05 - 0.02j, 0.18 - 0.03j, 0.14 - 0.12j]
    hd = max(abs(zs[i] - zs[j]) for i in range(3) for j in range(i+1, 3))
    r0, r_min = 0.30, 0.30 / 1.05
    al = r0 / r_min
    min_rem_ev = 1e9
    for _ in range(30):
        lam = rng.dirichlet([1.0, 1.0, 1.0])
        z_pt = sum(lam[k] * zs[k] for k in range(3))
        r_pt = float(rng.uniform(r_min, r0))
        F = np.array([[1.0, z_pt], [0.0, r_pt]], complex)
        lhs = np.kron(F, cc.I4) @ cc.RHO_95 @ np.kron(F.conj().T, cc.I4)
        s = r_pt / r0
        rhs = np.zeros((8, 8), complex)
        for k in range(3):
            M_k, _ = cc.make_M_raw(zs[k].real, -zs[k].imag, hd, "geom", r0, r_min=r_min)
            rhs += lam[k] * s * M_k
        rem = 0.5 * ((lhs - rhs) + (lhs - rhs).conj().T)
        # Verify rem is block-diagonal PSD (hence trivially separable!)
        assert la.norm(rem[:4, 4:]) < 1e-14
        min_rem_ev = min(min_rem_ev, float(la.eigvalsh(rem[:4, :4])[0]), float(la.eigvalsh(rem[4:, 4:])[0]))
    assert min_rem_ev >= -1e-15

    # 4. Check 2^{m-1}-flip exact cancellation (m=6 -> 64 sign vectors)
    m = 6
    S_all = np.array([[1.0 if (idx >> b) & 1 else -1.0 for b in range(m)] for idx in range(1 << m)])
    E_mats = []
    mu_fix = np.zeros((1 << m, 4, 4), complex)
    Delta_E = np.zeros((4, 4), complex)
    for x in range(m):
        G = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        Ex = 0.5 * (G + G.conj().T)
        ev, ec_m = la.eigh(Ex)
        Ep = ec_m @ np.diag(np.maximum(ev, 0.0)) @ ec_m.conj().T
        Em = ec_m @ np.diag(np.maximum(-ev, 0.0)) @ ec_m.conj().T
        E_mats.append(Ex)
        Delta_E += Ep + Em
        fac = 1.0 / (1 << (m - 1))
        for idx in range(1 << m):
            mu_fix[idx] += fac * (Em if S_all[idx, x] > 0 else Ep)
    assert la.norm(np.sum(mu_fix, axis=0) - Delta_E) < 1e-13
    for y in range(m):
        mom = np.tensordot(S_all[:, y], mu_fix, axes=1)
        assert la.norm(mom + E_mats[y]) < 1e-13
    print(f"[OK] Analytic identity sanity checks passed (eta>=1/2 err={max_err_half:.1e}, AsymP2 err={max_err_asym:.1e}, tri+slice min_ev={min_rem_ev:.1e}, flip m=6 OK)")

def main():
    if not __debug__:
        raise RuntimeError("Assertions are required. Use python3 without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--also-iv", action="store_true",
                        help="also repeat the original mpmath.iv calculation")
    args = parser.parse_args()
    t_start = time.time()
    print("=== PC-003112 certificate verification ===", flush=True)
    cert_dir = Path(HERE) / "certs"
    slices = json.loads((cert_dir / "schedule.json").read_text())
    rational_checks.inventory(cert_dir, slices)
    print("[OK] 61 archives present, exact adjacent endpoints from 0 to 1", flush=True)

    # 1. Exact SymPy proof of rho_95, PPT, entanglement, and 48-fold O_h symmetry
    rho95_exact.verify_rho95_exact()

    # Also confirm float64 cert_core.RHO_95 matches exact spectrum and witness value!
    ev_r = la.eigvalsh(cc.RHO_95)
    ev_ex = np.array([1/160]*3 + [1/8]*2 + [39/160]*3)
    assert float(la.norm(ev_r - ev_ex)) < 1e-14
    W_f = cc.I8 + cc.STAU / np.sqrt(2.0)
    assert abs(float(np.trace(W_f @ cc.RHO_95).real) - (1.0 - 57.0 * np.sqrt(2.0) / 80.0)) < 1e-14

    # 2. Analytic identity checks
    verify_elementary_identities()

    # 3. Check the cases appearing in the actual schedule, including p=0.
    counts = lemma4_exact.run(slices)
    assert len(counts) == 11
    if args.also_iv:
        import lemma4_iv
        needed_specs = [s for s in lemma4_exact.used_specs(slices) if s[0] != "0"]
        assert len(needed_specs) == 10
        assert all(spec in lemma4_iv.CERT_SPECS for spec in needed_specs)
        lemma4_iv.verify_all_lemma4(needed_specs)

    # 4. Exact inequalities after choosing rational data from the proposals.
    print("Checking the integer geometry and vertex bounds...", flush=True)
    rational_checks.run(cert_dir, verbose=False)

    # 5. Cross-check the original numerical geometry and padded residuals.
    used_spheroids = {"Dp": set(), "D46": set()}
    for sl in slices:
        used_spheroids[sl["poly"]].add((sl["axy"], sl["bz"]))
    print("Cross-checking the 35-40 digit polyhedra and spheroids...", flush=True)
    axes_p, pts_p, tris_p = ph.build_dp_exact(dps=40)
    ae_p, mg_p = ph.verify_polyhedron_spheroids("Dp", axes_p, pts_p, tris_p, sorted(used_spheroids["Dp"]), dps=35)
    print(f"[OK] Dp (83 axes, 166 verts, 328 tris): |area-4pi|={mp.nstr(ae_p, 4)}, min_spheroid_margin={mp.nstr(min(mg_p.values()), 5)}")
    axes_46, pts_46, tris_46 = ph.build_d46_exact(dps=40)
    ae_46, mg_46 = ph.verify_polyhedron_spheroids("D46", axes_46, pts_46, tris_46, sorted(used_spheroids["D46"]), dps=35)
    print(f"[OK] D46 (46 axes, 92 verts, 180 tris): |area-4pi|={mp.nstr(ae_46, 4)}, min_spheroid_margin={mp.nstr(min(mg_46.values()), 5)}")

    dirs_map = {
        "Dp": np.array([[float(x) for x in v] for v in axes_p], dtype=np.float64),
        "D46": np.array([[float(x) for x in v] for v in axes_46], dtype=np.float64),
    }

    # 6. Recompute the original high-precision meshes and float64 diagnostics.
    print(f"\nVerifying {len(slices)} slices (high-precision meshes and float64 residuals)...", flush=True)
    with mp.workdps(40):
        assert mp.mpf(slices[0]["r_lo"]) == 0, "First slice must start at r=0!"
        for i in range(len(slices) - 1):
            r_hi_i = mp.mpf(slices[i]["r_hi"])
            r_lo_next = mp.mpf(slices[i + 1]["r_lo"])
            assert r_lo_next <= r_hi_i, f"Gap between slice {i} (r_hi={slices[i]['r_hi']}) and {i+1} (r_lo={slices[i+1]['r_lo']})!"
        assert mp.mpf(slices[-1]["r_hi"]) >= 1, "Last slice must reach r=1!"

    tot_verts = 0
    g_lmin_A0 = 1e9; g_min_ev = 1e9; g_max_E = 0.0; g_min_mE = 1e9
    g_max_dM = 0.0; g_min_mM = 1e9; g_max_K = 0; g_max_dabs = 0.0

    for sl in slices:
        idx = sl["idx"]
        kind = sl["kind"]
        with mp.workdps(40):
            r_lo_mp = mp.mpf(sl["r_lo"]); r_hi_mp = mp.mpf(sl["r_hi"])
            assert 0 <= r_lo_mp < r_hi_mp <= 1
            if kind == "asym":
                mu_mp = mp.mpf(sl["mu"]); ec_mp = mp.mpf(sl["ec"])
                assert mu_mp > 0 and 0 < ec_mp <= 1 and mu_mp * ec_mp >= r_hi_mp
        verts_mp, tris, hv_mp, outer = geo.build_domain_mesh_mp(sl["r_lo"], float(sl["h_target"]), dps=40)
        geo.verify_domain_mesh_exact(sl["r_lo"], verts_mp, tris, hv_mp, outer, dps=40)

        cert_path = os.path.join(cert_dir, f"slice_{idx:02d}.npz")
        assert os.path.exists(cert_path), f"Missing certificate file: {cert_path}"
        data = np.load(cert_path, allow_pickle=False)
        V = len(verts_mp)
        dirs = dirs_map[sl["poly"]]
        m = len(dirs)
        assert int(data["V"]) == V and int(data["m"]) == m

        axy = float(sl["axy"]); bz = float(sl["bz"])
        p_xi = float(sl["p_xi"]); eta_p = float(sl["eta_p"])
        r_lo = float(sl["r_lo"]); r_hi = float(sl["r_hi"])
        mu = float(sl["mu"]) if kind == "asym" else None
        ec = float(sl["ec"]) if kind == "asym" else None

        for vi in range(V):
            # Original targets evaluated from high-precision coordinates.
            xv = float(verts_mp[vi][0]); yv = float(verts_mp[vi][1]); hvv = float(hv_mp[vi])
            M_raw, A0_raw = cc.make_M_raw(xv, yv, hvv, kind, r_hi, r_min=r_lo, mu=mu, ec=ec)
            U_align = data[f"U_{vi}"]
            S_bits = data[f"S_{vi}"]
            S_pm = np.where(np.unpackbits(S_bits, axis=1)[:, :m] > 0, 1.0, -1.0)
            sigs_p = data[f"sig_{vi}"]
            R0_p = data[f"R0_{vi}"]
            R1_p = data[f"R1_{vi}"]
            chi_p = data[f"chi_{vi}"]
            d_abs, d_1 = float(data[f"d_{vi}"][0]), float(data[f"d_{vi}"][1])
            diag = cc.verify_vertex_cert(
                M_raw, A0_raw, U_align, p_xi, eta_p, dirs, axy, bz,
                S_pm, sigs_p, R0_p, R1_p, chi_p, d_abs, d_1
            )
            tot_verts += 1
            g_lmin_A0 = min(g_lmin_A0, diag["lmin_A0"])
            g_min_ev = min(g_min_ev, diag["min_ev"])
            g_max_E = max(g_max_E, diag["sum_E_F"])
            g_min_mE = min(g_min_mE, diag["margin_E"])
            g_max_dM = max(g_max_dM, diag["dM_F"])
            g_min_mM = min(g_min_mM, diag["margin_M"])
            g_max_K = max(g_max_K, diag["K"])
            g_max_dabs = max(g_max_dabs, d_abs)

        data.close()

    assert tot_verts == 1044
    print(f"[OK] ALL {len(slices)} slices / {tot_verts} vertex certificates verified!")
    print(f"     min(lmin_A0)  = {g_lmin_A0:.6f}")
    print(f"     min(min_ev)   = {g_min_ev:.3e}  (lifted strictly PSD with +1e-13 Weyl pad)")
    print(f"     max(sum_E_F)  = {g_max_E:.3e}  | min(margin_E) = {g_min_mE:.3e} | max(delta_abs) = {g_max_dabs:.1e}")
    print(f"     max(||dM||_F) = {g_max_dM:.3e}  | min(margin_M) = {g_min_mM:.3e}")
    print(f"     max(K)        = {g_max_K}")
    print(f"\nALL CHECKS PASSED in {time.time() - t_start:.1f}s!")

if __name__ == "__main__":
    main()
