import ctypes, os, subprocess, time
import numpy as np

HBARC = 197.3269804
HK = dict(name="HK", Lp=631.4, mud=5.5, ms=135.7, GL2=1.835, KL5=9.29)
RKH = dict(name="RKH", Lp=602.3, mud=5.5, ms=140.7, GL2=1.835, KL5=12.36)

_HERE = os.path.dirname(os.path.abspath(__file__))
_LIB_PATH = os.path.join(_HERE, "libnjl.so")
try:
    lib = ctypes.CDLL(_LIB_PATH)
except OSError:
    subprocess.run(
        ["gcc", "-O3", "-shared", "-fPIC", os.path.join(_HERE, "njl_core.c"), "-lm", "-o", _LIB_PATH],
        check=True,
    )
    lib = ctypes.CDLL(_LIB_PATH)
lib.njl_eval_loop.argtypes = [
    ctypes.c_double, ctypes.c_double, ctypes.c_int,
    ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
]
lib.njl_solve.argtypes = [
    ctypes.c_int, ctypes.c_int,
    ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
]
lib.njl_solve.restype = ctypes.c_int

def c_solve(p, H_over_G, mu_q, mu_Q, T, phase="CFL", scheme="rg_min", lam=10.0,
            x_init=None, neutral=1, nf=24, nm=28, nc=28, tol=1e-8, max_iter=80):
    ph_map = {"NQM": 0, "2SC": 1, "CFL": 2, "dSC": 3, "sSC": 4}
    ph = ph_map[phase]
    sc = 0 if scheme == "sharp" else 1
    if x_init is None:
        if ph == 0: x_init = [25., 25., 350.]
        elif ph == 1: x_init = [20., 20., 400., 120., 0., -20.] if neutral else [20., 20., 400., 120.]
        elif ph == 2: x_init = [20., 20., 200., 120., 120., 140., 0., -20.] if neutral else [20., 20., 200., 120., 120., 140.]
        elif ph == 3: x_init = [20., 20., 200., 100., 130., 0., -20.]
        elif ph == 4: x_init = [20., 20., 200., 100., 100., 0., -20.]
    xi = (ctypes.c_double * len(x_init))(*x_init)
    out = (ctypes.c_double * 14)()
    ok = lib.njl_solve(ph, neutral, p["Lp"], p["mud"], p["ms"], p["GL2"], p["KL5"], H_over_G,
                       lam, sc, mu_q, mu_Q, T, nf, nm, nc, tol, max_iter, xi, out)
    a = np.array(list(out))
    return dict(Om=a[0], s=a[1], nq=a[2], nQ=a[3], M=a[4:7], D=a[7:10], mu3=a[10], mu8=a[11], res=a[12], ok=int(ok))

def c_best(p, H_over_G, mu_q, mu_Q, T, scheme="rg_min", lam=10.0, nf=24, nm=28, nc=28, tol=1e-8,
           inits=None):
    """Compete NQM, chiSB, 2SC, CFL (and dSC if T>30) and return lowest Om converged solution."""
    cands = []
    # chiSB and NQM
    cands.append(("chiSB", c_solve(p, H_over_G, mu_q, mu_Q, T, "NQM", scheme, lam, [330.,330.,520.], 1, nf, nm, nc, tol)))
    cands.append(("NQM",   c_solve(p, H_over_G, mu_q, mu_Q, T, "NQM", scheme, lam, [20.,20.,320.], 1, nf, nm, nc, tol)))
    if H_over_G > 0:
        d_guess = 100.0 if H_over_G < 1.2 else 180.0
        if inits and "2SC" in inits:
            i2 = inits["2SC"]
        else:
            i2 = [20., 20., 430., d_guess, 0., -20.]
        cands.append(("2SC", c_solve(p, H_over_G, mu_q, mu_Q, T, "2SC", scheme, lam, i2, 1, nf, nm, nc, tol)))
        if inits and "CFL" in inits:
            ic = inits["CFL"]
        else:
            ic = [20., 20., 220., d_guess*0.9, d_guess*0.9, d_guess*1.05, 0., -20.]
        cands.append(("CFL", c_solve(p, H_over_G, mu_q, mu_Q, T, "CFL", scheme, lam, ic, 1, nf, nm, nc, tol)))
        if T >= 30.0:
            cands.append(("dSC", c_solve(p, H_over_G, mu_q, mu_Q, T, "dSC", scheme, lam, [15.,15.,250.,60.,100.,0.,-15.], 1, nf, nm, nc, tol)))
    valid = [(name, r) for name, r in cands if r["ok"] and np.all(np.isfinite(list(r["M"])+list(r["D"])+[r["Om"]])) and r["res"] < 1e-4]
    if not valid:
        valid = [(name, r) for name, r in cands if np.isfinite(r["Om"])]
    best_name, best_r = min(valid, key=lambda kv: kv[1]["Om"])
    # Relabel if gaps vanished
    D = best_r["D"]
    if best_name == "CFL" and D[0] < 1.0 and D[1] < 1.0 and D[2] > 1.0: best_name = "2SC"
    elif best_name == "CFL" and D[1] < 1.0 and D[0] > 1.0 and D[2] > 1.0: best_name = "dSC"
    elif best_name == "2SC" and D[2] < 1.0: best_name = "NQM"
    elif best_name == "CFL" and np.max(D) < 1.0: best_name = "NQM"
    best_r["phase"] = best_name
    return best_r

# 1. Vacuum energies
vac_hk = c_solve(HK, 1.52, 0., 0., 0., "NQM", "sharp", x_init=[335.,335.,528.], nf=36, nm=40, nc=40, tol=1e-10)
vac_rkh = c_solve(RKH, 1.0, 0., 0., 0., "NQM", "rg_min", x_init=[367.,367.,549.], nf=36, nm=40, nc=40, tol=1e-10)
print(f"HK  vac: M={np.round(vac_hk['M'],6)}, Om={vac_hk['Om']:.8e}, res={vac_hk['res']:.1e}")
print(f"RKH vac: M={np.round(vac_rkh['M'],6)}, Om={vac_rkh['Om']:.8e}, res={vac_rkh['res']:.1e}")

# 2. Check accum_4x4 fast path vs exact bench_njl_hf numbers + timing
t0 = time.time()
for muB, T, ph, init in [
    (1200., 1., "NQM", [25.,25.,460.]),
    (1200., 1., "2SC", [20.,20.,460.,150.,0.,-30.]),
    (1200., 50., "2SC", [20.,20.,450.,145.,0.,-20.]),
    (1350., 1., "2SC", [15.,15.,450.,170.,0.,-30.]),
    (1350., 1., "CFL", [20.,20.,210.,130.,130.,135.,0.,-27.]),
    (1500., 1., "CFL", [15.,15.,170.,145.,145.,148.,0.,-16.]),
    (1500., 50., "CFL", [15.,15.,175.,133.,133.,145.,0.,-8.]),
    (1500., 100., "CFL", [10.,10.,200.,60.,60.,100.,0.,-5.]),
    (1806.9, 1., "CFL", [10.,10.,115.,163.,163.,165.,0.,-6.]),
]:
    r = c_solve(RKH, 1.0, muB/3., 0.0, T, ph, "rg_min", 10.0, init, nf=24, nm=28, nc=28, tol=1e-9)
    P = (vac_rkh["Om"] - r["Om"]) / HBARC**3
    nB = r["nq"] / (3*HBARC**3)
    s_ = r["s"] / HBARC**3
    print(f"  {ph:3s} muB={muB:6.1f} T={T:5.1f}: P={P:7.3f} nB={nB:.4f} s={s_:.4f} M={np.round(r['M'],1)} D={np.round(r['D'],1)} mu8={r['mu8']:.2f} res={r['res']:.1e} ok={r['ok']}")
print(f"9 solves took {(time.time()-t0)*1000:.1f} ms")

# Check analytic s = -dOm/dT!
r0 = c_solve(RKH, 1.0, 500., 0.0, 50.0, "CFL", "rg_min", 10.0, [15.,15.,175.,133.,133.,145.,0.,-8.], nf=32, nm=36, nc=36, tol=1e-10)
rp = c_solve(RKH, 1.0, 500., 0.0, 50.1, "CFL", "rg_min", 10.0, np.r_[r0["M"], r0["D"], r0["mu3"], r0["mu8"]], nf=32, nm=36, nc=36, tol=1e-10)
rm = c_solve(RKH, 1.0, 500., 0.0, 49.9, "CFL", "rg_min", 10.0, np.r_[r0["M"], r0["D"], r0["mu3"], r0["mu8"]], nf=32, nm=36, nc=36, tol=1e-10)
s_fd = -(rp["Om"] - rm["Om"]) / 0.2
print(f"Entropy check (mu_q=500, T=50, CFL): analytic s={r0['s']:.6e}, FD s={s_fd:.6e}, rel_err={abs(r0['s']-s_fd)/s_fd:.2e}")

# Check n_q = -dOm/dmu_q and n_Q = -dOm/dmu_Q!
rpq = c_solve(RKH, 1.0, 500.1, 0.0, 50.0, "CFL", "rg_min", 10.0, np.r_[r0["M"], r0["D"], r0["mu3"], r0["mu8"]], nf=32, nm=36, nc=36, tol=1e-10)
rmq = c_solve(RKH, 1.0, 499.9, 0.0, 50.0, "CFL", "rg_min", 10.0, np.r_[r0["M"], r0["D"], r0["mu3"], r0["mu8"]], nf=32, nm=36, nc=36, tol=1e-10)
nq_fd = -(rpq["Om"] - rmq["Om"]) / 0.2
print(f"n_q check: analytic={r0['nq']:.6e}, FD={nq_fd:.6e}, rel_err={abs(r0['nq']-nq_fd)/nq_fd:.2e}")

rpQ = c_solve(RKH, 1.0, 500.0, 0.2, 50.0, "CFL", "rg_min", 10.0, np.r_[r0["M"], r0["D"], r0["mu3"], r0["mu8"]], nf=32, nm=36, nc=36, tol=1e-10)
rmQ = c_solve(RKH, 1.0, 500.0, -0.2, 50.0, "CFL", "rg_min", 10.0, np.r_[r0["M"], r0["D"], r0["mu3"], r0["mu8"]], nf=32, nm=36, nc=36, tol=1e-10)
nQ_fd = -(rpQ["Om"] - rmQ["Om"]) / 0.4
print(f"n_Q check: analytic={r0['nQ']:.6e}, FD={nQ_fd:.6e}, rel_err={abs(r0['nQ']-nQ_fd)/max(abs(nQ_fd),1.0):.2e}")

# 3. Convergence table in (nf, nm, nc) and lam_ratio at (mu_q=500, T=50, CFL, RKH)
print("\n=== Quadrature convergence (RKH, rg_min, lam=10, mu_q=500, T=50, CFL) ===")
for nq_set in [(12,16,16), (18,22,22), (24,28,28), (36,40,40), (48,52,52)]:
    r = c_solve(RKH, 1.0, 500., 0.0, 50.0, "CFL", "rg_min", 10.0, [15.,15.,175.,133.,133.,145.,0.,-8.], nf=nq_set[0], nm=nq_set[1], nc=nq_set[2], tol=1e-10)
    P = (vac_rkh["Om"] - r["Om"]) / HBARC**3
    print(f"  n={nq_set}: P={P:.8f}, nB={r['nq']/(3*HBARC**3):.8f}, s={r['s']/HBARC**3:.8f}, D3={r['D'][2]:.6f}")

print("\n=== UV cutoff lambda=Lambda/Lambda' convergence (RKH, rg_min, mu_q=500, T=50, CFL) ===")
for lam in [1.0, 2.0, 5.0, 10.0, 20.0, 40.0]:
    sc = "sharp" if lam == 1.0 else "rg_min"
    r = c_solve(RKH, 1.0, 500., 0.0, 50.0, "CFL", sc, lam, [15.,15.,175.,133.,133.,145.,0.,-8.], nf=28, nm=32, nc=32, tol=1e-10)
    P = (vac_rkh["Om"] - r["Om"]) / HBARC**3
    print(f"  lam={lam:4.1f} ({sc:6s}): P={P:.5f}, nB={r['nq']/(3*HBARC**3):.5f}, D={np.round(r['D'],3)}")

# 4. Exact comparison against CompOSE QHC21T_A, B, C, D quark sector (muB >= 1350 MeV)
print("\n=== Exact QHC21T_A,B,C,D CompOSE Table Match (HK sharp, T=0, beta-eq) ===")
me = 0.51099895; mmu = 105.6583755
def lep_n_P(mu_e, m):
    if mu_e <= m: return 0.0, 0.0
    pF = np.sqrt(mu_e**2 - m**2)
    n = pF**3 / (3*np.pi**2)
    P = (1/(24*np.pi**2))*(pF*mu_e*(2*pF**2 - 3*m**2) + 3*m**4*np.arcsinh(pF/m))
    return n, P

for tag, gVG, HG in [("QHC21T_A", 0.9, 1.50), ("QHC21T_B", 1.0, 1.52), ("QHC21T_C", 1.1, 1.55), ("QHC21T_D", 1.2, 1.57)]:
    d = os.path.join(_HERE, "compose", tag)
    nb_ref = np.loadtxt(f"{d}/eos.nb", skiprows=2)
    th_ref = np.loadtxt(f"{d}/eos.thermo", skiprows=1)
    mn = float(open(f"{d}/eos.thermo").readline().split()[0])
    P_ref = th_ref[:,3]*nb_ref; muB_ref = (th_ref[:,5]+1)*mn
    G_hk = HK["GL2"] / HK["Lp"]**2
    gV = gVG * G_hk
    errs_P, errs_n = [], []
    for mu_eff in [330., 360., 400., 440., 470.]:
        # Solve charge neutrality mu_Q (typically ~0 in CFL!)
        muQ = 0.0
        for _ in range(5):
            r = c_solve(HK, HG, mu_eff, muQ, 0.0, "CFL", "sharp", 1.0, [50.,50.,280.,210.,210.,230.,0.,-10.], nf=28, nm=32, nc=32, tol=1e-10)
            ne, Pe = lep_n_P(-muQ, me); nm_, Pm = lep_n_P(-muQ, mmu)
            if abs(r["nQ"] - (ne + nm_)) < 1e-3: break
            muQ -= 0.01 * (r["nQ"] - (ne + nm_)) * 1e-5
        ne, Pe = lep_n_P(-muQ, me); nm_, Pm = lep_n_P(-muQ, mmu)
        muB = 3.0 * (mu_eff + 2.0 * gV * r["nq"])
        if muB < 1350 or muB > muB_ref[-1]: continue
        P = (vac_hk["Om"] - r["Om"] + gV * r["nq"]**2 + Pe + Pm) / HBARC**3
        nB = r["nq"] / (3*HBARC**3)
        Pr = np.interp(muB, muB_ref, P_ref); nr = np.interp(muB, muB_ref, nb_ref)
        errs_P.append(abs(P-Pr)/Pr); errs_n.append(abs(nB-nr)/nr)
    print(f"  {tag} (gV/G={gVG}, H/G={HG}): max |dP/P|={max(errs_P):.4%}, max |dnB/nB|={max(errs_n):.4%}")
    # Also print a sample point for QHC21T_B
    if tag == "QHC21T_B":
        for mu_eff in [320., 340., 370., 400., 430., 460.]:
            r = c_solve(HK, HG, mu_eff, 0.0, 0.0, "CFL", "sharp", 1.0, [60.,60.,300.,210.,210.,230.,0.,-10.], nf=28, nm=32, nc=32, tol=1e-10)
            muB = 3.0 * (mu_eff + 2.0 * gV * r["nq"])
            P = (vac_hk["Om"] - r["Om"] + gV * r["nq"]**2) / HBARC**3
            nB = r["nq"] / (3*HBARC**3)
            if 1320 <= muB <= muB_ref[-1]:
                Pr = np.interp(muB, muB_ref, P_ref); nr = np.interp(muB, muB_ref, nb_ref)
                print(f"     muB={muB:7.2f}: P={P:8.3f} (ref {Pr:8.3f}, err {(P-Pr)/Pr:+.4%}), nB={nB:.5f} (ref {nr:.5f}, err {(nB-nr)/nr:+.4%}), muQ=0 nQ={r['nQ']:.2e}")
