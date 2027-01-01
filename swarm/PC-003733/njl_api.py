"""Clean ctypes wrapper around libnjl.so (auto-compiles from njl_core.c if missing)."""
import ctypes, os, subprocess
import numpy as np

HBARC = 197.3269804
HK  = dict(name="HK",  Lp=631.4, mud=5.5, ms=135.7, GL2=1.835, KL5=9.29)
RKH = dict(name="RKH", Lp=602.3, mud=5.5, ms=140.7, GL2=1.835, KL5=12.36)

_HERE = os.path.dirname(os.path.abspath(__file__))
_LIB_PATH = os.path.join(_HERE, "libnjl.so")
try:
    _lib = ctypes.CDLL(_LIB_PATH)
except OSError:
    subprocess.run(
        ["gcc", "-O3", "-shared", "-fPIC", os.path.join(_HERE, "njl_core.c"), "-lm", "-o", _LIB_PATH],
        check=True,
    )
    _lib = ctypes.CDLL(_LIB_PATH)
_lib.njl_eval_loop.argtypes = [
    ctypes.c_double, ctypes.c_double, ctypes.c_int,
    ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
]
_lib.njl_solve.argtypes = [
    ctypes.c_int, ctypes.c_int,
    ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
]
_lib.njl_solve.restype = ctypes.c_int

_PH = {"NQM": 0, "2SC": 1, "CFL": 2, "dSC": 3, "sSC": 4}

def solve(p, H_over_G, mu_q, mu_Q, T, phase="CFL", scheme="rg_min", lam=10.0,
          x_init=None, neutral=1, nf=14, nm=18, nc=18, tol=1e-8, max_iter=60):
    ph = _PH[phase]
    sc = 0 if scheme == "sharp" else 1
    if x_init is None:
        dg = 100.0 if H_over_G < 1.2 else 180.0
        if ph == 0: x_init = [25., 25., 350.]
        elif ph == 1: x_init = [20., 20., 380., dg, -20.] if neutral else [20., 20., 380., dg]
        elif ph == 2: x_init = [20., 20., 240., dg*0.85, dg*0.85, dg*1.0, 0., -15.] if neutral else [20., 20., 240., dg*0.85, dg*0.85, dg*1.0]
        elif ph == 3: x_init = [20., 20., 240., dg*0.5, dg*0.9, 0., -15.]
        elif ph == 4: x_init = [20., 20., 240., dg*0.6, dg*0.6, 0., -15.]
    xi = (ctypes.c_double * len(x_init))(*x_init)
    out = (ctypes.c_double * 14)()
    ok = _lib.njl_solve(ph, neutral, p["Lp"], p["mud"], p["ms"], p["GL2"], p["KL5"], H_over_G,
                        lam, sc, mu_q, mu_Q, T, nf, nm, nc, tol, max_iter, xi, out)
    a = np.frombuffer(out, dtype=np.float64).copy()
    return dict(Om=float(a[0]), s=float(a[1]), nq=float(a[2]), nQ=float(a[3]),
                M=a[4:7].copy(), D=a[7:10].copy(), mu3=float(a[10]), mu8=float(a[11]),
                res=float(a[12]), ok=int(ok))

def vacuum(p, scheme="sharp", lam=10.0, nf=28, nm=32, nc=32):
    r = solve(p, 0.0, 0.0, 0.0, 0.0, "NQM", scheme, lam, [340., 340., 530.], 1, nf, nm, nc, 1e-10)
    return r["Om"], r["M"]

def best_phase(p, H_over_G, mu_q, mu_Q, T, scheme="rg_min", lam=10.0,
               nf=14, nm=18, nc=18, tol=1e-8, prev=None):
    cands = []
    # Always test NQM (fast) and chiSB if mu_q small
    i_nqm = prev["M"] if (prev is not None and prev.get("phase") == "NQM") else [25., 25., 320.]
    cands.append(("NQM", solve(p, H_over_G, mu_q, mu_Q, T, "NQM", scheme, lam, i_nqm, 1, nf, nm, nc, tol)))
    if mu_q < 420.0:
        cands.append(("chiSB", solve(p, H_over_G, mu_q, mu_Q, T, "NQM", scheme, lam, [300., 300., 500.], 1, nf, nm, nc, tol)))
    if H_over_G > 0.0:
        dg = 100.0 if H_over_G < 1.2 else 180.0
        i_2sc = ([*prev["M"], max(prev["D"][2], 40.0), prev["mu3"], prev["mu8"]]
                 if (prev is not None and prev["D"][2] > 5.0) else [25., 25., 380., dg, 0., -20.])
        cands.append(("2SC", solve(p, H_over_G, mu_q, mu_Q, T, "2SC", scheme, lam, i_2sc, 1, nf, nm, nc, tol)))
        i_cfl = ([*prev["M"], max(prev["D"][0], 40.0), max(prev["D"][1], 40.0), max(prev["D"][2], 40.0), prev["mu3"], prev["mu8"]]
                 if (prev is not None and min(prev["D"]) > 5.0) else [25., 25., 240., dg*0.85, dg*0.85, dg*1.0, 0., -15.])
        cands.append(("CFL", solve(p, H_over_G, mu_q, mu_Q, T, "CFL", scheme, lam, i_cfl, 1, nf, nm, nc, tol)))
        if abs(mu_Q) > 60.0 or T >= 40.0:
            cands.append(("dSC", solve(p, H_over_G, mu_q, mu_Q, T, "dSC", scheme, lam, [20., 20., 250., dg*0.5, dg*0.9, 0., -15.], 1, nf, nm, nc, tol)))
            cands.append(("sSC", solve(p, H_over_G, mu_q, mu_Q, T, "sSC", scheme, lam, [20., 20., 250., dg*0.6, dg*0.6, 0., -15.], 1, nf, nm, nc, tol)))
    valid = [(n, r) for n, r in cands if r["ok"] and np.isfinite(r["Om"]) and r["res"] < 1e-4 and np.all(r["M"] >= 0.0)]
    if not valid:
        valid = [(n, r) for n, r in cands if np.isfinite(r["Om"]) and r["res"] < 1e-2]
    if not valid:
        valid = [(n, r) for n, r in cands if np.isfinite(r["Om"])]
    bn, br = min(valid, key=lambda kv: kv[1]["Om"])
    D = br["D"]
    if np.max(D) < 1.0:
        br["phase"] = "chiSB" if br["M"][0] > 180.0 else "NQM"
    elif D[0] < 1.0 and D[1] < 1.0 and D[2] >= 1.0:
        br["phase"] = "2SC"
    elif D[1] < 1.0 and D[0] >= 1.0 and D[2] >= 1.0:
        br["phase"] = "dSC"
    elif D[2] < 1.0 and D[0] >= 1.0 and D[1] >= 1.0:
        br["phase"] = "sSC"
    elif D[0] >= 1.0 and D[1] >= 1.0 and D[2] >= 1.0:
        br["phase"] = "CFL"
    else:
        br["phase"] = bn
    return br
