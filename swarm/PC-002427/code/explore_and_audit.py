"""
Loaders + exact analytical/numerical audit for PC-002427:
- Audit of Chen & Sreenivasan (2026) arXiv:2611.20578 (Kármán-Howarth 1/4-power derivation)
- Audit of Chen & Sreenivasan (2025) arXiv:2406.18711 (LQNG high-order moment formula)
- Verification of all downloaded datasets (Pirozzoli pipe/channel, Torroja channel/TBL + PDFs,
  Hoyas-Oberlack 10k channel moments, Princeton Superpipe NSTAP, Melbourne Samie TBL NSTAP).
"""
import os, re
import numpy as np
import h5py
import sympy as sp

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")


def load_numeric_rows(path, expected_cols=None):
    rows = []
    with open(path, "r", encoding="latin1", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s or not re.match(r"^[-+]?(?:\d|\.\d)", s):
                continue
            parts = s.split()
            try:
                vals = [float(x.replace("D", "E").replace("d", "e")) for x in parts]
            except ValueError:
                continue
            if expected_cols is not None and len(vals) != expected_cols:
                continue
            rows.append(vals)
    return np.array(rows, dtype=np.float64)


def load_piro_pipe(tag):
    fn = f"{DATA}/piro_pipe/Pipe_profiles_Retau{tag}.dat"
    if not os.path.exists(fn):
        fn = f"{DATA}/piro_pipe/Pipe_profile_Retau{tag}.dat"
    txt = open(fn, "r", encoding="latin1").read()
    m = re.search(r"Friction Reynolds number\s*=\s*([0-9.eE+-]+)", txt)
    if not m:
        m = re.search(r"Re_tau\s*=\s*u_tau R/nu\s*=\s*([0-9.eE+-]+)", txt)
    retau = float(m.group(1))
    arr = load_numeric_rows(fn, expected_cols=8)
    # cols: y+, U_z+, P+, u_z^2, u_r^2, u_t^2, <u_z'u_r'>+ (=-<u'v'>+), p^2
    return dict(
        name=f"PiroPipe_{tag}", geom="pipe", src="DNS", retau=retau,
        yp=arr[:, 0], Y=arr[:, 0] / retau, U=arr[:, 1],
        uu=arr[:, 3], vv=arr[:, 4], ww=arr[:, 5], uv=arr[:, 6],
        uv_raw=arr[:, 6],
    )


def load_piro_pipe_tke(tag):
    fn = f"{DATA}/piro_pipe/pipe_tke_budget_Retau{tag}.dat"
    txt = open(fn, "r", encoding="latin1").read()
    hdr = [l for l in txt.splitlines() if l.strip().startswith("%")]
    arr = load_numeric_rows(fn)
    return hdr, arr


def load_piro_chan(re_tag):
    fn = f"{DATA}/piro_chan/chann{re_tag}.dat"
    txt = open(fn, "r", encoding="latin1").read()
    m = re.search(r"Re_tau\s*=\s*([0-9.eE+-]+)", txt)
    if not m:
        m = re.search(r"RETAU\s*=\s*([0-9.eE+-]+)", txt)
    retau = float(m.group(1))
    arr = load_numeric_rows(fn, expected_cols=10)
    return dict(
        name=f"PiroChan_{re_tag}", geom="channel", src="DNS", retau=retau,
        yp=arr[:, 1], Y=arr[:, 0], U=arr[:, 2],
        uu=arr[:, 3] ** 2, vv=arr[:, 4] ** 2, ww=arr[:, 5] ** 2, uv=-arr[:, 6],
        uv_raw=arr[:, 6],
    )


def load_torroja_chan(re_tag):
    fn = f"{DATA}/torroja_chan/Re{re_tag}.prof"
    txt = open(fn, "r", encoding="latin1").read()
    matches = re.findall(r"Re_\{?\\?tau\}?\s*=\s*([0-9.eE+-]+)", txt)
    retau = float(matches[-1])
    arr = load_numeric_rows(fn)
    return dict(
        name=f"TorrojaChan_{re_tag}", geom="channel", src="DNS", retau=retau,
        yp=arr[:, 1], Y=arr[:, 0], U=arr[:, 2],
        uu=arr[:, 3] ** 2, vv=arr[:, 4] ** 2, ww=arr[:, 5] ** 2,
        ncols=arr.shape[1],
        uv_col_raw=arr[:, 10] if arr.shape[1] > 10 else np.full(len(arr), np.nan),
    )


def load_hoyas_10k():
    H = load_numeric_rows(f"{DATA}/hoyas_10k/H_U1_Moments.txt", expected_cols=8)
    P = load_numeric_rows(f"{DATA}/hoyas_10k/P10k.txt", expected_cols=8)
    Puu = load_numeric_rows(f"{DATA}/hoyas_10k/P10k.uu.txt")
    Puv = load_numeric_rows(f"{DATA}/hoyas_10k/P10k.uv.txt")
    Pvv = load_numeric_rows(f"{DATA}/hoyas_10k/P10k.vv.txt")
    Pww = load_numeric_rows(f"{DATA}/hoyas_10k/P10k.ww.txt")
    retau = 10049.3010
    if H[0, 0] > H[-1, 0]:
        H = H[::-1]
    if P[0, 0] > P[-1, 0]:
        P = P[::-1]
    m1, m2, m3, m4, m5, m6 = [H[:, j] for j in range(2, 8)]
    c2 = m2 - m1 ** 2
    c4 = m4 - 4 * m3 * m1 + 6 * m2 * m1 ** 2 - 3 * m1 ** 4
    c6 = (
        m6 - 6 * m5 * m1 + 15 * m4 * m1 ** 2 - 20 * m3 * m1 ** 3
        + 15 * m2 * m1 ** 4 - 5 * m1 ** 6
    )
    eps_rel = 5.0e-9  # 9 significant digits printed (half-ULP ~ 5e-9 relative)
    err_c2 = eps_rel * (m2 + 2 * m1 ** 2)
    err_c4 = eps_rel * (
        m4 + 4 * m3 * m1 + 6 * m2 * m1 ** 2 + 3 * m1 ** 4
        + m1 * np.abs(-4 * m3 + 12 * m2 * m1 - 12 * m1 ** 3)
    )
    err_c6 = eps_rel * (
        m6 + 6 * m5 * m1 + 15 * m4 * m1 ** 2 + 20 * m3 * m1 ** 3 + 15 * m2 * m1 ** 4 + 5 * m1 ** 6
        + m1 * np.abs(-6 * m5 + 30 * m4 * m1 - 60 * m3 * m1 ** 2 + 60 * m2 * m1 ** 3 - 30 * m1 ** 5)
    )
    return dict(
        name="HoyasChan_10k", geom="channel", src="DNS", retau=retau,
        Y=H[:, 0], yp=H[:, 1], U=m1,
        P=P, H=H,
        c2=c2, c4=c4, c6=c6,
        err_c2=err_c2, err_c4=err_c4, err_c6=err_c6,
        Puu=Puu, Puv=Puv, Pvv=Pvv, Pww=Pww,
    )


def load_superpipe():
    cases = []
    for i in range(1, 10):
        ptxt = open(f"{DATA}/superpipe/Smooth pipe data/Properties__Case{i}.txt").read()
        retau = float(re.search(r"Friction Reynolds number\s+([0-9.eE+-]+)", ptxt).group(1))
        arr = load_numeric_rows(f"{DATA}/superpipe/Smooth pipe data/Statistics_Case{i}.txt", expected_cols=5)
        cases.append(dict(
            name=f"Superpipe_C{i}", geom="pipe", src="EXP", retau=retau,
            yp=arr[:, 2], Y=arr[:, 2] / retau, U=arr[:, 3], uu=arr[:, 4],
        ))
    return cases


def load_melb_tbl():
    cases = []
    for tag in ["6k", "10k", "14k", "20k"]:
        fn = f"{DATA}/melb_tbl/Fully_resolved_stats/Re_{tag}.txt"
        txt = open(fn).read()
        retau = float(re.search(r"Retau\s*=\s*([0-9.eE+-]+)", txt).group(1))
        arr = load_numeric_rows(fn, expected_cols=4)
        cases.append(dict(
            name=f"MelbTBL_{tag}", geom="tbl", src="EXP", retau=retau,
            yp=arr[:, 0], Y=arr[:, 1], U=arr[:, 2], uu=arr[:, 3],
        ))
    return cases


def load_torroja_tbl(rt):
    fn = f"{DATA}/torroja_tbl/Re_theta.{rt}.prof"
    txt = open(fn).read()
    retau = float(re.search(r"Re_\{tau\}\s*=\s*([0-9.eE+-]+)", txt).group(1))
    arr = load_numeric_rows(fn, expected_cols=28)
    return dict(
        name=f"TorrojaTBL_{rt}", geom="tbl", src="DNS", retau=retau,
        Y=arr[:, 0], yp=arr[:, 1], U=arr[:, 8],
        uu=arr[:, 2] ** 2, vv=arr[:, 3] ** 2, ww=arr[:, 4] ** 2, uv=-arr[:, 5],
    )


def load_torroja_tbl_pdf(rt):
    fn = f"{DATA}/torroja_tbl/pdf_u_{rt}.h5"
    with h5py.File(fn, "r") as f:
        retau = np.array(f["Retau"]).ravel()
        reth = np.array(f["Reth"]).ravel()
        bins = np.array(f["bins"])
        pdf = np.array(f["pdf"])
        mean = np.array(f["mean"]).ravel()
        rms = np.array(f["rms"]).ravel()
        utau = float(np.array(f["utau"]).ravel()[0])
        Y = np.array(f["yd99"]).ravel()
        yp = np.array(f["ygp"]).ravel()
    return dict(rt=rt, retau=retau, reth=reth, bins=bins, pdf=pdf,
                mean=mean, rms=rms, utau=utau, Y=Y, yp=yp)


def check_torroja_pdf_moments(d):
    bins, pdf, mean, rms, utau = d["bins"], d["pdf"], d["mean"], d["rms"], d["utau"]
    ny, nb = bins.shape
    w = np.zeros_like(bins)
    w[:, 1:-1] = 0.5 * (bins[:, 2:] - bins[:, :-2])
    w[:, 0] = 0.5 * (bins[:, 1] - bins[:, 0])
    w[:, -1] = 0.5 * (bins[:, -1] - bins[:, -2])
    norm = np.sum(pdf * w, axis=1)
    bmean = np.sum(bins * pdf * w, axis=1) / norm
    bvar = np.sum((bins - bmean[:, None]) ** 2 * pdf * w, axis=1) / norm
    print(f"\n[PDF audit Re_th={d['rt']}] Retau={d['retau']}, utau={utau:.6f}, shape={bins.shape}")
    for idx in [50, 150, 250]:
        if idx >= ny:
            continue
        print(f"  y+={d['yp'][idx]:6.1f} Y={d['Y'][idx]:.3f}: norm={norm[idx]:.6f}, "
              f"bmean={bmean[idx]:.4e}, sqrt(bvar)={np.sqrt(bvar[idx]):.4f}, "
              f"rms={rms[idx]:.4f}, mean={mean[idx]:.4f}, bin=[{bins[idx,0]:.3f},{bins[idx,-1]:.3f}]")
    ratio = np.median(np.sqrt(bvar[50:200]) / np.maximum(rms[50:200], 1e-12))
    if abs(ratio - 1.0) < 0.05:
        scale = 1.0
        unit_note = f"ratio={ratio:.4f} (same units as rms)"
    elif abs(ratio * utau - 1.0) < 0.05:
        scale = 1.0 / utau
        unit_note = f"ratio={ratio:.4f} (outer units -> div by utau)"
    else:
        scale = 1.0
        unit_note = f"ratio={ratio:.4f}"
    print("  unit check:", unit_note)
    Mq = np.zeros((ny, 5))
    tail_frac = np.zeros((ny, 5))
    u = (bins - bmean[:, None]) * scale
    for q in range(1, 6):
        integrand = (u ** (2 * q)) * pdf * w
        tot = np.sum(integrand, axis=1) / norm
        tail = (np.sum(integrand[:, :5], axis=1) + np.sum(integrand[:, -5:], axis=1)) / norm
        Mq[:, q - 1] = np.maximum(tot, 0.0) ** (1.0 / q)
        tail_frac[:, q - 1] = np.where(tot > 0, tail / tot, np.nan)
    return Mq, tail_frac, norm, bmean, bvar, u, pdf / norm[:, None]


def symbolic_audit_2611():
    print("\n============================================================")
    print("SYMBOLIC AUDIT OF arXiv:2611.20578 (Chen & Sreenivasan 2026)")
    print("AND arXiv:2406.18711v2 (Chen & Sreenivasan 2025)")
    print("============================================================")
    A, B, gamma = sp.symbols("A B gamma", real=True)
    sol = sp.solve([sp.Eq(3 * A - B, gamma), sp.Eq(2 * A - 2 * B, gamma)], [A, B])
    print("General solution of (3A' - B' = g, 2A' - 2B' = g):", sol)
    for name, g in [
        ("Leading order (g=0)", sp.Integer(0)),
        ("CS26 peak-only stress deviation at y_p+=(Re_tau/kappa)^(1/2) (g=-1/2)", sp.Rational(-1, 2)),
        ("Fixed y+: viscous term -1/(kappa y+) (g=0)", sp.Integer(0)),
        ("Fixed y+: outer stress term -Y = -y+/Re_tau (g=-1)", sp.Integer(-1)),
        ("Fixed Y: outer stress term -Y (g=0)", sp.Integer(0)),
        ("Fixed Y: viscous term -1/(kappa Y Re_tau) (g=-1)", sp.Integer(-1)),
    ]:
        s = {k: v.subs(gamma, g) for k, v in sol.items()}
        print(f"  {name}: A'={s[A]}, B'={s[B]} -> u_S^2/u_tau^2 ~ Re_tau^{2*s[A]}, l_S/y ~ Re_tau^{s[B]}")

    # Fixed-Y viscous-balance check: keeping 1/y+ = 1/(Y Re_tau) explicit adds -1 to viscous exponent
    sol_visc = sp.solve([sp.Eq(3 * A - B, gamma), sp.Eq(2 * A - 2 * B - 1, gamma)], [A, B])
    print("Fixed-Y explicit-1/y+ balance (3A - B = g, 2A - 2B - 1 = g):", sol_visc)
    s0 = {k: v.subs(gamma, 0) for k, v in sol_visc.items()}
    print(f"  Leading order (g=0): A={s0[A]}, B={s0[B]} -> l_L/y ~ Re_tau^{s0[B]} (Kolmogorov scale, not l_L=y)")

    # Verify CS25 Eq. (4.2) -> (4.3): under postulated E o Q(phi) = Q o E(kappa), kappa ~ N(mu, 2*sigma)
    mu, sig, q = sp.symbols("mu sigma q", positive=True)
    mgf_q = sp.exp(q * mu + sp.Rational(1, 2) * (2 * sig) * q**2)
    qnorm_exp_kappa = sp.simplify(mgf_q ** (1 / q))
    qnorm_phi_lqng = sp.simplify(sp.log(qnorm_exp_kappa))
    print("\nCS25 Eq. (4.2)->(4.3) check for kappa ~ N(mu, 2*sigma):")
    print(f"  Q o E(kappa) = <exp(q*kappa)>^(1/q) = {qnorm_exp_kappa}  (true lognormal phi=e^kappa)")
    print(f"  E^(-1) o Q o E(kappa) = ln[Q o E(kappa)] = {qnorm_phi_lqng}  (exact algebra under postulated E o Q(phi) = Q o E(kappa))")


if __name__ == "__main__":
    symbolic_audit_2611()

    print("\n============================================================")
    print("DATASET INTEGRITY & SIGN VERIFICATION")
    print("============================================================")
    for tag in ["500", "1140", "2000", "3000", "6000", "12000", "1140_FY", "1140_L", "1140_LL"]:
        d = load_piro_pipe(tag)
        mask = (d["Y"] > 0.1) & (d["Y"] < 0.5)
        print(f"  {d['name']:20s} Retau={d['retau']:8.1f} N={len(d['Y']):4d} "
              f"uu_max={d['uu'].max():.3f} uv_raw_mid={np.median(d['uv_raw'][mask]):+.3f}")

    hdr, arr = load_piro_pipe_tke("12000")
    print("\n  Piro pipe TKE budget header (12000):")
    for l in hdr[-8:]:
        print("   ", l)
    print("  shape:", arr.shape, "sample Y=0.1:", arr[np.argmin(np.abs(arr[:, 0] / 12054.57 - 0.1))])

    for re_tag in ["180", "550", "1000", "2000", "4000"]:
        d = load_piro_chan(re_tag)
        mask = (d["Y"] > 0.1) & (d["Y"] < 0.5)
        print(f"  {d['name']:20s} Retau={d['retau']:8.1f} N={len(d['Y']):4d} "
              f"uu_max={d['uu'].max():.3f} uv_raw_mid={np.median(d['uv_raw'][mask]):+.3f}")

    for re_tag in ["180", "550", "950", "2000", "4200"]:
        d = load_torroja_chan(re_tag)
        print(f"  {d['name']:20s} Retau={d['retau']:8.1f} N={len(d['Y']):4d} ncols={d['ncols']} "
              f"uu_max={d['uu'].max():.3f}")

    h = load_hoyas_10k()
    P = h["P"]
    print(f"\n  Hoyas10k: Retau={h['retau']:.1f} N={len(h['Y'])}")
    print("    P cols at y+~15:", P[np.argmin(np.abs(P[:, 1] - 15))])
    for j in range(2, 6):
        diff = np.median(np.abs(P[50:500, j] ** 2 - h["c2"][50:500]))
        print(f"    median |P[:,{j}]^2 - c2| = {diff:.3e}")
    print("    Puv cols at y+~1000:", h["Puv"][np.argmin(np.abs(h["Puv"][:, 1] - 1000))])
    print("\n  Hoyas10k binomial moment rounding-error audit (9 sig figs -> eps=5e-9):")
    for Yt in [0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7]:
        i = np.argmin(np.abs(h["Y"] - Yt))
        print(f"    Y={h['Y'][i]:.3f} y+={h['yp'][i]:6.1f} | "
              f"c2={h['c2'][i]:5.3f}+/-{h['err_c2'][i]:.1e} ({100*h['err_c2'][i]/h['c2'][i]:.2f}%) | "
              f"c4={h['c4'][i]:7.2f}+/-{h['err_c4'][i]:.2e} ({100*h['err_c4'][i]/h['c4'][i]:.2f}%) | "
              f"c6={h['c6'][i]:8.1f}+/-{h['err_c6'][i]:.2e} ({100*h['err_c6'][i]/abs(h['c6'][i]):.1f}%)")

    print("\n  Superpipe:")
    for c in load_superpipe():
        print(f"    {c['name']} Retau={c['retau']:8.1f} N={len(c['Y']):2d} Y=[{c['Y'].min():.4f},{c['Y'].max():.3f}]")
    print("\n  Melbourne TBL:")
    for c in load_melb_tbl():
        print(f"    {c['name']} Retau={c['retau']:8.1f} N={len(c['Y']):2d} Y=[{c['Y'].min():.4f},{c['Y'].max():.3f}] uu_max={c['uu'].max():.3f}")

    print("\n  Torroja TBL profs:")
    for rt in [4000, 5000, 6000, 6500]:
        d = load_torroja_tbl(rt)
        print(f"    {d['name']} Retau={d['retau']:7.1f} N={len(d['Y']):3d} uu_max={d['uu'].max():.3f}")

    for rt in [4000, 5000, 6500]:
        dp = load_torroja_tbl_pdf(rt)
        Mq, tf, norm_t, bmean, bvar, u, pdfn = check_torroja_pdf_moments(dp)
        if rt == 6500:
            tp = load_torroja_tbl(6500)
            print("\n  Compare pdf_u_6500 M1 vs Re_theta.6500.prof uu:")
            for Yt in [0.05, 0.1, 0.2, 0.3, 0.5]:
                ip = np.argmin(np.abs(dp["Y"] - Yt))
                it = np.argmin(np.abs(tp["Y"] - Yt))
                print(f"    Y={dp['Y'][ip]:.3f} y+={dp['yp'][ip]:6.1f} | "
                      f"M1={Mq[ip,0]:.3f} vs prof={tp['uu'][it]:.3f} | "
                      f"M2={Mq[ip,1]:.3f} (K={Mq[ip,1]**2/Mq[ip,0]**2:.3f}) | "
                      f"M3={Mq[ip,2]:.3f} M4={Mq[ip,3]:.3f} M5={Mq[ip,4]:.3f} | "
                      f"outer5_tail%={[round(100*x,2) for x in tf[ip]]}")
