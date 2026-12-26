"""Cross-check extracted Buaria & Sreenivasan (2020, arXiv:2004.06274) spectra CSVs
against the paper's independently plotted logarithmic derivative phi1.eps = d log E / d log k,
and verify clean dissipation checksums 2 * int (k*eta)^2 E*(k*eta) d(k*eta) ~ 1."""
import json, math, re
import numpy as np

def main(phi1_path=".tmp/src_2004.06274/phi1.eps", csv_prefix="work/PC-010516/buaria2020_", out_path="work/PC-010516/buaria2020_phi1_crosscheck.json"):
    with open(phi1_path, "r") as f:
        ps = f.read()
    body = ps[ps.find("%%EndProlog"):]
    segs = re.findall(r"([-+]?\d*\.?\d+)\s+([-+]?\d*\.?\d+)\s+M\s+([-+]?\d*\.?\d+)\s+([-+]?\d*\.?\d+)\s+L", body)
    xt = sorted(set(round(float(x1), 3) for x1, y1, x2, y2 in segs
                    if abs(float(x1) - float(x2)) < 1e-2 and abs(abs(float(y1) - float(y2)) - 4.34) < 0.2 and max(float(y1), float(y2)) > 350))
    yt = sorted(set(round(float(y1), 3) for x1, y1, x2, y2 in segs
                    if abs(float(y1) - float(y2)) < 1e-2 and abs(abs(float(x1) - float(x2)) - 4.34) < 0.2 and min(float(x1), float(x2)) < 85))
    ax_p, bx_p = np.polyfit(xt, np.arange(len(xt), dtype=float), 1)
    ay_p, by_p = np.polyfit(yt, np.array([5.0, 0.0, -5.0, -10.0, -15.0, -20.0])[:len(yt)], 1)
    x_resid = float(np.max(np.abs(ax_p * np.array(xt) + bx_p - np.arange(len(xt)))))
    y_resid = float(np.max(np.abs(ay_p * np.array(yt) + by_p - np.array([5, 0, -5, -10, -15, -20])[:len(yt)])))

    blocks = re.split(r"\bS\b", body)
    specs = [
        ("R140",  0.011,  ("0", "0.447", "0.741")),
        ("R240",  0.010,  ("0.851", "0.325", "0.098")),
        ("R390",  0.005,  ("0.929", "0.694", "0.125")),
        ("R650",  0.0025, ("0.494", "0.184", "0.557")),
        ("R1300", 0.0015, ("0.467", "0.675", "0.188")),
    ]
    rows = []
    for name, kmin_clean, col in specs:
        d = np.loadtxt(f"{csv_prefix}{name}.csv", delimiter=",", skiprows=1)
        m = (d[:, 0] >= kmin_clean) & (d[:, 1] <= 5.0) & (d[:, 1] >= 1e-10)
        ks, idx = np.unique(d[m, 0], return_index=True)
        Es = d[m, 2][idx]
        diss_clean = float(2.0 * np.trapezoid(ks**2 * Es, ks))
        found = None
        for b in blocks:
            rc = re.findall(r"([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+RC", b)
            pts = re.findall(r"([-+]?\d*\.?\d+)\s+([-+]?\d*\.?\d+)\s+[ML]\b", b)
            if rc and rc[-1] == col and len(pts) > 200:
                arr = np.array([[float(x), float(y)] for x, y in pts])
                ke_p = ax_p * arr[:, 0] + bx_p
                ph_p = ay_p * arr[:, 1] + by_p
                o = np.argsort(ke_p)
                found = (ke_p[o], ph_p[o])
                break
        assert found is not None, name
        ke_p, ph_p = found
        ktest = [kv for kv in [0.2, 0.3, 0.5, 0.8, 1.0, 1.3, 1.6] if ke_p.min() + 0.02 <= kv <= ke_p.max() - 0.02]
        diffs = {}
        for kv in ktest:
            e_hi = float(np.interp(kv * 1.03, ks, Es))
            e_lo = float(np.interp(kv / 1.03, ks, Es))
            dlog = (math.log(e_hi) - math.log(e_lo)) / (2.0 * math.log(1.03))
            ref = float(np.interp(kv, ke_p, ph_p))
            diffs[f"{kv:.1f}"] = {"dlogE_spectra": dlog, "phi1_eps": ref, "diff": dlog - ref}
        max_abs = max(abs(v["diff"]) for v in diffs.values())
        rows.append({
            "run": name, "R_lambda": int(name[1:]), "kmin_clean": kmin_clean,
            "diss_clean": diss_clean, "phi1_keta_range": [float(ke_p.min()), float(ke_p.max())],
            "max_abs_diff_phi1": max_abs, "comparisons": diffs,
        })
        print(f"{name:5s}: diss_clean={diss_clean:.4f}, max|dlogE-phi1|={max_abs:.4f}")

    out = {"phi1_tick_resid_x": x_resid, "phi1_tick_resid_y": y_resid, "runs": rows}
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print("Saved", out_path)

if __name__ == "__main__":
    main()
