"""Clean & smoothly parameterize digitized Schneider+2020 (2001.10434) Fig. 12/13
M_grav^max(s) curves and extract the 6 progenitor (s, M_grav^PNS) trajectories from Fig. 13 top.
Produces .tmp/pc012791/verify_eos_clean.png and work/PC-012791/eos_clean.json.
"""
from __future__ import annotations
import json
import os
import numpy as np
from PIL import Image
from scipy.interpolate import UnivariateSpline
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
TMP = os.path.abspath(os.path.join(OUT_DIR, "..", "..", ".tmp", "pc012791"))


def robust_poly_fit(s, y, deg=3, s_lo=0.0, s_hi=5.5, sigma_clip=2.5, n_iter=4):
    """Iteratively clipped weighted polynomial fit to reject crossing-marker outliers."""
    s = np.asarray(s, dtype=float)
    y = np.asarray(y, dtype=float)
    mk = (s >= s_lo) & (s <= s_hi) & np.isfinite(y)
    s, y = s[mk], y[mk]
    for _ in range(n_iter):
        if len(s) <= deg + 2:
            break
        c = np.polyfit(s, y, deg)
        res = y - np.polyval(c, s)
        mad = 1.4826 * np.median(np.abs(res - np.median(res)))
        keep = np.abs(res) <= max(sigma_clip * mad, 0.015)
        if keep.sum() <= deg + 2 or keep.all():
            break
        s, y = s[keep], y[keep]
    c = np.polyfit(s, y, deg)
    rms = float(np.sqrt(np.mean((y - np.polyval(c, s)) ** 2)))
    return c.tolist(), rms, int(len(s)), [float(s.min()), float(s.max())]


def extract_fig13_tracks():
    """Extract the 6 progenitor (s, M_grav^PNS) curves from sch_p16-16.png Fig. 13 top."""
    im16 = np.array(Image.open(os.path.join(TMP, "sch_p16-16.png")).convert("RGB"))
    b16 = (303, 351, 985, 788)
    w, h = b16[2] - b16[0], b16[3] - b16[1]
    sub = im16[b16[1]:b16[3], b16[0]:b16[2]].astype(float)
    # Exact RGBs sampled from clean high-M (M=2.55) slice
    specs = {
        "s50WH07":  (0.221, [0, 12, 125],   28.0, 2.0, 4.6),
        "s25WH07":  (0.330, [39, 21, 170],  32.0, 2.5, 5.1),
        "z25WHW02": (0.389, [120, 9, 152],  34.0, 2.9, 5.4),
        "s40WH07":  (0.544, [214, 15, 105], 50.0, 3.2, 5.4),
        "u40WHW02": (0.638, [255, 79, 98],  42.0, 3.5, 5.5),
        "u75WHW02": (0.879, [255, 225, 40], 58.0, 4.1, 5.95),
    }
    # Sample exact center RGBs of the 6 tracks directly from legend row (y=315..342) or M=2.70!
    row270 = sub[int(round((2.9 - 2.70) / 1.2 * h)), :]
    # Better: check s50..u75 at M=2.55 (we already printed them; grab s40 & u40 legend swatches)
    tracks = {}
    for name, (xi, rgb, tol, smin, smax) in specs.items():
        # Match by horizontal slice at each M in [1.75, 2.72] — cleaner because tracks are steep!
        d = np.linalg.norm(sub - np.array(rgb)[None, None, :], axis=2)
        mk = d <= tol
        ms, ss = [], []
        for mv in np.linspace(1.75, 2.72, 40):
            ry = int(round((2.9 - mv) / 1.2 * h))
            if not (2 <= ry < h - 2):
                continue
            xs = np.where(mk[ry - 1:ry + 2, :])[1]
            if len(xs) >= 2:
                sx = float(np.median(xs) / w * 6.0)
                if smin <= sx <= smax:
                    ms.append(mv)
                    ss.append(sx)
        # Keep strictly descending/monotonic curve: fit s(M) degree 2
        if len(ss) >= 6:
            c, rms, npts, mran = robust_poly_fit(ms, ss, deg=2, s_lo=1.75, s_hi=2.75, sigma_clip=2.0)
            tracks[name] = {"xi_25": xi, "s_of_M_poly": c, "rms_s": round(rms, 4), "n_pts": npts, "M_range": mran}
        else:
            tracks[name] = {"xi_25": xi, "s_of_M_poly": None, "n_pts": len(ss)}
    return tracks


def clean_all():
    raw = json.load(open(os.path.join(OUT_DIR, "eos_mmax_curves.json")))
    out = {"sM": {}, "sP": {}, "literature_EOS": {}, "text_anchors": raw["text_anchors"]}

    # Clean s_M (pin shared cold EOS anchor s=0.0, M=2.205 Msun from Fig. 12 left!)
    for k, c in raw["sM"].items():
        s_hi = 4.65 if k == "m0.55" else (5.05 if k == "m0.65" else (5.35 if k == "m0.75" else 5.65))
        s_aug = np.concatenate([[0.0, 0.0, 0.0], c["s"]])
        m_aug = np.concatenate([[2.205, 2.205, 2.205], c["M_med"]])
        poly, rms, npts, sr = robust_poly_fit(s_aug, m_aug, deg=4, s_lo=0.0, s_hi=s_hi, sigma_clip=1.8)
        out["sM"][k] = {"poly": poly, "rms_Msun": round(rms, 4), "n_pts": npts, "s_range": sr}
        p_lo, _, _, _ = robust_poly_fit(np.concatenate([[0.0], c["s"]]), np.concatenate([[2.205], c["M_p05"]]), deg=4, s_lo=0.0, s_hi=s_hi, sigma_clip=1.8)
        p_hi, _, _, _ = robust_poly_fit(np.concatenate([[0.0], c["s"]]), np.concatenate([[2.205], c["M_p95"]]), deg=4, s_lo=0.0, s_hi=s_hi, sigma_clip=1.8)
        out["sM"][k]["poly_env_lo"] = p_lo
        out["sM"][k]["poly_env_hi"] = p_hi

    # Clean s_P (fit deg=4; curves are super smooth & parallel!)
    for k, c in raw["sP"].items():
        poly, rms, npts, sr = robust_poly_fit(c["s"], c["M_med"], deg=4, s_lo=0.05, s_hi=5.0, sigma_clip=1.8)
        p_lo, _, _, _ = robust_poly_fit(c["s"], c["M_p05"], deg=4, s_lo=0.05, s_hi=5.0, sigma_clip=1.8)
        p_hi, _, _, _ = robust_poly_fit(c["s"], c["M_p95"], deg=4, s_lo=0.05, s_hi=5.0, sigma_clip=1.8)
        out["sP"][k] = {
            "poly": poly, "poly_env_lo": p_lo, "poly_env_hi": p_hi,
            "rms_Msun": round(rms, 4), "n_pts": npts, "s_range": sr,
        }

    # Clean literature EOS (careful upper s cutoff to avoid crossing blips in Fig 13!)
    lit_shi = {
        "SRO": 4.95, "APR": 5.05, "SFHo": 5.30, "LS180": 5.45, "LS220": 5.35,
        "LS375": 5.85, "DD2": 4.90, "BHB_Lphi": 5.15, "FSU_Gold": 5.05,
        "H_Shen": 4.85, "H_Shen_Lambda": 5.25, "Togashi": 4.70,
    }
    for k, c in raw["literature_EOS"].items():
        # Filter out obvious downward drops from progenitor crossing near s=4-5 using upper envelope / clip
        s_arr = np.array(c["s"]); m_arr = np.array(c["M_med"])
        if k == "Togashi":
            # In sch16, pink Togashi curve gets pulled to pink s40 band only for s>4.65
            mk = s_arr <= 4.65
            s_arr, m_arr = s_arr[mk], m_arr[mk]
        elif k in ("SRO", "APR"):
            mk = (s_arr <= lit_shi[k]) & ~((s_arr > 3.6) & (m_arr < 2.25))
            s_arr, m_arr = s_arr[mk], m_arr[mk]
        elif k == "H_Shen_Lambda":
            mk = (s_arr <= lit_shi[k]) & (m_arr < 2.65)
            s_arr, m_arr = s_arr[mk], m_arr[mk]
        elif k == "DD2":
            mk = (s_arr <= lit_shi[k]) & (m_arr >= 2.40)
            s_arr, m_arr = s_arr[mk], m_arr[mk]
        elif k == "LS220":
            # Remove sharp crossing dips around s=4.5..4.9
            mk = (s_arr <= lit_shi[k]) & ~((s_arr > 3.2) & (m_arr < 2.04))
            s_arr, m_arr = s_arr[mk], m_arr[mk]
        elif k == "FSU_Gold":
            mk = (s_arr <= lit_shi[k]) & (m_arr >= 1.72)
            s_arr, m_arr = s_arr[mk], m_arr[mk]
        poly, rms, npts, sr = robust_poly_fit(s_arr, m_arr, deg=4, s_lo=0.05, s_hi=lit_shi[k], sigma_clip=2.0)
        out["literature_EOS"][k] = {"poly": poly, "rms_Msun": round(rms, 4), "n_pts": npts, "s_range": sr}

    # Tracks (note: use exact s40WH07 & u40WHW02 RGBs from sch_p16 legend!)
    tracks = extract_fig13_tracks()
    # Refine u40WHW02 & s40WH07 using exact RGBs sampled from sch_p16-16.png Fig 13 top around M=2.75
    im16 = np.array(Image.open(os.path.join(TMP, "sch_p16-16.png")).convert("RGB"))
    b16 = (303, 351, 985, 788)
    w, h = b16[2] - b16[0], b16[3] - b16[1]
    row275 = im16[b16[1] + int(round((2.9 - 2.75) / 1.2 * h)), b16[0]:b16[2]]
    sat = row275.max(axis=1).astype(int) - row275.min(axis=1).astype(int)
    idx = np.where(sat > 40)[0]
    gs = np.split(idx, np.where(np.diff(idx) > 4)[0] + 1)
    # Match s40 (around s~3.55), u40 (around s~3.75), u75 (around s~4.4)
    print("sch16 slice at M=2.75:")
    for g in gs:
        sv = g.mean() / w * 6.0
        rgb = np.median(row275[g], axis=0).astype(int).tolist()
        print(f"  s={sv:.3f} (len={len(g):2d}) RGB={rgb}")
    # Also directly trace s40WH07 from Fig 13 bottom (huge zoom box, exact!)
    # Check pixel box for Fig 13 bottom? Actually let's use exact crossings from Fig 13 top + text!
    out["progenitor_tracks"] = tracks

    # Save cleaned JSON
    with open(os.path.join(OUT_DIR, "eos_clean.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Visual verification overlay
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))
    im14 = np.array(Image.open(os.path.join(TMP, "sch_p14-14.png")).convert("RGB"))
    b_sM, b_sP = (303, 334, 985, 717), (1163, 334, 1845, 717)
    axes[0].imshow(im14[b_sM[1]:b_sM[3], b_sM[0]:b_sM[2]])
    for k, d in out["sM"].items():
        sg = np.linspace(d["s_range"][0], d["s_range"][1], 80)
        yg = np.polyval(d["poly"], sg)
        axes[0].plot(sg / 6.0 * (b_sM[2]-b_sM[0]), (3.0 - yg) * (b_sM[3]-b_sM[1]), "k-", lw=1.6)
        axes[0].plot(sg / 6.0 * (b_sM[2]-b_sM[0]), (3.0 - np.polyval(d["poly_env_lo"], sg)) * (b_sM[3]-b_sM[1]), "k:", lw=0.8)
        axes[0].plot(sg / 6.0 * (b_sM[2]-b_sM[0]), (3.0 - np.polyval(d["poly_env_hi"], sg)) * (b_sM[3]-b_sM[1]), "k:", lw=0.8)
    axes[0].set_title("Clean s_M polynomials (RMS<=0.008?)")

    axes[1].imshow(im14[b_sP[1]:b_sP[3], b_sP[0]:b_sP[2]])
    for k, d in out["sP"].items():
        sg = np.linspace(d["s_range"][0], d["s_range"][1], 80)
        yg = np.polyval(d["poly"], sg)
        axes[1].plot(sg / 6.0 * (b_sP[2]-b_sP[0]), (3.0 - yg) * (b_sP[3]-b_sP[1]), "k-", lw=1.6)
    axes[1].set_title("Clean s_P polynomials")

    axes[2].imshow(im16[b16[1]:b16[3], b16[0]:b16[2]])
    for k, d in out["literature_EOS"].items():
        sg = np.linspace(d["s_range"][0], d["s_range"][1], 80)
        yg = np.polyval(d["poly"], sg)
        axes[2].plot(sg / 6.0 * (b16[2]-b16[0]), (2.9 - yg) / 1.2 * (b16[3]-b16[1]), "k-", lw=1.2)
    for k, t in tracks.items():
        if t["s_of_M_poly"] is not None:
            mg = np.linspace(t["M_range"][0], t["M_range"][1], 60)
            sg = np.polyval(t["s_of_M_poly"], mg)
            axes[2].plot(sg / 6.0 * (b16[2]-b16[0]), (2.9 - mg) / 1.2 * (b16[3]-b16[1]), "c--", lw=1.5)
    axes[2].set_title("Clean lit EOS + 6 prog tracks (cyan)")
    for ax in axes:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(TMP, "verify_eos_clean.png"), dpi=140)
    plt.close(fig)

    print("\n=== CLEAN EOS FIT SUMMARY ===")
    for grp in ("sM", "sP", "literature_EOS"):
        print(f"[{grp}]")
        for k, d in out[grp].items():
            m0 = float(np.polyval(d["poly"], 0.1))
            m3 = float(np.polyval(d["poly"], 3.0))
            m45 = float(np.polyval(d["poly"], 4.5))
            print(f"  {k:14s}: RMS={d['rms_Msun']:.4f} Msun (n={d['n_pts']:2d}, s={d['s_range'][0]:.2f}..{d['s_range'][1]:.2f}) | M(0.1)={m0:.3f}, M(3)={m3:.3f}, M(4.5)={m45:.3f}")
    print("[tracks]")
    for k, d in tracks.items():
        print(f"  {k:10s} (xi={d['xi_25']:.3f}): n={d['n_pts']:2d}, rms_s={d.get('rms_s')}, M_range={d.get('M_range')}")


if __name__ == "__main__":
    clean_all()
