#!/usr/bin/env python3
"""
Traceable vector extraction of Beer, Hendricks & Righi (2024, ACP 24:3217-3240)
Figure 7 (global means) and Figure 8 (64-latitude T42 Gaussian zonal profiles)
from the open-access Copernicus high-resolution vector PDFs:
  - https://acp.copernicus.org/articles/24/3217/2024/acp-24-3217-2024-f07-high-res.pdf
  - https://acp.copernicus.org/articles/24/3217/2024/acp-24-3217-2024-f08-high-res.pdf

Why vector extraction?
  In Fig. 8, Beer et al. plot each complete 64-latitude zonal curve in thin grey
  (all latitudes, including non-significant segments) and overplot statistically
  significant (>=95% confidence) segments in thick color. Pixel-based digitization
  of colored pixels alone omits non-significant latitudes (only 25-52% global area
  coverage at w = 1, 5, 10 cm/s) and biases band averages badly relative to Fig. 7.
  Extracting the exact Matplotlib vector paths from the published PDF recovers all
  64 T42 Gaussian latitudes to < 1e-4 deg and reproduces Fig. 7 global radiative
  forcing bars via Gaussian quadrature to <= 0.01 mW m^-2 (ERF_all) and <= 0.03 mW m^-2
  (SW_all, LW_all).

Writes data/beer2024_fig8_digitized.json with:
  - exact Fig. 7 global bar heights
  - exact Fig. 8 64-latitude profiles & >=95%-significance masks
  - Gaussian-area-weighted band tables:
      * bands_3:  SH (90-30S), TR (30S-30N), NH (30-90N)  [Beer et al. Fig. 2 bands]
      * bands_5:  SH_pol (90-60S), SH_mid (60-30S), TR (30S-30N), NH_mid (30-60N), NH_pol (60-90N)
      * bands_6:  SH_pol, SH_mid, TTL (15S-15N), TR_sub (15-30 deg), NH_mid, NH_pol
      * bands_3_sig95_zero: 3-band averages setting non-significant (<95%) latitudes to 0
  - legacy comparison tables from the initial submission (retained solely for auditability)
"""
import argparse, json, os, shutil, subprocess
import numpy as np

try:
    import pymupdf as fitz
except ImportError:
    import fitz

URL_F07 = "https://acp.copernicus.org/articles/24/3217/2024/acp-24-3217-2024-f07-high-res.pdf"
URL_F08 = "https://acp.copernicus.org/articles/24/3217/2024/acp-24-3217-2024-f08-high-res.pdf"

W_SPEEDS = [1, 5, 10, 20, 50]
PNAMES = ["ERF_all", "SW_all", "LW_all", "SW_clr", "LW_clr", "ICNC", "f_hom_rel", "H2O_IWC", "cld_frq"]
YLIMS7 = [(-400, 400), (-1000, 1000), (-1000, 1000), (-160, 160), (-160, 160), (-4, 4), (-100, 100), (-1, 1), (-20, 20)]
YLIMS8 = [(-2000, 2000), (-2000, 2000), (-2000, 2000), (-500, 500), (-500, 500), (-100, 100), (-100, 100), (-8, 8), (-100, 100)]
COLOR_MAP = {
    (0.90, 0.81, 0.26): 1,
    (0.92, 0.45, 0.03): 5,
    (0.68, 0.21, 0.43): 10,
    (0.24, 0.15, 0.65): 20,
    (0.00, 0.00, 0.00): 50,
}

# Initial submission's incomplete pixel-digitized significant-only table and hand-adjusted
# radiative_forcing.py table, preserved strictly for auditability and sensitivity comparison.
LEGACY_RASTER_SIG_ONLY = {
    "description": "Original pixel digitization of colored (>=95% sig.) Fig. 8 segments only; omits non-significant grey latitudes (cov = 0.29, 0.35, 0.57 at w=1,5,10 cm/s).",
    "ERF_all": {
        "SH": [-99.4, -54.7, -195.9, -537.5, -327.7],
        "TR": [-95.2, -30.0,  199.4,  118.7,   16.6],
        "NH": [-107.0, -112.0, -69.1, -474.6, -1076.8],
        "GL": [-99.2, -56.7,   33.2, -194.2, -343.4],
        "cov": [0.29, 0.35, 0.57, 0.69, 1.00],
    },
    "f_hom": {
        "SH": [0.085, 0.131, 0.147, 0.353, 0.721],
        "TR": [0.050, 0.023, 0.055, 0.333, 0.726],
        "NH": [0.043, 0.018, 0.019, 0.031, 0.331],
    },
}

LEGACY_RF_PY_V1 = {
    "description": "Original submission radiative_forcing.py hand-adjusted band table (superseded).",
    "ERF_all": {
        "SH": [-55.0, -25.0, -100.0, -538.0,  -328.0],
        "TR": [-15.0,  15.0,   45.0,  119.0,    17.0],
        "NH": [-82.0, -38.0, -110.0, -475.0, -1077.0],
    },
    "f_hom": {
        "SH": [0.020, 0.131, 0.147, 0.353, 0.721],
        "TR": [0.006, 0.023, 0.055, 0.333, 0.726],
        "NH": [0.004, 0.018, 0.019, 0.031, 0.331],
    },
}


def extract_fig7(pdf_path):
    doc = fitz.open(pdf_path)
    drawings = doc[0].get_drawings()
    axes = sorted(
        [d["rect"] for d in drawings
         if d.get("fill") and tuple(round(c, 3) for c in d["fill"]) == (1.0, 1.0, 1.0)
         and 100 < d["rect"].width < 400 and d["rect"].height > 80],
        key=lambda r: (round(r.y0 / 50), round(r.x0 / 50)),
    )
    assert len(axes) == 9, f"Expected 9 panels in Fig 7, found {len(axes)}"
    out = {}
    for ax, (ylo, yhi), pn in zip(axes, YLIMS7, PNAMES):
        bars = []
        for d in drawings:
            fill = d.get("fill")
            col = d.get("color")
            is_bar = (fill and tuple(round(c, 3) for c in fill) == (0.392, 0.584, 0.929)) or (
                col and tuple(round(c, 3) for c in col) == (0.392, 0.584, 0.929) and d["rect"].width > 5
            )
            if is_bar:
                r = d["rect"]
                if r.x0 >= ax.x0 and r.x1 <= ax.x1 and r.y0 >= ax.y0 - 2 and r.y1 <= ax.y1 + 2:
                    v0 = yhi - (r.y0 - ax.y0) / ax.height * (yhi - ylo)
                    v1 = yhi - (r.y1 - ax.y0) / ax.height * (yhi - ylo)
                    bars.append((r.x0, v0 if abs(v0) > abs(v1) else v1))
        bars.sort()
        dedup = []
        for x0, v in bars:
            if not dedup or abs(x0 - dedup[-1][0]) > 5:
                dedup.append((x0, v))
        assert len(dedup) == 5, f"Fig 7 {pn}: expected 5 bars, got {len(dedup)}"
        out[pn] = [round(float(v), 3) for _, v in dedup]
    out["f_hom"] = [round(1.0 + v / 100.0, 5) for v in out["f_hom_rel"]]
    return out


def extract_fig8(pdf_path, fig7):
    doc = fitz.open(pdf_path)
    drawings = doc[0].get_drawings()
    axes = sorted(
        [d["rect"] for d in drawings
         if d.get("fill") and tuple(round(c, 3) for c in d["fill"]) == (1.0, 1.0, 1.0)
         and 100 < d["rect"].width < 400 and d["rect"].height > 80],
        key=lambda r: (round(r.y0 / 50), round(r.x0 / 50)),
    )
    assert len(axes) == 9, f"Expected 9 panels in Fig 8, found {len(axes)}"
    ax0 = axes[0]
    ticks_x = sorted(set(
        round(d["rect"].x0, 4) for d in drawings
        if abs(d["rect"].y0 - ax0.y1) < 1.0 and 2.0 < d["rect"].height < 6.0
        and d["rect"].width < 1.0 and ax0.x0 - 1 <= d["rect"].x0 <= ax0.x1 + 1
    ))
    lat_ticks = np.array([-80, -60, -40, -20, 0, 20, 40, 60, 80], dtype=float)
    assert len(ticks_x) == 9, f"Expected 9 x-ticks, found {len(ticks_x)}"
    slope_x, intercept_x = np.polyfit(lat_ticks, ticks_x, 1)

    # T42 Gaussian 64-latitude grid (roots of Legendre polynomial P_64(sin lat) = 0)
    mu_g, gweights = np.polynomial.legendre.leggauss(64)
    glats = np.degrees(np.arcsin(mu_g))

    profiles = {}
    sig_masks = {}
    verification = {}
    max_lat_err = 0.0

    for pi, (ax, (ylo, yhi), pn) in enumerate(zip(axes, YLIMS8, PNAMES)):
        dx = ax.x0 - ax0.x0
        greys = []
        cols = {}
        for d in drawings:
            col = d.get("color")
            if col is None:
                continue
            ct = tuple(round(c, 2) for c in col)
            r = d["rect"]
            if (r.x0 >= ax.x0 - 2 and r.x1 <= ax.x1 + 2
                    and r.y0 >= ax.y0 - 40 and r.y1 <= min(ax.y1 + 40, 575.0)
                    and r.width > 15):
                yc = 0.5 * (r.y0 + r.y1)
                if abs(yc - 0.5 * (ax.y0 + ax.y1)) > 95:
                    continue
                is_grey = (ct == (0.5, 0.5, 0.5) and round(d.get("width") or 0, 2) == 0.5)
                is_col = (round(d.get("width") or 0, 2) == 2.0 and ct in COLOR_MAP)
                if not (is_grey or is_col):
                    continue
                arr = np.full(64, np.nan)
                for it in d["items"]:
                    if it[0] == "l":
                        for pt in (it[1], it[2]):
                            la = (pt.x - dx - intercept_x) / slope_x
                            va = yhi - (pt.y - ax.y0) / ax.height * (yhi - ylo)
                            j = int(np.argmin(np.abs(glats - la)))
                            dlat = abs(glats[j] - la)
                            if dlat < 0.05:
                                arr[j] = va
                                max_lat_err = max(max_lat_err, dlat)
                if is_grey:
                    greys.append(arr)
                else:
                    cols[COLOR_MAP[ct]] = arr

        assert len(greys) == 5 and len(cols) == 5, f"Panel {pn}: greys={len(greys)}, cols={len(cols)}"
        profiles[pn] = {}
        sig_masks[pn] = {}
        verification[pn] = {}
        for idx_w, w in enumerate(W_SPEEDS):
            ca = cols[w]
            best_g, best_e = None, 1e9
            for ga in greys:
                m = ~np.isnan(ca) & ~np.isnan(ga)
                if m.any():
                    e = float(np.max(np.abs(ca[m] - ga[m])))
                    if e < best_e:
                        best_e = e
                        best_g = ga
            assert best_e < 1e-2, f"Panel {pn} w={w}: grey-color mismatch {best_e}"
            # Note: in f_hom_rel at w=1, 3 equatorial latitudes (-4.2, -1.4, +1.4) are omitted
            # as collinear vertices along y = -100.00 in Matplotlib's path simplifier; fill only
            # those exact collinear -100.00 points if bounded by -100.00 on both sides.
            full = best_g.copy()
            if pn == "f_hom_rel" and w == 1:
                for k in range(1, 63):
                    if np.isnan(full[k]):
                        left = full[:k][~np.isnan(full[:k])]
                        right = full[k+1:][~np.isnan(full[k+1:])]
                        if len(left) and len(right) and abs(left[-1] + 100.0) < 0.05 and abs(right[0] + 100.0) < 0.05:
                            full[k] = -100.0
            profiles[pn][str(w)] = [None if np.isnan(x) else round(float(x), 4) for x in full]
            sig_masks[pn][str(w)] = [bool(not np.isnan(x)) for x in ca]

            m_all = ~np.isnan(full)
            gl = float(np.sum(gweights[m_all] * full[m_all]) / np.sum(gweights[m_all]))
            f7 = fig7[pn][idx_w]
            verification[pn][str(w)] = {
                "fig8_gauss_global": round(gl, 3),
                "fig7_global": f7,
                "diff_fig8_minus_fig7": round(gl - f7, 3),
                "max_color_grey_diff": round(best_e, 5),
                "min_zonal": round(float(np.nanmin(full)), 2),
                "max_zonal": round(float(np.nanmax(full)), 2),
                "sig95_area_frac": round(float(np.sum(gweights[~np.isnan(ca)]) / 2.0), 4),
            }

    # Strict radiative-forcing closure assertions
    for w in W_SPEEDS:
        assert abs(verification["ERF_all"][str(w)]["diff_fig8_minus_fig7"]) <= 0.02
        assert abs(verification["SW_all"][str(w)]["diff_fig8_minus_fig7"]) <= 0.04
        assert abs(verification["LW_all"][str(w)]["diff_fig8_minus_fig7"]) <= 0.04

    def band_avg(pn, masks, zero_nonsig=False):
        res = {b: [] for b in masks}
        for w in W_SPEEDS:
            arr = np.array([np.nan if v is None else v for v in profiles[pn][str(w)]], dtype=float)
            sm = np.array(sig_masks[pn][str(w)], dtype=bool)
            for b, m in masks.items():
                if zero_nonsig:
                    v = np.where(sm & ~np.isnan(arr), arr, 0.0)
                    res[b].append(round(float(np.sum(gweights[m] * v[m]) / np.sum(gweights[m])), 3))
                else:
                    m2 = m & ~np.isnan(arr)
                    res[b].append(round(float(np.sum(gweights[m2] * arr[m2]) / np.sum(gweights[m2])), 3))
        return res

    masks_3 = {"SH": (glats < -30.0), "TR": (np.abs(glats) <= 30.0), "NH": (glats > 30.0)}
    masks_5 = {
        "SH_pol": (glats < -60.0),
        "SH_mid": (glats >= -60.0) & (glats < -30.0),
        "TR":     (np.abs(glats) <= 30.0),
        "NH_mid": (glats > 30.0) & (glats <= 60.0),
        "NH_pol": (glats > 60.0),
    }
    masks_6 = {
        "SH_pol": (glats < -60.0),
        "SH_mid": (glats >= -60.0) & (glats < -30.0),
        "TTL":    (np.abs(glats) <= 15.0),
        "TR_sub": (np.abs(glats) > 15.0) & (np.abs(glats) <= 30.0),
        "NH_mid": (glats > 30.0) & (glats <= 60.0),
        "NH_pol": (glats > 60.0),
    }

    def to_fhom(rel_dict):
        return {b: [round(max(0.0, 1.0 + v / 100.0), 5) for v in vals] for b, vals in rel_dict.items()}

    def band_cov(pn, masks):
        out_c = {b: [] for b in masks}
        for w in W_SPEEDS:
            sm = np.array(sig_masks[pn][str(w)], dtype=bool)
            for b, m in masks.items():
                out_c[b].append(round(float(np.sum(gweights[m & sm]) / np.sum(gweights[m])), 4))
        return out_c

    def band_areas(masks):
        return {b: round(float(np.sum(gweights[m]) / 2.0), 5) for b, m in masks.items()}

    bands_3 = {
        "definition": "Beer et al. (2024) Fig. 2 regional bands: SH (90-30S), TR (30S-30N), NH (30-90N)",
        "gauss_area_frac": band_areas(masks_3),
        "ERF_all": band_avg("ERF_all", masks_3),
        "SW_all": band_avg("SW_all", masks_3),
        "LW_all": band_avg("LW_all", masks_3),
        "f_hom_rel": band_avg("f_hom_rel", masks_3),
        "f_hom": to_fhom(band_avg("f_hom_rel", masks_3)),
        "ERF_all_sig95_zero": band_avg("ERF_all", masks_3, zero_nonsig=True),
        "ERF_all_sig95_cov": band_cov("ERF_all", masks_3),
    }
    # Verify exact SW + LW == ERF in every 3-band entry
    for b in ("SH", "TR", "NH"):
        for i in range(5):
            assert abs((bands_3["SW_all"][b][i] + bands_3["LW_all"][b][i]) - bands_3["ERF_all"][b][i]) <= 0.05

    bands_5 = {
        "definition": "5-band split separating polar (60-90) from midlatitudes (30-60)",
        "gauss_area_frac": band_areas(masks_5),
        "ERF_all": band_avg("ERF_all", masks_5),
        "f_hom_rel": band_avg("f_hom_rel", masks_5),
        "f_hom": to_fhom(band_avg("f_hom_rel", masks_5)),
    }
    bands_6 = {
        "definition": "6-band split separating equatorial TTL (|lat|<=15), subtropics (15-30), midlatitudes (30-60), and polar (60-90)",
        "gauss_area_frac": band_areas(masks_6),
        "ERF_all": band_avg("ERF_all", masks_6),
        "f_hom_rel": band_avg("f_hom_rel", masks_6),
        "f_hom": to_fhom(band_avg("f_hom_rel", masks_6)),
    }

    # Build clean output dict
    return {
        "source": {
            "paper": "Beer, Hendricks & Righi (2024), Atmos. Chem. Phys. 24, 3217-3240",
            "doi": "10.5194/acp-24-3217-2024",
            "fig7_pdf": URL_F07,
            "fig8_pdf": URL_F08,
            "method": "Exact vector-path extraction from Copernicus high-resolution PDFs via PyMuPDF onto the EMAC T42 64-latitude Gaussian grid, integrated with Legendre-Gauss quadrature weights.",
            "max_latitude_match_err_deg": round(float(max_lat_err), 6),
        },
        "w_cms": W_SPEEDS,
        "fig7_global": fig7,
        "bands_3": bands_3,
        "bands_5": bands_5,
        "bands_6": bands_6,
        "verification": verification,
        "fig8_latitudes_deg": [round(float(x), 5) for x in glats],
        "fig8_gauss_weights": [round(float(w), 8) for w in gweights],
        "fig8_profiles": {k: profiles[k] for k in ("ERF_all", "SW_all", "LW_all", "f_hom_rel")},
        "fig8_sig95_masks": {k: sig_masks[k] for k in ("ERF_all", "f_hom_rel")},
        "legacy_raster_sig_only": LEGACY_RASTER_SIG_ONLY,
        "legacy_rf_py_v1": LEGACY_RF_PY_V1,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--f07", default="beer2024_f07.pdf")
    ap.add_argument("--f08", default="beer2024_f08.pdf")
    ap.add_argument("--fetch", action="store_true", help="Download open-access ACP PDFs if missing")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "beer2024_fig8_digitized.json"))
    args = ap.parse_args()

    if args.fetch:
        curl = shutil.which("curl")
        if not curl:
            raise RuntimeError("curl not found; please download the open-access Copernicus PDFs manually.")
        for url, path in [(URL_F07, args.f07), (URL_F08, args.f08)]:
            if not os.path.exists(path):
                os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
                subprocess.run([curl, "-fsSL", url, "-o", path], check=True)

    fig7 = extract_fig7(args.f07)
    data = extract_fig8(args.f08, fig7)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Wrote verified Beer (2024) vector dataset -> {args.out}")
    print("3-band ERF_all [mW m^-2] & f_hom:")
    for b in ("SH", "TR", "NH"):
        print(f"  {b}: ERF={data['bands_3']['ERF_all'][b]}  f_hom={data['bands_3']['f_hom'][b]}")
    print("Global closure Fig8(Gauss) vs Fig7 (ERF_all):",
          {str(w): data["verification"]["ERF_all"][str(w)]["diff_fig8_minus_fig7"] for w in W_SPEEDS})


if __name__ == "__main__":
    main()
