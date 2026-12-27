"""Download selected public SXS v3.0 BBH simulations from CaltechDATA and save
compact merger-ringdown mode timeseries (.npz) in data/.

Downloads temporary raw HDF5 files into .tmp/PC-011971/sxs/, extracts the
inertial-frame (2,2), (3,2), (2,1), (3,3), (4,4) modes on [t_peak - 60 M_f,
t_peak + 160 M_f] (or end of waveform), verifies frame tilt angle, equatorial
symmetry, and late-time QNM frequency vs Leaver Kerr QNM, and deletes raw .h5.
"""

import json
import os
import subprocess
import numpy as np

from kerr_qnm import qnm_omega
from rpdmb_reader import load_sxs_rpdmb_modes

BASE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(BASE, ".."))
TMP_SXS = os.path.join(REPO, ".tmp", "PC-011971", "sxs")
DATA_DIR = os.path.join(BASE, "data")
MODES = ((2, 2), (3, 2), (2, 1), (3, 3), (4, 4))

# Simulations where we keep extra Lev levels for resolution convergence study
EXTRA_LEVS = {"0305", "1155", "2477", "0178", "1137", "0185"}


def download(url, dest):
    subprocess.check_call(["curl", "-fsSL", "--retry", "3", "--max-time", "90", url, "-o", dest])


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    # The supplied summary also serves as the record and filename manifest.
    # No external selected_catalog.json or working-tree layout is required.
    os.makedirs(TMP_SXS, exist_ok=True)
    with open(os.path.join(DATA_DIR, "catalog_summary.json")) as f:
        cat = json.load(f)
    summary = []

    for row in cat:
        sid = row["sid"]
        rid = row["rec_id"]
        sfiles = sorted(row["strain_files"], key=lambda s: int(s.split(":")[0].replace("Lev", "")) if ":" in s else 0)
        if sid in EXTRA_LEVS:
            keep = sfiles  # all Levs (except skip Lev-1/0 on 0305 if > 5 -> keep Lev2..6)
            if sid == "0305":
                keep = [f for f in sfiles if int(f.split(":")[0].replace("Lev", "")) >= 2]
        else:
            # Highest and second-highest Lev
            keep = sfiles[-2:] if len(sfiles) >= 2 else sfiles[-1:]

        Mf = float(row["Mf"])
        chif = float(row["chif"])
        om_220 = qnm_omega(2, 2, 0, chif)
        # Note h_{22}(t) ~ exp(-i * omega_220 * t / M_f)
        f_pred = om_220.real / Mf
        g_pred = -om_220.imag / Mf

        lev_info = []
        for sf in keep:
            lev_tag = sf.split(":")[0] if ":" in sf else "Lev1"
            out_npz = os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{lev_tag}.npz")
            raw_h5 = os.path.join(TMP_SXS, f"{sid}_{lev_tag}_Strain_N2.h5")
            if not os.path.exists(out_npz):
                url = f"https://data.caltech.edu/records/{rid}/files/{sf}"
                download(url, raw_h5)
                wf = load_sxs_rpdmb_modes(raw_h5, modes=MODES)
                os.remove(raw_h5)

                t = wf["t"]
                h22 = wf["modes"][(2, 2)]
                # Peak of |h_{22}(t)| using quadratic sub-sample refinement
                ip = int(np.argmax(np.abs(h22)))
                if 0 < ip < len(t) - 1:
                    y0, y1, y2 = np.abs(h22[ip - 1]), np.abs(h22[ip]), np.abs(h22[ip + 1])
                    # Quadratic on possibly nonuniform stencil
                    t0, t1, t2 = t[ip - 1] - t[ip], 0.0, t[ip + 1] - t[ip]
                    A = np.array([[t0**2, t0, 1.0], [0.0, 0.0, 1.0], [t2**2, t2, 1.0]])
                    ca, cb, _ = np.linalg.solve(A, np.array([y0, y1, y2]))
                    dt_pk = -cb / (2.0 * ca) if ca < 0 else 0.0
                    t_peak = float(t[ip] + dt_pk)
                else:
                    t_peak = float(t[ip])

                # Keep t in [t_peak - 60 M_f, t_peak + 160 M_f]
                mask = (t >= t_peak - 60.0 * Mf) & (t <= t_peak + 160.0 * Mf)
                t_rel_Mf = (t[mask] - t_peak) / Mf
                beta_rd = float(np.max(wf["beta"][mask]))
                save_dict = {
                    "t": t_rel_Mf,
                    "t_peak_code": np.array(t_peak),
                    "Mf": np.array(Mf),
                    "chif": np.array(chif),
                    "beta_rd_max": np.array(beta_rd),
                    "eq_sym_err_22": np.array(wf["eq_sym_err_22"]),
                }
                for (l, m) in MODES:
                    save_dict[f"h_{l}{m}"] = wf["modes"][(l, m)][mask]
                np.savez_compressed(out_npz, **save_dict)
            d = np.load(out_npz)
            t_r = d["t"]
            h22_r = d["h_22"]
            # Check ringdown frequency on [15, 45] M_f
            sl = (t_r >= 15.0) & (t_r <= 45.0)
            if np.sum(sl) >= 10:
                dlog = np.gradient(np.log(h22_r), t_r)
                om_meas = float(np.median(-dlog[sl].imag))
                ga_meas = float(np.median(-dlog[sl].real))
            else:
                om_meas, ga_meas = np.nan, np.nan
            lev_info.append({
                "lev": lev_tag,
                "n_pts": int(t_r.size),
                "t_min": float(t_r[0]),
                "t_max": float(t_r[-1]),
                "dt_med": float(np.median(np.diff(t_r))),
                "h22_peak": float(np.max(np.abs(h22_r))),
                "h22_end": float(np.abs(h22_r[-1])),
                "beta_rd_max": float(d["beta_rd_max"]),
                "eq_sym_err_22": float(d["eq_sym_err_22"]),
                "om_Mf_meas": om_meas,
                "om_Mf_kerr": float(om_220.real),
                "ga_Mf_meas": ga_meas,
                "ga_Mf_kerr": float(-om_220.imag),
            })

        # Compute resolution mismatch on [0, 100] M_f if >= 2 Levs
        nr_mm_0 = np.nan
        nr_mm_10 = np.nan
        if len(keep) >= 2:
            l_hi = keep[-1].split(":")[0]
            l_lo = keep[-2].split(":")[0]
            dh = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{l_hi}.npz"))
            dl = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{l_lo}.npz"))
            t_grid = np.arange(0.0, min(dh["t"][-1], dl["t"][-1], 100.0), 0.1)
            hh = np.interp(t_grid, dh["t"], dh["h_22"].real) + 1j * np.interp(t_grid, dh["t"], dh["h_22"].imag)
            hl = np.interp(t_grid, dl["t"], dl["h_22"].real) + 1j * np.interp(t_grid, dl["t"], dl["h_22"].imag)
            for t0, nm in [(0.0, "0"), (10.0, "10")]:
                m = t_grid >= t0
                ov = np.real(np.trapezoid(hh[m] * np.conj(hl[m]), t_grid[m]))
                nh = np.sqrt(np.real(np.trapezoid(np.abs(hh[m])**2, t_grid[m])))
                nl = np.sqrt(np.real(np.trapezoid(np.abs(hl[m])**2, t_grid[m])))
                mm = 1.0 - ov / (nh * nl)
                if nm == "0":
                    nr_mm_0 = float(mm)
                else:
                    nr_mm_10 = float(mm)

        top = lev_info[-1]
        print(f"SXS:{sid} ({top['lev']}) q={row['q']:5.2f} c1={row['chi1z']:+.2f} c2={row['chi2z']:+.2f} "
              f"ecc={str(row['ecc'])[:6]:>6} chif={chif:.4f} beta={top['beta_rd_max']:.1e} "
              f"om={top['om_Mf_meas']:.4f}/{top['om_Mf_kerr']:.4f} "
              f"ga={top['ga_Mf_meas']:.4f}/{top['ga_Mf_kerr']:.4f} "
              f"t_end={top['t_max']:.1f} |h_end|={top['h22_end']:.1e} NR_M(0)={nr_mm_0:.1e} NR_M(10)={nr_mm_10:.1e}")
        entry = dict(row)
        entry["levs"] = lev_info
        entry["nr_mismatch_t0"] = nr_mm_0
        entry["nr_mismatch_t10"] = nr_mm_10
        entry["hi_lev"] = keep[-1].split(":")[0]
        entry["lo_lev"] = keep[-2].split(":")[0] if len(keep) >= 2 else None
        summary.append(entry)

    json.dump(summary, open(os.path.join(DATA_DIR, "catalog_summary.json"), "w"), indent=2)
    print(f"\nSaved {len(summary)} simulations to {DATA_DIR}")


if __name__ == "__main__":
    main()
