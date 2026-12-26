#!/usr/bin/env python3
"""CCE diagnostics for the six catalog cases. Use --rebuild after download_data.py --cce.

Differences between resolutions or worldtubes are sensitivities. We do
not model a probability distribution or assign a limit to a component.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from analyze_tails import DATA_CCE, align_remnant_frame, rms_window
from download_data import cce_files
from qnm_tools import apply_rational_filter, kerr_qnm_freq
from rpdmb_reader import load_rpdmb

HERE = Path(__file__).resolve().parent


def load_cce_ell2_fast(h5_path: Path) -> dict:
    """Read the quadrupole without unshuffling the higher modes."""
    # RPXMB stores ell=0 and ell=1 placeholders in this catalog.
    return load_rpdmb(h5_path, from_ell=2, through_ell=2)


def analyze_cce_fast(case_dir: Path):
    lev_dirs = sorted([d for d in case_dir.iterdir() if d.is_dir() and d.name.startswith("Lev")], key=lambda p: int(p.name[3:]))
    if [d.name for d in lev_dirs] != ["Lev4", "Lev5"]:
        raise ValueError("Expected Lev4 and Lev5")
    l_hi = lev_dirs[-1]
    meta = json.loads((l_hi / "metadata.json").read_text())
    Mf = float(meta.get("remnant_mass", 1.0))
    chi_f = np.array(meta.get("remnant_dimensionless_spin", [0.0, 0.0, 0.0]), dtype=np.float64)
    v_f = np.array(meta.get("remnant_velocity", [0.0, 0.0, 0.0]), dtype=np.float64)
    chi_fm = float(np.linalg.norm(chi_f))
    v_mag = float(np.linalg.norm(v_f))

    news_files = sorted((l_hi / "bondi_cce").glob("r2News_BondiCce_R*.h5"))
    rmax_file = news_files[-1]
    rmax_tag = rmax_file.stem.split("_")[-1]
    rprev_file = news_files[-2] if len(news_files) >= 2 else None

    w_hi = load_cce_ell2_fast(rmax_file)
    data_hi, _ = align_remnant_frame(w_hi, meta, is_headon=False)
    t_hi = w_hi["t"]
    # Native Bondi news. Check against the strain derivative below.
    nrm_hi = np.sqrt(np.sum(np.abs(data_hi) ** 2, axis=1))
    t_ch = float(meta.get("common_horizon_time", t_hi[0] + 50.0))
    mk = (t_hi > max(t_hi[0] + 100.0, t_ch - 60.0)) & (t_hi < t_ch + 80.0)
    ic = np.where(mk)[0]
    ipk = ic[int(np.argmax(nrm_hi[ic]))] if len(ic) else int(np.argmax(nrm_hi))
    t_pk = float(t_hi[ipk])
    N_pk = float(nrm_hi[ipk])
    u_hi = (t_hi - t_pk) / Mf
    u_end = float(u_hi[-1])

    # Align the lower level at its own peak. Retain the top-level time origin for both radii.
    news_lo = None
    if len(lev_dirs) >= 2:
        lf_lo = lev_dirs[-2] / "bondi_cce" / rmax_file.name
        if lf_lo.exists():
            wl = load_cce_ell2_fast(lf_lo)
            dl, _ = align_remnant_frame(wl, meta, is_headon=False)
            nrm_l = np.sqrt(np.sum(np.abs(dl) ** 2, axis=1))
            mk_l = (wl["t"] > max(wl["t"][0] + 100.0, t_ch - 60.0)) & (wl["t"] < t_ch + 80.0)
            ic_l = np.where(mk_l)[0]
            ipk_l = ic_l[int(np.argmax(nrm_l[ic_l]))] if len(ic_l) else int(np.argmax(nrm_l))
            news_lo = ((wl["t"] - wl["t"][ipk_l]) / Mf, dl)

    news_rprev = None
    if rprev_file is not None:
        wr = load_cce_ell2_fast(rprev_file)
        dr, _ = align_remnant_frame(wr, meta, is_headon=False)
        news_rprev = ((wr["t"] - t_pk) / Mf, dr)

    # End-of-series strain offset and sign-insensitive derivative consistency.
    st_file = l_hi / "bondi_cce" / f"rhOverM_BondiCce_{rmax_tag}.h5"
    h20_mem = None
    dh_err = None
    if st_file.exists():
        ws = load_cce_ell2_fast(st_file)
        ds, _ = align_remnant_frame(ws, meta, is_headon=False)
        h20_mem = float(np.mean(np.abs(ds[-100:, 2])))
        m_c = (ws["t"] > t_pk - 50.0) & (ws["t"] < t_pk + 50.0)
        if np.sum(m_c) > 20:
            ts = ws["t"][m_c]
            dh22 = CubicSpline(ts, ds[m_c, 4].real).derivative(1)(ts) + 1j * CubicSpline(ts, ds[m_c, 4].imag).derivative(1)(ts)
            ni = np.interp(ts, t_hi, data_hi[:, 4].real) + 1j * np.interp(ts, t_hi, data_hi[:, 4].imag)
            ep = float(np.linalg.norm(dh22 - ni) / np.linalg.norm(ni))
            em = float(np.linalg.norm(dh22 + ni) / np.linalg.norm(ni))
            dh_err = min(ep, em)

    rows = []
    for uc in [50, 80, 100, 120, 140]:
        if uc > u_end - 3.0:
            continue
        r = {"u_Mf": uc}
        for mlab, midx in (("20", 2), ("22", 4)):
            sig = rms_window(u_hi, data_hi[:, midx], uc, 2.5)
            r[f"N{mlab}"] = sig
            r[f"N{mlab}_over_Npk"] = sig / N_pk
            if news_lo is not None:
                ul, nl = news_lo
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and ul[0] <= uc-2.5 and ul[-1] >= uc + 2.5:
                    nli = np.interp(u_hi[m_w], ul, nl[:, midx].real) + 1j * np.interp(u_hi[m_w], ul, nl[:, midx].imag)
                    r[f"dL{mlab}_amp"] = float(np.sqrt(np.mean((np.abs(data_hi[m_w, midx]) - np.abs(nli)) ** 2)))
            if news_rprev is not None:
                ur, nr = news_rprev
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and ur[0] <= uc-2.5 and ur[-1] >= uc + 2.5:
                    nri = np.interp(u_hi[m_w], ur, nr[:, midx].real) + 1j * np.interp(u_hi[m_w], ur, nr[:, midx].imag)
                    r[f"dR{mlab}_amp"] = float(np.sqrt(np.mean((np.abs(data_hi[m_w, midx]) - np.abs(nri)) ** 2)))
        rows.append(r)

    u_uni = np.arange(10.0, u_end - 1.0, 0.2)
    m_pm = (u_hi >= 0.0) & (u_hi <= u_end)
    n20_u = CubicSpline(u_hi[m_pm], data_hi[m_pm, 2].real)(u_uni) + 1j * CubicSpline(u_hi[m_pm], data_hi[m_pm, 2].imag)(u_uni)
    n22_u = CubicSpline(u_hi[m_pm], data_hi[m_pm, 4].real)(u_uni) + 1j * CubicSpline(u_hi[m_pm], data_hi[m_pm, 4].imag)(u_uni)
    w200, w201 = kerr_qnm_freq(2, 0, 0, chi_fm), kerr_qnm_freq(2, 0, 1, chi_fm)
    w220, w221 = kerr_qnm_freq(2, 2, 0, chi_fm), kerr_qnm_freq(2, 2, 1, chi_fm)
    u_f20, z_f20, _ = apply_rational_filter(u_uni, n20_u, [w200, -np.conj(w200), w201, -np.conj(w201), w220, -np.conj(w220)], True)
    u_f22, z_f22, _ = apply_rational_filter(u_uni, n22_u, [w220, -np.conj(w220), w221, -np.conj(w221)], True)
    filt = {}
    for uc in [60, 80, 100, 120]:
        if uc < u_f20[-1] - 4.0:
            filt[str(uc)] = {
                "z20_over_Npk": rms_window(u_f20, z_f20, uc, 2.5) / N_pk,
                "z22_over_Npk": rms_window(u_f22, z_f22, uc, 2.5) / N_pk,
            }

    return {
        "name": case_dir.name,
        "levs": [d.name for d in lev_dirs],
        "rmax": rmax_tag,
        "rprev": rprev_file.stem.split("_")[-1] if rprev_file else None,
        "Mf": round(Mf, 6),
        "chi_f_mag": round(chi_fm, 5),
        "v_f_mag": v_mag,
        "u_end_Mf": round(u_end, 2),
        "N_pk": N_pk,
        "h20_memory_offset": h20_mem,
        "dh_vs_news_rel_err": dh_err,
        "checkpoints": rows,
        "filt_summary": filt,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--rebuild", action="store_true", help="use pinned HDF5 files instead of saved JSON")
    args = cli.parse_args()
    outfile = HERE / "results_cce.json"
    if args.rebuild:
        results = {}
        for case, info in json.loads((HERE / "cce_catalog.json").read_text()).items():
            print("Reading", case, flush=True)
            cce_files(case, info, False)
            results[case] = analyze_cce_fast(DATA_CCE / case)
        outfile.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    else:
        results = json.loads(outfile.read_text())
    print("Case, epoch, N20/Npk, change with level/Npk, change with radius/Npk, N22/Npk")
    for case, rc in results.items():
        epochs = {row["u_Mf"]: row for row in rc["checkpoints"]}
        epoch = 140 if "q1" in case else 120
        row = epochs[epoch]
        print(case, epoch, *(f"{x:.5e}" for x in
              (row["N20_over_Npk"], row["dL20_amp"] / rc["N_pk"],
               row["dR20_amp"] / rc["N_pk"], row["N22_over_Npk"])))


if __name__ == "__main__":
    main()
