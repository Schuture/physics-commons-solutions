#!/usr/bin/env python3
"""
Deterministic round-trip verification of raw-annual CNRM-ESM2-2 CSV ingestion
in analyze_tipmip_zec.py across wide, leading-NaN-aligned, semicolon/Celsius,
whitespace/anomaly, and tidy/long CSV layouts, plus full CLI end-to-end test.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -W default test_cnrm_csv_ingestion.py
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_tipmip_zec as mod


def write_wide_csv(path, tp, tr, t2, t4, delim=",", offset_branches=False, b2=0, b4=0,
                   shift=0.0, header_names=("year", "esm-piControl", "esm-up2p0", "esm-up2p0-gwl2p0", "esm-up2p0-gwl4p0"),
                   comment=None, include_pi=True, na_tok=""):
    cols = []
    if include_pi and tp is not None:
        cols.append((header_names[1], tp + shift, 0))
    cols.append((header_names[2], tr + shift, 0))
    cols.append((header_names[3], t2 + shift, b2 if offset_branches else 0))
    cols.append((header_names[4], t4 + shift, b4 if offset_branches else 0))
    nrows = max(off + len(arr) for _, arr, off in cols)
    with open(path, "w", encoding="utf-8") as fp:
        if comment:
            fp.write(f"# {comment}\n")
        fp.write(delim.join([header_names[0]] + [c[0] for c in cols]) + "\n")
        for i in range(nrows):
            cells = [str(i)]
            for _, arr, off in cols:
                j = i - off
                if 0 <= j < len(arr):
                    cells.append(f"{arr[j]:.12f}")
                else:
                    cells.append(na_tok)
            fp.write(delim.join(cells) + "\n")


def write_tidy_csv(path, tp, tr, t2, t4, b2_yr_off=0, b4_yr_off=0):
    with open(path, "w", encoding="utf-8") as fp:
        fp.write("experiment,year,GMSAT\n")
        for name, arr, y0 in [("piControl", tp, 0), ("rampup", tr, 1850), ("gwl2p0", t2, 1850 + b2_yr_off), ("gwl4p0", t4, 1850 + b4_yr_off)]:
            for i, v in enumerate(arr):
                fp.write(f"{name},{y0 + i},{v:.12f}\n")


def write_transposed_csv(path, tp, tr, t2, t4, b2=0, b4=0):
    nmax = max(len(tp), len(tr), b2 + len(t2), b4 + len(t4))
    with open(path, "w", encoding="utf-8") as fp:
        fp.write(",".join(["experiment"] + [str(i) for i in range(nmax)]) + "\n")
        for name, arr, off in [("esm-piControl", tp, 0), ("esm-up2p0", tr, 0), ("esm-up2p0-gwl2p0", t2, b2), ("esm-up2p0-gwl4p0", t4, b4)]:
            cells = [name] + [f"{arr[i - off]:.12f}" if (0 <= i - off < len(arr)) else "" for i in range(nmax)]
            fp.write(",".join(cells) + "\n")


def write_paired_time_csv(path, tp, tr, t2, t4, b2=0, b4=0, iso_dates=False, preamble=False):
    cols = [
        ("date_pi" if iso_dates else "year_pi", np.arange(1850, 1850 + len(tp), dtype=float), "piControl", tp),
        ("date_ramp" if iso_dates else "year_ramp", np.arange(1850, 1850 + len(tr), dtype=float), "esm-up2p0", tr),
        ("date_2C" if iso_dates else "year_2C", np.arange(1850 + b2, 1850 + b2 + len(t2), dtype=float), "GMSAT_2.0C", t2),
        ("date_4C" if iso_dates else "year_4C", np.arange(1850 + b4, 1850 + b4 + len(t4), dtype=float), "GMSAT_4.0C", t4),
    ]
    nmax = max(len(c[3]) for c in cols)
    with open(path, "w", encoding="utf-8") as fp:
        if preamble:
            fp.write("model,CNRM-ESM2-2\n")
            fp.write("dataset,TipESM_sampledata\n")
        hdr = []
        for yn, _, vn, _ in cols:
            hdr.extend([yn, vn])
        fp.write(",".join(hdr) + "\n")
        fp.write(",".join(["yr", "K"] * len(cols)) + "\n")  # non-numeric units sub-header row
        for i in range(nmax):
            cells = []
            for _, ya, _, va in cols:
                if i < len(va):
                    t_str = f"{int(ya[i]):04d}-07-01" if iso_dates else f"{ya[i]:.0f}"
                    cells.extend([t_str, f"{va[i]:.12f}"])
                else:
                    cells.extend(["", ""])
            fp.write(",".join(cells) + "\n")


def main():
    with open(os.path.join(HERE, "data", "tipmip_annual_data.json")) as fp:
        tip = json.load(fp)
    with open(os.path.join(HERE, "analysis_outputs.json")) as fp:
        ref = json.load(fp)

    models = ref["models"]
    max_err_all = 0.0
    n_checks = 0

    with tempfile.TemporaryDirectory() as td:
        # 1. Round-trip test across all 9 raw-annual ESMs in 5 CSV/ASCII layouts
        for idx, m in enumerate(models):
            exps = tip["models"][m]["experiments"]
            tp = np.array(exps["esm-piControl"]["tas_K"], dtype=float)
            tr = np.array(exps["esm-up2p0"]["tas_K"], dtype=float)
            t2 = np.array(exps["esm-up2p0-gwl2p0"]["tas_K"], dtype=float)
            t4 = np.array(exps["esm-up2p0-gwl4p0"]["tas_K"], dtype=float)
            pm = ref["per_model_protocol"][m]
            b2, b4 = pm["b2"], pm["b4"]
            T_pi = pm["T_pi_K"]

            variants = [
                ("wide_row0", dict(delim=",", offset_branches=False, shift=0.0, include_pi=True, na_tok=""), b2, b4, True),
                ("wide_nan_offset", dict(delim=",", offset_branches=True, b2=b2, b4=b4, shift=0.0, include_pi=True, na_tok="NaN"), None, None, True),
                ("semicolon_celsius", dict(delim=";", offset_branches=False, shift=-273.15, include_pi=True, na_tok="NA",
                                           header_names=("yr", "piControl", "ramp_up", "branch_2C", "branch_4C"),
                                           comment="TipESM sampledata test"), b2, b4, True),
                ("whitespace_anom_nopi", dict(delim=" ", offset_branches=True, b2=b2, b4=b4, shift=-T_pi, include_pi=False, na_tok="NaN",
                                              header_names=("time", "pi", "up2p0", "gwl2", "gwl4")), None, None, False),
            ]
            for vname, kw, cb2, cb4, has_pi in variants:
                p = os.path.join(td, f"{m}_{vname}.csv")
                write_wide_csv(p, tp, tr, t2, t4, **kw)
                parsed = mod.load_cnrm_annual_csv(p, b2=cb2, b4=cb4)
                assert parsed["b2"] == b2 and parsed["b4"] == b4, f"{m}/{vname}: b mismatch {parsed['b2']},{parsed['b4']} vs {b2},{b4}"
                t2s = np.concatenate([parsed["t_ramp"][:parsed["b2"]], parsed["t_2c"]])
                t4s = np.concatenate([parsed["t_ramp"][:parsed["b4"]], parsed["t_4c"]])
                bb2 = mod.centered_window_mean(t2s, parsed["b2"], 15)
                bb4 = mod.centered_window_mean(t4s, parsed["b4"], 15)
                tpi_eff = float(np.mean(parsed["t_pi"])) if parsed["t_pi"] is not None else 0.0
                err_t0 = max(abs((bb2 - tpi_eff) - pm["T0_2_K"]), abs((bb4 - tpi_eff) - pm["T0_4_K"]))
                assert err_t0 < 1e-10, f"{m}/{vname}: T0 err {err_t0}"
                max_err_all = max(max_err_all, err_t0)
                for y in [10, 20, 30, 50, 100, 150, 200, 250]:
                    z2 = mod.eval_zec_at_year(t2s, parsed["b2"], bb2, y, 15)
                    z4 = mod.eval_zec_at_year(t4s, parsed["b4"], bb4, y, 15)
                    e = max(abs(z2 - pm["zec2"][str(y)]), abs(z4 - pm["zec4"][str(y)]), abs((z4 - z2) - pm["dzec"][str(y)]))
                    assert e < 1e-10, f"{m}/{vname}/yr{y}: err {e}"
                    max_err_all = max(max_err_all, e)
                    n_checks += 3
                if has_pi:
                    sd_s, _ = mod.picontrol_iv_sd(parsed["t_pi"], 50, 15, 15)
                    e_iv = abs(np.sqrt(2.0) * sd_s - pm["iv_sd"]["50"]["dzec_sd_slide"])
                    assert e_iv < 1e-10, f"{m}/{vname}: IV err {e_iv}"
                    max_err_all = max(max_err_all, e_iv)
                    n_checks += 1

            if idx == 0:
                p_tidy = os.path.join(td, f"{m}_tidy.csv")
                write_tidy_csv(p_tidy, tp, tr, t2, t4, b2_yr_off=b2, b4_yr_off=b4)
                parsed = mod.load_cnrm_annual_csv(p_tidy)
                assert parsed["b2"] == b2 and parsed["b4"] == b4
                assert parsed["b2_source"] == "year_column_offset" and parsed["b4_source"] == "year_column_offset"
                assert np.max(np.abs(parsed["t_2c"] - t2)) < 1e-10
                assert np.max(np.abs(parsed["t_4c"] - t4)) < 1e-10

                p_tr = os.path.join(td, f"{m}_transposed.csv")
                write_transposed_csv(p_tr, tp, tr, t2, t4, b2=b2, b4=b4)
                parsed_tr = mod.load_cnrm_annual_csv(p_tr)
                assert parsed_tr["b2"] == b2 and parsed_tr["b4"] == b4
                assert parsed_tr["b2_source"] == "leading_nan_offset"
                assert np.max(np.abs(parsed_tr["t_2c"] - t2)) < 1e-10
                assert np.max(np.abs(parsed_tr["t_4c"] - t4)) < 1e-10

                p_pt = os.path.join(td, f"{m}_paired_units.csv")
                write_paired_time_csv(p_pt, tp, tr, t2, t4, b2=b2, b4=b4)
                parsed_pt = mod.load_cnrm_annual_csv(p_pt)
                assert parsed_pt["b2"] == b2 and parsed_pt["b4"] == b4
                assert parsed_pt["b2_source"] == "year_column_offset"
                assert np.max(np.abs(parsed_pt["t_2c"] - t2)) < 1e-10
                assert np.max(np.abs(parsed_pt["t_4c"] - t4)) < 1e-10

                p_iso = os.path.join(td, f"{m}_iso_preamble.csv")
                write_paired_time_csv(p_iso, tp, tr, t2, t4, b2=b2, b4=b4, iso_dates=True, preamble=True)
                parsed_iso = mod.load_cnrm_annual_csv(p_iso)
                assert parsed_iso["b2"] == b2 and parsed_iso["b4"] == b4
                assert parsed_iso["b2_source"] == "year_column_offset"
                assert np.max(np.abs(parsed_iso["t_2c"] - t2)) < 1e-10
                assert np.max(np.abs(parsed_iso["t_4c"] - t4)) < 1e-10

                # Distractor ramp-down, non-2C/4C GWL, and pre-smoothed/uncertainty columns must be ignored;
                # valid decimal-GWL and long-duration (250y/300y) columns must be accepted
                assert mod._classify_cnrm_column("esm-up2p0-gwl2p0-50y-dn2p0") is None
                assert mod._classify_cnrm_column("esm-up2p0-gwl4p0-50y-dn2p0") is None
                assert mod._classify_cnrm_column("esm-up2p0-gwl1p5") is None
                assert mod._classify_cnrm_column("esm-up2p0-gwl3p0") is None
                assert mod._classify_cnrm_column("esm-up2p0-gwl5p0") is None
                assert mod._classify_cnrm_column("esm-up2p0-gwl2p0_lowess") is None
                assert mod._classify_cnrm_column("esm-up2p0-gwl4p0_smoothed") is None
                assert mod._classify_cnrm_column("esm-up2p0-gwl4p0_std") is None
                assert mod._classify_cnrm_column("esm-up2p0") == "ramp"
                assert mod._classify_cnrm_column("esm-up2p0-gwl2p0") == "2c"
                assert mod._classify_cnrm_column("esm-up2p0-gwl4p0") == "4c"
                assert mod._classify_cnrm_column("esm-up2p0-gwl2p0_300y") == "2c"
                assert mod._classify_cnrm_column("esm-up2p0-gwl4p0_250y") == "4c"
                assert mod._classify_cnrm_column("GMSAT_2.0C") == "2c"
                assert mod._classify_cnrm_column("GMSAT_4.0C") == "4c"
                assert mod._classify_cnrm_column("esm-piControl") == "pi"
                n_checks += 35

        # 2. Full end-to-end CLI auto-detection test: drop CESM2 serialized as
        #    data/GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv and invoke with NO --cnrm-csv flag
        def _no_nan(tok):
            raise ValueError(f"Non-standard JSON token: {tok}")

        exps_c = tip["models"]["CESM2"]["experiments"]
        pm_c = ref["per_model_protocol"]["CESM2"]
        td_auto = os.path.join(td, "auto_dir")
        os.makedirs(os.path.join(td_auto, "data"), exist_ok=True)
        shutil.copy2(os.path.join(HERE, "analyze_tipmip_zec.py"), os.path.join(td_auto, "analyze_tipmip_zec.py"))
        for fname in os.listdir(os.path.join(HERE, "data")):
            if fname.endswith(".json"):
                os.symlink(os.path.join(HERE, "data", fname), os.path.join(td_auto, "data", fname))
        csv_cli = os.path.join(td_auto, "data", "GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv")
        out_cli = os.path.join(td, "out_cli.json")
        write_wide_csv(
            csv_cli,
            np.array(exps_c["esm-piControl"]["tas_K"], dtype=float),
            np.array(exps_c["esm-up2p0"]["tas_K"], dtype=float),
            np.array(exps_c["esm-up2p0-gwl2p0"]["tas_K"], dtype=float),
            np.array(exps_c["esm-up2p0-gwl4p0"]["tas_K"], dtype=float),
            offset_branches=True, b2=pm_c["b2"], b4=pm_c["b4"], na_tok="",
        )
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        proc = subprocess.run(
            [sys.executable, "-W", "default", os.path.join(td_auto, "analyze_tipmip_zec.py"),
             "--out", out_cli, "--print-summary-md"],
            capture_output=True, text=True, check=True, env=env,
        )
        assert proc.stderr.strip() == "", f"Unexpected warnings in auto-detect CLI run: {proc.stderr}"
        assert "### Markdown Summary (raw_annual_csv)" in proc.stdout
        n_checks += 1
        with open(out_cli, encoding="utf-8") as fp:
            cli_d = json.loads(fp.read(), parse_constant=_no_nan)
        assert cli_d["cnrm_source_mode"] == "raw_annual_csv"
        assert cli_d["cnrm_esm2_2_summary"]["csv_metadata"]["csv_basename"] == "GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv"
        assert cli_d["cnrm_esm2_2_summary"]["csv_metadata"]["b2"] == pm_c["b2"]
        assert cli_d["cnrm_esm2_2_summary"]["csv_metadata"]["b4"] == pm_c["b4"]
        assert cli_d["cnrm_esm2_2_summary"]["csv_metadata"]["b2_source"] == "leading_nan_offset"
        assert cli_d["cnrm_esm2_2_summary"]["csv_metadata"]["continuity_jump_2c_K"] is not None
        assert cli_d["cnrm_esm2_2_summary"]["csv_metadata"]["continuity_jump_4c_K"] is not None
        assert cli_d["cnrm_esm2_2_summary"]["iv_source_by_year"]["250"] == "raw_csv_piControl_exact"
        n_checks += 1
        for y in ["50", "100", "150", "200", "250", "280"]:
            e_cli = abs(cli_d["cnrm_esm2_2_summary"]["by_year_31c"][y]["dzec"] - pm_c["dzec"][y])
            assert e_cli < 1e-10, f"CLI yr {y} mismatch: {e_cli}"
            max_err_all = max(max_err_all, e_cli)
            n_checks += 1
        e_iv250 = abs(cli_d["cnrm_esm2_2_summary"]["iv_sd_used_by_year_K"]["250"] - pm_c["iv_sd"]["250"]["dzec_sd_slide"])
        assert e_iv250 < 1e-10, f"CLI IV 250 mismatch: {e_iv250}"
        expected_10_mean_250 = float(np.mean([ref["per_model_protocol"][m]["dzec"]["250"] for m in models] + [pm_c["dzec"]["250"]]))
        e_m10 = abs(cli_d["summary_horizons_10models"]["250"]["dZEC"]["mean"] - expected_10_mean_250)
        assert e_m10 < 1e-10, f"CLI 10-model mean mismatch: {e_m10}"
        assert cli_d["integer_year_sign_check"]["all10_nonpos_years_in_23_254"] == []
        n_checks += 5

        # 3. Stress-test full CLI on unequal-length GFDL-ESM2M CSV (270-yr 2C vs 500-yr 4C, no piControl)
        #    and on a synthetic mid-century negative-dip CSV (verifying non-empty nonpos years & strict RFC-8259 JSON)
        exps_g = tip["models"]["GFDL-ESM2M"]["experiments"]
        pm_g = ref["per_model_protocol"]["GFDL-ESM2M"]
        csv_g = os.path.join(td, "GMSAT_tipesm_sampledata_test_GFDL_unequal.csv")
        out_g = os.path.join(td, "out_gfdl.json")
        write_wide_csv(
            csv_g, None,
            np.array(exps_g["esm-up2p0"]["tas_K"], dtype=float),
            np.array(exps_g["esm-up2p0-gwl2p0"]["tas_K"], dtype=float),
            np.array(exps_g["esm-up2p0-gwl4p0"]["tas_K"], dtype=float),
            offset_branches=True, b2=pm_g["b2"], b4=pm_g["b4"], include_pi=False, na_tok="",
        )
        proc_g = subprocess.run(
            [sys.executable, "-W", "default", os.path.join(HERE, "analyze_tipmip_zec.py"),
             "--cnrm-csv", csv_g, "--out", out_g, "--print-summary-md"],
            capture_output=True, text=True, check=True, env=env,
        )
        assert proc_g.stderr.strip() == "", f"Unexpected warnings in unequal-length CLI run: {proc_g.stderr}"
        with open(out_g, encoding="utf-8") as fp:
            cli_g = json.loads(fp.read(), parse_constant=_no_nan)
        assert cli_g["cnrm_source_mode"] == "raw_annual_csv"
        assert cli_g["cnrm_esm2_2_summary"]["iv_source_by_year"]["250"] == "fig3b_lowess_calibrated"
        assert "280" not in cli_g["cnrm_esm2_2_summary"]["by_year_31c"]
        assert abs(cli_g["cnrm_esm2_2_summary"]["by_year_31c"]["250"]["dzec"] - pm_g["dzec"]["250"]) < 1e-10
        assert cli_g["summary_horizons_10models"]["280"]["dZEC"]["n"] == 8
        n_checks += 5

        # Synthetic negative-dip CSV (CESM2 with a controlled -0.50 K trough on 4C yr 120-160)
        t4_dip = np.array(exps_c["esm-up2p0-gwl4p0"]["tas_K"], dtype=float).copy()
        t4_dip[120:161] -= 0.50
        csv_dip = os.path.join(td, "GMSAT_tipesm_sampledata_test_negdip.csv")
        out_dip = os.path.join(td, "out_dip.json")
        write_wide_csv(
            csv_dip,
            np.array(exps_c["esm-piControl"]["tas_K"], dtype=float),
            np.array(exps_c["esm-up2p0"]["tas_K"], dtype=float),
            np.array(exps_c["esm-up2p0-gwl2p0"]["tas_K"], dtype=float),
            t4_dip,
            offset_branches=False, na_tok="",
        )
        proc_dip = subprocess.run(
            [sys.executable, "-W", "default", os.path.join(HERE, "analyze_tipmip_zec.py"),
             "--cnrm-csv", csv_dip, "--cnrm-b2", str(pm_c["b2"]), "--cnrm-b4", str(pm_c["b4"]),
             "--out", out_dip, "--print-summary-md"],
            capture_output=True, text=True, check=True, env=env,
        )
        assert proc_dip.stderr.strip() == "", f"Unexpected warnings in neg-dip CLI run: {proc_dip.stderr}"
        with open(out_dip, encoding="utf-8") as fp:
            cli_dip = json.loads(fp.read(), parse_constant=_no_nan)
        negs_dip = cli_dip["integer_year_sign_check"]["all10_nonpos_years_in_23_254"]
        assert len(negs_dip) >= 15 and 135 in negs_dip and 145 in negs_dip, f"Expected mid-century neg dip, got {negs_dip}"
        assert cli_dip["cnrm_esm2_2_summary"]["baseline_sensitivity"]["31c"]["min_dzec_20_285_K"] < 0.0
        n_checks += 4

    print(f"PASS: {n_checks} round-trip & CLI CSV ingestion assertions passed (max error = {max_err_all:.3e} K).")


if __name__ == "__main__":
    main()
