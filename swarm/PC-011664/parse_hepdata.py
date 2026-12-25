#!/usr/bin/env python3
"""Parse all downloaded HEPData thrust CSV files into a compact, offline JSON
dataset (submission/PC-011664/data/thrust_hepdata.json) and verify normalization.
"""
import json, os, re, glob
import numpy as np

CSV_DIR = "./.tmp/PC-011664/hepdata/csv"
OUT_PATH = "submission/PC-011664/data/thrust_hepdata.json"


def _parse_float(s):
    s = s.strip()
    if not s or s == "-" or s.lower() == "nan":
        return None
    # Strip trailing % or footnotes
    s = re.sub(r"[^\d.eE+\-]", "", s)
    return float(s) if s else None


def parse_hepdata_csv(path, exp_name, default_is_thrust=False):
    """Parse a HEPData CSV (possibly with multiple SQRT(S) blocks)."""
    with open(path, errors="replace") as f:
        lines = [l.rstrip("\n") for l in f]

    blocks = []
    cur_q = None
    cur_header = None
    cur_rows = []
    cur_meta = []

    def flush():
        nonlocal cur_q, cur_header, cur_rows, cur_meta
        if cur_header and cur_rows:
            blocks.append((cur_q, cur_header, cur_rows, cur_meta))
        cur_header = None
        cur_rows = []

    for line in lines:
        s = line.strip()
        if not s:
            continue
        if s.startswith("#:"):
            m = re.search(r"SQRT\(S\).*?,([\d.]+)", s, re.I)
            if m:
                flush()
                cur_q = float(m.group(1))
                # Handle ranges like 52 TO 57 -> average
                m2 = re.search(r"([\d.]+)\s*TO\s*([\d.]+)", s, re.I)
                if m2:
                    cur_q = 0.5 * (float(m2.group(1)) + float(m2.group(2)))
                m3 = re.search(r",\s*([\d.]+)-([\d.]+)\s*$", s)
                if m3 and ("BIN=" not in s.upper()):
                    # range header, wait for specific block
                    pass
            cur_meta.append(s)
            continue
        # Detect column header line
        if re.match(r"^(?:1-THRUST|1-T|\(1-THRUST\)|THRUST|TAU|COL\()", s, re.I) and ("D(" in s.upper() or "SIG" in s.upper() or "STAT" in s.upper() or "ERROR" in s.upper()):
            if cur_rows:
                flush()
            cur_header = [h.strip() for h in s.split(",")]
            continue
        # Data line
        if cur_header is not None and re.match(r"^[\d.\-]", s):
            parts = [p.strip() for p in s.split(",")]
            if len(parts) >= 4:
                cur_rows.append(parts)
    flush()

    datasets = []
    for q, hdr, rows, meta in blocks:
        if q is None:
            continue
        h_up = [h.upper() for h in hdr]
        has_edges = ("LOW" in h_up[1] and "HIGH" in h_up[2])
        is_thrust_T = default_is_thrust
        # Check first x value to confirm T vs 1-T
        x0 = _parse_float(rows[0][0])
        if x0 is not None and x0 > 0.48:
            is_thrust_T = True
        elif x0 is not None and x0 < 0.45:
            is_thrust_T = False

        # Identify stat and sys columns
        y_col = 3 if has_edges else 1
        err_start = y_col + 1
        ncols = len(hdr)
        bins = []
        for r in rows:
            if len(r) < y_col + 1:
                continue
            xc = _parse_float(r[0])
            val = _parse_float(r[y_col])
            if xc is None or val is None:
                continue
            if has_edges:
                xlo = _parse_float(r[1])
                xhi = _parse_float(r[2])
                if xlo is None or xhi is None:
                    continue
            else:
                xlo = xhi = None
            # Errors: pairs of (+, -)
            stat = 0.0
            sys_list = []
            c = err_start
            while c < len(r):
                hn = h_up[c] if c < ncols else ""
                ep = _parse_float(r[c])
                em = _parse_float(r[c + 1]) if (c + 1 < len(r) and ("-" in (h_up[c + 1] if c + 1 < ncols else ""))) else ep
                step = 2 if (c + 1 < len(r) and ("-" in (h_up[c + 1] if c + 1 < ncols else ""))) else 1
                if ep is not None:
                    e = 0.5 * (abs(ep) + abs(em if em is not None else ep))
                    if "STAT" in hn:
                        stat = np.hypot(stat, e)
                    elif "SYS" in hn:
                        sys_list.append(e)
                    else:
                        # Combined error only (AMY, TASSO) -> treat as uncorrelated stat
                        stat = np.hypot(stat, e)
                c += step
            sys_tot = float(np.sqrt(sum(e * e for e in sys_list))) if sys_list else 0.0
            if is_thrust_T:
                tau_lo, tau_hi, tau_c = 1.0 - xhi, 1.0 - xlo, 1.0 - xc
            else:
                tau_lo, tau_hi, tau_c = xlo, xhi, xc
            bins.append([tau_lo, tau_hi, tau_c, val, float(stat), sys_tot])

        if not bins:
            continue
        # Sort ascending in tau
        bins.sort(key=lambda b: b[2])
        # Reconstruct missing edges for DELPHI_T38/T39
        if not has_edges:
            centers = [b[2] for b in bins]
            edges = []
            for i in range(len(centers)):
                if i == 0:
                    lo = max(0.0, centers[0] - 0.5 * (centers[1] - centers[0]))
                    hi = 0.5 * (centers[0] + centers[1])
                elif i == len(centers) - 1:
                    lo = 0.5 * (centers[i - 1] + centers[i])
                    hi = centers[i] + 0.5 * (centers[i] - centers[i - 1])
                else:
                    lo = 0.5 * (centers[i - 1] + centers[i])
                    hi = 0.5 * (centers[i] + centers[i + 1])
                edges.append((round(lo, 6), round(hi, 6)))
            for i, (lo, hi) in enumerate(edges):
                bins[i][0], bins[i][1] = lo, hi

        # Filter zero-value, invalid width, or mean-value summary rows (width >= 0.15)
        bins = [b for b in bins if 0.0 < (b[1] - b[0]) < 0.15 and b[3] > 0.0 and (b[4] > 0.0 or b[5] > 0.0)]
        integ = sum(b[3] * (b[1] - b[0]) for b in bins)
        datasets.append({
            "exp": exp_name,
            "Q": round(float(q), 2),
            "source": os.path.basename(path),
            "integral_check": round(float(integ), 4),
            "has_separate_sys": any(b[5] > 0.0 for b in bins),
            "bins": [
                {"tau_lo": round(b[0], 6), "tau_hi": round(b[1], 6), "tau_c": round(b[2], 6),
                 "val": b[3], "stat": b[4], "sys": b[5]}
                for b in bins
            ],
        })
    return datasets


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    specs = [
        ("ALEPH_91.2.csv", "ALEPH", True),
        ("ALEPH_133.csv", "ALEPH", False),
        ("ALEPH_161.csv", "ALEPH", False),
        ("ALEPH_172.csv", "ALEPH", False),
        ("ALEPH_183.csv", "ALEPH", False),
        ("ALEPH_189.csv", "ALEPH", False),
        ("ALEPH_200.csv", "ALEPH", False),
        ("ALEPH_206.csv", "ALEPH", False),
        ("OPAL_all.csv", "OPAL", False),
        ("DELPHI_T1.csv", "DELPHI", False),
        ("DELPHI00_T6.csv", "DELPHI", False),
        ("DELPHI99_T13.csv", "DELPHI", False),
        ("DELPHI99_T14.csv", "DELPHI", False),
        ("DELPHI_T38.csv", "DELPHI", False),
        ("DELPHI_T39.csv", "DELPHI", False),
        ("L3_91.2.csv", "L3", True),
        ("L3_T21.csv", "L3", False),
        ("L3_T22.csv", "L3", False),
        ("L3_T23.csv", "L3", False),
        ("L3_T24.csv", "L3", False),
        ("L3_T25.csv", "L3", False),
        ("SLD_91.2.csv", "SLD", False),
        ("JADE_T2.csv", "JADE", False),
        ("TASSO_all.csv", "TASSO", True),
        ("AMY_55.2.csv", "AMY", True),
    ]
    all_ds = []
    # Deduplicate (exp, Q) keeping preferred newer tables (e.g. DELPHI_T38 183 over DELPHI99_T14 183)
    by_key = {}
    for fn, exp, is_T in specs:
        p = os.path.join(CSV_DIR, fn)
        if not os.path.exists(p):
            print("MISSING:", fn)
            continue
        for ds in parse_hepdata_csv(p, exp, default_is_thrust=is_T):
            # Fix DELPHI_T1 normalization if expressed in % or counts > 10
            key = (ds["exp"], round(ds["Q"], 1))
            if key in by_key:
                print(f"  replacing duplicate {key} from {by_key[key]['source']} with {ds['source']}")
            by_key[key] = ds

    all_ds = sorted(by_key.values(), key=lambda d: (d["exp"], d["Q"]))
    # Print summary table
    tot_bins = 0
    fit_bins = 0
    print(f"{'Exp':7s} {'Q':>6s} {'nbins':>5s} {'fit[6/Q,0.15]':>13s} {'int':>7s} {'sys?':>5s} {'source'}")
    for d in all_ds:
        nb = len(d["bins"])
        tot_bins += nb
        tmin = 6.0 / d["Q"]
        tmax = 0.15
        # Benitez et al. rule: exclude bins extending >50% outside fit range on either side
        nf = 0
        for b in d["bins"]:
            w = b["tau_hi"] - b["tau_lo"]
            if b["tau_lo"] >= tmin - 0.5 * w and b["tau_hi"] <= tmax + 0.5 * w:
                nf += 1
        fit_bins += nf
        print(f"{d['exp']:7s} {d['Q']:6.1f} {nb:5d} {nf:13d} {d['integral_check']:7.4f} {str(d['has_separate_sys']):>5s} {d['source']}")
    print(f"TOTAL datasets={len(all_ds)}, total_bins={tot_bins}, fit_bins(Q>=14)={fit_bins}")
    # Also report fit_bins for Q >= 35 GeV (Benitez et al. range)
    fb35 = sum(
        sum(1 for b in d["bins"] if b["tau_lo"] >= 6.0 / d["Q"] - 0.5 * (b["tau_hi"] - b["tau_lo"]) and b["tau_hi"] <= 0.15 + 0.5 * (b["tau_hi"] - b["tau_lo"]))
        for d in all_ds if d["Q"] >= 35.0
    )
    print(f"TOTAL fit_bins(Q>=35 GeV, [6/Q, 0.15]) = {fb35}")
    with open(OUT_PATH, "w") as f:
        json.dump({"datasets": all_ds}, f, indent=1)
    print(f"Saved {OUT_PATH} ({os.path.getsize(OUT_PATH)} bytes)")


if __name__ == "__main__":
    main()
