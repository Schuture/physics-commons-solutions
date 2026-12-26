"""
Programmatically audit all JSON/CSV outputs in submission/PC-014513/data/,
verify zero NaN/Inf on converged rows, check CSV/JSON consistency, and dump
exact summary Markdown tables and headline statistics for solution.md.
"""

from __future__ import annotations

import csv
import json
import math
import pathlib

DATA = pathlib.Path(__file__).resolve().parent / "data"


def fmt(v, spec=".5f"):
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return "—"
    return format(v, spec)


def load_pair(name: str):
    j = json.load(open(DATA / f"{name}.json"))
    with open(DATA / f"{name}.csv", newline="") as f:
        c = list(csv.DictReader(f))
    assert len(j) == len(c), f"{name}: JSON len {len(j)} != CSV len {len(c)}"
    # Verify finite on all ok_exact rows
    for r in j:
        if r.get("ok_exact"):
            for k in ["vw_tanh", "vw_exact", "rel_shift", "R_rms_tanh_max", "R_rms_exact_max", "pb_exact"]:
                val = r.get(k)
                assert val is not None and math.isfinite(float(val)), f"{name} {r.get('label')} bad {k}={val}"
    return j


def print_main_table(title: str, rows: list[dict], extra_col: str | None = None):
    print(f"\n### {title} ({len(rows)} rows)")
    hdr = "| Label | `α_n` | `T_n` | `v_w^tanh` | `v_w^exact` | `Δv_w/v_w` | `R_RMS` (tanh→ex) | `FD_RMS` | `pb` (tanh→ex) | `L_grad T_n` (tanh→ex) | `L_loc,min T_n` | `ε_WKB^th` | `tail` | `trunc` | `ok` |"
    sep = "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"
    print(hdr)
    print(sep)
    for r in rows:
        if "error" in r and r["error"] and r.get("vw_exact") is None:
            print(f"| `{r['label']}` | — | — | ERR | — | — | — | — | — | — | — | — | — | — | ERR |")
            continue
        if r.get("vw_tanh") is None or (isinstance(r.get("vw_tanh"), float) and math.isnan(r["vw_tanh"])):
            print(f"| `{r['label']}` | {fmt(r.get('alpha_n'),'.5f')} | {fmt(r.get('T_n'),'.2f')} | `{r.get('branch_tanh','RUNAWAY')}` | — | — | — | — | — | — | — | — | — | — | — |")
            continue
        print(
            f"| `{r['label']}` | {r['alpha_n']:.5f} | {r['T_n']:.2f} | {r['vw_tanh']:.5f} | {r['vw_exact']:.5f} | "
            f"{r['rel_shift']*100:+.2f}% | {r['R_rms_tanh_max']:.3f}→{r['R_rms_exact_max']:.2e} | {fmt(r.get('fd_rms_max'),'.2e')} | "
            f"{r['pb_tanh']:.4f}→{r['pb_exact']:.5f} | {r['L_grad_T_tanh']:.2f}→{r['L_grad_T_exact']:.2f} | "
            f"{r['L_loc_min_T_exact']:.2f} | {r['eps_wkb_th_exact']:.3f} | {r['tail_frac']:.3f} | {r['trunc_exact']:.3f} | `{r['ok_exact']}` |"
        )


def main():
    names = [
        "smeft_main", "smeft_systematics", "smeft_daisy", "xsm_main",
        "lighthiggs_main", "limits_cubic_quartic", "convergence_smeft",
        "convergence_xsm", "convergence_N", "extra_n21_xsm", "extra_probes",
        "nonlinear_df_audit", "pauli_df_audit", "fd_quad_conv",
    ]
    tables = {}
    total = 0
    for n in names:
        if (DATA / f"{n}.json").exists():
            tables[n] = load_pair(n)
            total += len(tables[n])
    print(f"AUDIT OK: {len(tables)} JSON/CSV pairs, {total} total rows, zero NaN/Inf on ok_exact rows.")

    for n in ["smeft_main", "smeft_systematics", "smeft_daisy", "xsm_main", "lighthiggs_main",
              "limits_cubic_quartic", "convergence_smeft", "convergence_xsm", "convergence_N",
              "extra_n21_xsm", "extra_probes"]:
        if n in tables:
            print_main_table(n, tables[n])

    # Summary stats
    for k in ["smeft_main", "xsm_main", "lighthiggs_main"]:
        ok = [r for r in tables[k] if r.get("ok_exact")]
        if ok:
            rs = [r["rel_shift"] * 100 for r in ok]
            print(f"\n[STAT {k}] n_ok={len(ok)}, rel_shift range=[{min(rs):+.3f}%, {max(rs):+.3f}%], median|shift|={sorted(abs(x) for x in rs)[len(rs)//2]:.3f}%, max_R_exact={max(r['R_rms_exact_max'] for r in ok):.2e}, max_pb_exact={max(r['pb_exact'] for r in ok):.5f}, max_em30={max(r['em_viol30_exact'] for r in ok):.2e}, max_em33={max(r['em_viol33_exact'] for r in ok):.2e}")

    # Convergence spreads
    cs = tables["convergence_smeft"]
    m600_M = [r["vw_exact"] for r in cs if r["label"] in ("conv_SM600_M20", "conv_SM600_M30", "conv_SM600_M45", "conv_SM600_M60")]
    print(f"[CONV SMEFT M600 M=20..60] {m600_M} spread={(max(m600_M)-min(m600_M))/m600_M[1]*100:.4f}%")
    m600_tol = [r["vw_exact"] for r in cs if r["label"] in ("conv_SM600_tol1e-4", "conv_SM600_M30", "conv_SM600_tol1e-6")]
    print(f"[CONV SMEFT M600 tol=1e-4..1e-6] {m600_tol} spread={(max(m600_tol)-min(m600_tol))/m600_tol[1]*100:.4f}%")
    m600_mfp = [r["vw_exact"] for r in cs if r["label"] in ("conv_SM600_mfp25", "conv_SM600_M30", "conv_SM600_mfp100")]
    print(f"[CONV SMEFT M600 mfp=25..100] {m600_mfp} spread={(max(m600_mfp)-min(m600_mfp))/m600_mfp[1]*100:.4f}%")
    m562_M = [r["vw_exact"] for r in cs if r["label"] in ("conv_SM562_M20", "conv_SM562_M45", "conv_SM562_M60")]
    m562_30 = [r["vw_exact"] for r in tables["smeft_main"] if r["label"] == "SMEFT_M562_top"]
    m562_all = m562_M + m562_30
    print(f"[CONV SMEFT M562 M=20,30,45,60] {m562_all} spread={(max(m562_all)-min(m562_all))/m562_30[0]*100:.4f}%")
    cx = tables["convergence_xsm"]
    xM = [r["vw_exact"] for r in cx if r["label"] in ("conv_xSM_M20", "conv_xSM_M30", "conv_xSM_M45", "conv_xSM_M60")]
    print(f"[CONV xSM M=20..60] {xM} spread={(max(xM)-min(xM))/xM[1]*100:.4f}%")

    # Also print nonlin + pauli + fd_quad
    for n in ["nonlinear_df_audit", "pauli_df_audit", "fd_quad_conv"]:
        if n in tables:
            print(f"\n### {n} ({len(tables[n])} rows)")
            for r in tables[n]:
                print(" ", r)


if __name__ == "__main__":
    main()
