#!/usr/bin/env python3
"""Audit ALL 15 newly found O(phi^8) anomaly-free G2 != 0 fixed points for Nf=3,4,5,6
in FULL coupling space (16D for Nf=3,4; 13D for Nf=5,6), checking RD_full, RD_af, RD_an,
V8_min(I1=1), and exact residuals! Also check whether any G2!=0 O(phi^8) FP survives LPA'(min)
and check smooth-exp O(phi^8) for C~5_1, C~6_1 candidates!
"""
import json
from pathlib import Path
import numpy as np
from jet_frg import JetFRG
from run_parts2345 import build_eta_evaluator, solve_fp_homotopy, fmt_ev

OUT = Path(__file__).resolve().parent


def main():
    diag = json.loads((OUT / "final_diagnostics.json").read_text())
    results = {}
    for nf in [3, 4, 5, 6]:
        jf8 = JetFRG(nf, 8)
        ef8 = build_eta_evaluator(jf8)
        af = jf8.af_idx
        extras = diag["c_tilde_bif"][f"Nf{nf}"]["extra_af_g2_neq_0"]
        print(f"\n=== Nf={nf} O(phi^8) ({jf8.n_coup} coups): {len(extras)} G2!=0 AF fixed points ===")
        results[f"Nf{nf}"] = []
        for idx, u in enumerate(extras):
            g0 = np.zeros(jf8.n_coup)
            g0[af] = np.array(u, dtype=float)
            r = solve_fp_homotopy(jf8, ef8, g0, mode="lpa", zeta_target=0.0)
            if not r["ok"]:
                print(f"  #{idx}: FAIL")
                continue
            c = r["couplings"]
            tag = " ***1-RD!***" if r["rd_full"] == 1 else (" **1-RD-AF!**" if r["rd_af"] == 1 else "")
            print(f"  #{idx}: M2={c['M2']:+.5f} G1={c['G1']:+.5f} G2={c['G2']:+.5f} G3={c['G3']:+.5f} | RD={r['rd_full']}(af={r['rd_af']},an={r['rd_an']}) cx={r['cx_full']} | V8min={r['v_top_min']:+.4e}{tag}")
            print(f"       ev_af={fmt_ev(r['af_eigs'], 6)}")
            print(f"       ev_an={fmt_ev(r['an_eigs'], 6)}")
            # Also check LPA'(min) continuation for bounded ones with M2 < -0.1!
            r_min = None
            if r["v_top_bounded"] and c["M2"] < -0.1:
                rm = solve_fp_homotopy(jf8, ef8, r["g_vec"], mode="min", zeta_target=0.0, xi_steps=np.linspace(0, 1, 6))
                if rm["ok"]:
                    print(f"       LPA'(min): M2={rm['couplings']['M2']:+.5f} G2={rm['couplings']['G2']:+.5f} eta={rm['eta']:+.5f} s0={rm['sigma0']:.4f} RD={rm['rd_full']}(af={rm['rd_af']},an={rm['rd_an']}) V8min={rm['v_top_min']:+.4e}")
                    r_min = rm
                else:
                    print(f"       LPA'(min): FAIL ({rm.get('stage')})")
            results[f"Nf{nf}"].append({"lpa": r, "lpap_min": r_min})
    with open(OUT / "deg8_g2_audit.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved ./deg8_g2_audit.json")


if __name__ == "__main__":
    main()
