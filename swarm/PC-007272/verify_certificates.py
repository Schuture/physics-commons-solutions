#!/usr/bin/env python3
"""Independent, proposal-free 50-digit mpmath.iv checker for
submission/PC-007272/certified_table.json (PC-007272).

Loads every stored segment certificate (BL or split-WJX), checks:
  1. Gap-free exact coverage of beta in [0, 1] and w in [max(R_0, b_lo), 1].
  2. v_0^+ < 1 (required for monotonicity from R_0 to all R in [R_0, 1)).
  3. On every BL segment: lam >= 0 and sup_{beta, tm, u2} BL <= -margin
     using 50-digit mpmath.iv interval arithmetic.
  4. On every split-WJX box: (1 - b_hi)^2 > 1 - R_0, t_box > (1 - b_lo)/q,
     eps_box > delta^2, valid integer-rounding bounds on (t0', t1'), and
     sup_{t1 in [0, v0^+]} split-WJX <= -margin at 50-digit mpmath.iv.
  5. Re-checks the arXiv:2607.14650v2 Theorem 7.1 baseline brackets [R_HY_iv_lo, R_HY_iv_hi].
"""
import json
import sys
import time
from pathlib import Path
from mpmath import iv

sys.path.insert(0, str(Path(__file__).resolve().parent))
import certify_wjx_bl as cw

iv.dps = 50
cw.iv.dps = 50


def main():
    t0 = time.time()
    data_path = Path(__file__).resolve().parent / "certified_table.json"
    data = json.loads(data_path.read_text())
    entries = data["entries"]
    assert len(entries) >= 1

    print(f"Checking {len(entries)} certified entries at iv.dps={iv.dps}...")
    for e in entries:
        rho_s = repr(e["rho"])
        R_s = repr(e["R"])
        eta_s = repr(e["eta"])
        margin_s = repr(e["margin"])
        m = int(e["m"])
        q = int(e["q"])
        assert q == 1 + 2 * m
        delta_f = float(e["delta"])
        delta_n_f = float(e["delta_n"])

        rho_iv, s2, s4, v0 = cw.iv_params(rho_s, eta_s)
        assert v0.b < 1, f"rho={rho_s}: v0^+ = {v0} not < 1!"
        R_iv = iv.mpf(R_s)
        margin_iv = iv.mpf(margin_s)
        ht = iv.mpf(min(v0.b, iv.sqrt(s2 / (2 * m + 2)).b, ((s4 / (2 * m + 2)) ** (iv.mpf(1) / 4)).b))
        assert ht.b < 1

        # Re-check HY baseline sign change
        hy_lo = iv.mpf(repr(e["R_HY_iv_lo"]))
        hy_hi = iv.mpf(repr(e["R_HY_iv_hi"]))
        r0 = rho_iv if rho_iv.b <= (1 - rho_iv).a else (1 - rho_iv)
        for R_test, expect_pos in [(hy_lo, True), (hy_hi, False)]:
            Q_t = iv.mpf(1) / (1 - R_test)
            lt = Q_t * iv.log(1 / rho_iv, 2)
            if Q_t.b <= 4:
                ln_ = ((4 - Q_t) / 2) * iv.log(rho_iv * (1 - rho_iv), 2) + ((Q_t - 2) / 2) * iv.log(r0 ** 3 * (iv.mpf(2) / 3 - r0), 2)
            elif Q_t.a >= 4:
                ln_ = (Q_t - 4) * iv.log(iv.sin(rho_iv * iv.pi) / iv.pi, 2) + iv.log(r0 ** 3 * (iv.mpf(2) / 3 - r0), 2)
            else:
                raise AssertionError("HY bracket crossed Q=4")
            H_t = -R_test * iv.log(R_test, 2) - (1 - R_test) * iv.log(1 - R_test, 2)
            val = H_t + R_test * (lt + ln_)
            if expect_pos:
                assert val.a > 0
            else:
                assert val.b < 0

        # Check gap-free beta coverage and verify every segment at 50 dps
        segs = sorted(e["segments"], key=lambda s: s["b_lo"])
        assert segs[0]["b_lo"] == 0.0
        assert segs[-1]["b_hi"] == 1.0
        for i in range(len(segs) - 1):
            assert segs[i]["b_hi"] == segs[i + 1]["b_lo"], f"Gap in beta at {rho_s}: {segs[i]['b_hi']} != {segs[i+1]['b_lo']}"

        worst = -1e9
        n_bl = 0
        n_wjx = 0
        for seg in segs:
            b_lo = cw.iv_const(seg["b_lo"])
            b_hi = cw.iv_const(seg["b_hi"])
            if seg["method"] == "BL":
                assert seg["lam"] >= 0.0
                ok, ub, _ = cw.iv_certify_bl_box(R_iv, m, s2, s4, v0, b_lo, b_hi, seg["lam"], seg["nu"], margin_iv)
                assert ok, f"BL check failed at rho={rho_s}, b=[{seg['b_lo']},{seg['b_hi']}]: ub={ub}"
                worst = max(worst, ub)
                n_bl += 1
            elif seg["method"] == "split-WJX":
                wc = seg["w_certs"]
                assert wc[0]["w_lo"] == max(float(R_s), seg["b_lo"])
                assert wc[-1]["w_hi"] == 1.0
                for i in range(len(wc) - 1):
                    assert wc[i]["w_hi"] == wc[i + 1]["w_lo"], f"Gap in w at {rho_s}"
                for wseg in wc:
                    w_lo = R_iv if wseg["w_lo"] == float(R_s) else cw.iv_const(wseg["w_lo"])
                    w_hi = cw.iv_const(wseg["w_hi"])
                    ok, ub, _ = cw.iv_certify_split_wjx_box(
                        R_iv, m, s2, s4, v0, ht, b_lo, b_hi, w_lo, w_hi,
                        wseg["t0"], wseg["alpha"], delta_f, delta_n_f, margin_iv,
                        t0_exact_one=bool(wseg["t0_ex"]), t1_exact_one=bool(wseg["t1_ex"]),
                    )
                    assert ok, f"split-WJX check failed at rho={rho_s}, b=[{seg['b_lo']},{seg['b_hi']}], w=[{wseg['w_lo']},{wseg['w_hi']}]: ub={ub}"
                    worst = max(worst, ub)
                    n_wjx += 1
            else:
                raise AssertionError(f"Unknown method: {seg['method']}")

        print(f"[PASS] rho={e['rho']:5.3f} R>={e['R']:5.3f} m={m:2d} (HY>={e['R_HY_iv_lo']:.5f}, gain={e['gain_over_HY_lb']:+.4f}) "
              f"worst_ub={worst:+.5f} (BL={n_bl}, spWJX_boxes={n_wjx})", flush=True)

    print(f"ALL {len(entries)} ENTRIES RE-VERIFIED AT 50-DIGIT mpmath.iv IN {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
