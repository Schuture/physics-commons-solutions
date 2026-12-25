"""Generate exact Markdown tables and quantitative diagnostics from submission/PC-011970/data/*.json."""
import json
from pathlib import Path
import numpy as np

DATA = Path(__file__).resolve().parent / "data"
spec = json.load(open(DATA / "spectrum.json"))
val = json.load(open(DATA / "validation.json")) if (DATA / "validation.json").exists() else None
conv = json.load(open(DATA / "convergence.json")) if (DATA / "convergence.json").exists() else None


def fmt_c(pair, nd=5):
    return f"{pair[0]:+.{nd}f} {pair[1]:+.{nd}f}i"


def main():
    lines = []
    lines.append("### 1. Background Regularity & EFT Validity Table (Fixed physical $M=1, J=a$)")
    lines.append("")
    lines.append("| Theory | $\\chi$ | $r_+$ | $\\kappa_0$ | $\\Omega_0$ | $\\vartheta(r_+,\\tfrac{1}{2})$ | $\\delta\\kappa/\\kappa_0$ | $\\delta\\Omega_H/\\Omega_H$ | $K^{(1)}(r_+,0)$ | $\\mathcal{R}_{\\hat\\chi\\hat\\chi}^{(1)}$ | $\\zeta_K$ | $\\zeta_{\\mathcal{R}}$ | $\\zeta_{\\max}$ | $\\ell_{\\max}/M$ | offgrid |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for th in ["dCS", "sGB"]:
        for ak in ["0", "0.5", "0.8", "0.9", "0.95", "0.97", "0.98", "0.99"]:
            if ak not in spec[th]:
                continue
            b = spec[th][ak]["bg"]
            zR = "inf" if b["zeta_R"] is None else f"{b['zeta_R']:.3g}"
            off = b.get("offgrid_abs", b["offgrid_rel"]) if b["a"] == 0 and th == "sGB" else b["offgrid_rel"]
            off_s = f"{off:.1e}" + (" (abs)" if (b["a"] == 0 and th == "sGB") else "")
            lines.append(
                f"| {th} | {b['a']:.2f} | {b['rp']:.4f} | {b['kappa0']:.4f} | {b['Omega0']:.4f} | "
                f"{b['v_hor_half']:+.4f} | {b['dkappa_rel']:+.4f} | {b['dOmega_rel']:+.4f} | "
                f"{b['K1_eq']:+.3g} | {b['R_tidal_1']:+.3g} | {b['zeta_K']:.3g} | {zR} | "
                f"{b['zeta_max']:.3g} | {b['ell_max']:.4f} | {off_s} |"
            )

    lines.append("")
    lines.append("### 2. Coupled $O(\\zeta)$ Gravity-Led QNM Shifts ($M=1, J=a$)")
    lines.append("")
    for th in ["dCS", "sGB"]:
        lines.append(f"#### {th} Gravity-Led")
        lines.append("| $\\chi$ | Mode | $M\\omega_0$ | $M\\omega_A^{(1)}$ | $M\\omega_P^{(1)}$ | $\\omega_{I,A}^{(1)}/\\omega_{I,0}$ | $\\omega_{I,P}^{(1)}/\\omega_{I,0}$ | $\\zeta_{\\rm ZDM/D}$ | $\\epsilon_{C,A}$ | $\\epsilon_{C,P}$ |")
        lines.append("|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for ak in ["0", "0.5", "0.8", "0.9", "0.95", "0.97", "0.98", "0.99"]:
            if ak not in spec[th]:
                continue
            g = spec[th][ak]["grav"]
            for mk in ["220", "330", "210", "320"]:
                if f"{mk}_A" not in g or f"{mk}_P" not in g:
                    continue
                eA, eP = g[f"{mk}_A"], g[f"{mk}_P"]
                if "error" in eA or "error" in eP:
                    continue
                w0 = eA["w0"]
                rA = eA["dw_total"][1] / w0[1]
                rP = eP["dw_total"][1] / w0[1]
                zlim = 1.0 / max(abs(rA), abs(rP), 1e-30)
                lines.append(
                    f"| {ak} | ({mk[0]},{mk[1]},{mk[2]}) | {fmt_c(w0,5)} | {fmt_c(eA['dw_total'],4)} | "
                    f"{fmt_c(eP['dw_total'],4)} | {rA:+.3f} | {rP:+.3f} | {zlim:.4f} | "
                    f"{eA['eps_C0']:.1e} | {eP['eps_C0']:.1e} |"
                )
        lines.append("")

    lines.append("### 3. Coupled $O(\\zeta)$ Scalar-Led QNM Shifts vs Test-Scalar Proxy (Husken 2604.02214)")
    lines.append("")
    for th in ["dCS", "sGB"]:
        lines.append(f"#### {th} Scalar-Led")
        lines.append("| $\\chi$ | Mode | $M\\omega_0$ | $M\\omega_{\\rm test}^{(1)}$ | $M\\omega_{\\rm coup}^{(1)}$ | $M\\omega_{\\rm tot}^{(1)}$ | $|\\omega_{\\rm coup}/\\omega_{\\rm test}|$ | $\\omega_{I,\\rm tot}^{(1)}/\\omega_{I,0}$ | `hdiff` | `gres` |")
        lines.append("|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for ak in ["0", "0.5", "0.8", "0.9", "0.95", "0.97", "0.98", "0.99"]:
            if ak not in spec[th]:
                continue
            sc = spec[th][ak]["scalar"]
            for mk in ["000", "110", "220", "330", "210", "320"]:
                if mk not in sc or "error" in sc[mk]:
                    continue
                e = sc[mk]
                dt = complex(*e["dw_test"])
                dc = complex(*e["dw_coup"])
                ratio = "inf" if abs(dt) < 1e-10 else f"{abs(dc)/abs(dt):.2f}"
                hd = "-" if "husken_diff" not in e else f"{e['husken_diff']:.1e}"
                lines.append(
                    f"| {ak} | ({mk[0]},{mk[1]},{mk[2]}) | {fmt_c(e['w0'],5)} | {fmt_c(e['dw_test'],4)} | "
                    f"{fmt_c(e['dw_coup'],4)} | {fmt_c(e['dw_total'],4)} | {ratio} | "
                    f"{e['dw_total'][1]/e['w0'][1]:+.3f} | {hd} | {e['grav_resp_res']:.1e} |"
                )
        lines.append("")

    lines.append("### 4. Longest-Lived Branch Crossing Analysis ($\\min |M\\omega_I|$ at fixed $\\zeta = 10^{-3}, 5\\times 10^{-3}, 10^{-2}$)")
    lines.append("")
    lines.append("| Theory | $\\chi$ | $\\zeta$ | $\\zeta/\\zeta_{\\max}$ | Longest-lived mode | $M\\omega_I$ | Kerr longest ($\\zeta=0$) | Runner-up mode ($M\\omega_I$) |")
    lines.append("|---|---:|---:|---:|---|---:|---|---:|")
    for th in ["dCS", "sGB"]:
        for ak in ["0.9", "0.95", "0.97", "0.98", "0.99"]:
            if ak not in spec[th]:
                continue
            ent = spec[th][ak]
            zmax = ent["bg"]["zeta_max"]
            for zv in [1e-3, 5e-3, 1e-2]:
                cands = []
                cands0 = []
                for mk, e in ent["grav"].items():
                    if "error" in e:
                        continue
                    cands.append((f"G({mk})", e["w0"][1] + zv * e["dw_total"][1]))
                    cands0.append((f"G({mk})", e["w0"][1]))
                for mk, e in ent["scalar"].items():
                    if "error" in e:
                        continue
                    cands.append((f"S({mk})", e["w0"][1] + zv * e["dw_total"][1]))
                    cands0.append((f"S({mk})", e["w0"][1]))
                cands.sort(key=lambda t: abs(t[1]))
                cands0.sort(key=lambda t: abs(t[1]))
                lines.append(
                    f"| {th} | {ak} | {zv:.0e} | {zv/zmax:.3f} | {cands[0][0]} | {cands[0][1]:+.5f} | "
                    f"{cands0[0][0]} ({cands0[0][1]:+.5f}) | {cands[1][0]} ({cands[1][1]:+.5f}) |"
                )

    if val is not None:
        lines.append("")
        lines.append("### 5. Validation vs 2503.11759 (dCS) & 2610.16054")
        lines.append("")
        lines.append("| Mode | $\\chi$ | Ours (A) | Ref (A) | $|\\Delta A|$ | Ours (P) | Ref (P) | $|\\Delta P|$ |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
        for mk, key in [("(2,2,0)", "dCS_2503_11759_022"), ("(3,3,0)", "dCS_2503_11759_033")]:
            for ak, e in val[key].items():
                lines.append(
                    f"| {mk} | {ak} | {fmt_c(e['ours_A'],6)} | {fmt_c(e['ref_A'],6)} | {e['abs_diff_A']:.2e} | "
                    f"{fmt_c(e['ours_P'],6)} | {fmt_c(e['ref_P'],6)} | {e['abs_diff_P']:.2e} |"
                )

    if conv is not None:
        lines.append("")
        lines.append("### 6. Convergence Tables")
        lines.append("")
        lines.append("#### Background convergence (fixed $\\kappa, \\Omega_H$, ADM-rescaled)")
        lines.append("| Theory | $\\chi$ | $(N_z, N_l)$ | `offgrid_rel` | `cond` | `dk_sp` | $\\delta\\kappa/\\kappa_0$ | $K^{(1)}$ | $\\mathcal{R}_{\\hat\\chi\\hat\\chi}^{(1)}$ |")
        lines.append("|---|---:|---|---:|---:|---:|---:|---:|---:|")
        for th in ["dCS", "sGB"]:
            for ak in sorted(conv["background"][th].keys(), key=float):
                for r in conv["background"][th][ak]["rows"]:
                    lines.append(
                        f"| {th} | {ak} | ({r['Nz']},{r['Nl']}) | {r['offgrid_rel']:.2e} | {r['cond']:.2e} | "
                        f"{r['dkappa_chi_spread']:.1e} | {r['dkappa_rel']:+.8f} | {r['K1_eq']:+.6g} | {r['R_tidal_1']:+.6g} |"
                    )
        lines.append("")
        lines.append("#### QNM convergence (radial $N$ and angular $K$, $+1$ order beyond relied-on)")
        lines.append("| Theory | $\\chi$ | $(N, K)$ | $M\\omega_{220,A}^{(1)}$ | $M\\omega_{220,P}^{(1)}$ | $M\\omega_{S220}^{(1)}$ | `S220 hdiff` | `gres` |")
        lines.append("|---|---:|---|---:|---:|---:|---:|---:|")
        for th in ["dCS", "sGB"]:
            for ak in sorted(conv["qnm"][th].keys(), key=float):
                for rk in sorted(conv["qnm"][th][ak].keys(), key=lambda s: (int(s.split('_')[0][1:]), int(s.split('_')[1][1:]))):
                    e = conv["qnm"][th][ak][rk]
                    hd = "-" if e["S220_husken_diff"] is None else f"{e['S220_husken_diff']:.2e}"
                    lines.append(
                        f"| {th} | {ak} | ({e['N']},{e['K']}) | {fmt_c(e['grav']['220_A']['dw_total'],6)} | "
                        f"{fmt_c(e['grav']['220_P']['dw_total'],6)} | {fmt_c(e['scalar']['220']['dw_total'],6)} | "
                        f"{hd} | {e['scalar']['220']['grav_resp_res']:.1e} |"
                    )

    out_path = DATA / "tables.md"
    out_path.write_text("\n".join(lines) + "\n")
    print(f"Wrote {out_path} ({len(lines)} lines)")


if __name__ == "__main__":
    main()
