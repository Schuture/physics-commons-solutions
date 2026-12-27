#!/usr/bin/env python3
"""Render the solution tables and check the solution, issue and review reply against results_data.json."""

import argparse
import json
from fractions import Fraction
from pathlib import Path


def table(header, rows, *, rule=None, right=False):
    columns = header.split(" | ")
    rule = rule or ("|---:" if right else "|---") + "|---:" * (len(columns) - 1) + "|"
    lines = [f"| {header} |", rule]
    for row in rows:
        if len(row) != len(columns):
            raise ValueError(f"column mismatch for {row[0]}")
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines)


def label(b):
    return b["label"].split()[0].removeprefix("M1-")


def pair(p, n, digits=5):
    return f"$({p:.{digits}f},{n:.{digits}f})$"


def summary(rows):
    lookup = {label(b): b for b in rows}
    names = ("B3", "B2")
    head = "Derivative diagnostic | " + " | ".join(
        f"{name} ({lookup[name]['m_a_meV']:.1f} meV)" for name in names
    )
    fields = [
        (r"Vacuum, relative to $3.6\times10^{-19}$", "g_tot_vac_sq_over_3p6em19"),
        (r"Peak with $A$ fixed at evolved vacuum values", "g_tot_peak_vac_alp_sq_over_3p6em19"),
        (r"Peak with both species in medium (default)", "g_tot_peak_sq_over_3p6em19"),
        (r"Conservative proxy", "g_tot_worst_medvac_over_3p6em19"),
        (r"Shell sum / vacuum KSVZ(15 meV), without $np$", "L_tot_pns_nonp_over_KSVZ15"),
        (r"Same shell comparison with schematic $np$", "L_tot_pns_np_over_KSVZ15"),
    ]
    return table(head, [(text, *(f"{lookup[name][key]:.3f}" for name in names)) for text, key in fields])


def spectrum(part2):
    """Check the two ends of each illustrative string against the spectrum."""
    assignments = (
        ("Q_12", r"Q_{1,2}", "a", "b"),
        ("Q_3", r"Q_3", "a", "b'"),
        ("u_c", r"u^c", "c", "a"),
        ("d_c", r"d^c", "c'", "a"),
        ("L_12", r"L_{1,2}", "b", "d"),
        ("L_3", r"L_3", "b'", "d"),
        ("e_c", r"e^c", "d", "c"),
        ("nu_c", r"\nu^c", "d", "c'"),
        ("Hu_1", r"H_u^{(1)}", "b", "c"),
        ("Hu_2", r"H_u^{(2)}", "b'", "c"),
        ("Hd_1", r"H_d^{(1)}", "c", "b"),
        ("Hd_2", r"H_d^{(2)}", "b", "c'"),
        ("Phi_bar", r"\bar\Phi", "b'", "b"),
    )
    fields = part2["charged_fields"]
    if set(fields) != {entry[0] for entry in assignments}:
        raise ValueError("Incomplete spectrum")
    rows = []
    for name, tex, first, last in assignments:
        copies, color, weak, *charges = fields[name]
        check = [0] * 4
        for end, orientation in ((first, 1), (last, -1)):
            check["abcd".index(end[0])] += -orientation if end.endswith("'") else orientation
        if check != charges:
            raise ValueError(f"Endpoint mismatch for {name}")
        a, _, c, d = charges
        y = Fraction(a - 3 * c + 3 * d, 6)
        rep = r"\bar3" if a < 0 else str(color)
        q = ",".join(map(str, charges))
        rows.append(
            (
                f"${tex}$",
                str(copies),
                f"$({rep},{weak})$",
                f"$({q})$",
                f"${y}$",
                f"${a + 3 * d}$",
                rf"${first}\to {last}$",
            )
        )
    return table(
        r"Field | Copies | $SU(3)\times SU(2)$ | $(Q_a,Q_b,Q_c,Q_d)$ | $Y$ | $3(B-L)$ | Ends",
        rows,
        rule="|---|---:|---|---|---:|---:|---|",
    )


def science(x):
    mantissa, exponent = f"{x:.2e}".split("e")
    return rf"${mantissa}\times10^{{{int(exponent)}}}$"


def ancillary_tables(data):
    g, a = data["part1"], data["part2"]
    out = {}
    out["bins"] = table(
        r"$h^{1,1}$ bin | Trials | Negative | Mixed | Largest $R$ at tip | Largest $R$ on slices | Smallest sampled mixed $\tau_d$",
        [
            (
                "–".join(map(str, b["bin"])),
                str(b["n_base"]),
                str(b["n_neg_nhc"]),
                str(b["n_mix_nhc"]),
                f"{b['maxR_tip']:.4f}",
                f"{b['maxR_LP']:.4f}",
                f"{b['min_tau_mix_nhc']:.1f}",
            )
            for b in g["conv_h11"]
        ],
    )
    out["trials"] = table(
        r"First trials | Valid | Negative | Mixed | Largest $R$ at tip | Largest $R$ on slices",
        [
            (
                str(b["N_trials"]),
                str(b["n_valid"]),
                str(b["n_neg_nhc"]),
                str(b["n_mix_nhc"]),
                f"{b['maxR_tip']:.4f}",
                f"{b['maxR_LP']:.4f}",
            )
            for b in g["conv_N"]
        ],
        right=True,
    )
    out["mixed"] = table(
        r"Trial | $h^{1,1}$ | Divisor | $\tau_d$ | $\mathcal V$ | $t_C$ | Neighbor $\tau_j$ | $R$ | $R_{\rm exact}$",
        [
            (
                str(b["trial"]),
                str(b["h11"]),
                str(b["div"]),
                f"{b['tau_d']:.3f}",
                f"{b['V']:.2f}",
                f"{b['curve']['tc']:.2f}",
                f"{b['curve']['tau_j']:.2f}",
                f"{b['maxR_asym']:.4f}",
                f"{b['R_exact_at_V']:.4f}",
            )
            for b in g["mix_tuned_top3"]
        ],
        right=True,
    )
    out["spectrum"] = spectrum(a)
    scales = {1e4: "$10^4$", 1e6: "$10^6$", 1e7: "$10^7$", 4e9: r"$4\times10^9$"}
    out["gauge"] = table(
        r"$M_{\rm SUSY}$ (GeV) | $\alpha_3^{-1}$ | $\alpha_2^{-1}$ | $\alpha_Y^{-1}$ | $(\tau_c+\tau_d)/2$",
        [
            (scales[b["M_SUSY_GeV"]], *(f"{b[k]:.2f}" for k in ("a3_inv", "a2_inv", "aY_inv", "tau_cd_avg")))
            for b in a["rg_table"]
            if b["mu_GeV"] == 4e9
        ],
        right=True,
    )
    out["E3"] = table(
        r"$\tau$ | $\Lambda_{\rm E3}^4$ (GeV$^4$) | $\Lambda_{\rm E3}^4/\chi_{\rm QCD}$",
        [
            (str(b["tau"]), science(b["Lambda_E3_4_GeV4"]), science(b["ratio_to_QCD"]))
            for b in a["e3_table"]
            if b["tau"] in (16, 17, 20, 22, 22.8, 22.82, 67)
        ],
        right=True,
    )
    return out


def tables(data):
    mixes = data["part2"]["axion_benchmarks"]
    rows = data["part3"]["m1_table"]
    out = {"summary": summary(rows), **ancillary_tables(data)}
    out["mix"] = table(
        r"Point | $(f_3,f_b,f_c,f_d,v)$ | $\mathcal V/10^{16}$ | $\lvert t_{II}\rvert$ | $f_a$ | $m_a$ (meV) | $w_{\rm open}$ | $a_q$",
        [
            (
                label(b),
                "(" + ", ".join(f"{x / 1e8:g}" for x in b["f_input_GeV"]) + ")",
                f"{b['volume'] / 1e16:.2f}",
                ", ".join(f"{x:.1f}" for x in b["t_II_implied"]),
                f"{b['f_a_GeV'] / 1e8:.5f}",
                f"{b['m_a_meV']:.2f}",
                f"{b['w_open']:.5f}",
                f"{b['aq_ALP1_GeVinv'] * 1e9:.6f}",
            )
            for b in mixes
        ],
    )
    out["quarks"] = table(
        r"Point | $\tan\beta$ | $C_{auu}^0$ | $C_{add}^0$ | $u_a$ | $d_a=s_a$ | $(c_p,c_n)_{\rm vac}$ | $(c_p,c_n)_{\rm pk}$",
        [
            (
                label(b),
                f"{b['tanb']:.4f}",
                *[f"{x:.5f}" for x in b["QCD_UV_udst"][:2]],
                *[f"{x:.5f}" for x in b["QCD_2GeV_uds"][:2]],
                pair(b["cp_vac"], b["cn_vac"]),
                pair(b["cp_peak"], b["cn_peak"]),
            )
            for b in rows
            if b["aq_ALP1_GeVinv"]
        ],
    )
    out["alp"] = table(
        r"Point | $u_A$ | $d_A=s_A$ | $(C_p,C_n)_{\rm vac}$ | $(C_p,C_n)_{\rm pk}$ | $G_{A,\rm vac}$ | $G_{A,\rm pk}$",
        [
            (
                label(b),
                *[f"{x:.5f}" for x in b["ALP1_2GeV_uds"][:2]],
                pair(b["Cp_ALP1_vac"], b["Cn_ALP1_vac"]),
                pair(b["Cp_ALP1_peak"], b["Cn_ALP1_peak"]),
                f"{1e10 * b['g_N_rss_res']:.4f}",
                f"{1e10 * b['g_N_rss_res_peak']:.4f}",
            )
            for b in mixes
        ],
    )
    out["density"] = table(
        r"$n/n_0$ | $g_A(n)/g_A(0)$ | $(c_p,c_n)$ | $(C_p,C_n)$ | $(c_p,c_n)$, quarter shift",
        [
            (
                f"{d['n_over_n0']:.2f}",
                f"{d['gA_park_ratio']:.3f}",
                pair(d["cp_park"], d["cn_park"], 4),
                pair(d["Cp_ALP1_park"], d["Cn_ALP1_park"], 4),
                pair(d["cp_quarter"], d["cn_quarter"], 4),
            )
            for d in data["part3"]["fd_table_b2"]
        ],
    )
    out["coupling"] = table(
        r"Point | $m_a$ (meV) | $R_{\rm vac}$ | $R_{\rm pk}^{A\,{\rm vac}}$ | $R_{\rm pk}$ | $R_{\rm cons}$ | $r_Q$",
        [
            (
                label(b),
                f"{b['m_a_meV']:.2f}",
                f"{b['g_tot_vac_sq_over_3p6em19']:.3f}",
                f"{b['g_tot_peak_vac_alp_sq_over_3p6em19']:.3f}",
                f"{b['g_tot_peak_sq_over_3p6em19']:.3f}",
                f"{b['g_tot_worst_medvac_over_3p6em19']:.3f}",
                f"{b['med_over_vac_ratio']:.3f}",
            )
            for b in rows
        ],
    )

    def shell_row(b):
        cells = [label(b)]
        for kernel in ("nonp", "np"):
            cells += [f"{b[f'L_{part}_pns_{kernel}_over_KSVZ15']:.4f}" for part in ("qcd", "alp1", "tot")]
        cells += [f"{b[f'L_tot_pns_{k}_vac_alp_over_KSVZ15']:.4f}" for k in ("nonp", "np")]
        return cells

    out["shell"] = table(
        r"Point | $Q_0$ | $A_0$ | Sum 0 | $Q_1$ | $A_1$ | Sum 1 | Fixed $A$, sum 0 | Fixed $A$, sum 1",
        [shell_row(b) for b in rows],
    )
    out["sensitivity"] = table(
        r"Point | $R_{\rm pk}(-0.3)$ | $R_{\rm pk}(+0.3)$ | $R_{\rm pk}$, quarter shift | Sum 0 at $-0.3$ | Sum 0 at $+0.3$",
        [
            (
                label(b),
                *[f"{v['peak_ratio']:.3f}" for v in b["sensitivity"]],
                *[f"{v['L_tot_nonp']:.3f}" for v in b["sensitivity"][:2]],
            )
            for b in rows
            if b["aq_ALP1_GeVinv"]
        ],
    )
    out["shift"] = table(
        r"Point | $f_a$ ($10^7$ GeV) | $m_a$ (meV) | $L_{\rm br}/L_\nu$ | At the two $f_\star$ endpoints | $L_{\rm br}$ ($10^{53}$ erg/s)",
        [
            (
                label(b),
                f"{b['f_a_GeV'] / 1e7:.3f}",
                f"{b['m_a_meV']:.2f}",
                f"{b['SSSW']['L_over_Lnu']:.2f}",
                ", ".join(f"{x:.2f}" for x in b["SSSW"]["L_over_Lnu_at_f_limit_endpoints"]),
                f"{b['SSSW']['L_erg_per_s'] / 1e53:.2f}",
            )
            for b in rows
            if label(b) in ("B2", "B3")
        ],
    )
    out["other"] = table(
        r"Point | $(E/N)_{\rm eff}$ | $g_{a\gamma}$ | $g_{ae}^{\gamma}$ | $\mathcal B_K$ | $g_{Ae}^{\gamma}$ | $(g_{A\gamma},g_{A_2\gamma})$",
        [
            (
                label(b),
                f"{b['E_over_N_eff']:.4f}",
                f"{b['g_agamma_GeVinv'] * 1e12:.2f}",
                f"{b['g_ae_1loop'] * 1e17:.2f}",
                f"{b['Br_K_pi_a_CKM'] * 1e10:.3f}",
                f"{a['g_ae_res_1loop'] * 1e17:.2f}" if a else "—",
                pair(a["g_agamma_ALP1_GeVinv"] * 1e12, a["g_agamma_ALP2_GeVinv"] * 1e12, 2) if a else "—",
            )
            for b, a in zip(rows, [None, *mixes, None])
        ],
    )
    return out


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--print", dest="show", action="store_true", help="print the tables instead of checking"
    )
    args = parser.parse_args()
    data = json.loads((root / "results_data.json").read_text(encoding="utf-8"))
    rendered = tables(data)
    if args.show:
        for name, value in rendered.items():
            print(name, value, "", sep="\n")
        return
    solution = (root / "solution.md").read_text(encoding="utf-8")
    missing = [k for k, v in rendered.items() if solution.count(v) != 1]
    issue = (root / "issue.md").read_text(encoding="utf-8")
    if issue.count(rendered["summary"]) != 1:
        missing.append("issue summary")
    reply = (root / "RESPONSE.md").read_text(encoding="utf-8")
    # The reply abbreviates the names, retaining the four coupling rows in order.
    reference = [line.rsplit("|", 3)[1:3] for line in rendered["summary"].splitlines()[:6]]
    reported = [line.rsplit("|", 3)[1:3] for line in reply.splitlines() if line.lstrip().startswith("|")]
    if reference != reported:
        missing.append("review reply")
    if missing:
        raise SystemExit(f"Tables missing, duplicated or stale: {', '.join(missing)}")
    print(f"{len(rendered)} solution tables, issue summary and reply table match results_data.json.")


if __name__ == "__main__":
    main()
