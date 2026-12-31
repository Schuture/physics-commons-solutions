"""Generate numerical Markdown tables from the saved calculations.

Default mode only checks that solution.md has the current tables. With
--write, replace content strictly between the corresponding HTML markers.
"""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def fmt(x, digits=3):
    if .01 <= x < 1.e3:
        return f"{x:.{digits}g}"
    f, e = f"{x:.{digits-1}e}".split("e")
    return r"$%s\times10^{%d}$" % (f, int(e))


def title(name):
    units = {"0.1meV": "0.1 meV", "1meV": "1 meV", "1eV": "1 eV", "1keV": "1 keV",
             "1MeV": "1 MeV", "1GeV": "1 GeV"}
    return units[name]


def escape_table(s):
    lines = [r"| $\mu$ | $\beta_m$ | $\tau_N^\odot$ | $\tau_N^{\rm HB}$ | $\tau_N^{\rm SN}$ | Sun | HB | SN interval (GeV) |",
             "|---|---:|---:|---:|---:|:---:|:---:|---:|"]
    for name, tbl in s["benchmarks"].items():
        for r in tbl.values():
            p = r["pair_prod"]
            depths = [fmt(p[star]["tau_N"], 4 if .01 < p[star]["tau_N"] < 1000 else 3)
                      for star in ("sun", "hb", "sn")]
            keep = ["✓" if p[star]["window_GeV"] else "—" for star in ("sun", "hb")]
            sn = p["sn"]["window_GeV"]
            interval = f"({sn[0]:.1f}, {sn[1]:.0f})" if sn else "—"
            fields = [title(name), fmt(r["beta_m"], 4), *depths, *keep, interval]
            lines.append("| " + " | ".join(fields) + " |")
    return "\n".join(lines)


def chameleon_table(c):
    lines = [r"| $\Lambda$ | $n$ | $m_{\odot,c}$ (eV) | $m_{\rm HB}$ (eV) | Solar | HB | CAST proxy |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for tag, table in c["benchmarks"].items():
        for r in table.values():
            n = r["n"]
            label = "2.4 meV" if tag == "2.4meV" else r"$1\,\mu{\rm eV}$"
            if n == -4:
                label = "any"
            nlabel = {.5:"$1/2$", 2./3.:"$2/3$", 1.:"1 (reference)"}.get(n, f"{n:g}")
            if n == -4:
                nlabel = "$-4$"
            mg = [f"{r[k]*1.e-9:.4g}" if r[k] else "—"
                  for k in ("Mg_sol_GeV", "Mg_hb_GeV", "Mg_cast_GeV")]
            if tag=="1ueV" and n==3.:
                mg[0] = f"{r['Mg_primakoff_only_GeV']*1.e-9:.4g} (P only)"
                mg[2] = "—*"
            fields = [label, nlabel, fmt(r["m_core_eV"], 4), fmt(r["m_hb_eV"], 4), *mg]
            lines.append("| " + " | ".join(fields) + " |")
    return "\n".join(lines)


def linear_table(s):
    lines = [r"| $\mu$ | $\beta_m$ | Shell | Full Sun | HB | CAST proxy |",
             "|---|---:|---:|---:|---:|---:|"]
    for name, table in s["benchmarks"].items():
        rows = list(table.values())
        if name == "1meV":
            rows.insert(0, s["reference_1meV_bm1e15"])
        for row in rows:
            if row["log10_bg_full"] is None:
                continue
            beta = "$10^{15}$" if row["beta_m"]==1.e15 else fmt(row["beta_m"], 4)
            levels = [f"{row[k]:.3f}" if row[k] is not None else "—"
                      for k in ("log10_bg_tach","log10_bg_full","log10_bg_hb","log10_bg_cast")]
            lines.append("| " + " | ".join([title(name), beta, *levels]) + " |")
    return "\n".join(lines)


def linear_convergence_table(c, s):
    lines = [r"| $N_r$ | $N_\omega$ | $N_z$ | $\omega_{\max}$ (keV) | $M_\gamma^\odot/(10^9\,{\rm GeV})$ | $\log_{10}D$ | Near transition $\log_{10}D$ |",
             "|---:|---:|---:|---:|---:|---:|---:|"]
    for a, b in zip(c["convergence"],s["convergence"],strict=True):
        grid = ["N_r","N_w","N_GL","wmax_keV"]
        if any(a[k] != b[k] for k in grid):
            raise ValueError("Inconsistent grids")
        fields = [str(a[k]) for k in grid]
        fields.append(f"{a['Mg_sol_GeV']*1.e-9:.6f}")
        fields.extend([f"{b[key]['log10_bg_full']:.6f}" for key in ("reference","near_tach")])
        lines.append("| " + " | ".join(fields) + " |")
    return "\n".join(lines)


def pair_convergence_table(s):
    lines = [r"| $N_p$ | $N_z$ | $p_{\max}/T$ | MB error | Bose error | $A_\gamma$ at $\omega_p/T=0.3$ | $M_{\rm hi}^{\rm SN}$ (GeV) |",
             "|---:|---:|---:|---:|---:|---:|---:|"]
    for r in s["normalization"]["quadrature"]:
        fields = [f"{r[k]:g}" for k in ("N_p","N_cos","pmax_over_T")]
        # Report tolerances, allowing for variations of order roundoff.
        for k in ("MB_rel_error","BE_rel_error"):
            if r[k] >= 1.e-11:
                raise ValueError("Massless pair check")
            fields.append(r"$<10^{-11}$")
        fields += [f"{r['BE_SN_cm']:.10f}", f"{r['Mg_SN_cm_GeV']:.6f}"]
        lines.append("| " + " | ".join(fields) + " |")
    return "\n".join(lines)


def radial_table(s):
    lines = [r"| $N_r$ | $N_p$ | $N_z$ | Direct Sun (GeV) | HB (GeV) |",
             "|---:|---:|---:|---:|---:|"]
    for row in s["pair_convergence"]:
        fields = [str(row[k]) for k in ("N_r","N_p","N_cos")]
        fields.extend(f"{row[k]:.6f}" for k in ("Mg_sun_GeV","Mg_hb_GeV"))
        lines.append("| " + " | ".join(fields) + " |")
    return "\n".join(lines)


def coefficient_table(s):
    n = s["normalization"]
    lines = [r"| Massless gas | $A_C$ | $A_\gamma$ |", "|---|---:|---:|"]
    for label, key, law in [
        ("OP Eq. (3.10)", "OP_eq3.10", r"\pi\zeta(3)/63"),
        ("This integral, Maxwell–Boltzmann", "MB", r"3/(2\pi^5)"),
        ("This integral, Bose–Einstein", "BE", r"3\zeta(4)\zeta(5)/(2\pi^5)")]:
        ac = n["coefficient_C_"+key]
        ag = n["coefficient_Mgamma_"+key]
        lines.append(f"| {label} | \u0024{law}={ac:.6g}\u0024 | {ag:#.6g} |")
    return "\n".join(lines)


def sn_levels(s):
    n = s["normalization"]
    lines = [r"| Inputs held at the same specific loss cut | $M_{\rm hi}$ (TeV) |", "|---|---:|"]
    for label, key in [("OP (3.10) coefficient inserted into our unit conversion", "OP_coefficient_same_cgs"),
                       ("Two independent, massless Boltzmann photons", "MB_massless"),
                       ("Massless Bose photons", "BE_massless")]:
        lines.append(f"| {label} | {n['Mg_SN_'+key+'_GeV']*1.e-3:.3f} |")
    row = n["quadrature"][1]
    for label, key in [(r"Bose photons, $\omega_p=9$ MeV, CM transverse", "cm"),
                       ("Same mass, fluid-frame transverse", "fluid")]:
        a = row["BE_SN_"+key]
        level = row["Mg_SN_"+key+"_GeV"]*1.e-3
        lines.append(rf"| {label}, $A_\gamma={a:.7f}$ | {level:.3f} |")
    return "\n".join(lines)


def prior_pair_table(s):
    pc = s["prior_comparisons"]
    pub = pc["published_in_Mgamma_GeV"]
    bd = pc["breakdown"]
    lines = [
        r"| Source | Prior bound ($M_\gamma$, GeV) | MB, $\omega_p=0$ | BE, $\omega_p=0$ | BE + $\omega_p$ (CM) | Fluid test |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    rows = [
        ("SN1987A",
         f"OP {pub['OP_SN_quoted']:.0f} ({pub['OP_SN_eq3.10_recomputed']:.0f}); "
         f"Cox {pub['Cox_SN']:.0f}; Gan {pub['Gan_SN']:.0f}", "sn", ".0f"),
        ("HB", f"Cox {pub['Cox_HB']:.1f}; Gan {pub['Gan_HB']:.1f}", "hb", ".2f"),
        ("RG (diag.)", f"Gan {pub['Gan_RG']:.1f}", "rg_diagnostic", ".2f"),
        ("Sun (AGSS09)", "—", "sun", ".2f"),
    ]
    for label, prior, key, fspec in rows:
        b = bd[key]
        vals = [f"{b[k]:{fspec}}" for k in
                ("MB_massless_GeV", "BE_massless_GeV", "BE_wp_cm_GeV", "BE_wp_fluid_GeV")]
        lines.append("| " + " | ".join([label, prior, *vals]) + " |")
    return "\n".join(lines)


def column_table(s):
    lines = [r"| Source | Core $T$ | Core $\rho$ ($\rm g\,cm^{-3}$) | Path | Column ($\rm g\,cm^{-2}$) | $\beta_N$ | $G$ (GeV) |",
             "|---|---:|---:|---|---:|---:|---:|"]
    for key,label in [("sun","Sun"),("hb","HB"),("sn","SN1987A")]:
        op = s["opacities"][key]
        m = s["meta"]
        if key == "sun":
            T = f"{op['E_phi_typ_eV']/2.7/1.e3:.3f} keV"
            rho = fmt(m["rho_core_g_cm3"],4)
            path = r"center to $0.985 R_\odot$"
            column = fmt(op["column_g_cm2"],5)
        else:
            env = m[key.upper()]
            T = f"{env['T_eV']/1.e3:g} keV" if key == "hb" else f"{env['T_eV']/1.e6:g} MeV"
            rho = fmt(env["rho_g_cm3"],1).replace(r"1\times10", "10")
            path = fmt(env["R_cm"],1)+" cm" if key=="hb" else f"{env['R_cm']/1.e5:g} km"
            column = fmt(op["column_g_cm2"],1)
        precision = 4 if key=="sun" else 5
        fields = [label,T,rho,path,column,fmt(op["beta_m_tauN1"],5),
                  f"{op['Mg_tauGamma1_GeV']:.{precision}g}"]
        lines.append("| " + " | ".join(fields) + " |")
    return "\n".join(lines)


def worked_table(t):
    c, s = t["chameleon"], t["symmetron"]
    probes = ("sun","hb")
    lines = [r"| Parameters | Tested $M_\gamma$ (GeV) | Sun edge (GeV) | HB edge (GeV) | SN pair (GeV) |",
             "|---|---:|---:|---:|---:|"]
    nc = r"$n=%g,\ \Lambda=%g$ meV, $\beta_m=%g$" % (c["n"], c["Lambda_eV"]*1e3,c["beta_m"])
    ns = r"$\mu=%g$ meV, $\beta_m=%s$, $\lambda=10^{%d}$" % (
        s["mu_eV"]*1e3, fmt(s["beta_m"],4).strip("$"), int(f"{s['lambda']:e}".split("e")[1]))
    if c["test_start_GeV"] != 1.e9 or s["test_start_GeV"] != 100. or s["lambda"] != 1.e-16:
        raise ValueError("Check the example domain and parameter labels")
    lo, hi = s["sn_pair_window_GeV"]
    cm = [fmt(c["edges_GeV"][k],4) for k in probes]
    sm = [f"{s['linear_edges_GeV'][k]:.0f}" for k in probes]
    lines.append("| " + " | ".join([nc, r"$\ge10^9$", *cm, "—"]) + " |")
    lines.append("| " + " | ".join([ns, r"$\ge100$", *sm, f"$({lo:.0f},{hi:.0f})$"]) + " |")
    return "\n".join(lines)


def check_tables(write=False):
    s = json.loads((HERE/"results"/"symmetron_results.json").read_text())
    path = HERE/"solution.md"
    text = path.read_text()
    c = json.loads((HERE/"results"/"chameleon_results.json").read_text())
    worked = json.loads((HERE/"results"/"transparent_benchmarks.json").read_text())
    tables = {"column-table":column_table(s), "coefficient-table": coefficient_table(s), "sn-levels": sn_levels(s),
              "prior-pair-table": prior_pair_table(s),
              "worked-table": worked_table(worked), "chameleon-table": chameleon_table(c), "linear-table": linear_table(s),
              "escape-table": escape_table(s), "linear-convergence": linear_convergence_table(c,s),
              "pair-convergence": pair_convergence_table(s), "radial-table": radial_table(s)}
    for tag, table in tables.items():
        left = f"<!-- {tag} -->\n"
        right = f"\n<!-- /{tag} -->"
        head, rest = text.split(left)
        old, tail = rest.split(right)
        if not write and old != table:
            raise ValueError(f"Stale table {tag}")
        text = head + left + table + right + tail
    if write:
        path.write_text(text)
    print(f"{len(tables)} Markdown tables match the saved results.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    check_tables(parser.parse_args().write)
