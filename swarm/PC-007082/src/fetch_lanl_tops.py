"""Fetch real gray Rosseland, Planck, and free-electron opacity tables from the public
Los Alamos National Laboratory TOPS/OPLIB web service (https://aphysics2.lanl.gov/apps/)
for AGN gas mixtures Z = 0.0, 0.1, 1.0, 3.0, 5.0 Z_sun (GS98-like H, He, C, N, O, Ne, Mg, Si, S, Fe).
"""

import html as html_lib
import os
import re
import time
import urllib.parse
import urllib.request
import numpy as np

KEV_TO_K = 1.160451812e7

SOLAR_Z_MASS = {
    "c": 0.0029, "n": 0.00084, "o": 0.0076, "ne": 0.0017,
    "mg": 0.00064, "si": 0.00070, "s": 0.00037, "fe": 0.00130,
}
Z_SUN_SUM = sum(SOLAR_Z_MASS.values())


def build_mixture_str(z_mult):
    z_tot = z_mult * Z_SUN_SUM
    x_h = (1.0 - z_tot) * 0.75
    y_he = (1.0 - z_tot) * 0.25
    parts = [f"{x_h:.5f} h", f"{y_he:.5f} he"]
    if z_mult > 0.0:
        for el, mf in SOLAR_Z_MASS.items():
            parts.append(f"{mf * z_mult:.6f} {el}")
    return " ".join(parts)


def fetch_tops_gray(z_mult, rlow="1.e-14", rup="1.e-6", nr="17", tlow="0.0005", tup="0.25"):
    mix = build_mixture_str(z_mult)
    data = {
        "userid": "ada", "pageid": "formpage", "idnumber": "19000", "numhits": "1", "unique": "",
        "lib": "any", "fractype": "mass", "isotope": "noniso",
        "mixture": mix, "mixname": "agnmix",
        "tgrid": "range", "temps": "1.", "tlow": tlow, "tup": tup, "nthin": "10",
        "rgrid": "range", "dens": "1.", "rlow": rlow, "rup": rup, "nr": nr, "rspace": "log",
        "egrid": "range", "energies": ".1 1. 10.", "egplow": ".001", "egphigh": "300.", "ngpengs": "33",
        "espace": "log", "plasnu": "on", "datype": "gray",
    }
    req1 = urllib.request.Request(
        "https://aphysics2.lanl.gov/submit",
        data=urllib.parse.urlencode(data).encode("utf-8"), method="POST",
    )
    req1.add_header("Referer", "https://aphysics2.lanl.gov/apps/")
    with urllib.request.urlopen(req1, timeout=60) as r:
        summary_html = r.read().decode("utf-8", "ignore")

    m_form = re.search(r'<form[^>]*action="\./results"[^>]*>(.*?)</form>', summary_html, re.S | re.I)
    if not m_form:
        raise RuntimeError(f"No ./results form found for Z={z_mult}")
    fdict = {}
    for inp in re.finditer(r"<input[^>]*>", m_form.group(1), re.I):
        mn = re.search(r'name="([^"]+)"', inp.group(0), re.I)
        mv = re.search(r'value="([^"]*)"', inp.group(0), re.I)
        if mn and mv:
            fdict[mn.group(1)] = html_lib.unescape(mv.group(1))
    req2 = urllib.request.Request(
        "https://aphysics2.lanl.gov/results",
        data=urllib.parse.urlencode(fdict).encode("utf-8"), method="POST",
    )
    req2.add_header("Referer", "https://aphysics2.lanl.gov/submit")
    with urllib.request.urlopen(req2, timeout=90) as r:
        res_html = r.read().decode("utf-8", "ignore")
    tmp_dir = os.environ.get("TMPDIR", ".tmp")
    os.makedirs(tmp_dir, exist_ok=True)
    raw_p = os.path.join(tmp_dir, f"tops_res_z{str(z_mult).replace('.', 'p')}.html")
    with open(raw_p, "w") as f:
        f.write(res_html)
    return res_html, raw_p


def parse_tops_html(res_html):
    body = re.sub(r"<br\s*/?>", "\n", res_html, flags=re.I)
    body = re.sub(r"<[^>]+>", " ", body)
    body = html_lib.unescape(body).replace("\xa0", " ")
    t_vals, rho_vals, kR_vals, kP_vals, nfree_vals = [], [], [], [], []
    cur_t = None
    in_data = False
    for line in body.splitlines():
        s = line.strip()
        if "Rosseland and Planck opacities" in s:
            in_data = True
            continue
        if not in_data:
            continue
        mt = re.search(r"T=\s*([0-9.eE+\-]+)", s, re.I)
        if mt:
            cur_t = float(mt.group(1))
            continue
        if cur_t is not None:
            toks = s.split()
            if len(toks) >= 4:
                try:
                    rho, kr, kp, nf = [float(toks[i]) for i in range(4)]
                    if rho > 0 and kr > 0 and kp > 0:
                        t_vals.append(cur_t * KEV_TO_K)
                        rho_vals.append(rho)
                        kR_vals.append(kr)
                        kP_vals.append(kp)
                        nfree_vals.append(nf)
                except ValueError:
                    pass
    if not t_vals:
        idx = body.find("Rosseland and Planck")
        raise RuntimeError("Parse failed. Snippet:\n" + body[max(0, idx):idx + 1200])
    Tu = np.sort(np.unique(t_vals))
    Ru_raw = np.array(rho_vals)
    # Note TOPS adjusts boundary densities slightly at high T; group onto nearest requested log-grid!
    R_grid = np.geomspace(1e-14, 1e-6, 17)
    kR = np.full((len(Tu), len(R_grid)), np.nan)
    kP = np.full((len(Tu), len(R_grid)), np.nan)
    nf_g = np.full((len(Tu), len(R_grid)), np.nan)
    ti = {v: i for i, v in enumerate(Tu)}
    for tv, rv, kr, kp, nf in zip(t_vals, rho_vals, kR_vals, kP_vals, nfree_vals):
        ir = int(np.argmin(np.abs(np.log10(R_grid) - np.log10(rv))))
        kR[ti[tv], ir] = kr
        kP[ti[tv], ir] = kp
        nf_g[ti[tv], ir] = nf
    return Tu, R_grid, kR, kP, nf_g


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.path.join(base_dir, "data")
    os.makedirs(data_dir, exist_ok=True)
    z_list = [0.0, 0.1, 1.0, 3.0, 5.0]
    save_dict = {"z_list": np.array(z_list), "z_sun_sum": np.array([Z_SUN_SUM])}
    for zm in z_list:
        print(f"Fetching LANL TOPS gray table for Z={zm} Z_sun ...")
        ht, rp = fetch_tops_gray(zm)
        Tu, Ru, kR, kP, nf = parse_tops_html(ht)
        ir = int(np.argmin(np.abs(Ru - 1e-10)))
        kes = 0.2 * (1.0 + (1.0 - zm * Z_SUN_SUM) * 0.75)
        it_fe = int(np.argmin(np.abs(Tu - 1.74e5)))
        # Find local peak in [1e5, 4e5] K (iron opacity bump)
        fe_mask = (Tu >= 1.0e5) & (Tu <= 4.0e5)
        fe_sub = np.where(fe_mask, kR[:, ir], -1.0)
        ipk = int(np.argmax(fe_sub))
        print(f"  OK: {len(Tu)} T [{Tu[0]:.0f}..{Tu[-1]:.0f} K] x {len(Ru)} rho [{Ru[0]:.1e}..{Ru[-1]:.1e}], NaN={np.sum(np.isnan(kR))}")
        print(f"    @ rho=1e-10, T={Tu[it_fe]:.0f} K: kR={kR[it_fe,ir]:.3f} ({kR[it_fe,ir]/kes:.2f}x k_es) | Fe-bump peak @ T={Tu[ipk]:.0f} K: kR={kR[ipk,ir]:.3f} ({kR[ipk,ir]/kes:.2f}x k_es), kP={kP[ipk,ir]:.2f}")
        tag = f"z{str(zm).replace('.', 'p')}"
        save_dict[f"T_{tag}"] = Tu
        save_dict[f"rho_{tag}"] = Ru
        save_dict[f"kR_{tag}"] = kR
        save_dict[f"kP_{tag}"] = kP
        save_dict[f"nf_{tag}"] = nf
        time.sleep(0.5)
    out_path = os.path.join(data_dir, "tops_tables.npz")
    np.savez_compressed(out_path, **save_dict)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
