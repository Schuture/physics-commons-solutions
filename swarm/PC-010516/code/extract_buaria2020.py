"""Extract compensated 3D kinetic energy spectra from Buaria & Sreenivasan (2020)
arXiv:2004.06274 spectra.eps (MATLAB vector PostScript) and compute Lc_Eul/eta and c0."""
import re, json, math
import numpy as np

eps_path = ".tmp/src_2004.06274/spectra.eps"
with open(eps_path, "r") as f:
    s = f.read()

body = s[s.find("%%EndProlog"):]

# 1. Inspect axis lines & major ticks
# Collect all 2-point vertical/horizontal segments before line 1250 (frame & ticks)
pre = "\n".join(s.splitlines()[:1245])
segs = re.findall(r"([-+]?\d*\.?\d+)\s+([-+]?\d*\.?\d+)\s+M\s+([-+]?\d*\.?\d+)\s+([-+]?\d*\.?\d+)\s+L", pre)
xs_box, ys_box = set(), set()
xticks_major, yticks_major = [], []
for x1, y1, x2, y2 in segs:
    x1, y1, x2, y2 = float(x1), float(y1), float(x2), float(y2)
    if abs(x1 - x2) < 1e-3:
        xs_box.add(round(x1, 3))
        if abs(abs(y1 - y2) - 4.29) < 0.1 and max(y1, y2) > 350:
            xticks_major.append(x1)
    if abs(y1 - y2) < 1e-3:
        ys_box.add(round(y1, 3))

x_left = min(xs_box)
segs_all = re.findall(r"([-+]?\d*\.?\d+)\s+([-+]?\d*\.?\d+)\s+M\s+([-+]?\d*\.?\d+)\s+([-+]?\d*\.?\d+)\s+L", body)
for x1, y1, x2, y2 in segs_all:
    x1, y1, x2, y2 = float(x1), float(y1), float(x2), float(y2)
    if abs(y1 - y2) < 1e-3 and abs(min(x1, x2) - x_left) < 0.1 and abs(abs(x1 - x2) - 4.29) < 0.1:
        yticks_major.append(y1)
x_right = max(xs_box)
y_top = min(ys_box)    # EPS flipped Y: smaller y_eps = larger data value
y_bot = max(ys_box)
xticks_major = sorted(set(round(v, 4) for v in xticks_major))
yticks_major = sorted(set(round(v, 4) for v in yticks_major))
print("Frame:", x_left, x_right, y_top, y_bot)
print("Major x ticks (EPS):", xticks_major)
print("Major y ticks (EPS):", yticks_major)

# Compute linear map: log10(k*eta) vs x_eps; log10(y) vs y_eps
# Print spacings to confirm decades!
print("dx ticks:", np.diff(xticks_major))
print("dy ticks:", np.diff(yticks_major))
# Also check exact y-axis frame labels by reading text positions
for m in re.finditer(r"\[1 0 0 1 ([\d.]+) ([\d.]+)\] CT.*?\(([^)]*)\)\s*t", s, re.S):
    if len(m.group(3)) <= 4:
        pass
txt_blocks = re.findall(r"\[1 0 0 1 ([\d.]+) ([\d.]+)\] CT\s*\n(?:.*?\n){0,15}?\(([^)]+)\)\s*t", s)
print("Sample positioned texts:", txt_blocks[:20])

# Map x ticks: texts are 10^-3, 10^-2, 10^-1, 10^0, 10^1 => 5 decades!
# Verify (x_right - x_left) / dx ~ 4 decades:
x_span = x_right - x_left
print("x_span:", x_span, "x_ticks:", xticks_major)
# Fit log10(x) = a_x * x_eps + b_x using major ticks [-3, -2, -1, 0, 1]
assert len(xticks_major) == 5, f"Expected 5 x ticks, got {xticks_major}"
logx_ticks = np.array([-3.0, -2.0, -1.0, 0.0, 1.0])
ax, bx = np.polyfit(xticks_major, logx_ticks, 1)
print(f"x map: ax={ax:.10f}, bx={bx:.10f}, max_resid={np.max(np.abs(ax*np.array(xticks_major)+bx - logx_ticks)):.2e}")
print(f"x range: k*eta in [{10**(ax*x_left+bx):.6g}, {10**(ax*x_right+bx):.6g}]")

# Check y ticks: texts are 10^-10, 10^-5, 10^0 => 3 major ticks!
# Wait: y_bot corresponds to smallest value! Check frame limits around ticks:
print("y_top, y_bot:", y_top, y_bot, "y_ticks:", yticks_major)
if len(yticks_major) == 3:
    # Larger y_eps => smaller value (because of [1 0 0 -1 0 420] CT)
    logy_ticks = np.array([0.0, -5.0, -10.0])  # ascending y_eps = descending value
    ay, by = np.polyfit(yticks_major, logy_ticks, 1)
    print(f"y map: ay={ay:.10f}, by={by:.10f}, max_resid={np.max(np.abs(ay*np.array(yticks_major)+by - logy_ticks)):.2e}")
    print(f"y range: [{10**(ay*y_bot+by):.6g}, {10**(ay*y_top+by):.6g}]")
else:
    raise RuntimeError(f"Unexpected yticks: {yticks_major}")

# Extract the 5 colored spectrum stroke blocks (matching exact MATLAB default color cycle)
targets = [
    ("R140",  ("0", "0.447", "0.741")),
    ("R240",  ("0.851", "0.325", "0.098")),
    ("R390",  ("0.929", "0.694", "0.125")),
    ("R650",  ("0.494", "0.184", "0.557")),
    ("R1300", ("0.467", "0.675", "0.188")),
]
blocks = re.split(r"\bS\b", body)
curves = {}
for name, col in targets:
    found = None
    for b in blocks:
        rc = re.findall(r"([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+RC", b)
        pts = re.findall(r"([-+]?\d*\.?\d+)\s+([-+]?\d*\.?\d+)\s+[ML]\b", b)
        if rc and rc[-1] == col and len(pts) > 200:
            found = np.array([[float(x), float(y)] for x, y in pts])
            break
    assert found is not None, f"Curve {name} not found"
    # Note: convert EPS coordinates to (k*eta, y_comp)
    keta = 10.0 ** (ax * found[:, 0] + bx)
    yval = 10.0 ** (ay * found[:, 1] + by)
    # Sort by keta and keep only inside clip box [x_left, x_right] x [y_top, y_bot]
    mask = (keta > 0) & (np.isfinite(yval))
    order = np.argsort(keta[mask])
    keta = keta[mask][order]
    yval = yval[mask][order]
    # Also check raw unclipped endpoints
    curves[name] = (keta, yval)
    print(f"{name:6s}: n={len(keta):4d}, keta=[{keta[0]:.5f}, {keta[-1]:.4f}], y_max={yval.max():.4f}, y(keta~0.03)={np.interp(0.03, keta, yval):.4f}, y(keta~0.1)={np.interp(0.1, keta, yval):.4f}")

# Check exact normalization! Remember compensated spectrum E_comp(x) = E(k) * k^(5/3) * eps^(-2/3)
# So E*(x) = E_comp(x) * x^(-5/3), and 2 * int x^2 E*(x) dx = 2 * int x^(1/3) E_comp(x) dx == 1.000!
print("\n=== Normalization & Lc_Eul/eta checksums ===")
out_rows = []
for name, (ke, yc) in curves.items():
    # Filter to unique sorted ke, exclude noisy/aliased tail right at Nyquist? Check last few points first!
    # Check if curve curves back UP at the very end (aliasing pileup in EPS)!
    E_star = yc * (ke ** (-5.0 / 3.0))
    # Integrate on observed range (check tail contribution below ke[0] assuming plateau yc[0])
    ke_ir = np.geomspace(1e-5, ke[0], 2000)
    yc_ir = np.full_like(ke_ir, yc[0])
    # Also integrate with ke_max clipped just before any turn-up
    d_raw = 2.0 * np.trapezoid(ke**2 * E_star, ke)
    d_ir  = 2.0 * np.trapezoid(ke_ir**(1.0/3.0) * yc_ir, ke_ir)
    # Test pure uncompensated too (just in case y_axis is k^2 E? No, y_max ~ 2.0 means E_comp = k^(5/3) E eps^(-2/3)!)
    # Compute I1 = int x * E*(x) dx = int x^(-2/3) yc dx
    i1_obs = np.trapezoid(ke * E_star, ke)
    i1_ir  = np.trapezoid(ke_ir**(-2.0/3.0) * yc_ir, ke_ir)
    # Check with K41 constant C_K = 1.6 on IR instead of yc[0]
    i1_ir_16 = np.trapezoid(ke_ir**(-2.0/3.0) * 1.6, ke_ir)
    d_ir_16  = 2.0 * np.trapezoid(ke_ir**(1.0/3.0) * 1.6, ke_ir)

    i2_tot = 0.5 * (d_raw + d_ir)
    i1_tot = i1_obs + i1_ir
    c0_obs = (math.pi / 16.0) * (i1_obs / (0.5 * d_raw))
    c0_tot = (math.pi / 16.0) * (i1_tot / i2_tot)
    c0_16  = (math.pi / 16.0) * ((i1_obs + i1_ir_16) / (0.5 * (d_raw + d_ir_16)))
    # Also check clipping at keta <= 2.95 (matched cutoff across all 5!)
    m_cut = ke <= 2.95
    i1_cut = np.trapezoid(ke[m_cut] * E_star[m_cut], ke[m_cut]) + i1_ir
    i2_cut = np.trapezoid(ke[m_cut]**2 * E_star[m_cut], ke[m_cut]) + 0.5 * d_ir
    c0_cut = (math.pi / 16.0) * (i1_cut / i2_cut)
    # Check peak of E_comp and value at keta=1, 2
    print(f"{name:6s}: 2*int(x^2 E*)={d_raw:.4f} (+IR={d_ir:.4f}, tot={d_raw+d_ir:.4f}) | "
          f"IR_frac_I1={i1_ir/i1_tot:.4f} | "
          f"Lc/eta(obs)={10*c0_obs:.3f}, Lc/eta(+IR)={10*c0_tot:.3f}, Lc/eta(+1.6IR)={10*c0_16:.3f}, Lc/eta(ke<=2.95)={10*c0_cut:.3f} | "
          f"c0={c0_tot:.4f} | y(1)={np.interp(1.0,ke,yc):.4f}, y(2)={np.interp(2.0,ke,yc):.4f}")
    # Save CSV
    np.savetxt(f"work/PC-010516/buaria2020_{name}.csv", np.column_stack([ke, yc, E_star]),
               delimiter=",", header="k_eta,E_comp,E_kolm", comments="")
    out_rows.append({
        "run": name,
        "R_lambda": int(name[1:]),
        "n_pts": int(len(ke)),
        "keta_min": float(ke[0]),
        "keta_max": float(ke[-1]),
        "diss_obs": float(d_raw),
        "diss_ir_const": float(d_ir),
        "diss_total": float(d_raw + d_ir),
        "IR_frac_I1": float(i1_ir / i1_tot),
        "Lc_over_eta_obs": float(10 * c0_obs),
        "Lc_over_eta_tot": float(10 * c0_tot),
        "Lc_over_eta_cut295": float(10 * c0_cut),
        "c0_tot": float(c0_tot),
        "y_at_1": float(np.interp(1.0, ke, yc)),
        "y_at_2": float(np.interp(2.0, ke, yc)),
    })

with open("work/PC-010516/buaria2020_summary.json", "w") as f:
    json.dump(out_rows, f, indent=2)
