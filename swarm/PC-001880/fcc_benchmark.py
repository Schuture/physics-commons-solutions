#!/usr/bin/env python3
"""
Calibrate order parameters on monodisperse FCC / HCP and compute crystalline
packing benchmarks for the exact Jin & Yoshino P(D) ~ D^-3 (c = 0.45) distribution.
"""
import math, json
import numpy as np
from verify_cert import crystal_and_fractionation, check_pd, pairwise_geom

C_RATIO = 0.45

def make_fcc(n_cell=5, d_val=1.0, gap=1e-6):
    basis = np.array([[0,0,0], [0.5,0.5,0], [0.5,0,0.5], [0,0.5,0.5]], dtype=np.float64)
    a = (d_val * math.sqrt(2.0)) * (1.0 + gap)
    pts = []
    for ix in range(n_cell):
        for iy in range(n_cell):
            for iz in range(n_cell):
                for b in basis:
                    pts.append((np.array([ix, iy, iz]) + b) * a)
    pos = np.array(pts)
    L = n_cell * a
    d = np.full(len(pos), d_val)
    return len(pos), L, pos, d

def make_hcp(nx=6, ny=6, nz=4, d_val=1.0, gap=1e-6):
    a = d_val * (1.0 + gap)
    c = a * math.sqrt(8.0 / 3.0)
    # Orthogonal supercell: x period = a, y period = a*sqrt(3), z period = c (4 atoms per orthorhombic cell)
    pts = []
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                # Layer A
                pts.append([ix*a, iy*a*math.sqrt(3), iz*c])
                pts.append([(ix+0.5)*a, (iy+0.5)*a*math.sqrt(3), iz*c])
                # Layer B shifted by (0, a/sqrt(3), c/2)
                pts.append([ix*a, (iy+1/3)*a*math.sqrt(3), (iz+0.5)*c])
                pts.append([(ix+0.5)*a, (iy+5/6)*a*math.sqrt(3), (iz+0.5)*c])
    pos = np.array(pts)
    # Note: verify_cert assumes cubic box; skip exact periodic Voronoi on non-cubic box, use cubic-approx check only if Lx=Ly=Lz
    # Instead, choose nx=8, ny=5, nz=5 -> Lx=8, Ly=8.66, Lz=8.16 (close enough? No, skip HCP Voronoi if non-cubic).
    return pos, (nx*a, ny*a*math.sqrt(3), nz*c)

def jy_diameters(N):
    dmin = (1.0 + C_RATIO) / 2.0
    u = (np.arange(N) + 0.5) / N
    d = dmin / np.sqrt(1.0 - u * (1.0 - C_RATIO**2))
    d /= np.mean(d)
    return d

def binary_crystal_phis():
    # Exact geometric packing fractions of binary hard spheres (radius ratio alpha = d_s / d_l <= 1)
    # 1. NaCl (rocksalt, 1:1, valid for alpha in [sqrt(2)-1, 1]):
    #    lattice constant a = d_l + d_s, 4 large + 4 small per cell -> phi = 2*pi*(1 + alpha^3)/(3*(1+alpha)^3)
    #    Wait: for alpha > sqrt(2)-1, large-large don't touch if alpha >= sqrt(2)-1 = 0.41421!
    def phi_nacl(a):
        al = max(a, math.sqrt(2) - 1)
        # Also if a > 1/sqrt(2)... wait small-large touch along axes (a_lat = d_l+d_s), large-large along face diag (a_lat/sqrt(2) >= d_l => 1+a >= sqrt(2) => a >= 0.41421)
        # Check for a=0.45: (1+0.45)/sqrt(2) = 1.0253 > 1, valid!
        return (2.0 * math.pi / 3.0) * (1.0 + al**3) / (1.0 + al)**3
    # 2. AlB2 (hexagonal, 1 large : 2 small):
    #    In-plane small-small touch: a = sqrt(3)*d_s? Actually hexagonal layer of large (a >= d_l), small at trigonal sites at distance a/sqrt(3) in xy, z=c/2.
    #    Small-large contact: (a/sqrt(3))^2 + (c/2)^2 = ((1+alpha)/2)^2.
    #    Large-large c-contact: c >= d_l.
    #    Small-small xy-contact: a/sqrt(3) >= d_s => a >= sqrt(3)*d_s.
    #    Choose a = max(d_l, sqrt(3)*d_s), c = max(d_l, 2*sqrt(((1+alpha)/2)^2 - a^2/3)).
    #    Wait: unit cell volume = (sqrt(3)/2) * a^2 * c, contains 1 large + 2 small.
    def phi_alb2(alpha):
        a = max(1.0, math.sqrt(3.0) * alpha)
        h2 = ((1.0 + alpha) / 2.0)**2 - (a * a) / 3.0
        c = max(1.0, 2.0 * math.sqrt(max(0.0, h2)))
        # Small-small c-contact: c >= alpha (always true since c >= 1)
        V = (math.sqrt(3.0) / 2.0) * a * a * c
        return (math.pi / 6.0) * (1.0 + 2.0 * alpha**3) / V
    # 3. Check phase-separated NaCl (alpha = 0.45..0.55) / AlB2 (alpha = 0.50..0.60) fractionated from P(D) ~ D^-3!
    # For optimal AlB2 with alpha = 1/sqrt(3) = 0.57735:
    #   a = 1, h2 = (1.57735/2)^2 - 1/3 = 0.6220 - 0.3333 = 0.2887, c = 1.0746
    #   phi = (pi/6)*(1 + 2*0.57735^3) / ((sqrt(3)/2)*1.0746) = 0.7793! (Wait: exact classic AlB2 max = 0.779!)
    # Check if P(D) ~ D^-3 contains a fractionated pure-FCC bound + AlB2 bound!
    d = jy_diameters(100000)
    # Test pairing top fraction f_l with bottom fraction 2*f_l into AlB2
    best_mix = 0.0; best_info = None
    for frac in np.linspace(0.01, 0.32, 32):
        nl = int(frac * len(d))
        ns = 2 * nl
        if nl == 0 or nl + ns >= len(d): continue
        # Pair largest nl (sorted ascending) with smallest 2*nl: worst-case ratio per slice
        dl = d[-nl:]
        ds = d[:ns]
        # Partition into 10 slices
        V_tot = 0.0; Vs_tot = 0.0
        for s in range(10):
            l_lo = dl[s*nl//10]; l_hi = dl[min(nl-1, (s+1)*nl//10)]
            s_lo = ds[s*ns//10]; s_hi = ds[min(ns-1, (s+1)*ns//10)]
            # Conservative: use upper bound ratio & max diameter in slice
            alpha = s_hi / l_lo
            # Wait: check exact validity! If a = max(l_hi, sqrt(3)*s_hi), c = max(l_hi, 2*sqrt(((l_hi+s_hi)/2)^2 - a^2/3))
            # then EVERY pair (l <= l_hi, s <= s_hi) fits without overlap!
            a = max(l_hi, math.sqrt(3.0) * s_hi)
            # Check small-large distance >= (l_hi+s_hi)/2:
            h2 = ((l_hi + s_hi) / 2.0)**2 - (a * a) / 3.0
            c = max(l_hi, 2.0 * math.sqrt(max(0.0, h2)))
            n_cells = nl // 10
            V_tot += n_cells * (math.sqrt(3.0) / 2.0) * a * a * c
            Vs_tot += (math.pi / 6.0) * (np.sum(dl[s*nl//10:(s+1)*nl//10]**3) + np.sum(ds[s*ns//10:(s+1)*ns//10]**3))
        # Remaining particles in narrow-slice FCC (approaches pi/(3*sqrt(2)) = 0.74048)
        rem = d[ns:-nl]
        # Split rem into 50 narrow slices, each packed in FCC of diameter d_slice_max
        for s in range(50):
            sl = rem[s*len(rem)//50:(s+1)*len(rem)//50]
            if len(sl) == 0: continue
            dmax_s = np.max(sl)
            V_tot += len(sl) * (dmax_s**3 / math.sqrt(2.0))
            Vs_tot += (math.pi / 6.0) * np.sum(sl**3)
        phi_mix = Vs_tot / V_tot
        if phi_mix > best_mix:
            best_mix = phi_mix
            best_info = {"frac_large": float(frac), "phi_mix": float(phi_mix)}

    # Also pure fractionated FCC (100 narrow slices)
    V_fcc = 0.0; Vs_fcc = (math.pi / 6.0) * np.sum(d**3)
    for s in range(100):
        sl = d[s*len(d)//100:(s+1)*len(d)//100]
        V_fcc += len(sl) * (np.max(sl)**3 / math.sqrt(2.0))
    # Also unfractionated FCC with exact uniform lattice spacing accommodating dmax:
    # (worst-case unrelaxed random assignment)
    phi_fcc_unrel = float((math.pi / 6.0) * np.mean(d**3) / (np.max(d)**3 / math.sqrt(2.0)))
    return {
        "phi_FCC_mono": math.pi / (3.0 * math.sqrt(2.0)),
        "phi_FCC_fractionated_100slices": float(Vs_fcc / V_fcc),
        "phi_FCC_unrelaxed_dmax": phi_fcc_unrel,
        "phi_NaCl_alpha_045": phi_nacl(0.45),
        "phi_AlB2_alpha_053": phi_alb2(0.53),
        "phi_AlB2_alpha_0577": phi_alb2(1.0 / math.sqrt(3.0)),
        "phi_AlB2_max_from_JY_PD": best_info,
        "octahedral_void_ratio_FCC": math.sqrt(2.0) - 1.0,
        "tetrahedral_void_ratio_FCC": math.sqrt(1.5) - 1.0,
    }

def main():
    N, L, pos, d = make_fcc(5)
    fcc_ord = crystal_and_fractionation(pos, d, L, 0.0, n_perm=10)
    bmarks = binary_crystal_phis()
    # Save exact small reference summary
    out = {
        "FCC_mono_N500": {
            "phi": float((math.pi / 6.0) * np.sum(d**3) / L**3),
            "Q6w_mean": fcc_ord["Q6w_mean"],
            "Q6w_global": fcc_ord["Q6w_global"],
            "q6_12_mean": fcc_ord["q6_12_mean"],
            "Q6_12_global": fcc_ord["Q6_12_global"],
            "f_xtal_TWF": fcc_ord["f_xtal_TWF"],
            "Sk_max": fcc_ord["Sk_max"],
        },
        "crystal_packing_benchmarks_JY_c045": bmarks,
    }
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
