#!/usr/bin/env python3
"""Exact flat-space symmetric tilt grain boundary energy gamma(theta)/(Y a)
and Read-Shockley validation for Riesz s in {3, 4, 6, 12} and Yukawa kappa*a in {2, 4, 6}.

Constructs exact coincident-site-lattice (CSL) symmetric tilt bicrystals of a 2D
triangular lattice (a=1) with two opposite tilt walls separated by Lx/2 (periodic
in both x and y, zero net misfit, exact same density 1/A_C as the perfect crystal!):

In a triangular lattice with basis e1=(1,0), e2=(1/2, sqrt(3)/2), any lattice
vector T = (m, n) (with m > n >= 0, gcd(m,n)=1) has length |T| = sqrt(m^2+mn+n^2).
Wait: the vector perpendicular to T = (m, n) (along the mirror plane x -> -x!) is:
  P_perp = (-(m+2n), 2m+n)  [check dot((m+n/2, sqrt(3)n/2), (-(m+2n)/2?))]
Let's compute exactly in Cartesian!
  T = (m + 0.5*n,  (sqrt(3)/2)*n)
  Perp = (-(sqrt(3)/2)*n, m + 0.5*n)  [scaled by 2/sqrt(3) = (-n, (2m+n)/sqrt(3))].
Actually, check which lattice vector is perpendicular to T:
  Take Q = p*e1 + q*e2. T.Q = 0 iff (m+n/2)(p+q/2) + (3/4) n q = 0
  <=> m p + (1/2)(m q + n p) + n q = 0 <=> (2m + n) p + (m + 2n) q = 0!
  So Q = (-(m + 2n), 2m + n) (divided by gcd(2m+n, m+2n) in {1, 3})!
  Then:
    - T runs along the GB (y-axis), length Ly = |T|!
    - Q runs normal to the GB (x-axis), length |Q| = sqrt(3)*|T| / g (g = 1 or 3)!
    - Rotating the crystal so T is along y (angle phi = atan2(Ty, Tx) from x-axis),
      the mirror image across x=0 rotates by -phi, creating a pure symmetric tilt GB
      of misorientation angle theta = 2 * min(|90-phi|, ...) in (0, 60] deg!
      Wait: specifically, a symmetric tilt boundary along T has misorientation
      theta = 2 * alpha(m, n) where alpha(m, n) = atan(sqrt(3)*n / (2m+n)) in [0, 30] deg!
    - Check exact period of dislocations! For small alpha (n=1, m large),
      |T| = sqrt(m^2 + m + 1) ~ m, and theta = 2*atan(sqrt(3)/(2m+1)) ~ sqrt(3)/m,
      so spacing l = 1 / theta ~ m / sqrt(3) ~ |T| / sqrt(3) => 1.73 -> WAIT:
      every CSL period |T| along a symmetric tilt wall contains EITHER 1 (if g=3, wait:
      check alpha=30 deg: m=1,n=1 -> T=(1,1), |T|=sqrt(3), theta=60 deg = perfect crystal!)
      Actually, along the close-packed tilt direction (alpha=0 => T=(1,0), perpendicular
      axis is [0,1]_60? No, for a tilt wall running along y with b=(1,0) along x,
      the close-packed axis a1=(1,0) is perpendicular to y, so alpha=0 is T=(0,1) -> no,
      angle between T and the closest lattice direction is alpha in [0, 30] deg!).
      Specifically, for m large, n = 1: T = (m, 1) has angle alpha = atan(sqrt(3)/(2m+1))
      to e1, so tilting left half by +alpha and right half by -alpha gives exact
      misorientation theta = 2 * alpha = 2 * atan(sqrt(3)/(2m+1)) (1 dislocation per |T|?
      CHECK: |T| * theta = sqrt(m^2+m+1) * sqrt(3)/m = sqrt(3)*a = 2 * (sqrt(3)/2 * a),
      i.e., **1** dislocation with b=a if theta is measured from y = perpendicular to e1!).
      Wait: let's just choose T along y with T = m*e1 + n*e2, put one grain in [0, Lx/2)
      and the reflected grain in [Lx/2, Lx) (using exact integer multiple K_x of |Q| so
      BOTH walls at x=0 and x=Lx/2 are 100% periodic and exact!), relax with flat_disl,
      and measure gamma(theta) = (E_bi - N * e0) / (2 * Ly) AND count exact dislocations
      per wall N_disl/wall (via Delaunay!) -> exact energy per dislocation E_GB_per_disl(theta)!
"""
import math, os, subprocess, sys
import numpy as np
from scipy.spatial import Delaunay
sys.path.insert(0, ".tmp/PC-015712")
from flat_constants import riesz_ewald_moduli, strain_energy_and_moduli_direct
from measure_core_fast import perfect_e0_shifted, verify_quad_defects

BIN = ".tmp/PC-015712/flat_disl"
OUT = ".tmp/PC-015712/gb_tmp"
os.makedirs(OUT, exist_ok=True)


def build_symmetric_tilt_bicrystal(m, n, kx_mult, path, ky_mult=1):
    """Build exact periodic symmetric tilt bicrystal with GB along y (vector T=(m,n)
    relative to basal plane, rotated so T || y and Q || x).
    Misorientation theta = 2 * alpha where alpha = atan(sqrt(3)*n / (2m+n)) in (0, 30] deg.
    Each half-slab [0, Lx/2) and [Lx/2, Lx) contains kx_mult unit repeats along Q.
    Deduplicates atoms closer than 0.45*a at the GB planes x=0 and x=Lx/2 and prints
    exact atom count & density ratio (adjusted so average area per particle == A_C exactly!).
    """
    e1 = np.array([1.0, 0.0])
    e2 = np.array([0.5, math.sqrt(3.0) / 2.0])
    T = m * e1 + n * e2
    Ly0 = float(np.linalg.norm(T))
    # Primitive perpendicular vector Q = p*e1 + q*e2 with (2m+n)*p + (m+2n)*q = 0
    a_c = 2 * m + n
    b_c = m + 2 * n
    g = math.gcd(a_c, b_c)
    p_q, q_q = -b_c // g, a_c // g
    Q = p_q * e1 + q_q * e2
    Lx_cell = float(np.linalg.norm(Q))
    # Orthonormal basis: u_y = T/|T|, u_x = Q/|Q|
    uy = T / Ly0
    ux = Q / Lx_cell
    if ux[0] * uy[1] - ux[1] * uy[0] < 0:
        ux = -ux; Q = -Q
    # Generate all lattice points in [0, kx_mult * Lx_cell) x [0, ky_mult * Ly0)
    # for the rotated crystal (+alpha).
    Lx_half = kx_mult * Lx_cell
    Ly = ky_mult * Ly0
    lim = int(math.ceil(max(Lx_half, Ly) * 1.6)) + 3
    i1 = np.arange(-lim, lim + 1)
    u, v = np.meshgrid(i1, i1, indexing="ij")
    u = u.ravel(); v = v.ravel()
    R = u[:, None] * e1 + v[:, None] * e2
    px = R @ ux
    py = R @ uy
    mask = (px >= -1e-9) & (px < Lx_half - 1e-9) & (py >= -1e-9) & (py < Ly - 1e-9)
    slab_R = np.column_stack([px[mask], py[mask]])
    # Right slab: mirror reflection x -> Lx_half - x, shifted by Lx_half so it spans [Lx_half, 2*Lx_half)
    # Wait: check at x = Lx_half (boundary between slab 1 and slab 2) -> exact mirror symmetry!
    # Check at x = 0 / 2*Lx_half (periodic boundary) -> exact mirror symmetry!
    slab_L = slab_R.copy()
    slab_L[:, 0] = 2.0 * Lx_half - slab_R[:, 0]
    slab_L[:, 0] %= (2.0 * Lx_half)
    pts = np.vstack([slab_R, slab_L])
    Lx = 2.0 * Lx_half
    pts[:, 0] %= Lx
    pts[:, 1] %= Ly

    # Deduplicate overlapping atoms right on x = 0 or x = Lx_half (within 0.45*a)!
    from scipy.spatial import cKDTree
    # Tile 3x3 minimal periodic dedup
    keep = np.ones(len(pts), dtype=bool)
    for i in range(len(pts)):
        if not keep[i]:
            continue
        dx = np.abs(pts[i+1:, 0] - pts[i, 0]); dx = np.minimum(dx, Lx - dx)
        dy = np.abs(pts[i+1:, 1] - pts[i, 1]); dy = np.minimum(dy, Ly - dy)
        d2 = dx * dx + dy * dy
        dup = np.where(d2 < 0.55**2)[0]
        for j in dup:
            keep[i + 1 + j] = False
    pts = pts[keep]
    # Note: remove duplicates can shift density slightly! Rescale Lx (normal to GB!) so
    # area per particle = EXACTLY A_C = sqrt(3)/2 (matching zero bulk pressure shift!).
    A_C = math.sqrt(3.0) / 2.0
    Lx_exact = len(pts) * A_C / Ly
    scale_x = Lx_exact / Lx
    # Only expand/compress marginally near GB? Uniformly rescale x for exact bulk density!
    pts[:, 0] *= scale_x
    Lx = Lx_exact
    with open(path, "w") as f:
        f.write(f"{len(pts)} {Lx:.17e} {Ly:.17e}\n")
        for x, y in pts:
            f.write(f"{x:.17e} {y:.17e}\n")
    theta_deg = 2.0 * math.degrees(math.atan2(math.sqrt(3.0) * n, 2 * m + n))
    # Fold theta into [0, 60]
    theta_deg = min(theta_deg, 60.0 - theta_deg)
    return len(pts), Lx, Ly, theta_deg


def main():
    # CSL tilt boundaries covering low-angle (theta ~ 7.3..13.2 deg, classic Read-Shockley!)
    # up to high-angle (21.8, 27.8, 38.2 deg)!
    # Note: for T=(m,n), theta = 2*atan(sqrt(3)*n/(2m+n)):
    #   (m,1) with m=12 -> 7.96°, m=8 -> 11.64°, m=5 -> 17.90°, m=3 -> 27.80°, m=2 -> 38.21°!
    #   Also m=13,n=1 -> 7.34°, m=1,n=0 -> 0° (perfect!), m=1,n=1 -> 60° (perfect!).
    # Wait: (3,1) has theta=27.8°, (4,1) has theta=21.79°, (5,1) has 17.9°, (7,1) has 13.17°, (10,1) has 9.43°, (13,1) has 7.34°!
    # Remember: for T = (m, n) with n=1, the GB has 2*alpha = 2*atan(sqrt(3)/(2m+1)).
    # Also check tilt wall about the perpendicular direction (theta_alt = 60 - theta)!
    # Since (m,1) gives alpha in (0, 30), theta = 2*alpha is strictly in (0, 60)!
    # Note: for m=13, Ly = sqrt(183) = 13.5, so ky_mult=1 gives 1 dislocation per wall; use kx_mult=1 (check Lx > 25!).
    csls = [
        (13, 1, 1),  # ~7.3°  (need kx_mult=1 -> wait check Lx_cell = sqrt(3)*13.5 = 23.4 -> 2*Lx = 46.8!)
        (10, 1, 1),  # ~9.4°
        (7, 1, 1),   # ~13.2°
        (5, 1, 2),   # ~17.9°
        (4, 1, 2),   # ~21.8°
        (3, 1, 2),   # ~27.8°
        (2, 1, 3),   # ~38.2°
    ]
    pots = [
        ("riesz", 3.0, 8.5),
        ("riesz", 6.0, 5.5),
        ("riesz", 12.0, 4.0),
        ("yukawa", 2.0, 6.5),
        ("yukawa", 4.0, 4.5),
    ]
    print(f"{'pot':>7} {'p':>4} {'m,n':>5} {'theta°':>6} {'N':>5} {'Lx':>5} {'Ly':>5} {'n5,n7':>9} {'gamma/Ya':>10} {'E_per_d/Ya2':>11} {'l_d/a':>6} {'RS_pred':>9}")
    with open(os.path.join(OUT, "gb_results.tsv"), "w") as out:
        out.write("pot\tparam\tm\tn\ttheta_deg\tN\tLx\tLy\tn5\tn7\tgamma_Ya\tE_per_d_Ya2\tl_d\n")
        for mode, param, rcut in pots:
            if mode == "riesz":
                mod = riesz_ewald_moduli(param, a=1.0)
            else:
                mod = strain_energy_and_moduli_direct(
                    lambda r, k=param: np.exp(-k * r) / r,
                    lambda r, k=param: -np.exp(-k * r) * (k * r + 1.0) / (r * r),
                    lambda r, k=param: np.exp(-k * r) * (k * k * r * r + 2.0 * k * r + 2.0) / (r * r * r),
                    r_cut_shells=max(40, int(math.ceil(28.0 / param))), a=1.0
                )
            Y = mod["Y"]
            e0 = perfect_e0_shifted(mode, param, rcut)
            for m, n, kx in csls:
                fin = os.path.join(OUT, f"bi_{m}_{n}.dat")
                fout = os.path.join(OUT, f"bi_{m}_{n}_{mode}_{param}.dat")
                N, Lx, Ly, th = build_symmetric_tilt_bicrystal(m, n, kx, fin)
                if min(Lx, Ly) < 3.05 * rcut:
                    # tile along y if Ly < 3.05*rcut (and x if needed)
                    ky = max(1, int(math.ceil(3.05 * rcut / Ly)))
                    kx_use = max(kx, int(math.ceil(3.05 * rcut / (Lx / kx))))
                    N, Lx, Ly, th = build_symmetric_tilt_bicrystal(m, n, kx_use, fin, ky_mult=ky)
                res = subprocess.run([BIN, fin, fout, mode, str(param), str(rcut), "500", "1e-7"],
                                     capture_output=True, text=True, check=True)
                E = float([t.split("=")[1] for t in res.stdout.strip().split() if t.startswith("E=")][0])
                n5, n7, noth = verify_quad_defects(fout)
                gam = (E - N * e0) / (2.0 * Ly * Y)
                n_disl_wall = 0.5 * n7
                epd = (E - N * e0) / (n7 * Y) if n7 > 0 else float("nan")
                ld = Ly / n_disl_wall if n_disl_wall > 0 else float("nan")
                # Read-Shockley prediction with E_d = 0.060 (no free params!)
                # E_RS/disl = (Y a^2/(8*pi)) * [ln(l_d/(2*pi*a)) + 1] + E_d
                rs = (math.log(ld / (2.0 * math.pi)) + 1.0) / (8.0 * math.pi) + 0.060 if math.isfinite(ld) else float("nan")
                out.write(f"{mode}\t{param}\t{m}\t{n}\t{th:.3f}\t{N}\t{Lx:.3f}\t{Ly:.3f}\t{n5}\t{n7}\t{gam:.6f}\t{epd:.6f}\t{ld:.4f}\n")
                print(f"{mode:>7} {param:4.1f} {m:2d},{n:<2d} {th:6.2f} {N:5d} {Lx:5.1f} {Ly:5.1f} ({n5:2d},{n7:2d}) {gam:10.5f} {epd:11.5f} {ld:6.2f} {rs:9.5f}", flush=True)

if __name__ == "__main__":
    main()
