"""Revisit the posted spatial check after the wall-law revision.

First replay its deterministic strip and discrete time convention. That is
a different observable from the one in the macroscopic calculation. Then
sample population coverage at the calculated Ec in the assumed overlap
model, using a uniform field mesh and marked Poisson births.
"""

import math
import numpy as np
from numba import njit
from scipy.integrate import cumulative_trapezoid

if __package__:
    from .ramp_solver import Ramp
    from .table_io import write_results
else:
    from ramp_solver import Ramp
    from table_io import write_results


@njit
def spatial_grain_kmc_single(M, L_m, dt, vs_arr, Rs_arr, rho_mob_m1, seed):
    """Original linear strip, pixel births and first passage for comparison.

    This deliberately differs from the extended-area closure. Report any
    saturation at the original 512-birth storage cap, and retain the old
    normal approximation for Poisson means above 30 only in this check.
    """
    np.random.seed(seed)
    nt = len(vs_arr)
    dx = L_m / M
    X = 0.0
    max_nuc = 512
    nuc_x = np.zeros(max_nuc, dtype=np.float64)
    nuc_y = np.zeros(max_nuc, dtype=np.float64)
    nuc_Xb = np.zeros(max_nuc, dtype=np.float64)
    n_nuc = 0

    # Pixel coordinates
    # To avoid O(nt * M^2) when nt is large, only update coverage when X or n_nuc changes significantly
    state = np.zeros((M, M), dtype=np.int8)
    n_G = 0
    n_N = 0
    N_tot = M * M
    A_g = L_m * L_m
    half_target = 0.5 * N_tot

    for it in range(1, nt):
        v = 0.5 * (vs_arr[it - 1] + vs_arr[it])
        R = 0.5 * (Rs_arr[it - 1] + Rs_arr[it])
        X += v * dt

        # Sample Poisson number of fresh nucleation attempts in grain A_g during dt
        lam = R * A_g * dt
        if lam > 0.0:
            # Simple Poisson sampler (fast for small lam; normal approx for lam > 30)
            if lam < 30.0:
                L_p = math.exp(-lam)
                k = 0
                p = 1.0
                while p > L_p:
                    k += 1
                    p *= np.random.random()
                k -= 1
            else:
                k = int(max(0.0, lam + math.sqrt(lam) * np.random.randn()))
            for _ in range(k):
                nx = np.random.random() * L_m
                ny = np.random.random() * L_m
                # Only keep nucleus if born in an unswitched pixel!
                ix = min(M - 1, int(nx / dx))
                iy = min(M - 1, int(ny / dx))
                if state[ix, iy] == 0 and n_nuc < max_nuc:
                    nuc_x[n_nuc] = nx
                    nuc_y[n_nuc] = ny
                    nuc_Xb[n_nuc] = X
                    n_nuc += 1

        # Update wall-swept fraction (deterministic 1 wall per spacing 1/rho_mob -> width = 2*rho_mob*L_m*X)
        # Skip heavy pixel loop if no nuclei and small wall move
        if n_nuc == 0 and (2.0 * rho_mob_m1 * X) < 0.005:
            continue

        # A single strip covers this fraction. It does not implement
        # the exponential survival law in the ramp model.
        wall_frac = min(1.0, 2.0 * rho_mob_m1 * X)
        w_lim = wall_frac * L_m

        # Update unswitched pixels
        n_G = 0
        n_N = 0
        for ix in range(M):
            px = (ix + 0.5) * dx
            in_wall = px <= w_lim
            for iy in range(M):
                st = state[ix, iy]
                if st == 0:
                    if in_wall:
                        state[ix, iy] = 1
                        n_G += 1
                    else:
                        py = (iy + 0.5) * dx
                        hit = False
                        for kn in range(n_nuc):
                            rad = X - nuc_Xb[kn]
                            ddx = px - nuc_x[kn]
                            ddy = py - nuc_y[kn]
                            if ddx * ddx + ddy * ddy <= rad * rad:
                                hit = True
                                break
                        if hit:
                            state[ix, iy] = 2
                            n_N += 1
                elif st == 1:
                    n_G += 1
                else:
                    n_N += 1

        if n_G + n_N >= half_target:
            return it, n_G / max(1, n_G + n_N), n_nuc
    return -1, n_G / max(1, n_G + n_N), n_nuc


def strip_comparison(ramp, rho, E_max=3.0, n_grid=400, M=32, n_ens=160):
    fields = np.linspace(0.0, E_max, n_grid)
    dt = fields[1] / ramp.S
    speeds = np.array([ramp.wall.velocity(e) for e in fields])
    rates = np.array([ramp.fresh.rate(e) for e in fields])
    traces = [
        spatial_grain_kmc_single(M, ramp.L, dt, speeds, rates, rho, 7000 + i) for i in range(n_ens)
    ]
    indices, fg, nnuc = np.array(traces).T
    if min(indices) < 0:
        raise ValueError("A strip did not reach 50% before the field cutoff")
    ecs = fields[indices.astype(int)]
    return dict(
        n_grid=n_grid,
        M=M,
        n_ens=n_ens,
        rho_m1=rho,
        mean_E50=float(ecs.mean()),
        se_E50=float(ecs.std(ddof=1) / math.sqrt(n_ens)),
        mean_pixel_share_G=float(fg.mean()),
        mean_birth_count=float(nnuc.mean()),
        traces_at_storage_cap=int(sum(nnuc == 512)),
    )


def population_test(ramp, rho, Ec, n_grid=19200, n_ens=200000, seed=1091):
    """Estimate ensemble mean q at Ec, not the mean single-grain hitting field.

    Each independent trial tests a randomly selected point. A Poisson
    population of initial lines yields an exponential nearest distance.
    Birth attempts in the grain are Poisson with field-dependent intensity.
    Each attempt gets a uniformly distributed area quantile. A point is
    covered when the growing disk reaches that quantile of the grain.
    This samples the *assumed* area cap, not actual square-grain geometry.
    """
    rng = np.random.default_rng(seed)
    fields = np.linspace(0.0, Ec, n_grid)
    v = np.array([ramp.wall.velocity(e) for e in fields])
    R = np.array([ramp.fresh.rate(e) for e in fields])
    step = fields[1] / ramp.S
    X = cumulative_trapezoid(v, dx=step, initial=0.0)
    attempts = cumulative_trapezoid(R * ramp.L**2, dx=step, initial=0.0)
    swept = rng.exponential(size=n_ens) <= 2.0 * rho * X[-1]
    counts = rng.poisson(attempts[-1], size=n_ens)
    owner = np.repeat(np.arange(n_ens), counts)
    # Intensities are interpolated cumulatively, retaining the actual
    # birth coordinate rather than moving all births to grid endpoints.
    born = np.interp(rng.random(len(owner)) * attempts[-1], attempts, fields)
    radius = X[-1] - np.interp(born, fields, X)
    hit = math.pi * radius**2 > rng.random(len(owner)) * ramp.L**2
    covered = np.zeros(n_ens, dtype=bool)
    covered[owner[hit]] = True
    q = float(np.mean(swept | covered))
    return dict(
        n_grid=n_grid,
        n_ens=n_ens,
        seed=seed,
        Ec_001=Ec,
        rho_m1=rho,
        prob_wall=float(swept.mean()),
        prob_fresh=float(covered.mean()),
        mean_q=q,
        se_q=math.sqrt(q * (1.0 - q) / n_ens),
        deviation_in_null_se=(q - 0.5) * 2.0 * math.sqrt(n_ens),
    )


def main():
    mixed = Ramp(10.0, 100.0)
    ec, rho = mixed.boundary()
    out = dict(
        protocol="d=10 nm, L=100 nm (50 for the pure fresh case), T=300 K, 1 kHz, 0.14 meV/A^2",
        mixed_Ec_001=ec,
        mixed_rho_m1=rho,
        note="Legacy strips use linear coverage, a 512-nucleus storage cap and a mean of individual first passage fields. Population trials use exponential line survival, uncapped Poisson counts and the prescribed grain footprint. Only the latter sample the assumed population observable.",
        strip_space_refinement=[strip_comparison(mixed, rho, M=m, n_ens=120) for m in (16, 32, 48)],
        strip_time_refinement=[
            strip_comparison(mixed, rho, n_grid=n) for n in (400, 1200, 2400, 9600)
        ],
        strip_three_cases={},
        population_three_cases={},
    )
    for name, r, den in [
        ("growth", mixed, 1.0e8),
        ("mixed", mixed, rho),
        ("fresh", Ramp(10.0, 50.0), 0.0),
    ]:
        E = r.solve(den)["Ec_001"]
        out["strip_three_cases"][name] = dict(Ec_model=E, **strip_comparison(r, den, n_ens=200))
        out["population_three_cases"][name] = [
            population_test(r, den, E, n_grid=n) for n in (1200, 4800, 19200)
        ]
    write_results("results_spatial.json", out)
    print("Revised mixed point:", rho, ec)
    for row in out["strip_time_refinement"]:
        print("strip", row)
    for label, rows in out["population_three_cases"].items():
        print("population", label, rows[-1])


if __name__ == "__main__":
    main()
