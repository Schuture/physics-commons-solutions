#!/usr/bin/env python3
"""Regenerate the tables in solution.md from profiles and Liouville quadratures.

Run with --write to also write the numerical tables as CSV. Importing the module
performs no calculations. All spectral thresholds refer to amplitude.
"""
import argparse
import csv
from functools import lru_cache
from pathlib import Path
import numpy as np
import collisionless as cl
from run_ghd import original_cases, review_cases, initialize, META

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
REVIEW = DATA / "review"
FS = DATA / "final_suite"
LEGACY = original_cases()
FRESH = review_cases()
ELLS = (2, 5, 10, 20, 40, 80)
ELL_NAMES = [f"LL_c0.5_ell{v}" + ("_192x384" if v == 80 else "") for v in ELLS]
OLD_TRAPS = [f"LL_c0.2_V{v}_ell20" for v in (0.1, 0.3, 1., 2.)]
WIDTH_NAMES = ["LL_c0.5_sig0.05_ell10", "LL_c0.5_ell10",
               "LL_c0.5_sig0.2_fixrho_ell10", "LL_c0.5_sig0.4_fixrho_ell10"]
TAUS = (0., 0.5, 1., 2., 3.)


def close(x, y, tol=1e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


@lru_cache(None)
def load_case(name):
    """Read snapshots. Verify the stored k and F against the actual profile."""
    if name in LEGACY:
        p = LEGACY[name]
        path = FS / f"{name}.npz"
    else:
        p = FRESH[name]
        path = REVIEW / f"{name}.npz"
    prefix = ""
    if name in LEGACY and not path.exists():
        prefix = name + "_"
        path = DATA / "ll_main_AB.npz"
    steps = {}
    dl = 2*p.lmax/p.nl
    with np.load(path) as d:
        if not prefix:
            close(d["lam"], np.linspace(-p.lmax, p.lmax, p.nl, endpoint=False))
        for key in d.files:
            if not (key.startswith(prefix+"t") and key.endswith("_rhat")):
                continue
            t = float(key[len(prefix)+1:-len("_rhat")])
            s = {field: d[f"{prefix}t{t}_{field}"] for field in ("rhat", "k", "F", "meta")}
            close(s["k"], 2*np.pi*np.fft.rfftfreq(p.nl, d=dl))
            close(s["F"], abs(np.fft.rfft(s["rhat"]))*dl/(2*np.pi), 2.e-14)
            close(s["F"][0]*2*np.pi, np.sum(s["rhat"])*dl)
            if not all(np.all(np.isfinite(arr)) for arr in s.values()):
                raise ArithmeticError(f"{name} t={t}: nonfinite snapshot")
            steps[t] = s
        if not prefix:
            close(d["N0"], np.sum(steps[0.]["rhat"])*dl)
            if name in FRESH:
                close(d["N_period"], p.ell*float(d["N0"]))
                for k in ("ell", "V", "c", "A", "sigma", "ny", "nl", "dt", "refresh", "end"):
                    close(d[k], getattr(p, k))
        for t in steps:
            close(steps[t]["F"][0], steps[0.]["F"][0])
        if set(steps) != set((0., 2., 4., 6.) if p.profile == "harmonic" else
                             [t for t in TAUS if t <= p.end]+[p.end]):
            raise ValueError(f"{name} unexpected sample times {sorted(steps)}")
    return dict(sorted(steps.items()))


def env_slope(k, F, kmin, kmax, nbins=9):
    """Minus OLS slope of log-bin maxima against mean log k in each bin."""
    keep = (k >= kmin) & (k <= kmax) & (F > 1.e-13)
    if keep.sum() < nbins:
        return np.nan, np.nan
    x, y = np.log(k[keep]), np.log(F[keep])
    edges = np.linspace(x.min(), x.max(), nbins+1)
    which = np.searchsorted(edges[1:-1], x, side="right")
    xx, yy = [], []
    for b in range(nbins):
        m = which == b
        if m.any():
            xx.append(x[m].mean())
            yy.append(y[m].max())
    xx, yy = np.asarray(xx), np.asarray(yy)
    sl, ic = np.polyfit(xx, yy, 1)
    r2 = 1-np.sum((yy-sl*xx-ic)**2)/np.sum((yy-yy.mean())**2)
    return float(-sl), float(r2)


def k_sink_interp(k, F, thresh=1.e-4):
    """Last log-interpolated crossing of the right-running maximum.

    NaN means that the crossing was not bracketed before the grid ended.
    """
    env = np.maximum.accumulate((np.abs(F)/abs(F[0]))[::-1])[::-1]
    above = np.flatnonzero(env >= thresh)
    if not len(above) or above[-1] == len(k)-1:
        return np.nan
    i = above[-1]
    y0, y1 = np.log(np.maximum(env[i:i+2], 1.e-300))
    return float(k[i]+(k[i+1]-k[i])*(np.log(thresh)-y0)/(y1-y0))


def power_law_fit(xs, ys):
    x, y = np.log(xs), np.log(ys)
    sl, ic = np.polyfit(x, y, 1)
    ss = np.sum((y-sl*x-ic)**2)
    r2 = 1 - ss/np.sum((y-y.mean())**2)
    se = np.sqrt(ss/((len(x)-2)*np.sum((x-x.mean())**2)))
    return float(sl), float(se), float(r2), float(np.exp(ic))


def band(k, R, lo, hi):
    r = R[(k >= lo) & (k <= hi)]
    return float(np.sqrt(np.mean(r*r))), int(np.count_nonzero(r >= 1.e-4)), len(r)


def finite_rows(verify_initial=True):
    for name, p in {**LEGACY, **FRESH}.items():
        snaps = load_case(name)
        if verify_initial:
            r, y, dy, lam, dl, U, Up, model = initialize(p)
            close(snaps[0.]["rhat"], r.sum(axis=0)*dy)
        mass_y = float(snaps[0.]["rhat"].sum()*(2*p.lmax/p.nl))
        is_hr, harm = p.profile == "rods", p.profile == "harmonic"
        for t, s in snaps.items():
            k, f = s["k"], s["F"]
            rms, hits, nbin = band(k, f/f[0], 40, 80)
            meta = dict(zip(META, s["meta"]))
            row = dict(case=name, model="HR" if is_hr else "LL", profile=p.profile,
                       c_or_d=p.c, ell=p.ell, V0="" if harm else p.V,
                       sigma="" if p.profile == "edges" else p.sigma, A_or_rod_density=p.A,
                       ny=p.ny, nl=p.nl, lmax=p.lmax, dt=p.dt, refresh=p.refresh,
                       tau=t, mass_y=mass_y, N_period="" if harm else p.ell*mass_y,
                       N_box=p.ell*mass_y if harm else "", k_nyquist=k[-1],
                       k3=k_sink_interp(k, f, 1.e-3), k4=k_sink_interp(k, f, 1.e-4),
                       k5=k_sink_interp(k, f, 1.e-5), rms40_80=rms, hits40_80=hits,
                       bins40_80=nbin, **{q: meta[q] for q in META if not q.startswith("k_m")})
            yield row


def collisionless_rows():
    with np.load(cl.PATH) as d:
        k, vs, ts = d["k"], d["V"], d["tau"]
        close(vs, cl.STRENGTHS)
        close(ts, cl.TIMES)
        close(k, cl.KGRID)
        close(d["B"], cl.B)
        close(d["sigma"], cl.SIG)
        F = d["F"]                    # V, refinement, orbit class, time, mode
        total = F.sum(axis=2)         # add signed contributions before taking modulus
        initial = np.cos(d["B"]*k)*np.exp(-0.5*(d["sigma"]*k)**2)
        err_init = np.max(abs(total[:, :, 0, :]-initial))
        err_mass = np.max(abs(total[:, :, :, 0]-1))
        err_frac = np.max(abs(F[:, :, 0, :, 0]-d["fraction"][:, None, None]))
        err_ref = np.max(abs(total[:, -1]-total[:, 0]))
        err_class = np.max(abs(F[:, -1]-F[:, 0]))
        err_turn = np.max(abs(np.diff(d["turn"], axis=1)))
        err_proj = np.max(d["projection_error"])
        print("Liouville max abs checks: "
              f"t=0 {err_init:.3g}, mass {err_mass:.3g}, trapped {err_frac:.3g}, "
              f"projection {err_proj:.3g}, grid {err_ref:.3g}, "
              f"by class {err_class:.3g}, turn {err_turn:.3g}")
        if max(err_init, err_mass, err_frac, err_proj) > 1.e-10 or max(err_ref, err_class, err_turn) > 1.e-7:
            raise ArithmeticError("Liouville checks exceed tolerance")
        mixed = d["mixed"][:, -1].sum(axis=1)
        close(mixed[:, 0], 1., 1.e-10)
        for i, v in enumerate(vs):
            close(d["fraction"][i], cl.trapped(v))
            close(d["cold"][i], cl.trapped(v, 0))
            if not (0 <= d["turn"][i, -1] <= d["fraction"][i] + 1.e-12):
                raise ArithmeticError("invalid first-turn fraction")
            for j, t in enumerate(ts):
                f = total[i, -1, j]
                R = np.abs(f/f[0])
                rms, hits, nbin = band(k, R, 80, 160)
                # Keep the full population as the common denominator.
                # Squaring the two signed components separately drops a cross term.
                trapped, rotating = F[i, -1, :, j] / f[0]
                bt, br = (band(k, abs(z), 80, 160)[0] for z in (trapped, rotating))
                ij = (k >= 80) & (k <= 160)
                cross = 2*np.mean(trapped[ij]*rotating[ij])
                close(rms**2, bt**2 + br**2 + cross, 1.e-16)
                im = (k >= 20) & (k <= 200)
                a, r2 = env_slope(k, R, 20, 200, 9) if t > 0 else (np.nan, np.nan)
                yield dict(V0=v, tau=t, cold=d["cold"][i], trapped=d["fraction"][i],
                           turn_by_1=d["turn"][i, -1], rms80_160=rms, hits80_160=hits,
                           rms_trapped=bt, rms_rotating=br, cross_term=cross,
                           bins80_160=nbin, peak20_200=k[im][np.argmax(R[im])],
                           alpha9=a, R2=r2,
                           rms_mixed80_160=band(k, np.abs(mixed[i]/mixed[i, 0]), 80, 160)[0],
                           max_abs_change=np.max(abs(f-total[i, 0, j])),
                           zero_mode=f[0], orbit_trapped=F[i, -1, 0, j, 0])


def print_collisionless(rows):
    print("V0  cold  trapped  turn_by_1   rms80_160(1,2,5,10)    alpha9(1,2,5,10)")
    for v in cl.STRENGTHS:
        s = [row for row in rows if row["V0"] == v and row["tau"] > 0]
        print(f"{v:4.2f} {s[0]['cold']:.6f} {s[0]['trapped']:.6g} {s[0]['turn_by_1']:.6g}",
              " ".join(f"{r['rms80_160']:.4g}" for r in s),
              " ".join(f"{r['alpha9']:.3f}" for r in s))
    with np.load(cl.PATH) as d, np.load(DATA/"nls_paired_liouv.npz") as old:
        for j, tv in enumerate(d["tau"][1:], 1):
            k = d["k"]
            f = abs(d["F"][-1, -1, :, j].sum(axis=0))
            q = f"liouv_V1.0_t{tv}"
            slope_old = env_slope(old[q+"_k"], old[q+"_F"], 20, 200, 9)
            print(f"V=1 t={tv:g} archive alpha9={slope_old[0]:.3f} evolved "
                  + " ".join("alpha%d=%.3f(R2=%.3f)" % (n, *env_slope(k, f, 20, 200, n))
                             for n in (8, 9, 10)))


def print_finite(rows):
    idx = {(r["case"], r["tau"]): r for r in rows}
    print("case  mass_y  N_period (box if harmonic)  k4 by time")
    for name in {**LEGACY, **FRESH}:
        init = idx[name, 0.]
        print(f"{name:32} {init['mass_y']:.8f} {init['N_period'] or init['N_box']:.6f}",
              " ".join(f"t{t:g}={idx[name, t]['k4']:.2f}" for t in load_case(name)))
    print("Trap comparison at tau=2: k3 k4 k5 hits40-80 rms40-80 nyq_l nyq_y E_err min(rho)")
    for nm in OLD_TRAPS+list(FRESH):
        if (nm, 2.) not in idx:
            continue
        r = idx[nm, 2.]
        print(f"{nm:26s} {r['k3']:.2f} {r['k4']:.2f} {r['k5']:.2f} "
              f"{r['hits40_80']}/{r['bins40_80']} {r['rms40_80']:.4g} "
              f"{r['nyq_l']:.2g} {r['nyq_y']:.2g} {r['E_err']:.2g} {r['rho_min']:.2g}")
    for t in TAUS[1:]:
        for what in ("k3", "k4", "k5"):
            vals = [idx[n, t][what] for n in ELL_NAMES]
            sl, se, r2, _ = power_law_fit(ELLS, vals)
            print(f"{what} vs ell t={t:g}: exponent {sl:.4f} se={se:.4f} R2={r2:.5f}")
    for nm in ELL_NAMES[-1:]:
        s = load_case(nm)[1.]
        for lo, hi in ((10, 60), (15, 80), (30, 100)):
            print(f"{nm} t=1 alpha8[{lo},{hi}]=%.3f R2=%.3f" %
                  env_slope(s["k"], s["F"], lo, hi, 8))
    ref_name = "conv_192x384_dt0.01"
    print("Convergence at c=0.5 ell=10: relative L2(profile), k4, E_err")
    for nm in ["LL_c0.5_ell10"]+[n for n in LEGACY if n.startswith("conv")]:
        for t in (1., 3.):
            prof = profile_error(nm, ref_name, t)
            print(f"{nm:24s} t={t:g} {prof:.3g} {idx[nm,t]['k4']:.3f} {idx[nm,t]['E_err']:.3g}")
    for nm, p in FRESH.items():
        if p.ell == 1600:
            for t in (0.5, 1.):
                r = idx[nm, t]
                print(f"{nm} t={t:g} k4={r['k4']:.5g} rms40-80={r['rms40_80']:.6g} "
                      f"nyq_l={r['nyq_l']:.4g} nyq_y={r['nyq_y']:.4g} "
                      f"min(rho)={r['rho_min']:.4g}")
        if nm.endswith("_halfstep"):
            same_grid = nm.removesuffix("_halfstep")
            for t in (0.5, 1.):
                print(f"{nm} t={t:g} vs dt=0.01 on the same grid "
                      f"relL2={profile_error(same_grid, nm, t):.5g}")
        elif p.ny > 128:
            ny = p.ny-64
            coarser = nm.rsplit("_n", 1)[0]+f"_n{ny}"
            for t in load_case(nm):
                if t:
                    print(f"{nm} t={t:g} {ny}x{2*ny} vs {p.ny}x{p.nl} "
                          f"relL2={profile_error(coarser, nm, t):.5g}")


def profile_error(name, reference, t):
    def profile(n):
        p = (LEGACY | FRESH)[n]
        return np.linspace(-p.lmax, p.lmax, p.nl, endpoint=False), load_case(n)[t]["rhat"]
    x, r = profile(name)
    xr, rr = profile(reference)
    return np.linalg.norm(np.interp(xr, x, r)-rr) / np.linalg.norm(rr)


def save_rows(filename, rows):
    with open(REVIEW/filename, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check_rows(filename, rows):
    """Compare generated diagnostics with the posted CSV without modifying it."""
    with open(REVIEW/filename, newline="") as f:
        table = list(csv.DictReader(f))
    if len(rows) != len(table) or list(rows[0]) != list(table[0]):
        raise ValueError(f"{filename} has outdated columns or row count")
    for i, (saved, actual) in enumerate(zip(table, rows), 2):
        for k, x in actual.items():
            same = (saved[k] == x if isinstance(x, str) else
                    np.isclose(float(saved[k]), x, atol=2.e-13, rtol=1.e-9, equal_nan=True))
            if not same:
                raise ValueError(f"{filename} line {i} {k}: {saved[k]} vs {x}")
    print(f"Checked {len(rows)} rows of {filename} against the arrays.")


def main(write=False, check=False):
    tg = list(collisionless_rows())
    print_collisionless(tg)
    finite = list(finite_rows())
    print_finite(finite)
    if write:
        save_rows("liouville.csv", tg)
        save_rows("ghd.csv", finite)
    if check:
        check_rows("liouville.csv", tg)
        check_rows("ghd.csv", finite)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write CSV tables in data/review")
    main(parser.parse_args().write)
