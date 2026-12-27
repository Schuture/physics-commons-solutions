#!/usr/bin/env python3
"""Single-core replay of the cosine-trap LL runs and extra refinement tests.

The output for each run contains the integrated profiles as well as raw spectra.
The 'N0' entry of the original solver integrates over y=x/ell. It is a mean
line density for a period of length one in y, so N_period = ell*N0.
"""
from dataclasses import dataclass, asdict, replace
import argparse
from pathlib import Path
import numpy as np
import ll_ghd_fast as base
import ll_ghd_spectral as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "review"
TAUS = (0., 0.5, 1., 2., 3.)
META = ("ku", "S", "diff_over_adv", "k_m3", "k_m4", "k_m5", "nyq_l",
        "nyq_y", "gn_y", "gn_l", "E_err", "N_err", "rho_min")


@dataclass(frozen=True)
class Case:
    c: float = 0.2
    ell: float = 80.
    V: float = 0.3
    sigma: float = 0.1
    A: float = 0.7
    ny: int = 128
    nl: int = 256
    lmax: float = 2.8
    dt: float = 0.01
    refresh: int = 4
    mode: str = "cons"
    end: float = 2.
    profile: str = "gaussian"


def original_cases():
    """Physical and numerical parameters for the archived GHD snapshots."""
    cases = {}
    ref = Case(c=0.5, V=1., ell=10., end=3.)
    for ell in (2, 5, 10, 20, 40):
        cases[f"LL_c0.5_ell{ell}"] = replace(ref, ell=ell)
    for c in (0.1, 0.2, 1., 2.):
        cases[f"LL_c{c}_ell10"] = replace(ref, c=c)
    for V in (0.1, 0.3, 1., 2.):
        cases[f"LL_c0.2_V{V}_ell20"] = replace(
            ref, c=0.2, V=V, ell=20, dt=0.01 if V < 2. else 0.005,
            lmax=2.8 if V < 2. else 3.1664319132398466)
    cases["LL_c0.5_ell80_192x384"] = replace(ref, ell=80, ny=192, nl=384)
    cases["LL_c0.2_ell80_128x256"] = replace(ref, c=0.2, ell=80)
    cases["LL_c0.5_sig0.05_ell10"] = replace(ref, sigma=0.05)
    cases["LL_c0.5_sig0.2_fixrho_ell10"] = replace(ref, sigma=0.2, A=0.355)
    cases["LL_c0.5_sig0.4_fixrho_ell10"] = replace(ref, sigma=0.4, A=0.178, lmax=3.2)
    cases["LL_c0.5_Fermi_ell10"] = replace(ref, A=0.95, profile="edges")
    cases["LL_c0.2_harm_ell10"] = replace(ref, c=0.2, lmax=3., profile="harmonic", end=6.)
    cases["conv_64x128_dt0.01"] = replace(ref, ny=64, nl=128)
    cases["conv_128x256_dt0.005"] = replace(ref, dt=0.005)
    cases["conv_128x256_kdr1"] = replace(ref, refresh=1)
    cases["conv_128x256_specdiff"] = replace(ref, mode="spec")
    cases["conv_192x384_dt0.01"] = replace(ref, ny=192, nl=384)
    for d in (0.25, 0.5, 1.):
        # Here c stores the rod length d. A is the prescribed mean density.
        cases[f"HR_d{d}_rho0.2_ell40"] = replace(ref, c=d, ell=40, A=0.2, profile="rods")
    return cases


def review_cases():
    cases = {}
    for ny in (128, 192):
        for V in (0.3, 1.0):
            cases[f"V{V}_ell80_n{ny}"] = Case(V=V, ny=ny, nl=2*ny)
    for V in (0.4, 0.5, 0.6, 0.9):
        cases[f"V{V}_ell20_n128"] = Case(V=V, ell=20)
    for ny in (128, 192):
        for V in (0.3, 0.6):
            cases[f"V{V}_ell1600_n{ny}"] = Case(V=V, ell=1600, ny=ny, nl=2*ny, end=1.)
    # The last crossing for the stronger trap approaches the coarsest grid limit.
    cases["V0.6_ell1600_n256"] = Case(V=0.6, ell=1600, ny=256, nl=512, end=1.)
    # Hold the interval between diffusion-kernel updates at 0.04 in tau.
    cases["V0.6_ell1600_n192_halfstep"] = replace(
        cases["V0.6_ell1600_n192"], dt=.005, refresh=8)
    return cases


def initialize(p):
    harm = p.profile == "harmonic"
    domain = 3.5 if harm else 0.5
    y, dy, lam, dl = base.make_grid(p.ny, p.nl, p.lmax, -domain, domain)
    U = 0.5*y**2 if harm else p.V*np.cos(2*np.pi*y)
    Up = y if harm else -2*np.pi*p.V*np.sin(2*np.pi*y)
    model = "HR" if p.profile == "rods" else "LL"
    K = base.build_kernel(lam, dl, model, p.c)
    if p.profile == "edges":
        n = sum(p.A/(1+np.exp((np.abs(lam-a)-0.18)/0.03)) for a in (-1., 1.))
        kp = np.linalg.solve(np.eye(p.nl) - (K*dl)*n[None, :], np.ones(p.nl))
        r = np.broadcast_to(n*kp/(2*np.pi), (p.ny, p.nl)).copy()
    else:
        env = np.exp(-0.5*(y/0.35)**2) if harm else None
        r = base.make_bragg_rho(p.ny, lam, dl, K, 1., p.sigma, p.A, model, env)
        if model == "HR":
            r *= p.A/(r[0].sum()*dl)
    return r, y, dy, lam, dl, U, Up, model


def pack_snaps(data, snaps):
    for tv, s in snaps.items():
        for key in ("k", "F", "rhat"):
            data[f"t{tv}_{key}"] = s[key]
        data[f"t{tv}_meta"] = np.array([s[k] for k in META])
        if not np.all(np.isfinite(data[f"t{tv}_meta"])) or s["N_err"] > 1.e-8:
            raise ArithmeticError(f"failed mass or finiteness check at tau={tv}")


def simulate(p, name="", verbose=False, checkpoint_file=None):
    r, y, dy, lam, dl, U, Up, model = initialize(p)
    taus = tuple(t for t in TAUS if t <= p.end)
    if p.profile == "harmonic":
        taus = (0., 2., 4., 6.)
    if p.end not in taus:
        taus += (p.end,)
    resume = None
    data = {}
    if checkpoint_file is not None and checkpoint_file.exists():
        with np.load(checkpoint_file) as q:
            if str(q["case"]) != repr(p):
                raise ValueError("checkpoint parameters differ from run")
            resume = (int(q["step"]), q["rho"])
            data = {k: q[k] for k in q.files if k.startswith("t")}
        if verbose:
            print(f"  [{name}] resuming step {resume[0]}", flush=True)

    def save_checkpoint(step, rho, snaps):
        if step % 20 != 0:
            return
        pack_snaps(data, snaps)
        tmp = checkpoint_file.with_suffix(".part.npz")
        np.savez(tmp, case=repr(p), step=step, rho=rho, **data)
        tmp.replace(checkpoint_file)
        if verbose:
            print(f"  [{name}] saved step {step}", flush=True)

    res = sp.evolve_spectral(r, y, dy, lam, dl, U, Up, p.ell, 1., model, p.c,
                             tau_max=p.end, dt=p.dt, diffusive=True, snap_taus=taus,
                             use_parity=(p.profile != "harmonic"), kdr_refresh=p.refresh,
                             diff_mode=p.mode, verbose=verbose, label=name, resume=resume,
                             checkpoint=save_checkpoint if checkpoint_file else None)
    data.update(y=y, lam=lam, **asdict(p), N0=res["N0"], E0=res["E0"],
                fields=np.asarray(META))
    data["N_box" if p.profile == "harmonic" else "N_period"] = res["N0"]*p.ell
    pack_snaps(data, res["snaps"])
    if any(f"t{tv}_meta" not in data for tv in taus):
        raise ArithmeticError(f"incomplete trajectory {name}")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*", help="case names, default all review cases")
    parser.add_argument("--list", action="store_true", help="show case definitions")
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--original", action="store_true",
                        help="replay original cases to a separate directory")
    parser.add_argument("--checkpoint-dir", type=Path,
                        help="periodically save or resume at a kernel refresh boundary")
    opts = parser.parse_args()
    cases = original_cases() if opts.original else review_cases()
    if opts.original and opts.output == OUT:
        opts.output = OUT / "replay"
    if opts.list:
        for name, pars in cases.items():
            print(name, pars)
        return
    opts.output.mkdir(exist_ok=True, parents=True)
    for name in opts.names or cases:
        if name not in cases:
            parser.error(f"unknown case {name}, use --list")
        ckpt = None
        if opts.checkpoint_dir:
            opts.checkpoint_dir.mkdir(exist_ok=True, parents=True)
            ckpt = opts.checkpoint_dir / f"{name}.restart.npz"
        result = simulate(cases[name], name=name, verbose=True, checkpoint_file=ckpt)
        target = opts.output / f"{name}.npz"
        tmp = target.with_suffix(".part.npz")
        np.savez_compressed(tmp, **result)
        tmp.replace(target)
        if ckpt is not None:
            ckpt.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
