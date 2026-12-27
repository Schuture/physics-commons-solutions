#!/usr/bin/env python3
"""Draw the figures in solution.md from the same arrays as compute_summary.py."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, LogLocator
import collisionless as cl
import tg_control as tq
import compute_summary as cs

OUT = Path(__file__).resolve().parent / "figures"
NAVY, TEAL, RED = "#213e60", "#00796e", "#be4e26"
GREY, GRID = "#576577", "#e1e8ed"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5,
                     "axes.labelcolor": NAVY, "axes.edgecolor": "#9aabb6",
                     "axes.titlecolor": NAVY, "axes.titleweight": "bold",
                     "axes.titlesize": 11., "axes.spines.top": False,
                     "axes.spines.right": False, "xtick.color": GREY,
                     "ytick.color": GREY, "text.color": NAVY,
                     "axes.axisbelow": True, "legend.frameon": False,
                     "figure.dpi": 120, "savefig.dpi": 180})


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.png", bbox_inches="tight", facecolor="white", pad_inches=.11)
    plt.close(fig)


def trapping():
    with np.load(cl.PATH) as d, np.load(tq.PATH) as quantum:
        v, k, ts = d["V"], d["k"], d["tau"]
        F = d["F"][:, -1].sum(axis=1)
        trap = d["F"][:, -1, 0, 0, 0]
        turn = d["turn"][:, -1]
        x = np.linspace(0.1, 1., 721)
        fig, (left, right) = plt.subplots(1, 2, figsize=(10.0, 3.65), layout="constrained")
        for a in (left, right):
            a.set_xlim(.08, 1.025)
            a.set_xticks(np.arange(1, 11)/10)
            a.set_xlabel(r"Cosine amplitude $V_0$  ($\lambda_B=1$)")
            a.grid(axis="y", color=GRID, lw=.65)
            a.axvline(.5, color=GREY, ls=(0, (3, 3)), lw=.9)
        left.set_title("A    Collisionless orbit populations", loc="left", pad=10)
        left.plot(x, [cl.trapped(z, 0) for z in x], color=NAVY, ls="--", lw=1.3,
                  label="Trapped, zero width")
        left.plot(x, [cl.trapped(z) for z in x], color=TEAL, lw=1.7,
                  label=r"Trapped, $\sigma_\lambda=0.1$")
        left.scatter(v, trap, color=TEAL, s=19., edgecolors="white", lw=.6, zorder=4)
        left.plot(v, turn, color=RED, lw=1.25, marker="^", ms=4.5, mec="white", mew=.4,
                  label=r"Turned by $\tau=1$")
        left.set_ylim(-.016, .55)
        left.set_ylabel("Fraction of all particles")
        left.legend(loc="upper left", fontsize=8.8, handlelength=2.0)
        right.set_title("B    High-wavenumber amplitude", loc="left", pad=10)
        for i, (time, color) in enumerate(((1., TEAL), (2., RED))):
            j = np.flatnonzero(ts == time)[0]
            rms = [cs.band(k, abs(f[j]/f[j, 0]), 80, 160)[0] for f in F]
            right.plot(v, 1.e3*np.array(rms), color=color, marker="o", ms=4.5, lw=1.5,
                       mew=.4, mec="white", label=rf"Euler, $\tau={time:g}$")
            Q = []
            for v0 in tq.TRAPS:
                p, q = [quantum[f"ell640_V{v0}_{fld}"] for fld in ("p", "q")]
                rq = abs(q[i] @ np.cos(p[:, None]*k[None, :]))
                Q.append(cs.band(k, rq, 80, 160)[0])
            right.scatter(tq.TRAPS, 1.e3*np.array(Q), s=48, marker="s", edgecolor=color,
                          facecolor="none", lw=1.1, zorder=5)
        right.set_ylabel(r"$10^3 B_{80:160}$")
        right.set_ylim(-.15, 4.4)
        handles, labels = right.get_legend_handles_labels()
        handles += [Line2D([], [], color=GREY, marker="s", mfc="none", ls="none", ms=6)]
        right.legend(handles, labels+[r"Ring, $\ell=640$"], loc="upper left", fontsize=8.8)
        save(fig, "orbits")


def traps():
    fig, axes = plt.subplots(1, 2, figsize=(10., 3.5), sharey=True, layout="constrained")
    for a, ell, lab in zip(axes, (20, 80), ("A", "B")):
        a.set_title(lab+rf"    $\ell={ell}$", loc="left", pad=8)
        a.set_yscale("log")
        a.set_xlim(0., 135)
        a.set_ylim(1.e-7, 1.5)
        a.axvspan(40., 80., fc="#edf2f4", zorder=-5)
        a.yaxis.set_major_locator(LogLocator(base=10., numticks=9))
        a.grid(axis="y", color=GRID, lw=.6)
        a.axhline(1.e-4, ls=(0,(4,3)), lw=1., color=GREY)
        for v, color in ((.3, TEAL), (1., RED)):
            name = f"LL_c0.2_V{v}_ell20" if ell == 20 else f"V{v}_ell80_n192"
            s = cs.load_case(name)[2.]
            k, R = s["k"], s["F"]/s["F"][0]
            cutoff = cs.k_sink_interp(k, R)
            a.plot(k, R, color=color, alpha=.57, lw=.7, marker=".", ms=2.4)
            a.plot(k, np.maximum.accumulate(R[::-1])[::-1], color=color, lw=1.6,
                   label=rf"$V_0={v:.1f}$    $k_{{-4}}={cutoff:.1f}$")
            a.scatter(cutoff, 1.e-4, s=38, fc=color, edgecolors="white", lw=.8, zorder=6)
        a.set_xlabel(r"Rapidity wavenumber $k$")
        a.xaxis.set_major_locator(MultipleLocator(20))
        a.legend(loc="upper right", fontsize=8.7)
    axes[0].set_ylabel(r"Normalized amplitude $R(k)$")
    save(fig, "trap_spectra")


def phase_space():
    name = "LL_c0.5_ell80_192x384"
    p, data = cs.LEGACY[name], cs.load_case(name)
    times = (0., 0.5, 1., 3.)
    with np.load(cs.FS / f"{name}.npz") as d:
        y, lam = d["y"], d["lam"]
        densities = [cs.initialize(p)[0]] + [d[f"t{t}_rho"] for t in times[1:]]
    dy = y[1]-y[0]
    dl = lam[1]-lam[0]
    extent = [y[0]-dy/2, y[-1]+dy/2, lam[0]-dl/2, lam[-1]+dl/2]
    fig, axes = plt.subplots(3, 4, figsize=(10., 5.7), sharex="row", sharey="row",
                              layout="constrained", gridspec_kw={"height_ratios": [1.65, 1., 1.2]})
    for i, (t, rho) in enumerate(zip(times, densities)):
        top, mid, low = axes[:, i]
        snap = data[t]
        # Archived 2D snapshots are float32. The solver stored the integrated
        # profiles in float64 before compressing the fields.
        err = abs(rho.sum(axis=0, dtype=float)*dy - snap["rhat"])
        tol = np.finfo(rho.dtype).eps*np.mean(abs(rho), axis=0, dtype=float) + 1.e-13
        if np.any(err > tol):
            raise ArithmeticError("phase-space snapshot and integrated profile mismatch")
        top.set_title(rf"$\tau = {t:g}$", pad=7)
        img = top.imshow(rho.T, origin="lower", extent=extent, cmap="magma", aspect="auto",
                         interpolation="nearest", vmin=0., vmax=.15)
        top.set_ylim(-2., 2.)
        top.set_xticks([-.5, 0., .5])
        top.set_xlabel(r"$y=x/\ell$")
        for sp in top.spines.values():
            sp.set_visible(False)
        mid.fill_between(lam, snap["rhat"], color=TEAL, alpha=.22)
        mid.plot(lam, snap["rhat"], color=TEAL, lw=1.3)
        mid.grid(axis="y", color=GRID, lw=.6)
        mid.set_xlim(-2, 2)
        mid.set_ylim(0, .13)
        mid.set_xlabel(r"$\lambda$")
        k, R = snap["k"], snap["F"]/snap["F"][0]
        k4 = cs.k_sink_interp(k, R)
        low.set_yscale("log")
        low.axhline(1.e-4, color=GREY, ls=(0,(3,3)), lw=.85)
        low.plot(k, R, color=NAVY, lw=.9)
        low.scatter(k4, 1.e-4, color=RED, s=24, zorder=4)
        low.set_ylim(1.e-6, 1.5)
        low.set_yticks([1.e-6, 1.e-4, 1.e-2, 1.])
        low.set_xlim(0., 140.)
        low.set_xlabel(r"$k$")
        low.set_xticks([0, 40, 80, 120])
    axes[0, 0].set_ylabel(r"Rapidity $\lambda$")
    axes[1, 0].set_ylabel(r"$h(\lambda)$")
    axes[2, 0].set_ylabel(r"$R(k)$")
    cb = fig.colorbar(img, ax=axes[0, :], fraction=.022, aspect=12, pad=.015)
    cb.set_label(r"$\rho(y,\lambda)$")
    save(fig, "phase_space")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("names", nargs="*", help="orbits, trap_spectra or phase_space (default all)")
    names = ap.parse_args().names
    funcs = {"orbits": trapping, "trap_spectra": traps, "phase_space": phase_space}
    for name in names or funcs:
        funcs[name]()
