# PC-010553: Can discharge of a deep mantle pond supply a large igneous province?

## Result Summary

In 2D axisymmetric Extended-Boussinesq simulations with anhydrous decompression melting (`code/axisym_pond.c`), a domed (Gaussian-bottom) hot pond of $8.95\times 10^8\text{ km}^3$, $300\text{ km}$ thick, with no compositional density excess ($B=0$), $\Delta T = 400\text{ K}$, upper/lower-mantle viscosity $10^{20} / 3\times 10^{21}\text{ Pa s}$, lithosphere $120\text{ km}$ thick, and a 660 km endothermic phase transition with **phase density jump $\Delta\rho_{660} = 260\text{ kg m}^{-3}$, Clapeyron slope $\gamma_{660} = -2.5\text{ MPa K}^{-1}$, and $15\text{ km}$ half-width**, breaks through 660 km and yields $1.44\times 10^6\text{ km}^3$ of melt in its peak $1\text{ Myr}$ (`120×80` grid), above the $0.65\times 10^6\text{ km}^3$ benchmark.

**Why $\Delta\rho_{660} = 260\text{ kg m}^{-3}$ is used alongside a $389\text{ kg m}^{-3}$ jump in the reference density profile:** Our smooth PREM-like background density profile $\rho_{\text{ref}}(d)$ jumps by $389\text{ kg m}^{-3}$ across 660 km ($3992 \to 4381\text{ kg m}^{-3}$, $9.3\%$; Dziewonski & Anderson 1981). In a pyrolitic mantle ($\sim 60\%$ olivine, $\sim 40\%$ pyroxene/garnet), only the sharp **post-spinel** transition (ringwoodite $\to$ bridgmanite + ferropericlase, $\sim 5\text{–}6.2\%$ of $\rho_{660} = 4186.5\text{ kg m}^{-3}$, i.e., $\sim 210\text{–}260\text{ kg m}^{-3}$, also matching seismic precursor estimates of $4\text{–}6\%$; Shearer & Flanagan 1999) has a negative (endothermic) Clapeyron slope. The remaining $\sim 129\text{ kg m}^{-3}$ of PREM's step comes from the broader **majorite-garnet $\to$ bridgmanite** transition over $\sim 660\text{–}750\text{ km}$, which has a *positive* Clapeyron slope (Weidner & Wang 1998; Hirose 2002) and aids rather than resists hot plume ascent. In the Extended-Boussinesq Stokes equations, the static jump in $\rho_{\text{ref}}(d)$ cancels hydrostatically and enters only the thermal buoyancy prefactor and lithostatic pressure (matching $\rho_{\text{ref}}$'s step to $260\text{ kg m}^{-3}$ changes peak 1-Myr melt by only $-3.4\%$). Dynamically splitting PREM's $389\text{ kg m}^{-3}$ into $260\text{ kg m}^{-3}$ endothermic post-spinel plus $129\text{ kg m}^{-3}$ positive-Clapeyron garnet ($\gamma_{\text{gt}} = +1.3\text{ to }+1.8\text{ MPa K}^{-1}$ at $700\text{ km}$) makes breakout faster and raises peak 1-Myr melt ($1.29\times 10^6$ vs $1.18\times 10^6\text{ km}^3$ on `96×64`), confirming that using $260\text{ kg m}^{-3}$ alone is conservative relative to two-phase pyrolite. On a vertically refined `72×96` grid ($\Delta z = 13.75\text{ km}$), sharpening the 660 km half-width from $15$ to $8\text{ km}$ reduces 1-Myr melt by only $-12.1\%$ ($1.08 \to 0.95\times 10^6\text{ km}^3$).

**Effect of using $\Delta\rho_{660} = 389\text{ kg m}^{-3}$:** With $\Delta\rho_{660} = 389\text{ kg m}^{-3}$ and the other reference settings unchanged ($\gamma_{660} = -2.5\text{ MPa K}^{-1}$, $15\text{ km}$ half-width, $h_p = 300\text{ km}$, $\Delta T = 400\text{ K}$, $B = 0$), $P_{660}$ increases from $0.606$ to $0.907$ and **the pond stays trapped near 660 km and produces no melt** (verified at `72×48` through $25\text{ Myr}$, `96×64`, and the reference `120×80` grid: $d_{\text{top,min}} = 620\text{–}628\text{ km}$, $V_{>250} = 0$, $V_{\text{melt}} = 0$). At $\gamma_{660} = -2.5\text{ MPa K}^{-1}$, the critical phase density jump is bracketed at $\Delta\rho_{660,\text{crit}} \in (340, 360)\text{ kg m}^{-3}$ (`72×48` and `96×64`); with $\Delta\rho_{660} = 389\text{ kg m}^{-3}$, breakout requires lowering $P_{660}$ via a weaker Clapeyron slope (e.g., $\gamma_{660} = -2.0$ or $-1.5\text{ MPa K}^{-1}$) or a thicker pond ($h_p = 450\text{ km}$).

In addition, a laterally uniform pond with crests of $15\text{–}60\text{ km}$ slumps back without melting, a compositional buoyancy number of $B = 0.30$ traps the reference pond, and the reference pure-thermal breakouts drain only about $29\text{–}32\%$ of the pond across 660 km.

## Contents

- `solution.md` — Full quantitative report, physical formulation, verification benchmarks, parameter sweeps, 660 km density-jump checks, convergence analysis, and limitations.
- `result.json` — Structured summary of the revised claim, verification, literature record, and weakest step.
- `reproduce.sh` — Fast (~2–3 min) verification and spot-check script (analytical benchmarks + null, reference `drho660=260`, trapped `B=0.30`, and trapped `drho660=389` runs).
- `code/` — C Stokes–thermochemical solver (`axisym_pond.c`), analytical theory script (`analytical_theory.py`), targeted 660 km check drivers (`run_drho660_checks.py`, `run_660_physics_checks.py`), full sweep scripts (`run_suite1.py`, `run_suite2.py`, `run_suite3b.py`), and figure generator (`make_figures.py`).
- `data/` — Summary tables (`suite1_summary.csv`, `suite2_summary.csv`, `suite3_summary.csv`, `drho660_checks_summary.csv`, `phys660_checks_summary.csv`) and key time-series CSVs.
- `figures/` — Figures 1–6 referenced in `solution.md`.

## Quick Reproduction

```bash
bash reproduce.sh
python3 code/run_drho660_checks.py     # optional (~20 min on 2 cores): 18 drho660/gamma660 & fine-grid checks
python3 code/run_660_physics_checks.py # optional (~30 min on 2 cores): 16 two-phase pyrolite, rho_ref & width checks
```
