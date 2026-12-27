# Revision report for PC-000889

## Main result

This is a partial mean-field result about a thermalized dye-microcavity photon gas. The model includes loss, finite dye-reservoir exchange, Kennard–Stepanov damping and a retarded, spatially nonlocal thermo-optic response. No mode in the nine sampled box spectra passes the chosen interaction-shift test. A static sound speed provides the velocity scale in the obstacle comparisons.

At half that speed the moving-defect force differs little from the force with conservative interactions switched off for the three primary thermo-optic scenarios, with identical radial nodes, speed, obstacle and dissipation within each pair. The dynamically stable Kerr-only baseline ($\tilde g_T = 0$, $\tilde g_K = 10^{-8}$, $n_0 = 100\,\mu{\rm m}^{-2}$) gives strictly positive drag at all tested speeds.

| Scenario | Bulk $F/F_{g=0,\rm diss}$ | Box $F/F_{g=0,\rm diss}$ | Low-speed drag ($v = 10^{-5}\,{\rm m/s}$) |
|---|---:|---:|---|
| Busley, slow thermal relaxation | 0.995454 | 0.999676 | Negative ($F/F_{\rm ideal} = -4.45\times 10^6$ bulk) |
| Busley, Dirichlet mirrors | 0.991548 | 0.978881 | Negative ($F/F_{\rm ideal} = -1.31\times 10^3$ bulk) |
| Stein | 0.999612 | 0.999340 | Negative ($F/F_{\rm ideal} = -1.10\times 10^7$ bulk) |
| Kerr only | 0.916754 | 0.997002 | Positive ($F/F_{\rm ideal} = +18.26$ bulk, $+1.53\times 10^{-30}\,{\rm N}$ box) |

The largest thermo-optic reduction at $v = 0.5 c_s$ is about 2.11%. Negative low-speed drag from the delayed thermal wake is restricted to the dynamically stable thermo-optic sets (all six stationary-stable thermo-optic scenarios in `low_speed_sign_all_sets`). In the static-flow protocol, integrating over the backward half-annulus gives a formal Klaers ratio of 1.002272 for an imposed flow with growing modes.

At fixed thermal coupling $1.47 \times 10^{-5}$, zero Kerr interaction, density $100\,\mu{\rm m}^{-2}$, box width $80\,\mu{\rm m}$ and KS coefficient $2.55 \times 10^{-4}$, the four-mode problem has growth from 13.03 fs to 0.4544 µs in $[\pi/L, 2.9\,\mu{\rm m}^{-1}]$ (13.01 fs to 0.4548 µs with the unrounded KS coefficient), and returns to stability at longer times without acoustic sound. The 0.106 µs bulk criterion assumes an adiabatic reservoir, zero KS damping, zero spatial diffusion and zero Kerr coupling.

Refining the continuous-band acoustic diagnostic on $[\pi/L, 2.9\,\mu{\rm m}^{-1}]$ (zero Kerr coupling, fixed 583 nm rates) supersedes the earlier coarse-grid scan values ($\tilde g \cdot n_0 \gtrsim (1.4\text{--}1.6)\times 10^{-3}\,\mu{\rm m}^{-2}$ and $\tau_{\rm th} \lesssim 9.5\,{\rm fs}$): marginal passage near $k = \pi/L$ requires $\tilde g_T n_0 > 1.179 \times 10^{-3}\,\mu{\rm m}^{-2}$ and $\tau_{\rm th} < 16.25\,{\rm fs}$ for $\eta_{\rm KS} = 2.55 \times 10^{-4}$ ($16.22\,{\rm fs}$ unrounded) using the $[k, 1.03k]$ finite-difference slope, or $\tilde g_T n_0 > 1.144 \times 10^{-3}\,\mu{\rm m}^{-2}$ and $\tau_{\rm th} < 16.75\,{\rm fs}$ ($16.72\,{\rm fs}$ unrounded) using the exact local logarithmic derivative. Along the short-time onset boundary, $\tilde g_T n_0 = 1.20 \times 10^{-3}\,\mu{\rm m}^{-2}$ passes up to $15.96\,{\rm fs}$ ($15.94\,{\rm fs}$ unrounded, Hurwitz-certified) and $1.47 \times 10^{-3}\,\mu{\rm m}^{-2}$ passes up to $13.03\,{\rm fs}$ ($13.01\,{\rm fs}$ unrounded). Requiring a factor-of-two acoustic band $[\pi/L, 2\pi/L]$ tightens the limits to $4.76 \times 10^{-3}\,\mu{\rm m}^{-2}$ and $4.02\,{\rm fs}$. All five boundary couplings ($1.1789\times 10^{-3}$, $1.1438\times 10^{-3}$, $1.20\times 10^{-3}$, $1.47\times 10^{-3}$ and $4.7624\times 10^{-3}\,\mu{\rm m}^{-2}$) are independently verified for both rounded and unrounded $\eta_{\rm KS}$ by exact rational Hurwitz isolation in `verify_certificate.py` (10 standard-library certificates). Because the quartic Hurwitz polynomial is a concave quadratic in $\mu_T/\kappa$ at $k_{\max}$ for all $\tau_{\rm th} > 0.00452\,{\rm fs}$, re-entrant stability is excluded for all $\tilde g_T n_0 > 0$: `verify_certificate.py` certifies in exact standard-library rational arithmetic a gap-free L-shaped exclusion of both the `[k, 1.03k]` diagnostic ($\{\tau_{\rm th} > \tau_{\rm exact} \text{ or } \tilde g_T n_0 \le 1.1438\times 10^{-3}\,\mu{\rm m}^{-2}\}$) and the exact local derivative $d\ln\mathrm{Re}\,\omega/d\ln k$ ($\{\tau_{\rm th} \ge 16.80\,{\rm fs} \text{ or } \tilde g_T n_0 \le 1.1419\times 10^{-3}\,\mu{\rm m}^{-2}\}$): every stable point on $(\tau_{\rm exact}, 0.3535\,\mu{\rm s})$ has $\tilde g_T n_0 < 1.1438\times 10^{-3}\,\mu{\rm m}^{-2}$, every stable $Q > 0.5$ mode on $[100\,{\rm fs}, 10\,{\rm ns}]$ has $\mathrm{Re}\,\omega/\epsilon_k < 1.25$, and every stable point on the overlapping long-time continuum $\tau_{\rm th} \in [10\,{\rm ns}, \infty)$ has $\mu_T/(\kappa^2\tau_{\rm th}) < 4\times 10^{-3}$ (approaching $w_\infty = 3.914\times 10^{-3}$ as $\tau_{\rm th}\to\infty$) and $\mathrm{Re}\,\omega/\epsilon_k < 1.004$ across the entire continuous band $k\in[\pi/L, 2.9\,\mu{\rm m}^{-1}]$ and every $\tilde g_T n_0 > 0$ (approaching the bare $g=0$ value $1.003320$). These diagnostic-specific thermal-time limits remain 8–13 orders of magnitude shorter than physical solvent thermal times ($\sim 2\,\mu{\rm s}$ to $0.1\,{\rm s}$).

## Reproduction

From the folder containing `solution.md`, use Python 3.10.19 and the package versions in `requirements.txt` (NumPy, SciPy, SymPy, Matplotlib). Run `python3 verify_results.py` to check all archived results, tables, refined acoustic limits, Kerr-only and thermo-optic low-speed signs, and outgoing-coordinate ring integrals, and `python3 verify_certificate.py` for the standard-library rational stability certificate (verified under `python3 -I -S -B` with site-packages disabled).

To rebuild all data files and figures cleanly on one core:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 drag_and_backscattering.py
python3 stability_window.py
python3 spectrum_and_stability.py
python3 vortex_and_coherence.py
python3 pde_verification.py
python3 phase_diagram.py
python3 verify_results.py --sweeps
python3 verify_certificate.py
```

## Sources and tools

Primary sources consulted:
* [Alaeian et al., arXiv:1710.01706](https://arxiv.org/abs/1710.01706) (New J. Phys. 19, 115009, 2017)
* [Stein, Vewinger and Pelster, arXiv:1906.06214](https://arxiv.org/abs/1906.06214) (New J. Phys. 21, 103044, 2019)
* [Keijsers et al., arXiv:2012.13463](https://arxiv.org/abs/2012.13463) (Phys. Rev. Research 6, 023266, 2024)
* [Busley et al., arXiv:2112.12787](https://arxiv.org/abs/2112.12787) (Science 375, 1403, 2022)
* [Stein and Pelster, arXiv:2109.11211](https://arxiv.org/abs/2109.11211) (2021) and [arXiv:2203.16955](https://arxiv.org/abs/2203.16955) (2022)
* [Erglis et al., arXiv:2502.14986](https://arxiv.org/abs/2502.14986) (Phys. Rev. Lett. 135, 033603, 2025)
* [Krauß et al., arXiv:2608.28862](https://arxiv.org/abs/2608.28862) (2026)

Tools: Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, SymPy 1.14.0, Matplotlib 3.10.8, and Ruff.

## What remains open

The calculations supply no experimental demonstration or general exclusion of superfluidity. The interaction strengths, heating times and exchange rates are model combinations, including rates transferred between wavelengths. Sampled momentum cutoffs approximate a finite trap. Noise, the thermal cloud, spatial inhomogeneity, flow preparation and vortex or current decay remain open.
