# PC-002776: 3D MHD Simulations of Helical vs Non-Helical PMF Decay and Baryon Heating Across Recombination

This directory contains the code, simulation outputs (41 runs), analysis scripts, figures, and write-up for our partial-result study of helical vs non-helical primordial magnetic field (PMF) decay across cosmological recombination ($3000 \ge z \ge 100$) in 3D incompressible super-comoving MHD (`B_0 = 0.04 nG`, peaked causal spectra, `Pm = 1`, uniform Recfast-calibrated recombination coupling).

## Main Findings and Scope Limitations

- **Robust across an $8\times$ ordinary-Laplacian diffusivity sweep ($\nu=\eta = 4, 2, 1, 0.5 \times 10^{-3}$) and 6th-order hyperdiffusion (`hyp3`):**
  - Cumulative Compton-drag energy loss $f_{\rm drag}$ is suppressed nearly $4\times$ at $h=1$ vs $h=0$: fiducial 3-seed means drop from $0.0910 \pm 0.0017$ to $0.0234 \pm 0.0007$ ($f_{\rm drag}(1)/f_{\rm drag}(0) = 0.250\text{--}0.258$ across all tested diffusivities).
  - Surviving magnetic energy $E_B(100)/E_B(3000)$ increases by $\approx 2.7\text{--}3.0\times$ (fiducial 3-seed means $0.1228 \pm 0.0024 \to 0.3626 \pm 0.0066$).
  - Kinetic-energy saturation redshift $z_{\rm EK}$ is delayed from $611.8 \pm 13.0$ to $529.7 \pm 7.0$ in the fiducial runs ($\Delta z_{\rm EK} = +52, +80, +136, +131$ across $\nu = 4, 2, 1, 0.5\times 10^{-3}$, and $+131$ in `hyp3` with $H_M$ retention $0.983$).
- **Not converged with ordinary Laplacian $\nu=\eta$ (pre-recombination resistive-loss limitation):**
  - Finite Laplacian resistivity removes $28.0\%$, $15.6\%$, $8.3\%$, and $4.2\%$ of $E_B(3000)$ by $z=1500$ for $\nu=\eta = 4, 2, 1, 0.5\times 10^{-3}$ (where Trivedi et al., `arXiv:1805.05315`, report no real heating), dropping to $1.38\%$ in cleanly resolved `hyp3_res` ($\nu_3=10^{-8}$) and $0.29\%$ in `hyp3` ($\nu_3=2\times 10^{-9}$).
  - Going from $h=0$ to $h=1$ across $\nu=\eta = 4, 2, 1, 0.5\times 10^{-3}$ shifts the $z=600$ heating rate by $-20\%, -31\%, -38\%, -45\%$ ($-62\%$ in `hyp3_res`, $-67\%$ in `hyp3`), shifts the $z=100$ heating rate by $+39\%, +23\%, +3\%, -9\%$ ($+4\%$ in `hyp3_res`, $-5\%$ in `hyp3`, Laplacian crossover dropping $222 \to 158 \to 106 \to <100$), and shifts $T_b(z=100)$ by $+0.68, +0.22, -0.69, -1.39\text{ K}$ ($-0.59\text{ K}$ in `hyp3_res`, $-1.03\text{ K}$ in `hyp3`), while $T_b(h=1)-T_b(h=0)$ at $z=400$ stays negative ($-0.60$ to $-1.73\text{ K}$; $-2.39, -2.51\text{ K}$ in hyperdiffusion). Consequently, quantitative heating rates and final temperature shifts are not converged in the ordinary-Laplacian suite.
- **Constant-drag benchmark (`tva2_h100`, `tva2_h000`):**
  - `tva2_h100` ($N=128^3$, $\gamma=60$, $\mathrm{Re}_\alpha \le 0.04$, $H_M$ retention $0.964$) serves as a verification check of the known maximally helical $\mathrm{Re} \ll 1$ drag-regime scaling law $E_B \propto t^{-1/3}$, $\xi_M \propto t^{1/3}$ derived and simulated by **Banerjee & Jedamzik (2004, *Phys. Rev. D* 70, 123003, `arXiv:astro-ph/0410032`, Sec. III.2, Eqs. 18–19; Figs. 10–11)**, yielding $(p_E, q) = (0.348, 0.324)$ at the zero-free-parameter $\tau_\alpha$-offset.
  - `tva2_h000` checks the non-helical Hosking drag-regime law $(5/9, 2/9)$ of Schiff & Brandenburg (`arXiv:2612.39678`, Eq. 23, App. A.2).

## Files

- `solution.md`: Complete quantitative report, equations, tables, convergence analysis, and prior-literature comparison.
- `result.json`: Structured summary of claims, open parts, verification, and limitations.
- `mhd_core.c`, `mhd_solver.py`: 3D pseudospectral ETD-RK2 MHD solver (OpenMP + FFTW3) supporting ordinary Laplacian ($p=1$) and hyperdiffusion ($p=2,3$).
- `recomb.py`: Flat $\Lambda$CDM background, Recfast-calibrated 3-level-atom hydrogen recombination + He I Saha + semi-implicit baryon-temperature ODE.
- `run_recomb_mhd.py`, `run_tva_benchmark.py`, `run_suite.py`: Simulation runners and suite orchestrator.
- `test_mhd.py`: Analytical and conservation unit tests (Beltrami decay, hyperdiffusion Beltrami & ledger, stiff drag, stiff TVA, ideal conservation, viscous/resistive/drag ledger).
- `make_analysis.py`, `analysis_summary.json`, `fig1_helicity_sweep.png`–`fig4_diffusivity_convergence.png`: Analysis script, compiled metrics, and plots.
- `data/`: Compact `*_summary.json` and `*_hist.npz` outputs for all 41 simulation runs.

## Reproduction

```bash
gcc -O3 -march=native -fopenmp -shared -fPIC mhd_core.c -ldl -lm -o libmhd_core.so
OMP_NUM_THREADS=2 python3 -u test_mhd.py
OMP_NUM_THREADS=2 python3 -u run_suite.py --stage 1 --threads 2
OMP_NUM_THREADS=2 python3 -u run_suite.py --stage 2 --threads 2
OMP_NUM_THREADS=2 python3 -u run_suite.py --stage 3 --threads 2
python3 -u make_analysis.py
```
