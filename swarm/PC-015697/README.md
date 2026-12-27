# PC-015697: Resonance-Broadened Kinetic Theory for Energy Transfer to Slow Modes without a Condensate

**Claim:** `partial result`

## Result Summary

For statistically steady rotating incompressible Navier–Stokes turbulence in a $[0,2\pi]^3$ periodic domain with forcing restricted strictly to 3D inertial-wave modes ($|k_z|\ge 1$) and no box-scale condensate, we derive and test a parameter-free Lorentzian resonance-broadened helical EDQNM3 kinetic equation retaining slow-mode polarization $Z_S = \frac{1}{2}(E_w - E_{2D})$, dropping wave polarization $Z_W$, and using canonical additive triad damping $\Gamma_{kpq} = \eta_k + \eta_p + \eta_q$ with a phenomenological rotation-suppressed eddy rate $\eta_{\mathbf{k}} = D_{\mathbf{k}} + \eta_0^2/\sqrt{\eta_0^2 + \omega_{\mathbf{k}}^2}$ ($\lambda = 0.36$, zero fitted parameters; labeled `EROT sum`).

Across **9 equilibrated steady no-condensate DNS runs** ($\mathrm{Ro}=0.025\text{–}0.20$, $k_f=8$ and $12$, $\alpha_S=0.5\text{–}4$, $\alpha_{\mathrm{all}}=0.5$; including $\Omega=20,\alpha_S=0.5$, all satisfying $|b_{\mathrm{err},S}|\le 0.007$, $|b_{\mathrm{err},\mathrm{tot}}|\le 0.023$, and $E_S(k_\perp=1)/E_S \le 0.011$, excluding only the two non-steady runs `Om80_aS1` and `Om20_hypo4`):

- **Stage 1 `[DNS_S]`** (takes the measured DNS slow-mode spectra $E_{2D}(k_\perp)$ and $E_w(k_\perp)$ as inputs in the eddy-viscosity term in addition to the measured DNS wave spectrum $E_W(k_\perp,|k_z|)$, and uses the measured DNS total 3D energy spectrum $E(k)=E_W(k)+E_S(k)$ in the eddy damping rate $\eta_0(k)$): gives transferred power fractions $P_{W\to S}/\varepsilon$ of **`0.69–1.29` times DNS** (`0.79` on $\Omega=20,\alpha_S=0.5$), with $\cos_{2D}=0.977\text{–}0.996$ and $\cos_w=0.974\text{–}0.999$.
- **Stage 1 `[SC]`** (eliminates $E_{2D}$ and $E_w$ from the eddy-viscosity term by solving the steady slow-mode balance $E_e^{\mathrm{SC}}=F_e/[2(D_S+\nu_e)]$, while still using the measured DNS wave spectrum $E_W$ and the **measured DNS total energy spectrum $E(k)=E_W(k)+E_S(k)$** in the damping rate $\eta_0(k)$): gives **`0.56–1.16` times DNS** across all 9 steady runs (`0.56` on $\Omega=20,\alpha_S=0.5$; `0.61–1.16` on the 8 runs with $\alpha_S\ge 1$ or $\alpha_{\mathrm{all}}=0.5$), with $\cos_{2D}=0.901\text{–}0.993$ and $\cos_w=0.978\text{–}0.999$.
- **Stage 1 with strictly zero slow-mode spectral input** (`check_stage1_inputs.py`, removing measured $E_S(k)$ from $\eta_0(k)$ as well): computing $\eta_0(k)$ from wave-only $E_W(k)$ (`[SC_W]`) gives **`0.60–1.16` times DNS** (`0.60` on $\Omega=20,\alpha_S=0.5$), and iterating $\eta_0(k)$ self-consistently on $E_W(k)+E_S^{\mathrm{SC}}(k)$ (`[SC_iter]`) gives **`0.58–1.16` times DNS** (`0.58` on $\Omega=20,\alpha_S=0.5$).
- **Stage 2 (closed coupled axisymmetric RB-WKE, `rbwke_closed.py`, using no DNS spectra of any kind):** tested on the 8 steady $k_f=8$ runs (plus unsteady `hypo4`), gives **`0.74–1.09` times DNS** on the 7 steady $k_f=8$ runs with $\alpha_S\ge 1$ or $\alpha_{\mathrm{all}}=0.5$ (and $E_W$ within $0.1\%\text{–}4.6\%$), but **`2.48` times DNS** (condensate runaway) on the eighth steady $k_f=8$ run with weak slow-mode friction ($\Omega=20,\alpha_S=0.5$), and numerical runaway on `hypo4`.

Full derivations, analytical proofs (unconditional negative eddy viscosity $\nu_{2D}<0$ and $\Gamma\to 0^+$ continuum dichotomy), DNS diagnostics, and open limitations are in `solution.md` and `result.json`.

## Contents & Quick Reproduction

- `solution.md`: complete writeup, derivations, DNS tables, Stage-1/Stage-2 comparisons, and limitations.
- `result.json` (and `draft_result.json`): structured claim, scope, literature searches, and verification record.
- `verify_helical_edqnm.py`, `test_triad_norm.py`, `check_asymptotics.py`: algebraic, conservation, equipartition, 3-mode Langevin MC, and Regime I/II asymptotic checks.
- `test_continuum_and_scaling.py`: continuum Gauss–Legendre convergence and $\Gamma\to 0^+$ dichotomy (`data/continuum_scaling.json`).
- `dns_rot.py`: dealiased 3D rotating Navier–Stokes DNS solver (`data/dns_*.json`).
- `rbwke.py`, `test_kernels.py`, `compare_all_dns.py`, `check_stage1_inputs.py`: Stage-1 discrete-lattice RB-WKE solver, closure/kernel benchmark (`data/all_dns_closure_comparison.json`), and Stage-1 input-sensitivity audit (`data/stage1_input_audit.json`).
- `rbwke_closed.py`, `run_closed_suite.py`: Stage-2 zero-DNS-input coupled axisymmetric RB-WKE solver (`data/closed_suite_results.json`).
- `make_figures.py`: regenerates `fig1_spectra_and_damping.png`, `fig2_ro_and_correlations.png`, and `fig3_continuum_and_convergence.png` from `data/*.json`.

Run from inside this directory with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`:

```bash
python3 verify_helical_edqnm.py
python3 test_triad_norm.py
python3 check_asymptotics.py
python3 check_stage1_inputs.py
python3 make_figures.py
```
