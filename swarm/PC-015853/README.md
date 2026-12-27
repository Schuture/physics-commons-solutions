# PC-015853: Hawking and Rotational-Superradiant Mixing of Entangled Modes in a Rotating Laboratory Analogue

**Claim:** Partial result (linearized bosonic fluctuations on fixed stationary axisymmetric draining-vortex backgrounds).

## Summary of Main Results

1. **Model 1 — Exact nondispersive $(2+1)$D draining-bathtub acoustic vortex ($c_s = \hbar = k_B = 1$, $A = 1$, $0 \le \beta = B/A \le 1.5$):**
   - Full complex scattering matrices and phase-retaining $6\times 6$ symplectic two-stage cascade $\mathbf{S}_{\omega m}^{(\mathrm{tot})} = \mathbf{S}_{\omega m}^{(\mathrm{erg})}\mathbf{S}_{\omega m}^{(\mathrm{H})}$ (matching Table 2 of arXiv:2609.00642 to every quoted digit, symplectic residual $\le 1.16\times 10^{-11}$).
   - **Exact PPT / Cauchy–Schwarz thresholds** (vacuum horizon inputs, thermal exterior input $n_{\mathrm{env}}$; $g = |\mathcal{R}_m|^2 - 1$, $\Gamma_m = 1 - |\mathcal{R}_m|^2$, $h = (e^{|\omega - m\Omega_H|/T_H} - 1)^{-1}$): in non-superradiant (NSR) modes, $\mathrm{out}|\mathrm{dn}$ is entangled iff $n_{\mathrm{env}} < \Gamma_m/(1-\Gamma_m)$ (independent of $T_H$); in superradiant (SR) modes, $\mathrm{out}|\mathrm{down}$ is entangled iff $g(1+n_{\mathrm{env}}+h) - n_{\mathrm{env}}h > 0$ (giving $T_c = \infty$ for $h \le g$).
   - **Analytic theorems:** symmetric linear V-cusp and thermal separability gap of purely tripartite entanglement at $\omega = m\Omega_H$; universal 1-ebit asymptotic suppression limit $\lim_{h\to\infty}\mathrm{LN}(\mathrm{out}|\mathrm{down})|_{T_{\mathrm{env}}=0} = \log_2(1+2g)$; IR finiteness of all exterior-coupled entanglement rates.
   - **Integrated crossover:** at $T_{\mathrm{env}} = 0$, the SR entanglement rate $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{down})$ overtakes the Hawking rate $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{dn})$ at $\beta_* = B/A = 0.9893$, with SR supplying $49.51\%$ ($\beta=1.0$) and $69.48\%$ ($\beta=1.5$) of $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{int})$.

2. **Model 2 — Prescribed dispersive Bogoliubov draining polariton vortex (4th-order radial BdG ODE, $\xi \in [0, 2.0]$, $r_H = 19.4122$, $r_{\mathrm{in}} = 10$):**
   - **Horizon-referenced regimes:** The superradiant threshold is set by the horizon rotation rate $m\Omega(r_H) = 0.30750$ (for $m = +3$), with the reflectivity crossover $\omega_{\mathrm{SR}}(\xi)$ where $|\mathcal{R}|^2 = 1$ converging from $0.30283$ ($\xi = 1.0$) to $0.30750$ ($\xi \to 0$). All four windows at $\xi = 1.0$ are resolved: $2\times 2$ pure SR ($\omega < 0.2517$), $3\times 3$ mixed Hawking + horizon-SR ($0.2517 < \omega < 0.3028$, $|\mathcal{R}|^2 > 1$, e.g. $\omega = 0.28$: $|\mathcal{R}|^2 = 1.1362$, $\mathrm{LN}(\mathrm{o}|\mathrm{dn}) = 0.9776$, $\mathrm{LN}(\mathrm{o}|\mathrm{int}) = 1.2660$), $3\times 3$ horizon-NSR Hawking ($0.3028 < \omega < 0.9483$, $|\mathcal{R}|^2 < 1$, including $\omega = 0.40$ and $0.55$), and $2\times 2$ unitary ($\omega > 0.9483$).
   - **Exact $\xi \to 0$ three-stage baseline vs. finite-$\xi$ dispersive shifts:** The failure of a two-stage cascade at interior readout $r_{\mathrm{in}} = 10$ already arises in the zero-dispersion limit $\xi \to 0$ from interior Bogoliubov mode mixing $\mathbf{S}^{(\mathrm{int})}$ between $r_H = 19.4122$ and $r_{\mathrm{in}} = 10$ ($g_{\mathrm{int}} = 1.0409$ at $\omega = 0.40$). At $\omega = 0.40, m = +3, r_{\mathrm{in}} = 10, r_{\mathrm{out}} = 46$, the exact $\xi \to 0$ three-stage cascade $\mathbf{S}^{(\mathrm{int})}\mathbf{S}^{(\mathrm{ext})}\mathbf{S}^{(\mathrm{H})}$ gives $|S_{\mathrm{slow,in}}|^2 = 0.72926$ and anomalous-to-normal ratios $r_{\mathrm{out}} = 0.16396$ ($= e^{-2\pi\tilde\omega_H/\kappa}$), $r_{\mathrm{fast}} = 0.04785$, and $r_{\mathrm{slow}} = 0.57799$ — matching $\xi = 0.25$ ($0.72784, 0.16527, 0.04770, 0.57617$) to below $1\%$ ($\Delta r_{\mathrm{out}}/r_{\mathrm{out}} = +0.80\%$). Genuine $\xi$-dependent shifts grow at $\xi = 1.0$ ($r_{\mathrm{out}} = 100$) to $+15.5\%$ in $r_{\mathrm{out}}$ and $+5.9\%$ in $\mathrm{LN}(\mathrm{out}|\mathrm{int})$ at $\omega = 0.40$, and $-42.4\%$ in $\tanh^2 z_H^{\mathrm{eff}}$ / $+24.1\%$ in $\mathrm{LN}(\mathrm{o}|\mathrm{dn})$ at $\omega = 0.28$, alongside dispersive channel cutoffs.

3. **Frequency- and azimuth-resolved differential protocol (Section 5 of `solution.md`):**
   - Combines (1) stimulated coherent probe spectroscopy of $\mathcal{R}_m(\omega), \mathcal{T}_m(\omega)$, (2) $m = 0$ / NSR horizon and bath calibration, and (3) $\pm m$ parity differentials plus regime-specific baseline subtractions:
     - **SR modes ($|\mathcal{R}_m|^2 > 1$):** unseeded baseline $\bar n_{\mathrm{erg}}^{(\mathrm{SR})} = n_{\mathrm{env}} + (|\mathcal{R}_m|^2 - 1)(1 + n_{\mathrm{env}})$, excess $\Delta\bar n_{\mathrm{mix}}^{(\mathrm{SR})} = (|\mathcal{R}_m|^2 - 1)h_m$, and $\Xi_{\mathrm{mix}}^{(\mathrm{SR})} = \langle a_{\mathrm{out}}a_{\mathrm{down}}\rangle / (\mathcal{R}_m t_m^*) - 1 - n_{\mathrm{env}} = h_m$.
     - **NSR modes ($|\mathcal{R}_m|^2 < 1$):** passive beam-splitter baseline $\bar n_{\mathrm{bs}}^{(\mathrm{NSR})} = |\mathcal{R}_m|^2 n_{\mathrm{env}}$, excess $\Delta\bar n_{\mathrm{mix}}^{(\mathrm{NSR})} = (1 - |\mathcal{R}_m|^2)h_m$, and $\Xi_{\mathrm{mix}}^{(\mathrm{NSR})} = n_{\mathrm{env}} - \langle a_{\mathrm{out}}^\dagger a_{\mathrm{down}}\rangle / (\mathcal{R}_m^* t_m) = h_m$ (with $\langle a_{\mathrm{out}}a_{\mathrm{down}}\rangle = 0$).
   - Separates $\mathbf{S}^{(\mathrm{int})}$-sensitive interior correlators (invertible via calibrated $\mathbf{U}_{\mathrm{int}}$) from $\mathbf{S}^{(\mathrm{int})}$-invariant exterior observables ($|\mathcal{R}_m|^2$, $\Delta\bar n_{\mathrm{mix}}^{(\mathrm{SR/NSR})}$, $r_{\mathrm{out}}$, $\mathrm{LN}(\mathrm{out}|\mathrm{int})$).

## Reproduction

Run all 10 verification checks on a single CPU thread (~11 s):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_all.py
```

To regenerate the Model 2 $\xi \to 0$ baseline and horizon-referenced datasets from scratch (~35 s):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 generate_model2_revision.py
```

## Files

- `solution.md` — Full derivation, convergence tables, dispersive/interior-mixing separation, and measurement protocol.
- `result.json` — Structured summary of claim, verification, closest prior work, and open scope.
- `model1_dbt.py` — Nondispersive draining-bathtub radial ODE solver.
- `gaussian_cascade.py` — Phase-retaining $2N\times 2N$ symplectic Gaussian engine and SR/NSR protocol diagnostics.
- `model2_polariton_bdg.py` — 4th-order radial BdG Magnus-4 + Redheffer star-product solver, exact $\xi \to 0$ three-stage solver (`solve_nd_3stage`), algebraic three-stage factorization, and three-stage protocol diagnostics.
- `generate_model2_revision.py` — Generator for `model2_xi0_baseline.json` and revised Model 2 datasets.
- `reproduce_all.py` — Self-contained verification script (10 assertions).
- `model1_convergence.json`, `model1_thermal.json`, `model1_extras.json`, `model2_results.json`, `model2_checks.json`, `model2_adiabatic_and_matrix.json`, `model2_xi0_baseline.json` — Verified numerical datasets.

## What Remains Open

A self-consistent nonlinear 2D driven-dissipative Gross–Pitaevskii plus truncated-Wigner simulation of a draining polariton vortex with non-uniform density $n_0(r)$, intrinsic linewidth $\gamma$ inside the BdG operator (including possible near-horizon QNMs), microscopic exciton-reservoir and lattice-phonon noise spectra, finite spatial/OAM detection apertures, and SNR integration-time estimates remains open.
