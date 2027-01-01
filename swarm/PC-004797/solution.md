# PC-004797: Physical Origin of the Compact TeV Halos around Middle-Aged Pulsars (Geminga & Monogem)

## 1. Executive Summary & Exact Claim

Using three coupled, converged physical-transport modules tested jointly against published HAWC 2024 energy-resolved (Table 5) and four-quadrant (Table 6) measurements of Geminga and Monogem, H.E.S.S. 2023 Geminga morphology (Table 4), XMM-Newton/NuSTAR 2024 synchrotron upper limits ($B < 2\,\mu\mathrm{G}$), Fermi-LAT/HAWC broadband injection constraints (Fang 2026), and verbatim DAMPE 2017 Table 1 local $e^-+e^+$ fluxes ($177.7\text{–}4262.4\,\mathrm{GeV}$, 24 bins), we establish the following quantitative results within the modeled parameter families:

1. **Pure isotropic ballistic-to-diffusive transport (Recchia et al. 2021) cannot replace suppressed diffusion and predicts the wrong energy-dependence sign.** Under an exact singularity-free relativistic Jüttner propagator with unsuppressed Galactic diffusion ($D_{\rm Gal}(E) = 4\times 10^{28}(E/\mathrm{GeV})^{1/3}\,\mathrm{cm^2\,s^{-1}}$, $D_{\rm Gal}(100\,\mathrm{TeV}) = 1.86\times 10^{30}\,\mathrm{cm^2\,s^{-1}}$), the apparent HAWC isotropic template diffusion coefficient drops $45\times$ to $D_{\rm app}(100\,\mathrm{TeV}) = 4.13\times 10^{28}\,\mathrm{cm^2\,s^{-1}}$ (Geminga) and $6.17\times 10^{28}\,\mathrm{cm^2\,s^{-1}}$ (Monogem) — still $9.4\times$ and $10.5\times$ above HAWC 2024 Table 5 ($\chi^2_{\rm T5} = 6431$ and $6951$ on 3 points, $k = 0$ fitted parameters, 3 dof; $23\text{–}24\%$ shape residuals; required $\eta_e = 65\%$ and $39\%$). Because $\lambda(E)=3D(E)/c$ grows with energy, ballistic steepening acts more strongly at $160\,\mathrm{TeV}$ than at $24\,\mathrm{TeV}$ and **flattens** the apparent slope to $\delta_{\rm app} = 0.14\text{–}0.32$ across $f_{\rm sup} \equiv D/D_{\rm Gal} \in [0.03, 1.0]$, opposite to HAWC's observed steepening ($\delta_{\rm Gem} = 0.66 \pm 0.13$, $\delta_{\rm Mon} = 0.58 \pm 0.14$). Matching HAWC under isotropic ballistic-diffusive transport requires genuine suppression $f_{\rm sup} \lesssim 0.004$ ($\gtrsim 250\times$).

2. **Transport-suppression constraints under anisotropic ambient-field diffusion + parallel ballistic transport, finite-$L_c$ steepening, and fitted isotropic nulls.** Fitting all 11 HAWC 2024 data points per pulsar (3 energy bands in Table 5 + 4 quadrant $D_{0,q}$ and 4 quadrant $\eta_q$ in Table 6) using a $100\,\mathrm{TeV}$-pivoted 3D anisotropic + parallel causal ballistic-to-diffusive solver (verified against 3D geodesic pitch-angle + Gillespie Ornstein-Uhlenbeck Monte Carlo to $<0.8\%$) with multi-start global optimization across the full $360^\circ$ azimuth range:
   - **Properly fitted isotropic null baselines (11 HAWC points):** Fitting a single shared isotropic diffusion normalization and $\eta$ at fixed Kolmogorov slope $\delta = 1/3$ ($k = 2$ fitted parameters, 9 dof) yields $\chi^2_{\rm tot} = 46.9$ (diffusive; $46.8$ Jüttner; $p = 4.0\times 10^{-7}$) for Geminga and $14.8$ ($p = 0.097$) for Monogem; allowing separate Table 5 and Table 6 normalizations ($k = 3$, 8 dof) gives $46.6$ (Jüttner $46.5$) and $14.0$ ($13.9$). Also fitting the energy slope $\delta$ gives $\chi^2_{\rm tot} = 41.2$ ($k = 3$, 8 dof, $p = 1.9\times 10^{-6}$) for Geminga and $14.3$ ($p = 0.074$) for Monogem jointly, or $41.2$ and $11.5$ ($k = 4$, 7 dof) with separate Table 5/6 normalizations.
   - **Finite coherence domain ($L_c < d$, Earth magnetically decoupled from the halo):** Zero parallel suppression ($D_\parallel(100\,\mathrm{TeV}) = D_{\rm Gal}(100\,\mathrm{TeV})$, pure Kolmogorov $\delta_\parallel = 1/3$ fixed) combined with sub-Alfvénic cross-field suppression $M_A \approx 0.24\text{–}0.25$ ($D_\perp/D_{\rm Gal} = M_A^4 \approx 3.1\text{–}4.3\times 10^{-3}$, i.e., $\sim 230\text{–}320\times$ perpendicular suppression) **steepens the apparent isotropic diffusion slope** via finite-domain parallel escape of lower-energy electrons ($\lambda_\parallel(24\,\mathrm{TeV}) \gg L_c$) from $\delta_\parallel = 1/3$ to $\delta_{\rm app} = 0.740 \to 0.643 \to 0.477 \to 0.402$ (Geminga) and $0.771 \to 0.659 \to 0.472 \to 0.326$ (Monogem) as the $G_\infty$ hard-truncation scale $L_c$ increases from $50 \to 100 \to 200 \to 500\,\mathrm{pc}$ (confirmed under continuous Gaussian field-line decoherence $\exp(-z_b^2/L_c^2)$ at $L_c=100\,\mathrm{pc}$: $\delta_{\rm app} = 0.563$ and $0.554$; note that $G_\infty$ truncation provides a semi-quantitative $L_c \leftrightarrow \delta_{\rm app}$ mapping, as true absorbing boundaries or multi-domain random-$\mathbf{B}$ escape steepen more strongly at fixed $L_c$, shifting the required coherence scale to larger true $L_c$). At $L_c=100\,\mathrm{pc}$ (`Kolm_Lc100_hard`, $k = 4$ fitted parameters at fixed $L_c$: $M_A, \phi, \chi, \eta_{\rm true}$; 7 dof, or $k = 5$ / 6 dof if $L_c$ is counted as tuned), this gives $\chi^2_{\rm tot} = 20.9$ ($p = 3.9\times 10^{-3}$ for 7 dof; $p = 1.9\times 10^{-3}$ for 6 dof) for Geminga and $6.8$ ($p = 0.45$ for 7 dof) for Monogem—a large improvement over the fitted isotropic nulls ($\Delta\chi^2 = 20.3\text{–}26.0$ for Geminga), while **$\chi^2 = 20.9$ on 11 points (7 dof) is itself a poor absolute fit for Geminga** (even the best unconstrained single-cell fit `FreeDelta_Lc200_hard` with $k = 5$, 6 dof gives $\chi^2 = 14.7$, $p = 0.023$). At $L_c = 100\,\mathrm{pc}$, it reproduces the positive $(D_{0,q}, \eta_q)$ trend ($\chi^2_{Q\eta} = 5.2$ Geminga, $0.6$ Monogem), matches H.E.S.S. 2023 overall $0.5\text{–}40\,\mathrm{TeV}$ FoV $\theta_{68} = 1.8 \pm 0.3^\circ$ (predicted $1.63\text{–}1.72^\circ$; $1.74\sigma$ below the $8\text{–}40\,\mathrm{TeV}$ FoV bin $2.5\pm 0.5^\circ$), and suppresses $0.9\,\mathrm{keV}$ synchrotron flux to $0.33\times$ ($0.37\times$ smooth) the XMM-Newton 2024 upper limit even at $B_0 = 3\,\mu\mathrm{G}$.
   - **Single coherent domain reaching Earth ($L_c > d = 250\text{–}288\,\mathrm{pc}$, DAMPE 2017 $1\sigma$ UL $\le 1$ enforced):** With $\delta_\parallel$ free ($k = 5$ fitted parameters at each fixed $f_{\parallel,100}$: $\delta_\parallel, M_A, \phi, \chi, \eta_{\rm true}$; 6 dof), **unsuppressed parallel diffusion at $100\,\mathrm{TeV}$ ($D_\parallel(100\,\mathrm{TeV}) = D_{\rm Gal}(100\,\mathrm{TeV})$) is NOT excluded for Geminga or Monogem.** For Geminga, multi-start global optimization finds $\chi^2_{\rm tot} = 29.1$ ($p = 5.8\times 10^{-5}$) at $f_{\parallel,100} = 1.0$ ($\delta_\parallel \approx 0.89, M_A = 0.159, D_\perp/D_{\rm Gal} = 6.4\times 10^{-4}, \phi = 14.9^\circ, \chi = 270.7^\circ, \eta = 0.161$, DAMPE $1\sigma$ UL $\le 1.00$), compared with the profile minimum $\chi^2_{\rm tot} = 27.7$ ($p = 1.1\times 10^{-4}$) at $f_{\parallel,100} = 0.30$ ($\delta_\parallel = 0.71, M_A = 0.211, \phi = 17.0^\circ, \chi = 270.7^\circ, \eta = 0.111$) and $\chi^2_{\rm tot} = 28.8$ at $f_{\parallel,100} = 0.10$ ($\delta_\parallel = 0.66, M_A = 0.299, \phi = 20.2^\circ$). Physically, $f_{\parallel,100} = 1.0$ evades the $1.4\,\mathrm{TeV}$ DAMPE ceiling inside a single domain by steepening $\delta_\parallel \approx 0.89$ (which suppresses $D_\parallel(1.4\,\mathrm{TeV})$ by $\sim 10\times$ relative to Galactic Kolmogorov $D_{\rm Gal}(1.4\,\mathrm{TeV})$), tightening cross-field confinement to $M_A \approx 0.16$, and tilting the field to $\phi \approx 15^\circ$ (placing Earth $\sim 65\,\mathrm{pc}$ transversely off-axis). By contrast, restricting parallel diffusion to **pure Kolmogorov scaling at all energies** ($\delta_\parallel = 1/3$ fixed, $k = 4$, 7 dof) inside a single domain degrades Geminga strongly to $\chi^2_{\rm tot} = 38.3$ ($p = 2.7\times 10^{-6}$) at $f_{\parallel,100} = 1.0$ (and Wu, Li & Liu 2026's small-angle $\phi = 3^\circ$ Kolmogorov parameters exceed DAMPE by $21\text{–}22\times$ if extended to Earth). Across all viable anisotropic fits, strong cross-field suppression $D_\perp(100\,\mathrm{TeV})/D_{\rm Gal}(100\,\mathrm{TeV}) \in [0.6, 4.3]\times 10^{-3}$ ($\sim 230\text{–}1670\times$) remains required, while all single-domain Geminga fits ($\chi^2 = 27.7\text{–}29.1$, 6 dof) are themselves poor absolute fits.

3. **Analytical and coupled nonlinear PDE no-go bounds on sustained and relic self-generated Alfvén turbulence at ages $\gtrsim 10^5\,\mathrm{yr}$ (all scenarios converged at L3 `(180, 60, 1200)`, verified to $0.76\%$ by L4).**
   - *Exact Relic-Decay Floors (directly excluding Geminga):* Independent of pulsar birth spin period $P_0 \to 0$ or injection efficiency (even for $\mathcal{F}(k,0) \to \infty$), Kraichnan nonlinear cascade damping imposes an energy-independent floor $D_{\rm relic,Kr}^{\min}(t) = \frac{4 c v_A t}{3\pi (2c_K)^{3/2}} = 1.11\times 10^{28}(B_0/1.6\,\mu\mathrm{G})(n_i/0.05\,\mathrm{cm^{-3}})^{-1/2}(t/342\,\mathrm{kyr})\,\mathrm{cm^2\,s^{-1}}$ ($2.5\times$ above Geminga's $D_{100}$ and $5.5\times$ above $D_{24}$, verified by our L3 PDE plateau $D_{100} = 1.05\text{–}1.07\times 10^{28}$ for $P_0 = 5\text{–}20\,\mathrm{ms}$); Kolmogorov NLD imposes an energy-inverted floor $D_{\rm relic,Kolm}^{\min}(E,t) = \frac{c v_A^2 t^2}{3\pi (2c_K)^3 r_L(E)} = 1.16\times 10^{28}(E/100\,\mathrm{TeV})^{-1}\,\mathrm{cm^2\,s^{-1}}$ at $342\,\mathrm{kyr}$ ($2.6\times$ above Geminga's $D_{100}$; $4.83\times 10^{28} = 24\times$ above $D_{24}$; $7.25\times 10^{27}$ at $160\,\mathrm{TeV}$, verified by our Kolmogorov L3 PDE $P_0$-scan plateauing at $D = [27.1\text{–}29.0,\, 16.7\text{–}17.3,\, 16.6\text{–}19.4]\times 10^{27}\,\mathrm{cm^2\,s^{-1}}$ with inverted slope $\delta_{\rm self} = -0.25\text{ to }-0.29$). For Monogem ($111\,\mathrm{kyr}$), the analytic relic floors ($3.60\times 10^{27}$ Kraichnan; $1.22\times 10^{27}$ at $100\,\mathrm{TeV}$ Kolmogorov) lie below Monogem's $D_{100} = 5.9\times 10^{27}$, so Monogem fails instead via insufficient PDE wave growth ($1.0\text{–}1.5\times$ suppression across all tested configurations).
   - *Proper Motion, 3D Dilution, External Damping, and Energy Slope:* Using Fang (2026)'s GeV-constrained Geminga birth period $P_0 = 39\,\mathrm{ms}$ ($\tau_0 = 9.51\,\mathrm{kyr}, E_c = 149\,\mathrm{TeV}$) with HAWC's larger conservative $\eta = 6.6\%$ (note Fang 2026 Table 1 finds a lower $\eta = 3.3\%$ under a super-exponential cutoff, which would weaken wave growth further), even a stationary 1D $1\,\mathrm{pc}$ flux tube gives $D_{100} = 4.35\times 10^{28}$ (Kraichnan, $10\times$ too high, $\delta_{\rm self} = +1.35$) or $7.74\times 10^{28}$ (Kolmogorov, $18\times$ too high). Adding Farmer-Goldreich external MHD damping ($L_{\rm outer}=100\,\mathrm{pc}, M_A=1$) reduces suppression to $3.3\times$; trace neutral gas ($n_H = 10^{-3}\,\mathrm{cm^{-3}}$) reduces it to $1.0\times$; 3D spherical geometry yields $1.1\times$ ($9.8\times$ even at $\eta=100\%$); and Geminga's measured proper motion ($v_\perp = 211\,\mathrm{km\,s^{-1}} \implies 74\,\mathrm{pc}$ displacement, flux-tube residence $t_{\rm res} \approx 13\text{–}46\,\mathrm{kyr}$ at present $\dot{E}$) collapses self-generated suppression to **$1.0\times$** ($1.1\times$ even at $\eta=100\%$) for all $P_0 \in [5, 39]\,\mathrm{ms}$ under both Kraichnan and Kolmogorov damping.

4. **Ensemble-averaged 3D Boris calibration of SNR-inherited finite-$L_c$ turbulence and the XMM-Newton Bohm proximity squeeze.** Under XMM-Newton/NuSTAR 2024 ($B < 2\,\mu\mathrm{G}$; Unger & Farrar 2023 $B=1.6\,\mu\mathrm{G}$), Geminga's isotropic $D_{100}$ and $D_{160}$ lie only $2.11\times$ and $2.28\times$ above the Bohm limit $D_{\rm Bohm} = r_g c / 3$. Ensemble-averaged 3D Boris test-particle trajectories across 4 independent divergence-free turbulent realizations ($N_m = 256$ modes, $1000$ particles/$\rho$, $|\mathbf{v}|^2 - 1 \le 2.6\times 10^{-14}$; L3 vs L4 converged to $2.5\%$ within $0.4\sigma$) establish floors $\min(D_{\rm iso}/D_{\rm Bohm}) = 2.31 \pm 0.17$ (pure isotropic Kolmogorov $\delta B/B_{\rm tot} = 1$), $2.43 \pm 0.08$ (pure isotropic Kraichnan), and $3.15 \pm 0.20$ for the orientation-averaged trace $D_{\rm iso}=(D_\parallel+2D_\perp)/3$ of moderate turbulence ($\delta B/B_0 = 1$, which is itself strongly anisotropic: $D_\parallel/D_B = 8.8\text{–}50.5$, $D_\perp/D_B = 0.30\text{–}2.58$). At $B=1.6\,\mu\mathrm{G}$, orientation-averaged moderate turbulence ($\delta B/B_0 = 1$) is disfavored at $3.4\sigma$ ($\chi^2_{\rm T5} = 14.51$, $k = 1$ fitted parameter $L_c$, 2 dof), while maximally turbulent ($\delta B \gg B_0$) SNR turbulence with correlation length $L_c \approx 0.24\text{–}0.26\,\mathrm{pc}$ (exact injection scale $L_{\rm inj} = (L_{\max}/L_c) L_c \approx 2.6\text{–}2.8\,\mathrm{pc}$) for Geminga and $L_c \approx 0.58\text{–}0.72\,\mathrm{pc}$ ($L_{\rm inj} \approx 5.7\text{–}8.4\,\mathrm{pc}$) for Monogem reproduces HAWC Table 5 ($\delta_{\rm pred} = 0.56\text{–}0.79$, $\chi^2_{\rm T5} = 0.64\text{–}1.93$ Geminga, $0.21\text{–}0.37$ Monogem at $1.6\,\mu\mathrm{G}$, $k = 1$, 2 dof) via the $r_g \to L_c$ resonant-to-small-angle knee. However, because $(R_{\rm halo}/L_c)^3 \gtrsim 10^5$, homogeneous isotropic SNR turbulence predicts zero quadrant asymmetry, rejected on Geminga Table 6 by correlation-free single-observable tests at **$3.88\sigma$** on $D_{0,q}$ alone ($\chi^2_{Q,D} = 21.0$, $k = 1$, 3 dof) and **$3.65\sigma$** on $\eta_q$ alone ($\chi^2_{Q,\eta} = 19.1$, $k = 1$, 3 dof) — or $5.05\sigma$ ($\chi^2_Q = 40.0$, $k = 2$, 6 dof) under the zero-$(D_{0,q},\eta_q)$-covariance upper bound (since HAWC 2024 publishes no quadrant covariance matrix).

---

## 2. Reproducibility Command & Folder Contents

All calculations are 100% deterministic and offline-reproducible (using 2 worker processes by default, or 1 core with `--serial`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_all.py
```

Files in this folder:
- `data_tables.py`: Verbatim published observational datasets with exact citations and table/section locators (including all 24 verbatim DAMPE 2017 Table 1 bins from $177.7$ to $4262.4\,\mathrm{GeV}$).
- `physics.py`: Exact Blumenthal-Gould/Jones Klein-Nishina cooling $b(E)$, IC power matrix $\mathcal{P}^{\rm IC}$, pitch-angle-averaged synchrotron power $\mathcal{P}^{\rm sync}$ (energy-conserved to $<0.23\%$ IC, $<0.06\%$ sync at $24\text{–}160\,\mathrm{TeV}$).
- `module1_aniso_ballistic.py`: Singularity-free Jüttner isotropic ballistic propagator, 3D anisotropic + parallel ballistic LOS integrator (with cached energy-level quadrature), fitted isotropic null baselines (joint and separate-table, fixed $\delta=1/3$ and free $\delta$), full-$360^\circ$ multi-start anisotropic optimizer with high-resolution polishing, 3D geodesic pitch-angle + Gillespie OU Monte Carlo verifier, vectorized HAWC template fitter, XMM synchrotron & H.E.S.S. $\theta_{68}$ evaluators, and 4-level convergence suite.
- `module2_self_generated.py`: Coupled finite-volume implicit PDE solver for $n(r,E,t)$ and resonant Alfvén wave power $\mathcal{F}(r,k,t)$ (all production scenarios and Kraichnan/Kolmogorov birth-period scans run at converged L3 `(180, 60, 1200)`, plus exact analytic relic-decay floor audit and 4-level convergence).
- `module3_snr_and_compare.py`: Ensemble-averaged (4 realizations $\times$ 250 = 1000 particles/$\rho$) 3D relativistic Boris test-particle integrator in divergence-free isotropic Kolmogorov/Kraichnan turbulence, exact $L_{\max}/L_c$ injection-scale mapping, Bohm proximity bounds, SNR finite-$L_c$ fits, and correlation-free + zero-covariance Table 6 isotropic null tests.
- `run_all.py`: Master reproduction script writing `results_summary.json`.
- `results_summary.json`: Complete machine-readable numerical outputs.

---

## 3. Observational Datasets Used (Verbatim from Opened Sources)

| Observable | Geminga | Monogem (PSR B0656+14) | Source & Locator |
| :--- | :--- | :--- | :--- |
| Distance $d$, Age $t_{\rm age}$, $\dot{E}$, $v_\perp$ | $250^{+120}_{-62}\,\mathrm{pc}$, $342/370\,\mathrm{kyr}$, $3.2\times 10^{34}\,\mathrm{erg\,s^{-1}}$, $211\,\mathrm{km\,s^{-1}}$ | $288^{+33}_{-27}\,\mathrm{pc}$, $111\,\mathrm{kyr}$, $3.8\times 10^{34}\,\mathrm{erg\,s^{-1}}$, $60\,\mathrm{km\,s^{-1}}$ | Albert+2024 Sec. 2; Xia+2024 Table 1 |
| Global isotropic $D_0(1\,\mathrm{GeV})$ ($\delta=1/3$), $\eta$, $\alpha_e$ | $1.07^{+0.21}_{-0.18}{}^{+0.73}_{-0.43}\times 10^{26}\,\mathrm{cm^2\,s^{-1}}$, $6.6\pm 0.7\pm 2.5\%$, $0.95$ | $1.47^{+0.14}_{-0.24}{}^{+1.50}_{-0.73}\times 10^{26}\,\mathrm{cm^2\,s^{-1}}$, $5.1\pm 0.8\pm 2.7\%$, $1.06$ | Albert+2024 (ApJ 974, 246) Table 1 |
| Energy-resolved $D_{24}, D_{100}, D_{160}$ [$10^{27}\,\mathrm{cm^2\,s^{-1}}$] | $2.00^{+0.46}_{-0.37},\; 4.40^{+0.66}_{-0.57},\; 7.60^{+1.44}_{-1.23}$ ($\delta = 0.66 \pm 0.13$) | $2.80^{+0.50}_{-0.42},\; 5.90^{+1.37}_{-1.11},\; 9.50^{+3.68}_{-2.67}$ ($\delta = 0.58 \pm 0.14$) | Albert+2024 Table 5 & Sec. 5.6 |
| 4-quadrant $D_{0,q}$ [$10^{25}\,\mathrm{cm^2\,s^{-1}}$] (Q1–Q4) | $5.4^{+1.7}_{-1.3},\; 18.2^{+4.1}_{-3.4},\; 18.6^{+3.7}_{-3.1},\; 11.0^{+2.8}_{-2.2}$ | $11.5^{+3.6}_{-2.7},\; 6.7^{+1.95}_{-1.51},\; 53.7^{+33}_{-20},\; 12.0^{+3.4}_{-2.6}$ | Albert+2024 Table 6 & Sec. 5.7 |
| 4-quadrant $\eta_q$ [$10^{-2}$] (Q1–Q4) | $4.5\pm 0.7,\; 6.1\pm 0.9,\; 9.7\pm 1.1,\; 7.7\pm 0.8$ | $5.2\pm 0.7,\; 4.4\pm 0.6,\; 7.5\pm 2.2,\; 5.5\pm 0.8$ | Albert+2024 Table 6 |
| H.E.S.S. $\theta_{68}$ ($0.5\text{–}2, 2\text{–}8, 8\text{–}40, 0.5\text{–}40\,\mathrm{TeV}$) | FoV: $2.2\pm 1.6^\circ, 1.8\pm 0.7^\circ, 2.5\pm 0.5^\circ, 1.8\pm 0.3^\circ$ (On-Off: $2.4\pm 0.1^\circ$) | — | H.E.S.S. 2023 (`2304.02631`) Table 4 |
| XMM-Newton $0.5\text{–}1.3\,\mathrm{keV}$ ($\theta\le 0.23^\circ$) | $B < 2\,\mu\mathrm{G}$ (eROSITA $<1.4\,\mu\mathrm{G}$; UF23 $1.6\,\mu\mathrm{G}$; $E^2\Phi_{\rm UL}\approx 1.6\times 10^{-13}\,\mathrm{erg\,cm^{-2}\,s^{-1}}$) | — | Manconi+2024 (`2403.10902`) Sec. 4, Table 2, Fig. 8 |
| Early-injection GeV–TeV bump constraints | $n = 2.88^{+0.36}_{-0.28},\; P_0 = 39^{+7}_{-5}\,\mathrm{ms},\; E_{e,c} = 149^{+11}_{-9}\,\mathrm{TeV}$ ($\eta=3.3\%$ super-exp; we use HAWC $\eta=6.6\%$ conservatively) | $E_{e,c} = 108 \pm 7\,\mathrm{TeV}$ | Fang 2026 (`2605.18122v3`) Tables I & II |
| Local CRE $e^-+e^+$ spectrum ($177.7\text{–}4262.4\,\mathrm{GeV}$) | 24 verbatim bins (e.g., $1229.3\,\mathrm{GeV}: 81.4\pm 10.2$, $1411.4\,\mathrm{GeV}: 140.3\pm 15.6$, $4262.4\,\mathrm{GeV}: 47.6\pm 31.5\,\mathrm{GeV^2\,m^{-2}\,s^{-1}\,sr^{-1}}$) | Same | DAMPE Collaboration 2017 (`1711.10981`) Table 1 |

---

## 4. Detailed Quantitative Results

### 4.1 Module 1 — Isotropic Ballistic-to-Diffusive & 3D Anisotropic+Ballistic Transport

#### Exact Limiting-Case Verifications
1. **Isotropic recovery:** `anisotropic_map_1e(M_A=1, use_ballistic_par=False)` matches `isotropic_profile_1e` to max relative difference $3.00\times 10^{-6}$ across all $(\theta, \zeta)$.
2. **Template-fitter self-recovery:** Fitting a synthetic isotropic HAWC profile ($D_0 = 1.07\times 10^{26}\,\mathrm{cm^2\,s^{-1}}, \eta = 0.066$) recovers $D_0 = 1.070\times 10^{26}$ (rel. err. $2.91\times 10^{-4}$) and $\eta = 0.06604$.
3. **Pure ballistic limit ($D \to 10^{33}\,\mathrm{cm^2\,s^{-1}}$):** Using the singularity-free change of variables $w = [1 - (r/c\Delta t)^2]^{-1/2} - 1$, the small-angle column density recovers $d\ln M/d\ln\theta = -1.0050$ (exact analytic $-1.000$).
4. **First-principles 3D pitch-angle + OU cross-field Monte Carlo ($N=10^5$):** Matches exact Taylor-Green-Kubo variances $\langle z^2\rangle = 2D_\parallel[t - \tau_\parallel(1-e^{-t/\tau_\parallel})]$ and $\langle r_\perp^2\rangle = 4D_\perp t$ to $<0.8\%$ in both the ballistic-transition regime ($\Delta t = 0.5\tau_\parallel$: ratios $0.9991$ and $0.9925$, $\max|z|/(c\Delta t) = 0.9821 \le 1$) and diffusive regime ($\Delta t = 15\tau_\parallel$: ratios $0.9924$ and $1.0031$).
5. **XMM-Newton synchrotron benchmark:** For isotropic $D_0 = 1.07\times 10^{26}\,\mathrm{cm^2\,s^{-1}}$, $E_c = 200\,\mathrm{TeV}$, $\theta\le 0.23^\circ$, $E_X^2\Phi(0.9\,\mathrm{keV}) = 1.55\times 10^{-13}\,\mathrm{erg\,cm^{-2}\,s^{-1}}$ at $B=2\,\mu\mathrm{G}$ and $2.72\times 10^{-13}$ at $B=3\,\mu\mathrm{G}$, matching Manconi et al. (2024) Sec. 4 & Fig. 8 ($B < 2\,\mu\mathrm{G}$ saturation).

#### Test 1A: Pure Isotropic Ballistic-to-Diffusive Transport (Recchia et al. 2021)
Fixed-$f_{\rm sup}$ forward predictions compared to HAWC Table 5 (3 data points, $k = 0$ fitted parameters, 3 dof):

| $f_{\rm sup} = D/D_{\rm Gal}$ | Geminga $D_{\rm app}$ [$10^{27}\,\mathrm{cm^2\,s^{-1}}$] (24, 100, 160 TeV) | Geminga $\delta_{\rm app}$ | $\eta_{\rm req}$ | $\chi^2_{\rm T5}$ ($k=0$, 3 dof) | Monogem $D_{\rm app}$ [$10^{27}$] | Monogem $\delta_{\rm app}$ | $\chi^2_{\rm T5}$ ($k=0$, 3 dof) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1.000$ | $25.39,\; 41.34,\; 46.06$ | $+0.320$ | $0.65$ | $6430.5$ | $38.33,\; 61.73,\; 66.53$ | $+0.301$ | $6950.7$ |
| $0.500$ | $73.25,\; 96.18,\; 98.66$ | $+0.165$ | $0.27$ | $47330.2$ | $101.35,\; 133.31,\; 133.54$ | $+0.156$ | $48637.1$ |
| $0.200$ | $130.70,\; 165.62,\; 167.88$ | $+0.140$ | $0.11$ | $150334.1$ | $149.98,\; 193.00,\; 195.74$ | $+0.149$ | $107863.3$ |
| $0.030$ | $34.09,\; 53.61,\; 61.02$ | $+0.309$ | $0.07$ | $11803.3$ | $34.20,\; 53.99,\; 61.58$ | $+0.312$ | $5376.5$ |
| $0.010$ | $11.48,\; 18.48,\; 21.48$ | $+0.331$ | $0.07$ | $972.8$ | $11.48,\; 18.49,\; 21.52$ | $+0.332$ | $396.6$ |
| $0.005$ | $5.74,\; 9.28,\; 10.83$ | $+0.335$ | $0.07$ | $125.9$ | $5.74,\; 9.28,\; 10.84$ | $+0.335$ | $40.8$ |
| $0.003$ | $3.44,\; 5.57,\; 6.51$ | $+0.336$ | $0.07$ | $13.8$ | $3.44,\; 5.57,\; 6.51$ | $+0.336$ | $3.0$ |

#### Properly Fitted Isotropic Null Baselines on All 11 HAWC Points (Table 5 + Table 6)
To compare anisotropic models cleanly against an isotropic baseline, we fit both **joint** isotropic models (a single shared $D(E)$ predicting Table 5 and Table 6, directly matching how the anisotropic models predict all 11 points) and **separate-table** isotropic baselines (allowing independent normalizations for HAWC Table 5 and Table 6):

| Isotropic Null Model (11 HAWC points) | Fitted Parameters ($k$, dof) | Geminga $\chi^2_{\rm tot}$ (T5 / $Q_D$ / $Q_\eta$) | Geminga $p$-val | Monogem $\chi^2_{\rm tot}$ (T5 / $Q_D$ / $Q_\eta$) | Monogem $p$-val |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Joint, fixed $\delta=1/3$ (diffusive) | $D_0, \eta$ ($k=2$, 9 dof) | **$46.95$** ($6.67 / 21.20 / 19.07$) | $4.0\times 10^{-7}$ | **$14.77$** ($3.19 / 8.82 / 2.76$) | $0.097$ |
| Joint, fixed $\delta=1/3$ (Jüttner) | $D_0, \eta$ ($k=2$, 9 dof) | **$46.84$** ($6.58 / 21.19 / 19.07$) | $4.2\times 10^{-7}$ | **$14.75$** ($3.15 / 8.84 / 2.76$) | $0.098$ |
| Separate T5/T6, fixed $\delta=1/3$ (diffusive) | $D_{0,\rm T5}, D_{0,\rm T6}, \eta$ ($k=3$, 8 dof) | **$46.57$** ($6.52 / 20.98 / 19.07$) | $1.9\times 10^{-7}$ | **$13.96$** ($2.78 / 8.42 / 2.76$) | $0.083$ |
| Separate T5/T6, fixed $\delta=1/3$ (Jüttner) | $D_{0,\rm T5}, D_{0,\rm T6}, \eta$ ($k=3$, 8 dof) | **$46.48$** ($6.43 / 20.98 / 19.07$) | $1.9\times 10^{-7}$ | **$13.90$** ($2.72 / 8.42 / 2.76$) | $0.084$ |
| Joint, free $\delta$ (diffusive) | $D_{100}, \delta, \eta$ ($k=3$, 8 dof) | **$41.22$** ($1.16 / 20.99 / 19.07$) | $1.9\times 10^{-6}$ | **$14.32$** ($2.27 / 9.28 / 2.76$) | $0.074$ |
| Separate T5/T6, free $\delta$ (diffusive) | $D_{100,\rm T5}, \delta, D_{0,\rm T6}, \eta$ ($k=4$, 7 dof) | **$41.20$** ($1.15 / 20.98 / 19.07$) | $7.4\times 10^{-7}$ | **$11.47$** ($0.28 / 8.42 / 2.76$) | $0.120$ |

#### Test 1B: 3D Anisotropic + Parallel Ballistic Transport (Wu+2026 Check, Finite-$L_c$ Steepening, & Single-Domain $f_{\parallel,100}$ Profile)

First, evaluating **Wu, Li & Liu (2026, Table 1)** directly against the 11 HAWC 2024 points at nominal distances $d=250/288\,\mathrm{pc}$ ($k = 1$ fitted parameter $\eta_{\rm true}$, 10 dof):
- Geminga $r_{\max}=100\,\mathrm{pc}$ ($\phi=19^\circ, M_A=0.23$): $\chi^2_{\rm tot} = 867.3$ (diffusive) / $275.8$ (ballistic), DAMPE mean ratio $15.7\text{–}19.0\times$ ($14.2\text{–}17.1\times$ $1\sigma$ UL at $1411\,\mathrm{GeV}$); $r_{\max}=200\,\mathrm{pc}$ ($\phi=3^\circ, M_A=0.23$): $\chi^2_{\rm tot} = 39.8$ / $30.3$, DAMPE mean ratio $21.1\text{–}22.3\times$ ($19.0\text{–}20.1\times$ $1\sigma$ UL at $1411\,\mathrm{GeV}$).
- Monogem $r_{\max}=100\,\mathrm{pc}$ ($\phi=29^\circ, M_A=0.16$): $\chi^2_{\rm tot} = 124.6$ / $72.2$, DAMPE $= 0.00$; $r_{\max}=200\,\mathrm{pc}$ ($\phi=11^\circ, M_A=0.22$): $\chi^2_{\rm tot} = 130.8$ / $86.2$, DAMPE mean ratio $11.2\text{–}12.4\times$ ($6.8\text{–}7.5\times$ $1\sigma$ UL at $4262\,\mathrm{GeV}$).

Second, optimizing jointly over all 11 HAWC 2024 data points using full-$360^\circ$ multi-start optimization and high-resolution polishing ($f_{\parallel,100} = 1.0$, $\delta_\parallel = 1/3$ fixed [$k = 4$ fitted parameters at fixed $L_c$: $M_A, \phi, \chi, \eta_{\rm true}$; 7 dof, or 6 dof if $L_c$ is counted as tuned] vs. $\delta_\parallel$ free [$k = 5$ fitted parameters at fixed $L_c$; 6 dof], parallel ballistic causality enabled):

| Model ($f_{\parallel,100}=1$) | Pulsar | $k$ (dof) | $\delta_\parallel$ | $M_A$ | $\phi$ [$^\circ$] | $\chi$ [$^\circ$] | $\delta_{\rm app}$ ($24\text{–}160$) | $\chi^2_{\rm tot}$ (T5 / $Q_D$ / $Q_\eta$) | $p$-val | $\eta_{\rm true}$ | Single-Domain DAMPE Mean | Geminga XMM Ratio ($3\,\mu\mathrm{G}$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Kolm_Lc50_hard` | Geminga | $4$ ($7$) | $0.33$ | $0.238$ | $15.9$ | $271.5$ | $0.740$ | $26.9$ ($2.0 / 15.8 / 9.1$) | $3.5\times 10^{-4}$ | $0.259$ | $40.7$ | $0.60$ |
| `Kolm_Lc100_hard` | Geminga | $4$ ($7$) | $0.33$ | $0.236$ | $6.8$ | $266.1$ | **$0.643$** | **$20.9$** ($1.7 / 14.0 / 5.2$) | $3.9\times 10^{-3}$ | $0.147$ | $34.4$ | **$0.33$** |
| `Kolm_Lc100_smooth` | Geminga | $4$ ($7$) | $0.33$ | $0.254$ | $7.0$ | $266.8$ | **$0.563$** | $23.9$ ($1.9 / 14.8 / 7.2$) | $1.2\times 10^{-3}$ | $0.191$ | $33.8$ | $0.37$ |
| `Kolm_Lc200_hard` | Geminga | $4$ ($7$) | $0.33$ | $0.223$ | $1.8$ | $241.7$ | $0.477$ | $16.4$ ($3.3 / 9.5 / 3.6$) | $0.022$ | $0.081$ | $25.9$ | $0.23$ |
| `Kolm_Lc500_inf` | Geminga | $4$ ($7$) | $0.33$ | $0.209$ | $1.3$ | $240.4$ | $0.402$ | $18.4$ ($5.3 / 9.3 / 3.8$) | $0.010$ | $0.062$ | $25.9$ | $0.21$ |
| `FreeDelta_Lc100_hard` | Geminga | $5$ ($6$) | $0.33$ | $0.235$ | $6.8$ | $266.2$ | $0.640$ | $20.9$ ($1.7 / 14.1 / 5.1$) | $1.9\times 10^{-3}$ | $0.146$ | $33.9$ | $0.33$ |
| `FreeDelta_Lc200_hard` | Geminga | $5$ ($6$) | $0.58$ | $0.226$ | $1.9$ | $242.8$ | $0.655$ | **$14.7$** ($1.6 / 9.6 / 3.5$) | $0.023$ | $0.084$ | $82.0$ | $0.21$ |
| `FreeDelta_Lc500_inf` | Geminga | $5$ ($6$) | $0.65$ | $0.213$ | $1.4$ | $240.6$ | $0.643$ | $15.5$ ($2.1 / 9.3 / 4.1$) | $0.017$ | $0.066$ | $114.1$ | $0.19$ |
| `Kolm_Lc50_hard` | Monogem | $4$ ($7$) | $0.33$ | $0.243$ | $17.9$ | $262.2$ | $0.771$ | $11.8$ ($4.4 / 6.4 / 1.0$) | $0.11$ | $0.208$ | $10.1$ | — |
| `Kolm_Lc100_hard` | Monogem | $4$ ($7$) | $0.33$ | $0.241$ | $8.5$ | $255.9$ | **$0.659$** | **$6.8$** ($1.7 / 4.5 / 0.6$) | $0.45$ | $0.122$ | $31.4$ | — |
| `Kolm_Lc100_smooth` | Monogem | $4$ ($7$) | $0.33$ | $0.253$ | $9.2$ | $256.3$ | **$0.554$** | **$6.2$** ($0.9 / 4.9 / 0.5$) | $0.51$ | $0.155$ | $33.5$ | — |
| `Kolm_Lc200_hard` | Monogem | $4$ ($7$) | $0.33$ | $0.225$ | $4.2$ | $248.7$ | $0.472$ | **$5.4$** ($1.0 / 3.0 / 1.5$) | $0.61$ | $0.073$ | $37.6$ | — |
| `Kolm_Lc500_inf` | Monogem | $4$ ($7$) | $0.33$ | $0.182$ | $7.2$ | $264.9$ | $0.326$ | $6.5$ ($2.8 / 3.0 / 0.7$) | $0.49$ | $0.077$ | $31.3$ | — |
| `FreeDelta_Lc200_hard` | Monogem | $5$ ($6$) | $0.41$ | $0.226$ | $4.3$ | $249.0$ | $0.519$ | $5.3$ ($0.8 / 3.0 / 1.6$) | $0.51$ | $0.074$ | $46.0$ | — |

**Goodness of fit for Geminga:** Although `Kolm_Lc100_hard` reduces Geminga's $\chi^2_{\rm tot}$ by $\Delta\chi^2 = 26.0$ relative to the joint Kolmogorov isotropic null ($46.9$, $k = 2$, 9 dof) and by $20.3$ relative to the free-slope isotropic null ($41.2$, $k = 3$, 8 dof), **$\chi^2 = 20.9$ on 11 points ($k = 4$, 7 dof, $p = 3.9\times 10^{-3}$; or 6 dof, $p = 1.9\times 10^{-3}$ if $L_c$ is counted) is itself a poor absolute fit.** Even the best unconstrained single-cell model (`FreeDelta_Lc200_hard`, $k = 5$, 6 dof) yields $\chi^2 = 14.7$ ($p = 0.023$). Physically, in HAWC Table 6 Geminga's Q2 has large $D_0 = 18.2\times 10^{25}$ with modest $\eta = 6.1\%$, whereas Q4 has smaller $D_0 = 11.0\times 10^{25}$ with larger $\eta = 7.7\%$; a single axisymmetric magnetic field produces correlated $(D_{0,q}, \eta_q)$ enhancements along the projected field axis and cannot simultaneously fit that Q2/Q4 cross-pattern, indicating additional field curvature, multi-domain structure, or unmodeled quadrant systematics/covariances.

H.E.S.S. 2023 consistency for Geminga `Kolm_Lc100_hard`: predicted background-subtracted $\theta_{68}$ at $1, 4, 18\,\mathrm{TeV}$ is $[1.72^\circ, 1.69^\circ, 1.63^\circ]$, consistent with H.E.S.S. 2023 Table 4 FoV overall $0.5\text{–}40\,\mathrm{TeV}$ ($1.8 \pm 0.3^\circ$, within $0.6\sigma$) and $0.5\text{–}2, 2\text{–}8\,\mathrm{TeV}$ ($2.2\pm 1.6^\circ, 1.8\pm 0.7^\circ$), while lying $1.74\sigma$ below the $8\text{–}40\,\mathrm{TeV}$ FoV bin ($2.5\pm 0.5^\circ$).

Third, **Single-Domain ($L_c > d$, $r_{\max} = 500\,\mathrm{pc}$) Profile Likelihood over $f_{\parallel,100} = D_\parallel(100\,\mathrm{TeV})/D_{\rm Gal}(100\,\mathrm{TeV})$** with verbatim DAMPE 2017 Table 1 (all 24 bins, $1\sigma$ UL $\le 1$) enforced ($k = 5$ fitted parameters at each fixed $f_{\parallel,100}$: $\delta_\parallel, M_A, \phi, \chi, \eta_{\rm true}$; 6 dof; $k = 6$, 5 dof when profiling over $f_{\parallel,100}$):

| $f_{\parallel,100}$ | Geminga $\delta_\parallel$ | Geminga $M_A$ | Geminga $D_\perp/D_{\rm Gal}$ | Geminga $\phi$ [$^\circ$] | Geminga $\chi$ [$^\circ$] | Geminga $\chi^2_{\rm tot}$ ($k=5$, 6 dof; T5/$Q_D$/$Q_\eta$) | Geminga DAMPE (mean / $1\sigma$ UL) | Monogem $\chi^2_{\rm tot}$ ($k=5$, 6 dof) | Monogem $M_A$ | Monogem DAMPE (mean / $1\sigma$ UL) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$1.0000$** | **$0.89$** | **$0.159$** | **$0.00064$** | **$14.9$** | **$270.7$** | **$29.1$** ($4.1/15.3/9.7$) | $1.07 / 0.96$ | **$6.5$** | $0.175$ | $1.55 / 0.93$ |
| **$0.3000$** | **$0.71$** | **$0.211$** | **$0.00059$** | **$17.0$** | **$270.7$** | **$27.7$** ($2.2/15.6/9.9$) | $1.05 / 0.94$ | **$6.2$** | $0.237$ | $1.59 / 0.96$ |
| $0.1000$ | $0.66$ | $0.299$ | $0.00080$ | $20.2$ | $271.5$ | **$28.8$** ($1.4/16.1/11.3$) | $1.07 / 0.96$ | **$7.3$** | $0.336$ | $0.71 / 0.43$ |
| $0.0500$ | $0.67$ | $0.381$ | $0.00105$ | $22.4$ | $272.5$ | $30.2$ ($1.2/16.6/12.4$) | $1.14 / 1.03$ | $8.3$ | $0.426$ | $0.30 / 0.18$ |
| $0.0300$ | $0.67$ | $0.457$ | $0.00131$ | $24.1$ | $273.8$ | $31.5$ ($1.1/17.0/13.3$) | $1.10 / 0.99$ | $9.2$ | $0.497$ | $0.05 / 0.03$ |
| $0.0100$ | $0.66$ | $0.635$ | $0.00163$ | $36.7$ | $277.7$ | $34.5$ ($1.1/17.7/15.6$) | $0.01 / 0.01$ | $11.4$ | $0.587$ | $0.00 / 0.00$ |
| $0.0050$ | $0.67$ | $0.785$ | $0.00190$ | $52.2$ | $283.5$ | $36.1$ ($1.2/18.0/17.0$) | $0.00 / 0.00$ | $11.6$ | $0.783$ | $0.00 / 0.00$ |
| $0.0025$ | $0.61$ | $0.978$ | $0.00229$ | $85.0$ | $314.5$ | $41.0$ ($2.1/20.7/18.2$) | $0.00 / 0.00$ | $14.8$ | $1.000$ | $0.00 / 0.00$ |

For comparison, fixing **pure Kolmogorov scaling** ($\delta_\parallel = 1/3$, $k = 4$, 7 dof) inside a single domain ($r_{\max} = 500\,\mathrm{pc}$, DAMPE $1\sigma$ UL $\le 1$) gives for Geminga: $\chi^2_{\rm tot} = 38.3$ ($p = 2.7\times 10^{-6}$, $M_A = 0.145, \phi = 23.4^\circ, \eta = 0.226$) at $f_{\parallel,100} = 1.0$, $32.6$ at $0.30$, and $33.3$ at $0.10$ (for Monogem: $7.5$, $6.7$, and $8.4$, respectively).

**Summary of anisotropic transport-suppression constraints:** Across *all* viable anisotropic fits, cross-field diffusion must be suppressed to $D_\perp(100\,\mathrm{TeV})/D_{\rm Gal}(100\,\mathrm{TeV}) \in [0.6, 4.3]\times 10^{-3}$ ($\sim 230\text{–}1670\times$). Parallel diffusion at $100\,\mathrm{TeV}$ does **not** strictly require $L_c < d$ or suppression below $D_{\rm Gal}(100\,\mathrm{TeV})$: in a single coherent domain reaching Earth with $\delta_\parallel$ free, $f_{\parallel,100} = 1.0$ gives $\chi^2 = 29.1$ ($k = 5$, 6 dof) for Geminga, only $\Delta\chi^2 = 1.4$ above the single-domain minimum $27.7$ at $f_{\parallel,100} = 0.30$, by steepening $\delta_\parallel \approx 0.89$ (which suppresses $D_\parallel$ at the $1.4\,\mathrm{TeV}$ DAMPE peak by $\sim 10\times$ relative to Kolmogorov), reducing $M_A \approx 0.16$, and tilting to $\phi \approx 15^\circ$. Only *pure Kolmogorov* ($\delta_\parallel = 1/3$) unsuppressed parallel diffusion for Geminga is strongly degraded in a single domain ($\chi^2 = 38.3$, $k = 4$, 7 dof, vs. $16.4\text{–}20.9$ in finite-$L_c$ decoupled domains), and all single-domain Geminga fits ($27.7\text{–}29.1$, 6 dof, $p \le 1.1\times 10^{-4}$) remain poor absolute fits.

---

### 4.2 Module 2 — Sustained & Relic Self-Generated Alfvén Turbulence

#### Analytical Relic-Decay Floor Proofs (Directly Computed in `module2_self_generated.py`)
Let $\mathcal{F}(k,t) \equiv k W(k,t)$ be the normalized Alfvén wave energy density at resonant wavenumber $k = 1/r_L(E) = e B_0 / E$, with QLT diffusion $D(E,t) = \frac{4 r_L c}{3\pi \mathcal{F}(k,t)}$ (Mukhopadhyay & Linden 2022 Eq. 5). Suppose an arbitrarily energetic early burst ($P_0 \to 0$) amplifies waves to $\mathcal{F}(k,0) \le \infty$ at $t=0$, after which waves decay under nonlinear cascade damping $\frac{\partial\mathcal{F}}{\partial t} = -\Gamma_{\rm NLD}(k,\mathcal{F})\mathcal{F}$ (Mukhopadhyay & Linden Eq. 8, $c_K = 3.6$, $v_A = 1.5607\times 10^6\,\mathrm{cm\,s^{-1}}$ at $B_0=1.6\,\mu\mathrm{G}, n_i=0.05\,\mathrm{cm^{-3}}$):
1. **Kraichnan NLD** ($\Gamma_{\rm Kr} = (2c_K)^{-3/2} k v_A \mathcal{F}$): Integrating $d\mathcal{F}/dt = -\gamma_{\rm Kr}\mathcal{F}^2$ gives $\mathcal{F}(k,t) \le (\gamma_{\rm Kr} t)^{-1}$, so $r_L$ cancels identically:
   $$D_{\rm relic,Kr}^{\min}(t) = \frac{4\, c\, v_A\, t}{3\pi (2 c_K)^{3/2}} = 1.11\times 10^{28}\left(\frac{B_0}{1.6\,\mu\mathrm{G}}\right)\left(\frac{n_i}{0.05\,\mathrm{cm^{-3}}}\right)^{-1/2}\left(\frac{t}{342\,\mathrm{kyr}}\right)\,\mathrm{cm^2\,s^{-1}}, \qquad \delta_{\rm relic,Kr} = 0.$$
   For Geminga ($342\,\mathrm{kyr}$), this directly exceeds HAWC $D_{100}$ by $2.5\times$ and $D_{24}$ by $5.5\times$; for Monogem ($111\,\mathrm{kyr}$), the analytic floor is $3.60\times 10^{27}\,\mathrm{cm^2\,s^{-1}}$ (below Monogem's $5.9\times 10^{27}$, so Monogem is ruled out instead by insufficient PDE wave growth below).
2. **Kolmogorov NLD** ($\Gamma_{\rm Kolm} = (2c_K)^{-3/2} k v_A \mathcal{F}^{1/2}$): Integrating $d\mathcal{F}/dt = -\gamma_{\rm Kolm}\mathcal{F}^{3/2}$ gives $\mathcal{F}(k,t) \le 4/(\gamma_{\rm Kolm}^2 t^2)$, yielding an *energy-inverted* lower floor:
   $$D_{\rm relic,Kolm}^{\min}(E,t) = \frac{c\, v_A^2\, t^2}{3\pi (2c_K)^3\, r_L(E)} = 1.16\times 10^{28}\left(\frac{E}{100\,\mathrm{TeV}}\right)^{-1}\left(\frac{B_0}{1.6\,\mu\mathrm{G}}\right)^3\left(\frac{n_i}{0.05\,\mathrm{cm^{-3}}}\right)^{-1}\left(\frac{t}{342\,\mathrm{kyr}}\right)^2\,\mathrm{cm^2\,s^{-1}}.$$
   For Geminga ($342\,\mathrm{kyr}$), $D_{\rm relic,Kolm}^{\min}(24, 100, 160\,\mathrm{TeV}) = [4.83\times 10^{28},\; 1.16\times 10^{28},\; 7.25\times 10^{27}]\,\mathrm{cm^2\,s^{-1}}$ ($24\times$ above $D_{24}$ and $2.6\times$ above $D_{100}$, with strongly inverted slope $\delta = -1$). For Monogem ($111\,\mathrm{kyr}$), $[5.09\times 10^{27},\; 1.22\times 10^{27},\; 7.64\times 10^{26}]\,\mathrm{cm^2\,s^{-1}}$ ($1.8\times$ above Monogem's $D_{24}$, below $D_{100}$).

#### Coupled Nonlinear PDE Matrix at Converged L3 `(180, 60, 1200)` ($5\text{–}30\,\mathrm{pc}$ Halo Zone, $B_0 = 1.6\,\mu\mathrm{G}$, $n_i = 0.05\,\mathrm{cm^{-3}}$)
Limiting checks: zero injection ($\eta=0$) preserves $|D/D_{\rm Gal}-1| \le 3.78\times 10^{-15}$; stationary 1D Kraichnan benchmark ($R=1\,\mathrm{pc}, B=1\,\mu\mathrm{G}, \eta=0.10, \tau_0=10\,\mathrm{kyr}$, reproducing Mukhopadhyay & Linden 2022) gives $D_{24}=4.9\times 10^{27}$, $D_{100}=3.65\times 10^{28}$ ($50.8\times$ suppression), $\delta_{\rm self}=+1.79$.

| Scenario (all at L3 `180, 60, 1200`) | $D_{24}$ [$10^{27}$] | $D_{100}$ [$10^{27}$] | $D_{160}$ [$10^{27}$] | $D_{\rm Gal}/D_{100}$ | $\delta_{\rm self}$ | Verdict vs. HAWC Table 5 |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `Gem_1D_stat_Kr_B1p6` ($\eta=6.6\%, \tau_0=12\,\mathrm{kyr}$) | $13.0$ | $78.7$ | $246.8$ | $23.6\times$ | $+1.48$ | $18\times$ too high; $\delta$ $+6\sigma$ too steep |
| `Gem_1D_stat_Kolm_B1p6` | $59.0$ | $126.8$ | $313.3$ | $14.6\times$ | $+0.80$ | $29\times$ too high |
| `Gem_1D_stat_FG_B1p6` ($L_{\rm outer}=100\,\mathrm{pc}, M_A=1$) | $556.3$ | $558.3$ | $920.2$ | $3.3\times$ | $+0.20$ | External MHD damping kills confinement |
| `Gem_1D_stat_IN_nH1e-3` ($n_H = 10^{-3}\,\mathrm{cm^{-3}}$) | $1147.7$ | $1850.8$ | $2167.1$ | **$1.0\times$** | $+0.34$ | Trace neutral H kills waves completely |
| `Gem_1D_PM_Kr_R1_t13` (proper motion $t_{\rm res}=13\,\mathrm{kyr}$) | $1144.8$ | $1847.9$ | $2164.7$ | **$1.0\times$** | $+0.34$ | Proper motion eliminates relic burst |
| `Gem_1D_PM_Kr_eta1_R1` (proper motion, $\eta=100\%$) | $1025.7$ | $1728.3$ | $2070.4$ | **$1.1\times$** | $+0.37$ | Present $\dot{E}$ cannot self-confine even at $\eta=1$ |
| `Gem_3D_stat_Kr_B1p6` (3D spherical, $\eta=6.6\%$) | $1026.5$ | $1736.1$ | $2078.7$ | **$1.1\times$** | $+0.37$ | 3D dilution kills streaming growth |
| `Gem_3D_stat_Kr_eta1` (3D spherical, $\eta=100\%$, no PM) | $47.8$ | $190.4$ | $606.3$ | $9.8\times$ | $+1.25$ | $43\times$ too high even at $\eta=1$ |
| `Gem_1D_stat_Kr` $P_0=39\,\mathrm{ms}$ (Fang 2026, $\eta=6.6\%$) | $9.9$ | $43.5$ | $151.6$ | $42.6\times$ | $+1.35$ | $10\times$ too high; PM drops to $1.0\times$ |
| `Gem_1D_stat_Kr` $P_0=20/10/5\,\mathrm{ms}$ (extreme birth) | $7.6/7.4/7.3$ | $10.7/10.5/10.5$ | $13.9/12.4/12.4$ | $174\text{–}178\times$ | $+0.26\text{–}0.30$ | Hits analytic Kr floor $1.11\times 10^{28}$; PM $\to 1.0\times$ |
| `Gem_1D_stat_Kolm` $P_0=39\,\mathrm{ms}$ (Fang 2026) | $45.4$ | $77.4$ | $204.0$ | $24.0\times$ | $+0.69$ | $18\times$ too high; PM $\to 1.0\times$ |
| `Gem_1D_stat_Kolm` $P_0=20/10/5\,\mathrm{ms}$ (extreme birth) | $29.0/27.9/27.1$ | $17.3/16.8/16.7$ | $19.4/16.6/16.6$ | $107\text{–}111\times$ | **$-0.25\text{ to }-0.29$** | Hits analytic Kolm inverted floor; PM $\to 1.0\times$ |
| `Mon_1D_stat_Kr_B1p6` ($\eta=5.1\%, \tau_0=12\,\mathrm{kyr}$) | $507.6$ | $1247.6$ | $1733.9$ | $1.5\times$ | $+0.64$ | $211\times$ too high (even stationary!) |
| `Mon_3D_stat_Kr_eta1` (3D spherical, $\eta=100\%$) | $1030.1$ | $1762.3$ | $2109.4$ | **$1.1\times$** | $+0.38$ | $299\times$ too high |

---

### 4.3 Module 3 — Ensemble-Averaged 3D Boris-Calibrated SNR-Inherited Finite-$L_c$ Turbulence

#### Exact Isotropic Bohm Proximity & Ensemble-Averaged 3D Boris Floor
At $B = 1.6\,\mu\mathrm{G}$ (XMM-Newton $<2\,\mu\mathrm{G}$, UF23 Galactic field), $r_g(24, 100, 160\,\mathrm{TeV}) = [0.0162, 0.0676, 0.1081]\,\mathrm{pc}$, placing HAWC 2024 Table 5 at $D/D_{\rm Bohm} = [4.00, 2.11, 2.28]$ (Geminga) and $[5.60, 2.83, 2.85]$ (Monogem). Ensemble-averaged 3D Boris integration across 4 independent divergence-free turbulent realizations ($N_m = 256$ modes, $250 \times 4 = 1000$ particles/$\rho$, `spg=24`, $|\mathbf{v}|^2-1 \le 2.6\times 10^{-14}$) calibrates $D(\rho)/(c L_c) = c_1 \rho^{2-q} + c_3 \rho + c_2 \rho^2$ with exact Subedi+2017 scale ratio $L_{\max}/L_c = 9.90$ (Kolmogorov) and $11.62$ (Kraichnan):
- Pure isotropic Kolmogorov ($\delta B/B_{\rm tot} = 1$, $q=5/3$): $(c_1, c_3, c_2) = (0.148, 0.282, 0.527)$, $\min(D/D_{\rm Bohm}) = \mathbf{2.31 \pm 0.17}$.
- Pure isotropic Kraichnan ($\delta B/B_{\rm tot} = 1$, $q=3/2$): $(c_1, c_3, c_2) = (0.222, 0.300, 0.399)$, $\min(D/D_{\rm Bohm}) = \mathbf{2.43 \pm 0.08}$.
- Moderate turbulence ($\delta B/B_0 = 1$, $q=5/3$): $(c_1, c_3, c_2) = (0.528, 0.546, 0.082)$, orientation-averaged trace $\min(D_{\rm iso}/D_{\rm Bohm}) = \mathbf{3.15 \pm 0.20}$ (note $\delta B/B_0 = 1$ is strongly anisotropic: $D_\parallel/D_{\rm Bohm} = 8.84\text{–}50.47$, $D_\perp/D_{\rm Bohm} = 0.30\text{–}2.58$; $D_{\rm iso} = (D_\parallel + 2 D_\perp)/3$).

#### Boris-Calibrated SNR Fits to HAWC Table 5 ($k = 1$ Fitted Parameter $L_c$, 2 dof) & Quadrant Asymmetry Test (Table 6)
| Turbulence Model | $B_{\rm tot}$ [$\mu\mathrm{G}$] | Geminga $L_c$ ($L_{\rm inj}$) [pc] | Geminga $\delta_{\rm pred}$ | Geminga $\chi^2_{\rm T5}$ ($k=1$, 2 dof) | Monogem $L_c$ ($L_{\rm inj}$) [pc] | Monogem $\delta_{\rm pred}$ | Monogem $\chi^2_{\rm T5}$ ($k=1$, 2 dof) | Table 6 Iso Null (Geminga) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `Kolm_isotropic_dB1` | $1.6$ | $0.262$ ($2.59$) | $0.722$ | **$0.64$** | $0.575$ ($5.69$) | $0.557$ | **$0.21$** | $D_{0,q}$: **$3.88\sigma$** ($\chi^2=21.0$, $k=1$, 3 dof); $\eta_q$: **$3.65\sigma$** ($19.1$, $k=1$, 3 dof); zero-cov: $5.05\sigma$ ($40.0$, $k=2$, 6 dof) |
| `Kraich_isotropic_dB1` | $1.6$ | $0.238$ ($2.77$) | $0.792$ | **$1.93$** | $0.721$ ($8.38$) | $0.652$ | **$0.37$** | Same (Monogem: $D_{0,q}$ $2.07\sigma$, $k=1$/3 dof; $\eta_q$ $0.79\sigma$, $k=1$/3 dof; zero-cov $1.73\sigma$, $k=2$/6 dof) |
| `Kolm_dB_over_B0_1` | $1.6$ | $0.032$ ($0.32$) | $0.830$ | **$14.51$** ($3.4\sigma$) | $0.057$ ($0.56$) | $0.707$ | $0.75$ | Same |
| `Kolm_isotropic_dB1` | $3.0$ | $0.668$ ($6.62$) | $0.464$ | $2.87$ | $1.017$ ($10.07$) | $0.431$ | $1.25$ | Excluded by XMM $B<2\,\mu\mathrm{G}$ + Table 6 |
| `Kraich_isotropic_dB1` | $3.0$ | $0.905$ ($10.52$) | $0.597$ | $1.23$ | $1.811$ ($21.05$) | $0.569$ | $0.28$ | Excluded by XMM $B<2\,\mu\mathrm{G}$ + Table 6 |

---

## 5. Multi-Resolution Convergence Tables (Including One Size Beyond Relied-On)

### Module 1 — Anisotropic+Ballistic Integrator (`Geminga Kolm_Lc100_hard`)
Production uses Level 3 `(100, 130, 36, 8)`; Level 4 `(150, 200, 50, 12)` verifies convergence to $\le 0.3\%$:

| Level | $(N_t, N_{\rm LOS}, N_\theta, N_\zeta/{\rm quad})$ | $D_{100,\rm app}$ [$\mathrm{cm^2\,s^{-1}}$] | $\delta_{\rm app}$ | $D_{0,\rm Q3}$ [$\mathrm{cm^2\,s^{-1}}$] | Rel. $\Delta$ vs. L4 |
| :---: | :---: | :---: | :---: | :---: | :---: |
| L1 | $(40, 50, 18, 4)$ | $4.8968\times 10^{27}$ | $0.6206$ | $1.5089\times 10^{26}$ | $0.31\% / 3.4\%$ |
| L2 | $(80, 100, 28, 6)$ | $4.8819\times 10^{27}$ | $0.6467$ | $1.5085\times 10^{26}$ | $0.005\% / 0.65\%$ |
| **L3 (prod)** | **$(100, 130, 36, 8)$** | **$4.8780\times 10^{27}$** | **$0.6443$** | **$1.5083\times 10^{26}$** | **$0.075\% / 0.28\% / 0.14\%$** |
| L4 (beyond) | $(150, 200, 50, 12)$ | $4.8817\times 10^{27}$ | $0.6425$ | $1.5104\times 10^{26}$ | ref |

### Module 2 — Coupled Nonlinear Self-Generated Turbulence PDE (`Gem_1D_stat_Kr_B1p6`)
All production scenarios and birth-period scans run at L3 `(180, 60, 1200)`; Level 4 verifies L3 to $0.76\%$:

| Level | $(N_r, N_E, N_t)$ | $D_{24}$ [$\mathrm{cm^2\,s^{-1}}$] | $D_{100}$ [$\mathrm{cm^2\,s^{-1}}$] | $D_{160}$ [$\mathrm{cm^2\,s^{-1}}$] | $\delta_{\rm self}$ | Rel. $\Delta D_{100}$ vs. L4 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| L1 | $(80, 28, 300)$ | $1.3428\times 10^{28}$ | $8.3221\times 10^{28}$ | $2.6001\times 10^{29}$ | $1.4958$ | $6.56\%$ |
| L2 | $(120, 40, 600)$ | $1.3131\times 10^{28}$ | $7.9895\times 10^{28}$ | $2.5021\times 10^{29}$ | $1.4863$ | $2.30\%$ |
| **L3 (prod)** | **$(180, 60, 1200)$** | **$1.3038\times 10^{28}$** | **$7.8692\times 10^{28}$** | **$2.4675\times 10^{29}$** | **$1.4823$** | **$0.76\%$** |
| L4 (beyond) | $(240, 80, 2400)$ | $1.3019\times 10^{28}$ | $7.8099\times 10^{28}$ | $2.4506\times 10^{29}$ | $1.4791$ | ref |

### Module 3 — Ensemble-Averaged 3D Boris Test-Particle Pusher (4 realizations, `Kolm_isotropic_dB1`, $\rho = 0.25$)
Energy conserved to $|\mathbf{v}|^2 - 1 \le 1.4\times 10^{-14}$; L3 matches L4 to $2.5\%$ (within $0.36\sigma$):

| Level | $(N_{\rm modes}, N_{p,\rm tot}, \text{steps/gyro})$ | $D / (c L_c)$ (mean $\pm$ SE) | $\max\big||\mathbf{v}|^2 - 1\big|$ | Rel. $\Delta$ vs. L4 |
| :---: | :---: | :---: | :---: | :---: |
| L1 | $(64, 400, 12)$ | $0.2518 \pm 0.0245$ | $8.4\times 10^{-15}$ | $+14.7\%$ |
| L2 | $(128, 640, 16)$ | $0.2160 \pm 0.0062$ | $9.5\times 10^{-15}$ | $-1.6\%$ |
| **L3 (prod)** | **$(256, 1000, 24)$** | **$0.2139 \pm 0.0152$** | **$1.1\times 10^{-14}$** | **$-2.5\%$ ($0.36\sigma$)** |
| L4 (beyond) | $(384, 1400, 32)$ | $0.2195 \pm 0.0038$ | $1.4\times 10^{-14}$ | ref |

---

## 6. Unified Discriminant Matrix & Falsifiable Observational Tests

| Physical Mechanism | HAWC Table 5 ($\delta_{\rm eff}$) | HAWC Table 6 ($D_{0,q}, \eta_q$) | XMM-Newton $0.9\,\mathrm{keV}$ | DAMPE 2017 $e^-+e^+$ | Geminga vs. Monogem | Overall Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **1. Isotropic Ballistic-Diffusive** ($f_{\rm sup}=1$) | Fails ($\chi^2>6400$, $k=0$/3 dof; wrong $\delta\approx 0.14\text{–}0.32$) | Fails ($3.88\sigma$ $D_{0,q}$, $3.65\sigma$ $\eta_q$) | Compatible | High $\eta=0.39\text{–}0.65$ | Fails both | **Ruled out** unless $f_{\rm sup}\le 0.004$ |
| **2. Self-Generated Turbulence** (Sustained / Relic) | Fails ($\delta=1.35\text{–}1.79$ or Geminga relic floors $\ge 1.1\times 10^{28}$, $\delta\le 0$) | Fails (isotropic/1D; no Q1–Q4 fit) | Sensitive to $B$ | Suppressed | Contradicts Geminga $74\,\mathrm{pc}$ PM & Monogem $1.0\text{–}1.5\times$ | **Ruled out** as primary $100\,\mathrm{TeV}$ origin |
| **3. SNR-Inherited Isotropic** ($L_c\sim 0.24\text{–}0.72\,\mathrm{pc}$) | **Passes** ($\chi^2_{\rm T5}=0.21\text{–}1.93$, $k=1$/2 dof; $\delta=0.56\text{–}0.79$) | **Fails** homogeneous ($3.88\sigma$ $D_{0,q}$, $3.65\sigma$ $\eta_q$; $5.05\sigma$ zero-cov) | **Squeezed** ($B\le 2\,\mu\mathrm{G}$ disfavors $\delta B/B_0=1$ at $3.4\sigma$, forces $\delta B\gg B_0$) | Suppressed | Requires Geminga inside SNR cavity despite $74\,\mathrm{pc}$ PM | **Viable only if** $\delta B\gg B_0$ AND inhomogeneous/off-center cavity |
| **4a. Anisotropic Ambient + Ballistic** ($L_c < d$, $D_\parallel=D_{\rm Gal}$, $M_A\approx 0.24$) | **Passes** ($\chi^2_{\rm T5}=0.9\text{–}1.9$, $\delta_{\rm app}=0.55\text{–}0.66$ from $\delta_\parallel=1/3$) | Improves on iso nulls ($\chi^2_{\rm tot}=20.9$ Gem, $6.8$ Mon; $k=4$/7 dof), but **poor absolute fit for Geminga** ($p=3.9\times 10^{-3}$) | **Passes easily** ($0.33\text{–}0.37\times$ UL even at $B_0=3\,\mu\mathrm{G}$) | **Decoupled** ($L_c < d$) | Both halos share $M_A\approx 0.24$, distinct coherence cells | **Best single-cell model**, though Geminga requires extra asymmetry/multi-domain structure |
| **4b. Anisotropic Single-Domain** ($L_c > d$, DAMPE $1\sigma$ UL enforced) | **Passes** ($\chi^2_{\rm T5}=1.1\text{–}4.1$) | **Poor fit for Geminga** ($\chi^2_{\rm tot}=27.7\text{–}29.1$, $k=5$/6 dof, $p\le 1.1\times 10^{-4}$); good for Monogem | **Passes** | **Passes** ($1\sigma$ UL $\le 1.0$) | **$D_\parallel(100\,\mathrm{TeV})=D_{\rm Gal}$ allowed** if $\delta_\parallel\approx 0.89, M_A\approx 0.16, \phi\approx 15^\circ$; pure Kolm ($\delta_\parallel=1/3$) degraded ($\chi^2=38.3$) | **Viable at $100\,\mathrm{TeV}$** with steep $\delta_\parallel$ & strong $D_\perp$ suppression; poor Geminga Table 6 fit |

### Four Falsifiable Tests Separating Surviving Paradigms (Models 3 vs. 4a/4b)
1. **Ultra-high-energy slope above $E_e = 160\,\mathrm{TeV}$ ($E_\gamma \gtrsim 50\,\mathrm{TeV}$, LHAASO-KM2A / SWGO):** SNR finite-$L_c$ turbulence ($L_c \approx 0.24\text{–}0.26\,\mathrm{pc}$) enters the small-angle scattering regime $r_g > L_c$ and steepens rapidly toward $\delta(160\text{–}400\,\mathrm{TeV}) \to 1.3\text{–}2.0$, whereas finite-$L_c$ Kolmogorov anisotropic diffusion flattens modestly toward $\delta_{\rm app}(160\text{–}400\,\mathrm{TeV}) \approx 0.50$ (`Kolm_Lc100_hard`) / $0.60$ (`Kolm_Lc100_smooth`) / $0.32$ (`Kolm_Lc200_hard`) for Geminga ($0.43\text{–}0.51$ for Monogem).
2. **Azimuthally resolved energy slope $\delta_q(\zeta)$ (HAWC Pass 5+ / LHAASO / CTAO):** Finite-$L_c$ anisotropic diffusion predicts that $\delta_{\rm app}$ is steepest along the projected mean-field quadrant (Q3, $\zeta \approx 240^\circ\text{–}266^\circ$) and shallower perpendicular to it (Q1/Q2/Q4), whereas an isotropic SNR cavity with a spatial gradient yields an azimuthally uniform $\delta_q$.
3. **$0.5\text{–}2\,\mathrm{keV}$ diffuse X-ray synchrotron imaging (eROSITA / Einstein Probe):** Saturated isotropic SNR turbulence at $B = 1.4\text{–}2.0\,\mu\mathrm{G}$ lies within $1\text{–}2\times$ of current XMM-Newton/eROSITA limits, whereas sub-Alfvénic anisotropic diffusion ($\phi \approx 2^\circ\text{–}10^\circ, M_A \approx 0.24$) suppresses $0.9\,\mathrm{keV}$ synchrotron to $0.2\text{–}0.37\times$ the limit even at $B_0 = 3\,\mu\mathrm{G}$.
4. **Alignment with local Galactic magnetic field vs. pulsar proper motion:** Anisotropic diffusion predicts the elongation axis ($\chi \approx 240^\circ\text{–}271^\circ$) aligns with local starlight/synchrotron polarization independent of pulsar motion, whereas an off-center SNR cavity aligns with Geminga's $74\,\mathrm{pc}$ proper-motion trail.

---

## 7. Exact Scope, Assumptions, and Weakest Step

- **Scope:** Quantitative conclusions apply strictly to the Geminga and Monogem pulsar halos under continuous dipole-braking injection (with Fang 2026 GeV-TeV $P_0, E_c$ and HAWC $\eta$), homogeneous CMB+FIR+optical ISRF, single-coherence or smooth-decoherence anisotropic transport ($D_\perp = M_A^4 D_\parallel$), resonant QLT streaming-instability wave equations (Kolmogorov/Kraichnan/Farmer-Goldreich/ion-neutral damping), and divergence-free synthetic isotropic turbulence ($q=5/3, 3/2$).
- **Weakest step:** Module 1 models magnetic-field decoherence beyond $L_c$ via $G_\infty$ hard spherical truncation or smooth Gaussian attenuation $\exp(-z_b^2/L_c^2)$ rather than full multi-domain 3D stochastic magnetic-field realizations (e.g., Fang et al. 2023 `2304.04570`; Yan, Wu & Liu 2025 `2507.08526`), which steepen $\delta_{\rm app}$ more strongly at fixed $L_c$ and shift the quantitative $L_c \leftrightarrow \delta_{\rm app}$ mapping to larger true $L_c$; and treats HAWC's published quadrant/energy $D$ values via profile-template matching rather than raw HAWC photon likelihood maps (not public, and without published $(D_{0,q},\eta_q)$ covariances). Moreover, even the best single-cell anisotropic models leave a poor absolute fit on Geminga's 11 HAWC points ($\chi^2 = 20.9$ for $k=4$, 7 dof, $p=3.9\times 10^{-3}$ at `Kolm_Lc100_hard`; $14.7$ for $k=5$, 6 dof, $p=0.023$ at `FreeDelta_Lc200_hard`; $27.7\text{–}29.1$ for $k=5$, 6 dof, $p\le 1.1\times 10^{-4}$ in DAMPE-compliant single-domain fits), underscoring the need for multi-domain 3D field models or event-level likelihood fits. In Module 2, the proper-motion residence-time treatment replaces a full 3D moving-source anisotropic MHD-wave simulation, and non-resonant Bell instability (generally suppressed in charge-symmetric $e^+e^-$ pair beams) is not included.

---

## 8. References (Opened Primary Sources Only)

1. A. U. Abeysekara et al. (HAWC Collaboration), *Science* **358**, 911 (2017) — [arXiv:1711.06223](https://arxiv.org/abs/1711.06223)
2. DAMPE Collaboration (G. Ambrosi et al.), *Nature* **552**, 63 (2017) — [arXiv:1711.10981](https://arxiv.org/abs/1711.10981)
3. L. Tibaldo, D. Gaggero & P. Martin, *Universe* **7**, 141 (2021) — [arXiv:2103.16423](https://arxiv.org/abs/2103.16423)
4. P. Mukhopadhyay & T. Linden, *Phys. Rev. D* **105**, 123008 (2022) — [arXiv:2111.01143](https://arxiv.org/abs/2111.01143)
5. R. López-Coto, E. de Oña Wilhelmi, F. Aharonian, E. Amato & J. Hinton, *Nature Astronomy* **6**, 199 (2022) — [arXiv:2202.06899](https://arxiv.org/abs/2202.06899)
6. H.E.S.S. Collaboration (F. Aharonian et al.), *A&A* **673**, A148 (2023) — [arXiv:2304.02631](https://arxiv.org/abs/2304.02631)
7. K. Fang, H.-B. Hu, X.-J. Bi & E.-S. Chen, *Phys. Rev. D* **108**, 023017 (2023) — [arXiv:2304.04570](https://arxiv.org/abs/2304.04570)
8. B. Schroer, C. Evoli & P. Blasi, *Phys. Rev. D* **107**, 123020 (2023) — [arXiv:2305.08019](https://arxiv.org/abs/2305.08019)
9. S. Manconi et al., *A&A* **686**, A159 (2024) — [arXiv:2403.10902](https://arxiv.org/abs/2403.10902)
10. J. Xia, X. Bi, K. Fang & S. Liu, *ApJ* (2024) — [arXiv:2409.01653](https://arxiv.org/abs/2409.01653)
11. A. Albert et al. (HAWC Collaboration), *ApJ* **974**, 246 (2024) — [DOI:10.3847/1538-4357/ad738e](https://iopscience.iop.org/article/10.3847/1538-4357/ad738e)
12. K. Yan, S. Wu & R.-Y. Liu (2025) — [arXiv:2507.08526](https://arxiv.org/abs/2507.08526)
13. K. Fang, *PHECT* (2026) — [arXiv:2508.13667](https://arxiv.org/abs/2508.13667)
14. C.-M. Li, R.-Y. Liu & H. Yan, *Phys. Rev. D* **113**, L021303 (2026) — [arXiv:2512.07290](https://arxiv.org/abs/2512.07290)
15. S.-Z. Wu, C.-M. Li & R.-Y. Liu (2026) — [arXiv:2603.07061](https://arxiv.org/abs/2603.07061)
16. K. Fang (2026) — [arXiv:2605.18122](https://arxiv.org/abs/2605.18122)
