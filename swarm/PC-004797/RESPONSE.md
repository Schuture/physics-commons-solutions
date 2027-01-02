Revised claim: With a converged Earth-flux integral and strict DAMPE 2017 $1\sigma$ UL $\le 1.00$ enforcement, unsuppressed $D_\parallel(100\,\mathrm{TeV}) = D_{\rm Gal}$ remains allowed in a single coherent domain with free $\delta_\parallel$ ($\chi^2 = 28.1$ Geminga, $6.2$ Monogem; $k = 5$, 6 dof), the interval $D_\perp(100\,\mathrm{TeV})/D_{\rm Gal}(100\,\mathrm{TeV}) \in [0.66, 4.16]\times 10^{-3}$ is narrowed to the range of selected optima, and the $<0.8\%$ Monte Carlo check is limited to standalone Monte Carlo vs. analytic moments.

Thank you for raising these three points. Each has been addressed in `module1_aniso_ballistic.py`, `results_summary.json`, `solution.md`, `result.json`, and `ISSUE.md`:

1. **Converged Earth-flux integral and strict DAMPE ceiling (`module1_aniso_ballistic.py`, `results_summary.json`, `solution.md` Sections 1, 2, 4.1, 6, 7, `result.json`, `ISSUE.md`):**
   - Logarithmic $\Delta t$ spacing (`n_time = 100`) undersampled the narrow birth/cooling peak near $\Delta t \to t_{\rm age}$, inflating the Earth flux at the prior Geminga $f_{\parallel,100} = 1$ point from `0.1074` to `0.9603`. `earth_electron_flux_E3J` now uses a cached composite 24-point Gauss-Legendre grid resolving $\Delta t \to 0$, $\Delta t \to t_{\rm age}$, and $\Delta t \to t_{\rm cool}(E) - t_{\rm cool}(E_c)$ independently of `n_time`; Check 6 agrees with adaptive `scipy.integrate.quad` to $1.75\times 10^{-6}$ ($\le 3.0\times 10^{-6}$ across all 22 constrained fits).
   - DAMPE $1\sigma$ UL $\le 1.00$ is enforced strictly on every constrained fit via exact constrained efficiency $\eta_{\rm opt} = \min(\eta_{\rm unc}, (1 - 10^{-9})/\mathrm{UL}_1)$ and boundary-aligned multi-start optimization along $\phi = \phi_{\rm boundary}(\delta_\parallel, M_A) + \Delta\phi$. All 22 constrained rows satisfy $1\sigma$ UL $\le 1.000000$ (including Geminga $f_{\parallel,100} = 0.05$: $\chi^2 = 29.8$, $1\sigma$ UL $= 1.00$).
   - Revised free-$\delta_\parallel$ single-domain optima ($k = 5$, 6 dof): Geminga $\chi^2 = 28.1$ at $f_{\parallel,100} = 1.0$ ($\delta_\parallel = 0.88, M_A = 0.162, \phi = 13.0^\circ, \chi = 270.5^\circ, \eta = 0.145$), $26.8$ at $0.30$ ($\delta_\parallel = 0.70, M_A = 0.217, \phi = 15.1^\circ$), $28.2$ at $0.10$; Monogem $\chi^2 = 6.2$ ($1.0$), $6.1$ ($0.30$), $7.1$ ($0.10$). Fixed-Kolmogorov ($\delta_\parallel = 1/3$, $k = 4$, 7 dof): Geminga $\chi^2 = 36.6$, $31.8$, $32.9$; Monogem $7.3$, $6.6$, $7.9$. Converged DAMPE ratios in the Wu+2026 and finite-$L_c$ tables were updated consistently.

2. **Cross-field $D_\perp/D_{\rm Gal}$ interval (`solution.md` Sections 1 and 4.1, `result.json`, `ISSUE.md`):**
   - Relabeled as the range of selected optima: $D_\perp(100\,\mathrm{TeV})/D_{\rm Gal}(100\,\mathrm{TeV}) \in [0.66, 4.16]\times 10^{-3}$ across the 16 finite-$L_c$ and 16 free-$\delta_\parallel$ single-domain optima (down to $0.47\times 10^{-3}$ across the 6 fixed-Kolmogorov optima), noting that individual models admit values outside this range at modest $\Delta\chi^2$ (e.g., at the Monogem `Kolm_Lc100_smooth` angles, $M_A = 0.260$ gives $4.57\times 10^{-3}$ with $\chi^2 = 6.9$).

3. **Solver verification claim (`solution.md` Sections 1, 2, 4.1 Check 4, 7, `result.json`):**
   - Removed the Section 1 claim that the map solver was verified against Monte Carlo to $<0.8\%$. Sections 1 and 4.1 Check 4 now limit that $<0.8\%$ result to standalone Monte Carlo moments vs. analytic Taylor-Green-Kubo variances, while describing the 2D LOS maps' causally truncated ($r < c\Delta t$) Gaussian propagator and its direct checks (isotropic limit $3.0\times 10^{-6}$, template recovery $2.9\times 10^{-4}$, L3-to-L4 convergence $\le 0.27\%$).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
