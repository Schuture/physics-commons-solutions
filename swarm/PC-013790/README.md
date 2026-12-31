# PC-013790: Joint Expansion and Growth Constraints on Canonical Axion Early Dark Energy

This folder contains the revised partial analysis for **PC-013790** (canonical 9-parameter `AxiCLASS` v3.3 exact Klein–Gordon $n=3$ axion-like EDE with fixed $\sum m_\nu = 0.06\,\mathrm{eV}$, fit to CMB-SPA + ACT/Planck PR4 lensing + DESI DR2 BAO + uncalibrated Pantheon+).

## Summary of Revised Results

- **Reconverged uncalibrated baselines (`CMB_SPA_DESI_PP`):**
  - $\Lambda$CDM: $\chi^2 = 2359.39$, $H_0 = 67.96\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $S_8 = 0.8203$, central-difference Fisher uncertainties $\sigma(H_0) = 0.244$, $\sigma(S_8) = 0.00687$, $\rho(H_0, S_8) = -0.714$.
  - Canonical EDE: $\chi^2 = 2351.09$ ($\Delta\chi^2 = -8.31$, $\Delta\mathrm{AIC} = -2.31$), $f_{\rm EDE} = 0.1011$, $\log_{10} a_c = -3.5452$, $\theta_i = 2.8213$, $H_0 = 71.13\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $S_8 = 0.8354$, central-difference Fisher uncertainties $\sigma(H_0) = 1.006$, $\sigma(S_8) = 0.00907$, $\rho(H_0, S_8) = +0.477$.
  - Context baselines: `CMB_SPA_DESI` without Pantheon+ reaches $\chi^2 = 945.02$ vs $\Lambda$CDM $954.35$ ($\Delta\chi^2 = -9.33$, $\Delta\mathrm{AIC} = -3.33$); `P_ACT_L_DESI_PP` reaches $2187.96$ vs $\Lambda$CDM $2198.32$ ($\Delta\chi^2 = -10.37$, $\Delta\mathrm{AIC} = -4.37$).
- **Residual tensions with model uncertainty included (at the reconverged `CMB_SPA_DESI_PP` EDE best fit):**
  - **SH0ES (`73.04 ± 1.04`):** `−1.26σ` (published $\sigma(H_0)=1.1$), `−1.32σ` (Fisher), direct `AxiCLASS` $Q_{\rm DMAP} = 1.73\sigma$.
  - **eRASS1 (`0.85 ± 0.01`):** `−1.14 to −1.03σ` (published $\sigma(S_8)=0.008\text{--}0.010$), `−1.08σ` (Fisher), direct `AxiCLASS` $Q_{\rm DMAP} = 1.13\sigma$.
  - **KiDS-Legacy (`0.815 +0.016/-0.021`):** `+1.14 to +1.08σ` (published), `+1.11σ` (Fisher).
  - **DES Y6 (`0.789 ± 0.012`):** `+3.22 to +2.97σ` (published), `+3.09σ` (Fisher), direct `AxiCLASS` $Q_{\rm DMAP} = 3.30\sigma$. Reaching `<2σ` at $S_8=0.8354$ would require $\sigma_{\rm model}(S_8) > 0.0199$.
  - **Joint 2-probe SH0ES + DES Y6:** central-Fisher $\Delta\chi^2 = 13.46$ ($3.24\sigma$ for 2 dof), direct `AxiCLASS` $\Delta\chi^2 = 15.16$ ($3.48\sigma$ for 2 dof). Matched `EDE + DES Y6` (`2362.00`) vs reconverged `LCDM + DES Y6` (`2364.51`) gives $\Delta\mathrm{AIC} = +3.48$.
- **Scalar-$S_8$ minimax floor (DES Y6 vs eRASS1):** The `2.773σ` value holds only at $\sigma_{\rm model}(S_8) = 0$. Including model uncertainty lowers the minimax floor to `2.240–2.050σ` for $\sigma_{\rm model}(S_8) = 0.008\text{--}0.010$ (`2.137σ` at our reconverged EDE Fisher `0.00907`) and below `2σ` for $\sigma_{\rm model}(S_8) > 0.01054$ (exact closed-form threshold at $S_8^* = 0.8209$). No unconditional single-$S_8$ obstruction is claimed.
- **Verdict:** `partial` (omits $\ln\mathrm{BF}$, EFTofLSS full-shape, forward-modeled eRASS1, full tomographic cosmic shear, and a global exhaustive scan over $10^3 \le z_c \le 10^4$).

## Files & Reproduction

- `solution.md`: Complete write-up, Tables 1–2, scalar-$S_8$ minimax analysis, prior art, and limitations.
- `axiclass_inputs.json`: Reconverged `AxiCLASS` v3.3 fits, central-difference Fisher matrices, 1D profile points, baseline audit, and direct $Q_{\rm DMAP}$ evaluations.
- `analyze_pc013790.py`: Standalone analysis script reproducing `summary_results.json` and `tension_and_minimax.png`.
- `run_fisher_qdmap.py`: Upstream `AxiCLASS` v3.3 parameter builder and verification driver.
- `summary_results.json`, `result.json`, `tension_and_minimax.png`: Machine-readable outputs and diagnostic figure.

Run standalone reproduction (< 2 s, requires `numpy`, `scipy`, `matplotlib`):

```bash
python3 analyze_pc013790.py
```
