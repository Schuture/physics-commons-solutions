# PC-008008: Shear Ultrasound ($c_{66}$) and Time-Reversal Signatures With a Single Bulk $d_{x^2-y^2}$ Gap in $\mathrm{Sr}_2\mathrm{RuO}_4$

Self-contained analysis, code, and reproducible datasets for Physics Commons problem **PC-008008**.

## Key Results (Synchronized With `solution.md`, `result.json`, and JSON Outputs)

### Pillar I — Shear Modulus $c_{66}$ Under Single Bulk $B_{1g}$ Order
Targets: Benhabib et al. ($169\,\mathrm{MHz}$ pulse-echo: $0.0257\,\mathrm{MPa}$) and Ghosh et al. ($2.5\,\mathrm{MHz}$ RUS: $1.146\,\mathrm{MPa}$), constrained by Mattoni et al.'s static shear bound ($|\Delta T_c(\varepsilon_6=0.2\%)| < 0.60\,\mathrm{mK}$), Jerzembeck et al.'s ECE bound ($\Delta C_2/\Delta C_1 < 2\%$), and Li et al.'s HR-STEM dislocation bound ($\rho_{\mathrm{disl}} < 10^{11}\,\mathrm{m}^{-2}$):

1. **Pure $B_{1g}$ + quenched shear strain:** Exact homogenization upper bound $\le 3.98\times 10^{-6}\,\mathrm{MPa}$ ($b=c$, $|\kappa_6| \le 300\,\mathrm{K}$); third-order anharmonic $A_{1g}$–$B_{2g}$ mixing $\le 1.04\times 10^{-4}\,\mathrm{MPa}$.
2. **Dislocation-localized $d+ig$ halos at HR-STEM density ($\rho_{\mathrm{disl}} = 10^{11}\,\mathrm{m}^{-2}$, $L = 67.76\,\xi_0$):** Because $t_{c,g} = 0.50 < 1$, bulk $T_c$ has zero linear shear slope and is governed by Mattoni's $0.60\,\mathrm{mK}$ quadratic bound ($\tilde g_{5,\max}^{\mathrm{bulk}} = 7.245$; $\Delta T_c^{\mathrm{bulk}}(0.2\%) = 0.286\,\mathrm{mK}$ at $\tilde g_5 = 5.0$ and $0.513\,\mathrm{mK}$ at $\tilde g_5 = 6.7$).
   - Benchmark parameters ($A_{\mathrm{dil}}=45, A_{\mathrm{mix}}=0.20, t_{c,g}=0.50, t=0.75$, direct $N=272$, grid-converged across $N=192\text{--}360$):
     - Natural phase stiffness ($\tilde\beta_{\mathrm{ph}} = 0.25$): $\Delta c_{66}^{\mathrm{exc}} = 3.85\times 10^{-3}\,\mathrm{MPa}$ ($\tilde g_5 = 5.0$), $6.86\times 10^{-3}\,\mathrm{MPa}$ ($\tilde g_5 = 6.7$; $3.75\times$ below Benhabib, $167\times$ below Ghosh), and $8.00\times 10^{-3}\,\mathrm{MPa}$ ($\tilde g_{5,\max}^{\mathrm{bulk}} = 7.245$; $3.22\times$ below Benhabib, $143\times$ below Ghosh; $6.20\times 10^{-3}\text{--}8.00\times 10^{-3}\,\mathrm{MPa}$ over $t = 0.995\text{--}0.70$).
     - Parameter scan at $\tilde\beta_{\mathrm{ph}} = 0.25$ ($A_{\mathrm{dil}} \in [10, 100]$, $A_{\mathrm{mix}} \in [0, 1.0]$, $t_{c,g} \in [0, 0.75]$, self-consistent $\tilde g_{5,\max}^{\mathrm{bulk}}(t_{c,g})$): $\Delta c_{66}^{\mathrm{exc}} = 3.67\times 10^{-4}\text{--}1.75\times 10^{-2}\,\mathrm{MPa}$ ($5.88\times 10^{-3}\,\mathrm{MPa}$ for the sub-$T_c$ halo $A_{\mathrm{dil}}=33.10$ with $t_{c,g}^{\mathrm{loc}}=0.97$; peak $8.17\times 10^{-3}\,\mathrm{MPa}$ at $t_{c,g}=0.60$; $8.16\times 10^{-3}\,\mathrm{MPa}$ at $A_{\mathrm{mix}}=0$; $1.35\times 10^{-2}\,\mathrm{MPa}$ at $A_{\mathrm{dil}}=75$; $1.75\times 10^{-2}\,\mathrm{MPa}$ at $A_{\mathrm{dil}}=100$—all below Benhabib and $\ge 66\times$ below Ghosh across the scanned range, reported as scanned parameter values rather than parameter-free upper limits).
     - Fine-tuned phase stiffness ($\tilde\beta_{\mathrm{ph}} = 0.05$): exceeds Benhabib's $169\,\mathrm{MHz}$ step — $0.0359\,\mathrm{MPa}$ at $\tilde g_5 = 6.7$ ($31.9\times$ below Ghosh) and $0.0413\,\mathrm{MPa}$ at $\tilde g_5 = 7.245$ ($27.8\times$ below Ghosh; $\Delta C_{\mathrm{halo}}/\Delta C_{\mathrm{bulk}} = 0.87\% < 2\%$; $0.0299\,\mathrm{MPa}$ for sub-$T_c$ $A_{\mathrm{dil}}=33.10$ with $\Delta C_{\mathrm{halo}}/\Delta C_{\mathrm{bulk}} = 0.51\%$).
3. **Point-defect-localized $d+ig$ puddles ($t_{c,g}^{\mathrm{eff}} = t_{c,d} - 0.03$, $d_{\mathrm{imp}} \in [2, 20]\,\xi_0$):**
   - Natural phase stiffness ($\tilde\beta_{\mathrm{ph}} = 0.25$): temperature- and spacing-scanned defect-excess peak is $0.01089\,\mathrm{MPa}$ in the baseline $V_d = 0$ model (at TRSB onset $t_2^{\mathrm{eff}} = 0.960, d_{\mathrm{imp}} = 2\,\xi_0$; $0.01024\,\mathrm{MPa}$ at $t = 0.90, d_{\mathrm{imp}} = 6\,\xi_0$) and $0.01773\,\mathrm{MPa}$ with pair-breaking cores ($V_d = +2.0, d_{\mathrm{imp}} = 12\,\xi_0$ near onset; $65\times$ below Ghosh).
   - Fine-tuned phase stiffness ($\tilde\beta_{\mathrm{ph}} = 0.05$): exceeds Benhabib ($0.0490\text{--}0.0557\,\mathrm{MPa}$, including regimes with $\Delta C_2/\Delta C_1 = 0.74\%\text{--}1.77\% < 2\%$) while remaining $>20\times$ below Ghosh.
4. **Granato–Lücke dislocation drag:** Predicts the wrong frequency ordering ($169\,\mathrm{MHz} > 2.5\,\mathrm{MHz}$) and unobserved $\alpha_{66}$ attenuation.

### Pillar II — $\mu\mathrm{SR}$ and Mesoscopic Ring Signatures
1. **Easy-plane ($ab$) dilute Ru moments ($778\,\mathrm{ppm}$ at $1\,\mu_B$) at the 4-site apical-O muon ring:** $\Delta\Lambda^{\mathrm{ZF}}_c / \Delta\Lambda^{\mathrm{TF}}_c = 1.458$ ($\mathbf{P}_\mu(0)\parallel c$) or $1.342$ ($\mathbf{P}_\mu(0)\parallel ab$) vs reported $1.4\text{--}1.5$; $80\%$ LF decoupling at $1.0\,\mathrm{mT}$; $\Delta\Lambda_{ab}/\Delta\Lambda_c = 0.921$ vs $0.77 \pm 0.13$ (Ising $c$-axis moments fail both).
2. **Orbital supercurrents:** Dislocation currents at $\rho_{\mathrm{disl}} \le 10^{11}\,\mathrm{m}^{-2}$ ($\le 0.01\,\Phi_0$) relax $<4.5\%$ of sample volume ($\Lambda_{\mathrm{fit}} \le 3.5\times 10^{-4}\,\mu\mathrm{s}^{-1}$); purely planar ($j_z=0$) point-defect loops decouple from $\lambda_c$ and give the opposite anisotropy $\Delta\Lambda_{ab}/\Delta\Lambda_c = 1.08\text{--}1.22 > 1$ while vanishing above $H_{c2}$.
3. **Open obstruction:** Dilute $800\,\mathrm{ppm}$ moments fall $1.20\times 10^4\times$ short of the $1.51\times 10^7\,\mu_B$ needed to thread $0.1\,\Phi_0$ in Fermin et al.'s microstructured rings.

## Files

- `solution.md`: Complete derivation, tables, convergence checks, and reconciliation matrix.
- `result.json`: Structured summary of claim, verification, open questions, and weakest steps.
- `gl_c66_analysis.py` / `gl_c66_results.json`: Pillar I 2D single- and two-component nonlinear GL code and outputs.
- `musr_dipolar_london.py` / `musr_london_results.json`: Pillar II dipolar lattice MC, 3D anisotropic London solver, and ring flux bounds.
- `run_all.py`: Master script reproducing both JSON datasets and printing key summary values.

## Reproduction

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_all.py
```
