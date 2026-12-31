# PC-008197: Resistivity Exponent and Pairing in Strained Bilayer Nickelate Films

This folder contains the complete, reproducible microscopic code, regenerated numerical outputs, and write-up for **PC-008197** (*Pairing and nearly linear resistivity in strained bilayer nickelate films*).

**Code & Regeneration Status:** The Graser orbital-index convention ($U_{a,m} U_{c,m} U_{b,n} U_{d,n}$) is implemented across all four bare-susceptibility routines in `bilayer_engine.py` and in `limiting_tests.py` (verified by Test 9), the hydrostatic pressure trajectory `C1` uses fixed $\Delta\epsilon_z = -0.165\text{ eV}$ through $20\text{ GPa}$, `extract_Tc_from_lams` scans downward from $T_{\max}$ (verified by Test 10), and Dataset B includes the single-change $\Delta\epsilon_z$-only $\text{NdAlO}_3$ control (`B0b`). All tables, JSON outputs, and quoted numbers across `README.md`, `solution.md`, `result.json`, and `ISSUE.md` have been regenerated from the current code.

## Summary of Main Results (Partial Result)

Within the DMFT-renormalized two-orbital ($d_{x^2-y^2}, d_{z^2}$) bilayer model (Hu et al. `2503.17223` Table 3; Jiang et al. `2512.00301` Table 1; $Z_\perp = 0.65$) with Graser-consistent Moriya-regularized RPA + RIXS-anchored composite-spin ($S=1$) DHO interlayer paramagnon ($\omega_p = 68\text{ meV}$, $\Gamma_{\text{pm}} = 42\text{ meV}$), linearized full-band 2D-BZ Matsubara Eliashberg theory, and real-frequency Ziman-Boltzmann/Kubo multiband transport:

1. **Isotropic Single-Channel Benchmark (`isotropic_benchmark.py`):** Varying only the coupling strength $\lambda$ of a fixed-shape bosonic spectrum without resistivity saturation leaves the bare resistivity exponent identically invariant ($\partial a / \partial \lambda = 0$ to $2.87 \times 10^{-8}$ across $\lambda = 0.8 \to 3.5$ as $T_c$ rises $74.35 \to 193.11\text{ K}$). Shifting $\omega_p$ from $12 \to 68\text{ meV}$ at fixed spectral area suppresses the $100\text{ K}$ Ziman-Holstein transport kernel by $207\times$ while preserving strong-coupling pairing. This rules out coupling-strength-only variation at fixed spectrum without saturation, but does not rule out a single channel whose frequency scale shifts with tuning (`extended_checks.py` Check 2).
2. **Dataset A — Over-Oxidation Sweep (`2512.04708`, `2603.12196`):** Increasing $\delta_O = 0, 0.03, 0.07, 0.11, 0.15$ with assumed DMFT correlation weakening ($Z_x: 0.45 \to 0.52$, $Z_z: 0.28 \to 0.42$) lowers $\lambda_{s_\pm}(62\text{ K})$ strictly monotonically ($1.0179, 0.7373, 0.6926, 0.6314, 0.5630$) and collapses $T_c$ from $67.81\text{ K}$ at $\delta_O = 0$ to below $10\text{ K}$ at $\delta_O = 0.03$ ($6.53\text{ K}$ in the low-$T$ audit, $0.75\text{ K}$ in 3-point extrapolation) and $0\text{ K}$ at $\delta_O = 0.11\text{–}0.15$. **The resistivity exponent is not monotonic:** $a_{65\text{–}200}^{\text{MIR}} = 1.627, 1.550, 1.551, 1.665, 1.781$ (bare $1.841, 1.760, 1.725, 1.812, 1.912$). While $T_c$ collapses at $\delta_O = 0.03$, the exponent *falls* opposite to the measured film trend, rising above the $\delta_O = 0$ value only at $\delta_O = 0.11\text{–}0.15$ where $T_c = 0\text{ K}$; thus the endpoint comparison alone does not reproduce the co-variation reported for the superconducting films, and the optimal-film exponent ($1.627$ MIR, $1.841$ bare) remains well above the measured $1.11\text{–}1.18$.
3. **Dataset B — Incipient-$\gamma$ $\text{NdAlO}_3$ Decoupling at Fixed $\delta_O = 0$ (`2608.01295`):**
   - **Single-change control (`B0b`):** Changing *only* `ezs` from $-0.165$ to $-0.020\text{ eV}$ relative to `B0` (keeping $t_{\perp z} = -0.503\text{ eV}$, $t_\parallel = 1.00$, $\Gamma_{\text{imp}}^x = 10\text{ meV}$, $\Gamma_{\text{imp}}^z = 32\text{ meV}$, $\rho_{\text{sat}} = 1.85\text{ m}\Omega\cdot\text{cm}$ fixed) places the $\gamma$-band top at $E_{\gamma, M} = -84.23\text{ meV}$, jumps $\omega_{\log}^{\text{tr}}$ from $23.70 \to 75.21\text{ meV}$, and yields $\lambda_{s_\pm}(62\text{ K}) = 1.2641$ (vs $d$-wave $0.2809$), $a_{65}^{\text{bare}} = 2.209$, $a_{65}^{\text{MIR}} = 2.148$, and $n_{\text{MIR}} = 2.400$ (linearized $T_c$ capped at $220\text{ K}$).
   - **Composite NAO state (`B3`):** Additionally changing $t_{\perp z}: -0.503 \to -0.478\text{ eV}$ (scaling $J_\perp^z, g_{\text{pm}}^2$ by $0.9031$), in-plane bandwidth $\times 1.04$, and both impurity rates ($\Gamma_{\text{imp}}^x: 10 \to 12\text{ meV}$, $\Gamma_{\text{imp}}^z: 32 \to 55\text{ meV}$) places $E_{\gamma, M} = -66.48\text{ meV}$, $\omega_{\log}^{\text{tr}} = 81.80\text{ meV}$, and yields $\lambda_{s_\pm}(62\text{ K}) = 1.3827$ (vs $d$-wave $0.2587$), $a_{65}^{\text{bare}} = 2.387$, $a_{65}^{\text{MIR}} = 2.324$, and $n_{\text{MIR}} = 2.583$ (linearized $T_c$ capped at $220\text{ K}$; measured onset $\sim 60\text{ K}$).
4. **Dataset C — Hydrostatic Pressure vs. $\text{Ln}$ Substitution (`2608.17745`) & Controls:** At fixed $\Delta\epsilon_z = -0.165\text{ eV}$, hydrostatic compression ($0 \to 20\text{ GPa}$) raises $T_c$ monotonically ($8.43 \to 26.45 \to 64.44 \to 71.14\text{ K}$) with no $16\text{ GPa}$ rollover, while pure $c$-axis compression counterfactually raises $T_c$ ($44.96\text{ K}$ in `C2`, $51.93\text{ K}$ in strict single-change `tpz = -0.545 eV`). Pure inter-parity disorder cuts $T_c$ ($70.34 \to 39.40 \to 21.04^*\text{ K}$ [$15.54\text{ K}$ low-$T$ bracketed]) at invariant $a$, while pure MIR saturation shifts $a_{65}^{\text{MIR}}$ ($1.841 \to 1.496$) at invariant $T_c = 67.81\text{ K}$.

## Files in This Folder

- `solution.md` — Full technical report, parameter disclosures, tables, convergence, and audits.
- `result.json` — Structured claim, verification record, and weakest-step summary.
- `ISSUE.md` / `RESPONSE.md` — Revised platform issue body and review response.
- `bilayer_engine.py` — Two-orbital bilayer Hamiltonian, Graser-consistent Matsubara/real-frequency RPA + DHO paramagnon, linearized Eliashberg solver, and Ziman-Boltzmann/Kubo transport.
- `isotropic_benchmark.py` — Single-channel isotropic Eliashberg + Ziman-Holstein benchmark.
- `limiting_tests.py` — 10 analytical and numerical limiting-case verification tests.
- `run_all.py` — Single-command master reproduction script producing `summary_results.json`.
- `extended_checks.py` — 8 extended verification and sensitivity audits producing `extended_checks.json`.
- `summary_results.json` / `extended_checks.json` — Regenerated deterministic numerical outputs.

## Reproduction

Run on a single CPU core ($< 1.5\text{ GB}$ RAM):

```bash
# Main suite + 10 limiting tests + 3-level convergence (~7 min)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 run_all.py

# 8 extended audits (~15-16 min)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 extended_checks.py
```
