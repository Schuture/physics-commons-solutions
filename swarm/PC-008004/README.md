# PC-008004: Can Short-Range Coulomb Repulsion Account for Pairing in Sr₂RuO₄?

This repository folder contains the complete analysis, numerical code, unit benchmarks, and datasets for the static ($\omega=0$) three-orbital Ru $t_{2g}$ extended-Hubbard RPA study of superconductivity in Sr₂RuO₄ constrained by ARPES/dHvA Fermi surfaces and polarized inelastic neutron scattering (INS) spin-fluctuation measurements.

## Summary of Main Results

1. **Part (i) — Leading pairing channel, nodes, and clean $T \to 0$ NMR Knight shift:**
   - Across all eight ARPES/dHvA tight-binding + atomic/$k$-SOC configurations at realistic Hund's coupling ($J/U \lesssim 0.18\text{–}0.20$), an **even-parity nodal pseudospin-singlet** state leads: $B_{1g}$ ($d_{x^2-y^2}$) or nodal $A_{1g}$ ($s'$) across all six `M1` models, `M2_wwk_B2g_0.30`, and `M2_wwk_atomic` at $J/U \ge 0.14$, and $B_{2g}$ ($d_{xy}$) in `M2_wwk_atomic` at $J/U = 0.06\text{–}0.12$ (10 of 19 INS-primary points with $J/U \le 0.18$; 4 of 16 INS-tight points) as well as in non-local `M2_wwk_B2g_aniso012` at smaller $V_{\mathrm{NNN}}$.
   - All three leading singlet states carry vertical line nodes on $\alpha, \beta, \gamma$ (symmetry-protected axial nodes for $d_{xy}$, diagonal nodes for $d_{x^2-y^2}$, accidental nodes for $s'$), with strictly subleading odd-parity channels.
   - Clean $T \to 0$ intraband spin susceptibility drops by **100%**, and total (intraband + SOC interband van Vleck) BdG+RPA Knight-shift drops reach **74.8–86.5% in-plane** (75–77% in `M1`, 84–87% in `M2_wwk` including $d_{xy}$) and **40.5–71.2% out-of-plane** (40–49% in `M1`, 63–71% in `M2_wwk`).

2. **Part (ii) — Second symmetry-distinct channel, non-local repulsion, and fine tuning:**
   - **Purely on-site ($V_{\mathrm{NN}} = V_{\mathrm{NNN}} = 0$):** At fixed generic band/SOC parameters across all 8 models (156 INS-tight, 428 INS-primary, 958 INS-loose points), no $B_{2g}$-bilinear ($c_{66}$-active) partner comes within 10% of $T_c$ ($f_{5\%} = f_{10\%} = 0.0\%$). Continuously tuning the $B_{2g}$ $k$-SOC amplitude $t_{dxy}/\lambda_{\mathrm{half}}$ in on-site `M2_wwk` at $J/U = 0.10$ yields a narrow $s'\leftrightarrow d_{xy}$ crossing converged ($N_{\mathrm{FS}} = 1440$, audited to $1920$) to $t_{dxy}/\lambda_{\mathrm{half}} = 0.2076 \pm 0.0002$ ($U/U_{\mathrm{SDW}} = 0.92$, 5% window $[0.2031, 0.2119]$, width $0.0088$; raw width $0.0056$) and $0.2043 \pm 0.0002$ ($U/U_{\mathrm{SDW}} = 0.94$, INS-tight, 5% window $[0.2003, 0.2083]$, width $0.0080$; raw width $0.0062$).
   - **Extended-Hubbard ($V_{\mathrm{NN}}, V_{\mathrm{NNN}}$):** Analytical 3-orbital charge-stability bounds ($24(V_{\mathrm{NN}} - V_{\mathrm{NNN}}) < 5U - 10J + 1/\bar\chi_0(\pi,\pi)$ and $24 V_{\mathrm{NNN}} < 5U - 10J + 1/\bar\chi_0(\pi,0)$ for isotropic couplings and $J/U \le 0.20$) enforce checkerboard CDW pinch-off at $V_{\mathrm{NNN}} = 0$ for $V_{\mathrm{NN}}/U \gtrsim 0.22\text{–}0.26$ even at INS-matched $\chi_{\max} = 213\,\mu_B^2/\mathrm{eV}$, keeping all `M1` models at $\lambda_2/\lambda_1 \le 0.59$ and $d_{x^2-y^2}+ig$ at $\lambda_{A_{2g}}/\lambda_{B_{1g}} \le 0.493$ across all models and scans.
   - **Fine-tuned non-local $s'+id_{xy}$ crossings:** Finite $V_{\mathrm{NNN}} > 0$ relieves checkerboard CDW and **does produce stable, INS-allowed $B_{2g} \leftrightarrow A_{1g}$ ($s'+id_{xy}$) crossings in `M2_wwk_B2g_aniso012`**, but only within narrow fine-tuned windows. Converging the Fermi-surface sampling to $N_{\mathrm{FS}} = 1440$ (480 angles/sheet; audited across $N_{\mathrm{FS}} = 144\text{–}1920$ and $N_k = 256$ on the $N_q = 32$ grid):
     - **INS-primary crossing** ($J/U = 0.12, U = 153.49$ meV, $V_{\mathrm{NN}}/U = 0.10$, $\alpha = 0.9316$, $\chi_{\max} = 188.9\,\mu_B^2/\mathrm{eV}$, $\chi_c^{\max} = 9.2$): located at $V_{\mathrm{NNN}}/V_{\mathrm{NN}} = 0.4303 \pm 0.0006$ ($V_{\mathrm{NNN}}/U = 0.04303$; $N_{\mathrm{FS}}$ drift $1440 \to 1920$ is $-0.00004$, $N_k = 128 \to 256$ shifts $B_{2g}/A_{1g}$ by $-0.03\%$). The 5% $T_c$ window is $V_{\mathrm{NNN}}/V_{\mathrm{NN}} \in [0.4128, 0.4472]$ (width $0.0344 \pm 0.0001$, $\delta(V_{\mathrm{NNN}}/U) = 0.0034$ for $\lambda_{\mathrm{cal}} = 0.2186$; $[0.4197, 0.4409]$, width $0.0212 \pm 0.0001$ raw). Perturbing $V_{\mathrm{NN}}/U$ by $\pm 0.02$, $J/U$ by $+0.02$, $U \to 0.90\,U_{\mathrm{SDW}}$, or bandwidth by $+5\%$ splits $\Delta T_c/T_c$ from $0.01\%$ to 19.2–19.8%, 98.1% ($B_{1g}$ leads), 98.0% ($B_{1g}$ leads), and 29.6% (57.1% raw).
     - **INS-loose crossing** ($J/U = 0.20, U = 141.78$ meV, $V_{\mathrm{NN}}/U = 0.18$, $\alpha = 0.9715$, $\chi_{\max} = 371.8\,\mu_B^2/\mathrm{eV}$): converged to $V_{\mathrm{NNN}}/V_{\mathrm{NN}} = 0.0684 \pm 0.0002$ ($V_{\mathrm{NNN}}/U = 0.0123$) with 5% window $[0.0517, 0.0858]$ (width $0.0340 \pm 0.0001$ cal; $[0.0564, 0.0808]$, width $0.0245 \pm 0.0001$ raw).

## Files in This Folder

- `solution.md`: Complete derivation, experimental anchors, verification benchmarks, results tables, convergence audits, and discussion.
- `result.json`: Machine-readable verdict, revised claim, verification summary, and open questions.
- `sro_rpa_core.py`: Three-orbital tight-binding + atomic/$k$-SOC/3D Hamiltonian, exact 9-harmonic extended-Hubbard RPA solver, factored 2D pairing kernel, and clean $T \to 0$ BdG+RPA Knight shift solver.
- `verify_unit_benchmarks.py`: Seven exact symmetry, algebraic, and limiting-case verification tests.
- `exp1_onsite_scan.py` $\to$ `data_exp1_onsite.json`: On-site + $k$-SOC INS-constrained phase-space scans across 8 band/SOC models.
- `exp2_nonlocal_scan.py` $\to$ `data_exp2_nonlocal.json`: Non-local $(V_{\mathrm{NN}}, V_{\mathrm{NNN}})$ + $k$-SOC + anisotropy scans, fine 1D slices, gap-node/Knight-shift diagnostics, and hydrostatic pressure test.
- `exp3_convergence.py` $\to$ `data_exp3_convergence.json`: Convergence audit ($N_k, N_q, N_{\mathrm{FS}}, T$, quasi-3D $N_{k_z}$, Knight shift) for `M1_l35` / `M1_3d`.
- `exp4_revision_crossings.py` $\to$ `data_exp4_crossings.json`: $d_{xy}$-led `M2_wwk` diagnostics, $N_{\mathrm{FS}}$-converged ($N_{\mathrm{FS}}=1440$, audited to $1920$ and $N_k=256$) on-site $t_{dxy}$ and non-local `M2_wwk_B2g_aniso012` crossing scans, perturbation tests, and INS-matched checkerboard CDW pinch-off checks.
- `reproduce_all.py`: End-to-end master reproduction script.

## Reproduction

Run from this directory (2 CPU cores recommended):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 reproduce_all.py
```
