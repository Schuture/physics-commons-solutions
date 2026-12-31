# PC-000152: Origin of the Higgs Superpotential Mass in Weak-Scale Supersymmetry

Exact tree-level coupled 3-field bounds for the $Z_3$-NMSSM, full 2-loop NMSSM RGE integration (`arXiv:0910.1785` Appendix B), sequestered-singlet fine-grid scans, global numerical fine-tuning envelopes ($\Delta_{\text{EW}}^{(3)}$ and $\Delta_{\text{BG}}^{\text{UV}}$) across $m_{\text{soft}} \in [1, 10]\text{ TeV}$, and a quantitative comparison with $Z_5^R$-nMSSM and radiative Peccei–Quinn / gravity-safe $Z_{24}^R$ hybrid models.

Full derivations, tables, and caveats are in `solution.md`; structured summary metadata is in `result.json`.

## Summary of Main Results

1. **Exact Tree-Level Singlet Soft-Mass & Sensitivity Bounds (Theorem 1, `solution.md` Sec. 1.2):**
   - For locally stable CP-conserving electroweak vacua of the tree-level $Z_3$-NMSSM potential ($x = \kappa/\lambda$, $B = \lambda v\sqrt{(\mathcal{M}_H^2)_{hh}}/|\mu|$, $R_0 = 12 x^2\mu^2 + 2\lambda^2 v^2(2 - x\sin 2\beta)$, $q_{\max} = [B + \sqrt{B^2 + 3R_0}]/3$):
     - $m_S^2(Q_{\text{EW}}) < 2x^2\mu^2 + \lambda^2 v^2(1 - x\sin 2\beta) + \lambda^2 v^2(\mathcal{M}_H^2)_{hh}/(4\mu^2)$ (Eq. (1.6)),
     - $\sqrt{(\mathcal{M}_H^2)_{SS}} < q_{\max}$ (Eq. (1.7)),
     - $-m_S^2(Q_{\text{EW}}) < m_{S,\text{lower}}^2 \equiv 2x^2\mu^2 + \frac{1}{3}\lambda^2 v^2(1 + x\sin 2\beta) + \frac{1}{3}B q_{\max}$ (Eq. (1.8)),
     - $|\partial \ln \mu^2 / \partial m_S^2(Q_{\text{EW}})| = 2[(\mathcal{M}_H^2)^{-1}]_{SS} \ge 2/(\mathcal{M}_H^2)_{SS} > 2/q_{\max}^2$ (Eq. (1.12a)).
   - Verified symbolically (`SymPy`), to $\le 1.06\times 10^{-30}$ (`50`-digit `mpmath`), and with **0 violations** across 2,795 locally stable vacua (20,000 Monte Carlo trials; tightness `0.9869` / `0.9992`, min ratio `1.0005` for Eq. (1.12a)).
   - Whenever 2-loop radiative running satisfies $\Delta m_{S,\text{rad}}^2 > m_{S,\text{lower}}^2$, the direct RG singlet contribution obeys $\Delta_{\text{BG}}^{\text{UV,dir}}(\mu^2; m_S^2) > 2|T_{SS} m_S^2(\Lambda_{\text{UV}})| / q_{\max}^2 > 2(\Delta m_{S,\text{rad}}^2 - m_{S,\text{lower}}^2)/q_{\max}^2$ (Eq. (1.12b)); across all 48 certified 2-loop optima in Sec. 3, full 2-loop $\Delta_{\text{BG}}^{\text{UV}}(\mu^2)$ exceeds Eq. (1.12b) with **0 violations** (by factors `1.22–6.16×`, with indirect RG feedback $\le 1.50\%$ at UV optima and $\le 7.19\%$ overall).

2. **Sequestered-Singlet 2-Loop RGE Fine-Grid Scan (`solution.md` Sec. 3.3):**
   - **Boundary conditions at $\Lambda_{\text{UV}} = 2\times 10^{16}\text{ GeV}$:** sequestered singlet $m_S^2(\Lambda_{\text{UV}}) = A_\kappa(\Lambda_{\text{UV}}) = 0$; common sfermion and down-type Higgs soft mass $m_0 = m_{H_d}(\Lambda_{\text{UV}}) = m_{\text{soft}}$ (not a universal $m_0$ for all scalars); unified gaugino mass $M_1 = M_2 = M_3 = M_{1/2}$ fixed by $M_3(Q_{\text{EW}}) = m_{\text{soft}}$; and $m_{H_u}^2(\Lambda_{\text{UV}})$ solved self-consistently from electroweak symmetry breaking together with $\kappa$ from the singlet tadpole via bracketed `brentq` root-finding.
   - **Explicit grids scanned** ($\mu = 200\text{ GeV}$, $m_h \in [123, 127]\text{ GeV}$, $\sin^2\theta_{hS} \le 0.10$, 3D global vacuum stability, GUT perturbativity): $\tan\beta \in \{3, 5, 8, 12, 15, 20, 25, 30, 35, 40, 45\}$, $A_\lambda(\text{UV})/m_{\text{soft}} \in [-1.5, 1.5]$ (10 values), $A_0(\text{UV})/m_{\text{soft}} \in [-2.5, 2.0]$ (17 values), and uniform `0.005`-step $\lambda$ grids across and above each ceiling plus low-$\lambda$ points.
   - **Largest viable $\lambda$ found on these grids:** **0.310, 0.265, 0.210, 0.175, 0.155** at $m_{\text{soft}} = 2, 3, 5, 8, 10\text{ TeV}$ (none found at $1\text{ TeV}$), occurring at $\tan\beta = 40\text{--}45$ with $c_{\text{rad}}^{\text{eff}} = 0.78\text{--}0.54$ (well below the $\lambda \ge 0.50$ tree-level Higgs-boost regime).
   - **Lowest tuning values found on these grids:** $\Delta_{\text{EW}}^{(3)} = \mathbf{9.62, 9.62, 9.62, 21.52, 45.68}$ and $\Delta_{\text{BG}}^{\text{UV}}(M_Z^2) = \mathbf{688.5, 1208.2, 3028.0, 6625.0, 10086.5}$.

3. **Global Numerical Envelopes & Model Comparison (`solution.md` Secs. 3.4, 4):**
   - Degenerate-stop $Z_3$-NMSSM numerical lower envelopes across $m_{\text{soft}} = 1, 2, 3, 5, 8, 10\text{ TeV}$ ($\mu = 200\text{ GeV}$): unrestricted $\Delta_{\text{BG}}^{\text{UV,joint}} = 382.0, 597.0, 906.5, 1949.6, 4957.7, 7002.2$ ($\min\Delta_{\text{EW}}^{(3)} = 9.62\text{--}592.06$); large-$\lambda \ge 0.50$ yields $456.6, 597.0, 925.7, 3001.6, 5722.7, 9154.4$ (`+15%` to `+54%` worse at $m_{\text{soft}} \ge 5\text{ TeV}$).
   - $Z_5^R$-nMSSM strictly requires $m_S^2(Q_{\text{EW}}) > 0$ (forbidding sequestered BCs) and forces a light singlino $m_{\chi_1^0} \ll m_h/2$ (opening $h \to \chi_1^0\chi_1^0$) across $2\text{--}8\text{ TeV}$.
   - Radiative PQ (MSY) and gravity-safe $Z_{24}^R$ hybrid SPM/CCK generate $\mu = 200\text{ GeV}$ via $v_{\text{PQ}} \sim (0.5\text{--}2.2)\times 10^{11}\text{ GeV}$ with $\mathcal{O}(0.1\text{--}1)$ couplings, $\Delta_{\text{EW}}^{(\text{PQ})} = 3.54\text{--}4.35$, split-stop $\Delta_{\text{EW}}^{(4)} = 10.8, 30.9$ at $2, 3\text{ TeV}$ ($97.8, 270.8$ at $5, 8\text{ TeV}$), and degenerate-stop independent-UV $\min\Delta_{\text{BG}}^{\text{UV}}(M_Z^2) = 1152.4, 1675.9, 2654.7, 5901.4$ at $2, 3, 5, 8\text{ TeV}$.

## Reproduction

Run all four modules offline on a single CPU core (requires Python 3 with `numpy`, `scipy`, `sympy`, `mpmath`):

```bash
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W always run_all.py
```

For a fast (~16 s) standalone check of all SymPy proofs, 1-/2-loop RGE identities, complex-step Coleman–Weinberg tadpoles, archived JSON bounds/constraints, and cross-file numeric consistency:

```bash
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W always verify_bounds.py
```

## Files

- `solution.md`: Complete derivation, tables, convergence/robustness checks, and references.
- `result.json`: Structured claim, verification summary, and caveats.
- `run_all.py`: Master single-core reproduction runner.
- `verify_bounds.py`: Fast (~16 s) standalone verification and cross-file consistency checker.
- `analytical_theorem.py` -> `data/analytical_theorem.json`: SymPy identities, 50-digit `mpmath` Jacobian certification, MSSM decoupling limit, 20,000-trial and 50,000-trial small-$\kappa$ Monte Carlo verifications of Eqs. (1.6)–(1.8) and (1.12a), and 50,000-trial verification of the $Z_5^R$-nMSSM $\xi_S = 0$ bound.
- `rge_2loop.py` -> `data/rge_2loop.json`: Verbatim 29/31-ODE 2-loop NMSSM RGEs, 5 consistency checks, `DOP853` convergence, perturbativity limits, and sequestered radiative benchmarks.
- `global_certification.py` -> `data/global_certification.json`: SM-EFT Higgs spectrum, 3D global vacuum stability certifier, dichotomy curve, sequestered fine-grid scan, global lower envelopes, convergence/robustness sweeps, and 48-point Eq. (1.12a/b) audit.
- `model_comparison.py` -> `data/model_comparison.json`: Head-to-head comparison of $Z_3$-NMSSM, $Z_5^R$-nMSSM, radiative PQ (MSY), and gravity-safe $Z_{24}^R$ hybrid SPM/CCK.
