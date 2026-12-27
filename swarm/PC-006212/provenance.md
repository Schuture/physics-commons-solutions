# Provenance, Literature Search, and Reproducibility Record (PC-006212)

> **Availability note on raw session logs:** The raw AI conversation/tool log from the initial discovery session is not present in this materials archive and is not reconstructed or fabricated here. This file consolidates the verifiable provenance records preserved in the submission materials (`result.json`, `solution.md`, and `analyze_qem.py`) together with the revision checks carried out after review.

## 1. Literature Queries and Opened Prior Sources

The following search queries and source inspections are recorded in `result.json`:

- Web queries:
  - `"2607.25699" "Counterfactual Quantum Sensing"`
  - `"2610.00740" arxiv electron microscopy OR interaction-free OR quantum sensing`
  - `"2201.09183" arxiv "interaction-free" OR "multi-pass" TEM`
  - `"10.1515/mim-2025-0023" "Electron imaging theory for a quantum resonator"`
  - `"10.1103/physreva.99.063809" "conditional reillumination" arxiv`
  - `"Reduced damage in electron microscopy by using interaction-free measurement" pdf OR dspace.mit.edu OR par.nsf.gov`
  - `"Electron imaging theory for a quantum resonator" "Fu-Rong Chen" arxiv OR pdf`
  - `"Fisher information" "inelastic" "interaction-free" "phase" "amplitude" OR "transmittance" multipass electron microscopy 2024 2025 2026`
  - `"quantum Cramér-Rao" "dose" OR "loss event" OR "absorbed" multipass "phase" "loss" "joint estimation" 2025 2026`
  - `"10.1103/PhysRevA.89.023845" "Crowley" "phase and loss" arxiv`
  - `"multiparameter" "loss" "phase" "sequential" OR "multipass" "per absorbed" OR "per dose" 2024 2025 2026 arxiv`
  - `"damage" "transmissivity" "phase" "covariance" "electron microscopy" "interaction-free" 2025 2026`
  - `"joint estimation" "loss" "phase" "single-photon" OR "multipass" OR "sequential" "Fisher information matrix" arxiv 2024 2025 2026`
  - `"simultaneous estimation of transmittance and phase" OR "simultaneous estimation of transmissivity and phase" "absorbed" OR "damage" OR "dose" arxiv`
- arXiv API queries:
  - `all:"interaction-free" AND all:"Fisher information"` (hits: `2610.00740v2`, `2607.25699v1`)
  - `all:"multi-pass" AND all:"phase" AND all:"loss" AND all:"Fisher information"`
  - `all:"absorbed" AND all:"phase" AND all:"transmissivity" AND all:"Fisher"` (hit: `2610.00740v2`)
- Full arXiv LaTeX sources inspected: `2607.25699` (Wildfeuer 2026), `2608.25534` (Wildfeuer 2026b), `2610.00740` (Hance 2026), `2606.14254` (Yu et al. 2026), `2201.09183` (Koppell et al. 2022), `2203.10137` (Koppell & Kasevich 2022/2024), `quant-ph/0102116` (Massar, Mitchison & Pironio 2001), `1901.09702` (Agarwal, Berggren & Goyal 2019), `2504.02893` (Ohno Bezerra et al. 2025; verified zero absorbed-dose/multipass hits), `1206.0043` (Crowley et al. 2014; abstract and outline); `1510.05946` (Kruit et al. 2016; abstract metadata only); `doi:10.1515/mim-2025-0023` (Chen & Van Dyck 2026; publisher returned HTTP 202, listed bibliographically only).

## 2. Derivation Structure and Reproducible Computational Trail

Every symbolic identity, SDP optimization, adversarial test, convergence table, and figure in `solution.md` is reproduced by running a single self-contained script:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 analyze_qem.py
```

The derivation and verification pipeline in `analyze_qem.py` consists of five stages, whose outputs are written to `results_data.json` and `phase_diagram.png`:

1. **Symbolic identities (`run_symbolic_checks`):**
   - Verifies exact single-pass finite-$p$ convex decomposition onto the $p \to 0^+$ Bloch disk $(u-T)^2 + v^2 \le (1-T)^2$.
   - Verifies equivalence of the disk condition to $\sigma_{TT}/\sigma_{\phi\phi} \le 4T(1-T-\rho^2)$ and the exact lower bound $D_{\mathrm{LB}}(\Sigma) = \mathrm{Tr}(\tilde{K})$.
   - Verifies the $m=2$ weak-coupling controlled identity $1 - c_2(s) - R_2(s) = (1-T)^2/(1+s^2)^2$ and the $s \to \infty$ slope expansion $\alpha(s) = 1 - O(s^{-3})$.
   - Verifies $\alpha_2(T) = (3T-1)(1+T)/[T(1+3T)]$, the $m=3, 4$ positivity polynomials $p_3(T)$ and $q_4(T)$, the $m \ge 5$ bound $2/\ln 3 < 2 \le (m+1)/3$, and the pure-$T$/pure-$\phi$ limiting cases.
   - Cross-checks the closed-form single-pass dose ratio $\mu_+(T, \kappa_u, \kappa_v)$ against Clarabel SDP across 20 random correlated covariance matrices (max relative error `2.28e-11`).
2. **Fixed-uniform boundary dominance (`check_alpha_m_dominance`):**
   - Numerically confirms $\alpha_m(T) < \alpha_2(T)$ across 202 values of $T \in [0.334, 0.999]$ and $m \le 10^4$ (max excess `-8.36e-5` at $T = 0.999, m = 3$) and $\max_{m\ge 2} R_m(1/3)/(2/3) = 1$.
3. **Theorem 1 adversarial and measurement-scope checks (`test_theorem_1_adversarial`, `verify_theorem_1_measurement_scope`):**
   - Symbolically verifies unitarity, Cauchy–Riemann identity, orthogonality, and norm identity of the conformal dilation $B_k(\tau, \phi)$ at general $(T_0, \phi_0)$.
   - Symbolically verifies the $m=1$ single-pass coherent joint-readout counterexample for $K_1 = \sqrt{1-T}|e\rangle\langle s|$ (both 3-outcome orthonormal projective basis and 4-outcome rank-1 POVM give $\tilde{G} \to \mathrm{diag}(1, T(1-T))$ and $\mathrm{Tr}(\tilde{G}) \to 1 + T(1-T) > 1$ on $|\Psi_{\mathrm{phys}}\rangle$, vs $\mathrm{diag}(1, 0)$ on the gauge-transformed $|\Psi_{\mathrm{pur}}\rangle$), plus finite-$p$ convergence tables and the optimal coherent qutrit limit $1 - T/2 + \frac{1}{2}\sqrt{T(4-3T)}$.
   - Runs 200 random merged-loss multi-pass/multi-mode trials (max $\mathrm{Tr}(\tilde{G}) = 1.000000000000309$), 20 conditional-exit Kraus trials (max `0.99971`), 100 multi-pass/multi-internal-mode physical-state trials across Classes A–D (max `1.000000000000001` for merged loss, pass-resolved loss with fixed or arbitrary pass-dependent phases, per-pass internal-mode-resolved loss, and block-diagonal $[E_x, \Pi_{\mathrm{env}}] = 0$ POVMs for fixed-phase $K_1^{(k)}$; violations up to `1.02973` on random coherent survival–loss joint POVMs and `7.11592` on cross-pass coherent loss POVMs under pass-dependent phases), 40 adaptive 2-pass intermediate-measurement `(y, loss)` trials (max `1.000000000525656`), and an isolated dark-port ($p_x(\theta_0) = 0$) directional-limit check across 12 directions for rank-1 and rank-2 dark POVMs (max `1.000000222`).
4. **Convergence and protocol comparison tables (`convergence_tables`):**
   - Reproduces Tables 1–6 of `solution.md` (Koppell geometric chain unitary convergence, finite-$\epsilon$ $m=2$ boundary beating, complex-$w$ $m=2$ unitary validation, $\rho = 0$ dose ratios, pure-phase $T \to 1$ scaling, and correlated controlled-only crescent witnesses).
5. **Phase diagram (`make_phase_diagram`):**
   - Generates `phase_diagram.png` across $\rho \in \{0, 0.5, 0.8\}$.

## 3. Revision Summary (Post-Review Changes)

- Narrowed Theorem 1 in `solution.md` (Summary item 1, Theorem 1 statement, Step 3 of the proof, and Section 6) and `result.json` from arbitrary joint electron–environment measurements to exit POVMs on the surviving electron together with merged loss or pass-number-resolved loss (more generally, $[E_x, \Pi_{\mathrm{env}}] = 0$ for fixed-phase $K_1^{(k)}$).
- Added the explicit gauge relation $|\Psi_{\mathrm{pur}}\rangle = (P_{\mathrm{surv}} + e^{i\gamma\phi}\Pi_{\mathrm{env}})|\Psi_{\mathrm{phys}}\rangle$, the $m=1$ coherent joint-readout counterexample ($\mathrm{Tr}(\tilde{G}) \to 1 + T(1-T)$), Table 7, and automated symbolic/numerical verification (including isolated dark-port directional limits) in `analyze_qem.py`.
- Fixed three minor typographical slips in `solution.md` (the bra/ket cross term in Step 2 of Theorem 1, the post-pass-$m$ sample amplitude $c_m(T,\phi) = \epsilon\sqrt{T}e^{i\phi}w_m(T,\phi)$ in Section 4.1, and the sign of $\tilde{g}_{0,\phi}(w)$ in Section 4.2 item 3), removed an unproved multi-particle side remark in Section 6, cleaned reproduction paths, removed the obsolete pre-revision `result.draft.json`, and added this provenance record.
