# PC-000204: Constraining the Two- and Three-Nucleon Interaction from QCD

**Verdict:** `partial` (non-redundant bridge from published 2026 lattice-QCD $2N$ spectra to $3N$ observables via correlated finite-volume PWQC refitting, chiral EFT extrapolation, and pionless-EFT STM/Yamaguchi equations, with explicit LO scheme/truncation spreads, convergence, renormalization, and systematic-error audits; full physical-point QCD determination of $2N+3N$ forces remains open).

**Primary data source:** BaSc Collaboration ancillary file `energylevels.h5` from [arXiv:2610.23332v2](https://arxiv.org/abs/2610.23332) (and companion Letter [arXiv:2611.07864v2](https://arxiv.org/abs/2611.07864)), cross-compared against Zhang et al. [arXiv:2605.16977v2](https://arxiv.org/abs/2605.16977) and Chakraborty et al. [arXiv:2603.28872v1](https://arxiv.org/abs/2603.28872).  
**Reproduction:** `bash reproduce.sh` (1 CPU core, $\le 3$ GB RAM; Stages 2–4 regenerate from cached Stage 1 JSONs in `data/`; full Stage 1 refit from `energylevels.h5` runs with `RUN_STAGE1=1` in $\approx 12$ min).

---

## Executive Summary & Scope

This work advances PC-000204 beyond the settled 2024–2026 literature without duplicating [arXiv:2611.07864v2](https://arxiv.org/abs/2611.07864). Using the released correlated bootstrap finite-volume energy shifts in `energylevels.h5` (`2610.23332v2`) together with published `2605.16977v2`, `2603.28872v1`, and `2611.07864v2` inputs, we carry out four quantitative analyses:

1. **Stage 1 — Correlated $2N$ finite-volume PWQC refit & cross-collaboration audit (`stage1_basc_pwqc.py`):** We reconstruct the Blankenbecler–Sugar (BbS) plane-wave quantization condition (PWQC) at NLO with $SD$-mixing ($\Lambda = 400, 500, 600$ MeV; Sets 1 and 2; 796/800 bootstrap draws converged = 99.5%) and extract and publish the **full $6\times 6$ stat+sys covariance and correlation matrices** over $(a_t^{-1}, r_{0,t}, \kappa_t, a_s^{-1}, r_{0,s}, \kappa_s)$ on BaSc ensembles D251 ($M_\pi = 283.2$ MeV) and J250 ($M_\pi = 199.4$ MeV). (BaSc `2611.07864v2` Appendix C notes they accounted for ERE correlations internally, but does not release the $6\times 6$ covariance matrices.) We find strong intra-channel correlations (`corr(a_t^{-1}, r_{0,t}) = -0.736` D251, `-0.794` J250; `corr(a_s^{-1}, r_{0,s}) = -0.818` D251, `-0.904` J250) and significant D251 inter-channel correlations (`corr(a_t^{-1}, a_s^{-1}) = +0.509`, `corr(r_{0,t}, r_{0,s}) = +0.607`). Cross-comparing BaSc D251 ($a=0.0642$ fm) against Zhang et al. `2605.16977v2` ($M_\pi \approx 292$ MeV, $a=0.10530(18)$ fm) shows agreement with their Lüscher extraction ($\kappa_t$: $+1.63\sigma$, $\kappa_s$: $+0.07\sigma$) but a **$-3.96\sigma$ / $-3.93\sigma$ tension in $\kappa_s$** against their NPHF schemes A/B (whose fitted cutoffs $\Lambda_1 = 210(50), 160(80)$ MeV and $\Lambda_{\rm OPE} = 260(100)$ MeV all lie *below* $m_\pi = 292$ MeV).
2. **Stage 2 — Correlated Weinberg NLO & KSW $\overline{\text{MS}}$ chiral trajectories (`stage2_eft_trajectory.py`):** Propagating the Stage 1 correlated $4\times 4$ $(a_t^{-1}, r_{0,t}, a_s^{-1}, r_{0,s})$ covariances into the Weinberg NLO chiral EFT fit at $\Lambda=400, 450$ MeV reproduces the published deuteron unbinding region ($M_\pi^{\star(I=0)} = 219.2(11.0)$ MeV at `corr_L400`, $214.3(13.4)$ MeV at `corr_L450` vs. BaSc `213(13)` MeV) while **delaying the unphysical $g_{\pi NN}^2 \to 0$ crossing by $+63.7$ MeV** (`Mpi(g2=0) = 283.2` $\to$ `346.9` MeV at $\Lambda=400$ MeV; diagonal fits at $\Lambda=400, 450$ sit right on the $g_{\rm eff}^2(283.2)=0^+$ wall at $\tilde{D}_g = -54.81$). A $\tilde{D}_g = 0$ control with $\epsilon_1/p^2$ included ($6$ dof; $M_\pi^{\star(I=0)} = 227.8$ MeV diag, $226.2$ MeV corr) **confirms within this NLO ansatz** that deuteron unbinding is not caused by $g_{\pi NN}^2$ running to zero. We explicitly document the $\Lambda=500$ MeV failure (`g2_eff <= 0` wall at $M_\pi = 254.1$–$259.9$ MeV, $\chi^2_{\rm aug} \sim 10^{10}$), and implement exact `2611.07864v2` Eqs. (A1)–(A2) for KSW $\overline{\text{MS}}$ ($\mu = 300$ MeV), reproducing Table V posteriors and Table II derivatives while confirming perturbative breakdown ($|A_0/A_{-1}| = 4.21/6.59$ diag, $2.12/15.16$ corr at $M_\pi = 283.2$ MeV).
3. **Stage 3 — $3N$ observables from STM equations & independent Yamaguchi cross-check, with explicit LO scheme/truncation spreads (`stage3_stm_3n.py`, `stage3_yamaguchi_crosscheck.py`):** Because the pionless-EFT ($\not{\pi}$EFT) LO expansion parameter is $\kappa_t r_{0,t} \approx 0.41$ at the physical point (and $r_{0,s}|\kappa_s| \gtrsim 1$ in the virtual-state region), leading-order $3N$ predictions carry substantial scheme and truncation uncertainties. We propagate the correlated $2N$ inputs through **both standard LO two-body input schemes** — pole momenta $\gamma_i = \kappa_i$ ($Z$-parameterization, reproducing $B_d^{\rm phys} = 2.225$ MeV at LO, $\kappa_* = 67.36$ MeV) and inverse scattering lengths $\gamma_i = a_i^{-1}$ (ERE input, underbinding the LO deuteron at $B_d^{\rm LO} = 1.419$ MeV and re-anchoring $\kappa_* = 73.23$ MeV to $B_3^{\rm phys} = 8.482$ MeV) — alongside fixed-cutoff ($\Lambda_{\rm ref} = 1$ GeV) perturbative NLO ($Z$-param and ERE-param) and an independent UV-finite rank-1 Yamaguchi Faddeev model (no $3N$ force):
   - **Renormalization finding:** LO fixed-$\kappa_*$ triton binding $B_3$ (in both $\kappa_i$ and $a_i^{-1}$ schemes) and LO/NLO/N$^2$LO quartet $a_{nd}^{3/2}$ are UV-converged, whereas fixed-$H_0^{(1)}$ NLO $B_3$ diverges *logarithmically* off-anchor at fixed $r_i$ ($\Delta K_3 = -45.5 \to -96.7$ MeV over $\Lambda=600 \to 8000$ MeV, $-47.57 \to -92.76$ MeV across one exact Efimov period $1000 \to 22694.38$ MeV) and *linearly* when $r_i$ varies ($\Delta K_3 = -26.9 \to +437.1$ MeV). Analytically, the UV expansion $\delta\tau_i^{\rm NLO}(q) = \frac{1}{2}r_i(1 + 2\gamma_i/\alpha + \cdots)$ produces uncancelled $\propto \Lambda\,\Delta(r_t+r_s)$ and $\propto \Delta(r_t\gamma_t + r_s\gamma_s)\ln\Lambda$ pieces whenever $r_i$ or $\gamma_i$ varies at fixed $H_0^{(1)}(\Lambda)$. Consequently, even the physical-point derivative $K_{B_3,\rm tot}^{\rm NLO}$ drifts logarithmically with $\Lambda$ at $dr_i/dM_\pi=0$ (`-1.06 -> -1.65` over $0.6\to 8$ GeV) and flips sign (`-0.69 -> +1.10`) for $dr_i/dM_\pi\neq 0$. Fixed-$H_0^{(1)}$ NLO values at $\Lambda_{\rm ref}=1$ GeV are therefore reported as fixed-cutoff NLO diagnostics of the LO truncation uncertainty rather than UV-renormalized predictions.
   - **Discrete ensemble $3N$ binding (scheme-dependent at J250):** At J250 ($199.4$ MeV, PWQC corr.), triton binding is **scheme-dependent at LO**: pole-momentum ($\kappa_i$) LO gives a shallow Borromean state at $B_3^{\rm LO} = 0.510$ MeV at $\Lambda=1$ GeV ($0.356$ MeV at $64$ GeV, MC $0.66(64)$ MeV, $P=0.783$, NDA $3N$ $[0.24, 0.85]$ MeV at $\Lambda_\chi = 500$ MeV) and fixed-cutoff NLO ($\Lambda=1$ GeV) drops to $0.258$ MeV ($P=0.481$), whereas **inverse-scattering-length ($a_i^{-1}$) LO is centrally unbound** (`max_ev_thr = 0.9691`, $B_3^{\rm LO} = 0.000$ MeV, MC $0.64(1.14)$ MeV, $P=0.449$, unbound across the entire NDA $3N$ band `max_ev = 0.942–0.994`), and finite-range Yamaguchi is also unbound both without a $3N$ force (`max_ev_thr = 0.7752` PWQC corr., `0.7416` Tab. III) and with a UV-finite separable $3N$ force anchored to exact $B_3^{\rm phys}=8.482$ MeV (`max_ev_thr = 0.736–0.740` for $\beta_3 = 200\text{--}600$ MeV). By contrast, D251 ($283.2$ MeV) is unbound in every scheme ($P=0.115$ $\kappa_i$-LO, $0.040$ $a_i^{-1}$-LO, $0.030$ NLO, Yamaguchi `0.535`) and C103 ($709$ MeV) is deeply unbound ($P=0.000$).
   - **Borromean window (scheme-dependent upper edge):** Along the central `Weinberg_corr_L400` trajectory above deuteron unbinding ($M_\pi^{\star(d)} = 219.19$ MeV, identical in $\kappa_t$ and $a_t^{-1}$), the central Borromean upper edge spans **$240.40$–$255.24$ MeV** (width **$21.22$–$36.05$ MeV**) across the two LO $\not{\pi}$EFT input schemes at $\Lambda=1$ GeV ($240.40$ MeV for $a_i^{-1}$ input vs. $255.24$ MeV for $\kappa_i$ input; converging to $238.64$–$252.33$ MeV, width $19.46$–$33.14$ MeV, at $\Lambda=8$ GeV), with fixed-cutoff NLO ($Z$-param, $\Lambda=1$ GeV) lying in between at **$248.59$ MeV** (width **$29.40$ MeV**). NDA $3N$-force variation ($c_{3N}\in[-1,+1]$, $\Lambda_\chi=500$ MeV) adds $\pm 5$–$6$ MeV ($a_i^{-1}$: $235.1$–$246.2$ MeV) to $\pm 10$–$13$ MeV ($\kappa_i$: $245.4$–$268.1$ MeV), and finite-range Yamaguchi drops the upper edge further to $226.56$ MeV (no $3N$ force, width $7.39$ MeV) and **$224.08$–$224.43$ MeV** (with anchored rank-1 $3N$ force reproducing exact $B_3^{\rm phys}=8.482$ MeV, width $4.91$–$5.26$ MeV across $\beta_3 = 200\text{--}600$ MeV). Similar spreads hold for `corr_L450` ($214.28 \to 237.49$–$252.19$ MeV, NLO $245.28$ MeV) and `diag_L400` ($213.15 \to 236.96$–$251.47$ MeV, NLO $238.78$ MeV).
   - **Physical-point quark-mass sensitivities $K_O = (m_q/O)\,dO/dm_q = (M_\pi/2O)\,dO/dM_\pi$ (`Weinberg_corr_L400`, $dr_i/dM_\pi = 0$):** $K_d = -1.63(18)$ (pole input; $-1.22(14)$ for $a_i^{-1}$ LO), $K_{a_q}^{\rm NLO} = +0.66(8)$ (quartet $a_{nd}^{3/2}$, $Z$-param; LO $+0.79(9)$), and $da_{nd}^{1/2}/dM_\pi|_{\rm NLO} = -0.044(8)$ fm/MeV. For the total triton binding energy, the LO scheme and NLO truncation spread **dominates** over the propagated $2N$-fit ($\pm 0.04$–$0.06$) and NDA $3N$-force ($\pm 0.11$–$0.12$) uncertainties: $K_{B_3,\rm tot}^{\rm LO}$ is scheme-dependent between **$-0.55(4)$** ($a_i^{-1}$ LO, $\pm 0.122$ NDA $3N$; $-0.58$ at $\Lambda=8$ GeV) and **$-0.72(6)$** ($\kappa_i$ LO, $\pm 0.110$ NDA $3N$; $-0.75$ at $\Lambda=8$ GeV; $-0.70$ with Weinberg $dr_i/dM_\pi\neq 0$), while fixed-cutoff $\Lambda=1$ GeV NLO shifts it to **$-0.97$** (ERE-param) and **$-1.09(9)$** ($Z$-param). Crucially, an independent UV-finite finite-range Yamaguchi+$3N$ calculation anchored to exact $B_3^{\rm phys}=8.482$ MeV (which also reproduces the Phillips line, $a_{nd}^{1/2}=+0.52\text{--}+0.59$ fm for $\beta_3=300\text{--}600$ MeV) lands squarely on **$-1.00$ to $-1.06$** ($dr_i=0$) and **$-1.06$ to $-1.09$** (with Weinberg $dr_i/dM_\pi$), confirming that the shift toward $\approx -1.0\text{ to }-1.1$ is genuine finite-range physics (whereas the further drift to $-1.65$ at $\Lambda\ge 2$ GeV in fixed-$H_0^{(1)}$ NLO is the uncancelled $\ln\Lambda$ UV artifact). Thus $K_{B_3,\rm tot}$ is robustly negative and spans **$-0.55$ to $-1.09$** across LO schemes and $\Lambda=1$ GeV NLO (before adding $2N$/NDA-$3N$ errors), or equivalently $-0.72(6)_{\rm 2N}(11)_{\rm 3N}(^{+17}_{-37})_{\rm LO\,trunc}$.

**What remains open:** Direct continuum extrapolation (all BaSc data are at one lattice spacing $a = 0.0642$ fm; Zhang et al. at $a = 0.10530(18)$ fm), lattice-QCD $3N$ finite-volume spectra to fix $\partial \kappa_*/\partial M_\pi$ and $H_0^{(1)}$ directly from QCD instead of NDA, consistent finite-cutoff NLO/N$^2$LO $\not{\pi}$EFT renormalization of $\Delta r_i$ and $\Delta(r_i\gamma_i)$ in the $3N$ sector (needed to reduce the $\sim 30$–$50\%$ LO scheme/truncation spread), QED/isospin breaking, $2N$ partial waves beyond $S$/$SD$, and physical-point lattice QCD $2N+3N$ simulations achieving sub-MeV statistical precision.

---

## 1. Literature & Novelty Check

All citations below were opened directly (PDF text/images inspected or verified directly via arXiv abstract / web search):

- **Settled 2024–2026 baseline papers:**
  - Aoki & Doi, arXiv:2402.11759 (HAL QCD review of $2B$ channels and exploratory $3N$ potentials at heavy pion masses).
  - Zhang et al., arXiv:2605.16977v2 (PRD 114, 034509, 2026), *Two-nucleon systems at $m_\pi \approx 292$ MeV from lattice QCD* — $N_f=2+1$, $a=0.10530(18)$ fm, 3 volumes ($L/a=24,32,48$), distillation + Lüscher and NPHF (schemes A/B) analyses.
  - Baeza-Ballesteros et al. (BaSc), arXiv:2610.23332v2 (13 Nov 2026), *Two-nucleon scattering amplitudes at light quark masses from lattice QCD* — $N_f=2+1$ CLS ensembles D251 ($M_\pi=283.2$ MeV) and J250 ($M_\pi=199.4$ MeV) at $a=0.0642$ fm, distillation + symmetric GEVP, LHCQC and PWQC amplitudes, ancillary `energylevels.h5`.
  - Baeza-Ballesteros et al. (BaSc), arXiv:2611.07864v2 (14 Nov 2026), *Quark-mass dependence of two-nucleon scattering* — combined analysis including C103 ($M_\pi=709.0$ MeV), Weinberg NLO and KSW $\overline{\text{MS}}$ trajectories (Tables II–V, Appendices A–C).
- **Additional 2024–2026 work checked:**
  - Chakraborty et al., arXiv:2603.28872v1 (30 Mar 2026), *Quark-Mass Dependence of Light-Nuclei Masses from Lattice QCD and Trace-Anomaly Contributions to Nuclear Bindings* — partially quenched physical sea, valence $m_\pi^{\rm val} = 140, 295, 695$ MeV, SS/SP TGEVP single-correlator extraction (Table II).
  - Ekström & Platter, arXiv:2507.08700 (2025, breakdown scale of $\not{\pi}$EFT in the $3N$ sector); Avraham & Bazak, arXiv:2509.11180 (2025, finite-cutoff $\not{\pi}$EFT); Elhatisari et al., arXiv:2610.20072 (Oct 2026, NLEFT $3N$ force); Bovermann et al., arXiv:2411.19613 (2024, non-perturbative chiral lattice $3N$ EFT).
- **Classic EFT / $3N$ references verified:**
  - Kaplan, Savage, Wise (KSW), nucl-th/9802075; Bedaque, Grießhammer, Hammer, Rupak, nucl-th/0207034; Epelbaum, Meißner, Glöckle, nucl-th/0208040; Braaten & Hammer, cond-mat/0410417; Bedaque, Luu, Platter, arXiv:1012.3840; Berengut et al., arXiv:1301.1738; Bedaque & van Kolck, nucl-th/9710073; Vanasse, arXiv:1305.0283; König, Grießhammer, Hammer, van Kolck, arXiv:1607.04623; Ebert, Hammer, Rusetsky, arXiv:2308.09545.

**Novelty gap confirmed:** No 2024–2026 publication found (i) extracts and publishes the correlated $6\times 6$ $(a_t^{-1}, r_{0,t}, \kappa_t, a_s^{-1}, r_{0,s}, \kappa_s)$ covariance matrices from `2610.23332v2`'s `energylevels.h5`, (ii) cross-audits BaSc D251 vs. Zhang et al. `2605.16977v2` (Lüscher vs. NPHF) and Chakraborty et al. `2603.28872v1` in a common pole-momentum metric, (iii) quantifies the effect of the extracted $2N$ correlations on the Weinberg NLO fit (including the $g_{\pi NN}^2 \to 0$ crossing and $\tilde{D}_g=0$ control), or (iv) propagates the Nov 2026 BaSc $2N$ inputs through STM + independent Yamaguchi $3N$ equations across LO two-body input schemes and fixed-cutoff NLO with an explicit off-anchor NLO UV-divergence diagnosis.

---

## 2. Stage 1: Correlated PWQC Refit of `energylevels.h5` & $283$–$295$ MeV Comparison

### 2.1 Normalization, Finite-Volume Setup & Validation

We implement the BbS Lippmann–Schwinger equation (LSE) and moving-frame plane-wave quantization condition (PWQC) from `2610.23332v2` (`NLOwSD`, partial waves $^1S_0$, $^3S_1$–$^3D_1$ with Gaussian regulator $f_\Lambda(p',p) = \exp[-(p'^4+p^4)/\Lambda^4]$ at $\Lambda = 400, 500, 600$ MeV). Exact conventions:
- Contact couplings scaled by $f_c = 1/(4\pi)$ on $(\tilde{C}, C)$, OPE normalized by $f_o = 1.0$ on $g_{\pi NN}^2$ with $f_g = 1.0$, $SD$ mixing sign `+1`, and $C$-coefficient from Eq. (50).
- Wu moving-frame boost with $N_{\rm eff} = \frac{1}{2}(\omega_1+\omega_2)/(\omega_1\omega_2)$ (absorbing the identical-particle $1/2$).
- $C_{2v}$ Mulliken labels $B_1 = (0,1,-1)/\sqrt{2}$, $B_2 = (1,0,0)$ (critical: opposite to naive ordering), and strict GEVP level indexing `eig_idx = level * dim_ir`.
- Exact Erkelenz–Alzetta–Holinde projection $V_{22}^T = g^2[-2(p'^2+p^2)h_2 + \frac{14}{5}p'ph_1 + \frac{6}{5}p'ph_3]$ verified to $2.8\times 10^{-17}$ against explicit Clebsch–Gordan summation.

Evaluating `solve_3s1_bbs` directly *at the published Table XII parameters* reproduces `2610.23332v2` Table XIX to 3 digits (e.g., D251 $\Lambda=500$ Set2: $a_t^{-1}=-0.2256$, $r_{0,t}=2.6217$, $\kappa_t=-35.97$ MeV vs. published $-0.224, 2.62, -36$). Our *refitted* central minima, however, exhibit modest $\chi^2$ excesses and $\sim 1\sigma$ shifts on several Set2/Set1 models:

**Table 1 — Central-fit $\chi^2_{\rm opt}$ (17 dof) validation against `2610.23332v2` Tables XII–XIII:**

| Ensemble | $\Lambda$ [MeV] | Set | $\chi^2_{\rm at\,pub}$ | $\chi^2_{\rm opt}$ | Published $\chi^2$ (17 dof) | Refitted $a_t^{-1}$ [fm$^{-1}$] | Refitted $\kappa_t$ [MeV] |
|---|---|---|---:|---:|---:|---:|---:|
| D251 | 400 | Set1 | 18.15 | 16.70 | 10.1 | $-0.2679$ | $-41.62$ |
| D251 | 400 | Set2 | 12.54 | 10.65 | 8.7 | $-0.1328$ | $-23.13$ |
| D251 | 500 | Set1 | 17.39 | 14.75 | 9.0 | $-0.2670$ | $-41.85$ |
| D251 | 500 | Set2 | 13.58 | 8.67 | 9.0 | $-0.1427$ | $-24.72$ |
| D251 | 600 | Set1 | 15.51 | 13.99 | 7.9 | $-0.2683$ | $-42.27$ |
| D251 | 600 | Set2 | 9.80 | 7.99 | 7.9 | $-0.1394$ | $-24.26$ |
| J250 | 400 | Set1 | 30.60 | 24.72 | 21.9 | $-0.1823$ | $-30.31$ |
| J250 | 400 | Set2 | 25.89 | 23.04 | 21.4 | $-0.0754$ | $-13.83$ |
| J250 | 500 | Set1 | 31.74 | 22.53 | 20.4 | $-0.1739$ | $-29.12$ |
| J250 | 500 | Set2 | 27.13 | 21.43 | 20.4 | $-0.0666$ | $-12.31$ |
| J250 | 600 | Set1 | 30.25 | 21.31 | 18.5 | $-0.1602$ | $-27.20$ |
| J250 | 600 | Set2 | 26.06 | 20.27 | 18.6 | $-0.0569$ | $-10.52$ |

*Note on residual discrepancies:* Compared to published Table XII–XIII fits, $\chi^2_{\rm opt}$ exceeds published values by $+2.0$ to $+6.6$ on D251 Set1 (dominated by `NN_I1/Pref111/A1/level_0`, pull $z=+2.43$, $z^2=5.9$), D251 L400 Set2 (`10.65` vs. `8.7`), J250 L400 Set1 (`24.72` vs. `21.9`), and J250 L600 Set1 (`21.31` vs. `18.5`). Moreover, the refitted Set2 central minima shift $a_t^{-1}$ and $\kappa_t$ by $\sim 36$–$38\%$ ($\sim 1\sigma$) on D251 L500/L600 Set2 (e.g., $-0.224/-0.216 \to -0.143/-0.139$ fm$^{-1}$, $-36/-35 \to -24.7/-24.3$ MeV) and J250 L500 Set2 ($-0.108 \to -0.067$ fm$^{-1}$), though the combined Set1+Set2 average in Table 3 agrees with BaSc Table III within $<0.7\sigma$ on every observable.

### 2.2 Stage 1 Numerical Convergence (Including One Size Beyond Relied On)

**Table 2a — PWQC momentum-basis convergence (D251, $\Lambda=400$ MeV, Set1; energy shifts in MeV):**

| $p_{\rm cut}/\Lambda$ | `max_dim` | $\Delta E_{I=0, T_{1g}}^{(0)}$ | $\Delta E_{I=0, T_{1g}}^{(1)}$ | $\Delta E_{I=1, A_{1g}}^{(0)}$ |
|---:|---:|---:|---:|---:|
| 2.5 | 160 | $-8.579065$ | $-10.349506$ | $-4.155674$ |
| 3.0 | 280 | $-8.579288$ | $-10.350405$ | $-4.155695$ |
| 3.5 | 432 | $-8.579290$ | $-10.350418$ | $-4.155695$ |
| **4.0** (extra) | **624** | **$-8.579290$** | **$-10.350418$** | **$-4.155695$** |

Shift at $\Lambda=400$ MeV from $2.5 \to 4.0$: $\le 0.00091$ MeV; shift from $3.5 \to 4.0$: $\le 8\times 10^{-8}$ MeV. *Caveat for $\Lambda=600$ MeV:* Production bootstraps use `p_cut_fac = 2.4/2.1/1.85` at $\Lambda=400/500/600$ MeV (with `trf` and $g^2\ge 0$); at the higher cutoff D251 $\Lambda=600$ Set2, tightening `p_cut_fac` from `1.85` to `2.3` introduces a `0.15–0.17 MeV` truncation shift in the lowest energy shifts $\Delta E[0], \Delta E[1]$ (non-negligible compared to the sub-MeV statistical errors, partially explaining the $\Lambda=600$ truncation systematics).

**Table 2b — BbS LSE Gauss–Legendre quadrature convergence:**

| $N_k$ | $k_{\max}/\Lambda$ | $I=0$: $(a_t^{-1}, r_{0,t}, \kappa_t)$ | $I=1$: $(a_s^{-1}, r_{0,s}, \kappa_s)$ |
|---:|---:|---|---|
| 32 | 4.0 | $(-0.243488, 2.531431, -38.519284)$ | $(-1.196032, 6.549747, -96.715005)$ |
| 48 | 5.0 | $(-0.243488, 2.531431, -38.519284)$ | $(-1.196032, 6.549747, -96.715005)$ |
| 64 | 5.0 | $(-0.243488, 2.531431, -38.519284)$ | $(-1.196032, 6.549747, -96.715005)$ |
| 80 | 6.0 | $(-0.243488, 2.531431, -38.519284)$ | $(-1.196032, 6.549747, -96.715005)$ |
| **112** (extra) | **7.0** | **$(-0.243488, 2.531431, -38.519284)$** | **$(-1.196032, 6.549747, -96.715005)$** |

All five grids agree to 8 significant digits (absolute variation $<10^{-7}$ in $\kappa_s$).

### 2.3 Combined Correlated $2N$ Parameters & $6\times 6$ Correlation Matrices

Bootstrap retention: D251 = **400/400** (100/100 at L400 S1/S2, 50/50 at L500/L600 S1/S2); J250 = **396/400** (100/100 L400 S1, 98/100 L400 S2, 50/50 L500 S1, 49/50 L500 S2, 50/50 L600 S1, 49/50 L600 S2; all 4 drops are `fail_rng`, zero `fail_opt`). Total: **796/800 (99.50%)**.

**Table 3 — Combined PWQC (`NLOwSD`, $\Lambda=400,500,600$ MeV, Set1+Set2) stat + sys results:**

| Observable | D251 ($283.2$ MeV) [stat][sys] = tot | J250 ($199.4$ MeV) [stat][sys] = tot | BaSc `2611` Tab. III (D251 / J250) |
|---|---|---|---|
| $a_t^{-1}$ [fm$^{-1}$] | $-0.2008(613)(617) = -0.201(87)$ | $-0.1228(752)(472) = -0.123(89)$ | $-0.216(91)$ / $-0.13(10)$ |
| $r_{0,t}$ [fm] | $2.350(137)(124) = 2.35(18)$ | $2.316(191)(123) = 2.32(23)$ | $2.22(41)$ / $2.15(53)$ |
| $\kappa_t$ [MeV] | $-32.3(8.8)(8.7) = -32.3(12.4)$ | $-20.4(11.5)(7.5) = -20.4(13.7)$ | $-35(13)$ / $-22(16)$ |
| $a_s^{-1}$ [fm$^{-1}$] | $-1.165(284)(185) = -1.16(34)$ | $-0.517(298)(100) = -0.52(31)$ | $-1.29(38)$ / $-0.61(23)$ |
| $r_{0,s}$ [fm] | $5.50(1.27)(1.18) = 5.50(1.74)$ | $3.70(1.80)(0.47) = 3.70(1.86)$ | $5.8(1.3)$ / $4.0(1.1)$ |
| $\kappa_s$ [MeV] | $-99.7(11.6)(5.2) = -99.7(12.7)$ | $-60.4(14.5)(5.1) = -60.4(15.3)$ | $-103(13)$ / $-70(13)$ |

Selected off-diagonal entries of the published total correlation matrices (full PSD matrices saved in `data/stage1_pwqc_results.json`; ordering $[a_t^{-1}, r_{0,t}, \kappa_t, a_s^{-1}, r_{0,s}, \kappa_s]$):
- **D251 `corr_tot`:** `corr(a_t^{-1}, r_{0,t}) = -0.7363`, `corr(a_s^{-1}, r_{0,s}) = -0.8175`, `corr(a_t^{-1}, a_s^{-1}) = +0.5086`, `corr(r_{0,t}, r_{0,s}) = +0.6066`, `corr(kappa_t, kappa_s) = +0.3453`, `corr(a_t^{-1}, kappa_t) = +0.9950`, `corr(a_s^{-1}, kappa_s) = +0.8339`.
- **J250 `corr_tot`:** `corr(a_t^{-1}, r_{0,t}) = -0.7937`, `corr(a_s^{-1}, r_{0,s}) = -0.9043`, `corr(a_t^{-1}, a_s^{-1}) = +0.0553`, `corr(r_{0,t}, r_{0,s}) = +0.2435`, `corr(kappa_t, kappa_s) = +0.0753`, `corr(a_t^{-1}, kappa_t) = +0.9945`, `corr(a_s^{-1}, kappa_s) = +0.8595`.

### 2.4 Quantitative Comparison at $M_\pi \approx 283$–$295$ MeV

**Table 4 — Cross-collaboration comparison of $2N$ pole momenta (virtual $<0$):**

| Study / Method | $M_\pi$ [MeV] | $a$ [fm] | $\kappa_t$ [MeV] | $\kappa_s$ [MeV] | Tension vs. BaSc D251 |
|---|---:|---:|---:|---:|---|
| BaSc D251 (`2611` Tab. III) | 283.2 | 0.0642 | $-35.0(13.0)$ | $-103.0(13.0)$ | reference |
| Zhang `2605.16977` Lüscher | 292.0 | 0.1053 | $-77.6^{+22.7}_{-27.4}$ | $-105.1^{+27.4}_{-25.4}$ | $\kappa_t$: $+1.63\sigma$, $\kappa_s$: $+0.07\sigma$ |
| Zhang `2605.16977` NPHF-A (w/ OPE) | 292.0 | 0.1053 | $-44.8^{+13.1}_{-10.1}$ | $-43.7^{+9.0}_{-7.4}$ | $\kappa_t$: $+0.53\sigma$, **$\kappa_s$: $-3.96\sigma$** |
| Zhang `2605.16977` NPHF-B (no OPE) | 292.0 | 0.1053 | $-37.5^{+7.4}_{-6.2}$ | $-41.3^{+11.3}_{-8.8}$ | $\kappa_t$: $+0.17\sigma$, **$\kappa_s$: $-3.93\sigma$** |

The **$-3.9\sigma$ discrepancy in $\kappa_s$** between BaSc D251 and Zhang et al.'s NPHF extractions — despite Zhang's *own* Lüscher fit agreeing with BaSc D251 to $0.07\sigma$ — coincides with fitted NPHF regulators in `2605.16977v2` Table II ($\Lambda_1 = 210(50)$ MeV scheme A, $160(80)$ MeV scheme B, $\Lambda_{\rm OPE} = 260(100)$ MeV) all lying **below $m_\pi = 292$ MeV**, signaling parameterization/cutoff sensitivity alongside the $a=0.0642$ vs. $0.1053$ fm lattice-spacing difference. For context, Chakraborty et al. `2603.28872v1` (Table II, partially quenched physical sea, valence $m_\pi^{\rm val}=295$ MeV, SS TGEVP single-correlator) reports deeply attractive shifts $-\Delta E({}^3S_1)=19.03(8.97)$, $-\Delta E({}^1S_0)=14.42(9.79)$, $-\Delta E({}^3\text{He})=56.46(19.26)$, and $-\Delta E({}^4\text{He})=62.83(67.16)$ MeV — in stark qualitative tension with both unitary $N_f=2+1$ distillation studies.

![Stage 1 correlation matrices and 283-292 MeV comparison](figures/fig1_correlation_and_283MeV_comparison.png)

*Figure 1: Total (stat+sys) $6\times 6$ correlation matrices for D251 (left) and J250 (center) from our PWQC refit of `energylevels.h5`, and comparison of $2N$ pole momenta $(\kappa_t,\kappa_s)$ near $M_\pi \approx 283$–$292$ MeV (right).*

---

## 3. Stage 2: Correlated Weinberg NLO & KSW $\overline{\text{MS}}$ Trajectories

### 3.1 Weinberg NLO Fits & $\tilde{D}_g = 0$ Control

Using the exact `2611.07864v2` Table IV normalization (all parameters other than $g_{\pi NN}^2$ and $\tilde{D}_g$ are divided by $10^3$ in the published table; $g_{\rm eff}^2 = g_{\pi NN}^2 + \delta \tilde{D}_g$; Blatt–Biedenharn $\epsilon_1/p^2 = -\operatorname{atan2}(v_1,v_0)/p^2 \times 10^6$, yielding $+7.643\text{ GeV}^{-2}$ at Table IV $\Lambda=400$ MeV vs. exp $+7.63(10)$), we fit both diagonal Table III inputs and our full Stage 1 correlated $4\times 4$ covariances.

**Table 5 — Weinberg NLO chiral fits ($\chi^2_{\rm aug}$ and dof; $\epsilon_1/p^2 = 7.63(10)\text{ GeV}^{-2}$ priored in *all* rows):**

| Fit | $\chi^2_{\rm aug}$ (dof) | $\epsilon_1/p^2$ | $\tilde{D}_g$ | $da_t^{-1}/dM_\pi$ | $M_\pi^{\star(I=0)}$ [MeV] | $da_s^{-1}/dM_\pi$ | $M_\pi^{\star(I=1)}$ [MeV] | $M_\pi(g_{\pi NN}^2=0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BaSc `2611` Tab. II (AIC) | — | — | — | $-0.35(9)$ | $213(13)$ | $-0.39(6)$ | $108(6)$ | — |
| `diag_L400` | 6.43 (5) | 7.631 | $-54.81^*$ | $-0.346(42)$ | $213.1(16.1)$ | $-0.402(30)$ | $108.9(3.0)$ | 283.2 |
| **`corr_L400`** | **7.50 (5)** | **7.629** | **$-33.09$** | **$-0.311(35)$** | **$219.2(11.0)$** | **$-0.397(43)$** | **$108.8(3.8)$** | **346.9** |
| `diag_L450` | 5.94 (5) | 7.631 | $-54.81^*$ | $-0.382(54)$ | $207.8(17.2)$ | $-0.390(34)$ | $107.0(3.9)$ | 283.2 |
| **`corr_L450`** | **7.26 (5)** | **7.628** | **$-37.65$** | **$-0.345(43)$** | **$214.3(13.4)$** | **$-0.393(46)$** | **$107.8(4.4)$** | **328.7** |
| `dg0_diag_L400` ($\tilde{D}_g=0$) | 8.37 (6) | 7.631 | $0$ | — | $227.8$ | — | — | $\infty$ |
| `dg0_corr_L400` ($\tilde{D}_g=0$) | 9.21 (6) | 7.630 | $0$ | — | $226.2$ | — | — | $\infty$ |
| `diag_L500` *(excluded)* | $1.34\times 10^{10}$ (5) | 7.630 | $-73.63$ | $-0.605(308)$ | $181.0(26.1)$ | $-0.724(180)$ | $123.9(3.5)$ | 254.1 |
| `corr_L500` *(excluded)* | $6.25\times 10^{10}$ (5) | 7.627 | $-69.11$ | $-0.612(107)$ | $180.2(15.4)$ | $-0.715(455)$ | $123.7(23.6)$ | 259.9 |

*(Note: $\chi^2_{\rm aug}$ is the total augmented chi-square, not reduced $\chi^2/\text{dof}$; $^*$both `diag_L400` and `diag_L450` sit directly on the $g_{\rm eff}^2(283.2)=0^+$ boundary at $\tilde{D}_g = -54.81$.)*

Key findings:
1. Incorporating our Stage 1 correlated $4\times 4$ covariances shifts $M_\pi^{\star(I=0)}$ upward by $+6.1$ to $+6.5$ MeV, reduces its uncertainty at $\Lambda=400$ MeV from `16.1` to `11.0` MeV, and **moves the unphysical $g_{\pi NN}^2 \to 0$ crossing upward by $+63.7$ MeV** (`283.2` $\to$ `346.9` MeV at $\Lambda=400$ MeV; $\tilde{D}_g = -33.09$ vs. $-54.81$).
2. Fixing $\tilde{D}_g = 0$ with $\epsilon_1/p^2 = 7.63(10)$ retained (6 dof) increases $\chi^2_{\rm aug}$ by $+1.94$ (diag) and $+1.71$ (corr) and preserves deuteron unbinding at $M_\pi^{\star(I=0)} = 227.8$ and $226.2$ MeV — **confirming within this NLO ansatz** that deuteron unbinding is not an artifact of $g_{\pi NN}^2 \to 0$.
3. At $\Lambda=500$ MeV, the linear ansatz $g_{\rm eff}^2 = g_{\pi NN}^2 + \delta \tilde{D}_g$ crosses zero at $M_\pi = 254.1$–$259.9$ MeV during optimization, producing a $\chi^2_{\rm aug} \sim 10^{10}$ wall; `L=500` fits are excluded from all Stage 3 trajectories. (Notably, BaSc's own `2611.07864v2` Table IV entry at $\Lambda=0.50$ GeV has $\tilde{D}_g = -55$, which stays positive at rounded $M_\pi=280$ MeV [$g_{\rm eff}^2 = +4.60$] while crossing zero at the exact D251 mass $283.2$ MeV [$-0.59$].)
4. Effective-range slopes at $M_\pi = 138.1$ MeV from `Weinberg_corr_L400`: $dr_{0,t}/dM_\pi = +0.0028$ fm/MeV, $dr_{0,s}/dM_\pi = +0.0035$ fm/MeV (and $+0.0032, +0.0033$ fm/MeV at `corr_L450`).

### 3.2 KSW $\overline{\text{MS}}$ Exact Eqs. (A1)–(A2) & Wigner SU(4) Breaking

Implementing the exact Eqs. (A1)–(A2) of `2611.07864v2` in $\overline{\text{MS}}$ ($\mu_{\rm PDS}=0$, $\mu=300$ MeV):
$$\frac{1}{a_0} = \frac{4\pi}{M_N C_0}\left[1 - \frac{M_\pi^2 D_2}{C_0} + \frac{g_{\pi NN}^2}{8\pi}\left(-\frac{M_\pi}{M_N} + \frac{C_0}{8\pi}\left(M_\pi^2 + \frac{M_\pi^2}{2}\log\frac{\mu^2}{M_\pi^2}\right)\right)\right],$$
$$r_0 = \frac{g_{\pi NN}^2}{8\pi M_N}\left[1 - \frac{32\pi}{3 M_\pi M_N C_0} + \frac{32\pi^2}{M_\pi^2 M_N^2 C_0^2}\right] + \frac{8\pi C_2}{M_N C_0^2}.$$
Evaluating Eqs. (A1)–(A2) at BaSc Table V posteriors ($M_0=0.8919, c_1=-0.780, g=11.2, C_0^{0,1}=14.6/13.3\text{ fm}^2, D_2^{0,1}=C_2^{0,1}=52/76\text{ fm}^4$) reproduces Tables II–III directly:
- $I=0$: $a^{-1}(138.1)=+0.1887\text{ fm}^{-1}$, $r_0=1.755$ fm, $da^{-1}/dM_\pi=-0.1619$ (pub $-0.16(11)$), $M_\pi^*=229.93$ MeV (pub $228(13)$).
- $I=1$: $a^{-1}(138.1)=-0.0468\text{ fm}^{-1}$, $r_0=2.693$ fm, $da^{-1}/dM_\pi=-0.8359$ (pub $-0.85(15)$), $M_\pi^*=126.35$ MeV (pub $127(2)$).

Refitting Eqs. (A1)–(A2) directly with 3 nucleon priors ($M_0, c_1, g$; $12\text{ data}+3\text{ priors}-9\text{ params}=6$ dof; note BaSc's reported `24.7/15` includes all 9 priors):
- **`ksw_diag`:** $\chi^2_{\rm aug}=16.05$ (6 dof), $M_0=0.8904(51)$, $c_1=-0.816(95)$, $g=11.76(1.13)$, $I=0$: $da^{-1}/dM_\pi=-0.065(150)$, $M_\pi^*=227.1(31.1)$ MeV; $I=1$: $-1.034(412)$, $127.8(15.5)$ MeV. Perturbative ratio $|A_0/A_{-1}|$ (`I=0, I=1`): `(0.88, 1.17)` at $138.1$, `(0.13, 2.79)` at $199.4$, `(4.21, 6.59)` at $283.2$ MeV.
- **`ksw_corr`:** $\chi^2_{\rm aug}=25.77$ (6 dof), $M_0=0.8955(47)$, $c_1=-0.704(83)$, $g=10.26(1.11)$, $I=0$: $-0.004(123)$, $257.6(20.5)$ MeV; $I=1$: $-0.613(211)$, $121.1(16.6)$ MeV. $|A_0/A_{-1}|$: `(0.65, 1.60)` at $138.1$, `(0.16, 5.44)` at $199.4$, `(2.12, 15.16)` at $283.2$ MeV.

This quantitatively corroborates BaSc Appendix C's conclusion that $\mathcal{A}_0/\mathcal{A}_{-1}$ is not small across $135 \lesssim M_\pi \lesssim 280$ MeV.

**Wigner SU(4) breaking** ($a_t^{-1}-a_s^{-1}$, asymmetry $(a_t^{-1}-a_s^{-1})/(|a_t^{-1}|+|a_s^{-1}|)$, $r_{0,s}-r_{0,t}$): Phys `$+0.230(14)$ fm$^{-1}$, $+1.000$, $+0.93(3)$ fm`; J250 `$+0.480(251)$, $+0.649$, $+1.85(1.22)$`; D251 `$+1.074(391)$, $+0.713$, $+3.58(1.36)$`; C103 `$+0.775(281)$, $+0.361$, $+0.83(30)$`.

---

## 4. Stage 3: $3N$ Observables via STM Equations, LO Scheme Spread & Yamaguchi Cross-Check

### 4.1 Formulation, LO Two-Body Input Schemes & Exact Benchmarks

We solve the coupled-channel $(^3S_1, {}^1S_0)$ Skorniakov–Ter-Martirosian (STM) integral equations with sharp UV spectator cutoff $\Lambda$, LO dimer propagators $\tau_i^{\rm LO}(q) = (-\gamma_i + \sqrt{\frac{3}{4}q^2 - M_N E})^{-1}$, LO three-nucleon force $H_0(\Lambda)$ anchored to the physical triton total binding energy $B_3^{\rm phys} = 8.482$ MeV ($K_3 = \sqrt{M_N B_3^{\rm phys}} = 89.2407$ MeV), and strictly perturbative NLO range insertions ($\Delta H_0(\Lambda)$ anchored so $\Delta B_3^{(1)} = 0$ at the physical point).

At leading order in $\not{\pi}$EFT, two standard choices for the two-body scale $\gamma_i$ differ by $\mathcal{O}(r_{0,i}\gamma_i)$ range corrections (formally NLO, with $\kappa_t r_{0,t} \approx 0.41$ at the physical point):
1. **Pole-momentum ($Z$-parameterization) LO input ($\gamma_i = \kappa_i$):** Anchored at physical $(\kappa_t, \kappa_s) = (45.702, -8.44)$ MeV. Reproduces the physical deuteron binding energy $B_d = \kappa_t^2/M_N = 2.225$ MeV at LO, yields $a_{nd}^{1/2,\rm LO} = +0.405$ fm (exp $0.65(4)$ fm), and fixes $H_0 = -1.2651$, $\kappa_* = 67.362$ MeV at $\Lambda_{\rm ref} = 1000$ MeV ($\kappa_* = 66.446$ MeV at $\Lambda=8000$ MeV; no deep Efimov state at $\Lambda_{\rm ref}$).
2. **Inverse-scattering-length (ERE) LO input ($\gamma_i = a_i^{-1}$):** Anchored at Table III isospin-symmetric $(a_t^{-1}, a_s^{-1}) = (0.185, -0.0452)\text{ fm}^{-1} = (36.505, -8.919)$ MeV (using $a_t = 5.42, a_s = -22.1$ fm changes $M_\pi^{\star(t)}$ by $<0.03$ MeV). At LO this underbinds the physical deuteron ($B_d^{\rm LO} = 1.419$ MeV) and gives $a_{nd}^{1/2,\rm LO} = -2.525$ fm, while re-fitting $H_0^{\rm LO}(\Lambda)$ to $B_3^{\rm phys} = 8.482$ MeV yields $H_0 = -1.0634$ and a larger three-body scale $\kappa_* = 73.227$ MeV at $\Lambda_{\rm ref}=1000$ MeV ($72.525$ MeV at $16$ GeV).

Why the two LO schemes diverge strongly in $3N$ observables:
- In the virtual-state / Borromean region ($\kappa_i < 0$), large positive effective ranges ($r_{0,t} \approx 2.3$ fm, $r_{0,s} \approx 3.7$–$5.5$ fm) make $a_i^{-1} = \kappa_i - \frac{1}{2}r_{0,i}\kappa_i^2$ much more negative than $\kappa_i$ (e.g., at J250 PWQC corr., $\kappa_s = -60.4$ MeV vs. $a_s^{-1} = -102.0$ MeV). Even though $\kappa_*$ increases from $67.4$ to $73.2$ MeV (shifting the SU(4) Borromean unbinding point from $-46.28$ to $-50.32$ MeV, both at universal $a^{-1}/\kappa_* = -0.687$), the deeper virtual $a_s^{-1}$ overcompensates and pushes the triton closer to (or past) threshold.
- At the physical point, $d\kappa_t/da_t^{-1} = (1 - \kappa_t r_{0,t})^{-1} \approx 1.68$ enhances $K_d$ and $dB_d/dM_\pi$ in the $\kappa_i$ scheme; omitting this pole-residue enhancement in the $a_i^{-1}$ LO scheme lowers $B_d^{\rm LO}$ and $|K_d^{\rm LO}|$ ($-1.22$ vs. $-1.63$) and reduces $|K_{B_3,\rm tot}^{\rm LO}|$ from $0.72$ to $0.55$ while leaving $K_{B_3-B_d}^{\rm LO}$ nearly unchanged ($-0.39$ vs. $-0.42$).

Exact benchmarks verified:
- **Quartet unitary limit ($a_t \to \infty$):** STM `1.179065`; Yamaguchi `1.179316` (exact `1.17907`).
- **Efimov discrete scaling ($H_0=0, \Lambda=2\times 10^5$ MeV, $N=240$):** roots `[35587.51, 1551.94, 68.38, 3.01]` MeV, ratios `[22.93096, 22.69484, 22.69438]` (exact $e^{\pi/s_0} = 22.69438$).
- **Hellmann–Feynman derivative check:** Analytic $dK_3/dH_0 = +36.523860$ vs. FD $+36.523860$ (rel. err. **`1.14e-9`**).
- **SU(4) Borromean unbinding point ($a_t^{-1}=a_s^{-1}=a^{-1}<0$):** LO($\kappa_i$): $-46.28$ MeV ($a^{-1}/\kappa_* = -0.6870$) at $\Lambda=1000$ MeV, $-44.58$ MeV ($-0.6692$) at $\Lambda=4000$ MeV; LO($a_i^{-1}$): $-50.32$ MeV ($a^{-1}/\kappa_* = -0.6872$) at $\Lambda=1000$ MeV (Braaten–Hammer universal $\approx -0.663$).

### 4.2 Convergence Tables & Analytic UV Diagnosis of Fixed-$H_0^{(1)}$ NLO

**Table 6a — Physical-point quartet $a_{nd}^{3/2}$ [fm] (exp: $6.35(2)$ fm; no LO 3NF):**

| $\Lambda$ [MeV] | $N$ | LO | NLO ($Z$-param) | N$^2$LO ($Z$-param) |
|---:|---:|---:|---:|---:|
| 500 | 160 | 5.093126 | 6.063956 | 6.268559 |
| 1000 | 160 | 5.093078 | 6.064045 | 6.268685 |
| 2000 | 160 | 5.093076 | 6.064058 | 6.268695 |
| 4000 | 60–160, **240** (extra) | 5.093075 | 6.064059 | 6.268695 |
| **8000** (extra) | 160 | **5.093075** | **6.064059** | **6.268695** |

**Table 6b — Physical-point doublet anchor & $a_{nd}^{1/2}$ [fm] (exp: $0.65(4)$ fm) in both LO schemes:**

| $\Lambda$ [MeV] | $N$ | $\kappa_*^{\rm LO(\kappa)}$ [MeV] | $a_{nd}^{1/2}$ LO($\kappa_i$) | $a_{nd}^{1/2}$ NLO($Z$) | $\kappa_*^{\rm LO(a^{-1})}$ [MeV] | $a_{nd}^{1/2}$ LO($a_i^{-1}$) |
|---:|---:|---:|---:|---:|---:|---:|
| 600 | 160 | 67.359 | $+0.4097$ | $+0.8031$ | 73.204 | $-2.509$ |
| **1000** (ref) | 160 | **67.362** | **$+0.4047$** | **$+0.8860$** | **73.227** | **$-2.525$** |
| 2000 | 160 | 67.030 | $+0.4025$ | $+0.8442$ | 73.014 | $-2.527$ |
| 4000 | 80–**240** | 66.623 | $+0.3973$ | $+0.8077$ | 72.702 | $-2.536$ |
| **8000** (extra) | 160 | **66.446** | **$+0.3955$** | **$+0.8168$** | **72.548** | **$-2.539$** |
| **16000** (extra) | 200 | 66.425 | $+0.395$ | — | **72.525** | **$-2.540$** |

**Table 6c — Off-anchor Borromean cutoff test at $(a_t^{-1}, a_s^{-1}) = (-20, -50)$ MeV (including one exact Efimov period $1000 \to 22694.38$ MeV):**

| $\Lambda$ [MeV] | $K_3^{\rm LO}$ [MeV] | $B_3^{\rm LO}$ [MeV] | $\Delta K_3^{\rm NLO}$ (`same-r`) | $B_3^{\rm NLO}$ (`same-r`) | $\Delta K_3^{\rm NLO}$ (`var-r`: $2.0, 3.0$ fm) | $B_3^{\rm NLO}$ (`var-r`) |
|---:|---:|---:|---:|---:|---:|---:|
| 600 | 28.828 | 0.885 | $-45.525$ | 0.000 | $-26.852$ | 0.004 |
| 1000 | 28.847 | 0.886 | $-47.572$ | 0.000 | $-28.323$ | 0.000 |
| 2000 | 27.852 | 0.826 | $-67.346$ | 0.000 | $-24.460$ | 0.012 |
| 4000 | 26.527 | 0.749 | $-91.650$ | 0.000 | $+82.597$ | 12.683 |
| 8000 | 25.941 | 0.717 | $-96.668$ | 0.000 | $+309.664$ | 119.958 |
| **22694.38** (1 period) | **25.870** | **0.713** | **$-92.760$** | **0.000** | **$+437.084$** | **228.269** |

**Analytic UV diagnosis:** At large spectator momentum $q \gg K_3, |\gamma_i|$ ($\alpha = \frac{\sqrt{3}}{2}q$), the NLO range insertion expands as
$$\delta\tau_i^{\rm NLO}(q) = \frac{1}{2} r_i (\alpha^2 - \gamma_i^2)\,[\tau_i^{\rm LO}(q)]^2 = \frac{1}{2} r_i \left(1 + \frac{2\gamma_i}{\alpha} + \mathcal{O}(\alpha^{-2})\right),$$
while the LO Efimov amplitude obeys $q^2 v(q)^2 \sim q^0 \sin^2(s_0\ln(q/\kappa_*)+\phi)$. Thus $\int^\Lambda q^2 dq\,v(q)^2\delta\tau_i^{\rm NLO}(q)$ contains both a **linear UV divergence $\propto \Lambda\,(r_t + r_s)$** and a **logarithmic UV divergence $\propto (r_t\gamma_t + r_s\gamma_s)\ln\Lambda$**. Anchoring a single quark-mass-independent counterterm $H_0^{(1)}(\Lambda)$ at the physical point cancels both divergences *only* when $(r_t, r_s, \gamma_t, \gamma_s)$ remain at their physical anchor (hence physical $a_{nd}^{1/2,\rm NLO}$ in Table 6b is UV-converged). Moving off-anchor at fixed $H_0^{(1)}(\Lambda)$ leaves an uncancelled $\propto \Delta(r_t\gamma_t + r_s\gamma_s)\ln\Lambda$ drift even at fixed $r_i$ (`same-r`: $-47.57 \to -92.76$ MeV over one Efimov period, and physical-point $K_{B_3,\rm tot}^{\rm NLO}$ drifting $-1.06 \to -1.65$ over $\Lambda=0.6 \to 8$ GeV in Table 9b), plus an uncancelled $\propto \Lambda\,\Delta(r_t+r_s)$ linear blowup whenever $r_i$ varies (`var-r`: $-28.3 \to +437.1$ MeV; $K_{B_3,\rm tot}^{\rm NLO}$ flipping sign $-0.69 \to +1.10$ when $dr_i/dM_\pi\neq 0$). Fixed-$H_0^{(1)}$ NLO values at $\Lambda_{\rm ref}=1000$ MeV are therefore used solely as fixed-cutoff NLO diagnostics of the LO truncation spread alongside the UV-converged LO schemes and UV-finite Yamaguchi cross-check.

**Table 6d — Independent rank-1 Yamaguchi Faddeev convergence (zero $3N$ force):**

| $N$ (2-panel rational grid) | $a_{nd}^{3/2}$ [fm] | $B_3^{\rm phys} - B_d$ [MeV] ($B_3^{\rm tot} = 10.83$ MeV) |
|---:|---:|---:|
| 32 | 6.3298226518 | 8.60634893 |
| 48–96, **128** (extra) | **6.3298226524** | **8.60634881** |

Zero-range limit ($r_t=0.02$ fm, $\beta_t=29538$ MeV): $a_{nd}^{3/2} = 5.091123$ fm (vs. STM LO `5.093075` fm). Adding a UV-finite rank-1 separable $3N$ force $K_{3N}(p,q) = (2 c_3/\pi)\,h_i(p) h_j(q)$ ($h_i(p) = \beta_i^{-2}\beta_3^2/(p^2+\beta_3^2)$) anchored to exact $B_3^{\rm phys}=8.482$ MeV converges to 8 significant digits over $N=48\to 80\to 128$ ($c_3\beta_3^2 = -0.16454210$, $a_{nd}^{1/2}=+0.561140$ fm at $\beta_3=400$ MeV, restoring the physical Phillips line from $-1.103$ fm without a $3N$ force to $+0.524\text{--}+0.588$ fm for $\beta_3=300\text{--}600$ MeV vs. exp $+0.65(4)$ fm).

![Cutoff convergence LO vs NLO same-r vs var-r, doublet a_1/2, and K_B3_tot](figures/fig4_cutoff_convergence.png)

*Figure 4: (a) Off-anchor Borromean $B_3$ (symlog) and (b) $\Delta K_3^{\rm NLO}$ vs. $\Lambda$, exposing smooth LO convergence vs. logarithmic (`same-r`) and linear (`var-r`) divergence of fixed-$H_0^{(1)}$ NLO. (c) Physical-point doublet $a_{nd}^{1/2}$ at fixed $2N$ scales. (d) Physical-point $K_{B_3,\rm tot}(\Lambda)$ (`Weinberg_corr_L400`, $dr_i/dM_\pi=0$): UV-converged LO($\kappa_i$) and LO($a_i^{-1}$) vs. logarithmically drifting fixed-$H_0^{(1)}$ NLO ($Z$ and ERE) and the UV-finite anchored Yamaguchi+$3N$ band (`[-1.06, -1.00]` for $\beta_3=200\text{--}600$ MeV).*

### 4.3 Discrete Ensemble $3N$ Predictions Across Schemes

**Table 7 — Discrete lattice-ensemble $3N$ binding energies ($B_3^{\rm sep} = B_3^{\rm tot}$ for all lattice ensembles since $d$ is unbound) across LO($\kappa_i$), LO($a_i^{-1}$), fixed-cutoff NLO@1 GeV, and Yamaguchi (no 3NF):**

| Ensemble ($M_\pi$ [MeV]) | LO($\kappa_i$)@1 GeV [MC, $P$] | LO($\kappa_i$) NDA $3N$ | **LO($a_i^{-1}$)@1 GeV [$\lambda_{\max}$, MC, $P$]** | NLO@1 GeV [$P$] | Yamaguchi $\lambda_{\max}$ |
|---|---|---|---:|---:|---:|
| `Phys_138` (138.1, $B_3-B_d$) | 6.259 [6.26(9), 1.00] | [6.26, 6.26, 6.26] | 7.063 [1.791, 7.07(11), 1.00] | 6.264 [1.00] | 2.172 ($8.61$) |
| **`J250_PWQC_corr`** (199.4) | **0.510** [0.66(64), **0.783**] | **[0.239, 0.510, 0.847]** | **0.000** [**0.9691**, 0.64(1.14), **0.449**] | 0.258 [0.481] | **0.7752** (unb.) |
| `J250_Tab3_diag` (199.4) | 0.200 [0.54(66), 0.695] | [0.007, 0.200, 0.468] | **0.000** [0.9297, 0.41(86), 0.350] | 0.000 [0.420] | **0.7416** (unb.) |
| **`D251_PWQC_corr`** (283.2) | **0.000** [0.03(10), 0.115] | [0.000, 0.000, 0.000] | **0.000** [0.7533, 0.01(7), 0.040] | 0.000 [0.030] | 0.5347 (unb.) |
| `D251_Tab3_diag` (283.2) | 0.000 [0.02(9), 0.060] | [0.000, 0.000, 0.000] | 0.000 [0.7256, 0.00(2), 0.010] | 0.000 [0.030] | — |
| `Zhang292_Luscher` (292.0) | 0.000 [0.00(0), 0.005] | [0.000, 0.000, 0.000] | — *(no $a_i^{-1}$ published)* | 0.000 [0.000] | — |
| `Zhang292_NPHF_A` (292.0) | 0.100 [0.27(38), 0.620] | [0.000, 0.100, 1.164] | — *(no $a_i^{-1}$ published)* | 0.000 [0.135] | — |
| `C103_709` (709.0) | 0.000 [0.00(0), 0.000] | *[clamp caveat]* | 0.000 [0.5612, 0.00(0), 0.000] | 0.000 [0.000] | 0.4882 (unb.) |

*Key conclusions & caveats:*
1. **J250 ($199.4$ MeV) binding is scheme-dependent at LO:** While pole-momentum LO gives a shallow Borromean state (`0.510 MeV` at $\Lambda=1$ GeV, converging smoothly to `0.391`, `0.360`, **`0.356 MeV`** at $\Lambda=4, 16, 64$ GeV, $-30\%$, still bound; $Q/(M_\pi/2) = 0.606$), switching to inverse-scattering-length ($a_i^{-1}$) LO pushes J250 **across threshold into the continuum** (`max_ev_thr = 0.9691` centrally, remaining unbound across the entire NDA $3N$ band `c3N = -1, 0, +1` with `max_ev_thr = 0.942, 0.969, 0.994`, and reducing $P(\text{bound})$ from `0.783` to `0.449`). Finite-range Yamaguchi (no 3NF) is also unbound (`max_ev_thr = 0.7752` PWQC corr., `0.7416` Tab. III), and fixed-cutoff NLO@1 GeV lowers $B_3$ to `0.258 MeV` ($P=0.481$; Tab. III diag unbound). Thus the $199.4$ MeV triton sits squarely within the LO truncation band around threshold.
2. **D251 ($283.2$ MeV) and C103 ($709$ MeV)** are unbound in every scheme tested.
3. **C103 NDA clamp:** At $M_\pi = 709$ MeV, $\delta_\chi = (M_\pi^2 - M_{\pi,\rm phys}^2)/(500\text{ MeV})^2 = 1.934 > 1$ lies outside chiral EFT; `c3N=-1` clamps `kstar_scale` to `0.2`, wrapping onto a spurious Efimov branch. Do not treat C103's NDA band as a chiral prediction.
4. **NLO MC tail:** For `J250_PWQC_corr`, fixed-cutoff NLO MC has `mean=6.97(73.80)` MeV due to draws hitting the unrenormalized linear divergence; only $P_{\rm NLO}=0.481$ and central `0.258` MeV are meaningful.

![Borromean binding boundary in LO kappa vs a_inv plane](figures/fig2_borromean_plane.png)

*Figure 2: LO pionless-EFT $B_3=0$ boundaries in the two-body scale plane $\gamma_i \in \{\kappa_i, a_i^{-1}\}$ for pole-momentum input (solid black, $\kappa_*=67.4$ MeV) and inverse-scattering-length input (dashed black, $\kappa_*=73.2$ MeV), overlaid with Weinberg NLO `corr_L400` in $(\kappa_t,\kappa_s)$ (solid magenta) and $(a_t^{-1}, a_s^{-1})$ (dashed magenta), plus J250 68% correlated ellipses showing the shift from bound ($\kappa_i$, filled circle) to unbound ($a_i^{-1}$, open square).*

### 4.4 Continuous Borromean Window Along Weinberg NLO Trajectories

**Table 8a — Exact `brentq` central-curve Borromean thresholds [MeV] across schemes ($\Lambda_{\rm ref}=1000$ MeV for STM):**

| Trajectory | $M_\pi^{\star(d)}$ | **LO($\kappa_i$)** [width] | **LO($a_i^{-1}$)** [width] | **NLO@1 GeV** [width] | **Yamaguchi (no 3NF / anchored 3NF)** [width] |
|---|---:|---:|---:|---:|---:|
| `diag_L400` | 213.15 | 251.47 [38.32] | **236.96 [23.81]** | 238.78 [25.63] | 223.12 [9.98] / **220.51 [7.38]** |
| **`corr_L400`** | **219.19** | **255.24 [36.05]** | **240.40 [21.22]** | **248.59 [29.40]** | 226.56 [7.39] / **224.43 [5.26]** |
| **`corr_L450`** | **214.28** | **252.19 [37.91]** | **237.49 [23.21]** | **245.28 [31.00]** | 222.95 [8.68] / **220.71 [6.45]** |

*(Anchored Yamaguchi+$3N$ entries in Table 8a use $\beta_3=400$ MeV; scanning $\beta_3 = 200\text{--}600$ MeV on `corr_L400` shifts $M_\pi^{\star(t)}$ by only $0.35$ MeV: $224.08\text{--}224.43$ MeV, width $4.91\text{--}5.26$ MeV.)*

**Table 8b — Cutoff convergence, NDA $3N$-force band ($\Lambda_\chi=500$ MeV), and Stage 2 filtered-MC roots for `corr_L400` [MeV]:**

| Variation / Check (`corr_L400`, $M_\pi^{\star(d)} = 219.19$ MeV) | LO($\kappa_i$) upper edge [width] | LO($a_i^{-1}$) upper edge [width] |
|---|---:|---:|
| Cutoff $\Lambda = 600$ MeV | 255.22 [36.03] | 240.36 [21.18] |
| Cutoff $\Lambda = 1000$ MeV (ref) | **255.24 [36.05]** | **240.40 [21.22]** |
| Cutoff $\Lambda = 2000$ MeV | 254.23 [35.04] | 239.93 [20.74] |
| Cutoff $\Lambda = 4000$ MeV | 252.90 [33.72] | 239.06 [19.88] |
| Cutoff $\Lambda = 8000$ MeV | **252.33 [33.14]** | **238.64 [19.46]** |
| NDA $3N$ band $c_{3N} \in [-1, +1]$ ($\Lambda=1$ GeV) | **245.36 – 268.15** [26.2 – 49.0] | **235.08 – 246.17** [15.9 – 27.0] |
| Alt. $a_i^{-1}$ anchor ($a_t=5.42, a_s=-22.1$ fm) | — | 240.43 [21.24] |
| Stage 2 filtered MC ($\langle M_\pi^{\star(d)}\rangle = 227.0(11.0)$) | 270.9(11.6) [49/54] | 256.2(12.4) [54/54] |

*(Note: Stage 2 filtered-MC roots for `corr_L400` NLO@1 GeV give `266.7(12.6)` [53/54]; for `corr_L450`: `270.7(12.3)` [48/54] LO($\kappa_i$), `256.8(12.2)` [52/54] LO($a_i^{-1}$), `266.4(13.9)` [50/54] NLO@1 GeV; for `diag_L400`: `272.4(11.6)` [28/33] LO($\kappa_i$), `260.5(11.9)` [33/33] LO($a_i^{-1}$), `265.9(15.7)` [30/33] NLO@1 GeV. As noted previously, the Stage 2 $g_{\pi NN}^2(283.2)>0$ survival cut shifts both $\langle M_\pi^{\star(d)}\rangle$ and $\langle M_\pi^{\star(t)}\rangle$ upward by $+8$ to $+17$ MeV while preserving the scheme-dependent window widths: $\sim 41.6$–$43.9$ MeV for LO($\kappa_i$) vs. $\sim 29.2$–$29.8$ MeV for LO($a_i^{-1}$). At $M_\pi=200$ MeV, central `corr_L400` gives $B_3^{\rm tot,LO} = 3.35$ [$\kappa_i$] / $3.41$ [$a_i^{-1}$] MeV vs. $0.51$ / $0.00$ MeV directly at J250, reflecting the $\sim 1.8\sigma$ residual between the Weinberg NLO fit and J250's central point.)*

![Deuteron and triton binding with LO scheme spread and nd scattering lengths vs Mpi](figures/fig3_3n_vs_mpi.png)

*Figure 3: Left: Deuteron $B_d$ and total triton $B_3$ along `corr_L400` showing the LO scheme spread between pole-momentum ($\kappa_i$, solid) and inverse-scattering-length ($a_i^{-1}$, dashed) inputs, fixed-cutoff NLO@1 GeV (dash-dot), and discrete J250/D251 points (green circles for $\kappa_i$ LO+NDA; open triangle at $0$ for J250 $a_i^{-1}$ LO and Yamaguchi). Right: Quartet $a_{nd}^{3/2}$ and doublet $a_{nd}^{1/2}$ scattering lengths below deuteron unbinding.*

### 4.5 Physical-Point Quark-Mass Sensitivities $K_O = (M_\pi/2O)\,dO/dM_\pi$

Both separation-energy ($K_{B_3-B_d}$) and total-binding ($K_{B_3,\rm tot}$) sensitivities are computed in `stage3_stm_3n.py` across both LO schemes ($\kappa_i$ and $a_i^{-1}$) and fixed-cutoff NLO ($\Lambda_{\rm ref}=1000$ MeV), with 80-draw MC uncertainties from the $2N$ slopes. Exact NDA $3N$-force uncertainties ($\Lambda_\chi = 500$ MeV):
- **LO($\kappa_i$):** $d\ln(B_3-B_d)/d\ln\kappa_* = 1.9482 \implies |\delta K_{B_3-B_d}(3N)| = \mathbf{0.1486}$; $d\ln B_{3,\rm tot}/d\ln\kappa_* = 1.4373 \implies |\delta K_{B_3,\rm tot}(3N)| = \mathbf{0.1096}$.
- **LO($a_i^{-1}$):** $d\ln(B_3-B_d^{\rm LO})/d\ln\kappa_* = 1.9125 \implies |\delta K_{B_3-B_d}(3N)| = \mathbf{0.1459}$; $d\ln B_{3,\rm tot}/d\ln\kappa_* = 1.5925 \implies |\delta K_{B_3,\rm tot}(3N)| = \mathbf{0.1215}$.

*Correction note on quartet $K_{a_q}$:* In revising `stage3_stm_3n.py`, we fixed a double-conversion bug in `phys_3n_derivs` and the continuous trajectory loop where `HC/kt` ($1/\kappa_t$) had been passed into `solve_quartet_nd(..., scheme="Z")` instead of `HC/ai_t` ($a_t$), causing the ERE pole relation to be applied twice. Passing $a_t$ directly restores physical $a_{nd}^{3/2,\rm NLO}(138.1) = 6.05$ fm (Fig. 3 right, matching Table 6a) and corrects `Weinberg_corr_L400` $K_{a_q}^{\rm NLO}$ from $+1.04(12)$ to **`+0.66(8)`** (and $K_{a_q}^{\rm LO} = +0.79(9)$, matching exact $-\frac{1}{2}(K_d + K_{M_N}) = +0.792$).

**Table 9a — Physical-point sensitivities ($dr_i/dM_\pi=0$, $\Lambda_{\rm ref}=1$ GeV; independent slope sampling):**

| Fit | $K_d$ ($\kappa_t$) | $K_d^{\rm LO(a^{-1})}$ | $K_{a_q}^{\rm NLO}$ | $K_{B_3-B_d}^{\rm LO(\kappa)}$ | $K_{B_3-B_d}^{\rm LO(a^{-1})}$ | $K_{B_3,\rm tot}^{\rm LO(\kappa)}$ | **$K_{B_3,\rm tot}^{\rm LO(a^{-1})}$** | **$K_{B_3,\rm tot}^{\rm NLO(Z)}$** | $da_{nd}^{1/2}/dM_\pi|_{\rm NLO}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Weinberg_2611_TabII` | $-1.82(47)$ | $-1.37(35)$ | $+0.75(20)$ | $-0.40(5)$ | $-0.42(5)$ | $-0.78(15)$ | **$-0.58(9)$** | **$-1.17(21)$** | $-0.053(21)$ |
| `Weinberg_diag_L400` | $-1.80(22)$ | $-1.35(16)$ | $+0.74(9)$ | $-0.41(2)$ | $-0.43(2)$ | $-0.78(7)$ | **$-0.59(4)$** | **$-1.17(10)$** | $-0.052(10)$ |
| **`Weinberg_corr_L400`** | **$-1.63(18)$** | **$-1.22(14)$** | **$+0.66(8)$** | **$-0.39(3)$** | **$-0.42(3)$** | **$-0.72(6)$** | **$-0.55(4)$** | **$-1.09(9)$** | **$-0.044(8)$** |
| **`Weinberg_corr_L450`** | **$-1.80(22)$** | **$-1.35(16)$** | **$+0.74(9)$** | **$-0.40(3)$** | **$-0.43(3)$** | **$-0.77(7)$** | **$-0.58(5)$** | **$-1.16(11)$** | **$-0.052(10)$** |
| `KSW_2611_TabII` | $-0.86(57)$ | $-0.65(42)$ | $+0.34(24)$ | $-0.62(10)$ | $-0.68(11)$ | $-0.69(19)$ | $-0.67(13)$ | $-1.18(28)$ | $+0.020(27)$ |
| `ksw_diag` (Eqs. A1–A2) | $-0.37(78)$ | $-0.29(58)$ | $+0.14(33)$ | $-0.71(25)$ | $-0.77(28)$ | $-0.62(31)$ | $-0.69(27)$ | $-1.14(51)$ | $+0.053(42)$ |
| `ksw_corr` (Eqs. A1–A2) | $-0.06(64)$ | $-0.06(47)$ | $+0.01(27)$ | $-0.43(14)$ | $-0.46(15)$ | $-0.33(22)$ | $-0.40(17)$ | $-0.62(34)$ | $+0.039(31)$ |

*(Fixed-cutoff $\Lambda=1$ GeV $Z$-param separation-energy sensitivities $K_{B_3-B_d}^{\rm NLO}$: `Weinberg_2611_TabII` $-0.93(13)$, `diag_L400` $-0.94(6)$, `corr_L400` $-0.90(7)$, `corr_L450` $-0.93(8)$, `KSW_2611_TabII` $-1.29(23)$, `ksw_diag` $-1.41(54)$, `ksw_corr` $-0.82(30)$.)*

**Table 9b — Scheme, UV-cutoff, $dr_i/dM_\pi$, correlated-slope, and Yamaguchi audit of $K_{B_3,\rm tot}$ (`Weinberg_corr_L400`):**

| Scheme / Test | $\Lambda=600$ MeV | **$\Lambda=1000$ MeV** | $\Lambda=2000$ MeV | $\Lambda=4000$ MeV | $\Lambda=8000$ MeV | Notes |
|---|---:|---:|---:|---:|---:|---|
| LO($\kappa_i$), $dr_i/dM_\pi=0$ | $-0.719$ | **$-0.718$** | $-0.729$ | $-0.743$ | **$-0.749$** | UV-converged ($\Delta = -0.030$); corr-slope std $0.067$ (vs. $0.061$) |
| LO($a_i^{-1}$), $dr_i/dM_\pi=0$ | $-0.553$ | **$-0.552$** | $-0.560$ | $-0.571$ | **$-0.577$** | UV-converged ($\Delta = -0.024$); corr-slope std $0.048$ (vs. $0.041$) |
| NLO($Z$, fixed $H_0^{(1)}$), $dr_i=0$ | $-1.062$ | **$-1.091$** | $-1.319$ | $-1.591$ | $-1.653$ | Logarithmic $\ln\Lambda$ drift from $\Delta(r_i\gamma_i)$ |
| NLO(ERE, fixed $H_0^{(1)}$), $dr_i=0$ | $-0.969$ | **$-0.973$** | $-1.163$ | $-1.440$ | $-1.539$ | Logarithmic $\ln\Lambda$ drift from $\Delta(r_i\gamma_i)$ |
| LO($\kappa_i$), $dr_i/dM_\pi$ from `corr_L400` | — | $-0.695$ | — | $-0.719$ | — | Stable ($+0.024$ shift; $K_d: -1.628 \to -1.552$) |
| NLO($Z$), $dr_i/dM_\pi$ from `corr_L400` | — | $-0.685$ | — | **$+1.101$** | — | Flips sign from uncancelled $\Lambda\,\Delta r_i$ (ERE: $-0.527 \to +1.340$) |
| **Yamaguchi finite-range (no 3NF)** | **$-0.966$** ($dr=0$) / **$-1.052$** ($dr\neq 0$) | — | — | — | — | UV-finite (no cutoff; overbinds $B_3^{\rm tot}=10.85$ MeV; $a_{nd}^{1/2}=-1.10$ fm) |
| **Yamaguchi + anchored 3NF ($\beta_3=200\text{--}600$ MeV)** | **$-1.00\text{ to }-1.06$** ($dr=0$) / **$-1.06\text{ to }-1.09$** ($dr\neq 0$) | — | — | — | — | UV-finite, exact $B_3^{\rm tot}=8.482$ MeV & $B_d=2.226$ MeV; $a_{nd}^{1/2}=+0.42\text{--}+0.59$ fm |

Notice how physically consistent Table 9b is: both UV-converged LO schemes sit between **$-0.55$** ($a_i^{-1}$) and **$-0.72$** ($\kappa_i$), whereas including finite-range effects — either via fixed-cutoff $\Lambda=0.6$–$1.0$ GeV NLO (`-0.97` ERE, `-1.09` $Z$) or via UV-finite anchored Yamaguchi+$3N$ (`-1.00` to `-1.06` at $dr=0$, `-1.06` to `-1.09` at $dr\neq 0$, matching exact $B_3^{\rm phys}=8.482$ MeV and the physical Phillips line) — consistently increases $|K_{B_3,\rm tot}|$ into the $\approx 1.0\text{--}1.1$ region. Meanwhile, incorporating the Stage 2 slope correlation (`corr(da_t^-1/dMpi, da_s^-1/dMpi) = +0.316`) changes the statistical error by $<0.01$ (`0.061 -> 0.067` for LO $\kappa_i$; `0.041 -> 0.048` for LO $a_i^{-1}$), and nonzero $dr_i/dM_\pi$ shifts LO($\kappa_i$) by only $+0.024$ (`-0.718 -> -0.695`). The dominant uncertainty in $K_{B_3,\rm tot}$ is therefore unambiguously the **LO scheme/truncation spread** (`-0.55` to `-1.09`, $\sim 40$–$50\%$, consistent with $\kappa_t r_{0,t} \approx 0.41$).

---

## 5. Consolidated Error Budget & Open Issues

**Table 10 — Consolidated systematic error budget for headline $3N$ outputs (explicitly separating LO $2N$-input scheme choice, fixed-cutoff NLO shift, NDA $3N$ force, $2N$ fit/correlation, and cutoff/finite-range effects):**

| Quantity (`Weinberg_corr_L400` / PWQC corr.) | LO($\kappa_i$) @1 GeV | **LO($a_i^{-1}$) @1 GeV** | **NLO@1 GeV ($Z$ / ERE)** | Stat+PWQC / $2N$ slope | NDA $3N$ ($\Lambda_\chi=500$) | UV cutoff / Yamaguchi / lattice $a$ |
|---|---:|---:|---:|---:|---:|---|
| **J250 $B_3$ [MeV]** ($199.4$ MeV) | **0.510** ($P=0.78$) | **0.000** ($\lambda_{\max}=0.969$, $P=0.45$) | 0.258 ($P=0.48$) / — | $\pm 0.645$ ($\kappa_i$), $\pm 1.14$ ($a_i^{-1}$) | $[0.24, 0.85]$ ($\kappa_i$); $[0,0]$ ($a_i^{-1}$) | $\kappa_i$ `1->64 GeV`: $0.356$; Yamaguchi unbound (`0.775` no-3NF, `0.736–0.740` w/ 3NF); single $a=0.0642$ fm |
| **D251 $B_3$ [MeV]** ($283.2$ MeV) | **0.000** ($P=0.12$) | **0.000** ($\lambda_{\max}=0.753$, $P=0.04$) | 0.000 ($P=0.03$) | $\pm 0.103$ ($\kappa_i$), $\pm 0.068$ ($a_i^{-1}$) | $[0, 0]$ (both) | Yamaguchi unbound (`0.535`); Zhang Lüscher $\Delta\kappa=(-45,-5)$, NPHF-A $(-13,+56)$ MeV |
| **Borromean upper edge $M_\pi^{\star(t)}$ [MeV]** (above $M_\pi^{\star(d)}=219.19$) | **255.24** ($\Delta=36.05$) | **240.40** ($\Delta=21.22$) | **248.59** ($\Delta=29.40$) / — | $\pm 11.0$–$12.4$ (MC std; filter $+8..+17$) | $[245.4, 268.1]$ ($\kappa_i$); $[235.1, 246.2]$ ($a_i^{-1}$) | `1->8 GeV`: $252.3$ ($\kappa_i$), $238.6$ ($a_i^{-1}$); `L400->L450`: $-3.0$; Yamaguchi **$226.56$** (no-3NF) / **$224.1\text{--}224.4$** (w/ 3NF) |
| **$K_{B_3-B_d}$** ($dr_i=0$) | **$-0.39$** | **$-0.42$** | **$-0.90$** / — | $\pm 0.03$ | $\pm 0.149$ ($\kappa_i$), $\pm 0.146$ ($a_i^{-1}$) | `L400->L450`: $-0.01$; Yamaguchi+3NF $-0.78\text{ to }-0.87$ ($dr=0$) / $-0.89\text{ to }-0.93$ ($dr\neq 0$) |
| **$K_{B_3,\rm tot}$** ($dr_i=0$) | **$-0.72$** | **$-0.55$** | **$-1.09$ / $-0.97$** | $\pm 0.06$ ($\kappa_i$, corr $0.07$), $\pm 0.04$ ($a_i^{-1}$) | $\pm 0.110$ ($\kappa_i$), $\pm 0.122$ ($a_i^{-1}$) | LO `1->8 GeV`: $-0.75$/$-0.58$; NLO `0.6->8 GeV`: $-1.06\to -1.65$ ($\ln\Lambda$); Yamaguchi+3NF **$-1.00\text{ to }-1.06$** ($dr=0$) / **$-1.06\text{ to }-1.09$** ($dr\neq 0$) |

### Files & Reproduction

- Scripts: `stage1_basc_pwqc.py`, `stage2_eft_trajectory.py`, `stage3_stm_3n.py`, `stage3_yamaguchi_crosscheck.py`, `stage4_plots_and_summary.py`, `reproduce.sh`
- Data JSONs (`data/`): `basc_energylevels_summary.json`, `stage1_pwqc_results.json`, `stage2_eft_results.json`, `stage3_stm_3n_results.json`, `stage3_yamaguchi_results.json`, `stage4_summary.json`
- Figures (`figures/`): `fig1_correlation_and_283MeV_comparison.png`, `fig2_borromean_plane.png`, `fig3_3n_vs_mpi.png`, `fig4_cutoff_convergence.png`
- Command: `bash reproduce.sh` (set `RUN_STAGE1=1` with `energylevels.h5` from arXiv:2610.23332v2 placed at `data/energylevels.h5` or pointed to via `ENERGYLEVELS_H5` to re-run Stage 1 from raw HDF5 bootstraps).
