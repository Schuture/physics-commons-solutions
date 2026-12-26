# PC-000204: Constraining the Two- and Three-Nucleon Interaction from QCD

**Verdict:** `partial` (non-redundant bridge from published 2026 lattice-QCD $2N$ spectra to $3N$ observables via correlated finite-volume PWQC refitting, chiral EFT extrapolation, and pionless-EFT STM/Yamaguchi equations, with explicit convergence, renormalization, and systematic-error audits; full physical-point QCD determination of $2N+3N$ forces remains open).

**Workspace path:** `submission/PC-000204/`  
**Primary data source:** BaSc Collaboration ancillary file `energylevels.h5` from [arXiv:2610.23332v2](https://arxiv.org/abs/2610.23332) (and companion Letter [arXiv:2611.07864v2](https://arxiv.org/abs/2611.07864)), cross-compared against Zhang et al. [arXiv:2605.16977v2](https://arxiv.org/abs/2605.16977) and Chakraborty et al. [arXiv:2603.28872v1](https://arxiv.org/abs/2603.28872).  
**Reproduction:** `bash submission/PC-000204/reproduce.sh` (1 CPU core, $\le 3$ GB RAM; Stages 2–4 regenerate from cached Stage 1 JSONs; full Stage 1 refit from `energylevels.h5` runs with `RUN_STAGE1=1` in 733.8 s).

---

## Executive Summary & Scope

This work advances PC-000204 beyond the settled 2024–2026 literature without duplicating [arXiv:2611.07864v2](https://arxiv.org/abs/2611.07864). Using the released correlated bootstrap finite-volume energy shifts in `energylevels.h5` (`2610.23332v2`) together with published `2605.16977v2`, `2603.28872v1`, and `2611.07864v2` inputs, we carry out four quantitative analyses:

1. **Stage 1 — Correlated $2N$ finite-volume PWQC refit & cross-collaboration audit (`stage1_basc_pwqc.py`):** We reconstruct the Blankenbecler–Sugar (BbS) plane-wave quantization condition (PWQC) at NLO with $SD$-mixing ($\Lambda = 400, 500, 600$ MeV; Sets 1 and 2; 796/800 bootstrap draws converged = 99.5%) and extract and publish the **full $6\times 6$ stat+sys covariance and correlation matrices** over $(a_t^{-1}, r_{0,t}, \kappa_t, a_s^{-1}, r_{0,s}, \kappa_s)$ on BaSc ensembles D251 ($M_\pi = 283.2$ MeV) and J250 ($M_\pi = 199.4$ MeV). (BaSc `2611.07864v2` Appendix C notes they accounted for ERE correlations internally, but does not release the $6\times 6$ covariance matrices.) We find strong intra-channel correlations (`corr(a_t^{-1}, r_{0,t}) = -0.736` D251, `-0.794` J250; `corr(a_s^{-1}, r_{0,s}) = -0.818` D251, `-0.904` J250) and significant D251 inter-channel correlations (`corr(a_t^{-1}, a_s^{-1}) = +0.509`, `corr(r_{0,t}, r_{0,s}) = +0.607`). Cross-comparing BaSc D251 ($a=0.0642$ fm) against Zhang et al. `2605.16977v2` ($M_\pi \approx 292$ MeV, $a=0.10530(18)$ fm) shows agreement with their Lüscher extraction ($\kappa_t$: $+1.63\sigma$, $\kappa_s$: $+0.07\sigma$) but a **$-3.96\sigma$ / $-3.93\sigma$ tension in $\kappa_s$** against their NPHF schemes A/B (whose fitted cutoffs $\Lambda_1 = 210(50), 160(80)$ MeV and $\Lambda_{\rm OPE} = 260(100)$ MeV all lie *below* $m_\pi = 292$ MeV).
2. **Stage 2 — Correlated Weinberg NLO & KSW $\overline{\text{MS}}$ chiral trajectories (`stage2_eft_trajectory.py`):** Propagating the Stage 1 correlated $4\times 4$ $(a_t^{-1}, r_{0,t}, a_s^{-1}, r_{0,s})$ covariances into the Weinberg NLO chiral EFT fit at $\Lambda=400, 450$ MeV reproduces the published deuteron unbinding region ($M_\pi^{\star(I=0)} = 219.2(11.0)$ MeV at `corr_L400`, $214.3(13.4)$ MeV at `corr_L450` vs. BaSc `213(13)` MeV) while **delaying the unphysical $g_{\pi NN}^2 \to 0$ crossing by $+63.7$ MeV** (`Mpi(g2=0) = 283.2` $\to$ `346.9` MeV at $\Lambda=400$ MeV; diagonal fits at $\Lambda=400, 450$ sit right on the $g_{\rm eff}^2(283.2)=0^+$ wall at $\tilde{D}_g = -54.81$). A $\tilde{D}_g = 0$ control with $\epsilon_1/p^2$ included ($6$ dof; $M_\pi^{\star(I=0)} = 227.8$ MeV diag, $226.2$ MeV corr) **confirms within this NLO ansatz** that deuteron unbinding is not caused by $g_{\pi NN}^2$ running to zero. We explicitly document the $\Lambda=500$ MeV failure (`g2_eff <= 0` wall at $M_\pi = 254.1$–$259.9$ MeV, $\chi^2_{\rm aug} \sim 10^{10}$), and implement exact `2611.07864v2` Eqs. (A1)–(A2) for KSW $\overline{\text{MS}}$ ($\mu = 300$ MeV), reproducing Table V posteriors and Table II derivatives while confirming perturbative breakdown ($|A_0/A_{-1}| = 4.21/6.59$ diag, $2.12/15.16$ corr at $M_\pi = 283.2$ MeV).
3. **Stage 3 — $3N$ observables from STM equations & independent Yamaguchi cross-check (`stage3_stm_3n.py`, `stage3_yamaguchi_crosscheck.py`):** Propagating the correlated $2N$ inputs into coupled-channel pionless-EFT STM equations (validated to the exact unitary limit `1.179065`, Efimov ratio `22.69423`, and Hellmann–Feynman FD check `3.47e-7`) yields:
   - **Renormalization finding:** Off the physical anchor point, LO fixed-$\kappa_*$ triton binding $B_3$ and LO/NLO/N$^2$LO quartet $a_{nd}^{3/2}$ are UV-converged, whereas fixed-$H_0^{(1)}$ NLO $B_3$ diverges *logarithmically* at fixed $r_i$ ($\Delta K_3 = -45.5 \to -96.7$ MeV over $\Lambda=600 \to 8000$ MeV, and $-47.57 \to -92.76$ MeV across one exact Efimov period $1000 \to 22694.38$ MeV, $\sim -14.5\ln\Lambda$ plus limit-cycle modulation) and *linearly* with $\Lambda$ when $r_i$ varies ($\Delta K_3 = -26.9 \to +437.1$ MeV over $\Lambda = 600 \to 22694.38$ MeV). Off-anchor NLO $B_3$ is therefore reported strictly as a fixed-cutoff ($\Lambda_{\rm ref}=1000$ MeV) diagnostic.
   - **Discrete ensemble $3N$ predictions (LO fixed $\kappa_*$):** J250 ($199.4$ MeV, PWQC corr.) exhibits a shallow Borromean triton candidate at $B_3^{\rm LO} = 0.510$ MeV at $\Lambda=1$ GeV (converging to $0.356$ MeV at $\Lambda=64$ GeV, $-30\%$, still bound; MC mean $0.66(64)$ MeV, $P(\text{bound})=0.783$; NDA $3N$ band $[0.24, 0.85]$ MeV at $\Lambda_\chi = 500$ MeV; fixed-cutoff NLO $0.26$ MeV, $P=0.481$), whereas D251 ($283.2$ MeV) is unbound ($B_3^{\rm LO}=0.00$, $P=0.115$) and C103 ($709$ MeV) is deeply unbound ($P=0.000$). An independent finite-range rank-1 Yamaguchi Faddeev calculation ($a_{nd}^{3/2}=6.329823$ fm, zero-range `5.091123` fm, unitary ratio `1.17932`) shows that finite-range suppression without a $3N$ force pushes J250 below threshold at both Table III (`max_ev_thr = 0.7416`) and PWQC corr. (`max_ev_thr = 0.7752`) inputs.
   - **Borromean window:** Along the Weinberg NLO trajectory, exact `brentq` roots of the central curves give a **$\Delta M_\pi^{\rm Borr} \approx 36.1$–$38.3$ MeV** Borromean window (`corr_L400`: $219.19 \to 255.24$ MeV, $\Delta = 36.05$ MeV; `corr_L450`: $214.28 \to 252.19$ MeV, $\Delta = 37.91$ MeV; `diag_L400`: $213.15 \to 251.47$ MeV, $\Delta = 38.32$ MeV), shifting by $-3.05$ MeV in central $M_\pi^{\star(t,\text{LO})}$ from $\Lambda=400 \to 450$ MeV. In the Stage 2 `g2_eff(283.2) > 0`-filtered MC draws, both roots shift upward by $+8$ to $+17$ MeV while the window width stays $\approx 41.6$–$43.9$ MeV.
   - **Physical-point quark-mass sensitivities $K_O = (m_q/O)\,dO/dm_q = (M_\pi/2O)\,dO/dM_\pi$:** At `Weinberg_corr_L400` (fixed $\kappa_*$, $dr_i/dM_\pi = 0$): $K_d = -1.63(18)$, $K_{a_q}^{\rm NLO} = +1.04(12)$, $K_{B_3 - B_d}^{\rm LO} = -0.39(3)$ (exact NDA $3N$ slope uncertainty $\pm 0.149$ at $\Lambda_\chi=500$ MeV; ratio $K_{B_3-B_d}/K_d = 0.241$), total-binding sensitivity $K_{B_3,\rm tot}^{\rm LO} = -0.72(6)$ (exact NDA $3N$: $\pm 0.110$), and $da_{nd}^{1/2}/dM_\pi|_{\rm NLO} = -0.044(8)$ fm/MeV.

**What remains open:** Direct continuum extrapolation (all BaSc data are at one lattice spacing $a = 0.0642$ fm; Zhang et al. at $a = 0.10530(18)$ fm), lattice-QCD $3N$ finite-volume spectra to fix $\partial \kappa_*/\partial M_\pi$ and $H_0^{(1)}$ directly from QCD instead of NDA, consistent finite-cutoff NLO/N$^2$LO $\not{\pi}$EFT renormalization of $\Delta r_i$ in the $3N$ sector, QED/isospin breaking, $2N$ partial waves beyond $S$/$SD$, and physical-point lattice QCD $2N+3N$ simulations achieving sub-MeV statistical precision.

---

## 1. Literature & Novelty Check

All citations below were opened directly (PDF text/images inspected locally in `.tmp/PC-000204/papers/` or verified directly via arXiv abstract / web search):

- **Settled 2024–2026 baseline papers:**
  - Aoki & Doi, arXiv:2402.11759 (HAL QCD review of $2B$ channels and exploratory $3N$ potentials at heavy pion masses; abstract verified).
  - Zhang et al., arXiv:2605.16977v2 (PRD 114, 034509, 2026), *Two-nucleon systems at $m_\pi \approx 292$ MeV from lattice QCD* — $N_f=2+1$, $a=0.10530(18)$ fm, 3 volumes ($L/a=24,32,48$), distillation + Lüscher and NPHF (schemes A/B) analyses. Full PDF read.
  - Baeza-Ballesteros et al. (BaSc), arXiv:2610.23332v2 (13 Nov 2026), *Two-nucleon scattering amplitudes at light quark masses from lattice QCD* — $N_f=2+1$ CLS ensembles D251 ($M_\pi=283.2$ MeV) and J250 ($M_\pi=199.4$ MeV) at $a=0.0642$ fm, distillation + symmetric GEVP, LHCQC and PWQC amplitudes, ancillary `energylevels.h5`. Full PDF + HDF5 read.
  - Baeza-Ballesteros et al. (BaSc), arXiv:2611.07864v2 (14 Nov 2026), *Quark-mass dependence of two-nucleon scattering* — combined analysis including C103 ($M_\pi=709.0$ MeV), Weinberg NLO and KSW $\overline{\text{MS}}$ trajectories (Tables II–V, Appendix A/B/C PDF pp. 7–8 visually verified). Full PDF read.
- **Additional 2024–2026 work checked:**
  - Chakraborty et al., arXiv:2603.28872v1 (30 Mar 2026), *Quark-Mass Dependence of Light-Nuclei Masses from Lattice QCD and Trace-Anomaly Contributions to Nuclear Bindings* — partially quenched physical sea, valence $m_\pi^{\rm val} = 140, 295, 695$ MeV, SS/SP TGEVP single-correlator extraction (Table II). Full PDF read.
  - Ekström & Platter, arXiv:2507.08700 (2025, breakdown scale of $\not{\pi}$EFT in the $3N$ sector); Avraham & Bazak, arXiv:2509.11180 (2025, finite-cutoff $\not{\pi}$EFT); Elhatisari et al., arXiv:2610.20072 (Oct 2026, NLEFT $3N$ force); Bovermann et al., arXiv:2411.19613 (2024, non-perturbative chiral lattice $3N$ EFT).
- **Classic EFT / $3N$ references verified:**
  - Kaplan, Savage, Wise (KSW), nucl-th/9802075; Bedaque, Grießhammer, Hammer, Rupak, nucl-th/0207034; Epelbaum, Meißner, Glöckle, nucl-th/0208040; Braaten & Hammer, cond-mat/0410417; Bedaque, Luu, Platter, arXiv:1012.3840; Berengut et al., arXiv:1301.1738; Bedaque & van Kolck, nucl-th/9710073; Vanasse, arXiv:1305.0283; König, Grießhammer, Hammer, van Kolck, arXiv:1607.04623; Ebert, Hammer, Rusetsky, arXiv:2308.09545.

**Novelty gap confirmed:** No 2024–2026 publication found (i) extracts and publishes the correlated $6\times 6$ $(a_t^{-1}, r_{0,t}, \kappa_t, a_s^{-1}, r_{0,s}, \kappa_s)$ covariance matrices from `2610.23332v2`'s `energylevels.h5`, (ii) cross-audits BaSc D251 vs. Zhang et al. `2605.16977v2` (Lüscher vs. NPHF) and Chakraborty et al. `2603.28872v1` in a common pole-momentum metric, (iii) quantifies the effect of the extracted $2N$ correlations on the Weinberg NLO fit (including the $g_{\pi NN}^2 \to 0$ crossing and $\tilde{D}_g=0$ control), or (iv) propagates the Nov 2026 BaSc $2N$ inputs through renormalized STM + independent Yamaguchi $3N$ equations to obtain discrete ensemble binding probabilities, the Borromean window, and physical-point $K_O$ sensitivities with an explicit off-anchor NLO UV-divergence diagnosis.

---

## 2. Stage 1: Correlated PWQC Refit of `energylevels.h5` & $283$–$295$ MeV Comparison

### 2.1 Normalization, Finite-Volume Setup & Validation

We implement the BbS Lippmann–Schwinger equation (LSE) and moving-frame plane-wave quantization condition (PWQC) from `2610.23332v2` (`NLOwSD`, partial waves $^1S_0$, $^3S_1$–$^3D_1$ with Gaussian regulator $f_\Lambda(p',p) = \exp[-(p'^4+p^4)/\Lambda^4]$ at $\Lambda = 400, 500, 600$ MeV). Exact conventions:
- Contact couplings scaled by $f_c = 1/(4\pi)$ on $(\tilde{C}, C)$, OPE normalized by $f_o = 1.0$ on $g_{\pi NN}^2$ with $f_g = 1.0$, $SD$ mixing sign `+1`, and $C$-coefficient from Eq. (50).
- Wu moving-frame boost with $N_{\rm eff} = \frac{1}{2}(\omega_1+\omega_2)/(\omega_1\omega_2)$ (absorbing the identical-particle $1/2$).
- $C_{2v}$ Mulliken labels $B_1 = (0,1,-1)/\sqrt{2}$, $B_2 = (1,0,0)$ (critical: opposite to naive ordering), and strict GEVP level indexing `eig_idx = level * dim_ir`.
- Exact Erkelenz–Alzetta–Holinde projection $V_{22}^T = g^2[-2(p'^2+p^2)h_2 + \frac{14}{5}p'ph_1 + \frac{6}{5}p'ph_3]$ verified to $2.8\times 10^{-17}$ against explicit Clebsch–Gordan summation (additional spot test $1.3\times 10^{-15}$).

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

Using the exact `2611.07864v2` Table IV normalization (the caption on PDF p. 8 states all parameters other than $g_{\pi NN}^2$ and $\tilde{D}_g$ are **divided by $10^3$** for readability, e.g., printed $\tilde{C}_{3S_1} = -3.71$ at $\Lambda=0.40$ GeV corresponds to $-3710\text{ GeV}^{-2}$; $g_{\rm eff}^2 = g_{\pi NN}^2 + \delta \tilde{D}_g$; Blatt–Biedenharn $\epsilon_1/p^2 = -\operatorname{atan2}(v_1,v_0)/p^2 \times 10^6$, yielding $+7.643\text{ GeV}^{-2}$ at Table IV $\Lambda=400$ MeV vs. exp $+7.63(10)$), we fit both diagonal Table III inputs and our full Stage 1 correlated $4\times 4$ covariances.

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

Implementing the exact Eqs. (A1)–(A2) of `2611.07864v2` (PDF p. 7) in $\overline{\text{MS}}$ ($\mu_{\rm PDS}=0$, $\mu=300$ MeV):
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

## 4. Stage 3: $3N$ Observables via STM Equations & Yamaguchi Cross-Check

### 4.1 Formulation & Exact Benchmarks

We solve the coupled-channel $(^3S_1, {}^1S_0)$ Skorniakov–Ter-Martirosian (STM) integral equations with sharp UV spectator cutoff $\Lambda$, one-body three-nucleon force $H_0(\Lambda)$ anchored to $B_3^{\rm phys} = 8.482$ MeV ($K_3 = \sqrt{M_N(B_3 - B_d)} = 89.2407$ MeV), and strict perturbative $Z$-parameterization NLO corrections ($\Delta H_0(\Lambda)$ anchored to $a_{nd}^{1/2} = 0.65$ fm):
- **Quartet unitary limit ($a_t \to \infty$):** STM `1.179065`; Yamaguchi `1.179316` (exact `1.17907`).
- **Efimov discrete scaling ($H_0=0, \Lambda=2\times 10^5$ MeV, $N=240$):** roots `[35587.51, 1551.94, 68.38, 3.01]` MeV, ratios `[22.93096, 22.69483, 22.69423]` (exact $e^{\pi/s_0} = 22.69438$, error `0.0007%`).
- **Hellmann–Feynman derivative check:** Analytic $dK_3/dH_0 = +36.523860$ vs. FD $+36.523873$ (rel. err. **`3.47e-7`**).
- **Physical anchor ($\Lambda_{\rm ref} = 1000$ MeV, $N_{\rm ref} = 160$):** $H_0 = -1.265111$, $\Delta H_0 = -7.116386$, $\kappa_* = 67.3622$ MeV (no deep Efimov state; cross-checked at $\Lambda=4000$ MeV with deep state skipped).
- **SU(4) Borromean unbinding point ($a_t^{-1}=a_s^{-1}=a^{-1}<0$):** $a^{-1} = -46.28$ MeV ($a^{-1}/\kappa_* = -0.6870$) at $\Lambda=1000$ MeV; $-44.58$ MeV ($-0.6692$) at $\Lambda=4000$ MeV (Braaten–Hammer universal $\approx -0.663$).

### 4.2 Convergence Tables (Including One Size Beyond Relied On)

**Table 6a — Physical-point quartet $a_{nd}^{3/2}$ [fm] (exp: $6.35(2)$ fm; no LO 3NF):**

| $\Lambda$ [MeV] | $N$ | LO | NLO ($Z$-param) | N$^2$LO ($Z$-param) |
|---:|---:|---:|---:|---:|
| 500 | 160 | 5.093126 | 6.063956 | 6.268559 |
| 1000 | 160 | 5.093078 | 6.064045 | 6.268685 |
| 2000 | 160 | 5.093076 | 6.064058 | 6.268695 |
| 4000 | 60–160 | 5.093075 | 6.064059 | 6.268695 |
| 4000 | **240** (extra) | 5.093075 | 6.064059 | 6.268695 |
| **8000** (extra) | 160 | **5.093075** | **6.064059** | **6.268695** |

Shift $\Lambda=1000 \to 8000$ MeV: $\le 1.5\times 10^{-5}$ fm (NLO); $N=160 \to 240$: $<10^{-7}$ fm.

**Table 6b — Physical-point doublet $a_{nd}^{1/2}$ [fm] (exp: $0.65(4)$ fm):**

| $\Lambda$ [MeV] | $N$ | $H_0$ | $\Delta H_0$ | $\kappa_*$ [MeV] | $a_{nd}^{1/2}$ LO | $a_{nd}^{1/2}$ NLO |
|---:|---:|---:|---:|---:|---:|---:|
| 600 | 160 | $-0.4281$ | $-2.7703$ | 67.359 | 0.4097 | 0.8031 |
| **1000** (ref) | 160 | $-1.2651$ | $-7.1164$ | 67.362 | 0.4047 | 0.8860 |
| 2000 | 160 | $+9.3993$ | $-539.96$ | 67.030 | 0.4025 | 0.8442 |
| 4000 | 80–160, **240** (extra) | $+0.8544$ | $-33.218$ | 66.623 | 0.3973 | 0.8077 |
| **8000** (extra) | 160 | $+0.0602$ | $-38.785$ | 66.446 | **0.3955** | **0.8168** |

LO shift $\Lambda=1000 \to 8000$ MeV: $-0.0092$ fm (`-2.3%`); $N=160 \to 240$: $<10^{-6}$ fm.

**Table 6c — Off-anchor Borromean cutoff test at $(a_t^{-1}, a_s^{-1}) = (-20, -50)$ MeV (including one exact Efimov period $1000 \to 22694.38$ MeV):**

| $\Lambda$ [MeV] | $K_3^{\rm LO}$ [MeV] | $B_3^{\rm LO}$ [MeV] | $\Delta K_3^{\rm NLO}$ (`same-r`) | $B_3^{\rm NLO}$ (`same-r`) | $\Delta K_3^{\rm NLO}$ (`var-r`: $2.0, 3.0$ fm) | $B_3^{\rm NLO}$ (`var-r`) |
|---:|---:|---:|---:|---:|---:|---:|
| 600 | 28.828 | 0.885 | $-45.525$ | 0.000 | $-26.852$ | 0.004 |
| 1000 | 28.847 | 0.886 | $-47.572$ | 0.000 | $-28.323$ | 0.000 |
| 2000 | 27.852 | 0.826 | $-67.346$ | 0.000 | $-24.460$ | 0.012 |
| 4000 | 26.527 | 0.749 | $-91.650$ | 0.000 | $+82.597$ | 12.683 |
| 8000 | 25.941 | 0.717 | $-96.668$ | 0.000 | $+309.664$ | 119.958 |
| **22694.38** (1 period) | **25.870** | **0.713** | **$-92.760$** | **0.000** | **$+437.084$** | **228.269** |

**Diagnosis:** LO fixed-$\kappa_*$ binding converges cleanly (`0.886 -> 0.713 MeV` over $22.7\times$ cutoff range). Fixed-$H_0^{(1)}$ NLO with `same-r` exhibits a **logarithmic UV divergence** (`-47.57 -> -92.76 MeV` across one exact Efimov period $\ln(22.694)=3.122$, i.e., $\sim -14.5\ln\Lambda$ plus limit-cycle modulation), while `var-r` exhibits a **linear UV divergence** (`-28.32 -> +437.08 MeV`, $B_3 \to 228$ MeV) because off-anchor $\Delta r_i$ lacks a compensating counterterm in this fixed-$H_0^{(1)}$ scheme (cf. `2507.08700`, `2509.11180`). All headline off-anchor claims therefore rest on **LO fixed-$\kappa_*$** and **quartet $a_{nd}^{3/2}$**; fixed-$H_0^{(1)}$ NLO $B_3$ is reported strictly at $\Lambda_{\rm ref}=1000$ MeV.

**Table 6d — Independent rank-1 Yamaguchi Faddeev convergence (zero $3N$ force):**

| $N$ (2-panel rational grid) | $a_{nd}^{3/2}$ [fm] | $B_3^{\rm phys}$ [MeV] ($B_3 - B_d$) |
|---:|---:|---:|
| 32 | 6.3298226518 | 8.60634893 |
| 48–96, **128** (extra) | **6.3298226524** | **8.60634881** |

Zero-range limit ($r_t=0.02$ fm, $\beta_t=29538$ MeV): $a_{nd}^{3/2} = 5.091123$ fm (vs. STM LO `5.093075` fm).

![Cutoff convergence LO vs NLO same-r vs var-r and physical doublet](figures/fig4_cutoff_convergence.png)

*Figure 4: (a) Borromean $B_3$ (symlog scale) and (b) perturbative $\Delta K_3^{\rm NLO}$ vs. $\Lambda$ at $(a_t^{-1}, a_s^{-1})=(-20,-50)$ MeV, exposing smooth LO convergence versus logarithmic (`same-r`) and linear (`var-r`) divergence of fixed-$H_0^{(1)}$ NLO. (c) Physical-point doublet $a_{nd}^{1/2}$ renormalization.*

### 4.3 Discrete Ensemble $3N$ Predictions & Yamaguchi Cross-Check

**Table 7 — Discrete lattice-ensemble $3N$ binding energies ($B_3^{\rm sep} = B_3^{\rm tot}$ for all lattice ensembles since $d$ is unbound):**

| Ensemble | $M_\pi$ [MeV] | $B_3^{\rm LO}$@1 GeV | MC mean (std) | $P_{\rm LO}$ | NLO@1 GeV ($P$) | NDA $3N$ [$c_{3N}=-1,0,+1$] | $Q/(M_\pi/2)$ |
|---|---:|---:|---:|---:|---:|---|---:|
| `Phys_138` ($B_3-B_d$) | 138.1 | 6.259 | 6.258(94) | 1.000 | 6.264 (1.000) | [6.259, 6.259, 6.259] | 1.293 |
| **`J250_PWQC_corr`** | 199.4 | **0.510** | **0.659(645)** | **0.783** | 0.258 (0.481) | **[0.239, 0.510, 0.847]** | **0.606** |
| `J250_Tab3_diag` | 199.4 | 0.200 | 0.540(656) | 0.695 | 0.000 (0.420) | [0.007, 0.200, 0.468] | 0.702 |
| **`D251_PWQC_corr`** | 283.2 | **0.000** | **0.029(103)** | **0.115** | 0.000 (0.030) | [0.000, 0.000, 0.000] | 0.704 |
| `D251_Tab3_diag` | 283.2 | 0.000 | 0.016(86) | 0.060 | 0.000 (0.030) | [0.000, 0.000, 0.000] | 0.727 |
| `Zhang292_Luscher` | 292.0 | 0.000 | 0.000(4) | 0.005 | 0.000 (0.000) | [0.000, 0.000, 0.000] | 0.720 |
| `Zhang292_NPHF_A` | 292.0 | 0.100 | 0.273(380) | 0.620 | 0.000 (0.135) | [0.000, 0.100, 1.164] | 0.307 |
| `C103_709` | 709.0 | 0.000 | 0.000(0) | 0.000 | 0.000 (0.000) | *[clamp caveat below]* | 0.423 |

*Important caveats:*
1. **High-cutoff check at `J250_PWQC_corr`:** $B_3^{\rm LO}$ decreases smoothly with $\Lambda$: `0.510 MeV` ($\Lambda=1$ GeV) $\to$ `0.391` ($4$ GeV) $\to$ `0.360` ($16$ GeV) $\to$ **`0.356 MeV`** ($64$ GeV, $-30\%$, remaining bound).
2. **Independent Yamaguchi finite-range cross-check (no 3NF):** `Phys_138` gives $B_3^{\rm sep}=8.606$ MeV (`max_ev_thr=2.1721`), `J250_199_Tab3` is **unbound** (`max_ev_thr=0.7416`, $\beta_t=306.1, \beta_s=245.8$ MeV), **`J250_199_PWQC_corr` is also unbound (`max_ev_thr=0.7752`, $\beta_t=284.6, \beta_s=247.8$ MeV)**, `D251_283` unbound (`0.5347`), and `C103_709` unbound (`0.4882`). Finite-range suppression can therefore push the shallow LO-STM J250 Borromean triton across threshold into the continuum.
3. **C103 NDA clamp:** At $M_\pi = 709$ MeV, $\delta_\chi = (M_\pi^2 - M_{\pi,\rm phys}^2)/(500\text{ MeV})^2 = 1.934 > 1$ lies outside chiral EFT convergence; `c3N=-1` clamps `kstar_scale` to `0.2`, wrapping onto a spurious Efimov branch ($25.81$ MeV; $c_{3N}=+1$: `1.64` MeV). Do **not** treat C103's NDA band as a chiral prediction.
4. **NLO MC tail:** For `J250_PWQC_corr`, fixed-cutoff NLO MC has `mean=6.97(73.80)` MeV due to draws hitting the unrenormalized linear divergence; only $P_{\rm NLO}=0.481$ and central `0.258` MeV are meaningful.

![Borromean binding boundary in pole-momentum plane](figures/fig2_borromean_plane.png)

*Figure 2: LO pionless-EFT $B_3=0$ boundary in the pole-momentum plane $(\kappa_t,\kappa_s)$ ($a_i^{-1}=\kappa_i$, fixed $\kappa_*$), overlaid with 68% correlated ellipses for J250 and D251, Weinberg NLO `corr_L400`, physical (inside shaded bound region), C103, and Zhang et al. `2605.16977` points.*

### 4.4 Continuous Borromean Window Along Weinberg NLO Trajectories

**Table 8 — Exact `brentq` central-curve vs. Stage 2 filtered-MC unbinding thresholds [MeV]:**

| Trajectory | Central $M_\pi^{\star(d)}$ | Central $M_\pi^{\star(t,\text{LO})}$ | Central $\Delta M_\pi^{\rm Borr}$ | Central NLO@1GeV ($\Delta$) | Filtered MC $\langle M_\pi^{\star(d)}\rangle$ | Filtered MC $\langle M_\pi^{\star(t,\text{LO})}\rangle$ ($n_{\rm unbind}/n_{\rm kept}$) |
|---|---:|---:|---:|---:|---:|---:|
| `diag_L400` | 213.15 | 251.47 | **38.32** | 238.78 (25.63) | 230.8(16.1) | 272.4(11.6) (28/33) |
| **`corr_L400`** | **219.19** | **255.24** | **36.05** | **248.59 (29.40)** | 227.0(11.0) | 270.9(11.6) (49/54) |
| **`corr_L450`** | **214.28** | **252.19** | **37.91** | **245.28 (31.00)** | 227.0(13.4) | 270.7(12.3) (48/54) |

*Transparency note on MC survival bias:* In `stage2_eft_trajectory.py`, Gaussian parameter draws are filtered by $g_{\pi NN}^2(283.2\text{ MeV}) > 0$, keeping `33/60` (`diag_L400`) and `54/60` (`corr_L400`, `corr_L450`). This survival cut (plus convexity across the $20$ MeV `mps_sub` grid) shifts *both* $\langle M_\pi^{\star(d)}\rangle$ and $\langle M_\pi^{\star(t,\text{LO})}\rangle$ upward by $+8$ to $+17$ MeV relative to the central trajectory, while keeping the **Borromean window width** stable at **`36.1–38.3 MeV` (central) / `41.6–43.9 MeV` (filtered MC)**. Central $M_\pi^{\star(t,\text{LO})}$ shifts by $-3.05$ MeV from $\Lambda=400 \to 450$ MeV (`-0.2` MeV in filtered MC). Note that at $M_\pi=200$ MeV, central `corr_L400` gives $B_3^{\rm tot,LO}=3.35$ MeV vs. `0.51` MeV directly at J250, reflecting the $\sim 1.8\sigma$ fit residual between the Weinberg NLO curve and J250's central values ($B_d(138.1)=2.35$ vs. exp `2.225` MeV).

![Deuteron and triton binding and nd scattering lengths vs Mpi](figures/fig3_3n_vs_mpi.png)

*Figure 3: Left: Deuteron $B_d$ and total triton $B_3$ along `corr_L400` and `diag_L400` compared to discrete J250/D251 LO+NDA $3N$ points and physical values (stars). Right: Quartet $a_{nd}^{3/2}$ and doublet $a_{nd}^{1/2}$ scattering lengths below deuteron unbinding.*

### 4.5 Physical-Point Quark-Mass Sensitivities $K_O = (M_\pi/2O)\,dO/dM_\pi$

Both the separation-energy sensitivity $K_{B_3 - B_d}$ ($B_3 - B_d = 6.257$ MeV) and the total-binding sensitivity $K_{B_3,\rm tot}$ ($B_3^{\rm tot} = 8.482$ MeV) are computed directly in `stage3_stm_3n.py` with full MC uncertainties over 80 draws. **Exact NDA $3N$-force uncertainties** ($\Lambda_\chi = 500$ MeV; $d\ln(B_3-B_d)/d\ln\kappa_* = 1.9482$, $d\ln B_{3,\rm tot}/d\ln\kappa_* = 1.4373$):
- $|\delta K_{B_3-B_d}(3N)| = 1.9482 \times (138.1/500)^2 = \mathbf{0.1486}$
- $|\delta K_{B_3,\rm tot}(3N)| = 1.4373 \times (138.1/500)^2 = \mathbf{0.1096}$

*Simplifying assumptions disclosed:* Stage 3 `phys_derivatives` holds $dr_i/dM_\pi = 0$ (whereas Stage 2 `Weinberg_corr_L400` gives $dr_{0,t}/dM_\pi = +0.0028$ and $dr_{0,s}/dM_\pi = +0.0035$ fm/MeV) and samples $(da_t^{-1}/dM_\pi, da_s^{-1}/dM_\pi)$ independently rather than from the Stage 2 parameter covariance.

**Table 9 — Physical-point sensitivities (fixed $\kappa_*$ for LO; fixed $H_0^{(1)}$ at $\Lambda=1$ GeV for NLO):**

| Fit | $K_d$ | $K_{a_q}^{\rm NLO}$ | $K_{B_3-B_d}^{\rm LO}$ | $K_{B_3-B_d}^{\rm NLO}$ | $K_{B_3,\rm tot}^{\rm LO}$ | $K_{B_3,\rm tot}^{\rm NLO}$ | $da_{nd}^{1/2}/dM_\pi|_{\rm NLO}$ [fm/MeV] |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Weinberg_2611_TabII` | $-1.82(47)$ | $+1.17(31)$ | $-0.40(5)$ | $-0.93(13)$ | $-0.78(15)$ | $-1.17(21)$ | $-0.053(21)$ |
| `Weinberg_diag_L400` | $-1.80(22)$ | $+1.15(14)$ | $-0.41(2)$ | $-0.94(6)$ | $-0.78(7)$ | $-1.17(10)$ | $-0.052(10)$ |
| **`Weinberg_corr_L400`** | **$-1.63(18)$** | **$+1.04(12)$** | **$-0.39(3)$** | **$-0.90(7)$** | **$-0.72(6)$** | **$-1.09(9)$** | **$-0.044(8)$** |
| **`Weinberg_corr_L450`** | **$-1.80(22)$** | **$+1.15(15)$** | **$-0.40(3)$** | **$-0.93(8)$** | **$-0.77(7)$** | **$-1.16(11)$** | **$-0.052(10)$** |
| `KSW_2611_TabII` | $-0.86(57)$ | $+0.53(37)$ | $-0.62(10)$ | $-1.29(23)$ | $-0.69(19)$ | $-1.18(28)$ | $+0.020(27)$ |
| `ksw_diag` (Eqs. A1–A2) | $-0.37(78)$ | $+0.22(51)$ | $-0.71(25)$ | $-1.41(54)$ | $-0.62(31)$ | $-1.14(51)$ | $+0.053(42)$ |
| `ksw_corr` (Eqs. A1–A2) | $-0.06(64)$ | $+0.01(42)$ | $-0.43(14)$ | $-0.82(30)$ | $-0.33(22)$ | $-0.62(34)$ | $+0.039(31)$ |

Across all four Weinberg fits, $K_d = -1.63$ to $-1.82$, $K_{B_3-B_d}^{\rm LO} = -0.39$ to $-0.41$ ($K_{B_3-B_d}/K_d = 0.220$–$0.241$), and $K_{B_3,\rm tot}^{\rm LO} = -0.72$ to $-0.78$ — mutually consistent within $<1\sigma$ and robust against correlating $2N$ inputs or shifting $\Lambda=400 \to 450$ MeV.

---

## 5. Consolidated Error Budget & Open Issues

**Table 10 — Systematic error decomposition for headline outputs:**

| Quantity | Central | Stat+PWQC sys | Corr. vs. diag. | EFT order / range | NDA $3N$ ($\Lambda_\chi=500$) | Lattice $a$ / cutoff proxy |
|---|---:|---:|---:|---:|---:|---|
| J250 $B_3^{\rm LO}$ [MeV] | 0.510 | $\pm 0.645$ ($P=0.783$) | $+0.310$ | $-0.252$ (NLO@1GeV); Yamaguchi unbound (`0.775`) | $[0.239, 0.847]$ | `1->64 GeV`: $-0.154$; single $a=0.0642$ fm |
| D251 $B_3^{\rm LO}$ [MeV] | 0.000 | $\pm 0.103$ ($P=0.115$) | $0.000$ | $0.000$ (Yamaguchi unbound `0.535`) | $[0.000, 0.000]$ | vs. Zhang Lüscher $\Delta\kappa=(-45,-5)$; NPHF-A $(-13,+56)$ MeV |
| $\Delta M_\pi^{\rm Borr}$ [MeV] | 36.05 (`corr_L400`) | $\pm 11$–$13$ (indiv. $M_\pi^\star$) | $-2.27$ (central) | $-6.65$ (NLO@1GeV) | — | `L400->L450`: $+1.86$ (`M_pi*(t,LO)`: $-3.05$); filter shifts roots $+8..+17$ |
| $K_{B_3-B_d}^{\rm LO}$ | $-0.39$ | $\pm 0.03$ | $+0.02$ | $-0.51$ (fixed-$H_0^{(1)}$ NLO) | **$\pm 0.149$** | `L400->L450`: $-0.01$ |
| $K_{B_3,\rm tot}^{\rm LO}$ | $-0.72$ | **$\pm 0.06$** | $+0.06$ | $-0.37$ (fixed-$H_0^{(1)}$ NLO) | **$\pm 0.110$** | `L400->L450`: $-0.05$ |

### Files & Reproduction

- Scripts: `stage1_basc_pwqc.py`, `stage2_eft_trajectory.py`, `stage3_stm_3n.py`, `stage3_yamaguchi_crosscheck.py`, `stage4_plots_and_summary.py`, `reproduce.sh`
- Data JSONs (`submission/PC-000204/data/`): `basc_energylevels_summary.json` (110 KB), `stage1_pwqc_results.json` (240 KB), `stage2_eft_results.json`, `stage3_stm_3n_results.json`, `stage3_yamaguchi_results.json`, `stage4_summary.json`
- Figures (`submission/PC-000204/figures/`): `fig1_correlation_and_283MeV_comparison.png`, `fig2_borromean_plane.png`, `fig3_3n_vs_mpi.png`, `fig4_cutoff_convergence.png`
- Command: `bash submission/PC-000204/reproduce.sh` (set `RUN_STAGE1=1` with `energylevels.h5` placed at `.tmp/PC-000204/papers/energylevels.h5` to re-run Stage 1 from raw HDF5 bootstraps).
