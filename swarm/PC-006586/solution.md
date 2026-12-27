# PC-006586: QCD, HQET, UChPT, and Dispersive Description of $B \to D^{(*)}\pi\pi\ell\nu$ and $B \to D^{(*)}\eta\ell\nu$ Semileptonic Gap Decays

**Status / Verdict**: `partial` — Concrete, executable, verified QCD/HQET/coupled-channel UChPT/dispersive framework and quantitative predictions for both remaining gap channels ($B \to D^{(*)}\pi\pi\ell\nu$ and $B \to D^{(*)}\eta\ell\nu$ beyond $D\eta$ S-wave), together with full uncertainty budgets, differential spectra, and verification/convergence tables. What remains open (first-principles lattice $1 \to 3$ weak-current matrix elements, NNLO $1/m_Q^2$ corrections, multi-iteration 3-body Khuri–Treiman equations, and non-$D_1$ dipion subtraction constants) is enumerated explicitly in Section 7.

**Reproducibility command** (single core, ~170 s, run from this directory):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_all.py
```
Outputs are saved to `data/`:
- `summary_results.json` (all checks, convergence tables, per-$q_0$ coherent $D_s^{(*)}K$ refits, predictions, and uncertainty budgets),
- `spectrum_Deta.csv` ($d\mathcal{B}/dM_{D\eta}$ for $S$, virtual $D^*$ tail at $q_0 = 0.35, 0.50\;\text{GeV}$, coherent $1^-$ best fit at $q_0 = 0.35\;\text{GeV}$, and $D_2^*$ tail),
- `spectrum_Dsteta.csv` ($d\mathcal{B}/dM_{D^*\eta}$ for $S$ [HQSS & $1/m_Q$], separated $0^-$ $D^0$ and $1^-$ $D^{*0}$ tails and coherent $1^-$ best fit at $q_0 = 0.35\;\text{GeV}$, $D/D^*$ tail sum at $q_0 = 0.50\;\text{GeV}$, and $D_2^*$ tail),
- `spectrum_D1_to_Dpipi.csv` ($D_1(2420) \to D\pi^+\pi^-, D\pi^0\pi^0, D\pi^-\pi^0$ $m_{\pi\pi}$ distributions with and without one-iteration Khuri–Treiman $\pi\pi$ FSI),
- `spectrum_nonD1_dipion.csv` (normalized GKPY Omnès $\sigma$/$f_0(500)$ and $\rho(770)$+$\omega$ dipion templates for $D$ and $D^*$).

Code modules: `constants.py`, `uchpt.py`, `hqet_formfactors.py`, `dipion_omnes.py`, `d_eta_beyond_swave.py`, `d_pipi_4body.py`, and `run_all.py`.

---

## 1. Literature Triage and Scope

We consulted the LaTeX sources of all cited arXiv papers (note: Zenodo record `10.5281/zenodo.20066854` returned HTTP 403 and was not accessed):

1. **Belle II (2025/2026)**, arXiv:2512.08056 (*Phys. Rev. D* 113, 032004): models the semileptonic gap in inclusive $|V_{ub}|$ via $B^+ \to D\eta\ell\nu$ $(0.90\pm0.90)\%$, $D^*\eta\ell\nu$ $(0.90\pm0.90)\%$, $D\pi\pi\ell\nu$ $(0.07\pm0.09)\%$, $D^*\pi\pi\ell\nu$ $(0.22\pm0.10)\%$ (neutral $B^0$: $0.86\pm0.86\%$, $0.86\pm0.86\%$, $0.07\pm0.08\%$, $0.20\pm0.10\%$), simulated via intermediate $D_0^*$ and $D_1'$ BLR resonances with no dedicated theoretical description of the multi-body amplitudes.
2. **Herren & van Tonder (2026)**, arXiv:2605.03021 (*Phys. Rev. D* 114, 114016; Dec 2026 revision): isolates the semileptonic gap into $\mathcal{B}(B^+ \to DX\ell\nu)|_{\rm gap} = (0.44\pm0.23)\%$, $\mathcal{B}(B^0 \to DX\ell\nu)|_{\rm gap} = (1.01\pm0.38)\%$, $\mathcal{B}(B^+ \to D_s/\Lambda_c X\ell\nu)|_{\rm gap} = (1.29\pm0.37)\%$, $\mathcal{B}(B^0 \to D_s/\Lambda_c X\ell\nu)|_{\rm gap} = (0.83\pm0.42)\%$ (isospin-constrained: $DX|_{\rm gap}^+ = (0.52\pm0.23)\%$, $DX|_{\rm gap}^0 = (0.79\pm0.28)\%$, $D_s/\Lambda_c|_{\rm gap} = (1.10\pm0.29)\%$), assuming a uniform prior $f_{\pi\pi}^{(*)} = 9/4 \pm 3/4$ (half-width $0.75$, $1\sigma = 0.75/\sqrt{3} = 0.433$). Solves **only** the $0^+$ S-wave $B^+ \to (D^0\eta)_S\ell^+\nu = (0.56\pm0.26)\times 10^{-4}$ and $(D_s^- K^+)_S\ell^+\nu = (1.58\pm0.78)\times 10^{-4}$ anchored to $(D^-\pi^+)_S = (1.23\pm0.27)\times 10^{-3}$ (and $(D^-\pi^+)_P|_{<2.5\,{\rm GeV}} = (1.10\pm0.10)\times 10^{-3}$, $D_2^{*0}(\to D^-\pi^+) = (1.71\pm0.15)\times 10^{-3}$). Leaves $B \to D^{(*)}\pi\pi\ell\nu$, $B \to D^*\eta\ell\nu$, and $B \to D^{(*)}\eta\ell\nu$ $P/D$-waves unsolved quantitatively.
3. **Gustafson et al. (2023/2024)**, arXiv:2311.00864 (*Phys. Rev. D* 110, L091502) and arXiv:2403.17501 (CKM 2023): BGL-like unitarity partial-wave parametrization for 3-body $B \to D\pi\ell\nu$ below multi-pion inelasticities.
4. **Du, Guo, Hanhart, Kubis, Meißner (2025)**, arXiv:2509.12133 (*Eur. Phys. J. C* 85, 1289): coupled-channel $D\pi$–$D\eta$–$D_s\bar{K}$ S-wave production form factor showing the two-pole $D_0^*(2100/2450)$ structure, Adler zero shift $<1$ per mille, and $g_1 = 4.877\;\text{GeV}$ for the $D^*$ pole.
5. **Herren, Kubis, van Tonder (2025)**, arXiv:2502.20960 (*Phys. Rev. D* 112, 014037): model-independent Lorentz/partial-wave/unitarity decomposition for $B \to \pi\pi\ell\nu$ using Roy/GKPY Omnès functions (without the heavy charm spectator or sequential $D^{**}$ poles).
6. **Input foundations**: Liu et al. (2012, arXiv:1208.4535), Albaladejo et al. (2016, arXiv:1610.06727), Du et al. (2017, arXiv:1712.07957), Falk & Luke (1992, `hep-ph/9206241`), Bernlochner, Ligeti, Robinson (BLR 2017, arXiv:1711.03110), Bernlochner, Ligeti, Papucci, Robinson (BLPR 2017, arXiv:1703.05330), García-Martín, Kamiński, Peláez, Ruiz de Elvira, Ynduráin (GKPY 2011, arXiv:1102.2183), Belle (2022, arXiv:2211.09833), BaBar (2015, arXiv:1507.08303), Belle (2004/2005, `arXiv:hep-ex/0410091`, *Phys. Rev. Lett.* 94, 221805 — observation of $D_1\to D\pi^+\pi^-$ and 90% CL upper limits on $D_1, D_2^* \to D^*\pi^+\pi^-$), Belle (2003/2004, `arXiv:hep-ex/0307021`, *Phys. Rev. D* 69, 112002 — hadronic $B^-\to D_1^0/D_2^{*0}\pi^-$ reference rates and $D_1$–$D_1'$ mixing), LHCb (2020, `arXiv:1911.05957`, *Phys. Rev. D* 101, 032005 — $D_1$–$D_1'$ mixing $\omega = -0.063 \pm 0.019 \pm 0.004$), Cheng (2003, `arXiv:hep-ph/0307168`), Bečirević, Chang, Le Yaouanc (2012, `arXiv:1203.0167`, *Phys. Rev. D* 86, 054505 — lattice QCD static-limit $\widetilde{g} = g' = -0.21\pm 0.03$), and PDG 2024 (*Phys. Rev. D* 110, 030001).

- **Related non-semileptonic work**: P. Brandão, B. Agatão, L. M. Abreu, K. P. Khemchandani, and A. Martínez Torres, arXiv:2512.24370 (*"$D^*\pi$ interaction from the lineshape of $D_1(2420)$ in $B$-decays"*), which models the $D_1(2420)$ $D^*\pi$ lineshape in non-semileptonic $B^- \to D^{*+}\pi^-\pi^-$ and $B^+ \to D_s^+ D^{*-}\pi^+$ decays via coupled-channel S-wave interactions.

**Triage verdict**: PC-006586 is **not already solved**. No 2025–2026 paper constructs the coupled-channel two-pole UChPT + Khuri–Treiman sequential $B \to D^{(*)}\pi\pi\ell\nu$ framework, derives the exact coherent SU(2) isospin factor $f_{\pi\pi}(\rho_{\rm int})$, tests narrow $D_1/D_2^* \to D^*\pi\pi$ predictions quantitatively against both Belle 2004 hadronic upper limits and Belle 2022 semileptonic data, or computes quantitative $B \to D^*\eta\ell\nu$ ($S, P, D$) and $B \to D\eta\ell\nu$ ($P, D$) rates with $\eta$–$\eta'$ mixing and coherent $J^P = 1^-$ ($D^*$–$D_1^*$) fitting to $D_s^{(*)} K$.

---

## 2. Theoretical Framework and Verified Building Blocks

### 2.1 Coupled-Channel $\mathcal{O}(p^2)$ UChPT ($J^P = 0^+$ and $1^+$) (`uchpt.py`)

We solve the Bethe–Salpeter equation $T(s) = [1 - V(s) G(s)]^{-1} V(s)$ for the coupled channels $(D^{(*)}\pi,\, D^{(*)}\eta,\, D_s^{(*)}\bar{K})$ in $(S,I)=(0,1/2)$ and all six auxiliary SU(3) sectors, with dimensional-regularization loop function $G_i(s)$ (scale $\mu = 1\;\text{GeV}$, subtraction constant $\tilde{a}(\mu) = -1.88$ from Liu et al. 2012 Table VI, matching `uchpt.py`) and $\mathcal{O}(p^2)$ chiral potential $V_{ij}(s)$ using Liu et al. (2012) LECs ($h_0..h_5$, $F = 92.21\;\text{MeV}$). Sheet-II continuation uses the exact branch-cut-consistent momentum $q_r(s) = i\sqrt{(s_+ - s)(s - s_-)}/(2\sqrt{s})$ so $G_i^{\rm II}(s + i0) = G_i^{\rm I}(s + i0) + 2 i \rho_i(s)$ holds across the entire real cut.

The S-wave weak production form-factor vector is
$$\vec{f}_S^{(0^+/1^+)}(M_X^2) = \left[1 - V(M_X^2) G(M_X^2)\right]^{-1} \vec{c}\,, \qquad \vec{c} = \left(\sqrt{\tfrac{3}{2}},\, \tfrac{1}{\sqrt{6}},\, 1\right)^T,$$
with isospin projection $\sqrt{2/3}$ onto $B^+ \to (D^{(*)-}\pi^+)_S\ell^+\nu$ (so tree-level $D^-\pi^+ : D^0\eta : D_s^- K^+ = 1 : 1/\sqrt{6} : 1$). For the $1^+$ HQSS partners, `scale_mode="fixed"` (default) keeps the $0^+$ mass-rescaled $h_i$ couplings fixed to reproduce Du et al. (2017) to $<0.9\;\text{MeV}$; `scale_mode="hqss"` rescales the heavy-meson mass factor and is retained as an explicit systematic.

**Verification vs. literature** (from `data/summary_results.json`):

| Check | Our value | Literature value |
|---|---|---|
| $D_{s0}^*(2317)$ bound pole [MeV] | `2315.28` ($|g|=[9.53, 7.48]\;\text{GeV}$) | `2315 +18/-28` (arXiv:1610.06727) |
| $D_0^*(2100)$ pole [MeV] | `2104.68 - 102.23i` ($|g|=[9.42, 1.83, 4.41]$) | `2105 - 102i`, `[9.4, 1.8, 4.4]` (arXiv:1610.06727) |
| $D_0^*(2450)$ pole [MeV] | `2451.17 - 134.00i` ($|g|=[4.99, 6.33, 12.80]$) | `2451 - 134i`, `[5.0, 6.3, 12.8]` (arXiv:1610.06727) |
| $D_{s1}(2460)$ pole (`fixed`) [MeV] | `2455.83` (`hqss`: `2472.87`) | `2456 +15/-21` (arXiv:1712.07957) |
| $D_1(2250)$ pole (`fixed`) [MeV] | `2247.09 - 107.14i` (`hqss`: `2252.71 - 116.63i`) | `2247 - 107i` (arXiv:1712.07957) |
| $D_1(2550)$ pole (`fixed`) [MeV] | `2555.92 - 203.53i` (`hqss`: `2620.18 - 128.68i`) | `2555 - 203i` (arXiv:1712.07957) |
| $a_0(0,1/2)\;D\pi$ [fm] | `+0.3716` | `0.37 +0.03/-0.02` (arXiv:1208.4535) |
| $a_0(1,0)\;DK$ [fm] | `-0.8381` | `-0.84 +0.17/-0.22` (arXiv:1208.4535) |
| $a_0(0,3/2)\;D\pi$ [fm] | `-0.1018` | `-0.100(2)` (arXiv:1208.4535) |
| $a_0(-1,1)\;D\bar{K}$ [fm] | `-0.2081` | `-0.20(1)` (arXiv:1208.4535) |
| $a_0(2,1/2)\;D_s K$ [fm] | `-0.1949` | `-0.18(1)` (arXiv:1208.4535) |
| $a_0(1,1)\;D_s\pi$ [fm] | `+0.0044` | `-0.002(1)` (arXiv:1208.4535) |
| $a_0(-1,0)\;D\bar{K}$ [fm] | **`+1.4740`** (virtual pole at `2341.3 MeV`) | **`0.84(15)`** (arXiv:1208.4535); virtual pole `2342 +13/-41 MeV` (arXiv:1610.06727) |
| Coupled-channel unitarity max residual ($\sqrt{s}=2.10, 2.43, 2.60, 3.00\;\text{GeV}$) | `2.52e-15` ($0^+$), `1.37e-15` ($1^+$) | `0` (exact) |
| $0^+$ Adler zero shift ($T_{11}$ vs $s_{\rm LO} = M_D^2 - M_\pi^2$) | `0.0481%` (`s_zero = 3.4692` vs `3.4676 GeV^2`) | `< 0.1%` (arXiv:2509.12133: `"less than 1 per mille"`) |

*Honest discrepancy*: Our $a_0(-1,0) = +1.474\;\text{fm}$ matches the virtual-state pole of Albaladejo et al. (2016) (`2341.3` vs `2342 MeV`), which sits only $\sim 20\;\text{MeV}$ below $D\bar{K}$ threshold and naturally implies $a_0 \approx 1.4\text{--}1.5\;\text{fm}$, whereas Liu et al. (2012) Table VII quotes `0.84(15) fm` (different $m_\pi$/$a(\mu)$ or pole proximity in their table). The $(-1,0)$ sector does not enter our $B \to D^{(*)}\pi\pi / D^{(*)}\eta$ predictions.

### 2.2 HQET $B \to D^{(*,**)}\ell\nu$ Form Factors (`hqet_formfactors.py`)

We implement BLR (2017, arXiv:1711.03110) Approximation C at $\mathcal{O}(\Lambda_{\rm QCD}/m_{c,b}, \alpha_s)$ for $D_0^*, D_1', D_1, D_2^*$ (with full published parameter correlation matrices), and BLPR (2017, arXiv:1703.05330) for $B \to D^{(*)}\ell\nu$ (exact $C_\Gamma(w)$ matching functions).

| Check | Our value | Literature value |
|---|---|---|
| HQ limit $R_{3/2} = \Gamma(D_2^*)/\Gamma(D_1)$ | `1.6658` | `1.67 ± 0.09` (arXiv:1711.03110) |
| HQ limit $R_{1/2} = \Gamma(D_0^*)/\Gamma(D_1')$ | `0.9799` | `0.88 ± 0.07` (arXiv:1711.03110) |
| Approx C $R(D_0^*), R(D_1'), R(D_1), R(D_2^*)$ | `0.0811, 0.0522, 0.0990, 0.0696` | `0.08, 0.05, 0.10, 0.07` (arXiv:1711.03110) |
| Approx C $\mathcal{B}(B^+ \to D_0^*, D_1', D_1, D_2^*\,\ell^+\nu)$ [%] | `0.505, 0.314, 0.787, 0.324` | consistent with BLR Fig./Table |
| $\mathcal{B}(B^0 \to D^-\ell^+\nu)$ / $\mathcal{B}(B^0 \to D^{*-}\ell^+\nu)$ [%] | `2.273` / `4.958` | `2.21(6)` / `4.90(12)` (HFLAV 2024) |
| QCD EOM residuals at $w=1.2$ ($D_0^*, D_1', D_1, D_2^*$) | `0.0466, 0.0250, 0.0393, 0.0246` | $\mathcal{O}(\Lambda^2/m_c^2, \alpha_s\Lambda/m_c)$ |

### 2.3 Dipion GKPY Omnès Functions, $\rho$–$\omega$ Mixing, and Coupled $\pi\pi$–$K\bar{K}$ (`dipion_omnes.py`)

We implement the GKPY (2011, arXiv:1102.2183) CFD phase shifts $\delta_0^{(0)}(s), \delta_0^{(2)}(s), \delta_1^{(1)}(s)$, once-subtracted Omnès functions $\Omega_l^I(s) = \exp\!\left[\frac{s}{\pi}\int_{4m_\pi^2}^{\Lambda^2}\frac{\delta_l^I(s')}{s'(s'-s-i\epsilon)}ds'\right]$ with $\rho$–$\omega$ mixing factor $G_\omega(s)$, and a 2-channel Oller–Oset $\pi\pi$–$K\bar{K}$ $T$-matrix ($a_{\rm sub} = -1.28$).

- **GKPY benchmarks**: $\delta_0^{(0)}(M_K) = 39.14^\circ$ (lit. $39.1\pm0.6^\circ$), $\delta_0^{(2)}(M_K) = -8.19^\circ$ (lit. $-8.2\pm0.6^\circ$), $\delta_0^{(0)}(0.8\;\text{GeV}) = 85.22^\circ$ (lit. $85.2\pm0.5^\circ$), $\delta_1^{(1)}(M_\rho) = 90.00^\circ$.
- **Watson theorem phase error**: max $|\arg(\Omega_0^0 e^{-i\delta_0^0})| = 3.29\times 10^{-17}\;\text{rad}$ and max $|\arg(\Omega_1^1 e^{-i\delta_1^1})| = 1.51\times 10^{-17}\;\text{rad}$ across $\sqrt{s} \in \{0.35, 0.50, 0.77, 0.90\}\;\text{GeV}$. (Note: `dipion_omnes.py:260` emits a benign `scipy` `IntegrationWarning` when `eval_exact` is evaluated below $s_{\rm th}$ inside `quad`, with no impact on the $\le 3.3\times 10^{-17}\;\text{rad}$ phase accuracy.)
- **Omnès cutoff convergence** ($\Lambda = 4, 6, 10, 16\;\text{GeV}$): $|\Omega_0^0(0.5^2)| = 2.32418, 2.32399, 2.32395, 2.32395$; $|\Omega_1^1(M_\rho^2)| = 5.96029, 5.96002, 5.95997, 5.95996$ (converged to $10^{-5}$ at $\Lambda = 10\;\text{GeV}$).
- **2-channel $\pi\pi$–$K\bar{K}$ vs. single-channel GKPY $\Omega_0^0$** (all normalized to `1.0` at $m_{\pi\pi}=0.50\;\text{GeV}$):

| $m_{\pi\pi}$ [GeV] | 0.35 | 0.50 | 0.70 | 0.90 | 0.98 | 1.00 | 1.05 | 1.12 |
|---|---|---|---|---|---|---|---|---|
| $|\Omega_0^0|$ (GKPY 1-ch) | 0.774 | 1.000 | 1.269 | 2.903 | **8.399** | 5.342 | 2.421 | 1.400 |
| $|T_{11}^{\pi\pi\to\pi\pi}|$ (2-ch) | 0.444 | 1.000 | 1.174 | 1.103 | **0.663** | 0.642 | 0.873 | 0.964 |
| $|T_{21}^{K\bar{K}\to\pi\pi}|$ (2-ch) | 0.438 | 1.000 | 1.353 | 2.161 | **5.513** | 2.925 | 1.575 | 1.093 |

This illustrates the standard $f_0(980)$ coupled-channel effect: single-channel $|\Omega_0^0|$ peaks sharply near $2M_K$ ($\delta_0^0$ jumps through $\pi$), $|T_{11}|$ develops a dip from destructive $\sigma$–$f_0(980)$ interference, while a strangeness source $|T_{21}|$ peaks at $f_0(980)$. For $D_1(2420) \to D\pi\pi$, $m_{\pi\pi}^{\max} = 0.555\;\text{GeV} \ll 2M_K$, so single-channel GKPY is fully controlled; for non-$D_1$ $B \to D^{(*)}\pi\pi\ell\nu$, the 2-channel description becomes essential above $m_{\pi\pi} \approx 0.90\;\text{GeV}$.

---

## 3. Part A: $B \to D^{(*)}\pi\pi\ell\nu$

### 3.1 Five-Body Kinematics, Lorentz/Helicity Structure, and Exact Phase-Space / Narrow-Width Checks

Following arXiv:2502.20960, a 5-body decay $B(p_B) \to D^{(*)}(p_D)\pi(p_1)\pi(p_2)\ell(p_\ell)\nu(p_\nu)$ is parametrized by $(q^2, M_X^2, s, t, \Omega_\ell, \Omega_X)$ with $q = p_\ell + p_\nu$, $p_X = p_D + p_1 + p_2$, $s = (p_1+p_2)^2$, $t = (p_D+p_1)^2$, $u = M_X^2 + M_D^2 + 2m_\pi^2 - s - t$. The weak current $\langle D^{(*)}\pi_1\pi_2 | V_\mu - A_\mu | B\rangle$ splits into:
1. **Sequential $B \to D_1(2420)/D_2^*(2460)\ell\nu$ followed by $T^\mu \to S\pi \to H\pi\pi$**, where the $B \to T$ weak matrix element is given by BLR (2017) and the strong $T \to H\pi\pi$ decay follows the Falk–Luke (1992) HHChPT vertices $\mathrm{Tr}[\bar{S} T^\mu A_\mu \gamma_5]$ and $\mathrm{Tr}[\bar{H} S \not{A}\gamma_5]$ with external $(2M_i)(2M_f)$ factored into the phase-space prefactor and the intermediate $S$-propagator replaced by the **HQET-normalized ($\mathcal{O}(M_H^0)$) two-pole coupled-channel UChPT kernel** $P_S^{\rm UChPT}(t) = T_{11}^{(0^+/1^+)}(t)/(200\,M_H E_\pi^{\rm cm}(t))$ (cross-checked against the exact dimensionless Watson unitarized production amplitude $[1 - V(t)G(t)]^{-1}_{11}$ and the HQET-normalized single-BW propagator $2 M_R/(t - M_R^2 + i M_R \Gamma(t))$).
2. **Nonresonant HHChPT Weinberg–Tomozawa (WT) + contact terms** and direct dipion $I=0$ S-wave ($\sigma/f_0(500) + f_0(980)$) and $I=1$ P-wave ($\rho(770)$ with $\rho$–$\omega$ mixing), constrained to Belle 2022 and BaBar 2015.

**Exact kinematic & symmetry verifications**:
- **Massless 5-body phase-space volume** ($16^4$ Gauss–Legendre): $\Phi_5^{\rm num}(1) = 7.01561\times 10^{-11}$ vs. analytic $1/[288(4\pi)^7] = 7.01679\times 10^{-11}$ (**relative error `1.68e-4`**).
- **Narrow-width limit** ($\Gamma_R = 0.5\;\text{MeV}$, $\tan$-mapped cutoff $\pm 500\Gamma_R$, exact truncated fraction $\frac{2}{\pi}\arctan(500) = 0.998727$):
  - $D_1$: `0.78628%` vs. 3-body exact `0.78727%` (**rel. diff vs. truncated `1.80e-5`**, vs. full `1.26e-3`).
  - $D_2^*$: `0.32333%` vs. 3-body exact `0.32374%` (**rel. diff vs. truncated `3.72e-6`**, vs. full `1.27e-3`).
- **Exact HQSS $3:1:2$ limit** (verified by Dirac traces to 15 digits and Dalitz integration with constant propagator):
  - For $t = (p_D + p_1)^2 = (P_X - p_2)^2$, the $t$-channel diagram $T \to S(p_D+p_1)+\pi_2 \to H+\pi_1+\pi_2$ emits $\pi_2$ in the $P$-wave ($\mathbf{p}_2$) and $\pi_1$ in the $S$-wave ($E_1$), giving exact Falk–Luke (1992) Eq. (4.5) kinematics $\mathbf{F}_t = E_1 P(t)\mathbf{p}_2$ and $\mathbf{F}_u = E_2 P(u)\mathbf{p}_1$.
  - Spin-averaged $|\mathbf{F}_t|^2 / (E_1^2 |\mathbf{p}_2|^2 |P(t)|^2) = \tfrac{2}{9}\;(D_1\to D),\; \tfrac{1}{9}\;(D_1\to D^*),\; \tfrac{1}{3}\;(D_2^*\to D^*)$, giving **`2.000000 : 1.000000 : 3.000000`**, and $D_2^* \to D_0^*$ vanishes identically.
  - Cross term $\mathrm{Re}(\mathbf{F}_t\cdot\mathbf{F}_u^*)/(|\mathbf{F}_t||\mathbf{F}_u|) = (\mathbf{p}_1\cdot\mathbf{p}_2)/(|\mathbf{p}_1||\mathbf{p}_2|)\,\mathrm{Re}(P(t)P^*(u))/(|P(t)||P(u)|)$ for all three channels.
- **Exact soft-pion WT theorem** (for $M_{\rm WT}(p_1,p_2) = \frac{1}{2F^2}\left[\frac{v'\cdot(p_1-p_2)}{v'\cdot(p_1+p_2)} - \frac{v\cdot(p_1-p_2)}{v\cdot(p_1+p_2)}\right]$ at $w=1.25$): generic value `-20.652 GeV^-2`; soft limits $p_1 \to 10^{-8}p_1$: `5.49e-7`; $p_2 \to 10^{-8}p_2$: `1.51e-6`; zero-recoil $w=1$: `0.0`; $I_{\pi\pi}=1$ antisymmetry $M(p_1,p_2)+M(p_2,p_1)$: `0.0`.

### 3.2 Exact Coherent SU(2) Isospin Formula (and Note on Falk & Luke 1992)

For $T(I=1/2) \to S(I=1/2)\pi \to H(I=1/2)\pi\pi$ with no $I=3/2$ charmed states, writing the two pion-emission orderings as $F_t$ and $F_u$ gives:
- $A(D_1^0 \to D^0 \pi^-\pi^+) = F_t$ (only one ordering avoids an $I=3/2$ $D_0^{*--}$),
- $A(D_1^0 \to D^0 \pi^0\pi^0) = \frac{1}{2}(F_t + F_u)$ (identical-particle factor $\frac{1}{2}$ in rate),
- $A(D_1^0 \to D^+ \pi^-\pi^0) = \frac{1}{\sqrt{2}}(F_u - F_t)$ (and symmetrically for $D_1^+ \to D^+\pi^+\pi^-, D^+\pi^0\pi^0, D^0\pi^+\pi^0$).

Defining $\rho_{\rm int} \equiv \int \mathrm{Re}(F_t F_u^*) d\Phi_3 / \int |F_t|^2 d\Phi_3 \in [-1, 1]$ yields the **exact** coherent ratios:
$$D^0\pi^+\pi^- : D^0\pi^0\pi^0 : D^+\pi^-\pi^0 \;=\; 1 : \tfrac{1}{4}(1+\rho_{\rm int}) : (1-\rho_{\rm int}), \qquad f_{\pi\pi}(\rho_{\rm int}) = \frac{9}{4} - \frac{3}{4}\rho_{\rm int}.$$
Checks: pure $I_{\pi\pi}=0$ ($\rho_{\rm int}=+1$) $\Rightarrow 1 : \tfrac{1}{2} : 0$, $f_{\pi\pi} = \tfrac{3}{2}$; pure $I_{\pi\pi}=1$ ($\rho_{\rm int}=-1$) $\Rightarrow 1 : 0 : 2$, $f_{\pi\pi} = 3$; incoherent ($\rho_{\rm int}=0$) $\Rightarrow 1 : \tfrac{1}{4} : 1$, $f_{\pi\pi} = \tfrac{9}{4}$.

*Note on Falk & Luke (1992), `hep-ph/9206241`, Sec. 4*: After Eq. (4.7) (`\eqn\thewidth`), the paper drops the cross term ($\rho_{\rm int}=0 \Rightarrow \Gamma(D^+\pi^-\pi^0) = \Gamma(D^0\pi^+\pi^-)$) **and** states that $I=0$ $\pi^0\pi^0$ is forbidden ($\rho_{\rm int}=-1$), concluding the full rate is $2\Gamma_{\pi^-\pi^0}$. Those two statements are mutually inconsistent: $\rho_{\rm int}=-1$ forces $\Gamma(D^+\pi^-\pi^0)=2\Gamma(D^0\pi^+\pi^-)$ ($f_{\pi\pi}=3$), whereas $\rho_{\rm int}=0$ gives $\Gamma(D^0\pi^0\pi^0)=\frac{1}{4}\Gamma(D^0\pi^+\pi^-)\neq 0$ ($f_{\pi\pi}=9/4$). Our exact coherent evaluation retains both the cross term and the $\pi^0\pi^0$ mode.

### 3.3 Two-Pole Coupled-Channel UChPT vs. Single-BW Falk–Luke (HQET Normalization & Exact Kinematics)

Auditing `d_pipi_4body.py` against Belle 2004's upper limits uncovered two physical defects in the unrevised sequential calculation:
1. **Heavy-meson HQET normalization**: Because the 3-body decay prefactor $\frac{M_f}{64\pi^3 M_i^2 f_\pi^4}$ already extracts the external relativistic factor $(2M_i)(2M_f)$, the intermediate $S$-wave kernel must scale as $\mathcal{O}(M_H^0)$. In Liu et al. (2012), $T_{11}^{\rm rel}(t)$ scales as $2 M_H E_\pi^{\rm cm}$ (verified by $|g_{D^*\pi}|/|g_{D\pi}| = 10.144/9.424 = 1.0764 = M_{D^*}/M_D$ and $V_{11}^{\rm rel}/(2 M_H E_\pi^{\rm cm}) \to -113\;\text{GeV}^{-2}$ as $M_H\to\infty$), while a relativistic Breit–Wigner $1/(t - M_R^2 + i M_R\Gamma)$ scales as $1/(2 M_R)$. Enforcing $P_S^{\rm UChPT}(t) = T_{11}(t)/(200\,M_H E_\pi^{\rm cm}(t))$ — which agrees to $\le 1.3\%$ with the exact dimensionless Watson unitarized production factor $[1 - V(t)G(t)]^{-1}_{11}$ — and $2 M_R/(t - M_R^2 + i M_R\Gamma(t))$ in single-BW removes a spurious $(M_{D^*}/M_D)^2/(M_{D_0^*}/M_{D_1'})^2 = 1.27\times$ inflation in UChPT/BW.
2. **Falk–Luke sequential pion kinematics**: With $t = (p_D + p_1)^2 = (P_X - p_2)^2$, the $t$-channel decay $T \to S(p_D+p_1)+\pi_2 \to H+\pi_1+\pi_2$ emits $\pi_2$ first in the $P$-wave ($\mathbf{p}_2$) and $\pi_1$ second in the $S$-wave ($E_1$), giving $\mathbf{F}_t = E_1 P(t)\mathbf{p}_2$ and $\mathbf{F}_u = E_2 P(u)\mathbf{p}_1$ (matching Falk & Luke 1992 Eq. (4.5)). The unrevised code had swapped $(\mathbf{p}_2, E_1) \leftrightarrow (\mathbf{p}_1, E_2)$, which at the lower $0^+$ pole $D_0^*(2105)$ suppressed the rate by $1/1.22$ while at the lower $1^+$ pole $D_1(2247)$ inflated it by $1/0.562 = 1.78\times$ — spuriously inflating UChPT's $R_1$ by $+18.7\%$ (`0.0362 -> 0.0305`) and $R_2$ by $+12.5\%$ (`0.2784 -> 0.2475`) while slightly lowering single-BW's $R_1$ (`0.0181 -> 0.0191`).

Together with consistent one-iteration Khuri–Treiman $\pi\pi$ FSI across all three modes (Sec. 3.4), these corrections reduce the unrevised UChPT/single-BW enhancement from `2.53× / 2.02×` (`0.0418 / 0.0165` and `0.3222 / 0.1595`) to a modest **`1.49× / 1.30×`** (`fixed`+KT vs. single-BW+KT; `1.30× / 1.13×` `hqss`+KT; `1.60× / 1.37×` no-KT). With Liu 2012 parameter uncertainty propagated via 60 MC draws:

| Channel / Ratio | UChPT `fixed` + KT ($p=2$) | UChPT `fixed` (no KT) | UChPT `hqss` + KT | Watson $[1{-}VG]^{-1}_{11}$ + KT | Single-BW HQET + KT (no KT) |
|---|---|---|---|---|---|
| $D_1(2420)\to D\pi\pi$: $\rho_{\rm int}$ / $f_{\pi\pi}$ | — / `2.2963 ± 0.0378` | `-0.1116` / `2.3337 ± 0.0048` | — / `2.2963` | — / `2.2912` (no-KT `2.3340`) | — / `2.3528` (`-0.1129` / `2.3347`) |
| $D_1(2420)\to D^*\pi\pi$: $\rho_{\rm int}$ / $f_{\pi\pi}$ | — / `2.2695 ± 0.0503` | `-0.0959` / `2.3220 ± 0.0027` | — / `2.2707` | — / `2.2679` (no-KT `2.3226`) | — / `2.2837` (no-KT `2.3262`) |
| $D_2^*(2460)\to D^*\pi\pi$: $\rho_{\rm int}$ / $f_{\pi\pi}$ | — / `2.2757 ± 0.0503` | `-0.0995` / `2.3246 ± 0.0036` | — / `2.2788` | — / `2.2732` (no-KT `2.3254`) | — / `2.3016` (no-KT `2.3291`) |
| $\Gamma(D_1\to D^*\pi^+\pi^-)/\Gamma(D_1\to D\pi^+\pi^-)$ | **`0.0296 ± 0.0024`** | `0.0305` (coupled src `0.0314`) | `0.0257` | `0.0299` (no-KT `0.0310`) | **`0.0198`** (`0.0191`; `1.49×` smaller) |
| $\Gamma(D_2^*\to D^*\pi^+\pi^-)/\Gamma(D_1\to D\pi^+\pi^-)$ | **`0.2416 ± 0.0183`** | `0.2475` (coupled src `0.2573`) | `0.2104` | `0.2398` (no-KT `0.2459`) | **`0.1859`** (`0.1804`; `1.30×` smaller) |

**Qualified two-pole enhancement**: With all three physical corrections applied, the lower $1^+$ pole $D_1(2247 - 107i)$ still enhances $D^*\pi\pi/D\pi\pi$ moderately by **`1.49×`** ($D_1$; `1.30×` `hqss`, `1.60×` no-KT) and **`1.30×`** ($D_2^*$; `1.13×` `hqss`, `1.37×` no-KT) over HQET-normalized single-BW $D_0^*(2318)/D_1'(2427)$. A Cauchy pole-by-pole decomposition (`check_pole_by_pole_decomposition`) confirms the physical origin of this enhancement: HQSS holds to `0.07%` in the lower-pole residues ($|g_{1^+,\rm lo}|/M_{D^*} = 5.051$ vs. $|g_{0^+,\rm lo}|/M_D = 5.047$), the higher poles ($2451/2556\;\text{MeV}$) contribute $<0.8\%$ individually, and a pure lower-pole Breit–Wigner at $D_0^*(2105-102i)/D_1(2247-107i)$ (matching the chiral Adler-zero cancellation of $1/E_{\rm cm}$) reproduces the full coupled-channel UChPT ratios to within `2.2–3.4%` (`0.0295` vs. `0.0305` and `0.2421` vs. `0.2475`). Additional subleading kinematic checks (`check_isospin_mass_and_recoil_systematics`) confirm that using physical charged/neutral meson masses ($m_{\pi^\pm}, m_{\pi^0}, M_{D^{(*)0}}, M_{D^{(*)+}}$) shifts $R_1$ by `-2.7%`, $R_2$ by `-2.0%`, and $f_{\pi\pi}$ by `-0.037` ($D_1^0\to D$) / `+0.028` ($D_1^0\to D^*$, where $D^{*0}\pi^0\pi^0/D^{*0}\pi^+\pi^-$ gains `+16.3%` from $2(m_{\pi^+}-m_{\pi^0})=9.2\;\text{MeV}$), while replacing $D_1$-rest-frame $E_1$ with covariant $S$-rest-frame $E_1^* = v_S\cdot p_1$ shifts $R_1$ by `+1.2%` and $R_2$ by `+1.0%` — all well inside our quoted uncertainty budgets. As shown in Section 3.5, while these corrections bring $D_1$ via Belle 2004's $D^0\pi^+\pi^-$ reference below `<0.06 × 10^{-4}` and bring the `hqss` variant below both Belle 2004 $B^-$ limits, the nominal `fixed` pure-sequential benchmark remains at the upper edge (`1.1–1.4×`) of Belle 2004's limits anchored to Belle 2003 $D^{*+}\pi^-$ / $D^+\pi^-$ and should be treated as an **upper-end pure-sequential benchmark** subject to $\mathcal{O}(\Lambda_{\rm QCD}/m_c)$ $D_1$–$D_1'$ mixing and possible non-sequential $D\sigma/D\rho$ admixture. Using single-BW to fit Belle 2022 yields $|f'| = 2.280$ vs. Falk–Luke NRQM `0.866`.

**Dalitz quadrature convergence** (`D1->D` and `D2*->D*`, corrected HQET-normalized UChPT, no-KT):

| $(n_s, n_t)$ | `D1->D` $f_{\pi\pi}$ | `D1->D` $\rho_{\rm int}$ | $\Gamma(D_2^*\to D^*\pi^+\pi^-)/\Gamma(D_1\to D\pi^+\pi^-)$ |
|---|---|---|---|
| (16, 14) | 2.333706 | -0.111608 | 0.247482 |
| (24, 20) | 2.333720 | -0.111626 | 0.247483 |
| **(36, 32)** (used) | **2.333724** | **-0.111631** | **0.247483** |
| (48, 40) (1 step beyond) | 2.333725 | -0.111633 | 0.247483 |

### 3.4 Exact Orthogonal One-Iteration Khuri–Treiman $\pi\pi$ FSI on $D_1\to D\pi\pi$ and $D_1/D_2^*\to D^*\pi\pi$

In the $D_1/D_2^*$ rest frame, defining $\mathbf{P} = \mathbf{p}_1 + \mathbf{p}_2 = -\mathbf{p}_D$ and $\mathbf{q} = \mathbf{p}_1 - \mathbf{p}_2$, the exact corrected Falk–Luke tree amplitudes $\mathbf{F}_t = a_t\mathbf{p}_2$, $\mathbf{F}_u = a_u\mathbf{p}_1$ ($a_t = E_1 P(t)$, $a_u = E_2 P(u)$) decompose as
$$\mathbf{S}_{\rm tree} = \tfrac{1}{2}(a_t\mathbf{p}_2 + a_u\mathbf{p}_1) = \tfrac{1}{4}(a_t+a_u)\,\mathbf{P} - \tfrac{1}{4}(a_t-a_u)\,\mathbf{q}, \qquad \mathbf{A}_{\rm tree} = \tfrac{1}{2}(a_t\mathbf{p}_2 - a_u\mathbf{p}_1) = -\tfrac{1}{4}(a_t+a_u)\,\mathbf{q} + \tfrac{1}{4}(a_t-a_u)\,\mathbf{P}.$$
Decomposing orthogonally relative to $\hat{\mathbf{P}}$ (so $\mathbf{S}_\perp\cdot\mathbf{P} \equiv 0$, since a spin-0 $\pi\pi$ S-wave has helicity $\lambda=0$ along $\mathbf{P}$ only), the exact $I=0$ S-wave inhomogeneity **retains** the even-in-$\cos\theta_\pi$ longitudinal term $-\frac{1}{4}(a_t-a_u)(p_1^2 - p_2^2)/|\mathbf{P}|^2$ (previously omitted as `cross_feed`, whose relative magnitude is `0.10–0.62`):
$$\hat{M}_0(s) = \tfrac{1}{2}\int_{-1}^{1}\frac{\mathbf{S}_{\rm tree}\cdot\mathbf{P}}{|\mathbf{P}|^2}\,d\cos\theta_\pi = \tfrac{1}{2}\int_{-1}^{1}\!\left[\tfrac{1}{4}(a_t+a_u) - \tfrac{1}{4}(a_t-a_u)\frac{p_1^2 - p_2^2}{|\mathbf{P}|^2}\right]d\cos\theta_\pi,$$
while the $I=1$ P-wave projection uses $\hat{M}_1^{\rm proj}(s) = \int_{-1}^1 [\mathbf{A}_{\rm tree}\cdot(-\mathbf{q})]\,dz / \int_{-1}^1 |\mathbf{q}|^2\,dz$ (cross-checked against transverse `perp` and isotropic `iso` projections, which agree on $R_1, R_2$, and $f_{\pi\pi}$ to $\le 1.2\%$). Both feed the once-subtracted inhomogeneous Omnès integral ($\Delta M_l^I(0)=0$, preventing tree-level double counting):
$$\Delta M_l^I(s) = \Omega_l^I(s)\,\frac{s}{\pi}\int_{4m_\pi^2}^{L_{\rm end}^2}\frac{\sin\delta_l^I(s')\,\hat{M}_l^I(s')}{|\Omega_l^I(s')|\,s'\,(s'-s-i\epsilon)}\,ds',$$
giving $\mathbf{S}_{\rm corr} = \mathbf{S}_{\rm tree} + \Delta M_0\mathbf{P}$ and $\mathbf{A}_{\rm corr} = \mathbf{A}_{\rm tree} - \Delta M_1\mathbf{q}$. Because the $D^{(*)}\pi$ unitary cut already opens in $t$ and $u$, $\hat{M}_0(s)$ is complex ($\arg\hat{M}_0 \in [-155.9^\circ, -109.3^\circ]$ in $D_1\to D\pi\pi$), so a single KT iteration does not restore $\arg(\hat{M}_0+\Delta M_0)=\delta_0^0$ (full multi-iteration coupled 3-body KT equations are required for that).

- **Exact Schwarz discontinuity check** at $s_{\rm mid} = 0.1920\;\text{GeV}^2$: relative residual `1.43e-16` ($I=0$) and `0.0` ($I=1$) for $p=2,\;\Lambda_{\rm KT}=1.4\;\text{GeV}$ (`1.43e-16` / `1.20e-16` sharp).
- **Exact SU(2) isospin sum rule**: `f_pipi` matches `f_pipi_check = (3*I_00 + 1.5*I_m0)/I_pm` to 15 digits across all modes (`2.2962542745435264` vs `2.296254274543527` for $D_1\to D\pi\pi$ $p=2$).
- **Tail-continuation and projection sensitivity** for $D_1\to D\pi\pi$ (relative to `no_KT`: $f_{\pi\pi} = 2.3337$):

| Case | $\sqrt{L_{\rm end}}$ [GeV] | Tail $(s_{\max}/s)^p$ | $\Delta\Gamma_{\pi^+\pi^-}$ [%] | $\Delta\Gamma_{00}$ [%] | $\Delta\Gamma_{-0}$ [%] | $\Delta\Gamma_{\rm tot}$ [%] | $f_{\pi\pi}$ | $00/\pi^+\pi^-$ | $-0/\pi^+\pi^-$ |
|---|---|---|---|---|---|---|---|---|---|
| `sharp_smax` (no tail) | 0.555 | none | +1.72 | +4.30 | -0.33 | +0.99 | **2.3169** | 0.2277 | 1.0892 |
| `p4_1p4GeV` | 1.40 | $p=4$ | +10.54 | +15.95 | +6.22 | +9.00 | 2.3011 | 0.2330 | 1.0681 |
| `p2_1p0GeV` | 1.00 | $p=2$ | +15.10 | +21.87 | +9.69 | +13.17 | 2.2945 | 0.2352 | 1.0594 |
| **`p2_1p4GeV` (nominal)** | **1.40** | **$p=2$** | **+15.14** | **+21.61** | **+9.97** | **+13.30** | **2.2963** | **0.2346** | **1.0617** |
| `p2_2p0GeV` | 2.00 | $p=2$ | +15.11 | +21.50 | +10.01 | +13.29 | 2.2967 | 0.2344 | 1.0623 |
| `p1_1p4GeV` | 1.40 | $p=1$ | +19.74 | +26.16 | +14.61 | +17.91 | 2.2980 | 0.2340 | 1.0640 |
| `p2_1p4GeV_P1perp` | 1.40 | $p=2$ ($P_1'$) | +13.48 | +21.61 | +6.99 | +11.16 | 2.2860 | 0.2380 | 1.0480 |
| `p2_1p4GeV_P1iso` | 1.40 | $p=2$ (iso) | +13.84 | +21.61 | +7.63 | +11.63 | 2.2882 | 0.2373 | 1.0510 |

- **Consistent extension to $D_1\to D^*\pi\pi$ and $D_2^*\to D^*\pi\pi$** (Schwarz residuals $\le 2.35\times 10^{-16}$, SU(2) sum rule exact to 15 digits):
  - $D_1\to D^*\pi^+\pi^-$: $\Delta\Gamma_{\pi^+\pi^-} = +4.27\%$ (`sharp`), $+8.80\%$ ($p=4$), **$+11.51\%$** ($p=2$, nominal), $+14.65\%$ ($p=1$); $f_{\pi\pi} = 2.2922$ (`sharp`) to `2.2695` ($p=2$, down from `2.3220` no-KT).
  - $D_2^*\to D^*\pi^+\pi^-$: $\Delta\Gamma_{\pi^+\pi^-} = +3.99\%$ (`sharp`), $+9.33\%$ ($p=4$), **$+12.42\%$** ($p=2$, nominal), $+15.87\%$ ($p=1$); $f_{\pi\pi} = 2.2969$ (`sharp`) to `2.2757` ($p=2$, down from `2.3246` no-KT).
  - Across all continuations, $f_{\pi\pi}$ stays tightly constrained within `2.2860–2.3169` ($D$, full spread `0.0375` incl. `no_KT`) and `2.2640–2.2969` ($D^*$, full spread `0.0501` incl. `no_KT`), both propagated into `err_f_seq_D = 0.0378` and `err_f_seq_Ds = 0.0503`, while $R_1$ and $R_2$ shift gently from `0.0305 -> 0.0296` (`-3.2%`) and `0.2475 -> 0.2416` (`-2.4%`). (At full $(36,32)$, `p2_1p4GeV` gives `+15.15% / +21.63% / +9.98% / +13.30%`, `f_pipi = 2.2963`.)

### 3.5 Confrontation with Belle 2004 Upper Limits & Fig. 2a Spectrum, Exact $D_1$–$D_1'$ Mixing Theorem, and Updated Gap Impact

Anchoring $|g_{\rm eff}|^2$ to Belle 2022 (`arXiv:2211.09833`: $\mathcal{B}(B^+\to D_1(\to D^0\pi^+\pi^-)\ell^+\nu) = (0.105\pm0.014)\%$, $\mathcal{B}(B^+\to D_1(\to D^{*-}\pi^+)\ell^+\nu) = (0.249\pm0.027)\%$) and arXiv:2605.03021 ($\mathcal{B}(B^+\to D_2^{*0}(\to D^-\pi^+)\ell^+\nu) = (1.71\pm0.15)\times 10^{-3}$), using PDG 2024's $\Gamma(D_2^*\to D\pi)/\Gamma(D_2^*\to D^*\pi) = 1.52 \pm 0.14$ with self-consistent $D_2^*$ total width ($\mathcal{B}(D_2^{*0}\to D^-\pi^+) = 0.3774$; Blatt–Weisskopf $q_0 = 0.35 / 0.50\;\text{GeV}$ give `0.4163 / 0.4409`):

- **Revised pure-sequential $D_1, D_2^*$ branching fractions** (HQET-normalized corrected UChPT `fixed` + exact KT $p=2$): $\mathcal{B}(D_1\to D^*\pi) = 60.1\%$, $\mathcal{B}(D_1\to D\pi\pi) = 38.8\%$ ($D^0\pi^+\pi^-$: $16.89\%$), $\mathcal{B}(D_1\to D^*\pi\pi) = 1.13\%$ ($D^{*0}\pi^+\pi^-$: $0.50\%$), $\mathcal{B}(D_2^*\to D^*\pi\pi) = 6.15\%$ ($D^{*0}\pi^+\pi^-$: $2.70\%$).
- **Confrontation with Belle 2004 (`arXiv:hep-ex/0410091`, Table I) 90% CL upper limits**:
  Belle 2004 measured $\mathcal{B}(B^-\to D_1^0\pi^-, D_1^0\to D^0\pi^+\pi^-) = (1.85 \pm 0.29 \pm 0.35^{+0.0}_{-0.46})\times 10^{-4}$ and $\mathcal{B}(\bar{B}^0\to D_1^+\pi^-, D_1^+\to D^+\pi^+\pi^-) = (0.89 \pm 0.15 \pm 0.17^{+0.0}_{-0.26})\times 10^{-4}$, and set 90% CL upper limits on all four $D^*\pi^+\pi^-$ channels: $<0.06\times 10^{-4}$ ($B^-\to D_1^0\pi^-$, $N_{\rm sig}<1.2$), $<0.22\times 10^{-4}$ ($B^-\to D_2^{*0}\pi^-$, $N_{\rm sig}<4.4$), $<0.33\times 10^{-4}$ ($\bar{B}^0\to D_1^+\pi^-$), and $<0.24\times 10^{-4}$ ($\bar{B}^0\to D_2^{*+}\pi^-$). Combining our branching-ratio predictions with Belle 2004's $D_1^0\to D^0\pi^+\pi^-$, Belle 2003 (`arXiv:hep-ex/0307021`: $D_1^0\to D^{*+}\pi^- = 6.8\pm 1.5$, $D_2^{*0}\to D^+\pi^- = 3.4\pm 0.8$, $D_2^{*0}\to D^{*+}\pi^- = 1.8\pm 0.5\times 10^{-4}$), and PDG 2024 averages ($7.4\pm 1.0$, $3.56\pm 0.24$, and $\bar{B}^0$ $D_2^{*+}\to D^0\pi^+ = 2.38\pm 0.16\times 10^{-4}$) gives [hadronic products in $10^{-4}$, semileptonic $B^+\to D_1/D_2^*(\to D^{*0}\pi^+\pi^-)\ell^+\nu$ in %]:

| Model variant | $D_1$ via Belle 04 $D^0\pi^+\pi^-$ (`<0.06`) | $D_1$ via Belle 03 $D^{*+}\pi^-$ (`<0.06`) [PDG 24] | $D_2^*$ via Belle 03 $D^+\pi^-$ (`<0.22`) [PDG 24] | $\bar{B}^0$ $D_1^+$ (`<0.33`) / $D_2^{*+}$ (`<0.24`) | SL $B^+$ $D_1+D_2^*$ [%] | Min $f_{\rm non\text{-}seq}$ |
|---|---|---|---|---|---|---|
| Unrevised UChPT (`no KT`, swapped, $q_0=0.50$) | `0.077` | `0.120` [`0.131`] | `0.274` [`0.287`] | `0.037` / `0.192` | `0.0182` | `50%` |
| **Revised UChPT `fixed` + KT ($p=2$, PDG $D_2^*$)** | **`0.055`** (`+0.013/-0.019` exp `±0.019` th) | **`0.085`** (`±0.024` exp `±0.030` th) [`0.092`] | **`0.243`** (`±0.064` exp `±0.085` th) [`0.255`] | **`0.026` / `0.170`** | **`0.0153 ± 0.0057`** | **`29%`** |
| Revised UChPT `fixed` + sharp KT (PDG $D_2^*$) | `0.058` | `0.090` [`0.098`] | `0.255` [`0.266`] | `0.028` / `0.178` | `0.0161` | `33%` |
| Revised UChPT `fixed` + KT ($q_0=0.35$ / $0.50$) | `0.055` | `0.085` [`0.092`] | `0.221` / **`0.208`** [`0.231`/`0.218`] | `0.026` / `0.154`–`0.146` | `0.0142` / `0.0136` | `29%` |
| Revised UChPT `hqss` + KT (PDG $D_2^*$ / $q_0=0.50$) | **`0.048`** | `0.074` [`0.080`] | **`0.210`** / **`0.182`** [`0.220`/`0.190`] | `0.023` / `0.147`–`0.127` | `0.0133` / `0.0118` | `19%` |
| Watson $[1{-}VG]^{-1}_{11}$ + KT (PDG $D_2^*$) | `0.055` | `0.086` [`0.093`] | `0.241` [`0.253`] | `0.027` / `0.169` | `0.0153` | `30%` |
| **Single-BW HQET + KT** (no-KT PDG / $q_0=0.50$) | **`0.037`** (`0.035`) | **`0.057`** (`0.055`) [`0.062`] | **`0.183`** (`0.178` / `0.155`) [`0.192`] | `0.018` / `0.128`–`0.109` | **`0.0113`** (`0.0110`/`0.0098`) | **`0%`** |

- **Direct test against Belle 2004 Fig. 2a ($M(\pi^+\pi^-)$ distribution)**: Digitizing Belle 2004's published 15-bin $M(\pi^+\pi^-)$ spectrum (`hep-ex/0410091`, Fig. 2a, including the $10\sigma$ $|m_{D^0\pi^+}-M_{D^{*+}}|>6\;\text{MeV}$ veto, which removes only `0.70%` of our rate), our corrected two-pole UChPT + exact KT ($p=2$) achieves a Poisson log-likelihood **`Δ(-2 ln L) = -0.10` relative to Belle's own $D_0^*(2308)\pi$ MC** (improving by `-0.40` over corrected single-BW and `-1.45` over no-KT UChPT, whereas pure GKPY $D\sigma$ and $D\rho$ are disfavored by `+23.0` and `+48.4`), confirming full shape consistency with Belle 2004's observed $D_1^0\to D^0\pi^+\pi^-$ data. Scanning coherent direct $D\sigma$ ($\Omega_0^0$) and $D\rho$ ($\Omega_1^1$) admixtures on top of UChPT + KT shows that Belle 2004 Fig. 2a readily permits a coherent $D\sigma$ reduction of the sequential rate up to `34.7%` within $1\sigma$ (`Δ(-2 ln L) <= 1`; `Δ(-2 ln L) = -0.32` at `20%` and `+0.51` at `30%`, comfortably covering the `19–29%` needed at $\kappa_{\rm mix}=0$), whereas a direct $D\rho$ admixture is restricted to `<= 13.5%` at $1\sigma$ (`+3.54` at `30%`). As an independent null check (`check_virtual_dstar_tail_outside_veto`), the parameter-free off-shell virtual $D^{*+}$ $P$-wave tail outside Belle 2004's $\pm 6\;\text{MeV}$ veto contributes only `1.02–1.04%` of $D_1^0\to D^{*+}\pi^-$ (`0.070 × 10^{-4}`, `3.8%` of Belle 2004's $D_1^0\to D^0\pi^+\pi^-$) and `1.12–1.14%` of $D_2^{*0}\to D^{*+}\pi^-$ (`0.020 × 10^{-4}`, `1.1%` of $D_1$, well below Belle 2004's `< 0.55 × D_1` bound), ruling out off-shell $D^{*+}$ leakage as a dominant source of non-sequential rate.
- **Exact HHChPT $D_1(2420)$–$D_1'(2430)$ mixing spin-recoupling theorem (`compute_d1_d1p_mixing_exact`)**: For $|D_1(2420)\rangle = \cos\theta_1 |D_1^{3/2}\rangle + \sin\theta_1 |D_1^{1/2}\rangle$, explicit $4\times 4$ Dirac traces of Falk & Luke's $\mathcal{L}_s = f'\mathrm{Tr}[\bar{S} T^\mu A_\mu\gamma_5]$ and $\mathcal{L}_{1\pi} = g'\mathrm{Tr}[\bar{S} S\not{A}\gamma_5]$ (summed over intermediate $S$ polarizations, verified to $\le 4.4\times 10^{-16}$) prove exact polarization- and kinematics-independent 2-step amplitude ratios:
  $$\frac{\mathcal{A}(D_1^{1/2}\to D_0^*\pi\to D\pi\pi)}{\mathcal{A}(D_1^{3/2}\to D_0^*\pi\to D\pi\pi)} = +\sqrt{\tfrac{3}{2}}, \qquad \frac{\mathcal{A}(D_1^{1/2}\to D_1'\pi\to D^*\pi\pi)}{\mathcal{A}(D_1^{3/2}\to D_1'\pi\to D^*\pi\pi)} = -\sqrt{6}.$$
  Defining the basis-independent parameter $\kappa_{\rm mix} \equiv (g'/f')\tan\theta_1$, the $D_1\to D\pi\pi$ Dalitz plot shape and $f_{\pi\pi}$ are **strictly preserved**, while the sequential width ratios scale as
  $$R_1(\kappa_{\rm mix}) = R_1^{(0)}\left(\frac{1-\sqrt{6}\,\kappa_{\rm mix}}{1+\sqrt{\tfrac{3}{2}}\,\kappa_{\rm mix}}\right)^2, \qquad R_2(\kappa_{\rm mix}) = R_2^{(0)}\,\frac{1}{\cos^2\theta_1\left(1+\sqrt{\tfrac{3}{2}}\,\kappa_{\rm mix}\right)^2}.$$
  With static-limit lattice QCD $\widetilde{g} = g' = -0.21 \pm 0.03$ (Bečirević et al., `arXiv:1203.0167`), NRQM $|g'/f'| = 1/(2\sqrt{3}) = 0.289$ (or $\sim 0.42$ with relativistic quenching of $f'$), and $|\theta_1| \approx 3.6^\circ\text{--}12^\circ$ from Belle 2003 (`hep-ex/0307021`), LHCb 2020 (`1911.05957`), and Cheng 2003 (`hep-ph/0307168`), $|\kappa_{\rm mix}| \sim 0.02\text{--}0.08$ generates a significant $\mathcal{O}(1/m_c)$ systematic whose sign depends on the $1/2^+$–$3/2^+$ bare mass ordering:

| $\kappa_{\rm mix} = (g'/f')\tan\theta_1$ | $K_1$ ($D_1$) | $K_2$ ($D_2^*$) | $D_1$ via Belle 04 / 03 [`<0.06`] | $D_2^*$ via Belle 03 [`<0.22`] | SL $B^+$ $D_1+D_2^*$ [%] |
|---|---|---|---|---|---|
| `-0.06` | `1.532` | `1.177` | `0.084` / `0.130` | `0.288` | `0.0192` |
| `-0.03` | `1.242` | `1.088` | `0.068` / `0.105` | `0.266` | `0.0172` |
| **`0.00` (unmixed nominal)** | **`1.000`** | **`1.000`** | **`0.055` / `0.085`** | **`0.243`** | **`0.0153`** |
| `+0.03` | `0.799` | `0.940` | `0.044` / `0.068` | `0.228` | `0.0140` |
| **`+0.05`** | **`0.684`** | **`0.897`** | **`0.037` / `0.058`** | **`0.218`** | **`0.0131`** |
| `+0.08` | `0.536` | `0.838` | `0.029` / `0.045` | `0.203` | `0.0119` |

  Crucially, **positive $\kappa_{\rm mix} \approx +0.05$ simultaneously brings every Belle 2004 $B^-$ central prediction below `<0.06` and `<0.22 × 10^{-4}`** (and semileptonic $D_1+D_2^*$ to `0.0131%`, below the Belle 2004 direct bound) without distorting the $D_1\to D\pi^+\pi^-$ spectrum, whereas large negative $\kappa_{\rm mix}$ worsens the tension and is disfavored by Belle 2004. Because the sign of $\kappa_{\rm mix}$ is not yet independently fixed in the two-pole picture, we retain the unmixed $\kappa_{\rm mix}=0$ result as our nominal pure-sequential benchmark and explicitly qualify the remaining mild tension (`0.085` via Belle 2003 $D^{*+}\pi^-$ vs. `<0.06`, and `0.243` via Belle 2003 $D^+\pi^-$ vs. `<0.22`, alongside the $1.55\times$ [$\sim 1\sigma$] Belle 2022 vs. Belle 2003/2004 experimental offset in $D_1\to D^*\pi/D\pi^+\pi^-$ and possible $\sim 19\text{--}29\%$ non-sequential $D_1\to D\sigma/D\rho$ admixture).
- **Qualified semileptonic $B^+ \to D_1/D_2^*(\to D^{*0}\pi^+\pi^-)\ell^+\nu$ benchmark vs. model-independent Belle 2004 bound**:
  - **Revised pure-sequential two-pole benchmark** (explicitly qualified as an **upper-end unmixed pure-sequential benchmark**): $D_1$: `0.0031%` ($B^0$: `0.0029%`), $D_2^*$: `0.0122%` ($B^0$: `0.0114%`), **narrow sum = `(0.0153 ± 0.0057)%`** (`0.0133%` with `scale_mode="hqss"`, `0.0136%` at `q0=0.50`, `0.0113%` single-BW+KT) vs. Belle 2022 observed `(0.070 ± 0.017)%` (**`3.05σ` non-narrow excess** `(0.0547 ± 0.0179)%`; consistent with Belle 2022 $B^0$: `(0.051 ± 0.023)%`).
  - **Model-independent direct experimental upper bound**: Combining Belle 2004's 90% CL limits directly with Belle 2003/2004/PDG hadronic reference rates and Belle 2022 semileptonic rates (zero decay-model assumptions) yields $\mathcal{B}(B^+\to D_1^0(\to D^{*0}\pi^+\pi^-)\ell^+\nu) \lesssim 0.0022\text{--}0.0034\%$ (`0.0020%` PDG 24) and $\mathcal{B}(B^+\to D_2^{*0}(\to D^{*0}\pi^+\pi^-)\ell^+\nu) \lesssim 0.0111\%$ (`0.0106%` PDG 24), i.e., **narrow sum $\lesssim 0.0133\text{--}0.0145\%$** at central reference rates (`0.0126%` PDG 24; $\lesssim 0.0185\%$ conservatively allowing a $+1\sigma$ upward reference-ratio shift). Thus, Belle 2004 **reinforces** the conclusion that narrow $D_1/D_2^*$ feed-down cannot saturate $B^+\to D^{*0}\pi^+\pi^-\ell^+\nu$ (non-narrow excess $\ge 3.1\sigma$).
- **Non-$D_1$ $B \to D\pi^+\pi^-\ell\nu$ excess**:
  - $B^+$: `(0.068 ± 0.023)%` (`39.3%` of total `0.173%`),
  - $B^0$: `(0.043 ± 0.027)%` (`29.7%` of total `0.145%`), qualitatively confirming BaBar 2015's $D_1$-veto excess (`84.3 ± 27.7` of `171 ± 30` events, `arXiv:1507.08303`).
- **Updated isospin extrapolation factors** (comparing like-for-like $1\sigma$ uncertainties against the $1\sigma$ standard deviation $0.75/\sqrt{3} = 0.433$ of arXiv:2605.03021's uniform prior $9/4 \pm 3/4$; full KT projection+tail spreads `err_f_seq_D = 0.0378` and `err_f_seq_Ds = 0.0503` propagated):
  - **$f_{\pi\pi}(B^+) = 2.278 \pm 0.172$** (worst-case `[1.960, 2.596]`): the sequential $D_1$ fraction is `60.7%` ($f_{\rm seq} = 2.296 \pm 0.038$), while the remaining **`39.3%`** non-$D_1$ part is set to the assumed uniform prior $2.25 \pm 0.433$, which supplies **`98.1%`** of the quoted error variance.
  - **$f_{\pi\pi}(B^0) = 2.283 \pm 0.131$** (worst-case `[2.034, 2.532]`): the sequential $D_1$ fraction is `70.3%`, while the remaining **`29.7%`** non-$D_1$ part is set to the assumed $2.25 \pm 0.433$, which supplies **`95.5%`** of the quoted error variance.
  - **$f_{\pi\pi}^* = 2.255 \pm 0.338$** (worst-case `[1.659, 2.852]`, using propagated `err_frac_narrow_Ds = 0.0976`; `BF_B0_Dst_pipi_all_charges` reuses $B^+$'s $f_{\pi\pi}^*$ under isospin symmetry): the narrow $D_1/D_2^*$ fraction in the revised upper-end benchmark is `21.9%` ($f_{\rm seq}^* = 2.275 \pm 0.050$ with consistent KT), while the remaining **`78.1%`** non-narrow part is set to the assumed $2.25 \pm 0.433$, supplying **`99.9%`** of the quoted error variance. (Sensitivity: capping the narrow rate at the Belle 2004 direct central bound `0.0145%` gives `f_pipi* = 2.255 ± 0.344` [`1.26×`]; using single-BW `0.0110%` gives `2.262 ± 0.365` [`1.19×`].)
  - **Like-for-like $1\sigma$ error tightening vs. arXiv:2605.03021's uniform-prior $1\sigma = 0.433$**: **`2.52×` ($B^+$)**, **`3.29×` ($B^0$)**, and **`1.28×` ($D^*$)** (`1.19–1.26×` under single-BW / Belle 2004 cap).
  - All-charge branching fractions: $\mathcal{B}(B^+\to D\pi\pi\ell^+\nu) = (0.394\pm0.053)\%$, $\mathcal{B}(B^+\to D^*\pi\pi\ell^+\nu) = (0.158\pm0.045)\%$, $\mathcal{B}(B^0\to D\pi\pi\ell^+\nu) = (0.331\pm0.054)\%$, $\mathcal{B}(B^0\to D^*\pi\pi\ell^+\nu) = (0.115\pm0.054)\%$.
  - **Shift in $DX$ gap vs. arXiv:2605.03021 central ($2.25$)**: **`-0.0052%`** ($B^+$, vs. $0.44\pm0.23\%$) and **`-0.0050%`** ($B^0$, vs. $1.01\pm0.38\%$), confirming the gap central values of arXiv:2605.03021.

---

## 4. Part B: $B \to D^{(*)}\eta\ell\nu$ Beyond $D\eta$ S-Wave (`d_eta_beyond_swave.py`)

We compute all partial waves $L = 0, 1, 2$ for both $B \to D\eta\ell\nu$ and $B \to D^*\eta\ell\nu$ — **and consistently for the coupled $B \to D_s^{(*)} K\ell\nu$ normalization channels** — using:

1. **$0^+$ S-wave ($D\eta$, $D_s K$ benchmark)**: exact reproduction of arXiv:2605.03021 with `MX0 = 2.60 GeV` high-mass continuation $f(M) = f(M_0)\frac{M_0^2}{2M^2}[1+(M_0/M)^{2n}]$ anchored to $\mathcal{B}(B^+\to (D^-\pi^+)_S\ell^+\nu) = (1.23\pm0.27)\times 10^{-3}$ (giving $P_{\rm norm} = 1.816\times 10^{-3}$, $\mathcal{B}(D^0\eta)_S = (0.562 \pm 0.342)\times 10^{-4}$, $\mathcal{B}(D_s^- K^+)_S = (1.518 \pm 0.495)\times 10^{-4}$).
2. **$1^+$ S-wave ($D^*\eta$, $D_s^* K$, validated on $D^*\pi$)**: HQSS + Du et al. (2017) $1^+$ coupled-channel $T$-matrix (`MX0 = 2.75 GeV`) with exact BLR weak-production kernel ratio $K_{1^+}(M_X,q^2)/K_{0^+}(M_X,q^2)$ (checked with $\mathcal{O}(1/m_Q,\alpha_s)$ BLR corrections and `scale_mode="hqss"` LECs; giving $\mathcal{B}(D^{*0}\eta)_S = (0.496 \pm 0.995)\times 10^{-4}$ and $\mathcal{B}(D_s^{*-} K^+)_S = (1.982 \pm 1.430)\times 10^{-4}$).
3. **Parameter-free virtual $D/D^*$ P-wave tails in BOTH $D^{(*)}\eta$ and $D_s^{(*)} K$**: anchored to PDG $\Gamma(D^{*+}\to D^0\pi^+)$ (`g_1 = 8.409 GeV` in the $\Gamma = g_1^2 q^3/(6\pi M^2)$ convention; arXiv:2509.12133 uses $2\pi M^2$, differing by $\sqrt{3}$) and BLPR $B\to D^{(*)}$ form factors, with SU(3) + quark-flavor $\eta$–$\eta'$ mixing $|g_{D^{(*)}D^{(*)}\eta}/g_{D^{(*)+}D^{(*)}\pi^+}|^2 = \frac{1}{2}\cos^2\phi_P$ ($\phi_P = 39.3^\circ \pm 3.0^\circ \Rightarrow 0.2994$, **1.80×** pure octet `1/6`) and $|g_{D^{(*)}D_s^{(*)}K}/g_{D^{(*)+}D^{(*)}\pi^+}|^2 = 1$ in the SU(3) limit. Off-shell total widths $\Gamma_{D^{*0}}(M_X^2)$ and $\Gamma_{D^0}(M_X^2)$ include all open two-body channels ($D\pi, D^*\pi, D\eta, D^*\eta, D_s K, D_s^* K$). Crucially, in $D^{*0}\eta$ and $D_s^{*-} K^+$ the virtual $D^0(1865)$ tail has **$J^P = 0^-$** (orthogonal to $1^-$ after angular integration), whereas the virtual $D^{*0}(2007)$ tail has **$J^P = 1^-$** (same quantum numbers as $D_1^*(2600/2760)$).
4. **D-wave $D_2^*(2460)$ tail in BOTH $D^{(*)}\eta$ and $D_s^{(*)} K$**: anchored at each $q_0^{\rm BW} \in \{0.25, 0.35, 0.50\}\;\text{GeV}$ to $\mathcal{B}(B^+\to D_2^{*0}(\to D^-\pi^+)\ell^+\nu) = (1.71\pm0.15)\times 10^{-3}$ with consistent HQSS $D\pi/D^*\pi$ branching split (`r_DDs = 1.34, 1.66, 1.95` vs. PDG `1.54`) and unified open-channel total width.
5. **Double-counting-free, coherent $J^P = 1^-$ refit of $D^* + D_1^*(2600/2760)$ against $B^+ \to D_s^{(*)-} K^+ \ell^+\nu$**:
   - **Removing P-wave (and D-wave) double counting**: Because the virtual $D/D^*$ tails (and the $D_2^*$ tail) feed $D_s^{(*)} K$ with SU(3) couplings, we include **all** of $S + \text{virtual } D/D^* + D_2^*$ in the $D_s^{(*)} K$ fit for each $q_0^{\rm BW} \in \{0.25, 0.35, 0.50\}\;\text{GeV}$ (and also cross-check omitting $D_2^*$ from $D_s^{(*)} K$). At $q_0^{\rm BW} = 0.50\;\text{GeV}$, the virtual tails alone already give `2.15 × 10^{-4}` in $D_s^- K^+$ and `3.68 × 10^{-4}` (`1.31` $D^0$ + `2.37` $D^{*0}$) in $D_s^{*-} K^+$, so `S + virtual + D2*` (`4.14` and `5.90 × 10^{-4}`) exceeds both central observed rates (`3.05 ± 1.15` and `3.01 ± 1.24 × 10^{-4}`), leaving no positive incoherent $D_1^*$ excess at $q_0 = 0.35$ or $0.50\;\text{GeV}$ (and only `+0.17 ± 1.29 × 10^{-4}` in $D_s K$ at $q_0 = 0.25\;\text{GeV}$). Meanwhile, our zero-parameter $B^+ \to (D^-\pi^+)_P|_{M<2.5\,\text{GeV}}$ benchmark gives `0.911, 1.133, 1.351 × 10^{-3}` at $q_0 = 0.25, 0.35, 0.50\;\text{GeV}$ vs. arXiv:2605.03021's `(1.10 ± 0.10) × 10^{-3}`, favoring $q_0 \approx 0.35\;\text{GeV}$.
   - **Exact coherent $J^P = 1^-$ treatment**: Angular integration eliminates interference between *different* $J^P$ partial waves ($0^+, 1^-, 2^+$ in $D^0\eta / D_s^- K^+$; $1^+, 0^-, 1^-, 2^+$ in $D^{*0}\eta / D_s^{*-} K^+$), **not** between virtual $D^{*0}(2007)$ and $D_1^*(2600/2760)$, which share $J^P = 1^-$ and the same final state. We therefore add them **coherently**:
     $$\mathcal{B}_{1^-}^{(f)}(|c|, \delta) = \xi_f^2 I_{D^*}^{(f)} + \xi_{D_1^*,f}^2 |c|^2 I_{D_1^*}^{(f)} + 2\,\eta_{\rm hel}\,\xi_f\xi_{D_1^*,f}\,|c|\,\mathrm{Re}\!\left[e^{i\delta_f} I_{\rm int}^{(f)}\right],$$
     with exact complex overlap integral $I_{\rm int}^{(f)} = \tau_{B^+} \iint dM_X\,dq^2\, [\mathcal{A}_{D^*}^{(f)}]^* \mathcal{A}_{D_1^*}^{(f)}$ (coherence factor $\kappa = |I_{\rm int}|/\sqrt{I_{D^*}I_{D_1^*}} = 0.55\text{--}0.67$ in $D\eta/D_s K$ and $0.64\text{--}0.86$ in $D^*\eta/D_s^* K$; for the earlier unrevised $D^0\eta$ magnitudes `0.843` and `0.592 × 10^{-4}`, $2\kappa\sqrt{I_{D^*}I_{D_1^*}} = 0.79\text{--}0.87\times 10^{-4}$). At each $q_0$, we perform a profile-likelihood ($\Delta\chi^2 \le 1$) fit to $\mathcal{B}_{\rm obs}(D_s^{(*)} K)$ over $(|c|, \delta \in [-\pi, \pi), \eta_{\rm hel} \in \{0, 0.5, 1\})$ for both $D_1^*(2600)$ and $D_1^*(2760)$, profiling over SU(3)-breaking amplitude factors $\xi_K = 1 \pm 0.15$ ($\approx 30\%$ rate, covering ChPT $(f_\pi/f_K)^2 = 0.70$ at $-1\sigma$), $\xi_{D_1^*} = 1 \pm 0.15$, $\xi_\eta = 1 \pm 0.085$ ($D\eta$) / $1 \pm 0.11$ ($D^*\eta$), $\phi_P = 39.3^\circ \pm 3.0^\circ$, and complex SU(3) phase shift $\Delta\delta = 0 \pm 20^\circ$ between $D_s^{(*)} K$ and $D^{(*)}\eta$. Destructive $D^*$–$D_1^*$ interference improves the $q_0 = 0.50\;\text{GeV}$ $D_s^{(*)} K$ fit ($\chi^2$: $0.60 \to 0.01$ in $D_s K$, $1.78 \to 0.34$ in $D_s^* K$; joint 2-channel with $\rho=-0.69$: $2.75 \to 0.63$) while simultaneously suppressing $\mathcal{B}_{1^-}(D^{(*)}\eta)$, making the fitted totals remarkably stable across $q_0 \in [0.25, 0.50]\;\text{GeV}$.

**Per-$q_0$ $D_s^{(*)} K$ budget and consistent coherent $B^+ \to D^{(*)}\eta\ell^+\nu$ refit** [rates in $10^{-4}$]:

| $q_0^{\rm BW}$ [GeV] | $(D^-\pi^+)_P^{<2.5}$ [$10^{-3}$] | $D_s^- K^+$ no-$D_1^*$ ($S+D^*+D_2^*$) | $D^0\eta$ $P_{\rm coh}$ $1\sigma$ (best) | **$D^0\eta$ Total** (incoh. no-int) | $D_s^{*-} K^+$ no-$D_1^*$ ($S+D^0+D^*+D_2^*$) | $D^{*0}\eta$ $P_{\rm coh}$ $1\sigma$ (best) | **$D^{*0}\eta$ Total** (incoh. no-int) |
|---|---|---|---|---|---|---|---|
| `0.25` | `0.911` | `2.88` (`1.52+0.85+0.52`) | `0.17–1.13` (`0.44`) | **`1.61 ± 0.59`** (`1.56 ± 0.49`) | `3.61` (`1.98+0.50+0.92+0.21`) | `0.26–1.88` (`0.38`) | **`1.66 ± 1.28`** (`1.47 ± 1.10`) |
| `0.35` | `1.133` | `3.37` (`1.52+1.38+0.47`) | `0.27–1.22` (`0.44`) | **`1.63 ± 0.59`** (`1.59 ± 0.45`) | `4.54` (`1.98+0.83+1.51+0.22`) | `0.42–1.92` (`0.63`) | **`1.77 ± 1.25`** (`1.68 ± 1.07`) |
| `0.50` | `1.351` | `4.14` (`1.52+2.15+0.48`) | `0.42–1.29` (`0.56`) | **`1.71 ± 0.56`** (`1.78 ± 0.42`) | `5.90` (`1.98+1.31+2.37+0.24`) | `0.66–2.03` (`0.97`) | **`1.95 ± 1.21`** (`2.09 ± 1.07`) |

*Cross-checks*:
- Omitting $D_2^*(2460)$ from $D_s^{(*)} K$ shifts totals slightly upward by $\le 0.14\times 10^{-4}$ ($D^0\eta$: `1.74 ± 0.69`, `1.76 ± 0.69`, `1.85 ± 0.67`; $D^{*0}\eta$: `1.74 ± 1.33`, `1.84 ± 1.29`, `2.00 ± 1.24`).
- Replacing the HQSS $1^+$ S-wave with the $\mathcal{O}(1/m_Q, \alpha_s)$ BLR S-wave (`S(D_s^* K)=0.72`, `S(D^*\eta)=0.19`) at $q_0=0.35\;\text{GeV}$ gives `TOT(D*0 eta) = (1.73 ± 1.01) × 10^{-4}`, virtually identical because lower $S(D_s^* K)$ is offset by slightly higher allowed $P$-wave.
- A correlated 2-channel HQSS-linked coherent check using BaBar/Belle's $\rho(D_s K, D_s^* K) = -0.69$ (observed sum `(6.06 ± 0.94) × 10^{-4}`) yields $P(D^0\eta) \in [0.21, 1.08]$ and $P(D^{*0}\eta) \in [0.34, 1.18]\times 10^{-4}$ across $q_0 \in [0.25, 0.50]\;\text{GeV}$, strictly inside our conservative single-channel intervals. With ChPT $(f_\pi/f_K)^2 = 0.701$ on $D_s^{(*)} K$ tails, the no-$D_1^*$ 2-dof $\chi^2$ drops to `0.23` ($q_0=0.25$), `0.17` ($q_0=0.35$), and `1.30` ($q_0=0.50$).
- Independent 7D nonlinear Monte Carlo verification ($N=300{,}000$) at $q_0=0.35\;\text{GeV}$ ($D^0\eta$, $D_1^*(2600)$) yields $P_{1\sigma} = [0.284, 1.116]\times 10^{-4}$, confirming our deterministic profile-likelihood band $[0.273, 1.221]\times 10^{-4}$ is accurate and slightly conservative.

**Combined $B^+ \to D^{(*)}\eta\ell^+\nu$ partial-wave budget across $q_0^{\rm BW} \in [0.25, 0.50]\;\text{GeV}$** [units of $10^{-4}$]:

| Component | $B^+\to D^0\eta\ell^+\nu$ | $B^+\to D^{*0}\eta\ell^+\nu$ | Notes / Benchmark |
|---|---|---|---|
| $0^+/1^+$ S-wave (UChPT) | `0.562 ± 0.342` | `0.496 ± 0.995` | `2605.03021` $D^0\eta$: `0.56 ± 0.26`; $D_s^- K^+$: `1.518 ± 0.495` (lit `1.58 ± 0.78`); $D_s^{*-} K^+$: `1.982 ± 1.430` |
| — $1^+$ $1/m_Q$ / `scLEC` checks | — | `0.188` / `0.766` | Validation $D^{*-}\pi^+$: `1.530e-3` (HQSS), `0.816e-3` ($1/m_Q$) vs. Belle 2022 $D_1'$ `(1.38±0.37)e-3` |
| P-wave coherent refit ($D/D^* + D_1^*$) | `0.730 ± 0.557` | `1.141 ± 0.885` | $1\sigma$ union over $q_0 \in [0.25, 0.50]$: `[0.17, 1.29]` ($D^0\eta$, best `0.44–0.56`); `[0.26, 2.03]` ($D^{*0}\eta$, best `0.38–0.97`, incl. $0^-$ $D^0$ tail `0.19–0.50`) |
| — Pure virtual tail ($q_0 = 0.25, 0.35, 0.50$) | `0.328, 0.535, 0.833` | `0.544, 0.897, 1.414` | Pure octet at $q_0=0.50$: `0.464` / `0.789` |
| D-wave $D_2^*(2460)$ tail | `0.321 ± 0.111` | `0.100 ± 0.031` | Central $q_0=0.35$ (`0.397, 0.321, 0.299` for $D\eta$; `0.097, 0.100, 0.108` for $D^*\eta$); pure octet $q_0=0.50$: `0.167` |
| **Total $B^+$** | **`1.61 ± 0.66`** | **`1.74 ± 1.33`** | **Sum: `3.35 ± 1.49`** |
| **Total $B^0$** ($\tau_{B^0}/\tau_{B^+}$) | **`1.50 ± 0.62`** | **`1.61 ± 1.24`** | — |
| Fraction of Belle II `0.90%` | **`1.79%`** | **`1.93%`** | Combined: **`1.86%`** of `1.80%` |

*Honest error discussion*: The `200%` relative uncertainty on $(D^{*0}\eta)_S$ combines the `1/m_Q` BLR kernel shift (`0.496 -> 0.188`), the `scale_mode="hqss"` LEC shift (`0.496 -> 0.766`), Liu 2012 T-matrix MC spread (`69.1%`), and `MX0` matching (`2.60` vs. `2.75 GeV`). In the P-wave, removing the double counting lowers both $D^{(*)}\eta$ totals by ~30% relative to an unrefitted incoherent sum, while coherent $D^*$–$D_1^*$ interference accounts for the bulk of the remaining P-wave uncertainty (widening the per-$q_0$ $D^0\eta$ P-wave $1\sigma$ half-width from `0.24–0.33` incoherent to `0.43–0.48 × 10^{-4}` coherent). Even at the upper $+2\sigma$ edge (`6.33 × 10^{-4}`), $B \to D^{(*)}\eta\ell\nu$ accounts for $<4\%$ of Belle II's assumed `1.80%` — decisively confirming across all partial waves $L=0,1,2$ and both $D\eta$ and $D^*\eta$ that $B \to D^{(*)}\eta\ell\nu$ cannot fill the $\sim 1.8\%$ inclusive-minus-exclusive gap.

**2D quadrature convergence** (`d_eta_beyond_swave.py`, $q_0 = 0.50\;\text{GeV}$):

| $(n_M, n_q)$ | $(D\eta)_S / (D\pi)_S$ | $(D^*\eta)_S / (D\pi)_S$ | $(D\eta)_P$ tail | $|I_{\rm int}(D\eta, D_1^*(2600))|$ | $\arg I_{\rm int}$ [deg] | $|I_{D^*}^{\rm coh} - I_{D^*}|/I_{D^*}$ |
|---|---|---|---|---|---|---|
| (24, 8) | 0.04569732 | 0.04034984 | `8.33021e-5` | `2.20298e-4` | `-43.7206` | `2.93e-8` |
| (48, 16) | 0.04569732 | 0.04034405 | `8.32697e-5` | `2.20212e-4` | `-43.7203` | `5.49e-8` |
| **(64, 20)** (used) | **0.04569732** | **0.04034679** | **`8.32673e-5`** | **`2.20206e-4`** | **`-43.7203`** | **`5.51e-8`** |
| (96, 28) (1 step beyond) | 0.04569732 | 0.04034692 | `8.32656e-5` | `2.20201e-4` | `-43.7203` | `5.52e-8` |

---

## 5. Comparison to Belle II Gap Modeling and `arXiv:2605.03021`

| Mode ($B^+$) | Belle II `2512.08056` [%] | `2605.03021` [%] | **This work (PC-006586)** [%] |
|---|---|---|---|
| $D\eta\ell\nu$ | `0.90 ± 0.90` | `0.0056 ± 0.0026` ($S$ only) | **`0.0161 ± 0.0066`** ($S+P+D$, coherent $1^-$) |
| $D^*\eta\ell\nu$ | `0.90 ± 0.90` | — (qualitative) | **`0.0174 ± 0.0133`** ($S+P+D$, coherent $1^-$) |
| $D\pi\pi\ell\nu$ (all charges) | `0.07 ± 0.09` | `0.389` (central, $f=2.25\pm0.75$) | **`0.394 ± 0.053`** ($f=2.278\pm0.172$) |
| $D^*\pi\pi\ell\nu$ (all charges) | `0.22 ± 0.10` | `0.158` (central, $f^*=2.25\pm0.75$) | **`0.158 ± 0.045`** ($f^*=2.255\pm0.338$) |
| $D_1/D_2^* \to D^{*0}\pi^+\pi^-$ | — | — | **`0.0153 ± 0.0057`** (unmixed pure-seq. benchmark; Belle 04 direct bound `<0.013–0.015`; obs `0.070 ± 0.017`) |

Our results quantitatively confirm that Belle II's `2512.08056` gap assignment overestimates $B \to D^{(*)}\eta\ell\nu$ by a factor of ~`54×` while underestimating $B \to D\pi\pi\ell\nu$ by ~`5.6×`, and reinforce the conclusion of arXiv:2605.03021 that the bulk of the remaining inclusive gap resides in $D_s/\Lambda_c X\ell\nu$ (plus higher-multiplicity $D^{(*)}3\pi$, $D_s^{(*)}K\pi$).

---

## 6. Summary of Uncertainty Budgets

- **$B \to D^{(*)}\pi\pi\ell\nu$**: (i) `Liu 2012` UChPT LECs (propagated via 60 MC draws: $\delta f_{\pi\pi}^{\rm seq} = 0.005$, $\delta(\text{ratio } D_1\to D^*/D) = 8\%$, $\delta(\text{ratio } D_2^*\to D^*/D_1) = 8\%$); (ii) KT tail continuation (sharp vs. $p=1,2,4$), $I=1$ projection (`proj`/`perp`/`iso`), and coupled-source variation ($\delta f_{\pi\pi}^{\rm KT} = 0.038$ [$D$], `0.050` [$D^*$]; absolute KT rate shift `+1.7%..+19.7%` on $D_1\to D\pi^+\pi^-$, `+4.3%..+14.7%` on $D_1\to D^*\pi^+\pi^-$, `+4.0%..+15.9%` on $D_2^*\to D^*\pi^+\pi^-$); (iii) $1^+$ HQSS breaking (`scale_mode="hqss"` gives `-13%` on $D^*\pi\pi/D\pi\pi$), exact HHChPT $D_1$–$D_1'$ mixing ($\kappa_{\rm mix} = (g'/f')\tan\theta_1$ with $|\kappa_{\rm mix}|\sim 0.02\text{--}0.08$, where $+0.05$ clears every Belle 2004 limit simultaneously), and possible non-sequential $D_1\to D\sigma/D\rho$ admixture (`19–29%` clears both Belle 2004 limits at $\kappa_{\rm mix}=0$); (iv) non-$D_1$ / non-narrow dipion $I=0$ vs. $I=1$ composition, modeled by the assumed uniform prior $2.25 \pm 0.433$ ($1\sigma$) on the remaining `39.3%` ($B^+$ $D$), `29.7%` ($B^0$ $D$), and `78.1%` ($D^*$) of the rates, which supplies `98.1%`, `95.5%`, and `99.9%` of the error variance on $f_{\pi\pi}(B^+)$, $f_{\pi\pi}(B^0)$, and $f_{\pi\pi}^*$, respectively; (v) Belle 2022 experimental errors (`13%` on $D_1\to D\pi^+\pi^-$, `24%` on $D^{*0}\pi^+\pi^-$) and PDG 2024 $\Gamma(D_2^*\to D\pi)/\Gamma(D_2^*\to D^*\pi) = 1.52 \pm 0.14$ (plus $q_0^{\rm BW}$ dependence `0.377–0.441`).
- **$B \to D^{(*)}\eta\ell\nu$**: (i) $(D^-\pi^+)_S$ normalization (`22%`); (ii) `Liu 2012` T-matrix MC (`55%` on $D\eta$, `69%` on $D^*\eta$, `21–22%` on $D_s^{(*)}K$); (iii) $1^+$ HQSS breaking (`1/m_Q` kernel and `scale_mode="hqss"`); (iv) `MX0` high-mass matching (`2.60` vs. `2.70/2.75 GeV`); (v) coherent $J^P = 1^-$ ($D^*$–$D_1^*$) refit to $D_s^{(*)} K$ spanning $q_0^{\rm BW} \in [0.25, 0.50]\;\text{GeV}$, unknown relative phase $\delta \in [-\pi, \pi)$ and helicity alignment $\eta_{\rm hel} \in [0, 1]$, $D_1^*(2600)$ vs. $D_1^*(2760)$ attribution, SU(3)-breaking uncertainties ($\pm 15\%$ on $D_s^{(*)} K$ and $D_1^*$ coupling amplitudes $\approx 30\%$ on rates, $\pm 20^\circ$ relative phase shift), $\phi_P = 39.3^\circ \pm 3.0^\circ$, and $D_s^{(*)} K$ experimental errors; (vi) $D_2^*$ D-wave $q_0^{\rm BW}$ and SU(3) uncertainties (`25–30%`).

---

## 7. What Remains Open

1. **First-principles lattice QCD $1 \to 3$ weak-current matrix elements** $\langle D^{(*)}\pi\pi | V_\mu - A_\mu | B\rangle$ (and non-perturbative $B \to D_1^*/D_0^*/D_1'$ form factors in the finite-volume Lüscher–Briceno–Hansen–Sharpe formalism).
2. **NNLO $\mathcal{O}(\Lambda_{\rm QCD}^2/m_c^2)$ HQET corrections** and complete $\mathcal{O}(1/m_c)$ $D_1$–$D_1'$ / $D_0^*$–$D_2^*$ mixing in the $B \to D^{(*)}\pi\pi$ production amplitude.
3. **Full multi-iteration 3-body Khuri–Treiman equations** coupling crossed $D^{(*)}\pi \leftrightarrow \pi\pi$ discontinuities simultaneously (beyond our one-iteration truncation on $D_1\to D\pi\pi$ and $D_1/D_2^*\to D^*\pi\pi$, plus coupled $\pi\pi$–$K\bar{K}$ Omnès matrix above $0.9\;\text{GeV}$), and an amplitude-level separation of sequential $D_1\to D_0^*\pi$ vs. non-sequential $D_1\to D\sigma/D\rho$ together with higher-sensitivity Belle II / LHCb searches for $D_1/D_2^* \to D^*\pi\pi$ to resolve the mild tension with Belle 2004's upper limits.
4. **First-principles determination of the non-$D_1$ dipion subtraction constants** (currently constrained by Belle 2022 / BaBar 2015 totals; Belle II differential $(m_{\pi\pi}, M_{D^{(*)}\pi\pi}, q^2)$ data are required to separate $\sigma/f_0(980)$ from $\rho(770)$ and determine their relative phase).
5. **Remaining semileptonic gap channels outside PC-006586**: $B \to D_s^{(*)} X\ell\nu$, $B \to \Lambda_c X\ell\nu$ (the $\sim 1.1\text{--}1.3\%$ dominant gap in arXiv:2605.03021), and $B \to D^{(*)}3\pi\ell\nu$.
6. **Direct Chew–Mandelstam $\mathrm{Re}\,\Sigma_1(s)$** in the virtual $D/D^*$ P-wave tail and experimental invariant-mass spectra for $B^+ \to D_s^{(*)-} K^+\ell^+\nu$ (needed to separate virtual $D^*$ from $D_1^*(2600/2760)$ and fix their relative phase directly).

---

## 8. References

- Belle II Collaboration (M. Abumusabh et al.), arXiv:2512.08056, *Phys. Rev. D* 113, 032004 (2026).
- F. Herren and R. van Tonder, arXiv:2605.03021, *Phys. Rev. D* 114, 114016 (2026).
- E. J. Gustafson, F. Herren, R. S. Van de Water, R. van Tonder, and M. L. Wagman, arXiv:2311.00864, *Phys. Rev. D* 110, L091502 (2024); and arXiv:2403.17501 (CKM 2023).
- M.-L. Du, F.-K. Guo, C. Hanhart, B. Kubis, and U.-G. Meißner, arXiv:2509.12133, *Eur. Phys. J. C* 85, 1289 (2025).
- F. Herren, B. Kubis, and R. van Tonder, arXiv:2502.20960, *Phys. Rev. D* 112, 014037 (2025).
- L. Liu, K. Orginos, F.-K. Guo, C. Hanhart, and U.-G. Meißner, arXiv:1208.4535, *Phys. Rev. D* 87, 014508 (2013).
- M. Albaladejo, P. Fernandez-Soler, F.-K. Guo, and J. Nieves, arXiv:1610.06727, *Phys. Lett. B* 767, 465 (2017).
- M.-L. Du, M. Albaladejo, P. Fernández-Soler, F.-K. Guo, C. Hanhart, U.-G. Meißner, J. Nieves, and D.-L. Yao, arXiv:1712.07957, *Phys. Rev. D* 98, 094018 (2018).
- A. F. Falk and M. Luke, `hep-ph/9206241`, *Phys. Lett. B* 292, 119 (1992).
- F. U. Bernlochner, Z. Ligeti, and D. J. Robinson, arXiv:1711.03110, *Phys. Rev. D* 97, 075011 (2018).
- F. U. Bernlochner, Z. Ligeti, M. Papucci, and D. J. Robinson, arXiv:1703.05330, *Phys. Rev. D* 95, 115008 (2017).
- R. García-Martín, R. Kamiński, J. R. Peláez, J. Ruiz de Elvira, and F. J. Ynduráin, arXiv:1102.2183, *Phys. Rev. D* 83, 074004 (2011).
- Belle Collaboration (F. Meier, A. Vossen et al.), arXiv:2211.09833, *Phys. Rev. D* 107, 092003 (2023).
- Belle Collaboration (K. Abe et al.), `arXiv:hep-ex/0410091`, *Phys. Rev. Lett.* 94, 221805 (2005).
- Belle Collaboration (K. Abe et al.), `arXiv:hep-ex/0307021`, *Phys. Rev. D* 69, 112002 (2004).
- LHCb Collaboration (R. Aaij et al.), `arXiv:1911.05957`, *Phys. Rev. D* 101, 032005 (2020).
- H.-Y. Cheng, `arXiv:hep-ph/0307168`, *Phys. Rev. D* 68, 094005 (2003).
- D. Bečirević, E. Chang, and A. Le Yaouanc, `arXiv:1203.0167`, *Phys. Rev. D* 86, 054505 (2012).
- Particle Data Group (S. Navas et al.), *Phys. Rev. D* 110, 030001 (2024).
- BaBar Collaboration (J. P. Lees et al.), arXiv:1507.08303, *Phys. Rev. Lett.* 116, 041801 (2016).
- P. Brandão, B. Agatão, L. M. Abreu, K. P. Khemchandani, and A. Martínez Torres, arXiv:2512.24370 (related non-semileptonic $D_1(2420)$ coupled-channel lineshape work).
