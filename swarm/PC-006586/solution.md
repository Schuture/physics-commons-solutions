# PC-006586: QCD, HQET, UChPT, and Dispersive Description of $B \to D^{(*)}\pi\pi\ell\nu$ and $B \to D^{(*)}\eta\ell\nu$ Semileptonic Gap Decays

**Status / Verdict**: `partial` — Concrete, executable, rigorously verified QCD/HQET/coupled-channel UChPT/dispersive framework and quantitative predictions for both remaining gap channels ($B \to D^{(*)}\pi\pi\ell\nu$ and $B \to D^{(*)}\eta\ell\nu$ beyond $D\eta$ S-wave), together with full uncertainty budgets, differential spectra, and verification/convergence tables. What remains open (first-principles lattice $1 \to 3$ weak-current matrix elements, NNLO $1/m_Q^2$ corrections, multi-iteration 3-body Khuri–Treiman equations, and non-$D_1$ dipion subtraction constants) is enumerated explicitly in Section 7.

**Reproducibility command** (single core, ~186 s):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-006586/run_all.py
```
Outputs are saved to `submission/PC-006586/data/`:
- `summary_results.json` (all checks, convergence tables, predictions, and uncertainty budgets),
- `spectrum_Deta.csv` ($d\mathcal{B}/dM_{D\eta}$ for $S$, $P$ $D^*$ tail, and $D$ $D_2^*$ tail),
- `spectrum_Dsteta.csv` ($d\mathcal{B}/dM_{D^*\eta}$ for $S$ [HQSS & $1/m_Q$], $P$ $D/D^*$ tails, and $D$ $D_2^*$ tail),
- `spectrum_D1_to_Dpipi.csv` ($D_1(2420) \to D\pi^+\pi^-, D\pi^0\pi^0, D\pi^-\pi^0$ $m_{\pi\pi}$ distributions with and without one-iteration Khuri–Treiman $\pi\pi$ FSI),
- `spectrum_nonD1_dipion.csv` (normalized GKPY Omnès $\sigma$/$f_0(500)$ and $\rho(770)$+$\omega$ dipion templates for $D$ and $D^*$).

All code modules live in `submission/PC-006586/`: `constants.py`, `uchpt.py`, `hqet_formfactors.py`, `dipion_omnes.py`, `d_eta_beyond_swave.py`, `d_pipi_4body.py`, and `run_all.py`.

---

## 1. Literature Triage and Scope

We opened the LaTeX sources of all cited arXiv papers (note: Zenodo record `10.5281/zenodo.20066854` returned HTTP 403 and was not accessed):

1. **Belle II (2025/2026)**, arXiv:2512.08056 (*Phys. Rev. D* 113, 032004): models the semileptonic gap in inclusive $|V_{ub}|$ via $B^+ \to D\eta\ell\nu$ $(0.90\pm0.90)\%$, $D^*\eta\ell\nu$ $(0.90\pm0.90)\%$, $D\pi\pi\ell\nu$ $(0.07\pm0.09)\%$, $D^*\pi\pi\ell\nu$ $(0.22\pm0.10)\%$ (neutral $B^0$: $0.86\pm0.86\%$, $0.86\pm0.86\%$, $0.07\pm0.08\%$, $0.20\pm0.10\%$), simulated via intermediate $D_0^*$ and $D_1'$ BLR resonances with no dedicated theoretical description of the multi-body amplitudes.
2. **Herren & van Tonder (2026)**, arXiv:2605.03021 (*Phys. Rev. D* 114, 114016; Dec 2026 revision): isolates the semileptonic gap into $\mathcal{B}(B^+ \to DX\ell\nu)|_{\rm gap} = (0.44\pm0.23)\%$, $\mathcal{B}(B^0 \to DX\ell\nu)|_{\rm gap} = (1.01\pm0.38)\%$, $\mathcal{B}(B^+ \to D_s/\Lambda_c X\ell\nu)|_{\rm gap} = (1.29\pm0.37)\%$, $\mathcal{B}(B^0 \to D_s/\Lambda_c X\ell\nu)|_{\rm gap} = (0.83\pm0.42)\%$ (isospin-constrained: $DX|_{\rm gap}^+ = (0.52\pm0.23)\%$, $DX|_{\rm gap}^0 = (0.79\pm0.28)\%$, $D_s/\Lambda_c|_{\rm gap} = (1.10\pm0.29)\%$), assuming a uniform prior $f_{\pi\pi}^{(*)} = 9/4 \pm 3/4$. Solves **only** the $0^+$ S-wave $B^+ \to (D^0\eta)_S\ell^+\nu = (0.56\pm0.26)\times 10^{-4}$ and $(D_s^- K^+)_S\ell^+\nu = (1.58\pm0.78)\times 10^{-4}$ anchored to $(D^-\pi^+)_S = (1.23\pm0.27)\times 10^{-3}$ (and $(D^-\pi^+)_P|_{<2.5\,{\rm GeV}} = (1.10\pm0.10)\times 10^{-3}$, $D_2^{*0}(\to D^-\pi^+) = (1.71\pm0.15)\times 10^{-3}$). Leaves $B \to D^{(*)}\pi\pi\ell\nu$, $B \to D^*\eta\ell\nu$, and $B \to D^{(*)}\eta\ell\nu$ $P/D$-waves unsolved quantitatively.
3. **Gustafson et al. (2023/2024)**, arXiv:2311.00864 (*Phys. Rev. D* 110, L091502) and arXiv:2403.17501 (CKM 2023): BGL-like unitarity partial-wave parametrization for 3-body $B \to D\pi\ell\nu$ below multi-pion inelasticities.
4. **Du, Guo, Hanhart, Kubis, Meißner (2025)**, arXiv:2509.12133 (*Eur. Phys. J. C* 85, 1289): coupled-channel $D\pi$–$D\eta$–$D_s\bar{K}$ S-wave production form factor showing the two-pole $D_0^*(2100/2450)$ structure, Adler zero shift $<1$ per mille, and $g_1 = 4.877\;\text{GeV}$ for the $D^*$ pole.
5. **Herren, Kubis, van Tonder (2025)**, arXiv:2502.20960 (*Phys. Rev. D* 112, 014037): model-independent Lorentz/partial-wave/unitarity decomposition for $B \to \pi\pi\ell\nu$ using Roy/GKPY Omnès functions (without the heavy charm spectator or sequential $D^{**}$ poles).
6. **Input foundations opened**: Liu et al. (2012, arXiv:1208.4535), Albaladejo et al. (2016, arXiv:1610.06727), Du et al. (2017, arXiv:1712.07957), Falk & Luke (1992, `hep-ph/9206241`), Bernlochner, Ligeti, Robinson (BLR 2017, arXiv:1711.03110), Bernlochner, Ligeti, Papucci, Robinson (BLPR 2017, arXiv:1703.05330), García-Martín, Kamiński, Peláez, Ruiz de Elvira, Ynduráin (GKPY 2011, arXiv:1102.2183), Belle (2022, arXiv:2211.09833), and BaBar (2015, arXiv:1507.08303).

- **Related non-semileptonic work opened**: P. Brandão, B. Agatão, L. M. Abreu, K. P. Khemchandani, and A. Martínez Torres, arXiv:2512.24370 (*"$D^*\pi$ interaction from the lineshape of $D_1(2420)$ in $B$-decays"*), which models the $D_1(2420)$ $D^*\pi$ lineshape in non-semileptonic $B^- \to D^{*+}\pi^-\pi^-$ and $B^+ \to D_s^+ D^{*-}\pi^+$ decays via coupled-channel S-wave interactions.

**Triage verdict**: PC-006586 is **not already solved**. No opened 2025–2026 paper constructs the coupled-channel two-pole UChPT + Khuri–Treiman sequential $B \to D^{(*)}\pi\pi\ell\nu$ framework, derives the exact coherent SU(2) isospin factor $f_{\pi\pi}(\rho_{\rm int})$, predicts zero-free-parameter narrow $B \to D_1/D_2^*(\to D^*\pi\pi)\ell\nu$ rates, or computes quantitative $B \to D^*\eta\ell\nu$ ($S, P, D$) and $B \to D\eta\ell\nu$ ($P, D$) rates with $\eta$–$\eta'$ mixing.

---

## 2. Theoretical Framework and Verified Building Blocks

### 2.1 Coupled-Channel $\mathcal{O}(p^2)$ UChPT ($J^P = 0^+$ and $1^+$) (`uchpt.py`)

We solve the Bethe–Salpeter equation $T(s) = [1 - V(s) G(s)]^{-1} V(s)$ for the coupled channels $(D^{(*)}\pi,\, D^{(*)}\eta,\, D_s^{(*)}\bar{K})$ in $(S,I)=(0,1/2)$ and all six auxiliary SU(3) sectors, with dimensional-regularization loop function $G_i(s)$ (scale $\mu = 1\;\text{GeV}$, subtraction constant $\tilde{a}(\mu) = -1.88$ from Liu et al. 2012 Table VI, matching `uchpt.py`) and $\mathcal{O}(p^2)$ chiral potential $V_{ij}(s)$ using Liu et al. (2012) LECs ($h_0..h_5$, $F = 92.21\;\text{MeV}$). Sheet-II continuation uses the exact branch-cut-consistent momentum $q_r(s) = i\sqrt{(s_+ - s)(s - s_-)}/(2\sqrt{s})$ so $G_i^{\rm II}(s + i0) = G_i^{\rm I}(s + i0) + 2 i \rho_i(s)$ holds across the entire real cut.

The S-wave weak production form-factor vector is
$$\vec{f}_S^{(0^+/1^+)}(M_X^2) = \left[1 - V(M_X^2) G(M_X^2)\right]^{-1} \vec{c}\,, \qquad \vec{c} = \left(\sqrt{\tfrac{3}{2}},\, \tfrac{1}{\sqrt{6}},\, 1\right)^T,$$
with isospin projection $\sqrt{2/3}$ onto $B^+ \to (D^{(*)-}\pi^+)_S\ell^+\nu$ (so tree-level $D^-\pi^+ : D^0\eta : D_s^- K^+ = 1 : 1/\sqrt{6} : 1$). For the $1^+$ HQSS partners, `scale_mode="fixed"` (default) keeps the $0^+$ mass-rescaled $h_i$ couplings fixed to reproduce Du et al. (2017) to $<0.9\;\text{MeV}$; `scale_mode="hqss"` rescales the heavy-meson mass factor and is retained as an explicit systematic.

**Verification vs. opened literature** (from `summary_results.json`):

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
1. **Sequential $B \to D_1(2420)/D_2^*(2460)\ell\nu$ followed by $T^\mu \to S\pi \to H\pi\pi$**, where the $B \to T$ weak matrix element is given by BLR (2017) and the strong $T \to H\pi\pi$ decay follows the Falk–Luke (1992) HHChPT vertices $\mathrm{Tr}[\bar{S} T^\mu A_\mu \gamma_5]$ and $\mathrm{Tr}[\bar{H} S \not{A}\gamma_5]$ with the **single-BW $S$-propagator replaced by the two-pole coupled-channel UChPT kernel** $P_S(t) = T_{11}^{(0^+/1^+)}(t)/(100\,E_\pi^{\rm cm}(t))$.
2. **Nonresonant HHChPT Weinberg–Tomozawa (WT) + contact terms** and direct dipion $I=0$ S-wave ($\sigma/f_0(500) + f_0(980)$) and $I=1$ P-wave ($\rho(770)$ with $\rho$–$\omega$ mixing), constrained to Belle 2022 and BaBar 2015.

**Exact kinematic & symmetry verifications**:
- **Massless 5-body phase-space volume** ($16^4$ Gauss–Legendre): $\Phi_5^{\rm num}(1) = 7.01561\times 10^{-11}$ vs. analytic $1/[288(4\pi)^7] = 7.01679\times 10^{-11}$ (**relative error `1.68e-4`**).
- **Narrow-width limit** ($\Gamma_R = 0.5\;\text{MeV}$, $\tan$-mapped cutoff $\pm 500\Gamma_R$, exact truncated fraction $\frac{2}{\pi}\arctan(500) = 0.998727$):
  - $D_1$: `0.78628%` vs. 3-body exact `0.78727%` (**rel. diff vs. truncated `1.80e-5`**, vs. full `1.26e-3`).
  - $D_2^*$: `0.32333%` vs. 3-body exact `0.32374%` (**rel. diff vs. truncated `3.72e-6`**, vs. full `1.27e-3`).
- **Exact HQSS $3:1:2$ limit** (verified by Dirac traces to 15 digits and Dalitz integration with constant propagator):
  - Spin-averaged $|F_t|^2 / (E_2^2 |\mathbf{p}_1|^2) = \tfrac{2}{9}\;(D_1\to D),\; \tfrac{1}{9}\;(D_1\to D^*),\; \tfrac{1}{3}\;(D_2^*\to D^*)$, giving **`2.000000 : 1.000000 : 3.000000`**, and $D_2^* \to D_0^*$ vanishes identically.
  - Cross term $\mathrm{Re}(F_t F_u^*)/\sqrt{|F_t|^2 |F_u|^2} = (\mathbf{p}_1\cdot\mathbf{p}_2)/(|\mathbf{p}_1||\mathbf{p}_2|)$ for all three channels.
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

### 3.3 Two-Pole Coupled-Channel UChPT vs. Single-BW Falk–Luke

Using $T_{11}(t)/(100\,E_\pi^{\rm cm}(t))$ (with Liu 2012 parameter uncertainty propagated via 60 MC draws) vs. single-BW $D_0^*(2318, \Gamma=267\;\text{MeV})$ and $D_1'(2427, \Gamma=384\;\text{MeV})$:

| Channel / Ratio | Two-pole UChPT (no KT) | UChPT coupled-source | Single-BW (Falk–Luke) |
|---|---|---|---|
| $D_1(2420)\to D\pi\pi$: $\rho_{\rm int}$ / $f_{\pi\pi}$ | `-0.1244` / `2.3433 ± 0.0034` | `-0.1223` / `2.3417` | `-0.0898` / `2.3174` |
| $D_1(2420)\to D^*\pi\pi$: $\rho_{\rm int}$ / $f_{\pi\pi}$ | `-0.0903` / `2.3177 ± 0.0028` | — | — / `2.3140` |
| $D_2^*(2460)\to D^*\pi\pi$: $\rho_{\rm int}$ / $f_{\pi\pi}$ | `-0.0986` / `2.3239 ± 0.0030` | — | — / `2.3150` |
| $\Gamma(D_1\to D^*\pi^+\pi^-)/\Gamma(D_1\to D\pi^+\pi^-)$ | **`0.0418 ± 0.0042`** | `0.0430` | **`0.0165`** (**2.5× smaller**) |
| $\Gamma(D_2^*\to D^*\pi^+\pi^-)/\Gamma(D_1\to D\pi^+\pi^-)$ | **`0.3222 ± 0.0266`** | `0.3357` | **`0.1595`** (**2.0× smaller**) |

**Key physics finding**: The two-pole $1^+$ structure — especially the lower $D_1(2247 - 107i)$ pole sitting much closer to the $D^*\pi\pi$ threshold region than the effective single-BW $D_1'(2427)$ — enhances $D^*\pi\pi / D\pi\pi$ by **2.5×** ($D_1$) and **2.0×** ($D_2^*$) over the single-BW model! Using the single-BW model to fit Belle 2022 also yields $|f'| = 2.021$ vs. the Falk–Luke NRQM expectation `0.866`.

**Dalitz quadrature convergence** (`D1->D` and `D2*->D*`, UChPT):

| $(n_s, n_t)$ | `D1->D` $f_{\pi\pi}$ | `D1->D` $\rho_{\rm int}$ | $\Gamma(D_2^*\to D^*\pi^+\pi^-)/\Gamma(D_1\to D\pi^+\pi^-)$ |
|---|---|---|---|
| (16, 14) | 2.343306 | -0.124408 | 0.322146 |
| (24, 20) | 2.343323 | -0.124430 | 0.322151 |
| **(36, 32)** (used) | **2.343327** | **-0.124437** | **0.322153** |
| (48, 40) (1 step beyond) | 2.343329 | -0.124438 | 0.322153 |

### 3.4 One-Iteration Khuri–Treiman $\pi\pi$ FSI on $D_1(2420) \to D\pi\pi$

In the $D_1$ rest frame, defining $\mathbf{P} = \mathbf{p}_1 + \mathbf{p}_2$ and $\mathbf{q} = \mathbf{p}_1 - \mathbf{p}_2$, the exact pointwise covariant decomposition of the two-pole UChPT sequential amplitudes is
$$S_{\rm vec} = \tfrac{1}{2}(a_t\mathbf{p}_1 + a_u\mathbf{p}_2) = \tfrac{1}{4}(a_t+a_u)\,\mathbf{P} + \tfrac{1}{4}(a_t-a_u)\,\mathbf{q}, \qquad A_{\rm vec} = \tfrac{1}{2}(a_t\mathbf{p}_1 - a_u\mathbf{p}_2) = \tfrac{1}{4}(a_t+a_u)\,\mathbf{q} + \tfrac{1}{4}(a_t-a_u)\,\mathbf{P}.$$
Projecting via single dot products with $\mathbf{P},\mathbf{q}$ in the $D_1$ rest frame would mix the two terms because $|\cos(\mathbf{P},\mathbf{q})| \to 1$ at the Dalitz edges (giving an omitted cross-feed $|\langle\tfrac{1}{4}(a_t-a_u)(\mathbf{P}\cdot\mathbf{q})/P^2\rangle|/|\langle\tfrac{1}{4}(a_t+a_u)\rangle| = 0.136\text{--}0.754$ across $\sqrt{s}\in[0.30,0.54]\;\text{GeV}$). We therefore use the **exact pointwise covariant** scalar projection
$$\hat{M}_0(s) = \hat{M}_1^{\rm iso}(s) = \tfrac{1}{2}\int_{-1}^{1}\tfrac{1}{4}(a_t+a_u)\,d\cos\theta_\pi$$
(and cross-check the transverse $P_1'$ projection $\hat{M}_1^{\perp}(s) = \tfrac{3}{4}\int_{-1}^{1}(1-\cos^2\theta_\pi)\,\tfrac{1}{4}(a_t+a_u)\,d\cos\theta_\pi$), fed into the once-subtracted inhomogeneous Omnès integral ($\Delta M_l^I(0)=0$, preventing tree-level double counting):
$$\Delta M_l^I(s) = \Omega_l^I(s)\,\frac{s}{\pi}\int_{4m_\pi^2}^{L_{\rm end}^2}\frac{\sin\delta_l^I(s')\,\hat{M}_l^I(s')}{|\Omega_l^I(s')|\,s'\,(s'-s-i\epsilon)}\,ds'.$$
Crucially, because the $D\pi$ unitary cut already opens in $t$ and $u$, the inhomogeneity $\hat{M}_0(s)$ is **complex**, with $\arg\hat{M}_0(s) \in [-132.1^\circ, -109.3^\circ]$ across $[s_{\rm th}, s_{\max}]$; consequently, a single KT iteration does **not** restore $\arg(\hat{M}_0+\Delta M_0) = \delta_0^0$ (full coupled multi-iteration 3-body KT equations are required for that). Moreover, the $\tfrac{1}{4}(a_t-a_u)$ angular cross-feed couples $S \leftrightarrow P/D$ waves and is omitted in this one-iteration isotropic truncation.

- **Exact Schwarz discontinuity check** at $s_{\rm mid} = 0.1920\;\text{GeV}^2$ ($\sqrt{s}=0.438\;\text{GeV}$):
  $$\frac{|[\Delta M_l^I(s+i\epsilon)-\Delta M_l^I(s-i\epsilon)]/(2i\Omega_l^I) - s\,g_l^I|}{|s\,g_l^I|} = 2.79\times 10^{-16}\;(I=0),\quad 2.51\times 10^{-16}\;(I=1)$$
  for $p=2,\;\Lambda_{\rm KT}=1.4\;\text{GeV}$ (`1.40e-16` / `2.51e-16` for sharp cutoff at $s_{\max}$).
- **Exact isospin sum rule**: `f_pipi` matches `f_pipi_check = (3*I_00 + 1.5*I_m0)/I_pm` to 15 digits (`2.2331041502118985` vs `2.2331041502118976` for `p=2`; `2.239526885281166` vs `2.2395268852811654` for sharp cutoff).
- **Tail-continuation and cutoff sensitivity** (relative to `no_KT`: $\pi^+\pi^- = 0.004445$, $\pi^0\pi^0 = 0.000973$, $\pi^-\pi^0 = 0.004999$, $\text{tot} = 0.010417$, $f_{\pi\pi} = 2.3433$):

| Case | $\sqrt{L_{\rm end}}$ [GeV] | Tail $(s_{\max}/s)^p$ | $\Delta\Gamma_{\pi^+\pi^-}$ [%] | $\Delta\Gamma_{00}$ [%] | $\Delta\Gamma_{-0}$ [%] | $\Delta\Gamma_{\rm tot}$ [%] | $f_{\pi\pi}$ | $00/\pi^+\pi^-$ | $-0/\pi^+\pi^-$ |
|---|---|---|---|---|---|---|---|---|---|
| `sharp_smax` (no tail) | 0.555 | none | +15.05 | +33.24 | +0.89 | +9.96 | **2.2395** | 0.2535 | 0.9860 |
| `p4_1p4GeV` | 1.40 | $p=4$ | +24.07 | +44.80 | +7.92 | +18.25 | 2.2336 | 0.2555 | 0.9781 |
| `p2_1p0GeV` | 1.00 | $p=2$ | +28.69 | +50.60 | +11.62 | +22.55 | 2.2315 | 0.2562 | 0.9753 |
| **`p2_1p4GeV` (nominal)** | **1.40** | **$p=2$** | **+28.75** | **+50.35** | **+11.92** | **+22.69** | **2.2331** | **0.2556** | **0.9775** |
| `p2_2p0GeV` | 2.00 | $p=2$ | +28.72 | +50.24 | +11.96 | +22.69 | 2.2335 | 0.2555 | 0.9780 |
| `p1_1p4GeV` | 1.40 | $p=1$ | +33.46 | +54.78 | +16.85 | +27.48 | 2.2384 | 0.2539 | 0.9846 |
| `p2_1p4GeV_P1perp` | 1.40 | $p=2$ ($P_1'$) | +28.01 | +50.35 | +10.62 | +21.75 | 2.2287 | 0.2571 | 0.9716 |

**Key takeaway**: While the **absolute** KT rate shift is strongly sensitive to the assumed high-$s'$ continuation above $\sqrt{s_{\max}} = 0.555\;\text{GeV}$ (`pm`: `+15.1%` sharp to `+33.5%` for $p=1$; `tot`: `+10.0%` to `+27.5%`; `-0`: `+0.9%` sharp to `+16.9%` because the $\rho(770)$ pole sits above $\sqrt{s_{\max}}$), the **isospin ratio $f_{\pi\pi}$** is stable across *all* KT continuations (`2.2287–2.2395`, shifted down by $\approx -0.11$ from `no_KT = 2.3433` due to the stronger $\sigma/I=0$ enhancement relative to $I=1$). We do **not** claim convergence of the absolute KT shift with $\Lambda_{\rm KT}$; the full spread (`err_f_kt_spread = 0.1102`, spanning `no_KT` through `P1-perp`) is propagated into `err_f_seq_D` and both $B^+$ and $B^0$ $f_{\pi\pi}$ uncertainties. (Note: `tail_and_cutoff_sensitivity` uses $(n_s,n_t)=(28,24)$; full $(36,32)$ `p2_1p4GeV` gives `+28.75% / +50.36% / +11.92% / +22.70%`, `f_pipi = 2.2331`, identical to 0.01%.)

### 3.5 Zero-Free-Parameter Narrow $D^*\pi\pi$ Predictions and Updated Gap Impact

Anchoring $|g_{\rm eff}|^2$ to Belle 2022 (`arXiv:2211.09833`): $\mathcal{B}(B^+\to D_1(\to D^0\pi^+\pi^-)\ell^+\nu) = (0.105\pm0.014)\%$, $\mathcal{B}(B^+\to D_1(\to D^{*-}\pi^+)\ell^+\nu) = (0.249\pm0.027)\%$, and arXiv:2605.03021 $\mathcal{B}(B^+\to D_2^{*0}(\to D^-\pi^+)\ell^+\nu) = (1.71\pm0.15)\times 10^{-3}$ (with consistent $q_0^{\rm BW} = 0.50\;\text{GeV}$ giving $\mathcal{B}(D_2^{*0}\to D^-\pi^+) = 0.4409$; note PDG ratio 1.54 gives $0.404$, $q_0=0.25$ gives $0.381$, absorbed into the 35% model uncertainty):

- **Narrow $D_1, D_2^*$ branching fractions**: $\mathcal{B}(D_1\to D^*\pi) = 59.3\%$, $\mathcal{B}(D_1\to D\pi\pi) = 39.1\%$ ($D^0\pi^+\pi^-$: $16.7\%$), $\mathcal{B}(D_1\to D^*\pi\pi) = 1.62\%$ ($D^{*0}\pi^+\pi^-$: $0.70\%$), $\mathcal{B}(D_2^*\to D^*\pi\pi) = 8.26\%$ ($D^{*0}\pi^+\pi^-$: $3.55\%$).
- **Predicted $B^+ \to D_1/D_2^*(\to D^{*0}\pi^+\pi^-)\ell^+\nu$**:
  - $D_1$: `0.0044%` ($B^0$: `0.0041%`),
  - $D_2^*$: `0.0138%` ($B^0$: `0.0128%`),
  - **Narrow sum**: **`(0.0182 ± 0.0068)%`** vs. Belle 2022 observed `(0.070 ± 0.017)%` (**`2.83σ` non-narrow excess** `(0.0518 ± 0.0183)%`; consistent with Belle 2022 $B^0$: `(0.051 ± 0.023)%`).
- **Non-$D_1$ $B \to D\pi^+\pi^-\ell\nu$ excess**:
  - $B^+$: `(0.068 ± 0.023)%` (`39.3%` of total `0.173%`),
  - $B^0$: `(0.043 ± 0.027)%` (`29.7%` of total `0.145%`), qualitatively confirming BaBar 2015's $D_1$-veto excess (`84.3 ± 27.7` of `171 ± 30` events, `arXiv:1507.08303`).
  - $D_1(2420)$–$D_1'(2430)$ mixing systematic: taking $|\theta_1| = 5.7^\circ$ gives $\sin\theta_1 = 0.099$ ($\sin^2\theta_1 = 0.010$), contributing an $\mathcal{O}(10\%)$ amplitude / $\mathcal{O}(20\%)$ rate systematic already covered by the 35% theory uncertainty on the narrow $D^*\pi\pi$ sum.
- **Updated isospin extrapolation factors** (replacing arXiv:2605.03021's uniform $9/4 \pm 3/4$; non-$D_1$ dipion fraction assigned $2.25 \pm 0.75/\sqrt{3}$ [1$\sigma$ uniform over $\sigma$ vs. $\rho$] plus worst-case envelope, and full KT projection+tail spread `err_f_seq_D = 0.1103` propagated into both $B^+$ and $B^0$):
  - **$f_{\pi\pi}(B^+) = 2.240 \pm 0.183$** (worst-case range `[1.878, 2.601]`), **$f_{\pi\pi}(B^0) = 2.238 \pm 0.150$**;
  - **$f_{\pi\pi}^* = 2.269 \pm 0.321$** (using propagated `err_frac_narrow_Ds = 0.1156`; `BF_B0_Dst_pipi_all_charges` reuses $B^+$'s $f_{\pi\pi}^*$ under isospin symmetry);
  - All-charge branching fractions: $\mathcal{B}(B^+\to D\pi\pi\ell^+\nu) = (0.387\pm0.053)\%$, $\mathcal{B}(B^+\to D^*\pi\pi\ell^+\nu) = (0.159\pm0.045)\%$, $\mathcal{B}(B^0\to D\pi\pi\ell^+\nu) = (0.325\pm0.054)\%$, $\mathcal{B}(B^0\to D^*\pi\pi\ell^+\nu) = (0.116\pm0.054)\%$.
  - **Shift in $DX$ gap vs. arXiv:2605.03021 central ($2.25$)**: **`+0.0005%`** ($B^+$, vs. $0.44\pm0.23\%$) and **`+0.0008%`** ($B^0$, vs. $1.01\pm0.38\%$). Our derived $f_{\pi\pi}^{(*)}$ tighten the isospin-factor error by **2.3–5.0×** while confirming the gap central values of arXiv:2605.03021.

---

## 4. Part B: $B \to D^{(*)}\eta\ell\nu$ Beyond $D\eta$ S-Wave (`d_eta_beyond_swave.py`)

We compute all partial waves $L = 0, 1, 2$ for both $B \to D\eta\ell\nu$ and $B \to D^*\eta\ell\nu$ using:
1. **$0^+$ S-wave ($D\eta$, $D_s K$ benchmark)**: exact reproduction of arXiv:2605.03021 with `MX0 = 2.60 GeV` high-mass continuation $f(M) = f(M_0)\frac{M_0^2}{2M^2}[1+(M_0/M)^{2n}]$ anchored to $\mathcal{B}(B^+\to (D^-\pi^+)_S\ell^+\nu) = (1.23\pm0.27)\times 10^{-3}$ (giving $P_{\rm norm} = 1.816\times 10^{-3}$).
2. **$1^+$ S-wave ($D^*\eta$, $D_s^* K$, validated on $D^*\pi$)**: HQSS + Du et al. (2017) $1^+$ coupled-channel $T$-matrix (`MX0 = 2.75 GeV`) with exact BLR weak-production kernel ratio $K_{1^+}(M_X,q^2)/K_{0^+}(M_X,q^2)$ (checked with $\mathcal{O}(1/m_Q,\alpha_s)$ BLR corrections and `scale_mode="hqss"` LECs).
3. **P-wave virtual tails ($D^*$ in $D\eta$; $D, D^*$ in $D^*\eta$)**: parameter-free anchor to PDG $\Gamma(D^{*+})$ (`g_1 = 8.409 GeV` in the $\Gamma = g_1^2 q^3/(6\pi M^2)$ convention; note arXiv:2509.12133 quotes $g_1 = 4.877\;\text{GeV}$ using $2\pi M^2$, differing by $\sqrt{3}$ — numerics solve $g_1^2$ directly from PDG $\Gamma(D^{*+}\to D^0\pi^+)$) and BLPR $B\to D^{(*)}$ form factors via quark-flavor $\eta$–$\eta'$ mixing $|g_{D^{(*)}D^{(*)}\eta}/g_{D^{(*)+}D^{(*)}\pi^+}|^2 = \frac{1}{2}\cos^2\phi_P$ with $\phi_P = 39.3^\circ$ (`0.2994`, **1.80×** pure octet `1/6 = 0.1667`). Total virtual $D^{*0}(M_X)$ widths include both open $D^*\to D\pi$ (spin factor 1) and $D^*\to D^*\pi$ (spin factor 2) modes. Nominal Blatt–Weisskopf scale $q_0^{\rm BW} = 0.50\;\text{GeV}$; variation to $q_0^{\rm BW} = 0.25\;\text{GeV}$ dominates the tail uncertainty and is quoted explicitly.
4. **P-wave higher vectors $D_1^*(2600)/D_1^*(2760)$**: anchored to the non-S-wave excess in observed $B^+\to D_s^{(*)-}K^+\ell^+\nu$ (`(3.05±1.15)e-4` and `(3.01±1.24)e-4`) using the $|V_{cb}|$- and FF-norm-free ratio $R(D_1^*) = \frac{1}{2}\cos^2\phi_P \times (\text{phase space}\cdot\text{BW}^2\text{ ratio})$.
5. **D-wave $D_2^*(2460)$ tail**: anchored to arXiv:2605.03021 $\mathcal{B}(B^+\to D_2^{*0}(\to D^-\pi^+)\ell^+\nu) = (1.71\pm0.15)\times 10^{-3}$ (rescaling factor `1.198`) and HQSS $q^5$ D-wave damping.

**Complete $B^+ \to D^{(*)}\eta\ell^+\nu$ partial-wave budget** [units of $10^{-4}$]:

| Component | $B^+\to D^0\eta\ell^+\nu$ | $B^+\to D^{*0}\eta\ell^+\nu$ | Notes / Benchmark |
|---|---|---|---|
| $0^+/1^+$ S-wave (UChPT) | `0.562 ± 0.342` | `0.496 ± 0.995` | `2605.03021` $D^0\eta$: `0.56 ± 0.26`; $D_s^- K^+$: `1.518 ± 0.495` (lit `1.58 ± 0.78`); $D_s^{*-} K^+$: `1.982 ± 1.430` |
| — $1^+$ $1/m_Q$ / `scLEC` checks | — | `0.188` / `0.766` | Validation $D^{*-}\pi^+$: `1.530e-3` (HQSS), `0.816e-3` ($1/m_Q$) vs. Belle 2022 $D_1'$ `(1.38±0.37)e-3` |
| P-wave virtual $D/D^*$ tail ($q_0=0.50$) | `0.843 ± 0.531` | `1.433 ± 0.934` | At $q_0=0.25$: `0.328` / `0.544`; pure octet: `0.470` / `0.798` |
| P-wave $D_1^*(2600/2760)$ | `0.592 ± 0.517` | `0.478 ± 0.893` | Ratios $R_{2600,2760}$: `0.412, 0.360` ($D$); `0.527, 0.402` ($D^*$); octet `R_{2600}(D)=0.229` |
| D-wave $D_2^*(2460)$ tail | `0.308` (±25%) | `0.116` (±30%) | Pure octet $D\eta$: `0.172` |
| **Total $B^+$** | **`2.31 ± 0.82`** | **`2.52 ± 1.63`** | **Sum: `4.83 ± 1.83`** |
| **Total $B^0$** ($\tau_{B^0}/\tau_{B^+}$) | **`2.14 ± 0.76`** | **`2.34 ± 1.52`** | — |
| Fraction of Belle II `0.90%` | **`2.56%`** | **`2.80%`** | Combined: **`2.68%`** of `1.80%` |

*Honest error discussion*: The `200%` relative uncertainty on $(D^{*0}\eta)_S$ combines the `1/m_Q` BLR kernel shift (`0.496 -> 0.188`), the `scale_mode="hqss"` LEC shift (`0.496 -> 0.766`), Liu 2012 T-matrix MC spread (`69.1%`), and `MX0` matching (`2.60` vs. `2.75 GeV`). The $q_0^{\rm BW} = 0.25\text{--}0.50\;\text{GeV}$ range drives a **2.6×** shift in the virtual $D/D^*$ P-wave tails. Even at the upper $+2\sigma$ edge, $B \to D^{(*)}\eta\ell\nu$ accounts for $<10\%$ of Belle II's assumed `1.80%` — decisively confirming (now across *all* partial waves $L=0,1,2$ and *both* $D\eta$ and $D^*\eta$) that $B \to D^{(*)}\eta\ell\nu$ cannot fill the $\sim 1.8\%$ inclusive-minus-exclusive gap.

**2D quadrature convergence** (`d_eta_beyond_swave.py`):

| $(n_M, n_q)$ | $(D\eta)_S / (D\pi)_S$ | $(D^*\eta)_S / (D\pi)_S$ | $(D\eta)_P$ tail |
|---|---|---|---|
| (24, 8) | 0.04569732 | 0.04034984 | `8.43734e-5` |
| (48, 16) | 0.04569732 | 0.04034405 | `8.43406e-5` |
| **(64, 20)** (used) | **0.04569732** | **0.04034679** | **`8.43382e-5`** |
| (96, 28) (1 step beyond) | 0.04569732 | 0.04034692 | `8.43365e-5` |

---

## 5. Comparison to Belle II Gap Modeling and `arXiv:2605.03021`

| Mode ($B^+$) | Belle II `2512.08056` [%] | `2605.03021` [%] | **This work (PC-006586)** [%] |
|---|---|---|---|
| $D\eta\ell\nu$ | `0.90 ± 0.90` | `0.0056 ± 0.0026` ($S$ only) | **`0.0231 ± 0.0082`** ($S+P+D$) |
| $D^*\eta\ell\nu$ | `0.90 ± 0.90` | — (qualitative) | **`0.0252 ± 0.0163`** ($S+P+D$) |
| $D\pi\pi\ell\nu$ (all charges) | `0.07 ± 0.09` | `0.389` (central, $f=2.25\pm0.75$) | **`0.387 ± 0.053`** ($f=2.240\pm0.183$) |
| $D^*\pi\pi\ell\nu$ (all charges) | `0.22 ± 0.10` | `0.158` (central, $f^*=2.25\pm0.75$) | **`0.159 ± 0.045`** ($f^*=2.269\pm0.321$) |
| $D_1/D_2^* \to D^{*0}\pi^+\pi^-$ | — | — | **`0.0182 ± 0.0068`** (obs `0.070 ± 0.017`) |

Our results quantitatively confirm that Belle II's `2512.08056` gap assignment overestimates $B \to D^{(*)}\eta\ell\nu$ by a factor of ~`37×` while underestimating $B \to D\pi\pi\ell\nu$ by ~`5.5×`, and reinforce the conclusion of arXiv:2605.03021 that the bulk of the remaining inclusive gap resides in $D_s/\Lambda_c X\ell\nu$ (plus higher-multiplicity $D^{(*)}3\pi$, $D_s^{(*)}K\pi$).

---

## 6. Summary of Uncertainty Budgets

- **$B \to D^{(*)}\pi\pi\ell\nu$**: (i) `Liu 2012` UChPT LECs (propagated via 60 MC draws: $\delta f_{\pi\pi}^{\rm seq} = 0.003$, $\delta(\text{ratio } D_1\to D^*/D) = 10\%$, $\delta(\text{ratio } D_2^*\to D^*/D_1) = 8\%$); (ii) KT tail continuation (sharp $0.555\;\text{GeV}$ vs. $p=1,2,4$), $P_1'$ projection, and coupled-source variation ($\delta f_{\pi\pi}^{\rm KT} = 0.110$, $\delta f_{\pi\pi}^{\rm src} = 0.002$; absolute KT rate shift `+15.1%..+33.5%` on $\pi^+\pi^-$, `+10.0%..+27.5%` on total); (iii) $D_1$–$D_1'$ mixing ($\theta_1\approx 5.7^\circ$, $\sim 10\%$ amplitude / $20\%$ rate); (iv) non-$D_1$ dipion $I=0$ vs. $I=1$ composition (dominant error on $f_{\pi\pi}$: $\pm 0.183$, worst-case `[1.878, 2.601]`; and $f_{\pi\pi}^*$: $\pm 0.321$ using propagated `err_frac_narrow_Ds = 0.1156`); (v) Belle 2022 experimental errors (`13%` on $D_1\to D\pi^+\pi^-$, `24%` on $D^{*0}\pi^+\pi^-$); (vi) `br_D2_Dmpip` $q_0^{\rm BW}$ dependence (`0.381–0.441`).
- **$B \to D^{(*)}\eta\ell\nu$**: (i) $(D^-\pi^+)_S$ normalization (`22%`); (ii) `Liu 2012` T-matrix MC (`55%` on $D\eta$, `69%` on $D^*\eta$, `21–22%` on $D_s^{(*)}K$); (iii) $1^+$ HQSS breaking (`1/m_Q` kernel and `scale_mode="hqss"`); (iv) `MX0` high-mass matching (`2.60` vs. `2.70/2.75 GeV`); (v) Blatt–Weisskopf radius $q_0^{\rm BW} = 0.25\text{--}0.50\;\text{GeV}$ (dominant on virtual $D/D^*$ P-wave tails); (vi) $D_1^*(2600)$ vs. $D_1^*(2760)$ attribution + 30% SU(3) breaking + `Ds(*) K` experimental errors.

---

## 7. What Remains Open

1. **First-principles lattice QCD $1 \to 3$ weak-current matrix elements** $\langle D^{(*)}\pi\pi | V_\mu - A_\mu | B\rangle$ (and non-perturbative $B \to D_1^*/D_0^*/D_1'$ form factors in the finite-volume Lüscher–Briceno–Hansen–Sharpe formalism).
2. **NNLO $\mathcal{O}(\Lambda_{\rm QCD}^2/m_c^2)$ HQET corrections** and complete $\mathcal{O}(1/m_c)$ $D_1$–$D_1'$ / $D_0^*$–$D_2^*$ mixing in the $B \to D^{(*)}\pi\pi$ production amplitude.
3. **Full multi-iteration 3-body Khuri–Treiman equations** coupling crossed $D\pi \leftrightarrow \pi\pi$ discontinuities simultaneously (and extending KT rescattering to $D_1/D_2^*\to D^*\pi\pi$, where $m_{\pi\pi}^{\max} \le 0.453\;\text{GeV}$ makes $\pi\pi$ FSI smaller than in $D_1\to D\pi\pi$, and coupled $\pi\pi$–$K\bar{K}$ Omnès matrix above $0.9\;\text{GeV}$).
4. **First-principles determination of the non-$D_1$ dipion subtraction constants** (currently constrained by Belle 2022 / BaBar 2015 totals; Belle II differential $(m_{\pi\pi}, M_{D^{(*)}\pi\pi}, q^2)$ data are required to separate $\sigma/f_0(980)$ from $\rho(770)$ and determine their relative phase).
5. **Remaining semileptonic gap channels outside PC-006586**: $B \to D_s^{(*)} X\ell\nu$, $B \to \Lambda_c X\ell\nu$ (the $\sim 1.1\text{--}1.3\%$ dominant gap in arXiv:2605.03021), and $B \to D^{(*)}3\pi\ell\nu$.
6. **Direct Chew–Mandelstam $\mathrm{Re}\,\Sigma_1(s)$** in the virtual $D/D^*$ P-wave tail (omitting it accounts for the ~15% excess in our zero-parameter $B^+ \to (D^-\pi^+)_P$ cross-check relative to arXiv:2605.03021).

---

## 8. References (All arXiv LaTeX Sources Opened)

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
- BaBar Collaboration (J. P. Lees et al.), arXiv:1507.08303, *Phys. Rev. Lett.* 116, 041801 (2016).
- P. Brandão, B. Agatão, L. M. Abreu, K. P. Khemchandani, and A. Martínez Torres, arXiv:2512.24370 (related non-semileptonic $D_1(2420)$ coupled-channel lineshape work).
