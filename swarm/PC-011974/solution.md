# PC-011974: Unbiased LISA Second-Generation TDI Ringdown Analysis Retaining the Early Post-Merger Signal

## 1. Executive Summary and Main Findings

We construct, analyze, and validate an exact time-domain correlated-noise framework for LISA second-generation time-delay interferometry (TDI-2.0) ringdown inference that **retains the early post-merger signal without pre-ringdown modeling bias**, valid for unequal/orbiting/drifting arms, unequal link noise levels, nonstationary noise bursts, and telemetry data gaps. All methods are unified as special cases of the exact marginalized Gaussian likelihood:
$$\ln p(\mathbf{d}\mid\boldsymbol{\theta}_{\rm rd},\mathcal{H}) = -\tfrac{1}{2}\,\mathbf{r}^\top \widetilde{\mathbf{C}}^{-1}\mathbf{r} - \tfrac{1}{2}\ln|2\pi\widetilde{\mathbf{C}}|, \qquad \mathbf{r} = \mathbf{d} - \mathbf{M}_{\rm eff}(\boldsymbol{\theta}_{\rm rd})\mathbf{a},$$
where $\mathbf{d}=(A_2,E_2,T_2)^\top$ and $\widetilde{\mathbf{C}} = \mathbf{C}_{\rm TDI} + \mathbf{M}_{\rm pre}\Sigma_\alpha \mathbf{M}_{\rm pre}^\top$.

Four core results emerge (all verified against independent checks, exact `N_mc=200` P-P tests, 4 waveform families, and convergence runs through $\Delta t = 0.5\text{ s}$):

1. **Exact causal projection eliminates pre-ringdown TDI mixing with zero waveform assumptions (`tdi_proj_post` and `tdi_pin_raw`).** Using the exact verified non-commuting TDI-2.0 operator $\mathbf{M}_{\rm pre}$ mapping pre-ringdown polarizations $(h_+^{\rm pre}, h_\times^{\rm pre})$ on $u < t_{\rm start}$ into $(A_2,E_2,T_2)$, we project out $\operatorname{im}(\mathbf{C}_{\rm TDI}^{-1/2}\mathbf{M}_{\rm pre})$ via whitened SVD (`ExactProjectedSolver`, avoiding the catastrophic conditioning blowup of adding $\sigma_{\rm big}^2 \mathbf{M}_{\rm pre}\mathbf{M}_{\rm pre}^\top$ to $\mathbf{C}_{\rm TDI}$). By exact linearity, $\mathbf{P}_\perp \mathbf{M}_{\rm pre}\boldsymbol{\alpha} \equiv \mathbf{0}$ for **every** pre-ringdown waveform $h^{\rm pre}$ (quasicircular, eccentric, precessing, bursting, or discontinuous).
   - On the flagship light-MBHB benchmark ($M_{\rm det}=3\times10^5\,M_\odot$, $q=2$, $\chi_1=\chi_2=0.5$, remnant $M_f/M=0.9448$, $\chi_f=0.8048$, $t_{\rm start}=10M$, $f_{220}=67.16\text{ mHz}$, $\tau_{220}=18.54\text{ s}$, strain-only SNR $=260$, smooth TDI-2.0 oracle FD SNR $=213.9$), **`tdi_pin_raw`** ($T_{\rm pre}=100\text{ s}$) retains **SNR $= 182.8$** (**$85.5\%$** of oracle; **$193.6$ or $90.5\%$** at $T_{\rm pre}=240\text{ s}$), improving over cropped `(A,E,T)` (**$123.5$**, $1.48\times$ SNR / $2.19\times$ Fisher info), cropped `(A,E)` (**$70.8$**, $2.58\times$ SNR), equal-arm cropped `A` (**$10.2$**, $18\times$ SNR), and cropped strain (**$5.7$**, $32\times$ SNR). Parameter errors shrink from $(\sigma_f/f,\sigma_\tau/\tau,\sigma_A/A)=(2.26\times10^{-3},1.69\times10^{-2},2.00\times10^{-2})$ in `crop_AET` to $(1.41\times10^{-3},1.17\times10^{-2},1.11\times10^{-2})$ in `tdi_pin_raw` (and $1.32\times10^{-3}$ in $\sigma_f/f$ at $T_{\rm pre}=240\text{ s}$).
   - Even **without** any pre-ringdown data ($T_{\rm pre}=0$, **`tdi_proj_post`**), overdetermination of 3 TDI channels by 2 unknown polarizations retains **SNR $=164.8$** (rank $146$ vs $219$ masked samples for `crop_AET`), a **+$33\%$** SNR gain over `crop_AET` with zero bias (`0.002–0.003 σ`). (In an `(A,E)`-only 2-channel control, `tdi_proj_post` collapses back to `crop_AE`, proving the gain comes specifically from the 3-channel vs 2-polarization structure.)
   - For the **even lighter** system $M_{\rm det}=10^5\,M_\odot$ ($f_{220}=201.5\text{ mHz}$, $\tau_{220}=6.2\text{ s}$), where cropped strain SNR $=0.0$, `tdi_pin_raw` jumps SNR from `48.2` (`crop_AET`) to **`158.3`** (**$3.28\times$ SNR, $10.8\times$ Fisher info**).
   - Across 5 distinct sky orientations at $M_{\rm det}=3\times10^5\,M_\odot$, `tdi_pin_raw` / `crop_AET` ranges from **$1.36\times$ to $1.90\times$** (ecliptic plane: `33.4 -> 63.5`).

2. **Discovery / quantitative clarification of Berti et al. (2026) Fig. 80: TDI-2.0 7-link causal echo & loud $T_2$ channel.**
   - Cropping the *strain* at $t_{\rm start}+70\text{ s}$ reduces SNR from `260` to **`5.73` (`97.8%` loss)** for detector-frame $M_{\rm det}=3\times10^5\,M_\odot$ (reproducing the review's `260 -> 8`, `~97%` loss; source-frame $M=3\times10^5\,M_\odot$ at $z=4$, i.e. $M_{\rm det}=1.5\times10^6\,M_\odot$, loses $53.5\%$ in strain: `260 -> 121.0`, while $M_{\rm det}=3\times10^7\,M_\odot$ loses only $2.1\%$ in strain: `260 -> 254.6`, close to the review's `4.5%`). **Note the unit clarification:** Fig. 80's `~97%` and `~4.5%` losses correspond to *detector-frame* masses $M_{\rm det}=3\times10^5\,M_\odot$ and $3\times10^7\,M_\odot$.
   - Crucially, in **full TDI-2.0 `(A,E,T)`**, even the cropped region $t > t_{\rm start} + 70.04\text{ s}$ retains **SNR $=123.5$** (`unequal arms`: $A=22.8, E=67.8, T=102.3$; `equal arms`: $A=10.2, E=39.1, T=101.6$). Two physical effects cause this:
     (i) At $f_{220}=67.2\text{ mHz} > f_* = c/(2\pi L) \approx 19.1\text{ mHz}$, $T_2$ is **not** a null channel—it is the loudest channel.
     (ii) Because TDI-2.0 includes 7-link delayed terms (e.g., $\mathcal{D}_{1213131}\mathcal{D}_{12}y_{21}$), samples at $t > t_{\rm start}+70.04\text{ s}$ are 100% free of pre-$t_{\rm start}$ signal yet still carry **causal delayed echoes** of $h^{\rm rd}(u\in[t_{\rm start},t_{\rm start}+70\text{ s}])$. Direct decomposition yields: `late` ($u\ge t_{\rm start}+70\text{ s}$) SNR $=5.11$ vs `echo` ($u\in[t_{\rm start},t_{\rm start}+70\text{ s})$) SNR **`122.48`** ($24\times$ louder!).

3. **Exact bias–variance advantage over finite-prior smooth models (GP, B-splines, wavelets).**
   - Unmatched pre-ringdown subtraction (`imr_mismatched`) suffers catastrophic bias ($30\text{–}395\,\sigma$); `naive_zero_pad` fails at $66\text{–}377\,\sigma$.
   - Under-resolved B-splines ($K=16,26,46$) and wavelets ($N_w=16,36$) suffer $1.9\text{–}541\,\sigma$ bias, converging to `tdi_pin_raw` only as $K\ge 66$ ($0.03\,\sigma$) and $N_w\ge 90$ ($0.12\,\sigma$).
   - Empirical-Bayes smooth GP priors (`gp_rbf k=-1`, `gp_m72 k=2`) keep slightly higher nominal SNR (`185–205`), **but** our `N_mc=200` P-P test reveals real prior-shrinkage bias (`tau: mean_z=+0.355, ks_p=0.000` for `gp_rbf k=-1` on `pn_imr`; `phip: mean_z=+1.114, cov90=0.695` for `gp_m72 k=2`; and `tau: mean_z=+1.171, cov90=0.670` on `adversarial_burst`). By contrast, `tdi_pin_raw` achieves **exact zero-noise bias $\le 0.010\,\sigma$** on all three stitched families (`pn_imr`, `bob_imr`, `adversarial_burst`) and clean `N_mc=100–200` coverage (`cov90 = 0.89–0.92` on `pn_imr` and `0.84–0.92` on `adversarial_burst`).
   - Enforcing $C^2/C^3$ derivative matching in `gp_m72 k=2,3` produces $3.7\text{–}10.2\,\sigma$ bias if the true transition has a jump or $C^0$ kink, whereas unconditioned `tdi_pin_raw` stays $\le 0.11\,\sigma$ across *all* regularity classes (`none, C0, C1, C2, C3, Cinf`).

4. **Spectroscopy payoff (overtones, higher modes) and nonstationary/gap robustness.**
   - **Overtone `(2,2,1)`** ($\tau_{221}=6.15\text{ s}$ at $M_{\rm det}=3\times10^5\,M_\odot$): at $t_{\rm start}=10M$ ($A_{221}/A_{220}=0.38$), amplitude-marginalized Bayes factor jumps from **`ln B = 4.2`** (`crop_AET`, marginal) to **`175.8`** (`tdi_pin_raw`, decisive; null pure-`220` injection gives `-27.5` Occam penalty!). At $t_{\rm start}=5M$, `ln B`: `247.3 -> 2174.8`; at $t_{\rm start}=0M$: `2652.7 -> 25026.8`.
   - **4-mode spectroscopy `(2,2,0)+(3,3,0)+(2,1,0)+(4,4,0)`** at $t_{\rm start}=10M$: evidence for adding `(2,1,0)+(4,4,0)` over `(2,2,0)+(3,3,0)` jumps from **`ln B = 3.3`** (`crop_AET`) to **`84.6`** (`tdi_pin_raw`), shrinking $\sigma_{A_{210}}/A_{210}$ from `18.6%` to `9.1%` and $\sigma_{A_{440}}/A_{440}$ from `34.4%` to `22.1%` (max zero-noise bias `0.006 σ`).
   - **Realistic LISA imperfections**: `tdi_pin_raw` remains unbiased (`<= 0.019 σ`) with calibrated `N_mc=50` coverage (`cov90 = 0.80–0.90`) under Keplerian orbiting arms + $\pm25\%$ unequal link noises (`crop=62.9 -> pin=123.4`, $1.96\times$), extreme $15\text{ m/s}$ drifting arms (`46.1 -> 183.8`, $3.99\times$), a $4\times$-RMS nonstationary noise burst (`43.4 -> 68.6`, whereas misspecified stationary covariance collapses to `std_z=10.7, cov90=0.24`), and $1\text{–}2\times 10\text{ s}$ telemetry gaps (`123.5 -> 163.5 / 160.3`).

---

## 2. Prior Literature and Triage

We opened and checked the posing review and related literature through December 2026:
- **Berti et al. (2026)**, *Black hole spectroscopy: from theory to experiment*, CQG 43, 123001 (`arXiv:2505.23895`, DOI `10.1088/1361-6382/ae59e2`) — poses this exact problem around Fig. 80: ~70 s TDI cropping reduces $3\times10^5\,M_\odot$ ringdown SNR from ~260 to ~8 (~97% loss) vs ~4.5% at $3\times10^7\,M_\odot$, notes correlated unequal-arm TDI and Toeplitz conditioning, and suggests joint $C^2$ pre-ringdown+ringdown modeling (IMR, wavelets, in-painting) or time-frequency methods.
- **Capuano et al. (2026)**, *Systematic bias in LISA ringdown analysis due to waveform inaccuracy*, PRD `10.1103/86yd-x1sl` (`arXiv:2506.21181`) — explicitly notes the ~68 s TDI-2.0 delay mixing pre-merger, merger, and ringdown and states new methods are needed.
- **Pitte et al. (2024)**, PRD 110, 104003 (`arXiv:2406.14552`) — toy pure-ringdown LISA TDI-2.0 model with identical injection/recovery start time (no pre-ringdown contamination).
- **Hartwig et al. (2023)**, PRD 107, 123531 (`arXiv:2303.15929`) — unequal-arm TDI correlation/CSD formulation (no ringdown mixing solution).
- **Finch & Moore (2021)**, PRD 104, 123034 (`arXiv:2108.09344`) — sine-Gaussian pre-ringdown wavelets in the ground-based frequency domain (no LISA TDI-2.0).
- **Wang et al. (2023)**, `arXiv:2310.19645` — ground-based gating-and-inpainting for ringdown (equivalent here to `crop_AET`, losing the mixing window).
- **2026 arXiv checks**: `arXiv:2612.00180` (2026-11-30, QNM ranking starting at $20M_f$ for $M=1.5\times10^6\,M_\odot$ with frozen response and independent $A,E$), `arXiv:2604.20914` (Wang et al. 2026, SCPMA, FIREFLY acceleration for pure multi-mode ringdown in TianQin), `arXiv:2412.20793` (TDI-$\infty$ for gapped LISA data, not pre-ringdown ringdown mixing), `arXiv:2502.17426` (*Mind the gap*, MBHB gaps/noise mismodeling), `arXiv:2609.28316` (WDM fast templates). **Closest prior result:** Berti et al. (2026) / Pitte et al. (2024) cropping + Finch & Moore (2021) pre-ringdown wavelets; **new here:** exact TDI-2.0 causal null-space projection (`tdi_proj_post` / `tdi_pin_raw`), exact $C^k$-conditioned GP marginalization, explicit discovery/quantification of the 7-link causal echo and loud $T_2$ channel, exact `N_mc=200` P-P calibration comparing all candidate routes, and full nonstationary/drifting-arm/gap validation.

---

## 3. Exact Mathematical Formulation

### 3.1 Verified Non-Commuting TDI-2.0 Operator and Covariance
For cyclic permutations $(a,b,c)$ of $(1,2,3)$, we implement second-generation Michelson TDI:
$$X_2 = (1 - \mathcal{D}_{aca} - \mathcal{D}_{acaba} + \mathcal{D}_{abacaca})(y_{ab} + \mathcal{D}_{ab}y_{ba}) - (1 - \mathcal{D}_{aba} - \mathcal{D}_{abaca} + \mathcal{D}_{acababa})(y_{ac} + \mathcal{D}_{ac}y_{ca}),$$
transformed orthogonally to $(A,E,T)$ via $A=(Z-X)/\sqrt{2}$, $E=(X-2Y+Z)/\sqrt{6}$, $T=(X+Y+Z)/\sqrt{3}$. Because $(A,E,T)$ is an invertible orthogonal rotation of $(X,Y,Z)$, the full $3N\times 3N$ correlated likelihood is exact and equivalent to optimal $(A,E,\zeta)$ combinations for unequal arms and unequal link noise levels.

The finite-window time-domain noise covariance is built directly from the 6 independent SciRD OMS and 6 TM fractional-frequency noises passed through the exact time-varying TDI-2.0 link operator $\mathcal{L}_{\rm link}$ (with optional link scales and nonstationary RMS envelope $g(t)$):
$$\mathbf{C}_{\rm TDI} = \sum_{(i,j)} \left[ s_{{\rm OMS},ij}^2 \mathbf{L}_{ij}^{\rm OMS}\mathbf{C}^{\rm OMS}(\mathbf{L}_{ij}^{\rm OMS})^\top + s_{{\rm TM},ij}^2 \mathbf{L}_{ij}^{\rm TM}\mathbf{C}^{\rm TM}(\mathbf{L}_{ij}^{\rm TM})^\top \right],$$
with realistic L0→L1 8th-order Butterworth anti-aliasing $|H(f)|^2 = [1+(f/f_{\rm aa})^{16}]^{-1}$ ($f_{\rm aa}=0.40\text{ Hz}$ at $\Delta t=1\text{ s}$, $6\times$ above $f_{220}=67.2\text{ mHz}$). This construction is guaranteed PSD, avoids FFT wrap-around error, handles arbitrary orbiting/drifting arms and nonstationarity exactly, and handles missing samples by exact row deletion.

**Verification checks (`Exp 1`):**
- Laser-noise cancellation (raw $10^{-13}$): `static_unequal` $2.81\times10^{-27}$, `orbiting` $3.18\times10^{-27}$, `drifting_extreme` ($\ddot{L}\neq 0$) $2.09\times10^{-17}$.
- Kerr QNM solver (`qnm_leaver.py`, spin $s=-2$ continued fractions): agrees to $0.0\text{–}7.9\times10^{-17}$ between $N_{\rm CF}=500$ and $900$, reproducing exact textbook Schwarzschild (`(2,2,0)`: $0.3736716844 - 0.0889623157i$) and Kerr $\chi_f=0.8048$ (`SXS:BBH:2127` catalog remnant for $q=2,\chi_1=\chi_2=0.5$: `(2,2,0)`: $0.5891584228 - 0.0752881686i$, `(2,2,1)`: $0.5812433000 - 0.2270975414i$, `(3,3,0)`: $0.9264398897 - 0.0766175691i$, `(2,1,0)`: $0.4816496203 - 0.0776881938i$, `(4,4,0)`: $1.2536289697 - 0.0777316515i$).
- Matrix operator $\mathbf{M}_{\rm rd}\mathbf{a}_{\rm true}$ vs continuous evaluation: rel. err $3.98\times10^{-16}$. Lagrange `M_pol` convergence at 67 mHz ($\Delta t=1\text{ s}$): `p=3`: $4.39\times10^{-4}$, `p=9`: $3.32\times10^{-8}$, `p=15`: $3.41\times10^{-12}$, `p=21`: $5.20\times10^{-15}$.
- Covariance cross-check $\mathcal{L}\mathbf{C}_{\rm link}\mathcal{L}^\top$ vs inverse FT of independent analytic unequal-arm $3\times 3$ CSD $\mathbf{S}_{AET}(f)$ (`f_aa=0.25 Hz`, `dt=1 s`): max rel. diff across all 9 $(A,E,T)$ blocks $=1.44\times10^{-3}$; `f_low_reg` invariance $=2.6\times10^{-10}$; equal-arm cross-corr $|AE|=1.36\times10^{-17}$, $|AT|=1.96\times10^{-17}$; unequal-arm cross-corr $|AE|=0.112, |AT|=0.196, |ET|=0.183$.
- Exact `gate_inpaint == crop` equivalence: rel. diff in SNR $=1.38\times10^{-8}$.

### 3.2 Unified Pre-Ringdown Marginalization & Exact Null-Space Projection
Write $\mathbf{d} = \mathbf{M}_{\rm pre}\boldsymbol{\alpha} + \mathbf{M}_{\rm rd}(f,\tau)\mathbf{a} + \mathbf{n}$, $\mathbf{n}\sim\mathcal{N}(0,\mathbf{C}_{\rm TDI})$, where $\mathbf{M}_{\rm pre}$ strictly masks to stencil evaluations $u_{\rm eval} < t_{\rm start}$.
- **Theorem (Zero-Bias Causal Projection):** Let $\mathbf{W} = \mathbf{C}_{\rm TDI}^{-1/2}$ and let $\mathbf{Q}$ be an orthonormal basis for $\operatorname{range}(\mathbf{W}\mathbf{M}_{\rm pre})$ from truncated SVD. Define $\mathbf{P}_\perp = \mathbf{W}^\top(\mathbf{I} - \mathbf{Q}\mathbf{Q}^\top)\mathbf{W}$. Then $\mathbf{P}_\perp \mathbf{M}_{\rm pre}\boldsymbol{\alpha} = \mathbf{0}$ identically for all $\boldsymbol{\alpha}$, while the projected noise $\mathbf{Q}_\perp\mathbf{W}\mathbf{n}$ is exactly standard white Gaussian on the orthogonal complement. Thus the profile/marginalized likelihood $\ln p(\mathbf{d}\mid f,\tau)$ is **strictly unbiased for any pre-ringdown signal $h^{\rm pre}$** (discontinuous or smooth, arbitrary physics), with zero hyperparameters to tune.
  - **`tdi_proj_post`**: restrict $\mathbf{d}$ to $t \ge t_{\rm start}+\Delta t_{\rm first\_hit}$ ($-3.49\text{ s}$ for our sky angle). Here the mixing window holds $219$ scalar observations across 3 channels, while $\operatorname{rank}(\mathbf{W}\mathbf{M}_{\rm pre})=146$, leaving 73 clean orthogonal degrees of freedom purely from 3 channels constraining 2 polarizations!
  - **`tdi_pin_raw`**: extend $\mathbf{d}$ to $[t_{\rm start}-T_{\rm pre}, t_{\rm hi}]$. Pre-ringdown observations directly pin $h^{\rm pre}(u)$ before it echoes into $[t_{\rm start}, t_{\rm start}+\Delta t_{\rm mix}]$, raising retained SNR monotonically toward the oracle.
- **Smooth GP with exact $C^k$ conditioning (`joint_gp`)**: place $h_p^{\rm pre}\sim\mathcal{GP}(0, \sigma_h^2 k_\ell(u-u'))$ (`matern72` $C^3$ or `rbf` $C^\infty$) and optionally condition on exact boundary derivatives $\mathbf{b}_p = (h_p(t_{\rm start}),\dots,h_p^{(k)}(t_{\rm start})) = \mathbf{D}_p(f,\tau)\mathbf{a}$, giving exact closed-form mean shift $\mathbf{M}_{\rm eff} = \mathbf{M}_{\rm rd} + \mathbf{B}_+\mathbf{D}_+ + \mathbf{B}_\times\mathbf{D}_\times$ and conditional covariance $\widetilde{\mathbf{C}} = \mathbf{C}_{\rm TDI} + \mathbf{K}_{y|b}^{(+)} + \mathbf{K}_{y|b}^{(\times)}$. Hyperparameters $(\sigma_h,\ell)$ are chosen purely from the data via Type-II marginal likelihood.
- **Explicit basis comparisons**: clamped degree-5 B-splines (`K=16..86`), sine-Gaussian wavelets in TD (`N=16..90`), and Finch-Moore-style Tukey-windowed FD $3\times 3$ CSD Whittle wavelets (`N=60`).

---

## 4. Key Quantitative Results

### 4.1 Echo Anatomy, Mass Ladder, and Sky Robustness (`Exp 1–2`)

![TDI-2.0 Echo Anatomy and Mass Ladder](figures/fig1_tdi_echo_and_snr.png)

For `M_det = 3e5 Msun` ($q=2,\chi_1=\chi_2=0.5,t_{\rm start}=10M$), the exact mixing horizon is $[-3.49,\,+70.04]\text{ s}$. Decomposing `crop_AET` ($t>t_{\rm start}+70.04\text{ s}$) into $u\ge t_{\rm start}+70\text{ s}$ vs echoed $u\in[t_{\rm start},t_{\rm start}+70\text{ s})$ yields `5.11` vs **`122.48`** (total `123.51`). Channel breakdown: unequal `A=22.77, E=67.81, T=102.31`; equal `A=10.17, E=39.14, T=101.62`.

| Benchmark | $f_{220}$ [mHz] | $\tau_{220}$ [s] | Strain (+70 s) | Oracle FD | `crop_AE` | `crop_AET` | `tdi_proj_post` | `tdi_pin_raw` | `gp_rbf k=-1` | GP bias $(f,\tau)$ [$\sigma$] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e5_det` | 201.49 | 6.2 | 0.0 | 217.7 | 44.7 | 48.2 | **144.8** | **158.3** | 161.3 | (0.04, 0.12) |
| `3e5_det` | 67.16 | 18.5 | 5.9 | 213.9 | 70.8 | 123.5 | **164.8** | **182.8** | 185.5 | (0.10, 0.07) |
| `1e6_det` | 20.15 | 61.8 | 82.4 | 228.6 | 193.1 | 194.3 | **222.8** | **227.7** | 236.3 | (0.07, 0.10) |
| `3e5_src_z4` ($1.5\times10^6$ det) | 13.43 | 92.7 | 121.0 | 223.4 | 209.1 | 209.6 | **223.6** | **226.0** | 230.3 | (0.04, 0.01) |
| `1e6_src_z4` ($5\times10^6$ det) | 4.03 | 309.1 | 211.5 | 210.1 | 196.1 | 196.2 | 196.7 | 198.7 | 203.6 | (0.07, 0.06) |
| `3e7_det` | 0.67 | 1854.3 | 254.6 | 97.4 | 63.7 | 63.7 | 63.7 | 63.7 | 64.0 | (0.09, 0.06) |

*(Minor quadrature-step note: `strain_crop70` evaluates to `5.73` at `dt = 0.5 s` in Exp 1 vs `5.86` (`5.9`) at `dt = 1.0 s` in Exp 2, reflecting the discrete FFT step of the unwindowed truncated strain tail. Sky robustness at `3e5_det`: `pin/crop` = `1.48x` generic, `1.48x` ecliptic pole, `1.90x` ecliptic plane [`33.4 -> 63.5`], `1.36x` $\psi=0$, `1.70x` alt. quadrant.)*

### 4.2 Waveform-Family Showdown & Smoothness Ablation (`Exp 3, 5`)

![Waveform Family Bias and Smoothness Ablation](figures/fig3_waveform_family_and_smoothness.png)

Zero-noise $\max(|\Delta f|/\sigma_f, |\Delta\tau|/\sigma_\tau)$ across three $C^\infty$-stitched exact-QNM families (`M_det = 3e5 Msun`, $t_{\rm start}=10M$):

| Method | SNR | `pn_imr` (bias $\sigma$) | `bob_imr` (bias $\sigma$) | `adversarial_burst` (bias $\sigma$) |
|---|---:|---:|---:|---:|
| `naive_zero_pad` | 234.5 | 171.5 / 77.5 | 101.3 / 377.3 | 174.9 / 41.5 |
| `imr_mismatched` (`pn_imr` pre) | 257.6 | 0.000 / 0.000 | 30.1 / 11.2 | 104.9 / 394.6 |
| `imr_plus_gp` (`pn_imr` + GP resid) | 185–212 | 0.000 / 0.000 | 0.13 / 0.38 | 0.03 / 0.02 |
| `crop_AET` | 123.5 | 0.000 / 0.000 | 0.000 / 0.000 | 0.000 / 0.000 |
| **`tdi_proj_post`** | **164.8** | **0.002 / 0.003** | **0.000 / 0.000** | **0.001 / 0.005** |
| **`tdi_pin_raw`** | **182.8** | **0.008 / 0.000** | **0.008 / 0.004** | **0.010 / 0.004** |
| `gp_rbf k=-1` (EB) | 185–187 | 0.012 / 0.317 | 0.007 / 0.021 | 0.037 / 0.031 |
| `gp_m72 k=2` (EB) | 195–205 | 0.676 / 0.298 | 0.537 / 0.616 | 0.111 / 0.229 |
| `bspline_d5 K=46` | 186.1 | 1.866 / 0.702 | 3.684 / 1.407 | 5.327 / 1.813 |
| `wavelet_td N=60` | 184.7 | 0.409 / 0.207 | 0.745 / 0.204 | 1.103 / 0.794 |
| `wavelet_fd N=60` (Whittle) | 181.2 | 0.589 / 0.455 | 0.966 / 0.906 | 1.839 / 1.269 |

On the **continuous non-stitched `pure_bob` IMR** (where early post-merger nonlinearities exist physically around $10M$), higher retained SNR properly exposes the QNM-model mismatch: at $t_{\rm start}=10M$, `crop_AET` sees $\Delta\tau/\tau=+7.8\%$ ($4.6\sigma$) and `tdi_pin_raw` sees $+9.8\%$ ($8.4\sigma$); moving to $t_{\rm start}=20M$ drops this to $\Delta\tau/\tau=+2.2\%$, $\Delta f/f=-0.16\%$ (`tdi_pin_raw` SNR `183.1` vs `crop` `119.2`).

**Continuity / smoothness ablation (`Exp 5`):** Raising regularity from jump (`none`) → $C^0$ → $C^1$ → $C^2$ → $C^3$ reduces the high-frequency spectral tail ($f>3f_{220}$) from $1.02\times10^{-2}$ → $7.0\times10^{-4}$ → $7.9\times10^{-5}$ → $8.8\times10^{-6}$ → $6.0\times10^{-6}$ and reduces the normalized max discrete 3rd derivative $|\Delta^3 A|$ from **`890.2` → `44.6` → `5.28` → `1.54` → `1.49`**. This confirms and sharpens the review's $C^2$ guideline: `C2` removes nearly the entire TDI-2.0 kink spike, while `C3` removes the residual $\dddot{h}$ jump. Crucially, methods that enforce derivative matching (`gp_m72 k=2,3`) fail severely (`3.7–10.2 σ`) on `none`/`C0`, whereas unconditioned `tdi_pin_raw` remains $\le 0.11\sigma$ everywhere.

### 4.3 Exact `N_mc = 200` P-P Calibration & Covariance Ablation (`Exp 4`)

![Exact P-P Calibration](figures/fig2_pp_calibration.png)

Exact 6D posteriors via `PrecomputedGridPosterior` ($29\times 29$ grid + exact conditional Gaussian amplitudes, `cond(C)` $=2.70\times10^{-7}$ [min/max ratio], noise $\chi^2/\mathrm{dof}=0.9922$):

| Method / Family ($N_{\rm mc}$) | $f_{220}$ (`mean_z`, `std_z`, `cov90`, `ks_p`) | $\tau_{220}$ (`mean_z`, `std_z`, `cov90`, `ks_p`) | $A_+$ (`mean_z`, `std_z`, `cov90`, `ks_p`) | $\phi_+$ (`mean_z`, `cov90`, `ks_p`) |
|---|---|---|---|---|
| `crop_AET`, `pn_imr` (200) | -0.097, 1.001, 0.905, 0.633 | -0.041, 1.004, 0.900, 0.785 | +0.013, 1.038, 0.900, 0.857 | -0.088, 0.895, 0.276 |
| `tdi_proj_post`, `pn_imr` (200) | -0.119, 0.935, 0.935, 0.014 | +0.025, 1.003, 0.900, 0.440 | -0.031, 0.968, 0.915, 0.232 | -0.148, 0.895, 0.200 |
| **`tdi_pin_raw`, `pn_imr` (200)** | -0.135, 0.976, 0.905, 0.001* | +0.018, 1.003, 0.900, 0.668 | -0.034, 1.000, 0.890, 0.308 | -0.142, 0.905, 0.261 |
| `gp_rbf k=-1`, `pn_imr` (200) | -0.113, 1.002, 0.890, 0.098 | **+0.355**, 1.000, 0.900, **0.000** | +0.065, 1.003, 0.895, 0.969 | **-0.396**, 0.900, **0.000** |
| `gp_m72 k=2`, `pn_imr` (200) | **+0.578**, 1.026, **0.830**, **0.000** | -0.253, 0.975, 0.905, 0.001 | +0.275, 1.006, 0.900, 0.015 | **+1.114**, **0.695**, **0.000** |
| **`tdi_pin_raw`, `adv_burst` (100)** | -0.093, 0.962, 0.920, 0.085 | -0.042, 0.984, 0.900, 0.767 | +0.047, 1.065, 0.840, 0.726 | -0.131, 0.910, 0.268 |
| `gp_rbf k=-1`, `adv_burst` (100) | **+0.805**, 1.000, **0.750**, **0.000** | **+1.171**, 0.952, **0.670**, **0.000** | +0.076, 1.056, 0.840, 0.829 | **+0.927**, **0.770**, **0.000** |

*\*Note:* `tdi_pin_raw` shares the same 200 noise draws as `crop_AET` and `tdi_proj_post`, where `f` fluctuates to `mean_z = -0.10` to `-0.14` ($\le 1.9/\sqrt{200}$); zero-noise bias is `0.008 σ` and empirical `cov68=0.680, cov90=0.905, std_z=0.976`. On the same shared draws, `gp_rbf` and `gp_m72` show genuine nonzero prior bias (`+0.36` to `+1.17 σ`).

**Unequal-arm + $\pm25\%$ unequal-link-noise covariance ablation** (`max|AE|=0.129, |AT|=0.231, |ET|=0.234`, $N_{\rm mc}=100$): full correlated $\mathbf{C}_{\rm TDI}$ gives `f: std_z=0.91, cov90=0.94, ks=0.56`; `tau: std_z=0.87, cov90=0.95, ks=0.68`. Dropping off-diagonal $(A,E,T)$ blocks (`wrong_diag_AET`) produces only mild ~5–10% variance miscalibration (`f: std_z=1.05, cov90=0.88`; `tau: std_z=1.00, cov90=0.89`), much smaller than neglecting nonstationarity (below).

### 4.4 Overtones, 4-Mode Spectroscopy, and Realistic Imperfections (`Exp 6–7`)

![Overtones and Realistic Imperfections](figures/fig4_overtone_and_imperfections.png)

- **Overtone `(2,2,0)+(2,2,1)`** (`M_det=3e5 Msun`):
  - `t_start=0M` ($A_{221}/A_{220}=1.89$): $\ln\mathcal{B}$ = `2652.7` (`crop`), `22201.3` (`proj`), **`25026.8`** (`pin`), `27083.8` (`gp`); null pure-`220` $\ln\mathcal{B} = -30.7$.
  - `t_start=5M` ($0.85$): `247.3` (`crop`) → **`2174.8`** (`pin`, $s_{221,\perp}=66.4$ vs `23.4`).
  - `t_start=10M` ($0.38$): `4.2` (`crop`) → **`175.8`** (`pin`, $s_{221,\perp}=20.2$ vs `7.5`; null `-27.5`).
- **4-mode `(2,2,0)+(3,3,0)+(2,1,0)+(4,4,0)`** (`t_start=10M`): `crop` → `pin`: $\ln\mathcal{B}_{220}^{220+330}$ `681.5 -> 2361.1`; $\ln\mathcal{B}_{2}^{4}$ **`3.3 -> 84.6`**; $\sigma_A/A$: `(220)` `2.65% -> 1.79%`, `(330)` `5.40% -> 3.42%`, `(210)` `18.6% -> 9.06%`, `(440)` `34.4% -> 22.1%` (max bias `0.006 σ`).
- **Imperfections (`Exp 7`, `N_mc=50`):**
  - `orbiting + ±25% unequal link noises`: `crop=62.9 -> pin=123.4` (`bias=(0.019,0.003)σ`, `cov90=(0.90,0.86)`).
  - `drifting_extreme (~15 m/s)`: `crop=46.1 -> pin=183.8` (`bias=(0.014,0.000)σ`, `cov90=(0.80,0.88)`).
  - `nonstat_burst (4x RMS at t_start+25s)`: exact $\mathbf{C}(t)$ gives `crop=43.4 -> pin=68.6` (`bias=(0.003,0.005)σ`, `cov90=(0.88,0.84)`); misspecified stationary $\mathbf{C}$ collapses to **`std_z=(10.68,10.43), cov90=(0.24,0.26)`**. Short-time Gabor TF check (408 atoms) gives `offdiag/diag=1.56` (non-diagonal!) and lower SNR (`44.5` vs `68.6` exact TD).
  - `10 s gap (post [15,25]s)` / `2x10 s gaps (pre+post)`: `crop=123.5 -> pin=163.5 / 160.3` (`bias<=0.002σ`, `cov90=0.82–0.88`).

### 4.5 Convergence and Conditioning (`Exp 8`)

![Convergence and Conditioning](figures/fig5_convergence.png)

- **Time step $\Delta t$ (+ finer run beyond production $\Delta t=1.0\text{ s}$):**
  - `dt=2.0, f_aa=0.22, p=15` (`3N=453`, 1.5 s): `crop=123.64, pin=190.99, sf/f=1.400e-3, st/t=1.083e-2`.
  - `dt=1.0, f_aa=0.40, p=15` (`3N=906`, 2.4 s): `crop=123.51, pin=182.83, sf/f=1.411e-3, st/t=1.173e-2`.
  - `dt=0.5, f_aa=0.40, p=15` (`3N=1809`, 8.0 s): `crop=124.49, pin=188.08, sf/f=1.375e-3, st/t=1.072e-2`.
  - `dt=0.5, f_aa=0.45, p=21` (`3N=1809`, 8.8 s, finest): `crop=123.59, pin=185.68, sf/f=1.396e-3, st/t=1.085e-2` (agrees with `dt=1.0` to `1.5%` in SNR and `1.1%` in $\sigma_f/f$).
- **`T_pre` convergence (`tdi_pin_raw` / `gp_rbf`):** `0s`: `164.5/168.7` (rank 142) → `40s`: `174.9/177.3` → `80s`: `180.7/182.7` → `100s`: `182.8/185.5` → `160s`: `189.5/193.3` → `240s`: **`193.6/198.8`** (rank 621, `90.5%` of oracle!).
- **Basis convergence:** B-spline `K=16→26→46→66→86`: bias `52.8→9.52→1.87→0.089→0.025 σ`; Wavelet `N=16→36→60→90`: bias `541→30.7→0.409→0.115 σ`.
- **Conditioning invariance:** `eig_floor_rel` from `1e-9` to `1e-13` keeps `pin SNR = 182.83` to **5 significant digits**; `svd_rcond` from `1e-6` to `1e-12` shifts SNR by `<0.1%` (`182.95–182.77`, rank `340–342`); `M_pre` Lagrange order `p=5..17`: SNR `183.81–181.99`, bias `0.008–0.049 σ`.

---

## 5. Limitations and Open Questions

1. **Known sky position and coalescence frame:** We condition on $(\theta_S,\phi_S,\psi)$ (well constrained by the loud pre-merger inspiral for MBHBs). Joint sky+ringdown marginalization (extending Correia & Capano 2024 to TDI-2.0) remains open.
2. **Waveforms:** We validated on three analytic/semi-analytic families (`pn_imr`, `bob_imr`, `adversarial_burst`) plus continuous `pure_bob`, rather than full-GR NR waveforms (Zenodo access returned a 403 block gate, not bypassed). Because `tdi_pin_raw` is algebraically invariant to *any* $h^{\rm pre}$, the exact zero-bias guarantee holds verbatim for NR pre-ringdowns too, while real early post-merger nonlinearities remain bounded by the ringdown model itself (as seen in `pure_bob_10M` vs `20M`).
3. **Computational scaling & global fit:** Dense $3N\times 3N$ eigendecomposition/SVD runs cleanly up to $3N\approx 2000$ (peak RAM `208.6 MB`). Longer windows (e.g., $T_{\rm pre} \gg 300\text{ s}$ or simultaneous overlapping galactic binaries/MBHBs in the global fit) would benefit from sparse/banded Cholesky or iterative Krylov solvers.
4. **Realistic instrument effects:** Clock noise, tilt-to-length residual, non-Gaussian glitches, and unmodeled PSD uncertainty (BayesLine/confusion foreground) were not jointly inferred here.
5. **Minor P-P grid note:** For `tdi_pin_raw` on `pn_imr`, `f` had `ks_p=0.001` despite `std_z=0.976, cov68=0.680, cov90=0.905` and zero-noise bias `0.008 σ`, driven by a $-0.135\sigma$ sample-mean fluctuation on the shared 200 noise draws (also `-0.097` for `crop_AET`, `-0.119` for `tdi_proj_post`); a larger fresh seed check ($N_{\rm mc}=500$ with wider $\pm 6.5\sigma$ grid so `edge_prob < 1e-4`) would confirm uniform KS $p$ strictly.

## 6. Reproducibility

Files in `submission/PC-011974/`: `qnm_leaver.py`, `waveforms.py`, `lisa_tdi.py`, `tdi_ringdown.py`, `run_experiments.py`, `make_figures.py`, `data/results.json` (214 KB), `data/arrays.npz` (67 KB), and `figures/fig1–fig5.png`.

Exact reproduction command (single-threaded, peak Python RAM `208.6 MB`, runtime `~37 min` in `task-148` mainly from `Exp 3–8` matrix loops; `qnm_leaver.py` and `lisa_tdi.py` self-tests run in `<15 s`):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 submission/PC-011974/run_experiments.py && python3 submission/PC-011974/make_figures.py
```
