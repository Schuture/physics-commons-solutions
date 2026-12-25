# PC-003387 — Switching Off Dijet Resummation in the Hard Three-Jet Region of Thrust Fits

**Status:** Complete common-input benchmark, analytical log-accuracy classification, and offline LEP/SLD $\alpha_s(m_Z)$ fits (**target verdict: `partial`**, leaving final classification to independent verification; caveats detailed in §8).

**Short Answer to `still_open`:**
Starting from identical $n_f=5$ logarithmic coefficients ($A_1\text{--}A_4, B_1\text{--}B_3, C_1\text{--}C_3$, pure QCD $\Gamma_{0\text{--}3}^{\text{cusp}}, \gamma_{0\text{--}2}^{H,J,S}$) and identical fixed-order $e^+e^-$ thrust inputs (Weinzierl `0904.1077`, $\alpha_s(m_Z)=0.1180$, $Q=m_Z$), we test **347 prescriptions** across **three successive orders** (**NLL+LO**, **NNLL+NLO**, **N$^3$LL+NNLO**), **three resummation spaces** (direct $\tau$-space $R_C, R_D$; Laplace/conjugate $N$-space via Minimal Prescription Hankel contour + smooth $\omega(\tau)$ kernel; and SCET smooth profile N$^k$LL$'$), **three matching schemes** (additive, multiplicative $R$-matching, $\log R$-matching), and **multiple switch-off families** (compensated and uncompensated modified logs $p\in\{1,2,3,4\}$, $\tau_{\max}\in[1/3,1.0]$, no-zero-force logs, unmodified logs, continuous van Beekveld dynamical scales, and SCET profiles $t_2\in[0.15,0.25], t_s\in[0.28,0.40], r_s\in\{1,2\}$).

- **Which choices pass BOTH Test 1 (strict LP+NLP small-$\tau$ logarithmic accuracy) and Test 2 (entry and retention inside the 3-point $\mu_R\in[Q/2,2Q]$ fixed-order band before $\tau=1/3$, with positive tail)?**
  - **NLL+LO:** **12 / 347** pass (`0` direct, `4` Laplace [`1` modlog $p=3, \tau_{\max}=0.50$; `3` MP-$\omega$ at $\tau_b=1/3$], `8` SCET). No direct-space modified-log or van Beekveld prescription passes (LO vanishes linearly at $\tau=1/3$, pushing unmodified direct to $9.52\times$ LO at $\tau=0.325$).
  - **NNLL+NLO:** **56 / 347** pass (`0` direct modlog, `2` direct van Beekveld, `31` Laplace [`27` modlog, `4` MP-$\omega$], `23` SCET; `60` under LP-only Test 1).
  - **N$^3$LL+NNLO:** **103 / 347** pass (`6` direct modlog [$p=2, \tau_{\max}\in\{1/3, 0.35\}$ or $x_L=0.5$, additive & $\log R$ only; **all** $p\ge 3$, **all** $\tau_{\max}\ge 0.40$, **all** `mult`, **all** $R_C$, **all** unmodified, and **all** no-zero-force fail], `3` direct van Beekveld [$\tau_M=0.40$, all 3 matchings; continuous $m(v)$ removes the $\tau_M<1/3$ step-jump artifacts], `58` Laplace [`38` modlog $p\in\{2,3\}$, `3` no-zero-force $p=2$, `15` MP-$\omega$, `2` unmodified $\log R$/mult], `36` SCET; **135 / 347** pass under LP-only Test 1, which additionally admits $p=1$).
- **What uncertainty in $\alpha_s(m_Z)$ remains among prescriptions passing BOTH tests (375 LEP/SLD bins, 28 spectra, 4 experiments, offline, `CubicSpline` in $\tau$ and exact per-$Q$ SCET)?**
  Requiring both tests **does not eliminate** the prescription uncertainty in $\alpha_s(m_Z)$. At **N$^3$LL+NNLO** across all **103** LP+NLP-passing prescriptions (full range $\Delta\alpha_s = \max - \min$, half-range $\pm\Delta\alpha_s/2$):
  - **Dijet + shift `W3` ($[6\text{ GeV}/Q, 0.15]$, 90 bins, 0/103 bimodal, $\chi^2/\text{dof}=0.660\text{--}0.684$):** $[0.11247, 0.11833]$, **$\Delta\alpha_s = 0.00586$ ($\pm 0.00293$)**, mean $0.11586$, std $0.00146$ (`min = dirD_additive_modlog_p2_tm0.333`, `max = scet_mult_rs2_t20.20_ts0.280`).
  - **Broad + shift `W4` ($[6\text{ GeV}/Q, 0.32]$, 225 bins, 1/103 with $\Omega_1>0.45$):** $[0.10830, 0.11884]$, **$\Delta\alpha_s = 0.01054$ ($\pm 0.00527$)**, mean $0.11557$, std $0.00228$ (`min = scet_additive_rs1_t20.20_ts0.280` [$\Omega_1=0.461$], `max = scet_mult_rs2_t20.25_ts0.400`; self-normalized `W4sn`: $[0.10830, 0.11875]$, $\Delta\alpha_s=0.01045$).
  - **Tail + shift `W2phys` ($[0.10, 0.32]$, 168 bins, physical branch $\Omega_1\le 0.45\text{ GeV}$):** $[0.10873, 0.11525]$, **$\Delta\alpha_s = 0.00652$ ($\pm 0.00326$)** (`min = scet_additive_rs1_t20.20_ts0.280`, `max = scet_mult_rs2_t20.25_ts0.400`; unrestricted global `W2`: $[0.10249, 0.11525]$, $\Delta\alpha_s=0.01276$, with 39/103 bimodal $\Omega_1>0.45$ minima).
  - **Hard tail, no NP `W1` ($[0.12, 0.32]$, 151 bins, $\chi^2/\text{dof}=0.955\text{--}1.684$):** $[0.11511, 0.12271]$, **$\Delta\alpha_s = 0.00760$ ($\pm 0.00380$)** (`min = scet_additive_rs1_t20.20_ts0.280`, `max = dirD_logR_xL0.5_p2_tm0.333`); restricting to the apples-to-apples subset ($x_L=1.0, \tau_M\ge 1/3$, **$n=101$**) leaves `W2phys`, `W3`, `W4`, `W4sn` **unchanged** and trims only `W1` to $[0.11511, 0.12215]$ (**$\Delta\alpha_s=0.00704$**, `max = lap_logR_modlog_p2_tm0.333`).
  - **By space on `W3` / `W4`:** Direct ($n=9$) $[0.1125, 0.1153]$ / $[0.1101, 0.1165]$; **Laplace ($n=58$) $[0.1146, 0.1156]$ / $[0.1154, 0.1175]$** (spread collapses to **$0.0010\text{--}0.0021$** inside Laplace alone!); SCET ($n=36$) $[0.1148, 0.1183]$ / $[0.1083, 0.1188]$.
  - **Comparison with conventional $\mu_R\in[Q/2,2Q]$ scale variation:** representative 3-point $\mu_R$ spans at N$^3$LL+NNLO are **$0.00042\text{--}0.00135$** (Direct/Laplace) and $0.00345$ (SCET) on `W3`, and **$0.00035\text{--}0.00244$** on `W4` — **substantially smaller than** the surviving switch-off/space spread ($0.00586$ on `W3`, $0.01054$ on `W4`).

---

## 1. Common Inputs, Theoretical Framework & Verification

All calculations are implemented in [`thrust_core.py`](file://thrust_core.py) using strictly shared $n_f=5$, $Q=m_Z$, $\alpha_s(m_Z)=0.1180$ inputs with 4-loop RK4 $\alpha_s(\mu)$ running (invertibility error $1.39\times 10^{-17}$):

1. **Resummation constants ([`resum_coeffs_nf5.json`](file://data/resum_coeffs_nf5.json)):**
   - Verified in 50-digit `mpmath` against Becher–Schwartz (`0803.0342`), Abbate et al. (`1006.3080`), Monni–Gehrmann–Luisoni (`1105.4560`), and Aglietti–Ferrera–Ju–Miao (`2502.01570`).
   - All of $G_{12}, G_{11}, G_{23}, G_{22}, G_{21}, G_{34}, G_{33}, G_{32}, C_1$ match `0803.0342` to $<1.4\times 10^{-48}$. Key derived constants in $\alpha_s/(2\pi)$: $C_1(2\pi)=1.0531575$, $C_2(2\pi)=72.94826$ (`0803.0342`: $73\pm 2$), $G_{31}=288.15273$ (`0803.0342`: $293\pm 24$), $C_3(2\pi)=1278.1616$ (from `2502.01570` $C_3(\pi)=23.59825$).
   - **Important convention check (SCET vs. CTTW):** $A_3 = 9.65019$ in `2502.01570` (giving $64 A_3 = 617.61$) is an *effective* CTTW thrust radiator coefficient, **not** pure QCD $\Gamma_2^{\text{cusp}} = 239.2080$ (`1006.3080` Eq. A.26, `0803.0342` rounded: $239.25$). Using pure MVV/HKM QCD anomalous dimensions in SCET ($\Gamma_0=16/3$, $\Gamma_1=36.8436$, $\Gamma_2=239.2080$, $\Gamma_3=141.246$ from `2412.15164` Sec. 2.1; $\gamma_2^H=-249.388$, $\gamma_2^J=204.8155$ from `1006.3080` Eq. A.27; $c_2^S = \frac{1}{2}(c_1^S)^2 + 2 s_2 = 5.22506$ with $s_2=-40.6804$, inside `0803.0342`'s $6.44\pm 10$; $c_3^H=8998.080$, $c_3^J=-128.651$, and $c_3^S=-1362.30$ vs. $2s_3 + \text{cross} = -1369.58$ from `2412.15164` $s_3=-1030.2166$), our N$^k$LL$'$ SCET evaluator reproduces all verified singular coefficients $R_{\tau,2\pi}^{(1\text{--}3)}$ identically at $\mu_H=\mu_J=\mu_S=Q$ ($\alpha_s=0.05, \tau=0.05$):
     - Order 1: $|\Delta\Sigma| = 2.2\times 10^{-16}$, $|\Delta(d\Sigma/d\tau)| = 5.3\times 10^{-15}$.
     - Order 2: $|\Delta\Sigma| = 1.7\times 10^{-10}$, $|\Delta(d\Sigma/d\tau)| = 3.0\times 10^{-13}$.
     - Order 3: $|\Delta\Sigma| = 3.7\times 10^{-10}$, $|\Delta(d\Sigma/d\tau)| = 1.1\times 10^{-9}$.
   - Cross-space check at $\alpha_s=0.02, \text{order}=3, r_s=1$: SCET agrees with Laplace Minimal Prescription differential spectrum to **$-0.0021\%$ ($\tau=0.015$), $+0.0076\%$ ($0.035$), $+0.0074\%$ ($0.055$), $+0.0113\%$ ($0.105$)**.
   - Unitarity at $\mathcal{O}(\alpha_s)$: $\int_0^{1/3} f_1^{\text{ns}}(\tau)\,d\tau + R_1^{\text{sing}}(1/3) = -1.57\times 10^{-13}$.

2. **Fixed-order inputs ([`weinzierl_0904_1077_thrust.csv`](file://data/weinzierl_0904_1077_thrust.csv)):**
   - All 45 rows ($\tau = 0.005\text{--}0.445$, $\Delta\tau=0.01$) extracted from Weinzierl `0904.1077` `table_thrust`, converted to $\sigma_{\text{tot}}$ normalization ($A_{\text{tot}}=2.0, B_{\text{tot}}=5.636922$).
   - Analytic bin-averaged LO agrees with Weinzierl `tau_dA` to $\sim 10^{-4}$ across $\tau\in[0.015, 0.255]$ ($1.5\times 10^{-3}$ at $\tau=0.325$).
   - At NNLO, subtracting the exact singular term leaves a smooth negative remainder for $\tau\in[0.015, 0.325]$ ($\chi^2/\text{dof}=0.757$ for our 7-parameter smooth $f_3$ fit; $\tau=0.005$ is excluded due to `0904.1077`'s slicing cutoff $\eta=10^{-5}$). Raw PCHIP vs. smooth $f_3$ differs on $d\sigma_{\text{NNLO}}/d\tau$ by at most **$1.21\%$** on $[0.155, 0.325]$ ($-0.21\%$ at $\tau=0.325$).
   - Kinematic endpoints (matching `2502.01570` Table 1): $\tau_3 = 1/3$, $\tau_4 = 1-1/\sqrt{3}\approx 0.42265$, $\tau_5\approx 0.4539$ (Weinzierl table ends at $\tau=0.445$).

3. **Three resummation spaces & matching schemes:**
   - **Direct $\tau$-space** (`2603.06091` Eqs. 19–20): both exponentiated prefactor $R_D$ (default) and linear prefactor $R_C$, exact scale-restoration expansion in $(\mu_R,\mu_L)=(x_R Q, x_L Q)$, central finite-difference derivative ($d\tau=10^{-4}$), with:
     - CTTW/MGL modified log: $\tilde L(\tau) = \frac{1}{p}\ln\left((x_L/\tau)^p - (x_L/\tau_{\max})^p + 1\right)\Theta(\tau_{\max}-\tau)$ *(note: holds the endpoint fixed at $\tau=\tau_{\max}$ for $x_L\neq 1$, vs. `2603.06091` Eq. 1323 which switches off at $\tau=x_L\tau_{\max}$)*,
     - No-zero-force log: $\tilde L(\tau) = \frac{1}{p}\ln\left((x_L/\tau)^p + 1\right)$,
     - Unmodified log: $\ln(x_L/\tau)$,
     - Unsubstituted-subtraction control (`sub_modlog=False`),
     - **Continuous** van Beekveld et al. (`2511.16723` App. B) dynamical scale $\bar x_L(\tau)$ with $\tau_M\in\{0.25, 0.30, 1/3, 0.40, 0.50\}$, $p\in\{1,2,3,4\}$, continuing smoothly along $m(\tau)\to 1$ for $\tau\ge\tau_M$ with $\tilde L=0$ (eliminating any step discontinuity at $\tau_M$: $|\Delta\Sigma|\le 5.6\times 10^{-6}$ at $\tau_M=0.25$, $\le 3.8\times 10^{-7}$ at $\tau_M=0.40$).
   - **Laplace/conjugate $N$-space** (Minimal Prescription Hankel contour, `2603.06091`): exact branch-cut-free $\tilde L_N = \ln(x_L N) + \frac{1}{p}\ln(1 - N_0/(x_L N)^p)$ with scale-invariant $N_0 = -s^p$ solved from $\Sigma_{\text{res}}(\tau_{\max})=1$, plus unmodified ($N_0=0$), fixed no-force ($N_0=-1$), and smooth deformed kernel $\omega(\tau)$ (`2612.15376`, $s=4$, $\tau_b\in[1/3, 0.50]$). Analytic derivative on the contour.
     - Rapid growth of $|N_0|$ with $p$ at $\tau_{\max}=1/3$, N$^3$LL: $N_0 = -1.078\ (p=1)$, $-10.366\ (p=2)$, $-125.755\ (p=3)$, $-1926.32\ (p=4)$ ($\sim (3.2)^p$).
   - **SCET smooth profiles** (`2412.15164` Sec. 2.8, `0803.0342`): $\mu_H = x_R Q$, $\mu_S(\tau)$ interpolating smoothly from **fixed** $\mu_{s0}=1.1\text{ GeV}$ ($t_0=2/Q, t_1=10/Q$) via canonical slope $r_s \mu_H \tau$ ($r_s\in\{1,2\}$) to $\mu_H$ over $[t_2, t_s]$ ($t_2\in\{0.15,0.20,0.25\}$, $t_s\in\{0.28,1/3,0.40\}$), and $\mu_J=\sqrt{\mu_H\mu_S}$. In the fits, SCET is evaluated with **exact per-$Q$ profiles and $\mu_0=Q$** across all 28 spectrum energies ($Q=41.4\text{--}206.2\text{ GeV}$) with zero discontinuity in $\mu_{s0}$.
   - **Matching schemes:** Additive, Multiplicative ($R$-matching), and $\log R$-matching (`1105.4560`, `2603.06091`), with exact fixed-order expansion of the *same* modified resummed formula subtracted (except in `sub_modlog=False`).
   - **Benchmark vs. `2603.06091` Table 1 ($R_{\log}(1)$ at $\alpha_s=0.118$):** At NLL, our Laplace(no-$C$) $=1.0685$ and $R_D$(no-$C$) $=1.0000$ match `2603.06091` (`1.0685, 1, 1`) exactly. At NNLL/N$^3$LL, our values ($1.0813/1.0556$ and $1.0860/1.0781$) lie uniformly higher by $\approx 0.322\,\alpha_s/\pi\approx 0.012$ across all three columns relative to `2603.06091` (`1.0690/1.0436/1.0452` and `1.0743/1.0652/1.0665`) — a small scheme-constant offset at $\mathcal{O}(\alpha_s^2)$ rather than $C_1$ or $R_D$ exponentiation (while `thrust_core.py` matches `2502.01570` and `0803.0342` identically).

4. **Real LEP/SLD dataset ([`lep_sld_thrust.csv`](file://data/lep_sld_thrust.csv)):**
   Downloaded offline from HEPData via `curl -sL --compressed`: **375 normalized bins with $\sigma>0$ across 28 spectra** — ALEPH `ins636645` (112 bins, 8 energies, 91.2–206.0 GeV), L3 `ins652683` (208 bins, 15 energies, 41.4–206.2 GeV), OPAL `ins669402` (44 bins, 4 energies, 91.0–197.0 GeV), SLD `ins378545` (11 bins, 91.2 GeV). (Unnormalized DELPHI `ins620250` Table 1 was excluded.)

---

## 2. Test 1 — Small-$\tau$ Logarithmic Accuracy (Analytical Theorem + Numerical Verification)

For a compensated modified log $\tilde L(\tau) = \frac{1}{p}\ln\left((x_L/\tau)^p - (x_L/\tau_{\max})^p + 1\right)$ substituted into *both* $\Sigma_{\text{res}}$ and its fixed-order subtraction $\Sigma_{\text{res}}|_{\text{FO}}$ at N$^k$LL+N$^{k-1}$LO:
$$\tilde L(\tau) - L(\tau) = \frac{1}{p}\ln\!\left(1 + \left(\frac{\tau}{x_L}\right)^p\!\left[1 - \left(\frac{x_L}{\tau_{\max}}\right)^p\right]\right) = c_p\,\tau^p + \mathcal{O}(\tau^{2p}), \qquad L(\tau)=\ln\frac{x_L}{\tau}.$$
Since exact matching cancels all terms through $\mathcal{O}(\alpha_s^k)$, the leading uncancelled shift in $\Sigma_{\text{matched}}(\tau) - \Sigma_{\text{unmod}}(\tau)$ enters at $\mathcal{O}(\alpha_s^{k+1})$ via $\delta(L^{2k+2}) \sim \tau^p L^{2k+1}$:
- **Leading-power cumulative accuracy (LP):** **Preserved for all $p\ge 1$** ($\tau^p L^{2k+1}\to 0$ as $\tau\to 0$).
- **Differential / NLP accuracy:** Differentiating gives $\frac{d}{d\tau}(\tau^p L^{2k+1}) = \tau^{p-1}[pL^{2k+1} - (2k+1)L^{2k}]$:
  - **$p=1$ produces a logarithmically diverging $\mathcal{O}(\alpha_s^{k+1}\tau^0 L^{2k+1})$ artifact in $d\sigma/d\tau$ as $\tau\to 0$** (fails `T1_pass_NLP`).
  - **$p\ge 2$ vanishes as $\mathcal{O}(\tau^{p-1} L^{2k+1})\to 0$** (passes `T1_pass_NLP`).
- **Unmodified, MP-$\omega$, and perturbative-tail SCET** are strictly identical to canonical resummation for $\tau < \tau_a$ (or $\tau < t_2$, ignoring the NP freezing floor $\mu_{s0}$ below $t_1=10\text{ GeV}/Q$), so $p_{\text{eff}} = \infty$ (pass both LP and NLP).
- **Negative controls (fail `T1_pass_LP`):**
  - Unsubstituted subtraction (`sub_modlog=False`, $p=1, \tau_{\max}=1/3$): leaves $\mathcal{O}(\alpha_s L)$ uncancelled (`T1_rel_fo_match = 425.2`, `T1_err_lp_lo = 22805` additive; `2437.4` $\log R$; `2435.0` mult).
  - Uncompensated $\mu_L = 2Q$ shift ($x_L=2$ inside $L$ only): `err/(bL) = 3.353 / 3.358 / 3.358` across orders 1–3.

**Numerical scaling verification at N$^3$LL+NNLO ($\alpha_s=0.02, \tau\in[3\times 10^{-3}, 3\times 10^{-2}]$, [`diagnostics.json`](file://data/diagnostics.json)):**

| $p$ | $|\Delta\Sigma(3\times 10^{-3})|$ | Measured cum. log-log slope | Predicted $\tau^p L^7$ slope | Measured diff. slope | $|\Delta d\sigma/d\sigma|(3\times 10^{-3})$ |
|---:|---:|---:|---:|---:|---:|
| 1 | $7.21\times 10^{-7}$ | $-0.564$ | $-0.535$ | $-0.396$ | $6.26\times 10^{-6}$ |
| 2 | $4.31\times 10^{-9}$ | $+0.293$ | $+0.465$ | $+0.227$ | $9.15\times 10^{-8}$ |
| 3 | $2.80\times 10^{-11}$ | $+1.282$ | $+1.465$ | $+1.050$ | $9.47\times 10^{-10}$ |
| 4 | $1.90\times 10^{-13}$ | $+2.291$ | $+2.465$ | $+1.929$ | $9.22\times 10^{-12}$ |

Every increment $\Delta p = 1$ shifts both cumulative and differential slopes by **+1.00** and suppresses $|\Delta d\sigma/d\sigma|$ by **$\approx 100\times$**, matching $\mathcal{O}(\alpha_s^4 \tau^p L^7)$ cleanly.

---

## 3. Test 2 — Endpoint Convergence Into the Fixed-Order Band Before $\tau=1/3$

Fixed-order 3-point $\mu_R\in[Q/2, 2Q]$ bands relative to $\mu_R=Q$ at $\alpha_s(m_Z)=0.1180$ ([`fo_bands.csv`](file://data/fo_bands.csv)):
- **LO:** $[0.905, 1.117]$ across $\tau\in[0.255, 0.325]$ (dynamical $\mu_R=Q\tau$: $[1.070, 1.383]$ at $0.325$).
- **NLO:** $[0.920, 1.096]$ ($0.255$), $[0.901, 1.124]$ ($0.305$), $[0.869, 1.173]$ ($0.325$).
- **NNLO:** $[0.945, 1.057]$ ($0.255$), $[0.924, 1.084]$ ($0.305$), $[0.894, 1.126]$ ($0.325$; dynamical: $[1.076, 1.372]$ at $0.325$).

Using a dynamical fixed-order band $\mu_R\in[Q\tau/2, 2Q\tau]$ shifts the NNLO reference band upward to $[1.076, 1.372]$ at $\tau=0.325$, which lets unmodified direct resummation ($R(0.325)=1.355$) fall inside it; we therefore use the standard **fixed $\mu_R\in[Q/2,2Q]$** band as primary Test 2 and report `T2_dyn` and raw Weinzierl-error-inflated `T2_raw` as checks (`T2_fix=144`, `T2_raw=145`, `T2_dyn=163` at order 3).

### 3.1 Full Pass/Fail Matrix (347 Prescriptions $\times$ 3 Orders, [`scan_results.csv`](file://data/scan_results.csv))

| Order | Space | Switch-off | $n$ | `T1_LP` | `T1_NLP` | `T2_fix` | `T2_dyn` | `BOTH_LP` | `BOTH_NLP` | Above | Neg. tail | med $R(0.325)$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **NLL+LO** | direct | modlog | 140 | 128 | 97 | 0 | 1 | 0 | 0 | 131 | 9 | 10.072 |
| | direct | modlog\_noforce | 12 | 11 | 9 | 0 | 0 | 0 | 0 | 12 | 0 | 9.260 |
| | direct | unmodified | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | 9.364 |
| | direct | vanbeekveld | 60 | 60 | 45 | 0 | 0 | 0 | 0 | 15 | 41 | $-6.101$ |
| | laplace | modlog | 72 | 66 | 54 | 1 | 1 | 1 | 1 | 23 | 36 | $-0.011$ |
| | laplace | modlog\_noforce | 6 | 5 | 3 | 0 | 0 | 0 | 0 | 6 | 0 | 2.849 |
| | laplace | mp\_omega | 15 | 15 | 15 | 3 | 1 | 3 | 3 | 12 | 0 | 2.533 |
| | laplace | unmodified | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | 3.035 |
| | scet | scet\_profile | 36 | 36 | 36 | 8 | 1 | 8 | 8 | 12 | 0 | 1.000 |
| **NNLL+NLO** | direct | modlog | 140 | 122 | 97 | 2 | 16 | 1 | 0 | 124 | 9 | 2.162 |
| | direct | modlog\_noforce | 12 | 11 | 9 | 0 | 0 | 0 | 0 | 12 | 0 | 2.202 |
| | direct | unmodified | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | 2.162 |
| | direct | vanbeekveld | 60 | 60 | 45 | 5 | 0 | 5 | 2 | 15 | 36 | $-0.109$ |
| | laplace | modlog | 72 | 72 | 54 | 27 | 46 | 27 | 27 | 45 | 0 | 1.282 |
| | laplace | modlog\_noforce | 6 | 6 | 3 | 0 | 6 | 0 | 0 | 6 | 0 | 1.330 |
| | laplace | mp\_omega | 15 | 15 | 15 | 4 | 12 | 4 | 4 | 11 | 0 | 1.200 |
| | laplace | unmodified | 3 | 3 | 3 | 0 | 3 | 0 | 0 | 3 | 0 | 1.299 |
| | scet | scet\_profile | 36 | 36 | 36 | 23 | 7 | 23 | 23 | 5 | 0 | 0.993 |
| **N$^3$LL+NNLO** | direct | modlog | 140 | 114 | 91 | 23 | 84 | 14 | **6** | 102 | 10 | 1.271 |
| | direct | modlog\_noforce | 12 | 10 | 9 | 0 | 9 | 0 | **0** | 12 | 0 | 1.323 |
| | direct | unmodified | 3 | 3 | 3 | 0 | 3 | 0 | **0** | 3 | 0 | 1.291 |
| | direct | vanbeekveld | 60 | 60 | 45 | 6 | 8 | 6 | **3** | 15 | 0 | 0.608 |
| | laplace | modlog | 72 | 72 | 54 | 56 | 48 | 56 | **38** | 16 | 0 | 1.094 |
| | laplace | modlog\_noforce | 6 | 6 | 3 | 6 | 4 | 6 | **3** | 0 | 0 | 1.094 |
| | laplace | mp\_omega | 15 | 15 | 15 | 15 | 4 | 15 | **15** | 0 | 0 | 1.049 |
| | laplace | unmodified | 3 | 3 | 3 | 2 | 1 | 2 | **2** | 1 | 0 | 1.066 |
| | scet | scet\_profile | 36 | 36 | 36 | 36 | 2 | 36 | **36** | 0 | 0 | 0.985 |

**Order totals (of 347):** NLL+LO: `BOTH_LP=12, BOTH_NLP=12` (`BOTH_NLP_DYN=3`); NNLL+NLO: `BOTH_LP=60, BOTH_NLP=56` (`BOTH_NLP_DYN=56`); N$^3$LL+NNLO: `BOTH_LP=135, BOTH_NLP=103` (`BOTH_NLP_DYN=114`).

*(Note: fixing `vanbeekveld` continuity across $\tau_M$ removed the fake $\tau_M<1/3$ step-jump passers, dropping `vB` `BOTH_NLP` from 20$\to$2 at NNLL+NLO and from 18$\to$3 at N$^3$LL+NNLO.)*

### 3.2 Diagnosis of the Endpoint Offset & Exact Threshold Conditions (N$^3$LL+NNLO)

![Endpoint ratios R(tau) at N3LL+NNLO](figs/fig1_endpoint_ratios_n3ll.png)

![Phase map for direct additive modified log](figs/fig2_phase_map_direct_add.png)

1. **Why some schemes stay above NNLO by a nearly constant factor (PC-003387 & `2603.06091`):**
   - **Direct unmodified** stays **$15\text{--}36\%$ above NNLO** across $\tau\in[0.205, 0.325]$ ($R=1.148, 1.167, 1.195, 1.238, 1.280, 1.355$), and worse at lower orders ($2.29\times$ NLO, $9.52\times$ LO at $\tau=0.325$). Direct **no-zero-force** behaves identically ($R(0.325)=1.353$ at $p=2$, $1.426$ at $p=1$).
   - **Laplace unmodified ($N_0=0$)** stays flatter at **$+10\text{--}14\%$ above NNLO** (`add`: $R=1.100$ at $0.255$, $1.110$ at $0.305$, $1.140$ at $0.325$ — fails Test 2, while $\log R$ and `mult` barely squeeze inside the band).
2. **Exact thresholds in direct $\tau$-space ($R_D$, $x_L=1$, N$^3$LL+NNLO):**
   - **Additive $p=1$ (LP-only, fails NLP):** passes Test 2 for $\tau_{\max}\in\{1/3, 0.35, 0.40, 0.423\}$ ($R(0.325)=0.952\text{--}1.111$; $\tau_{\text{enter}}=0.265\text{--}0.320$); fails for $\tau_{\max}\ge 0.45$.
   - **Additive $p=2$ (LP+NLP):** passes Test 2 **only** for $\tau_{\max}\in\{1/3, 0.35\}$ ($R(0.325)=0.952, 1.123$; $\tau_{\text{enter}}=0.315, 0.325$); fails for $\tau_{\max}\ge 0.40$ ($1.290\text{--}1.355$).
   - **Additive $p=3, 4$:** **fail for every $\tau_{\max}$** ($R(0.325)=1.204\text{--}1.665$).
   - **Matching dependence ($p=2$):** `additive` and `logR` pass at $\tau_{\max}\in\{1/3, 0.35\}$ (`logR`: $R(0.325)=1.033, 1.111$); **`mult` fails at every $\tau_{\max}$** ($1.186\text{--}1.268$).
   - **Prefactor exponentiation ($R_C$ vs. $R_D$, $p=2$ additive):** **$R_C$ fails for every $\tau_{\max}$** ($R(0.325)=1.254$ at $\tau_{\max}=1/3$, $1.415$ at $0.40$, $1.429$ at $0.50$).
   - **Compensated $x_L$ ($p=2, \tau_{\max}=1/3$):** $x_L=0.5$ passes (`add`: $R(0.325)=1.079, \tau_{\text{enter}}=0.310$; `logR`: $1.016, 0.270$); $x_L=2.0$ **undershoots below** the band (`add`: $0.397$; `logR`: $0.743$).
   - **Continuous van Beekveld $\bar x_L(\tau)$:** only **3/60** pass LP+NLP and Test 2 — **$p=2, \tau_M=0.40$** (`add`: $R(0.325)=0.988, \tau_{\text{enter}}=0.310$; `mult`: $0.915, 0.300$; `logR`: $0.938, 0.305$). Values $\tau_M\le 1/3$ undershoot ($R(0.325)\approx 0.60\text{--}0.63$), while $\tau_M=0.50$ overshoots ($1.318$).
3. **Exact thresholds in Laplace space (N$^3$LL+NNLO):**
   - `modlog` $p=1$ (LP-only): passes Test 2 for **all** $\tau_{\max}\in[1/3, 0.50]$ ($R(0.325)=1.094\text{--}1.099$).
   - `modlog` **$p=2, 3$ (LP+NLP):** pass Test 2 for **all** $\tau_{\max}\in[1/3, 0.50]$ ($p=2$: $0.985\text{--}1.032, \tau_{\text{enter}}=0.265\text{--}0.280$; $p=3$: $1.026\text{--}1.093, \tau_{\text{enter}}=0.295\text{--}0.310$).
   - `modlog` $p=4$: **fails for every $\tau_{\max}$** ($R(0.325)=1.157\text{--}1.197$).
   - **MP-$\omega$ (`2612.15376`):** **15/15** pass LP+NLP and Test 2 (`add` $\tau_b=1/3$: $R(0.325)=1.001, \tau_{\text{enter}}=0.290$).
4. **SCET smooth profiles (N$^3$LL$'$+NNLO):**
   - **36/36** pass LP+NLP and Test 2. Canonical `2412.15164` profile ($t_2=0.25, t_s=0.40, r_s=2$, additive) gives $R(0.255)=1.101, R(0.305)=1.101, R(0.325)=1.104$ ($\tau_{\text{enter}}=0.320$); pulling $t_s\to 1/3$ gives $R(0.325)=1.004$ ($\tau_{\text{enter}}=0.290$), while `logR`/`mult` at $(t_2=0.25, t_s=0.40)$ enter at $\tau_{\text{enter}}=0.260\text{--}0.265$, and $t_2=0.15$ enters at $\tau_{\text{enter}}=0.215\text{--}0.240$ (resembling the $\tau\approx 0.25$ agreement noted in `2412.15164`).

---

## 4. Surviving $\alpha_s(m_Z)$ Uncertainty on Real LEP/SLD Data

We fit $\alpha_s(m_Z)$ (and leading shift $\Omega_1$ where applicable) using **exact `CubicSpline` interpolation in $\tau$** (max error $1.04\times 10^{-5}$ vs. 222-pt grid, $168\times$ cleaner than `np.interp`) and **exact per-$Q$ SCET splines** across all 28 energies (`run_fits.py`, [`fit_results.csv`](file://data/fit_results.csv)). For `W2` ($[0.10, 0.32]$), a spurious bimodal minimum around $\Omega_1\approx 0.66\text{ GeV}$ affects **39/103** order-3 (53/56 order-2, 12/12 order-1) passing fits; restricting to the physical branch $\Omega_1\in[0, 0.45]\text{ GeV}$ (`W2phys`) removes it cleanly. **`W3` has zero bimodality at all three orders** (`0/12`, `0/56`, `0/103`), and `W4` has only `1/103` with $\Omega_1>0.45$ at order 3 (`scet_additive_rs1_t20.20_ts0.280`, $\Omega_1=0.461$).

![Surviving alpha_s(m_Z) spread across passing prescriptions](figs/fig3_alphas_surviving_spread.png)

### 4.1 Surviving Spread $\Delta\alpha_s(m_Z) = \max - \min$ Across All Passing Prescriptions (`PASS_BOTH_NLP`)

| Order ($n$) | Window (bins) | Range $[\min, \max]$ | $\Delta\alpha_s$ ($\pm\Delta\alpha_s/2$) | Mean $\pm$ std | Extremes / boundary note |
|---|---|---:|---:|---:|---|
| **NLL+LO** ($n=12$) | `W1` $[0.12, 0.32]$ (151, no NP) | $[0.10201, 0.13499]$ | $0.03299\ (\pm 0.01649)$ | $0.11399\pm 0.01524$ | 3 hit upper bound $0.135$ |
| | `W2phys` $[0.10, 0.32]$ (168) | $[0.10000, 0.12449]$ | $0.02449\ (\pm 0.01225)$ | $0.10806\pm 0.01150$ | 5 hit lower bound $0.100$ |
| | `W3` $[6/Q, 0.15]$ (90) | $[0.11531, 0.12448]$ | $0.00918\ (\pm 0.00459)$ | $0.12071\pm 0.00309$ | No bound hits; 0 $\Omega_1>0.45$ |
| | `W4` $[6/Q, 0.32]$ (225) | $[0.10000, 0.12191]$ | $0.02191\ (\pm 0.01096)$ | $0.10709\pm 0.01049$ | 8 hit $0.100$; 7 $\Omega_1>0.45$ |
| **NNLL+NLO** ($n=56$) | `W1` $[0.12, 0.32]$ (151, no NP) | $[0.10896, 0.12624]$ | $0.01728\ (\pm 0.00864)$ | $0.12085\pm 0.00523$ | $\chi^2/\text{dof}=0.961\text{--}4.306$ |
| | `W2phys` $[0.10, 0.32]$ (168) | $[0.10398, 0.11634]$ | $0.01236\ (\pm 0.00618)$ | $0.11263\pm 0.00375$ | $\chi^2/\text{dof}=0.884\text{--}2.919$ |
| | `W3` $[6/Q, 0.15]$ (90) | $[0.11151, 0.12172]$ | $0.01021\ (\pm 0.00511)$ | $0.11790\pm 0.00249$ | No bound hits; 0 $\Omega_1>0.45$ |
| | `W4` $[6/Q, 0.32]$ (225) | $[0.10000, 0.12053]$ | $0.02053\ (\pm 0.01027)$ | $0.11420\pm 0.00570$ | 2 hit $0.100$; 12 $\Omega_1>0.45$ |
| **N$^3$LL+NNLO** ($n=103$) | `W1` $[0.12, 0.32]$ (151, no NP) | $[0.11511, 0.12271]$ | **$0.00760\ (\pm 0.00380)$** | $0.12012\pm 0.00192$ | `scet_add_rs1_t20.20_ts0.280` .. `dirD_logR_xL0.5_p2` |
| | `W1` (`A2A`, $n=101$) | $[0.11511, 0.12215]$ | **$0.00704\ (\pm 0.00352)$** | — | `max = lap_logR_modlog_p2_tm0.333` |
| | `W2` $[0.10, 0.32]$ (global) | $[0.10249, 0.11525]$ | $0.01276\ (\pm 0.00638)$ | $0.11187\pm 0.00303$ | 39/103 bimodal ($\Omega_1>0.45$) |
| | `W2phys` $[0.10, 0.32]$ ($\Omega_1\le 0.45$) | $[0.10873, 0.11525]$ | **$0.00652\ (\pm 0.00326)$** | $0.11267\pm 0.00154$ | $\chi^2=0.878\text{--}1.229$; same for `A2A` |
| | `W3` $[6/Q, 0.15]$ (90) | $[0.11247, 0.11833]$ | **$0.00586\ (\pm 0.00293)$** | $0.11586\pm 0.00146$ | `dirD_add_modlog_p2_tm0.333` .. `scet_mult_rs2_t20.20_ts0.280`; **same for `A2A`** |
| | `W4` $[6/Q, 0.32]$ (225) | $[0.10830, 0.11884]$ | **$0.01054\ (\pm 0.00527)$** | $0.11557\pm 0.00228$ | `scet_add_rs1_t20.20_ts0.280` ($\Omega_1=0.461$) .. `scet_mult_rs2_t20.25_ts0.400`; **same for `A2A`** |
| | `W4sn` (self-norm, 225) | $[0.10830, 0.11875]$ | **$0.01045\ (\pm 0.00523)$** | $0.11562\pm 0.00236$ | Same extremes as `W4` |

*(LP-only `PASS_BOTH_LP` at N$^3$LL+NNLO, $n=128/135$ fitted: `W1` $0.00913$ [`max=dirD_logR_xL0.5_p1_tm0.333`], `W2phys` $0.00659$, `W3` $0.00586$, `W4` $0.01054$, `W4sn` $0.01045$.)*

### 4.2 Decomposition at N$^3$LL+NNLO (`PASS_BOTH_NLP`, $n=103$)

| Slice | $n$ | `W1` $[\min,\max]$ | `W2phys` $[\min,\max]$ | `W3` $[\min,\max]$ ($\Omega_1$, $\chi^2/\text{dof}$) | `W4` $[\min,\max]$ ($\Omega_1$, $\chi^2/\text{dof}$) |
|---|---:|---:|---:|---:|---:|
| **Space: Direct** | 9 | $[0.1172, 0.1227]$ | $[0.1098, 0.1140]$ | $[0.1125, 0.1153]$ ($0.302\text{--}0.361$, $0.663\text{--}0.684$) | $[0.1101, 0.1165]$ ($0.297\text{--}0.438$, $0.879\text{--}0.908$) |
| **Space: Laplace** | 58 | $[0.1206, 0.1221]$ | $[0.1124, 0.1146]$ | **$[0.1146, 0.1156]$** ($0.240\text{--}0.270$, $0.660\text{--}0.664$) | **$[0.1154, 0.1175]$** ($0.184\text{--}0.258$, $0.901\text{--}0.972$) |
| **Space: SCET** | 36 | $[0.1151, 0.1198]$ | $[0.1087, 0.1153]$ | $[0.1148, 0.1183]$ ($0.046\text{--}0.172$, $0.662\text{--}0.679$) | $[0.1083, 0.1188]$ ($0.033\text{--}0.461$, $0.864\text{--}1.209$) |
| Matching: additive | 34 | — | — | $[0.1125, 0.1175]$ | $[0.1083, 0.1167]$ |
| Matching: $\log R$ | 36 | — | — | $[0.1133, 0.1182]$ | $[0.1097, 0.1186]$ |
| Matching: mult | 33 | — | — | $[0.1134, 0.1183]$ | $[0.1098, 0.1188]$ |
| Switch-off: modlog | 44 | — | — | $[0.1125, 0.1156]$ | $[0.1112, 0.1175]$ |
| Switch-off: van Beekveld | 3 | — | — | $[0.1126, 0.1134]$ | $[0.1101, 0.1117]$ |
| Switch-off: SCET profile | 36 | — | — | $[0.1148, 0.1183]$ | $[0.1083, 0.1188]$ |
| Switch-off: MP-$\omega$ | 15 | — | — | $[0.1148, 0.1156]$ | $[0.1155, 0.1174]$ |
| Switch-off: no-force | 3 | — | — | $[0.1148, 0.1156]$ | $[0.1160, 0.1174]$ |
| Switch-off: unmodified | 2 | — | — | $[0.1156, 0.1156]$ | $[0.1173, 0.1174]$ |

**All 9 passing direct-space prescriptions plus key SCET, Laplace & failing-T2 contrasts at N$^3$LL+NNLO:**

| Prescription | Pass? | $R(0.325)$ | $\tau_{\text{enter}}$ | `W1` | `W2phys` ($\chi^2$) | `W3` ($\Omega_1, \chi^2$) | `W4` ($\Omega_1, \chi^2$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `dirD_additive_modlog_p2_tm0.333` | YES | 0.952 | 0.315 | 0.1177 | 0.1103 | 0.1125 (0.343, 0.68) | 0.1112 (0.397, 0.89) |
| `dirD_additive_modlog_p2_tm0.350` | YES | 1.123 | 0.325 | 0.1177 | 0.1103 | 0.1126 (0.341, 0.68) | 0.1114 (0.388, 0.88) |
| `dirD_logR_modlog_p2_tm0.333` | YES | 1.033 | 0.310 | 0.1193 | 0.1115 | 0.1135 (0.302, 0.67) | 0.1138 (0.303, 0.90) |
| `dirD_logR_modlog_p2_tm0.350` | YES | 1.111 | 0.325 | 0.1193 | 0.1118 | 0.1136 (0.302, 0.67) | 0.1139 (0.298, 0.89) |
| `dirD_additive_vB_p2_tm0.400` | YES | 0.988 | 0.310 | 0.1172 | 0.1098 | 0.1126 (0.340, 0.68) | 0.1101 (0.438, 0.90) |
| `dirD_mult_vB_p2_tm0.400` | YES | 0.915 | 0.300 | 0.1184 | 0.1107 | 0.1134 (0.309, 0.67) | 0.1117 (0.383, 0.90) |
| `dirD_logR_vB_p2_tm0.400` | YES | 0.938 | 0.305 | 0.1182 | 0.1106 | 0.1133 (0.311, 0.67) | 0.1116 (0.386, 0.90) |
| `dirD_additive_xL0.5_p2_tm0.333` | YES | 1.079 | 0.310 | 0.1211 | 0.1129 | 0.1143 (0.361, 0.68) | 0.1143 (0.368, 0.88) |
| `dirD_logR_xL0.5_p2_tm0.333` | YES | 1.016 | 0.270 | 0.1227 | 0.1140 | 0.1153 (0.327, 0.66) | 0.1165 (0.297, 0.91) |
| `scet_additive_rs2_t20.25_ts0.400` | YES | 1.104 | 0.320 | 0.1186 | 0.1137 (0.88) | 0.1175 (0.070, 0.68) | 0.1167 (0.109, 0.87) |
| `scet_logR_rs2_t20.25_ts0.400` | YES | 1.042 | 0.290 | 0.1197 | 0.1151 (0.88) | 0.1182 (0.048, 0.67) | 0.1186 (0.041, 0.88) |
| `scet_additive_rs2_t20.20_ts0.333` | YES | 1.002 | 0.265 | 0.1176 | 0.1103 (0.92) | 0.1175 (0.070, 0.68) | 0.1140 (0.220, 0.93) |
| `scet_additive_rs1_t20.20_ts0.280` | YES | 1.000 | 0.245 | 0.1151 | 0.1087 (1.23) | 0.1148 (0.172, 0.67) | 0.1083 (0.461, 1.15) |
| `lap_additive_modlog_p2_tm0.333` | YES | 0.985 | 0.265 | 0.1215 | 0.1130 (0.98) | 0.1149 (0.260, 0.66) | 0.1162 (0.233, 0.97) |
| `lap_logR_modlog_p2_tm0.333` | YES | 0.992 | 0.260 | 0.1221 | 0.1134 (0.97) | 0.1156 (0.240, 0.66) | 0.1172 (0.200, 0.97) |
| `lap_additive_mpomega_tb0.333` | YES | 1.001 | 0.290 | 0.1208 | 0.1125 (0.95) | 0.1148 (0.266, 0.66) | 0.1155 (0.258, 0.93) |
| `dirD_additive_unmod` | NO | 1.355 | — | 0.1184 | 0.1118 (0.88) | 0.1132 (0.326, 0.68) | 0.1126 (0.351, 0.87) |
| `dirD_additive_noforce_p2` | NO | 1.353 | — | 0.1185 | 0.1120 (0.88) | 0.1133 (0.324, 0.68) | 0.1128 (0.346, 0.87) |
| `lap_additive_unmod` | NO | 1.140 | — | 0.1207 | 0.1134 (0.92) | 0.1148 (0.266, 0.66) | 0.1159 (0.236, 0.90) |

Notice how cleanly the physics separates: **direct-space fits pull $\alpha_s$ lower with larger $\Omega_1\approx 0.30\text{--}0.44\text{ GeV}$, Laplace sits firmly in the middle ($\Omega_1\approx 0.18\text{--}0.27\text{ GeV}$) with tiny internal spread ($0.0010\text{--}0.0021$), and SCET with exact multi-$Q$ $\mu_{s0}=1.1\text{ GeV}$ absorbs part of the soft broadening into its frozen soft scale ($\Omega_1\approx 0.04\text{--}0.17\text{ GeV}$ on `W3`), pushing $\alpha_s$ up to $0.115\text{--}0.119$**. Failing-T2 prescriptions sit squarely inside the *passing* cloud, proving that Test 2 alone does not remove the switch-off/space ambiguity.

---

## 5. Comparison with $\mu_R\in[Q/2, 2Q]$ Scale Variation & Z-Pole Gaussian Check

1. **Conventional 3-point $\mu_R\in[Q/2, Q, 2Q]$ fits at N$^3$LL+NNLO ([`fit_scale_variation.csv`](file://data/fit_scale_variation.csv)):**
   - `dirD_additive_modlog_p2_tm0.333`: `W2` span $0.00206$, `W3` span **$0.00059$**, `W4` span **$0.00244$**.
   - `dirD_logR_modlog_p2_tm0.333`: `W2` span $0.00088$, `W3` span **$0.00042$**, `W4` span **$0.00175$**.
   - `dirD_additive_vB_p2_tm0.400`: `W2` span $0.00260$, `W3` span **$0.00084$**, `W4` span **$0.00188$**.
   - `lap_additive_modlog_p1_tm0.333`: `W2` span $0.00112$, `W3` span **$0.00135$**, `W4` span **$0.00222$**.
   - `lap_additive_mpomega_tb0.333`: `W2` span $0.00090$, `W3` span **$0.00077$**, `W4` span **$0.00060$**.
   - `lap_logR_mpomega_tb0.400`: `W2` span $0.00027$, `W3` span **$0.00100$**, `W4` span **$0.00132$**.
   - `scet_additive_rs2_t20.20_ts0.333`: `W2` span $0.00280$, `W3` span $0.00346$, `W4` span **$0.00035$**.
   - `scet_additive_rs2_t20.25_ts0.400`: `W2` span $0.00021$, `W3` span $0.00345$, `W4` span **$0.00205$**.
   - **Key takeaway:** Across *every* tested prescription, conventional 3-point $\mu_R$ scale variation ($\sim 0.0004\text{--}0.0035$ on `W3`, $0.0004\text{--}0.0024$ on `W4`) **severely underestimates** the surviving cross-space/switch-off spread ($0.00586$ on `W3`, $0.01054$ on `W4`) by **$2\times\text{--}14\times$**!

2. **Z-pole Gaussian shape-function check ($[0.02, 0.15]$, 24 bins, fine $d\tau\le 0.00068$ grid, cf. `2502.01570`, [`fit_gaussian_zpole.csv`](file://data/fit_gaussian_zpole.csv)):**
   - `dirD_additive_modlog_p2_tm0.333`: $\alpha_s=0.1076$ ($\delta_{\text{np}}=0.0112, \sigma_{\text{np}}=0.0045, \chi^2/\text{dof}=0.24$); `dirD_additive_vB_p2_tm0.400`: $0.1076$ ($0.25$); `dirD_logR_modlog_p2_tm0.333`: $0.1087$ ($0.28$).
   - `lap_additive_mpomega_tb0.333`: $0.1100$ ($\delta_{\text{np}}=0.0093, \sigma_{\text{np}}=0.0057, \chi^2/\text{dof}=0.29$); `lap_additive_modlog_p1_tm0.333`: $0.1107$ ($0.34$).
   - `scet_additive_rs2_t20.25_ts0.400`: $0.1077$ ($\sigma_{\text{np}}=0.0021, \chi^2/\text{dof}=0.91$).
   - Even with peak bins $\tau<0.02$ excluded, Laplace sits **$+0.0025\text{--}0.0031$ above direct space** (same sign as `2502.01570`'s $0.1181$ vs. $0.1120$, whose larger gap reflects the peak region and different Gaussian/cutoff choices).

---

## 6. Convergence Tables & Numerical Checks ([`diagnostics.json`](file://data/diagnostics.json))

1. **Hankel contour discretization & cutoff (ref: $n=512, k=1, t_{\max}=80, c_x=1.5$, $\alpha_s=0.118$, order 3, $\tau\in\{0.03,0.10,0.25,0.32\}$):**
   - $n=32, k=1, t_{\max}=40$: max rel cum $2.09\times 10^{-7}$, diff $1.25\times 10^{-6}$.
   - $n=64, k=1, t_{\max}=40$ (fit solver): cum $6.90\times 10^{-14}$, diff $2.87\times 10^{-13}$.
   - $n=128, k=1, t_{\max}=40$ (scan default): cum **$7.89\times 10^{-16}$**, diff **$3.82\times 10^{-14}$**.
   - $n=256, k=1, t_{\max}=60$: cum $2.05\times 10^{-15}$, diff $1.46\times 10^{-13}$.
   - $k=0.5$: diff $5.93\times 10^{-9}$; $k=2.0$: diff $4.35\times 10^{-14}$; $c_x=2.5$: diff $3.88\times 10^{-14}$.
2. **40-digit `mpmath` pure-LL Hankel cross-check:** $\tau=0.05$: rel diff **$1.55\times 10^{-16}$**; $\tau=0.25$: **$0.00\times 10^0$**.
3. **Direct-space FD step convergence (ref: $h=10^{-6}$):** $h=10^{-2}$: $1.27\%$; $10^{-3}$: $1.29\times 10^{-4}$; **$10^{-4}$ (default): $7.18\times 10^{-6}$**; $3\times 10^{-5}$: $2.36\times 10^{-6}$.
4. **`tau` interpolation convergence (28-pt grid vs. 222-pt exact grid, order 3 `dirD_add_p2_tm0.333`):** `CubicSpline` max $|\Delta\Sigma| =$ **$1.04\times 10^{-5}$** (vs. linear `np.interp`: $1.75\times 10^{-3}$ — **$168\times$ reduction**).
5. **Gaussian convolution grid refinement ($N=320, d\tau=0.00068$ vs. $N=640, d\tau=0.00034$):** max rel diff **$1.30\times 10^{-4}$**.
6. **`vanbeekveld` continuity across $\tau_M$ (`additive/mult/logR`):** $\tau_M=0.25$: $|\Delta\Sigma| = 5.48\text{--}5.59\times 10^{-6}$; $\tau_M=0.40$: $|\Delta\Sigma| = 3.01\text{--}3.81\times 10^{-7}$.
7. **SCET multi-$Q$ profile correction ($\tau=0.15, \alpha_s(m_Z)=0.118$):** at $Q=41.4\text{ GeV}$, exact $Q$ gives $\Sigma(0.15)=0.86817$ vs. erroneously reusing $Q=m_Z$ ($0.87184$, $\Delta=-0.00367$; and up to $-0.10$ at smaller $\tau$).
8. **Raw Weinzierl PCHIP vs. smooth $f_3$ NNLO spectrum ($\tau\in[0.155, 0.325]$):** max rel diff **$1.21\%$** ($-0.21\%$ at $\tau=0.325$).
9. **Bin-averaging vs. midpoint on Weinzierl LO / NLO:** $\tau=0.015$: $-5.49\% / +5.24\%$; $\tau=0.055$: $-0.49\% / -0.28\%$; $\tau\ge 0.155$: $<0.10\%$ (all LEP/SLD fits use exact bin-averaged cumulative differences via `CubicSpline`).
10. **Unitarity check ($\Sigma(1/3), \Sigma(\tau_4), \Sigma(0.445)$ at N$^3$LL+NNLO):** direct `modlog` $p=2, \tau_{\max}=1/3$: $0.9928\text{--}0.9939$; continuous `vanbeekveld` $\tau_M=0.40$: $0.9946$; SCET $t_s=0.40$: **$1.00000$**; Laplace `modlog` $p=1$: $1.0020$; MP-$\omega$: $1.0037$.

---

## 7. Reproducibility & Files

All inputs are bundled offline in `submission/PC-003387/data/`. Full clean single-threaded exact reproduction (verified end-to-end, exit 0, runtime `1h05m49s` on 1 core):
```bash
PYTHONUNBUFFERED=1 bash submission/PC-003387/reproduce.sh
```
*(Runs `run_scan.py` [20.6 min], `run_fits.py` [~45 min across all 3 orders with exact 28-$Q$ SCET], and `run_diagnostics.py` [~10 s], with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`.)*

Files in `submission/PC-003387/`:
- Code: [`thrust_core.py`](file://thrust_core.py), [`run_scan.py`](file://run_scan.py), [`run_fits.py`](file://run_fits.py), [`run_diagnostics.py`](file://run_diagnostics.py), [`reproduce.sh`](file://reproduce.sh).
- Data: [`resum_coeffs_nf5.json`](file://data/resum_coeffs_nf5.json), [`weinzierl_0904_1077_thrust.csv`](file://data/weinzierl_0904_1077_thrust.csv), [`lep_sld_thrust.csv`](file://data/lep_sld_thrust.csv), [`fo_bands.csv`](file://data/fo_bands.csv), [`scan_results.csv`](file://data/scan_results.csv), [`scan_spectra_n3ll.npz`](file://data/scan_spectra_n3ll.npz), [`fit_results.csv`](file://data/fit_results.csv), [`fit_gaussian_zpole.csv`](file://data/fit_gaussian_zpole.csv), [`fit_scale_variation.csv`](file://data/fit_scale_variation.csv), [`diagnostics.json`](file://data/diagnostics.json).
- Figures: [`fig1_endpoint_ratios_n3ll.png`](file://figs/fig1_endpoint_ratios_n3ll.png), [`fig2_phase_map_direct_add.png`](file://figs/fig2_phase_map_direct_add.png), [`fig3_alphas_surviving_spread.png`](file://figs/fig3_alphas_surviving_spread.png).

---

## 8. Limitations, Weakest Steps & Open Caveats

1. **No N$^3$LO fixed-order thrust calculation:** Testing ends at N$^3$LL+NNLO (cannot test N$^4$LL+N$^3$LO; cf. `2612.15376` for $C$-parameter).
2. **Weinzierl `0904.1077` binned NNLO tables:** $\Delta\tau=0.01$ MC statistical errors ($\sim 1.21\%$ max raw-vs-smooth difference in $[0.155, 0.325]$) and $\eta=10^{-5}$ slicing cutoff at $\tau=0.005$ (excluded from the smooth $f_3$ fit). The 4-parton tail $\tau\in(1/3, \tau_4]$ is fixed-order only (matching terminates at $\tau_{\max}$ or blends smoothly via $t_s$).
3. **Simplified phenomenology in fits:** Pure massless $n_f=5$ QCD without $b$-quark mass effects, QED FSR/Sudakov corrections ($\Delta\alpha_s\approx -0.0004$ in `2412.15164`), full ALEPH bin-to-bin correlation matrices, or $R$-gap renormalon subtraction (uses pure $\overline{\text{MS}}$ leading shift $\Omega_1$, which explains why `W2` suffers a spurious $\Omega_1\approx 0.66\text{ GeV}$ minimum on 39/103 order-3 fits, and why SCET's frozen $\mu_{s0}=1.1\text{ GeV}$ absorbs part of $\Omega_1$ leaving $\Omega_1\approx 0.04\text{--}0.17\text{ GeV}$ on `W3`). Peak bins $\tau<0.02$ are excluded from the Z-pole Gaussian check.
4. **3-loop non-logarithmic constant decomposition:** $c_3^S=-1362.30$ is calibrated to match `2502.01570`'s verified $C_3(\pi)=23.59825$ (agreeing with $2s_3+\text{cross}=-1369.58$ to $0.5\%$); $c_3^{\text{tot}}$ uses the massless $n_f=5$ $R_{\text{had}}$ value $-102.140$.
5. **Representative LP-only fits & NLL/NNLL boundary hits:** All 103/103 `PASS_BOTH_NLP` prescriptions at N$^3$LL+NNLO (56/56 at NNLL+NLO, 12/12 at NLL+LO) were fitted; 128/135 `PASS_BOTH_LP` prescriptions were fitted at order 3. At lower orders, 3–8 fits hit the search bounds $[0.100, 0.135]$ (zero boundary hits at N$^3$LL+NNLO).
6. **Weakest step:** Absolute central values of $\alpha_s(m_Z)$ depend on the omitted $R$-gap subtraction, QED/$m_b$ effects, and experimental covariance matrices (and on `SCET`'s un-subtracted frozen $\mu_{s0}=1.1\text{ GeV}$); however, the *relative* surviving spread $\Delta\alpha_s(m_Z)$ across passing prescriptions is measured cleanly on an exact common-input, multi-$Q$ footing.

---

## 9. References (All Opened & Checked Directly)

- **`0803.0342`** — T. Becher and M. D. Schwartz, *A precise determination of $\alpha_s$ from LEP thrust data using effective field theory*, JHEP 07 (2008) 034.
- **`0904.1077`** — S. Weinzierl, *Event shapes and jet rates in electron-positron annihilation at NNLO*, JHEP 06 (2009) 041 (`table_thrust`).
- **`1006.3080`** — R. Abbate, M. Fickinger, A. H. Hoang, V. Mateu, and I. W. Stewart, *Thrust at N$^3$LL with Power Corrections and a Precision Global Fit for $\alpha_s(m_Z)$*, Phys. Rev. D 83 (2011) 074021.
- **`1105.4560`** — P. F. Monni, T. Gehrmann, and G. Luisoni, *Two-Loop Soft Corrections and Resummation of the Thrust Distribution in the Dijet Region*, JHEP 08 (2011) 010.
- **`2412.15164`** — M. A. Benitez, A. H. Hoang, V. Mateu, I. W. Stewart, and G. Vita, *On Determining $\alpha_s(m_Z)$ from Dijets in $e^+e^-$ Thrust*, JHEP 07 (2025) 249.
- **`2502.01570`** — U. Aglietti, G. Ferrera, W.-L. Ju, and J. Miao, *Thrust distribution in electron-positron annihilation at full NNNLL+NNLO (and beyond) in QCD*, Phys. Rev. Lett. 134 (2025) 251904.
- **`2511.16723`** — M. van Beekveld, L. Buonocore, et al., *A new suite of Lund-tree observables to resolve jets*, Appendix B (2025).
- **`2603.06091`** — L. Buonocore, P. Nason, L. Rottoli, and P. Torrielli, *On Thrust Resummation Ambiguities in $e^+e^-$ Annihilation into Hadrons*, JHEP 10 (2026) 178.
- **`2609.03002`** — A. Badea, L. Buonocore, and G. Vita (eds.), *A Task Force on Strong Coupling Determinations from Event Shapes* (2026).
- **`2612.15376`** — S. Abreu, L. Buonocore, et al., *The C-parameter in $e^+e^-$ at N$^4$LL$+{\cal O}(\alpha_s^3)$*, Sec. 5.2 (2026).
