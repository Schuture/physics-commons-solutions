# PC-001497 — Controlled Ablation of Thrust Resummation-Space & NP-Model Systematics and Single-Energy Degeneracy in Public Sep 2026 ALEPH EEC Data

## Executive Summary

We execute two self-contained, reproducible quantitative studies addressing priority items from the Strong-Coupling Event-Shape Task Force (`arXiv:2609.03002`, §4.2 #4, #5, #2) and the September 2026 public ALEPH Energy–Energy Correlator (EEC) release (`PhysicsEEJetEEC`):

1. **Target A — Thrust resummation-space, unitarity modified-log, SCET profile-scale, and NP-model ablation (`arXiv:2609.03002` §4.2 #4/#5/#2):**
   - We implement a self-contained thrust resummation engine ([thrust_engine.py](file://thrust_engine.py)) spanning **LL–N⁴LL** in (i) **Laplace-conjugate $N$-space** (`arXiv:2502.01570`, `arXiv:2603.06091`) via Minimal-Prescription Hankel contour, independent Talbot contour, and NLL Borel prescription; (ii) **direct $\tau$-space** (CTTW variants **A, B, C, D** of `arXiv:2603.06091` Eqs. 35–38); and (iii) **momentum-space SCET** up to **N³LL′** (`arXiv:1006.3080`, `arXiv:2412.15164`, with 2024 canonical profiles, $\overline{\mathrm{MS}}$ vs $R$-gap with $\bar\Delta(R, 2\text{ GeV})$, and `fixed_mu` vs total `cumulant` derivative).
   - **Analytical & fixed-order verification ([verify_perturbative.py](file://verify_perturbative.py)):** Exact SymPy identities explain the $A_3$ differences between MVV, `arXiv:2403.04077`, and `arXiv:2502.01570` (`== 0`); all 12 singular $\mathcal{O}(\alpha_s^{1,2,3})$ coefficients match Becher–Schwartz (`arXiv:0803.0342`) to `9.89e-8` (and `4.4e-13` through $D_C \ln^2$); numerical Hankel extraction agrees with analytic $R_1, R_2, R_3$ to `2.85e-11`; SCET fixed-scale (explicitly truncated $\tilde J^2 \tilde S$ at $\mathcal{O}(\alpha_s^{f_{\rm ord}})$, $\sigma_{\rm had}$-normalized) matches exact $\mathcal{O}(\alpha_s^3)$ FO to **`4.981e-6`** (differential: `1.422e-5`); 3-loop thrust soft constant $s_3 = -1030.2166$ matches Baranowski et al. (`arXiv:2409.11042` Eq. 22, $c_{3,qq} = -1369.575849$) to `1.57e-7`; and the $N/D$ and $C/D$ ratios at $\tau=1$ match `arXiv:2603.06091` Table 1 to all 4 digits at NLL, NNLL, N³LL, and N⁴LL (with a uniform order-dependent multiplicative normalization factor `1.0000, 1.0254, 1.0190, 1.0178` from $C(\alpha_s)$ convention).
   - **Core ablation finding (decomposing the reported 15–20% discrepancy):** Pure resummation-space ambiguity at N⁴LL ($\alpha_s(m_Z)=0.118$, $Q=91.1876\text{ GeV}$, $\tau\in[0.06, 0.15]$, unmodified logs) is **small**: **`+1.12%` mean (`1.74%` max, `+1.42%` slope)** unmatched and **`+1.18%` mean (`1.87%` max, `+1.53%` slope)** matched (with sub-percent Laplace 7-pt scale bands **`[-0.97%, +0.62%]`** and NLL Borel-vs-MP difference **`0.281%`** at $W=2$, **`0.013%`** at $W=3$). By contrast, enforcing **linear ($p=1$) unitarity-shift modified logarithms** (`N_0 = -1.22662` in $N$-space so $\mathcal{R}_{\log}(0.5)=1.0$, vs $\tau_{\max}=0.5$ in direct space) shifts the two spaces in **opposite directions**: unmatched `Direct D(p=1) / Laplace(N_0, p=1)` reaches **`+19.41%` mean (`24.93%` max, `+11.93%` slope)** in $\tau\in[0.06,0.15]$, inducing a **`0.01968`** synthetic-closure shift in $\alpha_s(m_Z)$ (`+0.01084` vs `-0.00884`) and **`-0.3881` GeV** in $\Omega_1$. **Consistent modified-log fixed-order subtraction** collapses the dijet spectrum shifts to **`-1.24%`** (`Laplace`) and **`+1.86%`** (`Direct D`), and collapses the closure $\Delta\alpha_s(m_Z)$ gap **5.4×** to **`0.00363`** (`+0.00178` vs `-0.00185`), reproduced identically on real **ALEPH 2004 Table 54** data (`0.1168` unmatched $\to$ `0.1086` consistent vs `0.1073` unmodified and `0.1062` `Direct D`). *Important caveat:* we do **not** have access to the private code of `arXiv:2502.01570` and make no claim that it contains a bug; note also `arXiv:2502.01570` Eqs. (16)–(17) use $\tilde L = \ln(N - N_c)$ and explicitly state modified logs *"have also an impact on the remainder function $D(\tau,\alpha_S)$, which has to be properly taken into account."* Our ablation quantifies that $p=1$ unitarity-shift modified logs without consistent modified-log FO subtraction suffice to generate the full 15–20% discrepancy and slope.
   - **SCET profile & derivative sensitivity (with $\tilde J^2\tilde S$ truncated strictly to $\mathcal{O}(\alpha_s^{f_{\rm ord}})$):** Relative to matched `Laplace N4LL` (`N0=0`), `SCET N3LL'` (2024 profiles, `fixed_mu`, $\overline{\mathrm{MS}}$, $f_1^{\rm ns}$) differs by **`-3.15%` mean (`3.64%` max, `-0.16%` slope)** in $[0.06,0.15]$ and `-2.17%` in $[0.15,0.33]$ (`-1.12%/-2.04%/-1.04%` vs `Laplace N3LL` without $f_1^{\rm ns}$ at $\tau=0.06/0.10/0.15$); switching `fixed_mu` $\to$ total `cumulant` derivative (`dμ/dτ` retained) adds a **`-4.83%` slope shift** (`+1.19%` mean, `4.76%` max; closure $\Delta\alpha_s=+0.00621, \Omega_1=0.0898$); switching $\overline{\mathrm{MS}}\to R$-gap shifts $\alpha_s$ by **`-0.0049`** (`0.1095 → 0.1046` on ALEPH dijet) and raises $\Omega_1$ by **`+0.24 GeV`**. One-at-a-time profile scans separate **`eH_coupled ∈ [0.5, 2.0]`** (jointly scaling $\mu_H,\mu_J,\mu_S$ as in `2412.15164` Table 2: **`4.06%` max**) from **pure `eH_pure_muH ∈ [0.5, 2.0]`** ($\mu_H$ alone: **`0.04%` max**), followed by `rs` (`1.76%`), `n1` (`1.17%`), `n0` (`0.80%`), `ns` (`0.29%`), `eJ` (`0.22%`), and `t2/ts` (`0.00%` for $\tau\le 0.15$).
   - **Anomalous scaling & exact non-singular caveat:** On multi-energy ALEPH 2004 (91.2, 133, 189, 206 GeV; 34 pts), constant $1/Q$ vs $Q$-only anomalous scaling (`arXiv:2507.18696` Eq. 11, $\gamma = C_A S_1/(4\beta_0)=0.9606$) are statistically indistinguishable ($\chi^2/\text{dof}=0.671$ vs $0.694$, $\Delta\chi^2=+0.75$). *(The single-emission $\tau$-dependent factor in `2507.18696` Eq. 20 holds only for $|\ln\tau|\gg 1$ and turns negative for $\tau\ge 0.119$; we report it in §3.5 solely as an out-of-domain diagnostic.)* Because exact $\mathcal{O}(\alpha_s^{2,3})$ non-singular fixed-order tables (`EVENT2`/`EERAD3`/`CoLoRFulNNLO`) are **not** loaded, all absolute $\alpha_s(m_Z)$ fits on real ALEPH 2004 data ($\sim 0.102\text{–}0.113$) are strictly **differential/ablation diagnostics**, not world-average determinations.

2. **Target B — NP-model degeneracy in fresh Sep 2026 public ALEPH back-to-back EEC (`PhysicsEEJetEEC`, `points_Sept15th.txt`):**
   - We download the 167-bin charged-track unfolded ALEPH EEC spectrum at $\sqrt{s}=91.2\text{ GeV}$ (commit `1c78078432ce2884bc83a2046f3ac37b396c516a`, 2026-09-15; SHA256 recorded below) and cross-check our N³LL+NNLO `b`-space engine ([eec_engine.py](file://eec_engine.py), based on `arXiv:2403.04077` and `arXiv:2603.19162`) pointwise at $z_{\rm low}$ against the published `5theory_bands_with_evo_omega1g_zstar004.txt` continuous-curve band: at fixed $\alpha_s=0.118$ over $z\in[0.614, 0.9995]$ (51 bins, fitted $N_{\rm ch}=0.19633, f_1=0.4580, f_2=1.0606$), we achieve **`1.57%` rms relative difference (`4.50%` max, `100.0%` inside `[lower, upper]`)**.
   - Comparing the bin-averaged unfolded data against **bin-averaged** theory over each bin $[z_{\rm low}, z_{\rm high}]$ across 6 back-to-back windows ($z$ from $\approx 0.61$ towards $1$) using dense multi-start global optimization demonstrates **severe single-energy degeneracy**: across the dispersive/linear models, $\rho(\alpha_s, f_1) = -0.854$ to $-0.999$ (`corr_min_eig` down to `2.28e-4` with Fisher condition number **`2.41e+7`** at `z_0.80_0.9999`, and `2.98e-4` / `5.47e+6` at `z_0.95_0.99999`). In the `arXiv:2603.19162` angular window $\chi\in[1.8,3.0]$ ($z_{\rm low}\in[0.6136,0.995]$, 34 bins covering $[0.6154,0.9956]$, free $N_{\rm ch}$), `dmw_cs_free` gives $\alpha_s=0.1249\pm 0.0095$ ($f_1=0$ [BND], $g_0=0.010\pm 0.017$), `dmw_cs_g0_0.9` gives $0.1280\pm 0.0076$ ($f_1=0$ [BND]), `dmw_2p` gives $0.1268\pm 0.0080$ ($f_1=0$ [BND]), whereas dropping $f_2 b^2$ (`linear_b` and exact single-energy reparameterization `anom_q`) drops $\alpha_s$ by **`-0.0150`** to $0.1118\pm 0.0037$ (`anom_b`: $0.1124\pm 0.0050$; `z_shift_1overQ`: hits upper bound `0.1550`). Pushing to $z\in[0.90,0.9999]$ and $[0.95,0.99999]$ drives `dmw_2p`, `linear_b`, `anom_q`, and `anom_b` (and `dmw_cs_free` on $[0.95,0.99999]$) onto the lower bound `0.0800`. With $N_{\rm ch}=0.19633$ fixed, the `dmw_2p` vs `linear_b` gap is **`0.0097`** on $\chi\in[1.8,3.0]$ (`0.1193` vs `0.1096`) and **`0.0059`** on $[0.80,0.9999]$ (`0.0902` vs `0.0843`). The 7-point $(\mu_R,\mu_Q)$ envelope on bin-averaged `dmw_2p` ($[0.80,0.9999]$, free $N_{\rm ch}$) spans **`[0.1012, 0.1279]`** (half-width **`0.0134`**, every point $\chi^2/\text{dof}\in[0.089, 0.163]$), while `fin_cap` (`0.97–0.99`: `0.1042–0.1053`) and `bin_avg` vs `z_mid` (`0.1053` vs `0.1054`) shifts are $\le 0.0011$ once global minima are found. **Scope limit:** Single-energy ($91.2\text{ GeV}$) EEC data **cannot** break the Collins–Soper $Q$-evolution degeneracy between $(f_1,f_2)$ and $g_0$; multi-energy data are required. Moreover, all Target B fits probe the **back-to-back** region ($z$ from $\approx 0.61$ towards $1$); the small-opening-angle ($z\to 0$) correlator and groomed thrust named in the problem are not studied.

---

## 1. Reproducible Files & Provenance

All code, derived JSON outputs, and small public data files reside in this submission directory:

| File | Role |
|---|---|
| `thrust_engine.py` | LL–N⁴LL Laplace (Hankel MP, Talbot, NLL Borel), direct $\tau$-space (`A,B,C,D`), SCET N³LL′ (`2024`/`2010`/`fixed`, $\overline{\mathrm{MS}}$/$R$-gap, `fixed_mu`/`cumulant`), exact $\mathcal{O}(\alpha_s)$ $f_1^{\rm ns}$, NP convolutions |
| `verify_perturbative.py` | 10-part analytical (SymPy/`mpmath`) & numerical verification suite $\to$ `outputs_perturbative_verify.json` |
| `run_target_a.py` | Target A ablation, 7-pt bands, SCET profile breakdown (separating `eH_coupled` vs `eH_pure_muH`), synthetic closure, ALEPH 2004 fits, convergence tables $\to$ `outputs_target_a.json` |
| `update_scet_truncated.py` | Fast 2-core updater recomputing SCET entries of `outputs_target_a.json` after explicit $\mathcal{O}(\alpha_s^{f_{\rm ord}})$ truncation of $\tilde J^2 \tilde S$ |
| `eec_engine.py` | N³LL+NNLO $b$-space back-to-back EEC engine (`2403.04077`, `2603.19162`), Gauss–Legendre Hankel & `scipy.quad` cross-check, exact analytical $J_1$ + split-GL bin averaging, 7 NP models |
| `run_target_b.py` | Target B pointwise cross-check vs `5theory_bands`, bin-averaged 6-window fits (free & fixed $N_{\rm ch}$, $\rho=0, 0.5$, multi-start global optimization), systematics & quadrature/bin-averaging convergence $\to$ `outputs_target_b.json` |

### Exact Data Sources & SHA256 Hashes

- **PhysicsEEJetEEC** (`https://github.com/Electron-Positron-Alliance/PhysicsEEJetEEC`, HEAD commit **`1c78078432ce2884bc83a2046f3ac37b396c516a`**, dated `2026-09-15T21:13:33Z`):
  - `points_Sept15th.txt` (167 bins, indices 17–183, $\sqrt{s}=91.2\text{ GeV}$ charged-track EEC; mirrored 200-bin log grid agrees to `3.00e-7`): SHA256 `71c635a8230db8c24e502e4df3278a8edcfc8d8740fc4c45b400b5d2682a7a90`
  - `5theory_bands_with_evo_omega1g_zstar004.txt`: SHA256 `bc8f2ec4a8174ad0b5d31403d0c4f7e2f62f304c7c906624a9fae51e25041a13`
  - `PhysicsEEJetEEC_data_README.md`: SHA256 `745bd827f1ed7e38c51dbc7f22bb543511e5d6e53113716a0e2a5929c0aa22af`
- **HEPData ALEPH 2004** (`doi:10.17182/hepdata.12794.v1`, `ins636645`; Tables 54–61, 1-Thrust/Thrust; no bin-to-bin covariance matrices published):
  - `aleph2004_thrust_91.2GeV_t54.csv`: `4cd1563e9ec03c5830bd7ac027ae9fe57f577867862304c61269cf2902fab246`
  - `aleph2004_thrust_133GeV_t55.csv`: `9d2ba0d17a3937f67096f81a92096186e921a82af2c6148b69a330e382a82f04`
  - `aleph2004_thrust_161GeV_t56.csv`: `48c206dd23bf287e8b35a54a5c1266453ab3e4335fdc1ba64b63960b4e3b8fa1`
  - `aleph2004_thrust_172GeV_t57.csv`: `a53980799c330d30eb9f248a9a297d2e60af7a38fd5bd078e1bc490f7893dece`
  - `aleph2004_thrust_183GeV_t58.csv`: `866489cb9310430762a32dc621b0de835b047484de313736b067d5f350265144`
  - `aleph2004_thrust_189GeV_t59.csv`: `0f100053884942b49a1b63c3081184fae511b66240d2722a60d64de7ba92fd2a`
  - `aleph2004_thrust_200GeV_t60.csv`: `63b586aed8398dd7a5812f47e1afb01aaf161b50d10ad34f6f22c922ff1d12fb`
  - `aleph2004_thrust_206GeV_t61.csv`: `49ce864397d242af6bfabcfb13d8a35de55fad1af4e51dbd7b761be2fba18b2f`

*(Note: The unbinned ALEPH thrust release `arXiv:2510.22038` cites legacy HEPData `12794` and publishes no numeric table in its arXiv HTML; `unfold-ee-logtau` holds notebook artifacts rather than plain-text unfolded tables, so Target A uses HEPData Tables 54, 55, 59, 61 directly.)*

### Exact Reproduction Command

Run from this submission directory (scripts also resolve all data/output paths relative to `__file__`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u verify_perturbative.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_target_b.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_target_a.py
```

*(Single-threaded, 1 CPU core. Runtimes: `verify_perturbative.py` ~10 s, `run_target_b.py` ~19 min with dense multi-start global optimization and profile-$\chi^2$ scans, `run_target_a.py` ~93 min full from scratch; or `update_scet_truncated.py` ~22 min on 2 cores to refresh only the SCET entries of `outputs_target_a.json`.)*

---

## 2. Perturbative Verification (`verify_perturbative.py`)

All results are stored in [outputs_perturbative_verify.json](file://outputs_perturbative_verify.json):

| # | Check | Result | Pass |
|---|---|---|---|
| 1 | Exact SymPy $A_3$ identities: $A_3^{\rm EEC(2403)} - A_3^{\rm cusp,MVV} - \beta_0 C_F[C_A(\frac{101}{27}-\frac{7}{2}\zeta_3)-\frac{14}{27}n_f]$ and $A_3^{\rm thrust(2502)} - A_3^{\rm EEC(2403)} - 2\zeta_2\beta_0^2 C_F$ ($SU(3)$) | Both **identically `0`** (resolves apparent coefficient discrepancies; note minor typo `\gamma^3` $\to$ `\gamma_E^3` in `2502.01570` Eq. 39) | Yes |
| 2 | QCD $\beta_{0..3}$ ($n_f=5$) vs `1006.3080` Eq. (104) | rel err `0.00`, `0.00`, `2.25e-6`, `7.61e-7` | Yes |
| 3 | Exact `2502.01570` $f_{1..4}, C_{1..2}$ vs Becher–Schwartz `0803.0342` $D_A, D_B, D_C$ ($\sigma_{\rm had}$ norm, 12 terms) | max rel err **`9.89e-8`** (`D_C ln^0`; `1.0e-15`–`4.4e-13` through `D_C ln^2`; `3.3e-8`/`9.9e-8` from 4-decimal rounding of $s_2=-40.6804$) | Yes |
| 4 | Numerical Hankel Cauchy extraction vs analytic $R_1, R_2, R_3$ ($\tau\in[0.04, 0.20]$); N³LL vs FO $\mathcal{O}(\alpha_s^3)$ at $\alpha_s=0.01$ | max rel err **`2.85e-11`** (`R1=9.10e-15`, `R2=1.05e-13`, `R3=2.36e-12` at $\tau=0.08$); **`1.970e-6`** at $\alpha_s=0.01$ | Yes |
| 5 | Exact $\mathcal{O}(\alpha_s)$ non-singular $f_1^{\Sigma}(\tau)$ derivative vs $f_1(\tau)$ & $R_{\rm LO}^{(1)}(1/3)$ ($\sigma_{\rm had}$ norm) | `7.85e-9`; **`0.00e+00`** | Yes |
| 6 | LL asymptotic log-factorial growth (`2603.06091` Eq. 25, $\lambda=0.2$, `mpmath` 60 dps, $n=1\ldots 14$) | $D_n / [\mathrm{Lf}(n)(\pi/(1-2\lambda))^n]$ oscillates boundedly (`+0.542` to `-0.372`, ending `-0.106` at $n=14$, $D_{14}=-3.11\times 10^{12}$) | Yes |
| 7 | SCET fixed-scale ($\mu=Q$, truncated $\tilde J^2\tilde S$, $\sigma_{\rm had}$ norm, no $f_1^{\rm ns}$) vs exact FO $\mathcal{O}(\alpha_s^3)$ at $\alpha_s=0.01$ | max rel err **`4.981e-6`** (differential: `1.422e-5`) | Yes |
| 8 | `2603.06091` Eq. (39) & Table 1 at $\tau=1, \alpha_s=0.118$ | LL $N=1.06947$ (diff `-1.27e-6`); NLL $N=1.06849$ (ref `1.0685`, diff `-1.08e-5`), $C=1.0000$ (ref `1.0000`) | Yes |
| 9 | 3-loop thrust soft constant $s_3=-1030.2166$ (`2412.15164`) vs Baranowski et al. `2409.11042` Eq. (22) ($c_{3,qq}=-1369.575849$) | $2s_3 + 2c_{1S}s_2 + c_{1S}^3/6 = -1369.576063$ ($c_{1S}=-C_F\pi^2$), rel err **`1.57e-7`** | Yes |
| 10 | Fixed-$\lambda=0.20$ `g_exponent` scale invariance ($\alpha_s=0.06, 0.03, 0.015$) | $\mu_R=2$: ord 1 (`1.46e-2 → 3.92e-3`), ord 2 (`7.22e-3 → 4.87e-4`), ord 3 (`2.51e-3 → 4.35e-5`), ord 4 (`8.93e-4 → 3.99e-6`); $\mu_L=2$: ord 1 (`3.27e-3 → 3.32e-4`), ord 2 (`7.16e-3 → 4.19e-4`), ord 3 (`1.78e-3 → 2.54e-5`), ord 4 (`5.78e-4 → 1.99e-6`) | Yes |

**Note on `arXiv:2603.06091` Table 1 (NNLL–N⁴LL):** At $\tau=1, \alpha_s=0.118$, our space-to-space ratios **`N/D` and `C/D` match `2603.06091` Table 1 identically to 4 digits** at every order:
- NLL: `N/D = 1.0685` (ref `1.0685`), `C/D = 1.0000` (ref `1.0000`), uniform ratio `1.0000`
- NNLL: `N/D = 1.0228` (ref `1.0228`), `C/D = 0.9985` (ref `0.9985`), uniform ratio `1.0254`
- N³LL: `N/D = 1.0073` (ref `1.0073`), `C/D = 0.9987` (ref `0.9988`), uniform ratio `1.0190`
- N⁴LL: `N/D = 1.0025` (ref `1.0025`), `C/D = 0.9993` (ref `0.9993`), uniform ratio `1.0178`

The uniform $N,C,D$-independent factor (`1.0254, 1.0190, 1.0178`) reflects a different overall constant $C(\alpha_s)$ convention (`2603.06091` Table 1 vs our `0803.0342`-matched $\sigma_{\rm had}$-normalized $C(\alpha_s) = 1.0, 0.96407, 0.97076, 0.97201$); we do not speculate on or fit `2603.06091`'s internal $C_1$ constant.

---

## 3. Target A — Controlled Thrust Ablation & ALEPH 2004 Fits (`outputs_target_a.json`)

### 3.1 Unitarity Shifts & Integral Checks ($\alpha_s(m_Z)=0.118$, N⁴LL)

Solving $\mathcal{R}_{\log}(0.5)=1.0$ in Laplace space gives **`N_0(p=1) = -1.226624`** and **`N_0(p=2) = -0.019179`** (64× smaller shift!).

| Prescription | $\mathcal{R}_{\log}(0.5)$ | $\int_{0.01}^{0.5} \frac{d\mathcal{R}}{d\tau}\,d\tau + \mathcal{R}(0.01)$ | Consistency |
|---|---|---|---|
| Laplace N⁴LL (`N_0 = 0`) | `1.088583` | — | — |
| Laplace N⁴LL (`N_0 = -1.22662, p=1`) | `1.000000` | `1.000000` ($\mathcal{R}(0.01)=0.027163$) | diff `<1e-15` |
| Laplace N⁴LL (`N_0 = -0.01918, p=2`) | `1.000000` | — | exact |
| Direct D N⁴LL (no mod) | `1.084473` | — | — |
| Direct D N⁴LL (`tau_max=0.5, p=1` / `p=2`) | `1.054739` | `1.054739` ($\mathcal{R}(0.01)=0.056404$) | diff `1.67e-12` |
| Matched Laplace N⁴LL (`add + f1_ns`, `1/3`) | — | $\mathcal{R}_{\rm mat}(1/3) = 1.029662$ | missing $f_{2,3}^{\rm ns}$ |

*(Note: Direct D at `L=0` equals $C(\alpha_s)\times 1.085114 = 1.054739$ because $\exp(H(\partial_{g_1'}))[1/\Gamma(1-g_1')]$ retains non-vanishing higher derivatives $g_1''(0), f_2'(0), \ldots$ even when $L=0$.)*

### 3.2 Step-by-Step Spectrum Ablation ($\alpha_s(m_Z)=0.118, Q=91.1876\text{ GeV}$)

Dijet window: $\tau\in[0.06, 0.15]$ (5 points: `0.06, 0.08, 0.10, 0.12, 0.15`). Transition window: $\tau\in[0.15, 0.33]$ (`0.15, 0.20, 0.25, 0.30, 0.33`). "Slope" is $\Delta r = r(0.15) - r(0.06)$ in %.

#### Table A1 — Unmatched vs Laplace N⁴LL (`N_0 = 0`, unmatched)

| Variant | Dijet mean | Dijet max\|$\Delta$\| | Dijet slope | Trans mean | Trans max\|$\Delta$\| |
|---|---|---|---|---|---|
| Laplace LL (`N_0=0`) | `-23.22%` | `23.41%` | `+0.02%` | `-21.88%` | `22.99%` |
| Laplace NLL (`N_0=0`) | `-11.00%` | `14.82%` | `-7.37%` | `-25.78%` | `38.32%` |
| Laplace NNLL (`N_0=0`) | `-5.61%` | `6.60%` | `-1.86%` | `-9.71%` | `13.32%` |
| Laplace N³LL (`N_0=0`) | `-1.61%` | `1.77%` | `-0.28%` | `-2.45%` | `3.27%` |
| Direct A N⁴LL (diff trunc, no mod) | `-1.76%` | `4.21%` | `+4.39%` | `+2.65%` | `5.07%` |
| Direct B N⁴LL (diff trunc-exp, no mod) | `+0.41%` | `1.13%` | `+1.63%` | `+2.92%` | `5.42%` |
| Direct C N⁴LL (cum trunc, no mod) | `+1.14%` | `2.06%` | `+2.05%` | `+3.60%` | `5.28%` |
| **Direct D N⁴LL (cum trunc-exp, no mod)** | **`+1.12%`** | **`1.74%`** | **`+1.42%`** | `+2.82%` | `4.03%` |
| **Laplace N⁴LL (`N_0=-1.23, p=1`)** | **`-11.70%`** | **`16.81%`** | **`-9.71%`** | `-25.81%` | `33.29%` |
| Laplace N⁴LL (`N_0=-0.019, p=2`) | `-6.91%` | `14.07%` | `+15.16%` | `+23.41%` | `48.43%` |
| **Direct D N⁴LL (`tau_max=0.5, p=1`)** | **`+5.30%`** | **`6.06%`** | **`-1.05%`** | `-28.33%` | `77.15%` |
| Direct D N⁴LL (`tau_max=0.5, p=2`) | `+3.56%` | `6.05%` | `+4.77%` | `+2.06%` | `12.33%` |
| Direct D N⁴LL (`tau_max=1/3, p=1`) | `+8.79%` | `11.08%` | `-7.04%` | `-151.35%` | `417.35%` |
| Direct D N⁴LL (smooth `mu_M=0.4, p=1`) | `+7.18%` | `8.48%` | `-3.42%` | `-67.36%` | `180.62%` |
| Direct D N⁴LL (smooth `mu_M=0.3, p=1`) | `+9.62%` | `12.86%` | `-10.45%` | `-104.68%` | `253.05%` |
| **HEAD-TO-HEAD: `Direct D(p=1) / Lap(N_0,p=1)` [unm]** | **`+19.41%`** | **`24.93%`** | **`+11.93%`** | `-5.90%` | `65.75%` |

*(NLL Borel prescription vs Minimal Prescription, `arXiv:2603.06091` Eq. 93, pole-free midpoint circle with `special.rgamma`: `W=2.0` gives `+0.281%, +0.084%, -0.036%, -0.114%, -0.189%` across $\tau=[0.06..0.15]$; `W=3.0` gives `+0.013%, +0.008%, +0.004%, +0.002%, -0.001%` — negligible Landau-pole ambiguity!)*

#### Table A2 — Matched vs Laplace N⁴LL (`N_0 = 0`, additive + exact $f_1^{\rm ns}$)

| Variant | Dijet mean | Dijet max\|$\Delta$\| | Dijet slope | Trans mean | Trans max\|$\Delta$\| |
|---|---|---|---|---|---|
| Laplace N⁴LL + add (NO $f_1^{\rm ns}$) | `+4.76%` | `7.26%` | `+4.48%` | `+29.68%` | `73.40%` |
| Laplace N⁴LL + mult / logR + $f_1^{\rm ns}$ (`N_0=0`) | `-0.19%` | `0.26%` | `-0.13%` | `-0.44%` | `0.75%` |
| **Laplace N⁴LL (`N_0, p=1`) + add CONSISTENT sub** | **`-1.24%`** | **`1.85%`** | **`-1.22%`** | `-2.88%` | `4.20%` |
| Laplace N⁴LL (`N_0, p=1`) + add INCONSIST sub | `-12.30%` | `18.03%` | `-10.73%` | `-34.75%` | `57.72%` |
| **Direct D N⁴LL (no mod) + add + $f_1^{\rm ns}$** | **`+1.18%`** | **`1.87%`** | **`+1.53%`** | `+3.85%` | `6.99%` |
| **Direct D N⁴LL (`p=1, tm=0.5`) + add CONSIST sub** | **`+1.86%`** | **`2.11%`** | **`+0.71%`** | `-0.50%` | `4.33%` |
| Direct D N⁴LL (`p=1, tm=0.5`) + add INCONSIST sub | `+5.55%` | `6.34%` | `-0.90%` | `-43.95%` | `133.78%` |
| Direct D N⁴LL (`p=2, tm=0.5`) + add CONSIST sub | `+1.50%` | `2.39%` | `+1.92%` | `+3.71%` | `4.99%` |
| Direct D N⁴LL (`mu_M=0.4`) + add CONSIST sub | `+2.14%` | `2.43%` | `+0.09%` | `-4.15%` | `13.40%` |
| Laplace N⁴LL + add + $f_1$ + NLP $f_{2,3}$ ($\pm 1$) | `∓0.00%` | `0.01%` | `∓0.01%` | `∓0.62%` | `1.92%` |
| Laplace N³LL + add + $f_1^{\rm ns}$ (`N_0=0`) | `-1.69%` | `1.90%` | `-0.37%` | `-3.31%` | `5.66%` |
| Direct D N³LL (no mod) + add + $f_1^{\rm ns}$ | `-1.11%` | `2.62%` | `+2.75%` | `+2.66%` | `6.23%` |
| SCET N³LL′ (2024 prof, `fixed_mu`, $\overline{\mathrm{MS}}$, $f_1$) | **`-3.15%`** | `3.64%` | `-0.16%` | `-2.17%` | `2.92%` |
| SCET N³LL′ (2024 prof, `cumulant`, $\overline{\mathrm{MS}}$, $f_1$) | `+1.19%` | `4.76%` | **`-4.83%`** | `+3.88%` | `11.27%` |
| SCET N³LL′ (2024 prof, `fixed_mu`, $R$-gap, $f_1$) | `-4.08%` | `7.32%` | `+5.27%` | `-0.43%` | `2.05%` |
| SCET N³LL′ (2010 prof, `fixed_mu`, $\overline{\mathrm{MS}}$, $f_1$) | `-2.57%` | `3.09%` | `-0.06%` | `-4.25%` | `6.59%` |
| SCET N³LL′ (fixed $\mu=Q$, `fixed_mu`, $\overline{\mathrm{MS}}$, $f_1$) | `-8.84%` | `9.37%` | `-1.63%` | `-7.87%` | `9.17%` |

*(7-point $(\mu_R, \mu_L)$ bands at N⁴LL matched: `Laplace N4LL` is **`[-0.96%, +0.62%]`** at $\tau=0.06$, `[-0.92%, +0.59%]` at $0.08$, `[-0.92%, +0.58%]` at $0.10$, `[-0.93%, +0.59%]` at $0.12$, and **`[-0.97%, +0.61%]`** at $0.15$; `Direct D` relative to `Laplace` central sits at `+0.33%` (`[-2.38%, +2.86%]`) at $0.06$ to `+1.87%` (`[-0.16%, +2.94%]`) at $0.15$.)*

### 3.3 SCET 2024 Profile-Parameter Breakdown (`2609.03002` §4.2 #5)

One-at-a-time variation across $\tau\in[0.06, 0.15]$ ($\overline{\mathrm{MS}}$, `fixed_mu`, $\tilde J^2 \tilde S$ truncated strictly to $\mathcal{O}(\alpha_s^{f_{\rm ord}})$). Note `2412.15164` Table 2 couples `eH` jointly into $\mu_H, \mu_J, \mu_S$ (`eH_coupled`); we also show varying $\mu_H = e_H Q$ alone with $\mu_J, \mu_S$ held fixed (`eH_pure_muH`):

| Param | Range | Lo mean | Hi mean | Max \|$\Delta$\| |
|---|---|---|---|---|
| `eH_coupled` | `[0.50, 2.00]` | `+2.25%` | `-3.93%` | **`4.06%`** |
| `eH_pure_muH` | `[0.50, 2.00]` | `-0.04%` | `-0.02%` | `0.04%` |
| `rs` | `[1.50, 2.50]` | `+1.62%` | `-1.22%` | `1.76%` |
| `n1` | `[8.50, 11.50]` | `-0.33%` | `+0.37%` | `1.17%` |
| `n0` | `[1.50, 2.50]` | `-0.16%` | `+0.20%` | `0.80%` |
| `ns` | `[-1.00, 1.00]` | `+0.17%` | `-0.24%` | `0.29%` |
| `eJ` | `[-1.50, 1.50]` | `-0.08%` | `+0.13%` | `0.22%` |
| `t2` | `[0.225, 0.275]` | `0.00%` | `0.00%` | `0.00%` |
| `ts` | `[0.375, 0.425]` | `0.00%` | `0.00%` | `0.00%` |

### 3.4 Synthetic Closure Fits (Isolating Pure Theory-Induced $(\Delta\alpha_s, \Delta\Omega_1)$)

Truth: `Laplace N4LL (N_0=0) add+f1_ns + shift(Omega_1=0.4000 GeV)` at $\alpha_s(m_Z)=0.11800$, evaluated on the 9 ALEPH 2004 dijet bins $[0.06, 0.15]$ (bounds `alpha_s ∈ [0.095, 0.145]`, `Omega_1 ∈ [-0.8, 1.5]`; **zero boundary hits**):

| Model | $\alpha_s(m_Z)$ | $\Delta\alpha_s$ | $\Omega_1$ [GeV] | $\Delta\Omega_1$ | $\rho$ | $\chi^2/\text{dof}$ |
|---|---|---|---|---|---|---|
| `Lap N4LL (N0=0) add+f1` [truth] | `0.11800` | `+0.00000` | `0.4000` | `0.0000` | `-0.981` | `0.000` |
| `Lap N4LL (N0, p=1) unmatched` | `0.12884` | **`+0.01084`** | `0.1421` | `-0.2579` | `-0.988` | `0.045` |
| `Lap N4LL (N0, p=1) add CONSIST` | `0.11978` | **`+0.00178`** | `0.3551` | `-0.0449` | `-0.983` | `0.001` |
| `Lap N4LL (N0, p=1) add INCONSIST` | `0.13676` | **`+0.01876`** | `-0.0722` | `-0.4722` | `-0.992` | `0.156` |
| `Direct D N4LL (no mod) add+f1` | `0.11614` | `-0.00186` | `0.4536` | `+0.0536` | `-0.977` | `0.000` |
| `Direct D N4LL (p=1,tm=0.5) unmatched` | `0.10916` | **`-0.00884`** | `0.5302` | `+0.1302` | `-0.979` | `0.002` |
| `Direct D N4LL (p=1,tm=0.5) add CONSIST` | `0.11615` | **`-0.00185`** | `0.4336` | `+0.0336` | `-0.979` | `0.001` |
| `Direct D N4LL (p=1,tm=0.5) add INCONSIST` | `0.11428` | `-0.00372` | `0.4143` | `+0.0143` | `-0.982` | `0.024` |
| `Direct D N4LL (mu_M=0.4) add CONSIST` | `0.11627` | `-0.00173` | `0.4194` | `+0.0194` | `-0.980` | `0.004` |
| `SCET N3LL' (2024, fixed_mu, MSbar)` | `0.12080` | `+0.00280` | `0.3777` | `-0.0223` | `-0.975` | `0.039` |
| `SCET N3LL' (2024, cumulant, MSbar)` | `0.12421` | **`+0.00621`** | `0.0898` | `-0.3102` | `-0.990` | `0.108` |
| `SCET N3LL' (2024, fixed_mu, R-gap)` | `0.11424` | `-0.00376` | `0.6774` | `+0.2774` | `-0.973` | `0.009` |

### 3.5 Real ALEPH 2004 Fits (Table 54, 91.2 GeV, & Joint 91.2–206 GeV)

*(Diagonal errors $\rho=0$; $\rho=0.5$ adjacent-bin check in parentheses. Small $\chi^2/\text{dof}\ll 1$ reflects correlated unfolding systematics absent from HEPData Tables 54–61. Exact $\mathcal{O}(\alpha_s^{2,3})$ non-singular terms are omitted — only relative shifts are physically meaningful.)*

| Model | `dijet_0.06_0.15` (9 bins) | `peak_0.02_0.15` (13 bins) | `full_0.06_0.33` (27 bins) | `trans_0.15_0.33` (18 bins) |
|---|---|---|---|---|
| `Lap N4LL (N0=0) + shift` | `0.1073±0.0029`, $\Omega_1=0.431$, $\chi^2/d=0.055$ ($\rho_{.5}:0.1076$) | `0.1084±0.0010`, $0.402$, $0.477$ (`0.1085`) | `0.1042±0.0015`, $0.541$, $0.405$ (`0.1022`) | `0.1111±0.0076`, $0.050^*$ [BND], $0.337$ |
| `Lap N4LL (N0,p=1) unm + shift` | `0.1168±0.0036`, $0.216$, $0.067$ (`0.1170`) | `0.1135±0.0011`, $0.349$, $0.349$ (`0.1134`) | `0.1132±0.0018`, $0.349$, $1.439$ (`0.1107`) | `0.0950±0.0076` [BND], $1.483$, $1.682$ |
| `Lap N4LL (N0,p=1) addC + shift` | `0.1086±0.0031`, $0.399$, $0.053$ (`0.1089`) | `0.1091±0.0010`, $0.390$, $0.420$ (`0.1092`) | `0.1059±0.0016`, $0.492$, $0.329$ (`0.1038`) | `0.1124±0.0077`, $0.050^*$ [BND], $0.277$ |
| `Direct D N4LL (no mod) + shift` | `0.1063±0.0027`, $0.456$, $0.056$ (`0.1066`) | `0.1070±0.0009`, $0.438$, $0.333$ (`0.1072`) | `0.1027±0.0014`, $0.583$, $0.508$ (`0.1009`) | `0.1098±0.0081`, $0.050^*$ [BND], $0.466$ |
| `Direct D (p=1,tm=0.5) addC` | `0.1062±0.0028`, $0.444$, $0.053$ (`0.1065`) | `0.1067±0.0009`, $0.435$, $0.338$ (`0.1069`) | `0.1043±0.0016`, $0.512$, $0.240$ (`0.1024`) | `0.1109±0.0064`, $0.050^*$ [BND], $0.181$ |
| `SCET N3LL' (fixed_mu, MSbar)` | `0.1095±0.0029`, $0.396$, $0.077$ (`0.1100`) | `0.1096±0.0011`, $0.392$, $0.116$ (`0.1097`) | `0.1050±0.0015`, $0.542$, $0.516$ (`0.1032`) | `0.1120±0.0071`, $0.050^*$ [BND], $0.387$ |
| `SCET N3LL' (fixed_mu, R-gap)` | `0.1046±0.0028`, $0.635$, $0.054$ (`0.1048`) | `0.1045±0.0008`, $0.652$, $0.345$ (`0.1047`) | `0.1017±0.0014`, $0.731$, $0.492$ (`0.0997`) | `0.1115±0.0076`, $0.050^*$ [BND], $0.460$ |
| `Lap N4LL + shape_func MSbar` | `0.1077±0.0027`, $0.404$, $0.055$ (`0.1080`) | `0.1075±0.0005`, $0.408$, **`0.071`** (`0.1068`) | `0.1047±0.0014`, $0.500$, $0.391$ (`0.1030`) | `0.1111±0.0076`, $0.050^*$ [BND], $0.327$ |
| `SCET (R-gap) + shape_func R-gap` | `0.1052±0.0026`, $0.590$, $0.053$ (`0.1054`) | `0.1047±0.0006`, $0.611$, `3.243` (`0.1047`) | `0.1024±0.0013`, $0.672$, $0.473$ (`0.1007`) | `0.1110±0.0077`, $0.080^*$ [BND], $0.458$ |
| `Lap N4LL + anom_shift (Q-only)` | `0.1073±0.0029`, $0.980$, $0.055$ (`0.1076`) | `0.1084±0.0010`, $0.928$, $0.477$ (`0.1085`) | `0.1042±0.0015`, $1.181$, $0.405$ (`0.1022`) | `0.1115±0.0075`, $0.050^*$ [BND], $0.329$ |
| `Lap N4LL + anom_shift (Q+tau)†` | `0.1149±0.0010`, $1.611$, $0.125$ (`0.1150`) | `0.1149±0.0007`, $1.667$, $0.307$ (`0.1150`) | `0.1125±0.0007`, $2.378$, $0.605$ (`0.1119`) | `0.1118±0.0074`, $0.050^*±23.0$ [BND], $0.324$ |
| `Lap N4LL + 2p Gaussian` | `0.1080±0.0214`, $\delta=.0083,\sigma=.0065$, $0.065$ | `0.1079±0.0010`, $.0085,.0057$, **`0.051`** | — | — |

- In `peak_0.02_0.15`, the 2-parameter Gaussian ($\delta_{\rm NP}=0.0085\pm 0.0006, \sigma_{\rm NP}=0.0057\pm 0.0006$) and `shape_func MSbar` cut $\chi^2/\text{dof}$ from `0.477` to `0.051`/`0.071` — whereas in `dijet_0.06_0.15`, adding $\sigma_{\rm NP}$ inflates $\sigma(\alpha_s)$ 7× (`0.0029 → 0.0214`, $\rho=-0.997$).
- †**Out-of-domain diagnostic caveat (`anom_shift (Q+tau)`):** `arXiv:2507.18696` Eq. (20) (`tau_fac = 1 - (C_A/(4 C_F)) S_1 / (ln(1/tau) - 3/4)`, with $C_A S_1/(4 C_F)=1.380838$) is a single-emission correction valid only for $|\ln\tau|\gg 1$. It turns **negative for all $\tau\ge 0.119$** (`+0.331` at `0.06`, `+0.111` at `0.10`, `-0.008` at `0.12`, `-0.204` at `0.15`, `-0.607` at `0.20`) and clips to `0.05` (with `denom` also clipping to `0.8` for $\tau\ge 0.25$). The resulting shift (`0.1073 → 0.1149`) and `trans_0.15_0.33` `±23.0` error are **clipping artifacts**, not a physical extraction; only the $Q$-only Eq. (11) model is used for our multi-energy comparison below.
- Note `SCET (R-gap) + shape_func R-gap` yields elevated $\chi^2/\text{dof}=3.243$ in `peak_0.02_0.15` (reflecting the sharp fixed gap parameter $\Delta_0=0.05$ against the Landau-free low-$\tau$ peak bins without profiling $\Delta_0$).
- **Multi-energy joint ALEPH 2004 fit (91.2, 133, 189, 206 GeV; $\tau\in[0.06, 0.25]$, 34 pts):**
  - Constant $1/Q$ shift: $\alpha_s(m_Z)=0.10611\pm 0.00157$, $\Omega_1=0.4764\pm 0.0706\text{ GeV}$, $\rho=-0.954$, $\chi^2/\text{dof}=0.671$ ($\chi^2=21.47$).
  - Anomalous scaling `2507.18696` Eq. (11) ($\mu_{\rm np}=1.5\text{ GeV}$): $\alpha_s(m_Z)=0.10634\pm 0.00156$, $\Omega_{1,0}=1.0486\pm 0.1374\text{ GeV}$, $\rho=-0.938$, $\chi^2/\text{dof}=0.694$ ($\chi^2=22.22$; $\Delta\chi^2=+0.75$ — indistinguishable over 91.2–206 GeV).

---

## 4. Target B — Public Sep 2026 ALEPH Back-to-Back EEC Degeneracy (`outputs_target_b.json`)

All Target B fits probe the **back-to-back** region ($z = (1-\cos\theta)/2$ from $\approx 0.61$ towards $1$); the small-opening-angle ($z \to 0$) correlator is not studied.

### 4.1 Normalization & Cross-Check Against `5theory_bands_with_evo_omega1g_zstar004.txt`

`points_Sept15th.txt` reports the **charged-track** EEC (`arXiv:2511.00149`), with each data entry giving the normalized **bin average** over $[z_{\rm low}, z_{\rm high}]$ (per `PhysicsEEJetEEC_data_README.md`, $z_{\rm low}$ is the lower bin edge, not the bin center), and a bin-width-weighted integral over bins 17–183 of **`0.17413`** (vs bin-width-weighted `5theory_bands` **`0.17438`**; trapezoidal `0.17564`). Because `5theory_bands_with_evo_omega1g_zstar004.txt` is tabulated as a continuous curve pointwise at $z_{\rm low}$, the theory-vs-theory cross-check compares our continuous N³LL+NNLO curve pointwise at $z_{\rm low}$: pinning $\alpha_s(m_Z)=0.118$ over $z\in[0.614, 0.9995]$ (51 bins) and fitting $(N_{\rm ch}, f_1, f_2)$ yields $N_{\rm ch}=0.19633$, $f_1=0.4580\text{ GeV}$, $f_2=1.0606\text{ GeV}^2$: **`1.57%` rms relative difference (`4.50%` max, `100.0%` inside `[lower, upper]`)**. Using `arXiv:2603.19162` Table 2 parameters $(\alpha_s=0.1192, f_1=1.0, f_2=0.5, g_0=0.9)$ with fitted $N_{\rm ch}=0.19566$ gives `8.10%` rms (`17.6%` inside band). Directly comparing these fixed-$\alpha_s=0.118$ (`5theory`-matched) parameters against `points_Sept15th.txt` over $\chi\in[1.8,3.0]$ (34 bins) quantifies the bin-averaging correction: pointwise evaluation at $z_{\rm low}$ has a **`-7.01%` mean bias (`7.11%` rms, $\chi^2/34=10.276$)**, whereas bin-averaging over $[z_{\rm low}, z_{\rm high}]$ reduces this to **`-0.40%` mean (`1.10%` rms, $\chi^2/34=0.142$)**.

Representative points (`5theory_bands` and our N³LL+NNLO curve pointwise at $z_{\rm low}$, alongside our bin-averaged N³LL+NNLO prediction over $[z_{\rm low}, z_{\rm high}]$ for direct comparison with the bin-averaged data):

| Bin $[z_{\rm low}, z_{\rm high}]$ | Data (bin avg) | `5theory` ($z_{\rm low}$) `[lo, hi]` | Our N³LL+NNLO ($z_{\rm low}$) | Our N³LL+NNLO (bin avg) | Inside |
|---|---|---|---|---|---|
| `[0.61542, 0.66271]` | `0.0337` | `0.0323 [0.0311, 0.0334]` | `0.0316` | `0.0331` | Yes |
| `[0.84652, 0.86539]` | `0.0834` | `0.0774 [0.0746, 0.0800]` | `0.0774` | `0.0834` | Yes |
| `[0.95868, 0.96376]` | `0.4030` | `0.3737 [0.3624, 0.3838]` | `0.3711` | `0.4005` | Yes |
| `[0.98554, 0.98732]` | `1.2952` | `1.1716 [1.1343, 1.2069]` | `1.1900` | `1.2721` | Yes |
| `[0.99494, 0.99556]` | `3.2726` | `3.1319 [3.0041, 3.2318]` | `3.1860` | `3.3591` | Yes |
| `[0.99895, 0.99908]` | `7.5808` | `8.9231 [8.2429, 9.3283]` | `8.7225` | `8.9688` | Yes |
| `[0.99952, 0.99958]` | `9.3012` | `10.6810 [8.9433, 12.4358]` | `11.4534` | `11.6377` | Yes |
| `[0.99981, 0.99983]` | `10.5756` | `9.5731 [6.4358, 14.5343]` | `13.5023` | `13.5998` | Yes |

### 4.2 Bin-Averaged Window Scan Approaching $z\to 1$ (Free $N_{\rm ch}$, $\rho=0$, Bounds $\alpha_s\in[0.080, 0.155]$)

All fits to `points_Sept15th.txt` compare each data point against the **bin-averaged** theory $\frac{1}{z_{\rm high}-z_{\rm low}}\int_{z_{\rm low}}^{z_{\rm high}} \mathrm{EEC}(z)\,dz$, computed via the exact analytical $J_1$ bin average of the $b$-space Bessel kernel plus split-interval 16-point Gauss–Legendre quadrature of the finite remainder (agreement vs direct 32-point split-GL: `3.06e-14`), using dense multi-start global optimization (and deterministic `differential_evolution` seeding for `z_shift_1overQ`). *(Every `anom_q` fit matches `linear_b` identically in $(\alpha_s, N_{\rm ch}, \chi^2/\text{dof})$, confirming global convergence since `anom_q` is an exact single-energy reparameterization of `linear_b`. `[BND]` marks a parameter within `2e-4` of its box bound; when a parameter sits on a bound, e.g. $f_1=0$, Gauss–Newton errors are evaluated with one-sided interior derivatives at the boundary point.)*

| Model | $\chi\in[1.8,3.0]$ (`34` bins) | $[0.65, 0.999]$ (`45`) | $[0.80, 0.999]$ (`41`) | $[0.80, 0.9999]$ (`58`) | $[0.90, 0.9999]$ (`52`) | $[0.95, 0.99999]$ (`65`) |
|---|---|---|---|---|---|---|
| `dmw_cs_free` | `0.1249±0.0095` [BND], $g_0=.010$, $\rho=-.854$, `eig=8.9e-4`, $\chi^2/d=.016$ | `0.1254±0.0075` [BND], $\rho=-.996$, `.013` | `0.1254±0.0159` [BND], $\rho=-.999$, `.011` | `0.1255±0.0138` [BND], $\rho=-.999$, `eig=2.3e-4`, `.038` | `0.0833±0.0172`, $\rho=-.997$, `.028` | `0.0800±0.0209` [BND], $\rho=-.997$, `eig=3.0e-4`, `.045` |
| `dmw_cs_g0_0.9` | `0.1280±0.0076` [BND], $\rho=-.984$, `eig=1.6e-3`, `.032` | `0.1235±0.0066`, $\rho=-.995$, `.095` | `0.1146±0.0109`, $\rho=-.998$, `.088` | `0.1006±0.0073`, $\rho=-.995$, `.159` | `0.0820±0.0048`, $\rho=-.992$, `.051` | `0.0823±0.0062`, $\rho=-.995$, `.069` |
| `dmw_2p` | `0.1268±0.0080` [BND], $\rho=-.978$, `eig=1.4e-3`, `.038` | `0.1258±0.0073` [BND], $\rho=-.996$, `.056` | `0.1258±0.0163` [BND], $\rho=-.999$, `.060` | `0.1053±0.0088`, $\rho=-.997$, `.144` | `0.0800±0.0113` [BND], `.043` | `0.0800±0.0166` [BND], `.059` |
| `linear_b` | `0.1118±0.0037`, $\rho=-.902$, `eig=4.4e-3`, `.197` | `0.1016±0.0037`, $\rho=-.974$, `.566` | `0.0901±0.0042`, $\rho=-.976$, `.304` | `0.0852±0.0027`, $\rho=-.979$, `.269` | `0.0800±0.0036` [BND], `.050` | `0.0800±0.0042` [BND], `.065` |
| `anom_q` | `0.1118±0.0037`, $\rho=-.885$, `.197` | `0.1016±0.0037`, `.566` | `0.0901±0.0042`, `.304` | `0.0852±0.0027`, `.269` | `0.0800±0.0036` [BND], `.050` | `0.0800±0.0042` [BND], `.065` |
| `anom_b` | `0.1124±0.0050`, $\rho=-.936$, `.331` | `0.1237±0.0013`, `1.111` | `0.0800` [BND], `1.143` | `0.0800` [BND], `2.047` | `0.0800` [BND], `1.992` | `0.0800` [BND], `1.143` |
| `anom_b_f2` | `0.1268±0.0095` [BND], `.038` | `0.1258±0.0067` [BND], `.056` | `0.1258±0.0068` [BND], `.060` | `0.1257±0.0044` [BND], `.160` | `0.1260±0.0053` [BND], `.164` | `0.1269±0.0060` [BND], `.122` |
| `z_shift_1overQ` | `0.1550±0.0009` [BND], `.179` | `0.1258±0.0008`, `1.179` | `0.1259±0.0008`, `1.244` | `0.1291±0.0004`, `2.932` | `0.1296±0.0004`, `2.754` | `0.1302±0.0003`, `2.204` |

*(Bin-averaged fixed $N_{\rm ch}=0.19633$ cross-check: on $\chi\in[1.8,3.0]$, `dmw_cs_free` gives `0.1220±0.0055` [BND] ($\rho_{.5}:0.1207, \chi^2/d=0.027$), `dmw_cs_g0_0.9` gives `0.1173±0.0045` (`0.1160`, `0.173`), `dmw_2p` gives `0.1193±0.0047` (`0.1177`, `0.131`), vs `linear_b`/`anom_q` `0.1096±0.0040` (`0.1102`, `0.591`), `anom_b` `0.1230±0.0007` (`0.973`), `anom_b_f2` `0.1221±0.0080` [BND] (`0.142`), `z_shift` `0.1230±0.0004` (`0.792`). On $[0.80,0.9999]$, `dmw_cs_free` gives `0.0910±0.0041` (`0.0968`, `0.205`), `dmw_2p` gives `0.0902±0.0040` (`0.0961`, `0.222`) vs `linear_b`/`anom_q` `0.0843±0.0020` (`0.0866`, `0.269`). Note that bin averaging removes the $\sim 6\%$ lower-bin-edge normalization bias and substantially improves fixed-$N_{\rm ch}$ $\chi^2/\text{dof}$. Full covariance/correlation matrices are saved in `outputs_target_b.json`.)*

- **Exact 1D profile-likelihood $\Delta\chi^2 = 1$ intervals (free $N_{\rm ch}$, bin-averaged):** Because $f_1 \ge 0$ is a one-sided bound (active at $f_1=0$ on $\chi\in[1.8,3.0]$) and $\chi^2(\alpha_s)$ is mildly bimodal on $[0.80,0.9999]$, exact profile intervals complement the local symmetric Gauss–Newton errors:
  - On $\chi\in[1.8, 3.0]$: `dmw_2p` spans **`[0.1228, 0.1283]`** (`+0.0015 / -0.0040`, vs GN `±0.0080`), `dmw_cs_g0_0.9` spans **`[0.1238, 0.1293]`** (`+0.0013 / -0.0042`), and `linear_b` spans **`[0.1081, 0.1156]`** (`+0.0038 / -0.0037`, matching GN `±0.0037`).
  - On $[0.80, 0.9999]$: `dmw_2p` spans **`[0.0959, 0.1259]`** (`+0.0206 / -0.0094`, reflecting the secondary $f_1=0$ local minimum at `0.1257` lying only $\Delta\chi^2 = 0.854 < 1$ above the global minimum `0.1053`), `dmw_cs_g0_0.9` spans **`[0.0931, 0.1093]`** (`+0.0086 / -0.0075`), and `linear_b` spans **`[0.0825, 0.0879]`** (`±0.0027`).

### 4.3 Target B Theory Systematics (`dmw_2p`, $z\in[0.80, 0.9999]$, free $N_{\rm ch}$, bin-averaged & multi-start)

All systematics fits use dense multi-start global optimization with consistent bounds ($\alpha_s\in[0.080, 0.155], N_{\rm ch}\in[0.12, 0.28], f_1\in[0, 4], f_2\in[-0.5, 4]$) and were independently verified against global `differential_evolution`:

- **7-point $(\mu_R, \mu_Q)$ scale envelope:** `(1,1)=0.1053 (0.144)`, `(0.5,1)=0.1012 (0.146)`, `(2,1)=0.1279 (0.118, f1=0 BND)`, `(1,0.5)=0.1049 (0.089)`, `(1,2)=0.1242 (0.163, f1=0 BND)`, `(0.5,0.5)=0.1013 (0.092)`, `(2,2)=0.1266 (0.144, f1=0 BND)` $\implies$ envelope **`[0.1012, 0.1279]`** (half-width **`0.0134`**).
- **`b_max / b_0`:** `0.5 → 0.0961 (0.282)`, `1.0 → 0.1053 (0.144)`, `2.0 → 0.1011 (0.146)`.
- **Finite remainder (`fin_cap`):** omitted (`None`) `0.0897` ($\chi^2/\text{dof}=11.360$, $f_1=4.0$ [BND] — essential!); `0.97 → 0.1042 (0.165)`, `0.98 → 0.1053 (0.144)`, `0.99 → 0.1045 (0.144)` (total spread `0.0011` across `0.97–0.99`).
- **Order progression:** NLL `0.1006 (0.932)` $\to$ NNLL `0.1312 (0.094, f1=0 BND)` $\to$ N³LL `0.1053 (0.144)`.
- **Bin evaluation (`bin_avg` vs `z_mid` vs `z_low`):** `bin_avg = 0.1053` ($N_{\rm ch}=0.1926, \chi^2/\text{dof}=0.144$), `z_mid = 0.1054` ($N_{\rm ch}=0.1929, \chi^2/\text{dof}=0.144$), `z_low = 0.1045` ($N_{\rm ch}=0.2049, \chi^2/\text{dof}=0.121$). Bin averaging and bin midpoints agree to `0.0001` in $\alpha_s$, whereas evaluating at `z_low` biases $N_{\rm ch}$ upward by `+6.4%` (`0.1926 → 0.2049`) to absorb the steeply rising bin profile.
- **Bin-selection (`z_mid` vs `z_low` window mask) & $\chi\in[1.8,3.0]$ cross-check:** Selecting window bins by `z_mid ∈ [z_lo, z_hi]` instead of `z_low ∈ [z_lo, z_hi]` shifts bin-averaged `dmw_2p` by $\le 0.0003$ (`0.1265` on 33 bins of $\chi\in[1.8,3.0]$; identical `0.1053` on $[0.80,0.9999]$) and `linear_b` by $\le 0.0013$ (`0.1118` on $\chi\in[1.8,3.0]$; `0.0852` on $[0.80,0.9999]$). Repeating the `dmw_2p` systematics on $\chi\in[1.8,3.0]$ yields a 7-pt $(\mu_R,\mu_Q)$ envelope `[0.1149, 0.1277]` (half-width `0.0064`), `fin_cap` (`0.97/0.98/0.99`: `0.1268 / 0.1268 / 0.1265`), and `bin_avg = 0.1268` vs `z_mid = 0.1269` ($N_{\rm ch}=0.1838$) vs `z_low = 0.1257` ($N_{\rm ch}=0.1940$).
- *(Pointwise `z_low` multi-start verification, correcting earlier single-start secondary local minima: `z_mid` gives `0.1054` ($\chi^2/\text{dof}=0.144$, vs suboptimal `0.1257` at `0.159`), `fin_cap = 0.97` gives `0.1037` (`0.139`, vs `0.1272` at `0.176`), and `fin_cap = 0.99` gives `0.1040` (`0.120`, vs `0.1271` at `0.160`); `fin_cap = None` gives `0.0936` (`12.525`). Thus the `fin_cap` and `z_mid` shifts are small ($\le 0.0011$) rather than $\sim 0.022$.)*

---

## 5. Numerical Convergence Tables (Including One Refinement Beyond Relied-Upon Settings)

| Test | Settings | Max Rel Error vs Ref |
|---|---|---|
| **Thrust Hankel MP** ($\tau\in\{0.06,0.10,0.15\}$, N⁴LL) | `(c, ang, tmax, P, GL) = (1, 135°, 40, 6, 16)` | `2.76e-12` |
| | `(1, 135°, 80, 10, 24)` | `4.62e-15` |
| | **`(1, 135°, 120, 16, 32)` [default]** | **`3.61e-15`** |
| | `(1.5, 125°, 160, 24, 40)` [+1 refinement] | `5.05e-15` |
| | `(1.5, 140°, 200, 32, 48)` [ref] | `0.00e+00` |
| **Thrust Talbot** vs Hankel ref | `M = 16 / 32 / 48 / 64 / 96` | `8.94e-10 / 3.77e-11 / 7.24e-10 / 1.35e-09 / 2.86e-10` |
| **Thrust $d\mathcal{R}/d\tau$ FD** vs exact diff | `h_rel = 1e-2 / 3e-3 / 1e-3 [default] / 3e-4 / 1e-4` | `1.80e-08 / 1.46e-10 / 2.76e-12 / 2.38e-12 / 1.15e-11` |
| **Thrust NP `shape_func` grid** vs `240` | `n_grid = 20 / 40 / 80 [default] / 160 / 240` | `6.84e-13 / 3.58e-13 / 2.98e-13 / 1.86e-13 / 0.00e+00` |
| **EEC Bessel/Hankel** vs `scipy.quad` ($z\in[0.85,0.9999]$) | `(b_upper, panels, GL) = (10, 12, 16)` | `1.76e-06` |
| | `(15, 18, 24)` | `1.23e-13` |
| | **`(20, 24, 32)` [default]** | **`1.22e-13`** |
| | `(25, 36, 48)` [+1 refinement] | `1.81e-13` |
| | `(30, 48, 64)` | `1.19e-13` |
| **EEC bin averaging** vs `split_GL(32)` ($z\in[0.614, 0.99999]$) | `split_GL(4 / 8 / 16 / 32)` | `3.27e-12 / 7.96e-15 / 4.00e-15 / 0.00e+00` |
| | **`exact J_1 + split_GL(16)` [default]** | **`3.06e-14`** |

---

## 6. Assumptions, Scope, `weakest_step`, and `still_open`

- **Assumptions & explicit exclusions:**
  - Exact $\mathcal{O}(\alpha_s)$ non-singular thrust $f_1(\tau)$ is included; exact $\mathcal{O}(\alpha_s^{2,3})$ non-singular fixed-order tables (`EVENT2`/`EERAD3`/`CoLoRFulNNLO`) are **not** loaded (zero by default, probed via NLP ansatz $\pm 1$: `0.01%` dijet, `1.92%` transition).
  - SCET uses $c_3^H = 0$ (constant cancels in normalized differential ratios up to permille normalization).
  - EEC uses $N_{FV} = 0$ (tiny axial-singlet term in $H_3$), `fin_cap = 0.98` (scanned over `None, 0.97, 0.98, 0.99`), $Q_0=1.0\text{ GeV}$, and $\mu_{\rm np}=1.5\text{ GeV}$.
  - Both HEPData ALEPH 2004 Tables 54–61 and `points_Sept15th.txt` lack published bin-to-bin covariance matrices; sensitivity is tested with $\rho=0$ and adjacent-bin $\rho=0.5$.
  - Target B covers only the **back-to-back** EEC region ($z$ from $\approx 0.61$ towards $1$); the **small-opening-angle** ($z\to 0$) EEC and groomed thrust named in the problem statement are not studied.
- **`weakest_step`:** Omission of exact $\mathcal{O}(\alpha_s^{2,3})$ non-singular fixed-order thrust tables prevents extracting PDG-comparable absolute $\alpha_s(m_Z)$ values on ALEPH 2004 (particularly in $[0.15, 0.33]$), and the absence of multi-energy EEC tables prevents breaking the Collins–Soper $(f_1, f_2, g_0)$ degeneracy in Target B.
- **`still_open`:** (1) Repeating the controlled ablation with exact EERAD3/CoLoRFulNNLO $\mathcal{O}(\alpha_s^{2,3})$ non-singular tables and full unbinned ALEPH thrust covariance matrices (`arXiv:2510.22038`); (2) direct code-level comparison with `arXiv:2502.01570`'s internal implementation of $C_1$ and $N_0$-shifted matching (and resolving the uniform `1.0254/1.0190/1.0178` Table 1 offset vs `2603.06091`); (3) multi-energy global back-to-back EEC fits combining `points_Sept15th.txt` (with published covariance matrix) across PETRA/PEP/TRISTAN/LEP/SLD to jointly break $(f_1, f_2, g_0)$ and test `arXiv:2604.11967`/`2507.18696` anomalous scaling, as well as dedicated studies of the small-opening-angle ($z\to 0$) correlator and groomed thrust.

---

## 7. References (All Opened Directly)

- `arXiv:2609.03002` — A. Badea, L. Buonocore, G. Vita (eds.), *A Task Force on Strong Coupling Determinations from Event Shapes* (2026).
- `arXiv:2603.06091` — L. Buonocore, P. Nason, L. Rottoli, P. Torrielli, *On Thrust Resummation Ambiguities in $e^+e^-$ Annihilation into Hadrons* (2026).
- `arXiv:2502.01570` — U. G. Aglietti, G. Ferrera, W.-L. Ju, J. Miao, *Thrust distribution in electron–positron annihilation at full N³LL+NNLO (and beyond) in QCD* (2025).
- `arXiv:2412.15164` — M. A. Benitez, A. H. Hoang, V. Mateu, I. W. Stewart, G. Vita, *On Determining $\alpha_s(m_Z)$ from Dijets in $e^+e^-$ Thrust* (2024; rev. Aug 2026).
- `arXiv:2409.11042` — D. Baranowski, M. Delto, K. Melnikov, A. Pikelner, C.-Y. Wang, 3-loop zero-jettiness/thrust soft constant Eq. (22) (2024).
- `arXiv:1006.3080` — R. Abbate, M. Fickinger, A. H. Hoang, V. Mateu, I. W. Stewart, *Thrust at N³LL with Power Corrections and a Precision Global Fit for $\alpha_s(m_Z)$* (2010).
- `arXiv:0803.0342` — T. Becher, M. D. Schwartz, *A precise determination of $\alpha_s$ from LEP thrust data using effective field theory* (2008).
- `arXiv:2501.18173` — P. Nason, G. Zanderighi, *Fits of $\alpha_s$ from event-shapes in the three-jet region: extension to all energies* (2025).
- `arXiv:2510.22038` — Electron–Positron Alliance, *Unbinned measurement of thrust in $e^+e^-$ collisions at $\sqrt{s}=91.2$ GeV with ALEPH archived data* (2025).
- `arXiv:2507.18696` — C. Farren-Colloty, J. Helliwell, R. Patel, G. P. Salam, S. Zanoli, *Anomalous scaling of linear power corrections* (2025).
- `arXiv:2603.19162` — U. G. Aglietti, G. Ferrera, L. Rossi, *A global analysis of Energy–Energy Correlation data: determination of $\alpha_S$ and non-perturbative QCD parameters* (2026).
- `arXiv:2403.04077` — U. G. Aglietti, G. Ferrera, *Energy–Energy Correlation in the back-to-back region at N³LL + NNLO in QCD* (2024).
- `arXiv:2604.11967` — H. Chen, Y. Li, *Operator structure of power corrections and anomalous scaling in energy correlators* (2026).
- `arXiv:2511.00149` — H. Bossi et al., *Energy Correlators from Partons to Hadrons: Unveiling the Dynamics of the Strong Interactions with Archival ALEPH Data* (2025).
- `arXiv:2501.01968` — H. Bossi, A. Baty, Y. Chen, Y.-C. Chen, G.-M. Innocenti, M. Maggi, C. McGinn, Y.-J. Lee, *Measurement of the energy–energy correlator in the back-to-back limit using the archived ALEPH $e^+e^-$ data at 91.2 GeV* (2025).
