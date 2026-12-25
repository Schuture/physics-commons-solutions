# PC-014382: Testing Proton Gluon Form Factors with Near-Threshold Charmonium and Bottomonium

**Verdict proposed:** `partial` (real near-threshold `Υ(1S)` photoproduction data do not yet exist, so the empirical cross-channel test cannot be finalized; all analytic, lattice-to-data, world-`J/ψ`, model-comparison, RG-evolution, bimodality, and converged EIC `Υ(1S)` forecast components are completed and quantitatively verified).

---

## 1. Executive Summary & Exact Scope

We analyze exclusive photoproduction $\gamma p \to Vp$ near threshold for $V = J/\psi$ and $V = \Upsilon(1\mathrm{S})$ in three standard frameworks using proton gluon energy–momentum tensor (EMT) form factors $A_g(t)$, $C_g(t)=D_g(t)/4$, and $B_g(t)$ defined at a common renormalization scale $\mu_0 = 2.0\text{ GeV}$ ($\overline{\mathrm{MS}}$):

1. **Holographic QCD (Mamo–Zahed, M-Z):** spin-2 graviton/glueball exchange ([arXiv:1910.04707](https://arxiv.org/abs/1910.04707), [2103.03186](https://arxiv.org/abs/2103.03186), [2204.08857](https://arxiv.org/abs/2204.08857)).
2. **LO GPD factorization (leading conformal moment $j=1$):** ([arXiv:2103.11506](https://arxiv.org/abs/2103.11506), [2305.06992](https://arxiv.org/abs/2305.06992), [2308.13006](https://arxiv.org/abs/2308.13006)).
3. **NLO GPD factorization (leading conformal moment $j=1$, evolved $\mu_0 = 2.0 \to \mu_F$):** using the Wilson coefficients of Guo, Yuan, and Wenbin Zhao ([arXiv:2501.10532v2](https://arxiv.org/abs/2501.10532), Eqs. 8–10) and exact piecewise LO $2\times 2$ singlet EMT evolution across $m_c = 1.27\text{ GeV}$ and $m_b = 4.18\text{ GeV}$.

**Main quantitative findings (strictly scoped to the models, priors, datasets, and kinematics listed below):**

1. **Exact kinematic threshold / collinear identity & `3.62×` lever-arm jump:** Along the collinear line $\Delta_\perp = 0$ (which includes the entire threshold, where $-t_{\mathrm{th}} = M_N M_V^2/(M_N+M_V) = 4M_N^2\xi_{\mathrm{th}}^2/(1-\xi_{\mathrm{th}}^2)$), the unpolarized GPD squared amplitude reduces to a perfect square proportional to $[A_g(t) + (|t|/(4M_N^2))(D_g(t)-B_g(t))]^2$. The $D_g-B_g$ lever arm $\xi_{\mathrm{th}}^2/(1-\xi_{\mathrm{th}}^2)$ increases $3.62\times$ from $J/\psi$ ($0.6333$, $\xi_{\mathrm{th}}=0.62269$, $|t_{\mathrm{th}}|=2.2301\text{ GeV}^2$) to $\Upsilon(1\mathrm{S})$ ($2.2932$, $\xi_{\mathrm{th}}=0.83447$, $|t_{\mathrm{th}}|=8.0754\text{ GeV}^2$). For PHS22 lattice GFFs ([2107.10368](https://arxiv.org/abs/2107.10368)), $D_g/A_g$ crosses right next to the GPD zero locus $-4M_N^2/|t_{\min}|$ at $W = 10.483\text{ GeV}$ ($-0.708$ vs $-0.713$, suppressing GPD-LO $d\sigma/dt$ to $1.158\times 10^{-11}\text{ nb/GeV}^2$). Turning on PHS22 $B_g(t)$ shifts this zero to $W \approx 11.2\text{ GeV}$ and alters $d\sigma/dt$ at $(W=10.6, |t|=4.0)$ by a fractional shift of $+110.68\times$ ($d\sigma/dt$ ratio $111.68\times$) when PHS22 $A_g(0)$ is rescaled from $0.429$ to $0.414$ (at native PHS22 $A_g(0)=0.429$, the fractional shift is $+80.18\times$, ratio $81.18\times$). For comparison, HPS24 $B_g(0)=2J_g(0)-A_g(0)=0.009$ with an $m_{Bg}=1.40\text{ GeV}$ dipole mixed onto PHS22 $(A_g,C_g)$ gives $-18.1\%$, while pure HPS24 ($A_g(0)=0.501$, $m_{Ag}=m_{Bg}=1.262\text{ GeV}$, $C_g(0)=-0.6425$, $m_{Cg}=0.538\text{ GeV}$) gives $-5.49\%$.
2. **Exact $n_f$-independence of NLO $j=1$ Wilson coefficient logs & charm-vs-bottom quark interference:** In `verify_nlo_coeffs.py`, $\gamma_{gg} + b_0/2 = n_f/3 + (11 - 2n_f/3)/2 = 11/2$ identically for all $n_f$, so $d[\alpha_s(\mu_F)(C_g F_g + C_q F_q)]/d\ln\mu_F = \mathcal{O}(\alpha_s^2)$ holds with zero residual for $n_f=3,4,5$. Combined with symbolic $\beta_0$-independence of transverse `cg1t` and `cq1t` at $\mu_R=\mu_F$ and $N_c=3$ (verified in `verify_nlo_coeffs.py` when `.tmp/PC-014382/anc/hvm_electro.m` from [2105.07657](https://arxiv.org/abs/2105.07657) is present: $\partial c_{g,1}^T/\partial\beta_0 \propto 9 - N_c^2 = 0$ at $N_c=3$, and $\partial c_{q,1}^T/\partial\beta_0 = 0$), the numerical constants $-0.369$ and $-0.891$ in Eqs. (8)–(10) of `2501.10532v2` apply identically to charm and bottom. At $\mu_F=m_Q$, destructive quark–gluon interference is stronger at $J/\psi$ ($C_q/C_g = -0.2704$, $\alpha_s(1.50)=0.3412$) than at $\Upsilon(1\mathrm{S})$ ($C_q/C_g = -0.1642$, $\alpha_s(4.73)=0.2157$), and $\mu_F \in [m_Q/2, 2m_Q]$ variation (clamped at $1.0\text{ GeV}$ for charm) swings $d\sigma/dt$ by $1.0\text{–}6.74\times$ at $J/\psi$ ($W=4.3, |t|=2.0$) versus only $0.39\text{–}1.39\times$ at $\Upsilon(1\mathrm{S})$ ($W=12.0, |t|=1.5$).
3. **M-Z $\Upsilon(1\mathrm{S})$ normalization audit (factor of `468.96×`):** In [1910.04707](https://arxiv.org/abs/1910.04707), Eq. (VIII.58) gives $\mathcal{N}_V \propto (f_V/M_V)\tilde\kappa_V^{-4} \propto 1/(f_V M_V^3)$ (since $\tilde\kappa_V \propto \sqrt{f_V M_V}$), yielding $\mathcal{N}_\Upsilon^2 = 0.023893\text{ nb/GeV}^6$ (`NE2_Y_MZ_ALG`). The printed Eq. (VIII.63) text instead writes $\mathcal{N}_V = \sqrt{f_J M_J/(f_V M_V)}\,\mathcal{N}_J$, giving $\mathcal{N}_\Upsilon^2 = 11.2046$ (`NE2_Y_MZ_LIT`, $468.96\times$ larger). Comparing directly to `1910.04707` Figs. 12 and 15 confirms the authors plotted `NE2_Y_MZ_LIT` ($\sigma(E_\gamma=100\text{ GeV})\approx 15\text{–}22\text{ nb}$, vs HERA $\sim 0.14\text{ nb}$ at $E_\gamma\approx 5000\text{ GeV}$). Even with `NE2_Y_MZ_ALG`, the asymptotic $s\to\infty, t\to 0$ ratio $\mathrm{MZ}/\mathrm{GPD\text{-}LO}$ jumps from $0.2318$ ($J/\psi$, $\alpha_s=0.30$) to $28.7055$ ($\Upsilon(1\mathrm{S})$, $\alpha_s(m_b=4.73)=0.2157$), a $123.8\times$ jump of which $(0.30/0.2157)^2 = 1.935\times$ comes from the running of $\alpha_s$; at common $\alpha_s = 0.30$, the $\Upsilon$ ratio is $14.8352$ (**$64.00\times$** jump). Pure spin-2 growth drives `MZ_alg` to $0.856\text{ nb/GeV}^2$ at $W=20$ and $829.3\text{ nb/GeV}^2$ at $W=100\text{ GeV}$.
4. **Joint 202-point world $J/\psi$ test & previously unreported GPD-LO bimodality:** Combining GlueX 2023 (27 pts, HEPData), CLAS12 2026 (21 pts, Table 6), $J/\psi$-007 $e^+e^-$ (94 pts, vector-extracted), and $J/\psi$-007 $\mu^+\mu^-$ (60 pts, vector-extracted) with profiled normalization nuisances:
   - M-Z (3,3) describes all 202 pts with $\chi^2/\mathrm{ndf} = 0.8731$ ($m_A = 1.6769\pm 0.0319\text{ GeV}$, $C_g(0)=-0.3904\pm 0.0318$, $m_C=1.3455\pm 0.0845\text{ GeV}$, $r_m^g = 0.7067\pm 0.0185\text{ fm}$; mutually consistent nuisances `0.975–1.094`).
   - Direct untuned lattice tests fail for GPD models ($\chi^2/N = 3.052$ for GPD-LO/PHS22, $5.822$ for GPD-NLO/HPS24 at $\mu_F=1.50$ with median data/pred $= 4.416\times$, and $2.637$ at $\mu_F=M_{J/\psi}$ with $1.622\times$; shape-only $3.160$), whereas M-Z/PHS22 gives $1.051$.
   - Across identical PHS22 GFFs, the ratio $(d\sigma/dt)_{\mathrm{MZ}}/(d\sigma/dt)_{\mathrm{GPD\text{-}LO}}$ swings from $0.50$ to $22.33$ ($45\times$) in $J/\psi$ kinematics and from $58.73$ to $13{,}313.34$ in $\Upsilon(1\mathrm{S})$ kinematics ($W=10.6\text{–}15\text{ GeV}$).
   - **New discrete bimodality in GPD-LO (3,3) at $\xi>0.4$:** Across all $\xi>0.4$ subsets (`ee+GX23`, `ee+GX23+CL12`, `all4` with and without nuisances), a second minimum at $(m_A\approx 2.61, C_g(0)\approx -0.315, m_C\approx 2.20)$ beats the published Mode 1 $(2.10, -1.05, 0.95)$ by $\Delta\chi^2 = -0.99$ to $-7.44$ (e.g., `all4` profiled: $150.60$ vs $153.12$, barrier $\Delta\chi^2 = +20.8$ at $m_A=2.35$), while shifting $r_m^g$ from $0.910\text{ fm}$ to $0.552\text{ fm}$ ($-39\%$) and producing a negative inner core in $r^2\epsilon_g(r)$ at $r\approx 0.1\text{ fm}$ (Fig. 2). This bimodality disappears when $\xi<0.4$ $J/\psi$ data are included ($\Delta\chi^2 = +164.57$ against Mode 2 on $N=202$).
5. **EIC $\Upsilon(1\mathrm{S})$ yield reality check & converged Bayesian precision forecast:** At EIC1 ($10\times 100\text{ GeV}$, $s_{ep}=4000\text{ GeV}^2$, $L=100\text{ fb}^{-1}$, $\epsilon_{\mathrm{det}}=0.5$, $\mathcal{B}_{\ell^+\ell^-}=4.86\%$, $Q^2<1\text{ GeV}^2$, $0.01<y<0.80$, $-(t-t_{\min})\le 4.0\text{ GeV}^2$, $\sigma_{\mathrm{scale}}=5\%$, $\sigma_{\mathrm{p2p}}=3\%$), GPD-NLO (HPS24+PHS22 lattice) predicts only **0.2** events ($\xi>0.5$), **1.5** ($\xi>0.4$), **20.8** ($\xi>0.25$), **303.7** ($W\le 20\text{ GeV}$), and **1213.6** ($W\le 25\text{ GeV}$), versus **61.7 / 267.3 / 2031.9 / 18,111 / 60,053** for `MZ_alg` (a huge rate discriminant, though GPD factorization truncation degrades below $\xi\approx 0.4$; dropping $-(t-t_{\min})\le 4.0$ increases EIC1 GPD-LO $W\le 20$ slightly from $317.0$ to $320.4$ events). In fully converged reparameterized MCMC ($\hat R_{\max} \le 1.0159$, $\mathrm{ESS}_{\min} \ge 1960$ across all 20 forecast chains):
   - Adding EIC1 $\Upsilon(1\mathrm{S})$ ($W\le 20$, $100\text{ fb}^{-1}$) **crushes the GPD-LO Mode 1 vs Mode 2 degeneracy** ($\Delta\chi^2 = 50.9$ on the joint fit; Poisson $\Delta\chi^2 = 51.84$ with 5% norm error, $17.24$ shape-only; at $\xi>0.25$, $7.85$ with 5% norm).
   - If the true proton obeys HPS24+PHS22 lattice GFFs in GPD-NLO (`GNLO_AsimovLat`), $J/\psi$ alone recovers $m_A = 1.0185\pm 0.1316$, $C_g(0)=-2.474\pm 2.732$, $r_m^g = 1.427\pm 0.598\text{ fm}$; adding EIC1 $\Upsilon(1\mathrm{S})$ ($W\le 20$, $100\text{ fb}^{-1}$, 280 events) restores **$m_A = 1.2672\pm 0.0373$ ($3.5\times$ tighter)**, $C_g(0)=-0.630\pm 0.604$ ($4.5\times$ tighter), $r_m^g = 0.832\pm 0.212\text{ fm}$ ($2.8\times$ tighter), and $\sigma(A_g(0.5\text{ GeV}^2)): 0.0305\to 0.0067$ ($4.6\times$ tighter).
   - On the real-$J/\psi$-anchored GPD-NLO forecast (`GNLO_Jonly` $\to$ `+Y W<=20 100 fb^-1`), $\sigma(m_A)$ shrinks $0.0305\to 0.0254$ ($-17\%$), $\sigma(C_g(0))$ shrinks $0.2731\to 0.1971$ ($-28\%$), and $\sigma(r_m^g)$ shrinks $0.1167\to 0.0880\text{ fm}$ ($-25\%$).
   - **Sensitivity to non-universality & RG evolution:** At EIC1 $W\le 20$ ($100\text{ fb}^{-1}$), a $20\%$ ($30\%$) shift in $m_A$ between $J/\psi$ and $\Upsilon(1\mathrm{S})$ is rejected at $3.56\sigma$ ($5.44\sigma$), while a $30\%$ shift in $C_g(0)$ yields only $0.59\sigma$ ($0.96\sigma$ at $300\text{ fb}^{-1}$). Omitting LO singlet RG evolution from $\mu_0=2\text{ GeV}$ to $m_c=1.50, m_b=4.73\text{ GeV}$ raises $\chi^2$ from $0.32\to 11.39$ ($17.99$ at $300\text{ fb}^{-1}$) and shifts $m_A: 1.277\to 1.378$ (or biases floated $A_g(0): 0.414\to 0.487$).
   - **Competing theory systematics:** NRQCD $\mathcal{O}(v^2)$ amplitude shifts ($\pm 30\%$ $J/\psi$, $\pm 10\%$ $\Upsilon$) shift $m_A$ by $-4.5\%$ to $+6.7\%$, $C_g(0)$ by $-37.8\%$ to $+91.5\%$, and $r_m^g$ by $-13.6\%$ to $+23.2\%$, comparable to or larger than the EIC1 statistical gains on $C_g(0)$ and $r_m^g$.

---

## 2. Reproduction Commands (Self-Contained, 1 CPU Core, <4 GB RAM)

All scripts and the self-contained world $J/\psi$ dataset live inside `submission/PC-014382/`:

```bash
# 1. Verify NLO j=1 Wilson coefficient RG invariance (n_f = 3, 4, 5) (<1 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-014382 python3 submission/PC-014382/verify_nlo_coeffs.py

# 2. Run full analysis, benchmarks, bimodality profiles, 24 MCMC chains, convergence tables, 5 PNGs (~185 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-014382 python3 submission/PC-014382/run_analysis.py
```

Outputs: `results_summary.json`, `fig_gff_and_mass_profile.png`, `fig_breit_profiles.png`, `fig_amplitude_comparison.png`, `fig_upsilon_sensitivity.png`, `fig_bimodality_and_profile.png`. (Data builder `extract_data.py` generated `data/jpsi_world_data.json` from HEPData `ins2649988`, `2602.22128` Table 6, and vector curves in `2602.14416` `Cross-Section-Fit-MZ-joined.pdf`.)

---

## 3. Data Provenance & Published Benchmark Validation

### 3.1 World Near-Threshold $J/\psi$ Dataset (`data/jpsi_world_data.json`)

| Dataset | Points | Source & Extraction Provenance | Scale Uncertainty |
| --- | ---: | --- | ---: |
| `GlueX23` | 27 | Exact HEPData `ins2649988` JSON ([2304.03845](https://arxiv.org/abs/2304.03845), PRC 108, 025201) | 19.5% |
| `CLAS12_26` | 21 | Exact Table 6 ([2602.22128v2](https://arxiv.org/abs/2602.22128), PRC 113, 065203) | 11.20% ($\sqrt{10.39^2+4.00^2+1.20^2}$) |
| `Jpsi007_ee` | 94 | Vector-extracted from official `2602.14416` `Cross-Section-Fit-MZ-joined.pdf` (matches Nature 2023 `2207.05212` `Figure_2.pdf` 94 filled markers; 5 bottom-clipped bars recovered from upper cap) | 4.0% |
| `Jpsi007_mm` | 60 | Vector-extracted from same official `2602.14416` PDF | 4.6% |
| **Total** | **202** | **136 ($\xi>0.4$), 69 ($\xi>0.45$), 43 ($\xi>0.5$); exact-tables-only = 48 (36 at $\xi>0.4$)** | profiled nuisances |

Lattice GFF references at $\mu_0 = 2.0\text{ GeV}$: PHS22 tripole ([2107.10368v4](https://arxiv.org/abs/2107.10368) Table 4, $m_\pi=450\text{ MeV}$: $A_g(0)=0.429(39)$, $m_{Ag}=1.641(43)$, $B_g(0)=0.097(26)$, $m_{Bg}=4.0(2.5)$, $D_g(0)=-1.93(53)$, $m_{Dg}=1.07(12)$) and HPS24 dipole ([2310.08484v3](https://arxiv.org/abs/2310.08484) Table 3, $m_\pi=170\text{ MeV}$: $A_g(0)=0.501(27)$, $m_{Ag}=1.262(18)$, $A_q(0)=0.51(25)$, $m_{Aq}=1.477(44)$, $J_g(0)=0.255(13)$, $D_g(0)=-2.57(84)$, $m_{Dg}=0.538(65)$, $D_q(0)=-1.30(49)$, $m_{Dq}=0.81(14)$). All fits fix $A_g(0,\mu_0=2\text{ GeV}) = 0.414$ (CT18) and $A_q(0)=0.586$. Because `Jpsi007_ee/mm` were vector-extracted rather than read from machine-readable tables (Nature 2023 returned HTTP 503), we report exact-tables-only (`GlueX23 + CLAS12_26`) robustness fits in §5.

### 3.2 Benchmark Reproduction (No Nuisances, Matching Published Setups)

| Benchmark | Reproduced $(m_A, C_g(0), m_C)$ | Repr. $\chi^2/\mathrm{ndf}$ | Published $(m_A, C_g(0), m_C)$ | Pub. $\chi^2/\mathrm{ndf}$ |
| --- | --- | ---: | --- | ---: |
| Duran23 M-Z tripole (`ee`, $N=94$) | $(1.5868\pm0.0612, -0.4536\pm0.1232, 1.1350\pm0.2080)$ | 0.8817 | $(1.575\pm0.059, -0.45\pm0.132, 1.12\pm0.21)$ | 0.925 |
| Duran23 GPD pre-erratum (`fac4=False`) | $(2.7495\pm0.1989, -0.2042\pm0.1040, 1.3080\pm0.4865)$ | 0.8912 | $(2.71\pm0.19, -0.20\pm0.11, 1.28\pm0.50)$ | 0.924 |
| GJLY23 GPD (`ee+GX23`, $\xi>0.4$) | $(2.0886\pm0.0525, -1.1221\pm0.3325, 0.9332\pm0.1028)$ | 1.4263 | $(2.07\pm0.05, -1.2\pm0.4, 0.91\pm0.10)$ | — |
| CLAS12 GPD (`ee+GX23+CL12`, $\xi>0.4$) | $(2.0864\pm0.0489, -1.2001\pm0.3505, 0.9121\pm0.0962)$ | 1.3063 | $(2.08\pm0.06, -1.32\pm0.52, 0.88\pm0.12)$ | 1.37 |
| CLAS12 M-Z (`ee+GX23+CL12`, all) | $(1.7014\pm0.0315, -0.3842\pm0.0284, 1.3907\pm0.0869)$ | 0.9824 | $(1.70\pm0.032, -0.38\pm0.03, 1.38\pm0.09)$ | 1.05 |

Unit validations in `part_a_verification`: (i) 2-loop $\alpha_s(\mu)$ converges to $<2\times 10^{-11}$ for `rtol` $\le 10^{-11}$ ($\alpha_s(1.27)=0.3743$, $\alpha_s(1.50)=0.3412$, $\alpha_s(2.0)=0.2966$, $\alpha_s(4.18)=0.2236$, $\alpha_s(4.73)=0.2157$); (ii) LO EMT column sums $= 1.000000000000$ across $n_f=3,4,5$, evolving CT18 $A_g(0,2\text{ GeV})=0.414 \to 0.3966\ (1.50)$, $0.3841\ (1.27)$, $0.4439\ (4.18)$, $0.4462\ (4.73)$, $0.4567\ (9.46)$, with $E_{11}^{(n_f=5)}(2\to 10^8\text{ GeV})=0.59365$ (CT18 $A_g(10^8\text{ GeV})=0.49977$) approaching the exact $n_f=5$ asymptotic limit $16/(16+3n_f) = 16/31 = 0.51613$; (iii) Breit-frame Fourier transforms (using exact Eqs. 9–11 of [2310.08484](https://arxiv.org/abs/2310.08484), avoiding typographical errors in `2505.05671` Eqs. 5 and 8) pass normalization to $\le 2.2\times 10^{-16}$, analytic vs numeric $r_m^g$ to 6 digits (`0.690520 fm` for $(2,2),(2,3)$; `0.755644 fm` for $(3,3)$), and von Laue stability $|\int r^2 p_g\,dr| < 8\times 10^{-19}\text{ GeV}$.

---

## 4. Analytical Structure & Amplitude Audits

### 4.1 Exact Threshold Identity & Zero Locus at $\Delta_\perp = 0$

Using $\xi = (M_V^2 + |t|)/[2(s-M_N^2)-M_V^2-|t|]$ and $\Delta_\perp^2 = (1-\xi^2)|t| - 4\xi^2 M_N^2$:
- On $\Delta_\perp = 0$, the unpolarized GPD combination reduces identically to:
  $$|\mathcal{G}(t,\xi)|^2 = (1-\xi^2)(H+E)^2 - 2E(H+E) + \left(1+\frac{|t|}{4M_N^2}\right)E^2 = \frac{4}{\xi^4}(1-\xi^2)\left[A_g(t) + \frac{|t|}{4M_N^2}\bigl(D_g(t)-B_g(t)\bigr)\right]^2.$$
  Numerical residuals at threshold are $1.78\times 10^{-15}$ ($J/\psi$) and $5.33\times 10^{-15}$ ($\Upsilon(1\mathrm{S})$).
- The exact zero locus on $\Delta_\perp = 0$ is $D_g - B_g = -4M_N^2 A_g/|t|$ in GPD versus $D_g = -A_g/\eta^2$ in M-Z (where $\eta = M_V^2/[2(s-M_N^2)-M_V^2-|t|]$). Figure 3 compares both curves against PHS22 $D_g(t_{\min})/A_g(t_{\min})$: the GPD zero crosses at $W = 10.483\text{ GeV}$ ($|t_{\min}|=4.939\text{ GeV}^2$, $\xi=0.764$, $D_g/A_g=-0.708$ vs $-0.713$, $d\sigma/dt = 1.158\times 10^{-11}\text{ nb/GeV}^2$), while M-Z's zero stays far away ($-1.907$).

### 4.2 Exact $n_f$-Independence of NLO $j=1$ Wilson Coefficients

In [2501.10532v2](https://arxiv.org/abs/2501.10532) Eqs. (8)–(10) (with $\mu_R=\mu_F$ and numerical constants $-0.369, -0.891$):
$$C_g(\mu_F) = \frac{5}{4} + \alpha_s(\mu_F)\!\left(-0.369 - \frac{55}{16\pi}\ln\frac{m_Q^2}{\mu_F^2}\right), \qquad C_q(\mu_F) = \alpha_s(\mu_F)\!\left(-0.891 + \frac{10}{9\pi}\ln\frac{m_Q^2}{\mu_F^2}\right).$$
With $\gamma_{qq}=\gamma_{qg}=16/9$ (`gq`), $\gamma_{gq}=\gamma_{gg}=n_f/3$ (`gg`), and $b_0=11-2n_f/3$, the leading-order RG derivative of $\alpha_s(\mu_F)(C_g F_g + C_q F_q)$ requires $\frac{dC_g}{d\ln\mu_F}/\alpha_s = \frac{5}{4}(\frac{n_f}{3}+\frac{11-2n_f/3}{2})/\pi = \frac{55}{8\pi}$ and $\frac{dC_q}{d\ln\mu_F}/\alpha_s = -\frac{5}{4}\cdot\frac{16}{9}/\pi = -\frac{20}{9\pi}$ — both strictly $n_f$-independent (`verify_nlo_coeffs.py` reports residual `0.000000` for $n_f=3,4,5$). When `.tmp/PC-014382/anc/hvm_electro.m` ([2105.07657](https://arxiv.org/abs/2105.07657)) is present locally, `verify_nlo_coeffs.py` also performs a direct `sympy` check on the transverse amplitudes, giving $\partial c_{q,1}^T/\partial\beta_0|_{\mu_R=\mu_F} = 0$ and $\partial c_{g,1}^T/\partial\beta_0|_{\mu_R=\mu_F} \propto (9 - N_c^2) = 0$ at $N_c = 3$, justifying applying the same numerical constants to charm ($m_c=1.50$) and bottom ($m_b=4.73$).

### 4.3 M-Z Normalization Audit & High-$W$ Comparison

| $W$ [GeV] | $\xi(t_{\min})$ | $|t_{\min}|$ [GeV$^2$] | M-Z alg (`NE2=0.0239`) | M-Z lit (`NE2=11.20`) | GPD-LO | GPD-NLO |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10.6 | 0.719 | 3.7726 | $1.892\times10^{-4}$ | $8.872\times10^{-2}$ | $1.421\times10^{-8}$ | $7.719\times10^{-8}$ |
| 12.0 | 0.462 | 0.9556 | $7.165\times10^{-3}$ | $3.360$ | $3.819\times10^{-5}$ | $3.074\times10^{-5}$ |
| 15.0 | 0.250 | 0.2354 | $1.172\times10^{-1}$ | $54.98$ | $1.996\times10^{-3}$ | $1.849\times10^{-3}$ |
| 20.0 | 0.126 | 0.0571 | $8.559\times10^{-1}$ | $401.4$ | $2.158\times10^{-2}$ | $2.132\times10^{-2}$ |
| 25.0 | 0.077 | 0.0211 | $2.629$ | $1233$ | $7.551\times10^{-2}$ | $7.561\times10^{-2}$ |
| 50.0 | 0.018 | 0.0012 | $50.46$ | $2.366\times10^{4}$ | $1.681$ | $1.696$ |
| 100.0 | 0.004 | 0.0001 | $829.3$ | $3.889\times10^{5}$ | $28.58$ | $28.84$ |

Both M-Z and pure-$j=1$ GPD diverge as $s^2$ at large $W$ (lacking Pomeron reggeization; compare Gryniuk et al. [2005.09293](https://arxiv.org/abs/2005.09293) Fig. `dsdt_y_close_eic1.pdf`, where VMD gives $d\sigma/dt(t=0) \approx 1.4\times 10^{-3}\text{ nb/GeV}^2$ at $W=12$, $2.3\times 10^{-2}$ at $W=15$, and $9\times 10^{-2}$ at $W=20$ for $T_0=0$, up to $1.9\times 10^{-1}$ at $W=12$ for $T_0=87$). (Note: `GPD_LO` uses $\alpha_s(m_b=4.73)=0.2157$ in the table above and in §6.1, versus $\alpha_s=0.30$ for $J/\psi$ in §5.) Note the $468.96\times$ gap between Eq. (VIII.63) text and Eq. (VIII.58) algebra, and the remaining $123.8\times$ asymptotic $s\to\infty$ ratio jump from $0.2318$ ($J/\psi$, $\alpha_s=0.30$) to $28.7055$ ($\Upsilon$, $\alpha_s(4.73)=0.2157$); factoring out $(0.30/0.2157)^2 = 1.935\times$ from running $\alpha_s$, the common-$\alpha_s=0.30$ jump is **$64.00\times$** ($14.8352/0.2318$).

---

## 5. Joint World $J/\psi$ Fits, Bimodality Discovery, and Rosenbluth Check

### 5.1 World $J/\psi$ Fits (Profiled Normalization Nuisances, $A_g(0,2\text{ GeV})=0.414$)

| Fit (`model_(pA,pC)_subset`) | $N$ | $\chi^2/\mathrm{ndf}$ | $m_A$ [GeV] | $C_g(0)$ | $m_C$ [GeV] | $r_m^g$ [fm] | $r_s^g$ [fm] |
| --- | ---: | ---: | --- | --- | --- | --- | --- |
| `MZ_33_all4` | 202 | 0.8731 | $1.6769\pm0.0319$ | $-0.3904\pm0.0318$ | $1.3455\pm0.0845$ | $0.7067\pm0.0185$ | $1.0000\pm0.0331$ |
| `MZ_23_all4` | 202 | 0.9529 | $1.2243\pm0.0301$ | $-0.2217\pm0.0201$ | $1.5448\pm0.1242$ | $0.6737\pm0.0146$ | $0.8591\pm0.0239$ |
| `MZ_33_all4_free_nuis` | 202 | 0.8626 | $1.6721\pm0.0888$ | $-0.3894\pm0.1187$ | $1.3459\pm0.2070$ | $0.7073\pm0.0721$ | $0.9997\pm0.1289$ |
| `MZ_33_exact_tables` | 48 | 0.9853 | $1.7277\pm0.0479$ | $-0.3109\pm0.0468$ | $1.5311\pm0.1285$ | $0.6589\pm0.0284$ | $0.9125\pm0.0526$ |
| `GPD_LO_33_xi04_Mode1` | 136 | 1.1513 | $2.1036\pm0.0503$ | $-1.0460\pm0.2615$ | $0.9524\pm0.0905$ | $0.9104\pm0.0977$ | $1.4731\pm0.1788$ |
| `GPD_LO_33_xi04_Mode2` | 136 | 1.1324 | $2.6072\pm0.0546$ | $-0.3146\pm0.0129$ | $2.1988\pm0.0507$ | $0.5520\pm0.0068$ | $0.8414\pm0.0139$ |
| `GPD_LO_33_all4` | 202 | 1.5414 | $1.9556\pm0.0415$ | $-1.3509\pm0.2141$ | $0.8279\pm0.0514$ | $1.0243\pm0.0701$ | $1.6677\pm0.1262$ |
| `GPD_LO_23_xi04` | 136 | 1.0326 | $1.5958\pm0.0406$ | $-1.0594\pm0.3046$ | $0.9157\pm0.0963$ | $0.9288\pm0.1127$ | $1.4902\pm0.2091$ |
| `GPD_LO_33_exact_xi04` | 36 | 1.7828 | $2.5781\pm0.0962$ | $-0.2541\pm0.0223$ | $2.3859\pm0.1070$ | $0.5180\pm0.0152$ | $0.7708\pm0.0278$ |
| `GPD_NLO_23_xi04_noThErr` | 136 | 0.9539 | $1.6922\pm0.0297$ | $-0.4968\pm0.1582$ | $0.9773\pm0.1214$ | $0.6940\pm0.0773$ | $1.0576\pm0.1513$ |
| `GPD_NLO_23_exact_xi04` | 36 | 1.5784 | $1.7337\pm0.0489$ | $-0.5269\pm0.3115$ | $0.9767\pm0.1875$ | $0.7023\pm0.1713$ | $1.0811\pm0.3662$ |
| `GPD_NLO_23_xi04_muF_MJ` | 136 | 1.0165 | $1.6012\pm0.0335$ | $-0.8507\pm0.2446$ | $0.9212\pm0.0974$ | $0.8530\pm0.0955$ | $1.3484\pm0.1792$ |
| `GPD_NLO_23_xi04_muF_127` | 136 | 0.9298 | $0.6265\pm0.0150$ | $-0.0138\pm0.0025$ | $5.000$ (bound) | $1.0951\pm0.0255$ | $1.1032\pm0.0245$ |
| `GPD_NLO_23_xi04_40pctCFF` | 136 | 0.1271 | $0.5227\pm0.1335$ | $-0.0477\pm0.0260$ | $3.2345\pm1.0417$ | $1.3195\pm0.4058$ | $1.3424\pm0.3917$ |
| `GPD_NLO_33_xi04_noThErr` | 136 | 1.0419 | $0.6573\pm0.0335$ | $-0.0206\pm0.0036$ | $4.7534\pm0.7706$ | $1.2788\pm0.0656$ | $1.2891\pm0.0640$ |

Best-fit nuisances for `MZ_33_all4` are `{GlueX23: 1.0782, CLAS12_26: 1.0943, Jpsi007_ee: 0.9750, Jpsi007_mm: 1.0117}` (all within $1\sigma$ of 1.0). Exact-tables-only (`GlueX23 + CLAS12_26`) agree within $\sim 1\text{–}1.5\sigma$ on $m_A$ and $m_C$ for both `MZ_33` and `GPD_NLO_23`, confirming that the `Jpsi007` vector extraction does not drive the qualitative conclusions. Notice how `GPD_NLO` runs away to small $m_A \sim 0.5\text{–}0.66$, tiny $|C_g(0)|$, and bound-hitting $m_C \sim 3.2\text{–}5.0$ at $\mu_F=1.27$, with $40\%$ CFF error, or with $(3,3)$ multipoles!

### 5.2 Discrete Bimodality in GPD-LO (3,3) and Secondary Valley in GPD-NLO (2,3)

| Dataset | $N$ | Mode 1 $(m_A, C_g(0), m_C)$ | $\chi^2_1$ | $r_{m,1}^g$ | Mode 2 $(m_A, C_g(0), m_C)$ | $\chi^2_2$ | $r_{m,2}^g$ | $\Delta\chi^2_{2-1}$ |
| --- | ---: | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `ee+GX23` (no nuis) | 82 | $(2.089, -1.122, 0.933)$ | 112.68 | 0.938 | $(2.606, -0.318, 2.196)$ | 105.24 | 0.554 | **$-7.44$** |
| `ee+GX23+CL12` (no nuis) | 98 | $(2.086, -1.202, 0.912)$ | 124.10 | 0.965 | $(2.620, -0.320, 2.197)$ | 121.86 | 0.554 | **$-2.24$** |
| `ee+GX23+CL12` (nuis) | 98 | $(2.083, -1.122, 0.928)$ | 122.48 | 0.938 | $(2.538, -0.308, 2.179)$ | 116.65 | 0.554 | **$-5.82$** |
| `all4` $\xi>0.4$ (no nuis) | 136 | $(2.100, -1.095, 0.941)$ | 155.23 | 0.928 | $(2.644, -0.321, 2.204)$ | 154.24 | 0.553 | **$-0.99$** |
| `all4` $\xi>0.4$ (nuis) | 136 | $(2.104, -1.046, 0.952)$ | 153.12 | 0.910 | $(2.607, -0.315, 2.199)$ | 150.60 | 0.552 | **$-2.52$** |
| `all4` no $\xi$ cut (nuis) | 202 | $(1.956, -1.351, 0.828)$ | 306.74 | 1.024 | $(2.694, -0.411, 2.008)$ | 471.31 | 0.600 | **$+164.57$** |

In the 1D profile-$\chi^2(m_A)$ curve (Fig. 5), the two GPD-LO modes on $\xi>0.4$ ($N=136$) are separated by a barrier of $\chi^2 = 171.41$ ($\Delta\chi^2 \approx +20.8$) at $m_A=2.35\text{ GeV}$. A soft-$m_C$/large-$|C_g(0)|$ $D_g(t)$ mimics a hard-$m_C$/small-$|C_g(0)|$ $D_g(t)$ inside the narrow $J/\psi$ $|t|$ window while shifting $r_m^g$ by $39\%$ and driving $r^2\epsilon_g(r)$ negative at $r\approx 0.1\text{ fm}$ (Fig. 2). GPD-NLO (2,3) also shows a secondary valley at $m_A=0.55\text{ GeV}$ ($\chi^2 = 153.70$ vs $127.04$ at $1.68$) and a shoulder at $m_A=2.00$ ($\Delta\chi^2 = +22.7$ at $\mu_F=1.50$; $+17.4$ at $\mu_F=M_{J/\psi}$).

### 5.3 Rosenbluth Energy-Independence Check (`J/ψ`, 202 pts)

Following Pentchev & Chudakov ([2404.18776v3](https://arxiv.org/abs/2404.18776), PRD 112, 052009), linear fits of the reduced cross section against $\xi^2$ (GPD) and $\eta^2$ (M-Z) in overlapping $|t|$ bins show significant negative slopes at small $|t|$ ($|t|\in[0.5,0.9]$, $n=58$: GPD $\chi^2/\mathrm{ndf}$ drops $1.733\to 1.002$, slope $-0.1248\pm 0.0191$; M-Z drops $2.903\to 1.161$, slope $-1.6273\pm 0.1623$) and $|t|\in[1.8,2.5]$ ($n=19$: GPD $0.879\to 0.471$, $-0.0212\pm 0.0076$; M-Z $1.661\to 0.588$, $-0.1194\pm 0.0268$), qualitatively consistent with negative $C_g(t)$.

---

## 6. EIC $\Upsilon(1\mathrm{S})$ Forecast, Convergence Tables, and Systematics

### 6.1 Predicted EIC $\Upsilon(1\mathrm{S})$ Event Yields ($L=100\text{ fb}^{-1}$, $\epsilon_{\mathrm{det}}=0.5$, $\mathcal{B}_{\ell^+\ell^-}=4.86\%$, $-(t-t_{\min})\le 4.0\text{ GeV}^2$)

Pseudodata assumptions in `generate_eic_upsilon`: EPA flux with $Q^2<1\text{ GeV}^2$, $0.01<y<0.80$, $-(t-t_{\min})\le 4.0\text{ GeV}^2$ (`dt_max=4.0`), $6$ uniform $t$-bins per $W$-bin, $\sigma_{\mathrm{scale}}=0.05$ (`0.30` for M-Z), point-to-point systematic $\sigma_{\mathrm{p2p}}=0.03$, and `GPD_LO` evaluated at $\alpha_s(m_b=4.73)=0.2157$. Removing `dt_max=4.0` raises EIC1 `GPD_LO` $W\le 20$ slightly from $317.0$ to $320.4$ events.

| Collider & Cut | $\xi$ range | $|t|$ range [GeV$^2$] | GPD-NLO (Lat.) | GPD-LO (Lat.) | M-Z alg (Lat.) |
| --- | --- | --- | ---: | ---: | ---: |
| EIC1 ($10\times100$), $\xi>0.5$ | $[0.503, 0.810]$ | $[1.507, 8.384]$ | **0.2** | **0.2** | **61.7** |
| EIC1 ($10\times100$), $\xi>0.4$ | $[0.401, 0.797]$ | $[0.999, 8.045]$ | **1.5** | **1.5** | **267.3** |
| EIC1 ($10\times100$), $\xi>0.25$ | $[0.288, 0.737]$ | $[0.648, 6.864]$ | **20.8** | **21.8** | **2031.9** |
| EIC1 ($10\times100$), $W\le 20$ | $[0.148, 0.737]$ | $[0.411, 6.864]$ | **303.7** | **317.0** | **18,111.0** |
| EIC1 ($10\times100$), $W\le 25$ | $[0.087, 0.737]$ | $[0.360, 6.864]$ | **1213.6** | **1259.7** | **60,053.2** |
| EIC2 ($18\times275$), $\xi>0.25$ | $[0.272, 0.285]$ | $[0.612, 3.945]$ | **14.8** | **15.6** | **1205.3** |
| EIC2 ($18\times275$), $W\le 20$ | $[0.148, 0.285]$ | $[0.411, 3.945]$ | **368.7** | **385.0** | **21,298.4** |
| EIC2 ($18\times275$), $W\le 25$ | $[0.087, 0.285]$ | $[0.360, 3.945]$ | **1562.8** | **1621.9** | **76,304.7** |

Efficiency scaling at EIC1 ($\epsilon_{\mathrm{det}}=0.2/0.5/0.8$): `GPD_NLO` gives $8.3 / 20.8 / 33.3$ ($\xi>0.25$) and $121.5 / 303.7 / 485.9$ ($W\le 20$). *Caveat:* the higher-moment truncation of leading-$j=1$ GPD amplitudes is controlled at $\xi \gtrsim 0.4$, whereas usable EIC1 statistics require extending down to $W\le 20$ ($\xi\ge 0.148$).

**Exact Poisson rate discrimination (`100 fb^-1`, EIC1):**
- GPD-LO Mode 1 vs Mode 2 ($N_1/N_2 = 4.4/5.0$ at $\xi>0.4$, $43.4/62.6$ at $\xi>0.25$, $523.9/797.4$ at $W\le 20$): $\Delta\chi^2 = 1.23$ / $7.85$ / **$51.84$** (5% norm prior), or $1.15$ / $2.08$ / **$17.24$** (shape-only).
- GPD-NLO (Lat.) true vs `MZ_alg`: shape-only $\Delta\chi^2 = 0.13$ ($\xi>0.4$), $1.24$ ($\xi>0.25$), **$14.44$** ($W\le 20$, $3.8\sigma$). With a Gaussian 30% norm nuisance $\nu_Y\sim\mathcal{N}(1,0.30^2)$, the prior penalty saturates at $(1/0.30)^2 = 11.11$ as $\nu_Y\to 0$ (giving $\Delta\chi^2 = 11.63, 12.12, 25.18$); a log-normal prior would yield a much stronger rejection.

### 6.2 Converged Reparameterized MCMC Forecasts

Sampling in $u = (m_A, \ln(-C_g(0)), \ln m_C)$ with the exact Jacobian $\ln|C_g(0)| + \ln m_C$ (preserving a uniform prior in physical $(m_A, C_g(0), m_C)$) using 32 Goodman–Weare walkers for 8000 steps (35% burn-in, 166,400 draws) achieves $\hat R_{\max} \in [1.0074, 1.0159]$ and $\mathrm{ESS}_{\min} \in [1960, 3805]$ across every forecast chain:

| Chain | $n_\Upsilon$ ($N_\Upsilon$) | $\hat R_{\max}$ | $\mathrm{ESS}_{\min}$ | $m_A$ [GeV] | $C_g(0)$ | $m_C$ [GeV] | $r_m^g$ [fm] | $A_g(0.5)$ |
| --- | ---: | ---: | ---: | --- | --- | --- | --- | --- |
| `MZ_Jonly` | 0 (0) | 1.0091 | 3723 | $1.6736\pm0.0322$ | $-0.3927\pm0.0335$ | $1.3371\pm0.0866$ | $0.7081\pm0.0193$ | $0.2529\pm0.0044$ |
| `MZ_J+Y_100fb_xi04_shape` | 9 (120) | 1.0087 | 3709 | $1.6728\pm0.0308$ | $-0.3929\pm0.0332$ | $1.3350\pm0.0831$ | $0.7085\pm0.0187$ | — |
| `MZ_J+Y_100fb_W20_shape` | 30 (18403) | 1.0079 | 3792 | $1.6693\pm0.0125$ | $-0.3911\pm0.0282$ | $1.3374\pm0.0502$ | $0.7086\pm0.0142$ | — |
| `GLO_Jonly_Mode1` | 0 (0) | 1.0107 | 2911 | $2.0928\pm0.0515$ | $-1.1336\pm0.3365$ | $0.9244\pm0.0966$ | $0.9415\pm0.1153$ | $0.2993\pm0.0045$ |
| `GLO_Jonly_Mode2` | 0 (0) | 1.0095 | 3704 | $2.6060\pm0.0549$ | $-0.3145\pm0.0131$ | $2.1970\pm0.0515$ | $0.5521\pm0.0069$ | $0.3345\pm0.0029$ |
| `GLO_J+Y_100fb_W20_M1` | 13 (499) | 1.0093 | 3283 | $2.1011\pm0.0364$ | $-1.1058\pm0.2636$ | $0.9342\pm0.0779$ | $0.9313\pm0.0913$ | $0.3001\pm0.0032$ |
| `GLO_J+Y_300fb_W20_M1` | 18 (1545) | 1.0096 | 3732 | $2.1059\pm0.0303$ | $-1.1010\pm0.2452$ | $0.9373\pm0.0722$ | $0.9296\pm0.0849$ | — |
| `GNLO_Jonly_3p` | 0 (0) | 1.0136 | 2378 | $1.6827\pm0.0305$ | $-0.5771\pm0.2731$ | $0.9239\pm0.1369$ | $0.7312\pm0.1167$ | $0.2991\pm0.0033$ |
| `GNLO_J+Y_100fb_W20_3p` | 15 (602) | 1.0092 | 2862 | $1.6891\pm0.0254$ | $-0.5415\pm0.1971$ | $0.9470\pm0.1163$ | $0.7146\pm0.0880$ | $0.2997\pm0.0027$ |
| `GNLO_AsimovLat_Jonly` | 0 (0) | 1.0159 | 1960 | $1.0185\pm0.1316$ | $-2.4740\pm2.7317$ | $0.5082\pm0.2058$ | $1.4273\pm0.5984$ | $0.1885\pm0.0305$ |
| `GNLO_AsimovLat_J+Y_100fb_W20` | 8 (280) | 1.0103 | 2981 | $1.2672\pm0.0373$ | $-0.6298\pm0.6044$ | $0.9759\pm0.2507$ | $0.8315\pm0.2115$ | $0.2407\pm0.0067$ |

(Full table with `xi>0.25`, `1000 fb^-1 xi>0.4`, `shape`, `EIC2`, `A_g(0.1..4.0)`, and $r^2\epsilon_g(0.3,0.6,1.0\text{ fm})$ is in `results_summary.json`.) Note that on `GLO_J+Y_100fb_W20_M1`, `Mode 2` is excluded by $\Delta\chi^2 = 204.22 - 153.28 = +50.94$ even with unrestricted $m_A\in[0.3,5.0]$.

### 6.3 Convergence Tables (Including One Extra Size Beyond Relied-On)

**MCMC chain length (`GLO_J+Y_100fb_W20_M1`, relied on `8000`, extra `16000`):**

| `n_steps` | `n_samples` | $\hat R_{\max}$ | $\mathrm{ESS}_{\min}$ | $m_A$ | $\sigma(m_A)$ | $C_g(0)$ | $\sigma(C_g(0))$ | $\sigma(r_m^g)$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2000 | 41,600 | 1.0414 | 871 | 2.1022 | 0.0370 | $-1.0934$ | 0.2668 | 0.0925 |
| 4000 | 83,200 | 1.0209 | 1528 | 2.1015 | 0.0369 | $-1.0993$ | 0.2647 | 0.0917 |
| **8000** | 166,400 | **1.0080** | **3595** | **2.1018** | **0.0369** | **$-1.1013$** | **0.2639** | **0.0915** |
| 16000 | 332,800 | 1.0036 | 6799 | 2.1014 | 0.0370 | $-1.1015$ | 0.2607 | 0.0904 |

**Gauss–Legendre quadrature (`n_quad`, relied on `80`, extra `160`):** Both `GLO_W20` ($N=498.8016$, $\sum y = 0.02723791$, 13 bins) and `MZ_xi04` ($N=119.9724$, $\sum y = 0.03796442$, 9 bins) are invariant to all 8 printed digits across `n_quad = 20, 40, 80, 160`.

**Binning sensitivity (`GLO_W20`, `min_events=5`):** `(NW, Nt) = (4,4)` (10 bins, $N=510.31$, $\mathrm{Tr}\,F = 967.2$, $\lambda_{\min}=0.305$), `(6,6)` (18, 503.24, 903.3, 0.674), **`(10,6)`** (22, 476.94, 771.1, 0.621), `(14,8)` (28, 429.34, 567.3, 0.727), `(20,10)` (32, 362.38, 373.8, 0.596). The drop in $\mathrm{Tr}\,F$ and $N$ at fine binning is solely from the `min_events=5` Gaussian-bin threshold cutting low-rate bins; the constraining eigenvalue $\lambda_{\min}$ stabilizes around $0.60\text{–}0.73$.

### 6.4 Systematics, Extrapolation to $t=0$, and Cross-Model Misspecification

- **Functional-form extrapolation to $t=0$ ($J/\psi$-only):** `MZ` across $(2,2),(2,3),(3,3)$ gives $-d(A_g/A_g(0))/dt|_{t=0} \in [1.0669, 1.3343]\text{ GeV}^{-2}$ and $r_m^g \in [0.6737, 0.7067]\text{ fm}$, whereas `GPD_LO` gives $[0.4413, 0.7854]\text{ GeV}^{-2}$ and $r_m^g \in [0.5520, 1.6563]\text{ fm}$ (with $(2,2)$ collapsing to $C_g(0)=-3.999, m_C=0.435, r_m^g=1.6563\text{ fm}$).
- **Cross-model misspecification ($W\le 20$, $100\text{ fb}^{-1}$):** Injecting `MZ` ($N_Y=18{,}083$) and fitting with `GPD_LO` yields $\chi^2 = 4052.7$ ($\mathrm{ndf}=167$; shape-only $275.14$, $\chi^2/\mathrm{ndf}=1.648$). Injecting `GPD_NLO` ($N_Y=280$) and fitting with `MZ` shifts $(m_A, C_g(0), m_C)$ from $(1.262, -0.483, 1.070)$ to $(1.503, -0.635, 1.480)$; the reported $\chi^2=11.97$ reflects the Gaussian nuisance prior saturating at $(1/0.30)^2=11.11$ as $\nu_Y\approx 1/36\to 0$ (shape-only $\chi^2=1.51$).
- **RG evolution bias ($W\le 20$):** Fitting evolved `GPD_NLO` truth without LO RG evolution yields $\chi^2 = 11.39$ at $100\text{ fb}^{-1}$ ($0.32$ with RG; $17.99$ vs $0.69$ at $300\text{ fb}^{-1}$), biases $m_A: 1.2773\to 1.3778$, $m_C: 1.1728\to 1.3663$, and—when $A_g(0)$ is floated—biases $A_g(0): 0.414\to 0.4872$ ($+17.7\%$) and $r_m^g: 0.7273\to 0.8236\text{ fm}$.
- **Non-universality sensitivity (`GPD_NLO`, EIC1 $W\le 20$, $100\text{ fb}^{-1}$):** $\Delta m_A/m_A = 5/10/15/20/30\%$ is rejected at $1.04/1.80/2.65/3.56/5.44\sigma$ ($1.17/1.97/2.96/4.05/6.22\sigma$ at $300\text{ fb}^{-1}$; $0.41/1.00/1.41/1.80/2.85\sigma$ on $\xi>0.25$ at $100\text{ fb}^{-1}$). By contrast, $\Delta C_g(0)/C_g(0) = 30\%$ gives only $0.59\sigma$ ($0.96\sigma$ at $300\text{ fb}^{-1}$).
- **NRQCD $\mathcal{O}(v^2)$ amplitude uncertainty ($\pm 30\%$ $J/\psi$, $\pm 10\%$ $\Upsilon$, $W\le 20$):** shifts fitted $m_A$ by $-4.5\%$ to $+6.7\%$, $C_g(0)$ by $-37.8\%$ to $+91.5\%$, and $r_m^g$ by $-13.6\%$ to $+23.2\%$ ($\chi^2$ up to $5.87$).
- **Perturbative $\mu_F$ scale variation ($[m_Q/2, 2m_Q]$, clamped at $1.0\text{ GeV}$):** ratios to $\mu_F=m_Q$ are `{1.0: 6.743, 1.27: 1.477, 1.5: 1.0, 2.0: 2.291, 3.0: 5.251}` at $J/\psi$ ($W=4.3,|t|=2.0$) vs `{2.37: 0.393, 4.18: 0.910, 4.73: 1.0, 6.5: 1.203, 9.46: 1.386}` at $\Upsilon(1\mathrm{S})$ ($W=12.0,|t|=1.5$).

---

## 7. Honest Limitations & What Remains Open

1. **No real near-threshold $\Upsilon(1\mathrm{S})$ data exist yet** (expected from EIC / EicC), so all $\Upsilon(1\mathrm{S})$ tests are pseudodata forecasts.
2. **Higher-moment truncation & large-$\xi$ expansion:** Leading $j=1$ GPD amplitudes drop $\xi$-dependent higher conformal moments; $\xi>0.4$ yields only $\sim 1.5$ EIC1 $\Upsilon(1\mathrm{S})$ events at $100\text{ fb}^{-1}$, forcing usable forecasts down to $W\le 20$ ($\xi\ge 0.148$) where higher moments matter.
3. **Unmodeled / fixed GFFs & theory uncertainties:** All baseline fits fix $B_g = \bar C_g = 0$ and (in NLO) fix quark GFFs to HPS24 Table 3 single-ensemble dipole fits; we show PHS22 $B_g$ shifts the $\Upsilon$ forward dip by $0.7\text{ GeV}$ ($111\times$ at $(10.6, 4.0)$). Full NNLO Wilson coefficients, finite-charm-mass/higher-twist terms, and Pomeron reggeization above $W\sim 15\text{–}20\text{ GeV}$ are omitted.
4. **Data provenance caveat:** `Jpsi007_ee` and `Jpsi007_mm` were vector-extracted from `2602.14416` PDF graphics; exact-table robustness fits (`GlueX23 + CLAS12_26`, 48 pts) confirm qualitative consistency.
5. **Prior choice in rate tests:** The Gaussian 30% $\nu_Y$ nuisance caps at $\Delta\chi^2=11.11$ as $\nu_Y\to 0$; shape-only $\Delta\chi^2$ and exact Poisson deviances are reported alongside it.

---

## 8. Literature Opened & Cited

- B. Duran et al. ($J/\psi$-007), *Nature* **615**, 813 (2023), [arXiv:2207.05212](https://arxiv.org/abs/2207.05212)
- S. Adhikari et al. (GlueX), *Phys. Rev. C* **108**, 025201 (2023), [arXiv:2304.03845](https://arxiv.org/abs/2304.03845); HEPData `ins2649988`
- Z.-E. Meziani, [arXiv:2505.05671](https://arxiv.org/abs/2505.05671) (2025)
- S. Joosten et al. ($J/\psi$-007 $\mu^+\mu^-$), [arXiv:2602.14416v2](https://arxiv.org/abs/2602.14416) (2026)
- P. Chatagnon et al. (CLAS12), *Phys. Rev. C* **113**, 065203 (2026), [arXiv:2602.22128v2](https://arxiv.org/abs/2602.22128)
- L. Pentchev & E. Chudakov, *Phys. Rev. D* **112**, 052009 (2025), [arXiv:2404.18776v3](https://arxiv.org/abs/2404.18776)
- K. A. Mamo & I. Zahed, *Phys. Rev. D* **101**, 086003 (2020), [arXiv:1910.04707](https://arxiv.org/abs/1910.04707); **103**, 094010 (2021), [2103.03186](https://arxiv.org/abs/2103.03186); **106**, 086004 (2022), [2204.08857](https://arxiv.org/abs/2204.08857)
- O. Gryniuk, S. Joosten, Z.-E. Meziani, M. Vanderhaeghen, *Phys. Rev. D* **102**, 014016 (2020), [arXiv:2005.09293](https://arxiv.org/abs/2005.09293)
- Y. Guo, X. Ji, Y. Liu, *Phys. Rev. D* **103**, 096010 (2021), [arXiv:2103.11506](https://arxiv.org/abs/2103.11506); Y. Guo, X. Ji, Y. Liu, J. Yang, **108**, 034003 (2023), [2305.06992](https://arxiv.org/abs/2305.06992); Y. Guo, X. Ji, F. Yuan, **109**, 014014 (2024), [2308.13006](https://arxiv.org/abs/2308.13006)
- Y. Guo, F. Yuan, W. Zhao, *Phys. Rev. Lett.* **135**, 111902 (2025), [arXiv:2501.10532v2](https://arxiv.org/abs/2501.10532)
- C. A. Flett, J. A. Gracey, S. P. Jones, T. Teubner, *JHEP* **08**, 150 (2021), [arXiv:2105.07657](https://arxiv.org/abs/2105.07657) (`anc/hvm_electro.m`)
- D. A. Pefkou, D. C. Hackett, P. E. Shanahan, *Phys. Rev. D* **105**, 054509 (2022), [arXiv:2107.10368v4](https://arxiv.org/abs/2107.10368)
- D. C. Hackett, D. A. Pefkou, P. E. Shanahan, *Phys. Rev. Lett.* **132**, 251904 (2024), [arXiv:2310.08484v3](https://arxiv.org/abs/2310.08484)
- C. Tan & Z. Lu, [arXiv:2601.09312v2](https://arxiv.org/abs/2601.09312) (2026); [arXiv:2610.38505](https://arxiv.org/abs/2610.38505) (2026)
- X.-Y. Wang & Y.-S. Chen, [arXiv:2612.18499](https://arxiv.org/abs/2612.18499) (Dec 11, 2026)
- ePIC Collaboration, *The ePIC Early Science Program at the Electron-Ion Collider*, [arXiv:2608.05377v2](https://arxiv.org/abs/2608.05377) (Dec 2026)
