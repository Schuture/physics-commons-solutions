# PC-005746 (`partial`): 13 TeV LHC Run-2 Coupling–Mass Limits Across Lifetimes for the RPV-MSSM $\lambda'_{211}$ $(\tilde\nu_\mu, \tilde\mu_L)$ Doublet

> **Scope statement (`partial`, not full problem):** This study covers **one** benchmark operator and simplified spectrum not covered across lifetimes by ATLAS `arXiv:2603.15007v2` or by the prompt-only *ABC of RPV III* (`arXiv:2608.21033v1`): a mass-degenerate $SU(2)_L$ slepton doublet $(\tilde\nu_\mu, \tilde\mu_L)$ with $m_{\tilde\chi_1^0} > m_{\tilde\ell_L}$ and a single nonzero trilinear coupling $\lambda'_{211}$ in the mass-eigenstate down-quark basis. It combines **published 13 TeV LHC Run-2 95% CL cross-section upper limits** (extracted from open arXiv PDF vector paths and printed tables, **not** event-level `MG5/Pythia8/Delphes/RECAST` detector simulation) with exact LO partonic cross sections (using LHAPDF6 grids + calibrated NLO/NLL $K$-factors), exact 2-body widths (+ 1-loop QCD correction), Lorentz-boost survival convolution, and low-energy indirect bounds. It does **not** cover `LLĒ`, `ŪD̄D̄`, bilinear `κ_i L_i H_u`, squark/gluino/electroweakino spectra, or multi-body cascades.

---

## 1. Benchmark Definition & Exact Analytic Formulas

### 1.1 Superpotential, basis, and 2-body decays
In the mass-eigenstate down-quark basis ($d_1 = d$, $u_1 = \sum_k V_{k1}^* u_k$):
$$W \supset \lambda'_{211} L_2 Q_1 D_1^c \;\supset\; \lambda'_{211}\left(\tilde\nu_\mu\, \bar d_R d_L - \tilde\mu_L^- \sum_{k=u,c,t} V_{k1}^* \,\bar d_R u_{kL}\right) + \text{h.c.}$$
With $m_{\tilde\nu_\mu} = m_{\tilde\mu_L} \equiv m$ and $m_{\tilde\chi_1^0} > m$ (and neglecting $u,d,c$ masses and $|V_{td}|^2 \approx 7.4\times 10^{-5}$), both doublet states decay 100% via 2-body RPV modes at **all** nonzero values of $\lambda'_{211}$:
- $\tilde\nu_\mu \to d\bar d$ ($\mathcal{B} = 1$),
- $\tilde\mu_L^- \to d\bar u$ ($|V_{ud}|^2 = 0.9482$) and $d\bar c$ ($|V_{cd}|^2 = 0.0488$, using PDG inputs $V_{ud}=0.97373, V_{cd}=0.221$; $\mathcal{B}(d\bar q_u) = 1$ in the unitary 3-generation limit with $|V_{td}|^2 \approx 7.4\times 10^{-5}$, and sum of the two squared inputs $= 0.9970$), and charge conjugates.

For a color-singlet scalar decaying to massless $q\bar q$, the tree-level width and the 1-loop QCD-corrected width in terms of the $\overline{\mathrm{MS}}$ running coupling $\lambda'_{211}(\mu = m)$ (identical to $H \to q\bar q$ QCD correction) are:
$$\Gamma(m, \lambda'_{211}) = \frac{N_c |\lambda'_{211}(\mu=m)|^2}{16\pi} m \left[1 + \frac{17}{3}\frac{\alpha_s(m)}{\pi}\right], \qquad N_c = 3, \qquad c\tau_0 = \frac{\hbar c}{\Gamma},$$
with $\hbar c = 1.973269804\times 10^{-13}\text{ GeV}\cdot\text{mm}$. At $m = 1000\text{ GeV}$, $\alpha_s(1000\text{ GeV}) = 0.08776$ (`NNPDF31_lo_as_0118`; `0.08685` in `NNPDF31_nlo_as_0118` vs `0.08684` 2-loop RK4), giving a QCD factor of $1.1583$:
- $\lambda'_{211} = 0.1$: $\Gamma_0 = 0.5968\text{ GeV}$, $\Gamma_1 = 0.6913\text{ GeV}$, $c\tau_0 = 2.854\times 10^{-13}\text{ mm}$ (prompt).
- $\lambda'_{211} = 10^{-8}$: $c\tau_0 = 28.54\text{ mm}$ (peak CMS displaced-dijet sensitivity).

### 1.2 Single-resonant production & isotropic dijet acceptance ($\sqrt{s} = 13\text{ TeV}$)
SymPy-verified matrix elements ($\overline{|\mathcal{M}|^2} = \frac{|\lambda'|^2 \hat s}{12}$, $\hat\sigma = \frac{\pi|\lambda'|^2}{12 m^2}\delta(\hat s/m^2 - 1)$) give:
$$\sigma(pp \to \tilde\nu_\mu + \tilde\nu_\mu^*) = \frac{\pi |\lambda'_{211}|^2}{3 s} \int_{-y_{\max}}^{y_{\max}}\! dy\, d(x_1,\mu_F)\bar d(x_2,\mu_F),$$
$$\sigma(pp \to \tilde\mu_L^+) = \frac{\pi |\lambda'_{211}|^2}{12 s} \int_{-y_{\max}}^{y_{\max}}\! dy \sum_{q=u,c} |V_{qd}|^2 \bigl[q(x_1)\bar d(x_2) + \bar d(x_1) q(x_2)\bigr],$$
and analogously for $\tilde\mu_L^-$ with $q \leftrightarrow \bar q$. Here $x_{1,2} = \frac{m}{\sqrt{s}} e^{\pm y}$, $y_{\max} = \ln(\sqrt{s}/m)$, and $\mu_F = m$ (varied $[m/2, 2m]$). For a spin-0 resonance, the decay is strictly isotropic in its rest frame ($\tanh y^* = \cos\theta^* \sim U[-1,1]$), yielding exact rapidity-dependent acceptance under $|y^*| < y^*_{\rm cut}$ and $|\eta_{1,2}| < \eta_{\max}$:
$$A(y) = \max\!\bigl(0,\;\tanh[\min(y^*_{\rm cut},\, \eta_{\max} - |y|)]\bigr).$$
For CMS `1911.03947` ($|\Delta\eta|<1.1 \implies y^*_{\rm cut}=0.55$, $|\eta|<2.5$), this gives $A(1000\text{ GeV}) = 0.4991$, matching the collaboration's quoted $A \approx 0.5$. At $m=1000\text{ GeV}, \lambda'_{211}=0.1$ (LO, `NNPDF31_lo_as_0118`): $\sigma(\tilde\nu_\mu+\tilde\nu_\mu^*) = 0.6380\text{ pb}$, $\sigma(\tilde\mu_L^+) = 0.5909\text{ pb}$, $\sigma(\tilde\mu_L^-) = 0.2601\text{ pb}$, total $= 1.4890\text{ pb}$ ($\sigma\cdot A = 0.7432\text{ pb}$). Nominal NLO $K$-factor $K_{\rm res} = 1.30$ (band $[1.20, 1.45]$) follows Choudhury, Majhi, and Ravindran (`hep-ph/0207247`, LHC $K = 1.2\text{–}1.45$ for $m < 2\text{ TeV}$); pure LO ($K=1$) is also reported.

### 1.3 Drell–Yan pair production (SymPy-verified)
With $\alpha_{\rm em}(M_Z)=1/127.95$, $s_W^2=0.23121$, $M_Z=91.1876\text{ GeV}$, $\Gamma_Z=2.4952\text{ GeV}$, $M_W=80.377\text{ GeV}$, $\Gamma_W=2.085\text{ GeV}$, and $\beta=\sqrt{1-4m^2/\hat s}$:
$$\hat\sigma(q\bar q \to \gamma^*/Z^* \to \tilde\ell\tilde\ell^*) = \frac{\pi\alpha_{\rm em}^2}{9\hat s}\beta^3 \left[ Q_q^2 Q_{\tilde\ell}^2 + Q_q Q_{\tilde\ell}(g_{Lq}+g_{Rq})g_{\tilde\ell}\frac{\hat s(\hat s-M_Z^2)}{s_W^2 c_W^2 D_Z} + \frac{g_{Lq}^2+g_{Rq}^2}{2} g_{\tilde\ell}^2 \frac{\hat s^2}{s_W^4 c_W^4 D_Z}\right],$$
$$\hat\sigma(u_i \bar d_j \to W^{+*} \to \tilde\mu_L^+\tilde\nu_\mu) = \frac{\pi\alpha_{\rm em}^2}{72\hat s s_W^4}\beta^3 |V_{ij}|^2 \frac{\hat s^2}{(\hat s-M_W^2)^2 + M_W^2\Gamma_W^2},$$
where $D_Z = (\hat s - M_Z^2)^2 + M_Z^2\Gamma_Z^2$, $g_{Lq}=I_3^q-Q_qs_W^2$, $g_{Rq}=-Q_qs_W^2$, $g_{\tilde\ell}=I_3^{\tilde\ell}-Q_{\tilde\ell}s_W^2$, and the charged-current sum covers $(u,d), (u,s), (c,d), (c,s), (c,b)$ ($|V_{ud}|=0.97373, |V_{us}|=0.2243, |V_{cd}|=0.221, |V_{cs}|=0.975, |V_{cb}|=0.0411$). Note the SymPy-verified $1/72$ prefactor (chiral $W$ coupling gives half the helicity average of pure QED times $(g_W/\sqrt{2})^4 = e^4/(4 s_W^4)$).

Cross sections are evaluated on real LHAPDF6 member-0 grids (`NNPDF31_lo_as_0118`, `CT14lo`, `NNPDF31_nlo_as_0118`, downloaded from `lhapdfsets.web.cern.ch`). Momentum sum rules at $Q=(100, 1000)\text{ GeV}$: `NNPDF31_lo` $(1.0057, 1.0042)$, `CT14lo` $(0.9990, 0.9980)$, `NNPDF31_nlo` $(1.0018, 1.0011)$.

---

## 2. Experimental Inputs & Extraction Accuracy

All limits are taken from open arXiv PDFs (`hepdata.net` returned HTTP 403 and was not bypassed). Every figure was extracted directly from PDF **vector polylines** calibrated against **vector axis tick marks** via `submission/PC-005746/extract_limits.py` and visually verified by overlaying extracted vertices onto the rendered pages (`./.tmp/PC-005746/overlays/*.png`). Printed tables (`1806.00843`) have zero digitization error.

| Search | Source (open arXiv) | Observable / cuts | Range | Extraction / calibration precision |
|---|---|---|---|---|
| Prompt low-mass dijet | ATLAS TLA `1804.03496` Fig. 6 (p. 9), 3.6 / 29.3 fb$^{-1}$ | Gaussian $\sigma\mathcal{B}A$; $\|y^*\|<0.3$ ($\le 700$ GeV), $<0.6$ ($>700$ GeV); $\|\eta\|<2.8$ (modeled conservatively with $\eta_{\max}=2.5$, see §4.1); width $\le 5\%$ matched | 451–1800 GeV | Vector ticks: $r_x=9.1\times 10^{-13}$ GeV, $r_y=7.3\times 10^{-4}$ dex |
| Prompt dijet tables | CMS `1806.00843` Tables 1–2 (pp. 17–18), 27 / 36 fb$^{-1}$ | Narrow $q\bar q$ $\sigma\mathcal{B}A$; $\|\Delta\eta\|<1.3, \|\eta\|<2.5$ | 600–8100 GeV | Exact printed text (0.0% digitization error) |
| Prompt high-mass dijet | CMS `1911.03947` Fig. 6ul (p. 15), 137 fb$^{-1}$ | Narrow $q\bar q$ $\sigma\mathcal{B}A$; $\|\Delta\eta\|<1.1, \|\eta\|<2.5$ | 1800–8700 GeV | Vector ticks: $r_x=1.8\times 10^{-12}$ GeV, $r_y=7.1\times 10^{-15}$ dex |
| Prompt pair 4-jet | CMS `2206.09997` Fig. 12 (p. 19), 138 fb$^{-1}$ | Nonresonant $XX\to(jj)(jj)$ $\sigma\mathcal{B}A$ | 500–3000 GeV | Vector ticks: $r_x=1.4\times 10^{-12}$ GeV, $r_y=3.6\times 10^{-15}$ dex |
| Displaced dijets | CMS `2012.01581` Fig. 7 (p. 21), 132 fb$^{-1}$ | $q\bar q\to Z^*\to XX$, $X\to q\bar q$ ($\mathcal{B}=1$) | $m\in[50,1500]$ GeV, $c\tau_0\in[1,10^4]$ mm | **L vs R cross-check (11 grid pts): max rel. diff $= 0.02\%$** (`0.0002`); $r_{x,y} \le 2.3\times 10^{-12}$ |
| Di-track HSCP | ATLAS `2502.06694` Fig. 13a (p. 29), 140 fb$^{-1}$ | 2-track $dE/dx$+ToF $\tilde\tau_{L,R}\tilde\tau_{L,R}$ | $\tau\in[3, 2\times 10^4]$ ns (to $\infty$) | Vector ticks: $r_x=7.3\times 10^{-6}$ dex, $r_y=1.9\times 10^{-3}$ GeV |
| Single-track HSCP | CMS `2410.09164` Fig. 6r & Table 3 (pp. 15, 17), 101 fb$^{-1}$ | $\ge 1$ track $dE/dx$ ($p_T>55$ GeV), stable | 247–1029 GeV | Vector ticks: $r_x=1.4\times 10^{-12}$ GeV, $r_y=1.1\times 10^{-14}$ dex |

---

## 3. Validation on Published Experimental Benchmarks ($r = 1$ checks)

1. **CMS `2410.09164` DY $\tilde\tau_{L,R}$ cross section (`NNPDF31_nlo_as_0118` + calibrated $K_{\rm DY}$):** Across all 8 published points ($m_{\tilde\tau}=247\text{–}895\text{ GeV}$), the ratio $\sigma_{\rm CMS}^{\rm NLO+NLL} / \sigma_{\rm ours}^{\rm NLO\text{-}PDF}$ has median **$K_{\rm DY} = 1.077$** and spans only $1.067\text{–}1.100$ ($\pm 1.6\%$ flatness over 3 decades in $\sigma$; $K$ vs `NNPDF31_lo` spans $0.868\text{–}0.984$). Pure $\tilde\tau_L^+\tilde\tau_L^-$ accounts for $69.4\text{–}70.2\%$ of $\tilde\tau_{L,R}\tilde\tau_{L,R}$.
2. **CMS `2410.09164` Table 3 mass limits (using calibrated $K_{\rm DY} = 1.077$):**
   - $\tilde\tau_R$: **522.4** vs **520 GeV** (ioniz.), **517.7** vs **510 GeV** (mass).
   - $\tilde\tau_L$: **640.5** vs **640 GeV** (ioniz.), **605.4** vs **610 GeV** (mass).
   - $\tilde\tau_{L/R}$: **690.7** vs **690 GeV** (ioniz.), **636.7** vs **640 GeV** (mass).
   All 6 agree within $\le 1.5\%$ ($\le 8\text{ GeV}$; ionization limits within $0.5\%$).
3. **CMS `2206.09997` Fig. 12 stop exclusion:** Extracted intersection gives **[500.0, 522.5] GeV** and **[582.5, 760.0] GeV**, matching published **[500, 520] GeV** and **[580, 770] GeV**.
4. **ATLAS `2502.06694` Fig. 13a caption check:** Extracted $\tau = 10.00\text{ ns}$ gives $m_{\tilde\tau_{L,R}} = 564.0\text{ GeV}$ (text quotes $200\text{–}560\text{ GeV}$); peaks at $578.0\text{ GeV}$ ($\tau = 30.0\text{ ns}$), plateaus at $455.0\text{ GeV}$ ($\tau \ge 3000\text{ ns}$).
5. **Lorentz-boost distribution match vs CMS `2012.01581` `jet-jet` ($q\bar q \to Z^*\to XX$):**

| $m$ [GeV] | $\langle\beta\gamma\rangle_{Z^*}$ | $\langle\beta\gamma\rangle_{\tilde\mu_L\tilde\mu_L}$ | $\langle\beta\gamma\rangle_{\tilde\mu_L\tilde\nu}$ | $P_{\rm disp}(30\text{ mm})$ ratio ($\tilde\mu_L\tilde\mu_L$ / $\tilde\mu_L\tilde\nu$) | $P_{\rm disp}(3\text{ m})$ ratio ($\tilde\mu_L\tilde\mu_L$ / $\tilde\mu_L\tilde\nu$) |
|---:|---:|---:|---:|---:|---:|
| 300 | 2.303 | 2.385 | 2.339 | 1.0000 / 1.0000 | 0.9953 / 0.9918 |
| 500 | 1.734 | 1.781 | 1.760 | 1.0000 / 1.0001 | 0.9961 / 0.9901 |
| 700 | 1.457 | 1.489 | 1.477 | 1.0000 / 1.0001 | 0.9956 / 0.9910 |
| 1000 | 1.233 | 1.250 | 1.244 | 1.0000 / 1.0000 | 0.9953 / 0.9969 |

The transverse decay-volume probabilities ($r\in[1,500]\text{ mm}$) match the CMS `jet-jet` model to **$<1\%$** across all masses and decay lengths.

---

## 4. Main Results: 95% CL Exclusions in $(m_{\tilde\ell_L}, |\lambda'_{211}|)$

Summary plot: [`exclusion_lambda211.png`](exclusion_lambda211.png). Full tables: `data/rpv_lambda211_results.json`.

### 4.1 Prompt single-resonant dijet regime ($|\lambda'_{211}| \gtrsim 0.026\text{–}0.42$, $c\tau_0 \lesssim 10^{-12}\text{ mm}$)
Nominal $K_{\rm res} = 1.30$, `NNPDF31_lo_as_0118`, $\mu_F = m$ (all widths satisfy $\Gamma/m \le 0.012 \ll 0.05$, strictly narrow-width!):
- **ATLAS TLA (`1804.03496`, 451–1800 GeV):** $|\lambda'_{211}| < \mathbf{0.026\text{–}0.084}$ (LO $K=1$: $0.030\text{–}0.096$; strongest $0.026$ at $750\text{ GeV}$). Using $\eta_{\max}=2.5$ instead of `1804.03496`'s $|\eta|<2.8$ is slightly conservative by at most $+2.75\%$ in $\sigma A$ ($-1.4\%$ in $|\lambda'_{211}|$) at $m=500\text{ GeV}$ and $+0.005\%$ ($-0.0025\%$ in $|\lambda'_{211}|$) at $1500\text{ GeV}$. Systematics max rel. shift: $K\in[1.20,1.45]\to \pm 4.7\%$, `CT14lo` $\to 9.9\%$, `NNPDF31_nlo` $\to 9.3\%$, $\mu_F\in[m/2,2m]\to \pm 3.7\%$.
- **CMS Tables 1–2 (`1806.00843`, exact printed qq, 600–4000 GeV):** $|\lambda'_{211}| < \mathbf{0.072\text{–}0.368}$ (independent check overlapping both ATLAS TLA and CMS `1911.03947`; ratio `1911`/`1806` at $2,3,4\text{ TeV}$ is $0.716, 0.809, 1.165$).
- **CMS full Run-2 (`1911.03947`, 1800–4000 GeV):** $|\lambda'_{211}| < \mathbf{0.099\text{–}0.424}$ (LO $K=1$: $0.113\text{–}0.484$; strongest $0.099$ at $2400\text{ GeV}$). Systematics max rel. shift: $K\in[1.20,1.45]\to \pm 4.7\%$, `CT14lo` $\to 7.1\%$, $\mu_F\in[m/2,2m]\to \pm 5.4\%$, `NNPDF31_nlo` $\to 17.8\%$ (at $4\text{ TeV}$ high-$x$ antiquark sea!). At every boundary point, $c\tau_0 \sim (0.76\text{–}1.23)\times 10^{-13}\text{ mm} \ll 1\text{ mm}$.

### 4.2 Unexcluded prompt / short-displaced gap ($10^{-7} \lesssim |\lambda'_{211}| \lesssim 0.03$)
In this **~5-decade** coupling window, single-resonant $\sigma \propto |\lambda'_{211}|^2$ falls below dijet sensitivity while $c\tau_0 \ll 1\text{ mm}$ is too prompt for displaced-dijet reconstruction. Nonresonant EW pair production (`pp -> snu snu* + smu+ smu- + smu+/- snu -> 4j`) is **not excluded** by CMS `2206.09997` Fig. 12: even at optimistic acceptance $\times$ efficiency $A\epsilon = 1.0$, $\sigma_{\rm tot} / \sigma_{\rm lim}$ is only $0.047$ ($500\text{ GeV}$), $0.108$ ($700\text{ GeV}$), $0.0091$ ($1000\text{ GeV}$), and $0.013$ ($1500\text{ GeV}$).

### 4.3 Displaced-dijet regime (CMS `2012.01581` Fig. 7, $c\tau_0 \in [1, 10^4]\text{ mm}$)
- **Full doublet** ($\tilde\nu_\mu\tilde\nu_\mu^* + \tilde\mu_L^+\tilde\mu_L^- + \tilde\mu_L^\pm\tilde\nu_\mu$, calibrated $K_{\rm DY}=1.077$): excluded up to **$m \approx 1042\text{ GeV}$** at $c\tau_0 = 30\text{ mm}$ (`1040 GeV`: $0.0434$ vs $0.0428\text{ fb}$; `1000 GeV`: $c\tau_0\in[5.98, 81.1]\text{ mm}$, $|\lambda'_{211}|\in[5.93\times 10^{-9}, 2.18\times 10^{-8}]$; `500 GeV`: $c\tau_0\in[1.00^*, 5489]\text{ mm}$, $|\lambda'_{211}|\in[1.01\times 10^{-9}, 7.51\times 10^{-8}]$; `300 GeV`: full CMS range $[1.00^*, 10^4^*]\text{ mm}$, $|\lambda'_{211}|\in[9.66\times 10^{-10}, 9.66\times 10^{-8}]$; asterisks denote CMS plot-edge clipping; $m=200,250\text{ GeV}$ clipped at CMS right-panel edges $[3.16, 2818]\text{ mm}$).
- **Important caveat & strictly conservative floor:** In $\tilde\mu_L^\pm$ decays, the parent charged track is prompt (at most 1 prompt track per displaced jet, passing the HLT $\le 2$ requirement, though the offline PV energy-fraction cut $\zeta < 0.20$ in `2012.01581` could partially suppress efficiency). Restricting strictly to **purely neutral** $pp \to \tilde\nu_\mu\tilde\nu_\mu^*$ (immune to any prompt-track veto) still excludes up to **$m = 750\text{ GeV}$**. Furthermore, CMS's `jet-jet` benchmark has $20\%$ $b\bar b$ decays (lower SV efficiency from tertiary vertices), making the light-flavor $(u,d)$ application slightly conservative.

### 4.4 Metastable & detector-stable charged $\tilde\mu_L$ HSCP regime ($|\lambda'_{211}| \lesssim 3\times 10^{-9}$)
- **ATLAS `2502.06694` Fig. 13a (`di-track`, 140 fb$^{-1}$, rescaled strictly to $\tilde\mu_L^+\tilde\mu_L^-$):** excludes $m_{\tilde\mu_L}$ up to **$371\text{ GeV}$** ($\tau = 3\text{ ns}, c\tau_0 = 899\text{ mm}, \lambda'=2.90\times 10^{-9}$), **$524\text{ GeV}$** ($\tau=10\text{ ns}$), peak **$538\text{ GeV}$** ($\tau = 30\text{ ns}, c\tau_0 = 8.99\text{ m}, \lambda'=7.65\times 10^{-10}$), and **$421\text{ GeV}$** detector-stable ($\tau \ge 3000\text{ ns}$).
- **CMS `2410.09164` Fig. 6r (single-track, 101 fb$^{-1}$, detector-stable):**
  - $\tilde\mu_L^+\tilde\mu_L^-$ only (exact Table 3 match): **$640.5\text{ GeV}$** (ioniz.), **$605.4\text{ GeV}$** (mass).
  - Including $\rho\,\sigma(\tilde\mu_L^\pm\tilde\nu_\mu)$ ($\rho = \epsilon_{\tilde\mu\tilde\nu}/\epsilon_{\tilde\mu\tilde\mu}\in[0.5, 1.0]$): **$787.6\text{–}863.9\text{ GeV}$** (ioniz.; $829.9\text{ GeV}$ at $\rho=0.75$), **$874.3\text{–}951.0\text{ GeV}$** (mass).
  - Finite-lifetime survival projection ($R_{\rm det}=5\text{ m}$ muon-trigger vs $1.1\text{ m}$ tracker-only, conservative $P_{\rm surv}^2$ for $\tilde\mu_L^+\tilde\mu_L^-$ + $0.5\,P_{\rm surv}$ for $\tilde\mu_L^\pm\tilde\nu_\mu$): at $m=500\text{ GeV}$, $c\tau_0 \ge 3.51\text{ m}$ ($R=5\text{ m}$) or $0.74\text{ m}$ ($R=1.1\text{ m}$); at $m=700\text{ GeV}$, $c\tau_0 \ge 13.7\text{ m}$ ($R=5\text{ m}$) or $3.51\text{ m}$ ($R=1.1\text{ m}$). (Neutral $\tilde\nu_\mu\tilde\nu_\mu^*$ invisible pair production is $< 24\text{ fb}$ for $m \ge 300\text{ GeV}$ even without an ISR jet, negligible relative to charged $\tilde\mu_L$ HSCP.)

### 4.5 Comparison with low-energy indirect bounds (`hep-ph/0406039` + PDG 2024)
Low-energy bounds constrain **squark** exchange ($\tilde d_R$ or $\tilde d_L$), NOT the $(\tilde\nu_\mu, \tilde\mu_L)$ doublet directly:
- $R_\pi = \Gamma(\pi\to e\nu)/\Gamma(\pi\to\mu\nu)$ (`0406039` Eq. 6.19): $|\lambda'_{211}| < 0.059\,(m_{\tilde d_R}/100\text{ GeV})$ ($2\sigma$). Re-evaluating with PDG 2024 $\mathcal{B}(\pi^+\to e^+\nu_e)=(1.230\pm 0.004)\times 10^{-4}$ and $R_\pi^{\rm SM}=(1.2352\pm 0.0001)\times 10^{-4}$ gives $0.0583\,(m_{\tilde d_R}/100\text{ GeV})$ ($2\sigma$) or $0.0550\,(m_{\tilde d_R}/100\text{ GeV})$ (one-sided 95% CL).
- $R_{\tau\pi}$ (`0406039` Eq. 6.21): $0.08\,(m_{\tilde d_R}/100\text{ GeV})$; $\nu_\mu q$ DIS (`0406039` p. 143): $0.15\,(m_{\tilde d_R}/100\text{ GeV})$ and $0.18\,(m_{\tilde d_L}/100\text{ GeV})$.

For $m_{\tilde d_R} = 1\text{ TeV}$ ($2\text{ TeV}$), $R_\pi$ gives $0.59$ ($1.18$); direct Run-2 prompt dijet limits are **5–20× tighter** across $m \in [451, 4000]\text{ GeV}$ (and for $m_{\tilde d_R} = m_{\tilde\ell_L}$, prompt dijet limits are **5–10× tighter** at every mass).

---

## 5. Quadrature Convergence Table

- **Single-resonant ($m=1000\text{ GeV}, \lambda'=0.1$, `NNPDF31_lo`, $y^*_{\rm cut}=0.55$):**

| $n_y$ | $\sigma_{\rm tot}$ [pb] | $A(m)$ |
|---:|---:|---:|
| 16 | 1.489700 | 0.499468 |
| 32 | 1.488003 | 0.499058 |
| 64 | 1.489056 | 0.499108 |
| **128** (used) | **1.488967** | **0.499108** |
| 256 (extra) | 1.488959 | 0.499109 |

- **Drell–Yan pair ($m=500\text{ GeV}$, `NNPDF31_lo`) & survival ($c\tau_0 = 30\text{ mm}, 3\text{ m}$):**

| $(n_s, n_y)$ | $\sigma(\tilde\mu_L\tilde\mu_L)$ [pb] | $\sigma(\tilde\mu_L\tilde\nu)$ [pb] | $(n_s, n_y, n_\theta)$ | $\langle\beta\gamma\rangle_{\tilde\mu_L}$ | $P_{\rm surv}^2(3\text{ m})$ | $P_{\rm disp}^{\rm any}(30\text{ mm})$ |
|---:|---:|---:|---:|---:|---:|---:|
| (16, 16) | 0.000510514 | 0.001781470 | (16, 12, 8) | 1.78249 | 0.437123 | 0.997685 |
| (32, 24) | 0.000510463 | 0.001781350 | (32, 20, 12) | 1.78133 | 0.437182 | 0.997688 |
| (64, 40) | 0.000510443 | 0.001781345 | **(64, 40, 24)** | **1.78136** | **0.437165** | **0.997690** |
| **(96, 64)** | **0.000510446** | **0.001781355** | (96, 56, 36) | 1.78134 | 0.437166 | 0.997690 |
| (160, 96) | 0.000510445 | 0.001781352 | — | — | — | — |

Relative shift going one refinement beyond relied-upon settings is $\le 5.3\times 10^{-6}$ (resonant), $\le 2.2\times 10^{-6}$ (DY), and $\le 1.0\times 10^{-5}$ (survival/boost).

---

## 6. Weakest Step, Assumptions & What Remains Open

- **Weakest step:** Applying CMS `2012.01581` Fig. 7 (derived for neutral $X$ with $20\%$ $b\bar b$) to the **charged** $\tilde\mu_L^\pm$ component of the doublet without event-level detector simulation of the offline PV energy-fraction cut $\zeta < 0.20$ on the prompt parent $\tilde\mu_L^\pm$ track (the purely neutral $\tilde\nu_\mu\tilde\nu_\mu^*$ floor of $750\text{ GeV}$ avoids this completely), and approximating the $\tilde\mu_L^\pm\tilde\nu_\mu$ efficiency ratio in CMS `2410.09164` by $\rho \in [0.5, 1.0]$ (the $\tilde\mu_L^+\tilde\mu_L^-$-only limit of $640.5\text{ GeV}$ avoids this completely). Secondary: using constant $K_{\rm res} = 1.30 \pm [0.10, 0.15]$ rather than a mass-dependent NLO QCD calculation, and $17.8\%$ `NNPDF31_lo` vs `NNPDF31_nlo` shift at $4\text{ TeV}$.
- **Still open:** Full multi-operator, multi-spectrum RPV-MSSM lifetime exclusion contours with event-level detector recasting (`MG5/Pythia8/Delphes/RECAST/CheckMATE2`): bilinear `κ_i L_i H_u`, light-flavour `LLĒ`, `ŪD̄D̄` with squark/wino/higgsino/slepton LSPs, non-degenerate doublet / finite $m_{\tilde\chi_1^0}$ cascades, and closing the $10^{-7} \lesssim |\lambda'_{211}| \lesssim 0.03$ prompt/short-displaced gap (requiring higher luminosity, Track-Trigger/B-parking displaced jets, or dedicated resonant-sneutrino searches with lower jet-$p_T$ thresholds).

---

## 7. Reproduction Command

Prerequisites: open arXiv PDFs (`1804.03496`, `1806.00843`, `1911.03947`, `2012.01581`, `2206.09997`, `2410.09164`, `2502.06694`) and LHAPDF6 member-0 grids (`NNPDF31_lo_as_0118`, `CT14lo`, `NNPDF31_nlo_as_0118`) in `./.tmp/PC-005746/`.
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005746/extract_limits.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005746/rpv_doublet_engine.py
```
Runtime: ~30 s total on 1 CPU core.

## 8. References Actually Opened
- Barbier et al., *R-parity violating supersymmetry*, Phys. Rep. 420 (2005) 1 [`hep-ph/0406039`]
- Choudhury, Majhi, Ravindran, *QCD Corrections to Resonant Slepton Production in Hadron Colliders*, Phys. Rev. D 66 (2002) 055005 [`hep-ph/0207247`] *(arXiv abstract opened directly by verifier `tri-pheno`)*
- ATLAS Collaboration, *Search for low-mass dijet resonances using trigger-level jets*, `arXiv:1804.03496` (Fig. 6)
- CMS Collaboration, *Search for narrow and broad dijet resonances*, `arXiv:1806.00843` (Tables 1–2)
- CMS Collaboration, *Search for high mass dijet resonances with a new background prediction method*, `arXiv:1911.03947` (Fig. 6ul, Table 1)
- CMS Collaboration, *Search for long-lived particles using displaced jets*, `arXiv:2012.01581` (Table 4, Fig. 7, Fig. 12)
- CMS Collaboration, *Search for resonant and nonresonant production of pairs of dijet resonances*, `arXiv:2206.09997` (Fig. 12)
- CMS Collaboration, *Search for heavy long-lived charged particles with large ionization energy loss*, `arXiv:2410.09164` (Fig. 6r, Table 3)
- ATLAS Collaboration, *Search for long-lived charged particles using large specific ionisation loss and time of flight*, `arXiv:2502.06694` (Fig. 13a)
- ATLAS Collaboration, *Reinterpretation of searches for supersymmetry in models with variable R-parity-violating coupling strength*, `arXiv:2603.15007v2` (checked in triage)
- Dreiner et al., *The ABC of RPV III*, `arXiv:2608.21033v1` (checked in triage)
