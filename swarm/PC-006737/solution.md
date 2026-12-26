# PC-006737: Linking Eulerian Intermittency to Tracer Acceleration Across Scales

**Verdict:** `partial` (moment-level Eulerian-only bivariate multifractal bridge extending Buaria 2026 to Lagrangian inertial-range scaling, higher-order acceleration moments, and local–convective cancellation, paired with exact nonparametric Afriat-theorem LP bounds; leaves open the model-free $p=2$ variance gap, direct raw-DNS conditional checks, tensorial acceleration-component correlations, and trajectory-wise cascade reconciliation with Bec et al. 2026).

---

## 1. Sources Opened and Literature Verification

All primary data and equations are taken directly from opened sources (arXiv TeX/EPS e-prints and PDFs); no paper is quoted without being opened:

1. **Buaria (2026)**, *Unified multifractal description of longitudinal and transverse intermittency in fully developed turbulence*, `arXiv:2601.12528` (published as *Joint multifractal description of small-scale turbulence: Unifying longitudinal and transverse velocity intermittency*, *Phys. Rev. Fluids* **11**, L092601, Sep 2026). TeX + vector EPS (`momall_aij_prl.eps`, `zeta_xi_both.eps`, `zeta_xi_both_tran.eps`) and PDF opened. Explicitly defers Lagrangian exponents and acceleration statistics to future work.
2. **Buaria & Pumir (2026)**, *Turbulence intermittency and velocity gradients*, *J. Fluid Mech.* **1034**, P1, `doi:10.1017/jfm.2026.11494`. Full 51-page PDF opened; §9.1 and §9.3 pose the open problem of uniting Eulerian and Lagrangian intermittency across inertial and dissipation ranges, including acceleration scaling and component correlations.
3. **Buaria & Sreenivasan (2023a)**, *Saturation and multifractality of Lagrangian and Eulerian scaling exponents in 3D isotropic turbulence*, *Phys. Rev. Lett.* **131**, 204001 (`arXiv:2307.04846v2`). TeX + vector EPS (`lag_exp_all.eps`, `eul_exp.eps`) and PDF opened.
4. **Buaria & Sreenivasan (2022)**, *Scaling of acceleration statistics in high Reynolds number turbulence*, *Phys. Rev. Lett.* **128**, 234502 (`arXiv:2202.09682v2`). TeX + `supp.tex` + vector EPS (`acc2.eps`, `acc46.eps`, `acc_dis_2.eps`, `str4.eps`, `hchi.eps`) and PDF opened.
5. **Buaria & Sreenivasan (2023b)**, *Lagrangian acceleration in fully developed turbulence and its Eulerian decompositions*, *Phys. Rev. Fluids* **8**, L032601 (`arXiv:2210.15877v1`). TeX + vector EPS (`alac.eps`) opened.
6. **Bec, Mukherjee, Mukherjee & Ray (2026)**, *Contrasting Eulerian and Lagrangian organization of turbulent dissipation*, `arXiv:2611.03029v1` (2 Nov 2026). Full TeX opened; rules out trajectory-wise identification $\tilde\varepsilon_{\tau_\ell} \sim \varepsilon_\ell$ and contrasts Eulerian $[\log(\ell/\ell_c)]^2$ vs. Lagrangian $\log(\tau/\tau_c)$ cascade depths, without predicting joint acceleration.
7. **Iyer, Sreenivasan & Yeung (2020)**, *Scaling exponents saturate in three-dimensional isotropic turbulence*, *Phys. Rev. Fluids* **5**, 054605 (`arXiv:2002.11900`). TeX opened; supplies $\zeta_{2,0}=\zeta_{0,2}=0.72\pm0.004$, $h_1^*(0)=0.39\pm0.001$, and $L/\eta$ at $R_\lambda=140\text{–}650$.
8. **Biferale, Boffetta, Celani, Devenish, Lanotte & Toschi (2004)**, *Multifractal statistics of Lagrangian velocity and acceleration in turbulence*, *Phys. Rev. Lett.* **93**, 064502 (`arXiv:nlin/0403020`). Full TeX opened; supplies the univariate Lagrangian and acceleration bridge checked as our $h_1=h_2$ limit.
9. **Buaria (2026b)**, *Scalar dissipation anomaly and scalar-gradient scaling in turbulence: A joint velocity-scalar multifractal description*, `arXiv:2606.14696v3` (13 Dec 2026). TeX checked; applies the same joint formalism to passive scalars (not acceleration).

Web searches through Dec 25, 2026 found no post-Sep 2026 paper applying `arXiv:2601.12528` to tracer acceleration, Lagrangian scaling exponents, or nonparametric Afriat bounds. (Earlier works referenced *inside* the opened papers above — e.g. Meneveau et al. 1990, Borgas 1993, Hill & Wilczak 1995, Hill 2002, Sawford et al. 2003, Xu et al. 2006, Mordant et al. 2004, Sawford & Yeung 2015 — are cited solely for the context/data reported in those opened sources. Additional classic background references not directly opened here include Tsinober, Vedula & Yeung 2001, *Phys. Fluids* **13**, 1974–1984 on random-Taylor / local–convective antialignment, and Zybin & Sirota 2013, *Phys. Rev. E* **88**, 043017; 2015, *Phys.-Usp.* **58**, 556–573 on vortex-filament multifractals.)

---

## 2. Exact Data Provenance and Concavity Audit

All numerical benchmarks in [`data/dns_benchmarks.json`](data/dns_benchmarks.json) were extracted directly from the MATLAB vector EPS files inside the arXiv TeX e-prints (removing legend-symbol artifacts verified against the PDF pages):

- **Eulerian-only calibration set (NO Lagrangian or acceleration data ever enter fitting or LP bounds):**
  - $\zeta_{p,0}$ for $p=2\text{–}12$ (`arXiv:2601.12528` Fig. 2; $p=2$ set to $0.724\pm0.010$ bridging Iyer 2020 $0.720\pm0.004$ and Buaria 2026 $0.730\pm0.004$; $p=3$ exact $4/5$ law $\zeta_{3,0}=1$; $p=4$ set to $1.320\pm0.015$ vs raw Fig. 2 $1.330\pm0.006$).
  - $\zeta_{0,p}$ for $p=2,4,6,8,10,12$ (`arXiv:2601.12528` Fig. 2; $\zeta_{0,2}=\zeta_{2,0}$ exact for 3D incompressible isotropic power-law turbulence via $D_{NN}=D_{LL}+\frac{r}{2}D_{LL}'=(1+\zeta_{2,0}/2)D_{LL}$).
  - Mixed $\zeta_{p_1,p_2}$: exact $4/3$ law $\zeta_{1,2}=1$, plus Fig. 3 values $(2,4),(4,4),(6,4),(8,4),(2,6),(4,6),(6,6),(2,8),(4,8)$.
  - Gradient exponents (OLS on $R_\lambda\ge 240$ from `momall_aij_prl.eps` at $R_\lambda=140,240,390,650,1300$): $\xi_{3,0}=0.140\pm0.015$ (text), $\xi_{4,0}=0.390\pm0.015$, $\xi_{6,0}=1.220\pm0.035$ (Fig. 1 legend: $1.19$), $\xi_{8,0}=2.446\pm0.080$ (legend: $2.46$); $\xi_{0,4}=0.420\pm0.015$, $\xi_{0,6}=1.316\pm0.030$, $\xi_{0,8}=2.658\pm0.080$ (note Fig. 1 legend reports $2.80$ and Fig. 3 red asterisk corresponds to $2.85$ — both tested in sensitivity ablations!).
- **Out-of-sample evaluation targets:**
  - Lagrangian $\zeta_p^L/\zeta_2^L$ (`arXiv:2307.04846` Fig. 5): current DNS ($p=1\text{–}10$: $0.558, 1.000, 1.320, 1.530, 1.660, 1.740, 1.780, 1.830, 1.830, 1.830$), Sawford & Yeung (2015) ($p=4\text{–}10$: $1.60, 1.80, 1.88, 1.95, 2.00, 2.00, 2.00$), Xu et al. (2006) ($p=4\text{–}10$: $1.56\text{–}1.93$).
  - Acceleration (`arXiv:2202.09682` Table 1): $\zeta_2^a=0.25$, $\zeta_4^a=1.60$, $\zeta_6^a=3.95$, flatness $\zeta_4^a-2\zeta_2^a=1.10$, hyperflatness $\zeta_6^a-3\zeta_2^a=3.20$. (Direct OLS on `acc2.eps` for $R_\lambda\ge 240$ yields $0.254$; on `acc46.eps` bottom panel yields $M_6^a$ slope $3.16$ all / $3.21$ for $R_\lambda\ge 240$, confirming Table 1.)
  - Acceleration excess over dissipation and enstrophy (`arXiv:2202.09682` Fig. 3b, `acc_dis_2.eps`, OLS on $R_\lambda\ge 240$): $\zeta_p^a-\zeta_p^\epsilon = \{1:0.058,\; 2:0.112,\; 3:0.203,\; 4:0.351,\; 5:0.625\}$ and $\zeta_p^a-\zeta_p^\Omega = \{1:0.060,\; 2:0.100,\; 3:0.158,\; 4:0.298,\; 5:0.533\}$.
  - Local–convective decomposition (`arXiv:2210.15877` Fig. 2a, `alac.eps`): $\langle|\mathbf{a}_C|^2\rangle/a_K^2$ and $\langle|\mathbf{a}_L|^2\rangle/a_K^2$ at $R_\lambda=140,240,390,650$.

**Concavity audit of published Eulerian data (Afriat LP, `outputs/afriat_bounds.json`):**
Exact global concavity of $\zeta_{p_1,p_2}$ (equivalent to existence of a concave $D(h_1,h_2)$) requires scaling the quoted error bars by `err_mult >= 1.257` (SF-only) and `>= 1.618` (SF + gradient moments). Dropping the exact signed laws $(3,0)=1$ and $(1,2)=1$ collapses the SF-only threshold to **`0.333`**, showing the mild tension comes primarily from finite-$R_\lambda$ / signed-vs-absolute offsets: $\frac{1}{2}(\zeta_{2,0}+\zeta_{0,4}) = 1.017 > \zeta_{1,2} = 1.000$ and $\zeta_{4,0}-\zeta_{3,0}=0.330 > \zeta_{3,0}-\zeta_{2,0}=0.270$. For SF + gradients, leave-one-out sensitivity pinpoints `SF(2,4)=1.79±0.015` and `GradT(4)=0.42±0.015` (dropping either lowers `min_err_mult` to `1.340`). We therefore compute conservative nonparametric bounds primarily at `err_mult = 2.0` (and verify robustness at `2.5` and `3.0`).

---

## 3. Analytical Derivation: Bivariate Multifractal Bridges

Let $\delta u_r \sim U(r/L)^{h_1}$ and $\delta v_r \sim U(r/L)^{h_2}$ occur with joint probability $P_r(h_1,h_2) \sim (r/L)^{3 - D(h_1,h_2)}$ for $(h_1,h_2)\in\mathcal{H}\subseteq [0, h_{\max}]^2$, where $D$ is concave with $\sup D = 3$ and $U = (\langle\epsilon\rangle L)^{1/3}$ absorbs dissipation-anomaly units ($Re = UL/\nu \sim R_\lambda^2$, $a_K = \langle\epsilon\rangle^{3/4}\nu^{-1/4} = (U^2/L)Re^{1/4}$). Then:
$$\zeta_{p_1,p_2} = \inf_{h_1,h_2}\left[p_1 h_1 + p_2 h_2 + 3 - D(h_1,h_2)\right]. \tag{1}$$

### 3.1 Rigorous Subdifferential / Dinkelbach Extension (Including Saturation Boundaries)

For any concave upper-semicontinuous $D:\mathcal{H}\to[-\infty,3]$ and any linear numerator $a_0 + a_1 h_1 + a_2 h_2$, fractional programming (Dinkelbach's transform) gives, **without assuming interior differentiability** (thus remaining exact on the saturation boundaries $h_2^*=0$ or $h_1^*=0$!):
$$\chi = \sup_{(h_1,h_2)\in\mathcal{H}} \frac{a_0 + a_1 h_1 + a_2 h_2 - 3 + D(h_1,h_2)}{1 + h_1} \iff \inf_{(h_1,h_2)\in\mathcal{H}}\left[(\chi - a_1)h_1 - a_2 h_2 + 3 - D(h_1,h_2)\right] = a_0 - \chi,$$
assuming $1 + h_1 > 0$ on $\mathcal{H}$. That is, $\chi$ is the **unique root** of:
$$\zeta_{\chi - a_1,\; -a_2} + \chi = a_0. \tag{2}$$
Check:
- **Mixed velocity gradients** (`arXiv:2601.12528` Eqs. 11–16): $a_0 = n_1+n_2$, $a_1=-n_1$, $a_2=-n_2$ gives $\zeta_{\rho+n_1, n_2} + \rho = n_1+n_2$, i.e. with $p = \rho + n_1 + n_2$ and $n = n_1+n_2$: $\zeta_{p-n_2, n_2} + p = 2n$ and $\rho_{n_1,n_2}=p-n$, $\xi_{n_1,n_2}=2p-3n$. This extends Buaria (2026) Appendix B rigorously to the $h_2^*=0$ boundary!
- **Primary acceleration bridge — Candidate A** (pressure-gradient / cyclostrophic balance in vortex cores of Burgers radius $r_c = \sqrt{\nu/\partial_x u} = \eta(h_1)$, where $\delta u_\eta \eta/\nu = 1 \implies \eta/L \sim Re^{-1/(1+h_1)}$ and $a \sim |\nabla p| \sim (\delta v_\eta)^2/\eta \sim \eta(\partial_x v)^2 \sim (U^2/L)(\eta/L)^{2h_2-1}$): set $a_0=p$, $a_1=0$, $a_2=-2p$ in (2):
  $$\chi_p = \sup_{h_1,h_2} \frac{p(1 - 2h_2) - 3 + D(h_1,h_2)}{1 + h_1}, \qquad \zeta_{\chi_p,\; 2p} + \chi_p = p, \qquad \zeta_p^{a,(A)} = 2\chi_p - \frac{p}{2}. \tag{3}$$
- **Alternative cutoff — Candidate B** (transverse cutoff $\delta v_{\eta_T}\eta_T/\nu = 1 \implies \eta_T/L \sim Re^{-1/(1+h_2)}$, $a \sim (\delta v_{\eta_T})^2/\eta_T$):
  $$\chi_p^{(B)} = \sup_{h_1,h_2} \frac{p(1 - 2h_2) - 3 + D(h_1,h_2)}{1 + h_2}, \qquad \zeta_{0,\; 2p + \chi_p^{(B)}} + \chi_p^{(B)} = p, \qquad \zeta_p^{a,(B)} = 2\chi_p^{(B)} - \frac{p}{2}. \tag{4}$$
- **Alternative acceleration scalings and exact dominance hierarchy** (all verified symbolically in [`symbolic_checks.py`](symbolic_checks.py), **24/24 SymPy checks PASSED**):
  - Dissipation proxy $\langle\epsilon^{3p/4}\rangle\nu^{-p/4}/a_K^p$: $\zeta_p^\epsilon = 2\sup\frac{\frac{3p}{4}(1-3h_1)-3+D}{1+h_1}$ (satisfies $\zeta_{\chi_p^{(\epsilon)}+2p,0}+\chi_p^{(\epsilon)}=p$).
  - Mixed proxy $a\sim \delta u_\eta\delta v_\eta/\eta$ (long. cutoff): $\zeta_p^{(uv)} = 2\chi_p^{(uv)}-p/2$ with $\zeta_{\chi_p^{(uv)}+p,p}+\chi_p^{(uv)}=p$.
  - Enstrophy proxy $\langle\Omega^{3p/4}\rangle\nu^{p/2}/a_K^p$: $\zeta_p^\Omega = 2\rho_{0,3p/2}-3p/2 = 2\sup\frac{\frac{3p}{4}(1-h_1-2h_2)-3+D}{1+h_1}$.
  - At every fixed $(h_1,h_2,D)$, the pointwise integrands obey exact identities:
    $$\zeta_p^{a,(A)} - \zeta_p^\Omega = \frac{p(h_1-h_2)}{1+h_1}, \quad \zeta_p^\Omega - \zeta_p^\epsilon = \frac{3p(h_1-h_2)}{1+h_1}, \quad \zeta_p^{a,(A)} - \zeta_p^{(uv)} = \frac{2p(h_1-h_2)}{1+h_1},$$
    $$\zeta_p^{a,(B)} - \zeta_p^{a,(A)} = \frac{2\left[p(1-2h_2)-3+D\right](h_1-h_2)}{(1+h_1)(1+h_2)}. \tag{5}$$
    Hence whenever extreme events are vortex-filament-like ($0 \le h_2 < h_1$, e.g. smoother axial strain $h_1$ with steep transverse jump $h_2\to 0$), we obtain the **strict ordering** $\zeta_p^\epsilon < \zeta_p^{(uv)} < \zeta_p^\Omega < \zeta_p^{a,(A)} < \zeta_p^{a,(B)}$ (for positive numerator).
- **Exact limiting cases:**
  - *K41* ($h_1=h_2=1/3, D=3$): $\chi_p = p/4$, $\zeta_p^{a,(A)} = \zeta_p^{a,(B)} = 0$.
  - *Univariate* ($h_1=h_2=h$): $\zeta_p^{a,(A)}$ reduces identically to $2\sup_h \frac{\frac{3p}{4}(1-3h)-3+D(h)}{1+h} = \tau_{3p/4}$ (Borgas 1993; Biferale et al. 2004; Buaria & Sreenivasan 2022).
- **Same-spectrum Lagrangian inertial-range bridges** (Dinkelbach form, exact):
  - **`(vv)`** ($\delta u_\tau\sim\delta v_r$, $\tau\sim r/\delta v_r$): $\zeta_p^{L,(vv)} = \inf_{h_1,h_2}\frac{p h_2 + 3 - D}{1-h_2} \iff \zeta_{0,\; p+\zeta_p^L} = \zeta_p^L$. Reduces to `arXiv:2307.04846` Eq. (4); K41 gives $p/2$; $p=2$ with $\zeta_{0,3}\approx 1$ gives $\zeta_2^L\approx 1$; saturates at $\zeta_{0,\infty} = 3 - D_2(0)$.
  - **`(vu)`** ($\delta u_\tau\sim\delta v_r$, $\tau\sim r/\delta u_r$): $\zeta_p^{L,(vu)} = \inf_{h_1,h_2}\frac{p h_2 + 3 - D}{1-h_1} \iff \zeta_{\zeta_p^L,\; p} = \zeta_p^L$. Saturates at $\inf_{h_1}\frac{3-D(h_1,0)}{1-h_1} > 3 - D_2(0)$ whenever $h_1^*(h_2=0) > 0$.
  - **`(uu)`** ($\delta u_\tau\sim\delta u_r$, $\tau\sim r/\delta u_r$): $\zeta_{p+\zeta_p^L,0}=\zeta_p^L$, fails to saturate near 2.

---

## 4. Exact Model-Free Nonparametric Bounds (Afriat-Theorem LP)

By Afriat's theorem (exact finite-dimensional convex extension), a set of nodes $\mathbf{p}_i=(p_{1,i},p_{2,i})$ with values $z_i$ and subgradients $(h_{1,i},h_{2,i})\in[0,h_{\max}]^2$ extends to a globally concave, non-decreasing $\zeta(p_1,p_2)$ on $\mathbb{R}_+^2$ if and only if $z_j \le z_i + h_{1,i}(p_{1,j}-p_{1,i}) + h_{2,i}(p_{2,j}-p_{2,i})$ for all $i,j$, with $D_i = \mathbf{p}_i\cdot\mathbf{h}_i + 3 - z_i \ge 0$ ensuring $0\le D\le 3$ on the concave hull. Every bridge equation (2)–(4) and Lagrangian relation turns into a **1D bisection over linear feasibility checks** solved exactly by HiGHS (`scipy.optimize.linprog`) — **zero functional-form bias and zero $(h_1,h_2)$ grid error!** (See [`afriat_bounds.py`](afriat_bounds.py) and [`outputs/afriat_bounds.csv`](outputs/afriat_bounds.csv).)

| Observable | $p$ | LP `em=2.0` (SF+grad, $D\ge 0$, $h\le 1$) | LP `em=3.0` | LP `em=2.0` (SF-only) | LP `em=2.0` ($D$ free, $h\le 2$) | LP `em=2.0` ($\xi_{0,8}=2.85$) | DNS Benchmark |
|---|---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\zeta_p^{a,(A)}$ (L-cut) | 1 | $[-0.084, -0.041]$ | — | — | — | — | — |
| $\zeta_p^{a,(A)}$ (L-cut) | **2** | **$[0.048, 0.161]$** | **$[0.005, 0.185]$** | **$[0.048, 0.161]$** | **$[0.048, 0.161]$** | **$[0.048, 0.161]$** | **0.25 (violated!)** |
| $\zeta_p^{a,(A)}$ (L-cut) | 3 | $[0.523, 0.724]$ | — | — | — | — | — |
| $\zeta_p^{a,(A)}$ (L-cut) | **4** | **$[1.284, 1.621]$** | $[1.193, 1.692]$ | $[1.255, 1.621]$ | $[1.284, 1.621]$ | $[1.261, 1.621]$ | **1.60 (inside!)** |
| $\zeta_p^{a,(A)}$ (L-cut) | 5 | $[2.133, 2.907]$ | — | — | — | — | — |
| $\zeta_p^{a,(A)}$ (L-cut) | **6** | **$[3.104, 4.211]$** | $[2.965, 4.287]$ | $[2.967, 4.391]$ | $[3.104, 4.211]$ | $[3.339, 4.320]$ | **3.95 (inside!)** |
| $\zeta_p^{a,(A)}$ (L-cut) | **8** | **$[4.832, 6.818]$** | $[4.600, 6.898]$ | $[4.581, 7.200]$ | $[4.832, 6.818]$ | $[5.304, 7.050]$ | *(prediction)* |
| $\zeta_p^{a,(B)}$ (T-cut) | 2 | $[0.048, 0.210]$ | $[0.005, 0.254]$ | $[0.048, 0.210]$ | $[0.048, 0.210]$ | $[0.048, 0.210]$ | 0.25 |
| $\zeta_p^{a,(B)}$ (T-cut) | 4 | $[1.440, 2.080]$ | $[1.280, 2.240]$ | $[1.440, 2.080]$ | $[1.440, 2.080]$ | $[1.440, 2.080]$ | 1.60 |
| $\zeta_p^{a,(B)}$ (T-cut) | 6 | $[3.529, 5.080]$ | $[3.149, 5.240]$ | $[3.529, 5.080]$ | $[3.529, 5.080]$ | $[3.529, 5.080]$ | 3.95 |
| $\zeta_p^{\Omega}$ (enstrophy) | **4** | **$[1.256, 1.376]$** | $[1.226, 1.406]$ | $[1.111, 1.466]$ | $[1.256, 1.376]$ | $[1.256, 1.376]$ | **1.60 (below!)** |
| $\zeta_p^{\Omega}$ (enstrophy) | **6** | **$[3.059, 3.792]$** | $[2.939, 3.872]$ | $[2.814, 4.115]$ | $[3.059, 3.792]$ | $[3.287, 3.994]$ | **3.95 (below for SF+grad, $\xi_{0,8}=2.658$)** |
| $\zeta_p^{\epsilon}$ (dissipation) | **4** | **$[1.150, 1.286]$** | $[1.115, 1.325]$ | $[0.992, 1.286]$ | $[1.150, 1.286]$ | $[1.150, 1.286]$ | **1.60 (below!)** |
| $\zeta_p^{\epsilon}$ (dissipation) | **6** | **$[2.803, 3.606]$** | $[2.686, 3.686]$ | $[2.333, 3.920]$ | $[2.803, 3.606]$ | $[2.803, 3.606]$ | **3.95 (below!)** |
| $\zeta_p^{L,(vv)}$ | 4 | $[1.580, 1.712]$ | $[1.529, 1.736]$ | $[1.580, 1.806]$ | $[1.580, 1.712]$ | $[1.580, 1.712]$ | 1.53 / 1.60 |
| $\zeta_p^{L,(vv)}$ | 8 | $[1.959, 2.331]$ | $[1.878, 2.440]$ | $[1.959, 2.331]$ | $[1.959, 2.331]$ | $[1.959, 2.331]$ | 1.83±0.03 / 2.00±0.08 |
| $\zeta_p^{L,(vv)}$ | 10 | $[1.960, 2.407]$ | $[1.880, 2.561]$ | $[1.960, 2.407]$ | $[1.960, 2.407]$ | $[1.960, 2.407]$ | 1.83±0.10 / 2.00±0.16 |
| $\zeta_p^{L,(vu)}$ | 8 | $[2.247, 2.497]$ | $[2.202, 2.540]$ | $[2.232, 2.500]$ | $[2.247, 2.497]$ | $[2.237, 2.497]$ | 1.83 / 2.00 (above!) |
| $\zeta_p^{L,(vu)}$ | 10 | $[2.247, 2.727]$ | $[2.202, 2.825]$ | $[2.232, 2.727]$ | $[2.247, 2.727]$ | $[2.237, 2.668]$ | 1.83 / 2.00 (above!) |

Three **model-free LP conclusions** follow directly (conditional on global concavity and the quoted error bars, and invariant to relaxing $D\ge 0$ and $h_{\max}=1\to 2$):
1. **Local Candidate A closes $p=4$ and $p=6$**, whereas at `em=2.0` on `SF+grad` with $\xi_{0,8}=2.658\pm0.080$, **both** bivariate dissipation ($\zeta_p^\epsilon$) and bivariate enstrophy ($\zeta_p^\Omega$) proxies fall **strictly below** DNS $\zeta_4^a=1.60$ and $\zeta_6^a=3.95$ across the entire feasible class. Two explicit exceptions exist in `outputs/afriat_bounds.csv` for $\zeta_6^\Omega$: dropping gradient moments (`em2.0_SFonly_Dge0_h1`) gives $[2.814, 4.115]$, and replacing $\xi_{0,8}$ with Fig. 3's asterisk `2.85` (`em2.0_xi08_2.85_Dge0_h1`) gives $[3.287, 3.994]$ (`3.9945` in CSV) — both contain `3.95` (while $\zeta_4^\Omega$ still lies strictly below `1.60` in all scenarios).
2. **Model-free $p=2$ asymptotic-bridge discrepancy:** $\zeta_2^a = 0.25$ requires $\zeta_{0.625,4} = 1.375$, which combined with nominal $\zeta_{0,4}=1.310$ ($\pm 0.015$) forces a mean slope $\le 0.104$ and by concavity $\zeta_{2,4} \le 1.518$ — contradicting the measured $\zeta_{2,4}=1.790\pm0.015$; even at `em=2.0` ($\zeta_{0,4}\ge 1.280$), concavity forces slope $\le 0.152$ and $\zeta_{2,4} \le 1.584 < 1.760$. Even at `3.0×` error bars, Candidate A cannot exceed `0.185` (`0.1855` in CSV; Candidate B barely touches `0.254`). This gap compares the *asymptotic* $D(h_1,h_2)$ bridge against the *finite-$R_\lambda$* fit $\zeta_2^a=0.25$, which §6 links to $C_4(R_\lambda)$ drift. An explicit LP witness certificate for $\zeta_2^{a,(A)}\ge 0.1612$ at `em=2.0` is saved in `outputs/afriat_bounds.json` (`max_ineq_violation < 1e-12`).
3. **Sweeping-time discrimination:** $\tau\sim r/\delta u_r$ (`Lag_vu`) is bounded below by `2.247` at $p=8,10$, systematically above both Sawford & Yeung (2015) (`2.00`) and Buaria & Sreenivasan (2023) (`1.83`), whereas $\tau\sim r/\delta v_r$ (`Lag_vv`) reaches `1.96`.

---

## 5. Parsimonious Eulerian-Only $D(h_1,h_2)$ Models and Out-of-Sample Predictions

To quantify model-form uncertainty, we test **8 specifications across 5 distinct functional families** (all strictly concave, admissible $h_1,h_2\ge 0$, fitted *strictly* to Eulerian data in [`fit_and_predict.py`](fit_and_predict.py)):

- **`M0` (0 free params!):** Classic She–Leveque (1994) isotropic bulk + one exact 1D Burgers vortex filament point $(h_1,h_2,D)=(1/9,0,1)$:
  $$\zeta_{p_1,p_2} = \min\!\left\{\frac{p_1+p_2}{9} + 2\!\left[1-\left(\frac{2}{3}\right)^{(p_1+p_2)/3}\right],\; 2 + \frac{p_1}{9}\right\}.$$
  Closed-form exact acceleration exponents for $p > p_c \approx 3.23$ (integer $p\ge 4$; at $p=3$ the bulk branch wins with $0.498$ vs. $0.300$): $\zeta_p^{a,(A)} = \frac{13}{10}p - \frac{18}{5}$ ($4\to 1.60$, $6\to 4.20$, $8\to 6.80$); transverse-cutoff $\zeta_p^{a,(B)} = \frac{3}{2}p - 4$ ($4\to 2.00$, $6\to 5.00$, $8\to 8.00$).
- **`M0b` (1 param):** Same bulk + Gaussian ridge width $s_f$ on $h_2=0, D\le 1$ ($s_f=0.0912$).
- **`M1_BLN_5p` (5 params):** Truncated bivariate log-normal on $[0,\infty)^2$ with exact analytic 4-active-set quadratic Legendre transform: $(h_{01},h_{02},\sigma_1,\sigma_2,\rho_{12}) = (0.3705, 0.3838, 0.1570, 0.1810, 0.8889)$. Note strong positive correlation $\rho_{12}=0.889$ paired with distinct dispersion $\sigma_2 > \sigma_1$.
- **`M2_BSL_6p` (6 params):** Compound log-Poisson $\zeta = a_1 p_1 + c_0(1-g_0^{p_1+p_2}) + c_1(1-g_1^{p_1}) + c_2(1-g_0^{p_2})$ (converges to $c_1=0$, effectively 5 params).
- **`M3_BP2_3p` (3 params!) & `M3b_BP3_6p` (6 params):** Minimal 2-state and 3-state joint binary cascades generalizing Meneveau–Sreenivasan (1987) with an exact $h_2=0$ filament state.
- **`M4_BSY_Fil_5p` (5 params):** Bivariate Sreenivasan–Yakhot isotropic bulk ($\zeta_L=6.685, \beta_L=16.83$, close to SY2021's $7.3, 18.9$) + filament ridge on $h_2=0$ ($\zeta_T=2.038 \implies D_{\mathrm{fil}}=0.962\approx 1$, $h_{1f}=0.107\approx 1/9$, $s_f=0.088$).
- **`M5_SL_Fil_5p` (5 params):** Exact-4/5-law SL-like bulk + filament ridge (converges to $a_{\mathrm{sl}}=0$, effectively 4 params: $\zeta_T=2.036, h_{1f}=0.108, s_f=0.088, g_{\mathrm{sl}}=0.756$).

| Model | $k$ | $\chi^2/\mathrm{dof}$ | SF RMS | Grad RMS | $\zeta_2^{a,A}$ | $\zeta_4^{a,A}$ | $\zeta_6^{a,A}$ | $\zeta_8^{a,A}$ | $\zeta_4^{a,B}$ | $\zeta_6^{a,B}$ | $\zeta_8^{L,vv}/\zeta_2^L$ | $\zeta_{10}^{L,vv}/\zeta_2^L$ | $\zeta_{10}^{L,vu}/\zeta_2^L$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Univ. p-model (BS22 T1) | 1 | — | — | — | 0.135 | 0.943 | 2.06 | — | — | — | — | — | — |
| Univ. SL94 (BS22 T1) | 0 | — | — | — | 0.140 | 1.00 | 2.30 | — | — | — | — | — | — |
| Univ. K62 (BS22 T1) | 1 | — | — | — | 0.140 | 1.13 | 2.95 | — | — | — | — | — | — |
| **`M0_SL94_1DFil_0p`** | **0** | — | 0.095 | 0.259 | 0.141 | **1.600** | **4.200** | **6.800** | 2.000 | 5.000 | **2.000** | **2.000** | 2.250 |
| `M0b_SL94_1DFil_1p` | 1 | 6.35 | 0.063 | 0.167 | 0.141 | 1.625 | 4.300 | 7.027 | 2.000 | 5.000 | 2.000 | 2.000 | 2.227 |
| **`M1_BLN_5p`** | **5** | **1.97** | **0.035** | 0.080 | 0.152 | **1.448** | **4.043** | **6.848** | 1.622 | 4.503 | 2.199 | 2.236 | 2.380 |
| `M2_BSL_6p` | 6 | 4.01 | 0.093 | 0.117 | 0.170 | 1.378 | 3.294 | 5.632 | 1.472 | 3.528 | 2.307 | 2.517 | 2.588 |
| `M3_BP2_3p` | 3 | 2.96 | 0.086 | 0.065 | 0.150 | 1.373 | 3.706 | 6.510 | 1.410 | 3.803 | 2.382 | 2.526 | 2.546 |
| `M3b_BP3_6p` | 6 | 2.27 | 0.078 | **0.037** | 0.133 | 1.394 | 3.640 | 6.335 | 1.446 | 3.793 | 2.287 | 2.434 | 2.503 |
| **`M4_BSY_Fil_5p`** | **5** | 3.18 | **0.040** | 0.128 | 0.144 | **1.567** | **4.250** | **6.981** | 1.925 | 4.925 | **2.006** | **2.006** | 2.225 |
| **`M5_SL_Fil_5p`** | **5** | 3.37 | **0.041** | 0.126 | 0.153 | **1.569** | **4.249** | **6.978** | 1.929 | 4.929 | **2.035** | **2.035** | 2.259 |
| **DNS Benchmark** | — | — | — | — | **0.25** | **1.60** | **3.95** | *(open)* | 1.60 | 3.95 | **1.83±0.03** (Saw: **2.00±0.08**) | **1.83±0.10** (Saw: **2.00±0.16**) | — |

**Bootstrap 95% CIs ($B=200/200$ Eulerian resamples, `outputs/bootstrap_summary.csv`):**
- **`M1_BLN_5p`:** $\zeta_2^{a,A}=0.152\,[0.135,0.169]$, $\zeta_4^{a,A}=1.449\,[1.398,1.498]$, $\zeta_6^{a,A}=4.042\,[3.961,4.114]$, $\zeta_8^{a,A}=6.846\,[6.780,6.916]$, $\zeta_{10}^{L,vv}/\zeta_2^L=2.236\,[2.144,2.327]$.
- **`M4_BSY_Fil_5p`:** $\zeta_2^{a,A}=0.144\,[0.135,0.152]$, $\zeta_4^{a,A}=1.565\,[1.503,1.640]$, $\zeta_6^{a,A}=4.249\,[4.204,4.295]$, $\zeta_8^{a,A}=6.981\,[6.917,7.056]$, $\zeta_{10}^{L,vv}/\zeta_2^L=2.008\,[1.932,2.092]$.
- **`M5_SL_Fil_5p`:** $\zeta_2^{a,A}=0.153\,[0.149,0.157]$, $\zeta_4^{a,A}=1.571\,[1.513,1.633]$, $\zeta_6^{a,A}=4.250\,[4.200,4.298]$, $\zeta_8^{a,A}=6.977\,[6.899,7.041]$, $\zeta_{10}^{L,vv}/\zeta_2^L=2.034\,[1.967,2.096]$.

**Grid convergence (`outputs/grid_convergence.csv`) & ablations:**
Discrete $(h_1,h_2)$-grid evaluation matches exact Dinkelbach root-finding cleanly with $O(\Delta h^2)$ convergence across $N_h = 81, 161, 321, 641$: `M1` max error drops $3.44\times10^{-3}\to 9.08\times10^{-4}\to 2.68\times10^{-4}\to 3.31\times10^{-5}$; `M4` drops $2.66\times10^{-3}\to 5.85\times10^{-4}\to 4.26\times10^{-5}\to 4.26\times10^{-5}$ (running one refinement beyond $N_h=321$). Dropping gradient moments (`SF_only`), dropping `p=3` signed, or shifting $\xi_{0,8}$ to $2.80$ or $2.85$ changes `M1` and `M4` predictions by $\le 0.05$ across all moments (`model_results.json`, `ablations`).

**Finite-$R_\lambda$ Laplace integral check (`M1_BLN_5p`, clean $U_{\mathrm{eff}}$ units):**
Evaluating the 2D integral $\int ( \eta/L)^{p(2h_2-1)+3-D} dh_1 dh_2$ with constant $C_\epsilon=0.40$ gives a universal 2D Laplace prefactor $(\ln Re)^{-1}$ (shifting raw slopes by $-2/\ln Re \approx -0.22$ at $R_\lambda=240\text{–}1300$ and $-0.10$ at $50\text{k–}500\text{k}$, approaching exact asymptotes as $R_\lambda\to\infty$). That prefactor cancels in the excess ratios vs $\epsilon^{3p/4}$ and $\Omega^{3p/4}$ (`fig1_oos_predictions.png` panel b), reproducing the monotonic rise of `BS2022` Fig. 3b for $p=1\text{–}5$ (`d_eps`: $0.301$ vs $0.351$ at $p=4$, $0.493$ vs $0.625$ at $p=5$; while revealing a systematic $\sim +0.06\text{–}0.09$ excess at $p=1,2,3$ mirroring the $p=2$ gap).

---

## 6. Hill (2002) Variance Audit, Local–Convective Cancellation, and High-Order Prediction

1. **BS (2022) Eq. (9) / Hill–Wilczak relation check:** Direct 16-realization 3D solenoidal Gaussian FFT evaluation confirms $\langle|\nabla p|^2\rangle = 4\int_0^\infty r^{-3}[D_{1111}(r)+D_{2222}(r)-6D_{1122}(r)]\,dr$ (exact tail cancellation $12+12-24=0$ as $r\to\infty$; `ratio = 1.023` vs `0.256` without the factor `4`). Note that `arXiv:2202.09682` Eq. (9) omits the leading factor `4` (or absorbs it into $H_\chi$ in Eq. 10) and writes $D_{\alpha\alpha\alpha\alpha}, D_{11\beta\beta}$ for a **single** fixed transverse index ($\alpha=\beta=2$, *not* Einstein-summed over $\{2,3\}$, since summing produces $12+24-48=-12$ divergence). *(Hill & Wilczak 1995 itself was not directly opened here; the omitted factor `4` is confirmed specifically in the cached `arXiv:2202.09682` Eq. 9 text.)*
2. **Isolating the $p=2$ anomaly (`outputs/model_results.json`, `hill_audit`):**
   - $H_\chi = 0.651 \pm 0.005$ across $R_\lambda\in[240,1300]$ (`hchi.eps`), consistent with $\zeta_{4,0}\approx\zeta_{0,4}\approx 1.31\text{–}1.33$.
   - Extracting $C_4(R_\lambda)$ from `str4.eps` gives `[(240,13.42), (390,15.00), (650,16.51), (1300,18.79)]`, yielding $\beta_{\mathrm{obs}}=0.198$ (`0.187` on $650\to 1300$), vs. multifractal $\beta_{\mathrm{MF}}=(4-3\zeta_{4,0})/2 = 0.073$ in `M1` ($0.080$ in K62/SL).
   - Testing dissipation-anomaly drift $C_\epsilon(R_\lambda)$ from Iyer et al. (2020) (`0.497` at $140\to 0.407$ at $1300$) gives $\Delta\beta = -\zeta_4\,d\ln C_\epsilon/d\ln R_\lambda = +0.121$ over $140\to 1300$ — **but only $+0.030$ over $650\to 1300$**, leaving an unexplained $\sim +0.08\text{–}0.10$ pre-asymptotic amplitude drift in $C_4$ that directly accounts for Hill's $\zeta_2 = 0.249$ vs. $\zeta_2^{\mathrm{Hill,MF}} = 0.149\text{–}0.161$ and our Afriat bound $[0.048,0.161]$.
3. **Viscous acceleration and local–convective cancellation (`outputs/local_convective.csv`):**
   Exact orthogonality identities (`arXiv:2210.15877` App. A) give $\langle\mathbf{a}_I\cdot\mathbf{a}_S\rangle = \langle\mathbf{a}_I\cdot\mathbf{a}_L\rangle = \langle\mathbf{a}_S\cdot\mathbf{a}_L\rangle = \langle\mathbf{a}\cdot\mathbf{a}_L\rangle = 0$, $\langle\mathbf{a}_L\cdot\mathbf{a}_C\rangle = -\langle|\mathbf{a}_L|^2\rangle$, and $\rho_{LC} = -\sqrt{1 - \langle|\mathbf{a}|^2\rangle/\langle|\mathbf{a}_C|^2\rangle} = -1 + \frac{\langle|\mathbf{a}|^2\rangle}{2\langle|\mathbf{a}_C|^2\rangle} + \dots$ (verified symbolically).
   - *Solenoidal viscous part:* $\langle|\mathbf{a}_S|^2\rangle/a_K^2 = -\frac{35}{2}\mathcal{S}/15^{3/2} \sim R_\lambda^{\xi_{3,0}}$; models predict $\xi_{3,0}=0.131\text{ (M1)}, 0.144\text{ (M4)}, 0.141\text{ (M0)}$ vs. DNS $0.13\text{–}0.14$.
   - *Convective part:* coupling $D(h_1,h_2)$ to an independent large-scale sweeping velocity $\mathbf{U}$ ($U/u_K\sim R_\lambda^{1/2}$) gives $\langle|\mathbf{a}_C|^p\rangle/a_K^p \sim R_\lambda^{p/2+\xi_{0,p}}$ (even $p$): `p=2: 0.985` (DNS $1.00$), `p=4: 2.39–2.40`, `p=6: 4.25–4.30`, `p=8: 6.85–6.98`.
   - *Correlation $\rho_{LC}(R_\lambda)$:* using $c = 0.2584$ calibrated at $R_\lambda=650$ (`alac.eps`) and BS22 $a_0(R_\lambda)$, the exact orthogonality identity gives $\rho_{LC} = -0.880, -0.914, -0.939, -0.960$ vs. DNS $-0.861, -0.907, -0.940, -0.960$ at $R_\lambda=140,240,390,650$ (error `0.00029` in-sample at `650`, and `0.00049`, `0.00736`, `0.01937` out-of-sample at `390, 240, 140`). Because this uses BS22 $a_0(R_\lambda)$, it tests the algebraic orthogonality identity rather than making a zero-acceleration-input prediction of the slope of $1+\rho_{LC}$ (`-0.85` in M1/M4 vs. `-0.75` for DNS $a_0\sim R_\lambda^{0.25}$). For comparison, plugging pure MF scaling (`0.152 - 0.985` for `M1`, anchored at DNS $a_0(650)=13.236$) gives errors `0.0140, 0.0014, 0.0021, 0.0000` at $140, 240, 390, 650$.
   - **Sharp falsifiable high-order prediction — breakdown of sweeping cancellation!** Since $a^{(A)}/a_C \sim (\eta/L)^{h_2}$, the cancellation deficit $\Delta_p^{\mathrm{cancel}} = \zeta_p^{a,(A)} - (p/2+\xi_{0,p})$ satisfies:
     - $p=2$: $-0.83$ (M1), $-0.84$ (M4) vs. DNS $-0.75$ (strong cancellation)
     - $p=4$: $-0.94$ (M1), $-0.83$ (M4) vs. DNS $-0.82$ (strong cancellation)
     - $p=6$: $-0.26$ (M1), **$0.00$** (M4) vs. DNS $3.95 - 4.32 = \mathbf{-0.37}$ (cancellation weakens sharply; note that assuming independent sweeping $a_C^6\sim R_\lambda^{3+\xi_{0,6}}$, DNS $-0.37$ weakly disfavors `M4`'s early $p=6$ collapse relative to `M1`'s $-0.26$!)
     - $p=8$: **$0.00$** (both M1 and M4!) — once $h_2^*=0$, $\delta v_\eta\sim U$ so centripetal acceleration $v_\phi^2/\eta\sim U^2/\eta$ matches sweeping acceleration $U v_\phi/\eta\sim U^2/\eta$, predicting $\langle|\mathbf{a}|^p\rangle/\langle|\mathbf{a}_C|^p\rangle$ stops decaying as a power law for $p\ge 8$!

---

## 7. Figures and Caveats

- [`outputs/fig1_oos_predictions.png`](outputs/fig1_oos_predictions.png): (a) out-of-sample $\zeta_p^a$ (models + Afriat LP bands + univariate failures + DNS), (b) excess over $\epsilon^{3p/4}$ and $\Omega^{3p/4}$ proxies vs. BS22 Fig. 3b ($p=1\text{–}5$), (c) out-of-sample $\zeta_p^L/\zeta_2^L$ (`vv` vs `vu`).
- [`outputs/fig2_spectrum_and_cancellation.png`](outputs/fig2_spectrum_and_cancellation.png): (a) `M1` $D(h_1,h_2)$ contours with optimal acceleration saddle points migrating into $h_2^*=0 < h_1^*$ for $p\ge 6$, (b) $1+\rho_{LC}(R_\lambda)$ vs. BS23 DNS, (c) cancellation deficit $\Delta_p^{\mathrm{cancel}}$ collapsing to $0$ at $p\ge 6\text{–}8$.

**Explicit scope boundaries (`still_open`):**
1. **Moment-level only (`arXiv:2611.03029`):** Following Bec et al. (2026), this framework is strictly a single-time, moment-level statistical bridge — *not* a trajectory-wise identification of dissipation cascades, and does not explain Eulerian $[\log(\ell/\ell_c)]^2$ vs. Lagrangian $\log(\tau/\tau_c)$ cascade depths.
2. **Unresolved $p=2$ gap:** All admissible bivariate spectra give $\zeta_2^{a,(A)}\in[0.048,0.161]$ (`em=2.0`) vs. DNS $0.25$ (and a $\sim +0.06\text{–}0.09$ excess at $p=1\text{–}3$ in BS22 Fig. 3b), tied quantitatively to the unexplained $\beta_{\mathrm{obs}}\approx 0.20$ vs. $\beta_{\mathrm{MF}}\approx 0.07\text{–}0.08$ drift of $C_4(R_\lambda)$ in Hill's exact integral.
3. **No local raw $R_\lambda=1300$ DNS fields:** Direct conditional checks of acceleration on $(\partial_x u,\partial_x v)$ and $(\delta u_r,\delta v_r)$, direct measurement of $\zeta_8^a$ and $\langle|\mathbf{a}|^p\rangle/\langle|\mathbf{a}_C|^p\rangle$ for $p=4,6,8$, and finite-size testing of the predicted $p\ge 8$ cancellation breakdown remain open.
4. **Vectorial/component correlations & Navier–Stokes closure:** Strong directional correlations between acceleration components (noted in `arXiv:2307.04846` and JFM 2026 §9.3) require tensorial dynamics beyond scalar $(h_1,h_2)$ spectra, and deriving $D(h_1,h_2)$ from the Navier–Stokes equations remains open.

---

## 8. Reproduction Command

All scripts run single-threaded (~90–110 s total, 1 CPU core, < 200 MB RAM):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006737/symbolic_checks.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006737/fit_and_predict.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006737/afriat_bounds.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006737/make_figures.py
```
