# PC-004946 — Partial Solution: Two-Loop Lattice-to-$\overline{\mathrm{MS}}$ Counterterms with $c_{6,3}$, Three-Loop Obstruction Analysis, and SMEFT Nucleation Benchmarks

> **Status / Scope (`partial` — NO `result.json` written yet):** This package solves the **missing theoretical matching prerequisite** flagged in `2510.26878` (`sec:conclusions`) for lattice bubble-nucleation simulations of 3D thermal SMEFT ($\mathrm{SU}(2)\times\mathrm{U}(1)$+Higgs+$c_{6,3}|\Phi|^6$), quantifies the resulting non-super-renormalizable 3-loop divergences, identifies a sign typo in `2510.26878` Appendix B (`app:g1`), and maps matched SMEFT benchmarks from `2601.05793`/`2512.05565` onto measured `PC-015641` (`su2higgs_v6.cpp`) lattice compute costs.
>
> **Explicitly still open:**
> 1. Uncomputed **irreducible** 3-loop gauge–sextic linear divergences $\mathcal{O}(c_{6,3}(g_3^2, g_3'^2)/a)$ (and 4-loop $\mathcal{O}(c_{6,3}^2/a^2)$) — absent in super-renormalizable theories, present here because $c_{6,3}$ is marginal in 3D.
> 2. The **continuum-extrapolated 3D $\mathrm{SU}(2)\times\mathrm{U}(1)$+Higgs+$c_{6,3}$ lattice bubble-nucleation simulation** itself (including real-time dynamical prefactor $A_{\rm dyn}$) and direct numerical comparison against $\mathcal{B}_0 + \mathcal{B}_1$.

---

## 1. Exact 1- and 2-Loop Lattice-to-$\overline{\mathrm{MS}}$ Counterterms with $c_{6,3}$

### Conventions
Following `2510.26878` (`eq:lagrangian3d`) and Laine & Rajantie (`hep-lat/9705003` Eq. (`eq:su2u1lL`)), the 3D EFT potential below the soft scale (after integrating out $W_0, B_0$) is
$$V_0(\Phi) = m_3^2\,|\Phi|^2 + \lambda_3\,|\Phi|^4 + c_{6,3}\,|\Phi|^6, \qquad |\Phi|^2 = \tfrac{1}{2}(\phi_0^2 + \phi_1^2 + \phi_2^2 + \phi_3^2),$$
with covariant derivative $D_i = \partial_i + i g_3 \frac{\sigma^a}{2} A_i^a + i g_3' \frac{1}{2} B_i$ and standard Wilson plaquette action for $\mathrm{SU}(2)$ and parameter-$\gamma$ plaquette for $\mathrm{U}(1)_Y$ ($\gamma=1$ compact, $\gamma\to\infty$ non-compact).
*(Sign mapping to `2601.05793`/`2512.05565`: $m_{3,\text{2510}}^2 = -m_{3,\text{2601}}^2$, while $\lambda_3 = -x g_3^2 < 0$, $c_{6,3} > 0$, and $x' \equiv g_3'^2/g_3^2$ match. Note also that `2510.26878` `sec:conclusions` writes $\Sigma_{2510} = 0.252731/a = \Sigma_{\text{Laine}}/(4\pi a) = I_a(0)$.)*

Because $|\Phi|^6$ is a pure non-derivative scalar operator, shifting $\phi_0 \to \varphi + \phi_0$ introduces **no** new gauge, ghost, or momentum-dependent vertices, and the scalar mass spectrum is
$$m_1^2(\varphi) = m_3^2 + 3\lambda_3\varphi^2 + \tfrac{15}{4}c_{6,3}\varphi^4, \qquad m_2^2(\varphi) = m_3^2 + \lambda_3\varphi^2 + \tfrac{3}{4}c_{6,3}\varphi^4,$$
with $\sum_{a=0}^3 m_a^2 = m_1^2 + 3m_2^2 = 4m_3^2 + 6\lambda_3\varphi^2 + 6c_{6,3}\varphi^4$. Every 1- and 2-loop lattice-minus-$\overline{\mathrm{MS}}$ difference (Feynman gauge $\xi=1$) reduces **exactly** to the known lattice constants of `hep-lat/9504001` and `hep-lat/9705003` (`contlatt.tex` L1195–1246, cross-checked by 3D FFT in [`verify_lattice_integrals_fft.py`](verify_lattice_integrals_fft.py)):
$$\Sigma = 3.175911535625,\quad I_a(0) = \frac{\Sigma}{4\pi a} = \frac{0.25273101}{a},\quad \zeta = 0.08849(1),\quad \delta = 1.942130(1),$$
$$\rho = -0.313964(1),\quad \kappa_1 = 0.958382(1),\quad \kappa_4 = 1.204295(1),\quad \kappa_2+\kappa_3 = 2(\delta+\rho)-\kappa_4 = 2.052037,$$
with $\frac{\Sigma^2}{4}-\delta = 0.579474$ and $\zeta + \frac{\Sigma^2}{4}-\delta = 0.66796(1)$. **No new 2-loop lattice integral arises.**

### Closed-form bare-to-$\overline{\mathrm{MS}}$ relations (RG-improved bare form)
Writing $L \equiv \ln\frac{6}{a\mu} + \zeta$, the bare lattice couplings $(m_L^2, \lambda_L, c_{6,L})$ matched to $\overline{\mathrm{MS}}$ couplings $(m_3^2(\mu), \lambda_3(\mu), c_{6,3}(\mu))$ through 2 loops are:

1. **Wave-function renormalization:**
   $$\delta Z_\Phi^L(\hbar) = 0, \qquad \delta Z_\Phi^L(\hbar^2)\big|_{c_{6,3}} = 0.$$

2. **Sextic coupling (2-loop pure scalar sunset `(sss)`):**
   $$c_{6,L} = c_{6,3}(\mu) + \frac{204\,c_{6,3}^2}{16\pi^2}\left(\ln\frac{6}{a\mu} + \zeta\right).$$

3. **Quartic coupling (1-loop tadpole + 2-loop `(sss)` and `(vs)+(vss)`):**
   $$\lambda_L = \lambda_3(\mu) - 12\,c_{6,L}\,I_a(0) - \frac{c_{6,3}}{16\pi^2}\left[\left(18 g_3^2 + 6 g_3'^2 - 96\lambda_3\right)\left(\ln\frac{6}{a\mu} + \zeta\right) + \left(18 g_3^2 + 6 g_3'^2\right)\left(\frac{\Sigma^2}{4} - \delta\right)\right].$$

4. **Mass parameter (1-loop + 2-loop sextic + 2-loop super-renormalizable from `hep-lat/9705003` Sec. 5.2):**
   $$m_L^2 = m_3^2(\mu) - \left(\tfrac{3}{2}g_3^2 + \tfrac{1}{2}g_3'^2 + 6\lambda_L\right)I_a(0) - 36\,c_{6,L}\,I_a(0)^2 + \delta m_L^2(\hbar^2)_{\text{sr}},$$
   $$\delta m_L^2(\hbar^2)_{\text{sr}} = -\frac{1}{16\pi^2}\Bigg[\left(\tfrac{51}{16}g_3^4 - \tfrac{9}{8}g_3^2 g_3'^2 - \tfrac{5}{16}g_3'^4 + 9\lambda_3 g_3^2 + 3\lambda_3 g_3'^2 - 12\lambda_3^2\right)L$$
   $$\qquad\qquad + 4.9941\,g_3^4 - 0.88600\,g_3^2 g_3'^2 + \left(0.00932 + \frac{1.66290}{\gamma^2}\right)g_3'^4 + 5.2153\,\lambda_3 g_3^2 + 1.7384\,\lambda_3 g_3'^2\Bigg].$$

*(When expanded in renormalized $\lambda_3(\mu)$ instead of bare $\lambda_L$, $(-6)(-12) - 36 = \mathbf{+36\,c_{6,3}\,I_a(0)^2 = +2.299427\,c_{6,3}/a^2}$, matching an independent $N=4$ normal-ordering derivation and the 4D thermal mass $\frac{1}{4}c_6 T^4 = 36 c_6 (T^2/12)^2$ in `2601.05793` App. A.2.)*

### Verification summary (all assertions pass, exit code 0)
- **SymPy diagram & normal-ordering checks** ([`derive_and_verify_counterterms.py`](derive_and_verify_counterterms.py), [`counterterm_results.json`](counterterm_results.json)):
  - Reproduces `hep-lat/9705003` Eq. (`pdpnum`) (`0.667964` vs `0.66796(1)`) and Eq. (`y`) (`4.99412`, `5.21526`, `1.73842`).
  - All $I_a(0)\cdot dI(m_i)$ terms (both $-m_i/(4\pi)$ and $-\xi_I a m_i^2/(4\pi)$) cancel identically between `(ss)` and `(s_m + s_lam)`.
  - `(sss)` reproduces `+12\lambda_3^2`, `+96 c_{6,3}\lambda_3`, and `+204 c_{6,3}^2` (`2510.26878` `eq:counterterms`).
  - Explicit $4\times 4$ real $\mathrm{SU}(2)\times\mathrm{U}(1)$ mass-eigenstate basis ($W^\pm, Z, \gamma$) gives $C_W + C_Z + C_\gamma = (\frac{3}{4}g_3^2 + \frac{1}{4}g_3'^2)\mathbf{1}_4$ — **zero** $g_3^2 g_3'^2$ cross term in $\delta\lambda_L$.
  - **All 6 SymPy RG-invariance checks equal 0 identically** ($\mu\frac{dc_{6,L}}{d\mu}\big|_{c_6^2}=0$, $\mu\frac{d\lambda_L}{d\mu}\big|_{I_a^0 c_6, I_a c_6^2}=0$, $\beta_{m_3^2}+\mu\frac{dm_L^2}{d\mu}\big|_{I_a^0}=0$, $\mu\frac{dm_L^2}{d\mu}\big|_{I_a c_6, I_a^2 c_6^2}=0$), with $\mu\frac{dm_L^2}{d\mu}\big|_{I_a c_6^2}$ purely 4-loop order.
- **Direct 3D lattice FFT verification of the finite $(\frac{\Sigma^2}{4}-\delta)$ term in $\delta\lambda_L$** ([`verify_lattice_integrals_fft.py`](verify_lattice_integrals_fft.py), [`lattice_fft_results.json`](lattice_fft_results.json)):
  - Exact lattice trigonometric identities for both `(vss)` ($J$) and `(vs)` ($K$) with distinct $m_a=0.17, m_b=0.23, m_T=0.29$ hold to machine precision ($|J-J_{\rm id}|=2.78\times 10^{-17}$, $|K-K_{\rm id}|=1.39\times 10^{-17}$).
  - Direct $N=64$ small-mass finite-difference extraction with distinct $(m_a, m_b=0.85 m_a, m_T=1.35 m_a)$ extrapolates as $ma\to 0$ to $\frac{\Sigma^2}{4}=2.5263$ (exact `2.5216`), $\delta=1.9466$ (exact `1.9421`), and $\frac{\Sigma^2}{4}-\delta = 0.5797$ (exact `0.5795`).
  - Resulting finite coefficients in $\delta\lambda_L$:
    - $c_{6,3} g_3^2$: $-18(\frac{\Sigma^2}{4}-\delta)/(16\pi^2) = \mathbf{-0.066052}$ (FFT: `-0.066079`, **0.04%** agreement).
    - $c_{6,3} g_3'^2$: $-6(\frac{\Sigma^2}{4}-\delta)/(16\pi^2) = \mathbf{-0.022017}$ (FFT: `-0.022026`, **0.04%** agreement).

---

## 2. Sign Typo Confirmed in `2510.26878` Appendix B (`app:g1`)

Source TeX lines `2510.26878/main.tex` L610–644 state the same convention $I_2^{-1} = 64\pi^2\epsilon$ and Lagrangian as `eq:counterterms` (L222–243), confirmed verbatim by exact same-sign $3:1$ matches for super-renormalizable $\delta m_3^2$ (`-9 g_3^2\lambda_3` vs `-3 g_3'^2\lambda`, matching `hep-lat/9705003` Sec. 5.2), `c_{\phi^4 D^2}^{(1)}\lambda` (`-42` vs `-14`), and `c_{\phi^2 W^2/B^2}\lambda` (`-72` vs `-24`). No sign convention difference in $g_3'$, $D_i\Phi$, or $I_2$ can flip the sign of $g_3'^2 > 0$.

Yet in the pure Abelian-type `(vss)` gauge-insertion terms (where $(C_2)_{aa} = \frac{3}{4}g_3^2 + \frac{1}{4}g_3'^2$ strictly enforces a positive $3:1$ ratio):
- L639 prints $I_2^{-1}\delta\lambda \supset \mathbf{+6\,c_{\phi^6} g_3'^2}$ vs L232 $-18\,c_{\phi^6} g_3^2$ $\longrightarrow$ **should be $-6\,c_{\phi^6} g_3'^2$**.
- L644 prints $I_2^{-1}\delta c_{\phi^6} \supset \mathbf{+10\,c_{\phi^8} g_3'^2}$ vs L243 $-30\,c_{\phi^8} g_3^2$ $\longrightarrow$ **should be $-10\,c_{\phi^8} g_3'^2$**.

*(Additional pattern verified in `#94`: `app:g1` also flips sign relative to the $3:1$ ratio with `eq:counterterms` in `c_{\phi^4 D^2}^{(1)} g_3'^2` at L625 [`-5/3` vs `+5`], L633 [`+3` vs `-9`], and L643 [`+33` vs `-99`] — unambiguous since $|\phi|^2\square|\phi|^2$ is a gauge singlet; `eq:counterterms` L241/243 has `g_2^2` for `g_3^2`, `app:g1` L640 writes `15/6` for `5/2`, and `app:rgb` L580 prints `-84` vs L354 `-114`.)*

---

## 3. Three-Loop Non-Super-Renormalizable Divergences & Basketball $B_3$

Because $c_{6,3}$ is marginal in 3D, divergences do **not** end at 2 loops:
- **Naive expansion in $\lambda_3(\mu)$ fails badly:** Dropping $-6\,\delta\lambda_L(\hbar^2)\,I_a(0)$ leaves a factorizable 3-loop $\frac{\ln(6/a\mu)}{a}$ mass shift of $+64.05\times 10^{-3}g_3^4$ (**$+27.0\%$ of $y$**) at $\Lambda=670, T=89.65, ag_3^2=0.25$, diverging to **$+65.5\%$ of $y$** at $ag_3^2=0.125$. Using **bare $\lambda_L$ and $c_{6,L}$** in Section 1 eliminates both $\frac{\ln(a\mu)}{a}$ divergences identically.
- **Irreducible pure-scalar 3-loop basketball** ($B_3 = a^4\sum_x G(x)^4$, SymPy-verified symmetry factors $\delta m_L^2 = +72 c_{6,3}\lambda_3 B_3/a$ and $\delta\lambda_L = +324 c_{6,3}^2 B_3/a$, zero $\delta m_L^2(c_{6,3}^2)$ at 3 loops):

| Lattice $N$ (massless periodic) | $B_3$ | $G(0)^4$ | $B_3 - G(0)^4$ |
|---:|---:|---:|---:|
| 32 | 0.0040127 | 0.0036430 | 0.0003698 |
| 48 | 0.0042330 | 0.0037844 | 0.0004485 |
| 64 | 0.0043539 | 0.0038567 | 0.0004972 |
| 80 | 0.0044312 | 0.0039006 | 0.0005306 |
| 96 | 0.0044852 | 0.0039300 | 0.0005552 |

  Small-mass infinite-volume extrapolation ($N=96$, $ma \in [0.08, 0.25]$, $ma\,N \ge 7.7$) gives **$B_3(0) = 0.004824/a$** ($G_\infty(0)^4 = 0.004080$, non-local $= 0.000744$), with fitted $ma\ln(ma)$ slope `+0.001967` vs analytic $+4/(64\pi^3) = +0.002016$ (2.4% match; independently cross-checked in `#94` at $N=128$: $0.004820/a$, slope `0.001938`, and 4-param $N=96$: $0.004817/a$).
  At $\Lambda=670, T=89.65, ag_3^2=0.25$ (note `derive_and_verify_counterterms.py` uses `B3 = 0.004826` from the earlier $N=80$ fit vs `0.004824` at $N=96$, a $0.04\%$ difference): $\delta y_{\text{bsk}} = -0.00318$ (**$-1.34\%$** of $y=0.2371$) and $\delta(\lambda/g_3^2)_{\text{bsk}} = +0.001342$ (**$+0.86\%$** of $x=0.1561$).
- **Remaining uncomputed irreducible 3-loop terms:** $\mathcal{O}(c_{6,3}(g_3^2, g_3'^2)/a)$ (same parametric size as the finite factorizable term $+0.00648 g_3^4$, i.e. **few-% of $y$** at $ag_3^2=0.25$), which grow as $1/a$ as $a\to 0$.

---

## 4. Counterterm Hierarchy at Matched SMEFT Benchmarks

Representative table at $\Lambda = 670\text{ GeV}, T = 89.65\text{ GeV}$ (ultrasoft, $\mu=g_3^2$, $x=0.1561, y=0.2371, x'=0.3097, c_{6,3}=0.01465$; full 4-benchmark tables in [`counterterm_results.json`](counterterm_results.json)):

| $ag_3^2$ | $\delta\lambda_L^{(1)}/g_3^2$ | $\delta\lambda_L^{(2,\text{log})}/g_3^2$ | $\delta\lambda_L^{(2,\text{fin})}/g_3^2$ | $\delta c_{6,L}^{(2)}/c_{6,3}$ | $\delta m_L^{2(2,c_6)}/g_3^4$ | $\delta m_L^{2(3,\text{fac,log})}/g_3^4$ (% $y$) | $\delta m_L^{2(3,\text{bsk})}/g_3^4$ (% $y$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.125 | $-0.35544$ | $-0.012800$ | $-0.001068$ | $+7.494\%$ | $+2.1559$ | $+0.15528$ ($+65.5\%$) | $-0.00636$ ($-2.68\%$) |
| 0.250 | $-0.17772$ | $-0.010559$ | $-0.001068$ | $+6.182\%$ | $+0.5390$ | $+0.06405$ ($+27.0\%$) | $-0.00318$ ($-1.34\%$) |
| 0.350 | $-0.12694$ | $-0.009472$ | $-0.001068$ | $+5.545\%$ | $+0.2750$ | $+0.04104$ ($+17.3\%$) | $-0.00227$ ($-0.96\%$) |
| 0.500 | $-0.08886$ | $-0.008319$ | $-0.001068$ | $+4.870\%$ | $+0.1347$ | $+0.02523$ ($+10.6\%$) | $-0.00159$ ($-0.67\%$) |

---

## 5. Matched SMEFT Bounce Benchmarks & Compute Feasibility

Computed in [`smeft_benchmarks.py`](smeft_benchmarks.py) ([`smeft_benchmark_results.json`](smeft_benchmark_results.json)) from `2601.05793` App. A.2 (tree-level 4D matching from PDG central inputs, $\bar\mu=T, \bar\mu_3=g^2 T$; 1-loop 4D pole matching in `2601.05793` shifts $T_c$ upward by $\sim 4$–$9$ GeV) and `2512.05565` Eqs. (`eq:B0`), (`eq:B1`), (`znlo`). Verified: `2601.05793` L1490 $\xi\to 0$ equals `2512.05565` $Z_{\rm NLO} = -\frac{11(2g+\sqrt{g^2+g'^2})}{48\pi\phi}$ identically, and $|\mathcal{B}(\xi=1)-\mathcal{B}(\xi=0)| = 3.54\times 10^{-5}$ at $(\Lambda=570, T=75)$. *(Note: `smeft_benchmarks.py`'s `dx=0.02` shooting step leaves a benign $\sim 0.06\%$ [$-0.024$ to $-0.044$] tail-cutoff offset in $\mathcal{B}_{1,Z}$ relative to `solve_ivp` `rtol=1e-12` in `#94`, e.g. at $(\Lambda=670, T=89.65)$: exact $\mathcal{B}=44.827$ vs `44.853`, `noU1`: `51.837` vs `51.863`.)*

| Benchmark (ultrasoft) | $x$ | $y$ | $c_{6,3}$ | $\mathcal{B}_0$ | $\mathcal{B}_1$ | $\mathcal{B}_0+\mathcal{B}_1$ | $g_3'=0$: $\mathcal{B}_0,\mathcal{B}_1,\mathcal{B}$ (shift) | $R_b g_3^2$ | $m_W/g_3^2$ | $m_h/g_3^2$ | $ag_3^2\le$ ($am\le 0.5$) | $N_s\ge$ |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| $\Lambda=570, T=58.88$ ($T_c=82.88$) | 0.3439 | 2.4207 | 0.00712 | 205.4 | $-40.2$ | 165.2 | $211.1, -39.5, 171.6$ ($+3.9\%$) | 1.25 | 3.82 | 5.76 | 0.087 | 86 |
| $\Lambda=600, T=71.19$ ($T_c=87.19$) | 0.2765 | 1.1498 | 0.01031 | 171.9 | $-44.1$ | 127.7 | $179.8, -43.9, 136.0$ ($+6.4\%$) | 1.84 | 2.86 | 3.94 | 0.127 | 87 |
| $\Lambda=670, T=93.65$ ($T_c=97.65$) | 0.1520 | 0.3487 | 0.01610 | 238.8 | $-79.9$ | 158.9 | $290.2, -87.8, 202.4$ ($+27.3\%$) | 5.16 | 1.72 | 1.84 | 0.271 | 114 |
| $\Lambda=670, T=89.65$ ($T_c=97.65$) | 0.1561 | 0.2370 | 0.01465 | 80.4 | $-35.6$ | **44.9** | $87.1, -35.2, \mathbf{51.9}$ ($+15.6\%$) | 2.86 | 1.90 | 2.20 | 0.227 | 76 |
| $\Lambda=700, T=96.84$ ($T_c=101.84$) | 0.1145 | 0.1416 | 0.01618 | 73.9 | $-37.2$ | **36.7** | $83.2, -36.9, \mathbf{46.3}$ ($+26.4\%$) | 3.80 | 1.59 | 1.69 | 0.296 | 77 |

*(Measured `submission/PC-015641/su2higgs_v6.cpp` throughput from `.tmp/PC-015641/*.log`: $\approx 1.30\times 10^{-3}\text{ ms/(site}\cdot\text{sweep)}$ uncontended — `L=16`: 5.3 ms/sw [2.7 min/30k], `L=24`: 18.0 ms/sw [9.0 min/30k], proj. `L=32`: 42.6 ms/sw [21.3 min/30k], `L=48`: 143.8 ms/sw [71.9 min/30k], `L=64`: 340.8 ms/sw [170.4 min/30k], `L=72`: 485.2 ms/sw [242.6 min/30k].)*

- **Full continuum $\mathrm{SU}(2)\times\mathrm{U}(1)$+sextic at $T_n$ ($\mathcal{B}\sim 140$, incl. $A_{\rm dyn}$):** **150–400+ core-hours** (infeasible in 8–18 core-hours).
- **Continuum reduced-barrier ($\mathcal{B}\sim 45$–$52$, $L=36, 52, 72$):** **40–100 core-hours** (infeasible in 8–18 core-hours).
- **Optional coarse 2-spacing pilot (deferred until `PC-015641` and `PC-015639` finish):** Pure $\mathrm{SU}(2)$+Higgs+sextic ($g_3'=0$, no $A_{\rm dyn}$) at $\Lambda=670, T=89.65$ ($\mathcal{B}_0+\mathcal{B}_1|_{g_3'=0}=51.9$ vs $\mathcal{B}_0=87.1$, `L=32, 48`, $ag_3^2=0.50, 0.35$) fits ~75–90 min on 8–12 cores, with $am_W=0.95, 0.66$ and $am_h=1.10, 0.77$ coarse. Lattice dictionary for extending `su2higgs_v6.cpp`: $\beta_G = \frac{4}{a g_3^2}$, $\beta_R = -\frac{x_L \beta_H^2}{\beta_G} < 0$, $\beta_6 = \frac{c_{6,L}\beta_H^3}{8} > 0$, $\frac{2}{\beta_H} = 6 + a^2 m_L^2 + \frac{4\beta_R}{\beta_H}$ ($|\Phi_c|^2 = \frac{\beta_H}{2a}R^2$). *(Note: `su2higgs_v6.cpp:468` enforces `beta_R > 0`, so any future sextic pilot must replace the local Higgs radial proposal/overrelaxation solver to handle $\beta_R < 0, \beta_6 > 0$.)*

---

## Files in `submission/PC-004946/`
- [`solution.md`](solution.md) — this document.
- [`derive_and_verify_counterterms.py`](derive_and_verify_counterterms.py) $\to$ [`counterterm_results.json`](counterterm_results.json).
- [`verify_lattice_integrals_fft.py`](verify_lattice_integrals_fft.py) $\to$ [`lattice_fft_results.json`](lattice_fft_results.json).
- [`smeft_benchmarks.py`](smeft_benchmarks.py) $\to$ [`smeft_benchmark_results.json`](smeft_benchmark_results.json).

All scripts are standalone (zero `.tmp/` imports), run on **1 CPU core** (`OMP_NUM_THREADS=1`), and exit with code 0.
