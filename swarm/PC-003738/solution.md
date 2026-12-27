# PC-003738: Infrared Fixed Points of Three-Dimensional $\phi^6$ Chiral Sigma Models ($N_f \ge 3$)

**Verdict (scoped to tested $d=3$ polynomial FRG truncations and non-exhaustive finite-box searches):** **`result` — Negative (within tracked branches and searched boxes).**  
Across the tested $d=3$ FRG polynomial truncations of the massless $SU(N_f)_L\times SU(N_f)_R$ chiral sigma model (complete Hilbert bases through $\mathcal{O}(\Phi^6)$ and $\mathcal{O}(\Phi^8)$, anomaly-free $\mathcal{O}(\Phi^{10})$ control, LPA and single-$Z_k$ LPA' at $\Phi=0$ and $\Phi=\sigma_0 T_0$, a 3-operator $\mathcal{O}(\partial^2\Phi^4)$ subspace, and Litim and smooth exponential regulators), **no physical, bounded-from-below, truncation-stable critical fixed point with exactly one symmetry-preserving relevant direction ($\mathrm{RD}_{\rm full}=1$) was found for $N_f=3$ or $N_f=4$ starting from $U(1)_A$-broken actions among the fixed points tracked by continuation or found in our multi-start Sobol searches.** Specifically:
- **Direct multi-start Sobol searches (non-exhaustive, finite-box, 11,008 starts total in `comprehensive_searches.py`)** were carried out for $N_f=3,4$ in **$\mathcal{O}(\Phi^6)$ Litim LPA** (2048 starts/flavor), **$\mathcal{O}(\Phi^6)$ Litim LPA'(`zero`)** ($N_f=3$, 1024 starts), **$\mathcal{O}(\Phi^6)$ Litim LPA'(`min`)** (1024 starts/flavor, also fixed in `run_parts2345.py` Part 5), **$\mathcal{O}(\Phi^6)$ smooth-exponential LPA** (512 starts/flavor), **full 16-coupling axial-breaking $\mathcal{O}(\Phi^8)$ Litim LPA** (1024 starts/flavor), **full 16-coupling axial-breaking $\mathcal{O}(\Phi^8)$ Litim LPA'(`min`)** (256 starts/flavor), and **full 16-coupling axial-breaking $\mathcal{O}(\Phi^8)$ Litim LPA'(`zero`)** ($N_f=3$, 256 starts). These searches recover **100%** of the known published $\mathcal{O}(\Phi^6)$ fixed points ($9/9$ for $N_f=3$ including $A_{1*}^3$ and $A_{II,3*}^3$; $4/4$ for $N_f=4$ including $A_2^4$) and **100%** of the previously known $\mathcal{O}(\Phi^8)$ Litim LPA ($6/6$ for $N_f=3$, $5/5$ for $N_f=4$) and LPA'(`min`) ($3/3$ for $N_f=3$, $1/1$ for $N_f=4$) points (`1/2` in the 256-start $N_f=3$ $\mathcal{O}(\Phi^8)$ `LPA'(zero)` run).
- **Continuation-only tests (no direct multi-start search):** $\mathcal{O}(\Phi^6)$ smooth-exponential LPA'(`zero`/`min`), the 3-operator $\mathcal{O}(\partial^2\Phi^4)$ $(Z_1,Z_2,Y_1)$ subspace, $\mathcal{O}(\Phi^{10})$ anomaly-free LPA, and $N_f\ge 5$ (beyond 40-start anomaly-free $\mathcal{O}(\Phi^8)$ searches).
- **None of our finite-box multi-start searches is exhaustive** and none rules out fixed points outside the searched boxes, missed basins, non-polynomial potentials, or fuller derivative expansions.

Moreover, our full-coupling-space stability audit of `arXiv:2404.00554` (Fejős & Hatsuda, PRD 110, 016021 (2024)) **overturns its headline $\mathcal{O}(\Phi^6)$ LPA claim** that the "flavor-continuous" fixed points $\tilde{C}_1^{N_f}$ have $\mathrm{RD}=1$ for $N_f \ge 5$ (and $U(N_f)\times U(N_f)$ for $N_f\ge 2$): evaluating the true full stability matrix $\omega_{ij}=\partial\beta_i/\partial\bar g_j$ (instead of the Papenbrock–Wetterich Schur complement) reveals a **complex-conjugate pair of relevant spiral eigendirections** yielding $\mathrm{RD}_{\rm full}=3$ (anomaly-free $\mathrm{RD}_{\rm af}=3$) for $\tilde{C}_1^{N_f}$ across **all** $N_f = 5, 6, 8, 10, 15, 20, 30, 50, 100, 200, 500, 1000$, and $\mathrm{RD}_{\rm full}=4$ ($\mathrm{RD}_{\rm af}=3, \mathrm{RD}_{\rm an}=1$) for $\tilde{C}_2^4$ (Litim regulator), while $A_{1*}^3$ has $\mathrm{RD}_{\rm full}=3$ (not $1*$). At $N_f=6$, the marginal KMT coupling $\bar a$ is strictly irrelevant ($\omega_{aa}=+1.542101$) at $\tilde{C}_1^6$, so the failure at $\tilde{C}_1^6$ comes entirely from the anomaly-free spiral pair $-0.176434 \pm 1.422962\,i$.

We also report:
1. A **real typo in Supplemental Material `Nf_5.nb`** of `arXiv:2404.00554v3` (`betaM2 := -M2 - ...` instead of `-2*M2 - ...`, though Table III of the paper used the correct `-2*M2`).
2. **Global sextic unboundedness** ($\min_{I_1=1} \mathcal{V}_6(\Phi) < 0$) at $A_4^3, A_{I,2*}^3, A_{III,3*}^3, A_{IV,4*}^3, A_{V,4*}^3, A_2^4, A_3^5$.
3. **Strong regulator sensitivity** at $N_f=4$: with the smooth exponential regulator $r(y)=1/(e^y-1)$, $\tilde{C}_2^4$'s spiral pair flips sign from $-0.1501\pm 2.8490\,i$ (Litim, $\mathrm{RD}_{\rm full}=4, \mathrm{RD}_{\rm af}=3$) to $+0.1862\pm 4.2450\,i$ (exp, $\mathrm{RD}_{\rm full}=2, \mathrm{RD}_{\rm af}=1, \mathrm{RD}_{\rm an}=1$), while axial breaking remains relevant ($\mathrm{RD}_{\rm an}=1$). At $N_f=5,6$, $\tilde{C}_1^{5,6}$ remain $\mathrm{RD}_{\rm full}=3$ ($\mathrm{RD}_{\rm af}=3, \mathrm{RD}_{\rm an}=0$) with shifted real parts ($-0.0418, -0.0623$).
4. **Spurious $\mathrm{RD}_{\rm full}=1$ $\mathcal{O}(\Phi^6)$ artifacts audited and ruled out:** (a) the large-$\eta$ $N_f=3$ Litim LPA' fixed point **`FP#7`** ($\eta_\pi=0.429$, $\eta_0=0.558$, $\mathrm{RD}_{\rm full}=1$, $V_{6,\min}=+0.263$; absent in LPA via a saddle-node fold at $\xi=0.775$, saddle point in `LPA'(min)`, disappears at $\mathcal{O}(\Phi^8)$); and (b) two newly found **near-pole smooth-exponential $N_f=4$ $\mathcal{O}(\Phi^6)$ LPA roots** at $\bar m^2=-0.9799$ (`#0`, $\mathrm{RD}_{\rm af}=0, \mathrm{RD}_{\rm an}=1$, $\nu_{\rm eff}=0.063$, folds at $\zeta=0.9969$ toward Litim, lost at $\xi=0.05$ in exp `LPA'(min)` and at $\xi_8=0$ toward $\mathcal{O}(\Phi^8)$) and $\bar m^2=-0.9708$ (`#1`, $\bar a=-0.1445$, $\nu_{\rm eff}=0.111$, folds at $\zeta=0.9947$ toward Litim and at $\xi_8=0.0003$ toward $\mathcal{O}(\Phi^8)$).
5. **Breakdown of $\tilde{C}^{N_f}$ and full axial-breaking $\mathcal{O}(\Phi^8)$ searches:** under homotopy continuation $\xi_8\in[0,1]$ from $\mathcal{O}(\Phi^6)$ to $\mathcal{O}(\Phi^8)$ (16 couplings for $N_f=3,4$; 13 for $N_f=5,6$), every $\tilde{C}^{N_f}$ branch loses continuity and collapses into $O(2N_f^2)$. Across all direct $\mathcal{O}(\Phi^8)$ searches — both the 40-start anomaly-free searches ($N_f=3..6$, 15 $G_2\neq 0$ FPs, all unbounded with $\mathrm{RD}_{\rm full}\ge 3$) and the full 16-coupling axial-breaking Sobol searches for $N_f=3,4$ in LPA (20 and 17 nontrivial FPs, incl. 14 and 5 axial-breaking), LPA'(`min`) (17 and 17 nontrivial, incl. 11 and 6 axial-breaking), and $N_f=3$ LPA'(`zero`) (12 nontrivial, incl. 9 axial-breaking) — **every nontrivial $\mathcal{O}(\Phi^8)$ fixed point found has $\mathrm{RD}_{\rm full}\ge 3$** (and the two new bounded $\mathrm{RD}_{\rm full}=4$ LPA roots are truncation-induced branches lost at $\xi_8=0.194, 0.325$).

---

## 1. Setup, Conventions, and Exact Invariant Bases

Following Fejős & Hatsuda (`arXiv:2404.00554v3`), the $N_f\times N_f$ complex order parameter is $\Phi = (s_a+i\pi_a)T_a$ with $U(N_f)$ generators normalized by $\mathrm{Tr}(T_a T_b)=\delta_{ab}/2$, and the $\mathcal{O}(\partial^2)$ effective average action in $d=3$ is
$$\Gamma_k[\Phi] = \int d^3x \left[ Z_k\,\mathrm{Tr}(\partial_i\Phi^\dagger\partial_i\Phi) + \mathcal{V}_k(\Phi) \right], \qquad \eta = -k\partial_k\ln Z_k.$$
Parity-even $SU(N_f)_L\times SU(N_f)_R$ invariants are generated algebraically freely by the elementary symmetric polynomials $e_1,\dots,e_{N_f}$ of the singular values squared $r_i$ of $\Phi$ (degrees $2,4,\dots,2N_f$) and $I_{\det}=\det\Phi^\dagger+\det\Phi$ (degree $N_f$; note the parity-odd combination $\tilde I_{\det}=i(\det\Phi^\dagger-\det\Phi)$ satisfies $\tilde I_{\det}^2 = 4e_{N_f}-I_{\det}^2$). Hence the exact Hilbert series is
$$H_{\rm even}(t) = \frac{1}{(1-t^{N_f})\prod_{k=1}^{N_f}(1-t^{2k})},$$
verified in `frg_engine.py` and `jet_frg.py`:

| $N_f$ | deg $\le 4$ | deg $\le 6$ | deg $\le 8$ | deg $\le 10$ (AF only) |
|---|---|---|---|---|
| 3 | 4 | **9** ($m^2,g_1,g_2,a,b,\lambda_1,\lambda_2,g_3,a_2$) | **16** ($+I_1^2 I_{\det}, I_2 I_{\det}, I_1^4, I_1^2 I_2, I_2^2, I_1 I_3, I_1 I_{\det}^2$) | 15 |
| 4 | 4 | **8** ($m^2,g_1,g_2,a,b,\lambda_1,\lambda_2,g_3$) | **16** ($+I_1^4, I_1^2 I_2, I_2^2, I_1 I_3, I_4, I_1^2 I_{\det}, I_2 I_{\det}, I_{\det}^2$) | 17 |
| 5 | 3 | **7** ($m^2,g_1,g_2,a,\lambda_1,\lambda_2,g_3$) | **13** ($+I_1 I_{\det}, I_1^4, I_1^2 I_2, I_2^2, I_1 I_3, I_4$) | 18 |
| 6 | 3 | **7** ($m^2,g_1,g_2,a,\lambda_1,\lambda_2,g_3$) | **13** ($+I_1 I_{\det}, I_1^4, I_1^2 I_2, I_2^2, I_1 I_3, I_4$) | 18 |

With the Litim regulator $R_k(q)=Z_k(k^2-q^2)\Theta(k^2-q^2)$ and dimensionless couplings $\bar c_n = c_n Z_k^{-n/2} k^{n/2-3}$, the exact $d=3$ Wetterich potential flow is
$$k\partial_k \bar{\mathcal{V}}\big|_{\bar\phi} = -3\bar{\mathcal{V}} + \frac{1+\eta}{2}\bar\phi_I\frac{\partial\bar{\mathcal{V}}}{\partial\bar\phi_I} + \frac{1-\eta/5}{6\pi^2}\,\mathrm{tr}\!\left[(1+\bar{\mathcal{V}}'')^{-1}\right].$$
So every degree-$n$ coupling gets tree-level scaling $(\frac{n-6}{2}+\frac{n}{2}\eta)\bar c_n$ and loop factor $(1-\eta/5)$.

### Independent Derivation & `Nf_5.nb` Typo Verification
Using the block-diagonalized Hessian at $\Phi = e^{i\theta_{\det}/N_f}\mathrm{diag}(x_1,\dots,x_{N_f})/\sqrt{2}$ (where $\theta_{\det}=\pi/2$ cleanly decouples $I_{\det}^2$ from $e_{N_f}(r)$ via $I_{\det}\to -2\,\mathrm{Im}\det$), we independently re-derived all $\mathcal{O}(\Phi^6)$ beta functions (`frg_engine.py`, `jet_frg.py`, cross-checked against `frg_2404.py` parsing `data/Nf_3.nb`–`Nf_6.nb`):
- Exact symbolic comparison (`frg_engine.py` vs `data/Nf_3.nb`–`Nf_6.nb`):
  - $N_f=3$: all **9/9** (including all anomalous terms) match `Nf_3.nb` with diff $= 0$.
  - $N_f=4$: all **8/8** match `Nf_4.nb` with diff $= 0$.
  - $N_f=5$: **6/7** match `Nf_5.nb` with diff $= 0$; **`betaM2`: ours $-$ `Nf_5.nb` $= -M_2$**. `Nf_5.nb` in `arXiv:2404.00554v3` contains a typo (`-M2` instead of `-2*M2`). Solving the buggy notebook moves $\tilde C_1^5$ to `(-0.53015, 0.07593, -0.05031, 0)`, whereas fixing `-M2 -> -2*M2` reproduces `2404.00554` Table III `(-0.36068, 0.19128, -0.12675, 0)` exactly.
  - $N_f=6$: all **7/7** anomaly-free limits match Eq. (17) with diff $= 0$.
- Recursive matrix-jet engine (`jet_frg.py`) verified against `Nf_3.nb`–`Nf_6.nb` (with `Nf_5` fix): max abs diff `8.33e-16` ($N_f=3$), `1.69e-14` ($N_f=4$), `9.69e-15` ($N_f=5$), `2.67e-14` ($N_f=6$); nonzero $\eta=0.07$ LPA' diff $\le 3.24\times 10^{-14}$; block Hessian vs full $2N_f^2\times 2N_f^2$ FD Hessian at $\mathcal{O}(\Phi^8)$ matches to `4.37e-7` ($N_f=3$) and `4.81e-7` ($N_f=4$) (FD step error at $\epsilon=10^{-4}$); truncating degree-7/8 couplings in $\mathcal{O}(\Phi^8)$ recovers $\mathcal{O}(\Phi^6)$ to `0.00e+00`. The batched NumPy accelerator `FastJet` in `comprehensive_searches.py` matches `JetFRG.eval_betas` to $< 10^{-12}$ relative error across all tested $(N_f, D, \text{regulator})$ combinations.

---

## 2. Marginal-Direction Stability Audit of `arXiv:2404.00554` $\mathcal{O}(\Phi^6)$ LPA

`2404.00554` Sec. IV eliminates the marginal couplings analytically ($\beta_{\rm marg}=0$) and reports eigenvalues of the Papenbrock–Wetterich Schur complement $J_{\rm red}=J_{rr}-J_{rm}J_{mm}^{-1}J_{mr}$. However, linear stability of the actual RG flow $k\partial_k\bar g=\beta(\bar g)$ is governed by the **full Jacobian** $J_{\rm full}=\partial\beta/\partial\bar g$. Positive eigenvalues of $J_{mm}$ do **not** guarantee that $J_{\rm red}$ and $J_{\rm full}$ have the same count of relevant directions ($\mathrm{Re}\,\omega<0$); only the parity matches when $\det J_{mm}>0$.

All fixed points below were polished in **40-digit `mpmath`** (`audit_lpa_2404.py`, residuals $\le 10^{-38}$). Global sextic boundedness $V_{6,\min}\equiv\min_{I_1=1}\mathcal{V}_6(\Phi)$ was computed over singular values $r_i\ge 0, \sum r_i=1$ and $\cos\theta\in[-1,1]$ (Dirichlet sampling + corner/best-point Nelder–Mead).

| $N_f$ | FP | $\bar m^2$ | $\bar g_1$ | $\bar g_2$ | $\bar a$ | $\mathrm{RD}_{\rm red}$ | $\mathrm{RD}_{\rm full}$ ($\mathrm{af},\mathrm{an}$) | Key Full-Space Eigenvalue(s) | $V_{6,\min}$ |
|---|---|---|---|---|---|---|---|---|---|
| 3 | $O(18)$ | $-0.31496$ | $+0.43763$ | $0$ | $0$ | 3 | 3 (2, 1) | $-1.5057$ [an], $-1.2736, -0.9043$ | $+0.2563$ |
| 3 | $\tilde C_2^3$ | $-0.38262$ | $+0.59726$ | $-0.62042$ | $0$ | 2 | **2** (1, 1) | $-1.1181, -0.7301$ [an], $+0.3546\pm 4.2880i$ | $+0.3901$ |
| 3 | $A_{1*}^3$ | $-0.41126$ | $+0.73099$ | $-0.88199$ | $-0.46585$ | $1*$ | **3** | $-0.9535, \mathbf{-0.3675\pm 4.8902i}$ | $+0.5824$ |
| 3 | $A_4^3$ | $-0.01786$ | $+0.09163$ | $-0.14148$ | $-0.11900$ | 4 | **5** | $-2.0171,\dots,-0.5122$ | **$-0.1783$** |
| 3 | $A_{I,2*}^3$ | $+0.37351$ | $+1.99157$ | $-6.25259$ | $-4.06874$ | 2* | **4** | $-7.5560, -4.7456\pm 0.2248i, -1.7371$ | **$-2.3872$** |
| 3 | $A_{II,3*}^3$ | $-0.03242$ | $+1.30564$ | $-2.77284$ | $-1.51808$ | 3* | **4** | $-3.4829\pm 1.6202i, -1.5352\pm 1.1946i$ | $+0.4682$ |
| 3 | $A_{III,3*}^3$ | $+0.28064$ | $+1.31444$ | $-5.19186$ | $-2.87708$ | 3* | **5** | $-6.9777, -3.4802\pm 1.4025i,\dots$ | **$-1.1939$** |
| 3 | $A_{IV,4*}^3$ | $+0.02024$ | $-0.02433$ | $-0.13143$ | $-0.12344$ | 4* | **6** | $-2.1202,\dots,-0.2380$ | **$-0.4496$** |
| 3 | $A_{V,4*}^3$ | $-0.02840$ | $+0.09568$ | $-0.05120$ | $-0.11338$ | 4* | 4 | $-2.0139,\dots,-1.0084$ | **$-0.1690$** |
| 4 | $O(32)$ | $-0.32940$ | $+0.25800$ | $0$ | $0$ | 3 | 3 (2, 1) | $-1.2391, -1.0518$ [af], $-1.0518$ [an] | $+0.0834$ |
| 4 | $\tilde C_2^4$ | $-0.38129$ | $+0.31042$ | $-0.25480$ | $0$ | 2 | **4** (3, 1) | $-1.1399, -0.5278$ [an], $\mathbf{-0.1501\pm 2.8490i}$ | $+0.0904$ |
| 4 | $\tilde A_2^4$ | $-0.40273$ | $+0.21168$ | $+0.17473$ | $-0.73657$ | 2 | **2** | $-1.0968, -0.3134, +0.0526\pm 3.3954i$ | $+0.1005$ |
| 4 | $A_2^4$ | $-0.34949$ | $+0.63992$ | $-1.73326$ | $-3.82052$ | 2 | **3** | $\mathbf{-15.4987\pm 2.1957i}, -1.0182$ | **$-2.1999$** |
| 5 | $O(50)$ | $-0.33387$ | $+0.16871$ | $0$ | $0$ | 2 | 2 (2, 0) | $-1.2288, -1.0924$; $\omega_{aa}=+0.2711$ | $+0.0338$ |
| 5 | $\tilde C_1^5$ | $-0.36068$ | $+0.19128$ | $-0.12675$ | $0$ | 1 | **3** (3, 0) | $-1.1854, \mathbf{-0.2035\pm 1.9061i}$; $\omega_{aa}=+1.2753$ | $+0.0324$ |
| 5 | $A_3^5$ | $-0.17023$ | $+0.14387$ | $-0.05631$ | $-2.79735$ | 3 | 3 | $-2.7947, -1.7517, -0.5694$ | **$-0.3318$** |
| 6 | $O(72)$ | $-0.33516$ | $+0.11855$ | $0$ | $0$ | 2 | 2 (2, 0) | $-1.2261, -1.0962$; $\omega_{aa}=+0.8175$ | $+0.0161$ |
| 6 | $\tilde C_1^6$ | $-0.34848$ | $+0.12934$ | $-0.06954$ | $0$ | 1 | **3** (3, 0) | $-1.2072, \mathbf{-0.1764\pm 1.4230i}$; $\omega_{aa}=+1.5421$ | $+0.0136$ |
| 6 | $B_2^6$ | $+0.40276$ | $-1.23414$ | $+3.80527$ | $0$ | 2 | **4** (3, 1) | $-5.7704, -4.1652$ [an], $-3.2925, -2.2779$ | $+0.9349$ |
| 6 | $C_1^6$ | $+1.09084$ | $-6.45942$ | $+16.76628$ | $0$ | 1 | **5** (4, 1) | $-10.8166, -5.7687$ [an], $-3.2240\pm 0.4096i, -0.0584$ | $+13.2050$ |
| 10 | $\tilde C_1^{10}$ | $-0.33641$ | $+0.04467$ | $-0.01267$ | — | 1 | **3** | $-1.2259, \mathbf{-0.0919\pm 0.7621i}$ | $+0.00141$ |
| 20 | $\tilde C_1^{20}$ | $-0.33393$ | $+0.01101$ | $-0.00143$ | — | 1 | **3** | $-1.2306, \mathbf{-0.0312\pm 0.3806i}$ | $+8.18\times 10^{-5}$ |

Full 40-digit values of the marginal couplings at $A_{1*}^3$: $(\bar\lambda_1, \bar\lambda_2, \bar a_2, \bar g_3) = (0.898109, -1.408790, 0.315448, 2.912999)$ (with `lpa_2404_audit.json` storing 30 significant digits). Note that **no** fixed point in Tables I–V has a strictly zero eigenvalue (`ZERO(full)=0` everywhere); at $N_f=6$, the exact analytic marginal KMT eigenvalue $\omega_{aa}=\frac{10(6\bar g_1-7\bar g_2)}{3\pi^2(1+\bar m^2)^3}$ matches the numerical Jacobian to 15 digits: $+0.817490$ ($O(72)$), $+1.542101$ ($\tilde C_1^6$), $-4.165228$ ($B_2^6$), $-5.768720$ ($C_1^6$).

![Comparison of reduced Schur-complement vs full Jacobian RD and sextic boundedness](fig1_lpa_full_vs_red.png)

### Why the Schur Complement Fails & Large-$N_f$ Scaling (`large_nf_and_ir_flow.py`)
Continuing $\tilde C_1^{N_f}$ in Eq. (17) up to $N_f=1000$ reveals the exact failure mechanism:
- $\bar g_2 N_f^3 \to -10.9664$ ($\approx -10\pi^2/9 = -10.96623$), while $\bar g_3 N_f^2 \to +3.207$.
- The smallest eigenvalue of the marginal block $J_{mm}$ **collapses as $\mathcal{O}(N_f^{-4})\to 0^+$** ($0.318$ at $N_f=5$, $0.108$ at $N_f=6$, $4.83\times 10^{-3}$ at $N_f=10$, $7.63\times 10^{-5}$ at $N_f=20$, $4.93\times 10^{-15}$ at $N_f=1000$), blowing the largest Schur-complement eigenvalue up to `6.08e+09` at $N_f=1000$. Adiabatic elimination of marginals is invalid because marginal couplings relax **slower** than relevant couplings.
- Across all $N_f=4\text{–}1000$, $\mathrm{RD}_{\rm af}=3$ with asymptotic scaling $\mathrm{Re}(\omega_{\rm spiral}) N_f^2 \to -15.00$ and $|\mathrm{Im}(\omega_{\rm spiral})| N_f \to 7.746$. Similarly, $C_1^{N_f}$ has $\mathrm{RD}_{\rm full}=4$ (not $1$) for all $N_f=10,20,50,100,500$ ($-2.050, -1.170, -0.329\pm 1.642i$ at $N_f=500$).

### Direct IR RG ODE Confirmation of Outward Spirals
Integrating the full nonlinear IR flow $d\bar g/ds = -\beta(\bar g)$ ($s=\ln(\Lambda/k)\ge 0$, `Radau`, `rtol=1e-11, atol=1e-14`) from $\bar g_* + 10^{-5}\,\mathrm{Re}(v_{\rm spiral})/\|\mathrm{Re}(v_{\rm spiral})\|$ matches the linearized complex exponential prediction identically:
- $N_f=3$ $A_{1*}^3$ ($s_{\max}=2.0$): $\|\delta g\|/\|\delta g_0\|=1.9762$ ($e^{-\mathrm{Re}\omega s}=2.0855$), max rel err vs linear `2.04e-05`.
- $N_f=4$ $\tilde C_2^4$ ($s_{\max}=3.0$): `1.0875` (`1.5686`), max rel err `7.85e-05`.
- $N_f=5$ $\tilde C_1^5$ ($s_{\max}=4.0$): `1.0640` (`2.2568`), max rel err `1.30e-04`.
- $N_f=6$ $\tilde C_1^6$ ($s_{\max}=5.0$): `1.8461` (`2.4161`), max rel err `3.88e-04`.

![Large-Nf asymptotic spiral scaling and C~6_1 outward IR spiral trajectory](fig2_large_nf_and_ir_spiral.png)

---

## 3. Beyond-LPA Analysis at $\mathcal{O}(\Phi^6)$: LPA', Field-Dependent $Z_k(\Phi)$, and Smooth Regulator

### 3.1 Exact Single-$Z_k$ Anomalous Dimensions (`eta_engine.py`)
At $\Phi_0 = \sigma_0 T_0 = (\sigma_0/\sqrt{2N_f})\mathbb{1}_{N_f}$, the $2N_f^2$ real modes split into four $SU(N_f)_V$ irreps: singlet scalar $s_0$ (dim $1$), singlet pseudoscalar $p_0$ ($\eta'$, dim $1$), adjoint scalar $s$ (dim $N_f^2-1$), and adjoint pseudoscalar $p$ (pions, dim $N_f^2-1$). With Litim regulator, the exact $d=3$ anomalous dimension for irrep $I$ is
$$\eta_I(\Phi_0) = \frac{1}{6\pi^2}\sum_{K,L} \left(\bar{\mathcal{V}}^{(3)}_{I,KL}(\Phi_0)\right)^2 \frac{1}{(1+w_K)^2(1+w_L)^2},$$
verified against brute-force $2N_f^2$-dimensional finite differences to $\le 8.5\times 10^{-7}$ across $N_f=3,4$ at both $\mathcal{O}(\Phi^6)$ and $\mathcal{O}(\Phi^8)$ (and independently cross-checked via smooth-step limit $\epsilon\to 0^+$). At $\Phi_0=0$,
$$\eta\big|_{\Phi=0}^{N_f=3} = \frac{2\bar a^2}{3\pi^2(1+\bar m^2)^4}, \qquad \eta\big|_{\Phi=0}^{N_f\ge 4} \equiv 0.$$
Therefore, for $N_f\ge 4$, single-$Z_k$ LPA' **must** be evaluated at a nonzero background $\Phi_0=\sigma_0 T_0$ (or include field-dependent $Z_k(\Phi)$). Note two subtle physical points discovered in our minimum-mass audit (`final_diagnostics.py`):
1. Because $\bar g_2 < 0$ at $\tilde C_2^3, \tilde C_2^4, \tilde C_1^5, \tilde C_1^6, A_{1*}^3$, the $SU(N_f)_V$-symmetric extremum $\Phi_0=\sigma_0 T_0$ is actually a **saddle point** with tachyonic adjoint scalar mass $w_s = -0.237, -0.156, -0.109, -0.085, -0.071$ respectively (whereas $\tilde A_2^4$ with $\bar g_2>0$ is a true local minimum: $w=(1.304, 0.301, 0.139, 0)$).
2. At fixed positive $\Phi_0=+\sigma_0 T_0$, $I_{\det}(\Phi_0)>0$ explicitly couples $\bar a$ into $\eta(\bar g,+\sigma_0)$, breaking $\mathbb{Z}_2$ reflection parity ($\bar a\to -\bar a$ at fixed $+\sigma_0$; the true physical symmetry reflects $(\bar a,\sigma_0)\to(-\bar a,-\sigma_0)$). We therefore compute both the full total Jacobian (including $d\eta/d\bar g$) and the fixed-$\eta$ Jacobian (used for the exact `af`/`an` split); $\mathrm{RD}_{\rm full}=\mathrm{RD}_{\rm fix}$ in every row below.

### 3.2 Litim LPA' and Smooth Exponential Regulator $r(y)=1/(e^y-1)$ (`run_parts2345.py`)
The smooth exponential threshold integrals $T_r(\bar m^2;\eta)$ and $\eta$-kernel $M(w_1,w_2;\eta)$ were verified against `scipy.integrate.quad` (`<1e-11`) and direct 2D $(q,\cos\theta)$ finite differences (`<3.8e-9`). Known branches are tracked smoothly via regulator homotopy $\zeta\in[0,1]$ and $\eta$-homotopy $\xi\in[0,1]$ (direct multi-start searches for smooth-exp LPA are reported in Sec. 5; smooth-exp LPA' was tested by continuation only):

| $N_f$ | FP | Scheme | $\bar m^2$ | $\bar g_1$ | $\bar g_2$ | $\eta$ | $\mathrm{RD}_{\rm full}$ ($\mathrm{af},\mathrm{an}$) | Spiral $\omega_{\rm spiral}$ | $V_{6,\min}$ |
|---|---|---|---|---|---|---|---|---|---|
| 3 | $A_{1*}^3$ | Litim LPA | $-0.41126$ | $+0.73099$ | $-0.88199$ | $0$ | 3 | $-0.3675\pm 4.8902i$ | $+0.5824$ |
| 3 | $A_{1*}^3$ | Litim LPA' ($\Phi=0$) | $-0.33414$ | $+0.80823$ | $-1.05109$ | $+0.12079$ | 3 | $-0.6617\pm 3.4786i$ | $+0.5759$ |
| 3 | $A_{1*}^3$ | Litim LPA' ($\sigma_0 T_0$, $\eta_\pi$) | $-0.39440$ | $+0.74846$ | $-0.91659$ | $+0.03248$ | 3 | $-0.4274\pm 4.5291i$ | $+0.5859$ |
| 3 | $A_{1*}^3$ | Exp LPA | $-0.68673$ | $+0.77388$ | $-0.96454$ | $0$ | 3 | $-0.9241\pm 7.6422i$ | $+0.5894$ |
| 3 | $A_{1*}^3$ | Exp LPA' ($\Phi=0$) | $-0.56451$ | $+0.95105$ | $-1.29174$ | $+0.10096$ | 3 | $-1.3252\pm 4.9602i$ | $+0.6295$ |
| 3 | $A_{1*}^3$ | Exp LPA' ($\sigma_0 T_0$, $\eta_\pi$) | $-0.65327$ | $+0.82563$ | $-1.05192$ | $+0.03555$ | 3 | $-1.0387\pm 6.7076i$ | $+0.6038$ |
| 3 | $\tilde C_2^3$ | Litim LPA' ($\sigma_0 T_0$, $\eta_\pi$) | $-0.36404$ | $+0.59787$ | $-0.62745$ | $+0.04087$ | 2 | $+0.3346\pm 3.9192i$ | $+0.3761$ |
| 3 | $\tilde C_2^3$ | Exp LPA / LPA' ($\eta_\pi$) | $-0.71298 / -0.68570$ | $+0.5843 / +0.6093$ | $-0.5638 / -0.5927$ | $0 / +0.03926$ | 2 / 2 | $+1.4501\pm 7.303i / +1.2593\pm 6.433i$ | $+0.463 / +0.460$ |
| 4 | $\tilde C_2^4$ | Litim LPA | $-0.38129$ | $+0.31042$ | $-0.25480$ | $0$ | **4** (3, 1) | $-0.1501\pm 2.8490i$ | $+0.0904$ |
| 4 | $\tilde C_2^4$ | Litim LPA' ($\sigma_0 T_0$, $\eta_\pi$) | $-0.37444$ | $+0.31077$ | $-0.25777$ | $+0.01693$ | **4** (3, 1) | $-0.1448\pm 2.7690i$ | $+0.0895$ |
| 4 | $\tilde C_2^4$ | **Exp LPA** | $-0.67667$ | $+0.32553$ | $-0.24874$ | $0$ | **2 (1, 1)** | $\mathbf{+0.1862\pm 4.2450i}$ | $+0.1108$ |
| 4 | $\tilde C_2^4$ | **Exp LPA' ($\sigma_0 T_0$, $\eta_\pi$)** | $-0.66785$ | $+0.32920$ | $-0.25322$ | $+0.01517$ | **2 (1, 1)** | $\mathbf{+0.1750\pm 4.0913i}$ | $+0.1103$ |
| 4 | $\tilde A_2^4$ | Litim LPA' ($\sigma_0 T_0$, $\eta_\pi$) | $-0.39787$ | $+0.21146$ | $+0.17634$ | $+0.01176$ | 2 | $+0.0502\pm 3.3233i$ | $+0.0999$ |
| 4 | $\tilde A_2^4$ | Exp LPA' ($\sigma_0 T_0$, $\eta_\pi$) | $-0.71342$ | $+0.22171$ | $+0.14958$ | $+0.00919$ | 2 | $+0.6679\pm 5.3174i$ | $+0.1190$ |
| 5 | $\tilde C_1^5$ | Litim LPA' ($\sigma_0 T_0$, $\eta_\pi$) | $-0.35730$ | $+0.19132$ | $-0.12839$ | $+0.00892$ | **3** (3, 0) | $-0.2022\pm 1.8872i$ | $+0.0323$ |
| 5 | $\tilde C_1^5$ | Exp LPA / LPA' ($\eta_\pi$) | $-0.62701 / -0.62274$ | $+0.2125 / +0.2133$ | $-0.1330 / -0.1346$ | $0 / +0.00785$ | **3** (3, 0) | $-0.0418\pm 2.552i / -0.0434\pm 2.518i$ | $+0.0408 / +0.0407$ |
| 6 | $\tilde C_1^6$ | Litim LPA' ($\sigma_0 T_0$, $\eta_\pi$) | $-0.34634$ | $+0.12935$ | $-0.07057$ | $+0.00562$ | **3** (3, 0) | $-0.1764\pm 1.4186i$ | $+0.0135$ |
| 6 | $\tilde C_1^6$ | Exp LPA / LPA' ($\eta_\pi$) | $-0.59959 / -0.59695$ | $+0.1473 / +0.1476$ | $-0.0762 / -0.0770$ | $0 / +0.00489$ | **3** (3, 0) | $-0.0623\pm 1.798i / -0.0629\pm 1.788i$ | $+0.0184 / +0.0183$ |

Sensitivity across irreps $(s_0, p_0, s)$ in Litim `LPA'(min)` confirms unchanged RD for $\tilde C_2^3$ ($\mathrm{RD}=2$, $\eta=0.211, 0.069, 0.058$), $\tilde C_2^4$ ($\mathrm{RD}=4$, $\eta=0.217, 0.027, 0.021$), and $\tilde C_1^5$ ($\mathrm{RD}=3$, $\eta=0.207, 0.013, 0.010$); for $\tilde A_2^4$, $p_0/s$ keep $\mathrm{RD}=2$ while the large-$\eta$ singlet $s_0$ ($\eta=0.251$) destabilizes it to $\mathrm{RD}=4$ ($-0.0485\pm 1.447i$). **Key finding:** the real part of $\omega_{\rm spiral}$ at $\tilde C^{N_f}$ is strongly regulator-dependent (flipping sign at $N_f=4$), whereas $U(1)_A$ breaking at $\tilde C_2^{3,4}$ and the $\mathrm{RD}=3$ instability of $A_{1*}^3$ and $\tilde C_1^{5,6}$ persist across both regulators.

![Regulator & LPA' sensitivity of spiral real part and FP#7 fold disappearance](fig3_beyond_lpa_and_truncation.png)

### 3.3 Field-Dependent $Z_k(\Phi)=Z_0+Z_1 I_1$ and Derivative Couplings $(Z_2,Y_1)$ (`z_field_engine.py`)
We derived the exact $\mathcal{O}(\partial^2\Phi^4)$ kinetic extension
$$\Delta\Gamma_k = \int d^3x \left[ Z_1 I_1\,\mathrm{Tr}(\partial_i\Phi^\dagger\partial_i\Phi) + \frac{Z_2}{2}\mathrm{Tr}(\Phi^\dagger\Phi\,\partial_i\Phi^\dagger\partial_i\Phi + \Phi\Phi^\dagger\,\partial_i\Phi\partial_i\Phi^\dagger) + Y_1 (\partial_i I_1)^2 \right],$$
separating $(Z_1, Z_2, Y_1)$ cleanly on $\Phi_0 = (v/\sqrt{2})E_{11}$, computing the exact $\Phi=0$ tadpole $\Delta\eta_0^{\rm tad}=\frac{1-\eta/5}{6\pi^2(1+\bar m^2)^2}(2N_f^2\bar Z_1+2N_f\bar Z_2+4\bar Y_1)$ (numerically verified over all $2N_f^2$ modes), and deriving the full momentum-dependent back-reaction onto all $\mathcal{O}(\Phi^6)$ potential $\beta$ functions (`z_field_engine.py` caches these into `z_field_Nf3_deg6.pkl` and `z_field_Nf4_deg6.pkl` for `final_diagnostics.py`). Exact analytic driving terms (verified against the $O(N)$ limits $\mathrm{drive}_{Z_1}=\frac{8\bar g_1^2}{3\pi^2(1+\bar m^2)^4}$, $\mathrm{drive}_{Z_2}=0$, $\mathrm{drive}_{Y_1}=\frac{(4N_f^2+12)\bar g_1^2}{6\pi^2(1+\bar m^2)^4}$):
- **$N_f=3$** (exact non-commuting matrix expansion of $\eta_I(v)=\frac{1}{6\pi^2}\mathrm{Tr}[G(v)^2 V_I^{(3)}(v) G(v)^2 V_I^{(3)}(v)]$, capturing the $\mathcal{O}(\bar a v)$ off-diagonal mass matrix $w^{(1)}$):
  $$\mathrm{drive}_{Z_1}=\frac{27\bar a^4 - 252\bar a^2\bar g_1(1+\bar m^2) - 60\bar a^2\bar g_2(1+\bar m^2) + (1+\bar m^2)^2(54\bar a\bar b+72\bar g_1^2-48\bar g_1\bar g_2+44\bar g_2^2)}{27\pi^2(1+\bar m^2)^6},$$
  $$\mathrm{drive}_{Z_2}=\frac{3\bar a^4 + 36\bar a^2\bar g_1(1+\bar m^2) + 36\bar a^2\bar g_2(1+\bar m^2) + (1+\bar m^2)^2(-6\bar a\bar b+48\bar g_1\bar g_2-4\bar g_2^2)}{9\pi^2(1+\bar m^2)^6},$$
  $$\mathrm{drive}_{Y_1}=\frac{2\left[6\bar a^4 - 24\bar a^2\bar g_1(1+\bar m^2) + 8\bar a^2\bar g_2(1+\bar m^2) + (1+\bar m^2)^2(3\bar a\bar b+36\bar g_1^2+24\bar g_1\bar g_2+12\bar g_2^2)\right]}{9\pi^2(1+\bar m^2)^6}.$$
- **$N_f=4$** ($w^{(1)}\equiv 0$ and $V^{(3)}(0)\equiv 0$):
  $$\mathrm{drive}_{Z_1}=\frac{4\bar a^2+16\bar g_1^2-8\bar g_1\bar g_2+9\bar g_2^2}{6\pi^2(1+\bar m^2)^4}, \qquad \mathrm{drive}_{Z_2}=\frac{-2(\bar a^2-8\bar g_1\bar g_2)}{3\pi^2(1+\bar m^2)^4}, \qquad \mathrm{drive}_{Y_1}=\frac{304\bar g_1^2+168\bar g_1\bar g_2+99\bar g_2^2}{24\pi^2(1+\bar m^2)^4}.$$

These analytic expressions pass independent eigenbasis Richardson-$dv$ verification inside `z_field_engine.py` across all 6 test cases (`A_only`, `G1_only`, `G2_only`, `A+G1`, `A+G2`, `FULL`) to $\le 8.6\times 10^{-7}$.

**Truncation caveats & complete continuation results (`final_diagnostics.json['z_field_clean']`, continuation only — no direct multi-start search):**
1. $(Z_1, Z_2, Y_1)$ forms a **3-operator subspace** of $\mathcal{O}(\partial^2\Phi^4)$: additional quartic derivative contractions exist (even at $\bar a=0, \bar g_2\neq 0$, the off-diagonal mode $s_{12}$ violates $2e^{(2)}_{s_{12}}=\bar Z_1+\frac{1}{2}\bar Z_2$), and $N_f=3$ additionally admits the cubic anomalous kinetic operator $Z_{\det}$.
2. Because this minimal ansatz omits $\mathcal{O}(Z_1,Z_2,Y_1)$ self-feedback inside $\beta_{Z_1,Z_2,Y_1}$, the derivative couplings grow large and fold even the $O(18)$ and $O(32)$ controls under homotopy continuation ($x_d=x_b\in[0,1]$ without tadpole, then $x_t\in[0,1]$ turning on $\Delta\eta_0^{\rm tad}$):

| $N_f$ | FP | `no_tad` ($x_t=0$) | `full_tad` ($x_t=1$) |
|---|---|---|---|
| 3 | $O(18)$ | Fold at $x_d=0.60$ ($Z_1=+0.146, Y_1=+0.439$) | — |
| 3 | $\tilde C_2^3$ | Fold at $x_d=0.40$ ($Z_1=+0.633, Z_2=-0.621, Y_1=+0.492$) | — |
| 3 | $A_{1*}^3$ | $\mathrm{RD}=3, \eta=+0.1995$ ($Z_1=+1.161, Z_2=-2.121, Y_1=-0.058$) | Fold at $x_t=0.75$ ($Z_1=+1.005, Z_2=-1.663, Y_1=-0.089$) |
| 3 | $A_4^3$ | $\mathrm{RD}=5, \eta=+0.0010$ ($Z_1=-0.0025, Z_2=-0.0054, Y_1=+0.0011$) | $\mathrm{RD}=5, \eta=-0.0002$ ($Z_1=-0.0025, Z_2=-0.0054, Y_1=+0.0011$) |
| 3 | $A_{I,2*}^3$ | $\mathrm{RD}=4, \eta=+0.2484$ ($Z_1=+2.368, Z_2=-2.019, Y_1=+0.857$) | $\mathrm{RD}=4, \eta=+0.3322$ ($Z_1=+1.072, Z_2=-1.023, Y_1=+0.407$) |
| 3 | $A_{II,3*}^3$ | Fold at $x_d=1.00$ ($Z_1=+1.834, Z_2=-2.400, Y_1=+0.087$) | — |
| 3 | $A_{III,3*}^3$ | Fold at $x_d=1.00$ ($Z_1=+1.871, Z_2=-2.311, Y_1=+0.211$) | — |
| 3 | $A_{IV,4*}^3$ | $\mathrm{RD}=6, \eta=+0.0010$ ($Z_1=-0.0078, Z_2=+0.0037, Y_1=+0.0027$) | $\mathrm{RD}=6, \eta=-0.0008$ ($Z_1=-0.0076, Z_2=+0.0036, Y_1=+0.0027$) |
| 3 | $A_{V,4*}^3$ | $\mathrm{RD}=4, \eta=+0.0010$ ($Z_1=-0.0066, Z_2=+0.0004, Y_1=+0.0021$) | $\mathrm{RD}=4, \eta=-0.0010$ ($Z_1=-0.0066, Z_2=+0.0004, Y_1=+0.0021$) |
| 4 | $O(32)$ | Fold at $x_d=0.55$ ($Z_1=+0.052, Y_1=+0.245$) | — |
| 4 | $\tilde C_2^4$ | Fold at $x_d=0.40$ ($Z_1=+0.145, Z_2=-0.138, Y_1=+0.270$) | — |
| 4 | $\tilde A_2^4$ | $\mathrm{RD}=4, \eta=0$ ($Z_1=+0.824, Z_2=-0.552, Y_1=+1.167$) | $\mathrm{RD}=4, \eta=+0.1637$ ($Z_1=+0.165, Z_2=-0.038, Y_1=+0.341$) |
| 4 | $A_2^4$ | Fold at $x_d=0.85$ ($Z_1=+0.819, Z_2=-0.816, Y_1=+0.240$) | — |

At $\tilde A_2^4$ (`full_tad`), $\bar m^2=-0.205, \bar g_1=+0.016, \bar g_2=+0.644$ with relevant eigenvalues $-1.299, -0.682, -0.391\pm 1.696i$. Thus among the 13 tracked branches, including $(Z_1,Z_2,Y_1)$ at this order produces **no** 1-RD fixed point where solutions survive.

---

## 4. Truncation Convergence Table: $\mathcal{O}(\Phi^4) \to \mathcal{O}(\Phi^6) \to \mathcal{O}(\Phi^8) \to \mathcal{O}(\Phi^{10})_{\rm AF}$

We track $O(2N_f^2)$, $\tilde C^{N_f}$, and the anomalous candidates across four polynomial orders (Litim LPA; `run_parts2345.py`, `followup_critical_checks.py`, `final_diagnostics.py`, `audit_deg8_g2.py`):

| FP | $\mathcal{O}(\Phi^4)$ | $\mathcal{O}(\Phi^6)$ (full) | $\mathcal{O}(\Phi^8)$ (full) | $\mathcal{O}(\Phi^{10})_{\rm AF}$ |
|---|---|---|---|---|
| $O(18)$ ($N_f=3$) | $\bar m^2=-0.1613, \bar g_1=0.3359$, RD=3 (2,1) | $-0.3150, 0.4376$, RD=3 (2,1), $V_6=+0.256$ | $-0.3722, 0.4343$, RD=3 (2,1), $V_8=+0.123$ | $-0.3566, 0.4371$, $\mathrm{RD}_{\rm af}=2$, $V_{10}=-0.041$ |
| $O(32)$ ($N_f=4$) | $-0.1753, 0.2076$, RD=3 (2,1) | $-0.3294, 0.2580$, RD=3 (2,1), $V_6=+0.083$ | $-0.3717, 0.2556$, RD=3 (2,1), $V_8=+0.017$ | $-0.3700, 0.2558$, $\mathrm{RD}_{\rm af}=2$, $V_{10}=-4.6\times 10^{-4}$ |
| $O(50)$ ($N_f=5$) | $-0.1831, 0.1392$, RD=2 | $-0.3339, 0.1687$, RD=2 (2,0), $V_6=+0.034$ | $-0.3712, 0.1671$, **RD=4 (3,1)**, $V_8=+3.9\times 10^{-3}$ | $-0.3820, 0.1662$, $\mathrm{RD}_{\rm af}=2$, $V_{10}=+5.1\times 10^{-4}$ |
| $O(72)$ ($N_f=6$) | $-0.1878, 0.0991$, RD=2 | $-0.3352, 0.1186$, RD=2 (2,0), $V_6=+0.016$ | $-0.3723, 0.1174$, **RD=4 (3,1)**, $V_8=+1.3\times 10^{-3}$ | $-0.3889, 0.1162$, $\mathrm{RD}_{\rm af}=2$, $V_{10}=+1.9\times 10^{-4}$ |
| $\tilde C_2^3, \tilde C_2^4, \tilde C_1^5, \tilde C_1^6$ | Absent (collapses to $O(2N_f^2)$) | Exist; $\mathrm{RD}_{\rm full}=2,4,3,3$ | **Lost at $\xi_8\in[0.10,0.15]$** (collapse to $O(2N_f^2)$) | Collapse to $O(2N_f^2)$ |
| $A_{1*}^3$ ($N_f=3$) | Absent | $-0.4113, 0.7310, -0.8820$, RD=3, $V_6=+0.582$ | Fold lost at $\xi_8=0.060$ (LPA' min); direct Newton jumps to distinct RD=5 root ($V_8=-0.159$ LPA; $+6.2\times 10^{-4}$ LPA' min) | — |
| $A_2^4, \tilde A_2^4$ ($N_f=4$) | Absent | RD=3 ($V_6=-2.20$), RD=2 ($V_6=+0.10$) | Both collapse to $O(32)$ (or Gaussian for $\tilde A_2^4$ LPA' min) | — |
| $A_3^5$ ($N_f=5$) | Absent | RD=3 ($V_6=-0.33$) | Direct Newton: RD=5 ($V_8=-0.014$); homotopy collapses to $O(50)$ | — |

In `LPA'(min)` at $\mathcal{O}(\Phi^8)$, $O(18)$ shifts to $\bar m^2=-0.3628, \bar g_1=+0.4344, \eta_\pi=0.0132, \mathrm{RD}_{\rm full}=3\,(2,1), V_{8,\min}=+0.1142$, and $O(32)$ (solved cleanly via the $O(32)$ invariant subspace in `run_parts2345.py`) sits at $\bar m^2=-0.3665, \bar g_1=+0.2556, \eta_\pi=0.00740, \mathrm{RD}_{\rm full}=3\,(2,1), V_{8,\min}=+0.0159$. Notice how cleanly $\bar g_1$ stabilizes from $\mathcal{O}(\Phi^6)\to\mathcal{O}(\Phi^8)\to\mathcal{O}(\Phi^{10})_{\rm AF}$ ($<1\%$ shift), whereas $\bar m^2$ drifts by $\sim 3\text{–}15\%$ and top-degree boundedness turns negative at $\mathcal{O}(\Phi^{10})_{\rm AF}$ for $N_f=3,4$ (a classic polynomial-expansion oscillation around the origin), while **even $O(50)$ and $O(72)$ acquire a relevant anomalous direction ($\mathrm{RD}_{\rm an}=1$) at $\mathcal{O}(\Phi^8)$** ($-0.0372$ and double-degenerate $-0.1260$).

### Direct $\mathcal{O}(\Phi^8)$ Anomaly-Free $G_2\neq 0$ Search ($N_f=3..6$, `deg8_g2_audit.json`)
Forty anomaly-free $G_2\neq 0$ multi-starts per $N_f$ at $\xi_8=1$ found **15 distinct $G_2\neq 0$ anomaly-free fixed points** ($3, 4, 5, 3$ for $N_f=3,4,5,6$). Auditing all 15 in full coupling space (16D for $N_f=3,4$; 13D for $N_f=5,6$, using exact block-triangular `af`/`an` splitting since $J_{\rm fix}[\text{anom},\text{af}]=0$ at $U(1)_A$-restored points):
- **Every single one (15/15) has unbounded octic potential ($\min_{I_1=1}\mathcal{V}_8 < 0$, range $-0.579$ to $-9.9\times 10^{-5}$) and $\mathrm{RD}_{\rm full} \ge 3$**: for $N_f=3$, $\mathrm{RD}_{\rm full}=6(3,3), 7(4,3), 6(4,2)$; for $N_f=4$, $4(3,1), 6(4,2), 6(4,2), 4(3,1)$; for $N_f=5$, $7(6,1), 4(3,1), 3(2,1), 4(3,1), 5(4,1)$; for $N_f=6$, $4(4,0), 3(3,0), 6(6,0)$.
- The closest $\mathcal{O}(\Phi^8)$ cousins to $\tilde C_1^{5,6}$ are $N_f=5$ `#3` ($\bar m^2=-0.3717, \bar g_1=0.2127, \bar g_2=-0.2469$, $\mathrm{RD}_{\rm full}=4\,[3,1]$, $V_{8,\min}=-0.0233$) and $N_f=6$ `#1` ($\bar m^2=-0.3708, \bar g_1=0.1398, \bar g_2=-0.1417$, $\mathrm{RD}_{\rm full}=3\,[3,0]$, $V_{8,\min}=-0.0039$).

---

## 5. Multi-Start Sobol Searches ($\mathcal{O}(\Phi^6)$ and Full Axial-Breaking $\mathcal{O}(\Phi^8)$) & Artifact Audits

### 5.1 Bug Diagnosis in Original Part 5 and Complete Multi-Start Search Matrix (`comprehensive_searches.py`)
In the original `run_parts2345.py` Part 5 (512 starts, $\mathcal{O}(\Phi^6)$ Litim `LPA'(min)` only), `master_beyond_lpa_v2.json` omitted three known fixed points ($A_{1*}^3$, $A_{II,3*}^3$, and $A_2^4$) for two specific reasons:
1. **Broken $\mathbb{Z}_2$ sign-flip canonicalization at fixed $+\sigma_0 T_0$:** the original Part 5 flipped odd-$I_{\det}$ couplings ($\bar a, \bar b$) to $\bar a > 0$ *before* polishing in `LPA'(min)` at fixed $+\sigma_0 T_0$. Because $I_{\det}(+\sigma_0 T_0)>0$ breaks $\mathbb{Z}_2$ parity at fixed $+\sigma_0$ (the physical symmetry sends $(\bar a,\sigma_0)\to(-\bar a,-\sigma_0)$), flipping $A_{1*}^3$ ($\bar a=-0.492$) and $A_{II,3*}^3$ ($\bar a=-1.448$) — both of which the 512 Sobol starts had actually found — onto $\bar a>0$ destroyed convergence at $+\sigma_0 T_0$, and mapped $A_4^3, A_{V,4*}^3, \tilde A_2^4$ onto their shifted $\bar a>0$ partners.
2. **Box extent for $A_2^4$:** $A_2^4$ sits at $(\bar a, \bar\lambda_2, \bar g_3, \bar b)=(-3.82, +8.12, -11.83, -17.39)$, outside the original $[-2.5,2.5]$ / $[-4,4]$ box.

We fixed `run_parts2345.py` Part 5 (removing the invalid sign-flip and running 512 moderate-box + 512 wide-box starts = 1024 starts/flavor, regenerating `master_beyond_lpa_v2.json`, which now recovers **9/9** published $N_f=3$ FPs incl. $A_{1*}^3$ and $A_{II,3*}^3$ [min dist $\le 7.1\times 10^{-12}$, 18 nontrivial FPs incl. `FP#7`] and **4/4** published $N_f=4$ FPs incl. $A_2^4$ [min dist $\le 1.0\times 10^{-12}$, 6 nontrivial FPs]). In addition, `comprehensive_searches.py` (`comprehensive_searches.json`) performs **12 systematic multi-start Sobol searches** (11,008 starts total) spanning **$\mathcal{O}(\Phi^6)$ Litim LPA, Litim LPA'(`zero`), Litim LPA'(`min`), smooth-exponential LPA, and full 16-coupling axial-breaking $\mathcal{O}(\Phi^8)$ Litim LPA, LPA'(`min`), and LPA'(`zero`)** for $N_f=3,4$:
- **$\mathcal{O}(\Phi^6)$ boxes:** moderate ($\bar m^2\in[-0.85,0.5], \bar g_1\in[-0.5,2.5], \bar g_2\in[-4.0,2.5], \bar a\in[-4.5,4.5], \bar b\in[-6,6]$, remaining $\in[-4,4]$) and wide ($\bar m^2\in[-0.85,0.6], \bar g_1\in[-1,3], \bar g_2\in[-8,4], \bar a\in[-6,6], \bar b\in[-22,22]$, remaining $\in[-16,16]$).
- **$\mathcal{O}(\Phi^8)$ full 16D axial-breaking boxes:** small-high-deg ($\bar m^2\in[-0.75,0.2], \bar g_1\in[-0.2,1.5], \bar g_2\in[-2,1.2], \bar a\in[-2,2]$, deg 5–6 $\in[-2.5,2.5]$, deg 7–8 $\in[-0.5,0.5]$), moderate ($\bar m^2\in[-0.85,0.4], \bar g_1\in[-0.5,2], \bar g_2\in[-2.5,2], \bar a\in[-3,3]$, deg 5 $\in[-4,4]$, deg 6 $\in[-3.5,3.5]$, deg 7–8 $\in[-2,2]$), and wide ($\bar m^2\in[-0.85,0.5], \bar g_1\in[-0.5,2.5], \bar g_2\in[-4,2.5], \bar a\in[-5,5]$, deg 5–6 $\in[-8,8]$, deg 7–8 $\in[-5,5]$).

| Search (`comprehensive_searches.json`) | $N_f$ | Order / Scheme / Reg | Starts | Conv | Nontriv (Anom) | Known Recovery | $\mathrm{RD}_{\rm full}=1$ | Min $\mathrm{RD}_{\rm full}$ |
|---|---|---|---|---|---|---|---|---|
| `deg6_litim_lpa_Nf3` | 3 | $\mathcal{O}(\Phi^6)$ LPA Litim | 2048 | 797 | 10 (8) | **9/9** ($\le 2.7\times 10^{-13}$) | 0 | 2 |
| `deg6_litim_lpa_Nf4` | 4 | $\mathcal{O}(\Phi^6)$ LPA Litim | 2048 | 367 | 4 (2) | **4/4** ($\le 1.6\times 10^{-12}$) | 0 | 2 |
| `deg6_litim_lpap_zero_Nf3` | 3 | $\mathcal{O}(\Phi^6)$ LPA'(`zero`) Litim | 1024 | 343 | 12 (10) | **10/10** ($\le 4.6\times 10^{-11}$) | 1 (`FP#7_zero`) | 1 |
| `deg6_litim_lpap_min_Nf3` | 3 | $\mathcal{O}(\Phi^6)$ LPA'(`min`) Litim | 1024 | 306 | 16 (14) | **10/10** ($\le 1.2\times 10^{-11}$) | 1 (`FP#7`) | 1 |
| `deg6_litim_lpap_min_Nf4` | 4 | $\mathcal{O}(\Phi^6)$ LPA'(`min`) Litim | 1024 | 207 | 6 (4) | **4/4** ($\le 4.7\times 10^{-12}$) | 0 | 2 |
| `deg6_exp_lpa_Nf3` | 3 | $\mathcal{O}(\Phi^6)$ LPA Smooth-exp | 512 | 185 | 8 (6) | **4/4** ($\le 2.9\times 10^{-14}$) | 0 | 2 |
| `deg6_exp_lpa_Nf4` | 4 | $\mathcal{O}(\Phi^6)$ LPA Smooth-exp | 512 | 130 | 7 (4) | **4/4** ($\le 7.5\times 10^{-11}$) | 2 (near-pole) | 1 |
| `deg8_litim_lpa_Nf3` | 3 | **$\mathcal{O}(\Phi^8)$ 16D LPA Litim** | 1024 | 132 | 20 (14) | **6/6** ($\le 1.2\times 10^{-11}$) | **0** | **3** |
| `deg8_litim_lpa_Nf4` | 4 | **$\mathcal{O}(\Phi^8)$ 16D LPA Litim** | 1024 | 212 | 17 (5) | **5/5** ($\le 1.7\times 10^{-11}$) | **0** | **3** |
| `deg8_litim_lpap_min_Nf3` | 3 | **$\mathcal{O}(\Phi^8)$ 16D LPA'(`min`) Litim** | 256 | 27 | 17 (11) | **3/3** ($\le 2.8\times 10^{-8}$) | **0** | **3** |
| `deg8_litim_lpap_min_Nf4` | 4 | **$\mathcal{O}(\Phi^8)$ 16D LPA'(`min`) Litim** | 256 | 48 | 17 (6) | **1/1** ($1.7\times 10^{-11}$) | **0** | **3** |
| `deg8_litim_lpap_zero_Nf3` | 3 | **$\mathcal{O}(\Phi^8)$ 16D LPA'(`zero`) Litim** | 256 | 26 | 12 (9) | 1/2 ($O(18)$: $2.6\times 10^{-11}$) | **0** | **3** |

**Key findings from the full 16D axial-breaking $\mathcal{O}(\Phi^8)$ searches:**
- Every single previously known $\mathcal{O}(\Phi^8)$ LPA point ($O(18)$, `deg8_A3_1*`, `deg8_AV_4*`, and all 3 $G_2\neq 0$ AF roots for $N_f=3$; $O(32)$ and all 4 $G_2\neq 0$ AF roots for $N_f=4$) and every known $\mathcal{O}(\Phi^8)$ `LPA'(min)` point ($O(18)$, `deg8_A3_1*`, `deg8_AV_4*` for $N_f=3$; $O(32)$ for $N_f=4$) is recovered directly from unbiased Sobol starts (only the unbounded $\mathrm{RD}=8$ `deg8_AV_4*` root was missed in the smaller 256-start `LPA'(zero)` run).
- In addition to the known points, the full 16D searches discovered numerous genuine axial-breaking $\mathcal{O}(\Phi^8)$ fixed points (14 axial-breaking in $N_f=3$ LPA including $\mathbb{Z}_2$-even $I_{\det}^2\neq 0, \bar a=0$ roots; 5 with $\bar a\neq 0$ in $N_f=4$ LPA; 11, 6, and 9 axial-breaking in the three LPA' runs). **Every single nontrivial $\mathcal{O}(\Phi^8)$ fixed point found across all five 16D runs has $\mathrm{RD}_{\rm full} \ge 3$** (zero $\mathrm{RD}=1$ or $\mathrm{RD}=2$ points, and no $\mathcal{O}(\Phi^8)$ cousin of `FP#7`).
- Only two nontrivial $\mathcal{O}(\Phi^8)$ LPA fixed points per flavor are bounded from below ($V_{8,\min}>0$): for $N_f=3$, $O(18)$ ($\mathrm{RD}=3, V_8=+0.1231$) and a new axial-breaking root `#2` ($\bar m^2=-0.3358, \bar g_1=+1.1631, \bar g_2=-1.4177, \bar a=-1.0726, \mathrm{RD}=4, V_8=+0.7155$); for $N_f=4$, $O(32)$ ($\mathrm{RD}=3, V_8=+0.0167$) and a new anomaly-free root `#1` ($\bar m^2=-0.3783, \bar g_1=+0.0861, \bar g_2=+0.7640, \mathrm{RD}=4\,[2,2], V_8=+0.0409$). Both new bounded $\mathrm{RD}=4$ roots lose continuity under backward homotopy $\xi_8:1\to 0$ (at $\xi_8=0.194$ and $\xi_8=0.325$; `audit_new_candidates.json`), confirming they are truncation-induced $\mathcal{O}(\Phi^8)$ branches (and both remain $\mathrm{RD}=4$ in `LPA'(min)`).

### 5.2 Audit of the Large-$\eta$ $N_f=3$ Fixed Point `FP#7` (`followup_critical_checks.py`)
In $N_f=3$ $\mathcal{O}(\Phi^6)$ Litim `LPA'(min)`, the multi-start search finds one $\mathrm{RD}_{\rm full}=1$ fixed point **`FP#7`**:
$$(\bar m^2, \bar a, \bar g_1, \bar g_2, \bar b, \bar g_3, \bar\lambda_1, \bar\lambda_2, \bar a_2) = (-0.49365, +0.73858, +0.63411, -0.36246, +1.19211, +0.27854, +0.65706, -0.68455, +0.41388),$$
with $\eta_\pi=0.42902$, $\sigma_0=0.5610$, $\mathrm{RD}_{\rm full}=1$ ($\omega_0=-0.5068, +1.3982, +2.5053\pm 1.9923i, \dots$), and $V_{6,\min}=+0.2626$. **Why `FP#7` is NOT a controlled physical critical fixed point:**
1. **Absent in LPA:** backward homotopy $\xi:1\to 0$ hits a saddle-node fold at $\xi=0.775$ (Fig. 3b). It is created solely by large $\eta$ flipping $\bar b$ irrelevant above $\eta=1/5$ and $\bar g_{1,2}$ irrelevant above $\eta=1/2$.
2. **Large $\eta$ outside $\mathcal{O}(\partial^2)$ control:** $\eta_\pi=0.429$ (Litim min), $0.322$ (exp min, $\mathrm{RD}=1, V_{6,\min}=+0.075$), $0.521$ (Litim $s_0$), $0.558$ (Litim $\Phi=0$, $\mathrm{RD}=1, V_{6,\min}=+0.409$).
3. **Saddle point in `LPA'(min)`:** masses at $\Phi_0=+\sigma_0 T_0$ are $(w_{s0}, w_{p0}, w_s, w_p)=(+0.996, -0.650, -0.532, 0)$ (Litim) and $(+1.877, -0.836, -0.827, 0)$ (exp), and the $\bar a<0$ copy does not exist at fixed $+\sigma_0 T_0$.
4. **Destroyed at $\mathcal{O}(\Phi^8)$:** lost at $\xi_8=0.05$ (`LPA'(min)`) and $\xi_8=0.85$ (`LPA'(zero)`), with no $\mathcal{O}(\Phi^8)$ counterpart found in the direct 16D searches.

### 5.3 Audit of Two Near-Pole Smooth-Exponential $N_f=4$ $\mathcal{O}(\Phi^6)$ $\mathrm{RD}_{\rm full}=1$ Roots (`audit_new_candidates.py`)
The new 512-start smooth-exponential $\mathcal{O}(\Phi^6)$ LPA search for $N_f=4$ uncovered two exact near-pole roots with $\mathrm{RD}_{\rm full}=1$ and $V_{6,\min}>0$, both verified against `n_u=120, 300, 600` and adaptive `scipy.integrate.quad` (`audit_new_candidates.json`):
1. **`exp_Nf4_rd1_0`** ($\bar m^2=-0.979945, \bar g_1=+0.0559, \bar g_2=-0.0379, \bar a=0$, $V_{6,\min}=+0.0472$, adaptive-quad residual $9.2\times 10^{-13}$):
   - **Not temperature-driven:** exact block-split gives $\mathrm{RD}_{\rm af}=0, \mathrm{RD}_{\rm an}=1$ ($\omega_{\rm an}=-15.7669$, $\omega_{\rm af,0}=+7.0967$); its single relevant direction is axial breaking, not the symmetry-preserving temperature-like coupling.
   - **Fragile near-pole artifact:** sits at $1+\bar m^2=0.0201$ with extreme exponent $\nu_{\rm eff}=0.0634$ and eigenvalues $+12.29\pm 57.40i$; folds immediately at $\zeta=0.9969$ under exp$\to$Litim regulator homotopy; lost at $\xi=0.05$ in exp `LPA'(min)` (saddle $w_s=-0.387$); and lost immediately at $\xi_8=0.0000$ toward $\mathcal{O}(\Phi^8)$.
2. **`exp_Nf4_rd1_1`** ($\bar m^2=-0.970806, \bar g_1=+0.0534, \bar g_2=+0.0296, \bar a=-0.1445$, $V_{6,\min}=+0.0558$, adaptive-quad residual $3.9\times 10^{-14}$):
   - Although it continues to smooth-exp `LPA'(min)` ($\bar m^2=-0.97085, \eta_\pi=+0.00526, \mathrm{RD}_{\rm full}=1, V_{6,\min}=+0.0558$, saddle $w_s=-0.041$), it is likewise an **uncontrolled near-pole $\mathcal{O}(\Phi^6)$ artifact**: it sits at $1+\bar m^2=0.0292$ with unphysical $\nu_{\rm eff}=1/9.009=0.1110$ and huge eigenvalues $+12.54\pm 44.62i$; has no Litim counterpart (folds at $\zeta=0.9947$ under continuity-guarded exp$\to$Litim homotopy); and is destroyed immediately at $\xi_8=0.0003$ toward $\mathcal{O}(\Phi^8)$.

**Explicit non-exhaustiveness statement:** All multi-start searches reported in Sec. 4–5 are **local-to-box, finite-sample, and non-certified**; none of them exhaustively rules out fixed points outside the specified search boxes, in unhit basins inside the boxes, at complex couplings, or beyond the tested polynomial and derivative-expansion truncations.

---

## 6. Relation to Prior Work & Remaining Open Questions

- **Closest prior work:** Fejős & Hatsuda, Phys. Rev. D **110**, 016021 (2024), `arXiv:2404.00554v3` (and Fejős, PRD **105**, L071506 (2022), `arXiv:2201.07909`; posed in Philipsen, Symmetry **13**, 2079 (2021), `arXiv:2111.03590`).
- **What is new here:** (1) Full-space stability audit of `2404.00554` for $N_f=3,4,5,6,10,20,50,\dots,1000$ exposing the failure of Papenbrock–Wetterich elimination (with dynamic IR spiral confirmation, exact $J_{mm}\sim N_f^{-4}$ diagnosis, `Nf_5.nb` typo, and global sextic boundedness audit); (2) LPA' at $\Phi=0$ and $\Phi=\sigma_0 T_0$ across all 4 irreps + smooth exponential regulator check (revealing the $N_f=4$ $\tilde C_2^4$ spiral sign flip); (3) exact $\mathcal{O}(\partial^2\Phi^4)$ $(Z_1,Z_2,Y_1)$ driving/tadpole/back-reaction formulas for $N_f=3,4$; (4) exact $\mathcal{O}(\Phi^8)$ (and $\mathcal{O}(\Phi^{10})_{\rm AF}$) truncation hierarchy & full-space audit of 15 $G_2\neq 0$ anomaly-free $\mathcal{O}(\Phi^8)$ fixed points; (5) systematic multi-start Sobol searches across $\mathcal{O}(\Phi^6)$ (Litim LPA, LPA'(`zero`), LPA'(`min`), smooth-exp LPA) and full 16-coupling axial-breaking $\mathcal{O}(\Phi^8)$ (Litim LPA, LPA'(`min`), LPA'(`zero`)) with verified known-point recovery and full audits of `FP#7` and the two near-pole smooth-exp $N_f=4$ artifacts.
- **What remains open:** Non-polynomial global fixed-point potentials $\mathcal{V}_*(\rho_1,\dots,\rho_{N_f},I_{\det})$ (which avoid polynomial boundedness oscillations), fuller derivative expansions ($\mathcal{O}(\partial^2)$ with complete non-polynomial $Z_k(\Phi), Y_k(\Phi)$ and $\mathcal{O}(\partial^4)$), evaluation of $Z_k$ at the true rank-1/rank-2 broken minimum for $\bar g_2<0$, direct multi-start searches in smooth-exp LPA' and $\mathcal{O}(\partial^2\Phi^4)$, and certified global polynomial root-finding outside our finite search boxes.

---

## 7. Self-Contained Files & Reproduction Commands

All files sit in the submission folder (`data/Nf_3.nb`–`Nf_6.nb`, `frg_2404.py`, `frg_engine.py`, `jet_frg.py`, `eta_engine.py`, `smooth_reg_engine.py`, `z_field_engine.py`, `audit_lpa_2404.py`, `large_nf_and_ir_flow.py`, `run_parts2345.py`, `followup_critical_checks.py`, `final_diagnostics.py`, `audit_deg8_g2.py`, `comprehensive_searches.py`, `audit_new_candidates.py`, `make_plots.py`, all `.json` result files, and `fig1_lpa_full_vs_red.png`, `fig2_large_nf_and_ir_spiral.png`, `fig3_beyond_lpa_and_truncation.png`). Note that `z_field_engine.py` generates `z_field_Nf3_deg6.pkl` and `z_field_Nf4_deg6.pkl` required by `final_diagnostics.py`.

Reproduce (1 CPU core, from inside the submission folder):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u audit_lpa_2404.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u eta_engine.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u jet_frg.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u smooth_reg_engine.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u large_nf_and_ir_flow.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_parts2345.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u followup_critical_checks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u z_field_engine.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u final_diagnostics.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u audit_deg8_g2.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u comprehensive_searches.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u audit_new_candidates.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u make_plots.py
```
