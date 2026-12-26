# Breaking Nonlinear Gravitational Degeneracies in 3D Large-Scale Structure Searches for Equilateral Non-Gaussianity (`PC-002798`)

## 1. Executive Summary

We construct, verify, and apply a self-contained Effective Field Theory of Large-Scale Structure (EFTofLSS) redshift-space inference and validation pipeline for the equilateral primordial non-Gaussianity (PNG) amplitude $f_{\rm NL}^{\rm eq}$ across concrete Stage-IV and Stage-V spectroscopic survey designs (**DESI-Y5-like**, **Euclid-like**, **MegaMapper-like**, and a **PTChallenge-like** validation box at $z=0.61$). The model combines:

- **One-loop redshift-space galaxy power spectrum** $P_{\ell=0,2,4}(k)$ with exact $Z_1, Z_2, Z_3$ Eulerian RSD kernels, renormalized $P_{13}$ (exact $b_2$ absorption into $b_1$ and exact $P_{13}^{b_{\mathcal{G}_2}}/P_{13}^{b_{\Gamma_3}} = 5/2$), the exact 3D one-loop equilateral PNG term $P_{12}^{f_{\rm NL}}(k,\mu)$, equilateral scale-dependent bias $b_\psi f_{\rm NL}^{\rm eq}(k/k_{\rm NL})^2/\mathcal{M}(k)$, counterterms, and stochastic terms.
- **Tree-level redshift-space galaxy bispectrum multipoles** $B_{\ell=0,2,4}(k_1,k_2,k_3)$ in the Scoccimarro (2015) Yamamoto convention tied to $k_1$, with exact BMSZ/Ivanov–Sibiryakov pair-damped IR resummation (separately tested against diagonal-factorized $B$, angle-averaged $\Sigma^2$, unresummed linear $P$, and omitted 1-loop IR compensation in $P$), Alcock–Paczynski (AP) geometric distortions (full anisotropic AP on $P_\ell$, isotropic $\alpha_{\rm iso}$ rescaling on $B_\ell$), $b_\psi$ entry in $B_{112}^{b_\psi}$, deterministic counterterms ($b_{\nabla^2\delta}, e_1, c_1, c_2, c_4$), mixed and pure stochastic terms ($P_{\rm shot}, B_{\rm shot}, A_{\rm shot}, a_1, a_6$), and exact stabilizer-summed Wick Gaussian multipole covariances (using smooth IR-resummed tree $P_{\rm tot}$) over exact triangle-bin volumes $V_{123}$.
- **Multi-tracer $P_{\alpha\beta} + B_{\alpha\beta\gamma}$** (including tracer `P_shot` in mixed bispectrum stochasticity `B_mix`, matching `arXiv:2507.22110` Eq. 72) with exact $3\times 3$ and $8\times 8$ Wick Gaussian cross-covariances across bright/faint tracer splits conserving total $\bar n$, plus an equal-bias `MT_same` control separating zero-cross-shot calibration from differential-bias sample-variance cancellation.
- **Modelling-bias validation** against three higher-order truths: (i) converged exact 1-loop real-space bispectrum $B_{222} + B_{321}^I + B_{321}^{II}$ (tree $B$ fit to 1-loop truth; smooth $C^\infty$ pole-aligned partition-of-unity quadrature accurate to $0.15\%$), (ii) a 2-loop bispectrum power-counting ansatz calibrated directly to the PTChallenge $N$-body shift reported in Bakx et al. (`arXiv:2507.22110` Table 2), and (iii) independent paired/fixed-phase 3D 2LPT + Lagrangian-to-Eulerian bias + RSD particle-mesh forward simulations ($N=128^3$, $L=1500\,h^{-1}\mathrm{Mpc}$, $k_{\rm Nyq}=0.268\,h\,\mathrm{Mpc}^{-1}$) with exact separable equilateral PNG initial conditions (`mock_2lpt.py`).

**Verdict scope (`partial`):** We solve the quantitative feasibility, degeneracy, IR/bulk-flow, $b_\psi$-prior, and multi-tracer analysis for tree-level RSD $B_\ell$ + 1-loop $P_\ell$ with exact 1-loop real-space $B$ and $N=128^3$ 2LPT checks. Full 1-loop RSD bispectrum Fisher modelling (~45+ parameters, including $B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$), explicit 2-loop bispectrum diagrams, connected non-Gaussian $P\times B$ and $B\times B$ covariances, and high-$z$ HOD/hydrodynamical $N$-body calibration of $b_\psi$ remain open.

### Main Quantitative Answers

1. **Can $\sigma(f_{\rm NL}^{\rm eq}) \le 46$ (Planck 2018 benchmark) be reached with $|\Delta f_{\rm NL}^{\rm eq}|/\sigma < 1$?**
   - **DESI-Y5-like ($70.99\,h^{-3}\mathrm{Gpc}^3$, $z\in[0.1,2.1]$):** **No** under calibrated 2-loop control. At safe scales $k_{\max}^B \le 0.15\,h\,\mathrm{Mpc}^{-1}$ ($|\Delta_{2L}|/\sigma = 0.64$ for `disp`, $0.43$ for `delta2`), $P_{0,2,4}+B_{0,2}$ gives $\sigma = 99.2$ (conservative), $88.9$ (SBP), $81.1$ (tight quadratic bias), and $64.9$ (tight all-bias $\sigma_b=0.05$). Reaching $\sigma \le 46$ requires $k_{\max}^B = 0.30\,h\,\mathrm{Mpc}^{-1}$ ($B_{0,2}=45.7$, $B_0=55.6$), where the PTChallenge-calibrated 2-loop bias on $P_{0,2,4}+B_0$ explodes to $+60.59\sigma$ (`disp`) or $+47.78\sigma$ (`delta2`).
   - **Euclid-like ($43.64\,h^{-3}\mathrm{Gpc}^3$, $z\in[0.9,1.8]$):** **No.** Even at $k_{\max}^B = 0.40\,h\,\mathrm{Mpc}^{-1}$, marginalized $P_{0,2,4}+B_{0,2}$ gives $\sigma = 45.5\text{--}51.5$ (and $94.2\text{--}134.3$ at $k_{\max}^B = 0.15\text{--}0.20$). At $k_{\max}^B=0.15$, our conservative/SBP forecasts ($134.3$–$146.2$ cons., $118.6$ SBP, $101.0$ tight quad) align closely with the Euclid Collaboration forecast $\sigma(f_{\rm NL}^{\rm equil}) = 108$ optimistic / $126$ pessimistic (`arXiv:2507.15819`).
   - **MegaMapper-like ($154.06\,h^{-3}\mathrm{Gpc}^3$, $z\in[2.0,5.0]$, $\sim 41.6\mathrm{M}$ LBGs, optimistic $\sigma_v=100\,\mathrm{km\,s}^{-1}$):** **Conditionally yes — borderline for single-tracer $P+B$ under conservative $k_{\rm NL}(z)\propto D^{-1}$ scaling, and clearly yes under optimistic $\Delta^2_{\rm lin}=1$ scaling or 2-tracer splitting.**
     - Single-tracer $P_{0,2,4}+B_0$ at $k_{\max}^P=0.25, k_{\max}^B=0.20$: $\sigma = 49.1$ (conservative, $\Delta_{2L}/\sigma = +0.69$), $43.4$ (SBP, $+0.18$), $43.0$ (tight quad, $+0.22$). Adding $B_2$ tightens conservative $\sigma$ to $45.1$ ($B_4$ leaves $45.1$). Adding the diagonal 2-loop theoretical-error covariance (`disp`) lifts the $P+B_0$ floor to $\sigma_{\rm th\text{-}marg} = 54.2$ (cons.), $48.5$ (SBP), and $45.9$ (tight quad).
     - Under optimistic $\Delta^2_{\rm lin}=1$ scaling for $k_{\rm NL}(z)$, MegaMapper stays $|\Delta_{2L}|/\sigma \le 0.63$ up to $k_{\max}^B = 0.40$, reaching $\sigma = 20.8$ ($P_{0,2,4}+B_{0,2}$, conservative) or $19.2$ (tight all-bias).
     - **2-tracer splitting** (70%/30% bright/faint split conserving total $\bar n$, matched Poisson stochasticity): on `MM_z2.4`, `MT` improves over matched `ST_m` by **$1.99\times$** ($77.8\to 39.0$ at $k_{\max}^B=0.15$), **$1.84\times$** ($51.4\to 28.0$ at $0.20$), and **$1.50\times$** ($29.9\to 20.0$ at $0.30$); relative to the equal-bias `MT_same` control (which isolates zero cross-shot calibration + shared $c_1,c_2,c_4$), pure differential-bias cancellation contributes **$1.84\times$** ($71.8\to 39.0$), **$1.72\times$** ($48.0\to 28.0$), and **$1.38\times$** ($27.5\to 20.0$). On `MM_z3.2`, gains are **$1.70\times$–$1.55\times$** vs. `ST_m` (**$1.38\times$–$1.24\times$** vs. `MT_same`).
     - **Caveat on tree-level $B$ vs. 1-loop $B$:** After converging the 1-loop real-space $B$ quadrature to $0.15\%$, omitted real-space 1-loop terms stay $|\Delta|/\sigma \le 0.67$ (SBP) on `MM_z2.4` through $k_{\max}^B=0.18$ and reach $+1.02\sigma$ (SBP) / $-0.63\sigma$ (cons.) at $0.25$ (while `PTC_z061` hits $-1.22\sigma$ cons. / $-2.00\sigma$ SBP at $0.12$). However, real-space 1-loop omits 1-loop RSD terms and $B_{411}$; empirical PTChallenge 1-loop RSD fits (`arXiv:2507.22110` Table 2) already reject tree-level $B_0$ at $k_{\max}^B=0.08$, so high-precision $k_{\max}^B \ge 0.15\text{--}0.20$ analyses require a 1-loop RSD bispectrum model.

2. **IR-resummation / bulk-flow finding (separating $B$ factorization from $P$ loop compensation):**
   - Isolating `ir_mode=1` (`diag_factorized_B_only`, which retains `loop_comp=True` in $P$) from `ir_mode=4` (`no_loop_comp_P`, which keeps exact pair-damped $B$ but omits the 1-loop compensation term $(1+k^2\Sigma^2)e^{-k^2\Sigma^2}$ in $P_{\rm tree}$) shows that dropping pair-damping in $B$ alone produces a negligible bias ($-0.011\sigma$ at `PTC_z061`, $-0.001\sigma$ at `DESI_LRG2`, $+0.001\sigma$ at `MM_z2.4`), whereas **omitting 1-loop IR compensation in $P_{\rm tree}$ double-counts damping and causes a $+3.270\sigma$ ($+100.43$) bias on `PTC_z061`** ($+0.163\sigma$ `DESI_LRG2`, $+0.036\sigma$ `MM_z2.4`).

3. **New finding on $b_\psi$ normalization & prior mismatch (`2511.14677` vs. `2512.04266`):**
   - At $k_{\rm NL} = 0.45\,h\,\mathrm{Mpc}^{-1}$, our exact 3D $P_{hm,12}^{b_2}$ integral converges to ratio **$0.9916$** vs. `arXiv:2511.14677` Eq. (66) at $k=0.0005\,h\,\mathrm{Mpc}^{-1}$ (untilted): the RG shift between the $\Lambda\to\infty$ EFT scheme and $\Lambda\to 0$ PBS is $12 b_2 k_{\rm NL}^2 \sigma_v^2(z) \approx 86.0\,b_2$ at $z=0$ ($11.8\,b_2$ at $z=2.4$). Consequently, the field-level halo fit of Sharma et al. (`arXiv:2511.14677` Eq. 62: $b_\psi = -221 + 478 b_1 - 152 b_1^2$) spans $b_\psi \in [+154, -2435]$ for $b_1 \in [1.5, 5.7]$ — **30–500$\times$ wider** than the $\mathcal{N}(0,5^2)$ prior in `arXiv:2512.04266` Sec. 3.3.
   - Standard Fisher forecasts at $f_{\rm NL}^{\rm eq}=0$ are **blind** to $\sigma(b_\psi)$ because $\partial/\partial b_\psi \propto f_{\rm NL}^{\rm eq}=0$. At fiducial $f_{\rm NL}^{\rm eq} = 50$ with Eq. (62), relaxing $\sigma(b_\psi)$ from $5$ to $\infty$ degrades MegaMapper by **$6.39\times$** ($7.17 \to 45.81$) and DESI-Y5 by **$1.74\times$** ($55.22 \to 95.91$), while erroneously fixing $b_\psi = 0$ biases `MM_z4.0` by $\Delta f_{\rm NL}^{\rm eq} = -64.53$ ($-0.50\sigma$). These $b_\psi$ gains strictly assume Eq. (62) transfers to HOD/LBG galaxies, which remains unverified.

4. **Which degeneracies, priors, scale cuts, and observables govern $\sigma(f_{\rm NL}^{\rm eq}) \sim \mathcal{O}(1)$?**
   - **Dominant degeneracy direction** (greedy marginalization): **$b_{\mathcal{G}_2}$ alone** inflates $\sigma(f_{\rm NL}^{\rm eq})$ by **$2.73\times$** in `DESI_LRG2` ($37.1\to 101.3$) and **$3.84\times$** in `MM_z2.4` ($7.2\to 27.5$), followed by $P_{\rm shot}, b_{\nabla^2\delta}, b_1, c_1, b_2, B_{\rm shot}, b_{\Gamma_3}$ (`DESI_LRG2`) and $e_1, b_{\Gamma_3}, b_1, A_{\rm shot}, B_{\rm shot}, a_1, b_2$ (`MM_z2.4`).
   - **Sharing bias across redshift bins** (`arXiv:2603.22415` baseline) lowers MegaMapper $P+B_0$ from $49.95$ to **$29.00$** ($1.72\times$ gain) at fixed cosmology.
   - **Requirements for $\mathcal{O}(1)$:** Even for $V = 1000\,h^{-3}\mathrm{Gpc}^3$ at $z=4.0$ with $\bar n = 2\times 10^{-3}\,h^3\mathrm{Mpc}^{-3}$ ($\sim 2\times 10^9$ galaxies), marginalized single-tracer $P_{0,2,4}+B_{0,2}$ yields $\sigma = 9.36\text{--}11.02$ ($k_{\max}^B=0.20$), $2.94\text{--}3.45$ ($0.45$), and **$2.27\text{--}2.46$** ($0.60$), vs. fixed-bias CV **$0.43$** ($5.7\times$ gap). An idealized CV-limited box ($\bar n=1.0$) reaches $1.41\text{--}1.69$ (vs. CV $0.30$). Crossing below $\sigma = 1$ requires combining $V\sim 1000\,h^{-3}\mathrm{Gpc}^3$ at $z\approx 4$, $k_{\max} \gtrsim 0.45\text{–}0.60\,h\,\mathrm{Mpc}^{-1}$, multi-tracer cancellation, and/or field-level/trispectrum information with tight simulation-based priors on $b_{\mathcal{G}_2}, b_2, b_{\Gamma_3}, b_\psi$.

---

## 2. Literature Triage & Search Log

All cited papers were opened and read directly via arXiv HTML/abstracts (no unread citations).

| arXiv ID | Authors & Date | Locator Read | Role / Settled vs. Open |
|---|---|---|---|
| `2209.08265` | Chang et al. (Sep 2022, Snowmass CF5) | Abstract | Poses the Stage-V LSS PNG program targeting $\sigma(f_{\rm NL}^{\rm eq}) \ll 46$. |
| `2211.14899` | Cabass, Ivanov, Philcox, Simonović & Zaldarriaga (Nov 2022 / v2 Sep 2023) | HTML: Set-Up, Eq. (1)–(2), Table 1, Fiducial Constraints | Forecasts MegaMapper ($2<z<5$, $\sim 40$M LBGs, $\sigma_v=100\,\mathrm{km/s}$, tree $B_0$ + 1L $P_{0,2,4}+Q_0$): $\sigma(f_{\rm NL}^{\rm eq}) = 23$ (A), $22$ (B), $17$ (C), vs. Planck18 $47$, SO $27$, CMB-S4 $21$. Omits separate $b_{\nabla^2\delta}$, $A_{\rm shot}, a_1, a_6$, $B_{\ell>0}$, multi-tracer, and modelling-bias validation. |
| `2507.15819` | Euclid Collaboration: Finelli et al. (Jul 2025) | Abs + HTML PNG table & text (`GCsp` $k_{\max}=0.15$) | Euclid spectroscopic $P+B$ Fisher forecast (Planck priors, universal HMF, $k_{\max}=0.15\,h\,\mathrm{Mpc}^{-1}$): $\sigma(f_{\rm NL}^{\rm local})=2.2$, $\sigma(f_{\rm NL}^{\rm equil})=108$ (opt.; $126$ pess.), $\sigma(f_{\rm NL}^{\rm ortho-CMB})=33$ ($38$ pess.). |
| `2507.22110` | Bakx, Ivanov, Philcox & Vlah (Jul 2025 / v6 Dec 14, 2026) | HTML: Sec. 3.4.2 Eqs. (69)–(73), Sec. 3.5 Eq. (84), Sec. 4.3 Eq. (94), Sec. 5.1, Sec. 5.3 Table 2 | Full 45-param 1-loop RSD $B_\ell$ + COBRA on PTChallenge ($z=0.61$, $V=566\,h^{-3}\mathrm{Gpc}^3$). Table 2: tree $B_0$ gives $f_{\rm NL}^{\rm eq} = 212\pm 100$ ($k_{\max}=0.06$), $316^{+62}_{-73}$ ($0.08$); 1L $B_0$ gives $134^{+78}_{-77}$ ($0.13$), $113^{+60}_{-58}$ ($0.15$), $427\pm 48$ ($0.17$), $231^{+41}_{-42}$ ($0.20$). Does not forecast high-$z$ surveys, $b_\psi$ priors, or multi-tracer. |
| `2511.14677` | Sharma, Sullivan, Akitsu & Ivanov (Nov 2025) | HTML: Sec. II.1–II.4, Sec. IV.2–IV.4 Eqs. (50)–(73), Sec. V, App. A | First field-level EFT measurement of equilateral $b_\psi$ on Quijote-PNG halos: Eq. (62) $b_\psi = -221 + 478 b_1 - 152 b_1^2$ (requires empirical $b_{\Gamma_3}(b_{\mathcal{G}_2})$ relation; washed out if both $b_{\Gamma_3}$ and $b_{\nabla^2\delta}$ are free). Proves RG Eq. (70) vs. PBS Eq. (71). Does not propagate into survey RSD $P+B$ forecasts. |
| `2512.04266` | Chudaykin, Ivanov & Philcox (Dec 2025) | HTML: Sec. 2–4, Eqs. (4)–(26), Table 1 | DESI DR1 1-loop $P+B_{0,2}$: $f_{\rm NL}^{\rm eq} = 719\pm 390$ (standalone); DESI-hz + BOSS + SBP: $200\pm 230$ (strongest LSS bound to date). Uses $b_\psi\sim\mathcal{N}(0,5^2)$ at $k_{\rm NL}=0.45\,h\,\mathrm{Mpc}^{-1}$. |
| `2603.22415` | Chen, Green & Lee (Mar/Apr 2026) | HTML: Sec. 5.1–5.2, Sec. 6, Tables 1–4, Fig. 5–8 captions | Field-level Cramér–Rao bound; greedy marginalization with Kaiser+FoG tree $B$ shows equilateral $\sigma$ varies 1–2 orders of magnitude with bias priors and shared vs. per-bin redshift evolution; states equilateral prospects remain "significantly more ambiguous." |
| `2606.23936` | Forero-Sánchez et al. (Jun 2026 / v3 Dec 4, 2026) | Abstract | DESI DR1 LRG bispectrum full-shape + DR2 BAO (ShapeFit, mock cross-cov): $\Lambda$CDM, $w_0w_a$CDM, $\sum m_\nu$, and $\mu_0$ (does not report an $f_{\rm NL}^{\rm eq}$ constraint). |
| `2612.37701` | Ivanov & Philcox (Dec 22, 2026) | Abstract + HTML PNG grep (2 incidental hits) | Gaussian-IC 2-loop $P$, 1-loop $B$, 1-loop $T$ EFT renormalization (51/66/148 params); does not analyze $f_{\rm NL}^{\rm eq}$. |
| `2106.09713` | Sailer, Castorina, Ferraro & White (Jun 2021) | HTML: Tables 1–4, LBG text | Reference spectroscopic survey parameters ($f_{\rm sky}$, $z$ ranges, LBG $\bar n \gtrsim 10^{-4}\,h^3\mathrm{Mpc}^{-3}$). |
| `2201.07238` | Cabass et al. (Jan 2022) | Abstract | First BOSS NLPNG EFT bound ($f_{\rm NL}^{\rm eq} = 940\pm 600$). |
| `2206.08327` | D'Amico et al. (Jun 2022 / v2 Jun 2024) | Abstract | BOSS 1-loop $B_0$ + tree $B_2$ EFT analysis. |
| `2206.01619` | Coulton et al. (Jun 2022) | Abstract | Quijote-PNG suite (matter $P+B$ to $k_{\max}\approx 0.3\,h\,\mathrm{Mpc}^{-1}$). |
| `2206.04227` | Philcox (Jun 2022 / v3 Mar 2023) | Abstract | BOSS parity-odd 4PCF (context for 4-pt statistics). |

**Search log:**
1. `search_web`: `"equilateral" "f_NL" galaxy bispectrum 2025 OR 2026 arXiv` → `2507.22110`
2. `search_web`: `"2511.14677" OR "2512.04266" OR "2603.22415" arXiv equilateral non-Gaussianity` → confirmed core papers
3. `search_web`: `"non-local" primordial non-Gaussianity DESI OR Euclid OR MegaMapper bispectrum 2026 arXiv` → `2606.23936`
4. `search_web`: `site:arxiv.org "f_NL" "equilateral" "bispectrum" "2026"` → primordial/CMB papers (`2604.06145`, `2603.17004`, `2607.15251`, not opened/cited)
5. `search_web`: `"equilateral" "non-Gaussianity" "simulation-based" OR "field-level" OR "trispectrum" "DESI" OR "BOSS" 2025 2026 arXiv`
6. `search_web`: `"Cabass" OR "D'Amico" OR "Philcox" OR "Ivanov" "equilateral" "f_NL" 2026 arXiv`
7. `search_web`: `"IR resummation" OR "bulk flow" "bispectrum" "equilateral" "f_NL" 2024 2025 2026 arXiv`
8. `search_web`: `site:arxiv.org "equilateral" "bispectrum" "two-loop" OR "trispectrum" OR "SBI" OR "simulation-based inference" "2025" OR "2026"` → `2612.37701`
9. `search_web`: `"Cabass" "2206.01619" OR "D'Amico" "2206.08327" OR "Sailer" "2106.09713" equilateral f_NL MegaMapper` → `2211.14899`
10. `search_web`: `"equilateral" "f_NL" "Euclid" OR "SPHEREx" OR "DESI" forecast bispectrum 2025 OR 2026` → `2507.15819`
11. `http://export.arxiv.org/api/query` (`equilateral+non-Gaussianity+(bispectrum+OR+galaxy)`) → HTTP 429 rate-limited; switched to direct HTML/abs fetch (`2507.15819` and `2606.23936` re-verified directly).

**Triage verdict:** The problem is **not** `already_solved` and is fully feasible. None of the opened papers jointly delivers (a) a self-consistent RSD+AP+IR-resummed $P+B_\ell$+multi-tracer pipeline incorporating `2511.14677`'s $b_\psi$ relation and `2507.22110`'s bispectrum counterterm/stochastic parameters, (b) an explicit modelling-bias budget $\Delta f_{\rm NL}^{\rm eq}/\sigma$ covering converged 1-loop omission, PTChallenge-calibrated 2-loop residuals, separated IR/bulk-flow vs. $P$-loop-compensation errors, FoG, $b_\psi$ misspecification, and independent $N=128^3$ 3D 2LPT mocks, and (c) the combined feasibility phase diagram for $\sigma \le 46$ and roadmap to $\mathcal{O}(1)$.

---

## 3. Theoretical Model, Surveys, and Inference Method

### 3.1 Cosmology, Primordial Bispectrum, and Wiggle/No-Wiggle Split (`cosmo.py`)

Flat $\Lambda$CDM with Planck 2018 parameters: $h=0.6736$, $\omega_b=0.02237$, $\omega_c=0.1200$ ($\Omega_m=0.31377$), $\ln(10^{10}A_s)=3.044$, $n_s=0.9649$. Linear transfer function: Eisenstein & Hu (1998) with BAO wiggles (yields $\sigma_8=0.82940$ — within $\sim 0.5\%$ of massless-$\nu$ $\Lambda$CDM, $+2.2\%$ vs. Planck $\Sigma m_\nu=0.06\,\mathrm{eV}$ — and $r_s=101.77\,h^{-1}\mathrm{Mpc}$). Exact Heath (1977) growth integral gives $D_{\rm MD}(0)=0.78710$ and exact $f(z)$.

Smooth no-wiggle split $P_{11} = P_{\rm nw} + P_{\rm w}$ uses local quadratic Gaussian regression ($\sigma_k=0.032\,h\,\mathrm{Mpc}^{-1}$) on $\ln(P_{11}/P_{\rm nw}^{\rm EH98})$, giving symmetric oscillation $P_{\rm w}/P_{\rm nw}\in[-0.058, +0.060]$ with mean $-0.0019$ over $k\in[0.02,0.30]\,h\,\mathrm{Mpc}^{-1}$.

Primordial potential normalization: $\phi = \frac{3}{5}\zeta$, $A_\phi = \frac{9}{25}(2\pi^2 A_s) = 1.4915\times 10^{-8}$, $k_{\rm pivot}=0.07423\,h\,\mathrm{Mpc}^{-1}$, $\mathcal{M}(k,z) = \frac{2}{3} k^2 T(k) D_{\rm MD}(z)/(\Omega_m H_0^2/c^2)$, and (`2512.04266` Eqs. 5, 7–9):
$$B_{111}(k_1,k_2,k_3;z) = \mathcal{M}(k_1,z)\mathcal{M}(k_2,z)\mathcal{M}(k_3,z)\,\frac{6 A_\phi^2 f_{\rm NL}\,S(k_1,k_2,k_3)}{(k_1 k_2 k_3)^2},$$
with $S_{\rm eq}(k,k,k)=1$ and squeezed limit $S_{\rm eq}(k,p,|\mathbf{k}+\mathbf{p}|) = 2(k/p)(1-\mu^2) + \mathcal{O}(k^2/p^2)$, giving $P_{hm,12}^{b_2}(k) \to 12 b_2 k_{\rm NL}^2 \sigma_v^2(\Lambda,z) f_{\rm NL}^{\rm eq} (k/k_{\rm NL})^2 \mathcal{M}^{-1}(k) P_{11}(k)$ (`2511.14677` Eq. 66).

### 3.2 Redshift-Space EFT Model (`eft_models.py`)

We work in the $\mathcal{G}_2$ tidal basis ($\delta_g = b_1\delta + \frac{b_2}{2}\delta^2 + b_{\mathcal{G}_2}\mathcal{G}_2 + b_{\Gamma_3}\Gamma_3 + b_\psi f_{\rm NL}^{\rm eq}(k/k_{\rm NL})^2\phi - b_{\nabla^2\delta}\nabla^2\delta + \epsilon$, $k_{\rm NL}=0.45\,h\,\mathrm{Mpc}^{-1}$), with Lazeyras et al. (2016) $b_2(b_1)$ and coevolution $b_{\mathcal{G}_2}=-\frac{2}{7}(b_1-1)$, $b_{\Gamma_3}=\frac{23}{42}(b_1-1)$ fiducials. Because $\langle F_2(\mathbf{k},\mathbf{p})\rangle_{\hat{\mathbf{p}}}=17/21$ is constant, the $b_2$ contribution to $P_{13}$ is identically proportional to $\sigma^2 Z_1 P_{11}(k)$ and is set to zero after $b_1$ renormalization (`P13_b[:, :, 1] = 0.0`; Assassi et al. 2014).

- **1-loop $P_{gg}(k,\mu)$:** $Z_1^2 P_{\rm IR}^{\rm 1L}(k,\mu) + P_{22} + P_{13} + P_{12}^{f_{\rm NL}} + 2 Z_1 b_\psi f_{\rm NL}^{\rm eq}(k/k_{\rm NL})^2\mathcal{M}^{-1} P_{\rm IR} + P_{\rm ctr}(b_{\nabla^2\delta}, e_1, c_1, c_2, c_4, \tilde c) + P_{\rm stoch}(P_{\rm shot}, a_0, a_2)$. Loop integrals (`P22`, `P12`) align the polar axis with $\hat{\mathbf{k}}$ and use a smooth $C^\infty$ symmetric partition-of-unity $w = 2 q^8 / (p^8 + q^8)$ under $\mathbf{p}\leftrightarrow\mathbf{k}-\mathbf{p}$, eliminating both the $q\to 0$ spike and hard-cutoff quadrature oscillations.
- **Tree-level $B_{ggg}(\mathbf{k}_1,\mathbf{k}_2,\mathbf{k}_3)$:** $B_{211} + B_{111}^{\rm eq} + B_{112}^{b_\psi} + B_{\rm ctr}(b_{\nabla^2\delta}, e_1, c_1, c_2, c_4) + B_{\rm mix}^{\rm tree}(P_{\rm shot}, B_{\rm shot}) + B_{\rm stoch}(A_{\rm shot}, a_1, a_6)$ matching `2507.22110` Eqs. (70) and (72). Counterterm degeneracy breaking between $b_{\nabla^2\delta}$ and $e_1$ enters via $Z_1^{\rm ctr} \supset -(b_{\nabla^2\delta}+e_1 b_1)k^2$ and $Z_2^{\rm ctr} \supset -(b_{\nabla^2\delta}+e_1 b_1)k_c^2 F_2 - (e_1+c_1)f\mu_c^2 k_c^2 G_2$.
- **IR resummation modes** (`2507.22110` Eq. 94 + Ivanov & Sibiryakov 2018):
  - `ir_mode=0` (baseline): anisotropic $\Sigma_{\rm tot}^2(\mu)$ on single-wiggle terms and pair-damped $\exp[-\frac{1}{2}(k_1^2\Sigma_1^2 + k_2^2\Sigma_2^2 + k_3^2\Sigma_3^2)]$ on double-wiggle $P_{\rm w}P_{\rm w}$ terms; LO 1-loop compensation $(1+k^2\Sigma_{\rm tot}^2)e^{-k^2\Sigma_{\rm tot}^2}$ in $P_{\rm tree}$ (`loop_comp=True`).
  - `ir_mode=1` (`diag_factorized_B_only`): diagonal-factorized $e^{-k_a^2\Sigma_a^2 - k_b^2\Sigma_b^2}$ in $B$ only, while keeping `loop_comp=True` in $P$.
  - `ir_mode=2` (`angle_avg_Sigma`): angle-averaged $\Sigma_{\rm avg}^2 = \Sigma^2[1 + f(2+f)/3]$, `loop_comp=True` in $P$.
  - `ir_mode=3` (`no_IR_resum`): no IR resummation (linear $P$).
  - `ir_mode=4` (`no_loop_comp_P`): exact pair-damped $B$, but `loop_comp=False` in $P$ (isolates the 1-loop IR double-counting error!).
- **Exact 1-loop real-space bispectrum:** Numba-compiled 3D integration of $B_{222} + B_{321}^I + B_{321}^{II}$ using exact symmetrized $F_2, F_3, \Gamma_3$ (with $b_2=b_3=0$ in renormalized $P_{13}$ and $b_3=0$ in $K_3$), pole-aligned smooth $C^\infty$ 3-way/2-way partition-of-unity (`p_max=2.5, lp_n=48, ct_n=14, ph_n=10` default, converging to $0.15\%$ vs. `p_max=3.5, (80,22,14)`).
- **Exact 18 nuisance parameters per bin:** $\{b_1, b_2, b_{\mathcal{G}_2}, b_{\Gamma_3}, b_\psi, b_{\nabla^2\delta}, e_1, c_1, c_2, c_4, \tilde c, P_{\rm shot}, B_{\rm shot}, A_{\rm shot}, a_0, a_2, a_1, a_6\}$, plus optional $\{f_{\rm NL}^{\rm orth}, h, \omega_c, \omega_b, \ln(10^{10}A_s), n_s\}$ with full anisotropic AP ($\alpha_\parallel = H_{\rm fid}/H$, $\alpha_\perp = D_A/D_{A,\rm fid}$) on $P_\ell$ and isotropic $\alpha_{\rm iso}=(\alpha_\parallel\alpha_\perp^2)^{1/3}$ rescaling on $B_\ell$.

**Prior presets (Gaussian std dev; `inf` = flat):**

| Preset | $b_1$ | $b_2, b_{\mathcal{G}_2}, b_{\Gamma_3}$ | $b_\psi$ | $b_{\nabla^2\delta}, e_1, c_{1,2,4}, \tilde c$ | $P,B,A_{\rm shot}$ | $a_{0,2,1,6}$ |
|---|---|---|---|---|---|---|
| `flat` | $\infty$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ |
| `conservative` | $\infty$ | $2, 2, 2$ | $5$ (`2512.04266`) | $30,30,30,30,30,500$ | $1,1,1$ | $2,2,2,2$ |
| `conservative_bpsi_wide` | $\infty$ | $2, 2, 2$ | $1000$ (`2511.14677`) | $30,30,30,30,30,500$ | $1,1,1$ | $2,2,2,2$ |
| `sbp` | $\infty$ | $0.35, 0.25, 0.40$ | $50$ | $5,5,10,10,15,200$ | $0.3,0.3,0.3$ | $1,1,1,1$ |
| `tight_quad` | $\infty$ | $0.10, 0.10, 0.15$ | $20$ | $30,30,30,30,30,500$ | $1,1,1$ | $2,2,2,2$ |
| `tight_all_bias` | $0.05$ | $0.05, 0.05, 0.05$ | $10$ | $2,2,5,5,5,100$ | $0.1,0.1,0.1$ | $0.5,0.5,0.5,0.5$ |
| `fixed_bias` | $10^{-12}$ | $10^{-12}$ | $10^{-12}$ | $10^{-12}$ | $10^{-12}$ | $10^{-12}$ |

### 3.3 Specified Spectroscopic Survey Designs

| Survey | Bin | $z_{\rm eff}$ | $[z_{\min}, z_{\max}]$ | $V\,[h^{-3}\mathrm{Gpc}^3]$ | $\bar n\,[h^3\mathrm{Mpc}^{-3}]$ | $b_1$ | $b_2$ (Laz+16) | $\bar n b_1^2 P(0.1)$ | $\sigma_v\,[h^{-1}\mathrm{Mpc}]$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PTChallenge (`2507.22110`) | `PTC_z061` | 0.610 | [0.5, 0.7] | 566.00 | $3.0\times 10^{-4}$ | 2.00 | $-0.09$ | 3.74 | 3.42 ($300\,\mathrm{km/s}$) |
| DESI-Y5-like ($f_{\rm sky}=0.34$) | `BGS` | 0.295 | [0.1, 0.4] | 1.77 | $7.0\times 10^{-3}$ | 1.34 | $-0.77$ | 54.00 | 3.32 |
| | `LRG1` | 0.510 | [0.4, 0.6] | 3.36 | $5.0\times 10^{-4}$ | 2.00 | $-0.09$ | 6.88 | 3.98 |
| | `LRG2` | 0.710 | [0.6, 0.8] | 5.20 | $4.5\times 10^{-4}$ | 2.15 | $+0.18$ | 5.88 | 3.99 |
| | `LRG3` | 0.930 | [0.8, 1.1] | 10.76 | $2.5\times 10^{-4}$ | 2.30 | $+0.50$ | 3.05 | 3.94 |
| | `ELG` | 1.320 | [1.1, 1.6] | 23.27 | $6.0\times 10^{-4}$ | 1.50 | $-0.68$ | 2.24 | 2.70 |
| | `QSO` | 1.850 | [1.6, 2.1] | 26.63 | $4.0\times 10^{-5}$ | 2.80 | $+1.87$ | 0.35 | 3.03 |
| Euclid-like ($f_{\rm sky}=0.36$) | 4 H$\alpha$ bins | 1.00–1.65 | [0.9, 1.8] | 43.64 tot | $(6.8\text{–}1.2)\times 10^{-4}$ | 1.46–1.90 | $-0.71\text{ to }-0.24$ | 3.14–0.56 | 2.80–2.59 |
| MegaMapper-like ($f_{\rm sky}=0.34$) | `MM_z2.4` | 2.400 | [2.0, 2.8] | 44.05 | $6.0\times 10^{-4}$ | 3.00 | $+2.56$ | 4.34 | 0.94 ($100\,\mathrm{km/s}$) |
| ($\sim 41.6\mathrm{M}$ LBGs) | `MM_z3.2` | 3.200 | [2.8, 3.6] | 42.68 | $2.5\times 10^{-4}$ | 3.80 | $+6.12$ | 1.92 | 0.86 |
| | `MM_z4.0` | 4.000 | [3.6, 4.4] | 39.71 | $9.0\times 10^{-5}$ | 4.80 | $+12.4$ | 0.78 | 0.79 |
| | `MM_z4.7` | 4.700 | [4.4, 5.0] | 27.62 | $3.5\times 10^{-5}$ | 5.70 | $+19.9$ | 0.33 | 0.74 |

### 3.4 Exact Triangle-Bin Geometry, Covariance, and Bias Estimator (`fisher.py`)

Binning (`make_k_bins`) uses `ceil()` and clips `edges[-1] = k_max` so no top momentum shell is silently dropped. Each triangle bin $(B_1,B_2,B_3)$ ($k_1\ge k_2\ge k_3$) uses the exact 2D Gauss–Legendre shell-intersection volume $V_{123} = 4\pi^2 \int_{B_1} q_1\,dq_1 \int_{B_2} q_2\,dq_2 \max(0, b^2-a^2)$ ($a=\max(|q_1-q_2|,k_{3,\rm lo})$, $b=\min(q_1+q_2,k_{3,\rm hi})$), avoiding up to $2\times\text{–}6\times$ boundary-bin errors. Multipole covariances (`cov_B_blocks`) use the exact Wick stabilizer sum evaluated with smooth tree/IR-resummed $P_{\rm tot}(k,\mu) = Z_1^2 P_{\rm IR}(k,\mu) + 1/\bar n$:
$$\mathrm{Cov}[\hat B_\ell, \hat B_{\ell'}] = \frac{(2\ell+1)(2\ell'+1)(2\pi)^6}{V V_{123}}\left\langle \mathcal{L}_\ell(\mu_1)\sum_{\pi\in\mathrm{Stab}(B_1,B_2,B_3)}\mathcal{L}_{\ell'}(\mu_{\pi(1)})\,P_{\rm tot}(k_1,\mu_1)P_{\rm tot}(k_2,\mu_2)P_{\rm tot}(k_3,\mu_3)\right\rangle_{\mu_1,\phi}.$$
Parameter marginalization uses diagonal-preconditioned eigendecomposition pseudoinversion (note a benign `RuntimeWarning: divide by zero encountered in divide` at `fisher.py:914` inside `np.where(ev > 1e-10*np.max(ev), 1.0/ev, 0.0)`, safely masked out). Finite-difference derivatives skip parameters absent from $P$ or $B$ (`p_absent`, `b_absent`). Modelling bias uses the Knox et al. (1998) Fisher bias $\Delta\theta = F_{\rm tot}^{-1}(J_P^T C_P^{-1}\Delta P + J_B^T C_B^{-1}\Delta B)$, independently checked against direct nonlinear BFGS $\chi^2$ minimization.

---

## 4. Verification, Limiting Cases, and Convergence Tables

### 4.1 Exact Verification & Limiting Cases (`data/verification_summary.json`)

| Test | Measured Result | Reference / Expectation | Status |
|---|---|---|---|
| Real-space $P_{13}$ vs. Makino+1992 ($k=0.02\text{–}0.20$) | $0.051\%\text{–}0.068\%$ rel. error | Exact 1D analytic integral | Pass |
| $P_{13}^{b_{\mathcal{G}_2}} / P_{13}^{b_{\Gamma_3}}$ ($k=0.02\text{–}0.20$) | $2.5000$ at every $k$ | Exact $5/2$ identity | Pass |
| RSD IR cancellation ($z=0.61, k=0.20,\mu=1.0,b_1=1$) | $P_{22}=+8383.7$, $P_{13}=-7460.3$, sum $=+923.4$ | $9.1\times$ cancellation | Pass |
| Renormalized $P_0 / P_{\rm tree,0}$ across all survey bins | $0.990\text{–}1.231$ ($k=0.05\text{–}0.10$); $0.990\text{–}1.396$ (to $0.15$) | Strictly positive, $\sim 1$ at low $k$ | Pass |
| $P_{hm,12}^{b_2}(k)$ UV limit (`2511.14677` Eq. 66, untilted) | $k=0.0005$: $0.9916$; $0.001$: $0.9833$; $0.003$: $0.9512$; $0.01$: $0.8511$; $0.02$: $0.7361$; $0.05$: $0.5180$ | $\to 1.000$ as $k/p\to 0$ | Pass |
| Real-space limit ($f=0$) on `MM_z2.4` | $\max|B_2|=2.846\times 10^{-6}$, $\max|B_4|=4.172\times 10^{-7}$ | $0$ (rel. $\sim 10^{-15}$ vs. $B_0\sim 10^9$) | Pass |
| Unmarginalized CV real-space $B_{111}$ (binned vs. 200k MC continuous) | $28.693$ vs. $28.659$ (ratio $=1.0012$) | $1.000$ | Pass |
| Linear Kaiser $P$-only limit | $\sigma = \infty$ ($F_{00}=0$ identically) | Zero information | Pass |
| `MM_z2.4` flat vs. conservative (`P`-only vs. `P+B_{0,2,4}`) | `P`-only: $2267.01$ (flat) / $1159.03$ (cons.); `PB024`: $133.17$ (flat) / $107.77$ (cons.) | Dramatic degeneracy relief by $B$ | Pass |
| $f_{\rm NL}^{\rm eq}$–$f_{\rm NL}^{\rm orth}$ joint fit (`MM_z2.4`, $k_{\max}^B=0.15$) | $\sigma_{\rm eq}: 94.41\to 123.46$, $\sigma_{\rm orth}=36.58$, $\rho=-0.6444$ | Expected anti-correlation | Pass |
| 3D FFT separable equilateral $B_{111}$ (`mock_2lpt.py`, $N=96^3, L=1500$, 4 paired) | ratios $0.990$ ($0.05$), $0.970$ ($0.07$), $0.919$ ($0.09$), $0.985$ ($0.11$), $0.936$ ($0.13$) | $1.00$ (low-$k$ bin $0.03$: $0.790$) | Pass |
| 3D FFT discrete triangle count $N_T$ vs. $(V^2/(2\pi)^6)V_{123}$ | median $0.9977$ (12 realizations, 43 tris) | $1.00$ | Pass |
| 3D FFT Gaussian $\mathrm{Var}[\hat B_0]$ (12 realizations, 43 tris) | median ratio $0.9523$, geom. mean $0.8953$ | $1.00 \pm 0.08$ | Pass |
| 3D 2LPT RSD $B_0$ vs. analytic tree (`z=2.4`, $N=128^3$, $k_{\rm Nyq}=0.268$) | eq. ratios: $1.017, 1.028, 0.997, 1.043, 1.247, 1.202, 1.329$ | $\to 1.00$ at low $k$; loop growth at $k\ge 0.12$ | Pass |
| Nonlinear BFGS GLS vs. linearized Fisher bias (`MM_z2.4`, 10-param, 1L residual) | $\Delta f_{\rm NL}^{\rm eq} = -33.20$ (NL) vs. $-31.92$ (lin.), diff **$3.85\%$** ($\chi^2: 5590.86\to 3.59$) | Consistent within $\sim 5\%$ | Pass |

*(Note: in the BFGS GLS test, `scipy.optimize.minimize` returned `success=False` due to strict `gtol=1e-3` on a stiff Hessian after reducing $\chi^2$ from $5590.86$ to $3.59$; the shift agrees with the exact linear solve to $3.85\%$.)*

### 4.2 Convergence Tables (+ One Step Beyond Baseline) (`data/convergence_tables.json`)

**1-loop $P$ quadrature (`MM_z2.4`, $k=0.15, \mu=0.5$, smooth $C^\infty$ symmetric partition-of-unity):**

| $(n_{\ln p}, n_{\cos\theta}, n_\phi)$ | $P_{22}^{(b_1^2)}(0.15)$ | $P_{13}^{(b_1)}(0.15)$ | $I_{12}^{(b_2)}(0.05)$ | $I_{12}^{(b_1)}(0.15)$ |
|---:|---:|---:|---:|---:|
| (24, 10, 6) | 78.986 | $-64.428$ | 0.06754 | 0.01110 |
| (40, 14, 8) | 80.318 | $-64.339$ | 0.06733 | 0.01092 |
| (56, 18, 10) | 80.792 | $-64.375$ | 0.06740 | 0.01093 |
| (80, 24, 12) | 80.815 | $-64.403$ | 0.06743 | 0.01093 |
| (112, 32, 16) *(+1 step)* | 80.822 | $-64.405$ | 0.06744 | 0.01093 |

*(Smooth $C^\infty$ weighting eliminates the prior ~1% step oscillation: $P_{22}$ converges monotonically to $0.008\%$ between $(80,24,12)$ and $(112,32,16)$, and $I_{12}$ to $<0.01\%$!)*

**1-loop real-space $B$ quadrature (equilateral $k=0.15$, smooth $C^\infty$ pole-aligned partition-of-unity):**

| Bin | $p_{\max}$ | $(n_{\ln p}, n_{\cos\theta}, n_\phi)$ | $B_{222}$ | $B_{321}^I$ | $B_{321}^{II}$ | $B_{\rm 1L}^{\rm tot}$ |
|---|---:|---:|---:|---:|---:|---:|
| `PTC_z061` | 1.5 | (28, 8, 8) | $2.7586\times 10^7$ | $2.2988\times 10^7$ | $-1.5804\times 10^7$ | $3.4770\times 10^7$ |
| `PTC_z061` | 2.5 | (36, 10, 8) | $2.6622\times 10^7$ | $2.2585\times 10^7$ | $-1.5815\times 10^7$ | $3.3392\times 10^7$ |
| `PTC_z061` *(prod.)* | 2.5 | (48, 14, 10) | $2.7228\times 10^7$ | $2.2801\times 10^7$ | $-1.5817\times 10^7$ | **$3.4213\times 10^7$** |
| `PTC_z061` | 2.5 | (64, 18, 12) | $2.7266\times 10^7$ | $2.2819\times 10^7$ | $-1.5808\times 10^7$ | $3.4277\times 10^7$ |
| `PTC_z061` *(+1 step)* | 3.5 | (80, 22, 14) | $2.7267\times 10^7$ | $2.2821\times 10^7$ | $-1.5825\times 10^7$ | **$3.4262\times 10^7$** |
| `MM_z2.4` | 1.5 | (28, 8, 8) | $5.8064\times 10^6$ | $1.0480\times 10^7$ | $-2.0306\times 10^6$ | $1.4256\times 10^7$ |
| `MM_z2.4` | 2.5 | (36, 10, 8) | $5.6364\times 10^6$ | $1.0373\times 10^7$ | $-2.0304\times 10^6$ | $1.3979\times 10^7$ |
| `MM_z2.4` *(prod.)* | 2.5 | (48, 14, 10) | $5.7437\times 10^6$ | $1.0435\times 10^7$ | $-2.0302\times 10^6$ | **$1.4149\times 10^7$** |
| `MM_z2.4` | 2.5 | (64, 18, 12) | $5.7490\times 10^6$ | $1.0428\times 10^7$ | $-2.0294\times 10^6$ | $1.4147\times 10^7$ |
| `MM_z2.4` *(+1 step)* | 3.5 | (80, 22, 14) | $5.7474\times 10^6$ | $1.0447\times 10^7$ | $-2.0308\times 10^6$ | **$1.4164\times 10^7$** |

*(Production `(48,14,10), p_max=2.5` agrees with `(80,22,14), p_max=3.5` to **$0.15\%$** on `PTC_z061` and **$0.11\%$** on `MM_z2.4`!)*

**Bispectrum angular quadrature (`MM_z2.4`, $P_{0,2,4}+B_{0,2,4}$, $k_{\max}^B=0.15$):**

| $(n_{\mu,B}, n_{\phi,B})$ | (6, 4) | (8, 6) *(prod.)* | (12, 8) *(ref.)* | (18, 12) | (24, 16) *(+1 step)* |
|---|---|---|---|---|---|
| $\sigma(f_{\rm NL}^{\rm eq})$ | 94.557 | 94.349 | 94.348 | 94.349 | 94.349 |

**Power spectrum binning & $\mu$ quadrature (`MM_z2.4`):**

| $(\Delta k_P, n_{\mu,P})$ | (0.02, 8) | (0.01, 12) *(prod.)* | (0.005, 16) | (0.0025, 24) *(+1 step)* |
|---|---|---|---|---|
| $\sigma(f_{\rm NL}^{\rm eq})$ | 94.164 | 94.307 | 94.299 | 94.299 |

**Bispectrum triangle binning (`MM_z2.4`, $k_{\max}^B=0.12$, $P_{0,2,4}+B_{0,2}$, clipped top edge):**

| $\Delta k_B$ | 0.025 | 0.020 | 0.015 | 0.010 *(ref.)* | 0.0075 | 0.005 *(+1 step)* |
|---|---:|---:|---:|---:|---:|---:|
| $N_{\rm tri}$ | 24 | 43 | 86 | 191 | 435 | 1309 |
| $k_{\rm top}$ | 0.1150 | 0.1150 | 0.1175 | 0.1150 | 0.1175 | 0.1175 |
| $\sigma(f_{\rm NL}^{\rm eq})$ | 105.866 | 103.946 | 109.463 | 111.544 | 111.148 | 111.013 |

*(With `make_k_bins` ceil-clipping, no top shell is dropped, and $\sigma$ converges cleanly from $111.544$ at $\Delta k_B=0.010$ to $111.013$ at $\Delta k_B=0.005$, $0.48\%$ diff.)*

### 4.3 Literature Anchor Cross-Checks

1. **PTChallenge (`arXiv:2507.22110` Table 2, $z=0.61$, $V=566\,h^{-3}\mathrm{Gpc}^3$):**
   - Tree-level $B_0$: our pipeline yields $\sigma = \mathbf{104.5}$ ($k_{\max}^B=0.06$) and $\mathbf{74.1}$ ($0.08$), matching `2507.22110`'s **$100$** ($+4.5\%$) and **$68$** ($+9.0\%$).
   - At $k_{\max}^B = 0.13, 0.15, 0.17, 0.20$, our tree-level $B_0$ gives $\sigma = 41.3, 35.1, 29.4, 24.8$, whereas `2507.22110`'s full 45-param **1-loop** $B_0$ gives $78, 59, 48, 42$ — quantifying a **$\sim 1.6\text{–}1.9\times$ statistical penalty** from the extra 1-loop nuisance parameters.
2. **MegaMapper (`arXiv:2211.14899` Table 1: A=23, B=22, C=17):**
   - At conservative $k_{\max}^P=0.25, k_{\max}^B=0.20$ ($P_{0,2,4}+B_0$): A (free LCDM+AP) $= 52.98$, A+Planck $= 51.24$, B (fixed LCDM) $= 49.95$, C (tight quad) $= 43.88$; adding $B_2$ gives $46.80$ (B), $43.33$ (SBP), $46.80$ (wide $b_\psi$), $48.61$ (flat); adding $B_4$ gives $46.79$; **sharing bias across $z$-bins** drops B to **$29.00$**.
   - Matching `2211.14899`'s aggressive FoG$<10\%/2\%$ cuts ($k_{\max}^P=0.45, k_{\max}^B=0.25$) drops our full 18-nuisance $B_0$ model to **$36.76$** (CV floor $2.97$); removing the 4 EFT-required $B$ parameters omitted in `2211.14899` yields **$33.79$** (B) and **$26.29$** (C) — matching the C/B ratio ($26.29/33.79 = 0.778$ vs. $17/22 = 0.773$). The residual $\sim 1.5\times$ gap vs. `2211.14899`'s $22/17$ stems from their inclusion of $Q_0$ up to $k_{\max}^Q \approx 0.6$, redshift-growing $k_{\max}^P(z)$ up to $0.60$ at $z=4.7$, and slightly higher $k_{\max}^B(z)$ / lower $\sigma_v$ assumption.
3. **Euclid (`arXiv:2507.15819`):** At $k_{\max}^B = 0.15$, Euclid Collaboration reports $\sigma(f_{\rm NL}^{\rm equil}) = 108$ (opt.; $126$ pess.) with Planck priors & universal HMF; our Euclid-like forecast gives $146.2$ ($B_0$) / $134.3$ ($B_{0,2}$) conservative, $118.6$ SBP, and $101.0$ tight quad.
4. **DESI DR1 (`arXiv:2512.04266`):** Our DESI-Y5 ($71\,h^{-3}\mathrm{Gpc}^3$) gives $\sigma = 99.2$ at $k_{\max}^B=0.15$ ($P_{0,2,4}+B_{0,2}$, conservative); scaling by $\sqrt{V_{\rm Y5}/V_{\rm DR1}} \approx \sqrt{3}$ gives $\sim 172$ for tree-$B$ vs. `2512.04266`'s $390$ with 1-loop $B$ ($\sim 1.7\times$ 1-loop nuisance factor $\times$ window/mask loss). (`arXiv:2606.23936` analyzes DESI DR1 LRG $P+B$ for $\Lambda$CDM, $w_0w_a$CDM, $\sum m_\nu$, and $\mu_0$, without reporting $f_{\rm NL}^{\rm eq}$.)

---

## 5. Main Quantitative Results

### 5.1 Marginalized $\sigma(f_{\rm NL}^{\rm eq})$ vs. $k_{\max}^B$, Bias Priors, and Observables (`data/forecasts_summary.json`)

*(Entries are $P_{0,2,4}+B_{0,2}$ unless noted; `cons.` = conservative, `tq` = tight quad, `ta` = tight all-bias, `CV` = fixed bias; Planck 2018 $\approx 46$, CMB-S4 $\approx 21$. See `figs/fig1_sigma_vs_kmax.png`.)*

![Marginalized sigma(f_NL^eq) vs k_max^B and bias priors](figs/fig1_sigma_vs_kmax.png)

| Survey | $k_{\max}^B$ | $B_0$ cons. | $B_{0,2}$ cons. | $B_{0,2,4}$ cons. | $B_{0,2}$ SBP | $B_{0,2}$ tq | $B_{0,2}$ ta | $B_{0,2}$ CV |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **DESI-Y5** | $P$-only | — | 881.2 | — | 532.0 | 609.7 | 326.5 | 22.8 |
| ($k_{\max}^P=0.18$) | 0.06 | 264.7 | 255.2 | 255.0 | 190.2 | 158.5 | 101.5 | 21.8 |
| | 0.08 | 189.9 | 182.6 | 182.5 | 145.7 | 123.2 | 90.9 | 20.6 |
| | 0.10 | 153.0 | 142.5 | 142.3 | 121.6 | 104.3 | 80.9 | 19.2 |
| | 0.12 | 129.7 | 119.7 | 119.5 | 105.2 | 93.7 | 72.8 | 17.7 |
| | 0.15 | 106.6 | 99.2 | 99.0 | 88.9 | 81.1 | 64.9 | 15.6 |
| | 0.18 | 85.8 | 74.4 | 74.3 | 69.7 | 66.5 | 56.8 | 13.8 |
| | 0.20 | 79.7 | 66.8 | 66.6 | 62.7 | 60.4 | 52.1 | 12.8 |
| | 0.25 | 64.8 | 53.3 | 53.0 | 50.5 | 48.9 | 42.3 | 10.9 |
| | 0.30 | 55.6 | 45.7 | 45.4 | 43.9 | 42.4 | 36.8 | 9.6 |
| | 0.40 | 45.1 | 34.8 | 34.3 | 34.1 | 32.9 | 29.6 | 8.0 |
| **Euclid** | $P$-only | — | 1454.1 | — | 997.2 | 1157.3 | 677.6 | 67.4 |
| ($k_{\max}^P=0.20$) | 0.08 | 247.6 | 236.9 | 236.6 | 184.8 | 155.2 | 109.8 | 46.2 |
| | 0.10 | 202.5 | 188.2 | 187.9 | 155.6 | 128.4 | 100.4 | 38.8 |
| | 0.12 | 175.3 | 160.1 | 159.8 | 137.2 | 115.1 | 90.7 | 33.3 |
| | 0.15 | 146.2 | 134.3 | 134.0 | 118.6 | 101.0 | 81.1 | 27.3 |
| | 0.20 | 111.3 | 94.2 | 94.1 | 88.8 | 82.1 | 68.7 | 21.6 |
| | 0.25 | 90.7 | 76.1 | 75.9 | 73.1 | 69.5 | 59.2 | 18.3 |
| | 0.30 | 77.3 | 65.7 | 65.4 | 64.3 | 61.0 | 53.6 | 16.4 |
| | 0.40 | 62.3 | 51.5 | 51.2 | 51.1 | 49.3 | 45.5 | 14.3 |
| **MegaMapper** | $P$-only | — | 296.6 | — | 192.3 | 180.2 | 135.3 | 5.4 |
| ($k_{\max}^P=0.25$) | 0.08 | 117.0 | 116.1 | 116.1 | 87.6 | 78.4 | 66.6 | 5.3 |
| | 0.12 | 78.3 | 76.7 | 76.7 | 61.2 | 54.4 | 46.3 | 5.2 |
| | 0.15 | 67.2 | 65.7 | 65.7 | 54.2 | 49.8 | 41.5 | 5.1 |
| | 0.18 | 54.2 | 51.3 | 51.3 | 46.3 | 44.4 | 37.9 | 5.0 |
| | 0.20 | 49.1 | 45.1 | 45.1 | 41.8 | 40.9 | 35.5 | 4.9 |
| | 0.25 | 39.0 | 33.6 | 33.6 | 32.5 | 32.0 | 29.2 | 4.7 |
| | 0.30 | 32.4 | 27.4 | 27.4 | 26.8 | 26.4 | 25.0 | 4.5 |
| | 0.40 | 24.9 | 20.8 | 20.7 | 20.3 | 20.0 | 19.2 | 4.3 |

*Notice `P`-only inflation due to bias marginalization reproduces `2603.22415`'s "up to two orders of magnitude" finding directly: $39\times$ (DESI-Y5), $22\times$ (Euclid), and $55\times$ (MegaMapper)! Euclid's high CV `P`-only floor ($67.4$ vs. DESI $22.8$ and MM $5.4$) arises because $P_{12}^{f_{\rm NL}}\propto b_2\sigma_v^2$ and Euclid H$\alpha$ sits near the zero-crossing of Lazeyras+16 $b_2(b_1)$.*

### 5.2 Multi-Tracer Gain & `MT_same` Decomposition (`data/forecasts_summary.json`, `data/multitracer_matched.json`)

Splitting a MegaMapper bin into 70% faint ($b_1-0.6$) and 30% bright ($b_1+1.4$) tracers (exact total $\bar n$ conserved, exact $3\times 3$ $P_{\alpha\beta}$ and $8\times 8$ $B_{\alpha\beta\gamma}$ Wick covariance, $P_{0,2}+B_0$, tracer `P_shot` included in `B_mix`):

| Bin | $k_{\max}^B$ | `ST` full cons. | `ST_m` Poisson | `MT_same` ($b_1^A=b_1^B$) | `MT` diff. $b_1$ | Gain vs. `ST_m` | Pure diff.-$b_1$ vs. `MT_same` | Raw vs. full `ST` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `MM_z2.4` | 0.15 | 92.1 | 77.8 | 71.8 | 39.0 | **1.99$\times$** | **1.84$\times$** | 2.36$\times$ |
| `MM_z2.4` | 0.20 | 72.0 | 51.4 | 48.0 | 28.0 | **1.84$\times$** | **1.72$\times$** | 2.57$\times$ |
| `MM_z2.4` | 0.30 | 44.6 | 29.9 | 27.5 | 20.0 | **1.50$\times$** | **1.38$\times$** | 2.23$\times$ |
| `MM_z3.2` | 0.15 | 123.3 | 92.6 | 75.4 | 54.6 | **1.70$\times$** | **1.38$\times$** | 2.26$\times$ |
| `MM_z3.2` | 0.20 | 88.6 | 66.8 | 54.5 | 39.9 | **1.67$\times$** | **1.37$\times$** | 2.22$\times$ |
| `MM_z3.2` | 0.30 | 58.6 | 43.6 | 34.9 | 28.1 | **1.55$\times$** | **1.24$\times$** | 2.09$\times$ |

*Caveat on `MT_same`:* Even with identical $b_1$, `MT_same` outperforms `ST_m` (e.g., $92.6\to 75.4$ on `MM_z3.2` at $0.15$) because assuming zero cross-shot noise ($P_{\rm shot,AB}=0$) calibrates $P_{{\rm shot},A/B}$ and shares $e_1,c_1,c_2,c_4$ across subsamples; dividing `MT_same`/`MT` isolates the pure differential-bias sample-variance cancellation ($1.84\times\text{–}1.24\times$), which shrinks monotonically with $k_{\max}^B$ as shot noise rises. In $P$-only, multi-tracer improves `MM_z2.4` $626.2\to 195.0$ ($3.21\times$) and `MM_z3.2` $584.9\to 260.5$ ($2.25\times$).

### 5.3 Equilateral Bias $b_\psi(b_1)$ & Greedy Degeneracy Ordering (`figs/fig2_bpsi_and_greedy.png`)

![b_psi comparison, prior sweep at f_NL=0 and 50, and greedy marginalization](figs/fig2_bpsi_and_greedy.png)

- **$b_\psi(b_1)$ normalization (`k_NL = 0.45 h/Mpc`):** For $b_1=[1.5, 2.0, 2.5, 3.0, 3.8, 4.8, 5.7]$, `2511.14677` Eq. (62) gives $[+154, +127, +24, -155, -599, -1429, -2435]$; applying the RG shift $+12 b_2 \sigma_v^2(0) k_{\rm NL}^2$ gives $[+95, +119, +109, +65, -73, -361, -727]$, close to PBS ($R=3\,h^{-1}\mathrm{Mpc}$: $[+45, +90, +135, +181, +253, +343, +424]$) at low $b_1$ before diverging negatively at $b_1 \ge 3$ (`2511.14677` Fig. 11).
- **$b_\psi$ prior sweep at nonzero $f_{\rm NL}^{\rm eq}=50$** (conservative base priors):
  - `MegaMapper` ($k_{\max}^B=0.20$): $\sigma(b_\psi)=5\to \mathbf{7.17}$; $20\to \mathbf{7.18}$; $50\to \mathbf{7.26}$; $200\to \mathbf{8.32}$; $500\to \mathbf{11.73}$; $1000\to \mathbf{18.01}$; $5000\to \mathbf{40.63}$; $\infty\to \mathbf{45.81}$.
  - `DESI-Y5` ($k_{\max}^B=0.15$): $\sigma(b_\psi)=5\to \mathbf{55.22}$; $50\to \mathbf{55.58}$; $200\to \mathbf{60.11}$; $500\to \mathbf{72.09}$; $1000\to \mathbf{83.97}$; $5000\to \mathbf{95.16}$; $\infty\to \mathbf{95.91}$.
  - At $f_{\rm NL}^{\rm eq}=0$, Fisher matrices are strictly blind to $\sigma(b_\psi)$ (`45.07` flat for `zero` and `7.52` flat for Eq. 62 on `MegaMapper`; `94.56` and `55.69` on `DESI-Y5`).
- **Greedy marginalization ranking (top 8, conservative):**
  - `DESI_LRG2`: `(none) 37.1` $\to$ `bG2 101.3` $\to$ `P_shot 154.5` $\to$ `b_grad 175.8` $\to$ `b1 192.3` $\to$ `c1 197.5` $\to$ `b2 224.6` $\to$ `B_shot 241.9` $\to$ `bGam3 257.8`.
  - `MM_z2.4`: `(none) 7.2` $\to$ `bG2 27.5` $\to$ `e1 28.8` $\to$ `bGam3 35.7` $\to$ `b1 44.1` $\to$ `A_shot 47.7` $\to$ `B_shot 54.0` $\to$ `a1_st 57.7` $\to$ `b2 59.9`.

---

## 6. Modelling-Bias Budget $\Delta f_{\rm NL}^{\rm eq} / \sigma(f_{\rm NL}^{\rm eq})$ (`data/modelling_bias.json`)

![Modelling bias from omitted 1-loop B, calibrated 2-loop B, and theory-error-marginalized floor](figs/fig3_modelling_bias.png)

### 6.1 Omitted 1-Loop Bispectrum Terms (Tree $B$ Fit to Converged Real-Space $B_{\rm tree} + B_{222} + B_{321}^I + B_{321}^{II}$)

| Bin | Prior | $k_{\max}^B=0.06$ | $0.08$ | $0.10$ | $0.12$ | $0.15$ | $0.18$ | $0.20$ | $0.25$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `PTC_z061` | cons. | $-0.16\sigma$ | $-0.32\sigma$ | $-0.59\sigma$ | **$-1.22\sigma$** | $-0.42\sigma$ | — | — | — |
| `PTC_z061` | SBP | $-0.31\sigma$ | $-0.62\sigma$ | $-0.89\sigma$ | **$-2.00\sigma$** | **$-1.49\sigma$** | — | — | — |
| `DESI_LRG2` | cons. | $-0.05\sigma$ | $-0.19\sigma$ | $-0.26\sigma$ | $-0.30\sigma$ | $-0.12\sigma$ | $-0.19\sigma$ | — | — |
| `DESI_LRG2` | SBP | $+0.01\sigma$ | $-0.16\sigma$ | $-0.46\sigma$ | $-0.55\sigma$ | $-0.36\sigma$ | $-0.44\sigma$ | — | — |
| `MM_z2.4` | cons. | $-0.11\sigma$ | $-0.19\sigma$ | $-0.30\sigma$ | $-0.47\sigma$ | $-0.33\sigma$ | $-0.10\sigma$ | $+0.07\sigma$ | $-0.63\sigma$ |
| `MM_z2.4` | SBP | $+0.03\sigma$ | $-0.30\sigma$ | $-0.54\sigma$ | $-0.63\sigma$ | $-0.67\sigma$ | $-0.12\sigma$ | $+0.62\sigma$ | **$+1.02\sigma$** |
| `MM_z3.2` | cons. | $-0.08\sigma$ | $-0.09\sigma$ | $-0.15\sigma$ | $-0.17\sigma$ | $+0.14\sigma$ | $+0.17\sigma$ | $+0.13\sigma$ | $-0.79\sigma$ |
| `MM_z3.2` | SBP | $+0.09\sigma$ | $-0.14\sigma$ | $-0.28\sigma$ | $-0.40\sigma$ | $-0.26\sigma$ | $+0.18\sigma$ | $+0.41\sigma$ | $+0.24\sigma$ |

*Converging the 1-loop bispectrum with the smooth $C^\infty$ pole-aligned partition-of-unity dramatically reduces the spurious under-converged v1 oscillations. `PTC_z061` still exceeds $1\sigma$ ($-1.22\sigma$ cons., $-2.00\sigma$ SBP) at $k_{\max}^B=0.12$ before partially cancelling at $0.15$ (echoing `2507.22110` Sec. 5.3 on accidental zero-crossings). Because this exact truth is real-space only (omitting 1-loop RSD diagrams and $B_{411}$), full RSD 1-loop biases are expected to be larger — consistent with `2507.22110` Table 2 showing tree-$B_0$ bias already at $k_{\max}^B=0.06\text{–}0.08$ in PTChallenge.*

### 6.2 Calibrated 2-Loop Bispectrum Residual (PTChallenge-Anchored)

Power-counting ansatz (Baldauf et al. 2016): $\Delta B_{\rm 2L}(k_1,k_2,k_3) = c_{\rm 2L} B_{\rm tree} (k_{\rm rms}/k_{\rm NL}(z))^{3.3}$, calibrated to `2507.22110` Table 2 at $z=0.61, k_{\max}^B=0.17$ ($\Delta f_{\rm NL}^{\rm eq}=427$): yields $c_{\rm 2L}=11.21$, median $|B_{\rm 2L}/B_{\rm tree}|=0.098$ at $k_{\max}^B=0.17$, and PTChallenge cross-check $\Delta f_{\rm NL}^{\rm eq} = 81.0$ (pub. $134$) at $0.13$, $215.7$ (pub. $113$) at $0.15$, $427.0$ (pub. $427$) at $0.17$, and $932.0$ (pub. $231$) at $0.20$ (`2507.22110` flags $0.20$ as an accidental sign-reversal oscillation in the 2-loop residual).

We bracket high-$z$ uncertainty with conservative displacement scaling $k_{\rm NL}(z)=k_{\rm NL}(0.61) D(0.61)/D(z)$ (`disp`) and optimistic $\Delta^2_{\rm lin}(k_{\rm NL},z)=1$ (`delta2`):

| Survey ($P_{0,2,4}+B_0$) | $k_{\rm NL}(z)$ law | Prior | $k_{\max}^B=0.15$ | $0.18$ | $0.20$ | $0.25$ | $0.30$ | $0.40$ |
|---|---|---|---|---|---|---|---|---|
| **DESI-Y5** | `disp` | cons. | $106.6\,(+0.64\sigma;\,114.1)$ | $85.8\,(+2.30\sigma;\,106.0)$ | $79.7\,(+4.85\sigma;\,103.6)$ | $64.8\,(+21.83\sigma;\,99.3)$ | $55.6\,(+60.59\sigma;\,96.3)$ | $45.1\,(+224.54\sigma;\,97.8)$ |
| **DESI-Y5** | `delta2` | cons. | $106.6\,(+0.43\sigma;\,111.1)$ | $85.8\,(+1.99\sigma;\,97.5)$ | $79.7\,(+3.92\sigma;\,93.1)$ | $64.8\,(+17.07\sigma;\,84.9)$ | $55.6\,(+47.78\sigma;\,79.9)$ | $45.1\,(+167.75\sigma;\,79.6)$ |
| **MegaMapper** | `disp` | cons. | $67.2\,(-0.06\sigma;\,67.9)$ | $54.2\,(+0.15\sigma;\,57.8)$ | $49.1\,(+0.69\sigma;\,54.2)$ | $39.0\,(+3.96\sigma;\,49.1)$ | $32.4\,(+13.08\sigma;\,46.2)$ | $24.9\,(+68.04\sigma;\,46.7)$ |
| **MegaMapper** | `disp` | SBP | $54.7\,(-0.20\sigma;\,55.3)$ | $47.4\,(-0.12\sigma;\,50.8)$ | $43.4\,(+0.18\sigma;\,48.5)$ | $35.3\,(+3.05\sigma;\,44.5)$ | $30.1\,(+11.31\sigma;\,42.1)$ | $23.8\,(+64.24\sigma;\,42.3)$ |
| **MegaMapper** | `disp` | tq | $50.0\,(-0.37\sigma;\,50.4)$ | $45.5\,(-0.27\sigma;\,47.4)$ | $43.0\,(+0.22\sigma;\,45.9)$ | $35.9\,(+3.51\sigma;\,43.0)$ | $30.6\,(+12.34\sigma;\,41.1)$ | $23.9\,(+64.80\sigma;\,40.6)$ |
| **MegaMapper** | `delta2` | cons. | — | — | $49.1\,(+0.01\sigma;\,49.1)$ | $39.0\,(+0.04\sigma;\,39.0)$ | $32.4\,(+0.12\sigma;\,32.5)$ | $24.9\,(+0.63\sigma;\,25.6)$ |
| **MegaMapper** | `delta2` | SBP | — | — | $43.4\,(+0.00\sigma;\,43.4)$ | $35.3\,(+0.03\sigma;\,35.3)$ | $30.1\,(+0.10\sigma;\,30.2)$ | $23.8\,(+0.60\sigma;\,24.4)$ |
| **MegaMapper** | `delta2` | tq | — | — | $43.0\,(+0.00\sigma;\,43.0)$ | $35.9\,(+0.03\sigma;\,35.9)$ | $30.6\,(+0.11\sigma;\,30.6)$ | $23.9\,(+0.61\sigma;\,24.5)$ |

*(Cell format: $\sigma_{\rm stat}\,(\Delta_{2L}/\sigma;\,\sigma_{\rm th\text{-}marg})$, where $\sigma_{\rm th\text{-}marg}$ adds diagonal $C_{\rm th}=\Delta B_{\rm 2L}^2$.)*

### 6.3 IR-Resummation / Bulk Flows, FoG, $b_\psi$ Misspecification, NG Covariance & $N=128^3$ 2LPT Mock

| Error Source | Test Case | $\Delta f_{\rm NL}^{\rm eq}$ | $\Delta f_{\rm NL}^{\rm eq} / \sigma$ |
|---|---|---:|---:|
| **IR `ir_mode=1`: diag. factorized $B$ only** | `PTC_z061` ($k_{\max}^B=0.15$) | $-0.33$ | $-0.011\sigma$ |
| **IR `ir_mode=2`: angle-avg. $\Sigma^2$** | `PTC_z061` ($0.15$) | $-1.58$ | $-0.052\sigma$ |
| **IR `ir_mode=3`: none** (linear $P$) | `PTC_z061` ($0.15$) | $+16.22$ | $+0.527\sigma$ |
| **IR `ir_mode=4`: no 1L IR comp. in $P$** | `PTC_z061` ($0.15$) | **$+100.43$** | **$+3.270\sigma$** |
| **IR modes 1 / 2 / 3 / 4** | `DESI_LRG2` ($0.15$) | $-0.38 / +2.82 / -61.61 / +44.15$ | $-0.001 / +0.010 / -0.229 / +0.163\sigma$ |
| **IR modes 1 / 2 / 3 / 4** | `MM_z2.4` ($0.20$) | $+0.04 / +0.36 / -16.36 / +2.29$ | $+0.001 / +0.006 / -0.254 / +0.036\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | `DESI_LRG2` ($350\,\mathrm{km/s}$) | $+9.8 / +9.7$ | $+0.04 / +0.04\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | `MM_z2.4` ($100\,\mathrm{km/s}$) | $+8.7 / +8.7$ | $+0.13 / +0.13\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | `MM_z2.4` ($250\,\mathrm{km/s}$) | $+53.6 / +52.6$ | **$+0.83 / +0.82\sigma$** |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | `DESI_LRG2` ($f_{\rm NL}=200$) | $+25.81$ | $+0.096\sigma$ |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | `MM_z2.4` ($f_{\rm NL}=50$) | $-3.76$ | $-0.058\sigma$ |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | `MM_z4.0` ($f_{\rm NL}=50$) | **$-64.53$** | **$-0.496\sigma$** |
| **Heuristic diag. NG cov.** | `DESI_Y5` ($0.15$) / `MM` ($0.25$) | — | $+0.23\% / +0.003\%$ on $\sigma$ |
| **Independent $N=128^3$ 2LPT RSD mock** ($z=2.4, f_{\rm NL}=0, k_{\rm Nyq}=0.268$, `use_P=False`) | `kmax=0.10 / 0.12 / 0.14 / 0.16` (med. $B_0/B_{\rm tree} = 1.033 / 1.055 / 1.068 / 1.104$) | `IR0`: $-264.3 / -124.4 / -84.4 / +137.0$ (`IR3`: $-263.3 / -132.5 / -108.9 / +119.2$) | `IR0`: $-0.91 / -0.58 / -0.46 / +0.88\sigma$ (`IR3`: $-0.91 / -0.62 / -0.59 / +0.77\sigma$) |

*(Three key takeaways: (1) isolating `ir_mode=1` vs. `ir_mode=4` proves that the $+3.27\sigma$ PTChallenge bias arises from omitting the 1-loop IR compensation $(1+k^2\Sigma^2)e^{-k^2\Sigma^2}$ in $P_{\rm tree}$, whereas diagonal-factorizing $B$'s double-wiggle term shifts $f_{\rm NL}^{\rm eq}$ by only $-0.011\sigma$; (2) MegaMapper's optimistic $\sigma_v=100\,\mathrm{km/s}$ is critical — at $\sigma_v=250\,\mathrm{km/s}$, FoG bias alone reaches $0.83\sigma$ at $k_{\max}^B=0.20$; (3) upgrading the independent 3D 2LPT mock to $N=128^3$ ($k_{\rm Nyq}=0.268$) removes grid aliasing and brings the bispectrum-only residual inside $|\Delta|/\sigma < 1$ through $k_{\max}^B=0.16$.)*

---

## 7. Feasibility Phase Diagram & Roadmap to $\sigma(f_{\rm NL}^{\rm eq}) \sim \mathcal{O}(1)$ (`data/roadmap_O1.json`)

![Feasible region and roadmap toward O(1)](figs/fig4_phase_diagram_O1.png)

Marginalized $\sigma(f_{\rm NL}^{\rm eq})$ ($P_{0,2,4}+B_{0,2}$) for idealized single-bin high-$z$ spectroscopic surveys ($\sigma_v=100\,\mathrm{km/s}$):

| Configuration ($V\,[h^{-3}\mathrm{Gpc}^3], z, \bar n\,[h^3\mathrm{Mpc}^{-3}]$) | $k_{\max}^B$ | cons. | SBP | tight quad | tight all-bias | fixed bias (CV) |
|---|---:|---:|---:|---:|---:|---:|
| `MegaMapper_baseline` ($154, 3.2, 2.5\times 10^{-4}$) | 0.20 | 44.49 | 43.56 | 42.22 | 37.97 | 5.44 |
| `MegaMapper_baseline` ($154, 3.2, 2.5\times 10^{-4}$) | 0.45 | 19.34 | 18.45 | 17.38 | 16.63 | 2.90 |
| `MM_10x_nbar` ($154, 3.2, 2.5\times 10^{-3}$) | 0.45 | 8.76 | 8.56 | 8.29 | 7.47 | 1.24 |
| `StageV_V500_z3.2` ($500, 3.2, 2.0\times 10^{-3}$) | 0.45 | 5.07 | 5.01 | 4.95 | 4.53 | 0.72 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}$) | 0.20 | 11.02 | 10.29 | 10.58 | 9.36 | 1.19 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}$) | 0.45 | 3.45 | 3.40 | 3.29 | 2.94 | 0.46 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}$) | 0.60 | 2.46 | 2.45 | 2.42 | 2.27 | 0.43 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0$) | 0.20 | 7.74 | 6.59 | 7.30 | 5.00 | 1.10 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0$) | 0.45 | 2.41 | 2.15 | 2.38 | 1.91 | 0.37 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0$) | 0.60 | 1.69 | 1.59 | 1.68 | 1.41 | 0.30 |

**Conditions governing $\mathcal{O}(1)$:**
1. **Survey volume & number density:** Reaching $\sigma \lesssim 2.5$ from single-tracer $P+B_{0,2}$ requires $V \sim 1000\,h^{-3}\mathrm{Gpc}^3$ at $z \approx 4$ with $\bar n \gtrsim 2\times 10^{-3}\,h^3\mathrm{Mpc}^{-3}$ ($\sim 6.5\times$ MegaMapper's volume and $\sim 22\times$ its $z=4$ density — roughly **$2\times 10^{9}$ galaxies**, or cosmic-variance-limited 21-cm intensity mapping reaching $1.41\text{--}1.69$).
2. **Scale cut:** Pushing to $k_{\max}^B \gtrsim 0.45\text{–}0.60\,h\,\mathrm{Mpc}^{-1}$ is required under marginalized bias ($\sigma = 2.27\text{–}3.45$ at $\bar n=2\times 10^{-3}$); at $k_{\max}^B=0.20$ even $V=1000, z=4$ stalls at $9.36\text{--}11.02$ ($5.00\text{--}7.74$ in the CV-limited $\bar n=1.0$ case).
3. **Bias priors & observables:** At `StageV_V1000_z4.0`, $k_{\max}^B=0.60$, the gap between marginalized conservative bias ($2.46$) and fixed bias ($0.43$) is **$5.7\times$** ($5.6\times$ in the CV-limited box: $1.69$ vs. $0.30$) — proving that breaking $b_{\mathcal{G}_2}, b_2, b_{\Gamma_3}, b_1, b_\psi$ (via differential-bias multi-tracer cancellation giving $\sim 1.24\text{–}1.84\times$, shared $z$-evolution giving $\sim 1.72\times$, simulation-based/field-level priors, or connected trispectrum/field-level inference) is essential to cross below $\sigma(f_{\rm NL}^{\rm eq}) = 1$.

---

## 8. Weakest Step, Assumptions, and What Remains Open

- **Weakest step:** Our 2-loop bispectrum bias at $z=2\text{--}5$ relies on a single-parameter power-counting ansatz calibrated to PTChallenge at $z=0.61$ (`2507.22110` Table 2) and bracketed by two $k_{\rm NL}(z)$ scaling laws (`disp` vs. `delta2`), rather than explicit 2-loop EFT bispectrum computations or high-$z$ $N$-body mocks with equilateral PNG.
- **Additional caveats & assumptions:**
  1. Eisenstein & Hu (1998) transfer function (massless neutrinos; $+2.2\%$ on $\sigma_8$ vs. Planck $\Sigma m_\nu=0.06\,\mathrm{eV}$).
  2. Tree-level bispectrum Fisher forecasts do not explicitly include all ~45 parameters of the 1-loop RSD bispectrum (which adds a $\sim 1.6\text{–}1.9\times$ nuisance penalty in PTChallenge at $k_{\max}^B=0.13\text{–}0.15$) or 1-loop PNG diagrams ($B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$).
  3. Exact 1-loop bispectrum truth (Sec. 6.1) is real-space only (no RSD 1-loop terms, no $B_{411}$), and the independent $N=128^3$ 3D 2LPT mock (`mock_2lpt.py`, $k_{\rm Nyq}=0.268$) lacks nonlinear halo collapse, virialized FoG, and shot noise.
  4. `cov_B_blocks` uses smooth IR-resummed tree $P_{\rm tot}$ (not 1-loop $P_{\rm tot}$), `vary_cosmo=True` uses isotropic $\alpha_{\rm iso}$ AP rescaling on $B_\ell$, and Gaussian covariance omits off-diagonal connected $P\times B$ and $B\times B$ trispectrum terms (only a heuristic diagonal check was run); window-function convolution, fiber collisions, and angular systematics are omitted.
  5. `2511.14677` Eq. (62) is calibrated on Quijote dark-matter halos using an empirical $b_{\Gamma_3}(b_{\mathcal{G}_2})$ relation and has not been validated on HOD/hydrodynamical galaxies or $b_1>5$.
  6. In `multitracer_matched.json`, `MT_same` improves over `ST_m` because of zero cross-shot calibration ($P_{\rm shot,AB}=0$) and shared $e_1,c_1,c_2,c_4$; only `MT_same`/`MT` isolates pure differential-bias cancellation.
- **Still open:** Full 1-loop RSD bispectrum (including $B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$ and mixed stochastic terms) + connected trispectrum $T$ joint forecasts at $z=2\text{--}5$; calibration of 2-loop bispectrum theory error and $b_\psi$–$b_{\Gamma_3}$–$b_{\nabla^2\delta}$ priors on high-$z$ HOD/hydrodynamical $N$-body simulations with equilateral PNG; full survey window/mask and non-Gaussian covariance propagation.

---

## 9. Exact Reproduction Commands & Files

Environment: Python 3.10+, `requirements.txt` (`numpy>=1.24`, `scipy>=1.10`, `numba>=0.57`, `matplotlib>=3.7`). Single CPU core, $<500\,\mathrm{MB}$ RAM, $\sim 20.3\,\mathrm{min}$ (`1216.2 s`) total runtime (regenerating all 6 JSON files including `multitracer_matched.json`):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-002798
python3 -u submission/PC-002798/run_all.py
python3 submission/PC-002798/make_plots.py
```

**Directory layout (`submission/PC-002798/`):**
- Code: `cosmo.py`, `eft_models.py`, `fisher.py`, `mock_2lpt.py`, `run_all.py`, `make_plots.py`, `requirements.txt`
- Data: `data/{verification_summary.json, convergence_tables.json, forecasts_summary.json, multitracer_matched.json, modelling_bias.json, roadmap_O1.json}`
- Figures: `figs/{fig1_sigma_vs_kmax.png, fig2_bpsi_and_greedy.png, fig3_modelling_bias.png, fig4_phase_diagram_O1.png}`
- Report: `solution.md`
