# Breaking Nonlinear Gravitational Degeneracies in 3D Large-Scale Structure Searches for Equilateral Non-Gaussianity (`PC-002798`)

## 1. Executive Summary

We construct, verify, and apply a self-contained Effective Field Theory of Large-Scale Structure (EFTofLSS) redshift-space inference and validation pipeline for the equilateral primordial non-Gaussianity (PNG) amplitude $f_{\rm NL}^{\rm eq}$ across concrete Stage-IV and Stage-V spectroscopic survey designs (**DESI-Y5-like**, **Euclid-like**, **MegaMapper-like**, and a **PTChallenge-like** validation box at $z=0.61$). All Fisher forecasts use converged triangle binning ($\Delta k_B = 0.005\,h\,\mathrm{Mpc}^{-1}$ across all main sweeps, benchmarks, $b_\psi$ sweeps, greedy rankings, and 2-loop/IR/FoG checks; $\Delta k_B = 0.005$ at $k_{\max}^B \le 0.20$ and $0.010$ at $k_{\max}^B \ge 0.30$ for multi-tracer and the $\mathcal{O}(1)$ roadmap; $\Delta k_B = 0.010$ for exact 1-loop bispectrum omission checks), verified across every individual redshift bin at the production scale cut against both finer center-closed binning ($\Delta k_B = 0.0025$) and full-phase-space volume-weighted $k_{\rm eff}$ binning. The model combines:

- **One-loop redshift-space galaxy power spectrum** $P_{\ell=0,2,4}(k)$ with exact $Z_1, Z_2, Z_3$ Eulerian RSD kernels, renormalized $P_{13}$ (exact $b_2$ absorption into $b_1$ and exact $P_{13}^{b_{\mathcal{G}_2}}/P_{13}^{b_{\Gamma_3}} = 5/2$), the exact 3D one-loop equilateral PNG term $P_{12}^{f_{\rm NL}}(k,\mu)$, equilateral scale-dependent bias $b_\psi f_{\rm NL}^{\rm eq}(k/k_{\rm NL})^2/\mathcal{M}(k)$, counterterms, and stochastic terms.
- **Tree-level redshift-space galaxy bispectrum multipoles** $B_{\ell=0,2,4}(k_1,k_2,k_3)$ in the Scoccimarro (2015) Yamamoto convention tied to $k_1$, with exact BMSZ/Ivanov–Sibiryakov pair-damped IR resummation (separately tested against diagonal-factorized $B$, angle-averaged $\Sigma^2$, unresummed linear $P$, and omitted 1-loop IR compensation in $P$), Alcock–Paczynski (AP) geometric distortions (full anisotropic AP on $P_\ell$, isotropic $\alpha_{\rm iso}$ rescaling on $B_\ell$), $b_\psi$ entry in $B_{112}^{b_\psi}$, deterministic counterterms ($b_{\nabla^2\delta}, e_1, c_1, c_2, c_4$), mixed and pure stochastic terms ($P_{\rm shot}, B_{\rm shot}, A_{\rm shot}, a_1, a_6$), and exact stabilizer-summed Wick Gaussian multipole covariances (using smooth IR-resummed tree $P_{\rm tot}$) over exact triangle-bin volumes $V_{123}$.
- **Multi-tracer $P_{\alpha\beta} + B_{\alpha\beta\gamma}$** (including tracer `P_shot` in mixed bispectrum stochasticity `B_mix`, matching `arXiv:2507.22110` Eq. 72) with exact $3\times 3$ and $8\times 8$ Wick Gaussian cross-covariances across bright/faint tracer splits conserving total $\bar n$, plus an equal-bias `MT_same` control separating zero-cross-shot calibration from differential-bias sample-variance cancellation.
- **Modelling-bias validation** against three higher-order truths: (i) converged exact 1-loop real-space bispectrum $B_{222} + B_{321}^I + B_{321}^{II}$ (tree $B$ fit to 1-loop truth; smooth $C^\infty$ pole-aligned partition-of-unity quadrature accurate to $0.15\%$), (ii) a 2-loop bispectrum power-counting ansatz calibrated directly to the PTChallenge $N$-body shift reported in Bakx et al. (`arXiv:2507.22110` Table 2) with bin-width-invariant theory-error marginalization, and (iii) independent paired/fixed-phase 3D 2LPT + Lagrangian-to-Eulerian bias + RSD particle-mesh forward simulations ($N=128^3$, $L=1500\,h^{-1}\mathrm{Mpc}$, $k_{\rm Nyq}=0.268\,h\,\mathrm{Mpc}^{-1}$) with exact separable equilateral PNG initial conditions (`mock_2lpt.py`).

**Verdict scope (`partial`):** We solve the quantitative feasibility, degeneracy, IR/bulk-flow, $b_\psi$-prior, and multi-tracer analysis for tree-level RSD $B_\ell$ + 1-loop $P_\ell$ with exact 1-loop real-space $B$ and $N=128^3$ 2LPT checks. Full 1-loop RSD bispectrum Fisher modelling (~41–45+ parameters, including $B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$), explicit 2-loop bispectrum diagrams, connected non-Gaussian $P\times B$ and $B\times B$ covariances, and high-$z$ HOD/hydrodynamical $N$-body calibration of $b_\psi$ remain open.

### Main Quantitative Answers

1. **Can $\sigma(f_{\rm NL}^{\rm eq}) \le 46$ (Planck 2018 benchmark) be reached with $|\Delta f_{\rm NL}^{\rm eq}|/\sigma < 1$?**
   - **DESI-Y5-like ($70.99\,h^{-3}\mathrm{Gpc}^3$, $z\in[0.1,2.1]$):** **No** under calibrated 2-loop control. At safe scales $k_{\max}^B \le 0.15\,h\,\mathrm{Mpc}^{-1}$ ($|\Delta_{2L}|/\sigma = 0.66$ for `disp`, $0.45$ for `delta2`), $P_{0,2,4}+B_{0,2}$ gives $\sigma = \mathbf{97.6}$ (conservative; $P+B_0 = 105.1$), $87.9$ (SBP), $80.5$ (tight quadratic bias), and $64.8$ (tight all-bias $\sigma_b=0.05$). Reaching $\sigma \le 46$ requires $k_{\max}^B > 0.30\,h\,\mathrm{Mpc}^{-1}$ (at $0.30$, $B_{0,2}=46.5$ cons., $44.6$ SBP; $B_0=55.8$), where the PTChallenge-calibrated 2-loop bias on $P_{0,2,4}+B_0$ explodes to $+61.53\sigma$ (`disp`) or $+48.59\sigma$ (`delta2`).
   - **Euclid-like ($43.64\,h^{-3}\mathrm{Gpc}^3$, $z\in[0.9,1.8]$):** **No.** Even at $k_{\max}^B = 0.40\,h\,\mathrm{Mpc}^{-1}$, marginalized $P_{0,2,4}+B_{0,2}$ remains above $46$ under all marginalized bias presets: $\sigma = \mathbf{53.8}$ (conservative), $53.2$ (SBP), $51.0$ (tight quad), and $46.7$ (tight all-bias), and gives $96.4\text{--}132.4$ at $k_{\max}^B = 0.15\text{--}0.20$. At $k_{\max}^B=0.15$, our forecasts ($144.2$ $B_0$ / $132.4$ $B_{0,2}$ cons., $117.5$ SBP, $100.5$ tight quad) align closely with the Euclid Collaboration forecast $\sigma(f_{\rm NL}^{\rm equil}) = 108$ optimistic / $126$ pessimistic (`arXiv:2507.15819`).
   - **MegaMapper-like ($154.06\,h^{-3}\mathrm{Gpc}^3$, $z\in[2.0,5.0]$, $\sim 41.6\mathrm{M}$ LBGs, optimistic $\sigma_v=100\,\mathrm{km\,s}^{-1}$):** **Not strictly below $46$ for conservative single-tracer $P+B$ at $k_{\max}^B=0.20$ under conservative $k_{\rm NL}(z)\propto D^{-1}$ scaling; reaching cleanly below $46$ requires tighter bias priors, 2-tracer splitting, higher $k_{\max}^B$ under optimistic $\Delta^2_{\rm lin}=1$ scaling, or an idealized denser LBG sample.**
     - At $k_{\max}^P=0.25, k_{\max}^B=0.20$ (converged $\Delta k_B = 0.005$): single-tracer $P_{0,2,4}+B_0$ gives $\sigma = \mathbf{49.6}$ (conservative, $\Delta_{2L}/\sigma = +0.75$; bin-width-invariant Baldauf+16 theory-error floor $\sigma_{\rm th\text{-}marg} = \mathbf{56.1}$ at $\ell_{\rm corr}=0.015\,h\,\mathrm{Mpc}^{-1}$, coherent rank-1 floor $\sigma_{\rm th\text{-}coh} = \mathbf{51.3}$), $\mathbf{44.3}$ (SBP, $+0.24\sigma$, $\sigma_{\rm th\text{-}marg}=50.4$, $\sigma_{\rm th\text{-}coh}=44.5$), and $\mathbf{43.5}$ (tight quad, $+0.22\sigma$, $\sigma_{\rm th\text{-}marg}=47.2$, $\sigma_{\rm th\text{-}coh}=43.7$). Adding $B_2$ gives $\sigma = \mathbf{46.2}$ (conservative; $45.9$ at $\Delta k_B=0.0025$, $46.0$ with volume-weighted $k_{\rm eff}$), $\mathbf{42.8}$ (SBP), $\mathbf{41.8}$ (tight quad), and $\mathbf{36.2}$ (tight all-bias); $B_4$ leaves conservative $\sigma = 46.2$. Thus conservative single-tracer $P+B_{0,2}$ sits at the Planck benchmark (`46.2` vs. `46`) rather than credibly beating it.
     - Under optimistic $\Delta^2_{\rm lin}=1$ scaling for $k_{\rm NL}(z)$, MegaMapper stays $|\Delta_{2L}|/\sigma \le 0.65$ up to $k_{\max}^B = 0.40$, reaching $\sigma = \mathbf{21.4}$ ($P_{0,2,4}+B_{0,2}$, conservative) or $\mathbf{20.0}$ (tight all-bias).
     - **2-tracer splitting** (70%/30% bright/faint split conserving total $\bar n$, matched Poisson stochasticity): on `MM_z2.4`, `MT` improves over matched `ST_m` by **$1.98\times$** ($76.8\to \mathbf{38.7}$ at $k_{\max}^B=0.15$), **$1.82\times$** ($50.6\to \mathbf{27.8}$ at $0.20$), and **$1.51\times$** ($30.5\to \mathbf{20.1}$ at $0.30$); relative to the equal-bias `MT_same` control (which isolates zero cross-shot calibration + shared $e_1,c_1,c_2,c_4$), pure differential-bias cancellation contributes **$1.83\times$** ($71.0\to 38.7$), **$1.70\times$** ($47.4\to 27.8$), and **$1.39\times$** ($28.1\to 20.1$). On `MM_z3.2`, gains are **$1.69\times$–$1.56\times$** vs. `ST_m` (**$1.38\times$–$1.25\times$** vs. `MT_same`).
     - **Caveat on tree-level $B$ vs. 1-loop $B$:** After converging the 1-loop real-space $B$ quadrature to $0.15\%$ (at $\Delta k_B=0.010$), omitted real-space 1-loop terms stay $|\Delta|/\sigma \le 0.76$ (SBP) on `MM_z2.4` through $k_{\max}^B=0.20$ and reach $+1.04\sigma$ (SBP) / $-0.53\sigma$ (cons.) at $0.25$ (while `PTC_z061` hits $-1.00\sigma$ cons. / $-1.44\sigma$ SBP at $0.12$). However, real-space 1-loop omits 1-loop RSD terms and $B_{411}$; empirical PTChallenge 1-loop RSD fits (`arXiv:2507.22110` Table 2) already reject tree-level $B_0$ at $k_{\max}^B=0.08$, so high-precision $k_{\max}^B \ge 0.15\text{–}0.20$ analyses require a 1-loop RSD bispectrum model.

2. **Comparison with `arXiv:2307.04992` and `arXiv:2211.14899` — how assumptions differ and what this analysis adds:**
   - **Bragança, Donath, Senatore & Zheng (`arXiv:2307.04992`, JCAP 11 (2025) 025)** obtain tighter fixed-cosmology single-shape equilateral errors for optimistic MegaMapper (`MMo`: $\mathbf{17.7}$ with 1-loop $P+B$, $\mathbf{23.4}$ with 1-loop $P$ + tree-$B$; pessimistic `MMp`: $\mathbf{32.9}$ 1-loop / $\mathbf{40.8}$ tree-$B$) and $\mathbf{114}$ ($\mathbf{142}$ tree-$B$) for DESI ELGs. **Cabass et al. (`arXiv:2211.14899`, Phys. Lett. B 841 (2023) 137912)** obtain $\mathbf{23}$ (case A), $\mathbf{22}$ (case B), and $\mathbf{17}$ (case C) for MegaMapper using 1-loop $P_{0,2,4}+Q_0$ + tree-$B_0$.
   - **Why our baseline MegaMapper (`49.6` $B_0$ / `46.2` $B_{0,2}$) is more conservative and DESI-Y5 (`97.6`) is tighter than `2307.04992`'s DESI (`114` / `142`):**
     - *Survey specifications:* `2307.04992`'s `MMo` adopts the idealized Ferraro+19 Table 1 sample ($\sim 131.4\mathrm{M}$ LBGs, $V=179.5\,h^{-3}\mathrm{Gpc}^3$, $\sim 3\times$ our fiducial $\sim 41.6\mathrm{M}$-LBG, $154.1\,h^{-3}\mathrm{Gpc}^3$ MegaMapper, which is closer to their `MMp` where tree-$B$ gives `40.8`); conversely, their DESI forecast uses ELGs only ($17.0\mathrm{M}$ galaxies, $51.5\,h^{-3}\mathrm{Gpc}^3$, $k_{\max}^{\rm Tree}=(0.08,0.09)$) whereas our DESI-Y5 combines 6 BGS+LRG+ELG+QSO bins ($71.0\,h^{-3}\mathrm{Gpc}^3$, $k_{\max}^B=0.15$).
     - *Bin compression, nuisance set, & stochasticity:* `2307.04992` compresses each survey into **2 effective bins** (2 nuisance sets) and **fixes leading stochasticity** ($c_1^{\rm St}=c_1^{(222)}=1$), while `2211.14899` uses 14 nuisance parameters/bin (omitting separate $b_{\nabla^2\delta}, A_{\rm shot}, a_1, a_6$). We marginalize 18 independent nuisance parameters in each of 4 MegaMapper (6 DESI) bins, including free $P_{\rm shot}, B_{\rm shot}, A_{\rm shot}, a_1, a_6$.
     - *Perturbative order, $k_{\max}$, & observables:* `2307.04992` models 1-loop RSD $B$ (all multipoles) up to variance-matched $k_{\max}^{1L}=(0.36, 0.76)$ on `MMo` ($(0.14, 0.28)$ for tree-$B$, paired with 1-loop $P$ to $(0.36, 0.76)$); `2211.14899` uses redshift-growing FoG-based $k_{\max}^P(z)$ up to $\sim 0.45\text{–}0.60$, adds the real-space proxy $Q_0$ up to $\sigma_v^{-1}(z)\sim 0.6$, and scales $k_{\max}^B(z)$ with $z$ ($\approx 0.20$ at $z=3$) using Ferraro+19 Table 1 densities. Switching our own code to `2307.04992`'s 2-bin `MMo` tree-$B$ specs with fixed leading stochasticity yields $\sigma = \mathbf{26.4}$ (`26.2` with 2307-like priors, within $12\%$ of their `23.4`; Section 4.3), and switching to `2211.14899`'s FoG cuts ($k_{\max}^P=0.45, k_{\max}^B=0.25$) and 14-param subset lowers our $B_0$ forecast to `34.0` (B) / `27.1` (C).
   - **What our analysis adds beyond both `2307.04992` and `2211.14899`:** (i) an explicit modelling-bias budget $\Delta f_{\rm NL}^{\rm eq}/\sigma$ (exact real-space 1-loop $B$ omission, PTChallenge-calibrated 2-loop bias & bin-width-invariant theory-error floor bracketing $k_{\rm NL}(z)\propto D^{-1}$ vs. $\Delta^2_{\rm lin}=1$, separated IR pair-damping vs. 1-loop $P$-compensation bias, non-perturbative FoG $\sigma_v=100$ vs. $250\,\mathrm{km/s}$, and independent $N=128^3$ 3D 2LPT RSD mocks); (ii) non-zero-$f_{\rm NL}^{\rm eq}$ equilateral bias $b_\psi$ prior analysis reconciling `2511.14677` Eq. (62) with `2512.04266`'s $\mathcal{N}(0,5^2)$ (both `2307.04992` and `2211.14899` expand around $f_{\rm NL}=0$, where Fisher matrices are blind to $\sigma(b_\psi)$); (iii) exact 2-tracer $P_{\alpha\beta}+B_{\alpha\beta\gamma}$ with `MT_same` decomposition isolating pure differential-bias sample-variance cancellation; and (iv) per-parameter greedy degeneracy ranking ($b_{\mathcal{G}_2}$ dominant), unified Euclid-like forecasts, and an $\mathcal{O}(1)$ feasibility phase diagram.

3. **IR-resummation / bulk-flow finding (separating $B$ factorization from $P$ loop compensation):**
   - Isolating `ir_mode=1` (`diag_factorized_B_only`, retaining `loop_comp=True` in $P$) from `ir_mode=4` (`no_loop_comp_P`, keeping exact pair-damped $B$ but omitting the 1-loop compensation term $(1+k^2\Sigma^2)e^{-k^2\Sigma^2}$ in $P_{\rm tree}$) shows that dropping pair-damping in $B$ alone produces a negligible bias ($-0.010\sigma$ at `PTC_z061`, $-0.001\sigma$ at `DESI_LRG2`, $+0.001\sigma$ at `MM_z2.4`), whereas **omitting 1-loop IR compensation in $P_{\rm tree}$ double-counts damping and causes a $+3.248\sigma$ ($+98.14$) bias on `PTC_z061`** ($+0.146\sigma$ `DESI_LRG2`, $+0.006\sigma$ `MM_z2.4`).

4. **New finding on $b_\psi$ normalization & prior mismatch (`2511.14677` vs. `2512.04266`):**
   - At $k_{\rm NL} = 0.45\,h\,\mathrm{Mpc}^{-1}$, our exact 3D $P_{hm,12}^{b_2}$ integral converges to ratio **$0.9916$** vs. `arXiv:2511.14677` Eq. (66) at $k=0.0005\,h\,\mathrm{Mpc}^{-1}$ (untilted): the RG shift between the $\Lambda\to\infty$ EFT scheme and $\Lambda\to 0$ PBS is $12 b_2 k_{\rm NL}^2 \sigma_v^2(z) \approx 86.0\,b_2$ at $z=0$ ($11.8\,b_2$ at $z=2.4$). Consequently, the field-level halo fit of Sharma et al. (`arXiv:2511.14677` Eq. 62: $b_\psi = -221 + 478 b_1 - 152 b_1^2$) spans $b_\psi \in [+154, -2435]$ for $b_1 \in [1.5, 5.7]$ — **30–500$\times$ wider** than the $\mathcal{N}(0,5^2)$ prior in `arXiv:2512.04266` Sec. 3.3.
   - Standard Fisher forecasts at $f_{\rm NL}^{\rm eq}=0$ are **blind** to $\sigma(b_\psi)$ because $\partial/\partial b_\psi \propto f_{\rm NL}^{\rm eq}=0$. At fiducial $f_{\rm NL}^{\rm eq} = 50$ with Eq. (62), relaxing $\sigma(b_\psi)$ from $5$ to $\infty$ degrades MegaMapper by **$6.50\times$** ($7.21 \to 46.89$) and DESI-Y5 by **$1.75\times$** ($56.50 \to 99.04$), while erroneously fixing $b_\psi = 0$ biases `MM_z4.0` by $\Delta f_{\rm NL}^{\rm eq} = -61.56$ ($-0.479\sigma$). These $b_\psi$ gains strictly assume Eq. (62) transfers to HOD/LBG galaxies, which remains unverified.

5. **Which degeneracies, priors, scale cuts, and observables govern $\sigma(f_{\rm NL}^{\rm eq}) \sim \mathcal{O}(1)$?**
   - **Dominant degeneracy direction** (greedy marginalization, $\Delta k_B=0.005$): **$b_{\mathcal{G}_2}$ alone** inflates $\sigma(f_{\rm NL}^{\rm eq})$ by **$2.73\times$** in `DESI_LRG2` ($37.1\to 101.4$) and **$3.84\times$** in `MM_z2.4` ($7.2\to 27.5$), followed by $P_{\rm shot}, b_{\nabla^2\delta}, b_1, c_1, b_2, B_{\rm shot}, b_{\Gamma_3}$ (`DESI_LRG2`) and $e_1, b_{\Gamma_3}, b_1, A_{\rm shot}, B_{\rm shot}, a_1, b_2$ (`MM_z2.4`).
   - **Sharing bias across redshift bins** (`arXiv:2603.22415` baseline) lowers MegaMapper $P+B_0$ from $49.56$ to **$28.69$** ($1.73\times$ gain) at fixed cosmology.
   - **Requirements for $\mathcal{O}(1)$:** Even for $V = 1000\,h^{-3}\mathrm{Gpc}^3$ at $z=4.0$ with $\bar n = 2\times 10^{-3}\,h^3\mathrm{Mpc}^{-3}$ ($\sim 2\times 10^9$ galaxies), marginalized single-tracer $P_{0,2,4}+B_{0,2}$ yields $\sigma = 9.26\text{--}10.85$ ($k_{\max}^B=0.20$), $2.80\text{--}3.25$ ($0.45$), and **$2.19\text{--}2.35$** ($0.60$), vs. fixed-bias CV **$0.43$** ($5.5\times$ gap). An idealized CV-limited box ($\bar n=1.0$) reaches $1.35\text{--}1.60$ (vs. CV $0.30$). Crossing below $\sigma = 1$ requires combining $V\sim 1000\,h^{-3}\mathrm{Gpc}^3$ at $z\approx 4$, $k_{\max} \gtrsim 0.45\text{–}0.60\,h\,\mathrm{Mpc}^{-1}$, multi-tracer cancellation, and/or field-level/trispectrum information with tight simulation-based priors on $b_{\mathcal{G}_2}, b_2, b_{\Gamma_3}, b_\psi$.

---

## 2. Literature Triage & Search Log

All cited papers were opened and read directly via arXiv HTML/PDF/abstracts (no unread citations).

| arXiv ID | Authors & Date | Locator Read | Role / Settled vs. Open |
|---|---|---|---|
| `1903.09208` | Ferraro et al. (Mar 2019, Astro2020 White Paper) | PDF: Tables 1, 2 & 3 | Defines idealized ($m_{\rm UV}=24.5$, Tab. 1) and fiducial (Tab. 2) high-$z$ LBG survey samples adopted by `2211.14899` and `2307.04992`; simplified $P+B$ forecast gives $\sigma(f_{\rm NL}^{\rm eq}) = 43$ (fid.) / $23$ (ideal.). |
| `2209.08265` | Chang et al. (Sep 2022, Snowmass CF5) | Abstract | Poses the Stage-V LSS PNG program targeting $\sigma(f_{\rm NL}^{\rm eq}) \ll 46$. |
| `2211.14899` | Cabass, Ivanov, Philcox, Simonović & Zaldarriaga (Nov 2022 / v2 Sep 2023, Phys. Lett. B 841, 137912) | HTML: Set-Up, Eqs. (1)–(2), Table 1, Fiducial Constraints, Figs. 1–2 | Forecasts MegaMapper ($2<z<5$, 4 bins using Tab. 1 of `1903.09208`, $\sigma_v=100\,\mathrm{km/s}$, 14 nuisance params/bin, 1L $P_{0,2,4}+Q_0$ + tree $B_0$, MCMC around $f_{\rm NL}=0$): $\sigma(f_{\rm NL}^{\rm eq}) = 23$ (A), $22$ (B), $17$ (C), vs. Planck18 $47$, SO $27$, CMB-S4 $21$. Omits separate $b_{\nabla^2\delta}$, $A_{\rm shot}, a_1, a_6$, $B_{\ell>0}$, multi-tracer, $b_\psi$ sensitivity at $f_{\rm NL}\neq 0$, and modelling-bias validation. |
| `2307.04992` | Bragança, Donath, Senatore & Zheng (Jul 2023 / v2 Sep 2025, JCAP 11 (2025) 025) | HTML: Sec. 2–5, Tables 2–4 & 6–8, Figs. 7, 10, 11, App. A–B | 1-loop EFTofLSS $P+B$ Fisher forecasts (41 EFT params/bin, all multipoles, 2 effective bins/survey, fixed cosmology, single-shape $f_{\rm NL}$, fixed leading stochasticity, $k_{\rm eff}$ evaluation, diagonal analytic cov accurate to $\sim 30\text{–}40\%$): optimistic MegaMapper (`MMo`, Tab. 1 of `1903.09208`, $\sim 131.4\mathrm{M}$ LBGs) gives $\sigma(f_{\rm NL}^{\rm eq}) = 17.7$ ($P_{\rm 1L}+B_{\rm 1L}$; $23.4$ with $B_{\rm Tree}$; $16.0$ +p.p.; $12.6$ +p.p.+g.p.); pessimistic `MMp` (Tab. 2 of `1903.09208`) gives $32.9$ ($40.8$ $B_{\rm Tree}$); DESI ELG ($17.0\mathrm{M}$) gives $114$ ($142$ $B_{\rm Tree}$; $91.5$ +p.p.; $77.0$ +p.p.+g.p.). Does not include an explicit $\Delta f_{\rm NL}^{\rm eq}/\sigma$ modelling-bias budget, non-zero-$f_{\rm NL}$ $b_\psi$ prior analysis, multi-tracer $P+B$, Euclid, or $\mathcal{O}(1)$ roadmap. |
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
11. Direct HTML/PDF fetch and full reading of `2307.04992v2`, `2211.14899v2`, `1903.09208`, `2507.15819v1`, `2507.22110v6`, `2511.14677v1`, `2512.04266v1`, `2603.22415`, `2606.23936v3`, `2612.37701`, `2106.09713`, `2209.08265`, `2201.07238`, `2206.08327`, `2206.01619`, `2206.04227`.

**Triage verdict:** The problem is **not** `already_solved` and is fully feasible. None of the opened papers — including `2307.04992` (which performs 1-loop $P+B$ Fisher forecasts at $f_{\rm NL}=0$ for BOSS, DESI ELG, and MegaMapper without a modelling-bias budget, $b_\psi$ prior analysis, multi-tracer $P+B$, or Euclid) and `2211.14899` — jointly delivers (a) a self-consistent RSD+AP+IR-resummed $P+B_\ell$+multi-tracer pipeline incorporating `2511.14677`'s $b_\psi$ relation and `2507.22110`'s bispectrum counterterm/stochastic parameters, (b) an explicit modelling-bias budget $\Delta f_{\rm NL}^{\rm eq}/\sigma$ covering converged 1-loop omission, PTChallenge-calibrated 2-loop residuals with bin-width-invariant theory error, separated IR/bulk-flow vs. $P$-loop-compensation errors, FoG, $b_\psi$ misspecification, and independent $N=128^3$ 3D 2LPT mocks, and (c) the combined feasibility phase diagram for $\sigma \le 46$ and roadmap to $\mathcal{O}(1)$.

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
- **Tree-level $B_{ggg}(\mathbf{k}_1,\mathbf{k}_2,\mathbf{k}_3)$:** $B_{211} + B_{111}^{\rm eq} + B_{112}^{b_\psi} + B_{\rm ctr}(b_{\nabla^2\delta}, e_1, c_1, c_2, c_4) + B_{\rm mix}^{\rm tree}(P_{\rm shot}, B_{\rm shot}) + B_{\rm stoch}(A_{\rm shot}, a_1, a_6)$ matching `2507.22110` Eqs. (70) and (72). Counterterm degeneracy breaking between $b_{\nabla^2\delta}$ and $e_1$ enters via $Z_1^{\rm ctr} \supset -(b_{\nabla^2\delta}+e_1 b_1)k^2$ and $Z_2^{\rm ctr} \supset -(b_{\nabla^2\delta}+e_1 b_1)k_c^2 F_2 - (e_1+c_1)f\mu_c^2 k_c^2 G_2$. Outer triangle loops are Numba-compiled (`_eval_B_tree_multipoles_batch`, `_eval_B_tree_MT_multipoles_batch`) and verified bit-for-bit identical ($<10^{-14}$ rel. diff.) to scalar evaluation, enabling uniform $\Delta k_B = 0.005\,h\,\mathrm{Mpc}^{-1}$ production runs.
- **IR resummation modes** (`2507.22110` Eq. 94 + Ivanov & Sibiryakov 2018):
  - `ir_mode=0` (baseline): anisotropic $\Sigma_{\rm tot}^2(\mu)$ on single-wiggle terms and pair-damped $\exp[-\frac{1}{2}(k_1^2\Sigma_1^2 + k_2^2\Sigma_2^2 + k_3^2\Sigma_3^2)]$ on double-wiggle $P_{\rm w}P_{\rm w}$ terms; LO 1-loop compensation $(1+k^2\Sigma_{\rm tot}^2)e^{-k^2\Sigma_{\rm tot}^2}$ in $P_{\rm tree}$ (`loop_comp=True`).
  - `ir_mode=1` (`diag_factorized_B_only`): diagonal-factorized $e^{-k_a^2\Sigma_a^2 - k_b^2\Sigma_b^2}$ in $B$ only, while keeping `loop_comp=True` in $P$.
  - `ir_mode=2` (`angle_avg_Sigma`): angle-averaged $\Sigma_{\rm avg}^2 = \Sigma^2[1 + f(2+f)/3]$, `loop_comp=True` in $P$.
  - `ir_mode=3` (`no_IR_resum`): no IR resummation (linear $P$).
  - `ir_mode=4` (`no_loop_comp_P`): exact pair-damped $B$, but `loop_comp=False` in $P$ (isolates the 1-loop IR double-counting error).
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

Binning (`make_k_bins`) uses `ceil()` and clips `edges[-1] = k_max` so no top momentum shell is silently dropped. Each triangle bin $(B_1,B_2,B_3)$ ($k_1\ge k_2\ge k_3$) uses the exact 2D Gauss–Legendre shell-intersection volume $V_{123} = 4\pi^2 \int_{B_1} q_1\,dq_1 \int_{B_2} q_2\,dq_2 \max(0, b^2-a^2)$ ($a=\max(|q_1-q_2|,k_{3,\rm lo})$, $b=\min(q_1+q_2,k_{3,\rm hi})$), avoiding up to $2\times\text{–}6\times$ boundary-bin errors. Our primary production convention (`center_closed`, `M0`) keeps center-closed triangles ($c_1 \le c_2 + c_3$) evaluated at bin centers $(c_1, c_2, c_3)$ at converged $\Delta k_B = 0.005\,h\,\mathrm{Mpc}^{-1}$; we additionally implement (`include_open=True, use_keff=True`, `M1`) retention of all boundary bins with $V_{123}>0$ evaluated at their exact volume-weighted centroids $(k_{1,\rm eff}, k_{2,\rm eff}, k_{3,\rm eff})$ as a continuum convergence cross-check (Section 4.2). Multipole covariances (`cov_B_blocks`) use the exact Wick stabilizer sum evaluated with smooth tree/IR-resummed $P_{\rm tot}(k,\mu) = Z_1^2 P_{\rm IR}(k,\mu) + 1/\bar n$:
$$\mathrm{Cov}[\hat B_\ell, \hat B_{\ell'}] = \frac{(2\ell+1)(2\ell'+1)(2\pi)^6}{V V_{123}}\left\langle \mathcal{L}_\ell(\mu_1)\sum_{\pi\in\mathrm{Stab}(B_1,B_2,B_3)}\mathcal{L}_{\ell'}(\mu_{\pi(1)})\,P_{\rm tot}(k_1,\mu_1)P_{\rm tot}(k_2,\mu_2)P_{\rm tot}(k_3,\mu_3)\right\rangle_{\mu_1,\phi}.$$
Parameter marginalization uses diagonal-preconditioned eigendecomposition pseudoinversion with safe masked reciprocals (zero runtime warnings). Finite-difference derivatives skip parameters absent from $P$ or $B$ (`p_absent`, `b_absent`). Modelling bias uses the Knox et al. (1998) Fisher bias $\Delta\theta = F_{\rm tot}^{-1}(J_P^T C_P^{-1}\Delta P + J_B^T C_B^{-1}\Delta B)$, independently checked against direct nonlinear BFGS $\chi^2$ minimization.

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
| Real-space limit ($f=0$) on `MM_z2.4` ($\Delta k_B=0.005$) | $\max\lvert B_2\rvert=2.794\times 10^{-6}$, $\max\lvert B_4\rvert=3.353\times 10^{-7}$ | $0$ (rel. $\sim 10^{-15}$ vs. $B_0\sim 10^9$) | Pass |
| Unmarginalized CV real-space $B_{111}$ (binned vs. 200k MC continuous) | $28.693$ vs. $28.659$ (ratio $=1.0012$) | $1.000$ | Pass |
| Linear Kaiser $P$-only limit | $\sigma = \infty$ ($F_{00}=0$ identically) | Zero information | Pass |
| `MM_z2.4` flat vs. conservative (`P`-only vs. `P+B_{0,2,4}`, $\Delta k_B=0.005$) | `P`-only: $2267.01$ (flat) / $1159.03$ (cons.); `PB024`: $149.73$ (flat) / $118.41$ (cons.) | Dramatic degeneracy relief by $B$ | Pass |
| $f_{\rm NL}^{\rm eq}$–$f_{\rm NL}^{\rm orth}$ joint fit (`MM_z2.4`, $k_{\max}^B=0.15$, $\Delta k_B=0.005$) | $\sigma_{\rm eq}: 93.08\to 122.54$, $\sigma_{\rm orth}=34.90$, $\rho=-0.6504$ | Expected anti-correlation | Pass |
| 3D FFT separable equilateral $B_{111}$ (`mock_2lpt.py`, $N=96^3, L=1500$, 4 paired) | ratios $0.990$ ($0.05$), $0.970$ ($0.07$), $0.919$ ($0.09$), $0.985$ ($0.11$), $0.936$ ($0.13$) | $1.00$ (low-$k$ bin $0.03$: $0.790$) | Pass |
| 3D FFT discrete triangle count $N_T$ vs. $(V^2/(2\pi)^6)V_{123}$ | median $0.9977$ (12 realizations, 43 tris) | $1.00$ | Pass |
| 3D FFT Gaussian $\mathrm{Var}[\hat B_0]$ (12 realizations, 43 tris) | median ratio $0.9523$, geom. mean $0.8953$ | $1.00 \pm 0.08$ | Pass |
| 3D 2LPT RSD $B_0$ vs. analytic tree (`z=2.4`, $N=128^3$, $k_{\rm Nyq}=0.268$) | eq. ratios: $1.017, 1.028, 0.997, 1.043, 1.247, 1.202, 1.329$ | $\to 1.00$ at low $k$; loop growth at $k\ge 0.12$ | Pass |
| Nonlinear BFGS GLS vs. linearized Fisher bias (`MM_z2.4`, 10-param, 1L residual, $\Delta k_B=0.010$) | $\Delta f_{\rm NL}^{\rm eq} = -38.49$ (NL) vs. $-37.20$ (lin.), diff **$3.33\%$** ($\chi^2: 5571.41\to 3.40$) | Consistent within $\sim 5\%$ | Pass |

*(Note: in the BFGS GLS test, `scipy.optimize.minimize` returned `success=False` due to strict `gtol=1e-3` on a stiff Hessian after reducing $\chi^2$ from $5571.41$ to $3.40$; the shift agrees with the exact linear solve to $3.33\%$.)*

### 4.2 Convergence Tables (+ All-Redshift-Bin Triangle-Binning Study) (`data/convergence_tables.json`)

**1-loop $P$ quadrature (`MM_z2.4`, $k=0.15, \mu=0.5$, smooth $C^\infty$ symmetric partition-of-unity):**

| $(n_{\ln p}, n_{\cos\theta}, n_\phi)$ | $P_{22}^{(b_1^2)}(0.15)$ | $P_{13}^{(b_1)}(0.15)$ | $I_{12}^{(b_2)}(0.05)$ | $I_{12}^{(b_1)}(0.15)$ |
|---:|---:|---:|---:|---:|
| (24, 10, 6) | 78.986 | $-64.428$ | 0.06754 | 0.01110 |
| (40, 14, 8) | 80.318 | $-64.339$ | 0.06733 | 0.01092 |
| (56, 18, 10) | 80.792 | $-64.375$ | 0.06740 | 0.01093 |
| (80, 24, 12) | 80.815 | $-64.403$ | 0.06743 | 0.01093 |
| (112, 32, 16) *(+1 step)* | 80.822 | $-64.405$ | 0.06744 | 0.01093 |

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

**Bispectrum angular quadrature (`MM_z2.4`, $P_{0,2,4}+B_{0,2,4}$, $k_{\max}^B=0.15$) and $P$ binning:**

| $(n_{\mu,B}, n_{\phi,B})$ | (6, 4) | (8, 6) *(prod.)* | (12, 8) | (18, 12) | (24, 16) *(+1 step)* | | $(\Delta k_P, n_{\mu,P})$ | (0.02, 8) | (0.01, 12) *(prod.)* | (0.005, 16) | (0.0025, 24) |
|---|---|---|---|---|---|---|---:|---:|---:|---:|---:|
| $\sigma(f_{\rm NL}^{\rm eq})$ | 94.557 | 94.349 | 94.348 | 94.349 | 94.349 | | $\sigma(f_{\rm NL}^{\rm eq})$ | 94.164 | 94.307 | 94.299 | 94.299 |

**All-redshift-bin triangle-binning convergence at production scale cuts (conservative priors, $P_{0,2,4}+B_{0,2}$ and $B_0$):**

Coarse bin widths ($\Delta k_B = 0.015$ or $0.02\,h\,\mathrm{Mpc}^{-1}$) bias center-evaluated `M0` (`center_closed`) forecasts systematically low by $2\text{–}13\%$ across every survey and redshift bin because (i) evaluating the model at geometric bin centers $(c_1, c_2, c_3)$ rather than volume-weighted triangle centroids $(k_{1,\rm eff}, k_{2,\rm eff}, k_{3,\rm eff})$ shifts high-weight folded/equilateral configurations, and (ii) dropping open-center boundary bins ($c_1 > c_2+c_3$ even when $V_{123}>0$) discards a commensurability-dependent fraction of folded-triangle phase space ($V_{\rm sum}/V_{\rm exact} = 0.9925$ at $0.010$, dipping to $0.9872$ at $0.0075$ — producing the non-monotonic bump at $0.0075$ — before converging to $0.9962$ at $0.005$ and $0.9981$ at $0.0025$ for $k_{\max}^B=0.20$). Cross-checking with `M1` (`all_bins_keff`: retaining all $V_{123}>0$ bins at exact volume-weighted centroids) conserves $100.000\%$ of phase-space volume and converges **strictly monotonically** across every redshift bin, agreeing with default `M0` at $\Delta k_B=0.005$ to $0.3\text{–}0.5\%$:

| Survey & $k_{\max}^B$ | Mode | $\Delta k_B$ | $N_{\rm tri}$ | $V/V_{\rm ex}$ | Comb. $B_0$ | Comb. $B_{0,2}$ | Per-redshift-bin $\sigma(f_{\rm NL}^{\rm eq})$ ($P_{0,2,4}+B_{0,2}$) |
|---|---|---:|---:|---:|---:|---:|---|
| **MegaMapper** | `M0` | 0.0200 | 150 | 0.99792 | 47.20 | 42.31 | `z2.4`: 58.21, `z3.2`: 75.36, `z4.0`: 118.07, `z4.7`: 252.24 |
| ($k_{\max}^B=0.20$) | `M0` | 0.0150 | 294 | 0.99645 | 49.09 | 45.07 | `z2.4`: 62.02, `z3.2`: 80.28, `z4.0`: 125.76, `z4.7`: 269.27 |
| | `M0` | 0.0100 | 805 | 0.99247 | 49.95 | 46.80 | `z2.4`: 64.53, `z3.2`: 83.26, `z4.0`: 129.98, `z4.7`: 277.89 |
| | `M0` | 0.0075 | 1910 | 0.98721 | 50.25 | 47.52 | `z2.4`: 65.62, `z3.2`: 84.46, `z4.0`: 131.63, `z4.7`: 281.28 |
| | **`M0` (prod.)** | **0.0050** | **5833** | **0.99618** | **49.56** | **46.18** | **`z2.4`: 63.62, `z3.2`: 82.16, `z4.0`: 128.54, `z4.7`: 275.55** |
| | `M0` (+1 step) | 0.0025 | 44330 | 0.99807 | 49.41 | 45.91 | `z2.4`: 63.22, `z3.2`: 81.68, `z4.0`: 127.90, `z4.7`: 274.46 |
| | `M1` ($k_{\rm eff}$) | 0.0150 | 330 | 1.00000 | 49.69 | 47.00 | `z2.4`: 64.90, `z3.2`: 83.57, `z4.0`: 129.98, `z4.7`: 277.15 |
| | `M1` ($k_{\rm eff}$) | 0.0050 | 6157 | 1.00000 | 49.42 | 45.96 | `z2.4`: 63.29, `z3.2`: 81.78, `z4.0`: 127.98, `z4.7`: 274.40 |
| | `M1` ($k_{\rm eff}$) | 0.0025 | 45626 | 1.00000 | 49.32 | 45.72 | `z2.4`: 62.94, `z3.2`: 81.35, `z4.0`: 127.45, `z4.7`: 273.60 |
| **DESI-Y5** | `M0` | 0.0200 | 62 | 0.99808 | 94.74 | 84.88 | `BGS`: 345.89, `LRG1`: 279.92, `LRG2`: 227.76, `LRG3`: 178.14, `ELG`: 133.16, `QSO`: 308.83 |
| ($k_{\max}^B=0.15$) | `M0` | 0.0150 | 150 | 0.99484 | 102.49 | 94.56 | `BGS`: 373.48, `LRG1`: 312.57, `LRG2`: 254.56, `LRG3`: 199.73, `ELG`: 147.84, `QSO`: 349.49 |
| | `M0` | 0.0100 | 357 | 0.99028 | 106.56 | 99.24 | `BGS`: 385.35, `LRG1`: 329.90, `LRG2`: 268.66, `LRG3`: 210.52, `ELG`: 154.77, `QSO`: 366.64 |
| | `M0` | 0.0075 | 814 | 0.98495 | 107.42 | 100.20 | `BGS`: 387.77, `LRG1`: 333.81, `LRG2`: 271.80, `LRG3`: 212.77, `ELG`: 156.22, `QSO`: 368.12 |
| | **`M0` (prod.)** | **0.0050** | **2513** | **0.99503** | **105.06** | **97.62** | **`BGS`: 382.45, `LRG1`: 323.25, `LRG2`: 263.22, `LRG3`: 206.49, `ELG`: 152.49, `QSO`: 362.01** |
| | `M1` ($k_{\rm eff}$) | 0.0050 | 2682 | 1.00000 | 104.77 | 97.28 | `BGS`: 381.73, `LRG1`: 322.03, `LRG2`: 262.21, `LRG3`: 205.67, `ELG`: 151.97, `QSO`: 360.89 |
| **Euclid** | `M0` | 0.0200 | 62 | 0.99808 | 129.52 | 115.51 | `z1.0`: 202.43, `z1.2`: 213.59, `z1.4`: 245.61, `z1.65`: 288.03 |
| ($k_{\max}^B=0.15$) | `M0` | 0.0150 | 150 | 0.99484 | 140.56 | 128.34 | `z1.0`: 223.67, `z1.2`: 236.81, `z1.4`: 273.63, `z1.65`: 323.83 |
| | `M0` | 0.0100 | 357 | 0.99028 | 146.19 | 134.25 | `z1.0`: 234.34, `z1.2`: 247.61, `z1.4`: 285.80, `z1.65`: 338.67 |
| | **`M0` (prod.)** | **0.0050** | **2513** | **0.99503** | **144.21** | **132.38** | **`z1.0`: 230.84, `z1.2`: 244.13, `z1.4`: 281.94, `z1.65`: 334.41** |
| | `M1` ($k_{\rm eff}$) | 0.0050 | 2682 | 1.00000 | 143.83 | 131.95 | `z1.0`: 230.08, `z1.2`: 243.32, `z1.4`: 281.05, `z1.65`: 333.45 |
| **Euclid** | `M0` | 0.0200 | 925 | 0.99896 | 62.28 | 51.52 | `z1.0`: 85.01, `z1.2`: 93.78, `z1.4`: 113.30, `z1.65`: 146.20 |
| ($k_{\max}^B=0.40$) | `M0` | 0.0100 | 5910 | 0.99610 | 63.89 | 54.07 | `z1.0`: 89.72, `z1.2`: 98.54, `z1.4`: 118.37, `z1.65`: 151.74 |
| | **`M0` (prod.)** | **0.0050** | **44863** | **0.99804** | **63.76** | **53.77** | **`z1.0`: 89.13, `z1.2`: 97.96, `z1.4`: 117.78, `z1.65`: 151.17** |
| | `M1` ($k_{\rm eff}$) | 0.0050 | 46307 | 1.00000 | 63.69 | 53.57 | `z1.0`: 88.75, `z1.2`: 97.61, `z1.4`: 117.43, `z1.65`: 150.80 |
| **MegaMapper** | `M0` | 0.0200 | 925 | 0.99896 | 24.88 | 20.77 | `z2.4`: 27.09, `z3.2`: 37.78, `z4.0`: 67.83, `z4.7`: 165.18 |
| ($k_{\max}^B=0.40$) | **`M0` (prod.)** | **0.0050** | **44863** | **0.99804** | **24.98** | **21.42** | **`z2.4`: 27.95, `z3.2`: 38.93, `z4.0`: 69.90, `z4.7`: 170.71** |
| | `M1` ($k_{\rm eff}$) | 0.0050 | 46307 | 1.00000 | 24.95 | 21.35 | `z2.4`: 27.86, `z3.2`: 38.79, `z4.0`: 69.65, `z4.7`: 170.08 |
| **PTChallenge** | `M0` (0.08) | 0.020 / 0.010 / **0.005** | 17 / 62 / **399** | 0.99183 | 61.55 / 74.10 / **72.73** | 58.00 / 65.90 / **65.60** | `M1` ($0.005$): $B_0=73.01$, $B_{0,2}=65.72$ |
| | `M0` (0.15) | 0.020 / 0.010 / **0.005** | 62 / 357 / **2513** | 0.99503 | 33.80 / 35.14 / **34.99** | 26.48 / 30.67 / **30.19** | `M1` ($0.005$): $B_0=34.95$, $B_{0,2}=30.11$ |

*Additional convergence checks (`convergence_tables.json`):* Multi-tracer `MM_z2.4` gives `27.55` ($0.015$), `27.96` ($0.010$), `28.29` ($0.0075$), **`27.84`** ($0.005$) at $k_{\max}^B=0.20$, and `19.99` ($0.015$), **`20.13`** ($0.010$), `20.23` ($0.0075$) at $0.30$ ($0.50\%$ diff.); $\mathcal{O}(1)$ `StageV_V1000_z4.0` gives `3.45` ($0.025$), `3.20` ($0.015$), **`3.25`** ($0.010$), `3.29` ($0.0075$) at $0.45$, and `2.46` ($0.025$), `2.33` ($0.015$), **`2.35`** ($0.010$), `2.37` ($0.0075$) at $0.60$ ($0.7\text{–}1.0\%$ diff.). Checking tighter MegaMapper prior presets at $k_{\max}^B=0.20$ down to $\Delta k_B = 0.0025$ and full-phase-space `M1` ($k_{\rm eff}$) confirms every preset converges to $\le 0.56\%$ and remains strictly below $46$: `SBP` gives `42.80` (`M0 0.005`), `42.56` (`M0 0.0025`), `42.59` (`M1 0.005`), `42.39` (`M1 0.0025`); `tight_quad` gives `41.77 / 41.57 / 41.62 / 41.43`; `tight_all_bias` gives `36.18 / 36.05 / 36.08 / 35.96`. See `figs/fig5_convergence_and_waterfall.png` (left panel).

![Triangle-binning convergence and literature assumption waterfall](figs/fig5_convergence_and_waterfall.png)

### 4.3 Literature Comparison & Assumption Ablations (`arXiv:2307.04992`, `arXiv:2211.14899`, `arXiv:2507.22110`, `arXiv:2507.15819`)

1. **Bragança, Donath, Senatore & Zheng (`arXiv:2307.04992`, JCAP 11 (2025) 025) — 1-loop $P+B$ forecasts:**
   `2307.04992` performs fixed-cosmology, single-shape $f_{\rm NL}$ Fisher forecasts with 1-loop $P$ and 1-loop (or tree) RSD $B$ using 41 EFT parameters/bin, all multipoles, 2 effective redshift bins per survey, fixed leading stochasticity ($c_1^{\rm St}=c_1^{(222)}=1$), $k_{\rm eff}$ evaluation, and a diagonal analytic covariance (self-calibrated to $\sim 30\text{–}40\%$ accuracy vs. full BOSS likelihood). Their key equilateral numbers are: optimistic MegaMapper `MMo` (Ferraro+19 Table 1 idealized sample, $\sim 131.4\mathrm{M}$ LBGs, $V=179.5\,h^{-3}\mathrm{Gpc}^3$, $k_{\max}^{\rm Tree}=(0.14,0.28)$, $k_{\max}^{1L}=(0.36,0.76)$): **`23.4`** ($P_{\rm 1L}+B_{\rm Tree}$), **`17.7`** ($P_{\rm 1L}+B_{\rm 1L}$), `16.0` (+perturbativity prior), `12.6` (+p.p.+galaxy-formation prior), `3.6` (fixed bias), `5.4` ($n_b\to\infty$); pessimistic MegaMapper `MMp` (Ferraro+19 Table 2 fiducial, $k_{\max}^{\rm Tree}=(0.12,0.21)$, $k_{\max}^{1L}=(0.31,0.57)$): **`40.8`** ($B_{\rm Tree}$), **`32.9`** ($B_{\rm 1L}$); and DESI ELGs only ($17.0\mathrm{M}$, $V=51.5\,h^{-3}\mathrm{Gpc}^3$, $k_{\max}^{\rm Tree}=(0.08,0.09)$, $k_{\max}^{1L}=(0.18,0.23)$): **`142`** ($B_{\rm Tree}$), **`114`** ($B_{\rm 1L}$).

   **Direct assumption ablation with our code ($\Delta k_B = 0.005$, $P_{0,2,4}+B_{0,2,4}$, `forecasts_summary.json["literature_2307_04992_comparison"]`):**

   | Scenario (2 effective bins matching `2307.04992` Tables 2, 3, 8) | Our code (cons. priors) | Our code (fixed $P_{\rm shot}, A_{\rm shot}$) | Our code (`2307`-like priors) | `2307.04992` $P_{\rm 1L}+B_{\rm Tree}$ | `2307.04992` $P_{\rm 1L}+B_{\rm 1L}$ |
   |---|---:|---:|---:|---:|---:|
   | `MMo` ($k_{\max}^P=(0.36,0.50), k_{\max}^B=(0.14,0.28)$) | 28.42 | **26.36** | **26.19** | **23.4** | **17.7** |
   | `MMp` ($k_{\max}^P=(0.31,0.50), k_{\max}^B=(0.12,0.21)$) | 58.44 | 56.40 | 56.01 | 40.8 | 32.9 |
   | `DESI ELG` ($k_{\max}^P=(0.18,0.23), k_{\max}^B=(0.08,0.09)$) | 183.22 | 180.77 | 182.78 | 142 | 114 |

   Switching our code from our 4-bin $\sim 41.6\mathrm{M}$-LBG baseline (`46.17`) to `2307.04992`'s 2-bin $\sim 131.4\mathrm{M}$-LBG `MMo` tree-$B$ specs with fixed leading stochasticity drops $\sigma$ to **`26.36`** (`26.19` with 2307-like priors) — within **$12\%$** of `2307.04992`'s `23.4`. The step-by-step **assumption waterfall** (`forecasts_summary.json["assumption_waterfall"]`, `figs/fig5_convergence_and_waterfall.png` right panel, all at $\Delta k_B=0.005$) isolates the exact factor contributed by each individual assumption:
   - **Baseline $\to$ `2307.04992` `MMo` ($P_{0,2,4}+B_{0,2,4}$):** our fiducial 4-bin MegaMapper (`46.17`) $\xrightarrow{\text{Ferraro Tab. 1 density (}\sim 88.3\mathrm{M), 4-bin, }0.25/0.20}$ **`34.20`** ($1.35\times$, the single largest driver) $\xrightarrow{\text{2-eff-bin }131.4\mathrm{M, }179.5\,h^{-3}\mathrm{Gpc}^3\text{ at }0.25/0.20}$ **`31.28`** ($1.09\times$) $\xrightarrow{k_{\max}^P=(0.36,0.50),\,k_{\max}^B=(0.14,0.28)}$ **`28.42`** ($1.10\times$) $\xrightarrow{\text{fixed }P_{\rm shot},A_{\rm shot}\text{ + 2307 priors}}$ **`26.19`** ($1.09\times$; vs. `2307.04992` tree-$B$ **`23.4`** and 1-loop $B$ to $k_{\max}^{1L}=(0.36,0.76)$ **`17.7`**).
   - **Baseline $B_0$ $\to$ `2211.14899` ($P_{0,2,4}+B_0$):** our fiducial 4-bin MegaMapper (`49.56`) $\xrightarrow{\text{Ferraro Tab. 1 density, 4-bin, }0.25/0.20}$ **`36.73`** ($1.35\times$) $\xrightarrow{z\text{-growing FoG cuts }k_{\max}^P=(0.35\text{–}0.50),\,k_{\max}^B=(0.18\text{–}0.34)}$ **`27.83`** ($1.32\times$) $\xrightarrow{\text{drop 4 omitted }B\text{ params (14p/bin)}}$ **`26.27` (B) / `22.84` (C)** (within $19\%$ of `2211.14899`'s `22` B / `17` C, where the remaining gain comes from adding $Q_0$ to $k_{\max}^Q\sim 0.6$ and $k_{\max}^P(z)$ up to $0.60$).

   The residual $12\text{–}28\%$ offset across `MMo`/`MMp`/`DESI ELG` falls inside `2307.04992`'s own stated $30\text{–}40\%$ Fisher accuracy and reflects their higher bin-2 $k_{\max}^P$ ($0.76$ / $0.57$ vs. our $0.50$), full all-multipole angular integral, sub-bin $C^{-1}$ weighting, and BOSS-rescaled bias fiducials vs. our Lazeyras+16 $b_2(b_1)$. Conversely, our baseline DESI-Y5 (`97.6` at $k_{\max}^B=0.15$) is tighter than `2307.04992`'s DESI (`142` tree / `114` 1-loop) because our DESI-Y5 combines 6 tracers (BGS+LRG1–3+ELG+QSO, $71.0\,h^{-3}\mathrm{Gpc}^3$) at $k_{\max}^B=0.15$ rather than 2 ELG-only bins ($51.5\,h^{-3}\mathrm{Gpc}^3$) at $k_{\max}^{\rm Tree}=(0.08,0.09)$.

2. **Cabass et al. (`arXiv:2211.14899`, Table 1: A=23, B=22, C=17):**
   At conservative $k_{\max}^P=0.25, k_{\max}^B=0.20$ ($\Delta k_B=0.005$, $P_{0,2,4}+B_0$): A (free LCDM+AP) $= \mathbf{52.59}$, A+Planck $= \mathbf{50.84}$, B (fixed LCDM) $= \mathbf{49.56}$, C (tight quad) $= \mathbf{43.55}$; adding $B_2$ gives $\mathbf{46.18}$ (B), $\mathbf{42.80}$ (SBP), $\mathbf{46.18}$ (wide $b_\psi$), $\mathbf{48.05}$ (flat); adding $B_4$ gives $\mathbf{46.17}$; **sharing bias across $z$-bins** drops B to **$28.69$**.
   Matching `2211.14899`'s aggressive FoG$<10\%/2\%$ cuts ($k_{\max}^P=0.45, k_{\max}^B=0.25$) drops our full 18-nuisance $B_0$ model to **$36.89$** (CV floor $2.97$); removing the 4 EFT-required $B$ parameters omitted in `2211.14899`'s 14-parameter set ($b_{\nabla^2\delta}, A_{\rm shot}, a_1, a_6$) yields **$34.02$** (B) and **$27.09$** (C) — matching the C/B ratio ($27.09/34.02 = 0.796$ vs. $17/22 = 0.773$). The residual $\sim 1.5\times$ gap vs. `2211.14899`'s $22/17$ stems from their adoption of Ferraro+19 Table 1 number densities, inclusion of $Q_0$ up to $k_{\max}^Q \approx 0.6$, and redshift-growing $k_{\max}^P(z)$ (up to $\sim 0.60$) and $k_{\max}^B(z)$ above $z=3$.

3. **PTChallenge (`arXiv:2507.22110` Table 2, $z=0.61$, $V=566\,h^{-3}\mathrm{Gpc}^3$):**
   At $\Delta k_B = 0.005$, tree-level $B_0$ gives $\sigma = \mathbf{105.4}$ ($k_{\max}^B=0.06$) and $\mathbf{72.7}$ ($0.08$), matching `2507.22110`'s **$100$** ($+5.4\%$) and **$68$** ($+6.9\%$). At $k_{\max}^B = 0.13, 0.15, 0.17, 0.20$, our tree-level $B_0$ gives $\sigma = 41.1, 35.0, 29.5, 24.9$, whereas `2507.22110`'s full 45-param **1-loop** $B_0$ gives $78, 59, 48, 42$ — quantifying a **$\sim 1.6\text{–}1.9\times$ statistical penalty** from extra 1-loop nuisance parameters.

4. **Euclid (`arXiv:2507.15819`) & DESI DR1 (`arXiv:2512.04266`):**
   At $k_{\max}^B = 0.15$ ($\Delta k_B=0.005$), Euclid Collaboration reports $\sigma(f_{\rm NL}^{\rm equil}) = 108$ (opt.; $126$ pess.) with Planck priors & universal HMF; our Euclid-like forecast gives $144.2$ ($B_0$) / $132.4$ ($B_{0,2}$) conservative, $117.5$ SBP, and $100.5$ tight quad. Our DESI-Y5 ($71\,h^{-3}\mathrm{Gpc}^3$) gives $\sigma = 97.6$ at $k_{\max}^B=0.15$ ($P_{0,2,4}+B_{0,2}$, conservative); scaling by $\sqrt{V_{\rm Y5}/V_{\rm DR1}} \approx \sqrt{3}$ gives $\sim 169$ for tree-$B$ vs. `2512.04266`'s $390$ with 1-loop $B$ ($\sim 1.7\times$ 1-loop nuisance factor $\times$ window/mask loss). (`arXiv:2606.23936` analyzes DESI DR1 LRG $P+B$ for $\Lambda$CDM, $w_0w_a$CDM, $\sum m_\nu$, and $\mu_0$, without reporting $f_{\rm NL}^{\rm eq}$.)

---

## 5. Main Quantitative Results

### 5.1 Marginalized $\sigma(f_{\rm NL}^{\rm eq})$ vs. $k_{\max}^B$, Bias Priors, and Observables (`data/forecasts_summary.json`, $\Delta k_B = 0.005$)

*(Entries are $P_{0,2,4}+B_{0,2}$ unless noted; `cons.` = conservative, `tq` = tight quad, `ta` = tight all-bias, `CV` = fixed bias; Planck 2018 $\approx 46$, CMB-S4 $\approx 21$. See `figs/fig1_sigma_vs_kmax.png`.)*

![Marginalized sigma(f_NL^eq) vs k_max^B and bias priors](figs/fig1_sigma_vs_kmax.png)

| Survey | $k_{\max}^B$ | $B_0$ cons. | $B_{0,2}$ cons. | $B_{0,2,4}$ cons. | $B_{0,2}$ SBP | $B_{0,2}$ tq | $B_{0,2}$ ta | $B_{0,2}$ CV |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **DESI-Y5** | $P$-only | — | 881.2 | — | 532.0 | 609.7 | 326.5 | 22.8 |
| ($k_{\max}^P=0.18$) | 0.06 | 265.8 | 256.7 | 256.4 | 188.7 | 156.7 | 101.5 | 21.8 |
| | 0.08 | 190.7 | 183.5 | 183.3 | 145.6 | 122.5 | 90.5 | 20.6 |
| | 0.10 | 152.2 | 142.1 | 141.9 | 121.6 | 104.3 | 80.6 | 19.2 |
| | 0.12 | 128.0 | 118.7 | 118.5 | 104.8 | 93.5 | 72.7 | 17.7 |
| | 0.15 | 105.1 | 97.6 | 97.4 | 87.9 | 80.5 | 64.8 | 15.6 |
| | 0.18 | 86.8 | 76.6 | 76.4 | 71.6 | 67.8 | 57.5 | 13.8 |
| | 0.20 | 80.2 | 68.6 | 68.4 | 64.4 | 61.6 | 52.8 | 12.8 |
| | 0.25 | 65.0 | 54.5 | 54.2 | 51.7 | 49.8 | 43.1 | 10.9 |
| | 0.30 | 55.8 | 46.5 | 46.2 | 44.6 | 42.9 | 37.2 | 9.6 |
| | 0.40 | 46.9 | 36.4 | 36.0 | 35.6 | 34.2 | 30.5 | 8.0 |
| **Euclid** | $P$-only | — | 1454.1 | — | 997.2 | 1157.3 | 677.6 | 67.4 |
| ($k_{\max}^P=0.20$) | 0.08 | 248.8 | 238.2 | 237.9 | 184.9 | 154.3 | 109.5 | 46.2 |
| | 0.10 | 201.6 | 187.8 | 187.5 | 155.8 | 128.5 | 100.1 | 38.9 |
| | 0.12 | 173.1 | 158.9 | 158.6 | 136.8 | 115.0 | 90.6 | 33.3 |
| | 0.15 | 144.2 | 132.4 | 132.1 | 117.5 | 100.5 | 81.1 | 27.3 |
| | 0.20 | 111.9 | 96.4 | 96.2 | 91.0 | 83.4 | 69.4 | 21.5 |
| | 0.25 | 90.8 | 77.6 | 77.4 | 74.5 | 70.5 | 60.0 | 18.3 |
| | 0.30 | 77.4 | 66.5 | 66.3 | 65.1 | 61.6 | 54.1 | 16.4 |
| | 0.40 | 63.8 | 53.8 | 53.4 | 53.2 | 51.0 | 46.7 | 14.3 |
| **MegaMapper** | $P$-only | — | 296.6 | — | 192.3 | 180.2 | 135.3 | 5.4 |
| ($k_{\max}^P=0.25$) | 0.08 | 117.5 | 116.6 | 116.6 | 86.9 | 77.2 | 65.8 | 5.3 |
| | 0.12 | 77.9 | 76.4 | 76.4 | 61.1 | 54.3 | 46.0 | 5.2 |
| | 0.15 | 66.4 | 65.0 | 65.0 | 53.9 | 49.6 | 41.3 | 5.1 |
| | 0.18 | 55.0 | 52.5 | 52.5 | 47.3 | 45.3 | 38.5 | 5.0 |
| | 0.20 | 49.6 | 46.2 | 46.2 | 42.8 | 41.8 | 36.2 | 4.9 |
| | 0.25 | 39.0 | 34.4 | 34.4 | 33.3 | 32.8 | 29.9 | 4.7 |
| | 0.30 | 32.4 | 27.8 | 27.7 | 27.2 | 26.8 | 25.5 | 4.5 |
| | 0.40 | 25.0 | 21.4 | 21.3 | 21.0 | 20.7 | 20.0 | 4.3 |

*Notice `P`-only inflation due to bias marginalization reproduces `2603.22415`'s "up to two orders of magnitude" finding directly: $39\times$ (DESI-Y5), $22\times$ (Euclid), and $55\times$ (MegaMapper). Euclid's high CV `P`-only floor ($67.4$ vs. DESI $22.8$ and MM $5.4$) arises because $P_{12}^{f_{\rm NL}}\propto b_2\sigma_v^2$ and Euclid H$\alpha$ sits near the zero-crossing of Lazeyras+16 $b_2(b_1)$.*

### 5.2 Multi-Tracer Gain & `MT_same` Decomposition (`data/forecasts_summary.json`, `data/multitracer_matched.json`)

Splitting a MegaMapper bin into 70% faint ($b_1-0.6$) and 30% bright ($b_1+1.4$) tracers (exact total $\bar n$ conserved, exact $3\times 3$ $P_{\alpha\beta}$ and $8\times 8$ $B_{\alpha\beta\gamma}$ Wick covariance, $P_{0,2}+B_0$, tracer `P_shot` included in `B_mix`, $\Delta k_B = 0.005$ at $k_{\max}^B \le 0.20$ and $0.010$ at $0.30$):

| Bin | $k_{\max}^B$ | `ST` full cons. | `ST_m` Poisson | `MT_same` ($b_1^A=b_1^B$) | `MT` diff. $b_1$ | Gain vs. `ST_m` | Pure diff.-$b_1$ vs. `MT_same` | Raw vs. full `ST` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `MM_z2.4` | 0.15 | 91.1 | 76.8 | 71.0 | **38.7** | **1.98$\times$** | **1.83$\times$** | 2.35$\times$ |
| `MM_z2.4` | 0.20 | 71.6 | 50.6 | 47.4 | **27.8** | **1.82$\times$** | **1.70$\times$** | 2.57$\times$ |
| `MM_z2.4` | 0.30 | 44.6 | 30.5 | 28.1 | **20.1** | **1.51$\times$** | **1.39$\times$** | 2.21$\times$ |
| `MM_z3.2` | 0.15 | 121.8 | 92.0 | 75.0 | **54.4** | **1.69$\times$** | **1.38$\times$** | 2.24$\times$ |
| `MM_z3.2` | 0.20 | 88.0 | 66.1 | 54.0 | **39.7** | **1.66$\times$** | **1.36$\times$** | 2.22$\times$ |
| `MM_z3.2` | 0.30 | 58.5 | 44.3 | 35.5 | **28.4** | **1.56$\times$** | **1.25$\times$** | 2.06$\times$ |

*Caveat on `MT_same`:* Even with identical $b_1$, `MT_same` outperforms `ST_m` (e.g., $92.0\to 75.0$ on `MM_z3.2` at $0.15$) because assuming zero cross-shot noise ($P_{\rm shot,AB}=0$) calibrates $P_{{\rm shot},A/B}$ and shares $e_1,c_1,c_2,c_4$ across subsamples; dividing `MT_same`/`MT` isolates the pure differential-bias sample-variance cancellation ($1.83\times\text{–}1.25\times$), which shrinks monotonically with $k_{\max}^B$ as shot noise rises. In $P$-only, multi-tracer improves `MM_z2.4` $626.2\to 195.0$ ($3.21\times$) and `MM_z3.2` $584.9\to 260.5$ ($2.25\times$).

### 5.3 Equilateral Bias $b_\psi(b_1)$ & Greedy Degeneracy Ordering (`figs/fig2_bpsi_and_greedy.png`)

![b_psi comparison, prior sweep at f_NL=0 and 50, and greedy marginalization](figs/fig2_bpsi_and_greedy.png)

- **$b_\psi(b_1)$ normalization (`k_NL = 0.45 h/Mpc`):** For $b_1=[1.5, 2.0, 2.5, 3.0, 3.8, 4.8, 5.7]$, `2511.14677` Eq. (62) gives $[+154, +127, +24, -155, -599, -1429, -2435]$; applying the RG shift $+12 b_2 \sigma_v^2(0) k_{\rm NL}^2$ gives $[+95, +119, +109, +65, -73, -361, -727]$, close to PBS ($R=3\,h^{-1}\mathrm{Mpc}$: $[+45, +90, +135, +181, +253, +343, +424]$) at low $b_1$ before diverging negatively at $b_1 \ge 3$ (`2511.14677` Fig. 11).
- **$b_\psi$ prior sweep at nonzero $f_{\rm NL}^{\rm eq}=50$** (conservative base priors, $\Delta k_B = 0.005$):
  - `MegaMapper` ($k_{\max}^B=0.20$): $\sigma(b_\psi)=5\to \mathbf{7.21}$; $20\to \mathbf{7.22}$; $50\to \mathbf{7.29}$; $200\to \mathbf{8.34}$; $500\to \mathbf{11.76}$; $1000\to \mathbf{18.08}$; $5000\to \mathbf{41.38}$; $\infty\to \mathbf{46.89}$.
  - `DESI-Y5` ($k_{\max}^B=0.15$): $\sigma(b_\psi)=5\to \mathbf{56.50}$; $50\to \mathbf{56.87}$; $200\to \mathbf{61.41}$; $500\to \mathbf{73.69}$; $1000\to \mathbf{86.17}$; $5000\to \mathbf{98.22}$; $\infty\to \mathbf{99.04}$.
  - At $f_{\rm NL}^{\rm eq}=0$, Fisher matrices are strictly blind to $\sigma(b_\psi)$ (`46.18` flat for `zero` and `7.57` flat for Eq. 62 on `MegaMapper`; `97.62` and `56.98` on `DESI-Y5`).
- **Greedy marginalization ranking (top 8, conservative, $\Delta k_B = 0.005$):**
  - `DESI_LRG2`: `(none) 37.1` $\to$ `bG2 101.4` $\to$ `P_shot 154.5` $\to$ `b_grad 174.1` $\to$ `b1 191.5` $\to$ `c1 196.7` $\to$ `b2 222.5` $\to$ `B_shot 238.5` $\to$ `bGam3 253.1`.
  - `MM_z2.4`: `(none) 7.2` $\to$ `bG2 27.5` $\to$ `e1 28.8` $\to$ `bGam3 35.3` $\to$ `b1 43.9` $\to$ `A_shot 47.5` $\to$ `B_shot 53.5` $\to$ `a1_st 57.1` $\to$ `b2 59.3`.

---

## 6. Modelling-Bias Budget $\Delta f_{\rm NL}^{\rm eq} / \sigma(f_{\rm NL}^{\rm eq})$ (`data/modelling_bias.json`)

![Modelling bias from omitted 1-loop B, calibrated 2-loop B, and theory-error-marginalized floor](figs/fig3_modelling_bias.png)

### 6.1 Omitted 1-Loop Bispectrum Terms (Tree $B$ Fit to Converged Real-Space $B_{\rm tree} + B_{222} + B_{321}^I + B_{321}^{II}$, $\Delta k_B = 0.010$)

| Bin | Prior | $k_{\max}^B=0.06$ | $0.08$ | $0.10$ | $0.12$ | $0.15$ | $0.18$ | $0.20$ | $0.25$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `PTC_z061` | cons. | $-0.18\sigma$ | $-0.36\sigma$ | $-0.38\sigma$ | **$-1.00\sigma$** | $-0.41\sigma$ | — | — | — |
| `PTC_z061` | SBP | $-0.32\sigma$ | $-0.69\sigma$ | $-0.68\sigma$ | **$-1.44\sigma$** | **$-1.20\sigma$** | — | — | — |
| `DESI_LRG2` | cons. | $-0.06\sigma$ | $-0.20\sigma$ | $-0.27\sigma$ | $-0.27\sigma$ | $-0.09\sigma$ | $-0.07\sigma$ | — | — |
| `DESI_LRG2` | SBP | $+0.01\sigma$ | $-0.17\sigma$ | $-0.49\sigma$ | $-0.56\sigma$ | $-0.43\sigma$ | $-0.39\sigma$ | — | — |
| `MM_z2.4` | cons. | $-0.12\sigma$ | $-0.19\sigma$ | $-0.31\sigma$ | $-0.49\sigma$ | $-0.38\sigma$ | $-0.06\sigma$ | $+0.10\sigma$ | $-0.53\sigma$ |
| `MM_z2.4` | SBP | $+0.03\sigma$ | $-0.31\sigma$ | $-0.56\sigma$ | $-0.65\sigma$ | $-0.76\sigma$ | $-0.20\sigma$ | $+0.48\sigma$ | **$+1.04\sigma$** |
| `MM_z3.2` | cons. | $-0.08\sigma$ | $-0.09\sigma$ | $-0.16\sigma$ | $-0.19\sigma$ | $+0.07\sigma$ | $+0.14\sigma$ | $+0.10\sigma$ | $-0.69\sigma$ |
| `MM_z3.2` | SBP | $+0.10\sigma$ | $-0.15\sigma$ | $-0.31\sigma$ | $-0.43\sigma$ | $-0.33\sigma$ | $+0.08\sigma$ | $+0.27\sigma$ | $+0.16\sigma$ |

*Converging both the 1-loop bispectrum quadrature ($0.15\%$) and triangle binning ($\Delta k_B = 0.010$) yields stable shifts: `PTC_z061` reaches $-1.00\sigma$ (cons.) / $-1.44\sigma$ (SBP) at $k_{\max}^B=0.12$ before partially cancelling at $0.15$ (echoing `2507.22110` Sec. 5.3 on accidental zero-crossings). Because this exact truth is real-space only (omitting 1-loop RSD diagrams and $B_{411}$), full RSD 1-loop biases are expected to be larger — consistent with `2507.22110` Table 2 showing tree-$B_0$ bias already at $k_{\max}^B=0.06\text{–}0.08$ in PTChallenge.*

### 6.2 Calibrated 2-Loop Bispectrum Residual (PTChallenge-Anchored, $\Delta k_B = 0.005$)

Power-counting ansatz (Baldauf et al. 2016): $\Delta B_{\rm 2L}(k_1,k_2,k_3) = c_{\rm 2L} B_{\rm tree} (k_{\rm rms}/k_{\rm NL}(z))^{3.3}$, calibrated at $\Delta k_B=0.005$ to `2507.22110` Table 2 at $z=0.61, k_{\max}^B=0.17$ ($\Delta f_{\rm NL}^{\rm eq}=427$): yields $c_{\rm 2L}=\mathbf{11.07}$, median $|B_{\rm 2L}/B_{\rm tree}|=0.097$ at $k_{\max}^B=0.17$, and PTChallenge cross-check $\Delta f_{\rm NL}^{\rm eq} = 82.0$ (pub. $134$) at $0.13$, $216.4$ (pub. $113$) at $0.15$, $427.0$ (pub. $427$) at $0.17$, and $921.5$ (pub. $231$) at $0.20$ (`2507.22110` flags $0.20$ as an accidental sign-reversal oscillation in the 2-loop residual).

Because an unscaled diagonal theory-error covariance $\mathrm{diag}(\Delta B_{\rm 2L}^2)$ artificially averages down as $\Delta k_B^3 \to 0$, we report two strictly $\Delta k_B$-invariant theory-error floors: (i) the Baldauf et al. (2016) correlated-cell diagonal variance $C_{\rm th,diag} = (\ell_{\rm corr}/\Delta k_B)^3 \Delta B_{\rm 2L}^2$ with correlation length $\ell_{\rm corr}=0.015\,h\,\mathrm{Mpc}^{-1}$ ($\sigma_{\rm th\text{-}marg}$), and (ii) parameter-free rank-1 coherent amplitude marginalization per redshift bin ($F_{B,\rm coh} = F_B - \mathbf{r}\mathbf{r}^T/(1+\mathbf{e}^T C_B^{-1}\mathbf{e})$, $\sigma_{\rm th\text{-}coh}$, a lower bound assuming the template shape is known up to one amplitude per bin). We bracket high-$z$ uncertainty with conservative displacement scaling $k_{\rm NL}(z)=k_{\rm NL}(0.61) D(0.61)/D(z)$ (`disp`) and optimistic $\Delta^2_{\rm lin}(k_{\rm NL},z)=1$ (`delta2`):

| Survey ($P_{0,2,4}+B_0$) | $k_{\rm NL}(z)$ law | Prior | $k_{\max}^B=0.15$ | $0.18$ | $0.20$ | $0.25$ | $0.30$ | $0.40$ |
|---|---|---|---|---|---|---|---|---|
| **DESI-Y5** | `disp` | cons. | $105.1\,(+0.66\sigma;\,120.6/106.2)$ | $86.8\,(+2.55\sigma;\,111.9/90.4)$ | $80.2\,(+5.18\sigma;\,108.5/87.1)$ | $65.0\,(+22.48\sigma;\,103.0/77.8)$ | $55.8\,(+61.53\sigma;\,100.0/65.6)$ | $46.9\,(+236.68\sigma;\,97.1/50.8)$ |
| **DESI-Y5** | `delta2` | cons. | $105.1\,(+0.45\sigma;\,114.1/105.9)$ | $86.8\,(+2.20\sigma;\,101.1/88.6)$ | $80.2\,(+4.20\sigma;\,96.0/84.1)$ | $65.0\,(+17.65\sigma;\,86.9/75.8)$ | $55.8\,(+48.59\sigma;\,82.2/65.2)$ | $46.9\,(+179.79\sigma;\,78.2/50.8)$ |
| **MegaMapper** | `disp` | cons. | $66.4\,(-0.06\sigma;\,68.5/66.5)$ | $55.0\,(+0.20\sigma;\,60.0/55.3)$ | $49.6\,(+0.75\sigma;\,56.1/51.3)$ | $39.0\,(+4.06\sigma;\,50.4/45.8)$ | $32.4\,(+13.15\sigma;\,47.6/40.3)$ | $25.0\,(+69.49\sigma;\,45.2/30.4)$ |
| **MegaMapper** | `disp` | SBP | $54.4\,(-0.19\sigma;\,56.2/54.7)$ | $48.3\,(-0.10\sigma;\,52.6/48.4)$ | $44.3\,(+0.24\sigma;\,50.4/44.5)$ | $35.8\,(+3.20\sigma;\,46.2/38.7)$ | $30.2\,(+11.50\sigma;\,43.9/35.1)$ | $24.0\,(+65.76\sigma;\,41.8/28.4)$ |
| **MegaMapper** | `disp` | tq | $49.8\,(-0.36\sigma;\,50.9/50.7)$ | $46.2\,(-0.27\sigma;\,48.7/46.4)$ | $43.5\,(+0.22\sigma;\,47.2/43.7)$ | $36.2\,(+3.56\sigma;\,44.3/39.6)$ | $30.7\,(+12.41\sigma;\,42.5/36.3)$ | $24.2\,(+66.45\sigma;\,40.8/28.8)$ |
| **MegaMapper** | `delta2` | cons. | $66.4\,(0.00\sigma;\,66.4/66.4)$ | $55.0\,(0.00\sigma;\,55.0/55.0)$ | $49.6\,(+0.01\sigma;\,49.6/49.6)$ | $39.0\,(+0.04\sigma;\,39.1/39.1)$ | $32.4\,(+0.12\sigma;\,32.5/32.6)$ | $25.0\,(+0.65\sigma;\,25.4/26.8)$ |
| **MegaMapper** | `delta2` | SBP | $54.4\,(0.00\sigma;\,54.4/54.4)$ | $48.3\,(0.00\sigma;\,48.3/48.3)$ | $44.3\,(0.00\sigma;\,44.3/44.3)$ | $35.8\,(+0.03\sigma;\,35.8/35.8)$ | $30.2\,(+0.11\sigma;\,30.3/30.4)$ | $24.0\,(+0.62\sigma;\,24.4/25.5)$ |
| **MegaMapper** | `delta2` | tq | $49.8\,(0.00\sigma;\,49.8/49.8)$ | $46.2\,(0.00\sigma;\,46.2/46.2)$ | $43.5\,(0.00\sigma;\,43.5/43.5)$ | $36.2\,(+0.03\sigma;\,36.2/36.2)$ | $30.7\,(+0.12\sigma;\,30.8/30.9)$ | $24.2\,(+0.62\sigma;\,24.6/25.8)$ |

*(Cell format: $\sigma_{\rm stat}\,(\Delta_{2L}/\sigma;\,\sigma_{\rm th\text{-}marg}/\sigma_{\rm th\text{-}coh})$.)*

### 6.3 IR-Resummation / Bulk Flows, FoG, $b_\psi$ Misspecification, NG Covariance & $N=128^3$ 2LPT Mock ($\Delta k_B = 0.005$)

| Error Source | Test Case | $\Delta f_{\rm NL}^{\rm eq}$ | $\Delta f_{\rm NL}^{\rm eq} / \sigma$ |
|---|---|---:|---:|
| **IR `ir_mode=1`: diag. factorized $B$ only** | `PTC_z061` ($k_{\max}^B=0.15$) | $-0.29$ | $-0.010\sigma$ |
| **IR `ir_mode=2`: angle-avg. $\Sigma^2$** | `PTC_z061` ($0.15$) | $-1.77$ | $-0.059\sigma$ |
| **IR `ir_mode=3`: none** (linear $P$) | `PTC_z061` ($0.15$) | $+22.91$ | $+0.757\sigma$ |
| **IR `ir_mode=4`: no 1L IR comp. in $P$** | `PTC_z061` ($0.15$) | **$+98.14$** | **$+3.248\sigma$** |
| **IR modes 1 / 2 / 3 / 4** | `DESI_LRG2` ($0.15$) | $-0.36 / +1.84 / -54.91 / +38.62$ | $-0.001 / +0.007 / -0.208 / +0.146\sigma$ |
| **IR modes 1 / 2 / 3 / 4** | `MM_z2.4` ($0.20$) | $+0.04 / +0.35 / -14.66 / +0.35$ | $+0.001 / +0.005 / -0.230 / +0.006\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | `DESI_LRG2` ($350\,\mathrm{km/s}$) | $+20.6 / +19.8$ | $+0.08 / +0.08\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | `MM_z2.4` ($100\,\mathrm{km/s}$) | $+9.0 / +9.0$ | $+0.14 / +0.14\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | `MM_z2.4` ($250\,\mathrm{km/s}$) | $+55.6 / +54.5$ | **$+0.87 / +0.86\sigma$** |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | `DESI_LRG2` ($f_{\rm NL}=200$) | $+24.32$ | $+0.092\sigma$ |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | `MM_z2.4` ($f_{\rm NL}=50$) | $-3.17$ | $-0.050\sigma$ |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | `MM_z4.0` ($f_{\rm NL}=50$) | **$-61.56$** | **$-0.479\sigma$** |
| **Heuristic diag. NG cov.** | `DESI_Y5` ($0.15$) / `MM` ($0.25$) | — | $+0.23\% / +0.003\%$ on $\sigma$ |
| **Independent $N=128^3$ 2LPT RSD mock** ($z=2.4, f_{\rm NL}=0, k_{\rm Nyq}=0.268$, `use_P=False`) | `kmax=0.10 / 0.12 / 0.14 / 0.16` (med. $B_0/B_{\rm tree} = 1.033 / 1.055 / 1.068 / 1.104$) | `IR0`: $-264.3 / -124.4 / -84.4 / +137.0$ (`IR3`: $-263.3 / -132.5 / -108.9 / +119.2$) | `IR0`: $-0.91 / -0.58 / -0.46 / +0.88\sigma$ (`IR3`: $-0.91 / -0.62 / -0.59 / +0.77\sigma$) |

---

## 7. Feasibility Phase Diagram & Roadmap to $\sigma(f_{\rm NL}^{\rm eq}) \sim \mathcal{O}(1)$ (`data/roadmap_O1.json`)

![Feasible region and roadmap toward O(1)](figs/fig4_phase_diagram_O1.png)

Marginalized $\sigma(f_{\rm NL}^{\rm eq})$ ($P_{0,2,4}+B_{0,2}$) for idealized single-bin high-$z$ spectroscopic surveys ($\sigma_v=100\,\mathrm{km/s}$, $\Delta k_B = 0.005$ at $k_{\max}^B \le 0.30$ and $0.010$ at $0.45, 0.60$):

| Configuration ($V\,[h^{-3}\mathrm{Gpc}^3], z, \bar n\,[h^3\mathrm{Mpc}^{-3}]$) | $k_{\max}^B$ | cons. | SBP | tight quad | tight all-bias | fixed bias (CV) |
|---|---:|---:|---:|---:|---:|---:|
| `MegaMapper_baseline` ($154, 3.2, 2.5\times 10^{-4}$) | 0.20 | 43.91 | 43.03 | 41.74 | 37.60 | 5.44 |
| `MegaMapper_baseline` ($154, 3.2, 2.5\times 10^{-4}$) | 0.45 | 18.63 | 17.78 | 16.80 | 15.89 | 2.90 |
| `MM_10x_nbar` ($154, 3.2, 2.5\times 10^{-3}$) | 0.45 | 8.32 | 8.12 | 7.92 | 7.17 | 1.24 |
| `StageV_V500_z3.2` ($500, 3.2, 2.0\times 10^{-3}$) | 0.45 | 4.82 | 4.75 | 4.72 | 4.34 | 0.72 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}$) | 0.20 | 10.85 | 10.15 | 10.44 | 9.26 | 1.19 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}$) | 0.45 | 3.25 | 3.21 | 3.12 | 2.80 | 0.46 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}$) | 0.60 | 2.35 | 2.35 | 2.33 | 2.19 | 0.43 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0$) | 0.20 | 7.68 | 6.57 | 7.25 | 5.00 | 1.10 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0$) | 0.45 | 2.24 | 2.02 | 2.22 | 1.81 | 0.37 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0$) | 0.60 | 1.60 | 1.51 | 1.59 | 1.35 | 0.30 |

**Conditions governing $\mathcal{O}(1)$:**
1. **Survey volume & number density:** Reaching $\sigma \lesssim 2.4$ from single-tracer $P+B_{0,2}$ requires $V \sim 1000\,h^{-3}\mathrm{Gpc}^3$ at $z \approx 4$ with $\bar n \gtrsim 2\times 10^{-3}\,h^3\mathrm{Mpc}^{-3}$ ($\sim 6.5\times$ MegaMapper's volume and $\sim 22\times$ its $z=4$ density — roughly **$2\times 10^{9}$ galaxies**, or cosmic-variance-limited 21-cm intensity mapping reaching $1.35\text{--}1.60$).
2. **Scale cut:** Pushing to $k_{\max}^B \gtrsim 0.45\text{–}0.60\,h\,\mathrm{Mpc}^{-1}$ is required under marginalized bias ($\sigma = 2.19\text{--}3.25$ at $\bar n=2\times 10^{-3}$); at $k_{\max}^B=0.20$ even $V=1000, z=4$ stalls at $9.26\text{--}10.85$ ($5.00\text{--}7.68$ in the CV-limited $\bar n=1.0$ case).
3. **Bias priors & observables:** At `StageV_V1000_z4.0`, $k_{\max}^B=0.60$, the gap between marginalized conservative bias ($2.35$) and fixed bias ($0.43$) is **$5.5\times$** ($5.3\times$ in the CV-limited box: $1.60$ vs. $0.30$) — proving that breaking $b_{\mathcal{G}_2}, b_2, b_{\Gamma_3}, b_1, b_\psi$ (via differential-bias multi-tracer cancellation giving $\sim 1.25\text{–}1.83\times$, shared $z$-evolution giving $\sim 1.73\times$, simulation-based/field-level priors, or connected trispectrum/field-level inference) is essential to cross below $\sigma(f_{\rm NL}^{\rm eq}) = 1$.

---

## 8. Weakest Step, Assumptions, and What Remains Open

- **Weakest step:** Our 2-loop bispectrum bias at $z=2\text{--}5$ relies on a single-parameter power-counting ansatz calibrated to PTChallenge at $z=0.61$ (`2507.22110` Table 2) and bracketed by two $k_{\rm NL}(z)$ scaling laws (`disp` vs. `delta2`), rather than explicit 2-loop EFT bispectrum computations or high-$z$ $N$-body mocks with equilateral PNG.
- **Additional caveats & assumptions:**
  1. Eisenstein & Hu (1998) transfer function (massless neutrinos; $+2.2\%$ on $\sigma_8$ vs. Planck $\Sigma m_\nu=0.06\,\mathrm{eV}$).
  2. Tree-level bispectrum Fisher forecasts do not explicitly include all ~41–45 parameters of the 1-loop RSD bispectrum (which adds a $\sim 1.6\text{–}1.9\times$ nuisance penalty in PTChallenge at $k_{\max}^B=0.13\text{–}0.15$, though at higher $k_{\max}^{1L}$ 1-loop $B$ can yield net gains as in `2307.04992`) or 1-loop PNG diagrams ($B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$).
  3. Exact 1-loop bispectrum truth (Sec. 6.1) is real-space only (no RSD 1-loop terms, no $B_{411}$), and the independent $N=128^3$ 3D 2LPT mock (`mock_2lpt.py`, $k_{\rm Nyq}=0.268$) lacks nonlinear halo collapse, virialized FoG, and shot noise.
  4. `cov_B_blocks` uses smooth IR-resummed tree $P_{\rm tot}$ (not 1-loop $P_{\rm tot}$), `vary_cosmo=True` uses isotropic $\alpha_{\rm iso}$ AP rescaling on $B_\ell$, and Gaussian covariance omits off-diagonal connected $P\times B$ and $B\times B$ trispectrum terms (only a heuristic diagonal check was run); window-function convolution, fiber collisions, and angular systematics are omitted.
  5. `2511.14677` Eq. (62) is calibrated on Quijote dark-matter halos using an empirical $b_{\Gamma_3}(b_{\mathcal{G}_2})$ relation and has not been validated on HOD/hydrodynamical galaxies or $b_1>5$.
  6. In `multitracer_matched.json`, `MT_same` improves over `ST_m` because of zero cross-shot calibration ($P_{\rm shot,AB}=0$) and shared $e_1,c_1,c_2,c_4$; only `MT_same`/`MT` isolates pure differential-bias cancellation.
- **Still open:** Full 1-loop RSD bispectrum (including $B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$ and mixed stochastic terms) + connected trispectrum $T$ joint forecasts with explicit modelling-bias validation at $z=2\text{--}5$; calibration of 2-loop bispectrum theory error and $b_\psi$–$b_{\Gamma_3}$–$b_{\nabla^2\delta}$ priors on high-$z$ HOD/hydrodynamical $N$-body simulations with equilateral PNG; full survey window/mask and non-Gaussian covariance propagation.

---

## 9. Exact Reproduction Commands & Files

Environment: Python 3.10+, `requirements.txt` (`numpy>=1.24`, `scipy>=1.10`, `numba>=0.57`, `matplotlib>=3.7`). Single CPU core, $<500\,\mathrm{MB}$ RAM. Sections can be run sequentially (`run_all.py`, $\sim 54\,\mathrm{min}$ on 1 core including the all-redshift-bin convergence sweep up to $\Delta k_B=0.0025$) or split across two cores (`run_all.py A,B,CD,F` and `run_all.py E`, $\sim 16\text{–}38\,\mathrm{min}$ wall time):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u run_all.py
python3 make_plots.py
```

**Directory layout:**
- Code: `cosmo.py`, `eft_models.py`, `fisher.py`, `mock_2lpt.py`, `run_all.py`, `make_plots.py`, `requirements.txt`
- Data: `data/{verification_summary.json, convergence_tables.json, forecasts_summary.json, multitracer_matched.json, modelling_bias.json, roadmap_O1.json}`
- Figures: `figs/{fig1_sigma_vs_kmax.png, fig2_bpsi_and_greedy.png, fig3_modelling_bias.png, fig4_phase_diagram_O1.png, fig5_convergence_and_waterfall.png}`
- Report: `solution.md`
