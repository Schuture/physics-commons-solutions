# Breaking Nonlinear Gravitational Degeneracies in 3D Large-Scale Structure Searches for Equilateral Non-Gaussianity (`PC-002798`)

## 1. Executive Summary

We construct, verify, and apply a self-contained Effective Field Theory of Large-Scale Structure (EFTofLSS) redshift-space inference and validation pipeline for the equilateral primordial non-Gaussianity (PNG) amplitude $f_{\rm NL}^{\rm eq}$ across concrete Stage-IV and Stage-V spectroscopic survey designs (**DESI-Y5-like**, **Euclid-like**, **MegaMapper-like** anchored directly to published sample specifications in `arXiv:1903.09208` Tables 1 & 2 and `arXiv:2106.09713`, and a **PTChallenge-like** validation box at $z=0.61$). All Fisher forecasts use converged triangle binning ($\Delta k_B = 0.005\,h\,\mathrm{Mpc}^{-1}$ across all main sweeps, benchmarks, $b_\psi$ sweeps, greedy rankings, and 2-loop/IR/FoG checks; $\Delta k_B = 0.005$ at $k_{\max}^B \le 0.20$ and $0.010$ at $k_{\max}^B \ge 0.30$ for multi-tracer and the $\mathcal{O}(1)$ roadmap; $\Delta k_B = 0.010$ for exact 1-loop bispectrum omission checks), verified across every individual redshift bin at the production scale cut against both finer center-closed binning ($\Delta k_B = 0.0025$) and full-phase-space volume-weighted $k_{\rm eff}$ binning. The model combines:

- **One-loop redshift-space galaxy power spectrum** $P_{\ell=0,2,4}(k)$ with exact $Z_1, Z_2, Z_3$ Eulerian RSD kernels, renormalized $P_{13}$ (exact $b_2$ absorption into $b_1$ and exact $P_{13}^{b_{\mathcal{G}_2}}/P_{13}^{b_{\Gamma_3}} = 5/2$), the exact 3D one-loop equilateral PNG term $P_{12}^{f_{\rm NL}}(k,\mu)$, equilateral scale-dependent bias $b_\psi f_{\rm NL}^{\rm eq}(k/k_{\rm NL})^2/\mathcal{M}(k)$, counterterms, and stochastic terms.
- **Tree-level redshift-space galaxy bispectrum multipoles** $B_{\ell=0,2,4}(k_1,k_2,k_3)$ in the Scoccimarro (2015) Yamamoto convention tied to $k_1$, with exact BMSZ/Ivanov–Sibiryakov pair-damped IR resummation (separately tested against diagonal-factorized $B$, angle-averaged $\Sigma^2$, unresummed linear $P$, and omitted 1-loop IR compensation in $P$), Alcock–Paczynski (AP) geometric distortions (full anisotropic AP on $P_\ell$, isotropic $\alpha_{\rm iso}$ rescaling on $B_\ell$), $b_\psi$ entry in $B_{112}^{b_\psi}$, deterministic counterterms ($b_{\nabla^2\delta}, e_1, c_1, c_2, c_4$), mixed and pure stochastic terms ($P_{\rm shot}, B_{\rm shot}, A_{\rm shot}, a_1, a_6$), and exact stabilizer-summed Wick Gaussian multipole covariances (using smooth IR-resummed tree $P_{\rm tot}$) over exact triangle-bin volumes $V_{123}$.
- **Multi-tracer $P_{\alpha\beta} + B_{\alpha\beta\gamma}$** (including tracer `P_shot` in mixed bispectrum stochasticity `B_mix`, matching `arXiv:2507.22110` Eq. 72) with exact $3\times 3$ and $8\times 8$ Wick Gaussian cross-covariances across bright/faint tracer splits conserving total $\bar n$, plus an equal-bias `MT_same` control separating zero-cross-shot calibration from differential-bias sample-variance cancellation.
- **Modelling-bias validation** against three higher-order truths: (i) converged exact 1-loop real-space bispectrum $B_{222} + B_{321}^I + B_{321}^{II}$ (tree $B$ fit to 1-loop truth; smooth $C^\infty$ pole-aligned partition-of-unity quadrature accurate to $0.15\%$), (ii) a 2-loop bispectrum power-counting ansatz calibrated directly to the PTChallenge $N$-body shift reported in Bakx et al. (`arXiv:2507.22110` Table 2) with bin-width-invariant theory-error marginalization, and (iii) independent paired/fixed-phase 3D 2LPT + Lagrangian-to-Eulerian bias + RSD particle-mesh forward simulations ($N=128^3$, $L=1500\,h^{-1}\mathrm{Mpc}$, $k_{\rm Nyq}=0.268\,h\,\mathrm{Mpc}^{-1}$) with exact separable equilateral PNG initial conditions (`mock_2lpt.py`).

**Verdict scope (`partial`):** We solve the quantitative feasibility, degeneracy, IR/bulk-flow, $b_\psi$-prior, and multi-tracer analysis for tree-level RSD $B_\ell$ + 1-loop $P_\ell$ with exact 1-loop real-space $B$ and $N=128^3$ 2LPT checks. Full 1-loop RSD bispectrum Fisher modelling (~41–45+ parameters, including $B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$), explicit 2-loop bispectrum diagrams, connected non-Gaussian $P\times B$ and $B\times B$ covariances, and high-$z$ HOD/hydrodynamical $N$-body calibration of $b_\psi$ remain open.

### Main Quantitative Answers

1. **Can $\sigma(f_{\rm NL}^{\rm eq}) \le 46$ (Planck 2018 benchmark) be reached with $|\Delta f_{\rm NL}^{\rm eq}|/\sigma < 1$?**
   - **DESI-Y5-like ($70.99\,h^{-3}\mathrm{Gpc}^3$, $z\in[0.1,2.1]$):** **No** under calibrated 2-loop control. At safe scales $k_{\max}^B \le 0.15\,h\,\mathrm{Mpc}^{-1}$ ($|\Delta_{2L}|/\sigma = 0.66$ for `disp`, $0.45$ for `delta2`), $P_{0,2,4}+B_{0,2}$ gives $\sigma = \mathbf{97.6}$ (conservative; $P+B_0 = 105.1$), $87.9$ (SBP), $80.5$ (tight quadratic bias), and $64.8$ (tight all-bias $\sigma_b=0.05$). Reaching $\sigma \le 46$ requires $k_{\max}^B > 0.30\,h\,\mathrm{Mpc}^{-1}$ (at $0.30$, $B_{0,2}=46.5$ cons., $44.6$ SBP; $B_0=55.8$), where the PTChallenge-calibrated 2-loop bias on $P_{0,2,4}+B_0$ explodes to $+61.53\sigma$ (`disp`) or $+48.59\sigma$ (`delta2`).
   - **Euclid-like ($43.64\,h^{-3}\mathrm{Gpc}^3$, $z\in[0.9,1.8]$):** **No.** Even at $k_{\max}^B = 0.40\,h\,\mathrm{Mpc}^{-1}$, marginalized $P_{0,2,4}+B_{0,2}$ remains above $46$ under all marginalized bias presets: $\sigma = \mathbf{53.8}$ (conservative), $53.2$ (SBP), $51.0$ (tight quad), and $46.7$ (tight all-bias), and gives $96.4\text{--}132.4$ at $k_{\max}^B = 0.15\text{--}0.20$. At $k_{\max}^B=0.15$, our forecasts ($144.2$ $B_0$ / $132.4$ $B_{0,2}$ cons., $117.5$ SBP, $100.5$ tight quad) align closely with the Euclid Collaboration forecast $\sigma(f_{\rm NL}^{\rm equil}) = 108$ optimistic / $126$ pessimistic (`arXiv:2507.15819`).
   - **MegaMapper-like ($154.06\,h^{-3}\mathrm{Gpc}^3$, $2 < z < 5$, $f_{\rm sky}=0.34$, optimistic $\sigma_v=100\,\mathrm{km\,s}^{-1}$):** **Whether single-tracer MegaMapper beats $46$ at $k_{\max}^B=0.20\,h\,\mathrm{Mpc}^{-1}$ under conservative priors and $k_{\rm NL}(z)\propto D^{-1}$ depends directly on which published target sample and bias relation is adopted:**
     - **Primary baseline — Ferraro et al. (`arXiv:1903.09208`) Table 2 ("fiducial" sample, log-interpolated $\bar n$ and linearly interpolated $b_1$ at our 4 bin centers, $\sim 29.0\mathrm{M}$ galaxies; continuous $2<z<5$ integral $31.3\mathrm{M}$):** **Does not beat $46$** at $k_{\max}^P=0.25, k_{\max}^B=0.20$ ($\Delta k_B = 0.005$) for single-tracer $P+B$ under conservative, SBP, or tight-quadratic priors: $P_{0,2,4}+B_0$ gives $\sigma = \mathbf{58.5}$ (conservative, $\Delta_{2L}/\sigma = +0.87$; bin-width-invariant Baldauf+16 theory-error floor $\sigma_{\rm th\text{-}marg} = \mathbf{67.0}$ at $\ell_{\rm corr}=0.015\,h\,\mathrm{Mpc}^{-1}$, coherent rank-1 floor $\sigma_{\rm th\text{-}coh} = \mathbf{61.5}$), $\mathbf{51.8}$ (SBP, $+0.34\sigma$, `59.0 / 52.2`), and $\mathbf{49.6}$ (tight quad, $+0.25\sigma$, `53.9 / 50.1`). Adding $B_2$ gives $\sigma = \mathbf{54.6}$ (conservative; $54.3$ at $\Delta k_B=0.0025$, $54.3$ with volume-weighted $k_{\rm eff}$; $53.3$ using continuous bin-averaged $\bar n$), $\mathbf{50.2}$ (SBP), $\mathbf{47.9}$ (tight quad), and $\mathbf{41.7}$ (tight all-bias); $B_4$ leaves conservative $\sigma = 54.6$. Beating $46$ with the Ferraro+19 Table 2 sample requires tight all-bias priors (`41.7`), two-tracer splitting (`MM_z2.4`, $P_{0,2}+B_0$: **`42.1`**, **`30.3`**, and **`22.1`** at $k_{\max}^B = 0.15, 0.20, 0.30$ vs. `80.5 / 54.1 / 33.6` matched single-tracer, $1.91\times\text{–}1.52\times$, and `73.1 / 49.2 / 30.2` equal-bias `MT_same`, $1.74\times\text{–}1.37\times$ pure differential-bias gain), or higher $k_{\max}^B$ under optimistic $\Delta_{\rm lin}^2=1$ scaling (`26.2` at $0.40$ for $P+B_{0,2}$, $B_0 = 30.2$ with $+0.75\sigma$ 2-loop bias).
     - **Sailer et al. (`arXiv:2106.09713` Sec. 2.2: Ferraro+19 Table 2 $\bar n$ + Wilson & White `1904.13378` / Eq. 3 $b_{\rm LBG}(m=24.5, z)$, same $\sim 29.0\mathrm{M}$ galaxies):** Sits right on the Planck threshold at $k_{\max}^B=0.20$: higher high-$z$ bias ($b_1 = 3.31\text{–}6.99$ vs. Table 2's $3.10\text{–}4.90$) lowers $P+B_0$ to $\mathbf{47.2}$ ($+0.96\sigma$; theory-error floors **`53.6 / 49.5`**, still above $46$) and $P+B_{0,2}$ to $\mathbf{44.2}$ (continuous bin-averaged `43.5`; SBP `40.7`, tight quad `40.3`, tight all-bias `35.4`). Thus even at fixed Table 2 number density ($29.0\mathrm{M}$), the bias model alone shifts $\sigma(f_{\rm NL}^{\rm eq})$ by $\sim 24\%$.
     - **Ferraro et al. (`arXiv:1903.09208`) Table 1 ("idealised" $m_{\rm UV}=24.5$ sample, $\sim 88.3\mathrm{M}$ galaxies at bin centers; $93.6\mathrm{M}$ continuous over $2<z<5$):** **Clearly beats $46$** even under conservative priors and theory-error marginalization at $k_{\max}^B=0.20$: $P+B_0 = \mathbf{36.7}$ ($+0.56\sigma$; theory-error floors **`42.0 / 37.3`**) and $P+B_{0,2} = \mathbf{34.2}$ (continuous bin-averaged `33.8`; SBP `31.5`, tight quad `31.6`, tight all-bias `26.9`; `14.9` at $0.40$ under $\Delta_{\rm lin}^2=1$ scaling with $+0.53\sigma$ $B_0$ bias).
     - **Caveat on tree-level $B$ vs. 1-loop $B$:** After converging the 1-loop real-space $B$ quadrature to $0.15\%$ (at $\Delta k_B=0.010$), omitted real-space 1-loop terms stay $|\Delta|/\sigma \le 0.82$ (SBP) / $0.56$ (cons.) on Ferraro+19 Table 2 `MM_z2.4` through $k_{\max}^B=0.25$ (while `PTC_z061` hits $-1.00\sigma$ cons. / $-1.44\sigma$ SBP at $0.12$). However, real-space 1-loop omits 1-loop RSD terms and $B_{411}$; empirical PTChallenge 1-loop RSD fits (`arXiv:2507.22110` Table 2) already reject tree-level $B_0$ at $k_{\max}^B=0.08$, so high-precision $k_{\max}^B \ge 0.15\text{–}0.20$ analyses require a 1-loop RSD bispectrum model.

2. **Comparison with `arXiv:2307.04992` and `arXiv:2211.14899` — how assumptions differ, the `2211.14899` sample-count inconsistency, and what this analysis adds:**
   - **Bragança, Donath, Senatore & Zheng (`arXiv:2307.04992`, JCAP 11 (2025) 025):** Fixed-cosmology single-shape equilateral forecasts give optimistic MegaMapper `MMo` (Ferraro+19 Table 1 over $1.75<z<5.25$, $V=179.5\,h^{-3}\mathrm{Gpc}^3$, $\sim 131.4\mathrm{M}$ LBGs, 2 effective bins, fixed leading stochasticity, all multipoles): $\mathbf{17.7}$ ($P_{\rm 1L}+B_{\rm 1L}$ to $k_{\max}^{1L}=(0.36,0.76)$) and $\mathbf{23.4}$ ($P_{\rm 1L}+B_{\rm Tree}$ to $(0.14,0.28)$); pessimistic `MMp` (Ferraro+19 Table 2 over $1.75<z<5.25$): $\mathbf{32.9}$ (1-loop) / $\mathbf{40.8}$ (tree-$B$); DESI ELG only ($17.0\mathrm{M}$, $51.5\,h^{-3}\mathrm{Gpc}^3$): $\mathbf{114}$ (1-loop) / $\mathbf{142}$ (tree-$B$). Switching our code step-by-step from our Ferraro+19 Table 2 4-bin baseline ($54.6$) via Table 1 4-bin ($88.3\mathrm{M}$, `34.2`), 2-bin `MMo` ($131.4\mathrm{M}$, `31.3`), `MMo` tree-$B$ cuts (`28.4`), and fixed leading stochasticity + `2307`-like priors gives **`26.2`** (within $12\%$ of `23.4`), while `MMp` 2-bin gives `56.0` (vs. `40.8`, inside `2307.04992`'s stated $30\text{–}40\%$ Fisher accuracy). Conversely, our DESI-Y5 (`97.6`) is tighter than `2307.04992`'s DESI (`142`/`114`) because we combine 6 tracers ($71.0\,h^{-3}\mathrm{Gpc}^3$, $k_{\max}^B=0.15$) rather than 2 ELG-only bins ($51.5\,h^{-3}\mathrm{Gpc}^3$, $k_{\max}^{\rm Tree}=(0.08,0.09)$).
   - **Cabass et al. (`arXiv:2211.14899`, Phys. Lett. B 841 (2023) 137912):** Reports $\mathbf{23}$ (case A: free cosmology), $\mathbf{22}$ (case B: fixed cosmology), and $\mathbf{17}$ (case C: fixed quadratic bias) from 1-loop $P_{0,2,4}+Q_0$ + tree-$B_0$ with 14 nuisance parameters/bin, simultaneous $\{f_{\rm NL}^{\rm eq}, f_{\rm NL}^{\rm orth}\}$ fitting (Eq. 2), and redshift-growing FoG scale cuts ($k_{\max}^B \approx 0.20$ at $z=3$). **Crucial sample-count inconsistency in `arXiv:2211.14899`:** Section "Set-Up" (p. 2) states *"$\approx 40$ million galaxies in a redshift range $2 < z < 5$"* while in the same sentence specifying *"number density and redshift defined by Tab. 1 of [26] [`arXiv:1903.09208`]"*. Over $2 < z < 5$ ($f_{\rm sky}=0.34$), Table 1 of `1903.09208` actually yields **$88.3\mathrm{M}$ galaxies** at our 4 bin centers (**$93.6\mathrm{M}$** continuously integrated — NOT $40\mathrm{M}$ and NOT `2307.04992`'s $131.4\mathrm{M}$ over $1.75<z<5.25$), whereas Table 2 yields $29.0\text{--}31.3\mathrm{M}$; notably, `2211.14899` Fig. 4 places their `22` MCMC star right on the $N_g = 10^8$ ($100\mathrm{M}$) Fisher curve ($\approx 21$) rather than $N_g = 10^{7.5}$ ($\approx 32$; interpolating to $40\mathrm{M}$ gives $\approx 29$). Because the published text is ambiguous between $\sim 88\mathrm{M}$ (Table 1) and $\sim 40\mathrm{M}$, we decompose the gap to `23` (A) / `22` (B) / `17` (C) under **both** interpretations (Section 4.3):
     - *If `2211.14899` used Table 1 ($\sim 88.3\mathrm{M}$, $3.04\times$ our Table 2 baseline):* switching our $P+B_0$ code from Table 2 (`58.5` B / `61.5` A) to Table 1 (`36.7`), applying $z$-growing FoG cuts (`27.8`; uniform `0.45/0.25` gives `26.3`), and dropping the 4 omitted $B$ parameters (`14p/bin`) yields **`26.3` (B) / `22.8` (C) / `28.5` (A)** for single-shape $f_{\rm NL}^{\rm eq}$ — leaving a **$1.19\times$ (B) / $1.24\times$ (A)** residual (or **`32.7` B / `26.3` C / `34.3` A**, a **$1.49\times$** residual, when matching their simultaneous $\{f_{\rm NL}^{\rm eq}, f_{\rm NL}^{\rm orth}\}$ fit!).
     - *If `2211.14899` instead used $\sim 40\mathrm{M}$ galaxies (Table 1 $n(z)$ rescaled to $40\mathrm{M}$, `46.2` at `0.25/0.20`):* applying the same $z$-growing FoG cuts (`37.4`; uniform `0.45/0.25` gives `33.5`) and 14-parameter subset yields **`34.4` (B) / `29.5` (C) / `37.1` (A)** single-shape (or **`42.6` B / `33.3` C / `44.4` A** for joint $f_{\rm NL}^{\rm eq}+f_{\rm NL}^{\rm orth}$), leaving a substantial **$1.56\text{–}1.61\times$** (single-shape) or **$1.93\text{–}1.94\times$** (joint) unexplained gap relative to `22`/`23` (compared with `48.0` single / `58.9` joint on Table 2 `29.0M` and `32.0` single / `39.0` joint on Sailer+21 `29.0M`). The residual reflects `Q_0` (which `2211.14899` Footnote 1 notes contributes weakly to NLPNG), higher $k_{\max}^P(z)$ up to $0.60$, exact per-bin $k_{\max}^B(z)$ and `Class-PT` / covariance / prior differences (plus our omission of $P_{12}^{f_{\rm NL}^{\rm orth}}$ in $P$), and further suggests their actual MCMC run likely used the denser Table 1 number densities rather than $40\mathrm{M}$.
   - **What our analysis adds beyond both `2307.04992` and `2211.14899`:** (i) an explicit modelling-bias budget $\Delta f_{\rm NL}^{\rm eq}/\sigma$ (exact real-space 1-loop $B$ omission, PTChallenge-calibrated 2-loop bias & bin-width-invariant theory-error floor across all three published MegaMapper samples bracketing $k_{\rm NL}(z)\propto D^{-1}$ vs. $\Delta^2_{\rm lin}=1$, separated IR pair-damping vs. 1-loop $P$-compensation bias, non-perturbative FoG $\sigma_v=100$ vs. $250\,\mathrm{km/s}$, and independent $N=128^3$ 3D 2LPT RSD mocks); (ii) non-zero-$f_{\rm NL}^{\rm eq}$ equilateral bias $b_\psi$ prior analysis reconciling `2511.14677` Eq. (62) with `2512.04266`'s $\mathcal{N}(0,5^2)$ (both prior papers expand around $f_{\rm NL}=0$, blind to $\sigma(b_\psi)$); (iii) exact 2-tracer $P_{\alpha\beta}+B_{\alpha\beta\gamma}$ with `MT_same` decomposition isolating pure differential-bias sample-variance cancellation; and (iv) per-parameter greedy degeneracy ranking ($b_{\mathcal{G}_2}$ dominant), unified Euclid-like forecasts, and an $\mathcal{O}(1)$ feasibility phase diagram.

3. **IR-resummation / bulk-flow finding (separating $B$ factorization from $P$ loop compensation):**
   - Isolating `ir_mode=1` (`diag_factorized_B_only`, retaining `loop_comp=True` in $P$) from `ir_mode=4` (`no_loop_comp_P`, keeping exact pair-damped $B$ but omitting the 1-loop compensation term $(1+k^2\Sigma^2)e^{-k^2\Sigma^2}$ in $P_{\rm tree}$) shows that dropping pair-damping in $B$ alone produces a negligible bias ($-0.010\sigma$ at `PTC_z061`, $-0.001\sigma$ at `DESI_LRG2`, $+0.001\sigma$ at `MM_z2.4`), whereas **omitting 1-loop IR compensation in $P_{\rm tree}$ double-counts damping and causes a $+3.248\sigma$ ($+98.14$) bias on `PTC_z061`** ($+0.146\sigma$ `DESI_LRG2`, $-0.064\sigma$ `MM_z2.4`).

4. **New finding on $b_\psi$ normalization & prior mismatch (`2511.14677` vs. `2512.04266`):**
   - At $k_{\rm NL} = 0.45\,h\,\mathrm{Mpc}^{-1}$, our exact 3D $P_{hm,12}^{b_2}$ integral converges to ratio **$0.9916$** vs. `arXiv:2511.14677` Eq. (66) at $k=0.0005\,h\,\mathrm{Mpc}^{-1}$ (untilted): the RG shift between the $\Lambda\to\infty$ EFT scheme and $\Lambda\to 0$ PBS is $12 b_2 k_{\rm NL}^2 \sigma_v^2(z) \approx 86.0\,b_2$ at $z=0$ ($11.8\,b_2$ at $z=2.4$). Consequently, the field-level halo fit of Sharma et al. (`arXiv:2511.14677` Eq. 62: $b_\psi = -221 + 478 b_1 - 152 b_1^2$) spans $b_\psi \in [+154, -1528]$ across $b_1 \in [1.5, 4.9]$ (Ferraro+19 Table 2) and reaches $-4160$ at $b_1 = 6.9$ (Table 1 / Sailer+21) — **30–800$\times$ wider** than the $\mathcal{N}(0,5^2)$ prior in `arXiv:2512.04266` Sec. 3.3.
   - Standard Fisher forecasts at $f_{\rm NL}^{\rm eq}=0$ are **blind** to $\sigma(b_\psi)$ because $\partial/\partial b_\psi \propto f_{\rm NL}^{\rm eq}=0$. At fiducial $f_{\rm NL}^{\rm eq} = 50$ with Eq. (62), relaxing $\sigma(b_\psi)$ from $5$ to $\infty$ degrades Ferraro+19 Table 2 MegaMapper by **$4.84\times$** ($11.42 \to 55.26$) and DESI-Y5 by **$1.75\times$** ($56.50 \to 99.04$), while erroneously fixing $b_\psi = 0$ biases `MM_z4.7` ($b_1=4.90$) by $\Delta f_{\rm NL}^{\rm eq} = -136.20$ ($-0.515\sigma$). These $b_\psi$ gains strictly assume Eq. (62) transfers to HOD/LBG galaxies, which remains unverified.

5. **Which degeneracies, priors, scale cuts, and observables govern $\sigma(f_{\rm NL}^{\rm eq}) \sim \mathcal{O}(1)$?**
   - **Dominant degeneracy direction** (greedy marginalization, $\Delta k_B=0.005$): **$b_{\mathcal{G}_2}$ alone** inflates $\sigma(f_{\rm NL}^{\rm eq})$ by **$2.73\times$** in `DESI_LRG2` ($37.1\to 101.4$) and **$3.73\times$** in Ferraro+19 Table 2 `MM_z2.4` ($7.5\to 28.1$), followed by $P_{\rm shot}, b_{\nabla^2\delta}, b_1, c_1, b_2, B_{\rm shot}, b_{\Gamma_3}$ (`DESI_LRG2`) and $b_{\Gamma_3}, a_0, b_{\nabla^2\delta}, b_1, A_{\rm shot}, c_1, b_2$ (`MM_z2.4`).
   - **Sharing bias across redshift bins** (`arXiv:2603.22415` baseline) lowers Table 2 MegaMapper $P+B_0$ from $58.47$ to **$36.15$** ($1.62\times$ gain) at fixed cosmology.
   - **Requirements for $\mathcal{O}(1)$:** Even for $V = 1000\,h^{-3}\mathrm{Gpc}^3$ at $z=4.0$ with $\bar n = 2\times 10^{-3}\,h^3\mathrm{Mpc}^{-3}$ ($\sim 2\times 10^9$ galaxies), marginalized single-tracer $P_{0,2,4}+B_{0,2}$ yields $\sigma = 9.26\text{--}10.85$ ($k_{\max}^B=0.20$), $2.80\text{--}3.25$ ($0.45$), and **$2.19\text{--}2.35$** ($0.60$), vs. fixed-bias CV **$0.43$** ($5.5\times$ gap). An idealized CV-limited box ($\bar n=1.0$) reaches $1.35\text{--}1.60$ (vs. CV $0.30$). Crossing below $\sigma = 1$ requires combining $V\sim 1000\,h^{-3}\mathrm{Gpc}^3$ at $z\approx 4$, $k_{\max} \gtrsim 0.45\text{–}0.60\,h\,\mathrm{Mpc}^{-1}$, multi-tracer cancellation, and/or field-level/trispectrum information with tight simulation-based priors on $b_{\mathcal{G}_2}, b_2, b_{\Gamma_3}, b_\psi$.

---

## 2. Literature Triage & Search Log

All cited papers were opened and read directly via arXiv HTML/PDF/source (no unread citations).

| arXiv ID | Authors & Date | Locator Read | Role / Settled vs. Open |
|---|---|---|---|
| `1903.09208` | Ferraro et al. (Mar 2019, Astro2020 White Paper) | LaTeX source: Tables 1, 2 & 3 | Defines the published `idealised` ($m_{\rm UV}=24.5$, Tab. 1) and `fiducial` (Tab. 2) $14{,}000\,\mathrm{deg}^2$ ($f_{\rm sky}=0.34$) MegaMapper samples; simplified $P+B$ forecast gives $\sigma(f_{\rm NL}^{\rm eq}) = 43$ (fid.) / $23$ (ideal.). |
| `2106.09713` | Sailer, Castorina, Ferraro & White (Jun 2021, JCAP 12 (2021) 049) | HTML: Sec. 2.2, Eq. (3), Table 1, Fig. 4 | Defines fiducial MegaMapper using Table 2 of `1903.09208` for $\bar n(z)$ and the Wilson & White (`1904.13378`) formula $b(m,z) = A(m)(1+z) + B(m)(1+z)^2$ at $m=24.5$ for $b_1(z)$. |
| `2209.08265` | Chang et al. (Sep 2022, Snowmass CF5) | Abstract | Poses the Stage-V LSS PNG program targeting $\sigma(f_{\rm NL}^{\rm eq}) \ll 46$. |
| `2211.14899` | Cabass, Ivanov, Philcox, Simonović & Zaldarriaga (Nov 2022 / v2 Sep 2023, Phys. Lett. B 841, 137912) | PDF + HTML: Set-Up, Eqs. (1)–(2), Table 1, Figs. 1–4 | Forecasts MegaMapper ($2<z<5$, 4 bins, $\sigma_v=100\,\mathrm{km/s}$, 14 nuisance params/bin, 1L $P_{0,2,4}+Q_0$ + tree $B_0$, joint $\{f_{\rm NL}^{\rm eq},f_{\rm NL}^{\rm orth}\}$ MCMC around $f_{\rm NL}=0$): $\sigma(f_{\rm NL}^{\rm eq}) = 23$ (A), $22$ (B), $17$ (C). Text states $\approx 40\mathrm{M}$ galaxies while citing Tab. 1 of `1903.09208` (which gives $88.3\text{--}93.6\mathrm{M}$ over $2<z<5$); Fig. 4 places their `22` star on the $N_g=10^8$ curve. Omits $b_{\nabla^2\delta}, A_{\rm shot}, a_1, a_6$, $B_{\ell>0}$, multi-tracer, $b_\psi$ at $f_{\rm NL}\neq 0$, and modelling-bias validation. |
| `2307.04992` | Bragança, Donath, Senatore & Zheng (Jul 2023 / v2 Sep 2025, JCAP 11 (2025) 025) | HTML: Sec. 2–5, Tables 2–4 & 6–8, Figs. 7, 10, 11, App. A–B | 1-loop EFTofLSS $P+B$ Fisher forecasts (41 EFT params/bin, all multipoles, 2 effective bins/survey, fixed cosmology, single-shape $f_{\rm NL}$, fixed leading stochasticity, diagonal analytic cov accurate to $\sim 30\text{–}40\%$): optimistic MegaMapper (`MMo`, Tab. 1 of `1903.09208` over $1.75<z<5.25$, $\sim 131.4\mathrm{M}$ LBGs) gives $\sigma(f_{\rm NL}^{\rm eq}) = 17.7$ ($P_{\rm 1L}+B_{\rm 1L}$; $23.4$ with $B_{\rm Tree}$; $16.0$ +p.p.; $12.6$ +p.p.+g.p.); pessimistic `MMp` (Tab. 2 of `1903.09208` over $1.75<z<5.25$) gives $32.9$ ($40.8$ $B_{\rm Tree}$); DESI ELG ($17.0\mathrm{M}$) gives $114$ ($142$ $B_{\rm Tree}$). Does not include a $\Delta f_{\rm NL}^{\rm eq}/\sigma$ modelling-bias budget, non-zero-$f_{\rm NL}$ $b_\psi$ analysis, multi-tracer $P+B$, Euclid, or $\mathcal{O}(1)$ roadmap. |
| `2507.15819` | Euclid Collaboration: Finelli et al. (Jul 2025) | Abs + HTML PNG table & text (`GCsp` $k_{\max}=0.15$) | Euclid spectroscopic $P+B$ Fisher forecast (Planck priors, universal HMF, $k_{\max}=0.15\,h\,\mathrm{Mpc}^{-1}$): $\sigma(f_{\rm NL}^{\rm local})=2.2$, $\sigma(f_{\rm NL}^{\rm equil})=108$ (opt.; $126$ pess.), $\sigma(f_{\rm NL}^{\rm ortho-CMB})=33$ ($38$ pess.). |
| `2507.22110` | Bakx, Ivanov, Philcox & Vlah (Jul 2025 / v6 Dec 14, 2026) | HTML: Sec. 3.4.2 Eqs. (69)–(73), Sec. 3.5 Eq. (84), Sec. 4.3 Eq. (94), Sec. 5.1, Sec. 5.3 Table 2 | Full 45-param 1-loop RSD $B_\ell$ + COBRA on PTChallenge ($z=0.61$, $V=566\,h^{-3}\mathrm{Gpc}^3$). Table 2: tree $B_0$ gives $f_{\rm NL}^{\rm eq} = 212\pm 100$ ($k_{\max}=0.06$), $316^{+62}_{-73}$ ($0.08$); 1L $B_0$ gives $134^{+78}_{-77}$ ($0.13$), $113^{+60}_{-58}$ ($0.15$), $427\pm 48$ ($0.17$), $231^{+41}_{-42}$ ($0.20$). |
| `2511.14677` | Sharma, Sullivan, Akitsu & Ivanov (Nov 2025) | HTML: Sec. II.1–II.4, Sec. IV.2–IV.4 Eqs. (50)–(73), Sec. V, App. A | First field-level EFT measurement of equilateral $b_\psi$ on Quijote-PNG halos: Eq. (62) $b_\psi = -221 + 478 b_1 - 152 b_1^2$. Proves RG Eq. (70) vs. PBS Eq. (71). |
| `2512.04266` | Chudaykin, Ivanov & Philcox (Dec 2025) | HTML: Sec. 2–4, Eqs. (4)–(26), Table 1 | DESI DR1 1-loop $P+B_{0,2}$: $f_{\rm NL}^{\rm eq} = 719\pm 390$ (standalone); DESI-hz + BOSS + SBP: $200\pm 230$. Uses $b_\psi\sim\mathcal{N}(0,5^2)$ at $k_{\rm NL}=0.45\,h\,\mathrm{Mpc}^{-1}$. |
| `2603.22415` | Chen, Green & Lee (Mar/Apr 2026) | HTML: Sec. 5.1–5.2, Sec. 6, Tables 1–4, Fig. 5–8 captions | Field-level Cramér–Rao bound; greedy marginalization shows equilateral $\sigma$ varies 1–2 orders of magnitude with bias priors and shared vs. per-bin redshift evolution. |
| `2606.23936` | Forero-Sánchez et al. (Jun 2026 / v3 Dec 4, 2026) | Abstract | DESI DR1 LRG bispectrum full-shape + DR2 BAO ($\Lambda$CDM, $w_0w_a$CDM, $\sum m_\nu$, $\mu_0$; no $f_{\rm NL}^{\rm eq}$ constraint). |
| `2612.37701` | Ivanov & Philcox (Dec 22, 2026) | Abstract + HTML PNG grep | Gaussian-IC 2-loop $P$, 1-loop $B$, 1-loop $T$ EFT renormalization (does not analyze $f_{\rm NL}^{\rm eq}$). |
| `2201.07238` / `2206.08327` / `2206.01619` / `2206.04227` | Cabass+22, D'Amico+22, Coulton+22, Philcox 22 | Abstracts | BOSS NLPNG bounds, Quijote-PNG suite, BOSS parity-odd 4PCF context. |

**Triage verdict:** The problem is **not** `already_solved` and is fully feasible. None of the opened papers — including `2307.04992` and `2211.14899` — jointly delivers (a) a self-consistent RSD+AP+IR-resummed $P+B_\ell$+multi-tracer pipeline incorporating `2511.14677`'s $b_\psi$ relation and `2507.22110`'s bispectrum counterterm/stochastic parameters across published Stage-IV and Stage-V samples, (b) an explicit modelling-bias budget $\Delta f_{\rm NL}^{\rm eq}/\sigma$ covering converged 1-loop omission, PTChallenge-calibrated 2-loop residuals with bin-width-invariant theory error, separated IR/bulk-flow vs. $P$-loop-compensation errors, FoG, $b_\psi$ misspecification, and independent $N=128^3$ 3D 2LPT mocks, and (c) the combined feasibility phase diagram for $\sigma \le 46$ and roadmap to $\mathcal{O}(1)$.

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

- **1-loop $P_{gg}(k,\mu)$:** $Z_1^2 P_{\rm IR}^{\rm 1L}(k,\mu) + P_{22} + P_{13} + P_{12}^{f_{\rm NL}} + 2 Z_1 b_\psi f_{\rm NL}^{\rm eq}(k/k_{\rm NL})^2\mathcal{M}^{-1} P_{\rm IR} + P_{\rm ctr}(b_{\nabla^2\delta}, e_1, c_1, c_2, c_4, \tilde c) + P_{\rm stoch}(P_{\rm shot}, a_0, a_2)$. Loop integrals (`P22`, `P12`) align the polar axis with $\hat{\mathbf{k}}$ and use a smooth $C^\infty$ symmetric partition-of-unity $w = 2 q^8 / (p^8 + q^8)$ under $\mathbf{p}\leftrightarrow\mathbf{k}-\mathbf{p}$.
- **Tree-level $B_{ggg}(\mathbf{k}_1,\mathbf{k}_2,\mathbf{k}_3)$:** $B_{211} + B_{111}^{\rm eq} + B_{112}^{b_\psi} + B_{\rm ctr}(b_{\nabla^2\delta}, e_1, c_1, c_2, c_4) + B_{\rm mix}^{\rm tree}(P_{\rm shot}, B_{\rm shot}) + B_{\rm stoch}(A_{\rm shot}, a_1, a_6)$ matching `2507.22110` Eqs. (70) and (72). Outer triangle loops are Numba-compiled and verified bit-for-bit identical ($<10^{-14}$ rel. diff.) to scalar evaluation.
- **IR resummation modes** (`2507.22110` Eq. 94 + Ivanov & Sibiryakov 2018): `ir_mode=0` (baseline: anisotropic pair-damped $B$, LO 1-loop compensation $(1+k^2\Sigma_{\rm tot}^2)e^{-k^2\Sigma_{\rm tot}^2}$ in $P_{\rm tree}$), `ir_mode=1` (`diag_factorized_B_only`, `loop_comp=True` in $P$), `ir_mode=2` (`angle_avg_Sigma`, `loop_comp=True` in $P$), `ir_mode=3` (`no_IR_resum`), `ir_mode=4` (`no_loop_comp_P`, exact pair-damped $B$ but `loop_comp=False` in $P$).
- **Exact 1-loop real-space bispectrum:** Numba-compiled 3D integration of $B_{222} + B_{321}^I + B_{321}^{II}$ using exact symmetrized $F_2, F_3, \Gamma_3$ and smooth $C^\infty$ pole-aligned partition-of-unity (`p_max=2.5, lp_n=48, ct_n=14, ph_n=10`, converging to $0.15\%$ vs. `p_max=3.5, (80,22,14)`).
- **Exact 18 nuisance parameters per bin:** $\{b_1, b_2, b_{\mathcal{G}_2}, b_{\Gamma_3}, b_\psi, b_{\nabla^2\delta}, e_1, c_1, c_2, c_4, \tilde c, P_{\rm shot}, B_{\rm shot}, A_{\rm shot}, a_0, a_2, a_1, a_6\}$, plus optional $\{f_{\rm NL}^{\rm orth}, h, \omega_c, \omega_b, \ln(10^{10}A_s), n_s\}$ with full anisotropic AP on $P_\ell$ and isotropic $\alpha_{\rm iso}=(\alpha_\parallel\alpha_\perp^2)^{1/3}$ rescaling on $B_\ell$. (Note: when $f_{\rm NL}^{\rm orth}$ is enabled, it enters $B_\ell$ only; $P_{12}^{f_{\rm NL}^{\rm orth}}$ in $P_\ell$ is omitted.)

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

### 3.3 Specified Spectroscopic Survey Designs (Published MegaMapper Tables)

All MegaMapper specifications in `cosmo.py` are computed programmatically by log-interpolating $\bar n(z)$ and linearly interpolating $b_1(z)$ (or applying Eq. 3 of `arXiv:2106.09713`) directly from published tables over $2 < z < 5$ ($f_{\rm sky} = 0.34$, $14{,}000\,\mathrm{deg}^2$, $V_{\rm tot} = 154.06\,h^{-3}\mathrm{Gpc}^3$, $\sigma_v = 100\,\mathrm{km\,s}^{-1}$):
- **Primary baseline (`MEGAMAPPER`, `Ferraro+19 Table 2` fiducial):** verbatim nodes $z=[2,3,4,5]$, $\bar n = [9.8, 1.2, 1.0, 0.4]\times 10^{-4}\,h^3\mathrm{Mpc}^{-3}$, $b_1 = [2.5, 4.0, 3.5, 5.5]$ from `arXiv:1903.09208` Table 2 ($\sim 29.00\mathrm{M}$ galaxies at our 4 bin centers; $31.33\mathrm{M}$ exact continuous integral over $2<z<5$). The non-monotonic dip $b_1(4.0)=3.5 < b_1(3.0)=4.0$ is verbatim in Table 2 (reflecting LSST $u$-band selection at $z=3$ vs. survey-speed-limited $g$-band dropouts at $z=4$, also adopted by `arXiv:2307.04992` `MMp`).
- **`MEGAMAPPER_SAILER21` (`arXiv:2106.09713` Sec. 2.2):** same Table 2 $\bar n(z)$ ($\sim 29.00\mathrm{M}$ galaxies) paired with Wilson & White (`1904.13378`) / `2106.09713` Eq. (3) $b_{\rm LBG}(m=24.5, z) = 0.60(1+z) + 0.11(1+z)^2$.
- **`MEGAMAPPER_IDEAL` (`Ferraro+19 Table 1` idealised $m_{\rm UV}=24.5$):** verbatim nodes $z=[2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]$, $\bar n = [25, 12, 6.0, 3.0, 1.5, 0.8, 0.4]\times 10^{-4}$, $b_1 = [2.5, 3.3, 4.1, 4.9, 5.8, 6.6, 7.4]$ ($\sim 88.25\mathrm{M}$ galaxies at bin centers; $93.55\mathrm{M}$ exact continuous integral over $2<z<5$).

| Survey | Bin | $z_{\rm eff}$ | $[z_{\min}, z_{\max}]$ | $V\,[h^{-3}\mathrm{Gpc}^3]$ | $\bar n\,[h^3\mathrm{Mpc}^{-3}]$ | $b_1$ | $b_2$ (Laz+16) | $\bar n b_1^2 P(0.1)$ | $\sigma_v\,[h^{-1}\mathrm{Mpc}]$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PTChallenge (`2507.22110`) | `PTC_z061` | 0.610 | [0.5, 0.7] | 566.00 | $3.00\times 10^{-4}$ | 2.00 | $-0.09$ | 3.74 | 3.42 ($300\,\mathrm{km/s}$) |
| DESI-Y5-like ($f_{\rm sky}=0.34$) | `BGS` | 0.295 | [0.1, 0.4] | 1.77 | $7.00\times 10^{-3}$ | 1.34 | $-0.77$ | 54.00 | 3.32 |
| | `LRG1` | 0.510 | [0.4, 0.6] | 3.36 | $5.00\times 10^{-4}$ | 2.00 | $-0.09$ | 6.88 | 3.98 |
| | `LRG2` | 0.710 | [0.6, 0.8] | 5.20 | $4.50\times 10^{-4}$ | 2.15 | $+0.18$ | 5.88 | 3.99 |
| | `LRG3` | 0.930 | [0.8, 1.1] | 10.76 | $2.50\times 10^{-4}$ | 2.30 | $+0.50$ | 3.05 | 3.94 |
| | `ELG` | 1.320 | [1.1, 1.6] | 23.27 | $6.00\times 10^{-4}$ | 1.50 | $-0.68$ | 2.24 | 2.70 |
| | `QSO` | 1.850 | [1.6, 2.1] | 26.63 | $4.00\times 10^{-5}$ | 2.80 | $+1.87$ | 0.35 | 3.03 |
| Euclid-like ($f_{\rm sky}=0.36$) | 4 H$\alpha$ bins | 1.00–1.65 | [0.9, 1.8] | 43.64 tot | $(6.80\text{–}1.20)\times 10^{-4}$ | 1.46–1.90 | $-0.71\text{ to }-0.24$ | 3.14–0.56 | 2.80–2.59 |
| **MegaMapper-Fiducial** | `MM_z2.4` | 2.400 | [2.0, 2.8] | 44.05 | $4.23\times 10^{-4}$ | 3.10 | $+2.93$ | 3.27 | 0.94 ($100\,\mathrm{km/s}$) |
| (`1903.09208` Tab. 2, | `MM_z3.2` | 3.200 | [2.8, 3.6] | 42.68 | $1.16\times 10^{-4}$ | 3.90 | $+6.66$ | 0.94 | 0.86 |
| $f_{\rm sky}=0.34$, $29.0\mathrm{M}$) | `MM_z4.0` | 4.000 | [3.6, 4.4] | 39.71 | $1.00\times 10^{-4}$ | 3.50 | $+4.63$ | 0.46 | 0.79 |
| | `MM_z4.7` | 4.700 | [4.4, 5.0] | 27.62 | $5.27\times 10^{-5}$ | 4.90 | $+13.16$ | 0.37 | 0.74 |
| **MegaMapper-Sailer+21** (`2106.09713`, $29.0\mathrm{M}$) | 4 bins | 2.4–4.7 | [2.0, 5.0] | 154.06 tot | Tab. 2 $\bar n$ | 3.31, 4.46, 5.75, 6.99 | $+3.79\text{ to }+33.60$ | 3.73, 1.22, 1.25, 0.75 | 0.94–0.74 |
| **MegaMapper-Idealised** (`1903.09208` Tab. 1, $88.3\mathrm{M}$) | 4 bins | 2.4–4.7 | [2.0, 5.0] | 154.06 tot | $(13.90, 4.55, 1.50, 0.61)\times 10^{-4}$ | 3.14, 4.42, 5.80, 6.92 | $+3.09\text{ to }+32.72$ | 11.02, 4.72, 1.90, 0.84 | 0.94–0.74 |

### 3.4 Exact Triangle-Bin Geometry, Covariance, and Bias Estimator (`fisher.py`)

Binning (`make_k_bins`) uses `ceil()` and clips `edges[-1] = k_max` so no top momentum shell is silently dropped. Each triangle bin $(B_1,B_2,B_3)$ ($k_1\ge k_2\ge k_3$) uses the exact 2D Gauss–Legendre shell-intersection volume $V_{123} = 4\pi^2 \int_{B_1} q_1\,dq_1 \int_{B_2} q_2\,dq_2 \max(0, b^2-a^2)$ ($a=\max(|q_1-q_2|,k_{3,\rm lo})$, $b=\min(q_1+q_2,k_{3,\rm hi})$). Our primary production convention (`center_closed`, `M0`) keeps center-closed triangles ($c_1 \le c_2 + c_3$) evaluated at bin centers at converged $\Delta k_B = 0.005\,h\,\mathrm{Mpc}^{-1}$; we cross-check against (`include_open=True, use_keff=True`, `M1`) retention of all $V_{123}>0$ boundary bins evaluated at volume-weighted centroids $(k_{1,\rm eff}, k_{2,\rm eff}, k_{3,\rm eff})$ (Section 4.2). Multipole covariances (`cov_B_blocks`) use the exact Wick stabilizer sum evaluated with smooth IR-resummed tree $P_{\rm tot}(k,\mu) = Z_1^2 P_{\rm IR}(k,\mu) + 1/\bar n$:
$$\mathrm{Cov}[\hat B_\ell, \hat B_{\ell'}] = \frac{(2\ell+1)(2\ell'+1)(2\pi)^6}{V V_{123}}\left\langle \mathcal{L}_\ell(\mu_1)\sum_{\pi\in\mathrm{Stab}(B_1,B_2,B_3)}\mathcal{L}_{\ell'}(\mu_{\pi(1)})\,P_{\rm tot}(k_1,\mu_1)P_{\rm tot}(k_2,\mu_2)P_{\rm tot}(k_3,\mu_3)\right\rangle_{\mu_1,\phi}.$$
Parameter marginalization uses diagonal-preconditioned eigendecomposition pseudoinversion with safe masked reciprocals (zero runtime warnings). Modelling bias uses the Knox et al. (1998) Fisher bias $\Delta\theta = F_{\rm tot}^{-1}(J_P^T C_P^{-1}\Delta P + J_B^T C_B^{-1}\Delta B)$, independently checked against direct nonlinear BFGS $\chi^2$ minimization.

---

## 4. Verification, Limiting Cases, and Convergence Tables

### 4.1 Exact Verification & Limiting Cases (`data/verification_summary.json`)

| Test | Measured Result | Reference / Expectation | Status |
|---|---|---|---|
| Real-space $P_{13}$ vs. Makino+1992 ($k=0.02\text{–}0.20$) | $0.051\%\text{–}0.068\%$ rel. error | Exact 1D analytic integral | Pass |
| $P_{13}^{b_{\mathcal{G}_2}} / P_{13}^{b_{\Gamma_3}}$ ($k=0.02\text{–}0.20$) | $2.5000$ at every $k$ | Exact $5/2$ identity | Pass |
| RSD IR cancellation ($z=0.61, k=0.20,\mu=1.0,b_1=1$) | $P_{22}=+8383.7$, $P_{13}=-7460.3$, sum $=+923.4$ | $9.1\times$ cancellation | Pass |
| $P_{hm,12}^{b_2}(k)$ UV limit (`2511.14677` Eq. 66, untilted) | $k=0.0005$: $0.9916$; $0.001$: $0.9833$; $0.003$: $0.9512$; $0.01$: $0.8511$; $0.02$: $0.7361$; $0.05$: $0.5180$ | $\to 1.000$ as $k/p\to 0$ | Pass |
| Real-space limit ($f=0$) on Tab. 2 `MM_z2.4` ($\Delta k_B=0.005$) | $\max\lvert B_2\rvert=2.526\times 10^{-6}$, $\max\lvert B_4\rvert=6.407\times 10^{-7}$ | $0$ (rel. $\sim 10^{-15}$ vs. $B_0\sim 10^9$) | Pass |
| Unmarginalized CV real-space $B_{111}$ (binned vs. 200k MC continuous) | $30.605$ vs. $30.566$ (ratio $=1.0013$) | $1.000$ | Pass |
| Linear Kaiser $P$-only limit | $\sigma = \infty$ ($F_{00}=0$ identically) | Zero information | Pass |
| Tab. 2 `MM_z2.4` flat vs. conservative (`P`-only vs. `P+B_{0,2,4}`, $\Delta k_B=0.005$) | `P`-only: $2231.02$ (flat) / $1120.92$ (cons.); `PB024`: $155.89$ (flat) / $126.26$ (cons.) | Dramatic degeneracy relief by $B$ | Pass |
| $f_{\rm NL}^{\rm eq}$–$f_{\rm NL}^{\rm orth}$ joint fit (Tab. 2 `MM_z2.4`, $k_{\max}^B=0.15$, $\Delta k_B=0.005$) | $\sigma_{\rm eq}: 100.21\to 132.26$, $\sigma_{\rm orth}=37.08$, $\rho=-0.6526$ | Expected anti-correlation | Pass |
| 3D FFT discrete triangle count $N_T$ vs. $(V^2/(2\pi)^6)V_{123}$ | median $0.9977$ (12 realizations, 43 tris) | $1.00$ | Pass |
| 3D FFT Gaussian $\mathrm{Var}[\hat B_0]$ (12 realizations, 43 tris) | median ratio $0.9523$, geom. mean $0.8953$ | $1.00 \pm 0.08$ | Pass |
| 3D 2LPT RSD $B_0$ vs. analytic tree (`z=2.4`, $N=128^3$, $k_{\rm Nyq}=0.268$) | med. $B_0/B_{\rm tree} = 1.033, 1.055, 1.068, 1.104$ ($k_{\max}=0.10\text{–}0.16$) | $\to 1.00$ at low $k$; loop growth at $k\ge 0.12$ | Pass |
| Nonlinear BFGS GLS vs. linearized Fisher bias (Tab. 2 `MM_z2.4`, 10-param, 1L residual, $\Delta k_B=0.010$) | $\Delta f_{\rm NL}^{\rm eq} = -26.27$ (NL) vs. $-25.09$ (lin.), diff **$4.50\%$** ($\chi^2: 6386.48\to 3.21$) | Consistent within $\sim 5\%$ | Pass |

*(Note: in the BFGS GLS test, `scipy.optimize.minimize` returned `success=False` due to strict `gtol=1e-3` on a stiff Hessian after reducing $\chi^2$ from $6386.48$ to $3.21$; the shift agrees with the exact linear solve to $4.50\%$.)*

### 4.2 Convergence Tables (+ All-Redshift-Bin Triangle-Binning Study) (`data/convergence_tables.json`)

**1-loop $P$ quadrature (Tab. 2 `MM_z2.4`, $k=0.15, \mu=0.5$, smooth $C^\infty$ symmetric partition-of-unity):**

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
| Tab. 2 `MM_z2.4` | 1.5 | (28, 8, 8) | $7.1452\times 10^6$ | $1.3227\times 10^7$ | $-2.3617\times 10^6$ | $1.8011\times 10^7$ |
| Tab. 2 `MM_z2.4` | 2.5 | (36, 10, 8) | $6.9390\times 10^6$ | $1.3101\times 10^7$ | $-2.3613\times 10^6$ | $1.7679\times 10^7$ |
| Tab. 2 `MM_z2.4` *(prod.)* | 2.5 | (48, 14, 10) | $7.0688\times 10^6$ | $1.3178\times 10^7$ | $-2.3610\times 10^6$ | **$1.7886\times 10^7$** |
| Tab. 2 `MM_z2.4` | 2.5 | (64, 18, 12) | $7.0751\times 10^6$ | $1.3167\times 10^7$ | $-2.3601\times 10^6$ | $1.7882\times 10^7$ |
| Tab. 2 `MM_z2.4` *(+1 step)* | 3.5 | (80, 22, 14) | $7.0730\times 10^6$ | $1.3193\times 10^7$ | $-2.3617\times 10^6$ | **$1.7905\times 10^7$** |

**Bispectrum angular quadrature (Tab. 2 `MM_z2.4`, $P_{0,2,4}+B_{0,2,4}$, $k_{\max}^B=0.15$) and $P$ binning:**

| $(n_{\mu,B}, n_{\phi,B})$ | (6, 4) | (8, 6) *(prod.)* | (12, 8) | (18, 12) | (24, 16) *(+1 step)* | | $(\Delta k_P, n_{\mu,P})$ | (0.02, 8) | (0.01, 12) *(prod.)* | (0.005, 16) | (0.0025, 24) |
|---|---|---|---|---|---|---|---:|---:|---:|---:|---:|
| $\sigma(f_{\rm NL}^{\rm eq})$ | 101.814 | 101.668 | 101.665 | 101.665 | 101.665 | | $\sigma(f_{\rm NL}^{\rm eq})$ | 101.522 | 101.620 | 101.613 | 101.612 |

**All-redshift-bin triangle-binning convergence at production scale cuts (conservative priors, $P_{0,2,4}+B_{0,2}$ and $B_0$):**

Coarse bin widths ($\Delta k_B = 0.015$ or $0.02\,h\,\mathrm{Mpc}^{-1}$) bias center-evaluated `M0` (`center_closed`) forecasts systematically low by $2\text{–}13\%$ across every survey and redshift bin because (i) center evaluation shifts folded/equilateral weights relative to volume-weighted centroids $(k_{1,\rm eff}, k_{2,\rm eff}, k_{3,\rm eff})$, and (ii) dropping open-center boundary bins ($c_1 > c_2+c_3$ when $V_{123}>0$) loses a commensurability-dependent folded-triangle volume fraction ($0.75\%$ at $0.010$, $1.28\%$ at $0.0075$, $0.38\%$ at $0.005$, $0.19\%$ at $0.0025$ for $k_{\max}^B=0.20$). Cross-checking with `M1` (`all_bins_keff`: retaining all $V_{123}>0$ bins at volume-weighted centroids) conserves $100.000\%$ of phase-space volume and converges **strictly monotonically** across every redshift bin, agreeing with default `M0` at $\Delta k_B=0.005$ to $\le 0.49\%$ in every individual bin (and with `M0` at $0.0025$ to $\le 0.62\%$):

| Survey & $k_{\max}^B$ | Mode | $\Delta k_B$ | $N_{\rm tri}$ | $V/V_{\rm ex}$ | Comb. $B_0$ | Comb. $B_{0,2}$ | Per-redshift-bin $\sigma(f_{\rm NL}^{\rm eq})$ ($P_{0,2,4}+B_{0,2}$) |
|---|---|---:|---:|---:|---:|---:|---|
| **MegaMapper** | `M0` | 0.0200 | 150 | 0.99792 | 55.54 | 49.98 | `z2.4`: 62.47, `z3.2`: 103.34, `z4.0`: 173.15, `z4.7`: 241.69 |
| (Tab. 2 fid., | `M0` | 0.0150 | 294 | 0.99645 | 57.89 | 53.29 | `z2.4`: 66.53, `z3.2`: 110.23, `z4.0`: 185.82, `z4.7`: 258.67 |
| $k_{\max}^B=0.20$) | `M0` | 0.0100 | 805 | 0.99247 | 58.91 | 55.29 | `z2.4`: 69.15, `z3.2`: 114.12, `z4.0`: 191.93, `z4.7`: 266.79 |
| | `M0` | 0.0075 | 1910 | 0.98721 | 59.26 | 56.11 | `z2.4`: 70.26, `z3.2`: 115.66, `z4.0`: 194.04, `z4.7`: 269.67 |
| | **`M0` (prod.)** | **0.0050** | **5833** | **0.99618** | **58.47** | **54.58** | **`z2.4`: 68.19, `z3.2`: 112.76, `z4.0`: 190.10, `z4.7`: 264.50** |
| | `M0` (+1 step) | 0.0025 | 44330 | 0.99807 | 58.30 | 54.27 | `z2.4`: 67.77, `z3.2`: 112.17, `z4.0`: 189.30, `z4.7`: 263.47 |
| | `M1` ($k_{\rm eff}$) | 0.0150 | 330 | 1.00000 | 58.57 | 55.46 | `z2.4`: 69.52, `z3.2`: 114.22, `z4.0`: 191.10, `z4.7`: 265.68 |
| | `M1` ($k_{\rm eff}$) | 0.0050 | 6157 | 1.00000 | 58.31 | 54.33 | `z2.4`: 67.86, `z3.2`: 112.26, `z4.0`: 189.37, `z4.7`: 263.49 |
| | `M1` ($k_{\rm eff}$) | 0.0025 | 45626 | 1.00000 | 58.19 | 54.06 | `z2.4`: 67.48, `z3.2`: 111.75, `z4.0`: 188.73, `z4.7`: 262.70 |
| **DESI-Y5** | `M0` | 0.0200 | 62 | 0.99808 | 94.74 | 84.88 | `BGS`: 345.89, `LRG1`: 279.92, `LRG2`: 227.76, `LRG3`: 178.14, `ELG`: 133.16, `QSO`: 308.83 |
| ($k_{\max}^B=0.15$) | `M0` | 0.0150 | 150 | 0.99484 | 102.49 | 94.56 | `BGS`: 373.48, `LRG1`: 312.57, `LRG2`: 254.56, `LRG3`: 199.73, `ELG`: 147.84, `QSO`: 349.49 |
| | `M0` | 0.0100 | 357 | 0.99028 | 106.56 | 99.24 | `BGS`: 385.35, `LRG1`: 329.90, `LRG2`: 268.66, `LRG3`: 210.52, `ELG`: 154.77, `QSO`: 366.64 |
| | **`M0` (prod.)** | **0.0050** | **2513** | **0.99503** | **105.06** | **97.62** | **`BGS`: 382.45, `LRG1`: 323.25, `LRG2`: 263.22, `LRG3`: 206.49, `ELG`: 152.49, `QSO`: 362.01** |
| | `M1` ($k_{\rm eff}$) | 0.0050 | 2682 | 1.00000 | 104.77 | 97.28 | `BGS`: 381.73, `LRG1`: 322.03, `LRG2`: 262.21, `LRG3`: 205.67, `ELG`: 151.97, `QSO`: 360.89 |
| **Euclid** | `M0` | 0.0200 | 62 | 0.99808 | 129.52 | 115.51 | `z1.0`: 202.43, `z1.2`: 213.59, `z1.4`: 245.61, `z1.65`: 288.03 |
| ($k_{\max}^B=0.15$) | `M0` | 0.0150 | 150 | 0.99484 | 140.56 | 128.34 | `z1.0`: 223.67, `z1.2`: 236.81, `z1.4`: 273.63, `z1.65`: 323.83 |
| | **`M0` (prod.)** | **0.0050** | **2513** | **0.99503** | **144.21** | **132.38** | **`z1.0`: 230.84, `z1.2`: 244.13, `z1.4`: 281.94, `z1.65`: 334.41** |
| | `M1` ($k_{\rm eff}$) | 0.0050 | 2682 | 1.00000 | 143.83 | 131.95 | `z1.0`: 230.08, `z1.2`: 243.32, `z1.4`: 281.05, `z1.65`: 333.45 |
| **Euclid** ($0.40$) | `M0` (prod.) / `M1` | 0.0050 | 44863 | 0.99804 | **63.76** / 63.69 | **53.77** / 53.57 | `z1.0`: 89.13, `z1.2`: 97.96, `z1.4`: 117.78, `z1.65`: 151.17 |
| **MegaMapper** ($0.40$) | `M0` (prod.) / `M1` | 0.0050 | 44863 | 0.99804 | **30.25** / 30.21 | **26.18** / 26.09 | `z2.4`: 30.68, `z3.2`: 59.71, `z4.0`: 112.69, `z4.7`: 162.39 |
| **PTChallenge** | `M0` (0.08) | 0.020 / 0.010 / **0.005** | 17 / 62 / **399** | 0.99183 | 61.55 / 74.10 / **72.73** | 58.00 / 65.90 / **65.60** | `M1` ($0.005$): $B_0=73.01$, $B_{0,2}=65.72$ |
| | `M0` (0.15) | 0.020 / 0.010 / **0.005** | 62 / 357 / **2513** | 0.99503 | 33.80 / 35.14 / **34.99** | 26.48 / 30.67 / **30.19** | `M1` ($0.005$): $B_0=34.95$, $B_{0,2}=30.11$ |

*Additional convergence checks (`convergence_tables.json`):* Multi-tracer Tab. 2 `MM_z2.4` gives `29.95` ($0.015$), `30.45` ($0.010$), `30.84` ($0.0075$), **`30.30`** ($0.005$) at $k_{\max}^B=0.20$, and `21.89` ($0.015$), **`22.07`** ($0.010$), `22.19` ($0.0075$) at $0.30$ ($0.57\%$ diff.); $\mathcal{O}(1)$ `StageV_V1000_z4.0` gives `3.45` ($0.025$), `3.20` ($0.015$), **`3.25`** ($0.010$), `3.29` ($0.0075$) at $0.45$, and `2.46` ($0.025$), `2.33` ($0.015$), **`2.35`** ($0.010$), `2.37` ($0.0075$) at $0.60$. See `figs/fig5_convergence_and_waterfall.png` (left panel).

![Triangle-binning convergence and literature assumption waterfall](figs/fig5_convergence_and_waterfall.png)

### 4.3 Published MegaMapper Sample Bracket & Literature Comparison (`arXiv:1903.09208`, `arXiv:2106.09713`, `arXiv:2307.04992`, `arXiv:2211.14899`, `arXiv:2507.22110`, `arXiv:2507.15819`)

**Side-by-side sensitivity across all published MegaMapper specifications ($k_{\max}^P=0.25, k_{\max}^B=0.20, \Delta k_B=0.005$, 4 bins, $V=154.06\,h^{-3}\mathrm{Gpc}^3$, 18 nuisance params/bin, `forecasts_summary.json["megamapper_published_samples"]`):**

| Published MegaMapper Specification | $N_g$ | $B_0$ cons. | $B_{0,2}$ cons. | $B_0 / B_{0,2}$ SBP | $B_0 / B_{0,2}$ tight quad | $B_{0,2}$ tight all | $B_{0,2}$ CV |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Ferraro+19 Tab. 2 fiducial** (primary, bin-center) | 29.00M | **58.47** | **54.58** | 51.77 / 50.20 | 49.65 / 47.85 | 41.70 | 6.02 |
| Ferraro+19 Tab. 2 (exact continuous bin-avg $\bar n$) | 31.33M | 57.18 | 53.28 | 50.46 / 48.91 | 48.85 / 46.99 | 40.88 | 5.84 |
| **Sailer+21** (`2106.09713`: Tab. 2 $\bar n$ + Eq. 3 $b_1$) | 29.00M | **47.19** | **44.16** | 42.49 / 40.74 | 41.84 / 40.26 | 35.37 | 4.13 |
| Sailer+21 (exact continuous bin-avg Tab. 2 $\bar n$) | 31.33M | 46.59 | 43.54 | 41.82 / 40.11 | 41.39 / 39.76 | 34.88 | 4.08 |
| Ferraro+19 Tab. 1 $n(z)$ rescaled to $40\mathrm{M}$ (`2211` text) | 40.00M | 46.17 | 43.00 | 41.41 / 39.75 | 41.43 / 39.63 | 34.43 | 4.14 |
| **Ferraro+19 Tab. 1 idealised** (bin-center) | 88.25M | **36.73** | **34.22** | 32.84 / 31.45 | 33.16 / 31.56 | 26.94 | 3.19 |
| Ferraro+19 Tab. 1 idealised (continuous bin-avg $\bar n$) | 93.55M | 36.24 | 33.77 | 32.38 / 31.01 | 32.73 / 31.14 | 26.48 | 3.14 |

*(Note: bin-center vs. exact continuous bin-averaged $\bar n$ shifts $\sigma(f_{\rm NL}^{\rm eq})$ by only $1.3\text{–}2.4\%$ across all three published samples, whereas switching from Ferraro+19 Table 2 to Sailer+21 Eq. 3 $b_1$ at fixed $N_g=29.0\mathrm{M}$ shifts $B_{0,2}$ by $24\%$ [`54.58 -> 44.16`], and switching to Table 1 idealised [$88.3\mathrm{M}$] shifts it by $1.60\times$ [`54.58 -> 34.22`].)*

**Redshift-binning and zero-interpolation robustness (`forecasts_summary.json["extra_robustness"]["megamapper_zbin_robustness"]`, $k_{\max}^P=0.25, k_{\max}^B=0.20, \Delta k_B=0.005$, conservative priors):**

| Partitioning Scheme | Redshift Edges | $z_{\rm eval}$ | $N_g$ | $B_0$ cons. | $B_{0,2}$ cons. | Shift vs. default 4-bin |
|---|---|---|---:|---:|---:|---|
| `Tab2_our4` (default) | $[2.0, 2.8, 3.6, 4.4, 5.0]$ | $[2.4, 3.2, 4.0, 4.7]$ | 29.00M | **58.47** | **54.58** | baseline |
| `Tab2_eqdz4` (equal $\Delta z=0.75$) | $[2.0, 2.75, 3.5, 4.25, 5.0]$ | $[2.375, 3.125, 3.875, 4.625]$ | 28.96M | 58.34 | 54.50 | $-0.2\%$ / $-0.2\%$ |
| `Tab2_native_rows` (**zero interpolation**) | $[2.0, 2.5, 3.5, 4.5, 5.0]$ | $[2.0, 3.0, 4.0, 5.0]$ | 39.34M | **57.82** | **53.25** | $-1.1\%$ / $-2.4\%$ |
| `Sailer21_eqdz4` (equal $\Delta z=0.75$) | $[2.0, 2.75, 3.5, 4.25, 5.0]$ | $[2.375, 3.125, 3.875, 4.625]$ | 28.96M | 47.53 | 44.48 | $+0.7\%$ / $+0.7\%$ |
| `Tab1_eqdz4` (equal $\Delta z=0.75$) | $[2.0, 2.75, 3.5, 4.25, 5.0]$ | $[2.375, 3.125, 3.875, 4.625]$ | 88.92M | 36.67 | 34.20 | $-0.2\%$ / $-0.1\%$ |
| `Tab1_6bin` (6 $\Delta z=0.5$ bins) | $[2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]$ | $[2.25, \dots, 4.75]$ | 91.57M | 36.19 | 33.93 | $-1.5\%$ / $-0.8\%$ |

Even with **zero interpolation** — assigning the four verbatim rows of Ferraro+19 Table 2 at $z=[2,3,4,5]$ directly to bins $[2.0,2.5,3.5,4.5,5.0]$ — conservative Table 2 MegaMapper still gives $57.82$ ($B_0$) / $53.25$ ($B_{0,2}$, matching continuous bin-averaged `53.28` to $0.06\%$), confirming that the comparison against $46$ is robust to redshift-bin partitioning and interpolation.

1. **Bragança, Donath, Senatore & Zheng (`arXiv:2307.04992`, JCAP 11 (2025) 025) — 1-loop $P+B$ forecasts:**
   `2307.04992` performs fixed-cosmology, single-shape $f_{\rm NL}$ Fisher forecasts with 41 EFT parameters/bin, all multipoles, 2 effective redshift bins per survey, fixed leading stochasticity ($c_1^{\rm St}=c_1^{(222)}=1$), and a diagonal analytic covariance (self-calibrated to $\sim 30\text{–}40\%$ accuracy vs. full BOSS likelihood). Optimistic MegaMapper `MMo` (Ferraro+19 Table 1 over $1.75<z<5.25$, $\sim 131.4\mathrm{M}$ LBGs, $V=179.5\,h^{-3}\mathrm{Gpc}^3$, $k_{\max}^{\rm Tree}=(0.14,0.28)$, $k_{\max}^{1L}=(0.36,0.76)$) gives **`23.4`** ($B_{\rm Tree}$) / **`17.7`** ($B_{\rm 1L}$); pessimistic `MMp` (Ferraro+19 Table 2 over $1.75<z<5.25$, $k_{\max}^{\rm Tree}=(0.12,0.21)$, $k_{\max}^{1L}=(0.31,0.57)$) gives **`40.8`** ($B_{\rm Tree}$) / **`32.9`** ($B_{\rm 1L}$); DESI ELGs ($17.0\mathrm{M}$, $V=51.5\,h^{-3}\mathrm{Gpc}^3$, $k_{\max}^{\rm Tree}=(0.08,0.09)$) give **`142`** ($B_{\rm Tree}$) / **`114`** ($B_{\rm 1L}$).

   **Direct assumption ablation with our code ($\Delta k_B = 0.005$, $P_{0,2,4}+B_{0,2,4}$, `forecasts_summary.json["literature_2307_04992_comparison"]`):**

   | Scenario (2 effective bins matching `2307.04992` Tables 2, 3, 8) | Our code (cons. priors) | Our code (fixed $P_{\rm shot}, A_{\rm shot}$) | Our code (`2307`-like priors) | `2307.04992` $P_{\rm 1L}+B_{\rm Tree}$ | `2307.04992` $P_{\rm 1L}+B_{\rm 1L}$ |
   |---|---:|---:|---:|---:|---:|
   | `MMo` ($k_{\max}^P=(0.36,0.50), k_{\max}^B=(0.14,0.28)$) | 28.42 | **26.36** | **26.19** | **23.4** | **17.7** |
   | `MMp` ($k_{\max}^P=(0.31,0.50), k_{\max}^B=(0.12,0.21)$) | 58.44 | 56.40 | 56.01 | 40.8 | 32.9 |
   | `DESI ELG` ($k_{\max}^P=(0.18,0.23), k_{\max}^B=(0.08,0.09)$) | 183.22 | 180.77 | 182.78 | 142 | 114 |

   **Step-by-step waterfall to `2307.04992` (`assumption_waterfall["to_2307_04992"]`, `figs/fig5_convergence_and_waterfall.png` right panel):**
   - To `MMo` ($P_{0,2,4}+B_{0,2,4}$): our Ferraro+19 Table 2 4-bin baseline ($29.0\mathrm{M}$, `54.57`) $\xrightarrow{\text{Table 1 4-bin (88.3M), 0.25/0.20}}$ **`34.20`** ($1.60\times$) $\xrightarrow{\text{2-bin MMo (131.4M, }1.75<z<5.25\text{) at 0.25/0.20}}$ **`31.28`** ($1.09\times$) $\xrightarrow{k_{\max}^P=(0.36,0.50),\,k_{\max}^B=(0.14,0.28)}$ **`28.42`** ($1.10\times$) $\xrightarrow{\text{fixed }P_{\rm shot},A_{\rm shot}+\text{2307 priors}}$ **`26.19`** ($1.09\times$, within $12\%$ of `23.4` tree-$B$; vs. `17.7` 1-loop $B$).
   - To `MMp` (Table 2): our 4-bin baseline (`54.57`) $\xrightarrow{\text{2-bin MMp at 0.25/0.20}}$ `41.12` $\xrightarrow{\text{MMp tree cuts }k_{\max}^B=(0.12,0.21)}$ `58.44` (since Bin 1 is cut down to $0.12$) $\xrightarrow{\text{2307 priors}}$ `56.01` (vs. `40.8`, within `2307.04992`'s stated $30\text{–}40\%$ Fisher accuracy, reflecting their higher bin-2 $k_{\max}^P=0.57$, all-multipole angular integral, sub-bin $C^{-1}$ weighting, and BOSS-rescaled bias fiducials).

2. **Cabass et al. (`arXiv:2211.14899`, Table 1: A=23, B=22, C=17) — Resolving the Sample-Count Inconsistency:**
   At conservative $k_{\max}^P=0.25, k_{\max}^B=0.20$ ($\Delta k_B=0.005$, $P_{0,2,4}+B_0$) on our Ferraro+19 Table 2 baseline: A (free $\Lambda$CDM+AP) $= \mathbf{61.47}$, A+Planck $= \mathbf{59.52}$, B (fixed $\Lambda$CDM) $= \mathbf{58.47}$, C (tight quad) $= \mathbf{49.65}$; adding $B_2$ gives $\mathbf{54.58}$ (B), $\mathbf{50.20}$ (SBP), $\mathbf{54.58}$ (wide $b_\psi$), $\mathbf{56.49}$ (flat); adding $B_4$ gives $\mathbf{54.57}$; **sharing bias across $z$-bins** drops B to **$36.15$**.

   **Inconsistency in `arXiv:2211.14899`:** Section "Set-Up" (p. 2) states that the fiducial MegaMapper sample has *"$\approx 40$ million galaxies in a redshift range $2 < z < 5$"* while in the same sentence citing *"Tab. 1 of [26] [`arXiv:1903.09208`]"* for the number density and redshift. Over $2 < z < 5$ ($f_{\rm sky}=0.34$, $V=154.06\,h^{-3}\mathrm{Gpc}^3$), Table 1 of `1903.09208` actually contains **$88.25\mathrm{M}$ galaxies** at our 4 bin centers (**$93.55\mathrm{M}$** integrated continuously) — NOT $\approx 40\mathrm{M}$ and NOT `2307.04992`'s $131.4\mathrm{M}$ (which extends over $1.75<z<5.25$, $V=179.5\,h^{-3}\mathrm{Gpc}^3$). Meanwhile, Table 2 of `1903.09208` gives $29.00\mathrm{M}$ ($31.33\mathrm{M}$ continuous), and `2211.14899` Fig. 4 places the fiducial MegaMapper MCMC star (`22` at $z_{\max}=5$) on the $N_g = 10^8$ ($100\mathrm{M}$) Fisher curve ($\approx 21$) rather than $N_g = 10^{7.5}$ ($\approx 32$; $\approx 29$ interpolated at $40\mathrm{M}$).

   **Explicit multi-branch decomposition of the gap to `2211.14899` (`23` A / `22` B / `17` C, $P_{0,2,4}+B_0$, $\Delta k_B = 0.005$, `forecasts_summary.json["assumption_waterfall"]["to_2211_14899"]`):**

   | Sample Interpretation ($P_{0,2,4}+B_0$) | $N_g$ | Uniform `0.25/0.20` (18p B / 14p B / 14p C) | Uniform FoG `0.45/0.25` (18p B / 14p B / 14p C) | $z$-growing FoG `[0.35–0.50]/[0.18–0.34]` (18p B / 14p B / 14p C / 14p A) | Same $z$-growing FoG + **joint $f_{\rm NL}^{\rm eq},f_{\rm NL}^{\rm orth}$** (14p B / 14p C / 14p A) | Residual vs. `2211` (`23` A / `22` B) |
   |---|---:|---|---|---|---|---|
   | **Ferraro+19 Tab. 2** (our baseline) | 29.0M | 58.47 / 51.55 / 39.01 | 44.07 / 40.54 / 31.86 | 54.36 / 48.02 / 37.62 / — | 58.89 / 39.80 / — | $2.18\times$ B (1-sh), $2.68\times$ B (joint) |
   | **Sailer+21** (Tab. 2 $\bar n$ + Eq. 3 $b_1$) | 29.0M | 47.19 / 41.98 / 36.51 | 33.54 / 31.07 / 26.93 | 34.64 / 31.95 / 27.85 / — | 39.03 / 31.80 / — | $1.45\times$ B (1-sh), $1.77\times$ B (joint) |
   | **Tab. 1 rescaled to $40\mathrm{M}$** (`2211` text) | 40.0M | 46.17 / 41.47 / 34.65 | 33.46 / 31.09 / 26.11 | **37.42 / 34.42 / 29.54 / 37.07 (A)** | **42.59 / 33.28 / 44.43 (A)** | **$1.61\times$ A / $1.56\times$ B** (1-sh); **$1.93\times$** (joint) |
   | **Ferraro+19 Tab. 1** (`2211` citation) | 88.3M | 36.73 / 33.82 / 28.90 | 26.30 / 24.73 / 20.89 | **27.83 / 26.27 / 22.84 / 28.46 (A)** | **32.74 / 26.33 / 34.32 (A)** | **$1.24\times$ A / $1.19\times$ B** (1-sh); **$1.49\times$** (joint) |

   Thus: (a) under the **Table 1 ($\sim 88.3\mathrm{M}$)** interpretation (consistent with the Table 1 citation and `2211.14899` Fig. 4's $N_g=10^8$ star), sample density + bias (`58.47 -> 36.73`, $1.59\times$), $z$-growing FoG scale cuts (`-> 27.83`, $1.32\times$; uniform `0.45/0.25` gives `26.30`), and dropping the 4 omitted $B$ parameters (`-> 26.27` B / `22.84` C / `28.46` A) account for most of the gap, leaving a **$19\text{–}24\%$** single-shape residual (**$49\%$** when matching `2211.14899` Eq. 2's simultaneous $\{f_{\rm NL}^{\rm eq}, f_{\rm NL}^{\rm orth}\}$ fit) attributable to $Q_0$, higher $k_{\max}^P(z)$ up to $0.60$, exact per-bin $k_{\max}^B(z)$, `Class-PT` / covariance / prior differences, and our omission of $P_{12}^{f_{\rm NL}^{\rm orth}}$ in $P$; (b) under a strict **$\sim 40\mathrm{M}$** interpretation, the density factor vs. $40\mathrm{M}$ disappears and a substantial **$1.56\text{–}1.61\times$** (single-shape) to **$1.93\text{–}1.94\times$** (joint eq+orth) gap remains (`34.42` B / `37.07` A single, `42.59` B / `44.43` A joint vs. `22`/`23`) — too large to be explained by $Q_0$ alone (`2211.14899` Footnote 1 states $Q_0$ contributes weakly to NLPNG).

   *Independent check mirroring `2211.14899` Fig. 3 (uniform $k_{\max}^P = 2 k_{\max}^B$) and `arXiv:2201.07238`-like priors ($\sigma_{b_2,b_{\mathcal{G}_2},b_{\Gamma_3}}=1, \sigma_{c_1}=5$; `forecasts_summary.json["extra_robustness"]["fig3_uniform_2kB_2211"]`, $\Delta k_B=0.005$, $P_{0,2,4}+B_0$):*

   | Sample ($P_{0,2,4}+B_0$) | $(k_{\max}^P, k_{\max}^B)$ | 14p B (1-sh / joint) | 14p `2201`-like priors (1-sh / joint) | 14p C (1-sh / joint) | Fixed-bias CV (`tot / P / B`) |
   |---|---|---:|---:|---:|---|
   | **Tab. 1 ($88.3\mathrm{M}$)** | $(0.40, 0.20)$ | 30.86 / 39.09 | 29.40 / 36.67 | 26.83 / 30.53 | 2.03 / 2.09 / 8.53 |
   | **Tab. 1 ($88.3\mathrm{M}$)** | $(0.50, 0.25)$ | 24.29 / 29.02 | **22.13 / 26.94** | 20.70 / 25.34 | 1.67 / 1.72 / 6.67 |
   | **Tab. 1 rescaled ($40\mathrm{M}$)** | $(0.40, 0.20)$ | 38.18 / 47.60 | 36.66 / 45.09 | 32.44 / 36.23 | 2.77 / 2.87 / 10.98 |
   | **Tab. 1 rescaled ($40\mathrm{M}$)** | $(0.50, 0.25)$ | 30.54 / 36.15 | **28.18 / 34.00** | 25.86 / 31.05 | 2.34 / 2.43 / 8.94 |

   Even at aggressive uniform $k_{\max}^P=0.50, k_{\max}^B=0.25$ with tighter `2201.07238`-like EFT priors, `40M` stays at **`28.2` single / `34.0` joint** (well above `2211.14899` Table 1's `22` and Fig. 3's $\sim 17$), whereas `Tab1_88M` reaches **`22.1` single / `26.9` joint** — reinforcing the Fig. 4 evidence that `2211.14899`'s MCMC run likely used the denser Table 1 densities rather than $40\mathrm{M}$.

3. **PTChallenge (`arXiv:2507.22110` Table 2, $z=0.61$, $V=566\,h^{-3}\mathrm{Gpc}^3$):**
   At $\Delta k_B = 0.005$, tree-level $B_0$ gives $\sigma = \mathbf{105.4}$ ($k_{\max}^B=0.06$) and $\mathbf{72.7}$ ($0.08$), matching `2507.22110`'s **$100$** ($+5.4\%$) and **$68$** ($+6.9\%$). At $k_{\max}^B = 0.13, 0.15, 0.17, 0.20$, our tree-level $B_0$ gives $\sigma = 41.1, 35.0, 29.5, 24.9$, vs. `2507.22110`'s full 45-param 1-loop $B_0$ ($78, 59, 48, 42$, a $\sim 1.6\text{–}1.9\times$ 1-loop nuisance penalty).

4. **Euclid (`arXiv:2507.15819`) & DESI DR1 (`arXiv:2512.04266`):**
   At $k_{\max}^B = 0.15$ ($\Delta k_B=0.005$), Euclid Collaboration reports $\sigma(f_{\rm NL}^{\rm equil}) = 108$ (opt.; $126$ pess.); our Euclid-like forecast gives $144.2$ ($B_0$) / $132.4$ ($B_{0,2}$) conservative, $117.5$ SBP, and $100.5$ tight quad. Our DESI-Y5 ($71\,h^{-3}\mathrm{Gpc}^3$) gives $\sigma = 97.6$ at $k_{\max}^B=0.15$ ($P_{0,2,4}+B_{0,2}$, conservative); scaling by $\sqrt{V_{\rm Y5}/V_{\rm DR1}} \approx \sqrt{3}$ gives $\sim 169$ for tree-$B$ vs. `2512.04266`'s $390$ with 1-loop $B$.

---

## 5. Main Quantitative Results

### 5.1 Marginalized $\sigma(f_{\rm NL}^{\rm eq})$ vs. $k_{\max}^B$, Bias Priors, and Observables (`data/forecasts_summary.json`, $\Delta k_B = 0.005$)

*(Entries are $P_{0,2,4}+B_{0,2}$ unless noted; `cons.` = conservative, `tq` = tight quad, `ta` = tight all-bias, `CV` = fixed bias; Planck 2018 $\approx 46$, CMB-S4 $\approx 21$. See `figs/fig1_sigma_vs_kmax.png`.)*

![Marginalized sigma(f_NL^eq) vs k_max^B and bias priors](figs/fig1_sigma_vs_kmax.png)

| Survey | $k_{\max}^B$ | $B_0$ cons. | $B_{0,2}$ cons. | $B_{0,2,4}$ cons. | $B_{0,2}$ SBP | $B_{0,2}$ tq | $B_{0,2}$ ta | $B_{0,2}$ CV |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **DESI-Y5** | $P$-only | — | 881.2 | — | 532.0 | 609.7 | 326.5 | 22.8 |
| ($k_{\max}^P=0.18$) | 0.08 | 190.7 | 183.5 | 183.3 | 145.6 | 122.5 | 90.5 | 20.6 |
| | 0.12 | 128.0 | 118.7 | 118.5 | 104.8 | 93.5 | 72.7 | 17.7 |
| | 0.15 | 105.1 | 97.6 | 97.4 | 87.9 | 80.5 | 64.8 | 15.6 |
| | 0.20 | 80.2 | 68.6 | 68.4 | 64.4 | 61.6 | 52.8 | 12.8 |
| | 0.30 | 55.8 | 46.5 | 46.2 | 44.6 | 42.9 | 37.2 | 9.6 |
| | 0.40 | 46.9 | 36.4 | 36.0 | 35.6 | 34.2 | 30.5 | 8.0 |
| **Euclid** | $P$-only | — | 1454.1 | — | 997.2 | 1157.3 | 677.6 | 67.4 |
| ($k_{\max}^P=0.20$) | 0.08 | 248.8 | 238.2 | 237.9 | 184.9 | 154.3 | 109.5 | 46.2 |
| | 0.15 | 144.2 | 132.4 | 132.1 | 117.5 | 100.5 | 81.1 | 27.3 |
| | 0.20 | 111.9 | 96.4 | 96.2 | 91.0 | 83.4 | 69.4 | 21.5 |
| | 0.30 | 77.4 | 66.5 | 66.3 | 65.1 | 61.6 | 54.1 | 16.4 |
| | 0.40 | 63.8 | 53.8 | 53.4 | 53.2 | 51.0 | 46.7 | 14.3 |
| **MegaMapper** | $P$-only | — | 363.5 | — | 229.4 | 213.4 | 166.9 | 6.7 |
| (Tab. 2 fid., 29.0M, | 0.08 | 133.5 | 132.5 | 132.5 | 97.4 | 87.2 | 75.9 | 6.6 |
| $k_{\max}^P=0.25$) | 0.12 | 91.7 | 90.1 | 90.1 | 69.8 | 62.0 | 52.9 | 6.4 |
| | 0.15 | 78.4 | 76.9 | 76.9 | 62.5 | 56.5 | 47.6 | 6.3 |
| | 0.18 | 65.0 | 62.1 | 62.1 | 55.0 | 51.7 | 44.3 | 6.1 |
| | **0.20** | **58.5** | **54.6** | **54.6** | **50.2** | **47.9** | **41.7** | **6.0** |
| | 0.25 | 46.3 | 41.0 | 41.0 | 39.7 | 38.3 | 35.2 | 5.8 |
| | 0.30 | 38.7 | 33.5 | 33.5 | 32.8 | 31.9 | 30.4 | 5.6 |
| | 0.40 | 30.2 | 26.2 | 26.1 | 25.7 | 25.2 | 24.2 | 5.3 |
| **MM-Sailer+21** | $P$-only | — | 217.3 | — | 149.4 | 143.7 | 97.7 | 4.4 |
| (Tab. 2 $\bar n$, Eq. 3 $b_1$, | 0.15 | 65.1 | 63.6 | 63.6 | 51.9 | 48.1 | 39.9 | 4.2 |
| 29.0M, $k_{\max}^P=0.25$) | **0.20** | **47.2** | **44.2** | **44.1** | **40.7** | **40.3** | **35.4** | **4.1** |
| | 0.30 | 30.9 | 27.0 | 27.0 | 26.2 | 25.8 | 24.7 | 3.9 |
| | 0.40 | 24.4 | 21.0 | 20.9 | 20.5 | 20.1 | 19.5 | 3.8 |
| **MM-Idealised** | $P$-only | — | 201.1 | — | 132.8 | 126.0 | 86.5 | 3.4 |
| (Tab. 1, 88.3M, | 0.15 | 49.8 | 48.4 | 48.4 | 40.7 | 39.7 | 31.3 | 3.3 |
| $k_{\max}^P=0.25$) | **0.20** | **36.7** | **34.2** | **34.2** | **31.5** | **31.6** | **26.9** | **3.2** |
| | 0.30 | 23.4 | 19.9 | 19.8 | 19.1 | 19.1 | 17.5 | 2.9 |
| | 0.40 | 17.6 | 14.9 | 14.8 | 14.5 | 14.2 | 13.5 | 2.7 |

*`P`-only inflation due to bias marginalization reproduces `2603.22415`'s "up to two orders of magnitude" finding directly: $39\times$ (DESI-Y5), $22\times$ (Euclid), and $54\times$ (MegaMapper Tab. 2; $49\times$ Sailer+21, $59\times$ Tab. 1).*

### 5.2 Multi-Tracer Gain & `MT_same` Decomposition (`data/forecasts_summary.json`, `data/multitracer_matched.json`)

Splitting a Ferraro+19 Table 2 MegaMapper bin into 70% faint ($b_1-0.6$) and 30% bright ($b_1+1.4$) tracers (exact total $\bar n$ conserved, exact $3\times 3$ $P_{\alpha\beta}$ and $8\times 8$ $B_{\alpha\beta\gamma}$ Wick covariance, $P_{0,2}+B_0$, tracer `P_shot` included in `B_mix`, $\Delta k_B = 0.005$ at $k_{\max}^B \le 0.20$ and $0.010$ at $0.30$):

| Bin | $k_{\max}^B$ | `ST` full cons. | `ST_m` Poisson | `MT_same` ($b_1^A=b_1^B$) | `MT` diff. $b_1$ | Gain vs. `ST_m` | Pure diff.-$b_1$ vs. `MT_same` | Raw vs. full `ST` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `MM_z2.4` | 0.15 | 99.5 | 80.5 | 73.1 | **42.1** | **1.91$\times$** | **1.74$\times$** | 2.36$\times$ |
| `MM_z2.4` | 0.20 | 76.3 | 54.1 | 49.2 | **30.3** | **1.79$\times$** | **1.62$\times$** | 2.52$\times$ |
| `MM_z2.4` | 0.30 | 48.0 | 33.6 | 30.2 | **22.1** | **1.52$\times$** | **1.37$\times$** | 2.18$\times$ |
| `MM_z3.2` | 0.15 | 165.5 | 124.2 | 91.8 | **69.7** | **1.78$\times$** | **1.32$\times$** | 2.38$\times$ |
| `MM_z3.2` | 0.20 | 118.9 | 96.3 | 72.1 | **54.8** | **1.76$\times$** | **1.32$\times$** | 2.17$\times$ |
| `MM_z3.2` | 0.30 | 83.3 | 72.5 | 50.2 | **40.2** | **1.81$\times$** | **1.25$\times$** | 2.07$\times$ |

*Caveat on `MT_same`:* Even with identical $b_1$, `MT_same` outperforms `ST_m` because assuming zero cross-shot noise ($P_{\rm shot,AB}=0$) calibrates $P_{{\rm shot},A/B}$ and shares $e_1,c_1,c_2,c_4$ across subsamples; dividing `MT_same`/`MT` isolates the pure differential-bias sample-variance cancellation ($1.74\times\text{–}1.25\times$), which shrinks monotonically with $k_{\max}^B$ as shot noise rises. In $P$-only, multi-tracer improves `MM_z2.4` $628.9\to 208.3$ ($3.02\times$) and `MM_z3.2` $648.8\to 329.6$ ($1.97\times$).

### 5.3 Equilateral Bias $b_\psi(b_1)$ & Greedy Degeneracy Ordering (`figs/fig2_bpsi_and_greedy.png`)

![b_psi comparison, prior sweep at f_NL=0 and 50, and greedy marginalization](figs/fig2_bpsi_and_greedy.png)

- **$b_\psi(b_1)$ normalization (`k_NL = 0.45 h/Mpc`):** For $b_1=[1.5, 2.0, 2.5, 3.1, 3.5, 3.9, 4.9, 5.8, 6.9]$, `2511.14677` Eq. (62) gives $[+154, +127, +24, -200, -410, -669, -1528, -2562, -4160]$; applying the RG shift $+12 b_2 \sigma_v^2(0) k_{\rm NL}^2$ gives $[+95, +119, +109, +52, -12, -96, -397, -774, -1367]$, close to PBS ($R=3\,h^{-1}\mathrm{Mpc}$: $[+45, +90, +135, +190, +226, +262, +352, +434, +533]$) at low $b_1$ before diverging negatively at $b_1 \ge 3$ (`2511.14677` Fig. 11).
- **$b_\psi$ prior sweep at nonzero $f_{\rm NL}^{\rm eq}=50$** (conservative base priors, $\Delta k_B = 0.005$):
  - `MegaMapper` (Tab. 2 fid., $k_{\max}^B=0.20$): $\sigma(b_\psi)=5\to \mathbf{11.42}$; $20\to \mathbf{11.44}$; $50\to \mathbf{11.54}$; $200\to \mathbf{13.03}$; $500\to \mathbf{18.21}$; $1000\to \mathbf{27.65}$; $5000\to \mathbf{51.72}$; $\infty\to \mathbf{55.26}$ (**$4.84\times$** degradation).
  - `DESI-Y5` ($k_{\max}^B=0.15$): $\sigma(b_\psi)=5\to \mathbf{56.50}$; $50\to \mathbf{56.87}$; $200\to \mathbf{61.41}$; $500\to \mathbf{73.69}$; $1000\to \mathbf{86.17}$; $5000\to \mathbf{98.22}$; $\infty\to \mathbf{99.04}$ (**$1.75\times$**).
  - At $f_{\rm NL}^{\rm eq}=0$, Fisher matrices are strictly blind to $\sigma(b_\psi)$ (`54.58` flat for `zero` and `11.85` flat for Eq. 62 on Table 2 `MegaMapper`; `97.62` and `56.98` on `DESI-Y5`).
- **Greedy marginalization ranking (top 8, conservative, $\Delta k_B = 0.005$):**
  - `DESI_LRG2`: `(none) 37.1` $\to$ `bG2 101.4` $\to$ `P_shot 154.5` $\to$ `b_grad 174.1` $\to$ `b1 191.5` $\to$ `c1 196.7` $\to$ `b2 222.5` $\to$ `B_shot 238.5` $\to$ `bGam3 253.1`.
  - Tab. 2 `MM_z2.4`: `(none) 7.5` $\to$ `bG2 28.1` $\to$ `bGam3 29.7` $\to$ `a0 38.3` $\to$ `b_grad 41.9` $\to$ `b1 47.8` $\to$ `A_shot 53.8` $\to$ `c1 60.5` $\to$ `b2 64.1`.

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
| Tab. 2 `MM_z2.4` | cons. | $-0.11\sigma$ | $-0.17\sigma$ | $-0.29\sigma$ | $-0.45\sigma$ | $-0.24\sigma$ | $+0.09\sigma$ | $+0.16\sigma$ | $-0.56\sigma$ |
| Tab. 2 `MM_z2.4` | SBP | $+0.03\sigma$ | $-0.29\sigma$ | $-0.49\sigma$ | $-0.61\sigma$ | $-0.68\sigma$ | $-0.04\sigma$ | $+0.59\sigma$ | $+0.82\sigma$ |
| Tab. 2 `MM_z3.2` | cons. | $-0.04\sigma$ | $-0.07\sigma$ | $-0.13\sigma$ | $-0.07\sigma$ | $+0.10\sigma$ | $+0.16\sigma$ | $+0.17\sigma$ | $-0.26\sigma$ |
| Tab. 2 `MM_z3.2` | SBP | $+0.02\sigma$ | $-0.12\sigma$ | $-0.27\sigma$ | $-0.43\sigma$ | $-0.37\sigma$ | $-0.13\sigma$ | $+0.02\sigma$ | $+0.04\sigma$ |

*Because this exact truth is real-space only (omitting 1-loop RSD diagrams and $B_{411}$), full RSD 1-loop biases are expected to be larger — consistent with `2507.22110` Table 2 showing tree-$B_0$ bias already at $k_{\max}^B=0.06\text{–}0.08$ in PTChallenge.*

### 6.2 Calibrated 2-Loop Bispectrum Residual (PTChallenge-Anchored, $\Delta k_B = 0.005$)

Power-counting ansatz (Baldauf et al. 2016): $\Delta B_{\rm 2L}(k_1,k_2,k_3) = c_{\rm 2L} B_{\rm tree} (k_{\rm rms}/k_{\rm NL}(z))^{3.3}$, calibrated at $\Delta k_B=0.005$ to `2507.22110` Table 2 at $z=0.61, k_{\max}^B=0.17$ ($\Delta f_{\rm NL}^{\rm eq}=427$): yields $c_{\rm 2L}=\mathbf{11.07}$, median $|B_{\rm 2L}/B_{\rm tree}|=0.097$ at $k_{\max}^B=0.17$, and PTChallenge cross-check $\Delta f_{\rm NL}^{\rm eq} = 82.0$ (pub. $134$) at $0.13$, $216.4$ (pub. $113$) at $0.15$, $427.0$ (pub. $427$) at $0.17$, and $921.5$ (pub. $231$) at $0.20$.

We report two strictly $\Delta k_B$-invariant theory-error floors: (i) Baldauf et al. (2016) correlated-cell diagonal variance $C_{\rm th,diag} = (\ell_{\rm corr}/\Delta k_B)^3 \Delta B_{\rm 2L}^2$ at $\ell_{\rm corr}=0.015\,h\,\mathrm{Mpc}^{-1}$ ($\sigma_{\rm th\text{-}marg}$), and (ii) parameter-free rank-1 coherent amplitude marginalization per redshift bin ($\sigma_{\rm th\text{-}coh}$), bracketing $k_{\rm NL}(z)=k_{\rm NL}(0.61) D(0.61)/D(z)$ (`disp`) vs. $\Delta^2_{\rm lin}(k_{\rm NL},z)=1$ (`delta2`):

| Survey ($P_{0,2,4}+B_0$) | $k_{\rm NL}(z)$ law | Prior | $k_{\max}^B=0.15$ | $0.18$ | $0.20$ | $0.25$ | $0.30$ | $0.40$ |
|---|---|---|---|---|---|---|---|---|
| **DESI-Y5** | `disp` | cons. | $105.1\,(+0.66\sigma;\,120.6/106.2)$ | $86.8\,(+2.55\sigma;\,111.9/90.4)$ | $80.2\,(+5.18\sigma;\,108.5/87.1)$ | $65.0\,(+22.48\sigma;\,103.0/77.8)$ | $55.8\,(+61.53\sigma;\,100.0/65.6)$ | $46.9\,(+236.68\sigma;\,97.1/50.8)$ |
| **DESI-Y5** | `delta2` | cons. | $105.1\,(+0.45\sigma;\,114.1/105.9)$ | $86.8\,(+2.20\sigma;\,101.1/88.6)$ | $80.2\,(+4.20\sigma;\,96.0/84.1)$ | $65.0\,(+17.65\sigma;\,86.9/75.8)$ | $55.8\,(+48.59\sigma;\,82.2/65.2)$ | $46.9\,(+179.79\sigma;\,78.2/50.8)$ |
| **MM Tab. 2 fid.** | `disp` | cons. | $78.4\,(-0.04\sigma;\,81.3/78.6)$ | $65.0\,(+0.30\sigma;\,71.3/65.7)$ | $58.5\,(+0.87\sigma;\,67.0/61.5)$ | $46.3\,(+4.18\sigma;\,60.6/54.7)$ | $38.7\,(+13.38\sigma;\,57.5/48.2)$ | $30.2\,(+70.33\sigma;\,54.9/36.7)$ |
| **MM Tab. 2 fid.** | `disp` | SBP | $63.0\,(-0.17\sigma;\,65.0/63.2)$ | $56.1\,(-0.07\sigma;\,61.3/56.2)$ | $51.8\,(+0.34\sigma;\,59.0/52.2)$ | $42.3\,(+3.39\sigma;\,54.8/46.3)$ | $36.1\,(+11.66\sigma;\,52.6/41.9)$ | $29.1\,(+66.60\sigma;\,50.6/34.4)$ |
| **MM Tab. 2 fid.** | `disp` | tq | $56.7\,(-0.34\sigma;\,57.9/57.7)$ | $52.7\,(-0.19\sigma;\,55.4/52.8)$ | $49.6\,(+0.25\sigma;\,53.9/50.1)$ | $42.0\,(+3.36\sigma;\,51.1/45.7)$ | $36.3\,(+12.06\sigma;\,49.4/42.2)$ | $29.1\,(+66.02\sigma;\,47.9/34.3)$ |
| **MM Tab. 2 fid.** | `delta2` | cons. | $78.4\,(0.00\sigma;\,78.4/78.4)$ | $65.0\,(0.00\sigma;\,65.0/65.0)$ | $58.5\,(+0.01\sigma;\,58.5/58.5)$ | $46.3\,(+0.04\sigma;\,46.4/46.4)$ | $38.7\,(+0.14\sigma;\,38.9/39.1)$ | $30.2\,(+0.75\sigma;\,31.0/33.1)$ |
| **MM-Sailer+21** | `disp` | cons. | $65.1\,(-0.01\sigma;\,67.3/65.3)$ | $53.1\,(+0.34\sigma;\,57.9/53.7)$ | $47.2\,(+0.96\sigma;\,53.6/49.5)$ | $37.0\,(+4.42\sigma;\,47.7/43.2)$ | $30.9\,(+14.12\sigma;\,44.9/37.8)$ | $24.4\,(+75.20\sigma;\,42.6/29.5)$ |
| **MM-Sailer+21** | `disp` | SBP | $52.7\,(-0.15\sigma;\,54.2/52.8)$ | $46.7\,(+0.05\sigma;\,50.7/46.9)$ | $42.5\,(+0.55\sigma;\,48.1/43.2)$ | $33.9\,(+3.89\sigma;\,43.5/37.6)$ | $28.7\,(+12.65\sigma;\,41.0/33.3)$ | $23.1\,(+70.09\sigma;\,39.1/27.0)$ |
| **MM-Ideal (Tab. 1)** | `disp` | cons. | $49.8\,(-0.07\sigma;\,51.6/49.9)$ | $41.0\,(+0.11\sigma;\,45.0/41.1)$ | $36.7\,(+0.56\sigma;\,42.0/37.3)$ | $28.7\,(+3.87\sigma;\,37.4/32.4)$ | $23.4\,(+13.21\sigma;\,35.1/28.5)$ | $17.6\,(+68.29\sigma;\,33.0/21.1)$ |
| **MM-Ideal (Tab. 1)** | `disp` | SBP | $41.5\,(-0.15\sigma;\,43.2/41.6)$ | $36.3\,(-0.04\sigma;\,40.0/36.4)$ | $32.8\,(+0.28\sigma;\,38.0/33.0)$ | $25.8\,(+2.69\sigma;\,34.1/27.3)$ | $21.6\,(+10.95\sigma;\,32.1/24.3)$ | $16.8\,(+64.45\sigma;\,30.2/19.5)$ |
| **MM-Ideal (Tab. 1)** | `delta2` | cons. | $49.8\,(0.00\sigma;\,49.8/49.8)$ | $41.0\,(0.00\sigma;\,41.0/41.0)$ | $36.7\,(0.00\sigma;\,36.7/36.7)$ | $28.7\,(+0.03\sigma;\,28.8/28.7)$ | $23.4\,(+0.10\sigma;\,23.5/23.5)$ | $17.6\,(+0.53\sigma;\,17.9/18.5)$ |

*(Cell format: $\sigma_{\rm stat}\,(\Delta_{2L}/\sigma;\,\sigma_{\rm th\text{-}marg}/\sigma_{\rm th\text{-}coh})$.)*

### 6.3 IR-Resummation / Bulk Flows, FoG, $b_\psi$ Misspecification, NG Covariance & $N=128^3$ 2LPT Mock ($\Delta k_B = 0.005$)

| Error Source | Test Case | $\Delta f_{\rm NL}^{\rm eq}$ | $\Delta f_{\rm NL}^{\rm eq} / \sigma$ |
|---|---|---:|---:|
| **IR `ir_mode=1`: diag. factorized $B$ only** | `PTC_z061` ($k_{\max}^B=0.15$) | $-0.29$ | $-0.010\sigma$ |
| **IR `ir_mode=2`: angle-avg. $\Sigma^2$** | `PTC_z061` ($0.15$) | $-1.77$ | $-0.059\sigma$ |
| **IR `ir_mode=3`: none** (linear $P$) | `PTC_z061` ($0.15$) | $+22.91$ | $+0.757\sigma$ |
| **IR `ir_mode=4`: no 1L IR comp. in $P$** | `PTC_z061` ($0.15$) | **$+98.14$** | **$+3.248\sigma$** |
| **IR modes 1 / 2 / 3 / 4** | `DESI_LRG2` ($0.15$) | $-0.36 / +1.84 / -54.91 / +38.62$ | $-0.001 / +0.007 / -0.208 / +0.146\sigma$ |
| **IR modes 1 / 2 / 3 / 4** | Tab. 2 `MM_z2.4` ($0.20$) | $+0.04 / +0.31 / -11.55 / -4.36$ | $+0.001 / +0.005 / -0.169 / -0.064\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | `DESI_LRG2` ($350\,\mathrm{km/s}$) | $+20.6 / +19.8$ | $+0.08 / +0.08\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | Tab. 2 `MM_z2.4` ($100\,\mathrm{km/s}$) | $+10.3 / +10.3$ | $+0.15 / +0.15\sigma$ |
| **Non-pert. FoG** (Gauss / Lorentz) | Tab. 2 `MM_z2.4` ($250\,\mathrm{km/s}$) | $+63.5 / +62.4$ | **$+0.93 / +0.91\sigma$** |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | `DESI_LRG2` ($f_{\rm NL}=200$) | $+24.32$ | $+0.092\sigma$ |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | Tab. 2 `MM_z2.4` ($b_1=3.10, f_{\rm NL}=50$) | $-1.38$ | $-0.020\sigma$ |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | Tab. 2 `MM_z4.0` ($b_1=3.50, f_{\rm NL}=50$) | $-19.28$ | $-0.101\sigma$ |
| **Mis-specified $b_\psi$** (Eq. 62 vs. $0$) | Tab. 2 `MM_z4.7` ($b_1=4.90, f_{\rm NL}=50$) | **$-136.20$** | **$-0.515\sigma$** |
| **Heuristic diag. NG cov.** | `DESI_Y5` ($0.15$) / Tab. 2 `MM` ($0.25$) | — | $+0.23\% / +0.003\%$ on $\sigma$ |
| **Independent $N=128^3$ 2LPT RSD mock** ($z=2.4, f_{\rm NL}=0, k_{\rm Nyq}=0.268$, `use_P=False`) | `kmax=0.10 / 0.12 / 0.14 / 0.16` (med. $B_0/B_{\rm tree} = 1.033 / 1.055 / 1.068 / 1.104$) | `IR0`: $-264.3 / -124.4 / -84.4 / +137.0$ (`IR3`: $-263.3 / -132.5 / -108.9 / +119.2$) | `IR0`: $-0.91 / -0.58 / -0.46 / +0.88\sigma$ (`IR3`: $-0.91 / -0.62 / -0.59 / +0.77\sigma$) |

---

## 7. Feasibility Phase Diagram & Roadmap to $\sigma(f_{\rm NL}^{\rm eq}) \sim \mathcal{O}(1)$ (`data/roadmap_O1.json`)

![Feasible region and roadmap toward O(1)](figs/fig4_phase_diagram_O1.png)

Marginalized $\sigma(f_{\rm NL}^{\rm eq})$ ($P_{0,2,4}+B_{0,2}$) for idealized single-bin high-$z$ spectroscopic surveys ($\sigma_v=100\,\mathrm{km/s}$, $\Delta k_B = 0.005$ at $k_{\max}^B \le 0.30$ and $0.010$ at $0.45, 0.60$; `MegaMapper_baseline` anchored to Ferraro+19 Table 2 at $z=3.2$):

| Configuration ($V\,[h^{-3}\mathrm{Gpc}^3], z, \bar n\,[h^3\mathrm{Mpc}^{-3}], b_1$) | $k_{\max}^B$ | cons. | SBP | tight quad | tight all-bias | fixed bias (CV) |
|---|---:|---:|---:|---:|---:|---:|
| `MegaMapper_baseline` ($154, 3.2, 1.16\times 10^{-4}, 3.9$) | 0.20 | 60.43 | 58.95 | 55.17 | 49.29 | 7.51 |
| `MegaMapper_baseline` ($154, 3.2, 1.16\times 10^{-4}, 3.9$) | 0.45 | 29.08 | 27.43 | 25.68 | 24.34 | 4.47 |
| `MM_10x_nbar` ($154, 3.2, 1.16\times 10^{-3}, 3.9$) | 0.45 | 9.68 | 9.36 | 9.02 | 8.23 | 1.44 |
| `StageV_V500_z3.2` ($500, 3.2, 2.0\times 10^{-3}, 3.9$) | 0.45 | 4.74 | 4.67 | 4.63 | 4.24 | 0.70 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}, 4.8$) | 0.20 | 10.85 | 10.15 | 10.44 | 9.26 | 1.19 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}, 4.8$) | 0.45 | 3.25 | 3.21 | 3.12 | 2.80 | 0.46 |
| `StageV_V1000_z4.0` ($1000, 4.0, 2.0\times 10^{-3}, 4.8$) | 0.60 | 2.35 | 2.35 | 2.33 | 2.19 | 0.43 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0, 4.8$) | 0.20 | 7.68 | 6.57 | 7.25 | 5.00 | 1.10 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0, 4.8$) | 0.45 | 2.24 | 2.02 | 2.22 | 1.81 | 0.37 |
| `CV_limit_V1000_z4` ($1000, 4.0, 1.0, 4.8$) | 0.60 | 1.60 | 1.51 | 1.59 | 1.35 | 0.30 |

**Conditions governing $\mathcal{O}(1)$:**
1. **Survey volume & number density:** Reaching $\sigma \lesssim 2.4$ from single-tracer $P+B_{0,2}$ requires $V \sim 1000\,h^{-3}\mathrm{Gpc}^3$ at $z \approx 4$ with $\bar n \gtrsim 2\times 10^{-3}\,h^3\mathrm{Mpc}^{-3}$ ($\sim 6.5\times$ MegaMapper's volume and $\sim 20\times$ its Table 2 $z=4$ density — roughly **$2\times 10^{9}$ galaxies**, or cosmic-variance-limited 21-cm intensity mapping reaching $1.35\text{--}1.60$).
2. **Scale cut:** Pushing to $k_{\max}^B \gtrsim 0.45\text{–}0.60\,h\,\mathrm{Mpc}^{-1}$ is required under marginalized bias ($\sigma = 2.19\text{--}3.25$ at $\bar n=2\times 10^{-3}$); at $k_{\max}^B=0.20$ even $V=1000, z=4$ stalls at $9.26\text{--}10.85$ ($5.00\text{--}7.68$ in the CV-limited $\bar n=1.0$ case).
3. **Bias priors & observables:** At `StageV_V1000_z4.0`, $k_{\max}^B=0.60$, the gap between marginalized conservative bias ($2.35$) and fixed bias ($0.43$) is **$5.5\times$** ($5.3\times$ in the CV-limited box: $1.60$ vs. $0.30$) — proving that breaking $b_{\mathcal{G}_2}, b_2, b_{\Gamma_3}, b_1, b_\psi$ (via differential-bias multi-tracer cancellation giving $\sim 1.25\text{–}1.74\times$, shared $z$-evolution giving $\sim 1.62\times$, simulation-based/field-level priors, or connected trispectrum/field-level inference) is essential to cross below $\sigma(f_{\rm NL}^{\rm eq}) = 1$.

---

## 8. Weakest Step, Assumptions, and What Remains Open

- **Weakest step:** Our 2-loop bispectrum bias at $z=2\text{--}5$ relies on a single-parameter power-counting ansatz calibrated to PTChallenge at $z=0.61$ (`2507.22110` Table 2) and bracketed by two $k_{\rm NL}(z)$ scaling laws (`disp` vs. `delta2`), rather than explicit 2-loop EFT bispectrum computations or high-$z$ $N$-body mocks with equilateral PNG.
- **Additional caveats & assumptions:**
  1. Eisenstein & Hu (1998) transfer function (massless neutrinos; $+2.2\%$ on $\sigma_8$ vs. Planck $\Sigma m_\nu=0.06\,\mathrm{eV}$).
  2. Tree-level bispectrum Fisher forecasts do not explicitly include all ~41–45 parameters of the 1-loop RSD bispectrum (which adds a $\sim 1.6\text{–}1.9\times$ nuisance penalty in PTChallenge at $k_{\max}^B=0.13\text{–}0.15$, though at higher $k_{\max}^{1L}$ 1-loop $B$ can yield net gains as in `2307.04992`) or 1-loop PNG diagrams ($B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$); when $f_{\rm NL}^{\rm orth}$ is varied jointly, $P_{12}^{f_{\rm NL}^{\rm orth}}$ in $P_\ell$ is omitted.
  3. Exact 1-loop bispectrum truth (Sec. 6.1) is real-space only (no RSD 1-loop terms, no $B_{411}$), and the independent $N=128^3$ 3D 2LPT mock (`mock_2lpt.py`, $k_{\rm Nyq}=0.268$) lacks nonlinear halo collapse, virialized FoG, and shot noise.
  4. `cov_B_blocks` uses smooth IR-resummed tree $P_{\rm tot}$ (not 1-loop $P_{\rm tot}$), `vary_cosmo=True` uses isotropic $\alpha_{\rm iso}$ AP rescaling on $B_\ell$, and Gaussian covariance omits off-diagonal connected $P\times B$ and $B\times B$ trispectrum terms (only a heuristic diagonal check was run); window-function convolution, fiber collisions, and angular systematics are omitted.
  5. `2511.14677` Eq. (62) is calibrated on Quijote dark-matter halos using an empirical $b_{\Gamma_3}(b_{\mathcal{G}_2})$ relation and has not been validated on HOD/hydrodynamical galaxies or $b_1>5$.
  6. In `multitracer_matched.json`, `MT_same` improves over `ST_m` because of zero cross-shot calibration ($P_{\rm shot,AB}=0$) and shared $e_1,c_1,c_2,c_4$; only `MT_same`/`MT` isolates pure differential-bias cancellation.
- **Still open:** Full 1-loop RSD bispectrum (including $B_{221}^{f_{\rm NL}}, B_{311}^{f_{\rm NL}}$ and mixed stochastic terms) + connected trispectrum $T$ joint forecasts with explicit modelling-bias validation at $z=2\text{--}5$; calibration of 2-loop bispectrum theory error and $b_\psi$–$b_{\Gamma_3}$–$b_{\nabla^2\delta}$ priors on high-$z$ HOD/hydrodynamical $N$-body simulations with equilateral PNG; full survey window/mask and non-Gaussian covariance propagation.

---

## 9. Exact Reproduction Commands & Files

Environment: Python 3.10+, `requirements.txt` (`numpy>=1.24`, `scipy>=1.10`, `numba>=0.57`, `matplotlib>=3.7`). Single CPU core, $<500\,\mathrm{MB}$ RAM. Sections can be run sequentially (`run_all.py`) or split across two cores (`run_all.py A,CD,F` and `run_all.py E,B`, $\sim 36\,\mathrm{min}$ wall time):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u run_all.py
python3 make_plots.py
```

**Directory layout:**
- Code: `cosmo.py`, `eft_models.py`, `fisher.py`, `mock_2lpt.py`, `run_all.py`, `make_plots.py`, `requirements.txt`
- Data: `data/{verification_summary.json, convergence_tables.json, forecasts_summary.json, multitracer_matched.json, modelling_bias.json, roadmap_O1.json}`
- Figures: `figs/{fig1_sigma_vs_kmax.png, fig2_bpsi_and_greedy.png, fig3_modelling_bias.png, fig4_phase_diagram_O1.png, fig5_convergence_and_waterfall.png}`
- Documentation: `README.md`, `solution.md`, `result.json`
