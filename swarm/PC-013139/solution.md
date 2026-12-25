# PC-013139: Do finite-temperature free-energy barriers preserve the excitation-spectrum prediction of the glassy activation-energy change?

**Verdict:** `partial` (two-regime quantitative answer from first-principles 3D `poly-IPL10` simulations; full $N=2000$ unrestrained finite-$T$ string spectrum up to $E_a$ and melting-front-free reheating down to $T=0.30$ remain open).

---

## 1. Executive Summary

We directly test whether the cooling-induced shift of the local excitation spectrum in the 3D swap-equilibrated, continuously polydisperse repulsive $r^{-10}$ soft-sphere liquid (`poly-IPL10`) survives when zero-temperature potential-energy barriers $\Delta E$ are replaced by finite-temperature activation free energies:
1. **Harmonic transition-state theory (HTST):** $\Delta F_{\rm harm}(T) = \Delta E - T\Delta S_{\rm vib}$ from exact full-box analytic Hessian log-determinants (Goldstone modes shifted orthogonally, exact Morse index verified).
2. **Anharmonic finite-$T$ TST (+ dynamical recrossing):** $\Delta F_{\rm TST}(T) = \Delta F_{\rm harm}(T) + \delta F_{\rm anh}(T)$ from umbrella sampling + exact self-consistent WHAM along both the exact saddle unstable-mode projection (`cv=0`, unit Jacobian $\|\nabla s\|=1$) and the curvilinear Branduardi Path CV (`cv=1`, exact Fixman metric factor $\langle\|\nabla s\|\rangle$), cross-checked with Bennett-Chandler transmission coefficients $\kappa_{\rm BC}(T)$ and direct unbiased MD first-passage rates.

**Main findings across $N=500$ ($1{,}366$ exact index-1 saddles, $1{,}309$ clean excluding 4 outlier configs with $n_{\rm elem}<25$ [whose $\lambda_{\min,0}=1.15\text{–}1.63$]; $T=0.70\to 0.30$) and $N=1000$ finite-size check ($95$ exact index-1 saddles; $T=0.60, 0.45, 0.30$; $1{,}461/1{,}461$ saddles verified index-1, `badIdx=0`, exact detailed balance residual $\le 8.88\times 10^{-16}$ across the $1{,}460/1{,}461$ saddles with finite `db_err`):**

1. **Exact bare-barrier reproduction:** Using unnormalized cumulative excitation counts $F_T(\Delta E)$ per $150$ probed periodic Voronoi pairs, our bare shift reproduces Ji, Pica Ciamarra & Wyart (PNAS 2025) across $T=0.60\to 0.30$ (`RMSE = 0.418` for $n=7$ incl. $(0,0)$, `RMSE = 0.451` over the 6 non-reference temperatures, zero-intercept slope `0.927`): $\Delta E_g(0.60)=-2.25\pm0.53$, $0.54=-1.08\pm0.46$, $0.45=+0.90\pm0.31$, $0.40=+2.21\pm0.29$, $0.35=+3.05\pm0.36$, $0.30=+4.36\pm0.61$ (ref. $T_{\rm ref}=0.50$; literature: $-1.6, -0.7, +1.1, +2.1, +3.6, +4.9$).
2. **Harmonic vibrational entropy preserves the shift when reference-aligned, shows Meyer-Neldel compensation, and exposes a $\sim 5.5$–$7.6\,k_B$ prefactor gap:**
   - Single-barrier Vineyard frequencies obey a statistically significant positive Meyer-Neldel relation at $N=500$ ($n=1{,}366$ all): $\ln\nu_{\rm eff} = (-0.876\pm0.240) + (0.0762\pm0.0106)\Delta E + (-0.163\pm0.371)T$ ($\sigma_{\rm res}=1.319$, $R^2=0.055$; dropping the 4 $n_{\rm elem}<25$ configs gives $a_{\Delta E}=0.0774\pm0.0110$, and the 1D OLS vs $\Delta E$ alone shown in `fig2(a)` gives slope $0.079$).
   - Aligning the arbitrary attempt clock to $\nu_{\rm ref}=\mathrm{median}(\nu_{\rm eff}(0.50)) = e^{-0.426} = 0.653$, the harmonic shift tracks the bare shift within $0.01$–$0.27$ at every $T\in[0.30,0.70]$ (`span +7.82` vs bare `+7.93`, vs Ji et al. 2025 `RMSE = 0.455` [$n=7$ incl. $(0,0)$] / `0.491` [$n=6$ non-reference $T$], slope `0.887`).
   - **Prefactor entropy gap:** Single-barrier $\bar{\nu}_{\rm eff}\approx 0.65$–$0.75$ ($\tau_{\rm vib}\sim 1.3$–$1.5$) is 2–3 orders of magnitude slower than the macroscopic Arrhenius prefactor $t_0^{-1}\approx 170$ (our $N=500$ reheating $\ln t_0=-5.138\pm0.314$) to $\approx 1960$ (Ciamarra et al. 2024 $t_0=2.7\times10^{-5}\tau_{\rm on}$, $\ln t_0\approx -7.58$). Inserting macroscopic $t_0$ directly into single-barrier $\Delta F_{\rm harm}(T; t_0)=\Delta E - T\ln(\nu_{\rm eff}t_0)$ tilts the $0.70\to0.30$ shift down by **29–42%** (`+5.60` for $t_0^{\rm reh}$, `+4.62` for $t_0^{\rm lit}$), showing that the macroscopic activation entropy $S_a\approx 5.5$–$7.6\,k_B$ does **not** originate from single-barrier harmonic vibrations (consistent with combinatorial/parallel pathway multiplicity such as $n_0\ln 2$ noted in `arXiv:2603.05209`).
   - **Core vs far-field entropy & $N=1000$ finite-size finding:** At $N=500$, the localized fixed-boundary core shell ($R=3.5$) shifts significantly on cooling ($\ln\nu_{\rm loc}=(-0.153\pm0.192)+(0.0718\pm0.0087)\Delta E+(-0.891\pm0.297)T$), reducing the $0.70\to0.30$ shift by $\sim 13\%$ (`+6.87` vs `+7.82`), while the far-field elastic medium compensates (`full - local` moves from $-0.19$ at $0.70$ to $-0.57$ at $0.30$). At **$N=1000$** ($n=95$), the local-shell trend persists ($\ln\nu_{\rm loc}=(-0.362\pm0.771)+(0.1137\pm0.0316)\Delta E+(-0.826\pm1.409)T$), but the full-box frequency rises even more strongly on cooling from $T=0.45$ (`-1.008±0.233`, $n=49$) to $T=0.30$ (`+0.388±0.168`, $n=32$), giving `full - local = -0.92` at $0.45$ vs `-0.34` at $0.30$ (OLS $a_T = -4.83\pm1.72$). Thus **finite-size convergence of the full-box far-field harmonic entropy is NOT yet reached at $N=500$** (an explicit warning and key open item).
3. **Anharmonic finite-$T$ barriers reveal a sharp two-regime behavior across $T_c\approx 0.51$–$0.54$:**
   - **Deeply glassy regime ($T=0.30$, far below $T_c$):** Anharmonic corrections are small (`n=9/10` with `ov>=0.12`, zero spectator cage-wall hits): $\delta F_{\rm anh} = -0.270\pm0.248$ (mean), $-0.060$ (median); 8/9 barriers lie within $[-0.35,+0.32]$ of HTST, while 1/9 (`e=15`, $\Delta E=8.97$) exhibits a genuine lower-barrier thermal bypass ($\delta F_{\rm anh}=-2.177\pm0.250$, **identical with and without the spectator wall**). Bennett-Chandler transmission remains high ($\kappa_{\rm BC}=0.76, 0.66, 0.40$; mean $0.61$, adding $-T\ln\kappa_{\rm BC}\approx +0.15$). Thus deep below $T_c$, the excitation-spectrum prediction survives anharmonic finite-$T$ barriers.
   - **Approaching/crossing $T_c$ ($T=0.40\to0.50\to0.60$):** Anharmonic barrier **lowering** grows strongly with temperature via multi-channel thermal shortcuts (lower-free-energy bypasses with $F_{\rm peak}<\Delta E$): trimmed ($|\delta F|<4.5$) means $-0.270\pm0.248$ ($0.30$), $-0.502\pm0.355$ ($0.40$), $-1.168\pm0.477$ ($0.50$), $-1.369\pm0.483$ ($0.60$); all-sample medians $-0.060, -0.334, -1.414, -1.589$; all-sample means $-0.270, +0.075, -1.168, -2.319$. Simultaneously, single-saddle Bennett-Chandler $\kappa_{\rm BC}$ collapses near $T_c$ ($0.50$: $0.37, 0.02, 0.00$; $0.60$: $-0.05, 0.09, 0.00$), indicating breakdown of single-saddle TST.
   - **Net effect on cooling shift ($T=0.30$ vs $0.50$):** Adding the anharmonic TST median/trimmed shift $\delta\bar{F}_{\rm anh}(0.30)-\delta\bar{F}_{\rm anh}(0.50)\approx +0.90$ to $+1.35$ (all-mean: $+0.90$) **steepens** the reference-aligned shift from $+4.21$ (harmonic) to $+5.11$–$+5.56$ (~17–28% steeper than bare $+4.36$, closer to literature $+4.9$), while partially offsetting the fixed-$t_0^{\rm reh}$ tilt (`+3.10 -> +4.00..+4.45`). **Recrossing caveat:** adding the dynamical recrossing term $-T\ln\kappa_{\rm BC}$ (`0.50`: $\kappa_{\rm BC}=0.366, 0.016, 0.000$ vs `0.30`: $0.755, 0.661, 0.399$) cancels much of that steepening (pulling the effective $0.30\to 0.50$ shift back near $\sim +4.2\text{–}+4.8$, reflecting severe 1D dividing-surface recrossing near $T_c$ rather than pure free-energy-barrier change).

---

## 2. Literature Triage & Closest Prior Work

All quoted sources were opened directly as arXiv LaTeX sources:
- **Posed source:** M. Pica Ciamarra, *The Glass Transition: From Competing Theories to Discriminating Tests*, Appl. Phys. Lett. **129**, 160502 (2026) [`doi:10.1063/5.0358961`, `arXiv:2610.36071`]. Explicitly states that the excitation-spectrum correspondence $E_a(T_1)-E_a(T_2)\simeq E_g(T_1)-E_g(T_2)$ holds for inherent-structure potential-energy barriers in `poly-IPL10`, and asks whether finite-$T$ excitation spectra preserve it when entropic contributions enter.
- **Survey source:** M. Pica Ciamarra, J. C. Dyre, E. Lerner, and M. Wyart, *Theories of the Glass Transition Based on Local Excitations*, `arXiv:2603.05209` (Mar 2026), Sec. XIII.3 (*Energy vs. Free-Energy Landscapes*). Calls for finite-$T$ rare-event barrier calculations (path sampling / string methods) and notes in Sec. VIII.5 that sequential pathway multiplicity $n_0\ln 2$ may govern activation entropy $S_a$.
- **Model & baseline papers:**
  - E. Lerner, *Mechanical properties of simple computer glasses*, J. Non-Cryst. Solids **522**, 119570 (2019) [`arXiv:1902.08991`]: defines the `POLY` ($r^{-10}$) model ($C^3$-smoothing coefficients $c_{2\ell}$, $x_c=1.4$, $n_a=0.1$, $\rho=0.58$; uses $\sigma_{\max}=2.22$, whereas Ciamarra et al. 2024 and Ji et al. 2025 write $2.2$).
  - M. Pica Ciamarra, W. Ji, and M. Wyart, *Local vs. cooperative: Unraveling glass transition mechanisms with SEER*, PNAS **121**, e2400611121 (2024) [`arXiv:2302.05150`]: introduces SEER and flash-reheating $E_a(T)$ measurement in `poly-IPL10` ($N=2000$, $T_{\rm on}\simeq 0.7$, $T_c\in[0.51,0.54]$, $t_0=(2.7\pm1.3)\times10^{-5}\tau_{\rm on}$, $E_a(0.50)\simeq 9.4$, $\beta\simeq 0.52$).
  - W. Ji, M. Pica Ciamarra, and M. Wyart, *The role of excitations in supercooled liquids: Density, geometry, and relaxation dynamics*, PNAS **122**, e2416800122 (2025) [`arXiv:2405.00788`]: introduces ASEER (pushing Voronoi neighbor pairs apart with a spring), yielding $N(E)\approx g_1(E-E_g)^{2.7\pm0.1}$ and the bare shift $E_g(T)-E_g(0.50)$ values used for comparison here (read from Fig. 1c,d of `2405.00788/FF1_new.pdf`).

Web/arXiv searches through Dec 2026 found no prior paper computing finite-$T$ harmonic or anharmonic activation free-energy barriers for ASEER/SEER-cataloged rearrangements in `poly-IPL10`.

---

## 3. Model, Exact Equations, and Numerical Methods

### 3.1 `poly-IPL10` Potential & Parameters
- 3D cubic box, PBC, equal mass $m=1$, $\epsilon=1$, $k_B=1$, $\sigma_{\min}=1$, $\rho=N/V=0.58$.
- Particle diameters drawn (stratified + shuffled) from $p(\sigma)\propto\sigma^{-3}$ on $[1.0, 2.2]$ (following `2302.05150`/`2405.00788`; note Lerner 2019 uses $2.22$).
- Non-additive mixing rule: $\sigma_{ij}=\tfrac{1}{2}(\sigma_i+\sigma_j)(1-0.1|\sigma_i-\sigma_j|)$.
- Pair potential for $x=r_{ij}/\sigma_{ij} < x_c = 1.4$ ($C^3$-smooth, so the Hessian is $C^1$-smooth):
  $$U(r_{ij}) = x^{-10} + c_0 + c_2 x^2 + c_4 x^4 + c_6 x^6,$$
  with exact coefficients $c_0=-1.9360103298820364$, $c_2=2.4694009309719855$, $c_4=-1.0799129435737550$, $c_6=0.1607013308889516$ (verified $U,U',U'',U'''(x_c)\sim 10^{-16}\text{–}10^{-14}$).

### 3.2 Exact Vineyard HTST & Reference-Frequency Structure
For each elementary transition $\mathrm{IS}_0\to\mathrm{IS}^*$, the analytic Hessian $\mathbf{H}$ is evaluated at $\mathrm{IS}_0$, the index-1 saddle, and (for detailed balance) $\mathrm{IS}^*$. The 3 exact translational Goldstone modes $\mathbf{u}_\alpha = N^{-1/2}\mathbf{e}_\alpha$ are shifted by $\mathbf{H}_{\rm shift}=\mathbf{H}+\mu\sum_\alpha\mathbf{u}_\alpha\mathbf{u}_\alpha^T$ ($\mu=100.0$), preserving all $3N-3$ vibrational eigenvalues identically. Using Bunch-Kaufman $\mathbf{LDL}^T$ factorization (`scipy.linalg.ldl`), we verify exact Morse indices ($n_-=0, n_0=0$ at $\mathrm{IS}_0$; $n_-=1, n_0=0$ at saddle) and extract $\ln|\det'\mathbf{H}|=\ln|\det\mathbf{H}_{\rm shift}|-3\ln\mu$ plus the unstable eigenvalue $\lambda_0<0$ from the exact analytic $\mathbf{H}\mathbf{v}_0$ Rayleigh quotient:
$$\nu_{\rm eff} = \frac{1}{2\pi}\frac{\prod_{k=1}^{3N-3}\sqrt{\lambda_k^{\rm IS}}}{\prod_{k=1}^{3N-4}\sqrt{\lambda_k^{\rm sad}}}, \qquad \Delta F_{\rm harm}(T; t_0) = \Delta E - T\ln(\nu_{\rm eff} t_0).$$
Detailed balance requires $\ln\nu_{\rm eff,f} - \ln\nu_{\rm eff,b} = \tfrac{1}{2}(\ln\det'\mathbf{H}_{\rm IS_0}-\ln\det'\mathbf{H}_{\rm IS^*})$; across the $1{,}460/1{,}461$ saddles with finite `db_err` ($1{,}365$ in `N=500`, $95$ in `N=1000`), the maximum residual is $8.88\times 10^{-16}$. We also evaluate a fixed-boundary localized shell Hessian $\nu_{\rm loc}$ over particles within $R=3.5$ of the most-moving core particle (plus any particle moving $>0.05$) to separate core from far-field elastic entropy.

Notice the exact invariance: changing $t_0\to\alpha t_0$ shifts both $E_a^{\rm eq}(T;t_0)=T\ln(\tau/t_0)$ and $\Delta F_{\rm harm}(T;t_0)$ by $-T\ln\alpha$, so $[E_a^{\rm eq}(T)-E_g^{\rm harm}(T;t_0)]$ is invariant to $t_0$, while shifting to an arbitrary reference $\nu_{\rm ref}$ removes the constant offset $-T\ln(\bar{\nu}_{\rm eff} t_0)$ and isolates the pure $T$-dependence of $\Delta S_{\rm vib}$ and Meyer-Neldel correlation.

### 3.3 Exact Anharmonic TST, WHAM, Path CV, and Direct-MD Verification
Along a reaction coordinate $s(\mathbf{r})$ with unit-mass TST dividing surface $s=s^\ddagger$:
$$\Gamma_{\rm TST}(T) = \sqrt{\frac{T}{2\pi}}\,\frac{\langle\|\nabla s\|\rangle_{s=s^\ddagger}\,e^{-F(s^\ddagger)/T}}{\int_{s<s^\ddagger}e^{-F(s)/T}\,ds}, \qquad \delta F_{\rm anh}(T)\equiv \Delta F_{\rm TST}(T)-\Delta F_{\rm harm}(T)=-T\ln\!\frac{\Gamma_{\rm TST}(T)}{\Gamma_{\rm harm}(T)}.$$
Crucially, $\delta F_{\rm anh}(T)$ is **strictly independent of $t_0$ and $2\pi$** and vanishes as $T\to 0$. We implement two CVs:
- `cv=0` (primary, straight/moderately curved excitations $\cos(\mathbf{v}_0,\text{chord})\ge 0.65$): linear projection $s=(\mathbf{r}-\mathbf{r}_{\rm IS})\cdot\hat{\mathbf{v}}_0$, which is translation-invariant and has exact $\|\nabla s\|\equiv 1$.
- `cv=1` (curved excitations validation): Branduardi-Gervasio-Parrinello smooth MEP Path CV on active particles ($R_{\rm act}=4.0$ or $\max|\Delta\mathbf{r}_i|>0.08$) with exact analytic $\langle\|\nabla s\|\rangle$ Fixman factor.

Spectator particles outside $R_{\rm act}$ ($4.5$ in production) experience a flat-bottom cage wall $\tfrac{1}{2}k_{\rm cage}\max(0,|\mathbf{r}_i-\mathbf{r}_{i,\rm IS}|-r_{\rm cage})^2$ ($k_{\rm cage}=50$; $r_{\rm cage}=0.90, 0.80, 0.65, 0.65$ at $T=0.60, 0.50, 0.40, 0.30$) to suppress unrelated distant relaxation hops while leaving normal intra-cage vibrations unperturbed. Self-consistent WHAM reconstructs $F(s)$ from $22$–$36$ windows; split-half errors and minimum adjacent-window overlaps `ov_min` are tracked for every run.

### 3.4 Code Validation Tests
- Brute-force vs cell/Verlet energy & force: $|\Delta E|=4.5\times10^{-13}$ ($N=500$), $1.5\times10^{-11}$ ($N=1000$); $\max|\Delta F|=1.4\times10^{-13}$.
- Exact analytic $\mathbf{H}\mathbf{v}$ vs dense $\mathbf{H}\mathbf{v}$: $1.4\times10^{-14}$; IS Goldstone modes: $[-2.8,-1.0,+1.4]\times10^{-13}$; central finite-difference force/Hessian ($\varepsilon=10^{-6}$): $8.0\times10^{-7}$ / $3.2\times10^{-7}$.
- `ldl_inertia_logdet` vs dense `eigvalsh` ($N=30$, index 1): exact inertia `(1,0,89)`, $|\Delta\ln|\det'||=2.3\times10^{-13}$.
- WHAM + TST rate vs exact 1D quartic double-well quadrature ($\Delta E=4, T=0.5$): $\ln\Gamma=-8.1470$ vs exact $-8.1328$ ($\delta F_{\rm anh}=+0.0210$ vs exact $+0.0139$, `ov=0.558`).
- End-to-end 3D harmonic limit (`N500_T0.50_s0 e=17`, $\Delta E=1.77$): at $T=0.05$, `cv=0` gives $\delta F_{\rm anh}=+0.015\pm0.000$ (`ov_min=0.310`) and `cv=1` gives $+0.019\pm0.000$ (`ov_min=0.449`); `e=11` ($\Delta E=7.42$) at $T=0.10$ gives $-0.021\pm0.019$ (`ov_min=0.242`) (note: the $T=0.05$ pilot point on `e=11`, $-0.027\pm0.035$, had `ov_min=0.000` and is not relied upon).
- `cv=0` vs `cv=1` cross-check (`e=17`): $T=0.05$ (`+0.015` vs `+0.019`), $0.20$ (`+0.079±0.051` vs `+0.086±0.055`), $0.50$ (`+0.246±0.085` pilot / `+0.111±0.042` prod vs `+0.232±0.050`).

---

## 4. Results

### 4.1 Equilibration, Relaxation Times $\tau_\alpha(T)$, and Reheating $E_a(T)$
Swap-MC ($p_{\rm swap}=0.2$) achieves $11.5$–$16.6\%$ swap acceptance across $T=0.70\to0.30$ ($N=500$, `s3-5` stored in `eq_summary_N500.json`; `s0-3` IS energies in `excitations_N500.json` below) and $11.7$–$15.5\%$ at $N=1000$ (`eq_summary_N1000.json`), with stationary $e_{\rm IS}$ between first and second halves (all $\pm$ uncertainties in Table 4.1 are standard errors):

| $T$ | $e_{\rm IS}$ ($N=500$, `s0-3`) | $e_{\rm IS}$ ($N=1000$, `s0-1`) | $\tau_\alpha$ ($N=500$, direct / TTS $\beta=0.52$) | free $\beta$ | $E_a^{\rm reh}$ (shared $\ln t_0=-5.138$) |
|---|---|---|---|---|---|
| 0.70 | $5.0782\pm0.0135$ | — | $19.8$ / $18.9$ | 0.72 | — |
| 0.65 | $5.0653\pm0.0094$ (`s3-5`) | — | $42.8$ / $48.5$ | 0.59 | $5.77\pm0.22$ |
| 0.60 | $5.0190\pm0.0069$ | $5.0585\pm0.0031$ | — / $289$ (RH: $332$) | 0.78 | $6.59\pm0.22$ |
| 0.54 | $4.9643\pm0.0061$ | — | — / $7{,}660$ | 0.47 | $7.07\pm0.22$ |
| 0.50 | $4.9400\pm0.0094$ | — | — / $48{,}950$ | 0.58 | $7.55\pm0.23$ |
| 0.45 | $4.9047\pm0.0119$ | $4.9679\pm0.0179$ | — | — | $7.88\pm0.24$ |
| 0.40 | $4.8546\pm0.0051$ | — | — | — | $8.71\pm0.25$ |
| 0.35 | $4.8078\pm0.0122$ | — | — | — | $9.31\pm0.27$ |
| 0.30 | $4.7678\pm0.0063$ | $4.8367\pm0.0051$ | — | — | $9.90\pm0.29$ |

*Important caveat on `reheat_N500.json`:* Large temperature jumps at $T=0.35\to 0.75\text{–}1.00$ and $T=0.30\to 0.80\text{–}1.05$ exhibit compressed front-propagating melting (`Q_end = 0.001–0.007`, $\tau_{1/e}/\tau_{1/2}\approx 1.23\text{–}1.51$), which depresses $E_a^{\rm reh}(0.30)-E_a^{\rm reh}(0.50)=+2.35$ relative to the published $N=2000$ value ($+4.9$). We therefore avoid claiming a match between `harm_t0lit` ($+2.61$) and our compressed `dEa_reh` ($+2.35$); instead we report comparisons against **both** `dEa_reh`, the $t_0$-invariant equilibrium quantity $T\ln\tau_\alpha(T)-E_g(T)$, and the published $N=2000$ curve of Ji et al. (2025).

### 4.2 Bare vs Harmonic Excitation-Spectrum Shifts ($N=500$, $1{,}309$ clean saddles)
Unnormalized cumulative count $F_T(x)$ averaged over $F\in[4,22]$ per $150$ probed Voronoi pairs (bootstrap SE over seeds, $T_{\rm ref}=0.50$; see `figures/fig1_spectrum_collapse.png` and `figures/fig4_master_comparison.png`):

| $T$ | $\Delta E_g^{\rm bare}$ | $\Delta E_g^{\rm harm,al}$ ($\nu_{\rm ref}=e^{-0.426}$) | $\Delta E_g^{\rm harm,loc,al}$ ($R=3.5$) | $\Delta E_g^{\rm harm}(t_0^{\rm reh})$ | $\Delta E_g^{\rm harm}(t_0^{\rm lit})$ | Ji et al. (2025) bare | $\langle\ln\nu_{\rm eff}\rangle$ | $\langle\ln\nu_{\rm loc}\rangle$ |
|---|---|---|---|---|---|---|---|---|
| 0.70 | $-3.58\pm0.25$ | $-3.61\pm0.30$ | $-3.07\pm0.35$ | $-2.50$ | $-2.01$ | — | $-0.57$ | $-0.22$ |
| 0.60 | $-2.25\pm0.53$ | $-2.16\pm0.49$ | $-1.68\pm0.49$ | $-1.61$ | $-1.36$ | $-1.6$ | $-0.80$ | $-0.53$ |
| 0.54 | $-1.08\pm0.46$ | $-1.08\pm0.62$ | $-1.00\pm0.47$ | $-0.85$ | $-0.76$ | $-0.7$ | $-0.24$ | $-0.07$ |
| 0.50 | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.0$ | $-0.30$ | $+0.00$ |
| 0.45 | $+0.90\pm0.31$ | $+0.86\pm0.42$ | $+0.75\pm0.32$ | $+0.58$ | $+0.46$ | $+1.1$ | $-0.39$ | $-0.07$ |
| 0.40 | $+2.21\pm0.29$ | $+1.94\pm0.36$ | $+1.73\pm0.33$ | $+1.39$ | $+1.14$ | $+2.1$ | $+0.04$ | $+0.33$ |
| 0.35 | $+3.05\pm0.36$ | $+2.94\pm0.43$ | $+2.60\pm0.38$ | $+2.11$ | $+1.74$ | $+3.6$ | $-0.11$ | $+0.28$ |
| 0.30 | $+4.36\pm0.61$ | $+4.21\pm0.65$ | $+3.80\pm0.58$ | $+3.10$ | $+2.61$ | $+4.9$ | $-0.13$ | $+0.44$ |

- **Window & method robustness:** Across $F\in[2,12]$, $[4,22]$, and $[8,30]$, shifts vary by $\le 0.26$ (`bare` $0.30$: $+4.41, +4.36, +4.42$; `harm_al` $0.30$: $+4.27, +4.21, +4.34$). Global simultaneous power-law fits $F_T(x)=A\max(0,x-E_g(T))^{a+1}$ give matching shifts (`bare`, $a=1.57$: $0.30:+4.27, 0.40:+2.18, 0.60:-2.21$; `harm_al`, $a=1.70$: $0.30:+4.15, 0.40:+1.93, 0.60:-2.02$; lower $a$ than Ji et al.'s $2.7$ reflects finite random-pair sampling and unconstrained $E_g(0.50)$).
- **RMSE/slope vs Ji et al. (2025) `N=2000` ($0.60\to0.30$):** `bare` (`RMSE=0.418` [$n=7$ incl. $(0,0)$] / `0.451` [$n=6$ non-ref $T$], `slope=0.927`), `harm_al` (`0.455` / `0.491`, `0.887`), `harm_loc_al` (`0.606`, `0.785`), `harm_t0rh` (`0.947`, `0.646`), `harm_t0lit` (`1.201`, `0.540`).
- **RMSE/slope vs $N=500$ `dEa_reh` ($0.60\to0.30$, melting-front-compressed):** `bare` (`1.142, 1.883`), `harm_al` (`1.038, 1.800`), `harm_loc_al` (`0.764, 1.590`), `harm_t0rh` (`0.439, 1.313`), `harm_t0lit` (`0.213, 1.100`).
- **$t_0$-invariant equilibrium check ($T=0.70, 0.60, 0.54, 0.50$):** $T\ln\tau_\alpha - \Delta E_g^{\rm bare} = 5.67, 5.65, 5.91, 5.40$; $T\ln\tau_\alpha - \Delta E_g^{\rm harm}(t_0=1) = 5.42, 5.32, 5.93, 5.40$ (flat to $\pm 0.24$, though TTS-dependent at $T\le 0.60$ and spanning a narrow range above/at $T_c$).
- **Finite-size check ($N=1000$, $n=95$ exact index-1 saddles, `badIdx=0`, `db_max=0`):**
  - $T=0.60$ ($n=14$, near-saddle soft configs, $\Delta E_{\rm med}=0.70$): $\langle\ln\nu_{\rm eff}\rangle=-1.169\pm0.217$, $\langle\ln\nu_{\rm loc}\rangle=-0.304$ (diff $-0.865$).
  - $T=0.45$ ($n=49$, $\Delta E_{\rm med}=7.71$): $\langle\ln\nu_{\rm eff}\rangle=-1.008\pm0.233$, $\langle\ln\nu_{\rm loc}\rangle=-0.088$ (diff $-0.920$).
  - $T=0.30$ ($n=32$, $\Delta E_{\rm med}=10.56$): $\langle\ln\nu_{\rm eff}\rangle=+0.388\pm0.168$, $\langle\ln\nu_{\rm loc}\rangle=+0.728$ (diff $-0.340$).
  Full-box OLS: $\ln\nu_{\rm eff}=(1.128\pm0.933)+(0.0454\pm0.0369)\Delta E+(-4.827\pm1.724)T$; local-shell OLS: $(-0.362\pm0.771)+(0.1137\pm0.0316)\Delta E+(-0.826\pm1.409)T$. See `figures/fig2_vibrational_entropy.png`.

### 4.3 Anharmonic Finite-$T$ Free-Energy Barriers (`anh_N500_cv0_clean.json`)
Stratified straight excitations ($\cos\ge 0.65$, $10$ per temperature, $38/40$ achieving `ov_min>=0.12`; `figures/fig3_anharmonic_validation.png`):

| $T$ | `n` (`ov>=0.12`) | `cage_hits` mean | $\delta F_{\rm anh}$ ALL mean±SE | median | $|\delta F|<4.5$ mean±SE (`n`) | $|\delta F|<3.5$ mean±SE (`n`) | $\kappa_{\rm BC}$ (3 exc) |
|---|---|---|---|---|---|---|---|
| 0.60 | 10 | 2.23 | $-2.319\pm0.753$ | $-1.589$ | $-1.369\pm0.483$ (8) | $-0.987\pm0.342$ (7) | $-0.05, 0.09, 0.00$ |
| 0.50 | 9 | 0.76 | $-1.168\pm0.477$ | $-1.414$ | $-1.168\pm0.477$ (9) | $-0.782\pm0.316$ (8) | $0.37, 0.02, 0.00$ |
| 0.40 | 9 | 0.01 | $+0.075\pm0.656$ | $-0.334$ | $-0.502\pm0.355$ (8) | $-0.502\pm0.355$ (8) | $-0.01, 0.18, 0.23$ |
| 0.30 | 9 | 0.00 | $-0.270\pm0.248$ | $-0.060$ | $-0.270\pm0.248$ (9) | $-0.270\pm0.248$ (9) | $0.76, 0.66, 0.40$ |

**Robustness & Direct-MD First-Passage Validation:**
- **No-wall vs cage-wall at $T=0.30$:** `s1 e=4` ($r_{\rm cage}=0.65$: $-0.053\pm0.001$; no wall: $-0.024\pm0.010$); `s2 e=15` ($r_{\rm cage}=0.65$: $-2.177\pm0.250$; no wall: $-2.177\pm0.250$, proving the $-2.18$ bypass is physical and wall-free).
- **Restraint sweeps (`N500_T0.50_s0 e=17`, $T=0.50$):** $r_{\rm cage}=0.60, 0.80, 1.10$ give $+0.166\pm0.059$, $+0.111\pm0.042$, $+0.245\pm0.015$; $R_{\rm act}=3.0, 4.5, 5.5$ give $+0.308\pm0.175$, $+0.111\pm0.042$, $+0.034\pm0.034$.
- **Direct unbiased MD first-passage rates (`direct_rate_e17.json`, $250$ trajs per $T$, `e=17`, $\Delta E=1.77$; uses `r_cage=0.65, R_active=4.0` vs prod `0.80/0.90, 4.5`):**
  Note: this measures first-passage crossing without recrossing subtraction, so it matches TST $\delta F_{\rm anh}$ (`+0.111..+0.246`) rather than $\delta F_{\rm anh}-T\ln\kappa_{\rm BC}$ (`+0.613` at $T=0.50$).
  - $T=0.35$: `28/249` crossed, $-T\ln(\Gamma_{\rm MD}/\Gamma_{\rm harm}) = +0.111\pm0.066$ (US+WHAM at $0.30\text{–}0.40$: $+0.074, +0.000$).
  - $T=0.45$: `44/250` crossed, $+0.183\pm0.068$ (US+WHAM at $0.40\text{–}0.50$: $+0.000, +0.111$).
  - $T=0.50$: `38/248` crossed, $+0.218\pm0.081$ (US+WHAM `cv=1`: $+0.232\pm0.050$, `cv=0` pilot: $+0.246\pm0.085$, prod: $+0.111\pm0.042$).
  - $T=0.60$: `62/248` crossed, $+0.296\pm0.076$ (US+WHAM `cv=0`: $+0.231\pm0.097$).
- **Note on Path CV (`anh_N500_prod.json`):** Running `cv=1` over all 50 raw excitations exposed 3 misaligned `m_sad` cases (`s_sad_hint=0.12–0.18` from Dimer drift away from unpolished NEB images) and 3 transverse escapes (`z_max≈3700`); on the clean subset (`ov>=0.12, z_max<25, 0.38<=s_sad_hint<=0.95, |dF|<4.5`), `cv=1` agrees qualitatively with `cv=0` (`T=0.30`: $-0.231\pm0.142$, $n=5$; $0.40$: $-0.207\pm0.737$, $n=7$; $0.50$: $-0.835\pm0.518$, $n=5$; $0.60$: $+0.210\pm0.659$, $n=3$).

---

## 5. Limitations and What Remains Open

1. **System size ($N=500$ primary vs $N=1000$ divergence in full-box $\ln\nu_{\rm eff}$):** While local-shell $\ln\nu_{\rm loc}$ agrees between $N=500$ and $N=1000$, full-box $\ln\nu_{\rm eff}$ shifts more steeply between $T=0.45$ and $0.30$ at $N=1000$ (`+1.40±0.29`, $n=49,32$, 2 seeds). Reaching converged full-box harmonic entropy and anharmonic spectra at $N=2000$ (matching Ji et al. 2025) remains open.
2. **Spectator cage wall at $T\ge0.50$ and straight-excitation selection in `cv=0`:** At $T=0.60$ (`cage_hits=2.23`) and $0.50$ (`0.76`), the flat-bottom wall mildly contacts diffusing spectators; curved string-like excitations ($\cos<0.65$) require converged finite-$T$ string paths (which hung in our un-capped initial test due to particle overlap and were not re-run at scale).
3. **Melting-front compression in `reheat_N500.json`:** Large reheating jumps at $T=0.30,0.35$ produced front-propagating melting, compressing `dEa_reh` to $+2.35$ (vs lit $+4.9$). Direct equilibrium MD across $T=0.45\text{–}0.40$ or small-jump reheating at $N=2000$ is needed for an internal parameter-free test of `dEg_anh` vs `dEa` on the same box.
4. **Harder/steeper interactions:** As emphasized in `arXiv:2603.05209` and `arXiv:2610.36071`, `poly-IPL10` is moderately soft; steeper potentials (hard spheres, near-jamming spheres, narrow attractive wells) may exhibit far larger entropic corrections even deep below $T_c$.

---

## 6. Reproducibility

```bash
bash submission/PC-013139/run_all.sh   # WORKERS=3 default; set WORKERS=1 for 1 core
```

Files in `submission/PC-013139/`:
- `polyipl.cpp`, `polyipl.py` (`libpolyipl.so` compiled automatically with `g++ -O3 -march=native -std=c++17 -shared -fPIC`)
- `stage1_eq_md.py` (swap-MC, CSVR-NVT MD, reheating protocol)
- `stage2_aseer_hessian.py` (periodic Voronoi ASEER, per-image-Verlet CI-NEB, recursive splitting, analytic-$\mathbf{H}\mathbf{v}$ Dimer, exact $\mathbf{LDL}^T$ Hessian & local shell)
- `stage3_anharmonic.py`, `make_stage3_jobs.py` (US+WHAM, `cv=0`/`cv=1`, Fixman factor, spectator wall, Bennett-Chandler $\kappa_{\rm BC}$)
- `direct_rate_check.py` (unbiased MD first-passage rate verification)
- `stage4_analyze.py`, `make_figures.py`
- `data/` (1.6 MB JSON datasets including `excitations_N500.json`, `excitations_N1000.json`, `anh_N500_cv0_clean.json`, `anh_N500_prod.json`, `anh_pilot_lowT.json`, `anh_pilot_cv1.json`, `direct_rate_e17.json`, `md_eq_N500.json`, `reheat_N500.json`, `eq_summary_N500.json`, `eq_summary_N1000.json`, `master_metrics_N500.json`)
- `figures/` (`fig1_spectrum_collapse.png`, `fig2_vibrational_entropy.png`, `fig3_anharmonic_validation.png`, `fig4_master_comparison.png`)
