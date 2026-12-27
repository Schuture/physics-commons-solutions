# PC-013139: Do finite-temperature free-energy barriers preserve the excitation-spectrum prediction of the glassy activation-energy change?

**Verdict:** `partial` (same-prefactor quantitative test from first-principles 3D `poly-IPL10` simulations at $N=500$ with an $N=1000$ finite-size check; single-barrier harmonic free-energy barriers underpredict the $T=0.50\to 0.30$ activation-energy change when both use the same prefactor $t_0$, anharmonic TST corrections on straight excitations narrow the gap only partially, and full $N=2000$ spectra, unrestrained finite-$T$ string barriers, melting-front-free reheating down to $T=0.30$, and committor-based dynamical recrossing near $T_c$ remain open).

---

## 1. Executive Summary

We test whether the cooling-induced shift of the local excitation spectrum in the 3D swap-equilibrated, continuously polydisperse repulsive $r^{-10}$ soft-sphere liquid (`poly-IPL10`) quantitatively reproduces the independently measured change of the structural activation energy $E_a(T; t_0) = T\ln[\tau(T)/t_0]$ when zero-temperature potential-energy barriers $\Delta E$ are replaced by finite-temperature activation free energies evaluated with the **same** prefactor $t_0$:
1. **Harmonic transition-state theory (HTST):** $\Delta F_{\rm harm}(T; t_0) = \Delta E - T\ln(\nu_{\rm eff} t_0)$ from exact full-box analytic Hessian log-determinants (Goldstone modes shifted orthogonally, exact Morse index verified).
2. **Anharmonic finite-$T$ TST:** $\Delta F_{\rm TST}(T; t_0) = \Delta F_{\rm harm}(T; t_0) + \delta F_{\rm anh}(T)$ from umbrella sampling + exact self-consistent WHAM along both the exact saddle unstable-mode projection (`cv=0`, unit Jacobian $\|\nabla s\|=1$) and the curvilinear Branduardi Path CV (`cv=1`, exact Fixman metric factor $\langle\|\nabla s\|\rangle$), cross-checked against direct unbiased MD first-passage rates, with Bennett-Chandler reactive-flux transmission $\kappa_{\rm BC}(T)$ used strictly as a diagnostic of 1D dividing-surface validity.

**Main findings across $N=500$ ($1{,}366$ exact index-1 saddles, $1{,}309$ clean excluding 4 outlier configs with $n_{\rm elem}<25$ [whose $\lambda_{\min,0}=1.15\text{–}1.63$]; $T=0.70\to 0.30$) and $N=1000$ finite-size check ($190$ exact index-1 saddles: $95$ from `s=0,1` at $T=0.60, 0.45, 0.30$ plus $95$ from fresh seeds `s=2,3` at $T=0.50, 0.30$; $1{,}556/1{,}556$ saddles verified index-1, `badIdx=0`, exact detailed-balance residual $\le 8.88\times 10^{-16}$ across the $1{,}555/1{,}556$ saddles with finite `db_err`):**

1. **Bare-barrier benchmark (with finite-size offset noted):** Using unnormalized cumulative excitation counts $F_T(\Delta E)$ averaged over $F\in[4,22]$ per $150$ probed periodic Voronoi pairs, our $N=500$ bare shift tracks Ji, Pica Ciamarra & Wyart (PNAS 2025, $N=2000$) across $T=0.60\to 0.30$ (`RMSE = 0.418` for $n=7$ incl. $(0,0)$, `RMSE = 0.451` over the 6 non-reference temperatures, zero-intercept slope `0.927`): $\Delta E_g^{\rm bare}(0.60)=-2.25\pm 0.55$, $0.54=-1.08\pm 0.50$, $0.45=+0.90\pm 0.31$, $0.40=+2.21\pm 0.28$, $0.35=+3.05\pm 0.35$, $0.30=+4.36\pm 0.59$ (ref. $T_{\rm ref}=0.50$; Ji et al. 2025: $-1.6, -0.7, +1.1, +2.1, +3.6, +4.9$). At $T=0.30$, our $N=500$ bare shift ($+4.36\pm 0.59$) sits $0.54$ below the $N=2000$ literature value ($+4.9$).
2. **At matched prefactor $t_0$, single-barrier harmonic free-energy barriers substantially underpredict the $T=0.50\to 0.30$ activation-energy change:**
   - Because changing $t_0\to\alpha t_0$ shifts **both** $E_a(T; t_0)=T\ln[\tau(T)/t_0]$ and $\Delta F_{\rm harm}(T; t_0) = -T\ln[\Gamma_{\rm harm}(T) t_0]$ by $-T\ln\alpha$, the discrepancy $\Delta E_g^{\rm FT}(T_1, T_2; t_0) - \Delta E_a(T_1, T_2; t_0)$ is **strictly independent of $t_0$** provided both sides use the **same** $t_0$.
   - **Matched macroscopic prefactor $t_0 = t_0^{\rm lit}$** ($\ln t_0^{\rm lit} = -7.58$, corresponding to $t_0^{\rm lit} = 2.7\times 10^{-5}\tau_{\rm on}$ with $\tau_{\rm on}\simeq 18.9$ from Ciamarra et al. 2024): Ji et al.'s $+4.9$ bare shift matches their activation-energy change $\Delta E_a^{\rm lit}(0.30, 0.50; t_0^{\rm lit})\simeq +4.9$. Setting this against our single-barrier harmonic shift with the **same** $t_0^{\rm lit}$ gives **$+2.61\pm 0.63$ vs $+4.9$** — a shortfall of **$-2.29$** (`RMSE = 1.201` [$n=7$] / `1.297` [$n=6$ non-ref $T$], zero-intercept slope `0.540` across $T=0.60\to 0.30$).
   - **Equivalently, matched single-barrier clock $t_0 = t_0^{\rm ref} = 1/\nu_{\rm ref} = 1/0.6533 \approx 1.531$** ($\ln t_0^{\rm ref} = +0.426$, where $\nu_{\rm ref} = \mathrm{median}(\nu_{\rm eff}(0.50)) = e^{-0.426} = 0.653$): converting Ji et al.'s $\Delta E_a^{\rm lit}$ from $t_0^{\rm lit}$ to $t_0^{\rm ref}$ shifts $+4.9$ to **$+6.50$** ($4.9 - 0.20(-7.58 - 0.426) = 6.501$), to be set against our harmonic shift **$+4.21\pm 0.63$** — the **exact same** shortfall of **$-2.29$** and identical `RMSE = 1.201` [$n=7$] / `1.297` [$n=6$].
   - **Exact 3-term decomposition of the $-2.29$ shortfall ($T=0.30$ vs $0.50$, $t_0$-invariant):**
     $$-2.291 = \underbrace{-1.601}_{\text{prefactor gap }8.01\,k_B} \;+\; \underbrace{(-0.145)}_{\text{intrinsic }\Delta S_{\rm vib}(T,\Delta E)} \;+\; \underbrace{(-0.545\pm 0.59)}_{N=500\text{ vs }N=2000\text{ bare}}.$$
     The dominant contribution ($-1.60$) comes from the **prefactor entropy gap**: single-barrier Vineyard attempt frequencies $\nu_{\rm eff}\approx 0.65$–$0.75$ ($\tau_{\rm vib}\sim 1.3$–$1.5$) are 2–3 orders of magnitude slower than $(t_0^{\rm lit})^{-1}\approx 1960$ ($\ln(\nu_{\rm ref} t_0^{\rm lit}) = -8.01\,k_B$; or $(t_0^{\rm reh})^{-1}\approx 170$, $\sim 5.6\,k_B$ in $N=500$ reheating). While the *variation* of $\ln\nu_{\rm eff}$ with $(T,\Delta E)$ at $N=500$ (Meyer-Neldel 2D OLS on $n=1{,}366$ all: $\ln\nu_{\rm eff} = (-0.876\pm 0.240) + (0.0762\pm 0.0106)\Delta E + (-0.163\pm 0.371)T$; clean $n=1{,}309$: $a_{\Delta E}=0.0774\pm 0.0110$, $a_T=-0.088\pm 0.377$) perturbs the bare shift only slightly ($+4.21$ vs $+4.36$, $-0.15$), single-barrier harmonic vibrations do **not** generate the $\sim 8.0\,k_B$ macroscopic activation entropy (which would require an additional combinatorial/pathway-multiplicity factor $M \sim e^{8}\approx 3\times 10^3$, such as $2^{n_0}$ discussed in `arXiv:2603.05209`, to reconcile $\Gamma_{\rm harm}$ with $\tau^{-1}$).
   - **Internal $N=500$ reheating comparison (affected by melting fronts):** At the matched $N=500$ reheating prefactor $t_0^{\rm reh}=5.87\times 10^{-3}$ ($\ln t_0^{\rm reh}=-5.138\pm 0.314$), our harmonic shift is $+3.10\pm 0.63$ against our measured reheating $\Delta E_a^{\rm reh}(0.30,0.50)=+2.35\pm 0.13$. However, as quantified in Sec. 4.1, our large-jump reheating runs at $T=0.30, 0.35$ suffer front-propagating melting (compressed KWW exponents $\beta_{\rm reh}=2.45\text{–}2.84$ at $T=0.30$, $Q_{\rm end}=0.001\text{–}0.007$), which artificially depresses $\Delta E_a^{\rm reh}$ relative to the $N=2000$ literature value ($+5.39$ when converted to $t_0^{\rm reh}$).
   - **Core vs far-field entropy & $N=1000$ finite-size check:** At $N=500$, the localized fixed-boundary core shell ($R=3.5$) shifts significantly on cooling ($\ln\nu_{\rm loc} = (-0.153\pm 0.192) + (0.0718\pm 0.0087)\Delta E + (-0.891\pm 0.297)T$), lowering the $0.50\to 0.30$ shift further (`+2.20±0.58` at $t_0^{\rm lit}$), while the far-field elastic medium compensates at $N=500$. Extending the **$N=1000$** check with 2 fresh seeds (`s=2,3`) at $T=0.50$ and $0.30$ (`n1000_check.py`, `data/excitations_N1000_t050_t030.json`, pooling to $n=190$ exact index-1 saddles) confirms that the single-barrier Vineyard frequency and its $\sim 8.0\,k_B$ prefactor gap are robust with system size: median $\ln\nu_{\rm eff} = -0.401$ ($\nu_{\rm eff}=0.669$) at $T=0.50$ ($n=48$, mean $-0.192\pm 0.228$, vs $N=500$ median $-0.426$, mean $-0.295\pm 0.108$) and $+0.012$ at $T=0.30$ ($n=79$, 4 seeds, mean $+0.088\pm 0.111$, vs $N=500$ median $+0.024$, mean $-0.125\pm 0.099$). The apparent steep 2-seed $N=1000$ slope ($a_T=-4.83\pm 1.72$, driven by a soft `IS_0` mode $\lambda_{\min,0}=0.325$ in `T=0.45 s=1`) moderates to $a_T = -1.61\pm 1.20$ across the pooled $n=190$ set ($a_{\Delta E}=0.066\pm 0.026$), and $\Delta E_g^{\rm harm}(t_0^{\rm lit})$ at $N=1000$ still lies $1.86$ below bare $\Delta E_g^{\rm bare}$ from $T=0.50\to 0.30$ (vs $1.75$ below bare at $N=500$), although converged bare/harmonic spectra at $N=2000$ remain open.
3. **Anharmonic finite-$T$ TST corrections partially narrow the same-$t_0$ shortfall, while 1D single-saddle TST breaks down near $T_c$ (no recrossing-corrected shift claimed):**
   - **Deeply glassy regime ($T=0.30$, far below $T_c\approx 0.51\text{–}0.54$):** Anharmonic corrections on straight excitations (`cv=0`, $n=9/10$ with `ov_min>=0.12`, essentially zero spectator cage-wall hits) are small: $\delta F_{\rm anh} = -0.270\pm 0.248$ (mean), $-0.060$ (median); 8/9 barriers lie within $[-0.35, +0.32]$ of HTST, while 1/9 (`s2 e=15`, $\Delta E=8.97$) exhibits a genuine wall-independent thermal bypass ($\delta F_{\rm anh}=-2.177\pm 0.250$).
   - **Approaching/crossing $T_c$ ($T=0.40\to 0.50\to 0.60$):** Negative anharmonic barrier lowering grows via lower-free-energy bypasses ($F_{\rm peak}<\Delta E$): $|\delta F|<4.5$ means $-0.270\pm 0.248$ ($0.30$), $-0.502\pm 0.355$ ($0.40$), $-1.168\pm 0.477$ ($0.50$), $-1.369\pm 0.483$ ($0.60$); all `ov_min>=0.12` medians $-0.060, -0.334, -1.414, -1.589$; all `ov_min>=0.12` means $-0.270, +0.075, -1.168, -2.319$.
   - **Net same-$t_0$ anharmonic TST shift ($T=0.50\to 0.30$):** Adding the $t_0$-independent anharmonic TST shift $\delta\bar{F}_{\rm anh}(0.30) - \delta\bar{F}_{\rm anh}(0.50) = +0.90\pm 0.54$ (mean, $n=9,9$; bootstrap 68% CI $[+0.40, +1.40]$) to $+1.35$ (median; bootstrap 68% CI $[+0.21, +1.53]$) raises the $T=0.50\to 0.30$ shift at $t_0^{\rm lit}$ from $+2.61$ to **$+3.51\pm 0.83$ (mean) / $+3.96$ (median)** — i.e., **about $+3.5$ to $+4.0$** against Ji et al.'s $+4.9$ (equivalently, at $t_0^{\rm ref}=1/0.653$, from $+4.21$ to **$+5.11\pm 0.83$ / $+5.56$** against the converted $+6.50$; and at $t_0^{\rm reh}$, from $+3.10$ to **$+4.00\pm 0.83$ / $+4.45$** against the melting-front-depressed $+2.35\pm 0.13$). Under a stricter $|\delta F|<3.5$ trim, this drops to $+3.12\pm 0.75$ at $t_0^{\rm lit}$ (or $+3.45\pm 0.81$ mean / $+3.54$ median if the borderline `ov_min=0.119` excitation at $T=0.50$ is included). Thus anharmonic TST partially recovers the harmonic shortfall but still sits $\sim 0.9\text{–}1.4$ below $+4.9$ (or $+6.50$ at $t_0^{\rm ref}$), with substantial finite-size and small-sample uncertainties.
   - **Dynamical recrossing ($\kappa_{\rm BC}$) diagnostic — no recrossing-corrected shift reported:** On the 3 excitations per temperature originally tested with 1D linear-CV Bennett-Chandler reactive flux, $\kappa_{\rm BC} = 0.76, 0.66, 0.40$ at $T=0.30$, but collapses to $0.37, 0.02, 0.00$ at $T=0.50$ (and negative/near-zero values at $T=0.40, 0.60$), for which individual $-T\ln\kappa_{\rm BC}$ values are very large (`+2.06`) or undefined ($\kappa \le 0$). A dedicated follow-up diagnostic (`bc_diagnostic.py`, `data/bc_diagnostic_N500.json`, $n_{\rm traj}=150$ across all 6 originally tested excitations at $T=0.30, 0.50$ plus `T0.50_s0 e=3, 4`) confirms both that unprojected umbrella-window initialization in `stage3_anharmonic.py` biased $\kappa(0^+)<1$ (under exact on-surface $s(0)=s_{\rm pmf}$ projection, all three $T=0.30$ excitations recover clean plateaus $\kappa_{\rm BC}=0.83\pm 0.05$, $0.95\pm 0.02$, $0.75\pm 0.07$, adding only $+0.02\text{–}+0.09$) and that, **even with exact on-surface projection**, 3 of 5 tested excitations at $T=0.50$ (including both the original $0.02$ and $0.00$ cases) still collapse near/below zero (`s0 e=3`: $+0.11\pm 0.06$ at $s_{\rm pmf}$, $-0.24\pm 0.20$ at $s_{\rm hint}$; `s1 e=12`: $+0.14\pm 0.12$ at $s_{\rm pmf}$, $+0.04\pm 0.08$ at $s_{\rm hint}$; `s0 e=31`: $-0.01\pm 0.09$ at $s_{\rm pmf}$, $0.000$ at $s_{\rm hint}$; vs `s0 e=17`: $+0.62\pm 0.07$, `s0 e=4`: $+0.21\pm 0.14$). We therefore report **no** recrossing-corrected barrier shift and treat $\kappa_{\rm BC}$ solely as evidence that 1D linear dividing surfaces break down near $T_c$.

---

## 2. Literature Triage & Closest Prior Work

All quoted sources were opened directly as arXiv LaTeX sources:
- **Posed source:** M. Pica Ciamarra, *The Glass Transition: From Competing Theories to Discriminating Tests*, Appl. Phys. Lett. **129**, 160502 (2026) [`doi:10.1063/5.0358961`, `arXiv:2610.36071`]. Explicitly states that the excitation-spectrum correspondence $E_a(T_1)-E_a(T_2)\simeq E_g(T_1)-E_g(T_2)$ holds for inherent-structure potential-energy barriers in `poly-IPL10`, and asks whether finite-$T$ excitation spectra preserve it when entropic contributions enter.
- **Survey source:** M. Pica Ciamarra, J. C. Dyre, E. Lerner, and M. Wyart, *Theories of the Glass Transition Based on Local Excitations*, `arXiv:2603.05209` (Mar 2026), Sec. XIII.3 (*Energy vs. Free-Energy Landscapes*). Calls for finite-$T$ rare-event barrier calculations (path sampling / string methods) and notes in Sec. VIII.5 that sequential pathway multiplicity $n_0\ln 2$ may govern activation entropy $S_a$.
- **Model & baseline papers:**
  - E. Lerner, *Mechanical properties of simple computer glasses*, J. Non-Cryst. Solids **522**, 119570 (2019) [`arXiv:1902.08991`]: defines the `POLY` ($r^{-10}$) model ($C^3$-smoothing coefficients $c_{2\ell}$, $x_c=1.4$, $n_a=0.1$, $\rho=0.58$; uses $\sigma_{\max}=2.22$, whereas Ciamarra et al. 2024 and Ji et al. 2025 write $2.2$).
  - M. Pica Ciamarra, W. Ji, and M. Wyart, *Local vs. cooperative: Unraveling glass transition mechanisms with SEER*, PNAS **121**, e2400611121 (2024) [`arXiv:2302.05150`]: introduces SEER and flash-reheating $E_a(T)$ measurement in `poly-IPL10` ($N=2000$, $T_{\rm on}\simeq 0.7$, $T_c\in[0.51,0.54]$, $t_0=(2.7\pm 1.3)\times 10^{-5}\tau_{\rm on}$, $E_a(0.50)\simeq 9.4$, $\beta\simeq 0.52$).
  - W. Ji, M. Pica Ciamarra, and M. Wyart, *The role of excitations in supercooled liquids: Density, geometry, and relaxation dynamics*, PNAS **122**, e2416800122 (2025) [`arXiv:2405.00788`]: introduces ASEER (pushing Voronoi neighbor pairs apart with a spring), yielding $N(E)\approx g_1(E-E_g)^{2.7\pm 0.1}$ and the bare shift $E_g(T)-E_g(0.50)$ matching their macroscopic-$t_0^{\rm lit}$ activation-energy change $E_a(T)-E_a(0.50)$ (read from Fig. 1c,d of `2405.00788/FF1_new.pdf`).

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

### 3.2 Exact Vineyard HTST & Same-Prefactor ($t_0$-Invariant) Comparison
For each elementary transition $\mathrm{IS}_0\to\mathrm{IS}^*$, the analytic Hessian $\mathbf{H}$ is evaluated at $\mathrm{IS}_0$, the index-1 saddle, and (for detailed balance) $\mathrm{IS}^*$. The 3 exact translational Goldstone modes $\mathbf{u}_\alpha = N^{-1/2}\mathbf{e}_\alpha$ are shifted by $\mathbf{H}_{\rm shift}=\mathbf{H}+\mu\sum_\alpha\mathbf{u}_\alpha\mathbf{u}_\alpha^T$ ($\mu=100.0$), preserving all $3N-3$ vibrational eigenvalues identically. Using Bunch-Kaufman $\mathbf{LDL}^T$ factorization (`scipy.linalg.ldl`), we verify exact Morse indices ($n_-=0, n_0=0$ at $\mathrm{IS}_0$; $n_-=1, n_0=0$ at saddle) and extract $\ln|\det'\mathbf{H}|=\ln|\det\mathbf{H}_{\rm shift}|-3\ln\mu$ plus the unstable eigenvalue $\lambda_0<0$ from the exact analytic $\mathbf{H}\mathbf{v}_0$ Rayleigh quotient:
$$\nu_{\rm eff} = \frac{1}{2\pi}\frac{\prod_{k=1}^{3N-3}\sqrt{\lambda_k^{\rm IS}}}{\prod_{k=1}^{3N-4}\sqrt{\lambda_k^{\rm sad}}}, \qquad \Gamma_{\rm harm}(T) = \nu_{\rm eff}\,e^{-\Delta E/T}.$$
Detailed balance requires $\ln\nu_{\rm eff,f} - \ln\nu_{\rm eff,b} = \tfrac{1}{2}(\ln\det'\mathbf{H}_{\rm IS_0}-\ln\det'\mathbf{H}_{\rm IS^*})$; across the $1{,}555/1{,}556$ saddles with finite `db_err` ($1{,}365$ in `N=500`, $190$ in `N=1000`), the maximum residual is $8.88\times 10^{-16}$. We also evaluate a fixed-boundary localized shell Hessian $\nu_{\rm loc}$ over particles within $R=3.5$ of the most-moving core particle (plus any particle moving $>0.05$) to separate core from far-field elastic entropy.

**Exact same-$t_0$ requirement:** Writing both the macroscopic structural relaxation time $\tau(T)$ and the single-excitation rate $\Gamma(T)$ with a common attempt timescale $t_0$,
$$E_a(T; t_0) = T\ln\!\frac{\tau(T)}{t_0}, \qquad \Delta F(T; t_0) = -T\ln\!\bigl(\Gamma(T)\,t_0\bigr),$$
gives for harmonic TST $\Delta F_{\rm harm}(T; t_0) = \Delta E - T\ln(\nu_{\rm eff} t_0)$. Changing $t_0\to\alpha t_0$ shifts **both** $E_a(T; t_0)$ and the excitation-spectrum scale $E_g^{\rm FT}(T; t_0)$ by $-T\ln\alpha$, so their discrepancy across any two temperatures $T_1, T_2$,
$$\mathcal{D}(T_1, T_2) \equiv \bigl[E_g^{\rm FT}(T_1; t_0) - E_g^{\rm FT}(T_2; t_0)\bigr] - \bigl[E_a(T_1; t_0) - E_a(T_2; t_0)\bigr] = -\Bigl\{T_1\ln\bigl[\tau(T_1)\Gamma_g(T_1)\bigr] - T_2\ln\bigl[\tau(T_2)\Gamma_g(T_2)\bigr]\Bigr\},$$
is **strictly invariant to $t_0$** provided both sides use the **same** $t_0$. Conversely, comparing $\Delta F_{\rm harm}(T; t_0^{\rm ref})$ (using $t_0^{\rm ref}=1/\nu_{\rm ref}$) against $E_a(T; t_0^{\rm lit})$ without converting $E_a$ to $t_0^{\rm ref}$ mixes prefactors and introduces an arbitrary offset $(T_1-T_2)\ln(\nu_{\rm ref} t_0^{\rm lit}) = +1.601$ at $T_1=0.30, T_2=0.50$ (equivalent to postulating an extra $T$-independent combinatorial multiplicity $M = (\nu_{\rm ref} t_0^{\rm lit})^{-1} \approx 3.0\times 10^3$, i.e. $S_{\rm mult} \approx 8.01\,k_B$). All comparisons below strictly match $t_0$ on both sides.

### 3.3 Exact Anharmonic TST, WHAM, Path CV, and Direct-MD Verification
Along a reaction coordinate $s(\mathbf{r})$ with unit-mass TST dividing surface $s=s^\ddagger$:
$$\Gamma_{\rm TST}(T) = \sqrt{\frac{T}{2\pi}}\,\frac{\langle\|\nabla s\|\rangle_{s=s^\ddagger}\,e^{-F(s^\ddagger)/T}}{\int_{s<s^\ddagger}e^{-F(s)/T}\,ds}, \qquad \delta F_{\rm anh}(T)\equiv \Delta F_{\rm TST}(T; t_0)-\Delta F_{\rm harm}(T; t_0)=-T\ln\!\frac{\Gamma_{\rm TST}(T)}{\Gamma_{\rm harm}(T)}.$$
Crucially, $\delta F_{\rm anh}(T)$ is **strictly independent of $t_0$ and $2\pi$** and vanishes as $T\to 0$. We implement two CVs:
- `cv=0` (primary, straight/moderately curved excitations $\cos(\mathbf{v}_0,\text{chord})\ge 0.65$): linear projection $s=(\mathbf{r}-\mathbf{r}_{\rm IS})\cdot\hat{\mathbf{v}}_0$, which is translation-invariant and has exact $\|\nabla s\|\equiv 1$.
- `cv=1` (curved excitations validation): Branduardi-Gervasio-Parrinello smooth MEP Path CV on active particles ($R_{\rm act}=4.0$ or $\max|\Delta\mathbf{r}_i|>0.08$) with exact analytic $\langle\|\nabla s\|\rangle$ Fixman factor.

Spectator particles outside $R_{\rm act}$ ($4.5$ in production) experience a flat-bottom cage wall $\tfrac{1}{2}k_{\rm cage}\max(0,|\mathbf{r}_i-\mathbf{r}_{i,\rm IS}|-r_{\rm cage})^2$ ($k_{\rm cage}=50$; $r_{\rm cage}=0.90, 0.80, 0.65, 0.65$ at $T=0.60, 0.50, 0.40, 0.30$) to suppress unrelated distant relaxation hops while leaving normal intra-cage vibrations unperturbed. Self-consistent WHAM reconstructs $F(s)$ from $22$–$36$ windows; split-half errors and minimum adjacent-window overlaps `ov_min` are tracked for every run.

### 3.4 Code Validation Tests
- Brute-force vs cell/Verlet energy & force: $|\Delta E|=4.5\times 10^{-13}$ ($N=500$), $1.5\times 10^{-11}$ ($N=1000$); $\max|\Delta F|=1.4\times 10^{-13}$.
- Exact analytic $\mathbf{H}\mathbf{v}$ vs dense $\mathbf{H}\mathbf{v}$: $1.4\times 10^{-14}$; IS Goldstone modes: $[-2.8,-1.0,+1.4]\times 10^{-13}$; central finite-difference force/Hessian ($\varepsilon=10^{-6}$): $8.0\times 10^{-7}$ / $3.2\times 10^{-7}$.
- `ldl_inertia_logdet` vs dense `eigvalsh` ($N=30$, index 1): exact inertia `(1,0,89)`, $|\Delta\ln|\det'||=2.3\times 10^{-13}$.
- WHAM + TST rate vs exact 1D quartic double-well quadrature ($\Delta E=4, T=0.5$): $\ln\Gamma=-8.1470$ vs exact $-8.1328$ ($\delta F_{\rm anh}=+0.0210$ vs exact $+0.0139$, `ov=0.558`).
- End-to-end 3D harmonic limit (`N500_T0.50_s0 e=17`, $\Delta E=1.77$): at $T=0.05$, `cv=0` gives $\delta F_{\rm anh}=+0.015\pm 0.000$ (`ov_min=0.310`) and `cv=1` gives $+0.019\pm 0.000$ (`ov_min=0.449`); `e=11` ($\Delta E=7.42$) at $T=0.10$ gives $-0.021\pm 0.019$ (`ov_min=0.242`) (the $T=0.05$ pilot point on `e=11`, $-0.027\pm 0.035$, had `ov_min=0.000` and is not relied upon).
- `cv=0` vs `cv=1` cross-check (`e=17`): $T=0.05$ (`+0.015` vs `+0.019`), $0.20$ (`+0.079±0.051` vs `+0.086±0.055`), $0.50$ (`+0.246±0.085` pilot / `+0.111±0.042` prod vs `+0.232±0.050`).

---

## 4. Results

### 4.1 Equilibration, Relaxation Times $\tau_\alpha(T)$, and Reheating $E_a(T)$
Swap-MC ($p_{\rm swap}=0.2$) achieves $11.5$–$16.6\%$ swap acceptance across $T=0.70\to 0.30$ ($N=500$, `s3-5` stored in `eq_summary_N500.json`; `s0-3` IS energies in `excitations_N500.json` below) and $11.7$–$15.5\%$ at $N=1000$ (`eq_summary_N1000.json`), with stationary $e_{\rm IS}$ between first and second halves (all $\pm$ uncertainties in Table 4.1 are standard errors; $\Delta E_a^{\rm reh}$ SEs use the full joint-fit covariance matrix):

| $T$ | $e_{\rm IS}$ ($N=500$, `s0-3`) | $e_{\rm IS}$ ($N=1000$, `s0-1`) | $\tau_\alpha$ ($N=500$, direct / TTS $\beta=0.52$) | free $\beta$ | $E_a^{\rm reh}$ (shared $\ln t_0=-5.138$) | $\Delta E_a^{\rm reh}$ (vs $0.50$) | Reheat $\beta_{\rm reh}$ range |
|---|---|---|---|---|---|---|---|
| 0.70 | $5.0782\pm 0.0135$ | — | $19.8$ / $18.8$ | 0.72 | — | — | — |
| 0.65 | $5.0653\pm 0.0094$ (`s3-5`) | — | $42.8$ / $48.0$ | 0.55 | $5.77\pm 0.22$ | $-1.78\pm 0.09$ | $0.42\text{–}0.87$ |
| 0.60 | $5.0190\pm 0.0069$ | $5.0585\pm 0.0031$ | — / $290$ (RH: $332$) | 0.83 | $6.59\pm 0.22$ | $-0.96\pm 0.10$ | $0.57\text{–}0.92$ |
| 0.54 | $4.9643\pm 0.0061$ | — | — / $7{,}768$ | 0.49 | $7.07\pm 0.22$ | $-0.48\pm 0.10$ | $0.67\text{–}1.65$ |
| 0.50 | $4.9400\pm 0.0094$ | — | — / $49{,}546$ | 0.59 | $7.55\pm 0.22$ | $0.00$ | $0.83\text{–}1.31$ |
| 0.45 | $4.9047\pm 0.0119$ | $4.9679\pm 0.0179$ | — | — | $7.88\pm 0.23$ | $+0.33\pm 0.09$ | $1.40\text{–}1.77$ |
| 0.40 | $4.8546\pm 0.0051$ | — | — | — | $8.71\pm 0.25$ | $+1.16\pm 0.10$ | $1.64\text{–}2.67$ |
| 0.35 | $4.8078\pm 0.0122$ | — | — | — | $9.31\pm 0.27$ | $+1.76\pm 0.11$ | $1.92\text{–}2.78$ |
| 0.30 | $4.7678\pm 0.0063$ | $4.8367\pm 0.0051$ | — | — | $9.90\pm 0.29$ | $+2.35\pm 0.13$ | $2.45\text{–}2.84$ |

*Melting-front bias in `reheat_N500.json`:* Fitting $Q_{\rm avg}(t)=A\exp[-(t/\tau)^{\beta_{\rm reh}}]$ ($t\ge 2.0$) to the reheating curves quantifies a sharp crossover from stretched relaxation ($\beta_{\rm reh}=0.42\text{–}0.92$) at $T_{\rm par}\ge 0.60$ to strongly compressed, Avrami-like front-propagating melting ($\beta_{\rm reh}=1.92\text{–}2.84$, $Q_{\rm end}=0.001\text{–}0.007$, $\tau_{1/e}/\tau_{1/2}=1.23\text{–}1.51$) at $T_{\rm par}=0.35\to 0.75\text{–}1.00$ and $0.30\to 0.80\text{–}1.05$. This melting-front shortcut compresses $\Delta E_a^{\rm reh}(0.30,0.50)$ down to $+2.35\pm 0.13$ (and $+2.24$ using $\tau_{1/2}$), far below the $N=2000$ literature value ($+4.9$ at $t_0^{\rm lit}$, or $+5.39$ converted to $t_0^{\rm reh}$). Consequently, our internal $N=500$ reheating comparison ($+3.10\pm 0.63$ harmonic against $+2.35\pm 0.13$) cannot be treated as an unbiased reference at $T\le 0.40$.

### 4.2 Bare vs Harmonic Excitation-Spectrum Shifts at Matched Prefactor $t_0$ ($N=500$, $1{,}309$ clean saddles)
Unnormalized cumulative count $F_T(x)$ averaged over $F\in[4,22]$ per $150$ probed Voronoi pairs (seed-bootstrap SE, $n_{\rm boot}=500$, $T_{\rm ref}=0.50$; see `figures/fig1_spectrum_collapse.png` and `figures/fig4_master_comparison.png`):

| $T$ | $\Delta E_g^{\rm bare}$ ($N=500$) | $\Delta E_a^{\rm lit}(t_0^{\rm lit})$ | $\Delta E_g^{\rm harm}(t_0^{\rm lit})$ | $\Delta E_a^{\rm lit}\!\to\!t_0^{\rm ref}$ | $\Delta E_g^{\rm harm}(t_0^{\rm ref})$ | $t_0$-inv. diff (`harm - lit`) | $\Delta E_a^{\rm reh}(t_0^{\rm reh})$* | $\Delta E_g^{\rm harm}(t_0^{\rm reh})$ | $\langle\ln\nu_{\rm eff}\rangle$ | $\langle\ln\nu_{\rm loc}\rangle$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.70 | $-3.58\pm 0.25$ | — | $-2.01\pm 0.30$ | — | $-3.61\pm 0.30$ | — | — | $-2.50\pm 0.30$ | $-0.57$ | $-0.29$ |
| 0.60 | $-2.25\pm 0.55$ | $-1.60$ | $-1.36\pm 0.52$ | $-2.40$ | $-2.16\pm 0.52$ | $+0.24$ | $-0.96\pm 0.10$ | $-1.60\pm 0.52$ | $-0.80$ | $-0.47$ |
| 0.54 | $-1.08\pm 0.50$ | $-0.70$ | $-0.76\pm 0.67$ | $-1.02$ | $-1.08\pm 0.67$ | $-0.06$ | $-0.48\pm 0.10$ | $-0.85\pm 0.67$ | $-0.24$ | $-0.03$ |
| 0.50 | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $-0.30$ | $+0.00$ |
| 0.45 | $+0.90\pm 0.31$ | $+1.10$ | $+0.45\pm 0.41$ | $+1.50$ | $+0.85\pm 0.41$ | $-0.65$ | $+0.33\pm 0.09$ | $+0.58\pm 0.41$ | $-0.39$ | $-0.02$ |
| 0.40 | $+2.21\pm 0.28$ | $+2.10$ | $+1.14\pm 0.35$ | $+2.90$ | $+1.94\pm 0.35$ | $-0.96$ | $+1.16\pm 0.10$ | $+1.39\pm 0.35$ | $+0.04$ | $+0.30$ |
| 0.35 | $+3.05\pm 0.35$ | $+3.60$ | $+1.74\pm 0.41$ | $+4.80$ | $+2.94\pm 0.41$ | $-1.86$ | $+1.76\pm 0.11$ | $+2.11\pm 0.41$ | $-0.11$ | $+0.36$ |
| 0.30 | $+4.36\pm 0.59$ | $+4.90$ | $+2.61\pm 0.63$ | $+6.50$ | $+4.21\pm 0.63$ | $-2.29$ | $+2.35\pm 0.13$ | $+3.10\pm 0.63$ | $-0.12$ | $+0.43$ |

*\*Melting-front-affected at $T\le 0.40$ ($\beta_{\rm reh}=1.6\text{–}2.8$); local-shell medians of $\ln\nu_{\rm loc}$ are $-0.22, -0.53, -0.07, +0.00, -0.07, +0.33, +0.28, +0.44$ (shifting $\Delta E_g^{\rm harm,loc}(0.30)$ to $+2.20\pm 0.58$ at $t_0^{\rm lit}$ and $+3.72\pm 0.58$ at $t_0 = 1/\nu_{\rm loc,ref}$).*

- **Same-$t_0$ RMSE & slope metrics across $T=0.60\to 0.30$ ($n=7$ incl. $(0,0)$ / $n=6$ non-ref $T$):**
  - `bare` vs Ji et al. bare ($N=2000$): `RMSE = 0.418 / 0.451`, `slope = 0.927`.
  - `harm(t0_lit)` vs Ji et al. $\Delta E_a^{\rm lit}(t_0^{\rm lit})$: **`RMSE = 1.201 / 1.297`, `slope = 0.540`**.
  - `harm(t0_ref)` vs Ji et al. $\Delta E_a^{\rm lit}\!\to\!t_0^{\rm ref}$: **`RMSE = 1.201 / 1.297`, `slope = 0.661`** (identical RMSE because every temperature residual is strictly $t_0$-invariant).
  - `harm(t0_reh)` vs internal $N=500$ $\Delta E_a^{\rm reh}(t_0^{\rm reh})$ (front-affected): `RMSE = 0.439 / 0.474`, `slope = 1.313` (`+3.10±0.63` vs `+2.35±0.13` at $T=0.30$; vs Ji et al. converted to $t_0^{\rm reh}$ [`+5.39`]: `RMSE = 1.201 / 1.297`, `slope = 0.585`).
- **Robustness & sensitivity checks at matched $t_0^{\rm lit}$ ($T=0.30$ vs $0.50$):**
  - *Published $t_0^{\rm lit}$ uncertainty:* Varying $t_0^{\rm lit} = (2.7\pm 1.3)\times 10^{-5}\tau_{\rm on}$ over $\tau_{\rm on}\in[18.9, 19.8]$ ($\ln t_0^{\rm lit}\in[-8.24, -7.14]$) shifts $\Delta E_g^{\rm harm}(0.30; t_0^{\rm lit})$ only over $[+2.48, +2.70]$ (shortfall $-2.42$ to $-2.20$, equivalently $+6.63$ to $+6.41$ vs $+4.21$ at $t_0^{\rm ref}$) — negligible compared to the $-2.29$ shortfall.
  - *$F$-window & parametric power-law fit:* Across $F\in[2,12]$, $[4,22]$, and $[8,30]$, $\Delta E_g^{\rm harm}(0.30; t_0^{\rm lit}) = +2.67, +2.61, +2.74$ (bare: $+4.41, +4.36, +4.42$; `harm(t0_ref)`: $+4.27, +4.21, +4.34$). Global simultaneous horizontal power-law fits $x_T(F) = E_g(T) + (F/A)^{1/(a+1)}$ on $F\in[4,22]$ ($a=1.14$, RMS $0.19$) reproduce the exact same shifts (`+2.61` at $t_0^{\rm lit}$, `+4.21` at $t_0^{\rm ref}$).
  - *Outlier-config check:* Retaining all 32 configs (including the 4 $n_{\rm elem}<25$ configs at $T\ge 0.50$) leaves $T=0.30$ unchanged (`bare +4.35`, `harm(t0_lit) +2.61`), shifting only $T=0.60, 0.70$ (`harm(t0_lit)` at $0.60$: $-0.39$ vs $-1.36$).
- **$t_0$-invariant equilibrium MD check above/at $T_c$ ($T=0.70, 0.60, 0.54, 0.50$):** Using KWW TTS ($\beta=0.52$) relaxation times from `md_eq_N500.json`, $T\ln\tau_\alpha^{\rm TTS} - \Delta E_g^{\rm harm}(t_0=1) = 5.58, 5.52, 5.90, 5.41$ (equivalently at $t_0^{\rm lit}$, $\Delta E_a^{\rm eq,TTS} = -1.84, -1.25, -0.26, 0.00$ vs $\Delta E_g^{\rm harm}(t_0^{\rm lit}) = -2.01, -1.36, -0.76, 0.00$, residuals $-0.18, -0.11, -0.49, 0.00$). Thus harmonic TST is consistent with equilibrium MD above $T_c$ (within TTS and statistical uncertainties), whereas the large $-2.29$ shortfall develops on cooling deep below $T_c$ ($T=0.50\to 0.30$).
- **Finite-size check ($N=1000$, pooled $n=190$ exact index-1 saddles across `excitations_N1000.json` [`s=0,1`] and `excitations_N1000_t050_t030.json` [`s=2,3`], `badIdx=0`, `db_max=0`):**
  - $T=0.60$ ($n=14$, 2 seeds, $\Delta E_{\rm med}=0.70$): $\langle\ln\nu_{\rm eff}\rangle=-1.169\pm 0.217$, $\langle\ln\nu_{\rm loc}\rangle=-0.304\pm 0.220$ (diff $-0.865$).
  - $T=0.50$ ($n=48$, 2 fresh seeds `s=2,3`, $\Delta E_{\rm med}=6.13$): $\langle\ln\nu_{\rm eff}\rangle=-0.192\pm 0.228$ (median $-0.401$, matching $N=500$'s $-0.426$), $\langle\ln\nu_{\rm loc}\rangle=+0.185\pm 0.149$ (diff $-0.377$).
  - $T=0.45$ ($n=49$, 2 seeds `s=0,1`, $\Delta E_{\rm med}=7.71$): $\langle\ln\nu_{\rm eff}\rangle=-1.008\pm 0.233$ (`s=0`: $-0.559\pm 0.273$, $\lambda_{\min,0}=1.753$; `s=1`: $-1.607\pm 0.371$, soft mode $\lambda_{\min,0}=0.325$), $\langle\ln\nu_{\rm loc}\rangle=-0.088\pm 0.193$ (diff $-0.920$).
  - $T=0.30$ ($n=79$, 4 seeds `s=0..3`, $\Delta E_{\rm med}=10.98$): $\langle\ln\nu_{\rm eff}\rangle=+0.088\pm 0.111$ (median $+0.012$, matching $N=500$'s $+0.024$; seed means $+0.451, +0.308, -0.343, +0.189$), $\langle\ln\nu_{\rm loc}\rangle=+0.576\pm 0.100$ (diff $-0.488$).
  Pooled $N=1000$ full-box OLS ($n=190$): $\ln\nu_{\rm eff}=(-0.235\pm 0.649)+(0.0664\pm 0.0259)\Delta E+(-1.612\pm 1.201)T$ (vs initial 2-seed pilot $a_T=-4.83\pm 1.72$); local-shell OLS ($n=161$): $(-0.353\pm 0.480)+(0.0915\pm 0.0200)\Delta E+(-0.406\pm 0.881)T$. On the direct $T=0.50\to 0.30$ $N=1000$ shift ($F\in[2,12]$ per 65 pairs; 2-seed bare shift $+6.69\pm 0.97$ has large seed variance since `s=2` has $\Delta E_{\rm med}=3.94$ vs `s=3` $7.39$), **paired seed-bootstrap error separation** cancels the bare-spectrum seed noise and isolates the harmonic reduction below bare: $\Delta E_g^{\rm harm}(t_0^{\rm lit}) - \Delta E_g^{\rm bare} = -1.86\pm 0.07$ at $N=1000$ (vs $-1.75\pm 0.17$ at $N=500$, agreement within $0.6\sigma$; intrinsic $\Delta E_g^{\rm harm}(t_0^{\rm ref}) - \Delta E_g^{\rm bare} = -0.26\pm 0.07$ vs $-0.15\pm 0.17$), confirming that the $\sim 8.0\,k_B$ prefactor gap and its $>10\sigma$ harmonic shortfall below bare are robust between $N=500$ and $N=1000$. See `figures/fig2_vibrational_entropy.png`.

### 4.3 Anharmonic Finite-$T$ Free-Energy Barriers & Bennett-Chandler Diagnostic
Stratified straight excitations (`anh_N500_cv0_clean.json`, $\cos\ge 0.65$, $10$ per temperature, $37/40$ achieving `ov_min>=0.12`; `T=0.50 s2 e=15` is borderline at `ov_min=0.1194`; see `figures/fig3_anharmonic_validation.png`):

| $T$ | `n` (`ov>=0.12`) | `cage_hits` mean | $\delta F_{\rm anh}$ `ov>=0.12` mean±SE | median | $|\delta F|<4.5$ mean±SE (`n`) | $|\delta F|<3.5$ mean±SE (`n`) | Orig. $\kappa_{\rm BC}$ (3 exc, diagnostic only) |
|---|---|---|---|---|---|---|---|
| 0.60 | 10 | 2.37 | $-2.319\pm 0.753$ | $-1.589$ | $-1.369\pm 0.483$ (8) | $-0.987\pm 0.342$ (7) | $-0.05, +0.09, 0.00$ |
| 0.50 | 9 | 0.66 | $-1.168\pm 0.477$ | $-1.414$ | $-1.168\pm 0.477$ (9) | $-0.782\pm 0.316$ (8) | $+0.37, +0.02, 0.00$ |
| 0.40 | 9 | 0.01 | $+0.075\pm 0.656$ | $-0.334$ | $-0.502\pm 0.355$ (8) | $-0.502\pm 0.355$ (8) | $-0.01, +0.18, +0.23$ |
| 0.30 | 9 | 0.00 | $-0.270\pm 0.248$ | $-0.060$ | $-0.270\pm 0.248$ (9) | $-0.270\pm 0.248$ (9) | $+0.76, +0.66, +0.40$ |

**Combined Same-$t_0$ Anharmonic TST Shift & Estimator Uncertainty ($T=0.50\to 0.30$, no recrossing adjustment):**

| Estimator for $\delta\bar{F}_{\rm anh}(0.30)-\delta\bar{F}_{\rm anh}(0.50)$ | $\Delta(\delta F_{\rm anh})$ [68% boot CI] | $\Delta E_g^{\rm anh}(t_0^{\rm lit})$ (vs $+4.90$) | $\Delta E_g^{\rm anh}(t_0^{\rm ref})$ (vs $+6.50$) | $\Delta E_g^{\rm anh}(t_0^{\rm reh})$ (vs $+2.35$*) |
|---|---|---|---|---|
| Primary mean (`ov>=0.12`, $|\delta F|<4.5$; $n=9,9$) | $+0.90\pm 0.54$ [$+0.40, +1.40$] | $+3.51\pm 0.83$ | $+5.11\pm 0.83$ | $+4.00\pm 0.83$ |
| Primary median (`ov>=0.12`; $n=9,9$) | $+1.35$ (boot SE $0.64$) [$+0.21, +1.53$] | $+3.96$ | $+5.56$ | $+4.45$ |
| Incl. borderline `ov=0.119` at $0.50$ (mean; $n=9,10$) | $+0.84\pm 0.50$ | $+3.45\pm 0.81$ | $+5.05\pm 0.81$ | $+3.94\pm 0.81$ |
| Incl. borderline `ov=0.119` at $0.50$ (median; $n=9,10$) | $+0.93$ (boot SE $0.53$) [$+0.30, +1.46$] | $+3.54$ | $+5.14$ | $+4.03$ |
| Stricter $|\delta F|<3.5$ trim (mean; $n=9,8$) | $+0.51\pm 0.40$ | $+3.12\pm 0.75$ | $+4.72\pm 0.75$ | $+3.61\pm 0.75$ |
| Restricted to $F\in[4,22]$ $\Delta E$-window (mean; $n=6,4$) | $+1.56\pm 0.94$ | $+4.17\pm 1.13$ | $+5.77\pm 1.13$ | $+4.66\pm 1.13$ |

*\*Internal $N=500$ reheating $+2.35\pm 0.13$ is depressed by melting fronts (Sec. 4.1). At $T=0.40$ and $0.60$, the primary mean/median anharmonic shifts at $t_0^{\rm lit}$ are $+1.81\pm 0.69$ / $+2.22$ (vs Ji et al. $+2.1$) and $-1.56\pm 0.86$ / $-1.54$ (vs $-1.6$). Across the `ov_min>=0.12` sample, $\delta F_{\rm anh}$ correlates strongly with $\Delta E$ only above $T_c$ ($T=0.60$: $r=-0.92, p=2\times 10^{-4}$), not at $T=0.50$ ($r=-0.14, p=0.72$) or $T=0.30$ ($r=-0.01, p=0.98$), and shows no significant correlation with $\ln\nu_{\rm eff}$ ($|r|\le 0.35, p>0.32$); restricting both $T=0.50$ and $0.30$ to a matched band $\Delta E\in[4.0, 11.5]$ ($n=6, 7$) gives $\Delta(\delta F_{\rm anh})=+1.27\pm 0.68$ (mean) / $+1.45$ (median).*

**Bennett-Chandler Reactive-Flux Diagnostic (`bc_diagnostic.py`, `data/bc_diagnostic_N500.json`):**
We withdraw any recrossing-corrected barrier shift estimate. First, the original 3-excitation transmission coefficients at $T=0.50$ ($0.37, 0.02, 0.00$) yield individual $-T\ln\kappa_{\rm BC}$ corrections that are very large (`+2.06`) or formally undefined ($\kappa\le 0$), so any combined shift depends arbitrarily on how $\kappa$ or $\ln\kappa$ is averaged. Second, a dedicated diagnostic (`n_traj=150` per mode, trajectory-level bootstrap SEs) comparing the original unprojected finite-$k_s$ umbrella initialization (`stage3_anharmonic.py`) against stiff restraint ($k_s=2000$) plus exact hyperplane projection $s(0)=s^\ddagger$ demonstrates both an initialization bias and genuine physical breakdown of 1D linear dividing surfaces at $T=0.50$:

| Excitation ($T_{\rm meas}$, $\Delta E$) | Unprojected at $s_{\rm pmf}$ ($\kappa_{\rm plat}\pm\text{SE}$; $\kappa(0.1)$) | Projected at $s_{\rm pmf}$ ($\kappa_{\rm plat}\pm\text{SE}$; $\kappa(0.1)$) | Projected at $s_{\rm hint}$ ($\kappa_{\rm plat}\pm\text{SE}$; $\kappa(0.1)$) |
|---|---|---|---|
| `T0.30_s1 e=4` ($0.30$, $4.38$) | $+0.803\pm 0.042$ ($0.71$) | $+0.825\pm 0.051$ ($0.99$) | $+0.881\pm 0.035$ ($0.97$) |
| `T0.30_s0 e=29` ($0.30$, $9.79$) | $+0.647\pm 0.080$ ($0.53$) | $+0.952\pm 0.020$ ($0.99$) | $+0.899\pm 0.031$ ($0.97$) |
| `T0.30_s2 e=33` ($0.30$, $12.49$) | $-0.029\pm 0.214$ ($0.15$) | $+0.746\pm 0.071$ ($0.93$) | $+0.316\pm 0.164$ ($0.82$) |
| `T0.50_s0 e=17` ($0.50$, $1.77$) | $+0.671\pm 0.067$ ($0.84$) | $+0.617\pm 0.070$ ($0.97$) | $+0.558\pm 0.087$ ($0.98$) |
| `T0.50_s0 e=3` ($0.50$, $4.71$) | $-0.013\pm 0.048$ ($0.42$) | $+0.106\pm 0.059$ ($0.81$) | $-0.241\pm 0.196$ ($0.64$) |
| `T0.50_s1 e=12` ($0.50$, $7.09$) | $+0.003\pm 0.008$ ($0.21$) | $+0.139\pm 0.117$ ($0.94$) | $+0.035\pm 0.083$ ($0.86$) |
| `T0.50_s0 e=4` ($0.50$, $8.24$) | $+0.528\pm 0.083$ ($0.70$) | $+0.214\pm 0.139$ ($0.84$) | $+0.396\pm 0.111$ ($0.90$) |
| `T0.50_s0 e=31` ($0.50$, $11.07$) | $-0.121\pm 0.220$ ($0.31$) | $-0.009\pm 0.092$ ($0.68$) | $0.000\pm 0.000$ ($0.64$) |

Thus at $T=0.30$, exact on-surface projection at $s_{\rm pmf}$ recovers clean near-unity plateaus across all three excitations ($\kappa_{\rm BC}=0.83\pm 0.05, 0.95\pm 0.02, 0.75\pm 0.07$; $-T\ln\kappa=+0.06, +0.015, +0.09$), whereas at $T=0.50$, even exact on-surface projection collapses near or below zero on 3 of 5 tested excitations (`s0 e=3`, `s1 e=12`, `s0 e=31`, including both the original $0.02$ and $0.00$ cases), confirming that 1D linear dividing surfaces cannot provide a well-defined recrossing correction near $T_c$.

**Additional Anharmonic Robustness & Direct-MD First-Passage Validation:**
- **No-wall vs cage-wall at $T=0.30$:** `s1 e=4` ($r_{\rm cage}=0.65$: $-0.053\pm 0.001$; no wall: $-0.024\pm 0.010$); `s2 e=15` ($r_{\rm cage}=0.65$: $-2.177\pm 0.250$; no wall: $-2.177\pm 0.250$, confirming the $-2.18$ bypass is physical and wall-free).
- **Restraint sweeps (`N500_T0.50_s0 e=17`, $T=0.50$):** $r_{\rm cage}=0.60, 0.80, 1.10$ give $+0.166\pm 0.059$, $+0.111\pm 0.042$, $+0.245\pm 0.015$; $R_{\rm act}=3.0, 4.5, 5.5$ give $+0.308\pm 0.175$, $+0.111\pm 0.042$, $+0.034\pm 0.034$.
- **Direct unbiased MD first-passage rates (`direct_rate_e17.json`, $250$ trajs per $T$, `e=17`, $\Delta E=1.77$, `r_cage=0.65, R_active=4.0`):** Because this measures first-passage crossing without recrossing subtraction, it checks TST $\delta F_{\rm anh}$ directly:
  - $T=0.35$: `28/249` crossed, $-T\ln(\Gamma_{\rm MD}/\Gamma_{\rm harm}) = +0.111\pm 0.066$ (US+WHAM at $0.30, 0.40$: $+0.074, +0.000$).
  - $T=0.45$: `44/250` crossed, $+0.183\pm 0.068$ (US+WHAM at $0.40, 0.50$: $+0.000, +0.111$).
  - $T=0.50$: `38/248` crossed, $+0.218\pm 0.081$ (US+WHAM `cv=1`: $+0.232\pm 0.050$, `cv=0` pilot: $+0.246\pm 0.085$, prod: $+0.111\pm 0.042$).
  - $T=0.60$: `62/248` crossed, $+0.296\pm 0.076$ (US+WHAM `cv=0`: $+0.231\pm 0.097$).
- **Path CV cross-check (`anh_N500_prod.json`):** On the clean `cv=1` subset (`ov>=0.12, z_max<25, 0.38<=s_sad_hint<=0.95, |dF|<4.5`), `cv=1` agrees qualitatively with `cv=0` (`T=0.30`: $-0.231\pm 0.142$, $n=5$; $0.40$: $-0.207\pm 0.737$, $n=7$; $0.50$: $-0.835\pm 0.518$, $n=5$; $0.60$: $+0.210\pm 0.659$, $n=3$; giving $T=0.30 - 0.50$ difference $+0.60\pm 0.54$).

---

## 5. Limitations and What Remains Open

1. **System size ($N=500$ bare offset and larger-$N$ statistics):** Our $N=500$ bare shift ($+4.36\pm 0.59$) is $\sim 0.54$ below Ji et al.'s $N=2000$ value ($+4.9$). While pooling $N=1000$ to $n=190$ saddles across 4 seeds (`s=0..3`) confirms that $\nu_{\rm eff}$ ($\ln\nu_{\rm med}=-0.401$ at $0.50$, $+0.012$ at $0.30$) and its $\sim 8.0\,k_B$ prefactor gap persist with system size (reducing the full-box OLS slope from $-4.83\pm 1.72$ to $-1.61\pm 1.20$), converged full-box harmonic and anharmonic spectra at $N=2000$ with many seeds remain open.
2. **Melting-front compression in `reheat_N500.json`:** Large reheating jumps at $T=0.30, 0.35$ trigger front-propagating melting ($\beta_{\rm reh}=1.9\text{–}2.8$, $Q_{\rm end}=0.001\text{–}0.007$), depressing $\Delta E_a^{\rm reh}(0.30,0.50)$ to $+2.35\pm 0.13$ (vs $+5.39$ converted from Ji et al.). Melting-front-free small-jump reheating or equilibrium MD down to low $T$ on the same $N=2000$ box is needed for an internal parameter-free test.
3. **Anharmonic sample size, straight-excitation selection, and spectator wall at $T\ge 0.50$:** The primary `cv=0` anharmonic estimate uses $n=9$ straight excitations ($\cos\ge 0.65$) per $T$ (spread $+0.51$ to $+1.56$ across trimming/window estimators) with mild spectator wall contact at $T=0.50, 0.60$ (`cage_hits = 0.66, 2.37`); curved string-like excitations ($\cos<0.65$) require converged finite-$T$ string barriers across the full spectrum.
4. **Dynamical recrossing and dividing surfaces near $T_c$:** As `bc_diagnostic.py` demonstrates, 1D linear dividing surfaces fail on intermediate/high barriers at $T=0.50$ ($\kappa_{\rm BC}\approx 0$ even with exact on-surface projection). Computing true finite-$T$ rates near $T_c$ requires multidimensional committor-based dividing surfaces (transition path sampling / milestoning / finite-$T$ string methods) and resolving whether a combinatorial multiplicity factor ($S_{\rm mult}\approx 8\,k_B$) connects single-excitation rates to collective relaxation.
5. **Harder/steeper interactions:** As emphasized in `arXiv:2603.05209` and `arXiv:2610.36071`, `poly-IPL10` is moderately soft; steeper potentials (hard spheres, near-jamming spheres, narrow attractive wells) may exhibit far larger entropic corrections even deep below $T_c$.

---

## 6. Reproducibility

```bash
bash run_all.sh   # WORKERS=2 default; set WORKERS=1 for single-core
# To regenerate all analysis JSONs and figures directly from saved data/ (~20 s):
python3 stage4_analyze.py --N 500 --exc_file data/excitations_N500_clean.json \
  --out analysis_N500_clean.json --master_out master_metrics_N500.json
python3 make_figures.py
```

Files in this directory:
- `polyipl.cpp`, `polyipl.py` (`libpolyipl.so` compiled automatically with `g++ -O3 -march=native -std=c++17 -shared -fPIC`)
- `stage1_eq_md.py` (swap-MC, CSVR-NVT MD, reheating protocol)
- `stage2_aseer_hessian.py` (periodic Voronoi ASEER, per-image-Verlet CI-NEB, recursive splitting, analytic-$\mathbf{H}\mathbf{v}$ Dimer, exact $\mathbf{LDL}^T$ Hessian & local shell)
- `stage3_anharmonic.py`, `make_stage3_jobs.py` (US+WHAM, `cv=0`/`cv=1`, Fixman factor, spectator wall, Bennett-Chandler diagnostic)
- `direct_rate_check.py` (unbiased MD first-passage rate verification)
- `bc_diagnostic.py` (unprojected vs exact on-surface $s(0)=s^\ddagger$ Bennett-Chandler reactive-flux diagnostic)
- `n1000_check.py` (targeted $N=1000$ finite-size check at $T=0.50, 0.30$ on fresh seeds `2, 3`, pooled with `excitations_N1000.json`)
- `stage4_analyze.py`, `make_figures.py` (reproduces `analysis_N500_clean.json`, `master_metrics_N500.json`, and `figures/fig1–fig4`)
- `data/` (JSON datasets: `excitations_N500.json`, `excitations_N500_clean.json`, `excitations_N500_s01.json`, `excitations_N500_s23.json`, `excitations_N1000.json`, `excitations_N1000_t050_t030.json`, `anh_N500_cv0_clean.json`, `anh_N500_prod.json`, `anh_pilot_lowT.json`, `anh_pilot_cv1.json`, `direct_rate_e17.json`, `bc_diagnostic_N500.json`, `md_eq_N500.json`, `reheat_N500.json`, `eq_summary_N500.json`, `eq_summary_N1000.json`, `analysis_N500_clean.json`, `analysis_N500_s01.json`, `master_metrics_N500.json`)
- `figures/` (`fig1_spectrum_collapse.png`, `fig2_vibrational_entropy.png`, `fig3_anharmonic_validation.png`, `fig4_master_comparison.png`)
