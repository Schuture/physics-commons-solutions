# Escaping Ionizing-Photon Budget of Galaxies During Hydrogen Reionization (PC-000853)

## Summary of Result

We construct and verify a self-consistent, reproducible coupled reionization-history solver, literature audit, exact factorial/Shapley attribution, Sobol' global variance decomposition, and quasi-Monte-Carlo (QMC) Bayesian evidence analysis across $5 < z < 15$ using **only published JWST, HST, Ly$\alpha$-forest, and CMB PR4/PR3 inputs from opened 2021–2026 primary sources**.

**Core quantitative findings (all assumptions and scope stated below):**

1. **Both observational extremes fail simultaneously:**
   - The **Muñoz et al. (2024, `arXiv:2404.07250`) crisis baseline** (`B21+D24` UVLF, `Simmonds+24a` $\xi_{\rm ion}$, `Chisholm+22`+`Zhao&Furlanetto24` $f_{\rm esc}$ with $\beta_{\rm UV} \ge -2.7$, $M_{\rm lim}=-13$, $C=3$, $T=2\times10^4\,$K Case B) gives $\tau_e = 0.0777$ ($z_{50}=9.26$, $z_{\rm end}=8.17$) in Planck 2018 cosmology — or $\tau_e = 0.0804$ in Muñoz+24 cosmology — yielding $\chi^2 = 96.55$ ($n_{\rm data}=15$, $\Delta\chi^2 = 83.29$, $\ln B = +37.76$ against our simplest fitted model `H0_flat_C3`). We also identify a **$\beta$-cap/scatter-ordering systematic** in Muñoz+24's footnote 2: averaging clipped draws ($\beta \ge -2.7$ inside the Gaussian integral, our exact closed-form expression) gives $\tau_e = 0.0804$, whereas applying the footnote-2 lognormal boost ($\times 1.578$) *after* capping $\langle\beta\rangle \ge -2.7$ gives $\tau_e = 0.0923$ ($z_{\rm end}=8.85$, and $0.0725$, $z_{\rm end}=7.34$ at $C=20$), and removing the cap altogether gives $\tau_e = 0.0965$ (matching Table 1's reported $0.096$). Thus the cap/scatter ordering alone shifts $\tau_e$ by $\Delta\tau_e = 0.0119\text{--}0.0161$ ($2.0\text{--}2.7\sigma_{\rm PR4}$).
   - **Naively stacking all downward 2025–2026 revisions over-corrects and fails to finish reionization:** replacing `Simmonds+24a` with mass-complete `Simmonds+24b` (`arXiv:2409.01286`), `Ch22+ZF24` with GLIMPSE-flattened `Jecmen+26` (`arXiv:2601.19995`), and `C=3 (2e4 K)` with `Davies+24` `C=12 (1e4 K)` gives $\tau_e = 0.0357$, failing to reach $Q_{\rm HII}=0.99$ by $z=4$ ($\chi^2 = 2002.89$, dominated by the late-EoR Ly$\alpha$-forest neutral-fraction constraints). Similarly, `Papovich+25` (`arXiv:2505.08870`, $\langle f_{\rm esc}\rangle = 0.024\text{--}0.058$) yields $\tau_e = 0.0348$ ($0.0379$ with $\sigma_\xi=0.3\,$dex), and `Austin+25` (`arXiv:2512.10839`, $C=6.2$, $f_{\rm esc}\simeq 5\%$) yields $\tau_e = 0.0299$.

2. **What simultaneously reproduces Planck PR4 $\tau_e$, $x_{\rm HI}(z)$, and late-EoR $\dot{n}_{\rm ion}(z=5,6)$:**
   - **Path A — Reproduction and stress-test of `Jecmen et al. (2026, arXiv:2601.19995, Sec. V.5)` at low/moderate clumping ($C=3$):** `Jecmen+26` (Sec. V.5) already reported that combining $C=3$ (in `Muñoz+24`'s $T=2\times 10^4\,$K model), `Simmonds+24b` $\xi_{\rm ion}$ ($z\sim 6.5$ relation, $\log_{10}\xi_{\rm ion}\simeq 25.4$), the GLIMPSE UVLF (`Chemerynska+25`, $M_{\rm lim}=-12$), and their GLIMPSE SDPL (or 14%) $f_{\rm esc}(M_{\rm UV})$ resolves the `Muñoz+24` tension ($z_{50}\sim 6.7$), with $M_{\rm UV}\in[-18,-14]$ galaxies as the main drivers ($\sim 60\%$ of ionizing photons). We reproduce this finding directly in our 15-point joint likelihood framework and test its sensitivity:
     - *Direct scatter-free reproduction of `Jecmen+26` Sec. V.5 ($\sigma_\xi=0$):* Adopting `Jecmen+26`'s $C=3$, $T=2\times 10^4\,$K Case B, `Simmonds+24b` App. D Table 4 $z\sim 6.5$ relation ($\log_{10}\xi_{\rm ion}=-0.03 M_{\rm UV}+24.88\simeq 25.4$), `Jecmen+26` SDPL $f_{\rm esc}$, and $M_{\rm lim}=-12$ reproduces $z_{50}=6.62\text{--}6.80$ ($\tau_e=0.0505\text{--}0.0527$, $z_{\rm end}=5.72\text{--}5.94$, $\chi^2=12.11\text{--}18.45$ across `GLIMPSE_G26`/`GLIMPSE_direct` and `Muñoz+24`/`Planck18` cosmologies; at $T=10^4\,$K on `GLIMPSE_G26`: $\tau_e=0.0482$, $z_{50}=6.52$, $z_{\rm end}=5.63$, $\chi^2=14.65$).
     - *Uniform $10^4\,$K / `Simmonds+24b` Eq. (4) / $M_{\rm lim}=-13$ benchmark (Model `22_S24b_s035_Jec26_C3`):* Switching to `Simmonds+24b` Eq. (4) ($\log_{10}\xi_{\rm ion,0} = -0.001 z + 25.294$, $\sim 0.10\,$dex below Table 4 at $z\sim 6.5$), $T=10^4\,$K Case B ($1.815\times$ higher $\alpha_B$ than $2\times 10^4\,$K), and $M_{\rm lim}=-13$ with `GLIMPSE_G26` UVLFs and `Jecmen+26` SDPL $f_{\rm esc}$ yields $\tau_e = 0.0490$, $z_{50}=6.60$, $z_{\rm end}=5.72$, $\log_{10}\langle\xi_{\rm ion} f_{\rm esc}\rangle(z=5,7) = 24.49, 24.54$, and $\chi^2 = 13.21$ ($n_{\rm data}=15$) with **no fitted parameters — but this fit depends critically on our assumed lognormal scatter $\sigma_\xi = 0.35\,$dex** (Jensen boost $\exp[(\sigma_\xi\ln 10)^2/2] = 1.384\times$, $+0.141\,$dex). That $0.35\,$dex scatter is **our own assumption**, not an empirical value reported in `Simmonds+24b` (which assumes negligible scatter in Sec. 6.1), chosen within independent spectroscopic dispersions (`Papovich+25` `arXiv:2505.08870` Abstract/Sec. IV.1/Table 3: $\sigma = 0.13\text{--}0.31\,$dex, typically $\simeq 0.3\,$dex; `Pahl+25` `arXiv:2407.03399` Abstract/Conclusions: $z>4.6$ 16th–84th half-width $0.36\text{--}0.38\,$dex; `Pahl+26` `arXiv:2510.12177` Sec. VI.1: $z>4$ half-width $0.38\text{--}0.40\,$dex). Without this assumed scatter (Model `09_S24b_Jecmen26_C3`, $\sigma_\xi=0$), $\chi^2$ rises from $13.21$ to $153.55$ and $z_{\rm end}$ moves from $5.72$ to $5.23$ ($\tau_e=0.0448$); sweeping $\sigma_\xi \in \{0.00, 0.20, 0.25, 0.30, 0.35, 0.40\}\,$dex shifts $\chi^2$ across $\{153.55, 44.54, 24.61, 12.35, 13.21, 15.48\}$ (Sec. 4).
     - *What our analysis adds beyond `Jecmen+26` Sec. V.5:* Beyond reproducing their $C=3$ solution and conditional $M_{\rm UV}\in[-18,-14]$ shares, we (i) test `Jecmen+26`'s solution quantitatively against 15 PR4+$x_{\rm HI}$+$\dot{n}_{\rm ion}$ constraints and show that even their exact scatter-free $M_{\rm lim}=-12$ setup fails under higher clumping ($\chi^2=193.31, z_{\rm end}=5.19$ at $C=6.2$; $\chi^2=1156.31, z_{\rm end}=4.52$ at $C=12, 10^4\,$K), (ii) establish the high-clumping Path B Bayesian reconciliation across 7 likelihood suites, (iii) compute exact $2^4$/$2^5$ Shapley and 8-parameter Sobol' decompositions, (iv) propagate full QMC posterior uncertainties into the galaxy luminosity attribution—showing that the global reionization data used here do **not** determine which galaxy population dominates once $\eta_M$ and/or $M_{\rm lim}$ are freed, while reporting conditional shares across viable fixed-relation models over $z=5\text{--}14$—and (v) audit `Muñoz+24`'s $\beta$-cap ordering, `Giovinazzo+26`, `Davies+24` vs `Asthana+24`, and `Gnedin+23`.
   - **Path B — Absorption-dominated high-clumping reconciliation (joint Bayesian fit, `AltE` incl. Davies+24 $C_{\rm obs}$):** Adopting `GLIMPSE_G26` UVLFs down to $M_{\rm lim}=-13$ and $C_{\rm eff} = 12$ ($10^4\,$K Case B, `Davies+24` `arXiv:2406.18186`), a **constant** $\langle\xi_{\rm ion} f_{\rm esc}\rangle$ is decisively disfavored ($\chi^2 = 42.70$, $\ln B = -11.44$ vs `H0_flat_C3`, and $\ln B = -16.24$ vs `H2_zevol_C12`). Adding redshift evolution $\log_{10}\langle\xi_{\rm ion} f_{\rm esc}\rangle(z) = \log_{10}(\xi f)_6 + \gamma_z \log_{10}[(1+z)/7]$ gives **`H2_zevol_C12`**:
     - $\log_{10}(\xi f)_6 = 24.747^{+0.010}_{-0.010}$, $\gamma_z = 3.27^{+0.38}_{-0.46}$
     - $\tau_e = 0.0590^{+0.0030}_{-0.0027}$ (matches Planck PR4 `0.0576 ± 0.0060` to $0.23\sigma$), $z_{50} = 7.21$, $z_{\rm end} = 5.50$ (matching `Qin+25` `5.44 ± 0.02`)
     - $\chi^2_{\min} = 6.12$ ($n_{\rm data}=16$), $\ln B = +4.80$ ($B \approx 121:1$) over `H0_flat_C3` and $+11.86$ over fixed `Giovinazzo+26` (`C=3`).
     - In the unconstrained 5D joint fit **`H6_full5D`** (`AltE`), the data select $C_{\rm eff} = 8.8^{+4.0}_{-2.6}$ ($\log_{10} C = 0.945^{+0.162}_{-0.148}$), $\gamma_z = 2.57^{+0.90}_{-0.86}$, $\log_{10}(\xi f)_{-17,6} = 24.64^{+0.34}_{-0.25}$, $\eta_M = +0.116^{+0.094}_{-0.173}$, $M_{\rm lim} = -13.69^{+1.59}_{-2.57}$, giving $\tau_e = 0.0567^{+0.0026}_{-0.0041}$, $z_{50} = 7.04$, $z_{\rm end} = 5.54$, $\chi^2_{\min} = 5.08$ ($\ln B = +3.46$). Across all seven likelihood suites (`Baseline` + `AltA`–`AltF`), `H6_full5D` consistently recovers $\gamma_z \in [2.00, 2.98]$ (median $2.34\text{--}2.57$), matching the independently inferred rising emissivity of `Cain+25a` (`arXiv:2503.08778`) and `Asthana+24` (`arXiv:2412.01906`).
     - **Important physical caveat on constant $C=12$ and high-$z$ cap:** $\gamma_z = 3.27$ raises median $\log_{10}\langle\xi_{\rm ion} f_{\rm esc}\rangle$ from $24.53$ at $z=5$ to $25.39$ at $z=10$, crossing $f_{\rm esc}=1$ near $z \approx 10.9$ if $\log_{10}\xi_{\rm ion}=25.5$ ($z\approx 13.7$ if $25.8$), and reaching $25.63$ ($z=12$), $25.92$ ($z=15$), and $26.31$ ($z=20$). Enforcing an explicit hard cap $\log_{10}(\xi_{\rm ion} f_{\rm esc})\le 26.5, 26.0, 25.8$ shifts `AltE` `H2_zevol_C12` $\ln Z$ only from $15.363$ to $15.363, 15.383, 15.413$ and `H6_full5D` from $14.107$ to $14.109, 14.124, 14.147$ (Sec. 6.2), because the UVLF declines steeply at $z>12$. Intermediate constant clumping $C \approx 3\text{--}6$ (`H3_Mz_C6.2`: $\gamma_z = 2.28^{+0.91}_{-1.00}$, $\tau_e = 0.0546$, $\chi^2=6.44$, highest `Baseline` evidence $\ln B = +1.38$) keeps $f_{\rm esc}(z=10) \approx 0.28$ (for $\log_{10}\xi_{\rm ion}=25.5$), while a declining $C(z)=12[(1+z)/7]^{-\beta_C}$ anchored at $C(6)=12$ ($\beta_C=1\text{--}2$, $C(10)=4.9\text{--}7.6$) lowers $\gamma_z$ to $2.19\text{--}2.72$ and $f_{\rm esc}(z=10)$ from $0.77$ to $0.47\text{--}0.60$ (or $0.24\text{--}0.30$ for $\log_{10}\xi_{\rm ion}=25.8$; Sec. 6.2).

3. **Exact attribution of what removes the Muñoz+24 excess:**
   - **Exact $2^4$ Shapley decomposition** (order-independent, fixed $M_{\rm lim}=-13$, starting at Muñoz+24 crisis $\tau_e=0.0777$ and moving to the revised conservative model with `Jecmen+26` $f_{\rm esc}$, ending at $\tau_e=0.0357$):
     - $\xi_{\rm ion}$ (`Simmonds+24a` $\to$ mass-complete `Simmonds+24b`): **$\phi = -0.0211$** ($50.2\%$ of $\Delta\tau_e$)
     - Sink (`C=3, T=2e4 K` $\to$ `C=12, T=1e4 K`, i.e., $7.26\times$ larger $C\alpha_B$): **$\phi = -0.0152$** ($36.2\%$)
     - $f_{\rm esc}$ (`Ch22+ZF24` $\to$ `Jecmen+26` GLIMPSE flattened $\beta$): **$\phi = -0.0041$** ($9.8\%$)
     - UVLF (`B21+D24` $\to$ `GLIMPSE_G26`): **$\phi = -0.0016$** ($3.8\%$)
   - **Alternative $2^4$ Shapley** using `Papovich+25` low $f_{\rm esc}$ ($0.024\text{--}0.058$) instead of `Jecmen+26` ($\Delta\tau_e = -0.0500$): $f_{\rm esc}$ becomes the largest lever ($\phi = -0.0204$, $40.8\%$), followed by $\xi_{\rm ion}$ ($-0.0163$, $32.6\%$), sink ($-0.0121$, $24.2\%$), and UVLF ($-0.0013$, $2.6\%$).
   - **Global Sobol' variance decomposition** ($N_{\rm base}=16{,}384$ Saltelli QMC, converged to $0.001$ from $N_{\rm base}=4{,}096$) across the full 8-parameter 2024–2026 systematic box ranks total-order variance indices for $\tau_e$ as: $\log f_{\rm esc}$ ($S_T = 0.429$), $\log\xi_{\rm ion}$ ($0.190$), $M_{\rm UV}^{\rm lim}$ ($0.171$), $\Delta\log\phi^\star$ ($0.133$), $\log C_{\rm eff}$ ($0.105$), $\eta_M$ ($0.029$), $\gamma_z$ ($0.020$), and faint-end tilt $\Delta\alpha$ pivoted at $-17$ ($0.012$).
   - **Exact reconciliation of `Davies+24` ($C\approx 12$) vs `Asthana+24` ($C_R\approx 3\text{--}6$):** At fixed observed $(\Gamma_{\rm HI}, \lambda_{\rm mfp})$, switching from Case B to Case A at $10^4\,$K divides $C$ by $\alpha_A/\alpha_B = 1.658$ while leaving the physical recombination rate $C\alpha_{\rm rec}$ and $t_{\rm rec}$ **completely unchanged**. Only steepening the mean-free-path frequency slope from $\alpha_\lambda=1$ to $\alpha_\lambda=3$ genuinely reduces the implied physical recombination rate $C\alpha_{\rm rec}$ by $1.88\times$ (bringing `Zhu+23`+`D24`/`G23` from $C_B(10^4\,{\rm K},\alpha_\lambda=1) = 11.3\text{--}19.6$ down to $C_A(10^4\,{\rm K},\alpha_\lambda=3) = 3.6\text{--}6.3$).
   - **Causal Gnedin (2023, `arXiv:2312.00891`) mini-halo sink (instantaneous rate derivative of cumulative Eq. 1):** Because Eq. (1) gives the *cumulative* recombination ratio $N_{\rm REC}/N_{\rm UNI} = 1 + A(z_i) t_{100}^{-0.55}$, its instantaneous excess rate (constant-$R_{\rm UNI}$ approximation) carries a **$0.45\times$** prefactor ($\Delta C_{\rm mh} = 0.45\,A\,t_{100}^{-0.55}$; exact expanding-universe derivative is smaller still). In an early Muñoz+24-like history ($C_{\rm base}=3, 10^4\,$K), this gives $\Delta C_{\rm mh}(z=6) = 0.75\text{--}1.17$ ($\Delta\tau_e = -0.0023$ to $-0.0034$, $\Delta z_{\rm end} = -0.30$ to $-0.43$ for $\Gamma_{-12}=0.15\text{--}1.00$; extreme $\Delta_{\rm var}=1.5, \Gamma_{-12}=0.30$ gives $\tau_e=0.0698, z_{\rm end}=7.33$; exact expanding lower bound $\Delta C_{\rm mh}(6)=0.30$), reinforcing Gnedin's conclusion that mini-halos alone do **not** remove the Muñoz+24 excess. Applied without double-counting onto uniform gas ($C_{\rm base}=1$) in our late-viable history, it yields $C_{\rm tot}(z=6) = 4.95$ ($\tau_e=0.0395$ vs $0.0436$).

4. **Audit of `Giovinazzo+26` (`arXiv:2607.22834`) & population attribution:**
   - Dividing their Table 2 $\dot{n}_{\rm ion}(z)$ by the UV luminosity density $\rho_{\rm UV}(z)$ from their Table 1 DPL parameters ($M_{\rm UV}\in[-23,-13]$) yields a remarkably redshift-independent **$\log_{10}\langle\xi_{\rm ion} f_{\rm esc}\rangle = 24.666 \pm 0.013$** across $z=5\text{--}13$ — which is **$+0.216\,$dex ($1.65\times$)** above their independent-mean product ($0.10 \times 10^{25.45} \Rightarrow 24.45$, combining Jensen's inequality and $\mathrm{Cov}(\xi_{\rm ion}, f_{\rm esc})$), and **$+0.386\,$dex ($1.84\sigma$)** above `Bosman & Davies (2024, arXiv:2409.08315)` at $z=5$ ($24.28^{+0.21}_{-0.20}$). On `Baseline` (`AltE`), fixed `G26` yields $\chi^2 = 35.15$ ($43.00$) at $C=3$ and $\chi^2 = 184.17$ at $C=12$.
   - **Distribution-shape check:** A pure exponential $p(f_{\rm esc}) \propto e^{-f_{\rm esc}/0.10}$ truncated to $[0,1]$ yields $P(f_{\rm esc}>0.10) = 36.8\%$ producing $73.6\%$ of escaping photons — *not* $20\%$ producing $87\%$. Matching $(20\%, 87\%)$ with mean $0.10$ requires a heavier tail, e.g. a **truncated `[0,1]` two-component exponential mixture** ($w_{\rm strong}=24.75\%$ with scale $0.5693$, $w_{\rm weak}=75.25\%$ with scale $0.0143$), an illustrative **two-point-mass** mixture ($20\%$ at $f=0.435$, $80\%$ at $f=0.01625$, separation $1.43\,$dex — note that interpreting those same values as truncated exponential scales instead yields mean $0.0777$, $15.6\%$ sources, $80.7\%$ photons), or an untruncated lognormal with $\sigma = 0.855\,$dex (median $0.019$, mean $0.132$). In the global one-zone ODE, only the luminosity-weighted mean $\langle\xi_{\rm ion} f_{\rm esc}\rangle(M_{\rm UV}, z)$ enters.
   - **Which galaxies and redshifts dominate (posterior indeterminacy vs conditional fixed-relation shares):** Sampling the full QMC posterior of our free-luminosity 5D fit (`H6_full5D`) shows that **the global reionization data used here ($\tau_e$, $x_{\rm HI}(z)$, and $\dot{n}_{\rm ion}(z=5,6)$, even when adding the `Davies+24` $C_{\rm obs}$ prior in `AltE`) do not determine which galaxy luminosity population dominates the ionizing-photon budget**. At $z=7$, the 16–84% posterior range for $M_{\rm UV}>-18$ spans **$28.3\text{--}90.5\%$** (median $62.5\%$, 5–95%: $16.1\text{--}95.7\%$; $58.8\%$ of the posterior below $68\%$, and $38.7\%$ bright-dominated with $M_{\rm UV}<-18$ supplying $>50\%$) on `Baseline`, and **$39.6\text{--}94.1\%$** (median $74.5\%$; $46.7\%$ below $68\%$, $25.9\%$ bright-dominated) on `AltE`; $M_{\rm UV}\in[-18,-14]$ spans **$26.4\text{--}67.5\%$** (median $45.3\%$) on `Baseline` and **$29.8\text{--}68.6\%$** (median $48.2\%$) on `AltE` (at $z=10$: $30.4\text{--}91.8\%$ and $27.1\text{--}68.9\%$ on `Baseline`; $42.2\text{--}95.2\%$ and $30.4\text{--}70.1\%$ on `AltE`; confirmed by high-ESS unit-Jacobian shear-QMC with $\mathrm{ESS}=1{,}446$ on `Baseline` [$29.2\text{--}89.9\%$ / $26.3\text{--}69.3\%$] and $\mathrm{ESS}=487$ on `AltE` [$41.6\text{--}92.8\%$ / $30.2\text{--}71.9\%$]). These 16–84% widths ($54.5\text{--}62.2$ percentage points) nearly match the uniform prior ($22.3\text{--}84.7\%$ at $z=7$, width $62.4$ pp), and the median ionizing-photon magnitude $Q_{50}(z=7)$ spans $>4\,$mag ($-18.89$ to $-14.60$ on `Baseline`; $-18.47$ to $-14.13$ on `AltE`). Even fixing $M_{\rm lim}=-13$ to GLIMPSE's observed depth still leaves `H3_Mz_C6.2` (highest `Baseline` evidence, $\ln B=+1.38$) at $42.6\text{--}92.2\%$ ($23.2\%$ bright-dominated) for $M_{\rm UV}>-18$ at $z=7$ (Sec. 6.3). Narrower faint-galaxy shares arise **only conditional on assuming a fixed luminosity scaling** $\langle\xi_{\rm ion} f_{\rm esc}\rangle(M_{\rm UV})$ and $M_{\rm lim}$: across our viable fixed-relation GLIMPSE models that fit the data (`H0_flat_C3` / `H2_zevol_C12`, `Model 22`, `PathA_xi0corr_Pap25Tab3_C3`, and `Jecmen+26` Sec. V.5 — excluding rejected models such as Model 10 / `S24b_Jecmen26_C12` with $\chi^2=2002.89$), conditional shares at $z=7$ ($z=10$) are $54.4\text{--}71.6\%$ ($55.5\text{--}72.0\%$) in $M_{\rm UV}\in[-18,-14]$ and $68.3\text{--}81.9\%$ ($71.4\text{--}83.7\%$) at $M_{\rm UV}>-18$ (specifically reproducing `Jecmen+26` Sec. V.5 / Fig. 12 on `GLIMPSE_direct` over $[-22,-12]$ at $z=7$: $59.8\%$ in $[-18,-14]$, $71.7\%$ at $M_{\rm UV}>-18$, quartiles $-18.23, -16.69, -15.14$; and at $z=5$, bright $M_{\rm UV}<-18$ galaxies supply $51.0\%$ in `Flat G26` due to $\alpha(z)$ flattening). For `H2_zevol_C12_G26`, total cumulative emission across $z=5.5\text{--}15$ is $N_{\rm emit} = 4.74$ escaping photons per H atom ($\sim 3.7$ recombinations/H), and the H+HeI Thomson optical depth accumulates $\Delta\tau_e = 0.0159$ ($4<z<6$), $0.0105$ ($6<z<8$), $0.0054$ ($8<z<10$), $0.0027$ ($10<z<12$), $0.0017$ ($12<z<15$), and $0.0006$ ($15<z<20$), with the remaining $\sim 0.022$ from $z<4$ and HeII.

---

## 1. Exact Reproduction Command & Environment

All scripts are pure Python (NumPy, SciPy, Matplotlib), single-threaded, `~566 MB` peak RAM (`~163 MB` for `make_figures.py`), runtime `~13.9 min` (`832 s`) on 1 CPU core (incl. Path A $\sigma_\xi$/Jecmen+26 sweeps, Module 6d evidence/nuisance checks, high-$z$ cap sensitivity sweep, full-QMC + high-ESS shear-QMC + physical-ceiling/UVLF robustness posterior luminosity-share attribution in Module 7, and $N=262{,}144$ QMC convergence check):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u run_analysis.py
python3 -u make_figures.py
```

Files in this submission directory:
- [reion_physics.py](file://reion_physics.py) — constants, flat $\Lambda$CDM cosmology, Hui & Gnedin (1997) $\alpha_{A,B}(T)$, all published UVLFs / $\xi_{\rm ion}$ / $\beta_{\rm UV}$ / $f_{\rm esc}$ relations, closed-form clipped-lognormal $\beta$-scatter integral, causal `Gnedin+23` mini-halo kernel, dimensionally corrected `Davies+24` $C_{\rm obs}$, exact Thomson $\tau_e$ integral, RK4 and vectorized exponential-integrator ODE solvers.
- [obs_likelihoods.py](file://obs_likelihoods.py) — verbatim observational data tables and normalized split-normal likelihood suites (`Baseline`, `AltA`–`AltF`).
- [run_analysis.py](file://run_analysis.py) — Modules 1–8 writing compact JSON/NPZ outputs in `results/`.
- [make_figures.py](file://make_figures.py) — generates all 6 diagnostic figures in `figures/`.
- `results/summary.json` (599 KB), `results/model_histories.npz`, `results/degeneracy_grids.npz`, `results/bayesian_posteriors.npz` (6.1 MB, `float32` `log_ndot` & `x_HI`).

---

## 2. Governing Equations & Physical Assumptions

1. **One-zone two-phase reionization ODE** (`Madau+99`, `arXiv:2404.07250` Eqs. 1–2, `arXiv:2607.22834` Eqs. 7–8):
   $$\frac{dQ_{\rm HII}}{dt} = \frac{\dot{n}_{\rm ion}(z)}{\langle n_{\rm H}\rangle_0} - \frac{Q_{\rm HII}}{t_{\rm rec}(z)}, \qquad t_{\rm rec}^{-1}(z) = C_{\rm eff}(z)\,\alpha_{\rm rec}(T)\,\chi_e\,\langle n_{\rm H}\rangle_0 (1+z)^3,$$
   clamped to $Q_{\rm HII} \in [0,1]$, with $\chi_e = 1 + y_{\rm He} = 1 + Y_p/[4(1-Y_p)] = 1.0813$ ($Y_p=0.2454$) assuming HeI tracks HI. Recombination coefficients use Hui & Gnedin (1997): $\alpha_B(10^4\,{\rm K}) = 2.592\times10^{-13}$, $\alpha_B(2\times10^4\,{\rm K}) = 1.428\times10^{-13}$, $\alpha_A(10^4\,{\rm K}) = 4.297\times10^{-13}$, $\alpha_A(2\times10^4\,{\rm K}) = 2.588\times10^{-13}\ {\rm cm^3\,s^{-1}}$. Note the exact equivalence: $\alpha_B(10^4\,{\rm K})/\alpha_B(2\times10^4\,{\rm K}) = 1.815$, so `C=12` at $10^4\,$K equals `C=21.8` at $2\times10^4\,$K. Default cosmology: flat Planck 2018 ($h=0.674, \Omega_m=0.315, \Omega_b=0.0493$); Muñoz+24 reproduction uses $h=0.70, \Omega_m=0.30, \Omega_b=0.049$; Davies+24 uses $h=0.68, \Omega_m=0.31, \Omega_b=0.049$.

2. **Escaping ionizing emissivity**:
   $$\dot{n}_{\rm ion}(z) = \int_{M_{\rm bright}}^{M_{\rm lim}} \Phi_{\rm UV}(M, z)\, L_{\rm UV}(M)\, \langle\xi_{\rm ion} f_{\rm esc}\rangle(M, z)\, dM, \qquad L_{\rm UV}(M) = 10^{20.6378 - 0.4 M}\ {\rm erg\,s^{-1}\,Hz^{-1}}.$$
   For `Chisholm+22` $f_{\rm esc}(\beta) = A_f 10^{b_f \beta}$ ($A_f=1.3\times10^{-4}, b_f=-1.22$) averaged over Gaussian $\beta \sim \mathcal{N}(\mu, \sigma_\beta^2)$ ($\sigma_\beta=0.34$) with lower cap $\beta \ge \beta_{\rm cap}=-2.7$ and upper cap $f_{\rm esc}\le 1$, we evaluate the **exact closed-form** integral ($k = b_f \ln 10 < 0$, $\beta_{\rm cut}=\max(\beta_{\rm cap}, -\ln A_f / k)$, $f_{\rm cut}=\min(1, A_f e^{k\beta_{\rm cap}})$):
   $$\langle f_{\rm esc}\rangle(\mu) = f_{\rm cut}\,\Phi\!\left(\frac{\beta_{\rm cut}-\mu}{\sigma_\beta}\right) + A_f e^{k\mu + \frac{1}{2}k^2\sigma_\beta^2}\left[1 - \Phi\!\left(\frac{\beta_{\rm cut}-\mu-k\sigma_\beta^2}{\sigma_\beta}\right)\right].$$

3. **Thomson optical depth $\tau_e$**:
   $$\tau_e = c\sigma_T \langle n_{\rm H}\rangle_0 \int_0^{z_{\max}} \frac{(1+z)^2}{H(z)}\left[Q_{\rm HII}(z)(1+y_{\rm He}) + Q_{\rm HeIII}(z)y_{\rm He}\right]\,dz,$$
   with smooth HeII reionization $Q_{\rm HeIII}(z) = \frac{1}{2}[1+\tanh((3.5-z)/0.5)]$ (matching `Ilić, Tristram+25` `arXiv:2504.13254` Sec. 2; instant $z_{\rm HeII}=4.0$ used in Muñoz+24 reproduction differs by $\Delta\tau_e = +0.00027$).

4. **MFP–$\Gamma_{\rm HI}$ clumping factor (dimensionally corrected `Davies+24` Eq. 15–17)**:
   We fix the dimensional typo noted by `Asthana+24` (`arXiv:2412.01906` fn. 2) in `Davies+24` Eq. (16) (dropping the spurious $\nu_{\rm HI}$ in the denominator; Eq. 15 of `Davies+24` is correct):
   $$C_{\rm obs}(z) = \frac{\Gamma_{\rm HI}(z)}{\sigma_0 \lambda_{\rm mfp}(z)\,\alpha_{\rm rec}(T)\,\chi_e\,n_{\rm H}(z)^2} \cdot \frac{\alpha_b+3}{1-4^{-(\alpha_b+3)}} \cdot \frac{1-4^{-(\alpha_b+\alpha_\lambda)}}{\alpha_b+\alpha_\lambda},$$
   with $\sigma_{\rm HI}(\nu)=\sigma_0(\nu/\nu_{\rm HI})^{-3}$ ($\sigma_0=6.304\times10^{-18}\ {\rm cm^2}$) integrated over $[\nu_{\rm HI}, 4\nu_{\rm HI}]$.

5. **Causal `Gnedin+23` (`arXiv:2312.00891` Eqs. 1–4) mini-halo recombination excess**:
   `2312.00891` Eq. (1) fits the *cumulative* ratio $N_{\rm REC}(t|z_i)/N_{\rm UNI}(t|z_i) = 1 + A(z_i)\,t_{100}^{-0.55}$ with $A(z_i) = 5\psi(\Gamma_{-12}(z_i))[(1+z_i)/9]^{-3.8}$ (inaccurate for $t_{100}<1$, regulated below $t_{100,\min}$). Differentiating $N_{\rm REC}-N_{\rm UNI} = N_{\rm UNI}\,A\,t_{100}^{-0.55}$ with respect to $t$ yields the instantaneous excess clumping factor relative to $R_{\rm UNI}(t)$:
   $$\Delta C_{\rm mh}(t) = \frac{\Delta_{\rm var}}{Q(t)} \int_{t_0}^{t} \phi_{\rm deriv}(t, t_i)\,A(z_i)\,\max\!\left(\frac{t-t_i}{100\,{\rm Myr}}, t_{100,\min}\right)^{-0.55} dQ(t_i),$$
   where $\phi_{\rm deriv}=0.45$ in our default constant-$R_{\rm UNI}$ approximation ($\frac{d}{dt_{100}}[t_{100}^{0.45}] = 0.45\,t_{100}^{-0.55}$), and $\phi_{\rm deriv} = \max[0, 1 - 0.55\,\bar{R}_{\rm UNI}(t_i,t)/R_{\rm UNI}(t)]$ in our exact expanding-universe lower-bound check ($\bar{R}_{\rm UNI}=N_{\rm UNI}/(t-t_i)$, clamped at $\ge 0$ where the power-law fit breaks down at large $t/t_i$). The kernel is solved self-consistently by damped fixed-point iteration coupled to $Q_{\rm HII}(z)$ across $\psi_{\rm PL}$, $\psi_{\rm FID}$, $\psi_{\rm SAT}$, $\Gamma_{-12}\in[0.03,1.0]$, and $t_{100,\min}\in[0.01,1.0]$.

6. **Bayesian likelihoods** ([obs_likelihoods.py](file://obs_likelihoods.py)):
   All constraints use normalized split-normal likelihoods with one-sided handling at physical boundaries ($x_{\rm HI}=0$ or $1$):
   - **`Baseline_PR4_Cain25a` ($n_{\rm data}=15$):** Planck PR4 $\tau_e = 0.0576\pm0.00603$ (`arXiv:2504.13254` Eq. 6), `Umeda+25` $x_{\rm HI}(5.0, 5.8, 7.0, 8.6, 10.4)$ (`arXiv:2504.04683` Table 3), `Ďurovčíková+24` QSO DW $x_{\rm HI}(6.10, 6.46, 6.87)$ (`arXiv:2401.10328` Sec. VI, ATON), `Gaikwad+23` $x_{\rm HI}(5.4, 5.6, 5.8, 6.0)$ (`arXiv:2304.02038` Table 3), and `Cain+25a` RT+island-corrected $\dot{n}_{\rm ion}(5.0, 6.0) = (8.70^{+1.15}_{-2.55}, 17.67^{+5.62}_{-8.29})\times10^{50}\ {\rm s^{-1}\,cMpc^{-3}}$ (`arXiv:2503.08778` Sec. 5, in $\log_{10}$). `Mason+25` and `Kundu+26` are **excluded** from `Baseline` to prevent double-counting overlapping DJA/JADES galaxies with `Umeda+25`.
   - **Robustness suites:** `AltA` (swap `Cain+25a` $\to$ `Gaikwad+23` $\dot{n}_{\rm ion}$), `AltB` (swap PR4 $\to$ PR3 `0.054 ± 0.007`), `AltC` (add `Mason+25` + `Kundu+26`), `AltD` ($\tau_e+x_{\rm HI}$ only, dropping $\dot{n}_{\rm ion}$), `AltE` (add `Davies+24` $C_{\rm obs}$ prior $\log_{10}C = \log_{10}(12.4) \pm 0.22$), `AltF` (drop `Gaikwad+23` $z=5.4$ point).
   - **Bayesian evidence $\ln Z$:** Computed directly by scrambled Sobol' QMC over uniform box priors (`N=65,536` for 1–3D, `131,072` for 5D, verified to `262,144` in Sec. 7) with exact likelihood normalization constant.

---

## 3. Literature Audits & Baselines (Module 1 & Module 2)

### 3.1 Muñoz+24 (`arXiv:2404.07250`) Reproduction & $\beta$-Cap Systematic

| Model (`Munoz24` cosmo, $C=3$, $2\times10^4\,$K B, step HeII $z=4$) | Our $\tau_e$ | Paper Table 1 / Text | $z_{50}$ | $z_{\rm end}$ |
|---|---:|---:|---:|---:|
| `R15_preJWST` (`log xi=25.2`, `f=0.20`) | 0.0533 | ~0.055 | 6.79 | 5.84 |
| `M24_S24a_R15f20` (`Simmonds24a`, `f=0.20`) | 0.0798 | ~0.080 | 8.99 | 8.02 |
| `M24_fiducial` (exact pre-cap $\beta \ge -2.7$ integral) | **0.0804** | **0.096** | 8.99 | 8.01 |
| `M24_fid_postcap` (cap $\langle\beta\rangle \ge -2.7$, then $\times 1.578$) | **0.0923** | 0.096 | 10.60 | 8.85 |
| `M24_fid_uncap` (no $\beta$ cap, $\sigma_\beta=0.34$) | **0.0965** | **0.096** | 10.92 | 9.04 |
| `M24_fid_C20` (pre-cap, $C=20$) | 0.0619 | — | 7.59 | 6.19 |
| `M24_postcap_C20` (post-cap, $C=20$) | **0.0725** | ~0.072 ($z_{\rm end}\sim 7.5$, D24 Sec. V) | 8.47 | **7.34** |
| `M24_Endsley23` (pre-cap / post-cap) | 0.0596 / 0.0682 | 0.074 (incl. $\xi$ var.) | 7.37 / 8.14 | 6.30 / 7.12 |
| `M24_const_f10` (`Simmonds24a`, `f=0.10`) | 0.0672 | 0.070 | 8.01 | 6.90 |
| `M24_FB22_turn_post` (`FB22` Eq. 1 incl. turnover, post-cap) | 0.0922 | 0.076 | 10.60 | 8.73 |
| `M24_Mlim17_f15_exact` (`M_lim=-17, f=0.15`) | 0.0515 | ~0.054 (Fig. 3) | 6.51 | 5.59 |
| `M24_Mlim11_f03` (`M_lim=-11, f=0.03`) | 0.0532 | ~0.054 (Fig. 3) | 6.71 | 5.26 |

*Note on `FB22`:* With the exact `FB22` (`arXiv:2207.02233` Eq. 1 & Table 4) turnover ($M_{t,{\rm gal}}=-13.33$ to $-15.40$, $\delta_{\rm gal}=0.43$ to $1.18$), `M24_FB22_turn_post` gives $\tau_e=0.0922$ (pre-cap $0.0793$), higher than Muñoz+24 Table 1's $0.076$ because the turnover only acts faintward of $M_t \approx -13.5$ when $M_{\rm lim}=-13$ (unlike `B21` only vs `D24`, where `FB22` omits the $z>9$ boost if not stitched — `0.076` likely reflects a stronger low-$\alpha$ or `Bouwens+14` $\beta$ difference plus pre-turnover normalization).

### 3.2 `Giovinazzo+26` (`arXiv:2607.22834`) & `Bosman & Davies (2024)` Audit

Integrating the `GLIMPSE_G26` Table 1 DPL over $M_{\rm UV}\in[-23,-13]$ and dividing into Table 2 $\dot{n}_{\rm ion}(z)$ yields $\log_{10}\langle\xi_{\rm ion} f_{\rm esc}\rangle = 24.666 \pm 0.013$ across $z=5\text{--}13$ (nearly constant to $0.01\,$dex), compared to $24.45$ for independent means ($f_{\rm esc}=0.10, \log_{10}\xi_{\rm ion}=25.45$): a **$+0.216\,$dex ($1.65\times$) joint-covariance + Jensen boost**. Compared to `Bosman & Davies (2024, arXiv:2409.08315)` at $z=5$ ($\log_{10}\langle f_{\rm esc}\xi_{\rm ion}\rangle = 24.28^{+0.21}_{-0.20}$ for $M_{\rm lim}=-11$), `G26` lies **$+0.386\,$dex ($1.84\sigma$) higher** (and `Muñoz+24` pre-cap lies $+0.449\,$dex higher; post-cap $+0.649\,$dex higher). On `Baseline` (`G26` cosmo gives $\tau_e=0.0542, z_{\rm end}=5.98$; Planck18 gives $\tau_e=0.0526, z_{\rm end}=6.10$), `G26` yields $\chi^2=35.15$ at $C=3$ and $\chi^2=184.17$ at $C=12$ (whereas the independent product gives $\chi^2=96.19$ at $C=3$).

**Pareto check of "20% of sources with $f_{\rm esc}>0.10$ produce 87% of photons":** For a pure exponential $p(f) \propto e^{-f/0.10}$ on $[0,1]$, $P(f>0.10)=36.8\%$ and their photon share is $73.6\%$. Matching $(20\%, 87\%)$ with mean $0.10$ requires a heavier tail: e.g., an untruncated lognormal with $\sigma = 0.855\,$dex (median $0.019$, mean $0.132$), a **truncated `[0,1]` two-component exponential mixture** ($w_{\rm strong}=0.2475$, scale $0.5693$; $w_{\rm weak}=0.7525$, scale $0.01427$; exact mean $0.1000$, $P(f>0.10)=0.2000$, photon share $0.8700$), or an illustrative **two-point-mass** (delta-function) mixture ($20\%$ at $f=0.435$, $80\%$ at $f=0.01625$, separation $1.43\,$dex, mean $0.10$ — note that plugging those two numbers into truncated exponentials gives mean $0.0777$, $P(f>0.10)=0.156$, photon share $0.807$).

### 3.3 `Davies+24` vs `Asthana+24` Clumping & `Gnedin+23` Mini-Halo Sink

![MFP-implied clumping factor and causal Gnedin+23 mini-halo sink](figures/fig3_sink_mfp_clumping.png)

Using `Zhu+23` (`arXiv:2308.04614` Table 2) $\lambda_{\rm mfp}$ and `Davies+24` (`arXiv:2312.08464` Table 1; `Gaikwad+23` at $z=5.08$) $\Gamma_{12}$ (propagating asymmetric errors with $20{,}000$ MC draws):

| $z$ | $\Gamma_{12}$ | $\lambda_{\rm mfp}$ [pMpc] | $C_B(10^4\,{\rm K},\alpha_\lambda=1)$ | $C_A(10^4\,{\rm K},\alpha_\lambda=3)$ | $C_B(2\times10^4\,{\rm K},\alpha_\lambda=1)$ |
|---:|---:|---:|---:|---:|---:|
| 5.08 | 0.557 (G23) | 9.33 | $11.4\ [6.5,19.3]$ | $3.7\ [2.1,6.2]$ | 20.8 |
| 5.31 | 0.503 (D24) | 5.40 | $14.1\ [10.4,20.0]$ | $4.5\ [3.3,6.4]$ | 25.6 |
| 5.65 | 0.343 (D24) | 3.31 | $11.3\ [6.2,20.5]$ | $3.6\ [2.0,6.6]$ | 20.4 |
| 5.93 | 0.185 (D24) | 0.81 | $19.6\ [10.1,51.3]$ | $6.3\ [3.2,16.5]$ | 35.6 |

Using `Gaikwad+23`'s own self-consistent $\lambda_{\rm mfp}$ at $z=5.6$ ($5.16\,$pMpc) gives $C_B(10^4\,{\rm K},\alpha_\lambda=1)=7.18$ and $C_A(10^4\,{\rm K},\alpha_\lambda=3)=2.30$. **Crucial physical separation:** switching Case B $\to$ Case A divides $C$ by $1.658$ with *zero* change to $C\alpha_{\rm rec}$; only $\alpha_\lambda=1\to 3$ lowers the physical recombination rate ($1.88\times$).

Local-source $\Gamma_{12}$ check ($\alpha_s=2, \alpha_\lambda=1$): `Cain+25a` $\dot{n}_{\rm ion}$ predicts $\Gamma_{12}=0.642$ at $z=5.08$ (vs G23 $0.508$) and $0.168$ at $z=5.93$ (vs D24 $0.185$); `G26` predicts $0.972$ at $z=5.08$ (high) and $0.106$ at $z=5.93$ (low, reflecting its flat $z$-evolution).

For the causal `Gnedin+23` mini-halo kernel using the instantaneous rate derivative ($0.45\times$ constant-$R_{\rm UNI}$, `t100_min=0.1, Delta_var=1.0`, `fig3` right panel):
- **Early Muñoz+24 history** ($C_{\rm base}=3, 10^4\,$K, $\tau_e=0.0738$): $\Delta C_{\rm mh}(z=6) = 0.746, 0.876, 1.167$ for $\Gamma_{-12}=0.15, 0.30, 1.00$ (`FID`), shifting $\tau_e$ by $-0.0023, -0.0027, -0.0034$ ($\Delta z_{\rm end}=-0.30, -0.34, -0.43$). Even with `Delta_var=1.5` ($\Gamma_{-12}=0.30$), $\tau_e = 0.0698$ ($z_{\rm end}=7.33$), and the exact expanding-universe derivative lower bound at $\Gamma_{-12}=0.30$ yields only $\Delta C_{\rm mh}(6)=0.301$ ($\tau_e=0.0715, z_{\rm end}=7.54$) — reinforcing that unresolved mini-halos alone cannot resolve Muñoz+24.
- **Late-viable history** (if wrongly added onto $C_{\rm base}=3$): $\Delta C_{\rm mh}(z=6) = 4.06\text{--}5.83$ ($\Gamma_{-12}=0.15\text{--}1.00$, `FID`; exact expanding lower bound at $\Gamma_{-12}=0.15$: $3.58$) because $((1+z_i)/9)^{-3.8}$ and $t_{100}^{-0.55}$ amplify late ionization; when applied **without double-counting** onto uniform gas ($C_{\rm base}=1.0$, $\Gamma_{-12}=0.15$, `FID`), it gives total $C_{\rm tot}(z=6) = 4.95$ ($\tau_e=0.0395$ vs $0.0436$ at $C=1$). Sensitivity to the short-time regulator $t_{100,\min}\in[0.01,1.0]$ (noting `2312.00891`'s fit becomes inaccurate for $t_{100}<1$) spans $\Delta C_{\rm mh}(6) = 4.92\text{--}2.63$ and $\tau_e = 0.0359\text{--}0.0379$.

---

## 4. 25-Model Literature Matrix (Module 3, Planck 2018 Cosmology)

![Reionization histories and emissivity](figures/fig1_reion_histories.png)

*Caption:* Top: $\log_{10}\dot{n}_{\rm ion}(z)$ vs `Cain+25a` and `Gaikwad+23`. Note the small step in the `Muñoz+24` curve at $z=9\text{--}11$ from stitching `Bouwens+21` to tabulated `Donnan+24` DPL parameters (`Table 3`). Bottom: $x_{\rm HI}(z)$ vs `Umeda+25`, `Ďurovčíková+24`, `Gaikwad+23`, and `Mason+25` (asterisk marks potential galaxy overlap with `Umeda+25`). Teal band: `H6_full5D` 68% posterior.

Selected rows from the 25 evaluated literature configurations (`Baseline_PR4_Cain25a`, $n_{\rm data}=15$; full matrix in `results/summary.json`):

| Model | UVLF / $\xi_{\rm ion}$ / $f_{\rm esc}$ | $C$ ($T$, case) | $\tau_e$ | $z_{50}$ | $z_{\rm end}$ | $\chi^2_{\rm tot}$ ($\tau, x_{\rm HI}, \dot{n}$) |
|---|---|---|---:|---:|---:|---:|
| `01_Munoz24_crisis` | B21+D24 / S24a / Ch22+ZF24 (cap) | 3 (2e4, B) | 0.0777 | 9.26 | 8.17 | 96.55 (11.1, 52.8, 32.7) |
| `02_M24_Davies24_C12` | B21+D24 / S24a / Ch22+ZF24 (cap) | 12 (1e4, B) | 0.0595 | 7.70 | 6.32 | 61.60 (0.1, 28.8, 32.7) |
| `03_M24_Asthana24_CR4.5A` | B21+D24 / S24a / Ch22+ZF24 (cap) | 4.5 (1e4, A) | 0.0652 | 8.19 | 7.01 | 76.02 (1.6, 41.8, 32.7) |
| `04_M24_uncap_beta` | B21+D24 / S24a / Ch22+ZF24 (uncap) | 3 (2e4, B) | 0.0933 | 11.05 | 9.36 | 201.14 (35.0, 66.6, 99.6) |
| `05_M24_VANDELS_fesc` | B21+D24 / S24a / VANDELS | 3 (2e4, B) | 0.0509 | 6.76 | 5.33 | 41.53 (1.2, 30.8, 9.5) |
| `06_PreJWST_R15` | B21+D24 / R15 / 0.20 | 3 (2e4, B) | 0.0515 | 6.92 | 5.97 | 19.97 (1.0, 15.1, 3.9) |
| `07_S24b_Ch22_ZF24_C3` | G26 / S24b / Ch22+ZF24 (cap) | 3 (1e4, B) | 0.0476 | 6.42 | 5.38 | 38.45 (2.8, 31.9, 3.8) |
| `09_S24b_Jecmen26_C3` | G26 / S24b / Jecmen26 SDPL | 3 (1e4, B) | 0.0448 | 6.19 | 5.23 | 153.55 (4.5, 145.2, 3.8) |
| `10_S24b_Jecmen26_C12` | G26 / S24b / Jecmen26 SDPL | 12 (1e4, B) | 0.0357 | 5.24 | <4 | 2002.89 (13.2, 1985.9, 3.8) |
| `13_G26_joint_C3` | G26 / joint `24.666` | 3 (1e4, B) | 0.0526 | 6.98 | 6.10 | 35.15 (0.7, 21.7, 12.8) |
| `14_G26_joint_C12` | G26 / joint `24.666` | 12 (1e4, B) | 0.0439 | 6.13 | 5.23 | 184.10$^\dagger$ (5.1, 166.2, 12.8) |
| `15_Papovich25_all_C3` | G26 / Pap25 / Pap25 low | 3 (1e4, B) | 0.0348 | 5.29 | <4 | 1938.05 (14.3, 1907.9, 15.8) |
| `17_Austin25_C6.2` | G26 / Austin25 / Austin25 (5%) | 6.2 (1e4, B) | 0.0299 | 4.24 | <4 | 3646.90 (21.0, 3602.2, 23.6) |
| `18_Pahl26Calz_Jecmen_C12` | G26 / Pahl26 Calz / Jecmen26 | 12 (1e4, B) | 0.0413 | 5.88 | 4.77 | 713.32 (7.3, 704.0, 2.0) |
| `19_Pahl26SMC_Jecmen_C12` | G26 / Pahl26 SMC / Jecmen26 | 12 (1e4, B) | 0.0502 | 6.75 | 5.92 | 58.77 (1.5, 13.0, 44.3) |
| **`22_S24b_s035_Jec26_C3`** | **G26 / S24b (assumed $\sigma_\xi=0.35$) / Jec26** | **3 (1e4, B)** | **0.0490** | **6.60** | **5.72** | **13.21 (2.1, 9.6, 1.5)** |
| `23_S24b_s035_Jec26_C6.2` | G26 / S24b (assumed $\sigma_\xi=0.35$) / Jec26 | 6.2 (1e4, B) | 0.0450 | 6.22 | 5.28 | 109.02 (4.4, 103.1, 1.5) |
| `25_Pahl26zevol_Jec_C12` | G26 / Pahl26 $z$-evol / Jec26 | 12 (1e4, B) | 0.0465 | 6.41 | 5.21 | 90.64 (3.4, 83.5, 3.7) |

*Dust-law bracket (`Pahl+26`, `arXiv:2510.12177`):* At $C=12$ with `Jecmen+26`, Calzetti (`25.47`) under-ionizes ($\tau_e=0.0413$), while SMC (`25.78`) achieves $\tau_e=0.0502, z_{\rm end}=5.92$ but overshoots `Cain+25a` $\dot{n}_{\rm ion}(5)$ ($\chi^2_{\dot{n}}=44.3$). ($^\dagger$Note: `14_G26_joint_C12` gives $\chi^2=184.10$ using RK4/Simpson vs $184.17$ in Table 6.1 using `FastBasis`/trapezoid.)

### 4.1 Path A Assumed-Scatter Sensitivity & Direct `Jecmen+26` Sec. V.5 Reproduction

**Important clarification on $\sigma_\xi = 0.35\,$dex in Model `22_S24b_s035_Jec26_C3`:** `Simmonds+24b` (`arXiv:2409.01286`) does **not** report a $0.35\,$dex $\xi_{\rm ion}$ scatter — in fact, Sec. 6.1 (below Eq. 8) explicitly states *"We assume that the scatter is negligible"* when integrating the cosmic budget. The value $\sigma_\xi = 0.35\,$dex is **our own assumption**, chosen to lie within independent spectroscopic dispersions reported in `Papovich+25` (`arXiv:2505.08870` Abstract, Sec. IV.1, Table 3: binned Gaussian $\sigma(\log\xi_{\rm ion}|z,M_{\rm UV}) = 0.13\text{--}0.19\,$dex at $M_{\rm UV}<-18$ rising to $0.19\text{--}0.31\,$dex at $-18<M_{\rm UV}<-16$, typically $0.20\text{--}0.30\,$dex and quoted as $\simeq 0.3\,$dex), `Pahl+25` (`arXiv:2407.03399` Abstract & Conclusions: $z>4.6$ 16th–84th percentile half-width $0.36\text{--}0.38\,$dex), and `Pahl+26` (`arXiv:2510.12177` Sec. VI.1: $z>4$ 16th–84th half-width $0.38\text{--}0.40\,$dex; note that observed 16th–84th spreads include measurement errors alongside intrinsic scatter, and applying a lognormal Jensen boost assumes lognormal symmetry and zero negative $\mathrm{Cov}(\xi_{\rm ion}, f_{\rm esc})$).

Although Model `22` has no fitted parameters, its $\chi^2 = 13.21$ fit **depends strongly on this assumed $\sigma_\xi$** (Module `3b`, `GLIMPSE_G26` + `Simmonds+24b` Eq. 4 + `Jecmen+26` SDPL, $C=3$, $10^4\,$K Case B, $M_{\rm lim}=-13$, Planck18):

| Assumed $\sigma_\xi$ [dex] | Jensen factor (+dex) | $\tau_e$ | $z_{50}$ | $z_{\rm end}$ | $\log_{10}\langle\xi f\rangle(z=7)$ | $\chi^2_{\rm tot}$ ($\tau, x_{\rm HI}, \dot{n}$) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 (Model `09`) | $1.000\ (+0.000)$ | 0.0448 | 6.19 | 5.23 | 24.403 | 153.55 (4.5, 145.2, 3.8) |
| 0.20 | $1.112\ (+0.046)$ | 0.0462 | 6.32 | 5.40 | 24.449 | 44.54 (3.6, 38.1, 2.8) |
| 0.25 | $1.180\ (+0.072)$ | 0.0469 | 6.40 | 5.49 | 24.475 | 24.61 (3.1, 19.1, 2.4) |
| 0.30 | $1.269\ (+0.104)$ | 0.0479 | 6.49 | 5.60 | 24.507 | 12.35 (2.6, 7.8, 1.9) |
| **0.35 (Model `22`)** | **$1.384\ (+0.141)$** | **0.0490** | **6.60** | **5.72** | **24.544** | **13.21 (2.1, 9.6, 1.5)** |
| 0.40 | $1.528\ (+0.184)$ | 0.0502 | 6.73 | 5.85 | 24.588 | 15.48 (1.5, 11.9, 2.1) |

*Physical decomposition at $T=10^4\,$K (Module `3b+`):* `Simmonds+24b` Sec. 6.1 also notes that their Prospector $\xi_{\rm ion,0}$ assumes $f_{\rm esc}=0$, so intrinsic $\xi_{\rm ion} = \xi_{\rm ion,0}/(1 - f_{\rm esc})$ is higher by $1/(1-f_{\rm esc})$. Testing this exact conversion alongside `Papovich+25` Table 3's measured $(M_{\rm UV}, z)$-binned Gaussian scatter ($0.13\text{--}0.19\,$dex bright, $0.19\text{--}0.31\,$dex faint; held at the faintest measured bin faintward of $-16$ and for $z>6.5$) on Model `09` shows that concordance at $C=3, 10^4\,$K does not require an ad-hoc uniform $0.35\,$dex scatter, while still failing at $C=12$:

| Variant (`GLIMPSE_G26`, `S24b` Eq. 4, `Jecmen26` SDPL, $10^4\,$K, $M_{\rm lim}=-13$) | $C$ | $\tau_e$ | $z_{50}$ | $z_{\rm end}$ | $\log_{10}\langle\xi f\rangle(z=7)$ | $\chi^2_{\rm tot}$ ($\tau, x_{\rm HI}, \dot{n}$) |
|---|---:|---:|---:|---:|---:|---:|
| `PathA_xi0_escape_corr_C3` ($\xi_{\rm ion,0}/(1-f_{\rm esc})$ only, $\sigma_\xi=0$) | 3 | 0.0468 | 6.39 | 5.47 | 24.471 | 28.17 (3.2, 22.5, 2.5) |
| `PathA_Pap25Tab3_sigma_C3` (`Papovich+25` Table 3 $\sigma_\xi(M,z)$ only) | 3 | 0.0472 | 6.45 | 5.44 | 24.497 | 31.49 (3.0, 25.7, 2.8) |
| `PathA_xi0corr_Pap25Tab3_C3` (both $\xi_{\rm ion,0}/(1-f_{\rm esc})$ & Table 3 $\sigma_\xi$) | 3 | 0.0494 | 6.67 | 5.68 | 24.565 | 12.69 (1.9, 9.0, 1.9) |
| `PathA_xi0corr_Pap25Tab3_C12` (both, at `Davies+24` $C=12$) | 12 | 0.0398 | 5.66 | 4.52 | 24.565 | 1173.04 (8.7, 1162.4, 1.9) |

*Bayesian marginalization over $\sigma_\xi$ and $\xi_{\rm ion}$–$f_{\rm esc}$ covariance (Module `6d`):* Treating $\sigma_\xi \sim \mathrm{Uniform}(0, 0.45)\,$dex honestly as 1 free parameter on Model `09` (`H_PathA_free_sigma`, $C=3, 10^4\,$K) yields posterior $\sigma_\xi = 0.339^{+0.039}_{-0.043}\,$dex on `Baseline` ($\chi^2_{\min}=12.32, \tau_e=0.0487$), explaining why Model `22`'s fixed $0.35\,$dex sits near the likelihood peak. Model `22` also assumes zero negative correlation $\rho_{\xi f}=\mathrm{Corr}(\log\xi_{\rm ion}, \log f_{\rm esc})$: for effective $\sigma_{\log f}=0.30\,$dex alongside $\sigma_\xi=0.35\,$dex, $\rho_{\xi f} = -0.3$ ($-0.073\,$dex) raises $\chi^2$ from $13.21 \to 26.95$ ($z_{\rm end}=5.48$), and $\rho_{\xi f} = -0.5$ ($-0.121\,$dex) yields $\chi^2=93.04$ ($z_{\rm end}=5.31, \tau_e=0.0454$; whereas $\rho_{\xi f}=+0.1, +0.3$ give $\chi^2=14.48, 18.17$).

**Direct scatter-free reproduction of `Jecmen+26` Sec. V.5 and high-$C$ breakdown (Module `3c`, $\sigma_\xi=0$):** Why did `Jecmen et al. (2026, arXiv:2601.19995, Sec. V.5)` already match $\tau_e$ and $x_{\rm HI}(z)$ ($z_{50}\sim 6.7$) at $C=3$ *without* adding $\sigma_\xi$? Because they ran `Muñoz+24`'s code with $T=2\times 10^4\,$K Case B ($1.815\times$ smaller $\alpha_B$ than $10^4\,$K), the $z\sim 6.5$ `Simmonds+24b` App. D Table 4 relation ($\log_{10}\xi_{\rm ion}=-0.03 M_{\rm UV}+24.88\simeq 25.4$, $\sim +0.10\,$dex higher than Eq. 4's $25.294-0.001 z$), and $M_{\rm lim}=-12$. Reproducing those exact ingredients with $\sigma_\xi=0$ matches `Jecmen+26`'s $z_{50}\sim 6.7$ and achieves $\chi^2=12.11\text{--}18.45$ for their SDPL $f_{\rm esc}$ at $C=3$ (whereas their constant-$14\%$ $f_{\rm esc}$ variant finishes earlier at $z_{\rm end}=6.17$ with $\chi^2=32.27$, $\Delta\chi^2=+13.8$ worse than SDPL on `GLIMPSE_direct`), while demonstrating quantitatively that `Jecmen+26`'s solution **breaks down at higher clumping** ($C=6.2$ or $12$ at $10^4\,$K):

| Model ($\sigma_\xi = 0$, `S24b` Table 4 $z\sim 6.5$, $M_{\rm lim}=-12$) | UVLF / $f_{\rm esc}$ / Cosmo | $C$ ($T$) | $\tau_e$ | $z_{50}$ | $z_{\rm end}$ | $\chi^2_{\rm tot}$ ($\tau, x_{\rm HI}, \dot{n}$) |
|---|---|---|---:|---:|---:|---:|
| `Jec26_V5_G26_T2e4_M12_M24cos` | G26 / SDPL / M24 | 3 (2e4) | 0.0522 | 6.62 | 5.72 | 12.11 (0.8, 9.6, 1.8) |
| `Jec26_V5_G26_T2e4_M12_P18` | G26 / SDPL / P18 | 3 (2e4) | 0.0505 | 6.75 | 5.85 | 15.03 (1.4, 11.9, 1.8) |
| `Jec26_V5_dir_T2e4_M12_M24cos` | GLIMPSEdir / SDPL / M24 | 3 (2e4) | 0.0527 | 6.69 | 5.81 | 15.57 (0.7, 11.8, 3.2) |
| `Jec26_V5_dir_T2e4_M12_P18` | GLIMPSEdir / SDPL / P18 | 3 (2e4) | 0.0509 | 6.80 | 5.94 | 18.45 (1.2, 14.1, 3.2) |
| `Jec26_V5_dir_f14_T2e4_M12_P18` | GLIMPSEdir / 14% / P18 | 3 (2e4) | 0.0529 | 6.97 | 6.17 | 32.27 (0.6, 21.9, 9.7) |
| `Jec26_V5_G26_T1e4_M12_P18` | G26 / SDPL / P18 | 3 (1e4) | 0.0482 | 6.52 | 5.63 | 14.65 (2.4, 10.5, 1.8) |
| `Jec26_V5_G26_C6.2_T1e4_M12` | G26 / SDPL / P18 | 6.2 (1e4) | 0.0442 | 6.14 | 5.19 | 193.31 (4.9, 186.6, 1.8) |
| `Jec26_V5_G26_C12_T1e4_M12` | G26 / SDPL / P18 | 12 (1e4) | 0.0393 | 5.66 | 4.52 | 1156.31 (9.2, 1145.3, 1.8) |

![Path A scatter sensitivity and Jecmen+26 Sec. V.5 reproduction](figures/fig6_pathA_jecmen26_sensitivity.png)

*Caption:* Left: Baseline $\chi^2_{\rm tot}$ ($n_{\rm data}=15$, blue circles) and $z_{\rm end}$ (red squares) vs our assumed $\sigma_\xi$ for Path A (`C=3, 10^4 K`, `Simmonds+24b` Eq. 4), compared to the scatter-free `Jecmen+26` Sec. V.5 reproduction ($T=2\times 10^4\,$K, $z\sim 6.5$ $\xi_{\rm ion}$, $M_{\rm lim}=-12$, green dashed) and Path B `H2_zevol_C12` (purple dotted). Right: $x_{\rm HI}(z)$ trajectories illustrating why Model 09 under-ionizes, how Model 22 ($\sigma_\xi=0.35$) reproduces `Jecmen+26` Sec. V.5, how `Jecmen+26` inputs break down at $C=12$ ($10^4\,$K), and how Path B restores concordance.

---

## 5. Exact Shapley Attribution & Sobol' Variance Decomposition (Modules 4 & 5)

![Shapley and Sobol sensitivity decomposition](figures/fig2_shapley_sobol.png)

- **Design C ($2^4=16$, fixed $M_{\rm lim}=-13$, `Jecmen+26` $f_{\rm esc}$):** total $\Delta\tau_e = 0.0357 - 0.0777 = -0.0420$. Exact Shapley shares: $\xi_{\rm ion}$ (`S24a`$\to$`S24b`): $-0.0211$ ($50.2\%$), Sink (`C=3,2e4`$\to$`C=12,1e4`): $-0.0152$ ($36.2\%$), $f_{\rm esc}$ (`Ch22+ZF24`$\to$`Jecmen+26`): $-0.0041$ ($9.8\%$), UVLF (`B21+D24`$\to$`GLIMPSE_G26`): $-0.0016$ ($3.8\%$).
- **Design B ($2^4=16$, fixed $M_{\rm lim}=-13$, `Papovich+25` $f_{\rm esc}$):** total $\Delta\tau_e = 0.0277 - 0.0777 = -0.0500$. Exact Shapley shares: $f_{\rm esc}$: $-0.0204$ ($40.8\%$), $\xi_{\rm ion}$: $-0.0163$ ($32.6\%$), Sink: $-0.0121$ ($24.2\%$), UVLF: $-0.0013$ ($2.6\%$).
- **Design A ($2^5=32$, additionally shifting $M_{\rm lim}: -13 \to -15$):** total $\Delta\tau_e = 0.0328 - 0.0777 = -0.0449$, $\Delta\log_{10}\dot{n}_{\rm ion}(7) = -0.803$. Shapley $\phi(\Delta\tau_e)$: $\xi_{\rm ion}$ ($-0.0194$), Sink ($-0.0146$), $M_{\rm lim}$ ($-0.0073$), $f_{\rm esc}$ ($-0.0023$), UVLF ($-0.0013$). Single-step shifts from crisis: $\xi_{\rm ion}$ ($-0.0252$), Sink ($-0.0182$), $M_{\rm lim}$ ($-0.0124$), $f_{\rm esc}$ ($-0.0072$), UVLF ($-0.0005$).
- **Sobol' Global Variance Decomposition** (`N_base=16,384`, parameter ranges: $\log_{10}\xi_{\rm ion}\in[25.2,25.8]$, $\log_{10}f_{\rm esc}\in[-1.6,-0.7]$, $\eta_M\in[-0.08,0.12]$, $\gamma_z\in[-0.5,1.5]$, $M_{\rm lim}\in[-17,-11]$, $\log_{10}C\in[\log_{10}2,\log_{10}15]$, $\Delta\log_{10}\phi^\star\in[-0.25,0.25]$, $\Delta\alpha\in[-0.15,0.15]$ pivoted at $-17$):

| Parameter | $S_1(\tau_e)$ | $S_T(\tau_e)$ | $S_T(z_{50})$ | $S_T(\log\dot{n}_7)$ | $S_T(f_{\rm bright,7})$ |
|---|---:|---:|---:|---:|---:|
| $\log_{10} f_{\rm esc}$ | 0.400 | **0.429** | 0.452 | 0.454 | 0.000 |
| $\log_{10} \xi_{\rm ion}$ | 0.174 | **0.190** | 0.203 | 0.202 | 0.000 |
| $M_{\rm UV}^{\rm lim}$ | 0.121 | **0.171** | 0.162 | 0.193 | **0.563** |
| $\Delta\log_{10}\phi^\star$ | 0.120 | **0.133** | 0.142 | 0.140 | 0.000 |
| $\log_{10} C_{\rm eff}$ | 0.092 | **0.105** | 0.107 | 0.000 | 0.000 |
| $\eta_M$ | 0.003 | 0.029 | 0.032 | 0.026 | **0.333** |
| $\gamma_z$ | 0.009 | 0.020 | 0.012 | 0.008 | 0.000 |
| $\Delta\alpha$ (piv. $-17$) | 0.001 | 0.012 | 0.014 | 0.011 | 0.119 |

*Convergence:* $S_T(\tau_e)$ moves by $\le 0.001$ across every parameter from $N_{\rm base}=4{,}096 \to 16{,}384$.

---

## 6. Joint Bayesian Inference, Model Comparison & Population Attribution (Modules 6 & 7)

![Source-sink and emissivity-cutoff degeneracies](figures/fig4_bayesian_posteriors.png)

### 6.1 Model Comparison (`Baseline_PR4_Cain25a`, $n_{\rm data}=15$, & `AltE` incl. `Davies+24` $C_{\rm obs}$, $n_{\rm data}=16$)

All parametric models use `GLIMPSE_G26`, $T=10^4\,$K Case B, $M_{\rm lim}=-13$ (unless free), and $\log_{10}\langle\xi_{\rm ion} f_{\rm esc}\rangle = \log_{10}(\xi f)_6 + \eta_M(M+17) + \gamma_z\log_{10}[(1+z)/7]$ (note $(1+z)/7=1$ at $z=6$).

| Model ($k$ params) | `Base` $\ln B$ | `Base` $\chi^2_{\min}$ | `Base` AIC/BIC | `Base` $\tau_e$ | `Base` $z_{\rm end}$ | `AltE` $\ln B$ | `AltE` $\chi^2_{\min}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `H0_flat_C3` (1) | 0.00 | 13.26 | 15.26 / 15.96 | 0.0483 | 5.68 | 0.00 | 21.10 |
| `H0_flat_C6.2` (1) | $-3.69$ | 19.35 | 21.35 / 22.06 | 0.0472 | 5.59 | — | — |
| `H0_flat_C12` (1) | $-15.36$ | 42.70 | 44.70 / 45.40 | 0.0468 | 5.57 | $-11.44$ | 42.70 |
| `H1_Mslope_C3` (2) | $+0.21$ | 11.20 | 15.20 / 16.62 | 0.0492 | 5.70 | — | — |
| `H1_Mslope_C12` (2) | $-6.21$ | 19.57 | 23.57 / 24.98 | 0.0481 | 5.57 | — | — |
| `H2_zevol_C3` (2) | $+0.47$ | 9.24 | 13.24 / 14.66 | 0.0522 | 5.61 | $+0.47$ | 17.09 |
| **`H2_zevol_C12` (2)** | $+0.88$ | 6.11 | **10.11 / 11.53** | **0.0590** | **5.50** | **$+4.80$** | **6.12** |
| **`H3_Mz_C6.2` (3)** | **$+1.38$** | 6.44 | 12.44 / 14.56 | **0.0546** | **5.58** | — | — |
| `H4_Mlim_C3` (2) | $-0.62$ | 12.22 | 16.22 / 17.63 | 0.0485 | 5.68 | — | — |
| `H5_freeC` (2) | $-0.66$ | 13.28 | 17.28 / 18.70 | 0.0488 | 5.71 | $-0.97$ | 19.07 |
| **`H6_full5D` (5)** | $+0.45$ | **5.06** | 15.06 / 18.60 | **0.0545** | **5.58** | **$+3.46$** | **5.08** |
| `H_G26_fixed_C3` (0) | $-7.07$ | 35.15 | 35.15 / 35.15 | 0.0526 | 6.10 | $-7.07$ | 43.00 |
| `H_G26_fixed_C12` (0) | $-81.57$ | 184.17 | 184.17 / 184.17 | 0.0439 | 5.23 | — | — |
| `Muñoz+24 crisis` (0) | **$-37.76$** | 96.55 | — | 0.0777 | 8.17 | — | — |

*Apples-to-apples Bayesian evidence for Path A and `Jecmen+26` Sec. V.5 vs Path B (`H2_zevol_C12`, Module `6d`):* In `AltE`, `Davies+24`'s $C_{\rm obs}$ is defined at $10^4\,$K Case B, so `Jecmen+26` Sec. V.5 ($C=3, T=2\times 10^4\,$K) corresponds to $C_{\rm eff}(10^4\,{\rm K}) = 1.65$. Without a high-$C$ constraint (`Baseline`), Path A and `Jecmen+26` SDPL are modestly favored over `H2_zevol_C12` due to fewer free parameters, whereas adding `Davies+24` $C_{\rm obs}$ (`AltE`) or `Mason+25`+`Kundu+26` (`AltC`) flips the Bayes factor to Path B (`H2_zevol_C12`), and `Jecmen+26`'s constant-$14\%$ $f_{\rm esc}$ variant is decisively disfavored in both suites:

| Path A / `Jecmen+26` model ($k$ params) | $C_{\rm eff}(10^4\,{\rm K})$ | `Base` $\ln B_{\rm vs\,H0}$ | `Base` $\ln B_{\rm vs\,H2}$ | `AltE` $\ln B_{\rm vs\,H0}$ | `AltE` $\ln B_{\rm vs\,H2}$ |
|---|---:|---:|---:|---:|---:|
| `09_S24b_Jecmen26_C3` ($\sigma_\xi=0$, 0) | 3.00 | $-66.26$ | $-67.14$ | $-66.26$ | $-71.06$ |
| `22_S24b_s035_Jec26_C3` (fixed $0.35$, 0) | 3.00 | $+3.90$ | $+3.03$ | $+3.90$ | $-0.89$ |
| `PathA_xi0corr_Pap25Tab3_C3` (0) | 3.00 | $+4.17$ | $+3.29$ | $+4.17$ | $-0.63$ |
| **`H_PathA_free_sigma`** ($\sigma_\xi\in[0,0.45]$, 1) | **3.00** | **$+2.39$** | **$+1.51$** | **$+2.39$** | **$-2.41$** |
| `Jec26_V5_G26_T2e4_M12_P18` (SDPL, 0) | 1.65 | $+3.00$ | $+2.12$ | $-1.00$ | $-5.79$ |
| `Jec26_V5_dir_T2e4_M12_P18` (SDPL, 0) | 1.65 | $+1.29$ | $+0.41$ | $-2.70$ | $-7.50$ |
| `Jec26_V5_dir_f14_T2e4_M12_P18` ($14\%$, 0) | 1.65 | $-5.63$ | $-6.50$ | $-9.62$ | $-14.42$ |

(Across the remaining suites, `H_PathA_free_sigma` gives $\ln B_{\rm vs\,H2} = +2.83$ [`AltA`], $+2.51$ [`AltB`], $-2.10$ [`AltC`], $+0.86$ [`AltD`], $+1.68$ [`AltF`], with posterior $\sigma_\xi = 0.328\text{--}0.364\,$dex; varying the $\sigma_\xi$ prior width from $[0.20, 0.40]$ to $[0.00, 0.60]\,$dex shifts $\ln B_{\rm vs\,H2}$ over $+2.25$ to $+1.23$ on `Baseline` and $-1.67$ to $-2.69$ on `AltE`, preserving the evidence flip across all tested priors.)

### 6.2 Robustness Across All Seven Likelihood Suites (`H6_full5D` & `H2_zevol_C12`)

| Likelihood suite | `H2_zevol_C12` $\ln B$ | `H6_full5D` $\ln B$ | `H6` $\gamma_z$ (16–50–84%) | `H6` $\log_{10}C_{\rm eff}$ | `H6` $\tau_e$ |
|---|---:|---:|---:|---:|---:|
| `Baseline` (PR4 + Cain25a) | $+0.88$ | $+0.45$ | $2.41\ [1.20, 3.31]$ | $0.76\ [0.44, 1.00]$ | $0.0545\ [0.0513, 0.0584]$ |
| `AltA` (Gaikwad23 $\dot{n}_{\rm ion}$) | $-0.60$ | $+0.85$ | $2.34\ [1.23, 3.29]$ | $0.52\ [0.20, 0.77]$ | $0.0547\ [0.0513, 0.0584]$ |
| `AltB` (Planck PR3) | $-0.17$ | $-0.21$ | $2.00\ [0.86, 3.15]$ | $0.73\ [0.37, 0.95]$ | $0.0533\ [0.0502, 0.0574]$ |
| `AltC` (+Mason25, Kundu26) | $+4.83$ | $+3.74$ | $2.98\ [2.23, 3.69]$ | $0.84\ [0.59, 1.06]$ | $0.0575\ [0.0542, 0.0605]$ |
| `AltD` ($\tau_e+x_{\rm HI}$ only) | $+1.05$ | $+0.94$ | $2.38\ [1.19, 3.31]$ | $0.68\ [0.21, 1.21]$ | $0.0545\ [0.0508, 0.0584]$ |
| `AltE` (+Davies24 $C_{\rm obs}$) | **$+4.80$** | **$+3.46$** | $2.57\ [1.71, 3.47]$ | $0.95\ [0.80, 1.11]$ | $0.0567\ [0.0526, 0.0593]$ |
| `AltF` (no G23 $z=5.4$) | $+0.71$ | $+0.40$ | $2.39\ [1.17, 3.30]$ | $0.75\ [0.43, 0.98]$ | $0.0544\ [0.0512, 0.0583]$ |

*Sensitivity to UVLF:* Switching `GLIMPSE_G26` ($M_{\rm lim}=-13$) to `GLIMPSE_direct` (`Atek+26`+`Chemerynska+25`, $M_{\rm lim}=-12$) at $C=12$ shifts the flat fit only from $\log_{10}(\xi f)=24.769$ ($\chi^2=42.70$) to $24.695\pm0.010$ ($\chi^2=41.92$, $\tau_e=0.0469$).

*High-$z$ physical cap sensitivity (`FastBasis.ndot_batch` now matches `compute_ndot_ion` at default $\log_{10}(\xi f)\le 26.5$):* For `H2_zevol_C12` (`AltE`), the median power law crosses $f_{\rm esc}=1$ at $z=10.89$ if $\log_{10}\xi_{\rm ion}=25.5$ ($z=13.69$ if $25.8$), reaching $\log_{10}(\xi f)=25.39$ ($z=10$), $25.63$ ($z=12$), $25.92$ ($z=15$), and $26.31$ ($z=20$). Among saved `Baseline` posterior draws, `H2_zevol_C12` (`H6_full5D` at $M_{\rm lim}$) exceeds `25.8` for $1.6\%$ ($21.3\%$) at $z=12$, $78.8\%$ ($33.7\%$) at $z=15$, and $98.5\%$ ($50.2\%$; $>26.5$: $13.5\%$ vs $15.6\%$) at $z=20$. However, imposing hard caps barely alters evidences or slopes (`N=65,536`, `AltE`):

| Hard cap $\log_{10}(\xi f)\le$ | `H2_zevol_C12` $\ln Z$ | `H2` $\gamma_z$ (med / mean) | `H2` $\tau_{e,50}$ | `H6_full5D` $\ln Z$ | `H6` $\gamma_{z,50}$ | `H6` $\tau_{e,50}$ |
|---|---:|---:|---:|---:|---:|---:|
| None | 15.3631 | 3.272 / 3.230 | 0.0590 | 14.1071 | 2.527 | 0.0572 |
| **26.5 (default)** | **15.3633** | **3.272 / 3.230** | **0.0590** | **14.1085** | **2.528** | **0.0572** |
| 26.0 | 15.3834 | 3.283 / 3.241 | 0.0592 | 14.1236 | 2.545 | 0.0567 |
| 25.8 | 15.4128 | 3.295 / 3.254 | 0.0589 | 14.1474 | 2.617 | 0.0562 |

*Declining-$C(z)$ check on Path B (`AltE`, Module `6d`):* Parameterizing $C(z) = \max[1.5,\, 12((1+z)/7)^{-\beta_C}]$ anchored at $C(6)=12$ reduces the required $\gamma_z$ and $f_{\rm esc}(z=10)$ while keeping positive `AltE` evidence (`N=32,768` QMC): $\beta_C = 0.0, 1.0, 1.5, 2.0$ ($C(10)=12.0, 7.6, 6.1, 4.9$) give $\ln B_{\rm vs\,H0} = +4.81, +3.60, +2.81, +1.91$, $\chi^2_{\min} = 6.12, 7.99, 9.38, 10.87$, $\gamma_z = 3.27, 2.72, 2.47, 2.19$, and median $f_{\rm esc}(z=10) = 0.77, 0.60, 0.53, 0.47$ for $\log_{10}\xi_{\rm ion}=25.5$ ($0.39, 0.30, 0.27, 0.24$ for $25.8$).

**Derived escaping ionizing emissivity $\log_{10}\dot{n}_{\rm ion}(z)\ [{\rm s^{-1}\,cMpc^{-3}}]$ (16–50–84%, `Baseline`):**
- `H6_full5D`: $z=5$: $50.91\ [50.80, 50.98]$; $z=6$: $50.94\ [50.83, 51.07]$; $z=7$: $50.85\ [50.68, 51.03]$; $z=8$: $50.77\ [50.57, 50.98]$; $z=9$: $50.69\ [50.45, 50.93]$; $z=10$: $50.61\ [50.34, 50.88]$; $z=12$: $50.40\ [50.05, 50.72]$.
- `H2_zevol_C12`: $z=5$: $50.99\ [50.96, 51.03]$; $z=6$: $51.13\ [51.12, 51.14]$; $z=7$: $51.10\ [51.07, 51.12]$; $z=8$: $51.07\ [51.03, 51.11]$; $z=9$: $51.04\ [50.97, 51.09]$; $z=10$: $51.00\ [50.92, 51.07]$; $z=12$: $50.86\ [50.74, 50.96]$.

### 6.3 Galaxy Luminosity & Redshift Population Attribution

![Posterior population attribution vs conditional fixed-relation models](figures/fig5_population_attribution.png)

*Caption:* Left: Posterior 16–84% (thick bars), 5–95% (thin bars), and median (open markers) fractions of $\dot{n}_{\rm ion}(z=7)$ supplied by faint galaxies ($M_{\rm UV}>-18$, blue) and intermediate-faint galaxies ($M_{\rm UV}\in[-18,-14]$, orange) across free-luminosity Bayesian fits (`H6_full5D` vs its uniform prior, `H6_Mlim13_4D`, `H3_Mz_C6.2`, `H4_Mlim_C3`, `H1_Mslope_C3`), contrasted with the conditional point values of viable fixed-relation models below the dashed divider. Right: Faint-galaxy share $f(M_{\rm UV}>-18)$ across $z=5\text{--}14$ for the `H6_full5D` `Baseline` (teal) and `AltE` (purple hatched) 16–84% posterior bands versus conditional curves for viable fixed-relation models (and the rejected `Muñoz+24` crisis curve in red dotted for contrast).

**Key finding — global reionization data do not determine which galaxies dominate:** Global observables ($\tau_e$, $x_{\rm HI}(z)$, and $\dot{n}_{\rm ion}(z=5,6)$, even when adding the `Davies+24` $C_{\rm obs}$ prior in `AltE`) constrain only the *integrated* ionizing emissivity $\dot{n}_{\rm ion}(z)$, leaving the luminosity slope $\eta_M$ and faint-end cutoff $M_{\rm lim}$ strongly degenerate with $\gamma_z$ and $\log_{10}(\xi f)_6$. Evaluating the luminosity shares directly across the full QMC posterior samples (rather than plugging marginal medians into a single point model, which artificially compressed $M_{\rm UV}\in[-18,-14]$ by setting $M_{\rm lim}=-14.18$ and zeroing out $M_{\rm UV}>-14$) yields wide posteriors that span both faint-dominated and bright-dominated regimes:

**Table 6.3a — Full Posterior Luminosity Shares from Free-Luminosity / Free-Cutoff Bayesian Fits (16–50–84%):**

| Model / Suite (ESS) | $z=7$: $M_{\rm UV}>-18$ (16–50–84%) | $z=7$: $[-18,-14]$ | $z=7$: $P(<68\%)$ / $P(\text{bright}>50\%)$ | $z=10$: $M_{\rm UV}>-18$ | $z=10$: $[-18,-14]$ | $z=7$ median mag $Q_{50}$ (16–50–84%) |
|---|---:|---:|---:|---:|---:|---:|
| `H6_full5D` Prior (uniform box) | $22.3\text{--}49.6\text{--}84.7\%$ | $21.5\text{--}40.9\text{--}64.5\%$ | $67.8\%$ / $50.5\%$ | $24.1\text{--}52.1\text{--}86.5\%$ | $22.9\text{--}41.7\text{--}66.0\%$ | $-18.02\ [-19.24, -15.43]$ |
| **`H6_full5D` (`Baseline`, 394)** | **$28.3\text{--}62.5\text{--}90.5\%$** | **$26.4\text{--}45.3\text{--}67.5\%$** | **$58.8\%$ / $38.7\%$** | **$30.4\text{--}64.8\text{--}91.8\%$** | **$27.1\text{--}44.9\text{--}68.9\%$** | **$-17.34\ [-18.89, -14.60]$** |
| **`H6_full5D` (`AltE`, 122)** | **$39.6\text{--}74.5\text{--}94.1\%$** | **$29.8\text{--}48.2\text{--}68.6\%$** | **$46.7\%$ / $25.9\%$** | **$42.2\text{--}76.9\text{--}95.2\%$** | **$30.4\text{--}47.4\text{--}70.1\%$** | **$-16.50\ [-18.47, -14.13]$** |
| `H6_full5D` (`AltA` G23 $\dot{n}$, 661) | $28.4\text{--}59.3\text{--}88.7\%$ | $27.0\text{--}44.8\text{--}66.5\%$ | $61.4\%$ / $41.1\%$ | $30.5\text{--}61.7\text{--}90.4\%$ | $27.7\text{--}45.1\text{--}67.7\%$ | $-17.50\ [-18.94, -14.81]$ |
| `H6_full5D` (`AltB` PR3, 489) | $29.9\text{--}63.3\text{--}91.1\%$ | $27.2\text{--}45.7\text{--}67.7\%$ | $56.3\%$ / $36.5\%$ | $32.0\text{--}66.1\text{--}92.7\%$ | $27.9\text{--}45.9\text{--}69.2\%$ | $-17.24\ [-18.82, -14.48]$ |
| `H6_full5D` (`AltC` +M25/K26, 193) | $28.6\text{--}61.3\text{--}88.4\%$ | $26.1\text{--}44.5\text{--}67.7\%$ | $61.0\%$ / $38.8\%$ | $30.5\text{--}64.0\text{--}89.8\%$ | $27.5\text{--}44.9\text{--}69.4\%$ | $-17.44\ [-18.89, -14.82]$ |
| `H6_full5D` (`AltD` no $\dot{n}$, 1194) | $27.5\text{--}59.8\text{--}87.7\%$ | $25.5\text{--}44.6\text{--}67.2\%$ | $61.2\%$ / $41.4\%$ | $29.2\text{--}62.4\text{--}89.3\%$ | $26.6\text{--}44.7\text{--}68.8\%$ | $-17.49\ [-19.02, -14.90]$ |
| `H6_full5D` (`AltF` no z=5.4, 434) | $28.1\text{--}61.2\text{--}89.3\%$ | $26.6\text{--}45.2\text{--}67.5\%$ | $60.2\%$ / $40.1\%$ | $30.3\text{--}63.4\text{--}91.0\%$ | $27.1\text{--}45.0\text{--}68.9\%$ | $-17.45\ [-18.91, -14.77]$ |
| `H6` Shear-QMC (`Base`, 1446)$^\dagger$ | $29.2\text{--}63.6\text{--}89.9\%$ | $26.3\text{--}44.9\text{--}69.3\%$ | $54.9\%$ / $36.8\%$ | $31.0\text{--}66.3\text{--}91.4\%$ | $26.7\text{--}45.2\text{--}71.1\%$ | $-17.24\ [-18.89, -14.68]$ |
| `H6` Shear-QMC (`AltE`, 487)$^\dagger$ | $41.6\text{--}74.7\text{--}92.8\%$ | $30.2\text{--}47.4\text{--}71.9\%$ | $40.1\%$ / $22.5\%$ | $43.6\text{--}76.9\text{--}94.0\%$ | $29.5\text{--}47.9\text{--}73.6\%$ | $-16.46\ [-18.34, -13.90]$ |
| `H3_Mz_C6.2` (`Base`, $M=-13$, 444) | $42.6\text{--}74.9\text{--}92.2\%$ | $38.0\text{--}54.2\text{--}58.4\%$ | $41.9\%$ / $23.2\%$ | $45.8\text{--}77.6\text{--}93.4\%$ | $40.3\text{--}53.9\text{--}58.1\%$ | $-16.07\ [-18.45, -14.54]$ |
| `H6_Mlim13_4D` (`Base`, $M=-13$, 176) | $43.9\text{--}77.6\text{--}92.9\%$ | $39.0\text{--}54.8\text{--}58.4\%$ | $36.9\%$ / $20.2\%$ | $47.1\text{--}80.1\text{--}93.9\%$ | $41.2\text{--}54.0\text{--}58.1\%$ | $-15.84\ [-18.38, -14.48]$ |
| `H6_Mlim13_4D` (`AltE`, $M=-13$, 66) | $60.9\text{--}85.5\text{--}93.5\%$ | $50.4\text{--}56.2\text{--}58.6\%$ | $22.4\%$ / $7.8\%$ | $64.1\text{--}87.4\text{--}94.5\%$ | $49.5\text{--}55.3\text{--}58.1\%$ | $-15.14\ [-17.23, -14.42]$ |
| `H4_Mlim_C3` (`Base`, $\eta=\gamma=0$, 1297) | $64.4\text{--}71.2\text{--}74.3\%$ | $44.1\text{--}49.2\text{--}58.0\%$ | $29.3\%$ / $1.7\%$ | $67.2\text{--}74.4\text{--}77.6\%$ | $43.3\text{--}49.4\text{--}60.0\%$ | $-16.27\ [-17.04, -15.78]$ |
| `H1_Mslope_C3` (`Base`, $\gamma=0$, 1699) | $76.4\text{--}88.4\text{--}94.4\%$ | $53.3\text{--}56.9\text{--}58.6\%$ | $5.6\%$ / $0.2\%$ | $79.0\text{--}90.0\text{--}95.3\%$ | $52.1\text{--}56.4\text{--}58.2\%$ | $-14.88\ [-15.94, -14.33]$ |

($^\dagger$Exact unit-Jacobian shear-QMC verification in $\log_{10}\dot{n}_{\rm ion}(6)\in[50.45,51.45]$, $N=262{,}144$, giving $\ln Z=14.3832$ on `Baseline` and $14.1117$ on `AltE`, with $0.1\text{--}99.9\%$ posterior support inside $[50.66, 51.27]$.)

Five diagnostics confirm that this indeterminacy is physical rather than a prior, ceiling, or UVLF artifact:
1. *Prior vs posterior width:* On `Baseline`, the `H6_full5D` 16–84% width for $f(M_{\rm UV}>-18)$ at $z=7$ ($62.2$ percentage points; 5–95%: $16.1\text{--}95.7\%$) is virtually identical to the uniform prior ($62.4$ pp; $22.3\text{--}84.7\%$); adding the `Davies+24` $C_{\rm obs}$ prior (`AltE`) narrows it only slightly to $54.5$ pp ($39.6\text{--}94.1\%$, 5–95%: $21.8\text{--}96.1\%$), with $25.9\%$ ($22.5\%$ in high-ESS shear-QMC) of the posterior still bright-dominated ($M_{\rm UV}<-18$ supplying $>50\%$). Cumulative emitted photons over $z=5.5\text{--}15$ show the same spread: $M_{\rm UV}>-18$ spans $26.2\text{--}89.6\%$ (`Baseline`) and $37.4\text{--}93.8\%$ (`AltE`), while $M_{\rm UV}\in[-18,-14]$ spans $24.7\text{--}66.1\%$ and $29.5\text{--}66.7\%$.
2. *Tighter $|\eta_M|$ priors:* Restricting the `H6_full5D` posterior to $|\eta_M|\le 0.15$ still yields $z=7$ 16–84% ranges of $35.7\text{--}82.9\%$ (`Baseline`, $66.4\%$ below $68\%$, $38.4\%$ bright-dominated) and $41.7\text{--}86.6\%$ (`AltE`, $56.7\%$ below $68\%$, $27.9\%$ bright-dominated) for $M_{\rm UV}>-18$, and $34.2\text{--}63.9\%$ / $36.2\text{--}65.7\%$ for $[-18,-14]$. Even $|\eta_M|\le 0.10$ leaves $40.1\text{--}79.4\%$ (`Baseline`, $30.6\%$ bright-dominated) and $47.2\text{--}83.0\%$ (`AltE`, $20.3\%$ bright-dominated).
3. *Fixing $M_{\rm lim}=-13$ to GLIMPSE depth:* Even with $M_{\rm lim}=-13$ held fixed, our highest-evidence `Baseline` model `H3_Mz_C6.2` ($\ln B=+1.38, \chi^2_{\min}=6.44$) gives $42.6\text{--}92.2\%$ ($23.2\%$ bright-dominated) for $M_{\rm UV}>-18$ and $38.0\text{--}58.4\%$ for $[-18,-14]$ at $z=7$; the 4D fixed-cutoff check `H6_Mlim13_4D` gives $43.9\text{--}92.9\%$ (`Baseline`, $20.2\%$ bright-dominated) and $60.9\text{--}93.5\%$ (`AltE`, $7.8\%$ bright-dominated).
4. *Why `H1_Mslope_C3` and `H4_Mlim_C3` appear narrower:* Forcing $\gamma_z\equiv 0$ leaves UVLF faint-end steepening ($\alpha(z)$ from $-1.90$ at $z=5$ to $-2.14$ at $z=15$) as the only mechanism to raise $\dot{n}_{\rm ion}(z)$ at high $z$, artificially pushing $\eta_M>0$ (`H1_Mslope_C3`: $76.4\text{--}94.4\%$) or $M_{\rm lim}$ fainter (`H4_Mlim_C3`: $64.4\text{--}74.3\%$). Once $\gamma_z$ is freed, that constraint vanishes.
5. *Physical ceiling ($f_{\rm esc}\le 1$) and UVLF-family robustness (Module `7a+`, shear-QMC $N=131{,}072$):* Imposing a strict physical ceiling $\log_{10}(\xi_{\rm ion} f_{\rm esc})(M, z) \le 25.8$ on `GLIMPSE_G26` leaves the $z=7$ `H6_full5D` 16–84% shares virtually unchanged ($M_{\rm UV}>-18$: $28.5\text{--}89.7\%$ on `Baseline` [ESS=705, $36.2\%$ bright-dominated], $42.3\text{--}93.1\%$ on `AltE` [ESS=235, $21.3\%$ bright-dominated]; $[-18,-14]$: $25.8\text{--}69.3\%$ and $29.3\text{--}73.1\%$), and even an ultra-strict ceiling $\le 25.5$ gives $29.1\text{--}90.5\%$ (`Baseline`, $35.2\%$ bright-dominated) and $43.8\text{--}93.5\%$ (`AltE`, $20.2\%$ bright-dominated), confirming that the wide tails do not rely on $f_{\rm esc}>1$ excursions at $M_{\rm bright}$ or $M_{\rm lim}$. Switching the UVLF to `GLIMPSE_direct` (`Atek+26`+`Chemerynska+25`, $\chi^2_{\min}=4.80/4.83$) or `B21_D24` (`Bouwens+21`+`Donnan+24`, $\chi^2_{\min}=5.68/6.43$) makes the indeterminacy even stronger: `GLIMPSE_direct` yields $z=7$ $M_{\rm UV}>-18$ of $18.9\text{--}85.5\%$ (`Baseline`, median $50.3\%$, $49.7\%$ bright-dominated; $[-18,-14]$: $18.6\text{--}62.9\%$) and $22.0\text{--}89.6\%$ (`AltE`, median $59.1\%$, $41.0\%$ bright-dominated; $[-18,-14]$: $20.0\text{--}63.6\%$), while `B21_D24` gives $26.1\text{--}89.6\%$ (`Baseline`, $41.3\%$ bright-dominated) and $32.1\text{--}91.2\%$ (`AltE`, $35.8\%$ bright-dominated).

**Conditional shares for viable fixed-relation models:** Only *conditional* on fixing a specific $\langle\xi_{\rm ion} f_{\rm esc}\rangle(M_{\rm UV})$ prescription and $M_{\rm lim}$ do the luminosity shares narrow. Reproducing `Jecmen et al. (2026, arXiv:2601.19995, Sec. V.5 & Fig. 12)` over $[-22,-12]$ (`Jecmen26_SecV5_M22_M12`) at $z=7$ yields $59.8\%$ in $[-18,-14]$ and cumulative quartiles $(-18.23, -16.69, -15.14)$, matching their $\sim 60\%$ and $(-18.2, -16.6, -15.0)$. Table 6.3b lists conditional shares exclusively for **viable models that fit the data** (excluding rejected configurations such as `Model 10` / `S24b_Jecmen26_C12`, $\chi^2=2002.89$, and `H0_flat_C12`, $\chi^2=42.70$; note that `Model 22` has the same fractional shares as `S24b_Jecmen26_C12` because uniform $\sigma_\xi=0.35\,$dex cancels out of ratios, though `Model 22`'s $\chi^2=13.21$ fit depends on that assumed scatter):

**Table 6.3b — Conditional Luminosity Shares of Viable Fixed-Relation Models (Conditional on Assumed $\langle\xi_{\rm ion} f_{\rm esc}\rangle(M_{\rm UV})$ and $M_{\rm lim}$):**

| Viable Model (`Base` $\chi^2$) | $z$ | $[-24,-20]$ | $[-20,-18]$ | $[-18,-16]$ | $[-16,-14]$ | $[-14,-13]$ | $[-18,-14]$ | Faint ($>-18$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Flat G26` (`H0_flat_C3` $\chi^2_{\min}=13.26$ / `H2_zevol_C12` $6.11$)$^\ddagger$ | 5 | 0.242 | 0.268 | 0.223 | 0.186 | 0.081 | 0.409 | 0.490 |
| `Flat G26` (`H0_flat_C3` / `H2_zevol_C12`, $[-24,-13]$) | 7 | 0.082 | 0.235 | 0.269 | 0.275 | 0.139 | **0.544** | **0.683** |
| `Flat G26` (`H0_flat_C3` / `H2_zevol_C12`, $[-24,-13]$) | 10 | 0.071 | 0.215 | 0.262 | 0.293 | 0.159 | **0.555** | **0.714** |
| `Flat G26` (`H0_flat_C3` / `H2_zevol_C12`, $[-24,-13]$) | 14 | 0.061 | 0.190 | 0.251 | 0.313 | 0.185 | **0.564** | **0.749** |
| `Model 22` (`S24b`+assumed $\sigma_\xi=0.35$+`Jec26`, $C=3$, $\chi^2=13.21$) | 7 | 0.033 | 0.189 | 0.348 | 0.325 | 0.105 | **0.673** | **0.778** |
| `Model 22` ($[-24,-13]$) | 10 | 0.029 | 0.172 | 0.337 | 0.343 | 0.119 | **0.680** | **0.799** |
| `PathA_xi0corr_Pap25Tab3_C3` ($\chi^2=12.69$, $[-24,-13]$) | 7 | 0.025 | 0.155 | 0.373 | 0.343 | 0.104 | **0.716** | **0.819** |
| `PathA_xi0corr_Pap25Tab3_C3` ($[-24,-13]$) | 10 | 0.022 | 0.141 | 0.360 | 0.360 | 0.117 | **0.720** | **0.837** |
| `Jec26_V5_G26_T2e4_M12_P18` ($\chi^2=15.03$, $[-24,-12]$)$^\star$ | 7 | 0.041 | 0.210 | 0.339 | 0.278 | 0.081 | **0.617** | **0.749** |
| `Jecmen26_SecV5_M22_M12` ($\chi^2=18.45$, $[-22,-12]$)$^\star$ | 7 | 0.066 | 0.217 | 0.335 | 0.264 | 0.074 | **0.598** | **0.717** |
| *Contrast (rejected):* `Muñoz+24 crisis` ($\chi^2=96.55$) | 7 | 0.012 | 0.074 | 0.242 | 0.417 | 0.256 | 0.658 | 0.914 |

($^\ddagger$`H0_flat_C3` and `H2_zevol_C12` are independent of $M_{\rm UV}$ so they share identical luminosity-bin ratios; evaluated at posterior medians with RK4 they give $\chi^2=14.61$ and $7.24$, vs MAP $\chi^2_{\min}=13.26$ and $6.11$ [`AltE` $6.12$]. $^\star$Models extending to $M_{\rm lim}=-12$ place an additional $0.051$ [`Jec26_V5_G26`] or $0.045$ [`Jecmen26_SecV5_M22_M12`, first column $[-22,-20]$] in $[-13,-12]$; $z=7$ cumulative quartiles are $(-18.51, -16.63, -14.80)$ for `Flat G26`, $(-17.81, -16.37, -15.00)$ for `Model 22`, $(-17.56, -16.26, -14.98)$ for `PathA_xi0corr_Pap25Tab3_C3`, $(-18.01, -16.52, -14.99)$ for `Jec26_V5_G26_T2e4_M12_P18`, and $(-18.23, -16.69, -15.14)$ for `Jecmen26_SecV5_M22_M12`.)

Cumulative photon budget (`H2_zevol_C12_G26`, $z=5.5\text{--}15$): $N_{\rm emit} = 4.74$ photons/H (shells: $3.08$ in $4<z<6$, $2.11$ in $6<z<8$, $1.04$ in $8<z<10$, $0.51$ in $10<z<12$, $0.31$ in $12<z<15$, $0.11$ in $15<z<20$; H+HeI $\Delta\tau_e$ shells: $0.0159, 0.0105, 0.0054, 0.0027, 0.0017, 0.0006$; for low-$C$ `H0_flat_C3_G26`, $N_{\rm emit}=1.67$ photons/H and H+HeI $\Delta\tau_e$ shells are $0.0159, 0.0072, 0.0020, 0.0006, 0.0002, 0.00004$).

---

## 7. Analytic Limiting Cases & Convergence Tables (Module 8)

### 7.1 Limiting Cases & Cross-Solver Checks

| Test | Error Metric | Value |
|---|---|---:|
| $C=0$, constant $\dot{n}_{\rm ion}$ vs exact $Q(t)$ | $\max|Q - Q_{\rm exact}|$ | $2.54\times10^{-14}$ |
| Einstein–de Sitter ($\Omega_m=1$), RK4 vs `solve_ivp(RK45, rtol=1e-10)` | $\max|Q_{\rm RK4} - Q_{\rm RK45}|$ | $4.60\times10^{-12}$ |
| Vectorized exponential integrator vs RK4 (`GLIMPSE+Jecmen26, C=6.2`) | $\max|\Delta Q|$ / $|\Delta\tau_e|$ | $2.08\times10^{-5}$ / $3.29\times10^{-7}$ |
| Recombination equilibrium ($C=500$, $t_{\rm rec}\ll H^{-1}$) at $z=4$ | $|Q - Q_{\rm eq}|/Q_{\rm eq}$ | $1.23\times10^{-2}$ |
| Step reionization ($z_{\rm step}=7.5$) $\tau_e$ vs exact flat-$\Lambda$CDM integral | $|\tau_{\rm num} - \tau_{\rm exact}|$ | $1.02\times10^{-5}$ |
| `Gnedin+23` uniform limit ($\psi=0, \Delta_{\rm var}=0$) | $|\Delta\tau_e|$ | $0.0$ |
| `FastBasis` vs exact Simpson ($dM=0.01$) 6-bin shares (20 random 5D draws) | $\max|\Delta f_{\rm bin}|$ | $5.91\times10^{-5}$ |
| Nuisance checks: HeII `tanh_3.5` vs `step_4.0` / $z_{\rm start}=25$ / $x_e^{\rm rec}=2\times10^{-4}$ | $\Delta\tau_e$ | $+2.7\times10^{-4}$ / $+5.9\times10^{-7}$ / $+6.2\times10^{-6}$ |

### 7.2 Convergence Tables (Relied-Upon Setting in **Bold** + Step(s) Beyond)

**ODE redshift step $\Delta z$** (`GLIMPSE+S24b+Jecmen26, C=12`):

| $\Delta z$ | $\tau_e$ | $\tau_e - \tau_{0.005}$ | $z_{50}$ |
|---:|---:|---:|---:|
| 0.2 | 0.03570016 | $+1.43\times10^{-5}$ | 5.2409 |
| 0.1 | 0.03568942 | $+3.54\times10^{-6}$ | 5.2400 |
| 0.05 | 0.03568675 | $+8.76\times10^{-7}$ | 5.2396 |
| **0.02** | **0.03568601** | **$+1.33\times10^{-7}$** | **5.2395** |
| 0.01 | 0.03568591 | $+2.65\times10^{-8}$ | 5.2395 |
| 0.005 | 0.03568588 | 0 | 5.2395 |

**Magnitude quadrature $\Delta M_{\rm UV}$ & bright cutoff $M_{\rm bright}$** (at $z=7$):

| $\Delta M_{\rm UV}$ | rel. err vs $0.0125$ | $M_{\rm bright}$ | rel. err vs $-28$ |
|---:|---:|---:|---:|
| 0.5 | $+1.65\times10^{-3}$ | $-22.0$ | $-8.02\times10^{-4}$ |
| 0.2 | $-1.27\times10^{-4}$ | $-23.0$ | $-9.33\times10^{-5}$ |
| 0.1 | $+6.82\times10^{-5}$ | **$-24.0$** | **$-1.06\times10^{-5}$** |
| **0.05** | **$+1.72\times10^{-6}$** | $-26.0$ | $-1.33\times10^{-7}$ |
| 0.025 | $-4.77\times10^{-7}$ | $-28.0$ | 0 |
| 0.0125 | 0 | — | — |

**$\beta$-scatter quadrature $N_{\rm GH}$ vs exact closed-form integral (`n_gh=0`)** ($\mu=-2.543$ capped, $\mu=-2.147$ uncapped):
- `n_gh=5`: rel. err capped $-3.40\times10^{-2}$, uncapped $+4.70\times10^{-3}$
- `n_gh=21`: $-6.36\times10^{-3}$, $-4.41\times10^{-4}$
- `n_gh=41`: $+7.55\times10^{-3}$, $+2.21\times10^{-4}$ (slow algebraic convergence caused by the derivative kink at $\beta=-2.7$!)
- `n_gh=101`: $-2.18\times10^{-3}$, $-9.02\times10^{-5}$
- **`n_gh=0` (exact closed form used in production): `0.00e+00`**

**Bayesian QMC convergence for `H6_full5D` (`Baseline_PR4_Cain25a` & `AltE` $z=7$ luminosity shares)**:

| $N_{\rm QMC}$ | `Base` $\ln Z$ ($\pm$MCSE) | ESS (`Base` / `AltE`) | $\gamma_{z,50}$ | `Base` $z=7$ $M>-18$ (16–50–84%) | `Base` $[-18,-14]$ | `AltE` $z=7$ $M>-18$ | `AltE` $[-18,-14]$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4,096 | $14.2862\pm 0.2828$ | 12 / 4 | 2.493 | $35.4\text{--}67.7\text{--}90.5\%$ | $29.7\text{--}60.0\text{--}67.7\%$ | $67.7\text{--}77.6\text{--}90.5\%$ | $43.7\text{--}60.0\text{--}67.7\%$ |
| 16,384 | $14.3355\pm 0.1317$ | 57 / 21 | 2.351 | $27.5\text{--}67.5\text{--}90.5\%$ | $27.3\text{--}49.9\text{--}67.3\%$ | $57.0\text{--}71.9\text{--}90.5\%$ | $38.2\text{--}55.5\text{--}67.7\%$ |
| 65,536 | $14.3830\pm 0.0729$ | 187 / 56 | 2.329 | $30.6\text{--}64.4\text{--}91.6\%$ | $26.4\text{--}44.1\text{--}67.8\%$ | $41.8\text{--}73.9\text{--}94.1\%$ | $27.5\text{--}45.9\text{--}67.8\%$ |
| **131,072** | **$14.3397\pm 0.0503$** | **394 / 122** | **2.406** | **$28.3\text{--}62.5\text{--}90.5\%$** | **$26.4\text{--}45.3\text{--}67.5\%$** | **$39.6\text{--}74.5\text{--}94.1\%$** | **$29.8\text{--}48.2\text{--}68.6\%$** |
| 262,144 | $14.3351\pm 0.0351$ | 809 / 260 | 2.384 | $28.3\text{--}63.0\text{--}90.3\%$ | $26.1\text{--}44.5\text{--}67.5\%$ | $41.7\text{--}75.6\text{--}94.1\%$ | $30.5\text{--}46.4\text{--}69.8\%$ |
| Shear-QMC 262k | $14.3832$ (`AltE` $14.1117$) | 1,446 / 487 | — | $29.2\text{--}63.6\text{--}89.9\%$ | $26.3\text{--}44.9\text{--}69.3\%$ | $41.6\text{--}74.7\text{--}92.8\%$ | $30.2\text{--}47.4\text{--}71.9\%$ |

---

## 8. Scope, Closest Prior Result, Weakest Step, and What Remains Open

- **Closest prior results:**
  - `Muñoz et al. (2024, arXiv:2404.07250)` posed the photon budget crisis.
  - **`Jecmen et al. (2026, arXiv:2601.19995, Sec. V.5)`** already reported that combining $C=3$ (in `Muñoz+24`'s $T=2\times 10^4\,$K model), mass-complete `Simmonds+24b` $\xi_{\rm ion}$ ($z\sim 6.5$ relation, $\log\xi_{\rm ion}\simeq 25.4$), the GLIMPSE UVLF (`Chemerynska+25`, $M_{\rm lim}=-12$), and their GLIMPSE SDPL (or 14%) $f_{\rm esc}(M_{\rm UV})$ fit resolves the `Muñoz+24` tension ($z_{50}\sim 6.7$), with $M_{\rm UV}\in[-18,-14]$ galaxies as the main drivers ($\sim 60\%$ of ionizing photons, cumulative quartiles $-18.2, -16.6, -15.0$). Our **Path A** is a **direct reproduction and stress-test** of `Jecmen+26` Sec. V.5, while our full Bayesian inference (`H6_full5D`, `H3_Mz_C6.2`) shows that their faint-galaxy dominance result is conditional on their assumed luminosity relation rather than uniquely fixed by global reionization data.
  - `Davies et al. (2024, arXiv:2406.18186)` derived $C\approx 12$ ($10^4\,$K Case B, $\alpha_\lambda=1$); `Asthana et al. (2024, arXiv:2412.01906)` obtained $C_R\approx 3\text{--}6$ (Case A, $\alpha_\lambda=3$).
  - `Qin et al. (2025, arXiv:2412.00799)` performed implicit-likelihood inference on XQR-30+, pre-JWST UVLFs, and $\tau_e$ with a phenomenological halo-mass $f_{\rm esc}$ ($z_{\rm end}=5.44\pm0.02$, $z_{\rm mid}=7.7\pm0.1$).
  - `Cain et al. (2025a, arXiv:2503.08778)` and `Bosman & Davies (2024, arXiv:2409.08315)` constrained $\dot{n}_{\rm ion}$ and $\langle f_{\rm esc}\xi_{\rm ion}\rangle$ at $z\le 6$.
  - `Giovinazzo et al. (2026, arXiv:2607.22834)` built an empirical escaping-emissivity function at $z=5\text{--}10$ with fixed $C=3$ and constant $\langle\xi_{\rm ion} f_{\rm esc}\rangle$.
  - **What this analysis adds beyond `Jecmen+26` Sec. V.5 and prior work:** (1) Testing `Jecmen+26`'s $C=3$ solution quantitatively against 15 PR4+$x_{\rm HI}$+$\dot{n}_{\rm ion}$ constraints (`Baseline`), showing how its concordance depends on IGM temperature ($2\times 10^4\,$K vs $10^4\,$K), the `Simmonds+24b` $\xi_{\rm ion}$ prescription (Table 4 $z\sim 6.5$ vs Eq. 4) or an assumed lognormal scatter $\sigma_\xi\simeq 0.30\text{--}0.35\,$dex (without which Model 09 rises from $\chi^2=13.21$ to $153.55$), and proving that `Jecmen+26`'s setup breaks down under high clumping ($\chi^2=193.31$ at $C=6.2$; $\chi^2=1156.31$ at $C=12, 10^4\,$K; $\chi^2=2002.89$ for Model 10); (2) establishing the high-clumping **Path B** QMC Bayesian reconciliation (`H2_zevol_C12`, `H3_Mz_C6.2`, `H6_full5D`) across 7 likelihood suites (`Baseline` + `AltA`–`AltF`), showing that `Davies+24` $C\approx 12$ requires rising $\langle\xi_{\rm ion} f_{\rm esc}\rangle(z)$ ($\gamma_z \approx 2.4\text{--}3.3$, $\ln B=+4.80$ in `AltE`); (3) unifying 29 opened 2021–2026 primary sources into exact $2^4$/$2^5$ Shapley attribution and 8-parameter Saltelli Sobol' global variance decomposition; (4) propagating full QMC posterior uncertainties into luminosity attribution—demonstrating that global reionization data do **not** determine which galaxy population dominates ($M_{\rm UV}>-18$ spans $28.3\text{--}90.5\%$ on `Baseline` and $39.6\text{--}94.1\%$ on `AltE` at $z=7$ in `H6_full5D`), while reporting conditional shares across viable fixed-relation GLIMPSE models over $z=5\text{--}14$ plus cumulative photon and $\Delta\tau_e$ redshift shells; and (5) auditing `Muñoz+24`'s $\beta$-cap/scatter ordering ($0.0804$ vs $0.0923\text{--}0.0965$), `Giovinazzo+26` Table 1 vs Table 2 ($\log_{10}\langle\xi f\rangle=24.666\pm0.013$, $+0.216\,$dex covariance+Jensen, $+0.386\,$dex above BD24) and its exponential Pareto discrepancy, `Davies+24` vs `Asthana+24` Case A/B vs $\alpha_\lambda$ separation, and the instantaneous-derivative `Gnedin+23` causal mini-halo sink.
- **Weakest step:** The global one-zone Madau+99 ODE treats the IGM as two-phase with a redshift-constant (or externally fixed) $C_{\rm eff}$, omitting patchy source–sink spatial offsets (`Davies+21`/`Davies+24` estimate $\sim 2\times$ extra photons/baryon near overlap), inhomogeneous self-shielding evolution, and possible AGN/SMBH ionizing contributions at $z\lesssim 6$. In Path A at $T=10^4\,$K (`Model 22`), the $\chi^2=13.21$ fit relies on our assumed $\sigma_\xi=0.35\,$dex lognormal scatter (not reported in `Simmonds+24b`, and assuming lognormal symmetry and zero negative $\xi_{\rm ion}$–$f_{\rm esc}$ correlation). Also, our split-normal likelihood assumes independent errors across redshift bins (ignoring covariance in `Gaikwad+23` / `Umeda+25` / `Davies+24` thermal systematics), and `AltE` uses a single $C_{\rm obs}$ summary prior at $z\sim 5\text{--}6$ rather than forward-modeling $\Gamma_{\rm HI}(z)$ and $\lambda_{\rm mfp}(z)$ jointly with inhomogeneous radiative transfer.
- **Still open:** (1) Determining which galaxy populations dominate reionization—because global reionization constraints leave `H6_full5D`'s $M_{\rm UV}>-18$ share wide ($28.3\text{--}90.5\%$ on `Baseline`, $39.6\text{--}94.1\%$ on `AltE` at $z=7$, with $26\text{--}39\%$ bright-dominated posterior mass), direct spectroscopic measurements of $f_{\rm esc}$ and $\xi_{\rm ion}$ (and their covariance, scatter, and burstiness/quenching degeneracy — see PC-010936) below $M_{\rm UV}=-18$ at $z>6$ are required to break the degeneracies among $\eta_M$, $\gamma_z$, and $M_{\rm lim}$; (2) pinning down the frequency slope $\alpha_\lambda$ of the IGM mean free path at $z=5\text{--}6$ (resolving `Davies+24` $\alpha_\lambda=1$ vs `Asthana+24` $\alpha_\lambda=3$) and how $C(z)$ evolves into the bulk of reionization ($z>7$); (3) verifying the faint-end UVLF beyond $M_{\rm UV}\approx -13$ across multiple independent lensing clusters (cosmic variance); (4) quantifying any unobscured AGN/LRD contribution at $z=5\text{--}8$; (5) full inhomogeneous radiative-transfer Bayesian inference simultaneously fitting XQR-30+ $\tau_{\rm eff}$ CDFs, patchy kSZ, and 21-cm limits with 2025–2026 JWST priors.

---

## 9. References (All Opened & Verified) & Search Log

All cited papers were opened directly (arXiv HTML or PDF):
1. Muñoz et al. (2024), MNRAS Letters 535, L37 — [arXiv:2404.07250](https://arxiv.org/abs/2404.07250) (Abstract, Secs. 1–5, Table 1, fn. 2, Eqs. 1–8, App. A–B)
2. Gnedin (2023/2024), ApJ 963, 150 — [arXiv:2312.00891](https://arxiv.org/abs/2312.00891) (Abstract, Secs. I–III, Eqs. 1–4)
3. Giovinazzo et al. (2025/2026), A&A 707, A352 — [arXiv:2507.01096](https://arxiv.org/abs/2507.01096) (Abstract, Secs. 1–8, Table 3)
4. Giovinazzo et al. (2026) — [arXiv:2607.22834](https://arxiv.org/abs/2607.22834) (Abstract, Secs. 1–7, App. A Table 1, App. B Table 2)
5. Davies, Bosman & Furlanetto (2024) — [arXiv:2406.18186](https://arxiv.org/abs/2406.18186) (Abstract, Secs. I–V, Eqs. 15–17, App. A)
6. Asthana et al. (2024) — [arXiv:2412.01906](https://arxiv.org/abs/2412.01906) (Abstract, Secs. 1–4, Sec. 3.4 fn. 2)
7. Bosman & Davies (2024), A&A 690, A391 — [arXiv:2409.08315](https://arxiv.org/abs/2409.08315) (Abstract, Secs. 1–4)
8. Cain, D'Aloisio & Muñoz (2025a), PASA 42, e107 — [arXiv:2503.08778](https://arxiv.org/abs/2503.08778) (PDF: Abstract, Sec. 1, Table 1, Secs. 4–5, Eqs. 27–28)
9. Simmonds et al. (2024b), MNRAS 535, 2998 — [arXiv:2409.01286](https://arxiv.org/abs/2409.01286) (Abstract, Sec. 5.3 Eq. 4, Sec. 5.4, Sec. 6.1 [assuming negligible scatter], Sec. 8, App. D Table 4; note apparent intercept typo in 2D fit Eq. 6 `25.984` vs Table 4 consistency `~24.98`)
10. Papovich et al. (2025) — [arXiv:2505.08870](https://arxiv.org/abs/2505.08870) (Abstract, Sec. IV.1, Tables 2, 3, 4, 5, 6)
11. Austin et al. (2025) — [arXiv:2512.10839](https://arxiv.org/abs/2512.10839) (Abstract, $\xi_{\rm ion}$ & $\beta$ fits, Table 2 $C_{\rm HII,rec}$)
12. Pahl et al. (2026), ApJ 996, 37 — [arXiv:2510.12177](https://arxiv.org/abs/2510.12177) (Abstract, Sec. VI.1, $z$-evolution fit, Calzetti vs SMC bracket & 16th–84th spread)
13. Jecmen et al. (2026), ApJ 1001, 234 — [arXiv:2601.19995](https://arxiv.org/abs/2601.19995) (Abstract, Sec. IV.2 Eq. 2, Sec. V.3 SDPL & Table 4, Sec. V.5 & Figs. 11–12, Sec. VI)
14. Atek et al. (2026) — [arXiv:2604.23823](https://arxiv.org/abs/2604.23823) (Abstract, Sec. 5 Schechter & turnover params)
15. Chemerynska et al. (2025/2026), MNRAS 546, staf2267 — [arXiv:2509.24881](https://arxiv.org/abs/2509.24881) (Abstract, Table 2)
16. Donnan et al. (2024), MNRAS 533, 3222 — [arXiv:2403.03171](https://arxiv.org/abs/2403.03171) (Abstract, Table 3)
17. Bouwens et al. (2021), AJ 162, 47 — [arXiv:2102.07775](https://arxiv.org/abs/2102.07775) (Table 5, Sec. 4.1 evolving Schechter eqs.)
18. Finkelstein & Bagley (2022), ApJ 938, 25 — [arXiv:2207.02233](https://arxiv.org/abs/2207.02233) (Eq. 1, Table 4 incl. $M_{t,{\rm gal}}, \delta_{\rm gal}$)
19. Zhao & Furlanetto (2024) — [arXiv:2401.07893](https://arxiv.org/abs/2401.07893) (Table 2 $\beta_{\rm UV}(M_{\rm UV}, z)$)
20. Ilić, Tristram et al. (2025) — [arXiv:2504.13254](https://arxiv.org/abs/2504.13254) (Abstract, Sec. 2, Eq. 6, Table 2)
21. Umeda et al. (2025) — [arXiv:2504.04683](https://arxiv.org/abs/2504.04683) (Abstract, Table 3)
22. Mason et al. (2025) — [arXiv:2501.11702](https://arxiv.org/abs/2501.11702) (Abstract, Sec. 6 item 3)
23. Ďurovčíková et al. (2024) — [arXiv:2401.10328](https://arxiv.org/abs/2401.10328) (Sec. VI ATON $x_{\rm HI}$)
24. Gaikwad et al. (2023), MNRAS 525, 4093 — [arXiv:2304.02038](https://arxiv.org/abs/2304.02038) (Table 3)
25. Zhu et al. (2023), ApJ 955, 115 — [arXiv:2308.04614](https://arxiv.org/abs/2308.04614) (Table 2)
26. Davies et al. (2024), ApJ 965, 134 — [arXiv:2312.08464](https://arxiv.org/abs/2312.08464) (Table 1)
27. Qin et al. (2025), PASA 42, e049 — [arXiv:2412.00799](https://arxiv.org/abs/2412.00799) (PDF: Abstract, Table 2)
28. Kundu, Lidz & Sun (2026) — [arXiv:2609.40363](https://arxiv.org/abs/2609.40363) (Abstract, Sec. 3)
29. Pahl et al. (2025), ApJ 981, 134 — [arXiv:2407.03399](https://arxiv.org/abs/2407.03399) (Abstract, Sec. IV, Conclusions: $z>4.6$ $\log_{10}\xi_{\rm ion,0} = 25.38^{+0.38}_{-0.38}$ / $25.38^{+0.35}_{-0.38}$ 16th–84th percentiles)
30. Note: `2409.02989` (Cain+24) and `2511.19600` (Bera+25) were also fetched and abstracts verified to confirm no paper already solved `PC-000853`.

**Web & API search queries logged (2026-12-25):**
- `"reionization" "photon budget" JWST 2025 OR 2026 arxiv Munoz OR Davies OR Cain OR Madau OR Giovinazzo`
- `"xi_ion" "f_esc" reionization history "tau_e" OR "optical depth" JWST 2025 2026 arxiv`
- `"recombination" "clumping factor" OR "mini-halo" OR "mean free path" hydrogen reionization 2025 2026 arxiv`
- `"Davies" "recombinations" "photon budget crisis" OR "clumping factor" 2024 2025 2026 arxiv`
- `"Cain" "Chardin" OR "D'Aloisio" "reionization" JWST "photon budget" 2024 2025 2026 arxiv`
- `"Simmonds" "xi_ion" OR "JADES" "ionizing photon production" 2024 2025 2026 arxiv`
- `"Tristram" OR "SRoll2" OR "Planck PR4" "tau" reionization optical depth 2024 2025 2026 arxiv`
- `"mean free path" "Gamma_HI" OR "photoionization rate" "Bosman" OR "Gaikwad" OR "Zhu" OR "Davies" z=5 6 arxiv`
- `"Madau" "reionization" "photon budget" OR "escape fraction" 2024 2025 2026 arxiv`
- `"neutral fraction" "x_HI" reionization compilation JWST "damping wing" 2025 2026 arxiv`
- `"photon budget" "reionization" "Bayesian" OR "sensitivity" OR "variance" "xi_ion" "f_esc" 2025 2026 arxiv`
- `"Donnan" OR "Bouwens" OR "Harikane" OR "Finkelstein" "UV luminosity function" z=10 12 14 JWST 2024 2025 2026 arxiv`
- `"Cain" "D'Aloisio" "Muñoz" 2025 PASA OR "e107" reionization arxiv`
- `"Bosman" "Davies" "2024" "A&A" "690" OR "Qin" "2025" "PASA" "e049" reionization arxiv`
- `"Jecmen" "Chisholm" "Atek" 2026 OR "Pahl" "Shapley" "xi_ion" 2025 2026 arxiv`
- `"Atek" "Chemerynska" "GLIMPSE" "UV luminosity function" 2025 2026 arxiv`
- `"Davies" "Bosman" "Gaikwad" "2024" "ApJ" "965" "134" arxiv`
- `"Pahl" "Shapley" "Reddy" "2026" "ApJ" "996" OR "2025" "981" "xi_ion" arxiv`
- `"Jin" "Yang" "Fan" "dark pixel" "2023" "ApJ" "942" "59" arxiv`
- `"Qin" "Mesinger" "Prelogovic" "XQR-30" "2025" "PASA" "e049" arxiv`
- `"photon budget" "reionization" "2608" OR "2609" OR "2610" OR "2611" OR "2612" arxiv 2026` (no summary returned)
- arXiv API: `search_query=all:reionization+AND+all:photon+AND+all:budget` (empty response)

**Revision verification queries logged (2026-12-27):**
- `"2601.19995" "V.5" "Jecmen" "GLIMPSE" "Simmonds" "Munoz" arxiv`
- `"2409.01286" "Simmonds" "scatter" "xi_ion" arxiv`
- `"2407.03399" "Pahl" "xi_ion" "scatter" "2505.08870" "Papovich" arxiv`
