# PC-013830: Joint Fine-Aerosol and Coarse Sea-Spray Parameterization of Liquid-Water Adjustments in Marine Stratocumulus

## Summary (**Verdict: `partial`**)

We construct a compact, climate-model-usable joint fine-aerosol (FA, dry radius $r < 1\,\mu\mathrm{m}$) and coarse sea-spray aerosol (CSA, dry radius $r \ge 1\,\mu\mathrm{m}$, acting as giant cloud condensation nuclei, GCCN) parameterization for stratocumulus liquid water path (LWP, denoted $L$), called **JM-LWP** (`model_theory.py`), and test its causal predictions against an independent process-level 1D coupled mixed-layer boundary-layer model with explicit discrete-sectional $\kappa$-Köhler bimodal activation and mass-and-number-conserving Kovetz–Olund (1969) spectral-bin stochastic collection (`process_model.py`). We classify this as **`partial`** rather than a complete resolution because (i) full 3D LES with tabulated Hall (1980)/DNS collision efficiencies, breakup, and scavenging is not run, (ii) JM-LWP overshoots Liu et al. (2025) dry-regime magnitudes (`FA -72.8%` vs `~-15%`, low-FA `RH*_CSA = 11.3–13.9%` at $z_{b0}=440\,\mathrm{m}$ vs `40–60%`), its Eq. (5) base-state clip `[-1.25, +0.90]` is active in both dry ($\mathrm{RH}_+ \le 10\%$) and humid ($\mathrm{RH}_+ \ge 50\%$) regimes (with the dry low-FA CSA sign depending on the lower clip bound), (iii) the dry opposite-sign response in the 1D spectral-bin model is conditional on sufficiently strong cloud-top evaporative entrainment enhancement ($a_2 \ge 23$ in our $\phi_{\mathrm{sed}} E_{\mathrm{tot}}$ closure; at $a_2 = 16$, both modes lower LWP at the low background and both raise it at the high background), and (iv) the 1D multi-layer column (`N_z = 8–12`) shifts the `RH+ = 0.50` cross-mode term slightly negative (`-0.059 / -0.092`).

JM-LWP directly generalizes the single-mode, fixed-meteorology heuristic equation of Hoffmann, Glassmeier, & Feingold (2024, *Atmos. Chem. Phys.* 24:13403–13412; hereafter HGF24) without regression fitting to the observational targets of Liu et al. (2025, *npj Clim. Atmos. Sci.* 8:299) or Liu et al. (2026, *J. Geophys. Res. Atmos.*). Every term derives from standard conservation laws and warm-cloud microphysics: Lilly (1968) mixed-layer thermodynamic budgets, Nicholls & Turton (1986) cloud-top evaporative buoyancy enhancement, Bretherton, Blossey, & Uchida (2007) cloud-top droplet sedimentation–entrainment efficiency, bimodal activation with vapor competition, HGF24 fine-mode autoconversion, and Bowen (1950) continuous-collection GCCN precipitation with a droplet-radius-dependent hydrodynamic collision efficiency.

### Principal Results

1. **Exact reduction (Theorem 1):** Setting $N_c = 0$, disabling the smooth autoconversion onset factor ($n_{\mathrm{aut}} = 0$), holding $(L_{\infty,h}, \tau_{\mathrm{eff}}) = (L_0(N/N_0)^{m_{\infty,h}}, 32400\,\mathrm{s})$ (via $\eta_{\mathrm{ent}} = 0, a_2 = 0$), and **either** switching off activation sublinearity ($N_{\mathrm{sat}} \to \infty$ so $N_{d,f} = N_f$) **or** identifying HGF24's droplet number $N$ with the activated concentration $N_{d,f}$ from Eq. (3) in both $L_{\infty,h}$ and $P_f$, recovers HGF24 Eqs. (3)–(9) identically. Solving JM-LWP Eq. (1) directly via `jm_lwp_terms` (`jm_lwp_hgf24_limit`, with no bypass to `hgf24_exact`) matches HGF24 across $N_f \in [5, 3000]\,\mathrm{cm}^{-3}$ to machine precision ($\max|L_{\mathrm{JM}} - L_{\mathrm{HGF}}| \le 2.84 \times 10^{-14}\,\mathrm{g\,m}^{-2}$, $\max|P_{f,\mathrm{JM}} - P_{f,\mathrm{HGF}}| \le 1.36 \times 10^{-20}\,\mathrm{kg\,m}^{-2}\,\mathrm{s}^{-1}$, tendency residual $\le 1.02 \times 10^{-20}\,\mathrm{kg\,m}^{-2}\,\mathrm{s}^{-1}$ in both modes), with direct finite-difference asymptotic slopes $m(0.1) = 0.238357 \to 0.24$ and $m(10^5) = -0.639893 \to -0.64$.
2. **Exact joint elasticities & sign-reversal threshold (Theorem 2):** Implicit differentiation of the steady state gives closed-form elasticities $(m_f, m_c) = (\partial \ln L / \partial \ln N_f, \partial \ln L / \partial \ln N_c)$ matching direct finite differences to 4+ decimal places across $\mathrm{RH}_+ \in [0.10, 0.90]$, and yields distinct sign-reversal precipitation-to-thermodynamic ratios $r_P^*(\mathrm{FA}), r_P^*(\mathrm{CSA})$ and humidity thresholds $\mathrm{RH}_f^*(h_c), \mathrm{RH}_c^*(h_c)$.
3. **Schwarz symmetry & supermodularity criterion (Theorem 3):** Both observational cross-mode findings in Liu et al. (2025)—"high CSA strengthens the positive LWP sensitivity to FA" ($\partial m_f / \partial \ln N_c > 0$) and "high FA weakens the LWP loss caused by CSA" ($\partial m_c / \partial \ln N_f > 0$)—are mathematically the **same sign condition**, $\partial^2 \ln L / (\partial \ln N_f \, \partial \ln N_c) > 0$ (verified numerically: $\partial m_f / \partial \ln N_c = \partial m_c / \partial \ln N_f = +0.045547$ at $\mathrm{RH}_+ = 0.60$, difference $2.92 \times 10^{-9}$). Crucially, in the precipitating regime this sign is **not automatic**:
   - Uncoupled additive GCCN rain ($E_{\mathrm{col}} = \text{const} = 0.70$ in JM-LWP) yields the **opposite (submodular) sign** ($\Delta^2 \ln L = -0.126$ at $\mathrm{RH}_+ = 0.50$, $-0.187$ at $\mathrm{RH}_+ = 0.90$).
   - Droplet-radius-dependent collision efficiency $E_{\mathrm{col}}(r_{e,f})$ flips JM-LWP to **supermodular** ($+0.230$ at $\mathrm{RH}_+ = 0.50$, $+0.186$ at $\mathrm{RH}_+ = 0.90$).
   - Independently, in the coupled spectral-bin SCE model at $\mathrm{RH}_+ = 0.50$ ($\Delta t_{\mathrm{SCE}} = 2.5\text{ s}$), replacing the Long (1974) polynomial kernel (which omits small-drop deflection cutoff for $m_c \gg m_d$) with a Hall-like hydrodynamic kernel $E(R, r)$ flips $\Delta^2 \ln L$ from **$-0.052$** to **$+0.238$** (at $\Delta t_{\mathrm{SCE}} = 5.0\text{ s}$: $+0.035$ to $+0.255$).
   - Even with the Hall-like kernel, both models predict that $\Delta^2 \ln L$ can turn **negative** in clean, very thick humid clouds ($L \gtrsim 180\text{ g m}^{-2}$, $N_f = 180\text{ cm}^{-3}$, where fine-mode self-collection already saturates rainout: $-0.188$ at $\mathrm{RH}_+ = 0.90$), while staying positive in more polluted humid clouds ($N_f = 350 \to 1000\text{ cm}^{-3}$: $+0.117$ at $\mathrm{RH}_+ = 0.90$, $+0.201$ at $\mathrm{RH}_+ = 0.80$).
4. **Causal verification at fixed meteorology & $a_2$ qualification (Tier 2):** Holding initial boundary-layer depth $h_0 = 800\text{ m}$, cloud thickness $h_{c0} = 360\text{ m}$, SST, wind speed, divergence, and inversion temperature jump strictly fixed inside each $\mathrm{RH}_+$ slice, perturbing only $(N_f, N_c)$ reproduces the $\mathrm{RH}_+$-controlled sign reversal and opposite FA vs CSA responses in humid conditions robustly, and in dry conditions **conditional on cloud-top evaporative entrainment enhancement $a_2 \ge 23$** in our $\phi_{\mathrm{sed}} E_{\mathrm{tot}}$ closure (default $a_2 = 32$, corresponding to an effective unsedimented Nicholls–Turton coefficient $a_{2,\mathrm{NT86}} = 15.1$ at $\mathrm{RH}_+ = 10\%$ and $8.1$ at $50\%$):
   - Dry ($\mathrm{RH}_+ = 0.10$, default $a_2 = 32$): FA ($180 \to 600\text{ cm}^{-3}$) lowers LWP by $-27.0\%$ (low CSA) / $-7.8\%$ (high CSA); CSA ($0.005 \to 0.50\text{ cm}^{-3}$) raises LWP by $+27.7\%$ (low FA) / $+61.2\%$ (high FA); $\Delta^2 \ln L = +0.233$.
   - Dry $a_2$ sensitivity ($\mathrm{RH}_+ = 0.10$, $a_2 = 16$): FA changes are $-23.9\%$ (low CSA) and $+10.4\%$ (high CSA), while CSA changes are $-14.4\%$ (low FA) and $+24.2\%$ (high FA) ($\Delta^2\ln L = +0.373$), so **both modes lower LWP at the low background and both raise it at the high background**; strict opposite signs across both backgrounds require $a_2 \ge 23$ ($a_2 = 23$: FA $-24.9\%/-1.1\%$, CSA $+6.1\%/+39.6\%$).
   - Transitional ($\mathrm{RH}_+ = 0.50$, $a_2 = 32$): FA raises LWP by $+19.7\%$ / $+54.5\%$; CSA lowers LWP by $-35.7\%$ / $-17.0\%$; $\Delta^2 \ln L = +0.255$.
   - Humid ($\mathrm{RH}_+ = 0.90$, $a_2 = 32$): FA raises LWP by $+114.9\%$ / $+78.1\%$ (nearly invariant across $a_2 \in [0, 40]$); CSA lowers LWP by $-31.8\%$ / $-43.5\%$.
   - Ablating cloud-top sedimentation–entrainment ($a_2 = 0$) **completely destroys the dry sign reversal** ($\mathrm{RH}_+ = 0.10$: FA flips $-27.0\% \to +51.9\%$, CSA flips $+27.7\% \to -40.7\%$).
5. **Scope & honesty note:** Full 3D large-eddy simulation (LES) with spectral-bin microphysics across a 4D $(N_f, N_c, \mathrm{RH}_+, h_c)$ grid is not run here. Our causal test is a 1D coupled mixed-layer + exact $\kappa$-Köhler + spectral-bin SCE model (plus a 1D multi-layer column check with $N_z = 4, 8, 12$). It confirms the *mechanism* at fixed meteorology within well-mixed, non-decoupled 1D assumptions, subject to the active Eq. (5) clip in JM-LWP and the $a_2$ threshold in the dry regime, not full 3D turbulent entrainment or mesoscale open-cell transitions.

---

## 1. Sources Opened and Literature Status (up to December 2026)

| Source | Access | Role & Key Content |
|---|---|---|
| Hoffmann, Glassmeier, & Feingold (2024), *Atmos. Chem. Phys.* 24:13403–13412, [doi:10.5194/acp-24-13403-2024](https://doi.org/10.5194/acp-24-13403-2024) + Supplement | **Full PDF read** (10 pp + 5 pp supp) | Closest prior analytical/heuristic parameterization. Single droplet number $N$, fixed $m_{\infty,h} = -0.64$, fixed $L_0 = 90\text{ g m}^{-2}$, $\tau_t = 9\text{ h}$, $c_1 = 7600\text{ m}^{-2}\text{ kg}^{-1/2}\text{ s}^{-1}$. No CSA/GCCN mode, no $\mathrm{RH}_+$ or $h_c$ dependence, no cross-mode term. |
| Liu et al. (2025), *npj Clim. Atmos. Sci.* 8:299, [doi:10.1038/s41612-025-01193-8](https://doi.org/10.1038/s41612-025-01193-8) | **Crossref abstract + OpenAlex metadata** (`nature.com` returned HTTP 503; full text NOT opened) | SE Atlantic ($10^\circ\text{W}$–$10^\circ\text{E}$, $10^\circ\text{S}$–$30^\circ\text{S}$, 2004–2013) MSG + MERRA-2 + NCEP FNL observations. Targets listed in Section 5. Code is available upon request only; no open tables. |
| Liu et al. (2026), *J. Geophys. Res. Atmos.*, [doi:10.1029/2025jd045791](https://doi.org/10.1029/2025jd045791) | **Crossref abstract** (published 2026-04-03) | Regime extension across MSC, Cu, STC. MSC: $\mathrm{RH}_+ < 35\%$ negative FA LWP response, $> 70\%$ positive, $35\text{–}70\%$ non-monotonic transition; opposite CSA behavior. |
| Shi et al. (2026), *npj Clim. Atmos. Sci.*, [doi:10.1038/s41612-026-01473-x](https://doi.org/10.1038/s41612-026-01473-x) | **OpenAlex abstract** (published 2026-06-26) | Southern Ocean (south of $60^\circ\text{S}$) fine vs coarse sea-salt opposing buffering on $N_d$ via vapor competition. |
| OpenAlex citations query for `W4413128528` (Liu et al. 2025) | **API response read** (5 citing works in 2026) | None presents a joint FA+CSA mixed-layer parameterization of LWP adjustments. |

Standard textbook/classic frameworks referenced via HGF24 and search summaries (not re-downloaded in full): Lilly (1968), Long (1974), Beard (1976), Hall (1980), Nicholls & Turton (1986), Turton & Nicholls (1987), Bowen (1950), Kovetz & Olund (1969), Feingold et al. (1999), Grenier & Bretherton (2001), Stevens (2002), Stevens et al. (2003), Caldwell et al. (2005), Bretherton, Blossey, & Uchida (2007), Wood (2007, 2012), Mechem & Kogan (2008), Bolton (1980), Martin et al. (1994).

---

## 2. Tier 1 Construction: JM-LWP Parameterization (`model_theory.py`)

### 2.1 Prognostic Column Equation

For a stratocumulus-topped column with bulk liquid water path $L$ ($\text{kg m}^{-2}$), fine aerosol number $N_f$ ($\text{cm}^{-3}$, $r < 1\,\mu\mathrm{m}$), coarse sea-spray number $N_c$ ($\text{cm}^{-3}$, $r \ge 1\,\mu\mathrm{m}$), and background meteorology $\mathcal{M} = (\mathrm{RH}_+, h_{c0}, h_0, \theta_{l0}, \Delta\theta_l, \mathrm{SST}, U_{10}, D, \Delta F_R)$:

$$\frac{dL}{dt} = \frac{L_{\infty,h}(L, N_f, N_c; \mathcal{M}) - L}{\tau_{\mathrm{eff}}(\mathcal{M})} - \left[P_f(L, N_{d,f}) + P_c(L, N_{d,f}, N_c)\right], \tag{1}$$

where every term is algebraic (zero spectral bins at runtime; **6.87 µs** per column tendency call in pure Python). A 4D uniqueness audit across 840 $(\mathrm{RH}_+, h_{c0}, N_f, N_c)$ states (`verify_theorems_and_budgets.py`) confirms a strictly unique steady state everywhere (zero multi-root points; minimum stability denominator $1 + r_P s_P - (1+r_P)s_h = 0.5838 > 0$, even where sedimentation feedback $s_h$ reaches $1.2329$). For prognostic integration at standard GCM timesteps ($\Delta t \in [300, 1800]\,\mathrm{s}$), `jm_lwp_step` provides the unconditionally positive semi-implicit update $L^{n+1} = (L^n + (\Delta t/\tau_{\mathrm{eff}}) L_{\infty,h}) / (1 + \Delta t/\tau_{\mathrm{eff}} + \Delta t P_{\mathrm{tot}}/L^n)$, which remains strictly positive and converges globally from both $L(0) = 10$ and $300\,\mathrm{g\,m}^{-2}$ to `jm_lwp_steady_state` within $8.54 \times 10^{-8}$ over 96 h (whereas naive explicit Euler loses positivity at $\Delta t \ge 300\,\mathrm{s}$ from thick high-CSA states).

### 2.2 Component Derivations

1. **Free-tropospheric moisture jump and LCL entrainment-drying factor (Lilly 1968):**
   With cloud base $z_{b0} = \max(50\,\mathrm{m}, h_0 - h_{c0})$ and free-tropospheric humidity $q_{t+} = \mathrm{RH}_+ \, q_{\mathrm{sat}}(T_+, p_+)$ evaluated $50\,\mathrm{hPa}$ above cloud top (with lapse rate $\Gamma_{\theta,+} = 4\,\mathrm{K\,km}^{-1}$), the moisture jump is $\Delta q_t = q_{t+} - q_{t0}$ where $q_{t0} = q_{\mathrm{sat}}(T_b, p_b)$.
   Differentiating $h_c = h - z_b(q_t, \theta_l)$ along the well-mixed Lilly budget gives $\left.\frac{dh_c}{dt}\right|_{\mathrm{ent}} = -\eta_{\mathrm{ent}} w_e$ with
   $$\eta_{\mathrm{ent}} = \frac{\alpha_\theta \Delta\theta_l - \alpha_q \Delta q_t}{h_0} - 1, \tag{2}$$
   where $\alpha_\theta \approx 124\,\mathrm{m\,K}^{-1}$ and $\alpha_q = \left[q_{t0}\!\left(\frac{L_v g}{c_p R_v T_b^2} - \frac{g}{R_d T_b}\right)\right]^{-1}$ (clipped to $[1.5, 2.8]\times 10^5\,\mathrm{m}$). At dry cloud tops ($\mathrm{RH}_+ = 0.10$), $\eta_{\mathrm{ent}} > 2$ (strong entrainment drying); at $\mathrm{RH}_+ = 1.0$, $\eta_{\mathrm{ent}} = -0.308$ (slight moistening across the inversion).

2. **Cloud-top evaporative buoyancy potential (Nicholls & Turton 1986):**
   Mixing fraction $\chi \in [0, 1]$ of free-tropospheric air $(\theta_{l+}, q_{t+})$ with cloud-top air $(\theta_{l0}, q_{t0})$ via exact saturation adjustment yields virtual potential temperature $\theta_v(\chi)$, inversion jump $\Delta\theta_v = \theta_{v+} - \theta_{v,\mathrm{ct}}$, complete-evaporation fraction $\chi_*$, true reversal $E_{\mathrm{rev}} = \max(0, \theta_{v,\mathrm{ct}} - \min_\chi \theta_v(\chi)) / \max(\Delta\theta_v, 1)$, partial-mixing evaporative deficit $E_{\mathrm{evap}} = (1 - \chi_*) \max_\chi (\theta_{v,\mathrm{lin}}(\chi) - \theta_v(\chi)) / \max(\Delta\theta_v, 1)$, and $E_{\mathrm{tot}} = E_{\mathrm{rev}} + 0.6 E_{\mathrm{evap}}$.

3. **Bimodal cloud-base activation with vapor competition:**
   $$N_{d,f}(N_f, N_c) = \frac{N_f}{\left[1 + (N_f / N_{\mathrm{sat}})^{p_{\mathrm{act}}}\right]\left(1 + \lambda_c N_c\right)}. \tag{3}$$
   Fitted purely against the discrete-sectional $\kappa$-Köhler parcel solver (Section 3.2, $w = 0.5\,\mathrm{m\,s}^{-1}$, $r_{g,f} = 0.06\,\mu\mathrm{m}$, $\sigma_{g,f} = 1.55$, $\kappa_f = 0.6$; $r_{g,c} = 2.4\,\mu\mathrm{m}$, $\sigma_{g,c} = 1.65$, $\kappa_c = 1.28$, truncated to $r_{\mathrm{dry}} \ge 1.0\,\mu\mathrm{m}$): $N_{\mathrm{sat}} = 3083\,\mathrm{cm}^{-3}$, $p_{\mathrm{act}} = 0.873$, $\lambda_c = 0.0163\,\mathrm{cm}^3$, giving **RMSE = 1.22%**, max error **3.19%** across $N_f \in [30, 600]\,\mathrm{cm}^{-3}$, $N_c \in [0, 1.0]\,\mathrm{cm}^{-3}$. Setting $N_{\mathrm{sat}} \to \infty$ switches off fine-mode activation sublinearity ($N_{d,f} = N_f$ when $N_c = 0$). At $w = 0.5\,\mathrm{m\,s}^{-1}$ and $N_c \le 1\,\mathrm{cm}^{-3}$, vapor competition on $N_{d,f}$ is modest ($\sim 1.6\%$); coarse sea-spray's dry-regime LWP effect is therefore dominated by cloud-top sedimentation rather than vapor competition.

4. **Bimodal sedimentation–entrainment efficiency (Bretherton et al. 2007):**
   With cloud-top adiabatic effective radius $r_{e,f} = c_k^{-1/3} \left(\frac{3 (2L/h_{c,\mathrm{eff}})}{4\pi \rho_w N_{d,f}}\right)^{1/3}$ ($c_k = 0.80$, $h_{c,\mathrm{eff}} = \sqrt{2L / (\rho_0 f_{\mathrm{ad}} \Gamma_{ql})}$, $f_{\mathrm{ad}} = 0.75$) and smooth Stokes-to-intermediate fall speed $v_t(r) = k_S r^2 / [1 + (r/48\,\mu\mathrm{m}) + (r/220\,\mu\mathrm{m})^{1.5}]$ (note: relative to Beard 1976 at $T = 283\,\mathrm{K}, p = 920\,\mathrm{hPa}$, this compact algebraic blend underestimates $v_t$ by $-18\%$ at $10\,\mu\mathrm{m}$, $-30\%$ at $20\,\mu\mathrm{m}$, $-45\%$ at $50\,\mu\mathrm{m}$, and $-50\%$ at $100\,\mu\mathrm{m}$; Tier 2 uses Beard 1976 directly, and substituting exact Beard 1976 fall speeds directly into JM-LWP via `verify_theorems_and_budgets.py` shifts humid $\mathrm{RH}_+ = 90\%$ responses only slightly, from $+69.2\%/+103.8\%$ to $+72.8\%/+110.3\%$ for FA, $-56.3\%/-47.4\%$ to $-59.1\%/-50.2\%$ for CSA, and $\Delta^2\ln L$ from $+0.186$ to $+0.196$, while dry $\mathrm{RH}_+ = 10\%$ shifts FA $-72.1\%/-48.5\%$ and CSA $-3.0\%/+79.2\%$), the mass-weighted cloud-top terminal velocity is
   $$v_{t,\mathrm{eff}} = \frac{l_f v_t(r_{e,f}) + l_c v_t(r_{g,\mathrm{mid}})}{l_f + l_c}, \qquad \phi_{\mathrm{sed}} = \frac{1}{1 + v_{t,\mathrm{eff}}/v_0}, \qquad A_{\mathrm{eff}} = A_0\!\left(1 + a_2 \phi_{\mathrm{sed}} E_{\mathrm{tot}}\right), \tag{4}$$
   with default $A_0 = 0.20$, $a_2 = 32.0$, $v_0 = 0.014\,\mathrm{m\,s}^{-1}$ (physical calibration of $a_2 = 32$ against Nicholls & Turton 1986 and Grenier & Bretherton 2001, plus full sensitivity across $a_2 \in [0, 40]$, is given in Section 4.3). Entrainment velocity is $w_e = A_{\mathrm{eff}} B_{\mathrm{tot},0} / \Delta\theta_v$, where $B_{\mathrm{tot},0} = 1.15 \Delta F_{R0}/(\rho_0 c_p) + 0.5(F_{\theta 0} + 0.608 \theta_{l0} F_{q0})$.

5. **Exponentially positive linearized Lilly carrying capacity (with active clips documented in Section 2.4):**
   $$\tau_t^{-1} = (20\,\mathrm{h})^{-1} + \frac{\max(\eta_{\mathrm{ent}}, 0)\, w_{e,\mathrm{ref}}}{1.6 h_{c0}}, \qquad \tau_{\mathrm{eff}} = \min(\tau_t, \tau_{\mathrm{adj}}),$$
   $$L_{\mathrm{base}} = L_0 \exp\!\left[\mathrm{clip}_{[-1.25,\,0.90]}\!\left(\frac{(dL/dh_c)_0 (S_0 - \eta_{\mathrm{ent}} w_{e,\mathrm{ref}})\min(\tau_t, 12\,\mathrm{h})}{L_0}\right)\right],$$
   $$L_{\infty,h} = L_{\mathrm{base}} \exp\!\left[\mathrm{clip}_{[-1.5,\,1.5]}\!\left(-\frac{(dL/dh_c)_{\mathrm{base}}\,\eta_{\mathrm{ent}}\,(w_e - w_{e,\mathrm{ref}})\,\tau_t}{L_{\mathrm{base}}}\right)\right], \tag{5}$$
   where $S_0 = (\alpha_\theta \Delta F_{R0}/(\rho_0 c_p) + \alpha_q F_{q0} - \alpha_\theta F_{\theta 0})/h_0 - D h_0$ ($D = 3.75\times 10^{-6}\,\mathrm{s}^{-1}$, $F_0 = 70\,\mathrm{W\,m}^{-2}$, $\kappa_r = 85\,\mathrm{m}^2\text{ kg}^{-1}$, $\mathrm{SST} = 291.5\,\mathrm{K}$, $U_{10} = 7.0\,\mathrm{m\,s}^{-1}$, $\tau_{\mathrm{adj}} = 12\,\mathrm{h}$). **Important:** the clip bounds in Eq. (5) (exposed in `model_theory.py` as `base_clip_lo`, `base_clip_hi`, and `ent_clip`) are **active**—not merely safety guards—in both the dry ($\mathrm{RH}_+ \le 10\%$) and humid ($\mathrm{RH}_+ \ge 50\%$) regimes; Section 2.4 gives the complete unclipped-exponent audit and bound-sensitivity analysis.

6. **Bimodal warm-rain sink (HGF24 + Bowen 1950 continuous GCCN collection):**
   $$P_f = c_1 \frac{L^{3/2}}{N_{d,f}} \frac{r_{e,f}^{n_{\mathrm{aut}}}}{r_{e,f}^{n_{\mathrm{aut}}} + r_{\mathrm{aut}}^{n_{\mathrm{aut}}}}, \qquad P_c = N_c \min(w_{\mathrm{mix}}, v_t(r_{g,\mathrm{mid}})) \, \frac{4\pi}{3}\rho_w \left[(r_{g0} + \Delta r_{\mathrm{col}})^3 - r_{g0}^3\right], \tag{6}$$
   where $\Delta r_{\mathrm{col}} = \beta_{\mathrm{col}} E_{\mathrm{col}}(r_{e,f}) L / (4\rho_w)$, $r_{g,\mathrm{mid}} = r_{g0} + \frac{1}{2}\Delta r_{\mathrm{col}}$, and $E_{\mathrm{col}}(r_{e,f}) = [1 + (r_{\mathrm{crit}}/r_{e,f})^{n_{\mathrm{col}}}]^{-1}$. Default parameters: $c_1 = 7600\,\mathrm{m}^{-2}\text{ kg}^{-1/2}\text{ s}^{-1}$ (HGF24), $r_{\mathrm{aut}} = 10.5\,\mu\mathrm{m}$, $n_{\mathrm{aut}} = 4$, $r_{g0} = 20\,\mu\mathrm{m}$ (slightly rounded below the Köhler parcel solver's volume-mean $21.75\text{–}23.38\,\mu\mathrm{m}$ at $z_b + 100\,\mathrm{m}$), $\beta_{\mathrm{col}} = 2.2$, $r_{\mathrm{crit}} = 9.5\,\mu\mathrm{m}$, $n_{\mathrm{col}} = 5$, $w_{\mathrm{mix}} = 0.45\,\mathrm{m\,s}^{-1}$.

### 2.3 Analytical Theorems & Verification

**Theorem 1 (Exact HGF24 Reduction).** Set $N_c = 0$, $n_{\mathrm{aut}} = 0$, and prescribe HGF24's single-mode thermodynamic carrying capacity and relaxation timescale $(L_{\infty,h}, \tau_{\mathrm{eff}}) = (L_0 (N / N_0)^{m_{\infty,h}}, 32400\,\mathrm{s})$ (in `jm_lwp_terms`, setting $\eta_{\mathrm{ent}} = 0$, $a_2 = 0$, and $L_{\mathrm{base}} = L_0(N/N_0)^{m_{\infty,h}}$). Because Eq. (1)'s precipitation sink $P_f = c_1 L^{3/2}/N_{d,f}$ depends on the activated droplet concentration $N_{d,f}$ from Eq. (3) rather than raw aerosol number $N_f$ (with finite $N_{\mathrm{sat}} = 3083\,\mathrm{cm}^{-3}$, $N_f/N_{d,f} = 1 + (N_f/N_{\mathrm{sat}})^{p_{\mathrm{act}}}$ raises $P_f$ relative to $c_1 L^{3/2}/N_f$ by $1.050\times$ at $N_f = 100\,\mathrm{cm}^{-3}$ and $1.976\times$ at $N_f = 3000\,\mathrm{cm}^{-3}$), Eq. (1) reduces identically to HGF24 Eq. (3) in **either** of two equivalent ways:
- **(a) Ideal-activation limit ($N_{\mathrm{sat}} \to \infty$):** switching off activation sublinearity in Eq. (3) yields $N_{d,f} = N_f$, recovering HGF24 directly in terms of $N = N_f$; or
- **(b) Activated-droplet identification ($N \equiv N_{d,f}$):** keeping finite $N_{\mathrm{sat}} = 3083\,\mathrm{cm}^{-3}$ active and identifying HGF24's cloud droplet number $N$ with $N_{d,f}$ in *both* $L_{\infty,h} = L_0(N_{d,f}/N_0)^{m_{\infty,h}}$ and $P_f = c_1 L^{3/2}/N_{d,f}$.

In both cases the steady state satisfies $L_\infty = L_{\infty,h}(1 + \frac{2}{3}\tau_t/\tau_p)^{-1}$ with asymptotic slopes with respect to $N$ ($\partial\ln L_\infty/\partial\ln N$) given by $m_{\infty,l} = \frac{2}{3}(m_{\infty,h}+1) = 0.24$ ($N \to 0$) and $m_{\infty,h} = -0.64$ ($N \to \infty$).

*Direct numerical verification* (solving JM-LWP Eq. (1) directly through `jm_lwp_terms` inside `jm_lwp_steady_state` via `jm_lwp_hgf24_limit`, with no call to `hgf24_exact`):
- Mode (a) ($N_{\mathrm{sat}} = \infty$, $N_f \in \{5, 10, 30, 100, 300, 1000, 3000\}\,\mathrm{cm}^{-3}$): $\max |L_{\mathrm{JM}} - L_{\mathrm{HGF}}(N_f)| = 2.84 \times 10^{-14}\,\mathrm{g\,m}^{-2}$, $\max |P_{f,\mathrm{JM}} - P_{f,\mathrm{HGF}}(N_f)| = 1.36 \times 10^{-20}\,\mathrm{kg\,m}^{-2}\,\mathrm{s}^{-1}$, steady-state tendency residual $\le 1.02 \times 10^{-20}\,\mathrm{kg\,m}^{-2}\,\mathrm{s}^{-1}$. Direct finite-difference slopes of the JM-LWP steady state give $m_{\mathrm{JM}}(0.1\,\mathrm{cm}^{-3}) = 0.238357$ (HGF24 $0.238357 \to 0.24$) and $m_{\mathrm{JM}}(10^5\,\mathrm{cm}^{-3}) = -0.639893$ (HGF24 $-0.639893 \to -0.64$).
- Mode (b) ($N_{\mathrm{sat}} = 3083\,\mathrm{cm}^{-3}$, $N \equiv N_{d,f} \in [4.98, 1517.87]\,\mathrm{cm}^{-3}$): $\max |L_{\mathrm{JM}} - L_{\mathrm{HGF}}(N_{d,f})| = 1.42 \times 10^{-14}\,\mathrm{g\,m}^{-2}$, $\max |P_{f,\mathrm{JM}} - P_{f,\mathrm{HGF}}(N_{d,f})| = 6.78 \times 10^{-21}\,\mathrm{kg\,m}^{-2}\,\mathrm{s}^{-1}$, steady-state tendency residual $\le 6.78 \times 10^{-21}\,\mathrm{kg\,m}^{-2}\,\mathrm{s}^{-1}$. Direct finite-difference slopes $\partial \ln L_\infty / \partial \ln N_{d,f}$ match HGF24 to $\le 1.41 \times 10^{-11}$ across $N_{d,f} = 0.1$ ($+0.238357$), $100$ ($-0.228151$), and $10^4\,\mathrm{cm}^{-3}$ ($-0.637774$).

**Theorem 2 (Joint Elasticities & Sign-Reversal Ratios).** Define $r_P = \tau_{\mathrm{eff}} P / L$, $s_h = \partial \ln L_{\infty,h}/\partial \ln L$, $s_P = \partial \ln P / \partial \ln L$, $m_{h,i} = \partial \ln L_{\infty,h}/\partial \ln N_i$, and $\varepsilon_{P,i} = \partial \ln P / \partial \ln N_i$ for $i \in \{f, c\}$. Taking $d\ln$ of $(L_{\infty,h} - L) = \tau_{\mathrm{eff}} P$ gives:
$$m_i \equiv \frac{\partial \ln L_\infty}{\partial \ln N_i} = \frac{(1 + r_P) m_{h,i} - r_P \varepsilon_{P,i}}{1 + r_P s_P - (1 + r_P) s_h}. \tag{7}$$
(When $s_h = 0, s_P = \frac{3}{2}, \varepsilon_{P,f} = -1, r_P = \frac{2}{3}\tau_t/\tau_p$, Eq. (7) recovers HGF24 Eq. (8) identically.) Setting the numerator to zero yields distinct sign-reversal thresholds:
$$r_P^*(\mathrm{FA}) = \frac{-m_{h,f}}{-\varepsilon_{P,f} + m_{h,f}}, \qquad r_P^*(\mathrm{CSA}) = \frac{m_{h,c}}{\varepsilon_{P,c} - m_{h,c}}. \tag{8}$$
*Numerical check* at $(N_f, N_c, h_{c0}) = (200, 0.15, 340\,\mathrm{m})$ (where `ent_arg` lies strictly inside $[-1.5, 1.5]$, from $-0.738$ at $\mathrm{RH}_+ = 0.10$ to $-0.0003$ at $0.90$): Eq. (7) matches direct finite differences of $L_\infty$ to 4+ decimal places everywhere (`RH+=0.10`: $m_f = -0.7806$ vs $-0.7806$, $m_c = +0.1860$ vs $+0.1860$; `RH+=0.90`: $m_f = +0.4838$ vs $+0.4838$, $m_c = -0.2408$ vs $-0.2408$). Independent closed-form chain-rule partial derivatives (`verify_theorems_and_budgets.py`) match `jm_lwp_analytic_elasticities` across $\mathrm{RH}_+ \in [0.10, 0.90]$ to $\le 5.05 \times 10^{-11}$ ($m_f$) and $\le 1.17 \times 10^{-10}$ ($m_c$).

**Theorem 3 (Schwarz Symmetry & Supermodularity Criterion).** For any $C^2$ equilibrium surface $L_\infty(N_f, N_c)$,
$$\frac{\partial m_f}{\partial \ln N_c} = \frac{\partial^2 \ln L_\infty}{\partial \ln N_f\,\partial \ln N_c} = \frac{\partial m_c}{\partial \ln N_f}. \tag{9}$$
Thus high CSA strengthening positive FA sensitivity ($m_f > 0$ increasing) and high FA weakening negative CSA loss ($m_c < 0$ becoming less negative) are mathematically equivalent to **supermodularity** $\partial^2\ln L_\infty / (\partial\ln N_f\,\partial\ln N_c) > 0$.
In the humid precipitating limit ($m_{h,i} \to 0$, $s_h \to 0$) with $P = P_f + P_c$, writing $f_c = P_c/P$, $P_c \propto N_c \mathcal{E}(r_{e,f}) L^{s_P}$ and neglecting $r_{e,f}$ variation of $s_P$ for intuition, let $\gamma = -\partial \ln P_c / \partial \ln N_f$:
- **Uncoupled additive rain ($\gamma = 0$):** increasing $N_c$ raises $f_c$ and dilutes fine-mode rain suppression ($f_f \to 0$), driving $m_f \to 0$ and $\partial^2 \ln L_\infty / (\partial\ln N_f\,\partial\ln N_c) < 0$ (**submodular**, wrong sign!).
- **Collision-efficiency-coupled rain ($\gamma > 0$):** when $P_c$ dominates ($f_c \to 1$) and $r_P \approx r_c \propto N_c$, $m_f = \gamma r_P / (1 + r_P s_P)$ and $m_c = -r_P / (1 + r_P s_P)$ give
  $$\frac{\partial^2 \ln L_\infty}{\partial \ln N_f \, \partial \ln N_c} = \frac{\gamma r_P (1 + r_P)}{(1 + r_P s_P)^3} > 0 \quad (\text{supermodular!}). \tag{10}$$
- **Dry sedimentation-entrainment limit ($r_P \to 0$):** for $L \propto \exp[-c/(1 + x_f(N_f) + x_c(N_c))]$ with $x_f' < 0, x_c' > 0$, $\partial^2 \ln L / (\partial \ln N_f\,\partial \ln N_c) = -2c x_f' x_c' / (1+x)^3 > 0$ (**also supermodular!**).

*Numerical check:* at $\mathrm{RH}_+ = 0.60$, $\partial m_f/\partial\ln N_c = +0.045547$ and $\partial m_c/\partial\ln N_f = +0.045547$ (difference $2.92\times 10^{-9}$), and the reduced Eq. (10) identity matches direct finite differences to $6.46\times 10^{-10}$ (`verify_theorems_and_budgets.py`). Ablating $E_{\mathrm{col}}(r_{e,f}) \to 0.70$ flips finite-box $\Delta^2\ln L$ from **$+0.230$ to $-0.126$** ($\mathrm{RH}_+ = 0.50$) and from **$+0.186$ to $-0.187$** ($\mathrm{RH}_+ = 0.90$).

### 2.4 Eq. (5) Active-Clip Audit and Bound Sensitivity

The exponential linearization in Eq. (5) contains two clips: `clip_{[-1.25, +0.90]}` on the base-state shift exponent `rel_shift` in $L_{\mathrm{base}}$ and `clip_{[-1.5, +1.5]}` on the aerosol entrainment perturbation exponent `ent_arg` in $L_{\infty,h}$. Both clips are **active** in parts of the domain (`results.json["tier1_clip_audit"]`, Fig. 5a):

| $\mathrm{RH}_+$ | Unclipped `rel_shift` | Clipped exponent | $L_{\mathrm{base}}$ clipped ($\text{g m}^{-2}$) | $L_{\mathrm{base}}$ unclipped ($\text{g m}^{-2}$) | 12-h Lilly MBL ($P=0$, $\text{g m}^{-2}$) | `ent_arg` range (4 corners) |
|---:|---:|---:|---:|---:|---:|---|
| 0.05 | $-1.569$ | **$-1.25$** (lo) | 27.9 | 20.2 | 29.0 | $[-1.609,\, +0.290]$ (**lo**) |
| 0.10 | $-1.385$ | **$-1.25$** (lo) | 27.9 | 24.3 | 37.0 | $[-1.541,\, +0.249]$ (**lo**) |
| 0.20 | $-0.925$ | $-0.92$ | 38.6 | 38.6 | 59.0 | $[-0.992,\, +0.254]$ |
| 0.30 | $-0.301$ | $-0.30$ | 72.0 | 72.0 | 92.4 | $[-0.423,\, +0.243]$ |
| 0.40 | $+0.567$ | $+0.57$ | 171.3 | 171.3 | 143.2 | $[-0.102,\, +0.177]$ |
| 0.50 | $+1.253$ | **$+0.90$** (hi) | 239.1 | 340.3 | 197.6 | $[-0.049,\, +0.135]$ |
| 0.60 | $+2.058$ | **$+0.90$** (hi) | 239.1 | 761.0 | 252.4 | $[-0.039,\, +0.096]$ |
| 0.80 | $+2.999$ | **$+0.90$** (hi) | 239.1 | 1950.6 | 377.9 | $[-0.011,\, +0.028]$ |
| 0.90 | $+3.332$ | **$+0.90$** (hi) | 239.1 | 2721.8 | 438.9 | $[-0.001,\, +0.000]$ |
| 0.95 | $+3.457$ | **$+0.90$** (hi) | 239.1 | 3083.0 | 466.0 | $[-0.009,\, +0.004]$ |

Three concrete conclusions follow from the audit and the bound-sensitivity table below (`hc0 = 340 m, h0 = 800 m`):
1. **Humid upper bound (`+0.90`):** Active for all $\mathrm{RH}_+ \ge 50\%$ at $h_{c0} = 340\,\mathrm{m}$ (from $\mathrm{RH}_+ \ge 30\%$ at $160\,\mathrm{m}$ to $\ge 65\%$ at $480\,\mathrm{m}$), pinning $L_{\mathrm{base}} = L_0 e^{0.90} = 239.1\,\mathrm{g\,m}^{-2}$. Simply removing the upper clip without reformulating $S_0$ gives an unphysical $L_{\mathrm{base}} = 2721.8\,\mathrm{g\,m}^{-2}$ at $\mathrm{RH}_+ = 90\%$ because the constant-$S_0$ one-step exponential omits surface-flux negative feedback ($\partial F_q/\partial q_t, \partial F_\theta/\partial\theta_l$) and cloud-base ground contact ($z_b \ge 0$); by contrast, the unclipped 12-h non-precipitating Lilly mixed-layer integration (`run_lilly_noprecip` in `process_model.py`) grows smoothly from $37.0\,\mathrm{g\,m}^{-2}$ ($10\%$) to $197.6\,\mathrm{g\,m}^{-2}$ ($50\%$) to $438.9\,\mathrm{g\,m}^{-2}$ ($90\%$). Across upper bounds $+0.60$ to $+1.50$ (where $+1.50$ matches the 12-h Lilly MBL at $\mathrm{RH}_+ = 90\%$: $435.7$ vs $438.9\,\mathrm{g\,m}^{-2}$), the humid relative adjustments remain stable: $\Delta\mathrm{FA}$ stays $+63.9\%$ to $+71.6\%$ (low CSA) / $+101.6\%$ to $+103.8\%$ (high CSA), $\Delta\mathrm{CSA}$ stays $-54.6\%$ to $-58.6\%$ (low FA) / $-43.7\%$ to $-51.4\%$ (high FA), and $\Delta^2\ln L$ stays $+0.162$ to $+0.214$.
2. **Dry lower bound (`-1.25`):** Active for $\mathrm{RH}_+ \le 10\%$ at $h_{c0} = 340\,\mathrm{m}$ (unclipped `-1.385` at $10\%$). **This bound materially controls the dry low-FA CSA sign** at $\mathrm{RH}_+ = 10\%$: moving `base_clip_lo` from `-1.00` to `-1.25` to `-1.50`/`-2.00` (unclipped on the lower side) lowers $L_{\mathrm{base}}$ from $35.8 \to 27.9 \to 24.3\,\mathrm{g\,m}^{-2}$ and shifts low-FA $\Delta\mathrm{CSA}$ from **$-14.8\%$** to **$+0.0\%$** to **$+11.3\%$** (moving $\mathrm{RH}^*_{\mathrm{CSA}}(\mathrm{loFA})$ at $h_0 = 800\,\mathrm{m}$ from `None` to `10.0%` to `12.3%`). High-FA $\Delta\mathrm{CSA}$ ($+61.4\%$ to $+89.1\%$), $\Delta\mathrm{FA}$ ($-69.2\%$ to $-72.8\%$ / $-41.5\%$ to $-51.1\%$), $\mathrm{RH}^*_{\mathrm{FA}} = 35.1\%$, and $\mathrm{RH}^*_{\mathrm{CSA}}(\mathrm{hiFA}) = 29.1\%$ are unaffected in sign.
3. **Entrainment-perturbation clip (`ent_clip = 1.5`):** Active only at $\mathrm{RH}_+ \le 10\%$ in the high-FA/low-CSA corner (`-1.541` at $\mathrm{RH}_+ = 10\%$); removing it shifts $\mathrm{RH}_+ = 10\%$ $\Delta\mathrm{FA}(\mathrm{loCSA})$ from $-72.8\%$ to $-74.3\%$ and $\Delta\mathrm{CSA}(\mathrm{hiFA})$ from $+89.1\%$ to $+99.9\%$, with zero change at $\mathrm{RH}_+ \ge 20\%$.

| Clip setting (`[lo, hi], ent`) | $\mathrm{RH}_+=10\%$: $L_{\mathrm{base}}/L_{00}$ ($\text{g m}^{-2}$) | $\mathrm{RH}_+=10\%$: $\Delta\mathrm{FA}$ / $\Delta\mathrm{CSA}$ (lo, hi bg) | $\mathrm{RH}_+=50\%$: $L_{\mathrm{base}}$; $\Delta\mathrm{FA}$ / $\Delta\mathrm{CSA}$ (lo bg) | $\mathrm{RH}_+=90\%$: $L_{\mathrm{base}}/L_{00}$ ($\text{g m}^{-2}$) | $\mathrm{RH}_+=90\%$: $\Delta\mathrm{FA}$ / $\Delta\mathrm{CSA}$ (lo, hi bg) | $\mathrm{RH}^*_{\mathrm{FA}}$ / $\mathrm{RH}^*_{\mathrm{CSA,lo}}$ |
|---|---:|---|---|---:|---|---:|
| `[-1.00, +0.90], 1.5` | 35.8 / 33.6 | $-69.2\%, -41.5\%$ / **$-14.8\%$**, $+61.4\%$ | 239.1; $+50.4\%$ / $-56.2\%$ | 239.1 / 105.5 | $+69.2\%, +103.8\%$ / $-56.3\%, -47.4\%$ | 35.1% / None |
| **`[-1.25, +0.90], 1.5` (def.)** | **27.9 / 22.8** | **$-72.8\%, -48.6\%$** / **$+0.0\%$**, $+89.1\%$ | **239.1; $+50.4\%$ / $-56.2\%$** | **239.1 / 105.5** | **$+69.2\%, +103.8\%$** / **$-56.3\%, -47.4\%$** | **35.1% / 10.0%** |
| `[-1.50, +0.90], 1.5` | 24.3 / 17.9 | $-69.7\%, -51.1\%$ / **$+11.3\%$**, $+79.5\%$ | 239.1; $+50.4\%$ / $-56.2\%$ | 239.1 / 105.5 | $+69.2\%, +103.8\%$ / $-56.3\%, -47.4\%$ | 35.1% / 12.3% |
| `[-2.00, +0.90], 1.5` | 24.3 / 17.9 | $-69.7\%, -51.1\%$ / **$+11.3\%$**, $+79.5\%$ | 239.1; $+50.4\%$ / $-56.2\%$ | 239.1 / 105.5 | $+69.2\%, +103.8\%$ / $-56.3\%, -47.4\%$ | 35.1% / 12.3% |
| `[-1.25, +0.60], 1.5` | 27.9 / 22.8 | $-72.8\%, -48.6\%$ / $+0.0\%$, $+89.1\%$ | 177.1; $+39.9\%$ / $-54.5\%$ | 177.1 / 88.7 | $+63.9\%, +103.0\%$ / $-54.6\%, -43.7\%$ | 35.1% / 10.0% |
| `[-1.25, +1.20], 1.5` | 27.9 / 22.8 | $-72.8\%, -48.6\%$ / $+0.0\%$, $+89.1\%$ | 322.8; $+57.0\%$ / $-57.4\%$ | 322.8 / 123.5 | $+71.6\%, +103.2\%$ / $-57.7\%, -49.9\%$ | 35.1% / 10.0% |
| `[-1.25, +1.50], 1.5` | 27.9 / 22.8 | $-72.8\%, -48.6\%$ / $+0.0\%$, $+89.1\%$ | 340.3; $+57.8\%$ / $-57.6\%$ | 435.7 / 142.4 | $+71.5\%, +101.6\%$ / $-58.6\%, -51.4\%$ | 35.1% / 10.0% |
| `[-1.25, +0.90], None` | 27.9 / 22.8 | $-74.3\%, -48.6\%$ / $+0.0\%$, $+99.9\%$ | 239.1; $+50.4\%$ / $-56.2\%$ | 239.1 / 105.5 | $+69.2\%, +103.8\%$ / $-56.3\%, -47.4\%$ | 35.1% / 10.0% |
| `all unclipped` | 24.3 / 17.9 | $-76.3\%, -51.1\%$ / $+11.3\%$, $+130.1\%$ | 340.3; $+57.8\%$ / $-57.6\%$ | 2721.8 / 275.8 | $+55.3\%, +84.0\%$ / $-60.5\%, -53.2\%$ | 35.1% / 12.3% |
| `L_base = Lilly 12-h` (unclipped MBL) | 37.0 / 35.2 | $-68.3\%, -40.3\%$ / **$-16.5\%$**, $+57.4\%$ | 197.6; $+44.1\%$ / $-55.2\%$ | 438.9 / 142.8 | $+71.5\%, +101.5\%$ / $-58.7\%, -51.4\%$ | — |

Note that the prognostic 1D mixed-layer model in Tier 2 (`process_model.py`) integrates $(h, q_t, \theta_l)$ interactively with surface fluxes and radiation and therefore has no Eq. (5) linearization clip.

### 2.5 Asymptotic Limiting Cases (JM-LWP, $h_{c0} = 340\,\mathrm{m}$ unless noted)

| Limit | Parameters $(N_f, N_c, \mathrm{RH}_+, h_{c0})$ | $L_\infty$ ($\text{g m}^{-2}$) | $P_f$ (mm/d) | $P_c$ (mm/d) | $r_P$ | $E_{\mathrm{tot}}$ | $r_{e,f}$ ($\mu\mathrm{m}$) |
|---|---|---:|---:|---:|---:|---:|---:|
| $\mathrm{CSA}\to 0$ | $(150, 0.0, 0.50, 340)$ | 171.02 | 0.202 | 0.000 | 0.502 | 0.076 | 11.74 |
| $\mathrm{FA}\to 0$ | $(0.0, 0.2, 0.50, 340)$ | 77.27 | 0.000 | 0.693 | 3.808 | 0.076 | 20.00 |
| $\mathrm{RH}_+\to 100\%$ | $(150, 0.1, 1.00, 340)$ | 80.17 | 0.052 | 0.263 | 1.965 | 0.017* | 10.35 |
| Dry limit $\mathrm{RH}_+\to 0$ | $(150, 0.1, 0.00, 340)$ | 14.68 | 0.002 | 0.004 | 0.056 | 0.197 | 7.80 |
| Thin cloud | $(150, 0.1, 0.50, 80)$ | 11.08 | 0.001 | 0.002 | 0.145 | 0.020 | 7.44 |
| Thick cloud | $(150, 0.1, 0.50, 600)$ | 76.06 | 0.047 | 0.222 | 1.371 | 0.134 | 10.26 |
| Polluted limit | $(5000, 0.1, 0.85, 340)$ | 226.13 | 0.002 | 0.012 | 0.031 | 0.041 | 5.09 |

*\*Residual $E_{\mathrm{tot}} = 0.017$ at $\mathrm{RH}_+ = 100\%$ arises because $q_{t+}$ is saturated at $p_+ = p_{\mathrm{top}} - 50\,\mathrm{hPa}$ and then mixed at $p_{\mathrm{top}}$ with the warmer inversion jump temperature $\theta_{l,i+}$; true buoyancy reversal $E_{\mathrm{rev}} = 0.000$ and $\eta_{\mathrm{ent}} = -0.308$.*

---

## 3. Tier 2 Process-Level Causal Model (`process_model.py`)

### 3.1 Model Formulation (Independent of JM-LWP)

To test causality with zero meteorological co-variation and zero algebraic shortcuts from JM-LWP, we integrate prognostic mixed-layer equations for $(h, q_t, \theta_l)$ for $t_{\mathrm{end}} = 12\,\mathrm{h}$ ($\Delta t_{\mathrm{MBL}} = 60\,\mathrm{s}$, $\Delta t_{\mathrm{SCE}} = 5.0\,\mathrm{s}$) from identical initial $(h_0 = 800\,\mathrm{m}, \theta_{l0} = 288.5\,\mathrm{K}, h_{c0} = 360\,\mathrm{m})$ inside each $\mathrm{RH}_+$ slice:
- Exact hydrostatic LCL integration for $z_b, h_c, L$ ($f_{\mathrm{ad}} = 0.75$).
- Exact Nicholls & Turton (1986) mixing curve $\theta_v(\chi)$ (101 points) driving $A_{\mathrm{eff}} = A_0(1 + a_2 \phi_{\mathrm{sed}}(E_{\mathrm{rev}} + 0.6 E_{\mathrm{evap}}))$ with $\phi_{\mathrm{sed}} = (1 + v_{t,\mathrm{eff}}/v_0)^{-1}$, where $v_{t,\mathrm{eff}}$ is the **mass-weighted terminal velocity of the full bimodal droplet spectrum at cloud top**.
- Wood (2007) sub-cloud drizzle-evaporation stabilization term ($B_{\mathrm{stab}} = 0.8 (z_b/h) L_v P_{\mathrm{evap}}/(\rho_0 c_p)$).
- Discrete-sectional $\kappa$-Köhler parcel activation ($60$ fine + $24$ coarse dry bins, $r_{\mathrm{dry}} \ge 1.0\,\mu\mathrm{m}$, $\Delta t = 0.05\,\mathrm{s}$, $w = 0.5\,\mathrm{m\,s}^{-1}$), projected mass-conservingly onto the SCE grid.
- Kovetz & Olund (1969) mass-and-number-conserving spectral-bin SCE ($K = 48$ logarithmic mass bins, $r \in [1\,\mu\mathrm{m}, 1\,\mathrm{mm}]$), smooth $C^\infty$ fine/coarse partitioning ($w_c(r) = [1 + e^{-(r_{\mu\mathrm{m}}-24)/2}]^{-1}$), smooth fallout escape efficiency ($\mathrm{esc}(r) = [1 + e^{-(r_{\mu\mathrm{m}}-31)/4}]^{-1}$), narrow adiabatic fresh fine-mode gamma distribution ($\nu = 12$, relative dispersion $0.28$), and exact physical cloud-base GCCN inflow flux $J_c = 0.5 N_c w_{\mathrm{mix}}$ (preventing artificial deletion of growing collectors and eliminating fine-mode tail leakage).
- **Two collection kernels:** (a) **Hall-like hydrodynamic kernel** (Beard 1976 terminal velocity + Stokes impaction/Langmuir blend + Davis/Hall small-drop deflection barrier $E(R, r)$); (b) **Long (1974) polynomial kernel** ($9.44\times 10^9(m_i^2+m_j^2)$ for $R < 50\,\mu\mathrm{m}$, $5.78(m_i+m_j)$ for $R \ge 50\,\mu\mathrm{m}$, zero tunable kernel constants, lacking small-drop cutoff for $m_c \gg m_d$).
- **1D multi-layer vertical cloud column** (`run_coupled_mbl_multiz`): $N_z \in \{4, 8, 12\}$ vertical layers with linear adiabatic $q_l(z)$ profile and explicit upwind gravitational sedimentation between layers.

### 3.2 Validation & Numerical Convergence Tables (Including Refinements Beyond Reported Settings)

**Golovin (1963) exact kernel validation** ($K(x, y) = b(x+y)$, $b = 1.5\,\mathrm{m}^3\text{ kg}^{-1}\text{ s}^{-1}$, $t = 1800\,\mathrm{s}$):
- Varying $K$ at fixed $\Delta t = 2.0\,\mathrm{s}$: $K = 32$: mass err $1.73\times 10^{-15}$, $M_2/M_1$ rel err $0.915\%$; $K = 48$: $1.21\times 10^{-14}$, $1.010\%$; $K = 64$: $1.43\times 10^{-14}$, $0.993\%$; $K = 96$: $2.02\times 10^{-14}$, $0.915\%$. (Plateau at $\sim 0.95\%$ is set by $\Delta t$, confirmed below.)
- Varying $\Delta t$ at fixed $K = 64$: exact first-order $O(\Delta t)$ convergence:

| $\Delta t$ (s) | Mass rel. err | $M_2/M_1$ rel. err (%) | Ratio vs previous |
|---:|---:|---:|---:|
| 10.0 | $3.25\times 10^{-15}$ | 5.0969% | — |
| 5.0 | $5.20\times 10^{-15}$ | 2.5070% | 2.03× |
| 2.0 | $1.43\times 10^{-14}$ | 0.9927% | 2.53× |
| 1.0 | $3.82\times 10^{-14}$ | 0.4947% | 2.01× |
| 0.5 | $7.76\times 10^{-14}$ | 0.2469% | 2.00× |

**Parcel activation convergence** ($N_f = 180, N_c = 0.30\,\mathrm{cm}^{-3}$):
$(n_{\mathrm{dry},f}, \Delta t) = (30, 0.1\,\mathrm{s}) \to N_{d,f} = 165.70\,\mathrm{cm}^{-3}, r_{w,c} = 22.08\,\mu\mathrm{m}, S_{\max} = 0.3116\%$; $(60, 0.05\,\mathrm{s}) \to 164.37, 22.03, 0.3116\%$; $(120, 0.025\,\mathrm{s}) \to 166.15, 22.01, 0.3116\%$.

**Coupled MBL + SCE convergence** (at $\mathrm{RH}_+ = 0.50, N_f = 180, N_c = 0.50, h_{c0} = 360\,\mathrm{m}$, Hall-like kernel; baseline reported setting is $K = 48, \Delta t_{\mathrm{SCE}} = 5.0\,\mathrm{s}, \Delta t_{\mathrm{MBL}} = 60\,\mathrm{s}$):

| Sweep | Setting | Final $L$ ($\text{g m}^{-2}$) | $P_{\mathrm{cb}}$ (mm/d) | $w_e$ (mm/s) | $v_{t,\mathrm{eff}}$ (cm/s) |
|---|---|---:|---:|---:|---:|
| Bin count $K$ | 24 | 103.76 | 1.336 | 4.662 | 5.578 |
| ($\Delta t_{\mathrm{SCE}}=5\,\mathrm{s}$) | 36 | 103.11 | 1.340 | 4.656 | 5.575 |
| | **48 (base)** | **102.17** | **1.346** | **4.639** | **5.603** |
| | 64 (refine) | 101.11 | 1.354 | 4.620 | 5.638 |
| | 96 (refine) | 100.15 | 1.360 | 4.603 | 5.670 |
| $\Delta t_{\mathrm{SCE}}$ (s) | 20.0 | 110.72 | 1.282 | 4.775 | — |
| ($K = 48$) | 10.0 | 105.90 | 1.321 | 4.678 | — |
| | **5.0 (base)** | **102.17** | **1.346** | **4.639** | — |
| | 2.5 (refine) | 99.27 | 1.368 | 4.579 | — |
| | 1.25 (refine) | 97.52 | 1.380 | 4.543 | — |
| $\Delta t_{\mathrm{MBL}}$ (s) | 120.0 | 102.17 | 1.346 | 4.639 | — |
| ($K = 48, \Delta t_{\mathrm{SCE}}=5\,\mathrm{s}$) | **60.0 (base)** | **102.17** | **1.346** | **4.639** | — |
| | 30.0 (refine) | 102.18 | 1.346 | 4.640 | — |
| | 15.0 (refine) | 102.18 | 1.346 | 4.640 | — |

Smooth $C^\infty$ partitioning eliminated an earlier $\pm 20\%$ discrete bin-cutoff oscillation (from $22/25\,\mu\mathrm{m}$ hard bin edges), achieving monotonic $< 1\%$ bin convergence from $K = 48 \to 64 \to 96$ and $< 0.01\%$ convergence in $\Delta t_{\mathrm{MBL}}$. In $\Delta t_{\mathrm{SCE}}$, $5.0 \to 2.5\,\mathrm{s}$ shifts $L$ by $-2.8\%$ and $2.5 \to 1.25\,\mathrm{s}$ by $-1.8\%$; refining the key causal 2×2 boxes directly to $\Delta t_{\mathrm{SCE}} = 2.5\,\mathrm{s}$ leaves every sign and Theorem 3 contrast unchanged (and sharpens Long 1974 to negative cross-mode):
- Hall-like, $\mathrm{RH}_+ = 0.10$ ($\Delta t_{\mathrm{SCE}} = 2.5\,\mathrm{s}$): $\Delta\mathrm{FA} = -27.0\% / -7.6\%$, $\Delta\mathrm{CSA} = +27.4\% / +61.2\%$, $\Delta^2\ln L = +0.235$ (vs $+0.233$ at $5\,\mathrm{s}$).
- Hall-like, $\mathrm{RH}_+ = 0.50$ ($\Delta t_{\mathrm{SCE}} = 2.5\,\mathrm{s}$): $\Delta\mathrm{FA} = +23.6\% / +56.9\%$, $\Delta\mathrm{CSA} = -35.5\% / -18.1\%$, $\Delta^2\ln L = +0.238$ (vs $+0.255$ at $5\,\mathrm{s}$).
- Long (1974), $\mathrm{RH}_+ = 0.50$ ($\Delta t_{\mathrm{SCE}} = 2.5\,\mathrm{s}$): $\Delta\mathrm{FA} = +20.2\% / +14.2\%$, $\Delta\mathrm{CSA} = -47.7\% / -50.4\%$, $\Delta^2\ln L = -0.052$ (vs $+0.035$ at $5\,\mathrm{s}$).
- Dry bin-count convergence ($\mathrm{RH}_+ = 0.10$, $K = 36 \to 48 \to 64 \to 96$): at $a_2 = 32$, $L_{00} = 35.8\,\mathrm{g\,m}^{-2}$ is invariant to $0.1\,\mathrm{g\,m}^{-2}$, $\Delta\mathrm{FA}$ shifts by $\le 0.8$ percentage points ($-27.0\%/-7.8\%$ at $K=48$ vs $-26.9\%/-7.0\%$ at $K=96$), and $\Delta\mathrm{CSA}$ stays $+27.7\%/+61.2\%$ vs $+26.6\%/+61.1\%$; at $a_2 = 16$, $L_{00} = 75.7 \to 75.6\,\mathrm{g\,m}^{-2}$, $\Delta\mathrm{FA} = -23.9\%/+10.4\%$ vs $-23.8\%/+11.2\%$, and $\Delta\mathrm{CSA} = -14.4\%/+24.2\%$ vs $-15.2\%/+23.8\%$.
- Discrete flux-form conservation (`verify_theorems_and_budgets.py`): because $h$ is updated before $(q_t, \theta_l)$ in `run_coupled_mbl`, the discrete column total-water and enthalpy budgets close to machine precision ($\text{rel. err.} = 2.68 \times 10^{-15}$ for $\rho_0 h q_t$ and $2.79 \times 10^{-17}$ for $\rho_0 c_p h \theta_l$ at $\Delta t_{\mathrm{MBL}} = 60\,\mathrm{s}$), and 30-min bimodal `kovetz_olund_step` integrations conserve total droplet mass to $9.64 \times 10^{-15}$ (Hall-like) and $4.82 \times 10^{-15}$ (Long 1974).

---

## 4. Main Results: JM-LWP vs Coupled Spectral-Bin MBL

### 4.1 Cloud-Top Humidity Sweep & Kernel Comparison (Theorem 3 Test)

Perturbation boxes: **JM-LWP** uses $N_f: 100 \to 400\,\mathrm{cm}^{-3}$, $N_c: 0.01 \to 0.40\,\mathrm{cm}^{-3}$, $h_{c0} = 340\,\mathrm{m}$ (wide FA: $50 \to 400$, default $a_2 = 32$, clip `[-1.25, +0.90]`); **SCE-MBL** uses $N_f: 180 \to 600\,\mathrm{cm}^{-3}$, $N_c: 0.005 \to 0.50\,\mathrm{cm}^{-3}$, $h_{c0} = 360\,\mathrm{m}$, $\Delta t_{\mathrm{SCE}} = 5\,\mathrm{s}$, default $a_2 = 32$. All responses are $\Delta L / L$ (%).

**Tier 1 JM-LWP:**

| $\mathrm{RH}_+$ | $L_{00}$ ($\text{g m}^{-2}$) | $\Delta\mathrm{FA}$ (lo / hi CSA) | $\Delta\mathrm{FA}$ (wide) | $\Delta\mathrm{CSA}$ (lo / hi FA) | $\Delta^2\ln L$ | $S_{\mathrm{albedo}}$ ($A=0.5$) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 22.8 | $-72.8\%$ / $-48.6\%$ | $-86.0\%$ | $+0.0\%$ / $+89.1\%$ | $+0.637$ | $-0.232$ |
| 0.20 | 35.4 | $-59.8\%$ / $-26.4\%$ | $-69.9\%$ | $-24.2\%$ / $+38.8\%$ | $+0.605$ | $-0.045$ |
| 0.40 | 104.5 | $+30.0\%$ / $+78.0\%$ | $+55.7\%$ | $-53.8\%$ / $-36.8\%$ | $+0.314$ | $+0.306$ |
| 0.50 | 117.9 | $+50.4\%$ / $+89.3\%$ | $+85.2\%$ | $-56.2\%$ / $-44.9\%$ | $+0.230$ | $+0.323$ |
| 0.60 | 110.4 | $+57.7\%$ / $+94.7\%$ | $+99.6\%$ | $-56.5\%$ / $-46.3\%$ | $+0.211$ | $+0.332$ |
| 0.80 | 107.0 | $+65.6\%$ / $+101.0\%$ | $+115.6\%$ | $-56.4\%$ / $-47.1\%$ | $+0.194$ | $+0.343$ |
| 0.90 | 105.5 | $+69.2\%$ / $+103.8\%$ | $+122.9\%$ | $-56.3\%$ / $-47.4\%$ | $+0.186$ | $+0.347$ |

**Tier 2 SCE-MBL (Hall-like $E(R,r)$ vs Long 1974, default $a_2 = 32$):**

| $\mathrm{RH}_+$ | Kernel | $L_{00}$ ($\text{g m}^{-2}$) | $\Delta\mathrm{FA}$ (lo / hi CSA) | $\Delta\mathrm{CSA}$ (lo / hi FA) | $\Delta^2\ln L$ |
|---:|---|---:|---:|---:|---:|
| 0.10 | Hall-like | 35.8 | $-27.0\%$ / $-7.8\%$ | $+27.7\%$ / $+61.2\%$ | $+0.233$ |
| 0.25 | Hall-like | 79.1 | $-22.9\%$ / $+9.4\%$ | $-12.0\%$ / $+24.9\%$ | $+0.350$ |
| 0.40 | Hall-like | 141.7 | $-6.8\%$ / $+40.0\%$ | $-35.9\%$ / $-3.7\%$ | $+0.407$ |
| 0.50 | Hall-like | 158.9 | $+19.7\%$ / $+54.5\%$ | $-35.7\%$ / $-17.0\%$ | $+0.255$ |
| 0.65 | Hall-like | 172.0 | $+61.7\%$ / $+66.9\%$ | $-34.1\%$ / $-31.9\%$ | $+0.032$ |
| 0.80 | Hall-like | 181.5 | $+99.5\%$ / $+74.8\%$ | $-32.5\%$ / $-40.9\%$ | $-0.132$ |
| 0.90 | Hall-like | 186.5 | $+114.9\%$ / $+78.1\%$ | $-31.8\%$ / $-43.5\%$ | $-0.188$ |
| 0.10 | Long (1974) | 36.2 | $-27.0\%$ / $-0.6\%$ | $+17.1\%$ / $+59.3\%$ | $+0.308$ |
| 0.50 | Long (1974) | 164.7 | $+15.1\%$ / $+19.1\%$ | $-47.0\%$ / $-45.1\%$ | $+0.035$ |
| 0.90 | Long (1974) | 195.5 | $+73.7\%$ / $+27.3\%$ | $-42.5\%$ / $-57.9\%$ | $-0.311$ |

In the higher-FA humid regime ($N_f: 350 \to 1000\,\mathrm{cm}^{-3}$, Hall-like, $\Delta t_{\mathrm{SCE}} = 5\,\mathrm{s}$), $\Delta^2\ln L$ remains **positive** even at $\mathrm{RH}_+ = 0.80$ ($+0.201$, $\Delta\mathrm{FA} = +29.3\% / +58.1\%$, $\Delta\mathrm{CSA} = -42.7\% / -29.9\%$) and $\mathrm{RH}_+ = 0.90$ ($+0.117$, $\Delta\mathrm{FA} = +44.6\% / +62.6\%$, $\Delta\mathrm{CSA} = -42.2\% / -35.0\%$).

### 4.2 Thickness Transition, Multi-Layer Column Check, and Ablations

- **JM-LWP phase diagram** (fixed cloud base $z_{b0} = 440\,\mathrm{m}$, $h_0 = 440 + h_{c0}$): $r_P(\mathrm{RH}_+ = 0.90)$ rises monotonically from $0.40$ ($h_{c0} = 160\,\mathrm{m}$) to $2.22$ ($h_{c0} = 480\,\mathrm{m}$); $\mathrm{RH}^*_{\mathrm{FA}}$ sits at $32\text{–}39\%$ ($39.3\%$ at $160\,\mathrm{m}$, minimum $32.3\%$ at $220\,\mathrm{m}$, edging back up to $38.1\%$ at $480\,\mathrm{m}$ because thicker clouds carry higher cloud-top $q_{l,\mathrm{ct}}$ enhancing NT86 buoyancy reversal). $\mathrm{RH}^*_{\mathrm{CSA}}(\mathrm{hiFA})$ sits at $23.4\text{–}31.6\%$; at low FA ($100\,\mathrm{cm}^{-3}$) and thick clouds ($h_{c0} \ge 400\,\mathrm{m}$), CSA remains negative down to $\mathrm{RH}_+ = 0.05$.
- **SCE-MBL thickness sweep** ($\mathrm{RH}_+ = 0.50$, $a_2 = 32$): $h_{c0} = 180 \to 480\,\mathrm{m}$ shifts $\Delta\mathrm{FA}$ monotonically from $-2.4\%$ (evaporation-controlled!) to $+39.5\%$ (precipitation-controlled!), and high-CSA $\Delta\mathrm{FA}$ from $+39.0\%$ to $+62.0\%$, with $\Delta^2\ln L$ positive throughout ($+0.354 \to +0.149$).
- **1D multi-layer vertical column** ($N_z = 4, 8, 12$, $K = 36, \Delta t_{\mathrm{SCE}} = 10\,\mathrm{s}$, $a_2 = 32$):
  - At $\mathrm{RH}_+ = 0.10$: $\Delta\mathrm{FA}$ stays $-25.4\% / -26.1\% / -26.4\%$, $\Delta\mathrm{CSA}$ stays $+5.3\% / +1.6\% / +1.2\%$ (high FA: $+20.1\% / +12.9\% / +10.4\%$), and $\Delta^2\ln L = +0.131 / +0.105 / +0.087$ (smoothly converging).
  - At $\mathrm{RH}_+ = 0.50$: $\Delta\mathrm{FA} = +21.8\% / +23.2\% / +18.2\%$, $\Delta\mathrm{CSA} = -19.0\% / -7.1\% / -1.8\%$ (high FA: $-12.5\% / -12.4\% / -10.5\%$), while $\Delta^2\ln L$ drops from $+0.077$ ($N_z=4$) to $-0.059$ ($N_z=8$) and $-0.092$ ($N_z=12$) because distributing the same coarse GCCN column flux through thinner adiabatic lower layers lowers upper-cloud collector growth relative to the 1-layer upper-cloud box (vertical-structure caveat).
- **Key Tier 2 ablations & sensitivities** ($\mathrm{RH}_+ = 0.10 / 0.50$, $a_2 = 32$ unless changed):
  - **No sedimentation–entrainment ($a_2 = 0$):** $\mathrm{RH}_+ = 0.10$ flips to $\Delta\mathrm{FA} = +51.9\%$, $\Delta\mathrm{CSA} = -40.7\%$; $\mathrm{RH}_+ = 0.50$ flips $\Delta^2\ln L$ to $-0.12$. Confirms sedimentation–entrainment is necessary for dry sign reversal in this framework.
  - **No Wood (2007) drizzle stabilization / no sub-cloud evaporation / exponential $\phi_{\mathrm{sed}}$ / diurnal-mean $F_0 = 45\,\mathrm{W\,m}^{-2}$ / $r_{g,c} = 1.6\text{–}3.2\,\mu\mathrm{m}$:** all preserve the dry opposite signs, $\mathrm{RH}_+$ reversal, and positive $\Delta^2\ln L$ at $\mathrm{RH}_+ = 0.10$ and $0.50$ (while $\Delta\theta_l = 10.5\,\mathrm{K}$ makes dry $\Delta\mathrm{CSA} = -8.1\%$, and $t_{\mathrm{end}} = 24\,\mathrm{h}$ drives $\mathrm{RH}_+ = 0.50$ into high-$L$ saturation where $\Delta^2\ln L = -0.00$).

### 4.3 Dependence on Evaporative Entrainment Coefficient $a_2$ and Calibration of $a_2 = 32$

The dry opposite-sign response at $\mathrm{RH}_+ = 10\%$ depends directly on the cloud-top evaporative enhancement coefficient $a_2$ (`results.json["tier2_a2_sweep_dry"]`, `results.json["tier1_a2_sweep"]`, Fig. 5b–c). Sweeping $a_2 \in [0, 40]$ in the spectral-bin model ($h_{c0} = 360\,\mathrm{m}$, Hall-like kernel, $\Delta t_{\mathrm{SCE}} = 5\,\mathrm{s}$):

| $a_2$ | $\mathrm{RH}_+ = 10\%$: $L_{00}$ ($\text{g m}^{-2}$) | $w_{e,00}$ (mm/s) | $\mathrm{RH}_+ = 10\%$: $\Delta\mathrm{FA}$ (lo / hi CSA) | $\mathrm{RH}_+ = 10\%$: $\Delta\mathrm{CSA}$ (lo / hi FA) | $\Delta^2\ln L$ (10%) | $\mathrm{RH}_+ = 90\%$: $\Delta\mathrm{FA}$ / $\Delta\mathrm{CSA}$ (lo bg) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 149.4 | 3.16 | $+51.9\%$ / $+65.1\%$ | $-40.7\%$ / $-35.6\%$ | $+0.083$ | $+121.4\%$ / $-31.9\%$ |
| 8.0 | 118.1 | 4.92 | $-14.3\%$ / $+32.2\%$ | $-35.4\%$ / $-0.4\%$ | $+0.433$ | $+119.7\%$ / $-31.8\%$ |
| 12.0 | 95.2 | 5.77 | $-21.0\%$ / $+19.9\%$ | $-26.0\%$ / $+12.2\%$ | $+0.417$ | — |
| **16.0** | **75.7** | **6.36** | **$-23.9\%$ / $+10.4\%$** | **$-14.4\%$ / $+24.2\%$** | **$+0.373$** | **$+118.0\%$ / $-31.8\%$** |
| 20.0 | 61.3 | 6.81 | $-25.5\%$ / $+3.3\%$ | $-2.7\%$ / $+34.8\%$ | $+0.326$ | — |
| 22.0 | 55.0 | 7.04 | $-25.5\%$ / $+0.3\%$ | $+3.5\%$ / $+39.4\%$ | $+0.298$ | — |
| **23.0** | **52.4** | **7.12** | **$-24.9\%$ / $-1.1\%$** | **$+6.1\%$ / $+39.6\%$** | **$+0.274$** | — |
| 24.0 | 50.5 | 7.16 | $-26.1\%$ / $-1.9\%$ | $+7.1\%$ / $+42.1\%$ | $+0.282$ | $+116.5\%$ / $-31.7\%$ |
| 28.0 | 41.7 | 7.48 | $-25.7\%$ / $-5.1\%$ | $+20.0\%$ / $+53.4\%$ | $+0.245$ | — |
| **32.0 (def.)** | **35.8** | **7.62** | **$-27.0\%$ / $-7.8\%$** | **$+27.7\%$ / $+61.2\%$** | **$+0.233$** | **$+114.9\%$ / $-31.8\%$** |
| 40.0 | 26.8 | 7.82 | $-26.3\%$ / $-9.4\%$ | $+45.5\%$ / $+79.0\%$ | $+0.207$ | $+113.5\%$ / $-31.8\%$ |

Key findings of the $a_2$ analysis:
- **Regime transition at $a_2 = 16$ vs $a_2 \ge 23$:** At $a_2 = 16$ and $\mathrm{RH}_+ = 10\%$, the spectral-bin model yields FA changes of **$-23.9\%$** (low CSA) and **$+10.4\%$** (high CSA) and CSA changes of **$-14.4\%$** (low FA) and **$+24.2\%$** (high FA). Thus **both modes lower LWP at the low background and both raise LWP at the high background**; across the full $\mathrm{RH}_+ \in [0.10, 0.90]$ sweep at $a_2 = 16$ (`results.json["tier2_a2_16_rh_sweep"]`), low-CSA FA reverses near $\mathrm{RH}_+ \approx 31\%$ ($-15.1\%$ at $25\%$ to $+21.5\%$ at $40\%$) and high-FA CSA reverses near $\approx 27\%$ ($+2.4\%$ at $25\%$ to $-19.4\%$ at $40\%$), while high-CSA FA remains positive ($\ge +10.4\%$) and low-FA CSA remains negative ($\le -14.4\%$) down to $\mathrm{RH}_+ = 10\%$. Thinning the initial cloud down to $h_{c0} = 220\,\mathrm{m}$ at $a_2 = 16$ still produces the same pattern ($L_{00} = 66.4\,\mathrm{g\,m}^{-2}$, FA $-21.6\%/+2.2\%$, CSA $-2.7\%/+26.8\%$). Simultaneous opposite signs across both backgrounds (FA $< 0$ at both low and high CSA; CSA $> 0$ at both low and high FA) emerge only for **$a_2 \ge 23$**. Both results are unchanged at finer $\Delta t_{\mathrm{SCE}} = 2.5\,\mathrm{s}$ ($a_2 = 16$: FA $-24.0\%/+11.1\%$, CSA $-15.0\%/+24.2\%$, $\Delta^2\ln L = +0.379$; $a_2 = 23$: FA $-24.9\%/-0.7\%$, CSA $+5.6\%/+39.6\%$, $\Delta^2\ln L = +0.279$). JM-LWP exhibits the same dry transition at $a_2 = 16$ ($h_{c0} = 340\,\mathrm{m}, h_0 = 800\,\mathrm{m}$: FA $-36.5\%/+6.6\%$, CSA $-36.2\%/+7.2\%$). By contrast, humid $\mathrm{RH}_+ = 90\%$ responses are nearly invariant across $a_2 \in [0, 40]$, and dry supermodularity ($\Delta^2\ln L > 0$) persists for all $a_2 \ge 8$.
- **Physical justification of $a_2 = 32$ (and its uncertainty):** The numeric value of $a_2$ is meaningful only jointly with the definition of the evaporative mixing factor $E$ and sedimentation damping $\phi_{\mathrm{sed}}$. In classical unsedimented closures $A = A_0(1 + a_{2,\mathrm{lit}} E_{\mathrm{lit}})$, Nicholls & Turton (1986) originally proposed $a_{2,\mathrm{NT}} = 60$ multiplying $E_{\mathrm{NT86}} = 1 - \Delta_m/\Delta_0 = 2\int_0^1 [\theta_{v,\mathrm{lin}}(\chi) - \theta_v(\chi)]/\Delta\theta_v\,d\chi$, while later LES and field studies (Grenier & Bretherton 2001; Stevens et al. 2003; Caldwell et al. 2005; Bretherton et al. 2007; Wood 2012) typically favor $a_{2,\mathrm{lit}} \approx 10\text{–}30$ (commonly $15$ multiplying $E_{\mathrm{NT86}}$ or $E_{\mathrm{GB01}} = L_v q_{l,\mathrm{ct}}/(c_p \Delta\theta_v)$). In our closure $A_{\mathrm{eff}} = A_0(1 + a_2 \phi_{\mathrm{sed}} E_{\mathrm{tot}})$, **two damping factors** already reduce the multiplier relative to unsedimented literature definitions: (1) $E_{\mathrm{tot}} = E_{\mathrm{rev}} + 0.6 E_{\mathrm{evap}}$ is smaller than $E_{\mathrm{NT86}}$ and $E_{\mathrm{GB01}}$ across all $\mathrm{RH}_+$, and (2) sedimentation $\phi_{\mathrm{sed}}(r_e = 10\,\mu\mathrm{m}) = 0.532$ (Beard 1976 in Tier 2; $0.582$ in JM-LWP) reduces the prefactor by $\sim 42\text{–}47\%$:

| $\mathrm{RH}_+$ | $E_{\mathrm{tot}}$ | $E_{\mathrm{NT86}}$ | $E_{\mathrm{GB01}}$ | $A_{\mathrm{eff}}/A_0$ ($a_2=32$, Beard $\phi=0.532$) | Equiv. unsedimented $a_{2,\mathrm{NT86}}$ ($a_2=32$ / $a_2=16$) | Equiv. unsedimented $a_{2,\mathrm{GB01}}$ ($a_2=32$ / $a_2=16$) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.1720 | 0.1942 | 0.2648 | 3.93 | **15.1** / 7.5 | **11.1** / 5.5 |
| 0.30 | 0.1159 | 0.1770 | 0.2485 | 2.97 | **11.2** / 5.6 | **7.9** / 4.0 |
| 0.50 | 0.0758 | 0.1587 | 0.2340 | 2.29 | **8.1** / 4.1 | **5.5** / 2.8 |
| 0.70 | 0.0586 | 0.1361 | 0.2212 | 2.00 | **7.3** / 3.7 | **4.5** / 2.3 |
| 0.90 | 0.0335 | 0.0995 | 0.2097 | 1.57 | **5.7** / 2.9 | **2.7** / 1.4 |

Thus, $a_2 = 32$ in our damped $\phi_{\mathrm{sed}} E_{\mathrm{tot}}$ closure matches the canonical unsedimented literature range ($a_{2,\mathrm{NT86}} = 15.1$ at $\mathrm{RH}_+ = 10\%$ and $8.1$ at $50\%$ at $h_{c0}=340\,\mathrm{m}$, or $15.5$ and $8.0$ at Tier 2's initial $h_{c0}=360\,\mathrm{m}$; $16.5$ and $8.9$ with JM-LWP's $\phi_{\mathrm{sed}} = 0.582$) and produces 12-h coupled entrainment velocities $w_e = 7.62, 5.42, 3.67\,\mathrm{mm\,s}^{-1}$ at $\mathrm{RH}_+ = 10\%, 50\%, 90\%$—within observed subtropical marine stratocumulus values ($3\text{–}9\,\mathrm{mm\,s}^{-1}$; Wood 2012). Integrating the **0–12 h dynamic time-average** directly inside `run_coupled_mbl` confirms this calibration across the full cloud evolution:
- At default $a_2 = 32$: $\langle A_{\mathrm{eff}}/A_0 \rangle = 3.15$ ($\mathrm{RH}_+ = 10\%$), $1.96$ ($50\%$), $1.32$ ($90\%$); $\langle \phi_{\mathrm{sed}} \rangle = 0.537, 0.316, 0.249$; dynamic $\langle a_{2,\mathrm{NT86}}^{\mathrm{eff}} \rangle = \mathbf{15.2}$ ($10\%$), $\mathbf{4.6}$ ($50\%$), $\mathbf{2.4}$ ($90\%$).
- At $a_2 = 16$: $\langle A_{\mathrm{eff}}/A_0 \rangle = 2.28, 1.46, 1.16$; dynamic $\langle a_{2,\mathrm{NT86}}^{\mathrm{eff}} \rangle = 6.9$ ($10\%$), $2.2$ ($50\%$), $1.2$ ($90\%$), leaving the dry cloud thick enough ($L_{00} = 75.7\,\mathrm{g\,m}^{-2}$) that GCCN precipitation still competes with sedimentation–entrainment.
- **Direct textbook $E_{\mathrm{NT86}}$ check (`use_nt86_integral=True` in `process_model.py`, $\mathrm{RH}_+ = 10\%$):** Replacing $E_{\mathrm{tot}} = E_{\mathrm{rev}} + 0.6 E_{\mathrm{evap}}$ with the exact textbook Nicholls–Turton integral $E_{\mathrm{NT86}} = 1 - \Delta_m/\Delta_0$ directly in the coupled spectral-bin MBL gives at $a_{2,\mathrm{NT}} = 15$: FA $-24.4\% / +7.8\%$, CSA $-10.3\% / +27.8\%$ ($\langle A/A_0\rangle = 2.34$, still same-sign per background because $\phi_{\mathrm{sed}}$ damps the prefactor by $\sim 46\%$); strict opposite signs emerge at $a_{2,\mathrm{NT}} \ge 20$ ($a_{2,\mathrm{NT}} = 20$: FA $-26.0\%/-1.2\%$, CSA $+6.2\%/+41.8\%$), and $a_{2,\mathrm{NT}} = 30$ ($\langle A/A_0\rangle = 3.23$, FA $-26.5\%/-8.6\%$, CSA $+34.5\%/+67.3\%$) closely matches our default $a_2 = 32$ with $E_{\mathrm{tot}}$ ($\langle A/A_0\rangle = 3.15$)—within the modern $10\text{–}30$ observational/LES range and half of Nicholls & Turton's (1986) original $60$.
- **Robustness of the dry $a_2$ boundary across $\phi_{\mathrm{sed}}$, $v_0$, and $N_z = 8$ ($\mathrm{RH}_+ = 10\%$):** Under Bretherton et al. (2007)'s exponential $\phi_{\mathrm{sed}} = e^{-v_t/v_0}$, $a_2 = 16$ still produces same-sign responses per background (FA $-39.6\%/+15.7\%$, CSA $-18.5\%/+56.3\%$) and strict opposite signs emerge by $a_2 = 24$ (FA $-42.2\%/-4.9\%$, CSA $+18.8\%/+95.6\%$). Varying $v_0 \in \{0.008, 0.014, 0.022\}\,\mathrm{m\,s}^{-1}$ keeps $a_2 = 16$ same-sign per background (FA $-28.1\%/+21.1\%$ to $-18.6\%/+6.0\%$, CSA $-25.8\%/+25.0\%$ to $-8.9\%/+18.7\%$) and $a_2 = 32$ strictly opposite-sign everywhere (FA $-36.2\%/-3.4\%$ to $-20.2\%/-6.5\%$, CSA $+14.2\%/+72.9\%$ to $+27.2\%/+49.1\%$). In the 1D multi-layer column ($N_z = 8$), $a_2 = 16$ makes both modes lower LWP (FA $-22.9\%/-14.1\%$, CSA $-11.3\%/-1.2\%$), $a_2 = 24$ gives CSA $-4.6\%/+5.6\%$, and $a_2 = 32$ restores strict opposite signs (FA $-26.1\%/-18.0\%$, CSA $+1.6\%/+12.9\%$).

- **Physical 12-h moisture-budget explanation (`verify_theorems_and_budgets.py`, $\mathrm{RH}_+ = 10\%$):** Integrating the mixed-layer fluxes over 12 h explains the sign flip cleanly. At $a_2 = 16$, adding CSA at low FA reduces entrainment drying by $0.573\,\mathrm{mm}$ ($2.351 \to 1.778\,\mathrm{mm}$), but because the baseline cloud stays thick ($75.7\,\mathrm{g\,m}^{-2}$), CSA generates $0.320\,\mathrm{mm}$ of surface rain (vs $0.010\,\mathrm{mm}$, removing water and warming $\theta_l$) and shallows the MBL top $h$ by $67\,\mathrm{m}$ ($941 \to 874\,\mathrm{m}$), netting $-14.4\%$ LWP; adding FA at high CSA then cuts rain from $0.320$ to $0.112\,\mathrm{mm}$ and deepens $h$ by $46\,\mathrm{m}$, netting $+10.4\%$. At $a_2 = 32$, stronger drying thins the cloud ($35.8\,\mathrm{g\,m}^{-2}$), cutting GCCN rain to $0.214\,\mathrm{mm}$ while CSA cuts entrainment drying by $0.652\,\mathrm{mm}$ ($2.930 \to 2.278\,\mathrm{mm}$), so reduced entrainment drying wins ($+27.7\%$), and adding FA at high CSA increases entrainment drying by $0.372\,\mathrm{mm}$ vs $-0.132\,\mathrm{mm}$ rain suppression, netting $-7.8\%$.

- **Hydrodynamic small-drop deflection cutoff sensitivity (`verify_theorems_and_budgets.py`, $r_{50} \pm 2\,\mu\mathrm{m}$):** Shifting the Hall-like collision barrier $r_{50}$ by $-2, 0, +2\,\mu\mathrm{m}$ directly corroborates Theorem 3 at $\mathrm{RH}_+ = 50\%$ ($a_2 = 32$), where supermodularity increases monotonically with barrier strength ($\Delta^2\ln L = +0.117 \to +0.255 \to +0.332$). At dry $\mathrm{RH}_+ = 10\%$, weakening the barrier ($-2\,\mu\mathrm{m}$) enhances dry GCCN rain (deepening $a_2 = 16$'s same-sign-per-background pattern to FA $-24.4\%/+21.5\%$, CSA $-26.1\%/+18.7\%$ and pushing $a_2 = 32$ high-CSA FA to $+0.2\%$), whereas strengthening the barrier ($+2\,\mu\mathrm{m}$) suppresses dry GCCN rain (moving $a_2 = 16$ close to opposite signs, FA $-23.6\%/-3.1\%$, CSA $-1.5\%/+24.9\%$, and strengthening $a_2 = 32$ to FA $-26.8\%/-11.7\%$, CSA $+33.0\%/+60.3\%$). Thus the dry opposite-sign boundary depends jointly on cloud-top evaporative entrainment ($a_2$) and the small-drop collision barrier ($r_{50}$).

Because cloud-top evaporative entrainment efficiency carries genuine factor-of-two uncertainty across observational and LES studies, the dry opposite-sign result must nonetheless be stated as **conditional on $a_2 \ge 23$** in our $\phi_{\mathrm{sed}} E_{\mathrm{tot}}$ closure (or $a_{2,\mathrm{NT}} \ge 20$ using textbook $\phi_{\mathrm{sed}} E_{\mathrm{NT86}}$).

### 4.4 Diagnostic Figures

- [fig1_rh_responses_and_crossmode.png](file://figs/fig1_rh_responses_and_crossmode.png): FA, CSA, and cross-mode $\Delta^2\ln L$ vs $\mathrm{RH}_+$ (JM-LWP vs SCE-MBL Hall-like vs Long 1974, default $a_2 = 32$).
- [fig2_phase_diagram_rh_hc.png](file://figs/fig2_phase_diagram_rh_hc.png): 2D $(\mathrm{RH}_+, h_{c0})$ phase diagrams with zero-crossing contours.
- [fig3_nonmonotonic_and_susceptibility.png](file://figs/fig3_nonmonotonic_and_susceptibility.png): Non-monotonic inverted-V $L(N_f)$ transition at intermediate $\mathrm{RH}_+ = 35\%$ (matching Liu et al. 2026) vs HGF24, and albedo susceptibility $S(\mathrm{RH}_+)$ (HGF24 Eq. 1) flipping from $-0.23$ (dry brightening reversal) to $+0.35$ (humid amplification).
- [fig4_convergence.png](file://figs/fig4_convergence.png): Golovin validation, monotonic $K = 24 \to 96$ convergence, and $\Delta t_{\mathrm{SCE}} / \Delta t_{\mathrm{MBL}}$ convergence.
- [fig5_clip_and_a2_sensitivity.png](file://figs/fig5_clip_and_a2_sensitivity.png): Eq. (5) active-clip audit (`rel_shift` clipped vs unclipped) and SCE-MBL dry/humid LWP responses across $a_2 \in [0, 40]$ highlighting $a_2 = 16$ vs $a_2 \ge 23$ and default $a_2 = 32$.

---

## 5. Quantitative Comparison to Liu et al. (2025, 2026) & Honest Discrepancies

| Observable Target (Liu 2025/2026) | JM-LWP (Tier 1) | SCE-MBL (Tier 2, Hall-like) | Assessment |
|---|---|---|---|
| Fixed $L, \mathrm{CSA}$, FA $\uparrow$: $r_e \downarrow \sim 40\%$, rain $\downarrow \sim 1/4$ | $N_f: 100 \to 450$: $r_e: 12.2 \to 7.7\,\mu\mathrm{m}$ ($-36.9\%$), $P: 0.61 \to 0.045\,\mathrm{mm/d}$ ($0.074\times$) | $r_e \propto N_d^{-1/3}$ ($-37\%$ to $-45\%$); $P$ suppressed strongly | $r_e$ matches; rain suppression stronger than $1/4$ when moving from clean to polluted |
| Dry ($\mathrm{RH}_+ < 20\%$): FA $\sim -15\%$, CSA $\sim +8\%$ | $\mathrm{RH}_+=0.10$ ($a_2=32$): FA $-72.8\%$ (hi CSA $-48.6\%$), CSA $+0.0\%$ (hi FA $+89.1\%$); lower clip `-1.0/-1.25/-2.0` shifts low-FA CSA $-14.8\% / +0.0\% / +11.3\%$; $a_2=16$: FA $-36.5\%/+6.6\%$, CSA $-36.2\%/+7.2\%$ | $\mathrm{RH}_+=0.10$ ($a_2=32$): FA $-27.0\%$ (hi CSA $-7.8\%$), CSA $+27.7\%$ (hi FA $+61.2\%$; $N_z=8$: $+1.6\%/+12.9\%$); **$a_2=16$: FA $-23.9\%/+10.4\%$, CSA $-14.4\%/+24.2\%$** (requires $a_2 \ge 23$ for strict opposite signs) | **Conditional opposite signs** ($a_2 \ge 23$ in Tier 2); JM-LWP overshoots FA magnitude and low-FA CSA sign depends on Eq. (5) lower bound and $a_2$ |
| Humid ($\mathrm{RH}_+ > 80\%$): FA $> 2\times$, CSA $\sim 0.5\times$ | $\mathrm{RH}_+=0.90$: FA $+69.2\% / +103.8\%$ (wide $+122.9\%$), CSA $-56.3\% / -47.4\%$ (base state sits on Eq. (5) `+0.90` clip; robust across `+0.60` to `+1.50`) | $\mathrm{RH}_+=0.90$: FA $+114.9\% / +78.1\%$, CSA $-31.8\% / -43.5\%$ (nearly invariant across $a_2 \in [0, 40]$) | **Quantitative match** (doubling FA, roughly halving CSA); robust to $a_2$ and upper-clip variation |
| Sign reversal $\mathrm{RH}_+ \approx 40\text{–}60\%$ (Liu 2026: $35\text{–}70\%$ non-monotonic) | $\mathrm{RH}^*_{\mathrm{FA}} = 32\text{–}39\%$ ($35.1\%$ at $h_0=800\,\mathrm{m}$), $\mathrm{RH}^*_{\mathrm{CSA}}(\mathrm{loFA}) = 11.3\text{–}13.9\%$ ($10.0\%$ at $h_0=800\,\mathrm{m}$, `None` for $h_{c0}\ge 400\,\mathrm{m}$ or `lo=-1.0`), $\mathrm{RH}^*_{\mathrm{CSA}}(\mathrm{hiFA}) = 23\text{–}32\%$; non-monotonic $L(N_f)$ at $35\%$ | FA reverses $\sim 42\%$; CSA reverses $\sim 20\%$ (lo FA) / $\sim 38\%$ (hi FA) at $a_2=32$ | FA reversal matches closely; **JM-LWP low-FA CSA reverses ~26–30% drier than Liu 2025** (~15–20% drier for high-FA JM-LWP & low-FA SCE-MBL) |
| Thin evap-controlled, thick precip-controlled | $r_P(0.90): 0.40$ ($160\,\mathrm{m}$) $\to 2.22$ ($480\,\mathrm{m}$) | $\mathrm{RH}_+=0.50$: $\Delta\mathrm{FA}$ flips $-2.4\%$ ($180\,\mathrm{m}$) $\to +39.5\%$ ($480\,\mathrm{m}$) | **Qualitative & causal match** |
| High CSA strengthens $+\Delta\mathrm{FA}$; high FA weakens $-\Delta\mathrm{CSA}$ | $\Delta^2\ln L = +0.186$ to $+0.637$ across all $\mathrm{RH}_+$ | $+0.233$ ($\mathrm{RH}_+=0.10$), $+0.255$ ($0.50$); $+0.117$ at high FA ($0.90$); flips negative only at clean thick humid limit & $N_z=8\text{–}12$ ($\mathrm{RH}_+=0.50$) | **Matches in transition & polluted humid regimes**; reveals falsifiable regime limit |

---

## 6. Scope, Assumptions, Proposed 3D LES Protocol, and Weakest Step

- **Scope & Assumptions:** Well-mixed, non-decoupled subtropical stratocumulus under prescribed nocturnal/diurnal-mean radiation, constant surface wind & SST, unimodal-fine + lognormal-coarse ($r_{\mathrm{dry}} \ge 1\,\mu\mathrm{m}$) aerosol spectra, spherical drops, no cloud-fraction breakup (closed-to-open-cell transition), no aerosol precipitation scavenging feedback ($N_f, N_c$ fixed during each run), no interactive solar absorption by biomass-burning aerosols (important over the real SE Atlantic), and no full 3D turbulent eddies.
- **Proposed 3D LES Benchmark Protocol:** Run DYCOMS-II RF02 (Ackerman et al. 2009) in a bin-microphysics or Lagrangian-superdroplet LES (e.g., SAM/MicroHH/PySDM, $\Delta z = 5\,\mathrm{m}$) across $N_f \in \{50, 180, 600\}\,\mathrm{cm}^{-3} \times N_c \in \{0.005, 0.05, 0.50\}\,\mathrm{cm}^{-3} \times \mathrm{RH}_+ \in \{0.10, 0.35, 0.50, 0.70, 0.90\} \times h_{c0} \in \{200, 350, 500\}\,\mathrm{m}$ (135 runs, 12–24 h) to test our three sharp predictions: (i) distinct $\mathrm{RH}^*_{\mathrm{FA}}$ vs $\mathrm{RH}^*_{\mathrm{CSA}}$, (ii) supermodular $\Delta^2\ln L > 0$ requiring Hall (1980) small-drop deflection cutoff rather than Long (1974), and (iii) high-RH clean-cloud cross-mode sign reversal and the effective dry-regime entrainment enhancement strength (replacing the parameterized $a_2$).
- **Weakest Step:** The parameterization and causal verification rely on a **1D well-mixed boundary-layer representation with parameterized cloud-top evaporative entrainment ($a_2$), active base-state exponent clips in JM-LWP Eq. (5), and an analytical Hall-like collision efficiency $E(R, r)$** rather than full 3D turbulence-resolving LES with tabulated Hall (1980)/DNS collision efficiencies, interactive decoupling/open-cell cloud-fraction breakup, and aerosol scavenging. Consequently, exact dry-regime signs and thresholds carry structural uncertainty—most notably the requirement $a_2 \ge 23$ for simultaneous dry opposite signs in the spectral-bin model ($a_2 = 16$ gives same-sign responses at each fixed background), the dependence of JM-LWP's dry low-FA CSA sign on the Eq. (5) lower bound (`-14.8%` to `+11.3%`) and humid base state on the `+0.90` upper bound, low-FA $\mathrm{RH}^*_{\mathrm{CSA}}$, and the 1D multi-layer column ($N_z = 8\text{–}12$) shift of $\Delta^2\ln L$ to $-0.059 / -0.092$ at $\mathrm{RH}_+ = 0.50$.

## 7. Reproduction Command

```bash
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B run_experiments.py
python3 -B verify_theorems_and_budgets.py
```

Outputs: `data/results.json`, `data/verification_theorems_budgets.json`, and `figs/fig{1..5}_*.png` (~10.9 min + ~1 min on 1 CPU core, $< 200\,\mathrm{MB}$ RAM).
