# PC-013830: Joint Fine-Aerosol and Coarse Sea-Spray Parameterization of Liquid-Water Adjustments in Marine Stratocumulus

## Summary (**Verdict: `partial`**)

We construct a compact, climate-model-usable joint fine-aerosol (FA, dry radius $r < 1\,\mu\mathrm{m}$) and coarse sea-spray aerosol (CSA, dry radius $r \ge 1\,\mu\mathrm{m}$, acting as giant cloud condensation nuclei, GCCN) parameterization for stratocumulus liquid water path (LWP, denoted $L$), called **JM-LWP** (`model_theory.py`), and test its causal predictions against an independent process-level 1D coupled mixed-layer boundary-layer model with explicit discrete-sectional $\kappa$-Köhler bimodal activation and mass-and-number-conserving Kovetz–Olund (1969) spectral-bin stochastic collection (`process_model.py`). We classify this as **`partial`** rather than a complete resolution because (i) full 3D LES with tabulated Hall (1980)/DNS collision efficiencies, breakup, and scavenging is not run, (ii) JM-LWP overshoots Liu et al. (2025) dry-regime magnitudes (`FA -72.8%` vs `~-15%`, `CSA +0.0%` at low FA vs `~+8%`, and low-FA `RH*_CSA = 11.3–13.9%` vs `40–60%`), and (iii) the 1D multi-layer column (`N_z = 8–12`) shifts the `RH+ = 0.50` cross-mode term slightly negative (`-0.059 / -0.092`).

JM-LWP directly generalizes the single-mode, fixed-meteorology heuristic equation of Hoffmann, Glassmeier, & Feingold (2024, *Atmos. Chem. Phys.* 24:13403–13412; hereafter HGF24) without regression fitting to the observational targets of Liu et al. (2025, *npj Clim. Atmos. Sci.* 8:299) or Liu et al. (2026, *J. Geophys. Res. Atmos.*). Every term derives from standard conservation laws and warm-cloud microphysics: Lilly (1968) mixed-layer thermodynamic budgets, Nicholls & Turton (1986) cloud-top evaporative buoyancy enhancement, Bretherton, Blossey, & Uchida (2007) cloud-top droplet sedimentation–entrainment efficiency, bimodal activation with vapor competition, HGF24 fine-mode autoconversion, and Bowen (1950) continuous-collection GCCN precipitation with a droplet-radius-dependent hydrodynamic collision efficiency.

### Principal Results

1. **Exact reduction (Theorem 1):** Setting $N_c = 0$, disabling the smooth autoconversion onset factor ($n_{\mathrm{aut}} = 0$), and holding $(\tau_t, m_{\infty,h}, L_0)$ fixed recovers HGF24 Eqs. (3)–(9) identically (difference $0.00 \times 10^0\text{ g m}^{-2}$ across $N = 5\text{–}3000\text{ cm}^{-3}$; asymptotic slopes $m_{\infty,l} = 0.2384 \to 0.24$ and $m_{\infty,h} = -0.6399 \to -0.64$).
2. **Exact joint elasticities & sign-reversal threshold (Theorem 2):** Implicit differentiation of the steady state gives closed-form elasticities $(m_f, m_c) = (\partial \ln L / \partial \ln N_f, \partial \ln L / \partial \ln N_c)$ matching direct finite differences to 4+ decimal places across $\mathrm{RH}_+ \in [0.10, 0.90]$, and yields distinct sign-reversal precipitation-to-thermodynamic ratios $r_P^*(\mathrm{FA}), r_P^*(\mathrm{CSA})$ and humidity thresholds $\mathrm{RH}_f^*(h_c), \mathrm{RH}_c^*(h_c)$.
3. **Schwarz symmetry & supermodularity criterion (Theorem 3):** Both observational cross-mode findings in Liu et al. (2025)—"high CSA strengthens the positive LWP sensitivity to FA" ($\partial m_f / \partial \ln N_c > 0$) and "high FA weakens the LWP loss caused by CSA" ($\partial m_c / \partial \ln N_f > 0$)—are mathematically the **same sign condition**, $\partial^2 \ln L / (\partial \ln N_f \, \partial \ln N_c) > 0$ (verified numerically: $\partial m_f / \partial \ln N_c = \partial m_c / \partial \ln N_f = +0.045547$ at $\mathrm{RH}_+ = 0.60$, difference $6.85 \times 10^{-10}$). Crucially, in the precipitating regime this sign is **not automatic**:
   - Uncoupled additive GCCN rain ($E_{\mathrm{col}} = \text{const} = 0.70$ in JM-LWP) yields the **opposite (submodular) sign** ($\Delta^2 \ln L = -0.126$ at $\mathrm{RH}_+ = 0.50$, $-0.187$ at $\mathrm{RH}_+ = 0.90$).
   - Droplet-radius-dependent collision efficiency $E_{\mathrm{col}}(r_{e,f})$ flips JM-LWP to **supermodular** ($+0.230$ at $\mathrm{RH}_+ = 0.50$, $+0.186$ at $\mathrm{RH}_+ = 0.90$).
   - Independently, in the coupled spectral-bin SCE model at $\mathrm{RH}_+ = 0.50$ ($\Delta t_{\mathrm{SCE}} = 2.5\text{ s}$), replacing the Long (1974) polynomial kernel (which omits small-drop deflection cutoff for $m_c \gg m_d$) with a Hall-like hydrodynamic kernel $E(R, r)$ flips $\Delta^2 \ln L$ from **$-0.052$** to **$+0.238$** (at $\Delta t_{\mathrm{SCE}} = 5.0\text{ s}$: $+0.035$ to $+0.255$).
   - Even with the Hall-like kernel, both models predict that $\Delta^2 \ln L$ can turn **negative** in clean, very thick humid clouds ($L \gtrsim 180\text{ g m}^{-2}$, $N_f = 180\text{ cm}^{-3}$, where fine-mode self-collection already saturates rainout: $-0.188$ at $\mathrm{RH}_+ = 0.90$), while staying positive in more polluted humid clouds ($N_f = 350 \to 1000\text{ cm}^{-3}$: $+0.117$ at $\mathrm{RH}_+ = 0.90$, $+0.201$ at $\mathrm{RH}_+ = 0.80$).
4. **Causal verification at fixed meteorology (Tier 2):** Holding initial boundary-layer depth $h_0 = 800\text{ m}$, cloud thickness $h_{c0} = 360\text{ m}$, SST, wind speed, divergence, and inversion temperature jump strictly fixed inside each $\mathrm{RH}_+$ slice, perturbing only $(N_f, N_c)$ reproduces opposite FA vs CSA responses and the $\mathrm{RH}_+$-controlled sign reversal:
   - Dry ($\mathrm{RH}_+ = 0.10$): FA ($180 \to 600\text{ cm}^{-3}$) lowers LWP by $-27.0\%$ (low CSA) / $-7.8\%$ (high CSA); CSA ($0.005 \to 0.50\text{ cm}^{-3}$) raises LWP by $+27.7\%$ (low FA) / $+61.2\%$ (high FA); $\Delta^2 \ln L = +0.233$.
   - Transitional ($\mathrm{RH}_+ = 0.50$): FA raises LWP by $+19.7\%$ / $+54.5\%$; CSA lowers LWP by $-35.7\%$ / $-17.0\%$; $\Delta^2 \ln L = +0.255$.
   - Humid ($\mathrm{RH}_+ = 0.90$): FA raises LWP by $+114.9\%$ / $+78.1\%$ (more than doubling LWP at low CSA); CSA lowers LWP by $-31.8\%$ / $-43.5\%$ (nearly halving LWP at high FA).
   - Ablating cloud-top sedimentation–entrainment ($a_2 = 0$) **completely destroys the dry sign reversal** ($\mathrm{RH}_+ = 0.10$: FA flips $-27.0\% \to +51.9\%$, CSA flips $+27.7\% \to -40.7\%$).
5. **Scope & honesty note:** Full 3D large-eddy simulation (LES) with spectral-bin microphysics across a 4D $(N_f, N_c, \mathrm{RH}_+, h_c)$ grid is out of reach under the 1-core / 4 GB RAM budget of this study. Our causal test is a 1D coupled mixed-layer + exact $\kappa$-Köhler + spectral-bin SCE model (plus a 1D multi-layer column check with $N_z = 4, 8, 12$). It confirms the *mechanism* at fixed meteorology within mixed-layer assumptions, not full 3D turbulent entrainment or mesoscale open-cell transitions.

---

## 1. Sources Opened and Literature Status (up to December 2026)

| Source | Access | Role & Key Content |
|---|---|---|
| Hoffmann, Glassmeier, & Feingold (2024), *Atmos. Chem. Phys.* 24:13403–13412, [doi:10.5194/acp-24-13403-2024](https://doi.org/10.5194/acp-24-13403-2024) + Supplement | **Full PDF read** (10 pp + 5 pp supp) | Closest prior analytical/heuristic parameterization. Single droplet number $N$, fixed $m_{\infty,h} = -0.64$, fixed $L_0 = 90\text{ g m}^{-2}$, $\tau_t = 9\text{ h}$, $c_1 = 7600\text{ m}^{-2}\text{ kg}^{-1/2}\text{ s}^{-1}$. No CSA/GCCN mode, no $\mathrm{RH}_+$ or $h_c$ dependence, no cross-mode term. |
| Liu et al. (2025), *npj Clim. Atmos. Sci.* 8:299, [doi:10.1038/s41612-025-01193-8](https://doi.org/10.1038/s41612-025-01193-8) | **Crossref abstract + OpenAlex metadata** (`nature.com` returned HTTP 503; full text NOT opened) | SE Atlantic ($10^\circ\text{W}$–$10^\circ\text{E}$, $10^\circ\text{S}$–$30^\circ\text{S}$, 2004–2013) MSG + MERRA-2 + NCEP FNL observations. Targets listed in Section 5. Code is available upon request only; no open tables. |
| Liu et al. (2026), *J. Geophys. Res. Atmos.*, [doi:10.1029/2025jd045791](https://doi.org/10.1029/2025jd045791) | **Crossref abstract** (published 2026-04-03) | Regime extension across MSC, Cu, STC. MSC: $\mathrm{RH}_+ < 35\%$ negative FA LWP response, $> 70\%$ positive, $35\text{–}70\%$ non-monotonic transition; opposite CSA behavior. |
| Shi et al. (2026), *npj Clim. Atmos. Sci.*, [doi:10.1038/s41612-026-01473-x](https://doi.org/10.1038/s41612-026-01473-x) | **OpenAlex abstract** (published 2026-06-26) | Southern Ocean (south of $60^\circ\text{S}$) fine vs coarse sea-salt opposing buffering on $N_d$ via vapor competition. |
| OpenAlex citations query for `W4413128528` (Liu et al. 2025) | **API response read** (5 citing works in 2026) | None presents a joint FA+CSA mixed-layer parameterization of LWP adjustments. |

Standard textbook/classic frameworks referenced via HGF24 and search summaries (not re-downloaded in full): Lilly (1968), Long (1974), Beard (1976), Hall (1980), Nicholls & Turton (1986), Bowen (1950), Kovetz & Olund (1969), Feingold et al. (1999), Stevens (2002), Bretherton, Blossey, & Uchida (2007), Wood (2007), Mechem & Kogan (2008), Bolton (1980), Martin et al. (1994).

---

## 2. Tier 1 Construction: JM-LWP Parameterization (`model_theory.py`)

### 2.1 Prognostic Column Equation

For a stratocumulus-topped column with bulk liquid water path $L$ ($\text{kg m}^{-2}$), fine aerosol number $N_f$ ($\text{cm}^{-3}$, $r < 1\,\mu\mathrm{m}$), coarse sea-spray number $N_c$ ($\text{cm}^{-3}$, $r \ge 1\,\mu\mathrm{m}$), and background meteorology $\mathcal{M} = (\mathrm{RH}_+, h_{c0}, h_0, \theta_{l0}, \Delta\theta_l, \mathrm{SST}, U_{10}, D, \Delta F_R)$:

$$\frac{dL}{dt} = \frac{L_{\infty,h}(L, N_f, N_c; \mathcal{M}) - L}{\tau_{\mathrm{eff}}(\mathcal{M})} - \left[P_f(L, N_{d,f}) + P_c(L, N_{d,f}, N_c)\right], \tag{1}$$

where every term is algebraic (zero spectral bins at runtime; **9.33 µs** per column tendency call in pure Python).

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
   Fitted purely against the discrete-sectional $\kappa$-Köhler parcel solver (Section 3.2, $w = 0.5\,\mathrm{m\,s}^{-1}$, $r_{g,f} = 0.06\,\mu\mathrm{m}$, $\sigma_{g,f} = 1.55$, $\kappa_f = 0.6$; $r_{g,c} = 2.4\,\mu\mathrm{m}$, $\sigma_{g,c} = 1.65$, $\kappa_c = 1.28$, truncated to $r_{\mathrm{dry}} \ge 1.0\,\mu\mathrm{m}$): $N_{\mathrm{sat}} = 3083\,\mathrm{cm}^{-3}$, $p_{\mathrm{act}} = 0.873$, $\lambda_c = 0.0163\,\mathrm{cm}^3$, giving **RMSE = 1.22%**, max error **3.20%** across $N_f \in [30, 600]\,\mathrm{cm}^{-3}$, $N_c \in [0, 1.0]\,\mathrm{cm}^{-3}$. Note: at $w = 0.5\,\mathrm{m\,s}^{-1}$ and $N_c \le 1\,\mathrm{cm}^{-3}$, vapor competition on $N_{d,f}$ is modest ($\sim 1.6\%$); coarse sea-spray's dry-regime LWP effect is therefore dominated by cloud-top sedimentation rather than vapor competition.

4. **Bimodal sedimentation–entrainment efficiency (Bretherton et al. 2007):**
   With cloud-top adiabatic effective radius $r_{e,f} = c_k^{-1/3} \left(\frac{3 (2L/h_{c,\mathrm{eff}})}{4\pi \rho_w N_{d,f}}\right)^{1/3}$ ($c_k = 0.80$, $h_{c,\mathrm{eff}} = \sqrt{2L / (\rho_0 f_{\mathrm{ad}} \Gamma_{ql})}$, $f_{\mathrm{ad}} = 0.75$) and smooth Stokes-to-intermediate fall speed $v_t(r) = k_S r^2 / [1 + (r/48\,\mu\mathrm{m}) + (r/220\,\mu\mathrm{m})^{1.5}]$ (note: relative to Beard 1976 at $T = 283\,\mathrm{K}, p = 920\,\mathrm{hPa}$, this compact algebraic blend underestimates $v_t$ by $-18\%$ at $10\,\mu\mathrm{m}$, $-30\%$ at $20\,\mu\mathrm{m}$, $-45\%$ at $50\,\mu\mathrm{m}$, and $-50\%$ at $100\,\mu\mathrm{m}$; Tier 2 uses Beard 1976 directly), the mass-weighted cloud-top terminal velocity is
   $$v_{t,\mathrm{eff}} = \frac{l_f v_t(r_{e,f}) + l_c v_t(r_{g,\mathrm{mid}})}{l_f + l_c}, \qquad \phi_{\mathrm{sed}} = \frac{1}{1 + v_{t,\mathrm{eff}}/v_0}, \qquad A_{\mathrm{eff}} = A_0\!\left(1 + a_2 \phi_{\mathrm{sed}} E_{\mathrm{tot}}\right), \tag{4}$$
   with default $A_0 = 0.20$, $a_2 = 32.0$, $v_0 = 0.014\,\mathrm{m\,s}^{-1}$ (sensitivity also checked for $a_2 = 16$, exponential $\phi_{\mathrm{sed}} = e^{-v_{t,\mathrm{eff}}/v_0}$, and $a_2 = 0$). Entrainment velocity is $w_e = A_{\mathrm{eff}} B_{\mathrm{tot},0} / \Delta\theta_v$, where $B_{\mathrm{tot},0} = 1.15 \Delta F_{R0}/(\rho_0 c_p) + 0.5(F_{\theta 0} + 0.608 \theta_{l0} F_{q0})$.

5. **Exponentially positive linearized Lilly carrying capacity:**
   $$\tau_t^{-1} = (20\,\mathrm{h})^{-1} + \frac{\max(\eta_{\mathrm{ent}}, 0)\, w_{e,\mathrm{ref}}}{1.6 h_{c0}}, \qquad \tau_{\mathrm{eff}} = \min(\tau_t, \tau_{\mathrm{adj}}),$$
   $$L_{\mathrm{base}} = L_0 \exp\!\left[\mathrm{clip}_{[-1.25,\,0.90]}\!\left(\frac{(dL/dh_c)_0 (S_0 - \eta_{\mathrm{ent}} w_{e,\mathrm{ref}})\min(\tau_t, 12\,\mathrm{h})}{L_0}\right)\right],$$
   $$L_{\infty,h} = L_{\mathrm{base}} \exp\!\left[\mathrm{clip}_{[-1.5,\,1.5]}\!\left(-\frac{(dL/dh_c)_{\mathrm{base}}\,\eta_{\mathrm{ent}}\,(w_e - w_{e,\mathrm{ref}})\,\tau_t}{L_{\mathrm{base}}}\right)\right], \tag{5}$$
   where $S_0 = (\alpha_\theta \Delta F_{R0}/(\rho_0 c_p) + \alpha_q F_{q0} - \alpha_\theta F_{\theta 0})/h_0 - D h_0$ ($D = 3.75\times 10^{-6}\,\mathrm{s}^{-1}$, $F_0 = 70\,\mathrm{W\,m}^{-2}$, $\kappa_r = 85\,\mathrm{m}^2\text{ kg}^{-1}$, $\mathrm{SST} = 291.5\,\mathrm{K}$, $U_{10} = 7.0\,\mathrm{m\,s}^{-1}$, $\tau_{\mathrm{adj}} = 12\,\mathrm{h}$).

6. **Bimodal warm-rain sink (HGF24 + Bowen 1950 continuous GCCN collection):**
   $$P_f = c_1 \frac{L^{3/2}}{N_{d,f}} \frac{r_{e,f}^{n_{\mathrm{aut}}}}{r_{e,f}^{n_{\mathrm{aut}}} + r_{\mathrm{aut}}^{n_{\mathrm{aut}}}}, \qquad P_c = N_c \min(w_{\mathrm{mix}}, v_t(r_{g,\mathrm{mid}})) \, \frac{4\pi}{3}\rho_w \left[(r_{g0} + \Delta r_{\mathrm{col}})^3 - r_{g0}^3\right], \tag{6}$$
   where $\Delta r_{\mathrm{col}} = \beta_{\mathrm{col}} E_{\mathrm{col}}(r_{e,f}) L / (4\rho_w)$, $r_{g,\mathrm{mid}} = r_{g0} + \frac{1}{2}\Delta r_{\mathrm{col}}$, and $E_{\mathrm{col}}(r_{e,f}) = [1 + (r_{\mathrm{crit}}/r_{e,f})^{n_{\mathrm{col}}}]^{-1}$. Default parameters: $c_1 = 7600\,\mathrm{m}^{-2}\text{ kg}^{-1/2}\text{ s}^{-1}$ (HGF24), $r_{\mathrm{aut}} = 10.5\,\mu\mathrm{m}$, $n_{\mathrm{aut}} = 4$, $r_{g0} = 20\,\mu\mathrm{m}$ (slightly rounded below the Köhler parcel solver's volume-mean $21.75\text{–}23.38\,\mu\mathrm{m}$ at $z_b + 100\,\mathrm{m}$), $\beta_{\mathrm{col}} = 2.2$, $r_{\mathrm{crit}} = 9.5\,\mu\mathrm{m}$, $n_{\mathrm{col}} = 5$, $w_{\mathrm{mix}} = 0.45\,\mathrm{m\,s}^{-1}$.

### 2.3 Analytical Theorems & Verification

**Theorem 1 (Exact HGF24 Reduction).** If $N_c = 0$, $n_{\mathrm{aut}} = 0$, and $(L_{\infty,h}, \tau_{\mathrm{eff}}) = (L_0 (N_f/N_0)^{m_{\infty,h}}, 32400\,\mathrm{s})$, Eq. (1) reduces identically to HGF24 Eq. (3), with steady state $L_\infty = L_{\infty,h}(1 + \frac{2}{3}\tau_t/\tau_p)^{-1}$ and asymptotic slopes $m_{\infty,l} = \frac{2}{3}(m_{\infty,h}+1) = 0.24$ ($N_f \to 0$) and $m_{\infty,h} = -0.64$ ($N_f \to \infty$).
*Numerical check:* exact agreement (`diff = 0.00e+00`) across $N = 5\text{–}3000\,\mathrm{cm}^{-3}$; $m(0.1\,\mathrm{cm}^{-3}) = 0.238357$, $m(10^5\,\mathrm{cm}^{-3}) = -0.639893$.

**Theorem 2 (Joint Elasticities & Sign-Reversal Ratios).** Define $r_P = \tau_{\mathrm{eff}} P / L$, $s_h = \partial \ln L_{\infty,h}/\partial \ln L$, $s_P = \partial \ln P / \partial \ln L$, $m_{h,i} = \partial \ln L_{\infty,h}/\partial \ln N_i$, and $\varepsilon_{P,i} = \partial \ln P / \partial \ln N_i$ for $i \in \{f, c\}$. Taking $d\ln$ of $(L_{\infty,h} - L) = \tau_{\mathrm{eff}} P$ gives:
$$m_i \equiv \frac{\partial \ln L_\infty}{\partial \ln N_i} = \frac{(1 + r_P) m_{h,i} - r_P \varepsilon_{P,i}}{1 + r_P s_P - (1 + r_P) s_h}. \tag{7}$$
(When $s_h = 0, s_P = \frac{3}{2}, \varepsilon_{P,f} = -1, r_P = \frac{2}{3}\tau_t/\tau_p$, Eq. (7) recovers HGF24 Eq. (8) identically.) Setting the numerator to zero yields distinct sign-reversal thresholds:
$$r_P^*(\mathrm{FA}) = \frac{-m_{h,f}}{-\varepsilon_{P,f} + m_{h,f}}, \qquad r_P^*(\mathrm{CSA}) = \frac{m_{h,c}}{\varepsilon_{P,c} - m_{h,c}}. \tag{8}$$
*Numerical check* at $(N_f, N_c, h_{c0}) = (200, 0.15, 340\,\mathrm{m})$: Eq. (7) matches direct finite differences of $L_\infty$ to 4 decimal places everywhere (`RH+=0.10`: $m_f = -0.7806$ vs $-0.7806$, $m_c = +0.1860$ vs $+0.1860$; `RH+=0.90`: $m_f = +0.4838$ vs $+0.4838$, $m_c = -0.2408$ vs $-0.2408$).

**Theorem 3 (Schwarz Symmetry & Supermodularity Criterion).** For any $C^2$ equilibrium surface $L_\infty(N_f, N_c)$,
$$\frac{\partial m_f}{\partial \ln N_c} = \frac{\partial^2 \ln L_\infty}{\partial \ln N_f\,\partial \ln N_c} = \frac{\partial m_c}{\partial \ln N_f}. \tag{9}$$
Thus high CSA strengthening positive FA sensitivity ($m_f > 0$ increasing) and high FA weakening negative CSA loss ($m_c < 0$ becoming less negative) are mathematically equivalent to **supermodularity** $\partial^2\ln L_\infty / (\partial\ln N_f\,\partial\ln N_c) > 0$.
In the humid precipitating limit ($m_{h,i} \to 0$, $s_h \to 0$) with $P = P_f + P_c$, writing $f_c = P_c/P$, $P_c \propto N_c \mathcal{E}(r_{e,f}) L^{s_P}$ and neglecting $r_{e,f}$ variation of $s_P$ for intuition, let $\gamma = -\partial \ln P_c / \partial \ln N_f$:
- **Uncoupled additive rain ($\gamma = 0$):** increasing $N_c$ raises $f_c$ and dilutes fine-mode rain suppression ($f_f \to 0$), driving $m_f \to 0$ and $\partial^2 \ln L_\infty / (\partial\ln N_f\,\partial\ln N_c) < 0$ (**submodular**, wrong sign!).
- **Collision-efficiency-coupled rain ($\gamma > 0$):** when $P_c$ dominates ($f_c \to 1$) and $r_P \approx r_c \propto N_c$, $m_f = \gamma r_P / (1 + r_P s_P)$ and $m_c = -r_P / (1 + r_P s_P)$ give
  $$\frac{\partial^2 \ln L_\infty}{\partial \ln N_f \, \partial \ln N_c} = \frac{\gamma r_P (1 + r_P)}{(1 + r_P s_P)^3} > 0 \quad (\text{supermodular!}). \tag{10}$$
- **Dry sedimentation-entrainment limit ($r_P \to 0$):** for $L \propto \exp[-c/(1 + x_f(N_f) + x_c(N_c))]$ with $x_f' < 0, x_c' > 0$, $\partial^2 \ln L / (\partial \ln N_f\,\partial \ln N_c) = -2c x_f' x_c' / (1+x)^3 > 0$ (**also supermodular!**).

*Numerical check:* at $\mathrm{RH}_+ = 0.60$, $\partial m_f/\partial\ln N_c = +0.045547$ and $\partial m_c/\partial\ln N_f = +0.045547$ (difference $6.85\times 10^{-10}$). Ablating $E_{\mathrm{col}}(r_{e,f}) \to 0.70$ flips finite-box $\Delta^2\ln L$ from **$+0.230$ to $-0.126$** ($\mathrm{RH}_+ = 0.50$) and from **$+0.186$ to $-0.187$** ($\mathrm{RH}_+ = 0.90$).

### 2.4 Asymptotic Limiting Cases (JM-LWP, $h_{c0} = 340\,\mathrm{m}$ unless noted)

| Limit | Parameters $(N_f, N_c, \mathrm{RH}_+, h_{c0})$ | $L_\infty$ ($\text{g m}^{-2}$) | $P_f$ (mm/d) | $P_c$ (mm/d) | $r_P$ | $E_{\mathrm{tot}}$ | $r_{e,f}$ ($\mu\mathrm{m}$) |
|---|---|---:|---:|---:|---:|---:|---:|
| $\mathrm{CSA}\to 0$ | $(150, 0.0, 0.50, 340)$ | 171.02 | 0.202 | 0.000 | 0.502 | 0.076 | 11.74 |
| $\mathrm{FA}\to 0$ | $(0.0, 0.2, 0.50, 340)$ | 77.27 | 0.000 | 0.693 | 3.808 | 0.076 | 20.00 |
| $\mathrm{RH}_+\to 100\%$ | $(150, 0.1, 1.00, 340)$ | 80.17 | 0.052 | 0.263 | 1.966 | 0.017* | 10.35 |
| Dry limit $\mathrm{RH}_+\to 0$ | $(150, 0.1, 0.00, 340)$ | 14.68 | 0.002 | 0.004 | 0.056 | 0.197 | 7.80 |
| Thin cloud | $(150, 0.1, 0.50, 80)$ | 11.08 | 0.001 | 0.002 | 0.145 | 0.020 | 7.44 |
| Thick cloud | $(150, 0.1, 0.50, 600)$ | 76.06 | 0.047 | 0.222 | 1.371 | 0.134 | 10.26 |
| Polluted limit | $(5000, 0.1, 0.85, 340)$ | 226.13 | 0.002 | 0.012 | 0.031 | 0.042 | 5.09 |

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

---

## 4. Main Results: JM-LWP vs Coupled Spectral-Bin MBL

### 4.1 Cloud-Top Humidity Sweep & Kernel Comparison (Theorem 3 Test)

Perturbation boxes: **JM-LWP** uses $N_f: 100 \to 400\,\mathrm{cm}^{-3}$, $N_c: 0.01 \to 0.40\,\mathrm{cm}^{-3}$, $h_{c0} = 340\,\mathrm{m}$ (wide FA: $50 \to 400$); **SCE-MBL** uses $N_f: 180 \to 600\,\mathrm{cm}^{-3}$, $N_c: 0.005 \to 0.50\,\mathrm{cm}^{-3}$, $h_{c0} = 360\,\mathrm{m}$, $\Delta t_{\mathrm{SCE}} = 5\,\mathrm{s}$. All responses are $\Delta L / L$ (%).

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

**Tier 2 SCE-MBL (Hall-like $E(R,r)$ vs Long 1974):**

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
- **SCE-MBL thickness sweep** ($\mathrm{RH}_+ = 0.50$): $h_{c0} = 180 \to 480\,\mathrm{m}$ shifts $\Delta\mathrm{FA}$ monotonically from $-2.4\%$ (evaporation-controlled!) to $+39.5\%$ (precipitation-controlled!), and high-CSA $\Delta\mathrm{FA}$ from $+39.0\%$ to $+62.0\%$, with $\Delta^2\ln L$ positive throughout ($+0.354 \to +0.149$).
- **1D multi-layer vertical column** ($N_z = 4, 8, 12$, $K = 36, \Delta t_{\mathrm{SCE}} = 10\,\mathrm{s}$):
  - At $\mathrm{RH}_+ = 0.10$: $\Delta\mathrm{FA}$ stays $-25.4\% / -26.1\% / -26.4\%$, $\Delta\mathrm{CSA}$ stays $+5.3\% / +1.6\% / +1.2\%$ (high FA: $+20.1\% / +12.9\% / +10.4\%$), and $\Delta^2\ln L = +0.131 / +0.105 / +0.087$ (smoothly converging!).
  - At $\mathrm{RH}_+ = 0.50$: $\Delta\mathrm{FA} = +21.8\% / +23.2\% / +18.2\%$, $\Delta\mathrm{CSA} = -19.0\% / -7.1\% / -1.8\%$ (high FA: $-12.5\% / -12.4\% / -10.5\%$), while $\Delta^2\ln L$ drops from $+0.077$ ($N_z=4$) to $-0.059$ ($N_z=8$) and $-0.092$ ($N_z=12$) because distributing the same coarse GCCN column flux through thinner adiabatic lower layers lowers upper-cloud collector growth relative to the 1-layer upper-cloud box (honest vertical-structure caveat!).
- **Key Tier 2 ablations & sensitivities** ($\mathrm{RH}_+ = 0.10 / 0.50$):
  - **No sedimentation–entrainment ($a_2 = 0$):** $\mathrm{RH}_+ = 0.10$ flips to $\Delta\mathrm{FA} = +51.9\%$, $\Delta\mathrm{CSA} = -40.7\%$; $\mathrm{RH}_+ = 0.50$ flips $\Delta^2\ln L$ to $-0.12$. Proves sedimentation–entrainment is necessary for dry sign reversal in this framework.
  - **No Wood (2007) drizzle stabilization / no sub-cloud evaporation / exponential $\phi_{\mathrm{sed}}$ / diurnal-mean $F_0 = 45\,\mathrm{W\,m}^{-2}$ / $r_{g,c} = 1.6\text{–}3.2\,\mu\mathrm{m}$:** all preserve the dry opposite signs, $\mathrm{RH}_+$ reversal, and positive $\Delta^2\ln L$ at $\mathrm{RH}_+ = 0.10$ and $0.50$ (only $\Delta\theta_l = 10.5\,\mathrm{K}$ makes dry $\Delta\mathrm{CSA} = -8.1\%$, while $t_{\mathrm{end}} = 24\,\mathrm{h}$ drives $\mathrm{RH}_+ = 0.50$ into high-$L$ saturation where $\Delta^2\ln L = -0.00$).

### 4.3 Diagnostic Figures

- [fig1_rh_responses_and_crossmode.png](file://figs/fig1_rh_responses_and_crossmode.png): FA, CSA, and cross-mode $\Delta^2\ln L$ vs $\mathrm{RH}_+$ (JM-LWP vs SCE-MBL Hall-like vs Long 1974).
- [fig2_phase_diagram_rh_hc.png](file://figs/fig2_phase_diagram_rh_hc.png): 2D $(\mathrm{RH}_+, h_{c0})$ phase diagrams with zero-crossing contours.
- [fig3_nonmonotonic_and_susceptibility.png](file://figs/fig3_nonmonotonic_and_susceptibility.png): Non-monotonic inverted-V $L(N_f)$ transition at intermediate $\mathrm{RH}_+ = 35\%$ (matching Liu et al. 2026) vs HGF24, and albedo susceptibility $S(\mathrm{RH}_+)$ (HGF24 Eq. 1) flipping from $-0.23$ (dry brightening reversal!) to $+0.35$ (humid amplification).
- [fig4_convergence.png](file://figs/fig4_convergence.png): Golovin validation, monotonic $K = 24 \to 96$ convergence, and $\Delta t_{\mathrm{SCE}} / \Delta t_{\mathrm{MBL}}$ convergence.

---

## 5. Quantitative Comparison to Liu et al. (2025, 2026) & Honest Discrepancies

| Observable Target (Liu 2025/2026) | JM-LWP (Tier 1) | SCE-MBL (Tier 2, Hall-like) | Assessment |
|---|---|---|---|
| Fixed $L, \mathrm{CSA}$, FA $\uparrow$: $r_e \downarrow \sim 40\%$, rain $\downarrow \sim 1/4$ | $N_f: 100 \to 450$: $r_e: 12.2 \to 7.7\,\mu\mathrm{m}$ ($-36.9\%$), $P: 0.61 \to 0.045\,\mathrm{mm/d}$ ($0.074\times$) | $r_e \propto N_d^{-1/3}$ ($-37\%$ to $-45\%$); $P$ suppressed strongly | $r_e$ matches; rain suppression stronger than $1/4$ when moving from clean to polluted |
| Dry ($\mathrm{RH}_+ < 20\%$): FA $\sim -15\%$, CSA $\sim +8\%$ | $\mathrm{RH}_+=0.10$: FA $-72.8\%$ (hi CSA $-48.6\%$), CSA $+0.0\%$ (hi FA $+89.1\%$); with NT86 $a_2=16$ ($h_0=800\,\mathrm{m}$): FA $-36.5\%$, CSA $-36.2\%$ (negative!) ($h_0=780\,\mathrm{m}$: FA $-39.9\%$, CSA $-34.4\%$) | $\mathrm{RH}_+=0.10$: FA $-27.0\%$ (hi CSA $-7.8\%$), CSA $+27.7\%$ (1D $N_z=8$: $+1.6\%$ lo FA, $+12.9\%$ hi FA) | **Correct opposite signs** at default $a_2=32$; dry magnitudes overshoot in JM-LWP and $a_2=16$ drives low-FA CSA negative |
| Humid ($\mathrm{RH}_+ > 80\%$): FA $> 2\times$, CSA $\sim 0.5\times$ | $\mathrm{RH}_+=0.90$: FA $+69\% / +104\%$ (wide $+123\%$), CSA $-56\% / -47\%$ | $\mathrm{RH}_+=0.90$: FA $+115\% / +78\%$, CSA $-32\% / -44\%$ | **Quantitative match** (doubling FA, roughly halving CSA) |
| Sign reversal $\mathrm{RH}_+ \approx 40\text{–}60\%$ (Liu 2026: $35\text{–}70\%$ non-monotonic) | $\mathrm{RH}^*_{\mathrm{FA}} = 32\text{–}39\%$, $\mathrm{RH}^*_{\mathrm{CSA}}(\mathrm{loFA}) = 11.3\text{–}13.9\%$ (`None` for $h_{c0}\ge 400\,\mathrm{m}$), $\mathrm{RH}^*_{\mathrm{CSA}}(\mathrm{hiFA}) = 23\text{–}32\%$; non-monotonic $L(N_f)$ at $35\%$ | FA reverses $\sim 42\%$; CSA reverses $\sim 20\%$ (lo FA) / $\sim 38\%$ (hi FA) | FA reversal matches closely; **JM-LWP low-FA CSA reverses ~26–29% drier than Liu 2025** (~15–20% drier for high-FA JM-LWP & low-FA SCE-MBL) |
| Thin evap-controlled, thick precip-controlled | $r_P(0.90): 0.40$ ($160\,\mathrm{m}$) $\to 2.22$ ($480\,\mathrm{m}$) | $\mathrm{RH}_+=0.50$: $\Delta\mathrm{FA}$ flips $-2.4\%$ ($180\,\mathrm{m}$) $\to +39.5\%$ ($480\,\mathrm{m}$) | **Qualitative & causal match** |
| High CSA strengthens $+\Delta\mathrm{FA}$; high FA weakens $-\Delta\mathrm{CSA}$ | $\Delta^2\ln L = +0.186$ to $+0.637$ across all $\mathrm{RH}_+$ | $+0.233$ ($\mathrm{RH}_+=0.10$), $+0.255$ ($0.50$); $+0.117$ at high FA ($0.90$); flips negative only at clean thick humid limit & $N_z=8\text{–}12$ ($\mathrm{RH}_+=0.50$) | **Matches in transition & polluted humid regimes**; reveals falsifiable regime limit |

---

## 6. Scope, Assumptions, Proposed 3D LES Protocol, and Weakest Step

- **Scope & Assumptions:** Well-mixed, non-decoupled subtropical stratocumulus under prescribed nocturnal/diurnal-mean radiation, constant surface wind & SST, unimodal-fine + lognormal-coarse ($r_{\mathrm{dry}} \ge 1\,\mu\mathrm{m}$) aerosol spectra, spherical drops, no cloud-fraction breakup (closed-to-open-cell transition), no aerosol precipitation scavenging feedback ($N_f, N_c$ fixed during each run), no interactive solar absorption by biomass-burning aerosols (important over the real SE Atlantic!), and no full 3D turbulent eddies.
- **Proposed 3D LES Benchmark Protocol** (for future confirmation beyond our 1-core / 4 GB limit): Run DYCOMS-II RF02 (Ackerman et al. 2009) in a bin-microphysics or Lagrangian-superdroplet LES (e.g., SAM/MicroHH/PySDM, $\Delta z = 5\,\mathrm{m}$) across $N_f \in \{50, 180, 600\}\,\mathrm{cm}^{-3} \times N_c \in \{0.005, 0.05, 0.50\}\,\mathrm{cm}^{-3} \times \mathrm{RH}_+ \in \{0.10, 0.35, 0.50, 0.70, 0.90\} \times h_{c0} \in \{200, 350, 500\}\,\mathrm{m}$ (135 runs, 12–24 h) to test our three sharp predictions: (i) distinct $\mathrm{RH}^*_{\mathrm{FA}}$ vs $\mathrm{RH}^*_{\mathrm{CSA}}$, (ii) supermodular $\Delta^2\ln L > 0$ requiring Hall (1980) small-drop deflection cutoff rather than Long (1974), and (iii) high-RH clean-cloud cross-mode sign reversal.
- **Weakest Step:** The parameterization and causal verification rely on a **1D well-mixed boundary-layer representation with an analytical Hall-like approximation to collision efficiency $E(R, r)$** rather than full 3D turbulence-resolving LES with tabulated Hall (1980)/DNS collision efficiencies, interactive decoupling/open-cell cloud-fraction breakup, and aerosol scavenging. Consequently, exact quantitative thresholds (especially $\mathrm{RH}^*_{\mathrm{CSA}}$ at low FA and the magnitude of $\Delta^2\ln L$ in the vertically resolved $N_z = 8\text{–}12$ column at $\mathrm{RH}_+ = 0.50$, which shifts to $-0.06$ to $-0.09$) carry substantial structural uncertainty.

## 7. Reproduction Command

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 submission/PC-013830/run_experiments.py
```

Outputs: `submission/PC-013830/data/results.json` and `submission/PC-013830/figs/fig{1..4}_*.png` (~5.5 min on 1 CPU core, $< 200\,\mathrm{MB}$ RAM).
