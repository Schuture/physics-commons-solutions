# PC-001513 (`partial`): Feedback of Multi-Angle, Multi-Energy Fast Flavor Conversion Closures on the Burrows–Goshy Accretion-Shock Bifurcation

## Scope and Why This Is `partial`

The full problem asks how collective neutrino flavor conversion feeds back on core-collapse supernova (CCSN) explosion dynamics, shock revival, and emitted neutrino signals.

- **What is NOT claimed:** This is **not** a 2D/3D time-dependent general-relativistic radiation-hydrodynamics simulation with self-consistent in-situ ELN-crossing generation, $Y_e$ evolution, multi-D convection/SASI, proto-neutron-star (PNS) cooling feedback, or neutrino quantum kinetics (QKE) coupled to fluid advection. Nor does this 1D steady-state model derive an internal mapping from mass accretion rate $\dot M$ to the emitted source spectral ratios $(L_{\nu_x}/L_{\nu_e}, \langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle)$; in real CCSNe those ratios also depend on PNS mass/radius, post-bounce time, progenitor structure, and the nuclear equation of state.
- **What IS solved here (rigorous, checkable, self-contained):** A 1D steady-state **Burrows–Goshy (1993) stalled accretion-shock and gain-layer hydrodynamics model** (exact Rankine–Hugoniot strong-shock jump with Fe dissociation, photon + relativistic $e^\pm$ + nucleon EOS, exact free-nucleon weak heating/cooling, and implicit `Radau` IIA ODE integration) coupled to **8 conservation-checked multi-angle, multi-energy FFC subgrid prescriptions** applied to **genuine sign-reversing ELN–XLN angular crossings** (exact radial-luminosity preservation, $N$, ELN–XLN, $U$ conservation to $\le 3.6\times 10^{-15}$), quantified directly as a function of the **source spectral ratios** $(L_{\nu_x}/L_{\nu_e}, \langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle)$, **inner boundary condition** ($\rho(R_\nu)=10^{11}\,\text{g cm}^{-3}$ vs. $\tau_{\nu_e}(R_\nu)=2/3$), **onset radius** $r_{\rm FFC}$, and **crossing depth** $A/B$:
  1. `none`: unmixed baseline BG93 on the exact same pre-FFC crossing distribution.
  2. `akaho_bgk_3f`: Akaho et al. (2026, `arXiv:2601.08269v2`, Eqs. 1–5) — 3-flavor energy-independent BGK ($\eta = 1/3$ minor, $1 - \tfrac{2}{3}r_{\rm eff}$ major).
  3. `ect_box_2f`: Xiong & Wu (2026, `arXiv:2608.07773v2`, Eq. 25) — 2-flavor energy-independent box ECT ($\eta = 1/2$ minor, $1 - \tfrac{1}{2}r_{\rm eff}$ major).
  4. `ect_power_2f`: Xiong & Wu (2026, `arXiv:2608.07773v2`, Eq. 24) — 2-flavor energy-independent power-$1/2$ ECT.
  5. `gt26_edep_2f` / `gt26_edep_3f`: global-ELN (`2608.06464v2` Eq. 14) piecewise-flat multi-energy closures fixing $P_e(E > E_{\rm th}, \text{minor}) = R_{\rm high}$ strictly (Eq. 15 $R_{\rm eq15}$ with Sec. II.2 $n_{\nu_e}+n_{\nu_x}=1$ normalization for `2f`; $1/3$ for `3f`), $P_{\bar\nu_e} = 1 - (1 - R_{\rm eb})w_{\rm ang}$, and solving a single flat low-$E$ amplitude $\alpha_{\rm lo}$ on $(f_e - f_x)$ for $E \le E_{\rm th} = 5.4\,T_{\nu_e}$ from exact global ELN conservation. *(Strictly asserts $P_e[E>E_{\rm th},\text{minor}] == R_{\rm high}$ with zero clamping inversion.)*
  6. `gt26_fd_2f`: crossing-scaled `2608.06464v2` Eqs. (14)–(15), (17)–(20) closure replacing flat low-$E$ survival with smooth unpinched Fermi–Dirac reshaping $F(E, \mathcal{T})$ continuous at $E = E_{\rm th}$ (strictly asserting $P_e[E>E_{\rm th},\text{minor}] == R_{\rm eq15}$; also compared against the literal unscaled isotropic `2608.06464v2` limit `gt26_fd_unscaled`).
  7. `swap_tail_3f`: near-complete high-energy swap ceiling ($P_e[E>E_{\rm th},\text{minor}] == 0.05$, $P_{\bar\nu_e,\rm min} = 1/3$, flat $\alpha_{\rm lo}$ below $E_{\rm th}$ from global ELN) probing the swapping-episode bound flagged in `arXiv:2608.07773v2`.

---

## Closest Prior Results and What Is New

1. **Akaho et al. (2026, `arXiv:2601.08269v2`):** Multi-angle 2D Boltzmann CCSN simulations using the energy-independent 3-flavor BGK prescription (Eqs. 1–5); demonstrated that FFC enhances shock revival in low-mass/low-$\dot M$ models (where $L_{\nu_x}/L_{\nu_e}$ is high and $\nu_e$ hardening dominates) and inhibits higher-mass/high-$\dot M$ models (where $L_{\nu_x}/L_{\nu_e}$ is low and $\nu_e$ flux loss dominates). Did not test energy-dependent closures, `ECT-power/box`, or isolate the inner $\tau_{\nu_e} = 2/3$ opacity boundary feedback.
2. **Gogilashvili et al. (2026, `arXiv:2605.18972v3`):** 1D+MLT GR simulations across $9.75\text{–}60\,M_\odot$ finding a sign flip with conversion location (enhancing shock revival when triggered near the gain region, hindering near the decoupling region).
3. **Goimil-García & Tamborra (2026, `arXiv:2608.06464v2`):** Derived multi-energy quasi-steady 2-flavor FFC closures (Eqs. 14–21, $E_{\rm th} = 5.4\,T_{\nu_e}$, Sec. II.2 $n_{\nu_e}+n_{\nu_x}=1$) without coupling them to CCSN accretion-shock hydrodynamics.
4. **Xiong & Wu (2026, `arXiv:2608.07773v2`):** Time-dependent QKE vs. effective classical transport (ECT `power-1/2` Eq. 24 and `box` Eq. 25), flagging swapping episodes as the main deviation from quasi-stationary ECT, without global CCSN shock-revival coupling.
5. **Background hydro/data references:** Murphy & Burrows (2008, `arXiv:0805.3345`), Fernández (2012, `arXiv:1111.0665`), Horowitz (2002, `astro-ph/0109209`), Vartanyan et al. (2019b, `arXiv:1906.08787`), Burrows et al. (2020, `arXiv:1909.04152`).

**New here:**
1. **Spectral-ratio control, exact scaling, and $\dot M$-invariance:** In the 1D BG93 model with decoupling-layer FFC ($r_{\rm FFC}\le R_\nu$) and fixed inner density $\rho(R_\nu) = 10^{11}\,\text{g cm}^{-3}$, the critical-luminosity shift obeys the exact identity $\Delta L_{\rm crit}/L_{\rm crit} = q_{\rm heat\_ratio}^{-1} - 1$, strictly independent of $\dot M$ and $R_\nu$ (verified to `< 0.0001 pp` across $\dot M = 0.10\text{–}0.80\,M_\odot\,\text{s}^{-1}$ and $R_\nu = 30\text{–}40\,\text{km}$). Even when the hydrodynamic profile breaks that identity — under $\tau_{\nu_e}(R_\nu)=2/3$ or finite $r_{\rm FFC} > R_\nu$ — varying $\dot M$ by a factor of $8$ at fixed source spectra shifts $\Delta L_{\rm crit}/L_{\rm crit}$ by $\le 1.0\,\text{pp}$ (`0.78 pp` BGK, `1.02 pp` Swap under $\tau_{\nu_e}=2/3$; `0.08–0.60 pp` under finite $r_{\rm FFC}$), whereas varying $L_{\nu_x}/L_{\nu_e}$ across $[0.40, 1.05]$ at fixed $\dot M$ swings $\Delta L_{\rm crit}/L_{\rm crit}$ by $\sim 39\text{–}43\,\text{pp}$ and reverses its sign. Accordingly, all headline critical-luminosity shifts are stated directly as functions of $(L_{\nu_x}/L_{\nu_e}, \langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle)$, with $\dot M$ values appearing only as a fixed reference scale or illustrative trajectory.
2. **Exact analytic bifurcation, structural collapse, and closure spread:** Closed-form $(L_{\nu_x}/L_{\nu_e})_{\rm crit}$ for energy-independent BGK/ECT-box matches numerical root-finding to **`1.85e-16`**. Imposing global ELN conservation with uniform $R_{\rm high}=R_{\rm eb}$ and flat $\alpha_{\rm lo}$ forces $\alpha_{\rm lo}\equiv 1-R_{\rm eb}$, proving `gt26_edep_3f` collapses identically to `akaho_bgk_3f`, while `gt26_edep_2f` ($R_{\rm eq15}\in[0.38,0.41]$) sits strictly between 3f BGK ($1/3$) and 2f ECT ($1/2$). Genuine separation from BGK requires either unequal high-$E$ vs. $\bar\nu_e$ mixing (`swap_tail_3f`, $R_{\rm high}=0.05$), which lowers $(L_{\nu_x}/L_{\nu_e})_{\rm crit}$ by **`-7.9%` to `-8.5%`** (`0.6425 → 0.5915` at $E_x/E_e=1.35$; `0.6001 → 0.5493` at $1.40$) and more than doubles enhancing 3D Fornax snapshots (`5/33 → 11/33`), or smooth low-$E$ FD reshaping (`gt26_fd_2f`, raising $(L_{\nu_x}/L_{\nu_e})_{\rm crit}$ to `0.6681` at $1.35$ / `0.6226` at $1.40$).
3. **Optical-depth inner-BC decomposition & sign-flip band (`+0.046` to `+0.048` in $L_{\nu_x}/L_{\nu_e}$):** Under decoupling-layer FFC with $\tau_{\nu_e}(R_\nu) = \int_{R_\nu}^{R_s}\rho\kappa_{\nu_e}\,dr = 2/3$, the critical luminosity obeys $L_{\rm crit}^{\tau}(\text{FFC})/L_{\rm crit}^{\tau}(\text{none}) = q_{\rm heat\_ratio}^{-1}\,[L_{\rm eff,crit}(\kappa_1)/L_{\rm eff,crit}(\kappa_0)]$ with $L_{\rm eff,crit}\propto \kappa_{\nu_e}^{0.1422}$ at $\dot M = 0.35\,M_\odot\,\text{s}^{-1}$. Because $\nu_e$ hardening raises $\kappa_{\nu_e}\propto\langle E_{\nu_e}^2\rangle$, replacing $\rho=10^{11}$ with $\tau_{\nu_e}=2/3$ systematically shifts $\Delta L_{\rm crit}/L_{\rm crit}$ upward by **`+2.2` to `+4.1 pp`** across $L_{\nu_x}/L_{\nu_e}\in[0.40,1.05]$ at $E_x/E_e=1.35$ for the three headline closures (`+2.47` to `+3.42 pp` BGK; `+2.19` to `+3.18 pp` FD; `+2.75` to `+4.07 pp` Swap; and `+1.70` to `+2.59 pp` for 2f ECT), opening a spectral-ratio **inner-BC sign-flip band** $(L_x/L_e)_{\rm crit}^{\rho} < L_x/L_e < (L_x/L_e)_{\rm crit}^{\tau}$ of width **`+0.046` to `+0.048`** (`0.6425–0.6888` BGK, `0.6681–0.7145` FD, `0.5915–0.6374` Swap at $E_x/E_e=1.35$). Real 3D Fornax snapshots `9M t=0.20 s` and `12M t=0.70 s` fall inside this BGK band and flip from helping (`-1.30%`) to hindering (`+1.96%` and `+1.38%`) under $\tau_{\nu_e}=2/3$.

---

## Methods & Explicit Disclosures (`physics_bg.py`, `analyze_pc001513.py`)

- **Post-shock hydrodynamics & EOS:** Spherical steady-state BG93 equations in $\ln r$ integrated inward from $R_s$ to $R_\nu = 40\,\text{km}$ ($M_{\rm PNS} = 1.4\,M_\odot$, $Y_e = 0.5$) via implicit **`Radau` IIA** (`rtol=1e-6, atol=1e-8`, split cleanly at sharp $r_{\rm FFC}$ when $R_\nu < r_{\rm FFC} < R_s$). Exact Rankine–Hugoniot strong-shock jump with Fe dissociation $q_{\rm diss} = 8.8\,\text{MeV/nucleon}$, capped smoothly at $0.35 v_1^2$ beyond the complete-dissociation threshold $R_s = 153.1\,\text{km}$ for $M_{\rm PNS}=1.4\,M_\odot$. EOS: ideal non-relativistic dissociated nucleons + photons + ultra-relativistic $e^\pm$ pairs ($g_{\rm eff} = 11/4$).
- **Weak rates & disclosures:**
  - LO + Horowitz (2002, Eqs. 24–25, floored at `0.05`) charged-current cross sections ($q^+$ vs. QW96 at $100\,\text{km}$: `4.094e20` vs `4.023e20 erg g^-1 s^-1`). Exact all-orders H02 Eq. (22) shifts `q_heat_ratio` by `-0.015%` to `-0.117%`. Exact non-degenerate Fermi–Dirac $e^\pm$ cooling (`1.436e20` vs QW96 `1.45e20 erg g^-1 s^-1` at $T=2\,\text{MeV}$) via pure-float 241-pt piecewise-cubic $\ln T$ table (`max rel err = 3.69e-8` vs 48-pt GL).
  - *Normalization & minor-convention disclosures:* (a) `2608.06464v2` Sec. II.2 normalizes $n_{\nu_e} + n_{\nu_x} = 1$ (implemented verbatim in `gt26_*`); (b) $T_{\nu_e} = \langle E_{\nu_e}\rangle / 3.15$ (unpinched FD $\alpha=2.0$) vs. pinched $\langle E_{\nu_e}\rangle / 3.30$ ($\alpha=2.3$) shifts `q_heat_ratio` by $\sim 0.4\text{–}0.5\,\text{pp}$; (c) using $E_\nu$ rather than $E_e - m_e$ in the heating kernel shifts `q_heat_ratio` by $+0.34\text{–}0.53\,\text{pp}$; (d) $\tau_{\nu_e} = 2/3$ BC uses CC absorption only (omitting NC $\nu\text{–}N$ scattering, which affects $\kappa_1/\kappa_0$ by $<0.4\%$).
- **Genuine ELN–XLN crossing & data:** On the forward cone $[\mu_0(2R_\nu), 1]$ ($\mu_0 = \sqrt{3}/2$, 32-pt GL; 48-pt composite GL energy grid on $[0.05, 100]\,\text{MeV}$), `build_crossing_angular_profiles` constructs positive `(g_e, g_eb, g_x)` with exact unit norm and exact species radial luminosities (`L_obs` recovery error **`2.22e-16`**), minor negative-ELN sector ($W_{\rm min}=0.35$) at the forward peak, and exact depth $|I_</I_>| = A/B$. Bundled real 3D Fornax data: 27 `Angavedata_forPublic/d*M_inu*.dat` files in [`data_angave/`](data_angave/) (935 KB; `inu2` verified single-species $L_{\nu_x}$). All `dL_crit_pct` compare against `scheme="none"` on the same pre-FFC crossing profile.
- **Fallback & positivity audit:** **`fallbacks = {"bifurcation": 0, "fornax": 0, "bg93": 0}`** across all 494 deduplicated BG93 solves, all bifurcation points, and all 33 Fornax snapshots. Strict `assert abs(P_e_hi_min - R_high) < 1e-12` passed everywhere. In `gt26_fd_2f`, exact bin-by-bin energy conservation leaves a minor single-bin dip in $f_x$ (`min_fx_rel = -5.8e-4` at the test point, `-7.6e-4` on `9M t=0.20 s`; $f_e, f_{\bar\nu_e} > 0$ strictly everywhere), matching the tiny dip also present in literal unscaled `2608.06464v2` (`min_Sx_rel ~ -2e-4 to -1.1e-3`).

---

## Results

### 1. Bifurcation Boundaries in $(E_x/E_e, L_x/L_e)$ and 33 Real 3D Fornax Snapshots (Fig. 1)

At $A/B = 0.4$, $L_{\bar\nu_e}/L_{\nu_e} = 0.90$, $E_e = 12.0\,\text{MeV}$, $E_{\bar\nu_e} = 14.5\,\text{MeV}$ (`bifurcation_curves.csv`, `bifurcation_curves_tau23.csv`, **0 fallbacks**), critical single-species luminosity ratios $(L_{\nu_x}/L_{\nu_e})_{\rm crit}$ where $\Delta L_{\rm crit} = 0$ (above = helps shock revival; below = hinders):

| $E_x / E_e$ | BGK / `ect_*` / `gt26_edep_*` ($\rho=10^{11}$) | `gt26_fd_2f` ($\rho=10^{11}$) | `swap_tail_3f` ($\rho=10^{11}$) | BGK ($\tau_{\nu_e}=2/3$) | `gt26_fd_2f` ($\tau_{\nu_e}=2/3$) | `swap_tail_3f` ($\tau_{\nu_e}=2/3$) |
|---:|---:|---:|---:|---:|---:|---:|
| 1.20 | 0.8025 | 0.8423 | 0.7539 | 0.8390 | 0.8784 | 0.7918 |
| 1.30 | 0.6899 | 0.7192 | 0.6390 | 0.7338 | 0.7632 | 0.6832 |
| **1.35** | **0.6425** | **0.6681** | **0.5915** | **0.6888** | **0.7145** | **0.6374** |
| **1.40** | **0.6001** | **0.6226** | **0.5493** | **0.6480** | **0.6706** | **0.5962** |
| 1.50 | 0.5274 | 0.5453 | 0.4780 | 0.5770 | 0.5951 | 0.5256 |
| 1.60 | 0.4678 | 0.4826 | 0.4204 | 0.5177 | 0.5327 | 0.4676 |
| 1.80 | 0.3767 | 0.3879 | 0.3340 | 0.4251 | 0.4365 | 0.3787 |

- **Exact closed-form check ($E_x/E_e = 1.40, A/B = 0.4$):** analytic `0.60010422` vs. numerical `akaho_bgk_3f` and `ect_box_2f` `0.60010422` (max rel. err **`1.85e-16`**). `gt26_edep_2f`, `gt26_edep_3f`, and `ect_power_2f` share the identical $\rho=10^{11}$ zero-crossing curve.
- **33 real 3D Fornax snapshots (`fornax_snapshots_heating_shift.csv`, $A/B = 0.4$, 0 fallbacks):** Across the 9 progenitors (`9M–60M`, $t = 0.20, 0.30, 0.50, 0.70\,\text{s}$), $L_{\nu_x}/L_{\nu_e}$ spans **`0.423–0.946`** and $E_x/E_e$ spans **`1.089–1.401`**. During the early/stalled-shock phase ($t = 0.20\text{–}0.30\,\text{s}$), all models except `9M t=0.30 s` ($L_x/L_e = 0.800$, after accretion ceases) cluster at $L_x/L_e \in [0.463, 0.639]$:
  - `akaho_bgk_3f` & `gt26_edep_3f`: **`5/33` helping** ($\Delta Q>0$, $\Delta L_{\rm crit}^\rho<0$): $\Delta Q \in [-21.45\%, +16.35\%]$, exact $\Delta L_{\rm crit}^\rho \in [-14.05\%, +27.31\%]$.
  - `ect_power_2f` & `gt26_edep_2f`: **`5/33` helping**, `0` sign flips vs. BGK (`ect_power_2f`: $\Delta L_{\rm crit}^\rho \in [-10.92\%, +19.17\%]$; `gt26_edep_2f`: $[-12.71\%, +24.75\%]$).
  - `gt26_fd_2f`: **`3/33` helping** at `NE=48` ($\Delta L_{\rm crit}^\rho \in [-12.96\%, +26.00\%]$; note its `NE=48` `9M t=0.20 s` sign flip $\Delta Q = -0.80\%$, corresponding to $\Delta L_{\rm crit}^\rho = +0.80\%$, is a `~2 pp` $S(E_{\rm th}^+)$ GL-node-snapping artifact: `NE=48 → ΔQ = -0.80% (T_eff=3.403 MeV)`, `NE=96 → +1.36% (3.663)`, `NE=192 → +1.00% (3.615)` [`summary.json`], so it does not robustly flip `9M t=0.20 s`).
  - **`swap_tail_3f` ($R_{\rm high}=0.05$):** **`11/33` helping** (`6` sign flips vs. BGK), $\Delta Q \in [-23.13\%, +24.22\%]$, $\Delta L_{\rm crit}^\rho \in [-19.49\%, +30.09\%]$.
  - **`gt26_fd_unscaled`** (literal isotropic `2608.06464v2`, $r_{\rm eff}=1$): **`8/33` positive** ($\Delta Q \in [-31.33\%, +29.49\%]$, `3` sign flips).
- **Direct BG93 evaluation of all 11 enhancing + 2 hindering 3D Fornax snapshots (`fornax_bg93_tau23.csv`, reference $\dot M = 0.35\,M_\odot\,\text{s}^{-1}$, 13 snapshots total):**

| Fornax snapshot | $L_x/L_e$ | $E_x/E_e$ | BGK ($\rho=10^{11}$) | `gt26_fd_2f` ($\rho=10^{11}$) | `swap_tail_3f` ($\rho=10^{11}$) | BGK ($\tau_{\nu_e}=2/3$) | `gt26_fd_2f` ($\tau_{\nu_e}=2/3$) | `swap_tail_3f` ($\tau_{\nu_e}=2/3$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`9M`, $t=0.20\,\text{s}$** | 0.639 | 1.395 | **$-1.30\%$** | $+0.80\%$ | $-5.43\%$ | **$+1.96\%$** | $+3.75\%$ | $-1.53\%$ |
| `9M`, $t=0.30\,\text{s}$ | 0.800 | 1.401 | $-10.11\%$ | $-7.07\%$ | $-15.17\%$ | $-6.67\%$ | $-3.94\%$ | $-11.02\%$ |
| `9M`, $t=0.50\,\text{s}$ | 0.931 | 1.385 | $-14.05\%$ | $-12.96\%$ | $-19.49\%$ | $-10.61\%$ | $-9.83\%$ | $-15.33\%$ |
| `9M`, $t=0.70\,\text{s}$ | 0.946 | 1.361 | $-13.74\%$ | $-12.59\%$ | $-19.09\%$ | $-10.49\%$ | $-9.64\%$ | $-15.13\%$ |
| `10M`, $t=0.70\,\text{s}$ | 0.733 | 1.238 | $+0.54\%$ | $+1.53\%$ | **$-2.41\%$** | $+3.05\%$ | $+3.78\%$ | **$+0.56\%$** |
| `12M`, $t=0.20\,\text{s}$ | 0.592 | 1.376 | $+2.02\%$ | $+2.80\%$ | **$-1.52\%$** | $+5.06\%$ | $+5.55\%$ | **$+2.10\%$** |
| `12M`, $t=0.50\,\text{s}$ | 0.696 | 1.268 | $+1.35\%$ | $+3.73\%$ | **$-1.69\%$** | $+4.11\%$ | $+6.18\%$ | **$+1.54\%$** |
| **`12M`, $t=0.70\,\text{s}$** | 0.747 | 1.257 | **$-1.30\%$** | $+0.47\%$ | $-4.58\%$ | **$+1.38\%$** | $+2.86\%$ | $-1.41\%$ |
| `15M`, $t=0.20\,\text{s}$ | 0.492 | 1.340 | $+10.59\%$ | $+12.42\%$ | $+8.35\%$ | $+13.21\%$ | $+14.73\%$ | $+11.39\%$ |
| `19M`, $t=0.70\,\text{s}$ | 0.732 | 1.239 | $+1.17\%$ | $+2.85\%$ | **$-1.60\%$** | $+3.40\%$ | $+4.78\%$ | **$+1.09\%$** |
| `25M`, $t=0.20\,\text{s}$ | 0.463 | 1.323 | $+13.17\%$ | $+12.64\%$ | $+11.61\%$ | $+15.63\%$ | $+14.85\%$ | $+14.78\%$ |
| `25M`, $t=0.50\,\text{s}$ | 0.688 | 1.271 | $+1.18\%$ | $+2.99\%$ | **$-1.70\%$** | $+3.62\%$ | $+5.13\%$ | **$+1.24\%$** |
| `60M`, $t=0.20\,\text{s}$ | 0.598 | 1.373 | $+1.28\%$ | $+1.76\%$ | **$-2.29\%$** | $+4.30\%$ | $+4.50\%$ | **$+1.31\%$** |

Across all 33 snapshots, switching from $\rho=10^{11}$ to $\tau_{\nu_e}=2/3$ (`fornax_snapshots_heating_shift.csv`, directly verified above on every helping snapshot) collapses **all five quasi-stationary closures** (`akaho_bgk_3f`, `ect_power_2f`, `gt26_edep_2f`, `gt26_edep_3f`, `gt26_fd_2f`) to **`3/33`** helping snapshots (solely post-accretion `9M` at $t=0.30, 0.50, 0.70\,\text{s}$; both `9M t=0.20 s` and `12M t=0.70 s` sit inside the BGK inner-BC sign-flip band and flip from `-1.30%` to `+1.96%` and `+1.38%`). Strikingly, the $\tau_{\nu_e}=2/3$ inner-BC penalty (`+0.046` to `+0.048` in $L_x/L_e$) also **flips all six of `swap_tail_3f`'s $\rho=10^{11}$ sign-flip snapshots back to hindering** (`10M t=0.70 s`, `12M t=0.20/0.50 s`, `19M t=0.70 s`, `25M t=0.50 s`, `60M t=0.20 s`: `-2.41%..-1.52% → +0.56%..+2.10%`), reducing `swap_tail_3f` from **`11/33 → 5/33`** (retaining `9M` at $t=0.20\text{–}0.70\,\text{s}$ and `12M t=0.70 s`, only `2` sign flips over BGK under $\tau_{\nu_e}=2/3$).

![Bifurcation map and 33 Fornax snapshots](fig1_bifurcation_map_fornax.png)

---

### 2. Primary BG93 Result: Critical-Luminosity Shifts vs. Source Spectral Ratios and Inner BC (Fig. 2, `spectral_ratio_Lcrit_grid.csv`)

Direct BG93 critical-luminosity shifts $\Delta L_{\nu_e,\rm crit}/L_{\nu_e,\rm crit}$ (negative helps shock revival) as a function of $L_{\nu_x}/L_{\nu_e}$ at fixed $\langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle = 1.35$ ($E_e=12.0, E_{\bar\nu_e}=14.5, E_x=16.2\,\text{MeV}, L_{\bar\nu_e}/L_e=0.90$, $A/B=0.4$, $Y_e=0.5$, $R_\nu=40\,\text{km}$, $r_{\rm FFC}$ = decoupling, reference $\dot M=0.35\,M_\odot\,\text{s}^{-1}$; unmixed baselines $L_{\rm crit,0} = 7.91\times 10^{52}\,\text{erg s}^{-1}$ for $\rho=10^{11}$ and $7.73\times 10^{52}\,\text{erg s}^{-1}$ for $\tau_{\nu_e}=2/3$):

| $L_x/L_e$ | BGK / `gt26_edep_3f` ($\rho$) | `ect_box/pow_2f` ($\rho$) | `gt26_edep_2f` ($\rho$) | `gt26_fd_2f` ($\rho$) | `swap_tail_3f` ($\rho$) | BGK ($\tau=2/3$) | `gt26_fd_2f` ($\tau=2/3$) | `swap_tail_3f` ($\tau=2/3$) | $\Delta\langle E_{\nu_e}\rangle$ BGK / Swap [MeV] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | $+18.19\%$ | $+13.05\%$ | $+16.84\%$ | $+18.84\%$ | $+16.96\%$ | $+20.66\%$ | $+21.03\%$ | $+19.71\%$ | $+0.66$ / $+0.65$ |
| 0.50 | $+9.94\%$ | $+7.28\%$ | $+9.13\%$ | $+10.89\%$ | $+7.45\%$ | $+12.66\%$ | $+13.31\%$ | $+10.62\%$ | $+0.79$ / $+0.86$ |
| 0.55 | $+6.24\%$ | $+4.61\%$ | $+5.71\%$ | $+7.37\%$ | $+3.25\%$ | $+9.05\%$ | $+9.87\%$ | $+6.94\%$ | $+0.86$ / $+0.96$ |
| **0.60** | $+2.77\%$ | $+2.07\%$ | $+2.53\%$ | $+4.10\%$ | **$-0.64\%$** | $+5.66\%$ | $+6.68\%$ | **$+3.16\%$** | $+0.92$ / $+1.06$ |
| **0.65** | **$-0.47\%$** | $-0.35\%$ | $-0.43\%$ | $+1.05\%$ | $-4.25\%$ | **$+2.48\%$** | $+3.70\%$ | $-0.37\%$ | $+0.98$ / $+1.15$ |
| **0.70** | $-3.52\%$ | $-2.66\%$ | $-3.20\%$ | **$-1.80\%$** | $-7.61\%$ | $-0.16\%$ | **$+0.90\%$** | $-3.67\%$ | $+1.03$ / $+1.25$ |
| 0.85 | $-11.63\%$ | $-8.98\%$ | $-10.54\%$ | $-9.32\%$ | $-16.44\%$ | $-8.22\%$ | $-6.18\%$ | $-12.39\%$ | $+1.19$ / $+1.51$ |
| 1.05 | $-20.54\%$ | $-16.24\%$ | $-18.57\%$ | $-17.54\%$ | $-25.99\%$ | $-17.12\%$ | $-14.36\%$ | $-21.93\%$ | $+1.38$ / $+1.85$ |

- **Full 2D $(E_x/E_e, L_x/L_e)$ dependence (`spectral_ratio_2d_surface.csv`):** Across $E_x/E_e \in \{1.20, 1.30, 1.35, 1.40, 1.50\}$ and $L_x/L_e \in [0.40, 1.05]$, the exact fixed-density scaling $q_{\rm heat\_ratio}^{-1}-1$ matches direct BG93 solves to **`0.00001 pp`** across all 14 direct verification points, while the opacity-factor decomposition $(L_{\rm eff,crit}(\kappa_1)/L_{\rm eff,crit}(\kappa_0))/q_{\rm heat\_ratio}-1$ matches direct $\tau_{\nu_e}=2/3$ BG93 solves to **`<= 0.53 pp`** (limited by the discrete $R_s$ refinement grid around $R_s = 153.1\,\text{km}$). For example, at $L_x/L_e = 0.65$ (direct BG93 values):
  - $E_x/E_e = 1.20$: BGK **`+8.40%`** ($\rho$) / **`+10.18%`** ($\tau=2/3$); `swap_tail_3f` **`+6.60%`** ($\rho$) / **`+8.70%`** ($\tau=2/3$).
  - $E_x/E_e = 1.35$: BGK **`-0.47%`** ($\rho$) / **`+2.48%`** ($\tau=2/3$); `swap_tail_3f` **`-4.25%`** ($\rho$) / **`-0.37%`** ($\tau=2/3$).
  - $E_x/E_e = 1.50$: BGK **`-8.65%`** ($\rho$) / **`-4.39%`** ($\tau=2/3$); `swap_tail_3f` **`-13.90%`** ($\rho$) / **`-8.92%`** ($\tau=2/3$).

---

### 3. $\dot M$-Invariance at Fixed Spectra vs. $L_x/L_e$ Sign Reversal at Fixed $\dot M$ (Fig. 2 right)

**Fixed-spectra $\dot M$-invariance (`mdot_invariance_check.csv`, fixed $L_x/L_e = 0.70$, $E_x/E_e = 1.35$, $E_e=12.0, E_{\bar\nu_e}=14.5\,\text{MeV}$, $L_{\bar\nu_e}/L_e=0.90$, $A/B=0.4$):**
While the unmixed critical luminosity scales as $L_{\rm crit,0}\propto \dot M^{0.728}$ ($3.21\text{–}14.61\times 10^{52}\,\text{erg s}^{-1}$ across $\dot M = 0.10\text{–}0.80\,M_\odot\,\text{s}^{-1}$), the *relative* FFC shift $\Delta L_{\rm crit}/L_{\rm crit}$ is strictly invariant under $(\rho=10^{11}, \text{decoupling})$ and varies by $\le 1.0\,\text{pp}$ across the entire $8\times$ range of $\dot M$ even under $\tau_{\nu_e}=2/3$ or finite $r_{\rm FFC}$:

| Setting (`bc_mode`, `r_ffc_mode`) | $\dot M = 0.10$ | $\dot M = 0.20$ | $\dot M = 0.35$ | $\dot M = 0.55$ | $\dot M = 0.80$ | Total span (BGK / `gt26_fd_2f` / `swap_tail_3f`) |
|---|---:|---:|---:|---:|---:|---:|
| $\rho=10^{11}$, decoupling (BGK) | $-3.52\%$ | $-3.52\%$ | $-3.52\%$ | $-3.52\%$ | $-3.52\%$ | **`0.00 / 0.00 / 0.00 pp`** |
| $\tau_{\nu_e}=2/3$, decoupling (BGK) | $-0.85\%$ | $-0.81\%$ | $-0.16\%$ | $-0.54\%$ | $-0.07\%$ | **`0.78 / 0.67 / 1.02 pp`** |
| $\rho=10^{11}$, mid ($r\ge 1.5 R_\nu$, BGK) | $-2.98\%$ | $-3.01\%$ | $-3.01\%$ | $-2.97\%$ | $-2.93\%$ | **`0.08 / 0.04 / 0.15 pp`** |
| $\rho=10^{11}$, gain ($r\ge 0.55 R_s$, BGK) | $-2.23\%$ | $-2.29\%$ | $-2.38\%$ | $-2.41\%$ | $-2.52\%$ | **`0.29 / 0.15 / 0.60 pp`** |

**$L_x/L_e$-sensitivity at fixed $\dot M$ (`sensitivity_Lx_over_Le.csv`):** Conversely, changing only $L_{\nu_x}/L_{\nu_e}$ at fixed $\dot M$ and fixed mean energies swings $\Delta L_{\rm crit}/L_{\rm crit}$ across zero under both BCs:
- **At fixed $\dot M = 0.20\,M_\odot\,\text{s}^{-1}$** ($E_e=12.0, E_{\bar\nu_e}=14.5, E_x=16.5\,\text{MeV}, L_{\bar\nu_e}/L_e=0.92$, $E_x/E_e=1.375$):
  - $L_x/L_e = 0.45 / 0.55 / 0.65 / 0.75 / 0.85 / 0.95$:
  - `akaho_bgk_3f` ($\rho=10^{11}$): **`+12.99% / +5.25% / -1.49% / -7.42% / -12.68% / -17.37%`** (under $\tau_{\nu_e}=2/3$: **`+15.51% / +7.97% / +1.35% / -4.49% / -9.70% / -14.36%`**).
  - `swap_tail_3f` ($\rho=10^{11}$): **`+10.81% / +2.01% / -5.51% / -12.01% / -17.69% / -22.71%`** (under $\tau_{\nu_e}=2/3$: **`+13.72% / +5.22% / -2.10% / -8.47% / -14.08% / -19.06%`**).
- **At fixed $\dot M = 0.55\,M_\odot\,\text{s}^{-1}$** ($E_e=13.0, E_{\bar\nu_e}=15.5, E_x=17.5\,\text{MeV}, L_{\bar\nu_e}/L_e=0.88$, $E_x/E_e=1.346$):
  - $L_x/L_e = 0.40 / 0.50 / 0.60 / 0.70 / 0.80$:
  - `akaho_bgk_3f` ($\rho=10^{11}$): **`+17.45% / +9.19% / +2.01% / -4.28% / -9.84%`** (under $\tau_{\nu_e}=2/3$: **`+20.04% / +12.05% / +5.08% / -1.07% / -6.54%`**).
  - `swap_tail_3f` ($\rho=10^{11}$): **`+16.25% / +6.71% / -1.40% / -8.37% / -14.44%`** (under $\tau_{\nu_e}=2/3$: **`+19.15% / +10.08% / +2.30% / -4.45% / -10.37%`**).

Thus, changing $L_x/L_e$ alone reverses the sign of $\Delta L_{\rm crit}/L_{\rm crit}$ at fixed $\dot M$ (e.g., `+5.25%` vs. `-12.68%` at $\dot M=0.20$; `-4.28%` vs. `+9.19%` at $\dot M=0.55$), proving that any apparent $\dot M$-dependence in a 1D steady model reflects the externally chosen spectral-ratio sequence rather than an intrinsic hydrodynamic $\dot M$-dependence.

![Primary spectral-ratio dependence and Mdot-invariance diagnostic](fig2_bg93_Lcrit_bifurcation.png)

---

### 4. Illustrative Spectral Trajectory, Stalled Shock Radius, $R_\nu$, $r_{\rm FFC}$, and $A/B$ Sensitivity (Fig. 3)

**Illustrative 5-point trajectory (`bg93_Lcrit_curves.csv`, regime `illustrative_spectral_trajectory`):** To illustrate how an externally prescribed monotone decline in $L_x/L_e$ from $1.05$ to $0.40$ (and $E_x/E_e$ from $1.391$ to $1.333$) maps onto $L_{\rm crit}(\dot M)$, the table below pairs five hand-chosen spectral states with illustrative $\dot M$ labels ($\rho=10^{11}$, $R_\nu=40\,\text{km}$, $A/B=0.4$, $r_{\rm FFC}$ = decoupling; true $R_{\rm gain} = 71.9\text{–}74.7\,\text{km}$). **These $\dot M$ labels are purely illustrative, not derived from a simulation fit** — compare against the 3D Fornax snapshots in Sec. 1 (where $L_x/L_e \gtrsim 0.8$ occurs only in `9M` after accretion ceases) and the sensitivity sweeps in Sec. 3:

| Illustrative $\dot M$ [$M_\odot$/s] | Chosen $L_x/L_e$ | Chosen $E_x/E_e$ | $L_{\rm crit,0}$ [$10^{52}$] | `akaho_bgk_3f` / `gt26_edep_3f` | `ect_box/pow_2f` | `gt26_edep_2f` | `gt26_fd_2f` | `swap_tail_3f` | $\tau_{\nu_e}=2/3$ (BGK / FD / Swap) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 1.05 | 1.391 | 3.37 | $-21.62\%$ | $-17.14\%$ | $-19.62\%$ | $-19.60\%$ | $-27.32\%$ | — |
| 0.20 | 0.85 | 1.375 | 5.19 | $-12.68\%$ | $-9.82\%$ | $-11.52\%$ | $-10.39\%$ | $-17.69\%$ | $-9.70\% / -7.67\% / -14.08\%$ |
| 0.35 | 0.65 | 1.360 | 7.37 | $-1.34\%$ | $-1.01\%$ | $-1.22\%$ | $-1.18\%$ | $-5.20\%$ | $+2.02\% / +1.90\% / -1.25\%$ |
| 0.55 | 0.50 | 1.346 | 9.65 | $+9.19\%$ | $+6.74\%$ | $+8.44\%$ | $+9.87\%$ | $+6.71\%$ | $+12.05\% / +12.42\% / +10.08\%$ |
| 0.80 | 0.40 | 1.333 | 12.19 | $+17.26\%$ | $+12.41\%$ | $+15.97\%$ | $+15.95\%$ | $+16.32\%$ | — |

- **$R_\nu$ invariance (`summary.json`):** At $(L_x/L_e=0.65, E_x/E_e=1.360, \dot M=0.35)$, reducing $R_\nu = 40 \to 30\,\text{km}$ raises $L_{\rm crit,0}$ from `7.37` to `10.28 × 10^{52} erg s^-1` while leaving $\Delta L_{\rm crit}/L_{\rm crit}$ unchanged to 4 digits (`-1.3397%` vs. `-1.3397%`).
- **Emitted spectrum hardening ($\Delta\langle E_{\nu_e}\rangle$, `bg93_Lcrit_curves.csv`):** Across the illustrative endpoints ($L_x/L_e = 1.05 / 0.65 / 0.40$): `akaho_bgk_3f` & `gt26_edep_3f` `+1.46 / +1.04 / +0.71 MeV`; `ect_power_2f` `+1.09 / +0.75 / +0.50 MeV`; `gt26_edep_2f` `+1.28 / +0.93 / +0.65 MeV`; `gt26_fd_2f` `+1.29 / +0.93 / +0.66 MeV` (with $\pm 0.2\,\text{MeV}$ sawtooth from snapping $S(E_{\rm th}^+)$ to the first GL node above $E_{\rm th}$); `swap_tail_3f` `+1.95 / +1.23 / +0.68 MeV`.
- **Fixed-$L$ stalled shock-radius response (`fixed_L_shock_radius.csv`):**
  - $(L_x/L_e=0.85, E_x/E_e=1.375; \dot M=0.20, L_e=4.0\times 10^{52})$: $R_s = 115.2\,\text{km}$ (`none`) $\to$ `127.6 km` (`+10.8%`, BGK/`gt26_edep_3f`), `126.1 km` (`+9.5%`, `gt26_edep_2f`), `124.7 km` (`+8.3%`, `gt26_fd_2f`), `124.0 km` (`+7.7%`, ECT), **`135.9 km` (`+18.0%`, `swap_tail_3f`)**.
  - $(L_x/L_e=0.65, E_x/E_e=1.360; \dot M=0.35, L_e=5.8\times 10^{52})$: $R_s = 106.7\,\text{km}$ (`none`) $\to$ `107.8 km` (`+1.0%`, BGK/`gt26_edep_3f`), `107.7 km` (`+0.9%`, `gt26_edep_2f`/`gt26_fd_2f`), `107.5 km` (`+0.8%`, ECT), **`111.5 km` (`+4.5%`, `swap_tail_3f`)**.
- **FFC onset radius $r_{\rm FFC}$ and crossing depth $A/B$ (`sensitivity_rffc_AB.csv`, 0 fallbacks):**
  - Moving $r_{\rm FFC}$ outward from decoupling (all $r$) $\to$ mid ($r \ge 1.5 R_\nu$) $\to$ gain ($r \ge 0.55 R_s$) monotonically weakens $|\Delta L_{\rm crit}/L_{\rm crit}|$ by $\sim 33\%$ with no sign flip under fixed $\rho=10^{11}$: at $(L_x/L_e=0.85, E_x/E_e=1.375, A/B=0.40)$ `akaho`: `-12.68% → -10.87% → -8.50%`, `swap`: `-17.69% → -15.23% → -12.03%`; at $(L_x/L_e=0.50, E_x/E_e=1.346)$ `akaho`: `+9.19% → +7.80% → +6.21%`, `swap`: `+6.71% → +5.71% → +4.56%`. Unlike `arXiv:2605.18972v3` (which finds a sign flip between gain and decoupling triggers), our fixed-$(L, T, Y_e)$ 1D steady model omits dynamical decoupling-layer cooling feedback.
  - Crossing depth $A/B = 0.15 / 0.40 / 0.80$ (decoupling): at $(L_x/L_e=0.85, E_x/E_e=1.375)$ `akaho`: `-9.73% / -12.68% / -16.68%`, `gt26_fd_2f`: `-7.48% / -10.39% / -14.29%`, `swap`: `-13.76% / -17.69% / -22.82%`; at $(L_x/L_e=0.50, E_x/E_e=1.346)$ `akaho`: `+6.70% / +9.19% / +12.48%`, `swap`: `+4.93% / +6.71% / +8.96%`.

![r_ffc location sensitivity](fig3_rffc_sensitivity.png)

---

## Verification, Ablations, and Convergence Table

**Stage 0 checks (`summary.json`):**
- Rankine–Hugoniot jump ($R_s=150\,\text{km}, \dot M=0.3\,M_\odot/\text{s}$): `mass = 1.52e-16`, `mom = 0.0`, `energy = 9.75e-15`; no-dissociation compression ratio `5.8237`.
- Fast cubic $\ln T$ cooling table vs. 48-pt GL ($T=0.05\text{–}40\,\text{MeV}$): max rel. err **`3.69e-8`**.
- Conservation audit across all 8 schemes (both `minor_at_forward=True` and `False`, `r_eff = 0.400`, `P_e[hi,min] == R_high` asserted): max `rel_N_err = 3.17e-16`, `rel_ELN_err = 3.57e-15`, `rel_U_err = 1.76e-16`; strictly positive `min_f > 0` for 7/8 schemes (`gt26_fd_2f`: `min_fx_rel = -5.8e-4`, `fe1, feb1 > 0`).
- `A/B = 0` recovery `< 1e-13`; scale invariance (`L_e = 1 vs 3e52`) `< 1e-12`; unmixed luminosity recovery **`2.22e-16`**; analytic vs. numeric `(Lx/Le)_crit` **`1.85e-16`**.

**Extra physics ablations (`Lx/Le=0.85, Ex/Ee=1.375, A/B=0.4`, `summary.json`):**
- `akaho_bgk_3f`: `+14.52%` (fwd sep), `+14.05%` (oblique sep), `+13.92%` (fwd non-sep $R_\nu(E)\propto E^{0.2}$)
- `gt26_fd_2f`: `+11.59%` (fwd sep), `+11.23%` (oblique sep), `+10.79%` (fwd non-sep)
- `swap_tail_3f`: `+21.49%` (fwd sep), `+21.03%` (oblique sep), `+20.71%` (fwd non-sep)
- Sharp vs. smooth $r_{\rm FFC}=1.5 R_\nu$ step (`0` vs `5 km` $\tanh$, `akaho_bgk_3f`, $R_s=120\,\text{km}, \dot M=0.20, L_e=4\times 10^{52}$): `Q_gain = 2.8487` vs `2.8446 × 10^{51} erg/s` (`0.15%`), `tau = 0.3999` vs `0.4007` (`0.20%`).

### Convergence Table (`convergence_table.csv`, $L_x/L_e=0.85, E_x/E_e=1.375, L_e=4\times 10^{52}, \dot M=0.20, R_s=120\,\text{km}$)

| Axis | Setting | $\rho(R_\nu)$ [g cm$^{-3}$] | $\tau_{\nu_e}$ | $Q_{\rm gain}$ [$10^{51}$ erg/s] | `q_rat` (`akaho` / `gt26_edep_3f` / `gt26_fd_2f` / `swap`) |
|---|---|---:|---:|---:|---:|
| ODE | `Radau_1e-5` | `6.457477e+10` | `0.433448` | `2.851227` | — |
| ODE | **`Radau_1e-6_prod`** | **`6.457578e+10`** | **`0.433329`** | **`2.847379`** | — |
| ODE | `Radau_1e-9_ref` | `6.457584e+10` | `0.433301` | `2.845431` | — |
| ODE (indep.) | `RK4_Nr=600_indep` | `6.455811e+10` | `0.433300` | `2.845004` | — |
| ODE (indep.) | `RK4_Nr=1200_indep` | `6.456983e+10` | `0.433294` | `2.844387` | — |
| $(N_E, N_\mu)$ | `NE=24, Nmu=32` | — | — | — | `1.145224 / 1.145224 / 1.105143 / 1.215004` |
| $(N_E, N_\mu)$ | **`NE=48, Nmu=32_prod`** | — | — | — | **`1.145224 / 1.145224 / 1.115929 / 1.214908`** |
| $(N_E, N_\mu)$ | `NE=96, Nmu=32` | — | — | — | `1.145224 / 1.145224 / 1.121824 / 1.214878` |
| $(N_E, N_\mu)$ | `NE=48, Nmu=16` | — | — | — | `1.157948 / 1.157948 / 1.127533 / 1.231617` |
| $(N_E, N_\mu)$ | `NE=48, Nmu=64` | — | — | — | `1.144954 / 1.144954 / 1.115683 / 1.214553` |
| $(N_E, N_\mu)$ | `NE=96, Nmu=64_ref` | — | — | — | `1.144954 / 1.144954 / 1.121578 / 1.214523` |

`Radau_1e-6_prod` agrees with `Radau_1e-9_ref` to `0.0001%` in $\rho(R_\nu)$, `0.007%` in $\tau_{\nu_e}$, and `0.07%` in $Q_{\rm gain}$, and with independent `RK4_Nr=1200` to `<= 0.11%`. `akaho_bgk_3f`, `gt26_edep_3f`, and `swap_tail_3f` are converged to `<= 0.003%` in $N_E$ and `<= 0.03%` in $N_\mu$. `gt26_fd_2f` shows a `0.53%` shift from `NE=48` to `96` because $S(E_{\rm th}^+)$ snaps to the first GL node above $E_{\rm th}$.

**$R_s$-peak discretization & secondary-parameter audit (`summary.json`):**
- *Fine-$R_s$ (`0.2 km`) bounded peak check for $\tau_{\nu_e}=2/3$:* Because the partial-dissociation cap $0.35 v_1^2 = 8.8\,\text{MeV/nucleon}$ creates a peak corner at $R_s = 153.1\,\text{km}$, the coarse production $R_s$ grid introduces up to `0.4–0.5 pp` discretization scatter in $\tau_{\nu_e}=2/3$ shifts (`0.53 pp` max vs. the opacity-factor decomposition in `spectral_ratio_2d_surface.csv`). Refining $R_s$ to `0.2 km` confirms smooth monotonic $\dot M$-variation for fixed spectra $(L_x/L_e=0.70, E_x/E_e=1.35)$ under BGK + $\tau_{\nu_e}=2/3$: `-0.73%, -0.70%, -0.63%, -0.52%, -0.06%` across $\dot M = 0.10, 0.20, 0.35, 0.55, 0.80\,M_\odot\,\text{s}^{-1}$ (`0.67 pp` total span), and confirms the sign flip at $(L_x/L_e=0.65, E_x/E_e=1.36, \dot M=0.35)$ (`-1.34%` under $\rho=10^{11} \to +1.60\%$ at `0.2 km` vs. `+2.02%` on the production $R_s$ grid). Under $\rho=10^{11}$ with decoupling-layer FFC, $\Delta L_{\rm crit}/L_{\rm crit} = q_{\rm heat\_ratio}^{-1}-1$ is independent of the $R_s$ grid.
- *Secondary parameters ($L_{\bar\nu_e}/L_{\nu_e}$ and $Y_e$):* At $E_x/E_e=1.35, A/B=0.4$, varying $L_{\bar\nu_e}/L_{\nu_e} = 0.85 / 0.90 / 0.95$ shifts the analytic BGK threshold $(L_{\nu_x}/L_{\nu_e})_{\rm crit}$ by only `0.6264 / 0.6425 / 0.6577` ($\pm 0.016$), and varying $Y_e = 0.45 / 0.50 / 0.52$ shifts it by `0.6252 / 0.6425 / 0.6497` ($-0.017 / +0.007$) — smaller than both the inner-BC shift (`+0.046`) and the high-$E$ swap-ceiling shift (`-0.051`).

---

## Weakest Step and What Remains Open

- **Weakest step:** Imposing a parameterized single-crossing angular distribution (fixed $A/B$ and $W_{\rm min}=0.35$ at $r_{\rm eval}=2R_\nu$) inside a **1D steady-state** accretion shock with fixed $Y_e = 0.5$ and decoupled source luminosities/temperatures (no self-consistent PNS cooling feedback mapping $\dot M$ to source spectra, no $Y_e$ feedback on $X_n/X_p$, no multi-D convection/SASI lowering $L_{\rm crit}$, no dynamical ELN-crossing creation or time-dependent swapping evolution, plus the `0.53%–2 pp` $S(E_{\rm th}^+)$ GL-node-snapping sensitivity and minor single-bin $f_x$ dip in `gt26_fd_2f`).
- **Still open:** Full 2D/3D time-dependent GR radiation-hydrodynamics simulations with self-consistent in-situ multi-angle, multi-energy flavor conversion (dynamical ELN crossings, swapping episodes, collisional flavor instability, $Y_e$-dependent weak rates, multi-D convection/SASI, and PNS cooling feedback) comparing `akaho_bgk_3f`, `ECT-power/box`, and `GT26`-style closures end-to-end across progenitors.

## Reproduction Command

```bash
bash run.sh
```
100% self-contained (bundled 27-file `data_angave/`, zero network calls), regenerating every CSV, figure, and `summary.json` directly from `physics_bg.py` and `analyze_pc001513.py` (default `WORKERS=2`, ~27 min on 2 CPU cores).
