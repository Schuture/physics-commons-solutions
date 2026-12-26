# PC-001513 (`partial`): Feedback of Multi-Angle, Multi-Energy Fast Flavor Conversion Closures on the Burrows–Goshy Accretion-Shock Bifurcation

## Scope and Why This Is `partial`

The full problem asks how collective neutrino flavor conversion feeds back on core-collapse supernova (CCSN) explosion dynamics, shock revival, and emitted neutrino signals.

- **What is NOT claimed:** This is **not** a 2D/3D time-dependent general-relativistic radiation-hydrodynamics simulation with self-consistent in-situ ELN-crossing generation, multi-D convection/SASI, or neutrino quantum kinetics (QKE) coupled to fluid advection (which require $10^4\text{–}10^6$ core-hours). It also intentionally stays disjoint from `PC-000065` (microscopic periodic-box QKE closure derivation).
- **What IS solved here (rigorous, new, checkable):** A self-contained 1D steady-state **Burrows–Goshy (1993) stalled accretion-shock and gain-layer hydrodynamics model** (exact Rankine–Hugoniot strong-shock jump with Fe dissociation, photon + relativistic $e^\pm$ + nucleon EOS, exact free-nucleon weak heating/cooling, and implicit `Radau` IIA ODE integration) coupled to **8 conservation-checked multi-angle, multi-energy FFC subgrid prescriptions** applied to **genuine sign-reversing ELN–XLN angular crossings** (exact radial-luminosity preservation, $N$, ELN–XLN, $U$ conservation to $\le 3.6\times 10^{-15}$):
  1. `none`: unmixed baseline BG93 on the exact same pre-FFC crossing distribution.
  2. `akaho_bgk_3f`: Akaho et al. (2026, `arXiv:2601.08269v2`, Eqs. 1–5) — 3-flavor energy-independent BGK ($\eta = 1/3$ minor, $1 - \tfrac{2}{3}r_{\rm eff}$ major).
  3. `ect_box_2f`: Xiong & Wu (2026, `arXiv:2608.07773v2`, Eq. 25) — 2-flavor energy-independent box ECT ($\eta = 1/2$ minor, $1 - \tfrac{1}{2}r_{\rm eff}$ major).
  4. `ect_power_2f`: Xiong & Wu (2026, `arXiv:2608.07773v2`, Eq. 24) — 2-flavor energy-independent power-$1/2$ ECT.
  5. `gt26_edep_2f` / `gt26_edep_3f`: **faithful global-ELN** (`2608.06464v2` Eq. 14) piecewise-flat multi-energy closures fixing $P_e(E > E_{\rm th}, \text{minor}) = R_{\rm high}$ strictly (Eq. 15 $R_{\rm eq15}$ with Sec. II.2 $n_{\nu_e}+n_{\nu_x}=1$ normalization for `2f`; $1/3$ for `3f`), $P_{\bar\nu_e} = 1 - (1 - R_{\rm eb})w_{\rm ang}$, and solving a single flat low-$E$ amplitude $\alpha_{\rm lo}$ on $(f_e - f_x)$ for $E \le E_{\rm th} = 5.4\,T_{\nu_e}$ from exact global ELN conservation. *(Strictly asserts $P_e[E>E_{\rm th},\text{minor}] == R_{\rm high}$ with zero clamping inversion!)*
  6. `gt26_fd_2f`: **faithful crossing-scaled** `2608.06464v2` Eqs. (15), (17)–(20) closure replacing the flat low-$E$ survival with smooth unpinched Fermi–Dirac reshaping $F(E, \mathcal{T})$ continuous at $E = E_{\rm th}$ (global ELN Eq. 14, $P_e[E>E_{\rm th},\text{minor}] == R_{\rm eq15}$ asserted; also compared against the **unscaled literal isotropic** `2608.06464v2` limit `gt26_fd_unscaled`!).
  7. `swap_tail_3f`: near-complete high-energy swap ceiling ($P_e[E>E_{\rm th},\text{minor}] == 0.05$, $P_{\bar\nu_e,\rm min} = 1/3$, flat $\alpha_{\rm lo}$ below $E_{\rm th}$ from global ELN) probing the swapping-episode bound flagged in `arXiv:2608.07773v2`.

*(Revision note: an earlier draft enforced **angle-by-angle** ELN balance on `gt26_edep_*` / `swap_tail_3f`, which triggered a clamping branch setting $P_e(E\le E_{\rm th},\text{minor})=0$ and $P_e(E>E_{\rm th},\text{minor})=1$ — inverting high- and low-$E$ mixing. All 3 clamping-driven claims from that draft have been removed and replaced below with the verified global-ELN results; `fallbacks = 0` across all bifurcation, Fornax, and BG93 runs.)*

---

## Closest Prior Results and What Is New

1. **Akaho et al. (2026, `arXiv:2601.08269v2`):** Multi-angle neutrino radiation-hydrodynamics CCSN simulations using the **energy-independent 3-flavor BGK** prescription (Eqs. 1–5); demonstrated the accretion-rate bifurcation (enhancing shock revival in low-mass/low-$\dot M$ models, inhibiting higher-mass/high-$\dot M$ models). Did not test energy-dependent closures, `ECT-power/box`, or isolate the inner $\tau_{\nu_e} = 2/3$ BC feedback from spectral evolution.
2. **Gogilashvili et al. (2026, `arXiv:2605.18972v3`):** 1D+MLT GR simulations across $9.75\text{–}60\,M_\odot$ finding a **sign flip** with conversion location (enhancing shock revival when triggered near the gain region, hindering when triggered near the decoupling region).
3. **Goimil-García & Tamborra (2026, `arXiv:2608.06464v2`):** Derived multi-energy quasi-steady 2-flavor FFC closures (Eqs. 15–21, $E_{\rm th} = 5.4\,T_{\nu_e}$, global ELN Eq. 14, Sec. II.2 $n_{\nu_e}+n_{\nu_x}=1$, noting separability of $(E,\mu)$ as a caveat) without coupling them to CCSN accretion-shock hydrodynamics.
4. **Xiong & Wu (2026, `arXiv:2608.07773v2`):** Time-dependent QKE vs. effective classical transport (ECT `power-1/2` Eq. 24 and `box` Eq. 25), flagging swapping episodes as the main deviation from quasi-stationary ECT, without global CCSN shock-revival coupling.
5. **Background hydro/data references:** Murphy & Burrows (2008, `arXiv:0805.3345`), Fernández (2012, `arXiv:1111.0665`), Horowitz (2002, `astro-ph/0109209`), Vartanyan et al. (2019b, `arXiv:1906.08787`), Burrows et al. (2020, `arXiv:1909.04152`).

**New here:**
1. **Exact analytic bifurcation & structural collapse theorem:** Closed-form $(L_{\nu_x}/L_{\nu_e})_{\rm crit}$ for energy-independent BGK/ECT-box matches numerical root-finding to **`1.85e-16`**. Moreover, imposing global ELN conservation with uniform $R_{\rm high} = R_{\rm eb}$ and flat $\alpha_{\rm lo}$ below $E_{\rm th}$ forces $\alpha_{\rm lo} \equiv 1 - R_{\rm eb}$ identically — proving that `gt26_edep_3f` collapses identically to `akaho_bgk_3f`, and `gt26_edep_2f` ($R_{\rm eq15}\in[0.38,0.41]$) sits strictly between 3f BGK ($1/3$) and 2f ECT ($1/2$). Combined with `fixed_ratios`, this proves $\dot M$ enters the bifurcation **solely via spectral evolution** $(L_{\nu_x}/L_{\nu_e}, \langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle)(\dot M)$.
2. **True closure spread — high-$E$ swapping vs. low-$E$ FD reshaping:** Genuine energy-dependent separation from BGK requires **either** unequal high-$E$ vs. $\bar\nu_e$ mixing (`swap_tail_3f`, $R_{\rm high}=0.05$) — which **lowers** $(L_{\nu_x}/L_{\nu_e})_{\rm crit}$ by **`-8.5%`** (`0.6001 → 0.5493` at $E_x/E_e=1.40$), **more than doubling** enhancing Fornax snapshots (`5/33 → 11/33`) and deepening $\Delta L_{\rm crit}$ at $\dot M=0.10\text{–}0.35$ to **`-27.3%, -17.7%, -5.2%`** — **or** smooth thermal low-$E$ reshaping (`gt26_fd_2f`, crossing-scaled `0.6226` / `3/33` positive, vs. unscaled literal `2608.06464v2` `8/33` positive with huge swing `[-31.3%, +29.5%]`).
3. **Optical-depth inner-BC sign flip (`+2.5` to `+3.9 pp`):** Enforcing the physical $\tau_{\nu_e}(R_\nu) = 2/3$ neutrinosphere boundary instead of fixed $\rho(R_\nu) = 10^{11}\,\text{g cm}^{-3}$ systematically shifts $\Delta L_{\rm crit}/L_{\rm crit}$ **upward** by `+2.9–3.4 pp` (`akaho_bgk_3f`), `+2.5–3.1 pp` (`gt26_fd_2f`), and `+3.4–3.9 pp` (`swap_tail_3f`) — flipping $\dot M = 0.35\,M_\odot\,\text{s}^{-1}$ from helping to hindering for both `akaho_bgk_3f` (**`-1.34% → +2.03%`**) and `gt26_fd_2f` (**`-1.18% → +1.90%`**), while `swap_tail_3f` remains helping (**`-5.20% → -1.26%`**) because $\nu_e$ hardening raises $\kappa_{\nu_e}\propto\langle E_{\nu_e}^2\rangle$.

---

## Methods & Explicit Disclosures (`physics_bg.py`, `analyze_pc001513.py`)

- **Post-shock hydrodynamics & EOS:** Spherical steady-state BG93 equations in $\ln r$ integrated inward from $R_s$ to $R_\nu = 40\,\text{km}$ ($M_{\rm PNS} = 1.4\,M_\odot$, $Y_e = 0.5$) via implicit **`Radau` IIA** (`rtol=1e-6, atol=1e-8`, split cleanly at sharp $r_{\rm FFC}$ when $R_\nu < r_{\rm FFC} < R_s$). Exact Rankine–Hugoniot strong-shock jump with Fe dissociation $q_{\rm diss} = 8.8\,\text{MeV/nucleon}$ (exact across $R_s \le 205\,\text{km}$). EOS: ideal non-relativistic dissociated nucleons + photons + ultra-relativistic $e^\pm$ pairs ($g_{\rm eff} = 11/4$).
- **Weak rates & disclosures:**
  - LO + Horowitz (2002, Eqs. 24–25, floored at `0.05`) charged-current cross sections ($q^+$ vs. QW96 at $100\,\text{km}$: `4.094e20` vs `4.023e20 erg g^-1 s^-1`). Exact all-orders H02 Eq. (22) shifts `q_heat_ratio` by `-0.015%` to `-0.117%`. Exact non-degenerate Fermi–Dirac $e^\pm$ cooling (`1.436e20` vs QW96 `1.45e20 erg g^-1 s^-1` at $T=2\,\text{MeV}$) via pure-float 241-pt piecewise-cubic $\ln T$ table (`max rel err = 3.69e-8` vs 48-pt GL).
  - *Normalization & minor-convention disclosures:* (a) `2608.06464v2` Sec. II.2 normalizes $n_{\nu_e} + n_{\nu_x} = 1$ (implemented verbatim in our R1 `gt26_*` code; note `R = 0.402` at `Mdot=0.20`); (b) $T_{\nu_e} = \langle E_{\nu_e}\rangle / 3.15$ (unpinched FD $\alpha=2.0$) vs. pinched $\langle E_{\nu_e}\rangle / 3.30$ ($\alpha=2.3$) shifts `q_heat_ratio` by $\sim 0.4\text{–}0.5\,\text{pp}$; (c) using $E_\nu$ rather than $E_e - m_e$ in the heating kernel shifts `q_heat_ratio` by $+0.34\text{–}0.53\,\text{pp}$; (d) $\tau_{\nu_e} = 2/3$ BC uses CC absorption only (omitting NC $\nu\text{–}N$ scattering, independently verified by `verify-11257` to affect $\kappa_1/\kappa_0$ by $<0.4\%$).
- **Genuine ELN–XLN crossing & data:** On the forward cone $[\mu_0(2R_\nu), 1]$ ($\mu_0 = \sqrt{3}/2$, 32-pt GL; 48-pt composite GL energy grid on $[0.05, 100]\,\text{MeV}$), `build_crossing_angular_profiles` builds positive `(g_e, g_eb, g_x)` with exact unit norm and exact species radial luminosities (`L_obs` recovery error **`2.22e-16`**), minor negative-ELN sector ($W_{\rm min}=0.35$) at the forward peak, exact depth $|I_</I_>| = A/B$. Bundled real 3D Fornax data: 27 `Angavedata_forPublic/d*M_inu*.dat` files in [`data_angave/`](data_angave/) (935 KB; `inu2` verified single-species $L_{\nu_x}$: `139.268806` vs `139.268799`). All `dL_crit_pct` compare against `scheme="none"` on the **same pre-FFC crossing profile**.
- **Fallback & positivity audit:** **`r1_fallbacks = {"bifurcation": 0, "fornax": 0}`** (and `0` in all BG93 runs). Strict `assert abs(P_e_hi_min - R_high) < 1e-12` passed on every point in `physics_bg.py` and `eval_ffc_radial_factor`. In `gt26_fd_2f`, exact energy-by-energy conservation leaves a tiny negative dip in $f_x$ at a single bin (`min_fx_rel = -5.8e-4` at the test point, reaching `-7.6e-4` on `9M t=0.20 s`; `min_Sx_rel = -4.6e-4`; $f_e, f_{\bar\nu_e} > 0$ strictly everywhere), matching the tiny dip also present in literal unscaled `2608.06464v2` (`min_Sx_rel ~ -1e-4 to -6e-4`).

---

## Results

### 1. Heating-Rate Bifurcation Curves & 33 Real 3D Fornax Snapshots (Fig. 1)

At $A/B = 0.4$ and $L_{\bar\nu_e}/L_{\nu_e} = 0.90$, $E_e = 12.0\,\text{MeV}$, $E_{\bar\nu_e} = 14.5\,\text{MeV}$ (`bifurcation_curves.csv`, **0 fallbacks**):

| $E_x / E_e$ | `akaho_bgk_3f` | `ect_box/pow_2f` | `gt26_edep_2f` | `gt26_edep_3f` | `gt26_fd_2f` | `swap_tail_3f` |
|---:|---:|---:|---:|---:|---:|---:|
| 1.20 | 0.8025 | 0.8025 | 0.8025 | 0.8025 | 0.8423 | 0.7539 |
| 1.30 | 0.6899 | 0.6899 | 0.6899 | 0.6899 | 0.7192 | 0.6390 |
| **1.40** | **0.6001** | **0.6001** | **0.6001** | **0.6001** | **0.6226** | **0.5493** |
| 1.50 | 0.5274 | 0.5274 | 0.5274 | 0.5274 | 0.5453 | 0.4780 |
| 1.60 | 0.4678 | 0.4678 | 0.4678 | 0.4678 | 0.4826 | 0.4204 |
| 1.80 | 0.3767 | 0.3767 | 0.3767 | 0.3767 | 0.3879 | 0.3340 |

- **Exact closed-form check ($E_x/E_e = 1.40, A/B = 0.4$):** analytic `0.60010422` vs. numerical `akaho_bgk_3f` and `ect_box_2f` `0.60010422` (max rel. err **`1.85e-16`**). `gt26_edep_2f`, `gt26_edep_3f`, and `ect_power_2f` share the identical zero-crossing curve (because uniform $R_{\rm high}=R_{\rm eb}$ cancels in $\Delta\dot Q = 0$).
- **33 real 3D Fornax snapshots (`fornax_snapshots_heating_shift.csv`, $A/B = 0.4$, 0 fallbacks):**
  - `akaho_bgk_3f` & `gt26_edep_3f`: **`5/33` positive**, `28/33` negative (`[-21.45%, +16.35%]`).
  - `gt26_edep_2f`: **`5/33` positive**, `28/33` negative (`[-19.84%, +14.57%]`, `0` sign flips vs. BGK).
  - `gt26_fd_2f` (crossing-scaled $w_{\rm ang}=(1,0.4)$): **`3/33` positive**, `30/33` negative (`[-20.64%, +14.89%]`, `2` nominal sign flips at `NE=48`, incl. `9M t=0.20 s: +1.32% → -0.80%`; **however**, `NE=48/96/192` refinement shows this `-0.80%` flip is a `~2 pp` $S(E_{\rm th}^+)$ GL-node-snapping artifact: `NE=48 → -0.80% (T_eff=3.403 MeV)`, `NE=96 → +1.36% (3.663)`, `NE=192 → +0.99% (3.615)` [`Mdot=0.35: +1.19% / +0.46% / +1.39%`], so `gt26_fd_2f` does **not** robustly flip `9M t=0.20 s`).
  - **`swap_tail_3f` ($R_{\rm high}=0.05$):** **`11/33` positive**, `22/33` negative (`[-23.13%, +24.22%]`, **`6` sign flips vs. BGK**, more than doubling positive snapshots; `9M t=0.20/0.50/0.70 s: +5.74% / +24.22% / +23.59%`).
  - **`gt26_fd_unscaled`** (literal isotropic `2608.06464v2` Eq. 15+17+18+14, $r_{\rm eff}=1$): **`8/33` positive**, `25/33` negative (`[-31.33%, +29.49%]`, `3` sign flips; `9M t=0.20/0.50/0.70 s: +4.52% / +29.49% / +28.99%`).

![Bifurcation map and 33 Fornax snapshots](fig1_bifurcation_map_fornax.png)

### 2. Self-Consistent BG93 Critical Luminosity Curves $L_{\nu_e,\rm crit}(\dot M)$ (Fig. 2, `bg93_Lcrit_curves.csv`)

Base model (`accretion_coupled`, $\rho(R_\nu) = 10^{11}\,\text{g cm}^{-3}$, $R_\nu = 40\,\text{km}$, $A/B = 0.4$, $r_{\rm FFC}$ = decoupling; true $R_{\rm gain} = 71.9\text{–}74.0\,\text{km}$ walking outward from cooling peak $R_{\rm cool,pk} = 48.8\text{–}49.5\,\text{km}$):

| $\dot M$ [$M_\odot$/s] | $L_x/L_e$ | $E_x/E_e$ | $L_{\rm crit,0}$ [$10^{52}$] | $R_s / R_{\rm gain}$ [km] | `akaho_bgk_3f` / `gt26_edep_3f` | `ect_box/pow_2f` | `gt26_edep_2f` | `gt26_fd_2f` | `swap_tail_3f` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 1.05 | 1.391 | 3.37 | 160.0 / 72.7 | $-21.62\%$ | $-17.14\%$ | $-19.62\%$ | $-19.59\%$ | **$-27.32\%$** |
| 0.20 | 0.85 | 1.375 | 5.19 | 160.0 / 73.8 | $-12.68\%$ | $-9.82\%$ | $-11.52\%$ | $-10.39\%$ | **$-17.69\%$** |
| 0.35 | 0.65 | 1.360 | 7.37 | 154.7 / 74.0 | $-1.34\%$ | $-1.01\%$ | $-1.22\%$ | $-1.18\%$ | **$-5.20\%$** |
| 0.55 | 0.50 | 1.346 | 9.65 | 145.0 / 73.1 | $+9.19\%$ | $+6.74\%$ | $+8.44\%$ | $+9.87\%$ | **$+6.71\%$** |
| 0.80 | 0.40 | 1.333 | 12.19 | 135.3 / 71.9 | $+17.26\%$ | $+12.41\%$ | $+15.97\%$ | $+15.95\%$ | **$+16.32\%$** |

*(Negative $\Delta L_{\rm crit}/L_{\rm crit}$ helps shock revival.)*

- **Emitted spectrum hardening ($\Delta\langle E_{\nu_e}\rangle$, `bg93_Lcrit_curves.csv`):** At $\dot M = 0.10 / 0.35 / 0.80$: `akaho_bgk_3f` & `gt26_edep_3f` `+1.46 / +1.04 / +0.71 MeV`; `ect_power_2f` `+1.09 / +0.75 / +0.50 MeV`; `gt26_edep_2f` `+1.28 / +0.93 / +0.65 MeV`; `gt26_fd_2f` `+1.29 / +0.93 / +0.66 MeV` (note $\pm 0.2\text{ MeV}$ sawtooth across $\dot M$ from snapping $S(E_{\rm th}^+)$ to the first GL node above $E_{\rm th}$; see Convergence); `swap_tail_3f` **`+1.95 / +1.23 / +0.68 MeV`**.
- **Pure BG93 scaling (`fixed_ratios_Lx070`, $L_x/L_e = 0.70, E_x/E_e = 1.35$):** $L_{\rm crit,0} \propto \dot M^{0.728}$ ($L_{\rm crit}(0.35) = 7.91\times 10^{52}\,\text{erg s}^{-1}$), and $\Delta L_{\rm crit}/L_{\rm crit}$ is **invariant across all 5 $\dot M$** for every single scheme (`akaho/gt26_edep_3f: -3.52%`, `gt26_edep_2f: -3.20%`, `ect_box/pow_2f: -2.66%`, `gt26_fd_2f: -1.80%`, `swap_tail_3f: -7.61%`), isolating spectral evolution as the driver of the accretion-rate bifurcation.
- **Fixed-$L$ stalled shock-radius response (`fixed_L_shock_radius.csv`):**
  - $\dot M = 0.20, L_e = 4.0\times 10^{52}$: $R_s = 115.2\,\text{km}$ (`none`) $\to$ `127.6 km` (`+10.8%`, BGK/`gt26_edep_3f`), `126.1 km` (`+9.5%`, `gt26_edep_2f`), `124.7 km` (`+8.3%`, `gt26_fd_2f`), `124.0 km` (`+7.7%`, ECT), **`135.9 km` (`+18.0%`, `swap_tail_3f`)**.
  - $\dot M = 0.35, L_e = 5.8\times 10^{52}$: $R_s = 106.7\,\text{km}$ (`none`) $\to$ `107.8 km` (`+1.0%`, BGK/`gt26_edep_3f`), `107.7 km` (`+0.9%`, `gt26_edep_2f`/`gt26_fd_2f`), `107.5 km` (`+0.8%`, ECT), **`111.5 km` (`+4.5%`, `swap_tail_3f`)**.

![BG93 critical luminosity bifurcation](fig2_bg93_Lcrit_bifurcation.png)

### 3. Inner Boundary Condition ($\tau_{\nu_e}=2/3$ vs. $\rho=10^{11}$), $R_\nu$, $r_{\rm FFC}$, and $A/B$ Sensitivity (Fig. 3)

**Inner BC & $R_\nu$ check across $\dot M$ (`bc_check_Mdot035` + `bc_check_all_mdot_tau23` in `summary.json`):**
| $\dot M$ [$M_\odot$/s] | Inner BC | $R_\nu$ [km] | $L_{\rm crit,0}$ [$10^{52}$] | `akaho_bgk_3f` | `gt26_fd_2f` | `swap_tail_3f` | BC shift (BGK / FD / Swap) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.20 | $\rho=10^{11}$ | 40 | 5.19 | $-12.68\%$ | $-10.39\%$ | $-17.69\%$ | — |
| 0.20 | $\tau_{\nu_e}=2/3$ | 40 | 5.01 | $-9.70\%$ | $-7.67\%$ | $-14.08\%$ | $+2.98 / +2.72 / +3.61$ pp |
| **0.35** | **$\rho=10^{11}$** | **40** | **7.37** | **$-1.34\%$** | **$-1.18\%$** | **$-5.20\%$** | — |
| **0.35** | **$\rho=10^{11}$** | **30** | **10.28** | **$-1.34\%$** | — | — | $0.00$ pp ($R_\nu$-invariant!) |
| **0.35** | **$\tau_{\nu_e}=2/3$** | **40** | **7.28** | **$+2.03\%$** | **$+1.90\%$** | **$-1.26\%$** | **$+3.37 / +3.08 / +3.94$ pp** |
| 0.55 | $\rho=10^{11}$ | 40 | 9.65 | $+9.19\%$ | $+9.87\%$ | $+6.71\%$ | — |
| 0.55 | $\tau_{\nu_e}=2/3$ | 40 | 9.83 | $+12.05\%$ | $+12.41\%$ | $+10.08\%$ | $+2.86 / +2.54 / +3.37$ pp |

- **Physical insight:** Moving from $\rho = 10^{11}$ to the self-consistent optical-depth BC $\tau_{\nu_e} = 2/3$ shifts $\Delta L_{\rm crit}/L_{\rm crit}$ **consistently upward** across all 3 $\dot M$ and all 3 closures — largest for `swap_tail_3f` (`+3.4 to +3.9 pp`) because it hardens $\nu_e$ the most — turning both `akaho_bgk_3f` (`-1.34% → +2.03%`) and `gt26_fd_2f` (`-1.18% → +1.90%`) from *helping* to *hindering* at $\dot M = 0.35$. By contrast, changing $R_\nu = 40 \to 30\,\text{km}$ leaves $\Delta L_{\rm crit}/L_{\rm crit}$ unchanged to **4 significant digits** (`-1.3397%` vs `-1.3398%`).

**FFC onset radius $r_{\rm FFC}$ and crossing depth $A/B$ (`sensitivity_rffc_AB.csv`, 0 fallbacks):**
- Moving $r_{\rm FFC}$ outward from decoupling (all $r$) $\to$ mid ($r \ge 1.5 R_\nu$) $\to$ gain ($r \ge 0.55 R_s$) **monotonically weakens** $|\Delta L_{\rm crit}/L_{\rm crit}|$ by $\sim 33\%$ with **no sign flip** (e.g., $\dot M=0.20, A/B=0.40$ `akaho`: `-12.68% → -10.87% → -8.50%`, `swap`: `-17.69% → -15.23% → -12.03%`; $\dot M=0.55$: `akaho`: `+9.19% → +7.80% → +6.21%`). Unlike `arXiv:2605.18972v3` (which finds a **sign flip** — enhancing in the gain region, hindering in decoupling), our fixed-$(L, T, Y_e)$ 1D steady model matches that direction at $\dot M = 0.55$ but cannot flip sign at $\dot M = 0.20$ because it omits dynamical decoupling-layer cooling feedback.
- Crossing depth $A/B = 0.15 / 0.40 / 0.80$ (decoupling): $\dot M=0.20$ `akaho/gt26_edep_3f`: `-9.73% / -12.68% / -16.68%`, `gt26_fd_2f`: `-7.48% / -10.39% / -14.29%`, `swap_tail_3f`: `-13.76% / -17.69% / -22.81%`; $\dot M=0.55$: `akaho`: `+6.70% / +9.19% / +12.48%`, `swap`: `+4.93% / +6.71% / +8.96%`.

![r_ffc location sensitivity](fig3_rffc_sensitivity.png)

---

## Verification, Ablations, and Convergence Table

**Stage 0 checks (`summary.json`):**
- Rankine–Hugoniot jump ($R_s=150\,\text{km}, \dot M=0.3\,M_\odot/\text{s}$): `mass = 1.52e-16`, `mom = 0.0`, `energy = 9.75e-15`; no-dissociation compression ratio `5.8237`.
- Fast cubic $\ln T$ cooling table vs. 48-pt GL ($T=0.05\text{–}40\,\text{MeV}$): max rel. err **`3.69e-8`**.
- Conservation audit across all 8 schemes (both `minor_at_forward=True` and `False`, `r_eff = 0.400`, `P_e[hi,min] == R_high` asserted): max `rel_N_err = 3.17e-16`, `rel_ELN_err = 3.57e-15`, `rel_U_err = 1.76e-16`; strictly positive `min_f > 0` for 7/8 schemes (`gt26_fd_2f`: `min_fx_rel = -5.8e-4`, `fe1, feb1 > 0`).
- `A/B = 0` recovery `< 1e-13`; scale invariance (`L_e = 1 vs 3e52`) `< 1e-12`; unmixed luminosity recovery **`2.22e-16`**; analytic vs. numeric `(Lx/Le)_crit` **`1.85e-16`**.

**Extra physics ablations (`Mdot=0.20, Lx/Le=0.85, A/B=0.4`, `summary.json`):**
- `akaho_bgk_3f`: `+14.52%` (fwd sep), `+14.05%` (oblique sep), `+13.92%` (fwd non-sep $R_\nu(E)\propto E^{0.2}$)
- `gt26_fd_2f`: `+11.59%` (fwd sep), `+11.23%` (oblique sep), `+10.79%` (fwd non-sep)
- `swap_tail_3f`: `+21.49%` (fwd sep), `+21.03%` (oblique sep), `+20.71%` (fwd non-sep)
*(Non-separable $R_\nu(E)\propto E^{0.2}$ softens heating by `0.6–0.8 pp`; minor-sector orientation shifts by `0.4–0.5 pp`.)*
- Sharp vs. smooth $r_{\rm FFC}=1.5 R_\nu$ step (`0` vs `5 km` $\tanh$): `Q_gain = 2.7040` vs `2.7019` (`0.08%`), `tau = 0.4379` vs `0.4385` (`0.13%`).

### Convergence Table (`convergence_table.csv`, $\dot M=0.20, L_x/L_e=0.85, L_e=4\times 10^{52}, R_s=120\,\text{km}$)
| Axis | Setting | $\rho(R_\nu)$ [g cm$^{-3}$] | $\tau_{\nu_e}$ | $Q_{\rm gain}$ [$10^{51}$ erg/s] | `q_rat` (`akaho` / `gt26_edep_3f` / `gt26_fd_2f` / `swap`) |
|---|---|---:|---:|---:|---:|
| ODE | `Radau_1e-5` | `7.873000e+10` | `0.453111` | `2.712267` | — |
| ODE | **`Radau_1e-6_prod`** | **`7.873052e+10`** | **`0.452981`** | **`2.703463`** | — |
| ODE | `Radau_1e-9_ref` | `7.873060e+10` | `0.452950` | `2.699081` | — |
| ODE (indep.) | `RK4_Nr=600_indep` | `7.870277e+10` | `0.452949` | `2.698390` | — |
| ODE (indep.) | `RK4_Nr=1200_indep` | `7.872135e+10` | `0.452942` | `2.696799` | — |
| $(N_E, N_\mu)$ | `NE=24, Nmu=32` | — | — | — | `1.145224 / 1.106946* / 1.105143 / 1.215004` |
| $(N_E, N_\mu)$ | **`NE=48, Nmu=32_prod`** | — | — | — | **`1.145224 / 1.108152* / 1.115929 / 1.214908`** |
| $(N_E, N_\mu)$ | `NE=96, Nmu=32` | — | — | — | `1.145224 / 1.108461* / 1.121824 / 1.214878` |
| $(N_E, N_\mu)$ | `NE=48, Nmu=16` | — | — | — | `1.157948 / 1.113363* / 1.127533 / 1.231617` |
| $(N_E, N_\mu)$ | `NE=48, Nmu=64` | — | — | — | `1.144954 / 1.108053* / 1.115683 / 1.214553` |
| $(N_E, N_\mu)$ | `NE=96, Nmu=64_ref` | — | — | — | `1.144954 / 1.108362* / 1.121578 / 1.214523` |

*\*Legacy `energy_angle` rows for the old `gt26_edep_3f` are retained for auditability; the R1 `gt26_edep_3f` is identically equal to `akaho_bgk_3f` (`1.145224` prod / `1.144954` ref). `swap_tail_3f` is converged to `0.003%` in $N_E$ and `0.03%` in $N_\mu$. `gt26_fd_2f` shows a `0.53%` shift `NE=48→96` because the continuity point $S(E_{\rm th}^+)$ uses the first GL node strictly above $E_{\rm th}$ (also responsible for the small $\pm 0.2\,\text{MeV}$ sawtooth in `dEe_obs_MeV`).*

---

## Weakest Step and What Remains Open

- **Weakest step:** Imposing a parameterized single-crossing angular distribution (fixed $A/B$ and $W_{\rm min}=0.35$ at $r_{\rm eval}=2R_\nu$) inside a **1D steady-state** accretion shock with fixed $Y_e = 0.5$ and decoupled source luminosities/temperatures (no self-consistent PNS cooling feedback, no $Y_e$ feedback on $X_n/X_p$, no multi-D convection/SASI lowering $L_{\rm crit}$, no dynamical ELN-crossing creation or time-dependent swapping evolution, and the `~0.53%–2 pp` $S(E_{\rm th}^+)$ GL-node-snapping sensitivity — which eliminates any robust `9M t=0.20 s` flip — and `-5.8e-4` to `-7.6e-4` minor $f_x$ dip in `gt26_fd_2f`).
- **Still open:** Full 2D/3D time-dependent GR radiation-hydrodynamics simulations with self-consistent in-situ multi-angle, multi-energy flavor conversion (including $Y_e$-dependent weak rates, swapping episodes, collisional flavor instability, and PNS cooling feedback) comparing `akaho_bgk_3f`, `ECT-power/box`, and `GT26`-style closures end-to-end across progenitors.

## Reproduction Command

```bash
bash submission/PC-001513/run.sh
```
100% self-contained (bundled 27-file `submission/PC-001513/data_angave/`, zero network calls, zero `result.json`), runs on 1 CPU core. *(Note: the R1 targeted patch for `gt26_*` and `swap_tail_3f` used `.tmp/pc001513/rerun_r1.py` on 2 cores, 798 s, leaving verified `none/akaho/ect` rows untouched; full `run.sh` matches verbatim.)*
