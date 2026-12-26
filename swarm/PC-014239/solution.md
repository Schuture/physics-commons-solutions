# PC-014239 — Does the Local Cold-Pulse Mechanism Apply to Gas, Pellet, and Molecular-Beam Injection?

**Recommended verdict:** `partial` (rigorous quantitative test of **SMBI** and **gas puff** using published experimental profiles and two independent local quasilinear transport models; **pellet injection is not quantitatively simulated** because no public time-resolved pellet cold-pulse density/temperature profile dataset was located in open repositories/arXiv).

---

## 1. Exact Claim & Scope

Within **1D cylindrical coupled $(T_e, T_i)$ enthalpy-conserving energy transport** driven by two independent local quasilinear models—**QLKNN-hyper-10D** (van de Plassche et al., *Phys. Plasmas* **27**, 022310, 2020; `arXiv:1911.05617`, trained on $3\times 10^8$ QuaLiKiz runs) and a **4-field collisional reactive fluid ITG/TEM dispersion model** (Nordman, Weiland & Jarmén, *Nucl. Fusion* **30**, 983, 1990)—evaluated on extracted profiles from three published discharges, we find:

1. **EAST SMBI (`#75609` reversing, `#75592` non-reversing; Liu et al. 2018, `arXiv:1810.05352`):**
   - **Sign, amplitude, and timing (in-domain $\rho \in [0.06, 0.55]$; $\rho_{\rm BC} = 0.59$):** Using the exact vector-extracted $n_e(\rho, t)$ and $T_e(0.59, t)$ from Fig. 3 and smooth fit to Fig. 6 ($T_{e0} = 1627\,\text{eV}$, RMSE $= 26.7\,\text{eV}$), local `QLKNN-hyper-10D` with realistic Ohmic flat $T_i$ ($T_i/T_e(0) = 0.50$, $A_{Ti}/A_{Te} = 0.45$, $P_{\rm ohm,0} = 0.50\,\text{MW}$) produces a **TEM-driven core $T_e(\rho=0.08)$ reversal of $+1.72\%$ ($+29.5\,\text{eV}$ at axis) peaking at $24.25\,\text{ms}$** at `(N_r=45, dt=0.25, n_picard=6, res=1.8e-2)`, and **`+2.13%` (`+35.6 eV` at axis) at `26.0 ms` when Picard-converged (`n_picard=25, relax=0.25, res=7.3e-3`)**, vs. experimental `EAST Fig. 3` $T_e(0.08)$ in `[28, 35] ms`: mean **`+2.87%`**, range **`[+2.37%, +3.47%]`**, peaking **`+3.61%` at `39–40 ms`**. (Independent conservative-FV BE verification by `@verifier-1` at `n_picard=60, relax=0.10, res=9.97e-5` gave `+2.146% @ 26.00 ms`.) With the **charge-conserving** (`w_se - w_De`) recalibrated Weiland 4-field fluid model (`FluidITGTEM`, single-point $C_{\rm QL}=113.50$ matched to `QLKNN10D` $q_{e,43}=2.387$ at EAST $\rho=0.43, t=0$), the reversal is **`+3.00%` (`+44.4 eV`) at `56.5 ms`** (`P_ohm0 = 0.389 MW`, `TEM43: 0.98 → 0.25`; at old `C_QL=18.31`: `+0.30% @ 18.75 ms`).
   - **Causal ablations:** Removing the SMBI density pulse drops the reversal to **$+0.31\%$ ($+4.7\,\text{eV}$)** (`ohmic_TEM_bc059_nopulse`); switching to ITG-dominated ($A_{Ti}/A_{Te}=1.0$) kills it (**$+0.21\%$, min $-3.52\%$**); omitting $\partial_t n_e$ enthalpy terms leaves **$+0.99\%$ at $19.25\,\text{ms}$** (so local TEM suppression accounts for $+0.99\%$ and inward-diffusing particle enthalpy $+T\partial_t n_e - \frac{5}{2}\Gamma\cdot\nabla T$ adds $+0.73\%$); replacing enthalpy with cold local dilution ($-\frac{3}{2}T\partial_t n_e$) drives core cooling (**$-5.85\%$**). Driving `QLKNN10D` with Fig. 3's directly plotted $a/L_n(t)$ curves gives **`+0.11%` (min `-5.76%`)** because our 5-knot PCHIP smooths EAST's $\rho=0.28\text{–}0.49$ density shelf and inflates $A_n(0.436)$ from **`4.01`** (direct Fig. 3) to **`5.54`**, crossing `QLKNN10D`'s sharp TEM threshold cliff at **$A_{n,\rm crit}\approx 5.0$** (`qe_TEM = 0.000` at `An=5.0` $\to$ `0.729` at `5.2` $\to$ `2.130` at `5.5`), exposing knife-edge threshold sensitivity.
   - **Density threshold ($n_{e,\rm crit}$):** Scaling $n_{e0} \in [0.6, 2.6]\times 10^{19}\,\text{m}^{-3}$ at **fixed** $A_{Ti}/A_{Te}=0.45$ weakens the reversal ($+3.45\% \to +0.99\%$) **without eliminating it** (`TEM43 = 1.00` throughout). Adding a **parameterized** LOC$\to$SOC proxy for collisional $Q_{ei}\propto n_e^2$ ion heating ($A_{Ti}/A_{Te}: 0.40 \to 0.88$, $T_i/T_e: 0.48 \to 0.70$) produces a **sharp cutoff at $n_{e0} \approx 1.2\text{–}1.3\times 10^{19}\,\text{m}^{-3}$** (`dTe = 0.00%`, `min = -5.41%` at `#75592`'s $1.6\times 10^{19}\,\text{m}^{-3}$), matching the measured $n_{e,\rm crit} = (1.35\pm 0.25)\times 10^{19}\,\text{m}^{-3}$ (Liu et al. 2018).
   - **Core fluctuation discrepancy (major tension with purely local model):** In every TEM-reversing `QLKNN10D` run (and in 48-sample LHS over unmeasured Ohmic parameters), local mid-radius $\gamma_{\rm max}$ **drops** ($\rho=0.43$: $0.041 \to 0.009$, $-78\%$) and core $\gamma_{\rm max}(\rho=0.18)$ stays **near zero** (`median = 0.00`). By contrast, EAST Fig. 5 DBS $\tilde n_e$ at $\rho = 0.01, 0.04, 0.10, 0.24$ **spikes $1.9\text{–}5.5\times$ peaking at $15\,\text{ms}$** while $\rho = 0.66$ drops to $0.72\times$. A coupled 1D Fisher-KPP turbulence-spreading test ($D_I = 0.5 a^2/\tau_s$, edge burst $3\times$) produces a prompt core intensity rise ($I/I_0 = 1.46$ at $t=15\,\text{ms}$, peak **`2.05` at `2.5 ms`**) — qualitatively closer to DBS than local $\gamma_{\rm max}$, though coupling $\chi_e \propto I$ damps the $T_e$ rise slightly ($+1.63\%$). Caveat: DBS near core cutoff can also be affected by density-shift refraction/wavenumber shifts (Liu et al. 2018).
   - **Resistive Ohmic constraint:** Spitzer skin times $\tau_R = \mu_0 a^2/\eta_\parallel$ are $3357\,\text{ms}$ (EAST), $1230\,\text{ms}$ (HL-2A), and $102\,\text{ms}$ (ADITYA-U), and fundamental Bessel $J_{01}$ eigenmode decay times $\tau_R / 5.783$ are **`580 ms` (EAST), `213 ms` (HL-2A), and `17.6 ms` (ADITYA-U)** (with an outer $0.15a$ layer in ADITYA-U diffusing in **`2.3 ms`**)—so core $j_0(r)$ is frozen during the cold pulse ($P_{\rm ohm} = \eta j_0^2 \propto T_e^{-3/2}$, stabilizing: EAST $+1.48\%$ at $25.2\,\text{ms}$), NOT instantaneously re-equilibrated to global constant-$I_p$ Spitzer ($P_{\rm ohm} \propto T_e^{+3/2} V_{\rm loop}^2$, which erroneously drives runaway heating $+181\%$ in ADITYA-U and $+3.29\%$ in high-$n_e$ EAST `#75592`).

2. **ADITYA-U Gas Puff (`#36136`; Alageshan et al. 2026, `arXiv:2602.19676`; baseline Macwan et al., *Nucl. Fusion* 61, 096029, 2021):**
   - **Collisionality regime discovery:** Normalized collisionality is **$\nu^* = 1.42\text{–}2.85$ on $\rho\in[0.25, 0.81]$** (and `1.42–197` across `[0.01, 0.87]`, `779` at axis), **100% above QLKNN-hyper-10D's training ceiling ($\nu^* = 1.0$)**, so `QLKNN10D` requires clamping; the Weiland 4-field fluid model evaluates full $\nu^*$ without ceiling.
   - **Time-dependent reversal timing:** Driving the measured 1 ms density ramp (`before` $\to$ `after`, Fig. 1c) reproduces the **measured $3\text{–}4\,\text{ms}$ peak timing**: `QLKNN10D` gives $+2.88\%$ ($+8.7\,\text{eV}$) at **$3.70\,\text{ms}$**; fixed charge-conserving `FluidITGTEM` (`C_QL=113.50`) gives **`+1.92%` (`+5.8 eV`) at `3.60 ms`** (`frozen-j0`: **`+2.35% @ 6.20 ms`**; `QLKNN10D frozen-j0`: $+2.31\%$ at $4.90\,\text{ms}$).
   - **Radial snapshot comparison vs. GTC:** In fixed charge-conserving `FluidITGTEM`, at outer $\rho \in [0.55, 0.78]$, $\chi_{e,\rm turb}$ drops **`53.4%`** (`0.392 → 0.183 m^2/s`, same sign as GTC's `-84%` in $D_e$, though smaller magnitude under the local 4-field closure; earlier `-84.2%` came from the `w_se - w_Di` bug, now fixed). At inner $\rho \in [0.30, 0.52]$, flattening $A_n \to 0.2\text{–}1.1$ boosts $\eta_e = A_{Te}/A_n \gg 1$ and excites a strong local $\eta_e$-TEM spike (`0.037 → 0.577 m^2/s`, **`+1467%`**)—an artifact absent in global GTC where modes localize near $\psi/\psi_X = 0.5\to 0.75$ ($\rho \approx 0.7\text{–}0.87$).

3. **HL-2A Gas Puff (`#37075` reversing, `#37079` non-reversing; Shi et al., *Chin. Phys. B* **33**, 025202, 2024; `arXiv:2311.05357`, `ad1093`):**
   - Core $n_e(\rho, t)$ is unmeasured in Shi et al. (2024). Across 20 scanned parameterized inward-propagating gas-puff pulses ($\Delta n_e/n_e \in [0, 40\%]$, $v_n \in [15, 50]\,\text{m/s}$, $A_{Ti}/A_{Te} \in \{0.45, 0.70\}$) at fixed $P_{\rm ohm}$ on PCHIP-interpolated `hl2a_fig2b_Te_profiles.csv`, local `QLKNN10D` stays ITG/ETG-dominated (`TEM43 = 0.00`) and yields at most **$+2.28\%$ at $3.0\,\text{ms}$** (for extreme $40\%, 50\,\text{m/s}$). **Wiggle-artifact check** (`supplement_checks.py` §7, exact `run_hl2a_gaspuff` settings: `ne0=1.05e19, amp=0.40, v=50 m/s, r_dep=0.72, width=0.18, r_bc=0.65, N_r=50, chi_bg=0.5`, `oob_nu* = 0.436–0.458`): fitting a smooth profile ($T_0 = 1084.1\,\text{eV}, a=1.22, b=1.73$, RMSE $= 25.6\,\text{eV}$) brings `P_ohm0` right down to **`0.244–0.299 MW`** (physical HL-2A Ohmic range), stays `TEM43 = 0.00`, and yields **`dTe(0.09) = +0.96%–+0.97%`** (`raw_Tbc`, `dTe0 = +3.54%–+3.57% @ 3.00–4.50 ms`) or **`+1.35%–+1.39%`** (`shifted_Tbc`, `dTe0 = +3.92%–+3.94% @ 2.75–4.50 ms`)—far below and ~3× earlier than HL-2A `#37075`'s **$+15.6\text{–}18\%$ peaking at $14\,\text{ms}$**, with near-zero initial core $\gamma(0.09)$. Thus under our scanned profiles, purely local `QLKNN10D` fails to reproduce HL-2A's amplitude, timing, and prompt 1–2 ms core fluctuation drop ($L_c \approx 8.8\,\text{cm} \approx 0.5a$).

4. **What remains open (`still_open`):**
   - **Pellet injection** (cryogenic D$_2$ / impurity pellets) was not quantitatively simulated due to lack of public time-resolved low-$n_e$ Ohmic cold-pulse $n_e(r,t), T_e(r,t)$ datasets. Recent integrated pellet modeling (Panera Alvarez et al., `arXiv:2605.10465`, May 2026: HPI2 + JINTRAC/TGLF-SAT2 validation on WEST `#58656`) validates fueling density/temperature transients rather than low-$n_e$ Ohmic cold-pulse reversals.
   - **Self-consistent $T_i(r,t)$, $q(r)$, $Z_{\rm eff}$, and $n_e(r,t)$** (especially HL-2A core $n_e$, EAST $T_i$ and $q$, and ADITYA-U time-resolved edge $T_e$) are unavailable from open sources; full TGLF-SAT1/2 or global nonlinear gyrokinetic transport-timescale simulations (beyond local `QLKNN-hyper-10D`) remain undone.
   - **Definitive resolution of EAST DBS $\rho<0.24$ fluctuation spike** (turbulence spreading vs. cutoff-layer shift / diagnostic artifact) and **HL-2A $L_c \approx 0.5a$ radial coherence** requires synthetic DBS/CECE forward modeling on global gyrokinetic turbulence.

---

## 2. Data Extraction & Models

### 2.1 Extracted Experimental Data (`data/`)
All curves were extracted programmatically by `extract_data.py`:

| Discharge | Paper / URL (opened) | Extraction Method | Files | Verification Check |
|---|---|---|---|---|
| **EAST `#75609`** (SMBI, $I_p=450\,\text{kA}, B_t=2.24\,\text{T}, R=1.87\,\text{m}, a=0.45\,\text{m}, q_{95}\!\sim\!5.55$) | Liu et al. 2018, [`arXiv:1810.05352`](https://arxiv.org/pdf/1810.05352) (*Nucl. Fusion* 59, 044005, 2019) | **Exact PDF vector polylines** (Figs. 2, 3, 5, 6-right); half-stroke width $\Delta t_{\rm unc}\!\approx\!0.65\,\text{ms}$, $\Delta y_{\rm unc}/y\!\approx\!0.2\text{–}0.4\%$ | `east_fig2_*.csv`, `east_fig3_*.csv` (15 traces), `east_fig5_*.csv` (8 DBS), `east_fig6_Te_profile.csv` | Fig. 3 $a/L_n$ sign verified negative ($a\,\partial_r\ln n_e$); $\rho=0.28$: $-0.879$ vs FD $-0.811$; Fig. 6 $T_e(0)=1588\!\to\!1638\,\text{eV}$, max $\Delta T_e=+120\,\text{eV}$ at $\rho=0.25$ |
| **HL-2A `#37075` / `#37079`** (gas puff, $n_{e0}\!=\!0.91\text{–}1.20$ vs $1.83\text{–}2.02\times 10^{19}\,\text{m}^{-3}$) | Shi et al., *Chin. Phys. B* **33**, 025202 (2024), [`arXiv:2311.05357`](https://arxiv.org/pdf/2311.05357) (`ad1093`) | **Exact PDF vector polylines** (Figs. 2b, 2c, 5a); 15 x-ticks calibrate Fig. 2c strictly to $\rho\in[0.10, 0.80]$ | `hl2a_fig2b_Te_profiles.csv`, `hl2a_fig2c_aLTe_profiles.csv`, `hl2a_fig5a_dTe_fluct.csv` | Fig. 2b: $T_e(0)=1.055\!\to\!1.219\,\text{keV}$ ($+15.6\%$ at $14\,\text{ms}$); *note:* `fig2c` matches $r/L_{Te} = \rho\,a/L_{Te}$ (unused by solver: `fig2c/rho = [1.87, 2.54, 3.97]` vs. smooth `[1.72, 2.56, 4.06]` at $\rho=0.2, 0.4, 0.6$) |
| **ADITYA-U `#36136`** (gas puff, $\sim 1\,\text{ms}$, $10^{17}$ H$_2$) | Alageshan et al. 2026, [`arXiv:2602.19676`](https://arxiv.org/pdf/2602.19676) | **Tick-calibrated raster digitization** from embedded $2398\times 1252$ PNG (Fig. 1c–f); inner-left ticks | `aditya_fig1_profiles.csv` | Cross-panel consistency: at $r=15\,\text{cm}$, digitized $\kappa_{n,\rm b}=0.125$ vs FD $0.133$, $\kappa_{n,\rm a}=0.069$ vs $0.074$, $\kappa_T=0.107$ vs $0.107\,\text{cm}^{-1}$ ($<2\%$!) |

Note on blocked reference: Rodriguez-Fernandez, Angioni & White (2022), `10.1007/s41614-022-00071-7` (SpringerLink HTTP 503; MIT DSpace bitstream PDF HTTP 405) was **not** opened or quoted.

### 2.2 Transport Models (`qlknn_model.py`, `qlknn10d_weights.npz`)
1. **Model A — `QLKNN-hyper-10D`** (exact pure-NumPy inference of the 8 networks `efiitg_gb`, `efeitg_gb_div_efiitg_gb`, `pfeitg_gb_div_efiitg_gb`, `efetem_gb`, `efitem_gb_div_efetem_gb`, `pfetem_gb_div_efetem_gb`, `efeetg_gb`, `gam_leq_gb` from `gitlab.com/qualikiz-group/qlknn-hyper`; SHA256 hashes recorded in `qlknn10d_meta.json`). Hyperrectangle bounds: $Z_{\rm eff}\in[1,3]$, $A_{Ti}, A_{Te}\in[0,14]$, $A_n\in[-5,6]$, $q\in[0.66,15]$, $\hat s\in[-1,5]$, $x\in[0.09,0.99]$, $T_i/T_e\in[0.25,2.5]$, $\log_{10}\nu^*\in[-5,0]$.
   - **Caught published unit typo:** `arXiv:1911.05617` **both** Eqs. (B10) and (B11) write $(10^3 T_e)^{-1.5}$ in the $\nu_e$ formula alongside `917.4`. Direct verification against Wesson (*Tokamaks*, 3rd ed., p. 729; confirmed in Google DeepMind TORAX `collisions.py`) shows `917.4` requires $T_e$ in **keV** ($\nu_e(10^{19}\,\text{m}^{-3}, 1\,\text{keV}, Z_{\rm eff}=1, \Lambda=15.2) = 1.394\times 10^4\,\text{s}^{-1}$ vs. Wesson $1.397\times 10^4\,\text{s}^{-1}$).
   - **Caught clamping artifact:** When $A_{Te} > 14.0$ (occurring at $\rho > 0.56$ in EAST), dividing the clipped `qe_gb` by *unclipped* `Ate` creates a spurious negative slope $\partial \chi_e/\partial A_{Te} = -q_{\rm frozen}/A_{Te}^2 < 0$ (which artificially produced $+14\%$ mid-radius heating in a no-pulse control!). Fixed by dividing by `np.clip(Ate, 0.5, 14.0)` **and** using $\rho_{\rm BC} = 0.59$ as the primary in-domain EAST boundary.
2. **Model B — `FluidITGTEM`** (Nordman, Weiland & Jarmén 1990 4-field reactive fluid ITG/TEM with collisional detrapping $\nu_{\rm eff} = \nu_{ei}/(2\varepsilon)$, charge-independent $\mathbf{E}\times\mathbf{B}$ advection `w_se` and compression **`w_se - w_De`** ensuring $\nabla\cdot(e(n_i-n_e)\mathbf{v}_{E\times B})=0$ for all $f_t$; $4\times 4$ generalized eigenvalue problem averaged over $k_y\rho_s\in\{0.2, 0.35, 0.5, 0.7\}$).
   - **Verified exact analytical & stability limits:** Flat-density ITG ($f_t=0, b=0, A_n=0, \tau=1$) gives $A_{Ti,\rm crit} = 49/18 = 2.722$ (`g(2.7)=0.0000`, `g(2.8)=0.1380`); zero-gradient charge-conservation test (`Ati=Ate=An=0, b=0.1, ft=0.5, tau=0.5, nu_eff=0.1`) is strictly damped (`gam=0.0`).
   - Single-point normalization **`C_QL = 113.50`** matched to `QLKNN10D` $q_{e,43} = 2.387$ at EAST $\rho=0.43, t=0$ (not tuned to any cold pulse). *(Audit fix: an earlier `w_se - w_Di` typo had passed the `ft=0` test by coincidence and inflated `FluidITGTEM`; fixed and rerun.)*

### 2.3 Energy Transport PDE & Solver Verification
1D staggered finite-volume Backward-Euler with under-relaxed Picard iterations ($\alpha=0.35$):
$$\frac{3}{2} n_s \frac{\partial T_s}{\partial t} = \frac{1}{r}\frac{\partial}{\partial r}\!\left(r n_s \chi_s^{\rm eff}\frac{\partial T_s}{\partial r}\right) + S_s \mp Q_{ei} + \mathcal{H}_s$$
with exact $t=0$ steady-state calibration ($S_{e0}, S_{i0}$ balancing $t=0$ fluxes), exact Wesson collisional equipartition $Q_{ei}$, and three $\partial_t n_e$ treatments:
- `enthalpy` (primary, exact Braginskii/Hinton-Hazeltine with zero core particle source): $\mathcal{H}_s = +T_s \partial_t n_s - \frac{5}{2}\Gamma_s \partial_r T_s$, where $\Gamma_s(r,t) = -\frac{1}{r}\int_0^r r' \partial_t n_s\,dr'$;
- `dilution` (cold local particle source): $\mathcal{H}_s = -\frac{3}{2} T_s \partial_t n_s$;
- `none`: $\mathcal{H}_s = 0$.

**Verification tests passed:**
- **Exact stationary null test** ($\Delta n_e = 0$, $T_{e,\rm BC} = \text{const}$):
  - `bc=0.74, none`: $\max|\Delta T_e / T_{e0}| = 0.00087\%$ over $40\,\text{ms}$;
  - `bc=0.59, enthalpy`: $\max|\Delta T_e / T_{e0}| = 0.273\%$ over $30\,\text{ms}$ (finite residual from steep TEM cliff at $n_{\rm picard}=6$).
- **C-Mod-like Ohmic LBO benchmark** ($R=0.67\,\text{m}, a=0.22\,\text{m}, B_t=5.4\,\text{T}$): at $n_{e0} = 0.4\times 10^{20}\,\text{m}^{-3}$, `TEM` drops $1.00\to 0.00$ at $\rho=0.36$ and core $T_e$ reverses **$+5.99\%$ at $6.2\,\text{ms}$**; rising density monotonically weakens reversal ($+4.90\%$ at $0.7$, $+3.71\%$ at $1.2$, $+1.85\%$ at $2.4\times 10^{20}\,\text{m}^{-3}$, since fixed $A_{Ti}/A_{Te}$ keeps TEM marginally active at higher $\rho$).

---

## 3. Quantitative Results

### 3.1 EAST SMBI (`#75609` and `#75592`)

![EAST SMBI results](figures/fig1_east_smbi.png)

| Case (`N_r=45, dt=0.25 ms`) | Max $\Delta T_e(0.08)$ (%) | Max $\Delta T_e(0)$ (eV) | $t_{\rm peak}$ (ms) | Min $\Delta T_e$ (%) | TEM$_{0.43}$ ($0\to 15\,\text{ms}$) | $\gamma_{0.43}$ ($0\to 15\,\text{ms}$) | $\gamma_{\rm core,15}/\gamma_0$ | $P_{\rm ohm,0}$ (MW) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`ohmic_TEM_bc059_enth`** (primary) | **+1.72** | **+29.5** | **24.2** | -1.16 | $1.00\to 0.00$ | $0.041\to 0.009$ | 0.00 | 0.50 |
| `ohmic_TEM_bc059_frozenj` ($P\propto T_e^{-3/2}$) | +1.48 | — | 25.2 | -0.70 | — | — | — | 0.50 |
| `ohmic_TEM_bc059_nodndt` | +0.99 | +15.8 | 19.2 | -2.00 | $1.00\to 0.00$ | $0.041\to 0.011$ | 0.00 | 0.50 |
| `ohmic_TEM_bc059_dil` (cold source) | +1.70 | +28.1 | 5.5 | -5.85 | $1.00\to 0.00$ | $0.041\to 0.010$ | 0.00 | 0.50 |
| `ohmic_TEM_bc059_nopulse` (ablation) | +0.31 | +4.7 | 36.8 | -0.40 | $1.00\to 0.65$ | $0.041\to 0.035$ | 0.00 | 0.50 |
| `ohmic_TEM_bc059_directAn` (Fig. 3 $a/L_n$) | +0.11 | +4.7 | 19.0 | -5.76 | $0.00\to 0.00$ | $0.000\to 0.010$ | 0.00 | 0.42 |
| `ohmic_TEM_bc059_constIp` (unphys. $t\!\ll\!\tau_R$) | +3.61 | +65.3 | 40.5 | -0.78 | $1.00\to 0.00$ | $0.041\to 0.010$ | 0.00 | 0.50 |
| `ohmic_TEM_bc074_enth` (wider domain) | +2.50 | +39.6 | 41.0 | -0.74 | $1.00\to 0.00$ | $0.041\to 0.013$ | 0.00 | 0.50 |
| `ohmic_TEM_bc074_nopulse` | +1.92 | +29.7 | 43.0 | 0.00 | $1.00\to 0.82$ | $0.041\to 0.037$ | 0.00 | 0.50 |
| `mixed_ati060_bc059` ($A_{Ti}/A_{Te}=0.60$) | 0.00 | 0.0 | 0.0 | -4.27 | $0.55\to 0.00$ | $0.026\to 0.015$ | 0.00 | 0.53 |
| `itg_ati100_bc059` ($A_{Ti}/A_{Te}=1.00$) | +0.21 | +5.5 | 20.5 | -3.52 | $0.00\to 0.00$ | $0.115\to 0.107$ | *(noise)* | 0.74 |
| `east75592_TEM_bc059_enth` (fixed $A_{Ti}/A_{Te}$) | +1.11 | +19.9 | 23.8 | -3.09 | $1.00\to 0.00$ | $0.028\to 0.004$ | 0.00 | 0.60 |
| `fluid_TEM_bc059_enth` (Weiland 4-field, fixed, $C_{\rm QL}\!=\!113.50$) | +3.00 | +44.4 | 56.5 | -0.75 | $0.98\to 0.25$ | $0.389\to 0.865$ | $3.59$* | 0.39 |
| `spread_D02_boost2` (Fisher-KPP) | +2.58 | +35.6 | 65.0 | -0.79 | $1.00\to 0.00$ | $0.041\to 0.013$ | $I_{15}\!=\!1.13$ | 0.50 |
| `spread_D05_boost3` (Fisher-KPP) | +1.63 | +20.1 | 65.0 | -1.88 | $1.00\to 0.00$ | $0.041\to 0.008$ | $I_{15}\!=\!1.46$ | 0.50 |
| **EAST `#75609` exp. (Fig. 3 / Fig. 5)** | **+2.87 [+2.37,+3.47]** | **peak +3.61% @ 39–40 ms** | **28–35** | — | — | — | **1.9–5.5×** | ($\sim$0.45) |

*(*Fluid `gam_core(0.18)` rises from `0.033 → 0.120` due to local `An → 0` `eta_e`/ITG switch; see Sec. 3.2.)*

**Exact `t=0` `QLKNN10D` OOB audit at `bc=0.59` (`N_r=45`):** `x < 0.09` is **`15.9%`** (inner axis cells); `log10(nu*) > 0` is **`9.1%`** (`rho_f <= 0.047`, `nu* = 1.39–24.96`, raising `oob_nustar = 0.102` over the pulse); `Ate > 14` is **`4.5%`** (`rho_f = 0.570, 0.583`, max `15.07`); `An, Ati, q, smag, Ti_Te, Zeff` are `0.0%` OOB. Only **`rho_f in [0.06, 0.55]`** is fully in-domain across all 10 features simultaneously.

**LHS uncertainty ($N=48$, seed 42; $A_{Ti}/A_{Te}\in[0.35,0.90], T_i/T_e(0)\in[0.40,0.75], Z_{\rm eff}\in[1.3,2.5], q_0\in[0.85,1.20], \chi_{\rm bg}\in[0.2,0.8], \text{pulse\_amp}\in[0.75,1.25]$):**
- `max_dTe_pct`: median $+0.12\%$, IQR $[0.00, +0.98]\%$, full range $[0.00, +17.03]\%$; **$25\%$ exceed $+1\%$** (every TEM-dominated sample with $A_{Ti}/A_{Te} < 0.6$ reverses, Fig. 3b; median $t_{\rm peak} = 26.0\,\text{ms}$ among reversing runs).
- `P_ohm0_MW`: median **$0.58\,\text{MW}$**, IQR $[0.45, 0.83]\,\text{MW}$ (consistent with EAST $I_p=0.45\,\text{MA}$).
- `gam_core(15 ms)` relative: median **$0.00$** (the single outlier `15095` is division by $\gamma_0 \approx 10^{-6}$ at a marginal threshold).

**LOC$\to$SOC density threshold scan (`bc=0.59, enthalpy, fixed P`):**
- Fixed $A_{Ti}/A_{Te}=0.45$: `+3.45%` ($0.6$), `+2.22%` ($0.8$), `+1.87%` ($1.0$), `+1.48%` ($1.2$), `+1.37%` ($1.4$), `+1.11%` ($1.6$), `+0.99%` ($2.2\times 10^{19}\,\text{m}^{-3}$).
- $Q_{ei}$-coupled ramp ($A_{Ti}/A_{Te} = 0.40 + 0.30(n_{e0,19}-0.6)$): **`+5.31%` ($0.6$), `+1.96%` ($0.8$), `+1.16%` ($1.0$), `+0.75%` ($1.1$), `0.00%` ($1.3\text{–}2.2\times 10^{19}\,\text{m}^{-3}$, `min = -5.41%`)** — sharp transition at $n_{e,\rm crit} \approx 1.2\text{–}1.3\times 10^{19}\,\text{m}^{-3}$ vs. measured $1.35\pm 0.25\times 10^{19}\,\text{m}^{-3}$.

### 3.2 ADITYA-U (`#36136`) and HL-2A (`#37075` / `#37079`)

![ADITYA-U and HL-2A results](figures/fig2_aditya_hl2a.png)

- **ADITYA-U `#36136` ($\nu^* = 1.42\text{–}2.85$ on $\rho\in[0.25,0.81]$; `1.42–197` on `[0.01,0.87]`, 100% OOB for `QLKNN10D` $\nu^*$):**
  - Time-dependent `fixedP`: `QLKNN10D` **$+2.88\%$ ($+8.7\,\text{eV}$) @ $3.70\,\text{ms}$** (`frozen-j0`: $+2.31\%$ @ $4.90\,\text{ms}$); fixed charge-conserving `FluidITGTEM` (`C_QL=113.50`) **`+1.92%` (`+5.8 eV`) @ `3.60 ms`** (`frozen-j0`: **`+2.35% @ 6.20 ms`**; at old `C_QL=18.31`: `+2.63% @ 3.70 ms`). Matches observed **$3\text{–}4\,\text{ms}$** peak timing!
  - Snapshot fixed `FluidITGTEM` (`C_QL=113.50`): outer $\rho\in[0.55,0.78]$ $\chi_{e,\rm turb}$ drops **`0.392 → 0.183 m^2/s` (`-53.4%`)**, same sign as GTC's `-84%` in $D_e$ (note: independent of `C_QL`); inner $\rho\in[0.30,0.52]$ rises **`0.037 → 0.577 m^2/s` (`+1467%`)** because flattening $A_n$ excites a local $\eta_e$-TEM spike absent in global GTC.
- **HL-2A `#37075` / `#37079`:**
  - Across all 20 scanned `(ne0, ati_fac, amp, v_n)` cases at fixed $P_{\rm ohm}$ on unsmoothed PCHIP `hl2a_fig2b` (`P_ohm0 = 2.67–4.12 MW` inflated ~10× by `Ate` wiggles `7.6–14.9` driving a `10.8 m^2/s` spike at $\rho=0.30$ and `11.7` GB ETG at $\rho=0.64$; `TEM43 = 0.00`), max $\Delta T_e(0.09)$ is **$+0.00\text{–}2.28\%$ at $0.25\text{–}3.25\,\text{ms}$**. With the smooth profile ($T_0=1084.1\,\text{eV}, a=1.22, b=1.73$, RMSE $= 25.6\,\text{eV}$) at identical `run_hl2a_gaspuff` settings (`supplement_checks.py` §7, `oob_nu* = 0.436–0.458`), `P_ohm0` drops to physical **`0.244–0.299 MW`**, `TEM43` remains `0.00`, and the extreme `40%, 50 m/s` pulse gives **`dTe(0.09) = +0.96%–+0.97%`** (`raw_Tbc`; `dTe0 = +3.54%–+3.57% @ 3.00–4.50 ms`) or **`+1.35%–+1.39%`** (`shifted_Tbc`; `dTe0 = +3.92%–+3.94% @ 2.75–4.50 ms`)—far below HL-2A `#37075`'s **$+15.6\text{–}18\%$ peaking at $14\,\text{ms}$**. *(The unconverged `const-Ip Vloop` line was removed from Fig. 2b: `max_picard_res = 0.987`, `min_dTe = -86.5%`.)*

### 3.3 Convergence Table (`EAST #75609 ohmic_TEM_bc059_enth`)

![Convergence and LHS uncertainty](figures/fig3_convergence_lhs.png)

| $N_r$ | $\Delta t$ (ms) | $n_{\rm picard}$ | Max $\Delta T_e(0.08)$ (%) | $t_{\rm peak}$ (ms) | $\Delta T_e(28\,\text{ms})$ (eV) | $L_2(30\,\text{ms})$ vs ref (eV) | Max Picard res. |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 0.25 | 6 | +1.795 | 24.75 | +25.80 | 2.227 | $2.0\times 10^{-2}$ |
| 45 | 0.25 | 6 | +1.716 | 24.25 | +24.42 | 2.133 | $1.8\times 10^{-2}$ |
| 70 | 0.25 | 6 | +1.628 | 24.25 | +23.09 | 1.505 | $1.6\times 10^{-2}$ |
| 45 | 1.00 | 6 | +1.493 | 24.00 | +20.60 | 1.672 | $2.4\times 10^{-2}$ |
| 45 | 0.50 | 6 | +1.605 | 24.00 | +22.02 | 2.450 | $2.5\times 10^{-2}$ |
| 45 | 0.10 | 6 | +1.811 | 24.80 | +25.99 | 2.431 | $1.4\times 10^{-2}$ |
| 45 | 0.25 | 25 | +2.125 | 26.00 | +32.03 | — | $7.3\times 10^{-3}$ |
| 120 | 0.05 | 6 | +1.644 | 24.25 | +23.22 | 0.000 | $9.1\times 10^{-3}$ |

Peak reversal amplitude at fixed `n_picard=6` shifts by only $\pm 0.08\%$ across $N_r=45\text{–}120$ and $\Delta t=0.05\text{–}0.25\,\text{ms}$, **but** `n_picard=6` leaves a `9.1e-3`–`1.8e-2` Picard residual and is **not** fully Picard-converged. Tightening to **`n_picard=25, relax=0.25`** gives **`+2.125% @ 26.00 ms`** (`res=7.3e-3`; independent conservative-FV BE verification at `n_picard=60, relax=0.10, res=9.97e-5` gives **`+2.146% @ 26.00 ms`**, `min=-0.76%`). Thus the honest Picard-converged `(N_r=45, dt=0.25)` value is **`+2.13–2.15% @ 26.0 ms`**. *(Full `simulate_cold_pulse.py` takes ~18 min / `1060 s` on 1 core.)*

---

## 4. Weakest Step & Risks
1. **Unmeasured Ohmic $T_i(r)$, $q(r)$, $Z_{\rm eff}$** (and HL-2A core $n_e(r,t)$): EAST's sharp density cutoff at $1.35\times 10^{19}\,\text{m}^{-3}$ required a *parameterized* $Q_{ei}$-coupled $A_{Ti}/A_{Te}$ ramp rather than a self-consistent $T_i$ heat-balance solution (which would require ion-channel neoclassical/ITG calibration and impurity dilution profiles).
2. **`QLKNN-hyper-10D` vs. TGLF-SAT1/2 and step-cliff Picard stiffness:** `QLKNN10D` omits trapped-electron finite-$\nu^*$ effects beyond $\nu^*=1.0$ (affecting ADITYA-U), lacks $E\times B$ shear suppression (potentially relevant to HL-2A's 1–2 ms $\gamma_{E\times B}$ jump in Shi et al. 2023), and clips `Ate <= 14`, `An <= 6`.
3. **EAST Fig. 5 DBS interpretation:** Near-cutoff DBS probing at $\rho\le 0.24$ could mix genuine turbulence spreading with reflection-layer displacement caused by the $+7\text{–}8\%$ density rise.
4. **No pellet cold-pulse case** was quantitatively modeled.

---

## 5. Reproduction Command

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd submission/PC-014239
python3 -u simulate_cold_pulse.py && python3 -u supplement_checks.py
```

(To rebuild `data/*.csv` and `qlknn10d_weights.npz` from the cached arXiv PDFs and GitLab `qlknn-hyper` JSON files, run `python3 extract_data.py` first.)
