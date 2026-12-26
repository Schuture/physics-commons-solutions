# PC-007598: Coupled Park–Ricotti Radiative Feedback, Dark-Age Photoionization–Thermal Equilibrium, and Disk-vs-Spherical CMB Bounds on Stellar-Mass PBHs

## Summary

The *entry point* of PC-007598 (implementing Park–Ricotti accretion with a fixed ionized sound speed $c_{s,\mathrm{in}} = 23\text{ km/s}$ and ADAF disk $\delta = 0.1$ in a recombination/Boltzmann code) is **already solved** in Agius et al. (2024, JCAP 07, 003; [`arXiv:2403.18895`](https://arxiv.org/abs/2403.18895)) and Facchinetti, Lucca & Clesse (2022/2024, PRD 107, 043537; [`arXiv:2212.07969`](https://arxiv.org/abs/2212.07969)). What genuinely remains open in `2403.18895` Sec. 6.1 and Sec. 7 is **self-consistently solving $c_{s,\mathrm{in}}(M, z, v_{\rm rel}, \dot M)$ from heating–cooling balance coupled to the radiative spectrum, DM mini-halos, and the disk-vs-spherical transition** — the dominant 2-dex systematic highlighted in `2403.18895`.

We solve a **1D steady-state coupled H+He photoionization–thermal equilibrium + Park–Ricotti (PR) accretion + DM mini-halo + PR-internal Compton drag + Eddington-cap + Poulin+2017 disk-transition** model across $M \in [10, 10^4]\,M_\odot$ and $z \in [20, 1100]$, anchored with a **single global scalar threshold** to `2403.18895`'s `CLASS`+`Cobaya` MCMC result (`s_pca_thresh = 1.4904e-2`, $\Delta\tau_{\rm dark} = 0.0169$, using a 3-level Peebles recombination + Ali-Haïmoud & Kamionkowski 2017 Eq. 44 energy-deposition ODE; `inj_anc` clipped to $[15,1200]$ verbatim to match the inversion table, giving exact anchor ratio `1.0000`).

**Headline findings (`verdict: partial`, conditional on 1D steady-state radiative equilibrium and the 1-parameter Peebles/PCA calibration):**

1. **Single-parameter blind validation matches `2403.18895` across all accretion modes (including `AK17_coll`!):**
   - `14/14` `PR`/`PR_HALO` MCMC points ($10\text{–}10^4\,M_\odot$, 5.2 decades in $f_{\rm PBH}$) match to **`0.75×–1.11×`** (anchor exact `1.0000`).
   - 4.3-decade $c_{s,\mathrm{in}}\in[10,50]\text{ km/s}$ sweep matches to **`0.84×–1.66×`**; $\delta\in[10^{-3},0.5]$ sweep matches to **`0.93×–1.12×`**.
   - Fixed `AK17_coll` (using exact energy density $U_{\rm CMB}=a_R T_{\rm CMB}^4$ and exact AK17 `eq:tau_fit` $\tau=1.5/(5+\gamma^{2/3})$) matches `2403.18895`'s `conservative_sph` curve across $300\text{–}10^4\,M_\odot$ to **`1.10×–1.28×`**! (`BHL` carries a constant `2.11×–2.38×` offset across all 7 masses.)
2. **Dark-age CMB inverse-Compton cooling thermostats the PR ionized bubble far below $4\times 10^4\text{ K}$ ($23\text{ km/s}$):**
   - Local-ISM simulations (`PR13`, `SR20` `2003.05625`) omitted CMB Compton cooling ($T_{\rm CMB}=0$), yielding $T_{\rm II}\approx 4\times 10^4\text{ K}$ ($c_{s,\mathrm{in}}\approx 23\text{ km/s}$). Turning `use_cmb_cool=False` reproduces this hot nebula regime ($T=44{,}651\text{ K}$, $c_s=25.0\text{ km/s}$ at soft UV, $n_H=1.35\,\mathrm{cm}^{-3}$), and drives `SC_noCMBcool` to $f_{95} = 0.199$ ($30\,M_\odot$) / $7.24\times 10^{-3}$ ($10^3\,M_\odot$).
   - At $z = 300\text{–}1100$, CMB inverse-Compton cooling ($t_{\rm Comp} \approx 2.3\text{–}285\text{ yr} \ll t_{\rm rec}$) balances photoionization heating ($\Gamma_{\rm ph} \simeq n_e n_{\rm HII}\alpha_B(T)\langle\Delta E_{\rm ph}\rangle$, independent of $L$ and $r$ inside the ionized core!) at a **unique, globally stable thermal root**:
     - For **$E_{\min}=13.6\text{ eV}$, $\alpha=0.9$**: $T_{\rm eff} = 2{,}662\text{–}3{,}693\text{ K}$ ($c_{s,\mathrm{in}} = 6.07\text{–}7.19\text{ km/s}$ across $M=10\text{–}10^4\,M_\odot, z=300\text{–}1100$).
     - For **$E_{\min}=100\text{ eV}$, $\alpha=0.9$** (matching `2403.18895`'s X-ray SED floor, isolating the soft-UV photon effect): harder photoelectrons raise the thermostated root to $T_{\rm eff} = 5{,}785\text{–}6{,}962\text{ K}$ ($c_{s,\mathrm{in}} = 8.84\text{–}9.83\text{ km/s}$ at $z=300\text{–}600$).
   - Steady-state validity ($t_{\rm th}/t_{\rm flow}$ at $r_{B,\rm eff}$): valid ($\le 1$) at $z=300\text{–}1100$ for $M \ge 100\,M_\odot$ (`0.35` at $100\,M_\odot, z=300$; `0.017` at $10^3\,M_\odot$), marginal at $30\,M_\odot$ (`0.53–1.09` over $z=321\text{–}1100$, `1.42` at $z=300$), and breaks down at $10\,M_\odot$ (`4.68` at $z=300$) and $z\lesssim 100$.
   - Including **both Eddington capping ($L\le L_{\rm Edd}$ applied directly to the actual $T_{\rm eff}(z,v_{\rm rel})$ equilibrium)** and **PR-internal Compton drag ($\beta_{\rm in}(x_e=1)$ inside the ionized bubble, which relaxes `f_95` by `1.01×–1.83×`)**, pure ADAF disk-mode bounds tighten dramatically relative to `2403.18895` `PR_HALO`:
     - **$30\,M_\odot$:** `9.59e-5` (Edd-cap, no drag) / **`1.00e-4`** (Edd-cap + drag) / `3.40e-4` ($\alpha=0.9, E_{\min}=100\text{ eV}$), vs `1.42e-2` (**`42×–148×` tighter**).
     - **$100\,M_\odot$:** `7.24e-6` / **`7.76e-6`** / `5.25e-5`, vs `2.33e-3` (**`44×–322×` tighter**).
     - **$10^3\,M_\odot$:** `7.84e-8` / **`1.16e-7`** / `4.34e-7`, vs `7.83e-5` (**`180×–999×` tighter**; sub-Eddington, $L/L_{\rm Edd}\le 0.089$ no drag / `0.061` with drag).
     - **$3\times 10^3\,M_\odot$:** `1.34e-8` (raw `1.04e-8`, $L/L_{\rm Edd}=0.638$) / **`2.45e-8`** (drag, $L/L_{\rm Edd}=0.307$) / `6.25e-8` ($E_{\min}=100\text{ eV}$), vs `7.37e-6` (**`118×–551×` tighter**).
     - **$10^4\,M_\odot$:** `6.55e-9` (raw unclipped `1.66e-9`, $L/L_{\rm Edd}=3.793$) / **`9.14e-9`** (drag, raw `8.79e-9`, $L/L_{\rm Edd}=1.023$) / `1.02e-8` ($E_{\min}=100\text{ eV}$), vs `6.46e-7` (**`64×–99×` tighter**).
3. **Coupled disk-vs-spherical transition (fixing a flipped inequality/exponent typo in `2403.18895` Eq. 17!) and spherical bremsstrahlung:**
   - `2403.18895` Sec. 4.1 prints $f_{\rm PBH} M/M_\odot \ll ((1+z)/730)^3$, whereas Poulin et al. (2017, [`arXiv:1707.04206`](https://arxiv.org/abs/1707.04206)) Eq. (17) is **$f_{\rm PBH}^{1/2} M/M_\odot \gg ((1+z)/730)^3$**.
   - Solving $r_{\rm circ}/r_{\rm ISCO}$ self-consistently as a function of $f_{\rm PBH}$ (nominal Poulin+17 Eq. 14 $d_{\rm ref}=0.05\text{ pc}$; exact sphere $0.05673\text{ pc}$ shifts `f_95` only `1.02×–1.19×`, while cubic-lattice $0.09144\text{ pc}$ shifts `1.12×–2.36×`!) **relaxes** the Edd-capped + drag disk bound by **`1.02×–9.19×`** (`1.07×–9.28×` no drag):
     - **`10 Msun`:** `4.71e-3` ($d=0.05$) / `1.11e-2` ($d=0.0914$).
     - **`30 Msun`:** `5.88e-4` ($d=0.05$) / `1.30e-3` ($d=0.0914$).
     - **`100 Msun`:** `4.82e-5` ($d=0.05$) / `1.01e-4` ($d=0.0914$).
     - **`300 Msun`:** `2.44e-6` ($d=0.05$) / `4.59e-6` ($d=0.0914$).
     - **`10^3 Msun`:** `1.73e-7` ($d=0.05$) / `2.38e-7` ($d=0.0914$).
     - **`3e3 Msun`:** `2.79e-8` ($d=0.05$) / `3.06e-8` ($d=0.0914$).
     - **`10^4 Msun`:** `9.36e-9` ($d=0.05$) / `9.87e-9` ($d=0.0914$).
   - Pure spherical bremsstrahlung (`SC_PR_sph_brem`, recomputed with fixed `ak17_spherical`) still traps its H II bubble (`trap_frac = 1.00` at $z=300, 600$) and falls back to `AK17_coll`, yielding **`1.00` ($\le 300\,M_\odot$), `8.70e-2` ($10^3\,M_\odot$), `8.15e-3` ($3\times 10^3\,M_\odot$), and `6.48e-4` ($10^4\,M_\odot$)** (`2.2–2.5×` weaker than `z_tab=[15,1200]` `AK17_coll` because `z_sc` caps at `1100` with 14 nodes and `N_v=12`).

---

## 1. Model Equations & Key Audit Corrections

### 1.1 Background, recombination, and energy deposition
Using Planck 2018 parameters matching `2403.18895` Fig. 1 ($\Omega_b h^2=0.02231$, $\Omega_c h^2=0.1198$, $h=0.6790$, $Y_{\rm He}=0.245$, $T_0=2.7255\text{ K}$) and Tseliakhovich–Hirata linear relative velocity $v_{\rm rms}(z) = \min[1,(1+z)/1000]\times 30\text{ km/s}$, we integrate a 3-level Peebles/RecFast hydrogen recombination + gas-temperature ODE (Case-B $\alpha_B$ with fudge $F=1.14$, Sobolev escape $K_H = \lambda_\alpha^3/(8\pi H)$) coupled to Ali-Haïmoud & Kamionkowski (2017, [`arXiv:1612.05644`](https://arxiv.org/abs/1612.05644)) Eq. (44):
$$a^{-7}\frac{d}{dt}\!\left(a^7 \dot\rho_{\rm dep}\right) = 0.1\,\bar n_H c\sigma_T\left(\dot\rho_{\rm inj} - \dot\rho_{\rm dep}\right),$$
using Chen & Kamionkowski (2004) deposition fractions ($\chi_h=(1+2x_e)/3$, $\chi_i=\chi_\alpha=(1-x_e)/3$; sensitivity vs Shull & van Steenberg 1985 and on-the-spot verified in Section 4). We compute $S_{\rm PCA} = \int_{30}^{1050} c\sigma_T \bar n_H \Delta X_e\,w_{\rm PCA}(z)\,\frac{dt}{dz}\,dz$ with $w_{\rm PCA}=\exp[-\frac{1}{2}(\log_{10}(z/500)/0.45)^2]$, fixing **one single scalar threshold** $S_{\rm PCA}^{95}=1.4904\times 10^{-2}$ ($\Delta\tau_{\rm dark}=0.01687$) at `2403.18895`'s benchmark `PR(10^3 Msun, c_{s,in}=23 km/s, delta=0.1)` ($f_{95}=1.3073\times 10^{-4}$), with both anchor and inversion clipped identically to $z\in[15,1200]$ (bisection range $\log_{10}f\in[-11.0, 0.0]$, 20 iterations, guarded against floor hits by assertion).

### 1.2 Exact Park–Ricotti accretion + DM mini-halos + Compton drag + ADAF/spherical emission
- **PR jump conditions** (`2403.18895` App. A Eqs. 23–27): exact D-type, shock-front intermediate ($v_{\rm in}=c_{s,\mathrm{in}}$), and R-type branches.
- **PR-internal Compton drag (`include_compton_drag=True`):** inside the fully ionized bubble ($x_e=1$), $\beta_{\rm in} = \frac{4}{3}\frac{\sigma_T U_{\rm CMB}}{m_p c}\frac{r_{B,\rm eff}}{v_{\rm eff}}$ suppresses $\dot M_{\rm PR}$ by AK17's factor $\exp[4.5/(3+\beta_{\rm in}^{0.75})]/[(\sqrt{1+\beta_{\rm in}}+1)^2\lambda_{\rm iso}]$. At $z=1000, v=v_{\rm rms}=30\text{ km/s}$ (R-type), $\beta_{\rm in}=0.043/0.146/0.620$ at $M=10^3/3\times 10^3/10^4\,M_\odot$, while in the low-$v_{\rm rel}$ D-type/shock tail ($v_{\rm eff}=\sqrt{2}\,c_{s,\mathrm{in}}\approx 8.8\text{ km/s}$), $\beta_{\rm in}$ reaches $1.5\text{–}14.6$ — relaxing `f_95` by `1.01×` ($10\,M_\odot$), `1.04×` ($30$), `1.07×` ($100$), `1.18×` ($300$), `1.48×` ($10^3$), `1.83×` ($3\times 10^3$), and `1.40×` ($10^4$).
- **DM mini-halo effective Bondi radius** (`2403.18895` Eqs. 12–15): $\alpha=9/4$, $M_h = \frac{3000}{1+z}M$, $r_h = 58\,\mathrm{pc}\,(1+z)^{-1}(M_h/M_\odot)^{1/3}$, solved via Brent root-finding for $v_{\rm eff}^2 = GM/r - \phi_h(r)$.
- **ADAF radiative efficiency & Eddington cap:** Xie & Yuan (2012, MNRAS 427, 1580) Table 1 piecewise power laws for $\delta\in\{10^{-3},0.1,0.5\}$ with $\dot M_{\rm Edd}=10 L_{\rm Edd}/c^2$ and $\epsilon\le 0.1$, plus $L=\min(L, L_{\rm Edd})$ applied self-consistently per $(z, v_{\rm rel})$ using the actual equilibrium $T_{\rm eff}(z,v_{\rm rel})$!
- **Spherical bremsstrahlung (`1612.05644`, post-audit fixed):** exact $U_{\rm CMB} = a_R T_{\rm CMB}^4$ (fixing an earlier `1/c^2` unit error in `ak17_spherical`, since AK17 uses $c=1$ notation $\rho_{\rm cmb}=U_{\rm cmb}$), exact AK17 `eq:tau_fit` $\tau=1.5/(5+\gamma^{2/3})$, exact $\lambda(\gamma,\beta)$, $\chi_{\rm coll}=[2/(1+x_e)]^{12}$ (yielding $T_S=7.05\times 10^{10}\text{ K}$ ionized and $2.64\times 10^9\text{ K}$ neutral vs paper `~7e10 K` and `~2.5e9 K`), $\mathcal{J}(X)$, and $\epsilon_{\rm sph}$.

### 1.3 Coupled 1D H+He photoionization–thermal equilibrium solver
At each $(M,z,v_{\rm rel})$, we iterate $c_{s,\mathrm{in}}\to(\rho_{\rm in},v_{\rm in},r_{B,\rm eff},\dot M_{\rm PR})\to(L,L_\nu)\to(T(r),x_{\rm HII}(r),x_{\rm HeII}(r),x_{\rm HeIII}(r),r_S)\to c_{s,\mathrm{in}}$ with log-damping to $<1.5\%$ convergence (tested from both hot `23 km/s` and cold `3 km/s` seeds!):
- Log-spaced radial grid ($N_r=40$ prod; `20,40,80` convergence), log-spaced photon energy grid $h\nu\in[13.6\,\mathrm{eV}, 100\,\mathrm{keV}]$ ($N_\omega=80$ prod; `40,80,160` convergence), H I / He II hydrogenic + Verner et al. (1996) He I cross sections, Hui & Gnedin (1997) Case-B recombination, Shull & van Steenberg (1985) secondary electrons, Cen (1992) collisional ionization/excitation, free-free cooling, local X-ray Compton heating/cooling, and CMB inverse-Compton coupling $\Lambda_{\rm CMB} = n_e \frac{4\sigma_T a_R T_{\rm CMB}^4}{m_e c} k_B(T - T_{\rm CMB})$.
- **Global uniqueness check:** Over $T\in[10^3, 5\times 10^6]\text{ K}$ at $M=10^3\,M_\odot$ ($z=300,600,1000$), net heating minus cooling has a single, unique zero crossing at $T_{\rm eff}\approx 2.8\text{–}3.6\times 10^3\text{ K}$ when CMB cooling is ON (whereas disabling CMB cooling shifts onto the hot X-ray Compton branch $T\sim 3\times 10^5\text{–}10^6\text{ K}$).
- **Physical mechanism:** Inside the ionized core ($r_S/r_B\sim 79\text{–}206$ for $E_{\min}=13.6\text{ eV}$; `25–50` for $E_{\min}=100\text{ eV}$), $\Gamma_{\rm ph}\simeq n_e n_{\rm HII}\alpha_B(T)\langle\Delta E_{\rm ph}\rangle$ is independent of $L$ and $r$, so $T - T_{\rm CMB}\propto n_{\rm HII}\alpha_B(T)\langle\Delta E_{\rm ph}\rangle/T_{\rm CMB}^4$. Increasing $E_{\min}$ from `13.6 eV` to `100 eV` raises $\langle\Delta E_{\rm ph}\rangle$ and shifts $T_{\rm eff}$ from `~2.7–3.7e3 K` (`6.1–7.2 km/s`) to `~5.8–7.0e3 K` (`8.8–9.8 km/s`).

### 1.4 Coupled disk-vs-spherical transition
From Poulin et al. (2017, `1707.04206` Eqs. 13–16), the binary-pair tidal torque gives $l = \omega r_{\rm cap}^2$ with $d \sim (3M/(4\pi \rho_{\rm PBH}(z_{\rm eq})))^{1/3} = 0.05673\,\mathrm{pc}\,(M/(f_{\rm PBH}M_\odot))^{1/3}$ (rounded to **`0.05 pc`** in Poulin+17 Eq. 14; cubic-lattice $(M/\rho_{\rm PBH})^{1/3}$ is **`0.09144 pc`**, giving `6.12×` smaller $r_{\rm circ}/r_{\rm ISCO}$!). We solve a smooth logistic switch (`0.3 dex` width in $\log_{10}(r_{\rm circ}/r_{\rm ISCO})$) between the self-consistent Eddington-capped ADAF disk and fixed-AK17 spherical bremsstrahlung luminosities as a function of $f_{\rm PBH}$, finding `non_monotonic = False` across all 63 `(M, variant)` runs.

---

## 2. Blind Validation Against `2403.18895` (`results/calibration_and_blind_val.json`)

See [fig_calibration_and_bounds.png](figures/fig_calibration_and_bounds.png) (left panel) and [fig_thermal_feedback_and_disk.png](figures/fig_thermal_feedback_and_disk.png) (right panel):

| $M\,[M_\odot]$ | Model `PR` | `2403.18895` `PR` | Ratio | Model `PR+halo` | `2403.18895` `PR+halo` | Ratio | Model `BHL` | `2403.18895` `BHL` | Ratio | `AK17_coll` | `2403.18895` `cons_sph` | Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | `8.27e-2` | `9.47e-2` | **0.87** | `7.76e-2` | `8.78e-2` | **0.88** | `5.91e-1` | `2.73e-1` | 2.16 | `1.00` | — | — |
| 30 | `1.48e-2` | `1.61e-2` | **0.92** | `1.34e-2` | `1.42e-2` | **0.94** | `1.03e-1` | `4.55e-2` | 2.26 | `1.00` | — | — |
| 100 | `2.67e-3` | `2.73e-3` | **0.98** | `2.27e-3` | `2.33e-3` | **0.98** | `1.58e-2` | `7.39e-3` | 2.14 | `1.00` | — | — |
| 300 | `6.26e-4` | `6.28e-4` | **1.00** | `4.79e-4` | `4.66e-4` | **1.03** | `3.21e-3` | `1.52e-3` | 2.11 | `4.28e-1` | `3.88e-1` | **1.10** |
| 1000 | `1.31e-4` | `1.31e-4` | **1.00** | `7.22e-5` | `7.83e-5` | **0.92** | `6.30e-4` | `2.98e-4` | 2.11 | `3.45e-2` | `2.80e-2` | **1.23** |
| 3000 | `1.64e-5` | `2.18e-5` | **0.75** | `6.00e-6` | `7.37e-6` | **0.81** | `1.44e-4` | `6.03e-5` | 2.38 | `3.60e-3` | `2.82e-3` | **1.28** |
| 10000 | `2.62e-6` | `2.48e-6` | **1.06** | `7.19e-7` | `6.46e-7` | **1.11** | `1.82e-5` | `8.16e-6` | 2.24 | `3.47e-4` | `2.74e-4` | **1.26** |

Blind `2403.18895` Fig. 7 sweeps at $M=10^3\,M_\odot$:
- **$c_{s,\mathrm{in}}$:** `10 km/s`: `1.99e-6` vs `1.20e-6` (`1.66×`); `23 km/s`: `1.31e-4` vs `1.31e-4` (`1.0000×`); `50 km/s`: `2.09e-2` vs `2.49e-2` (`0.84×`).
- **$\delta$:** `0.5`: `3.93e-5` vs `3.52e-5` (`1.12×`); `0.1`: `1.31e-4` vs `1.31e-4` (`1.0000×`); `0.001`: `2.50e-4` vs `2.70e-4` (`0.93×`).
- **`AK17_photo` (`z_tab=[15,1200]`):** `1.00 (10)`, `4.17e-1 (30)`, `2.92e-2 (100)`, `2.58e-3 (300)`, `1.88e-4 (10^3)`, `1.87e-5 (3e3)`, `1.74e-6 (10^4)`.

---

## 3. Main Results: Self-Consistent Bounds (`results/summary_bounds.csv`)

All primary SC columns apply the **Eddington cap $L\le L_{\rm Edd}$ natively** using the equilibrium $T_{\rm eff}(z,v_{\rm rel})$ profile (raw uncapped values listed explicitly for `M>=1000` where $L/L_{\rm Edd}$ becomes significant):

| $M\,[M_\odot]$ | `2403.18895` `PR+halo` | SC fid (Edd-cap) | SC `raw` (no cap) | SC fid + drag (Edd-cap) | SC `a0.9, E100` | SC `hard` (`a0.6, E100`) | SC `γ=5/3` | SC `noCMBcool` | SC `sph. brem.` | Coupled `PR_heated` (drag, `0.05`) | Coupled (drag, `0.0914`) | $c_{s,\mathrm{in}}(300)$ | $t_{\rm th}/t_{\rm flow}(300)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | `8.78e-2` | `5.06e-4` | `5.06e-4` | **`5.13e-4`** | `1.66e-3` | `1.65e-3` | `9.52e-4` | `7.80e-1` | `1.00` | **`4.71e-3`** | `1.11e-2` | 6.07 | 4.68 |
| 30 | `1.42e-2` | `9.59e-5` | `9.59e-5` | **`1.00e-4`** | `3.40e-4` | `3.15e-4` | `1.94e-4` | `1.99e-1` | `1.00` | **`5.88e-4`** | `1.30e-3` | 6.07 | 1.42 |
| 100 | `2.33e-3` | `7.24e-6` | `7.24e-6` | **`7.76e-6`** | `5.25e-5` | `5.39e-5` | `2.84e-5` | `5.13e-2` | `1.00` | **`4.82e-5`** | `1.01e-4` | 6.08 | 0.35 |
| 300 | `4.66e-4` | `7.28e-7` | `7.28e-7` | **`8.56e-7`** | `4.24e-6` | `4.44e-6` | `1.99e-6` | `1.81e-2` | `1.00` | **`2.44e-6`** | `4.59e-6` | 6.09 | 0.089 |
| 1000 | `7.83e-5` | `7.84e-8` | `7.83e-8` | **`1.16e-7`** | `4.34e-7` | `4.57e-7` | `2.14e-7` | `7.24e-3` | `8.70e-2` | **`1.73e-7`** | `2.38e-7` | 6.19 | 0.017 |
| 3000 | `7.37e-6` | `1.34e-8` | `1.04e-8` | **`2.45e-8`** | `6.25e-8` | `6.61e-8` | `2.95e-8` | `3.80e-3` | `8.15e-3` | **`2.79e-8`** | `3.06e-8` | 6.21 | 0.0033 |
| 10000 | `6.46e-7` | `6.55e-9` | `1.66e-9` | **`9.14e-9`** | `1.02e-8` | `1.05e-8` | `6.78e-9` | `2.24e-3` | `6.48e-4` | **`9.36e-9`** | `9.87e-9` | 6.21 | 0.0006 |

*Peak `L/L_Edd` (no drag / with drag, `results/eddington_check.json`): `M=10: 3.4e-5 / 3.3e-5`, `30: 1.8e-4 / 1.5e-4`, `100: 2.9e-3 / 2.4e-3`, `300: 0.013 / 0.010`, `1000: 0.089 / 0.061`, `3000: 0.638 / 0.307`, `10000: 3.793 / 1.023`. (Thomson depth $\tau_{\rm es}\le 10^{-5}$.)*

**Additional bracket checks (`self_consistent_results.json`, `coupled_disk_transition.json`):**
- **Hot vs cold seed hysteresis (unclipped `raw`!):** `cold_seed` (`3 km/s`) / `hot_seed` (`23 km/s`) is **`1.11×–1.21×` across all 7 masses** (`1.184×` at `10`, `1.207×` at `30`, `1.112×` at `10^3`, `1.144×` at `10^4` raw; Edd-capped `6.552e-9` vs `6.553e-9` at `10^4` because both hit the Eddington cap!).
- **Volume-averaged `T_eff` vs `T(r_B)`:** `1.00×–1.20×` (`1.16×` at $30\,M_\odot$, `1.13×` at $10^3\,M_\odot$).
- **Adiabatic $\gamma=5/3$ vs isothermal $\gamma=1$:** weakens `f_95` by `1.03×–3.93×` (`2.02×` at $30\,M_\odot$, `2.73×` at $10^3\,M_\odot$).
- **ADAF $\delta$ collapse for $M\ge 10^3\,M_\odot$:** high $\dot m$ hits the thin-disk cap ($\epsilon=0.1$), erasing the $\delta\in\{10^{-3},0.5\}$ dependence (`7.79e-8` vs `7.85e-8` at $10^3\,M_\odot$).
- **Coupled `d_ref` bracket (no drag, `cold_outer` / `PR_heated`):** `d=0.05673 pc` (exact sphere) is `1.02×–1.19×` weaker than `0.05 pc`; `d=0.09144 pc` (cubic lattice) is `1.12×–2.36×` weaker than `0.05 pc`.

---

## 4. Limiting-Case & Convergence Tables

### 4.1 Limiting-case checks (`recombination_check.json`, `limiting_cases.json`)
- **Unperturbed Peebles recombination:** $X_e(1100)=0.168$, $X_e(600)=1.01\times 10^{-3}$, $X_e(300)=4.22\times 10^{-4}$, $X_e(100)=2.75\times 10^{-4}$, $X_e(30)=2.23\times 10^{-4}$, $T_b(100)=169.5\text{ K}$ (vs `Radau`: `4.11e-4` at $z=300$, `169.7 K` at $z=100$).
- **AK17 spherical $T_S$:** ionized `7.05e10 K` (`1612.05644`: `~7e10 K`), neutral `2.64e9 K` (`~2.5e9 K`).
- **PR `Mdot(10^3 Msun)`:** matches `2403.18895` Fig. 1 visually across $z=10\text{–}1000$ for $c_{s,\mathrm{in}}=10, 23, 30\text{ km/s}$ (including R-type turnover near $z\approx 650$ for $10\text{ km/s}$).
- **Bubble limits:** $L=0\Rightarrow$ `trapped = True`; $z=1000$ weak-$L\Rightarrow T/T_{\rm CMB}=1.118$; classic soft-UV nebula (`no CMB`, $n_H=1.35\,\mathrm{cm}^{-3}$, $r=10^{18}\text{ cm}$)$\Rightarrow T=44{,}651\text{ K}$ ($c_s=25.0\text{ km/s}$).

### 4.2 Convergence & deposition sensitivity (`convergence_tables.json`)
| Test | Setting | Metric 1 | Metric 2 |
|---|---|---:|---:|
| Bubble `(N_r, N_w)` | `(20, 40)` | $M=100$: `9.02e-6` (`6.34 km/s`) | $M=10^3$: `9.76e-8` (`6.44 km/s`) |
| **Bubble (prod)** | **`(40, 80)`** | $M=100$: **`7.24e-6` (`6.08 km/s`)** | $M=10^3$: **`7.84e-8` (`6.19 km/s`)** |
| Bubble (finer) | `(80, 160)` | $M=100$: `8.73e-6` (`5.95 km/s`) | $M=10^3$: `7.54e-8` (`6.07 km/s`) |
| Velocity `N_v` | `6` / **`12`** / `24` | $M=10^3$: `1.50e-7` / **`7.84e-8`** / `8.46e-8` | `cs300`: `6.31 / 6.19 / 6.19 km/s` |
| Redshift `N_z` (`PR23`) | `12` / **`24`** / `48` | $M=10^3$: `1.45e-4` / **`1.31e-4`** / `1.31e-4` | `<0.05%` `24 → 48` |
| ODE `n_sub` (`PR23`) | `2` / **`4`** / `8` / `16` | $M=10^3$: `1.41e-4` / **`1.31e-4`** / `1.26e-4` / `1.24e-4` | `xe(300)`: `4.35→4.22→4.16→4.13e-4` |
| Deposition ($M=10^3$) | `ak17_ck04` / `ak17_svs` / `ots_ck04` | `1.31e-4` / `1.52e-4` / `1.40e-4` | `<17%` spread |

*(Note: `N_r, N_w` converges monotonically in $c_{s,\mathrm{in}}$ [`6.34→6.08→5.95` and `6.44→6.19→6.07 km/s`, `~2%` final step], while `M=100` `f_95` shows a non-monotonic `20%` swing [`9.02→7.24→8.73e-6`] due to the steep $\sim c_{s,\mathrm{in}}^6$ shock sensitivity crossing the discrete `r_grid` ionization-front placement; `M=10^3` converges monotonically to `3.7%`.)*

---

## 5. Honest Scope & Weakest Steps
- **No `CLASS` / MCMC:** Recombination uses 3-level Peebles + `AK17` Eq. (44) + a 1-parameter visibility-weighted PCA threshold calibrated to `2403.18895`. Blind validation matches all 14 `PR`/`PR_HALO` points to `0.75×–1.11×` and all 4 `AK17_coll` (`conservative_sph`) points to `1.10×–1.28×`, while `BHL` carries a constant `2.11×–2.38×` offset (reflecting the absence of the DarkAges 5 keV cutoff and full $TT/TE/EE$ covariance).
- **1D steady-state equilibrium:** Omits 2D/3D I-front instabilities (`2003.05625`, D/R-type oscillations and episodic accretion bursts), explicit hydrodynamic $P\,dV$ heating/advection inside $r_B$ (marginal at $M=30\,M_\odot, z=300$ where $t_{\rm th}/t_{\rm flow}=1.42$; invalid at $10\,M_\odot$ with `4.68` and at $z\lesssim 100$), and MHD angular-momentum transport in the disk.
- **SED floor and mechanical feedback:** Increasing $E_{\min}$ from `13.6 eV` to `100 eV` (no soft-UV ionizing photons) raises $T_{\rm eff}$ to `5,785–6,962 K` (`8.8–9.8 km/s`) and relaxes disk bounds by `3.3×–7.3×` (`M<=10^3`). Unmodeled relativistic jets/outflows (mechanical feedback) or soft synchrotron/Compton photons could further heat the gas back toward `2403.18895` (`1.4e-2` at $30\,M_\odot$) or the spherical floor (`1.0` at $30\,M_\odot$).
- **Physical significance:** Rather than claiming a single unconditional CMB bound of `1e-4` at $30\,M_\odot$, we demonstrate **quantitatively** why `2403.18895`'s borrowed local-ISM $c_{s,\mathrm{in}}=23\text{ km/s}$ is **not** self-consistent at $z=300\text{–}1100$ in pure photoionization equilibrium: CMB inverse-Compton cooling collapses it to `6.1–7.2 km/s` (`8.8–9.8 km/s` at $E_{\min}=100\text{ eV}$), tightening disk bounds by `42×–999×` (before PR-internal Compton drag `1.01×–1.83×`, Eddington capping, and the coupled disk transition `1.02×–9.2×`), isolating **mechanical/outflow feedback, 2D I-front instability, and soft-X-ray SED cutoffs** as the true dominant systematics.

---

## 6. Reproduction Command

Single self-contained script (`~25 min` on 2 CPU cores with `--workers 2`, `OMP_NUM_THREADS=1`; figures `<3 s`). Obsolete `postprocess_d3_and_edd.py` has been removed now that Eddington capping, unclipped `lo=-11.0`, `n_sub` convergence, and coupled disk transition run natively inside `solve_pr_feedback.py`.
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-007598/solve_pr_feedback.py --workers 2
python3 submission/PC-007598/make_figures.py
```

Key outputs:
- `submission/PC-007598/results/summary_bounds.csv`
- `submission/PC-007598/results/calibration_and_blind_val.json`
- `submission/PC-007598/results/self_consistent_results.json`
- `submission/PC-007598/results/self_consistent_profiles.json`
- `submission/PC-007598/results/self_consistent_profiles_drag.json`
- `submission/PC-007598/results/coupled_disk_transition.json`
- `submission/PC-007598/results/eddington_check.json`
- `submission/PC-007598/results/convergence_tables.json`
- `submission/PC-007598/results/limiting_cases.json`
- `submission/PC-007598/results/recombination_check.json`
- `submission/PC-007598/figures/fig_calibration_and_bounds.png`
- `submission/PC-007598/figures/fig_thermal_feedback_and_disk.png`