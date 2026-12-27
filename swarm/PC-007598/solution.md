# PC-007598: Coupled Park–Ricotti Radiative Feedback, Dark-Age Photoionization–Thermal Equilibrium, and Disk-vs-Spherical CMB Bounds on Stellar-Mass PBHs

## Summary

The *entry point* of PC-007598 (implementing Park–Ricotti accretion with a fixed ionized sound speed $c_{s,\mathrm{in}} = 23\text{ km/s}$ and ADAF disk $\delta = 0.1$ in a recombination/Boltzmann code) is **already solved** in Agius et al. (2024, JCAP 07, 003; [`arXiv:2403.18895`](https://arxiv.org/abs/2403.18895)) and Facchinetti, Lucca & Clesse (2022/2024, PRD 107, 043537; [`arXiv:2212.07969`](https://arxiv.org/abs/2212.07969)). What remains open in `2403.18895` Sec. 6.1 and Sec. 7 is **self-consistently solving $c_{s,\mathrm{in}}(M, z, v_{\rm rel}, \dot M)$ from heating–cooling balance coupled to the radiative spectrum, DM mini-halos, and the disk-vs-spherical transition** — the dominant 2-dex systematic highlighted in `2403.18895`.

Earlier, **Ricotti, Ostriker & Mack (2008, ApJ 680, 829; [`arXiv:0709.0524`](https://arxiv.org/abs/0709.0524), Sec. IV.2.1, Eq. 36 & Fig. 5)** already balanced H I photoionization heating against CMB inverse-Compton cooling in the ionized region around accreting PBHs, deriving a luminosity-independent equilibrium temperature $T_{\rm HII} \approx 2{,}100\text{ K}$ at $z \approx 500$ ($\sim 56\%$ above $T_{\rm CMB}$ for spectral index $\beta=0.5$; $41\%$ for $\beta=1.5$) and concluding that local thermal feedback is negligible in their Bondi-type dark-age calculation (except a duty cycle $f_{\rm duty} \lesssim 30\%$ and internal Compton drag for $10^3\text{–}10^5\,M_\odot$, Sec. IV.2.2). Subsequent dark-age Park–Ricotti CMB analyses (`2212.07969`, `2403.18895`) instead imported $c_{s,\mathrm{in}} = 23\text{ km/s}$ ($T_{\rm II} \approx 4\times 10^4\text{ K}$) from local-ISM ($T_{\rm CMB}=0$) simulations (`PR13`; Sugimura & Ricotti 2020 `2003.05625`).

We solve a **1D steady-state coupled H+He photoionization–thermal equilibrium + Park–Ricotti (PR) accretion + DM mini-halo + PR-internal Compton drag + Eddington-cap + Poulin+2017 disk-transition** model across $M \in [10, 10^4]\,M_\odot$ on a **matched, converged grid over $z \in [15, 1200]$** ($N_z = 48$ log-spaced redshift nodes, $N_v = 128$ velocity points on $x = v/v_{\rm rms} \in [10^{-3}, 4.2]$ for calibration, headline disk, drag, spherical, and coupled runs; $N_v = 64$ for secondary sensitivity brackets; $N_r = 40$ radial shells; threshold-aligned composite Gauss–Legendre photon-energy quadrature $N_w = 80$; Peebles ODE $n_{\rm sub} = 8$), anchored with a **single global scalar threshold** to `2403.18895`'s `CLASS`+`Cobaya` MCMC result (`s_pca_thresh = 1.5554e-2`, $\Delta\tau_{\rm dark} = 0.01760$, exact anchor ratio `1.0000`).

**Headline findings (`verdict: partial`, conditional on 1D steady-state radiative equilibrium and the 1-parameter Peebles/PCA calibration):**

1. **Single-parameter blind validation matches `2403.18895` across all accretion modes (on matched $z \in [15, 1200]$, $N_z=48$, $N_v=128$):**
   - `14/14` `PR`/`PR_HALO` MCMC points ($10\text{–}10^4\,M_\odot$, 5.2 decades in $f_{\rm PBH}$) match to **`0.74×–1.11×`** (anchor exact `1.0000`).
   - 4.3-decade $c_{s,\mathrm{in}}\in[10,50]\text{ km/s}$ sweep matches to **`0.83×–1.65×`**; $\delta\in[10^{-3},0.5]$ sweep matches to **`0.93×–1.12×`**.
   - Converged `AK17_coll` matches `2403.18895`'s `conservative_sph` curve across $300\text{–}10^4\,M_\odot$ to **`1.06×–1.25×`**. (`BHL` carries a constant `2.15×–2.33×` offset across all 7 masses.)
2. **Relation to Ricotti, Ostriker & Mack (2008, `arXiv:0709.0524` Sec. IV.2.1) and what this solver adds:**
   - At $z = 500$, our pure-H optically-thin equilibrium reproduces ROM08's $T_{\rm HII}\approx 2{,}100\text{ K}$ closely ($1{,}947\text{ K}$ for $\beta=0.5$ vs ROM08 Eq. 36's $2{,}149\text{ K}$, differing $\sim 9\%$ due to Hui & Gnedin Case-B $\alpha_B(2000\text{ K}) = 9.11\times 10^{-13}$ vs ROM08's fixed $1.28\times 10^{-12}\text{ cm}^3/\text{s}$). Including primordial He I+II photoionization raises uniform-density equilibrium to $2{,}642\text{ K}$ ($\beta=0.5$) / $2{,}505\text{ K}$ ($\alpha=0.9$), and full 1D RT + BH X-ray Compton heating + PR jump density gives velocity-averaged $T_{\rm eff}(z=500) = 2{,}582\text{–}2{,}796\text{ K}$ ($T_{\rm eff} = 2{,}579\text{–}3{,}609\text{ K}$, $c_{s,\mathrm{in}} = 5.98\text{–}7.10\text{ km/s}$ across $z=300\text{–}1100$, $M=10\text{–}10^4\,M_\odot$ for $E_{\min}=13.6\text{ eV}, \alpha=0.9$).
   - Cutting off soft-UV photons at $E_{\min}=100\text{ eV}$ (`2403.18895` X-ray SED floor) raises $T_{\rm eff}$ to **$5{,}878\text{–}7{,}125\text{ K}$** ($c_{s,\mathrm{in}} = 8.91\text{–}9.93\text{ km/s}$ at $z=300\text{–}600$; $7{,}704\text{ K}$ at $z=500, v_{\rm rms}$), where local heating is no longer a small perturbation above $T_{\rm CMB}$. Disabling CMB cooling (`use_cmb_cool=False`) recovers the local-ISM hot nebula ($38{,}642\text{ K}$, $23.2\text{ km/s}$) and relaxes `SC_noCMBcool` to $0.122$ ($30\,M_\odot$) / $5.47\times 10^{-3}$ ($10^3\,M_\odot$).
   - **What our solver and limits add to ROM08:** (i) brings CMB-Compton-cooled H II temperatures into the post-ROM08 Park–Ricotti D/shock/R-type jump + Tseliakhovich–Hirata relative-velocity + DM mini-halo + Xie & Yuan ADAF framework (where even $c_{s,\mathrm{in}}\approx 6\text{ km/s}$ exceeds background $c_{s,b}\approx 2.9\text{ km/s}$ at $z=300$ due to $\mu: 1.22\to 0.62$ and $T_{\rm eff}/T_b\approx 3.3$, modifying PR jump densities and $r_{B,\mathrm{eff}}$ while remaining $\sim 3.8\times$ below $23\text{ km/s}$); (ii) quantifies H+He, secondary-electron, BH Compton, and $E_{\min}=100\text{ eV}$ SED-cutoff heating; (iii) computes PR-internal Compton drag ($\beta_{\rm in}(x_e=1)$, relaxing $f_{95}$ by `1.01×–1.88×`); (iv) maps steady-state validity $t_{\rm th}/t_{\rm flow}$ at $r_{B,\mathrm{eff}}$ (valid $\le 1$ at $z=300\text{–}1100$ for $M \ge 100\,M_\odot$ [`0.31` at $100\,M_\odot, z=300$; `0.015` at $10^3\,M_\odot$], marginal at $30\,M_\odot$ [`0.59–1.23`], invalid at $10\,M_\odot$ [`4.06` at $z=300$] and $z\lesssim 100$); and (v) translates these plus the coupled Poulin+2017 disk-vs-spherical transition into calibrated Planck-era 95% CL bounds.
   - Pure ADAF disk-mode bounds (native Eddington cap $L \le L_{\rm Edd}$, matched $z \in [15,1200]$, $N_z=48, N_v=128$) tighten dramatically relative to `2403.18895` `PR_HALO`:
     - **$30\,M_\odot$:** `1.07e-4` (no drag) / **`1.11e-4`** (drag) / `2.83e-4` ($E_{\min}=100\text{ eV}$), vs `1.42e-2` (**`50×–132×` tighter**).
     - **$100\,M_\odot$:** `7.24e-6` / **`8.19e-6`** / `3.89e-5`, vs `2.33e-3` (**`60×–322×` tighter**).
     - **$10^3\,M_\odot$:** `8.34e-8` / **`1.25e-7`** / `3.83e-7`, vs `7.83e-5` (**`204×–939×` tighter**; sub-Eddington, $L/L_{\rm Edd}\le 0.072$ no drag / `0.054` drag).
     - **$3\times 10^3\,M_\odot$:** `1.42e-8` (raw `1.12e-8`, $L/L_{\rm Edd}=0.544$) / **`2.66e-8`** (drag, $L/L_{\rm Edd}=0.300$) / `5.67e-8` ($E_{\min}=100\text{ eV}$), vs `7.37e-6` (**`130×–521×` tighter**).
     - **$10^4\,M_\odot$:** `6.80e-9` (raw `1.84e-9`, $L/L_{\rm Edd}=3.402$) / **`9.85e-9`** (drag, raw `8.93e-9`, $L/L_{\rm Edd}=1.112$) / `9.89e-9` ($E_{\min}=100\text{ eV}$), vs `6.46e-7` (**`65×–95×` tighter**).
3. **Coupled disk-vs-spherical transition (fixing the flipped inequality/exponent typo in `2403.18895` Sec. 4.1) and converged spherical bremsstrahlung:**
   - `2403.18895` Sec. 4.1 prints $f_{\rm PBH} M/M_\odot \ll ((1+z)/730)^3$, whereas Poulin et al. (2017, [`arXiv:1707.04206`](https://arxiv.org/abs/1707.04206)) Eq. (17) is **$f_{\rm PBH}^{1/2} M/M_\odot \gg ((1+z)/730)^3$**.
   - Solving $r_{\rm circ}/r_{\rm ISCO}$ self-consistently as a function of $f_{\rm PBH}$ ($d_{\rm ref}=0.05\text{ pc}$; exact sphere $0.05673\text{ pc}$ shifts `1.01×–1.17×`; cubic lattice $0.09144\text{ pc}$ shifts `1.03×–2.23×`) **relaxes** the Edd-capped + drag disk bound by **`1.02×–7.72×`**:
     - **`10 Msun`:** `4.38e-3` ($d=0.05$) / `9.76e-3` ($d=0.0914$).
     - **`30 Msun`:** `5.73e-4` ($d=0.05$) / `1.17e-3` ($d=0.0914$).
     - **`100 Msun`:** `4.91e-5` ($d=0.05$) / `9.47e-5` ($d=0.0914$).
     - **`300 Msun`:** `2.45e-6` ($d=0.05$) / `4.33e-6` ($d=0.0914$).
     - **`10^3 Msun`:** `1.78e-7` ($d=0.05$) / `2.36e-7` ($d=0.0914$).
     - **`3e3 Msun`:** `2.93e-8` ($d=0.05$) / `3.24e-8` ($d=0.0914$).
     - **`10^4 Msun`:** `1.01e-8` ($d=0.05$) / `1.04e-8` ($d=0.0914$).
   - **Converged pure spherical bremsstrahlung (`SC_PR_sph_brem`, $z\in[15,1200]$, $N_z=48, N_v=128$):** traps its H II bubble (`trap_frac = 1.00`, consistent with ROM08 Eq. 40 $r_{\rm HII}/r_B < 1$ with halos) and falls back to `AK17_coll`, yielding **`1.00` ($\le 100\,M_\odot$), `4.09e-1` ($300\,M_\odot$), `3.32e-2` ($10^3\,M_\odot$), `3.51e-3` ($3\times 10^3\,M_\odot$), and `3.43e-4` ($10^4\,M_\odot$)** — matching `AK17_coll` identically and converging to `<0.03%` against $N_v = 256$ (resolving the unconverged `N_v=12` quadrature bias in the earlier submission).

---

## 1. Model Equations, Prior-Work Relation, & Numerical Convergence Upgrades

### 1.1 Background, recombination, and energy deposition
Using Planck 2018 parameters matching `2403.18895` Fig. 1 ($\Omega_b h^2=0.02231$, $\Omega_c h^2=0.1198$, $h=0.6790$, $Y_{\rm He}=0.245$, $T_0=2.7255\text{ K}$) and Tseliakhovich–Hirata linear relative velocity $v_{\rm rms}(z) = \min[1,(1+z)/1000]\times 30\text{ km/s}$, we integrate a 3-level Peebles/RecFast hydrogen recombination + gas-temperature ODE (`n_sub = 8` substeps per interval) coupled to Ali-Haïmoud & Kamionkowski (2017, [`arXiv:1612.05644`](https://arxiv.org/abs/1612.05644)) Eq. (44):
$$a^{-7}\frac{d}{dt}\!\left(a^7 \dot\rho_{\rm dep}\right) = 0.1\,\bar n_H c\sigma_T\left(\dot\rho_{\rm inj} - \dot\rho_{\rm dep}\right),$$
using Chen & Kamionkowski (2004) deposition fractions ($\chi_h=(1+2x_e)/3$, $\chi_i=\chi_\alpha=(1-x_e)/3$). We compute $S_{\rm PCA} = \int_{30}^{1050} c\sigma_T \bar n_H \Delta X_e\,w_{\rm PCA}(z)\,\frac{dt}{dz}\,dz$ with $w_{\rm PCA}=\exp[-\frac{1}{2}(\log_{10}(z/500)/0.45)^2]$, fixing **one single scalar threshold** $S_{\rm PCA}^{95}=1.5554\times 10^{-2}$ ($\Delta\tau_{\rm dark}=0.01760$) at `2403.18895`'s benchmark `PR(10^3 Msun, c_{s,in}=23 km/s, delta=0.1)` ($f_{95}=1.3073\times 10^{-4}$), with both calibration and every self-consistent run sharing the **identical redshift domain $z \in [15, 1200]$ and $N_z = 48$ log-spaced nodes**.

### 1.2 Exact Park–Ricotti accretion + DM mini-halos + Compton drag + ADAF/spherical emission
- **PR jump conditions** (`2403.18895` App. A Eqs. 23–27): exact D-type, shock-front intermediate ($v_{\rm in}=c_{s,\mathrm{in}}$), and R-type branches.
- **PR-internal Compton drag (`include_compton_drag=True`):** inside the fully ionized bubble ($x_e=1$), $\beta_{\rm in} = \frac{4}{3}\frac{\sigma_T U_{\rm CMB}}{m_p c}\frac{r_{B,\rm eff}}{v_{\rm eff}}$ suppresses $\dot M_{\rm PR}$ by AK17's factor $\exp[4.5/(3+\beta_{\rm in}^{0.75})]/[(\sqrt{1+\beta_{\rm in}}+1)^2\lambda_{\rm iso}]$, extending ROM08 Sec. IV.2.2's qualitative discussion of internal Compton drag at $z>100$ quantitatively across all masses and velocities — relaxing $f_{95}$ by `1.01×` ($10\,M_\odot$), `1.04×` ($30$), `1.13×` ($100$), `1.19×` ($300$), `1.50×` ($10^3$), `1.88×` ($3\times 10^3$), and `1.45×` ($10^4$).
- **DM mini-halo effective Bondi radius** (`2403.18895` Eqs. 12–15): $\alpha=9/4$, $M_h = \frac{3000}{1+z}M$, $r_h = 58\,\mathrm{pc}\,(1+z)^{-1}(M_h/M_\odot)^{1/3}$, solved via Brent root-finding.
- **ADAF radiative efficiency & Eddington cap:** Xie & Yuan (2012) Table 1 piecewise power laws for $\delta\in\{10^{-3},0.1,0.5\}$ with $\dot M_{\rm Edd}=10 L_{\rm Edd}/c^2$, $\epsilon\le 0.1$, and $L=\min(L, L_{\rm Edd})$ applied self-consistently per $(z, v_{\rm rel})$.
- **Spherical bremsstrahlung (`1612.05644`):** exact $U_{\rm CMB} = a_R T_{\rm CMB}^4$, exact AK17 `eq:tau_fit` $\tau=1.5/(5+\gamma^{2/3})$, exact $\lambda(\gamma,\beta)$, $\chi_{\rm coll}=[2/(1+x_e)]^{12}$ ($T_S=7.05\times 10^{10}\text{ K}$ ionized and $2.64\times 10^9\text{ K}$ neutral vs paper `~7e10 K` and `~2.5e9 K`), $\mathcal{J}(X)$, and $\epsilon_{\rm sph}$.

### 1.3 Coupled 1D H+He photoionization–thermal solver & comparison to ROM08 (arXiv:0709.0524)
At each $(M,z,v_{\rm rel})$, we iterate $c_{s,\mathrm{in}}\to(\rho_{\rm in},v_{\rm in},r_{B,\rm eff},\dot M_{\rm PR})\to(L,L_\nu)\to(T(r),x_{\rm HII}(r),x_{\rm HeII}(r),x_{\rm HeIII}(r),r_S)\to c_{s,\mathrm{in}}$ with adaptive geometric damping to `< 0.1%` tolerance (`tol = 1e-3`, evaluating final $(\dot M, L, r_{B,\rm eff})$ at the converged $c_{s,\mathrm{in}}$):
- Log-spaced radial grid ($N_r=40$ prod; `20,40,80` convergence), **threshold-aligned composite Gauss–Legendre photon-energy quadrature in $\ln E$** ($N_w=80$ target nodes partitioned cleanly at $\max(I_{\rm HI}, E_{\min})$, $I_{\rm HeI}=24.5874\text{ eV}$, $I_{\rm HeII}=54.4178\text{ eV}$, $100\text{ eV}$, $10^5\text{ eV}$). This fixes an earlier unaligned `geomspace(13.5984, 1e5, 80)` truncation where $E_0 = 13.5984 < 13.6\text{ eV}$ dropped the first energy bin $[13.6, 15.2\text{ eV}]$ and straddled the He edges, removing the earlier 20% `(N_r, N_w)` drift at $M=100\,M_\odot$.
- Atomic physics: Osterbrock hydrogenic H I / He II + Verner et al. (1996) He I cross sections, Hui & Gnedin (1997) Case-B recombination, Shull & van Steenberg (1985) secondary electrons, Cen (1992) collisional ionization/excitation, free-free cooling, local BH X-ray Compton heating/cooling, and CMB inverse-Compton coupling $\Lambda_{\rm CMB} = n_e \frac{4\sigma_T a_R T_{\rm CMB}^4}{m_e c} k_B(T - T_{\rm CMB})$.
- **Quantitative comparison to Ricotti, Ostriker & Mack (2008, `arXiv:0709.0524` Sec. IV.2.1, Eq. 36 & Fig. 5) at $z = 500$ ($T_{\rm CMB}=1{,}366\text{ K}$, $t_{\rm Comp}=12.4\text{ yr}$ vs ROM08 $12.1\text{ yr}$; `results/limiting_cases.json`):**

| Spectrum at $z = 500$ | ROM08 Eq. (36) (pure H) | Our pure-H opt.-thin | Our H+He opt.-thin | Our 1D RT (uniform $\bar\rho_b$) | Our full SC PR ($10^3\,M_\odot, v_{\rm rms}$) | $c_{s,\mathrm{in}}$ [km/s] |
|---|---:|---:|---:|---:|---:|---:|
| $\beta=0.5, E_{\min}=13.6\text{ eV}$ (ROM08 sph.) | `2,149 K` (RT `~2,100 K`) | `1,947 K` | `2,642 K` | `2,636 K` | `3,248 K` | `6.74` |
| $\alpha=0.9, E_{\min}=13.6\text{ eV}$ (fiducial ADAF) | `2,041 K` | `1,879 K` | `2,505 K` | `2,493 K` | `2,807 K` | `6.26` |
| $\beta=1.5, E_{\min}=13.6\text{ eV}$ (ROM08 disk) | `1,925 K` | `1,802 K` | `2,349 K` | `2,314 K` | `2,407 K` | `5.80` |
| $\alpha=0.9, E_{\min}=100\text{ eV}$ (`2403.18895` floor) | — | — | — | `7,106 K` | `7,704 K` | `10.38` |

The step-by-step decomposition confirms that our solver recovers ROM08's CMB-cooled H II plateau in the pure-H limit (within $\sim 9\%$ from Hui & Gnedin $\alpha_B(2000\text{ K}) = 9.11\times 10^{-13}$ vs ROM08's fixed $1.28\times 10^{-12}\text{ cm}^3/\text{s}$), while He I/II photoionization adds $\sim 600\text{–}700\text{ K}$, BH X-ray Compton heating + PR jump density add $\sim 300\text{–}600\text{ K}$ at $r_{B,\mathrm{eff}}$, and removing soft UV photons ($E_{\min}=100\text{ eV}$) raises $T_{\rm eff}$ to $\sim 7.1\text{–}7.7\times 10^3\text{ K}$.

### 1.4 Coupled disk-vs-spherical transition
From Poulin et al. (2017, `1707.04206` Eqs. 13–16), binary-pair tidal torque gives $l = \omega r_{\rm cap}^2$ with $d \sim 0.05\text{ pc}\,(M/(f_{\rm PBH}M_\odot))^{1/3}$ (`0.05673 pc` exact sphere; `0.09144 pc` cubic lattice). We solve a smooth logistic switch (`0.3 dex` width in $\log_{10}(r_{\rm circ}/r_{\rm ISCO})$) between the self-consistent Eddington-capped ADAF disk and converged spherical bremsstrahlung luminosities as a function of $f_{\rm PBH}$, finding `non_monotonic = False` across all 63 `(M, variant)` runs.

---

## 2. Blind Validation Against `2403.18895` (`results/calibration_and_blind_val.json`)

See [fig_calibration_and_bounds.png](figures/fig_calibration_and_bounds.png) (left) and [fig_thermal_feedback_and_disk.png](figures/fig_thermal_feedback_and_disk.png) (right); all computed on the matched converged grid ($z\in[15,1200]$, $N_z=48$, $N_v=128$, $n_{\rm sub}=8$):

| $M\,[M_\odot]$ | Model `PR` | `2403.18895` `PR` | Ratio | Model `PR+halo` | `2403.18895` `PR+halo` | Ratio | Model `BHL` | `2403.18895` `BHL` | Ratio | `AK17_coll` | `2403.18895` `cons_sph` | Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | `8.20e-2` | `9.47e-2` | **0.87** | `7.69e-2` | `8.78e-2` | **0.88** | `5.96e-1` | `2.73e-1` | 2.18 | `1.00` | — | — |
| 30 | `1.46e-2` | `1.61e-2` | **0.91** | `1.32e-2` | `1.42e-2` | **0.93** | `1.04e-1` | `4.55e-2` | 2.28 | `1.00` | — | — |
| 100 | `2.65e-3` | `2.73e-3` | **0.97** | `2.25e-3` | `2.33e-3` | **0.97** | `1.60e-2` | `7.39e-3` | 2.17 | `1.00` | — | — |
| 300 | `6.22e-4` | `6.28e-4` | **0.99** | `4.76e-4` | `4.66e-4` | **1.02** | `3.27e-3` | `1.52e-3` | 2.15 | `4.09e-1` | `3.88e-1` | **1.06** |
| 1000 | `1.31e-4` | `1.31e-4` | **1.00** | `7.17e-5` | `7.83e-5` | **0.92** | `6.42e-4` | `2.98e-4` | 2.15 | `3.32e-2` | `2.80e-2` | **1.19** |
| 3000 | `1.62e-5` | `2.18e-5` | **0.74** | `5.85e-6` | `7.37e-6` | **0.79** | `1.40e-4` | `6.03e-5` | 2.33 | `3.51e-3` | `2.82e-3` | **1.25** |
| 10000 | `2.56e-6` | `2.48e-6` | **1.03** | `7.14e-7` | `6.46e-7` | **1.11** | `1.86e-5` | `8.16e-6` | 2.28 | `3.43e-4` | `2.74e-4` | **1.25** |

Blind `2403.18895` Fig. 7 sweeps at $M=10^3\,M_\odot$:
- **$c_{s,\mathrm{in}}$:** `10 km/s`: `1.98e-6` vs `1.20e-6` (`1.65×`); `23 km/s`: `1.31e-4` vs `1.31e-4` (`1.0000×`); `50 km/s`: `2.06e-2` vs `2.49e-2` (`0.83×`).
- **$\delta$:** `0.5`: `3.94e-5` vs `3.52e-5` (`1.12×`); `0.1`: `1.31e-4` vs `1.31e-4` (`1.0000×`); `0.001`: `2.51e-4` vs `2.70e-4` (`0.93×`).
- **`AK17_photo`:** `1.00 (10)`, `3.65e-1 (30)`, `2.61e-2 (100)`, `2.38e-3 (300)`, `1.77e-4 (10^3)`, `1.80e-5 (3e3)`, `1.72e-6 (10^4)`.

---

## 3. Main Results: Converged Self-Consistent Bounds (`results/summary_bounds.csv`)

All primary SC columns use the matched converged grid ($z\in[15,1200]$, $N_z=48$; $N_v=128$ for headline/drag/spherical/coupled, $N_v=64$ for sensitivity brackets; threshold-aligned GL energy grid) with native Eddington capping $L\le L_{\rm Edd}$:

| $M\,[M_\odot]$ | `2403.18895` `PR+halo` | SC fid (Edd-cap) | SC `raw` (no cap) | SC fid + drag (Edd-cap) | SC `a0.9, E100` | SC `hard` (`a0.6, E100`) | SC `γ=5/3` | SC `noCMBcool` | SC `sph. brem.` | Coupled `PR_heated` (drag, `0.05`) | Coupled (drag, `0.0914`) | $c_{s,\mathrm{in}}(300)$ | $T_{\rm eff}(500)$ [K] | $t_{\rm th}/t_{\rm flow}(300)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | `8.78e-2` | `5.61e-4` | `5.61e-4` | **`5.67e-4`** | `1.39e-3` | `1.38e-3` | `9.07e-4` | `4.68e-1` | `1.00` | **`4.38e-3`** | `9.76e-3` | 5.94 | 2582 | 4.06 |
| 30 | `1.42e-2` | `1.07e-4` | `1.07e-4` | **`1.11e-4`** | `2.83e-4` | `2.68e-4` | `1.86e-4` | `1.22e-1` | `1.00` | **`5.73e-4`** | `1.17e-3` | 5.95 | 2589 | 1.23 |
| 100 | `2.33e-3` | `7.24e-6` | `7.24e-6` | **`8.19e-6`** | `3.89e-5` | `3.91e-5` | `2.18e-5` | `3.35e-2` | `1.00` | **`4.91e-5`** | `9.47e-5` | 5.96 | 2600 | 0.31 |
| 300 | `4.66e-4` | `7.73e-7` | `7.73e-7` | **`9.18e-7`** | `3.67e-6` | `3.73e-6` | `1.87e-6` | `1.26e-2` | `4.09e-1` | **`2.45e-6`** | `4.33e-6` | 5.97 | 2658 | 0.078 |
| 1000 | `7.83e-5` | `8.34e-8` | `8.33e-8` | **`1.25e-7`** | `3.83e-7` | `4.00e-7` | `1.99e-7` | `5.47e-3` | `3.32e-2` | **`1.78e-7`** | `2.36e-7` | 6.09 | 2719 | 0.015 |
| 3000 | `7.37e-6` | `1.42e-8` | `1.12e-8` | **`2.66e-8`** | `5.67e-8` | `5.95e-8` | `2.74e-8` | `3.07e-3` | `3.51e-3` | **`2.93e-8`** | `3.24e-8` | 6.11 | 2777 | 0.0029 |
| 10000 | `6.46e-7` | `6.80e-9` | `1.84e-9` | **`9.85e-9`** | `9.89e-9` | `1.02e-8` | `6.93e-9` | `1.95e-3` | `3.43e-4` | **`1.01e-8`** | `1.04e-8` | 6.11 | 2796 | 0.0005 |

*Peak `L/L_Edd` (no drag / with drag, `results/eddington_check.json`): `M=10: 2.3e-5 / 2.2e-5`, `30: 1.2e-4 / 1.0e-4`, `100: 1.9e-3 / 1.4e-3`, `300: 0.009 / 0.007`, `1000: 0.072 / 0.054`, `3000: 0.544 / 0.300`, `10000: 3.402 / 1.112`.*

**Additional bracket checks (`self_consistent_results.json`, `coupled_disk_transition.json`):**
- **Hot vs cold seed hysteresis (eliminated with `tol=1e-3`!):** `cold_seed` (`3 km/s`) / `hot_seed` (`23 km/s`) raw ratio is **`0.999×–1.044×`** (`1.002×` at $10, 30\,M_\odot$, `1.000×` at $10^3, 3\times 10^3\,M_\odot$, `0.999×` at $10^4\,M_\odot$), confirming that the earlier `1.11–1.21×` spread was a `tol=0.015` stopping artifact and the thermal-accretion fixed point is unique.
- **Volume-averaged `T_eff` vs `T(r_B)`:** `0.94×–1.01×` (`1.00×` at $30\,M_\odot$, `0.94×` at $10^3\,M_\odot$).
- **Adiabatic $\gamma=5/3$ vs isothermal $\gamma=1$:** weakens `f_95` by `1.02×–3.01×` (`1.74×` at $30\,M_\odot$, `2.39×` at $10^3\,M_\odot$).
- **ADAF $\delta$ collapse for $M\ge 10^3\,M_\odot$:** high $\dot m$ hits the thin-disk cap ($\epsilon=0.1$), erasing the $\delta\in\{10^{-3},0.5\}$ dependence (`8.27e-8` vs `8.34e-8` at $10^3\,M_\odot$).
- **Coupled `d_ref` bracket:** `d=0.05673 pc` (exact sphere) is `1.01×–1.17×` weaker than `0.05 pc`; `d=0.09144 pc` (cubic lattice) is `1.03×–2.23×` weaker than `0.05 pc`.

---

## 4. Limiting-Case & Convergence Tables

### 4.1 Limiting-case checks (`recombination_check.json`, `limiting_cases.json`)
- **Unperturbed Peebles recombination (`n_sub=8`):** $X_e(1100)=0.1668$, $X_e(600)=9.88\times 10^{-4}$, $X_e(300)=4.16\times 10^{-4}$, $X_e(100)=2.73\times 10^{-4}$, $X_e(30)=2.21\times 10^{-4}$, $T_b(100)=169.6\text{ K}$.
- **AK17 spherical $T_S$:** ionized `7.05e10 K` (`1612.05644`: `~7e10 K`), neutral `2.64e9 K` (`~2.5e9 K`).
- **Bubble limits:** $L=0\Rightarrow$ `trapped = True`; $z=1000$ weak-$L\Rightarrow T/T_{\rm CMB}=1.103$; classic soft-UV nebula (`no CMB`, $n_H=1.35\,\mathrm{cm}^{-3}$, $r=10^{18}\text{ cm}$)$\Rightarrow T=38{,}642\text{ K}$ ($c_s=23.2\text{ km/s}$).

### 4.2 Convergence & legacy-grid bridge (`convergence_tables.json`)
Every discretization axis is verified up to **one step finer than production** over $z \in [15, 1200]$:

| Axis | Setting | Disk+drag ($M=10^3\,M_\odot$) | Secondary metric | Final step diff |
|---|---|---:|---:|---:|
| Bubble `(N_r, N_w)` | `(20, 40)` / **`(40, 80)`** / `(80, 160)` | `1.250e-7` / **`1.246e-7`** / `1.248e-7` | $M=100$: `8.35` / **`8.19`** / `8.25e-6` (`cs300=5.958`) | **`0.15%`** (`0.73%` at $100\,M_\odot$) |
| Velocity `N_v` (disk) | `12` / `24` / `48` / `64` / **`128`** / `256` | `1.251` / `1.259` / `1.251` / `1.237` / **`1.246`** / `1.248e-7` | `cs300`: `6.107 → 6.079 → 6.080 km/s` | **`0.15%`** (`128 → 256`) |
| Velocity `N_v` (`sph. brem.`) | `12` / `24` / `48` / `64` / **`128`** / `256` | $M=10^3$: `1.23e-1` / `3.73e-2` / `3.32e-2` / `3.32e-2` / **`3.32e-2`** / `3.32e-2` | $M=300$: `1.00 → 0.478 → 0.410 → 0.4094 → 0.4093` | **`<0.03%`** (`128 → 256`) |
| Redshift `N_z` (`z=[15,1200]`) | `14 [20,1100]` / `24` / `36` / **`48`** / `72` | `1.285` / `1.265` / `1.252` / **`1.246`** / `1.251e-7` | `SC_sph(10^3)`: `3.54 → 3.38 → 3.33 → 3.32 → 3.30e-2` | **`0.35%`** (`48 → 72`) |
| ODE `n_sub` (recalibrated) | `4` / **`8`** / `16` | `PR+halo(10^3)`: `7.185` / **`7.165`** / `7.165e-5` | `AK17_coll(10^3)`: `3.248` / **`3.317`** / `3.344e-2` | **`0.01%`** / **`0.81%`** |
| Deposition ($M=10^3$ `PR23`) | `ak17_ck04` / `ak17_svs` / `ots_ck04` | `1.307e-4` / `1.511e-4` / `1.413e-4` | — | `<16%` spread |

**Bridge to legacy unaligned energy-grid check (`M = 10^3 Msun`, drag + Edd-cap):**
- Legacy unaligned `E_grid` (`N_w=80`, `tol=0.015`, `n_sub=4`) at `z=[15,1200], N_z=24, N_v=24`: **`1.368e-7`** (reproducing the ~`1.37e-7` check); on `48×128`: **`1.331e-7`**.
- Threshold-aligned GL energy grid (`48×128`, `n_sub=8`): **`1.246e-7`** (`warm_start_z=True`) vs **`1.235e-7`** (`warm_start_z=False`, `0.9%` difference), removing the `~6.5%` unaligned energy-bin bias.

---

## 5. Honest Scope & Weakest Steps
- **No `CLASS` / MCMC:** Recombination uses 3-level Peebles + `AK17` Eq. (44) + a 1-parameter visibility-weighted PCA threshold calibrated to `2403.18895`. Blind validation matches all 14 `PR`/`PR_HALO` points to `0.74×–1.11×` and all 4 `AK17_coll` (`conservative_sph`) points to `1.06×–1.25×`, while `BHL` carries a constant `2.15×–2.33×` offset (absence of DarkAges 5 keV cutoff and full $TT/TE/EE$ covariance).
- **1D steady-state equilibrium:** Omits 2D/3D I-front instabilities (`2003.05625`, D/R-type oscillations and episodic accretion bursts), explicit hydrodynamic $P\,dV$ heating/advection inside $r_B$ (marginal at $M=30\,M_\odot, z=300$ where $t_{\rm th}/t_{\rm flow}=1.23$; invalid at $10\,M_\odot$ with `4.06` and at $z\lesssim 100$), and MHD angular-momentum transport in the disk.
- **SED floor and mechanical feedback:** Increasing $E_{\min}$ from `13.6 eV` to `100 eV` (no soft-UV ionizing photons) raises $T_{\rm eff}$ to `5,878–7,125 K` (`8.9–9.9 km/s`) and relaxes disk bounds by `2.5×–5.4×` (`M<=10^3`). Unmodeled relativistic jets/outflows (mechanical feedback) or soft synchrotron/Compton photons could further heat the gas back toward `2403.18895` (`1.4e-2` at $30\,M_\odot$) or the spherical floor (`1.0` at $30\,M_\odot$).
- **Physical significance:** Building on ROM08 Sec. IV.2.1's finding that CMB inverse-Compton cooling thermostats dark-age PBH H II regions near $\sim 2\text{–}3\times 10^3\text{ K}$, we show quantitatively that `2403.18895`'s borrowed local-ISM $c_{s,\mathrm{in}}=23\text{ km/s}$ is **not** self-consistent at $z=300\text{–}1100$ in pure photoionization equilibrium. In our coupled 1D PR+halo+drag+disk-transition model, this collapses $c_{s,\mathrm{in}}$ to `6.0–7.1 km/s` (`8.9–9.9 km/s` at $E_{\min}=100\text{ eV}$), isolating **mechanical/outflow feedback, 2D I-front instability, and soft-X-ray SED cutoffs** as the true dominant systematics.

---

## 6. Reproduction Command

Self-contained script (embedded Agius+2024 reference data; optional Numba acceleration with exact pure-NumPy fallback; `~36 min` on 2 CPU cores with `--workers 2`, `OMP_NUM_THREADS=1`; figures `<3 s`).
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u solve_pr_feedback.py --workers 2
python3 make_figures.py
```

Key outputs:
- `results/summary_bounds.csv`
- `results/calibration_and_blind_val.json`
- `results/self_consistent_results.json`
- `results/self_consistent_profiles.json`
- `results/self_consistent_profiles_drag.json`
- `results/coupled_disk_transition.json`
- `results/eddington_check.json`
- `results/convergence_tables.json`
- `results/limiting_cases.json`
- `results/recombination_check.json`
- `figures/fig_calibration_and_bounds.png`
- `figures/fig_thermal_feedback_and_disk.png`
