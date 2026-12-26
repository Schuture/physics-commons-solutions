# Mesoscopic Transformation Length Scales Upon Heating Liquid-Cooled Glasses (PC-016136)

## 1. Executive Summary and Scope

**Verdict: `partial`.** Combining (i) single-threaded C++ molecular dynamics (MD) and hybrid swap-MC simulations of the benchmark 2D size-polydisperse soft-disk model (Berthier *et al.*, 2019; Herrero *et al.*, 2023) in $NPT$ ($P=2.31$) and $NVT$, (ii) exact $d$-dimensional Crofton–KJMA nucleation-and-growth scaling formulas (verified to $\le 1.5\%$ by independent 2D continuum-arrival-time Monte Carlo), and (iii) generalized-VFT extrapolation calibrated to published open-access parameters for real glass formers (Indomethacin, Toluene, Au-BMG from PMC5073287; TPD from `arXiv:2301.03506` and `arXiv:2301.08458`), we obtain the following bounded quantitative results:

1. **MD-accessible conventionally liquid-cooled glasses ($\gamma_c \in [3\times 10^{-5}, 10^{-2}]$, zero swaps, $T_f \approx 0.10\text{--}0.19$): NO mesoscopic length scale.** Across isothermal jumps ($T_h \in [0.11, 0.20]$) and linear heating ramps ($\gamma_h \in [10^{-4}, 10^{-2}]$, overheating $\gamma_h/\gamma_c$ up to $333$), the stability ratio stays $S_B \equiv t_{99}/\tau_B^{\mathrm{eq}}(T_h) \approx 6.9\text{--}8.3$ ($t_{1/2}/\tau_B \approx 0.8\text{--}1.25$), the Avrami exponent stays $n_{\mathrm{av}} = 0.92\text{--}1.39$ (cooperative softening, far below $n = d+1 = 3$), the chord length $\ell_{\mathrm{tr}} = 3.5\text{--}4.6\sigma$ matches equilibrium ($\ell_{\mathrm{tr}}/\ell_{\mathrm{tr}}^{\mathrm{eq}} = 1.00\text{--}1.15$), and at $N=16384$ ($\gamma_c = 10^{-3}, T_h = 0.14$) the 2D Debye–Porod correlation length is $\xi_4^{\mathrm{DP}} = 2.11\sigma$ vs equilibrium $\xi_4^{\mathrm{DP,eq}}(0.14) = 2.71\sigma$ ($\approx 0.8\text{--}1.0\times$). Rapid heating ramps push $T_{1/2}$ to $0.295\text{--}0.300$ and *shrink* $\xi_4$ toward $\sim 1.4\sigma$.
2. **Swap-equilibrated deep-glass stability bridge ($T_f = 0.085, 0.070, 0.055, 0.035$, pure-MD heating, zero swaps during heating): sharp crossover to mesoscopic liquid domains.** At fixed stability ratios across **three distinct $(T_f, T_h)$ pairs** — $(0.070, 0.14)$, $(0.055, 0.16)$, and $(0.035, 0.18)$ — transformation sharpens into spatially separated liquid pockets at a collapsed threshold
   $$S_B = t_{99}/\tau_B^{\mathrm{eq}} \approx 10.0\text{--}11.3, \qquad S_{\mathrm{cr}} = t_{99}/\tau_{\mathrm{cr}}^{\mathrm{eq}} \approx 106\text{--}131,$$
   quantitatively adjacent to Vila-Costa *et al.*'s experimental TPD crossover $\tau_{\mathrm{glass}}/\tau_\alpha = 180 \pm 60$ (`arXiv:2301.03506`). Above this threshold ($S_B = 14\text{--}34$, $S_{\mathrm{cr}} = 159\text{--}376$, $n_{\mathrm{av}} = 2.6\text{--}5.4$, $t_{99}/t_{1/2} = 1.39\text{--}2.15$):
   - At $N=16384$ ($L \approx 129\sigma$, $q_{\min} = 0.059$), $S_4(q_{\min}, t_{1/2})$ surges to **$93.9$** ($46.7\times$ eq $2.01$) for $(T_f=0.035, T_h=0.16)$, and cage-relative $S_4^{\mathrm{CR}}(q)$ agrees within $\sim 10\%$ ($84.1$), ruling out 2D Mermin–Wagner drift.
   - Grid-free 2D Debye–Porod ($p=1.5$, sharp-interface Porod tail) fits give $\xi_4^{\mathrm{DP}} = \mathbf{14.66\sigma}$ (**$7.3\times$ eq $2.01\sigma$**, $R^2=0.977$, flat over $q_{\max} \in [1.0, 2.0]$) at $(0.035, 0.16)$ and $\xi_4^{\mathrm{DP}} = \mathbf{9.62\sigma}$ (**$5.1\times$ eq**, with a resolved finite-$q$ peak $S_4 = 45.5$ at $q^* = 0.105$) at $(0.035, 0.17)$, with real-space $g_4(r)$ decay $\xi_e = 8.27\sigma$, chord length $\ell_{\mathrm{tr}} = 9.97\sigma$ ($2.57\times$ eq $T=0.16$, $2.39\times$ liquid-cooled $N=16384$), and early-time ($x_l=0.05$) pocket spacing $L_p = 12.90\sigma$.
   - Independent planar liquid-glass front simulations yield $v_2 \in [0.0180, 0.1123]$ ($R^2 = 0.992\text{--}0.998$), microscopic step length $\ell_{\mathrm{cr}} \equiv v_2 \tau_{\mathrm{cr}} = 0.14\text{--}0.72\sigma$ (matching Hocky *et al.* 2014's $0.1\text{--}1\sigma$), crossover length $\ell_c = v_2 t_{99} = 45.3\text{--}76.5\sigma$, and ratio $\ell_{\mathrm{tr}}/\ell_c = 0.21\text{--}0.25$ for $(0.035, 0.155\text{--}0.170)$ — matching our two-velocity Crofton–KJMA formula.
   - $NVT$ controls verify the pressure-rigidity mechanism: suppressing expansion slows $(0.035, 0.16)$ by $>6\times$ ($x_l = 0.0007$ at $t=6000$) and slows $(10^{-4}, 0.14)$ from $t_{1/2}=147.9$ to $953.2$ while keeping $n_{\mathrm{av}} = 0.90$ and $\ell_{\mathrm{tr}} = 4.64\sigma$.
3. **Exact Crofton–KJMA scaling and conditional laboratory prediction (not direct MD at lab rates).** For classical $d$-dimensional KJMA with $x_l(t_{\mathrm{tr}}) = 1-\epsilon$ ($\Lambda = \ln(1/\epsilon) = \ln 100$):
   $$L_p \equiv n_{\mathrm{act}}^{-1/d} = \beta_d \, v t_{\mathrm{tr}} = \beta_d \, \ell \, S, \qquad \ell_{\mathrm{tr}}(t_{1/2}) = \frac{k_d}{(d+1)\ln 2}\,v t_{1/2} = \gamma_d \, v t_{\mathrm{tr}},$$
   with $\beta_2 = 0.6509$, $\gamma_2 = 0.8036$ ($d=2$) and $\beta_3 = 0.7163$, $\gamma_3 = 0.8986$ ($d=3$). Applied to Ruiz-Ruiz *et al.* (2023) ultrastable TPD ($v = 0.3\,\mathrm{nm/s}, t_{\mathrm{tr}} = 1.62\times 10^4\,\mathrm{s}, \nu = 6\times 10^7\,\mathrm{m^{-2}s^{-1}}$), their headline $(\nu \cdot 1\,\mathrm{s})^{-1/2} \approx 129\,\mu\mathrm{m}$ (p. 9, repeated as "hundred microns" in Conclusions) uses an arbitrary $1\,\mathrm{s}$ window; as Ruiz-Ruiz *et al.* themselves note on p. 10, evaluating over $3000\,\mathrm{s}$ yields $\approx 2\,\mu\mathrm{m}$ (vs $\approx 1.2\,\mu\mathrm{m}$ front distance), consistent with $1.7\text{--}2.2\,\mu\mathrm{m}$ over a $3500\text{--}6000\,\mathrm{s}$ active window and our formal 2D KJMA spacing $L_p = 3.2\,\mu\mathrm{m}$, $\ell_{\mathrm{tr}} = 3.9\,\mu\mathrm{m}$ ($\ell_c = 4.9\,\mu\mathrm{m}$). For **conventional liquid-cooled glasses** ($T_f = T_g$) under generalized-VFT extrapolation (PMC5073287 Table 1, valid only near $T_g$, bracketing $\ell = v\tau_\alpha \in [3, 30]\,\mathrm{pm}$):
   - Near conventional $T_g$ ($\beta \sim 0.1\text{--}1\,\mathrm{K/s}$), $S \lesssim 30 \implies L_p < 1\,\mathrm{nm}$ (not mesoscopic).
   - Under fast-scanning / flash-DSC heating ($T_h = T_g + 30\text{--}40\,\mathrm{K}$), **fragile organic glasses** are *predicted* to enter the mesoscopic regime: **Indomethacin** ($m=89$, $\beta \approx 1.1\times 10^3\,\mathrm{K/s}$, $S \approx 2.6\times 10^3$) gives $L_p \approx 5.5\text{--}55\,\mathrm{nm}$; **Toluene** ($\beta \approx 1.4\text{--}7.8\times 10^5\,\mathrm{K/s}$, $S \approx 3.5\text{--}6.4\times 10^3$) gives $L_p \approx 7.5\text{--}138\,\mathrm{nm}$. **Stronger Au-BMG** ($m=54$) reaches only $S \approx 43$ ($L_p < 1\,\mathrm{nm}$) at $T_g + 40\,\mathrm{K}$ and requires $T_g + 58.6\,\mathrm{K}$ ($\beta \approx 1.5\times 10^3\,\mathrm{K/s}$) just to cross $S = 180$.

**Exact scope / why `partial`:** Direct atomistic simulations here are 2D, use a single repulsive soft-disk potential, and reach cooling rates $\gamma_c \ge 3\times 10^{-5}$ (not lab cooling rates $\sim 10^{-11}\text{--}10^{-13}$ LJ units). Laboratory predictions for liquid-cooled glasses rely on 2D$\to$3D KJMA transfer, an empirical generalized-VFT extrapolation valid only within $\sim 40\text{--}50\,\mathrm{K}$ of $T_g$, and an unmeasured microscopic length $\ell = v\tau_\alpha$ for conventional glasses (bracketed over $3\text{--}30\,\mathrm{pm}$).

---

## 2. Literature Audit (Through 2026)

Every paper cited below was opened directly (PDF/XML/arXiv):

- **Hocky, Berthier & Reichman**, *J. Chem. Phys.* **141**, 224503 (2014) [`arXiv:1409.6730`]: Heated *randomly pinned* 2D 65:35 KA LJ glasses ($N=10^4, f=0\text{--}15\%$). Showed $S_4(k, \tau_{1/2}, t_w=0)$ grows with $f$ and front crossover $\xi = \ell S$ with $\ell \approx 0.1\text{--}1\sigma$. Did not compute $\xi_4$ for liquid-cooled glasses.
- **Rodríguez-Tinoco, Ràfols-Ribé, González-Silveira & Rodríguez-Viejo**, *Sci. Rep.* **6**, 35607 (2016) [`PMC5073287`]: Generalized-VFT fit $\tau_g(T; T_f) = \tau_{g0} \exp[(AT_f+B)T_0/(T-T_0)]$ (Table 1: IMC, Toluene, Au-BMG).
- **Vila-Costa, Gonzalez-Silveira, Rodríguez-Tinoco, Rodríguez-López & Rodríguez-Viejo**, *Nat. Phys.* **19**, 114 (2023) [`arXiv:2301.03506`]: Nanocalorimetry of TCTA-capped TPD glasses (including liquid-cooled TPD aged 96 h at $319\,\mathrm{K}$). Established crossover $\tau_{\mathrm{glass}}/\tau_\alpha = 180 \pm 60$ and noted conventional TPD ($-10\,\mathrm{K/min}$) crosses above $359\,\mathrm{K}$. Measured **no** length scale.
- **Ruiz-Ruiz, Vila-Costa, Bar *et al.***, *Nat. Phys.* **19**, 1509 (2023) [`arXiv:2301.08458`]: Real-time AFM/OM wrinkling of TCTA-capped *ultrastable vapor-deposited* TPD ($T_f=292\,\mathrm{K}$, $T=349\,\mathrm{K}$, $t_{\mathrm{tr}}=270\,\mathrm{min} \approx 2\times 10^6 \tau_\alpha$, $v=0.3\pm 0.1\,\mathrm{nm/s}$, $\nu=(6\pm 2)\times 10^7\,\mathrm{m^{-2}s^{-1}}$). Proposed ultrathin capped liquid-cooled layers for future work; did not measure them.
- **Herrero, Scalliet, Ediger & Berthier**, *PNAS* **120**, e2220824120 (2023) [`arXiv:2210.04775`]: 2D polydisperse soft-disk $NPT$ MD ($N=64000, 256000$) of *swap-MC ultrastable* glass ($T_i=0.035, P_i=2.31, T_a=0.10\text{--}0.20$). Discovered two-step devitrification ($v_1 < v_2$ via compressed droplets), Avrami $n \approx 4.5$, and chord length $\ell_{\mathrm{tr}}$ up to $\approx 60\sigma$ ($\ell_{\mathrm{tr}} < \ell_c$). Did not study liquid-cooled $\gamma_c$/$\gamma_h$ sweeps or $S_4(q,t)/\xi_4$.
- **Herrero, Ediger & Berthier**, *J. Chem. Phys.* **159**, 114504 (2023) [`arXiv:2304.12039`]: Propagating-front roughness in swap-MC ultrastable glasses.
- **Chacko, Landes, Biroli, Dauchot, Liu & Reichman**, *Phys. Rev. X* **14**, 031012 (2024) [`arXiv:2312.15069`]: Heating-vs-cooling asymmetry in 2D soft disks, attributing domains on heating to dynamical facilitation (not classical nucleation interfacial tension). Did not measure $\xi_4^{\mathrm{heat}}(\gamma_c, T_h)$ or lab liquid-cooled scales.
- **Berthier *et al.***, *J. Stat. Mech.* (2019) [`arXiv:1811.12837`]: Hybrid swap-MD algorithm for the same 2D polydisperse model.
- **2024–2026 searches:** Checked arXiv and web (`devitrification`, `liquid-cooled`, `four-point`, `chord length`, `rejuvenation`, `Nath & Karmakar 2025 arXiv:2512.17168` [aging down-quench], `arXiv:2611.08667` [crystal devitrification], `arXiv:2610.02426` [metallic glass $T$-jumps]). None resolves PC-016136.

---

## 3. Model, Engine, and Observables

**Model (`glass_heat.cpp`):** Exact 2D continuously polydisperse soft repulsive disks from Berthier *et al.* (2019) / Herrero *et al.* (2023):
$P(\sigma) = A\sigma^{-3}$ on $[\sigma_{\min}, \sigma_{\max}] = [0.729, 1.62]$, non-additive $\sigma_{ij} = \tfrac{1}{2}(\sigma_i+\sigma_j)(1 - 0.2|\sigma_i-\sigma_j|)$, and $C^2$-smooth shifted potential
$$V_{ij}(r) = \varepsilon\!\left[\left(\frac{\sigma_{ij}}{r}\right)^{12} + c_0 + c_2\!\left(\frac{r}{\sigma_{ij}}\right)^2 + c_4\!\left(\frac{r}{\sigma_{ij}}\right)^4\right], \quad r_c = 1.25\sigma_{ij},$$
with $c_0=-28/1.25^{12}$, $c_2=48/1.25^{14}$, $c_4=-21/1.25^{16}$, $m=\varepsilon=1$. Because finite-sample draws of $[\sigma_{\min},\sigma_{\max}]$ give $\langle\sigma\rangle = 1.0073\text{--}1.0113$, equilibrium density at $(T=0.035, P=2.31)$ is $\rho = 0.9798\text{--}0.9848$, yielding $\rho\langle\sigma\rangle^2 = 1.0020$ ($N=1024$), $1.0009$ ($N=4096$), and $0.9992$ ($N=16384$) — matching Herrero *et al.*'s $\rho_i = 1.000$ to $\le 0.2\%$.

**Integrator & Self-Tests (`./glass_heat test`):** Single-threaded C++17 with half-shell Verlet lists (`skin=0.40`), reversible 2D Martyna–Tobias–Klein isotropic $NPT$ ($\tau_T=1.0, \tau_P=3.0$) / $NVT$ integrator, and detailed-balance hybrid swap-MD (symmetric proposal $|\sigma_i-\sigma_j|\le 0.25$, $n_{\mathrm{swap}}=2.0$ per $0.1\tau$ block, strictly **disabled** during all `cool`, `heat`, and `front` runs):
- Verlet vs brute-force ($N=256$): $|\Delta\mathrm{PE}| = 1.42\times 10^{-14}$, $|\Delta\mathrm{Vir}| = 0$, $\max|\Delta\mathbf{F}| = 3.13\times 10^{-14}$.
- NVE ($dt=0.005$, 2000 steps): $\max|\Delta E|/N = 1.70\times 10^{-4}$.
- NPH ($dt=0.005$, 2000 steps): $\max|\Delta H'|/N = 2.72\times 10^{-5}$.
- NVT swap check ($N=1024, T=0.035, \rho=1.0$): $P = 2.2716$ (vs $2.31$ unnormalized, $1.6\%$; exact in $\langle\sigma\rangle$ units), swap acceptance $9.4\%$.
- Throughput: $\approx 88\,\mathrm{ns/(particle\cdot step)}$ at $N=4096\text{--}16384$ on 1 core.
- *Bug caught & fixed during run:* In `front` mode, the thermostat originally used $g=2N$ while freezing $80\%$ of particles during slit melting, overheating the slit by $5\times$; fixed to $g=2 N_{\mathrm{unfrozen}}$ with $dt=0.005$ slit melting at $T=0.5$ (and $W_0=6.0$), yielding clean $R^2=0.992\text{--}0.998$ linear front growth.

**Mermin–Wagner-free observables:**
- Local bond-breaking correlation $C_B^i(t) = n_i(t|0)/n_i(0)$ ($r_{ij}/\sigma_{ij} < 1.35$); binary liquid indicator $b_i(t) = \mathbf{1}[C_B^i(t) \le 0.5]$; $x_l(t) = \langle b_i(t)\rangle$; $t_{1/2}$ ($x_l=0.5$), $t_{99}$ ($x_l=0.99$). Equilibrium $\tau_B$ ($C_B=0.5$), cage-relative $\tau_{\mathrm{cr}}$ ($F_s^{\mathrm{CR}}(q_*=6.9)=e^{-1}$), and $\tau_s$ ($F_s(6.9)=e^{-1}$).
- Four-point structure factor $S_4(q, t_{1/2}) = \frac{1}{N}\langle |\sum_i (b_i - x_l) e^{i\mathbf{q}\cdot\mathbf{r}_i(0)}|^2\rangle$ on exact periodic wavevectors $\mathbf{q} = (2\pi/L_0)(m_x, m_y)$ (plus continuous $\delta C_B^i$ and cage-relative $|{\Delta\mathbf{u}}_i^{\mathrm{CR}}| > 0.22$ cross-check $S_4^{\mathrm{CR}}$). Fit both Ornstein–Zernike ($p=1$) and **2D Debye–Porod** ($p=1.5$, matching sharp-interface $q^{-3}$ Porod scattering in 2D):
  $$S_4(q) = \mathrm{Var}(b) + \frac{\chi_4}{\bigl[1 + (q\xi_4)^2\bigr]^p}.$$
- Real-space normalized connected correlation $g_4(r)$ ($e^{-1}$ decay length $\xi_e$).
- Coarse-grained grid ($a_c=1.47$, Herrero *et al.* 2023) mean chord lengths $\ell_l, \ell_g$, $\ell_{\mathrm{tr}} = \tfrac{1}{2}(\ell_l+\ell_g)$ at $x_l\approx 0.5$, and 4-connected periodic liquid-pocket spacing $L_p = (n_{\mathrm{clus}}/L^2)^{-1/2}$ at $x_l \approx 0.05$.

---

## 4. Simulation Results (`submission/PC-016136/data/`)

### 4.1 Multi-Seed Equilibrium Reference ($N=4096, P=2.31$, 3 seeds each except $T=0.100$)

| $T$ | $\tau_B$ | $\tau_{\mathrm{cr}}$ | $\tau_s$ | $S_4(q_0)$ | $\xi_4^{\mathrm{OZ,sub}}$ | $\xi_4^{\mathrm{DP,sub}}$ | $\xi_4^{\mathrm{CR,DP}}$ | $\ell_{\mathrm{liq}}$ | $\ell_{\mathrm{gla}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.250 | $13.5\pm 0.2$ | 1.45 | 0.86 | 1.48 | 3.11 | 1.88 | 0.49 | $3.31\pm 0.01$ | 3.81 |
| 0.200 | $29.5\pm 0.6$ | 2.67 | 1.14 | 1.66 | 2.71 | 1.73 | 0.54 | $3.44\pm 0.07$ | 4.13 |
| 0.160 | $71.9\pm 1.5$ | 5.94 | 1.80 | 2.01 | 3.40 | 2.01 | 0.63 | $3.59\pm 0.03$ | 4.16 |
| 0.140 | $139.7\pm 9.7$ | 13.27 | 2.33 | 4.55 | 5.27 | 2.71 | 0.89 | $3.75\pm 0.19$ | 4.30 |
| 0.120 | $437.9\pm 21.9$ | 40.91 | 4.68 | 6.31 | 5.90 | 2.90 | 1.32 | $4.38\pm 0.17$ | 4.71 |
| 0.110 | $1246.6\pm 209.2$ | 128.51 | 13.83 | 5.99 | 7.53 | 3.59 | 2.06 | $4.55\pm 0.19$ | 4.82 |
| 0.100 | 5494.5 (n=1) | 1242.0 | 51.32 | 16.81 | capped | 5.22 | 3.10 | 5.66 | 5.74 |

*(Source: `data/eq_summary.csv` and `data/s4_profiles.json`. Note: $\tau_{\mathrm{cr}}$ and $\tau_s$ printed in this table are 1-seed `phase0` values; Table 4.3 computes $S_{\mathrm{cr}}$ using the 3-seed `eq_summary.csv` mean $\tau_{\mathrm{cr}}$: `1.40, 2.71, 6.17, 14.58, 42.67, 168.37` at $T=0.25, 0.20, 0.16, 0.14, 0.12, 0.11$.)*

### 4.2 Conventionally Liquid-Cooled Glasses (Zero Swaps, $N=4096, P=2.31$)

Moynihan fictive temperatures from cooling logs (`data/cooling_Tf.csv`):

| $\gamma_c$ | $n$ | $T_f(\rho)$ | $T_f(\mathrm{PE})$ | $\rho(0.035)$ | $\mathrm{PE}/N(0.035)$ |
|---:|---:|---:|---:|---:|---:|
| $10^{-2}$ | 3 | $0.185\pm 0.016$ | $0.160\pm 0.000$ | 0.95092 | 0.19147 |
| $10^{-3}$ | 3 | $0.128\pm 0.015$ | $0.120\pm 0.006$ | 0.95869 | 0.18996 |
| $10^{-4}$ | 3 | $0.106\pm 0.010$ | $0.112\pm 0.010$ | 0.96265 | 0.18749 |
| $3\times 10^{-5}$ | 1 | 0.101 | 0.098 | 0.96449 | 0.18624 |

Isothermal heating jumps (`data/liquid_cooled_heat.csv`; `s0` = unsubtracted OZ, `sub` = $\mathrm{Var}(b)$-subtracted OZ):

| $\gamma_c$ | $T_h$ | $n$ | $t_{1/2}$ | $t_{99}$ | $S_B$ | $n_{\mathrm{av}}$ | $\xi_4^{\mathrm{OZ,s0}}$ | $\xi_4^{\mathrm{OZ,sub}}$ | $\ell_{\mathrm{liq}}$ | $\ell_{\mathrm{gla}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-2}$ | 0.14 | 3 | 108.2 | 993.6 | 7.1 | 1.04 | 2.55 | 4.89 | 4.00 | 4.41 |
| $10^{-2}$ | 0.12 | 3 | 269.6 | 3425.6 | 7.8 | 0.92 | 2.57 | 4.36 | 3.96 | 4.51 |
| $10^{-3}$ | 0.14 | 3 | 120.2 | 980.1 | 7.0 | 1.12 | 1.99 | 4.38 | 3.90 | 4.39 |
| $10^{-3}$ | 0.12 | 3 | 341.4 | 3226.7 | 7.4 | 1.04 | 2.31 | 4.20 | 4.51 | 4.01 |
| $10^{-4}$ | 0.20 | 1 | 27.2 | 187.8 | 6.4 | 1.24 | 1.42 | 2.84 | 3.66 | 4.03 |
| $10^{-4}$ | 0.16 | 1 | 64.3 | 548.4 | 7.6 | 1.25 | 1.80 | 3.67 | 3.52 | 4.01 |
| $10^{-4}$ | 0.14 | 3 | 143.0 | 1066.7 | 7.6 | 1.25 | 3.16 | 8.47 | 4.17 | 4.37 |
| $10^{-4}$ | 0.12 | 3 | 463.4 | 3282.0 | 7.5 | 1.19 | 2.80 | 4.68 | 4.30 | 4.43 |
| $10^{-4}$ | 0.11 | 1 | 1004.2 | 11717.0 | 9.4 | 0.94 | 4.58 | 10.37 | 4.62 | 5.00 |
| $3\times 10^{-5}$ | 0.20 | 1 | 27.4 | 231.2 | 7.8 | 1.19 | 2.09 | 6.06 | 3.53 | 4.33 |
| $3\times 10^{-5}$ | 0.16 | 1 | 71.8 | 521.6 | 7.3 | 1.36 | 1.77 | 3.23 | 3.89 | 4.04 |
| $3\times 10^{-5}$ | 0.14 | 1 | 175.5 | 1090.3 | 7.8 | 1.39 | 2.82 | 5.19 | 4.50 | 3.72 |
| $3\times 10^{-5}$ | 0.12 | 1 | 442.1 | 3622.4 | 8.3 | 1.18 | 3.44 | 11.71 | 4.13 | 4.53 |
| $3\times 10^{-5}$ | 0.11 | 1 | 1147.2 | 8621.2 | 6.9 | 1.23 | 3.43 | 7.01 | 6.18 | 3.78 |

**Linear heating ramps (`data/liquid_cooled_ramps.csv`, $N=4096$):** For $\gamma_c = 10^{-3}$ and $10^{-4}$ heated at $\gamma_h = 10^{-2}, 10^{-3}, 10^{-4}$, $T_{1/2}$ is $0.295\text{--}0.300$ ($\gamma_h=10^{-2}$), $0.189\text{--}0.190$ ($10^{-3}$), and $0.137\text{--}0.138$ ($10^{-4}$); $\ell_{\mathrm{liq}} = 3.48\text{--}4.67\sigma$ and $\xi_4^{\mathrm{OZ,s0}} = 1.37\text{--}2.80\sigma$ (one single-seed $q_0$ fluctuation gives $5.37\sigma$ at $\gamma_c=10^{-3},\gamma_h=10^{-4}$, while $\gamma_c=10^{-4},\gamma_h=10^{-4}$ gives $2.33\sigma$ and $\ell_{\mathrm{liq}}=4.24\sigma$). Faster heating drives $T_{1/2}$ to higher $T$ and yields *smaller* lengths in MD-accessible glasses.

### 4.3 Deep-Glass Stability Bridge & Planar Front Crossover ($N=4096, P=2.31$, Zero Swaps on Heating)

| $(T_f, T_h)$ | $n$ | $t_{1/2}$ | $t_{99}$ | $t_{99}/t_{1/2}$ | $S_B$ | $S_{\mathrm{cr}}$ | $n_{\mathrm{av}}$ | $S_4(q_0)$ | $\xi_4^{\mathrm{DP,sub}}$ | $\xi_e$ | $\ell_{\mathrm{tr}}$ ($\times$eq) | $L_p(0.05)$ | $v_2$ ($R^2$) | $\ell_c$ | $\ell_{\mathrm{tr}}/\ell_c$ | $\ell_{\mathrm{cr}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (0.100, 0.14) | 1 | 174.7 | 961.5 | 5.50 | 6.9 | 66.0 | 1.38 | 6.32 | 3.11 | — | 4.52 (1.12) | 12.00 | — | — | — | — |
| (0.085, 0.16) | 2 | 95.4 | 505.7 | 5.30 | 7.0 | 81.9 | 1.56 | 5.39 | 3.55 | 0.78 | 4.35 (1.12) | 12.51 | — | — | — | — |
| (0.085, 0.14) | 2 | 226.2 | 1155.7 | 5.11 | 8.3 | 79.3 | 1.40 | 9.25 | 4.33 | 1.12 | 4.69 (1.17) | 9.97 | — | — | — | — |
| (0.070, 0.20) | 2 | 35.9 | 197.4 | 5.49 | 6.7 | 72.9 | 1.41 | 3.98 | 2.64 | — | 4.02 (1.06) | 10.33 | — | — | — | — |
| (0.070, 0.16) | 2 | 135.1 | 572.6 | 4.24 | 8.0 | 92.8 | 1.81 | 9.30 | 4.42 | 1.27 | 4.77 (1.23) | 13.37 | — | — | — | — |
| **(0.070, 0.14)** | 2 | 570.9 | 1552.3 | **2.72** | **11.1** | **106.5** | **2.24** | 23.76 | **14.58** | **3.98** | **9.09 (2.26)** | 12.55 | 0.0493 (0.992) | 76.5 | 0.119 | 0.72 |
| (0.055, 0.20) | 2 | 39.8 | 214.1 | 5.37 | 7.3 | 79.1 | 1.63 | 3.51 | 2.24 | — | 4.06 (1.07) | 11.08 | — | — | — | — |
| **(0.055, 0.16)** | 2 | 329.7 | 809.8 | **2.46** | **11.3** | **131.2** | **2.54** | 38.38 | **20.01** | **4.26** | **6.81 (1.76)** | 13.03 | 0.0769 (0.996) | 62.3 | 0.109 | 0.47 |
| **(0.055, 0.14)** | 1 | 2111.1 | 3703.1 | **1.75** | **26.5** | **254.0** | **3.32** | 55.44 | capped† | **8.44** | **12.46 (3.10)** | 15.19 | — | — | — | — |
| (0.035, 0.25) | 2 | 19.5 | 112.8 | 5.80 | 8.4 | 80.8 | 1.65 | 1.50 | 2.29 | — | 3.96 (1.11) | 9.45 | — | — | — | — |
| (0.035, 0.20) | 3 | 51.5 | 230.6 | 4.48 | 7.8 | 85.2 | 1.74 | 6.69 | 3.60 | 1.06 | 4.60 (1.21) | 10.10 | — | — | — | — |
| **(0.035, 0.18)** | 2 | 167.9 | 461.3 | **2.75** | **10.0** | **112.8** | **2.28** | 27.46 | **17.95** | **2.85** | **7.14 (1.86)** | 10.60 | 0.1123 (0.997) | 51.8 | 0.138 | 0.46 |
| **(0.035, 0.17)** | 3 | 371.9 | 800.7 | **2.15** | **13.9** | **159.4** | **2.57** | 41.25 | capped† | **6.42** | **9.50 (2.46)** | 19.78 | 0.0566 (0.997) | 45.3 | 0.210 | 0.28 |
| **(0.035, 0.16)** | 3 | 1059.9 | 1715.9 | **1.62** | **23.9** | **278.0** | **2.76** | 61.88 | capped† | **9.40** | **12.54 (3.23)** | 16.82 | 0.0298 (0.994) | 51.0 | 0.246 | 0.18 |
| **(0.035, 0.155)** | 1 | 2064.2 | 2874.2 | **1.39** | **33.9** | **375.6** | **5.37** | 56.04 | capped† | **8.28** | **12.13 (3.10)** | 18.38 | 0.0180 (0.998) | 51.7 | 0.235 | 0.14 |

†At $N=4096$ ($L\approx 64\sigma$, $q_0=0.118$), $S_4(q)$ rises steeply to $q_0$, so the DP fit hits the upper bound `200`; resolved at $N=16384$ ($q_0=0.059$) in Table 4.4 (`xi4_DP = 9.62σ` at $T_h=0.17$, `14.66σ` at $T_h=0.16$). Front runs had `half_diff` (slope drift between fit halves) of `0.045, 0.252, 0.115, 0.017, 0.065, 0.174` respectively.

**Key observation (non-monotonicity vs temperature):** Notice that in this high-$T_h$ MD window ($T_h \ge 0.14 \gg T_f$), $S_B$ and $\xi_4^{\mathrm{heat}}$ **increase as $T_h$ decreases** (approaching $T_g$), opposite to the generalized-VFT behavior very close to $T_g$ (Sec. 5) where $S(T_h; T_f)$ initially *increases* with $T_h$ above $T_f$. Thus $S(T_h; T_f)$ must peak at an intermediate $T_h^*$ between $T_f$ and the high-$T$ fluid regime.

### 4.4 Convergence and Control Tables

| Check | Run | $t_{1/2}$ | $t_{99}$ | $n_{\mathrm{av}}$ | $q_0$ | $S_4(q_0)$ | $\xi_4^{\mathrm{DP,sub}}$ | $\xi_e$ | $\ell_{\mathrm{liq}}$ | $\ell_{\mathrm{gla}}$ | $L_p(0.05)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Size ($T_f=0.035, T_h=0.16$) | $N=1024$ | 639.4 | 1174.8 | 3.29 | 0.235 | 17.58 | capped | 5.32 | 8.38 | 8.22 | 11.78 |
| Size ($T_f=0.035, T_h=0.16$) | $N=4096$ s1 | 1061.0 | 1694.8 | 2.50 | 0.118 | 72.79 | capped | 11.26 | 13.91 | 13.51 | 16.62 |
| **Size ($T_f=0.035, T_h=0.16$)** | **$N=16384$** | **667.2** | **1304.9** | **3.20** | **0.059** | **93.87** | **14.66 ($R^2$=0.977)** | **8.27** | **9.98** | **9.96** | **12.90** |
| Size ($T_f=0.035, T_h=0.17$) | $N=4096$ s1 | 318.0 | 740.1 | 2.28 | 0.118 | 41.25 | capped | 10.00 | 9.53 | 9.11 | 17.91 |
| **Size ($T_f=0.035, T_h=0.17$)** | **$N=16384$** | **269.6** | **616.3** | **2.79** | **0.059** | **32.50** (pk 45.5@0.105) | **9.62 ($R^2$=0.961)** | **3.92** | **6.94** | **6.65** | **16.27** |
| Size ($\gamma_c=10^{-3}, T_h=0.14$) | $N=1024$ | 130.7 | 1149.8 | 1.06 | 0.231 | — | — | — | 3.76 | 3.98 | 8.70 |
| Size ($\gamma_c=10^{-3}, T_h=0.14$) | $N=4096$ s11 | 123.4 | 1011.8 | 1.13 | 0.116 | — | — | 0.79 | 3.99 | 4.56 | 9.78 |
| **Size ($\gamma_c=10^{-3}, T_h=0.14$)** | **$N=16384$** | **124.9** | **1000.9** | **1.19** | **0.058** | **6.23** | **2.11 ($R^2$=0.838)** | — | **3.91** | **4.44** | **9.31** |
| $dt$ ($T_f=0.035, T_h=0.16$) | 0.005 | 977.6 | 1643.6 | 3.58 | 0.118 | — | capped | 7.62 | 11.86 | 11.48 | 17.77 |
| $dt$ ($T_f=0.035, T_h=0.16$) | 0.010 | 1061.0 | 1694.8 | 2.50 | 0.118 | — | capped | 11.26 | 13.91 | 13.51 | 16.62 |
| $dt$ ($T_f=0.035, T_h=0.16$) | 0.020 | 1036.4 | 1646.4 | 4.25 | 0.118 | — | capped | 8.54 | 12.18 | 11.01 | 14.21 |
| $dt$ ($\gamma_c=10^{-4}, T_h=0.14$) | 0.005 | 120.2 | 951.5 | 1.25 | 0.116 | — | — | — | 3.88 | 4.15 | 15.87 |
| $dt$ ($\gamma_c=10^{-4}, T_h=0.14$) | 0.010 | 147.9 | 1101.0 | 1.21 | 0.116 | — | — | — | 4.04 | 4.47 | 9.96 |
| $dt$ ($\gamma_c=10^{-4}, T_h=0.14$) | 0.020 | 153.4 | 1072.0 | 1.26 | 0.116 | — | — | — | 4.06 | 4.57 | 8.71 |
| Ensemble ($\gamma_c=10^{-4}, T_h=0.14$) | NVT | 953.2 | $>3000$ | 0.90 | 0.116 | — | — | 0.82 | 4.54 | 4.73 | 6.43 |
| Ensemble ($T_f=0.035, T_h=0.16$) | NVT | $>6000$ | $>6000$ | — | — | — | — | — | — | — | ($x_l=0.0007$) |
| $C_B$ thresh ($0.035, 0.16$) | 0.3 / 0.5 / 0.7 | 1550 / 1061 / 1299 | 3099 / 1695 / 1859 | 5.23 / 2.50 / 0.40\* | — | — | — | 2.24 / 11.26 / 6.82 | 5.90 / 13.91 / 11.75 | 5.31 / 13.51 / 11.27 | 18.4 / 16.6 / 9.5 |

\*At $C_B^{\mathrm{th}}=0.7$, transient thermal bond-breaking peaks at $x_l=0.096$ at $t=3.59$ (falling through $0.069$ at $t=4.63$ and $0.043$ at $t=5.36$ to $0.012$ at $t=6.52$), contaminating the $[0.05, 0.95]$ Avrami fit window.

**Fit-range ($q_{\max}$) sensitivity of $\xi_4^{\mathrm{DP,sub}}$:**
- `N=16384 (0.035, 0.16)`: $q_{\max}=0.4: 12.61$, $0.7: 14.22$, $1.0: 14.66$, $1.5: 14.66$, $2.0: 14.66$.
- `N=16384 (0.035, 0.17)`: $q_{\max}=0.4: 8.86$, $0.7: 9.51$, $1.0: 9.55$, $1.5: 9.62$, $2.0: 9.62$.
- `N=16384 (1e-3, 0.14)`: $q_{\max}=0.4: 2.07$, $0.7: 1.93$, $1.0: 2.04$, $1.5: 2.11$, $2.0: 2.11$.
- Equilibrium `T=0.160`: $q_{\max}=0.6: 2.57$, $1.0: 2.03$, $1.5: 2.01$, $2.0: 2.03$.

**Coarse-graining grid ($a_c$) sensitivity (`data/grid_sensitivity.json`):** For `N=16384 (0.035, 0.16)` vs `(1e-3, 0.14)`, absolute $\ell_{\mathrm{tr}}$ depends strongly on $a_c$ ($a_c=1.10$: $5.33$ vs $2.96\sigma$, ratio $1.80\times$; $a_c=1.47$: $9.97$ vs $4.18\sigma$, $2.39\times$; $a_c=2.00$: $14.22$ vs $5.59\sigma$, $2.54\times$), because small $a_c$ fragments droplets and leaves empty cells ($x_l^{\mathrm{grid}}=0.46$). Hence the **grid-free** $\xi_4^{\mathrm{DP}} = 14.66\sigma$ ($7.3\times$ eq) and $S_4^{\mathrm{CR}}$ check ($8.11\sigma$ vs $8.44\sigma$ unsubtracted) are our primary length-scale metrics.

---

## 5. Exact Crofton–KJMA Theory and Laboratory Extrapolation (`kjma_theory.py`)

### 5.1 Exact $d$-Dimensional Pocket Spacing and Chord Length

For classical KJMA ($x_l(t) = 1 - \exp(-c_d I v^d t^{d+1})$, $c_d = g_d/(d+1)$, $g_2=\pi$, $g_3=4\pi/3$) with $x_l(t_{\mathrm{tr}}) = 1-\epsilon$ ($\Lambda = \ln(1/\epsilon) = \ln 100 \approx 4.6052$):
- Actual (non-ghost) pocket density: $n_{\mathrm{act}} = \int_0^\infty I[1-x_l(t)]\,dt = \frac{\Gamma((d+2)/(d+1))\Lambda^{d/(d+1)}}{c_d}(vt_{\mathrm{tr}})^{-d}$, so $L_p = n_{\mathrm{act}}^{-1/d} = \beta_d v t_{\mathrm{tr}} = \beta_d \ell S$ with **$\beta_2 = 0.6509$**, **$\beta_3 = 0.7163$**.
- Exact interface area/length density at $x_l = 1/2$: $s(t_{1/2}) = \frac{1}{v}\dot{x}_l(t_{1/2}) = \frac{(d+1)\ln 2}{2vt_{1/2}}$. By Crofton's theorem ($\langle\ell\rangle = k_d x_l / s$, $k_2=\pi$, $k_3=4$):
  $$\ell_{\mathrm{tr}}^{\mathrm{KJMA}} = \frac{k_d}{(d+1)\ln 2}\,v t_{1/2} = \frac{k_d}{(d+1)(\ln 2)^{d/(d+1)}\Lambda^{1/(d+1)}}\,v t_{\mathrm{tr}} \equiv \gamma_d v t_{\mathrm{tr}},$$
  giving **$\gamma_2 = 0.8036$**, **$\gamma_3 = 0.8986$**, and $\ell_{\mathrm{tr}}/L_p = 1.235$ ($d=2$), $1.255$ ($d=3$).
- **Independent 2D continuum-arrival-time MC verification** (`grid=512`, $n_{\mathrm{actual}}=2034$): $L_p = 0.02217$ vs theory $0.02236$ ($0.8\%$), $L_p(t_{1/2}) = 0.02420$ vs $0.02428$ ($0.3\%$), $\ell_{\mathrm{tr}} = 0.02805$ vs $0.02761$ ($1.5\%$), $x_l(t_{1/2})=0.4938$, $x_l(t_{\mathrm{tr}})=0.9904$.
- **Two-velocity correction ($v_1 < v_2$, Herrero *et al.* 2023):** Replacing $d+1 \to n_{\mathrm{eff}}$ and $v \to v(t_{1/2})$ gives $\ell_{\mathrm{tr}}/\ell_c = \frac{\pi}{n_{\mathrm{eff}}\ln 2}(\ln 2/\Lambda)^{1/n_{\mathrm{eff}}}[v(t_{1/2})/v_2]$. For $n_{\mathrm{eff}}=5.37$ and $v(t_{1/2})/v_2 \approx 0.42$, this predicts $\ell_{\mathrm{tr}}/\ell_c = 0.249$, matching our MD $(0.035, 0.155\text{--}0.170)$ measurement of **$0.210\text{--}0.246$**.
- **Ruiz-Ruiz *et al.* (2023) ultrastable TPD check:** $v=0.3\,\mathrm{nm/s}$, $t_{\mathrm{tr}}=1.62\times 10^4\,\mathrm{s} \approx 2\times 10^6\tau_\alpha$ ($\tau_\alpha \approx 8.1\,\mathrm{ms}$, implying $\ell = v\tau_\alpha \approx 2.4\text{--}3.2\,\mathrm{pm}$), $\nu=6\times 10^7\,\mathrm{m^{-2}s^{-1}}$. Their headline $(\nu \cdot 1\,\mathrm{s})^{-1/2} = 129.1\,\mu\mathrm{m}$ (p. 9; "hundred microns" in Conclusions) reflects an arbitrary $1\,\mathrm{s}$ window; as Ruiz-Ruiz *et al.* themselves note on p. 10, evaluating over $3000\,\mathrm{s}$ yields $\approx 2\,\mu\mathrm{m}$ (vs $\approx 1.2\,\mu\mathrm{m}$ front distance). Over a $3500\text{--}6000\,\mathrm{s}$ active window this gives $1.67\text{--}2.18\,\mu\mathrm{m}$ (full $15000\,\mathrm{s}$: $1.05\,\mu\mathrm{m}$), consistent with formal 2D KJMA $L_p = 3.16\,\mu\mathrm{m}$ and $\ell_{\mathrm{tr}} = 3.91\,\mu\mathrm{m}$ ($\ell_c = 4.86\,\mu\mathrm{m}$).

### 5.2 Conditional Prediction for Real Liquid-Cooled Glasses (`PMC5073287` Generalized-VFT)

From Eq. (2) of Rodríguez-Tinoco *et al.* (2016) [`PMC5073287`], $S(T_h; T_f) = \tau_g(T_h; T_f)/\tau_\alpha(T_h) = \exp\bigl[|A|T_0(T_h - T_f)/(T_h - T_0)\bigr]$ (exact algebraic identity; Table 1 reproduces $D = AT_0+B$ to $\le 0.06$). Setting $T_f = T_g$ and $\ell \in [3, 30]\,\mathrm{pm}$ (`beta` is the heating rate giving $\tau_g \beta = \Delta T_{\mathrm{eff}}$):

| Material (source) | $T_g, T_0$ (K) | $|A|$ ($\mathrm{K^{-1}}$) | $\Delta T(S=180)$ | $\beta(S=180)$ | $S$ at $+20\,\mathrm{K}$ | $S$ at $+40\,\mathrm{K}$ ($\beta$) | $L_p^{3\mathrm{D}}$ at $+40\,\mathrm{K}$ ($\ell=3\text{--}30\,\mathrm{pm}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Indomethacin** (`PMC5073287`, $m=89$) | 315, 230.54 | 0.106 | $+22.8\,\mathrm{K}$ | $27\,\mathrm{K/s}$ | 108 | $2.58\times 10^3$ ($1.1\times 10^3\,\mathrm{K/s}$) | **$5.5\text{--}55\,\mathrm{nm}$** |
| **Toluene** (`PMC5073287`) | 117, 105.19 | 0.108 | $+9.9\,\mathrm{K}$ | $78\,\mathrm{K/s}$ | $1.26\times 10^3$ | $6.44\times 10^3$ ($7.8\times 10^5\,\mathrm{K/s}$) | **$14\text{--}138\,\mathrm{nm}$** |
| **Au-BMG** (`PMC5073287`, $m=54$) | 395, 129.45 | 0.222 | $+58.6\,\mathrm{K}$ | $1.5\times 10^3\,\mathrm{K/s}$ | 7.5 | $43.0$ ($79\,\mathrm{K/s}$) | **$0.09\text{--}0.92\,\mathrm{nm}$** |
| **TPD** (fit to `2301.03506`, $T_0=240\,\mathrm{K}, m_{\mathrm{imp}}=99.8$) | 333, 240.0 | 0.122 | $+20.1\,\mathrm{K}$ ($353\,\mathrm{K}$) | — | — | — | ($S(359,333)\approx 595$, $\tau_g\approx 48\,\mathrm{ms}$) |

*(Caveat: A single-parameter TNM-VFT fit with fixed $x$ fails to reproduce Vila-Costa's 3 TPD points simultaneously; generalized-VFT fits $S(341,330)=24$–$36$ vs $60$, $S(347,330)=102$–$104$ vs $300$, $S(347,292)=3.2\text{--}3.4\times 10^6$ vs $2\times 10^6$, and must break down at very high $T_h$ where it unphysically plateaus to $e^{|A|T_0}$.)*

---

## 6. Weakest Steps and Limitations

1. **Extrapolation gap (2D MD $\to$ 3D lab liquid-cooled glasses):** Our MD directly probes $\gamma_c \ge 3\times 10^{-5}$ ($T_f \ge 0.10$), $\sim 7\text{--}9$ decades faster than lab cooling, using swap-MC equilibrium states at $T_f = 0.035\text{--}0.085$ as structural proxies for ultra-slow cooling.
2. **Generalized-VFT extrapolation & $\ell$ uncertainty:** PMC5073287 Eq. (2) is empirical near $T_g$ and lacks the high-$T$ turnover observed in MD (Sec. 4.3). Also $\ell = v\tau_\alpha$ varies from $2.4\text{--}3.2\,\mathrm{pm}$ (Ruiz-Ruiz TPD) to $0.14\text{--}0.72\sigma$ (our MD $\tau_{\mathrm{cr}}$) and $\sim 0.01\sigma$ (Hocky *et al.* 2014), introducing a $\sim 10\times$ prefactor uncertainty in nm predictions for IMC/Toluene/Au-BMG.
3. **Finite-size & single-seed noise in $S_4(q_0)$ and $N=1024/4096/16384$ $\langle\sigma\rangle$ scatter:** At $N=4096$ ($T_f=0.035, T_h=0.16$), $S_4(q)$ rises past $q_0=0.118$ so DP fits hit the bound `200`; only $N=16384$ resolves $\xi_4^{\mathrm{DP}} = 14.66\sigma$ ($T_h=0.16$) and the peak $q^*=0.105$ ($T_h=0.17$). Individual-run $t_{1/2}$ shifts ($1060$ vs $667$ between $N=4096$ and $16384$) reflect rare-nucleation stochasticity and tiny $\langle\sigma\rangle$ shifts ($1.0084$ vs $1.0073$, note $\rho\langle\sigma\rangle^2$ differs by $0.16\%$).
4. **Coarse-grained chord-length dependence on $a_c$:** $\ell_{\mathrm{tr}}$ doubles between $a_c=1.10$ and $2.00$ (though its ratio to eq stays $1.80\text{--}2.54\times$). Primary claims rely on the grid-free Debye–Porod $\xi_4^{\mathrm{DP}}$, $S_4^{\mathrm{CR}}$, and $g_4(r)$ $\xi_e$.
5. **Rejuvenation mechanism:** Per Chacko *et al.* (PRX 2024), apparent "nucleation and growth" of liquid pockets may reflect dynamical facilitation rather than classical interfacial tension; our KJMA analysis is a kinematic description, not proof of an equilibrium first-order transition.

---

## 7. Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
bash submission/PC-016136/reproduce.sh
```

Files in `submission/PC-016136/`: `glass_heat.cpp` (self-test, `eq`, `cool`, `heat`, `front`), `analyze.py`, `build_tables.py`, `kjma_theory.py`, `kjma_theory_out.json`, `reproduce.sh`, and `data/` (`eq_summary.csv`, `cooling_Tf.csv`, `liquid_cooled_heat.csv`, `liquid_cooled_ramps.csv`, `swap_bridge_heat.csv`, `convergence_checks.csv`, `s4_profiles.json`, `grid_sensitivity.json`, and 5 `*_snap_xl05.csv` raw particle snapshots for independent Python verification).
