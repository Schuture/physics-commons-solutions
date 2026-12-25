# PC-001853: Suppression of Unfacilitated Mobility Changes on Approaching the Glass Transition

## Verdict: `partial`

We measure both **creation** ($0 \to 1$) and **loss** ($1 \to 0$) rates of local mobility excitations—conditioned on the strict absence versus presence of prior nearby activity—across 11 equilibrium temperatures spanning $T \in [0.085, 0.300]$ ($T/T_{\rm MCT} \in [0.71, 2.49]$, with $T_{\rm MCT} = 0.1205 \pm 0.0019$ measured directly from our own $F_s^{\rm CR}$ data; $T/T_g \gtrsim 1.21$ relative to $T_g \approx 0.070$ in Scalliet et al., PRX 2022) in a 2D swap-equilibrated polydisperse soft-sphere liquid.

**Why `partial` rather than `result`:** Full structural relaxation reaches $\tau_{F_s^{\rm CR}} \approx 4 \times 10^3$ at $T = 0.135$ ($F_s^{\rm CR}(6000) = 0.477$ at $T = 0.125$). For $T \in [0.085, 0.115]$ ($0.71$–$0.95\,T_{\rm MCT}$), swap-MC fully equilibrates the starting configurations, but single-core MD ($\le 2\times 10^3$ LJ time units per seed) samples only early/partial relaxation rather than reaching operational $T_g = 0.070$ (where $\tau_\alpha/\tau_o \sim 10^{12}$). At $T = 0.085$, only 2 of 8 seeds produced facilitated births at $(a=0.20, \Delta t_w=10)$, giving large jackknife uncertainty ($\mathcal{R}_+ = 89.0 \pm 133.4$). Thus we definitively resolve the regime from $T > T_o$ across $T_{\rm MCT}$ down to $T = 0.095$ ($0.79\,T_{\rm MCT}$, $1.36\,T_g$), with suggestive data at $T = 0.085$, while the asymptotic limit $T \to T_g$ remains open.

---

## 1. Main Quantitative Findings

1. **Strong, robust suppression of unfacilitated *creation* rates relative to facilitated ones ($\mathcal{R}_+ \equiv k_+^{\rm fac}/k_+^{\rm unf}$ grows $\sim 29\times$ from $T=0.300$ to $0.095$):**
   For our primary Keys-style cage-relative persistent-displacement excitations ($a=0.20\,\bar\sigma$, $\Delta t_w=10$, $b=1$, $w_p=2$, $R_{\rm cut}=2.5$, $K_{\rm cut}=1$, $N=1000$):
   - $\mathcal{R}_+$ rises monotonically from $1.51 \pm 0.10$ ($T=0.300$) and $1.75 \pm 0.05$ ($T=0.200$) through $6.43 \pm 0.80$ ($T=0.125$) to $8.41 \pm 0.85$ ($0.115$), $15.62 \pm 3.93$ ($0.105$), and **$43.69 \pm 7.24$ ($0.095$)**—reproduced individually across 7 of 8 independent seeds at $T=0.095$ (per-seed $\mathcal{R}_+ \in [20.8, 67.4]$; one seed had $b_{\rm fac}=0$). At $T=0.085$, $\mathcal{R}_+ = 89.0 \pm 133.4$ ($b_{\rm unf}=283, b_{\rm fac}=47$, dominated by two active seeds).
   - Over $T \in [0.085, 0.150]$, Arrhenius fits for CR ($a=0.20, \Delta t_w=10$) give an effective barrier for unfacilitated creation **$3.22\times$ steeper** than for facilitated creation: $E_+^{\rm unf} = 0.991$ vs $E_+^{\rm fac} = 0.308$ ($\Delta E = 0.683$, though note $k_+^{\rm fac}$ flattens below $T_{\rm MCT}$ giving fit $\mathrm{RMSE}_{\ln} = 0.212$). Across windows and observables, $E_+^{\rm unf}/E_+^{\rm fac}$ spans $2.12\text{–}3.22\times$: $2.83\times$ on $[0.095, 0.150]$, $2.58\times$ on $[0.085, 0.200]$ ($0.976$ vs $0.378$), $2.12\times$ for IS ($[0.085, 0.150]$), $2.90\times$ for scaled $C_B$ ($[0.105, 0.150]$), and $2.84\times$ for CELL ($[0.085, 0.150]$). Facilitated rate $k_+^{\rm fac}$ nearly plateaus below $T_{\rm MCT}$ ($2.23\times 10^{-3} \to 1.59\times 10^{-3}$ across $T=0.115 \to 0.085$), while $k_+^{\rm unf}$ drops $15\times$ ($2.65\times 10^{-4} \to 1.79\times 10^{-5}$).
   - The surge in $\mathcal{R}_+$ holds across **all** tested mobility definitions: cage-relative displacements ($a=0.15$–$0.50$, $\Delta t_w=2$–$100$, including density-matched $c \approx 0.012$–$0.020$), FIRE inherent-structure rearrangements ($a_{\rm IS}=0.25, \Delta t_{\rm IS}=20$: $1.29 \to 29.0$ at $T=0.095$), artifact-free scaled bond-breaking ($C_B < 0.70$, $\Delta t_w=20$: $1.15 \to 17.98$ at $T=0.105$), and coarse-grained cell ("anti-kink") excitations ($\ell=2.0, K_h=2, K_c=1, \Delta t_w=10$: $1.44 \to 40.4$ at $T=0.095$).

2. **Stark creation–loss asymmetry: excitation *loss* stays $O(1)$ without diverging ($\mathcal{R}_- \equiv k_-^{\rm fac}/k_-^{\rm unf} \approx 0.66\text{–}1.38$ across all observables; $0.88\text{–}1.07$ in the core subset):**
   Unlike symmetric Fredrickson–Andersen / East kinetically constrained models (where both creation and annihilation require active neighbors, driving $\mathcal{R}_- \to \infty$ as $T \to 0$), $\mathcal{R}_-$ remains $O(1)$ everywhere without a diverging trend upon cooling: $0.95\text{–}1.00$ across $T \in [0.200, 0.095]$ for CR ($a=0.20, \Delta t_w=10$; $0.80 \pm 0.22$ at $T=0.300$, $0.89 \pm 0.02$ at $0.085$), $0.96\text{–}1.02$ for CR ($a=0.30, \Delta t_w=4$), and $0.97\text{–}1.07$ for scaled $C_B < 0.70$ ($\Delta t_w=20$). Across all definitions and temperatures in `data/main_rates.csv` ($d_{\rm unf}, d_{\rm fac} \ge 10$), the full range is $\sim 0.66\text{–}1.38$ (lowest: CR $a=0.15$ at $T=0.300$ and CELL $\ell=2, K_h=2$ at $T=0.250$; highest: IS $a_{\rm IS}=0.25, \Delta t_{\rm IS}=20$ reaching $1.376 \pm 0.024$ at $T=0.115$ and $1.12\text{–}1.15$ at $0.105, 0.125, 0.135$, and CR $a=0.30$ reaching $1.245$ at $T=0.085$). Thus local kinetic constraints strongly suppress *unfacilitated births* of mobility, while isolated *deaths* remain $O(1)$ relative to facilitated deaths (a particle leaving the mobile state re-cages at a broadly neighbor-insensitive rate).

3. **Resolution of the dilution paradox (why raw unfacilitated *fraction* $f_+^{\rm unf} \to 1$ while $k_+^{\rm unf}/k_+^{\rm fac} \to 0$):**
   At any fixed microscopic $(R_{\rm cut}, t_{\rm cut})$, the excitation concentration $c(T)$ drops faster than $\mathcal{R}_+(T)$ grows, so the fraction of inactive site-slices lacking an active neighbor $p_0(T) \to 1$ ($0.030 \to 0.998$ across $T=0.300 \to 0.085$ at $a=0.20, \Delta t_w=10$). Consequently, the raw fraction of unfacilitated births $f_+^{\rm unf} = b_{\rm unf}/(b_{\rm unf}+b_{\rm fac})$ **increases** toward $1$ ($0.020 \to 0.794$ at $T=0.095$), even though $f_+^{\rm unf}$ stays consistently suppressed below the uncorrelated Poisson baseline $p_0$ ($f_+^{\rm unf}/p_0 \approx 0.67$–$0.82$). Testing suppression via $f_+^{\rm unf}$ alone at fixed $(R_{\rm cut}, t_{\rm cut})$ confuses sparsity of defects with absence of facilitation.

4. **Long-range $r^{-2}$ elastic-stress facilitation and rigorous confounder controls:**
   - **Excess subsequent-birth pair correlation $G_{\rm birth}(r, \text{lag}=1)$** ($\Delta t_w=20, a=0.30$) exhibits an approximate $r^{-2}$ tail extending to $r \approx 11$–$13$ at $T=0.150, N=4000$ ($L=63.2$), where finite-box depletion visible at $N=400$ ($-0.09$ at $r=8.5$) and $N=1000$ ($-0.09$ at $r=14.8$) disappears ($0.00$ at $r=15.5$–$21.3$). At $T=0.115$ ($N=4000$), positive excess persists out to $r=11.3$ ($+0.24$), and $\mathcal{R}_+(R_{\rm cut})$ stays well above $1$ even at $R_{\rm cut}=15.0$ ($\mathcal{R}_+=2.9$ at $T=0.095$, $3.8$ at $T=0.085$, $N=1000$).
   - **Measured Eshelby quadrupole:** In FIRE-quenched inherent structures (IS), the projected shear-stress change correlation $C_\sigma(r) = \langle \Delta\tau_j \cdot \hat{\tau}_i \cos 4(\theta_{ij}-\phi_i)\rangle / \langle \cos^2 4(\theta_{ij}-\phi_i)\rangle$ obeys $r^2 C_\sigma(r) \approx 0.8$–$1.1$ flat across $r \in [3.0, 14.0]$ for $T \le 0.200$ (Fig. 3c).
   - **Persistent-vs-reversing recoil control (new control):** A naive tensorial alignment of subsequent births $j$ with prior rearranging sources $i$ could be contaminated by passive elastic rebound when $i$ jumps back in slice $m+1$. Splitting sources into *persistent* ($|\Delta r_i^{\rm IS}(m \to m+2)| > 0.25$) versus *reversing* ($|\Delta r_i^{\rm IS}(m \to m+2)| \le 0.25$) shows that reversing sources generate large passive recoil on *quiescent* spectators ($-0.170$ at $r=1.7$ to $-0.043$ at $r=13.5$, $T=0.115$), whereas persistent sources give small, zero-compatible quiescent recoil (at $r=1.68$: $-0.033 \pm 0.045$ at $T=0.115$, $-0.044 \pm 0.069$ at $T=0.105$; within $\pm 0.010$ for $r \ge 2.1$ at $T=0.115, 0.125$). Meanwhile, genuinely *new* causal births $j$ after persistent sources remain systematically negative at short/intermediate range ($-0.030$ to $-0.047$ at $r=1.7$–$4.3$, $T=0.125$; $-0.073 \pm 0.056$, $-0.043 \pm 0.014$, $-0.053 \pm 0.041$, $-0.048 \pm 0.047$ at $r=1.68, 2.12, 2.68, 3.37$, $T=0.115$; Fig. 3d, noting larger jackknife SEs at $T=0.115$ omitted from that curve).
   - **Direct stress-kick test on "unfacilitated" sites ($r > R_{\rm cut}=3.0$):** Raw prior stress change $|\Delta\tau_i^{\rm IS}(m)|$ yields a growing hop/quiescent ratio ($1.00 \to 2.16 \to 4.02$ across $T=0.200 \to 0.105$), *but* enforcing a strictly quiescent local neighborhood (`CLEAN`: $|\Delta r_i^{\rm IS}|<0.05$ and $\max_{r_{ij}<3}|\Delta r_j^{\rm IS}|<0.05$) eliminates most of this excess above $T_{\rm MCT}$ ($0.90$–$0.98$ across $T=0.115$–$0.150$), exposing sub-threshold local rearrangements ($0.05 \le \Delta r < 0.25$) as a major confounder in naive stress-change tests! After additionally mean-centering within active slices (removing between-seed heterogeneity, `KICKWS`), the excess prior stress kick crosses from slightly negative above $T_{\rm MCT}$ ($-0.0048 \pm 0.0015$ at $T=0.150$, $-0.0057 \pm 0.0022$ at $T=0.135$) to **modestly positive just below $T_{\rm MCT}$** ($+0.0067 \pm 0.0029$, $\sim 2.3\sigma$, at $T=0.115$; theoretical far-field Eshelby kick $+0.0042 \pm 0.0040$; Fig. 4b). Binned (uncentered) far-field theoretical Eshelby kick $|\Delta\tau^{\rm Esh,far}|$ rises across bins at $T=0.150$ ($2.4\times$) and $T=0.125$ ($2.9\times$ from $[0, 0.005)$ to $[0.40,\infty)$, or $5.2\times$ from $[0.01, 0.02)$ to $[0.40,\infty)$; **caveat:** the top bin rests on $5/260$ hops [$\sim 45\%$ Poisson SE] and `KICK_BIN` is *not* within-slice centered—explaining why $[0, 0.005)=0.66\% > [0.01, 0.02)=0.37\%$ at $T=0.125$ and why uncentered $\mathrm{ESH}_{\rm far}$ rises $2.4\times$ at $T=0.150$ while `CLEAN` falls $2.60\% \to 1.47\%$ and `KICKWS` gives $-0.0020 \pm 0.0016$; Fig. 4c). Static local pre-stress $|\tau_0|$ rises monotonically ($1.08 \to 1.44$; Fig. 4a).

---

## 2. Prior Literature and What Is Settled vs. New

All references below were opened directly in this session:
- **Berthier & Biroli, *Rev. Mod. Phys.* 83, 587 (2011) [arXiv:1011.2578]** (abstract opened): frames the theoretical landscape contrasting thermodynamic and kinetic-constraint/facilitation theories of the glass transition.
- **Keys, Hedges, Garrahan, Glotzer & Chandler, *Phys. Rev. X* 1, 021013 (2011) [arXiv:1107.3628]** (HTML opened): defines persistent-displacement excitations $h_i(t, t_a, a)$ in 3D binary LJ mixtures (above/near $T_{\rm MCT}$) and attributes apparent loss of facilitation in Candelier et al. to tracking "kinks" (state changes) rather than connected excitation lines. Does not measure $k_+^{\rm unf}, k_-^{\rm unf}$ below $T_{\rm MCT}$ or incorporate $r^{-d}$ elastoplasticity.
- **Chacko, Landes, Biroli, Dauchot, Liu & Reichman, *Phys. Rev. Lett.* 2021 [arXiv:2103.01852v2]** (HTML opened): simulates the 2D swap-equilibrated polydisperse soft-sphere model ($N=10^4$, $T_0 \approx 0.236$, $T_{\rm MCT} \approx 0.116$, $T=0.100$–$0.140$) using inherent-structure rearrangements ($\Delta r^2 > 5a^2$), demonstrating emergent quadrupolar long-ranged facilitation near/below $T_{\rm MCT}$. Does not report creation vs. loss rates $(k_+^{\rm unf}, k_-^{\rm unf})$ or sweep persistent-displacement thresholds and $(R_{\rm cut}, t_{\rm cut})$.
- **Scalliet, Guiselin & Berthier, *Phys. Rev. X* 12, 041028 (2022) [arXiv:2207.00491v3]** (HTML opened): defines the exact 2D/3D polydisperse soft-sphere model studied here ($T_o=0.2, T_{\rm mct}=0.12, T_g=0.07$ in 2D) and reaches $T_g$ via large multi-CPU MD, finding space-time "tubes" of repeated localized rearrangements (Sec. VI.2), increasing consecutive-slice accumulation $c(\Delta t)$ (Sec. VI.3), and sparse early-relaxing seeds. Does not separately measure unfacilitated excitation creation vs. loss rates as functions of $(a, \Delta t_w, R_{\rm cut}, t_{\rm cut})$ or condition spatially unfacilitated sites on far-field elastic stress kicks.
- **Berthier & Reichman, *Nat. Rev. Phys.* 5, 102 (2023) [arXiv:2208.02206]** (abstract opened): survey of modern computational glass-transition studies including swap MC.
- **Tahaei, Biroli, Ozawa, Popović & Wyart, *Phys. Rev. X* 13, 031034 (2023) [arXiv:2305.00219v2]** (HTML fetched): scaling theory of avalanches and dynamical heterogeneity in elastoplastic models rather than atomistic unfacilitated creation/loss rates.
- **Herrero & Berthier, *Phys. Rev. Lett.* 132, 258201 (2024) [arXiv:2310.16935v2]** (HTML opened): quantifies dynamic facilitation via subdiffusive interface spreading next to a swap-MC mobile wall in 2D/3D polydisperse soft spheres, without bulk equilibrium $(k_+^{\rm unf}, k_-^{\rm unf})$.
- **Chacko, arXiv:2412.02923v1 (2024)** (HTML opened): demonstrates causal mobility propagation via microstrings using the isoconfigurational ensemble, without $(k_+^{\rm unf}, k_-^{\rm unf})$ temperature scaling across $(a, \Delta t_w, R_{\rm cut}, t_{\rm cut})$.

**Our new contribution:** Direct, non-overlapping-slice measurement (zero-overlap for `IS`/`CBFIX`; see §3 for the CR/CELL lookahead caveat) of *both* creation and loss rates $(k_+^{\rm unf}, k_+^{\rm fac}, k_-^{\rm unf}, k_-^{\rm fac})$ across $T/T_{\rm MCT} \in [0.71, 2.49]$ under four distinct Mermin–Wagner-invariant observables (CR, IS, scaled $C_B$, coarse-grained cells), quantifying the stark creation–loss asymmetry ($\mathcal{R}_+ \gg 1$ surging with $E_+^{\rm unf}/E_+^{\rm fac} \approx 2.1\text{–}3.2$ vs. $\mathcal{R}_- \sim 0.66\text{–}1.38$), resolving the $f_+^{\rm unf}$ dilution paradox, exposing the sub-threshold local-motion confounder in prior-stress-kick tests, and isolating genuine persistent-source Eshelby relaxation from reversing-source passive recoil.

---

## 3. Model, Methods, and Equilibration Verification

### Model (matching Scalliet et al., PRX 2022)
We simulate $N$ equal-mass ($m=1$) soft repulsive spheres in 2D ($\rho = N/L^2 = 1$, periodic square box of side $L=\sqrt{N}$):
$$v(r_{ij}) = \epsilon\left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12} + c_0 + c_2\left(\frac{r_{ij}}{\sigma_{ij}}\right)^2 + c_4\left(\frac{r_{ij}}{\sigma_{ij}}\right)^4, \qquad \frac{r_{ij}}{\sigma_{ij}} < x_c = 1.25,$$
with $c_0 = -28/x_c^{12}$, $c_2 = 48/x_c^{14}$, $c_4 = -21/x_c^{16}$, $\epsilon = 1$, $k_B = 1$, non-additive mixing $\sigma_{ij} = \tfrac{1}{2}(\sigma_i+\sigma_j)(1-\eta|\sigma_i-\sigma_j|)$ ($\eta=0.2$), and diameters drawn by stratified inverse-CDF from $P(\sigma) \propto \sigma^{-3}$ on $[0.73, 1.62]$. Every realization is rescaled strictly so $\bar\sigma = 1.00000$ (matching Scalliet et al.'s convention of using the average diameter as unit length, while eliminating $O(\delta/\sqrt{N})$ packing-fraction variance across seeds and $N$; unrescaled $P(\sigma) \propto \sigma^{-3}$ on $[0.73, 1.62]$ has mean $1.0065$ and $\sigma_{\rm std}=0.2304$, rescaled to $\bar\sigma=1.0000, \sigma_{\rm std}=0.2289$).

### Simulation & Equilibration
Hybrid swap-MC + BAOAB Langevin MD (`eq_md=100`, `swap_mult=12`, `eq_cycles` from 30 at $T=0.300$ to 350 at $T=0.085$) prepares independent equilibrium states. After 1000 warm-up Langevin steps and zeroing center-of-mass velocity (removing ballistic COM drift), pure Velocity-Verlet NVE MD runs with $dt = 0.01$ (`dt_frame = 2.0`), saving optional FIRE-quenched inherent structures (`f_tol = 1e-6`, `max_steps = 1200`) and per-particle virial stresses every $\Delta t_{\rm IS} = 20$. Across all 61 Block 1 trajectories (`data/equilibration_audit.csv`): `swap_acc` $= 0.132$–$0.205$, $|pe_1 - pe_2| \le 1.05\times 10^{-3}$ ($\le 1.7\times 10^{-4}$ for $T \le 0.115$), and $\max |\Delta E/N| \le 1.69\times 10^{-4}$ ($3.1\times 10^{-5}$ at $T=0.085$). At $T=0.085$, an explicit equilibration check with `eq_cycles` $= 100, 300, 600$ (up to $9\times 10^6$ swap moves) yields statistically flat energies and cage-relative displacements (`mean_pe` $= 0.2531, 0.2549, 0.2508$ at `mean_T` $= 0.0834, 0.0860, 0.0833$; $\mathrm{MSD}_{\rm CR}(2000) = 0.0087, 0.0093, 0.0082$; note the `CB` values in `eqchk_0085` came from the pre-fix binary, where $C_B(0.01) = 0.9888, 0.9905, 0.9916$ and $C_B(2000) = 0.9858, 0.9883, 0.9904$, giving consistent ratios $C_B(2000)/C_B(0.01) = 0.9970, 0.9978, 0.9988$).

### Relaxation Times and $T_{\rm MCT}$ (`data/relaxation_times.csv`)
From cage-relative self-intermediate scattering functions $F_s^{\rm CR}(q=6.9, t)$ (4 seeds at $T \ge 0.150$, 3 seeds at $0.135, 0.125$; **note:** $\tau_{C_B=0.7}$, $\tau_{C_B=0.5}$, $C_B(t_{\max})$, and the orange squares in Fig. 3a come from the pre-fix `CB` binary with $C_B(0.01)=0.9826\text{–}0.9890$ in `tau_T*`, whereas $\tau_{F_s^{\rm CR}}$ and $T_{\rm MCT}$ are completely independent of `r_keep`):

| $T$ | $t_{\max}$ | $\tau_{F_s^{\rm CR}}$ | $\tau_{C_B=0.7}$ | $\tau_{C_B=0.5}$ | $F_s^{\rm CR}(t_{\max})$ |
|---:|---:|---:|---:|---:|---:|
| 0.300 | 200 | 5.8 | 33.0 | 84.0 | 0.000 |
| 0.250 | 300 | 12.3 | 61.6 | 162.7 | 0.014 |
| 0.200 | 500 | 41.5 | 162.0 | 389.4 | 0.007 |
| 0.170 | 800 | 165.9 | 504.0 | — | 0.062 |
| 0.150 | 2000 | 581.5 | 1595.9 | — | 0.123 |
| 0.135 | 4000 | 3974.2 | — | — | 0.366 |
| 0.125 | 6000 | — | — | — | 0.477 |

A power-law MCT fit $\tau_{F_s^{\rm CR}}(T) = A (T - T_{\rm MCT})^{-\gamma}$ on $T \le 0.25$ yields **$T_{\rm MCT} = 0.1205 \pm 0.0019$**, $\gamma = 2.64 \pm 0.14$ ($\mathrm{RMSE}_{\ln \tau} = 0.046$), matching Scalliet et al. ($T_{\rm mct} = 0.12$). VFT ($\mathrm{RMSE}_{\ln \tau} = 0.073$, $T_0 = 0.0733$) and parabolic ($\mathrm{RMSE}_{\ln \tau} = 0.103$) fits fit less well over this high/intermediate-$T$ window and are not extrapolated to $T_g$.

### Slice-Based Excitation Definitions & Causality Caveat
To suppress 2D Mermin–Wagner phonon divergence and avoid sliding-window stride-1 overlap, we divide each trajectory into non-overlapping slices $m$ of width $\Delta t_w = w\,\Delta t_{\rm frame}$:
1. **Primary (CR):** Cage-relative displacement $\Delta \mathbf{r}_i^{\rm CR}(t_s, t_e) = \Delta \bar{\mathbf{r}}_i - \langle \Delta \bar{\mathbf{r}}_j \rangle_{j \in \mathcal{N}_i(t_s)}$ using vibrational smoothing half-window $b$ frames and forward persistence $w_p$ frames: $h_i(m) = \prod_{s=0}^{w_p} \Theta(|\Delta \mathbf{r}_i^{\rm CR}(t_s, t_e + s\Delta t_{\rm frame})| - a)$. Primary settings: $b=1, w_p=2$ (sweeping $b \in \{0,1,2\}, w_p \in \{0,2\}$). **Lookahead overlap caveat:** because $b=1$ and $w_p=2$ ($\Delta t_{\rm frame}=2.0$), $h_j(m-1)$ uses position information up to $(b+w_p)\Delta t_{\rm frame}=6.0$ LJ units into slice $m$ ($60\%$ of slice $m$ for $\Delta t_w=10$, $150\%$ for $\Delta t_w=4$), conditioning on $j$ not reversing early in slice $m$. Strictly zero-overlap observables—`IS` ($\Delta t_{\rm IS}=20$, $1.29 \to 29.04$) and `CBFIX` ($\Delta t_w=20$, $1.15 \to 17.98$)—as well as the reduced-overlap sensitivity $b=1, w_p=0$ (which retains only a 1-frame = $2.0$ LJ smoothing overlap; matched seeds 1–2: at $a=0.20, \Delta t_w=10$, $\mathcal{R}_+$ rises from $1.75$ [$T=0.200$] to $2.97$ [$0.150$], $6.60$ [$0.115$], $14.37$ [$0.095$]; at $a=0.30, \Delta t_w=10$, from $1.73 \to 49.91$ at $T=0.095$) all independently confirm the surge.
2. **Bond-breaking (`CBFIX`):** Using **consistent scaled cutoffs** $r_{ij}(t_s)/\sigma_{ij} < 1.45$ and $r_{ij}(t_e)/\sigma_{ij} < 1.70$ (fixing an initial unscaled-$1.45$ vs scaled-$1.70\sigma_{ij}$ mismatch that gave $C_B(0.01)=0.9820\text{–}0.9931$ in Block 1/2 `cb_T*` and `tau_T*` logs; with consistent scaling, $C_B(0.01\text{–}0.05) = 1.000000$ identically).
3. **Inherent-structure (`IS`):** Cage-relative displacement between FIRE-quenched snapshots ($\Delta t_{\rm IS}=20$, $a_{\rm IS}=0.25$), plus local deviatoric virial stress tensor $\tau_{i,1} = \tfrac{1}{2}(\sigma_{xx}-\sigma_{yy})$, $\tau_{i,2} = \sigma_{xy}$.
4. **Coarse-grained cells (`CELL`):** Grid cells of side $\ell = 2.0$ marked excited if any particle inside is active during $[m - K_h + 1, m]$ ($K_h=2$), testing Keys et al.'s kink-vs-excitation objection directly.

For every slice transition $m-1 \to m$, particle $i$ is classified as *facilitated* ($A_i^{\rm nbr}=1$) if **any other** particle $j \neq i$ within $r_{ij}(t_{m-1}) < R_{\rm cut}$ was active in $[m - K_{\rm cut}, m - 1]$ (strictly causal, non-overlapping). Site-conditioned rates are:
$$k_+^{\rm unf} = \frac{b_{\rm unf}}{n_{0,\rm unf}\Delta t_w}, \quad k_+^{\rm fac} = \frac{b_{\rm fac}}{n_{0,\rm fac}\Delta t_w}, \quad k_-^{\rm unf} = \frac{d_{\rm unf}}{n_{1,\rm unf}\Delta t_w}, \quad k_-^{\rm fac} = \frac{d_{\rm fac}}{n_{1,\rm fac}\Delta t_w},$$
with $\mathcal{R}_+ = k_+^{\rm fac}/k_+^{\rm unf}$, $\mathcal{R}_- = k_-^{\rm fac}/k_-^{\rm unf}$, $f_+^{\rm unf} = b_{\rm unf}/(b_{\rm unf}+b_{\rm fac})$, and background fraction $p_0 = n_{0,\rm unf}/(n_{0,\rm unf}+n_{0,\rm fac})$. All standard errors are **leave-one-seed-out jackknife** over independent equilibrium trajectories.

---

## 4. Key Data Tables

### Table 1: Creation vs. Loss Rates Across Temperature (`CR`, $a=0.20, \Delta t_w=10, R_{\rm cut}=2.5, K_{\rm cut}=1, N=1000$)
Source: `data/main_rates.csv`.

| $T$ | $T/T_{\rm MCT}$ | seeds | $c$ | $b_{\rm unf}$ | $b_{\rm fac}$ | $k_+^{\rm unf}$ | $k_+^{\rm fac}$ | $\mathcal{R}_+$ (SE) | $f_+^{\rm unf}$ | $p_0$ | $\mathcal{R}_-$ (SE) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.300 | 2.49 | 3 | 0.5386 | 532 | 26138 | $3.41\times 10^{-2}$ | $5.13\times 10^{-2}$ | 1.51 (0.10) | 0.020 | 0.030 | 0.80 (0.22) |
| 0.250 | 2.07 | 3 | 0.3859 | 2680 | 34989 | $2.40\times 10^{-2}$ | $3.66\times 10^{-2}$ | 1.53 (0.07) | 0.071 | 0.105 | 0.88 (0.02) |
| 0.200 | 1.66 | 4 | 0.1931 | 10413 | 32473 | $1.15\times 10^{-2}$ | $2.01\times 10^{-2}$ | 1.75 (0.05) | 0.243 | 0.359 | 0.97 (0.01) |
| 0.170 | 1.41 | 4 | 0.0853 | 10935 | 15284 | $4.87\times 10^{-3}$ | $1.14\times 10^{-2}$ | 2.34 (0.11) | 0.417 | 0.626 | 0.97 (0.01) |
| 0.150 | 1.24 | 5 | 0.0396 | 10506 | 8560 | $2.33\times 10^{-3}$ | $7.45\times 10^{-3}$ | 3.21 (0.22) | 0.551 | 0.797 | 1.00 (0.02) |
| 0.135 | 1.12 | 5 | 0.0247 | 9697 | 6519 | $1.47\times 10^{-3}$ | $5.98\times 10^{-3}$ | 4.08 (0.61) | 0.598 | 0.859 | 0.96 (0.01) |
| 0.125 | 1.04 | 6 | 0.0114 | 6901 | 3384 | $7.03\times 10^{-4}$ | $4.52\times 10^{-3}$ | 6.43 (0.80) | 0.671 | 0.929 | 0.95 (0.01) |
| 0.115 | 0.95 | 7 | 0.0038 | 3548 | 916 | $2.65\times 10^{-4}$ | $2.23\times 10^{-3}$ | 8.41 (0.85) | 0.795 | 0.970 | 0.97 (0.02) |
| 0.105 | 0.87 | 8 | 0.0020 | 2199 | 564 | $1.41\times 10^{-4}$ | $2.21\times 10^{-3}$ | 15.62 (3.93) | 0.796 | 0.984 | 0.96 (0.03) |
| 0.095 | 0.79 | 8 | 0.0007 | 773 | 201 | $4.91\times 10^{-5}$ | $2.15\times 10^{-3}$ | 43.69 (7.24) | 0.794 | 0.994 | 1.00 (0.03) |
| 0.085 | 0.71 | 8 | 0.0002 | 283 | 47 | $1.79\times 10^{-5}$ | $1.59\times 10^{-3}$ | 89.02 (133.4) | 0.858 | 0.998 | 0.89 (0.02) |

*(Note: at $T=0.085$, only 2 of 8 seeds had $b_{\rm fac} \ge 1$ [per-seed $\mathcal{R}_+ = 16.7, 309.5$]; 6 seeds had $b_{\rm fac}=0$. At $T=0.095$, 7 of 8 seeds had $b_{\rm fac} \ge 6$ [per-seed $\mathcal{R}_+ = 20.8, 21.4, 27.5, 32.8, 38.5, 44.7, 67.4$].)*

### Table 2: Robustness Across Mobility Definitions ($\mathcal{R}_+$ / $\mathcal{R}_-$ at $R_{\rm cut}=2.5, K_{\rm cut}=1$)
Source: `data/main_rates.csv`.

| $T$ | CR $a=0.30, \Delta t_w=4$ | IS $a_{\rm IS}=0.25, \Delta t_{\rm IS}=20$ | Scaled $C_B<0.70, \Delta t_w=20$ | CELL $\ell=2, K_h=2, \Delta t_w=10$ |
|---:|---:|---:|---:|---:|
| 0.250 | 1.80 (0.07) / 0.97 | 1.25 (0.08) / 0.94 | 1.15 (0.04) / 0.99 | 1.42 (0.09) / 0.66 |
| 0.200 | 2.60 (0.12) / 0.99 | 1.49 (0.04) / 0.98 | 1.47 (0.08) / 0.97 | 1.67 (0.04) / 0.85 |
| 0.150 | 6.75 (0.88) / 0.98 | 3.35 (0.08) / 1.05 | 2.77 (0.50) / 0.99 | 3.07 (0.14) / 0.89 |
| 0.125 | 17.53 (4.13) / 1.00 | 6.71 (0.97) / 1.12 | 6.55 (15.1) / 1.02 | 5.66 (1.10) / 0.93 |
| 0.115 | 23.68 (8.06) / 1.02 | 9.42 (1.84) / 1.38 | 10.24 (4.27) / 1.01 | 9.88 (2.21) / 0.99 |
| 0.105 | 32.21 (22.9) / 0.96 | 24.96 (38.4) / 1.15 | 17.98 (1.88) / 1.07 | 13.28 (5.03) / 0.99 |
| 0.095 | 92.37 (130) / 0.98 | 29.04 (5.93) / 0.98 | — ($b_{\rm fac}=0$) | 40.40 (16.9) / 0.86 |

*Also verified:* **Density-matched** slices ($a=0.30, c \approx 0.012$–$0.020$) still increase monotonically: $\mathcal{R}_+ = 2.60$ ($T=0.200, \Delta t_w=4, c=0.0195$) $\to 3.67$ ($T=0.150, \Delta t_w=10, c=0.0153$) $\to 5.9$ ($T=0.125, \Delta t_w=40, c=0.012$). **Smoothing/persistence** ($a=0.30, \Delta t_w=10$, seeds 1–2): at $T=0.095$, $\mathcal{R}_+ = 49.9$ ($b=1, w_p=0$), $67.8$ ($b=1, w_p=2$), $26.0$ ($b=0, w_p=2$), $36.6$ ($b=2, w_p=2$). **Spatial/temporal cutoffs** (`data/rk_sweeps.csv`, $a=0.20, \Delta t_w=10, T=0.095$): $\mathcal{R}_+$ drops smoothly from $73.3$ ($R=1.5$) to $43.7$ ($2.5$), $15.1$ ($5.0$), $7.0$ ($8.0$), $4.0$ ($12.0$), $2.9$ ($15.0$); increasing $K_{\rm cut} = 1, 2, 4$ leaves $\mathcal{R}_+$ stable ($43.7, 44.5, 37.7$) while reducing $f_+^{\rm unf}$ ($0.794 \to 0.668 \to 0.566$).

### Table 3: Finite-Size ($N=400$–$4000$) and Timestep ($dt=0.01$ vs $0.005$) Convergence
Source: `data/convergence_fss_dt.csv` ($R_{\rm cut}=2.5, K_{\rm cut}=1, \Delta t_w=10$).

| Study | $T$ | $N$ | $dt$ | $a$ | seeds | $c$ | $\mathcal{R}_+$ (SE) | $f_+^{\rm unf}$ | $\mathcal{R}_-$ (SE) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FSS | 0.150 | 400 | 0.010 | 0.20 | 6 | 0.0399 | 3.01 (0.27) | 0.551 | 1.01 (0.02) |
| FSS | 0.150 | 1000 | 0.010 | 0.20 | 5 | 0.0396 | 3.21 (0.22) | 0.551 | 1.00 (0.02) |
| FSS | 0.150 | 2000 | 0.010 | 0.20 | 3 | 0.0461 | 2.93 (0.10) | 0.526 | 0.96 (0.02) |
| FSS | 0.150 | 4000 | 0.010 | 0.20 | 2 | 0.0467 | 2.98 (0.00) | 0.520 | 0.97 (0.04) |
| FSS | 0.150 | 400 | 0.010 | 0.30 | 6 | 0.0150 | 3.25 (0.30) | 0.732 | 1.00 (0.02) |
| FSS | 0.150 | 1000 | 0.010 | 0.30 | 5 | 0.0153 | 3.67 (0.26) | 0.712 | 1.02 (0.01) |
| FSS | 0.150 | 2000 | 0.010 | 0.30 | 3 | 0.0175 | 3.43 (0.31) | 0.692 | 1.01 (0.00) |
| FSS | 0.150 | 4000 | 0.010 | 0.30 | 2 | 0.0180 | 3.29 (0.09) | 0.698 | 1.01 (0.01) |
| FSS | 0.115 | 400 | 0.010 | 0.20 | 6 | 0.0032 | 8.07 (2.43) | 0.832 | 0.98 (0.03) |
| FSS | 0.115 | 1000 | 0.010 | 0.20 | 7 | 0.0038 | 8.41 (0.85) | 0.795 | 0.97 (0.02) |
| FSS | 0.115 | 2000 | 0.010 | 0.20 | 2 | 0.0052 | 10.01 (2.66) | 0.721 | 0.92 (0.03) |
| FSS | 0.115 | 4000 | 0.010 | 0.20 | 1 | 0.0071 | 5.29 (—) | 0.790 | 0.99 (—) |
| FSS | 0.115 | 400 | 0.010 | 0.30 | 6 | 0.0008 | 8.43 (6.17) | 0.940 | 1.07 (0.03) |
| FSS | 0.115 | 1000 | 0.010 | 0.30 | 7 | 0.0011 | 17.39 (3.40) | 0.858 | 1.09 (0.05) |
| FSS | 0.115 | 2000 | 0.010 | 0.30 | 2 | 0.0015 | 13.05 (3.95) | 0.858 | 1.05 (0.02) |
| FSS | 0.115 | 4000 | 0.010 | 0.30 | 1 | 0.0022 | 8.28 (—) | 0.873 | 1.05 (—) |
| DT | 0.150 | 1000 | 0.010 | 0.30 | 3 | 0.0128 | 3.27 (0.29) | 0.759 | 1.02 (0.02) |
| DT | 0.150 | 1000 | 0.005 | 0.30 | 3 | 0.0151 | 3.41 (0.20) | 0.721 | 1.02 (0.03) |

*(Notes: `2.98 (0.00)` at $T=0.150, N=4000, a=0.20$ rounds SE $= 0.0026$ from 2 seeds; $c$ drifts upward slightly with $N$ from $0.0396$ to $0.0467$ at $T=0.150$ and $0.0038$ to $0.0071$ at $T=0.115$ [1 seed], reflecting seed/$T_{\rm avg}$ variance.)*

### Table 4: Stress-Kick Controls on Spatially Unfacilitated Sites ($R_{\rm cut}=3.0, \Delta t_{\rm IS}=20, a_{\rm IS}=0.25$)
Source: `data/kick_controls.csv`.

| $T$ | Raw $|\Delta\tau|$ ratio (SE) | CLEAN $|\Delta\tau|$ ratio (SE) | Static $|\tau_0|$ ratio (SE) | $\mathrm{ESH}_{\rm far}$ ratio (SE) | Within-slice $\langle \Delta|\Delta\tau|\rangle_{\rm hop}$ (SE) |
|---:|---:|---:|---:|---:|---:|
| 0.200 | 1.002 (0.028) | 0.912 (0.021) | 1.151 (0.046) | 0.975 (0.034) | $-0.0261$ (0.0280) |
| 0.150 | 1.223 (0.022) | 0.895 (0.025) | 1.081 (0.012) | 1.157 (0.018) | $-0.0048$ (0.0015) |
| 0.135 | 1.453 (0.143) | 0.985 (0.060) | 1.091 (0.019) | 1.234 (0.107) | $-0.0057$ (0.0022) |
| 0.125 | 1.455 (0.143) | 0.920 (0.132) | 1.155 (0.015) | 1.240 (0.190) | $-0.0001$ (0.0123) |
| 0.115 | 2.161 (0.550) | 0.966 (0.221) | 1.133 (0.062) | 1.192 (0.390) | $+0.0067$ (0.0029) |
| 0.105 | 4.025 (3.644) | 2.477 (2.208) | 1.235 (0.131) | 2.530 (1.130) | $+0.0017$ (0.0097) |
| 0.095 | 9.361 (25.95) | 2.303 (0.787) | 1.374 (0.067) | 3.935 (2.397) | — (no active-slice clean hops) |

*(Note: at $T=0.085$, all 156 CLEAN hops occurred in silent prior slices [$|\Delta\tau|<0.005$] of one seed [2002] hosting an isolated recurring soft spot, illustrating extreme intermittency at $0.71\,T_{\rm MCT}$.)*

---

## 5. Figures and Weakest Step / Caveats

- [fig1_rates_and_asymmetry.png](figs/fig1_rates_and_asymmetry.png): Arrhenius rates ($E_+^{\rm unf}=0.99$ vs $E_+^{\rm fac}=0.31$), $\mathcal{R}_+$ across all observables (symmetric jackknife SE clipped at 85% for log rendering; exact SE in `data/main_rates.csv`), $\mathcal{R}_- \approx 1$, and $f_+^{\rm unf}$ vs $p_0$.
- [fig2_sweeps_and_convergence.png](figs/fig2_sweeps_and_convergence.png): $\Delta t_w$ / density-matched sweep, $R_{\rm cut}$ decay, $N=400$–$4000$ + $dt=0.005$ convergence, and $(b, w_p)$ sensitivity.
- [fig3_relaxation_and_elasticity.png](figs/fig3_relaxation_and_elasticity.png): $\tau_{F_s^{\rm CR}}$ MCT fit, $G_{\rm birth}(r)$ vs $r^{-2}$ (showing finite-box depletion disappearing at $N=4000$), flat $r^2 C_\sigma(r)$, and persistent-vs-reversing source Eshelby recoil control.
- [fig4_stress_kick_controls.png](figs/fig4_stress_kick_controls.png): Raw vs CLEAN vs static $|\tau_0|$ vs $\mathrm{ESH}_{\rm far}$, within-slice `KICKWS` crossover at $T_{\rm MCT}$, far-field Eshelby dose-response, and per-seed $\mathcal{R}_+$ distribution (noting 2 of 8 seeds have $b_{\rm fac}\ge 1$ at $T=0.085$).

**Weakest step / limitations:**
1. **Temperature reach ($T \ge 0.085 \approx 0.71\,T_{\rm MCT} \approx 1.21\,T_g$):** Full relaxation ($\tau_\alpha$) is only reached for $T \ge 0.135$; below $T_{\rm MCT}$, single-core MD samples short equilibrium windows ($\le 2000$ LJ units/seed), so we cannot rule out a crossover or saturation of $\mathcal{R}_+$ between $T=0.085$ and $T_g=0.070$ (nor test rare *spontaneous* seeds over $\tau_\alpha$ timescales as in Scalliet et al. 2022).
2. **Intermittency at $T=0.085$ and single-seed $N=4000$ at $T=0.115$:** At $T=0.085$, only 2 of 8 seeds show facilitated births, yielding huge jackknife SE ($\mathcal{R}_+=89 \pm 133$). At $T=0.115, N=4000$ only 1 seed was run ($\mathcal{R}_+=5.29$ vs $8.41 \pm 0.85$ at $N=1000$).
3. **2D only:** Results are for the 2D soft-sphere model (rescaled to $\bar\sigma=1.0000$, matching Scalliet et al.'s unit convention); 3D (where elastic kernels decay as $r^{-3}$) may differ quantitatively.
4. **Within-slice stress-kick amplitude and uncentered bins:** `KICKWS` gives a suggestive $+2.3\sigma$ excess at $T=0.115$ ($+0.0067 \pm 0.0029$) and negative excess above $T_{\rm MCT}$; confirming exact $r^{-2}$ causal triggering of truly distant unfacilitated births well below $T_{\rm MCT}$ requires larger multi-seed IS ensembles at $T \le 0.110$. The uncentered `KICK_BIN` top bin at $T=0.125$ rests on $5/260$ hops ($\sim 45\%$ Poisson SE).
5. **Pre-fix `CB` in Block 1/2 logs vs `CBFIX`:** During analysis we discovered an unscaled-$1.45$ vs scaled-$1.70\sigma_{ij}$ cutoff mismatch in the initial `CB` implementation (giving $C_B(0.01)=0.9820\text{–}0.9931$ in `cb_T*`, `tau_T*`, and `eqchk_0085`). Both `sim_2d_swap.cpp` and `analyze_excitations.cpp` were fixed to consistent scaled cutoffs ($C_B(0.01\text{–}0.09)=1.000000$ verified), and `control_cb_esh.cpp` generated the artifact-free `CBFIX` data (26 fresh seeds, `data/main_rates.csv`). All `CR`, `IS`, `CELL`, and `F_s^CR`/`T_MCT` results are unaffected by `r_keep`; only `tau_CB07`, `tau_CB05`, `CB_end` (Fig. 3a orange squares), and `eqchk_0085` `CB` values reflect the pre-fix binary.

---

## 6. Reproduction

All code is self-contained C++17 (`-Wall -Wextra`, zero warnings) + Python 3 (NumPy/SciPy/Matplotlib), single CPU core:

```bash
# Fast ~3-min smoke check (compiles all 3 C++17 engines with -Wall -Wextra, runs 3 T)
bash submission/PC-001853/run_all.sh --quick

# Full ~75-min single-core reproduction (Block 1 + Block 2 + Block 3 controls + CSVs + figs)
bash submission/PC-001853/run_all.sh
```

Files in `submission/PC-001853/`: `sim_2d_swap.cpp`, `analyze_excitations.cpp`, `control_cb_esh.cpp`, `summarize_results.py`, `export_data_and_figs.py`, `run_all.sh`, `data/*.csv`, `figs/fig{1..4}_*.png`.
