# PC-009763: Nucleation of the high-overlap glass under equilibrium random pinning

**Verdict:** `partial` (substantial negative/bounded evidence across two 3D glass-formers, multiple temperatures above and below the published critical endpoint, planar and spherical seeds, and explicit kinetic vs. thermodynamic controls — without resolving the asymptotic $t \to \infty$ or $N \to \infty$ limit beyond $t \le 3\times 10^5$ and $N \le 2000$).

## 1. Executive Summary & Exact Scope

We directly test the seeding protocol posed in PC-009763 across two distinct 3D glass-forming models using strictly single-threaded C++17 simulations:

1. **3D 50:50 binary harmonic spheres** (Kob & Berthier, PRL 110, 245702 (2013), `arXiv:1301.1795`) under **pure local particle dynamics** (weakly damped BAOAB Langevin MD, $\gamma = 0.05$, $\Delta t = 0.05$, cross-checked with $\Delta t = 0.02$ and Andersen thermostat), spanning $T = 5.5, 6.0, 8.0$ (units $10^{-4}\epsilon$), $c \in [0.10, 0.30]$, $N = 1000\text{–}2000$, uniform-template and i.i.d. random pinning, planar slabs ($R_s = 2.5$), spherical seeds ($R_s = 2.0, 3.5, 4.5$), unseeded spontaneous trajectories (`spont`), and type-swapped mismatched-seed controls (`mismatch=swap_types`).
2. **3D swap-equilibrable polydisperse soft spheres** (Ninarello, Berthier, Coslovich, PRX 7, 021039 (2017), `arXiv:1704.08864`, $\epsilon_{\rm NA}=0.1$, $T_{\rm MCT}=0.176$) under both **pure local Langevin MD** (`swap_run=0`, $t \le 2500$) and **swap-assisted dynamics** (`swap_run=500`, $t \le 800$, explicit mechanistic diagnostic only), spanning $T = 0.10, 0.14, 0.18$, $c \in [0.10, 0.40]$, $N = 1000\text{–}2000$, slabs and spherical seeds ($R_s = 1.5, 2.5, 3.5$).

**Main findings (scoped strictly to the simulated models, sizes, and timescales):**
- **No propagating nucleation-and-growth front converts the low-overlap state into the equilibrium high-overlap glass on accessible timescales.** Across every glass-side state point tested in binary harmonic spheres ($T=8.0, c=0.25, 0.30$; $T=6.0, c=0.22$; $T=5.5, c=0.20$ — including below the published critical endpoint $T_c \approx 6$–$7$ and with verified 3D percolating mobile void space and $+0.45$ to $+0.92\,k_BT$ per-particle energetic driving force), neither planar slabs nor large spherical seeds ($R_s = 2.0, 3.5, 4.5$ at $N=2000$) advance steadily into the low-overlap exterior over $t = 6\times 10^4\text{–}3\times 10^5$.
- **Sharp phase-boundary contrast (liquid melting vs. glass persistence vs. mismatch dissolution):** On the liquid side ($c < c_K(T)$), seeded slabs and spheres unmistakably melt (`T=8, c=0.10`: $q_{\rm core}$ $0.505\to 0.317$, $q_{\rm all}$ $0.553$ [$t=0$] / $0.284$ [early] $\to 0.213$ [late], $v_{\rm half} = (-8.28 \pm 4.03)\times 10^{-6}$; `T=8, c=0.10` sphere $R_s=3.5$: $q_{\rm all}$ $0.253$ [$t=0$] / $0.174$ [early] $\to 0.177$ [late]; `T=6, c=0.10`: $v_{\rm half} = (-2.68 \pm 0.52)\times 10^{-6}$, $5.2\sigma$ negative; `T=5.5, c=0.10`: $v_{\rm half} = (-0.87 \pm 0.42)\times 10^{-6}$; `T=8, c=0.18`: $q_{\rm all}$ $0.482\to 0.463$, slow melting). On the glass side, authentic $\mathcal{C}_0$ slabs persist ($q_{\rm core} \approx 0.80\text{–}0.92$), whereas mismatched seeds (`swap_types`) with the identical pin positions dissolve completely ($q_{\rm core} \approx 0.08\text{–}0.16$, $q_{\rm all} \approx 0.18\text{–}0.23$).
- **Small, localized interfacial creep vs. uniform bulk aging (above $T_c$):** In 3 independent realizations at $T=8.0, c=0.25$ ($N=1000$, $t=10^5$), collective overlap in the near-interface zone ($2.75 \le |z-z_c| \le 3.75$; $q_{\rm self}(80\text{–}100{\rm k}) = 0.029\text{–}0.065$ at $z=2.75$ and $0.000\text{–}0.018$ at $z\ge 3.25$) rises by $\Delta q_{\rm near} = +0.0622 \pm 0.0146$, compared with $\Delta q_{\rm far} = +0.0297 \pm 0.0109$ ($z=4.75, 5.25$) and $\Delta q_{\rm spont} = +0.0303 \pm 0.0093$ (unseeded bulk), giving a paired excess $\Delta q_{\rm near} - \Delta q_{\rm spont} = +0.0319 \pm 0.0093$ ($t=3.44, {\rm df}=2$, two-sided $p=0.075$; positive in 3/3 realizations) and $\Delta q_{\rm near} - \Delta q_{\rm far} = +0.0324 \pm 0.0151$ (including $z=5.75$ gives $\Delta q_{\rm far}=+0.0317\pm 0.0073$, $\text{near}-\text{far}=+0.0304\pm 0.0075$). However, the half-height front velocity is consistent with zero: 3-realization mean $v_{\rm half} = (+1.44 \pm 1.63)\times 10^{-6}\,\sigma_{00}/\tau$. Extending realization 1 to $t = 3\times 10^5$ ($\text{MSD}_{\rm ext} = 1.665$) shows the near-interface layer plateauing around $q \approx 0.42\text{–}0.54$ (far below $q_{\rm glass} \approx 0.80\text{–}0.86$) while $z \ge 4.75$ stays flat and $q_{\rm all}$ fluctuates in $0.539\text{–}0.584$ across $t=100\text{k–}300\text{k}$ (mean $0.559$; $250\text{k–}300\text{k}$ mean $0.562$; final snapshot $0.572$). An $N=2000$ slab repeats the same confined interfacial rise ($+0.052$ near vs. $+0.013$ far), and i.i.d. random pinning gives $\Delta q_{\rm near}=+0.031$ vs. $\Delta q_{\rm far}=0.000$.
- **Subdiffusive self-arrest below/near $T_c$:** At $T=6.0, c=0.22$ ($t=1.5\times 10^5$) and $T=5.5, c=0.20$ ($t=1.5\times 10^5$), the unseeded low-overlap state stalls subdiffusively ($\text{MSD}=0.604$ and $0.396$, potential energy stuck $+54\%$ to $+56\%$ above $e_{\rm eq}$), and slab front velocities stay within $10^{-6}\,\sigma_{00}/\tau$ of zero (`T=6.0`: $(-8.80 \pm 3.96)\times 10^{-7}$; `T=5.5`: $(+5.18 \pm 2.44)\times 10^{-7}$).
- **Mechanistic separation in swap-equilibrated NBC-2017 ($\epsilon_{\rm NA}=0.1$):** Pure local dynamics (`swap_run=0`) is kinetically arrested even at $T=0.18 > T_{\rm MCT}$ ($c=0.35$, $t=2500$: $\text{MSD}_{\rm ext}=0.114$, $e$ stuck at $0.868$ vs. $e_{\rm eq}=0.787$) and $T=0.14$ ($c=0.30$, $t=1000$: $\text{MSD}_{\rm ext}=0.043$). Switching on diameter-swap MC (`swap_run=500`) as a diagnostic immediately releases energy toward $e_{\rm eq}$ and raises diameter-matched collective overlap $q_{\rm match}$ across the high-$c$ line ($c=0.30$ at $T=0.14$, $c=0.35\text{–}0.40$ at $T=0.18$) while $q_{\rm self} \approx 0.04\text{–}0.14$. Crucially, this recovery occurs **globally across the exterior**—even at $|z-z_c| = 5.75\text{–}6.25$ in $N=2000$, matching unseeded `spont` (`0.324→0.462`)—and all three spherical seeds ($R_s=1.5, 2.5, 3.5$) persist/grow without a sharp critical radius $R^*$, consistent with barrierless/pin-guided homogeneous relaxation (or crossover/spinodal behavior above $c_K$) rather than sharp classical droplet nucleation.

## 2. Literature Triage (through 2026)

We checked all cited sources and searched arXiv and journals through 2026:
- **Cammarota, Ozawa, Tarjus (2022)**, *The Kauzmann Transition to an Ideal Glass Phase*, `arXiv:2209.11049` (opened LaTeX source): explicitly notes that while melting of pinned glasses via liquid nucleation has been observed, *"the formation of a glass by nucleation, also predicted by the mean-field theory, has not been observed due to the too large relaxation times involved (while remaining clear of the percolation threshold for the pinned system)."*
- **Hocky, Berthier, Reichman (2014)**, JCP 141, 224503, `arXiv:1409.6730` (opened LaTeX source): 2D KA BMLJ randomly pinned ultrastable glasses heated into the liquid; melting fronts only ($v_{\rm melt} \sim \tau_\alpha^{-1}$).
- **Jack & Berthier (2016)**, JCP 144, 244506, `arXiv:1603.05017` (opened): melting of stable glasses via nucleation-and-growth of low-overlap phase.
- **Kob & Berthier (2013)**, PRL 110, 245702, `arXiv:1301.1795` (opened LaTeX source & phase-diagram PDF): 3D 50:50 binary harmonic spheres ($\rho=0.6749715$, $T$ in $10^{-4}\epsilon$), giving $T_{\rm on}\approx 10$, $T_{\rm mct}\approx 5.2$, template pinning line $c_K(T) \approx 0.12\,(T=4.8),\, 0.13\,(5.0),\, 0.15\,(5.5),\, 0.165\,(6.0),\, 0.185\,(7.0),\, 0.215\,(8.0)$, with bimodal $P(q)$ reported at $T<6$ ($N=64, 128$) and single-peaked crossover for $T\ge 8$.
- **Ozawa, Kob, Ikeda, Miyazaki (2015)**, PNAS 112, 6914, `arXiv:1412.4911` (opened): 3D KA BMLJ pinning phase diagram, $(T_c, c_c)\approx (0.55, 0.16)$.
- **Ninarello, Berthier, Coslovich (2017)**, PRX 7, 021039, `arXiv:1704.08864` (opened): 3D polydisperse soft spheres ($n=12$, $\epsilon_{\rm NA}=0.1$ fully stable with $T_{\rm MCT}=0.176$; $\epsilon_{\rm NA}=0.2$, $T_{\rm MCT}=0.104$).
- **2022–2026 arXiv & journal searches** (`"random pinning" glass`, `"pinned" "overlap" glass`, `"ideal glass" nucleation`, `overlap interface glass`, `"2209.11049"`): latest random-pinning papers are `arXiv:2301.06225` (2D non-phononic DOS), `arXiv:2411.03874` (oscillatory-shear yielding), and Das, Kirkpatrick, Thirumalai, JCP 162, 054504 (2025, `10.1063/5.0241501`, collective dynamic length via multiparticle structure factor). None test seeded high-overlap droplet/front growth into a low-overlap liquid under fixed equilibrium pinning.

## 3. Models, Protocol, and Validation

### 3.1 Binary harmonic spheres (`sim_harmonic.cpp`)
- Potential: $V(r_{ij}) = \frac{\epsilon}{2}(1 - r_{ij}/\sigma_{ij})^2\Theta(\sigma_{ij}-r_{ij})$, $\sigma_{00}=1.0$, $\sigma_{01}=1.2$, $\sigma_{11}=1.4$, 50:50 mixture, $\rho=0.6749715$, $m=\epsilon=k_B=1$, temperatures reported as $T_{\rm rep}=10^4 T$. ($N=1000 \Rightarrow L=11.400$; $N=2000 \Rightarrow L=14.363$.)
- Integrator: symmetric Verlet neighbor list (skin $0.40$, half-shell cell rebuild), `xoshiro256**` PRNG, BAOAB Langevin MD ($\Delta t=0.05$, $\gamma=0.05$). Validated against:
  - NVE energy drift ($N=2000$, $T=8.0$, $50{,}000$ steps): $\Delta E/E = 4.22\times 10^{-5}$ at $\Delta t=0.05$ ($1.27\times 10^{-3}$ at $\Delta t=0.08$).
  - Bulk relaxation at $T=10.0, c=0, N=1000$ ($\gamma=0.2$): $\tau_\alpha \approx 350$ from $F_s(q=5.5, t)=e^{-1}$ (vs. Kob & Berthier NVE $\tau_\alpha\approx 500$).
- Pinning: both Kob-Berthier uniform-template pinning (`template`) and literal i.i.d. random pinning (`random`).
- **Low-overlap exterior preparation with barrier (crucial artifact fix):** An initial pilot using $T_{\rm hot}=0.20$ without a boundary wall allowed soft harmonic particles ($V(0)=0.5$) to pass through frozen seed particles, producing $+28$ intruders and $6\times$ inflated seed potential energy at $t=0$. We fixed this by lowering $T_{\rm hot}=0.02$ ($200\times 10^{-4}\epsilon$, well above $T_{\rm on}=10$ and $25\times$ below $V(0)$) and imposing a repulsive harmonic barrier ($k_w=20$) at $d=R_s$ during the high-$T$ mixing ($t_{\rm hot}=500$), exponential cool ($t_{\rm cool}=1000$), and exterior relaxation ($t_{\rm eq}=500$) while keeping pins and seed frozen. This reduced intruders to $0\text{–}4$ out of $1000\text{–}2000$ particles, gave clean $t=0$ seed energies matching $e_{\rm eq}$, and drove exterior $q_{\rm self}(0) \approx 0.000\text{–}0.005$.
- Overlaps measured: species-resolved collective particle overlap $q_{\rm coll}(i) = \max_{j\in\mathcal{U}, s_j=s_i}\Theta(a - |\mathbf{r}_i - \mathbf{r}_j^{(0)}|)$ ($a=0.30$), species-blind $q_{\rm blind}$, self-overlap $q_{\rm self}$, and normalized Kob-Berthier box overlap $q_{\rm KB}$ ($b=0.55$, normalized by reference occupied unpinned boxes so $q_{\rm KB}(0)=1$).
- Wrong-seed control (`mismatch=swap_types`): swaps A$\leftrightarrow$B species strictly inside the seed region (preserving positions and global composition), relaxes briefly in place, then prepares the identical exterior liquid.

### 3.2 Swap-equilibrable polydisperse soft spheres (`sim_nbc.cpp`)
- Potential: $v(r_{ij}) = (\sigma_{ij}/r_{ij})^{12} + c_0 + c_2(r_{ij}/\sigma_{ij})^2 + c_4(r_{ij}/\sigma_{ij})^4$ for $r_{ij} < 1.25\sigma_{ij}$, with $c_0=-28 x_c^{-12}$, $c_2=48 x_c^{-14}$, $c_4=-21 x_c^{-16}$ ($C^2$-smooth at $x_c=1.25$), non-additivity $\epsilon_{\rm NA}=0.1$, $P(\sigma)=A/\sigma^3$ ($\sigma_{\max}/\sigma_{\min}=2.219$, $\langle\sigma\rangle=1$), $\rho=1.0$, $T_{\rm MCT}=0.176$.
- Preparation: equilibrated with Langevin MD ($\Delta t=0.005$, $\gamma=1.0$) + Metropolis diameter-swap MC (`swap_eq=1`, $N/2$ attempts every 10 steps). Exterior randomized at $T_{\rm hot}=2.0$ with barrier $k_w=200$ at $R_s$ (`n_intruder` $= 0\text{–}5$, i.e. $\le 0.5\%$ of $N$ across all seeded NBC runs).
- Production: either pure local dynamics (`swap_run=0`) or swap-assisted mechanistic diagnostic (`swap_run=500` attempts every 10 steps). Collective overlap $q_{\rm match}$ requires $|\mathbf{r}_i - \mathbf{r}_j^{(0)}|\le 0.25$ and $|\sigma_i - \sigma_j^{(0)}|\le 0.15$.

## 4. Mobile-Void Percolation Check

Using a 3D periodic cubic grid (spacing $\approx 0.35$) around all pinned particle centers with exclusion radius $r_{\rm ex} = \frac{1}{2}(\sigma_p + \sigma_{\rm mob}) f_{\rm ex}$, we compute free volume fraction, largest connected cluster fraction (`lfrac`), and number of periodic wrapping axes (`wrap`, max 3). Full output is in [`data/percolation_table.csv`](data/percolation_table.csv):

| Configuration | $N$ | $c$ | `free` ($f=0.7,\sigma_{\min}$) | `lfrac` / `wrap` | `free` ($f=1.0,\sigma_{\min}$) | `lfrac` / `wrap` | `free` ($f=1.0,\sigma_{\rm lg/mean}$) | `lfrac` / `wrap` |
|---|---:|---:|---:|---|---:|---|---:|---|
| harm $T=8, c=0.10$ tmpl | 1000 | 0.10 | 0.866 | 1.0000 / 3 | 0.646 | 0.9997 / 3 | 0.479 | 0.9990 / 3 |
| harm $T=8, c=0.18$ tmpl | 1000 | 0.18 | 0.767 | 0.9999 / 3 | 0.452 | 0.9981 / 3 | 0.263 | 0.9951 / 3 |
| harm $T=8, c=0.25$ tmpl (r1–r3) | 1000 | 0.25 | 0.671–0.682 | 0.9996–0.9998 / 3 | 0.307–0.317 | 0.9898–0.9938 / 3 | 0.141–0.142 | 0.9205–0.9660 / 2–3 |
| harm $T=8, c=0.25$ rand | 1000 | 0.25 | 0.691 | 0.9997 / 3 | 0.344 | 0.9952 / 3 | 0.168 | 0.9631 / 3 |
| harm $T=8, c=0.25$ N2k | 2000 | 0.25 | 0.675 | 0.9998 / 3 | 0.301 | 0.9919 / 3 | 0.128 | 0.9527 / 3 |
| harm $T=8, c=0.30$ tmpl | 1000 | 0.30 | 0.616 | 0.9997 / 3 | 0.232 | 0.9833 / 3 | 0.087 | **0.4112 / 0** |
| harm $T=6.0, c=0.22$ tmpl | 1000 | 0.22 | 0.713 | 0.9999 / 3 | 0.370 | 0.9925 / 3 | 0.198 | 0.9793 / 2 |
| harm $T=5.5, c=0.20$ tmpl | 1000 | 0.20 | 0.739 | 0.9999 / 3 | 0.392 | 0.9970 / 3 | 0.199 | 0.9854 / 3 |
| NBC $T=0.14, c=0.20$ | 1000 | 0.20 | 0.798 | 0.9998 / 3 | 0.515 | 0.9992 / 3 | 0.355 | 0.9969 / 3 |
| NBC $T=0.14, c=0.30$ (N1k/N2k) | 1000/2000 | 0.30 | 0.688/0.702 | 0.9992 / 3 | 0.330/0.351 | 0.9935/0.9957 / 3 | 0.172/0.187 | 0.9571/0.9638 / 3 |
| NBC $T=0.18, c=0.35$ | 1000 | 0.35 | 0.643 | 0.9985 / 3 | 0.262 | 0.9862 / 3 | 0.115 | 0.7721 / 2 |
| NBC $T=0.18, c=0.40$ | 1000 | 0.40 | 0.612 | 0.9983 / 3 | 0.232 | 0.9772 / 3 | 0.094 | **0.3686 / 0** |

Every studied state point percolates in all 3 directions even at full hard-core exclusion for the smaller species ($f=1.0, \sigma_{\min}$). Note honestly that for the *largest* harmonic species ($\sigma_{\max}=1.4$) at $c=0.30$ and mean-sized NBC spheres ($\langle\sigma\rangle=1.0$) at $c=0.40$, strict hard-core void space disconnects (`wrap=0`); our primary glass-side states (`harm T=8 c=0.25`, `T=6 c=0.22`, `T=5.5 c=0.20`, `NBC T=0.14 c=0.30`) remain connected in 2–3 axes even at $f=1.0$ for large/mean particles.

## 5. Results: 3D Binary Harmonic Spheres (Pure Local Dynamics)

All 28 runs are tabulated in [`data/summary_harmonic_runs.csv`](data/summary_harmonic_runs.csv). Here `early` = first 20% of output times after $t=0$, `late` = final 20%; `near` = $R_s < d \le R_s+1.5$, `far` = $R_s+2.0 < d \le L/2$; $v_{\rm half}$ is the OLS slope of the half-height crossing $R_{\rm half}(t)$ at $q_{\rm mid}=\frac{1}{2}(q_{\rm core,early}+q_{\rm far,early})$.

### 5.1 Key summary table

| Run | $N$ | $T$ | $c$ | Geom/$R_s$ | $t_{\rm end}$ | $q_{\rm all}$ (e→l) | $q_{\rm core}$ (e→l) | $\Delta q_{\rm near}$ | $\Delta q_{\rm far}$ | $v_{\rm half}\times 10^6$ ($\sigma_{00}/\tau$) | $\text{MSD}_e$ | $e_{\rm late}/e_{\rm eq}$ ($10^3$) |
|---|---:|---:|---:|---|---:|---|---|---:|---:|---|---:|---|
| `T8_c10_slab` | 1000 | 8.0 | 0.10 | slab 2.5 | 100k | 0.284→0.213 | 0.505→0.317 | −0.028 | +0.034 | −8.28 ± 4.03 | 2.20 | 1.176 / 1.113 |
| `T8_c10_sph3.5` | 1000 | 8.0 | 0.10 | sph 3.5 | 80k | 0.174→0.177 | 0.583→0.437 | +0.039 | — | −22.5 ± 11.3 | 1.98 | 1.226 / 1.113 |
| `T8_c18_slab` | 1000 | 8.0 | 0.18 | slab 2.5 | 100k | 0.482→0.463 | 0.813→0.766 | −0.010 | +0.023 | −0.08 ± 0.79 | 1.87 | 1.265 / 1.142 |
| `T8_c25_slab_r1` | 1000 | 8.0 | 0.25 | slab 2.5 | 100k | 0.554→0.564 | 0.862→0.820 | +0.087 | +0.034 | +3.86 ± 1.22 | 0.72 | 1.471 / 1.179 |
| `T8_c25_slab_r2` | 1000 | 8.0 | 0.25 | slab 2.5 | 100k | 0.566→0.572 | 0.894→0.853 | +0.057 | +0.048 | +2.14 ± 1.14 | 0.78 | 1.462 / 1.152 |
| `T8_c25_slab_r3` | 1000 | 8.0 | 0.25 | slab 2.5 | 100k | 0.564→0.577 | 0.857→0.835 | +0.042 | +0.016 | −1.68 ± 0.63 | 1.27 | 1.377 / 1.153 |
| `T8_c25_slab_t300k` | 1000 | 8.0 | 0.25 | slab 2.5 | 300k | 0.537→0.562 | 0.785→0.800 | +0.074 | −0.021 | +1.56 ± 0.59 | 1.66 | 1.401 / 1.179 |
| `T8_c25_slab_rand` | 1000 | 8.0 | 0.25 | slab 2.5 | 100k | 0.549→0.555 | 0.891→0.899 | +0.031 | −0.000 | −0.23 ± 0.39 | 0.83 | 1.396 / 1.099 |
| `T8_c25_mis_r2` | 1000 | 8.0 | 0.25 | mis 2.5 | 50k | 0.226→0.229 | 0.135→0.164 | −0.091 | +0.040 | — | 0.69 | 1.609 / 1.152 |
| `T8_c25_spont` (r1–r3) | 1000 | 8.0 | 0.25 | bulk | 100k | 0.26–0.29→0.30–0.33 | — | — | +0.012–+0.047 | — | 0.80–0.99 | 1.52–1.57 / 1.15–1.18 |
| `T8_c30_slab` | 1000 | 8.0 | 0.30 | slab 2.5 | 100k | 0.581→0.587 | 0.915→0.873 | +0.007 | +0.057 | −0.74 ± 0.58 | 0.70 | 1.518 / 1.097 |
| `T8_c30_spont` | 1000 | 8.0 | 0.30 | bulk | 100k | 0.321→0.380 | — | — | +0.059 | — | 0.76 | 1.683 / 1.097 |
| `T8_c25_N2k_slab` | 2000 | 8.0 | 0.25 | slab 2.5 | 80k | 0.494→0.513 | 0.891→0.896 | +0.052 | +0.013 | −0.94 ± 0.83 | 0.87 | 1.441 / 1.089 |
| `T8_c25_N2k_sph2.0` | 2000 | 8.0 | 0.25 | sph 2.0 | 80k | 0.293→0.303 | 0.669→0.883* | +0.005 | −0.013 | noisy | 0.86 | 1.566 / 1.089 |
| `T8_c25_N2k_sph3.5` | 2000 | 8.0 | 0.25 | sph 3.5 | 80k | 0.294→0.303 | 0.638→0.612 | +0.001 | +0.005 | noisy | 0.71 | 1.565 / 1.089 |
| `T8_c25_N2k_sph4.5` | 2000 | 8.0 | 0.25 | sph 4.5 | 60k | 0.357→0.365 | 0.825→0.782 | +0.020 | −0.006 | flat | 0.69 | 1.563 / 1.089 |
| `T6_c10_slab` | 1000 | 6.0 | 0.10 | slab 2.5 | 100k | 0.406→0.349 | 0.751→0.611 | −0.005 | +0.027 | −2.68 ± 0.52 | 1.39 | 0.869 / 0.824 |
| `T6_c22_slab` | 1000 | 6.0 | 0.22 | slab 2.5 | 150k | 0.579→0.566 | 0.905→0.871 | −0.022 | +0.029 | −0.88 ± 0.40 | 0.75 | 1.019 / 0.801 |
| `T6_c22_spont` | 1000 | 6.0 | 0.22 | bulk | 150k | 0.207→0.219 | — | — | +0.012 | — | 0.60 | 1.230 / 0.801 |
| `T6_c22_mis` | 1000 | 6.0 | 0.22 | mis 2.5 | 100k | 0.170→0.176 | 0.105→0.115 | +0.002 | −0.010 | — | 0.59 | 1.301 / 0.801 |
| `T55_c10_slab` | 1000 | 5.5 | 0.10 | slab 2.5 | 100k | 0.390→0.345 | 0.698→0.595 | −0.016 | +0.008 | −0.87 ± 0.42 | 0.78 | 0.852 / 0.773 |
| `T55_c20_slab` | 1000 | 5.5 | 0.20 | slab 2.5 | 150k | 0.548→0.564 | 0.911→0.915 | +0.028 | −0.014 | +0.52 ± 0.24 | 0.74 | 0.981 / 0.722 |
| `T55_c20_spont` | 1000 | 5.5 | 0.20 | bulk | 150k | 0.227→0.227 | — | — | −0.000 | — | 0.40 | 1.124 / 0.722 |
| `T55_c20_mis` | 1000 | 5.5 | 0.20 | mis 2.5 | 100k | 0.158→0.179 | 0.076→0.117 | −0.004 | +0.023 | — | 0.49 | 1.162 / 0.722 |

\*`Rs=2.0` has only 19 mobile seed particles; its surface bins $r=1.75, 2.25, 2.75$ drop by $-0.047, -0.011, -0.091$ (`early→late`) and $-0.275, -0.238, -0.145$ (`t=0→late`).

### 5.2 Paired 3-realization analysis at $T=8.0, c=0.25$ (slab vs. spont)
Comparing $t=5\text{–}20$k vs. $80\text{–}100$k across the 3 independent `template` realizations ([`data/harmonic_T8_c25_mean_profile.csv`](data/harmonic_T8_c25_mean_profile.csv)):
- $\Delta q_{\rm near}$ ($z=2.75, 3.25, 3.75$): `[+0.0886, +0.0597, +0.0383]` → **$+0.0622 \pm 0.0146$**
- $\Delta q_{\rm far}$ ($z=4.75, 5.25$, excluding sparse corner bin $5.75$): `[+0.0274, +0.0497, +0.0121]` → **$+0.0297 \pm 0.0109$** (including $5.75$: `[+0.0458, +0.0281, +0.0213]` → **$+0.0317 \pm 0.0073$**)
- $\Delta q_{\rm spont}$ (unseeded bulk): `[+0.0387, +0.0405, +0.0117]` → **$+0.0303 \pm 0.0093$**
- Paired `near − far` ($z=4.75, 5.25$): **$+0.0324 \pm 0.0151$** (including $5.75$: **$+0.0304 \pm 0.0075$**; positive in 3/3 realizations)
- Paired `near − spont`: **$+0.0319 \pm 0.0093$** ($t=3.44, {\rm df}=2$, two-sided $p=0.075$; positive in 3/3 realizations)
- 3-realization mean $v_{\rm half} = (+1.44 \pm 1.63)\times 10^{-6}\,\sigma_{00}/\tau$.

Thus, right outside the slab there is a modest enhancement of collective overlap relative to both the far exterior and unseeded aging (with $q_{\rm self}(80\text{–}100{\rm k}) = 0.029\text{–}0.065$ at $z=2.75$ and $0.000\text{–}0.018$ at $z\ge 3.25$), yet in the $3\times 10^5$ run the interfacial layer saturates near $q\approx 0.42\text{–}0.54$ while $q_{\rm all}$ fluctuates in $0.539\text{–}0.584$ (mean $0.559$) across $t=10^5\text{–}3\times 10^5$. This resembles localized interfacial wetting/facilitation or sluggish subdiffusive aging rather than steady-velocity growth of the bulk $q\approx 0.85$ glass phase.

### 5.3 Driving force & arrested low-overlap state
Potential-energy excess $\Delta e/k_BT = (e_{\rm spont} - e_{\rm eq})/T$ remains large throughout every glass-side run:
- `T=8, c=0.25` (r1–r3): $+0.51\text{–}0.71\,k_BT$ early, $+0.45\text{–}0.51\,k_BT$ late.
- `T=8, c=0.30`: $+0.92\,k_BT$ early, $+0.74\,k_BT$ late.
- `T=6.0, c=0.22`: $+0.85\,k_BT$ early, $+0.72\,k_BT$ late.
- `T=5.5, c=0.20`: $+0.84\,k_BT$ early, $+0.73\,k_BT$ late.

Despite this energetic driving force, $\text{MSD}(t)$ in the unseeded low-overlap states bends sharply subdiffusive (`T=6.0, c=0.22`: $0.540$ at 60k $\to 0.604$ at 150k; `T=5.5, c=0.20`: $0.331$ at 60k $\to 0.396$ at 150k; `T=8.0, c=0.25` r1: $0.814$ at 50k $\to 0.935$ at 100k).

### 5.4 Convergence & thermostat checks (matched $t = 50$k, identical `c0_T8_c25.dat`)

| Variant | $\Delta t$ | $q_{\rm all}(0)$ | $q_{\rm all}(50{\rm k})$ | $q_{\rm KB}(50{\rm k})$ | $\text{MSD}_s$ | $\text{MSD}_e$ | $e_{\rm all}(50{\rm k})$ | $T_{\rm kin}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BAOAB (r1) | 0.05 | 0.6280 | 0.5627 | 0.4320 | 0.225 | 0.471 | $1.459\times 10^{-3}$ | 8.16 |
| BAOAB (t300k) | 0.05 | 0.6227 | 0.5453 | 0.4360 | 0.393 | 0.964 | $1.414\times 10^{-3}$ | 8.04 |
| BAOAB (`dt02`) | 0.02 | 0.6160 | 0.5333 | 0.4400 | 0.317 | 0.679 | $1.494\times 10^{-3}$ | 7.85 |
| Andersen | 0.05 | 0.6280 | 0.5547 | 0.4213 | 0.330 | 0.878 | $1.414\times 10^{-3}$ | 8.13 |

All variants agree within realization-level thermal noise (`q_all` $0.533\text{–}0.563$, `q_KB` $0.421\text{–}0.440$, `pe` $1.41\text{–}1.49\times 10^{-3}$). System size $N=1000 \to 2000$ leaves `T=8, c=0.25` behavior unchanged (`q_core` $0.89$, localized creep $+0.052$ near vs. $+0.013$ far, $v_{\rm half} = (-0.94 \pm 0.83)\times 10^{-6}$). Note `dt=0.05` NVE energy drift is $4.22\times 10^{-5}$ over $50{,}000$ steps.

## 6. Results: 3D Swap-Equilibrated NBC-2017 ($\epsilon_{\rm NA}=0.1, T_{\rm MCT}=0.176$)

Full table in [`data/summary_nbc_runs.csv`](data/summary_nbc_runs.csv) and [`figures/fig3_nbc_swap_vs_local.png`](figures/fig3_nbc_swap_vs_local.png).

1. **Mapping the high-$c$ recovery line with swap+local (`swap_run=500`, $t=250\text{–}300$, unseeded):**
   - $T=0.18$: $q_{\rm match}$ stays low at $c=0.25$ ($0.249\to 0.317$), rises strongly at $c=0.30$ ($0.297\to 0.423$), $c=0.35$ ($0.423\to 0.583$, $q_{\rm blind}\to 0.677$), $c=0.40$ ($0.485\to 0.663$, $q_{\rm blind}\to 0.743$).
   - $T=0.14$ ($0.80\,T_{\rm MCT}$): low at $c=0.15\text{–}0.25$ ($q_{\rm match}^{\rm end}=0.140\text{–}0.247$), jumps at $c=0.30$ ($0.390\to 0.500$, $q_{\rm blind}\to 0.600$, $q_{\rm self}=0.066$ at $t=400$).
   - $T=0.10$ ($0.57\,T_{\rm MCT}$): $c=0.10\text{–}0.20$ stay low ($0.101\text{–}0.245$); $c=0.25, 0.30$ rise to $0.396, 0.430$ ($q_{\rm blind}\to 0.493, 0.510$).
2. **Pure local dynamics (`swap_run=0`) vs. swap diagnostic (`swap_run=500`):**
   - `T=0.14, c=0.30` slab (`swap_run=0`, $t=1000$): severely arrested ($\text{MSD}_e=0.043$, $e$: $0.797\to 0.782$ vs. $e_{\rm eq}=0.718$, $\Delta q_{\rm far}=-0.019$).
   - `T=0.18, c=0.35` slab (`swap_run=0`, $t=2500$): arrested ($\text{MSD}_e=0.114$, $e$: $0.863\to 0.868$ vs. $e_{\rm eq}=0.787$, $q_{\rm match}$: $0.735\to 0.698$, $\Delta q_{\rm far}=-0.031$).
   - Same `c0` with `swap_run=500` ($t=400$): $e$ drops rapidly toward $e_{\rm eq}$ ($0.870\to 0.806$), $\text{MSD}_e=0.241$, and $\Delta q_{\rm far}=+0.260$ — **homogeneous recovery throughout the entire exterior**, not a localized front.
3. **Large-box ($N=2000, L=12.60$) & spherical-seed tests (`T=0.14, c=0.30, swap_run=500`):**
   - Liquid-side control `T=0.14, c=0.20` slab melts ($q_{\rm match}$: $0.656\to 0.476$; core drops $-0.30$ to $-0.44$ while far exterior relaxes upward from $0.15$ toward the fluid baseline $0.21\text{–}0.29$).
   - At `c=0.30`, `N=2000` slab ($t=800$) shows $\Delta q_{\rm match}=+0.10\text{–}+0.17$ all the way out to $|z-z_c|=5.75\text{–}6.25$ ($\Delta q_{\rm far}=+0.139$), mirroring unseeded `N=2000` `spont` ($0.324\to 0.462$, $q_{\rm blind}$: $0.425\to 0.551$, $q_{\rm self}=0.046$).
   - All three spherical seeds ($R_s=1.5, 2.5, 3.5$, $t=600$) rise in global $q_{\rm match}$ ($0.380\to 0.516$, $0.397\to 0.570$, $0.551\to 0.581$) with positive $\Delta q_{\rm far}=+0.154, +0.240, +0.076$ — no sharp critical droplet radius $R^*$ is observed in this high-$c$ swap-assisted regime (consistent with continuous/spinodal pin-guided recovery rather than classical nucleation).

## 7. Honest Limitations & What Remains Open

1. **Timescale horizon:** Even at $t = 3\times 10^5$ in harmonic spheres ($\text{MSD}_e \approx 1.67$), a true activated nucleation or ultra-slow front with velocity $|v| \ll 10^{-6}\,\sigma_{00}/\tau$ (or nucleation time $\tau_{\rm nuc} \gg 10^6$) cannot be ruled out — in fact, `T=6.0, c=0.22` and `T=5.5, c=0.20` are severely arrested in the low-overlap state, so the accessible MD window covers only $\sim 0.4\text{–}0.75\,\sigma_{00}^2$ of MSD.
2. **Equilibration of $\mathcal{C}_0$ below $T_c$:** At $T=8.0$, $t_{\rm eq0}=8\text{k–}10\text{k} \approx 4\text{–}5\,\tau_\alpha(c=0)$ is well equilibrated; at $T=6.0$ ($t_{\rm eq0}=25$k) and $T=5.5$ ($t_{\rm eq0}=50$k), bulk $\tau_\alpha(c=0)$ in Kob & Berthier (2013) is $\sim 5\times 10^4$ and $\sim 3\times 10^5$, so those two reference configurations are slightly aged rather than strictly equilibrated (though still deeply supercooled and confirmed persistent vs. dissolved mismatched seeds).
3. **Finite-size & realization count:** Only `T=8, c=0.25` has 3 independent template realizations (plus random pinning and $N=2000$); other $(T, c)$ points use 1 realization each. Larger boxes ($N \ge 8000$) and ensembles ($\ge 10$ pin realizations) would tighten bounds below $10^{-6}\,\sigma_{00}/\tau$.
4. **NBC-2017 high-$c$ spinodal/crossover ambiguity:** Because we did not measure equilibrium $P(q)$ for NBC-2017, our high-$c$ states ($c=0.30$ at $T=0.14$, $c=0.35\text{–}0.40$ at $T=0.18$) may sit above the low-overlap spinodal or above $T_c$, explaining why swap-assisted recovery occurs globally rather than via rare localized droplets.
5. **Minor caveat on `sph_N2k_T8_c25_Rs2.0` / `Rs=3.5` / `Rs=4.5` radius tracking:** Because spherical bins inside small radii contain few mobile particles (19 for `Rs=2.0`), half-height crossing fits $v_{\rm half}$ are noisy for spheres, so we report radial-shell $\Delta q_{\rm near}$, $\Delta q_{\rm far}$, and global $q_{\rm all}$ directly alongside `summary_harmonic_runs.csv`.

## 8. Figures & Reproduction

- Figures: [`figures/fig1_harmonic_melting_vs_arrest.png`](figures/fig1_harmonic_melting_vs_arrest.png), [`figures/fig2_t8_c25_interfacial_vs_spont.png`](figures/fig2_t8_c25_interfacial_vs_spont.png), [`figures/fig3_nbc_swap_vs_local.png`](figures/fig3_nbc_swap_vs_local.png).
- Code & data: [`sim_harmonic.cpp`](sim_harmonic.cpp), [`sim_nbc.cpp`](sim_nbc.cpp), [`analyze_seed.py`](analyze_seed.py), [`make_summary.py`](make_summary.py), [`reproduce.sh`](reproduce.sh), [`data/`](data/).
- Exact reproduction command: `bash submission/PC-009763/reproduce.sh` (single-threaded per process; takes ~2.5 core-hours sequentially for all 54 runs).
