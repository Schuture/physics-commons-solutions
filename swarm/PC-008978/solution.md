# PC-008978 — Coupled Local and Global Dynamo Model for Quiet-Sun Network Magnetism

**Recommended verdict:** `partial` (predictive kinetic PDE + exact linear stability & scavenging theorem + 2D supergranular advection–diffusion particle model + fixed synthetic HMI/MDI dual-threshold clumping pipeline; no raw full-disk SDO/HMI or SOHO/MDI FITS calibration and phenomenological quenching $q$ rather than 3D stratified MHD magnetoconvection).

---

## 1. Executive Summary & Core Findings

We construct and test a predictive, exact signed-flux-conserving physical model coupling a constant local convective small-scale dynamo (SSD) bipole source (with optional dynamical quenching $1 - q\,a/(a+b_{\rm sat})$), global solar-cycle active-region (AR) emergence and dispersal driven by real **SILSO monthly sunspot numbers V2.0 (Cycles 23–25, 1996.04–2026.87, 371 months)**, supergranular transport, same-polarity merging, opposite-polarity partial cancellation, and binary fragmentation. All simulations are run across two complementary layers — a full-Sun coupled bipolar Smoluchowski kinetic PDE (`01_smoluchowski_model.py`, `04_analytical_and_powerlaw_check.py`) and a periodic $200''\times 200''$ 2D supergranular advection–diffusion–interaction particle model (`02_supergranule_2d_synth.py`, `05_resolution_shift_test.py`) passed through a fixed synthetic observation and dual-threshold clumping pipeline matching Noble, Parnell & Neukirch (2026, [arXiv:2607.15859](https://arxiv.org/html/2607.15859)).

1. **Opposite cycle phases emerge spontaneously without dynamical SSD quenching ($q = 0$).**
   - In the 371-month SILSO-driven Smoluchowski PDE at $q = 0$ ($F_{\rm SSD}=4.0\times 10^{22}$ Mx/day, $F_{\rm AR}=3.5\times 10^{22}$ Mx/day at $a=1$, $F_{\rm AR}/F_{\rm SSD}=0.875$), weak elements vary strictly in antiphase ($\min r = -1.00$), strong elements vary strictly in phase ($\max r = +1.00$), and the crossover flux is **$\Phi_c = 9.92\times 10^{18}$ Mx** — within 10% of the SDO/HMI value $\Phi_c \approx 1.1\times 10^{19}$ Mx reported by Jin et al. (2026, [doi:10.3847/1538-4365/ae3bda](https://doi.org/10.3847/1538-4365/ae3bda)).
   - Pure surface reprocessing at $q = 0$ produces an antiphase unsigned-flux reduction of **$-16.3\%$** (`-16.25%`; 77% of solar-min quiet-Sun flux) and an in-phase rise of **$+655.1\%$** (total quiet-Sun flux $[0.80, 1.92]\times 10^{23}$ Mx, ratio $2.41\times$; Jin et al. 2011 Cycle 23 range $[0.94, 1.44]\times 10^{23}$ Mx, ratio $1.53\times$).
2. **Exact linear Jacobian theorem reveals a *three-way* mechanism (merging + cancellation + quenching).**
   - Linearizing around the linearly stable solar-min steady state ($\max \operatorname{Re}\lambda(J) = -0.2556\text{ day}^{-1}$, Newton residual $8.01\times 10^{-16}$) yields $dn/da = (-J)^{-1}[S_{\rm AR} - (q/b_{\rm sat}) S_{\rm SSD}]$. Even at **$q = 0$**, $(-J)^{-1}S_{\rm AR}$ turns negative below **$\Phi_c^{\rm lin} = 7.62\times 10^{18}$ Mx** (minimum normalized slope $-0.757$ at $3.92\times 10^{18}$ Mx).
   - Ablating opposite-polarity cancellation ($K_c/K = 0$, merging + fragmentation only) **still produces a weak antiphase dip** ($\min\,\delta n/(n_0\delta a) = -0.512$ at $8.06\times 10^{18}$ Mx; nonlinear cycle drop **$-8.4\%$**), proving that **same-polarity merge sweep-up** contributes equally to direct scavenging at $K_c/K = 1$ (at $3\times 10^{18}$ Mx: $\delta\Gamma_{\rm cancel} = -247.5$, $\delta\Gamma_{\rm merge} = -247.5$ vs fragmentation supply $+38.8$ and cancellation residual feed $+5.5\text{ day}^{-1}$). However, without cancellation, total flux explodes $25\times$ to an unphysical $20.03\times 10^{23}$ Mx and $\Phi_c$ shifts $19\times$ too high to $1.90\times 10^{20}$ Mx. Turning on cancellation ($K_c/K = 1$) sets the realistic $0.80\times 10^{23}$ Mx scale, brings $\Phi_c$ down to $9.92\times 10^{18}$ Mx, and doubles the $q=0$ antiphase drop to $-16.2\%$ (3-mo cadence).
3. **Joint constraint breaks the $(q, F_{\rm AR}/F_{\rm SSD})$ attribution degeneracy.**
   - Across the 25-point $(q, F_{\rm AR}/F_{\rm SSD})$ grid, matching the observed $\approx -30\%$ solar-max antiphase drop forms a degenerate ridge from $(F_{\rm AR}/F_{\rm SSD}=0.4, q=0.771)$ to $(2.5, 0.201)$. Adding Jin et al. (2011)'s Cycle 23 total-flux ratio $F_{\max}/F_{\min}\approx 1.53\times$ selects the low-$F_{\rm AR}$ branch: at $F_{\rm AR}/F_{\rm SSD}=0.4$ ($F_{\max}/F_{\min}=1.65\times$), **surface reprocessing supplies $\sim 36\%$ ($-10.7\%$) and dynamical quenching $q\approx 0.77$ supplies $\sim 64\%$**; in the $F_{\rm AR}/F_{\rm SSD}=0.875$ baseline ($2.41\times$), reprocessing supplies **$\sim 54\%$ ($-16.3\%$)** and quenching **$q\approx 0.57$ supplies $\sim 46\%$**; only if $F_{\max}/F_{\min}\gtrsim 3.5\times$ can surface reprocessing dominate ($\sim 86\%$).
4. **Power-law AR dispersal reproduces Noble et al. (2026)'s double-power-law slope trends.**
   - Fitting Noble et al.'s smooth double power law (DPL) over $\Phi\in[10^{18}, 10^{21}]$ Mx (above the $10^{17.8}$ Mx Gaussian injection peak) already shifts the $q=0$ small-scale slope to $\alpha\in[-1.82, -1.72]$ (matching Noble+2026's $[-1.8, -1.7]$). Replacing the narrow log-normal AR source (which steepens $\beta_{\max}$ to $-3.20$) with power-law sources ($S_{\rm SSD}\propto\Phi^{-1.75}$, $S_{\rm AR}\propto\Phi^{-1.9}$) yields a **cycle-invariant local log-slope at $3\times 10^{18}$ Mx ($-1.71 \to -1.76$)** and **solar-max flattening at $3\times 10^{20}$ Mx ($-13.82 \to -2.48$, smooth DPL $\beta_{\max}=-2.73$)** at $q=0$ ($\Phi_c=8.96\times 10^{18}$ Mx, $-22.6\%$ antiphase drop).
5. **2D synthetic HMI vs MDI pipeline isolates *when* resolution shifts $\Phi_c$ upward (`1.1 -> 3.2e19 Mx`).**
   - In the self-consistent sparse 2D supergranular simulation ($q=0$, $N_{\rm seeds}=8$, 24 snapshots/phase, $\sim 143$ elements per $200''\times 200''$, $F_{\rm QS}=[1.34, 3.31]\times 10^{23}$ Mx), opposite cycle phases persist ($\text{anti}=-10.5\%$ true, $-12.1\%$ HMI, $-8.6\%$ MDI), **but synthetic MDI does *not* shift $\Phi_c$ upward** ($\Phi_c=1.51\times 10^{19}$ true, $1.46\times 10^{19}$ HMI, $1.35\times 10^{19}$ MDI; independent `seed16`: $1.74\to 1.17\times 10^{19}$ Mx).
   - A controlled clustering experiment passing identical populations through the exact same extractor proves that **upward $\Phi_c$ shifting requires dense lane/rosette blending** ($\sim 450$ elem. / $200''\times 200''$, $F_{\min}\approx 4.3$–$4.6\times 10^{23}$ Mx): uniform positions shift MDI *down* ($6.62\to 5.06\times 10^{18}$ Mx, `MDI/true = 0.77x`, `MDI/HMI_pre = 0.76x`), whereas mixed supergranular lanes yield `MDI/true = 2.45x` ($7.09\times 10^{18}$ true $\to 1.08$–$1.10\times 10^{19}$ HMI $\to 1.74\times 10^{19}$ MDI; **`MDI/HMI_pre = 1.61x`**, `MDI/HMI_ModL = 1.57x`) and unipolar rosettes ($\sigma=1.6'', c=6$) yield `MDI/true = 2.69x` (`MDI/HMI_pre = 1.06x`) at $1.5\times$ flux ratio and `MDI/true = 4.33x` (`MDI/HMI_pre = 1.22x`, `MDI/HMI_ModL = 1.16x`: $5.75\times 10^{18}\to 2.04$–$2.14\times 10^{19}\to 2.49\times 10^{19}$ Mx) at $3.0\times$ flux ratio. Because HMI already shifts `true` upward by $1.52\text{--}3.55\times$, this controlled test explains **part of** — and does **not** bracket — the full observed `~2.9x` MDI/HMI shift ($3.2\times 10^{19}/1.1\times 10^{19}$ Mx), while also deepening apparent `anti_chg` in `rosette_sig1.6_c6_3.0` from $-29.5\%$ (`true`) to $-60.1\%$ (`HMI_pre`) and $-87.1\%$ (`MDI`). Meanwhile, HMI's April 2016 Mod-L noise reduction ($8.0\to 6.0$ G, Noble+2026) shifts $\Phi_c$ by only $0.23\text{--}4.64\%$.

---

## 2. Prior Literature & Open-vs-Settled Boundary

Only papers actually opened during this session are quoted/cited:

- **Jin, Wang, Song & Zhao (2011), *ApJ*** ([arXiv:1102.3728](https://arxiv.org/abs/1102.3728), abstract opened): Cycle 23 SOHO/MDI (>13 million elements). Quiet regions contribute $(0.94\text{--}1.44)\times 10^{23}$ Mx from solar min to max (ratio $1.53\times$). Elements in $(2.9\text{--}32.0)\times 10^{18}$ Mx are anti-correlated with sunspots, accounting for $77.2\%$ of count and $37.4\%$ of quiet-Sun flux (note: problem statement also cites the upper crossover $\sim 3.2\times 10^{19}$ Mx).
- **Karak & Brandenburg (2015), *ApJ*** ([arXiv:1505.06632](https://arxiv.org/abs/1505.06632), abstract opened): Forced unstratified compressible shearing box with helically forced turbulence; small-scale field anticorrelates with the global cycle only when $B_{\rm large} > B_{\rm eq}$, interpreted as SSD suppression.
- **Noble, Parnell & Neukirch (2026), *Solar Physics*** ([arXiv:2607.15859](https://arxiv.org/html/2607.15859), HTML Sec. 2, 4, 5 opened): 260 full-disk HMI magnetograms (May 2010–March 2021, $0.5''\times 0.5''$/px; sample noise $8.131$ G; average $7.993$ G pre-April 2016 vs $5.974$ G post-April 2016 Mod-L), modified dual-threshold clumping ($3\sigma$ clump, $2\sigma$ growth, min 5 contiguous pixels). Smooth DPL is the best-performing PDF over a full cycle: small-scale slope $\alpha\in[-1.8, -1.7]$ (no long-term trend, upward fluctuations at solar max), large-scale slope $\beta$ upper envelope from $-3.0$ (low activity) to $-2.0$ (high activity), kink $x_c\sim 10^{19}\text{--}10^{20}$ Mx, smoothing $\sigma\sim 2\text{--}4$. Explicitly notes that observations alone cannot exclude a single physical mechanism and that *"A solid theoretical understanding of the various physical processes is necessary to be able to distinguish between the different options."*
- **Jin et al. (2026), *ApJS* 283, 33** ([doi:10.3847/1538-4365/ae3bda](https://doi.org/10.3847/1538-4365/ae3bda), Crossref abstract opened + `files/problems.json`): 2010–2025 HMI catalog (>86M structures); confirms flux-dependent phases, $\sim 30\%$ solar-max reduction of antiphase network flux, and crossover shift to $\Phi_c\sim 1.1\times 10^{19}$ Mx.
- **Song et al. (2026), *ApJ*** ([doi:10.3847/1538-4357/aea84f](https://doi.org/10.3847/1538-4357/aea84f), Crossref HTTP 429; search summary + `files/problems.json`): Broken power law near $6\times 10^{18}$ Mx; small-feature index nearly cycle-invariant, large-feature index cycle-varying. (Noble+2026 also compares to Song et al. 2024: $\alpha\approx -1.64$, $\beta\in[-2.27, -1.92]$, fixed break $5.5\times 10^{18}$ Mx.)
- **Jiang et al. (2026), *RAA* 27, 012001** ([doi:10.1088/1674-4527/ae8426](https://doi.org/10.1088/1674-4527/ae8426), Crossref abstract opened): Review restating the solar small-scale dynamo origin as open.
- **Driving dataset:** SILSO World Data Center monthly sunspot number V2.0 (`submission/PC-008978/data/SN_m_tot_V2.0.csv`, 3,335 rows through `2026.87`, fetched HTTP 200 from `https://www.sidc.be/SILSO/INFO/snmtotcsv.php`).

---

## 3. Model Formulation & Exact Invariants

### 3.1 Coupled Bipolar Smoluchowski Kinetic PDE (`01_smoluchowski_model.py`)

For symmetric quiet-Sun populations $n_+(\Phi, t) = n_-(\Phi, t) = n(\Phi, t)$ discretized on $N$ log-spaced bins over $\Phi\in[10^{17}, 10^{22}]$ Mx (total unsigned flux $F_{\rm QS}=2\sum_i n_i\Phi_i$):

$$\frac{dn_k}{dt} = S_{{\rm SSD},k}\!\left(1 - q\,\frac{a(t)}{a(t)+b_{\rm sat}}\right) + a(t)\,S_{{\rm AR},k} + \mathcal{M}_k[n] + \mathcal{C}_k[n] + \mathcal{F}_k[n] - \gamma_k n_k,$$

with:
- **Encounter kernel:** $K_{ij} = K_0\,[(\Phi_i^{1/2} + \Phi_j^{1/2})/2]^{2p}\,(10^{19})^{-p}$ (baseline $K_0=1.2\times 10^{-4}\text{ day}^{-1}$, $p=0.5$, $K_{c,ij} = (K_c/K)\,K_{ij}$ with baseline $K_c/K=1.0$).
- **Same-polarity merging $\mathcal{M}_k$:** $(i,j)\to\Phi_i+\Phi_j$ redistributed by exact flux- and number-conserving linear weights in $\Phi$.
- **Opposite-polarity partial cancellation $\mathcal{C}_k$:** $(+\Phi_i, -\Phi_j)\to \mathrm{sgn}(\Phi_i-\Phi_j)|\Phi_i-\Phi_j|$ (zero residual when $i=j$), preserving net signed flux identically and destroying unsigned flux at the exact rate $-2\sum_{i,j} K_{c,ij} n_i n_j \min(\Phi_i,\Phi_j)$.
- **Binary fragmentation $\mathcal{F}_k$:** $\nu_f(\Phi)=\nu_{f0}(\Phi/10^{19})^{\gamma_f}$ ($\nu_{f0}=0.40\text{ day}^{-1}, \gamma_f=0.35$, zeroed for bins $0,1$), 3-point symmetric split $f\in\{0.25, 0.50, 0.75\}$ with flux-preserving scale factor $target/(w_{\rm lo}\Phi_{k_{\rm lo}}+w_{\rm hi}\Phi_{k_{\rm lo}+1})$ (exact flux conservation; daughter count exact in the continuum limit $\Delta\ln\Phi\to 0$).
- **High-flux sink:** $\gamma_k = \tau_{\rm diff0}^{-1}(\Phi_k/1.5\times 10^{21})^{0.5} + (3650\text{ d})^{-1}$ ($\tau_{\rm diff0}=35$ d).
- **Cycle forcing:** $a(t) = \mathrm{clip}(R_{z,13}(t)/180, 0, 2)$ from 13-month centered smoothed SILSO V2.0 (range $[0.01, 1.01]$ over `1996.04–2026.87`, 371 months), $b_{\rm sat}=0.8$.

**Exact discrete conservation checks** (`smol.log`):
- Same-polarity merging unsigned-flux error: **`1.19e-16`**
- Binary fragmentation unsigned-flux error: **`7.16e-18`**
- Opposite-polarity cancellation vs $-2\sum K_{c,ij}n_i n_j\min(\Phi_i,\Phi_j)$: **`0.00e+00`**

**Exact analytical Jacobian & fixed-step RK4 order checks** (`04_analytical_and_powerlaw_check.py`, `05_resolution_shift_test.py`):
- Damped Newton steady state at $a=0$: `rel_res = 8.01e-16`, $F_{\rm QS}(a=0)=0.7324\times 10^{23}$ Mx, $\max\operatorname{Re}\lambda(J) = -0.2556\text{ day}^{-1}$ (linearly stable).
- Analytical Jacobian $J_{kj}=\partial\text{RHS}_k/\partial n_j$ vs central finite differences: agrees to $<10^{-6}$ on all 46 active bins $j\le 45$ ($\Phi\le 6.98\times 10^{19}$ Mx, $n_0\ge 1.96\times 10^{-1}$; $j=46$ at $8.06\times 10^{19}$ Mx has $n_0=8.12\times 10^{-2}$ and err $1.83\times 10^{-6}$); in the vanishing exponential tail ($j=54, \Phi=2.55\times 10^{20}, n_0=2.28\times 10^{-6}$), FD subtractive cancellation reaches $5.88\times 10^{-2}$. Independently, $(-J)^{-1}S_{\rm AR}$ matches the full nonlinear steady-state difference $(n(\epsilon)-n_0)/\epsilon$ at $\epsilon=10^{-4}$ to **$2.93\times 10^{-4}$** relative $L_2$ norm.
- Fixed-step RK4 convergence (`rk4_order_check.csv`, 20-day transient vs $h=0.025$ d reference): $h=0.4, 0.2, 0.1, 0.05$ d yield relative $L_2$ flux errors $2.29\times 10^{-8}, 1.33\times 10^{-9}, 8.02\times 10^{-11}, 4.64\times 10^{-12}$, i.e., **observed orders $4.10, 4.05, 4.11$** (clean $O(h^4)$).

### 3.2 2D Supergranular Particle Model & Synthetic HMI/MDI Pipeline (`02_supergranule_2d_synth.py`)

Periodic $200''\times 200''$ box ($L = 145{,}054$ km, area fraction $3.46\times 10^{-3}$ of full Sun) with cellular convergent flow $u_x = u_{\rm sg}\sin(k_{\rm sg}x)\cos(k_{\rm sg}y)$, $u_y = u_{\rm sg}\cos(k_{\rm sg}x)\sin(k_{\rm sg}y)$ ($L_{\rm sg}=29$ Mm, $u_{\rm sg}=0.45$ km/s, $D=250\text{ km}^2$/s, $\Delta t=900$ s, 14 d spin-up + 3 snaps separated by 2 d), SSD bipoles ($\mu=17.85, \sigma=0.30$, 2 Mm separation, full-Sun $9.5\times 10^{22}$ Mx/day), widely separated AR fragments ($\mu=19.75, \sigma=0.40$, $2.8\times 10^{22}$ Mx/day), velocity-shear fragmentation ($\nu_{f0}=0.45\text{ day}^{-1}, \gamma_f=0.35$), capture merging/partial cancellation ($d < r_{\rm cap}(r_i+r_j), r_{\rm cap}=2.5, B_0=1000$ G), and high-flux loss ($\tau=12\text{ d}\,(\Phi/10^{20})^{-0.5}$).

Fixed synthetic observation & dual-threshold clumping extractor: deposit signed point fluxes onto a fine subgrid (`0.25"/px`; convergence-checked at `0.125"/px`), convolve with periodic Gaussian PSF, block-sum to instrument pixels ($B_{\rm LOS}=\Phi_{\rm pix}/A_{\rm pix}$), add Gaussian noise, and apply separate `+`/`-` 8-connected dual-threshold clumping ($3\sigma$ seed, $2\sigma$ growth):
- **SDO/HMI:** `0.5"/px`, `FWHM=1.0"`, $\sigma=8.1$ G (`6.0` G Mod-L / `8.0` G pre-2016 in `05_resolution_shift_test.py`), `min_pix=5`.
- **SOHO/MDI:** `2.0"/px`, `FWHM=4.0"`, $\sigma=16.0$ G, `min_pix=3` (`min_pix=5` sensitivity checked).

---

## 4. Quantitative Results

### 4.1 Cycle 23–25 Smoluchowski PDE Sweep ($F_{\rm AR}/F_{\rm SSD}=0.875$, 371 months)

| $q$ | $F_{\min}$ [$10^{23}$ Mx] | $F_{\max}$ [$10^{23}$ Mx] | $F_{\max}/F_{\min}$ | $\Phi_c$ [Mx] | $f_{\rm anti,min}$ | $\Delta F_{\rm anti}$ [%] | $\Delta F_{\rm inph}$ [%] | $\alpha$ [min$\to$max] | $\beta$ [min$\to$max] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.80 | 1.92 | 2.41× | $9.92\times 10^{18}$ | 0.77 | **$-16.25\%$** | $+655.1\%$ | $-1.20\to -1.75$ | $-2.88\to -3.21$ |
| 0.15 | 0.79 | 1.90 | 2.39× | $1.00\times 10^{19}$ | 0.77 | $-19.67\%$ | $+655.9\%$ | $-1.20\to -1.74$ | $-2.88\to -3.20$ |
| 0.30 | 0.79 | 1.87 | 2.36× | $1.01\times 10^{19}$ | 0.77 | $-23.23\%$ | $+656.7\%$ | $-1.20\to -1.73$ | $-2.88\to -3.20$ |
| 0.50 | 0.79 | 1.84 | 2.33× | $1.01\times 10^{19}$ | 0.77 | $-28.24\%$ | $+657.9\%$ | $-1.19\to -1.71$ | $-2.88\to -3.20$ |
| 0.75 | 0.79 | 1.79 | 2.28× | $1.02\times 10^{19}$ | 0.77 | $-34.97\%$ | $+659.4\%$ | $-1.19\to -1.68$ | $-2.87\to -3.19$ |

Interpolating to the observed $\Delta F_{\rm anti}=-30\%$ target gives **$q_{\rm req}=0.565$**, attributing **$54.2\%$** to $q=0$ surface reprocessing and **$45.8\%$** to dynamical quenching (see `fig1_cycle23_25_and_phase.png`).

### 4.2 Exact Attribution Ridge & Degeneracy Breaking (`smoluchowski_2d_grid.csv`, 3-mo cadence)

| $F_{\rm AR}/F_{\rm SSD}$ | $q_{\rm req}$ for $-30\%$ | $F_{\max}/F_{\min}$ at $q_{\rm req}$ | $\Delta F_{\rm anti}(q=0)$ | Surface reproc. share | Quenching share |
|---:|---:|---:|---:|---:|---:|
| **0.4** | **0.771** | **1.65×** | $-10.7\%$ | **36%** | **64%** |
| 0.8 | 0.596 | 2.22× | $-15.4\%$ | 51% | 49% |
| 1.2 | 0.461 | 2.64× | $-19.1\%$ | 64% | 36% |
| 1.8 | 0.350 | 3.12× | $-23.1\%$ | 77% | 23% |
| 2.5 | 0.201 | 3.54× | $-25.7\%$ | 86% | 14% |

*(Note: in `smoluchowski_2d_grid.csv`, the `[5e17, 1e21]` DPL fit hit its $\alpha_{\min}=-0.5$ bound for $F_{\rm AR}/F_{\rm SSD}\ge 1.2$ due to the Gaussian injection peak inside the fit window; see §4.4 for the clean `[1e18, 1e21]` and power-law tests.)* See `fig4_quenching_vs_cancellation.png`.

### 4.3 Pure $q=0$ Ablation, Linear Mechanism & PDE Convergence

- **Exact linear budget** (`analytical_summary.json`, `fig5_analytical_decomposition.png`):
  - $F_{\rm anti}(a=0)=0.574\times 10^{23}$ Mx; linearized sensitivity at $q=0$ is $dF_{\rm anti}/da = -49.8\%$, vs quenching sensitivity $-58.3\%$ per unit $q$ (at $b_{\rm sat}=0.8$).
  - At $\Phi=3\times 10^{18}$ Mx, high-flux AR debris ($\Phi\ge \Phi_c^{\rm lin}=7.615\times 10^{18}$ Mx) exerts direct cancellation scavenging **`-247.5`**, same-polarity merge sweep-up **`-247.5`**, fragmentation feed **`+38.8`**, and cancellation residual feed **`+5.46`** (net **`-450.8 day^-1`**). At $10^{18}$ Mx, fragmentation and residual feeds vanish while scavenging reaches `-531.6 - 531.6 = -1063 day^-1`.
- **Sensitivity sweep** (`smoluchowski_sensitivity_q0.csv`, `fig2_dpl_and_ablation.png`):
  - Every tested parameter combination at $q=0$ yields $\min r \in [-1.00, -0.99]$ and $\max r \in [+0.99, +1.00]$.
  - `can_ratio=0.0` (merging only): $\Phi_c=1.90\times 10^{20}$ Mx, $\Delta F_{\rm anti}=-8.4\%$, $\Delta F_{\rm inph}=+16.7\%$, $F_{\min}=20.03\times 10^{23}$ Mx (unphysical).
  - `can_ratio=0.3 / 1.0 / 2.0`: $\Phi_c=2.46\times 10^{19} / 9.92\times 10^{18} / 6.02\times 10^{18}$ Mx, $\Delta F_{\rm anti}=-16.1\% / -16.2\% / -14.2\%$, $F_{\min}=2.25 / 0.80 / 0.50\times 10^{23}$ Mx.
  - `kernel_p=0.0 -> 1.0` boosts $\Delta F_{\rm anti}$ from **$-12.7\%$ to $-24.8\%$** (stronger radius-weighted cross-section makes large AR debris scavenge small elements more effectively!) while shifting $\Phi_c$ from $6.90\times 10^{18}$ to $1.57\times 10^{19}$ Mx and keeping $F_{\min}=0.64$–$1.07\times 10^{23}$ Mx.
  - `nu_f0=0.15 -> 0.80`: $\Phi_c=2.36\times 10^{19}\to 4.88\times 10^{18}$ Mx, $\Delta F_{\rm anti}=-17.9\%\to -14.4\%$ (stronger fragmentation refills small bins and lowers $\Phi_c$).
- **Grid convergence** (`smoluchowski_convergence.csv`):
  - $N=40\to 80\to 160$ (`dt=5 d`): $\Phi_c = 1.012\times 10^{19}\to 9.918\times 10^{18}\to 9.669\times 10^{18}$ Mx ($2.5\%$ shift $80\to 160$), $\Delta F_{\rm anti}=-15.95\%\to -16.23\%\to -16.65\%$, $F_{\min}=0.8075\to 0.7966\to 0.7936\times 10^{23}$ Mx, $F_{\max}=1.9359\to 1.9202\to 1.9156\times 10^{23}$ Mx.
  - Outer `dt=10, 5, 1 d` at $N=80$ yield identical values to 10+ digits because `step_rk4` automatically uses CFL substepping ($h=\Delta t/n_{\rm sub}\le 0.24$ d); true $O(h^4)$ timestep order was verified independently in `rk4_order_check.csv` (§3.1).

### 4.4 Power-Law AR Dispersal & DPL Slope Test (`powerlaw_ar_test.csv`, $q=0$, $a=0$ vs $a=1$)

| Case | $F_{\min}, F_{\max}$ [$10^{23}$ Mx] | $\Phi_c$ [Mx] | $\Delta F_{\rm anti}$ [%] | DPL $\alpha$ [min$\to$max] | DPL $\beta$ [min$\to$max] | Local slope $3\times 10^{18}$ | Local slope $3\times 10^{20}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `gauss_base_fit5e17` | 0.73, 2.03 (2.77×) | $9.44\times 10^{18}$ | $-18.4\%$ | $-1.63\to -1.73$ | $-5.50^*\to -3.20$ | $-2.07\to -2.24$ | $-13.65\to -2.70$ |
| `gauss_base_fit1e18` | 0.73, 2.03 (2.77×) | $9.44\times 10^{18}$ | $-18.4\%$ | $-1.82\to -1.72$ | $-5.50^*\to -3.20$ | $-2.07\to -2.24$ | $-13.65\to -2.70$ |
| `pl_ar_m2.0_fit1e18` | 0.64, 1.99 (3.09×) | $6.97\times 10^{18}$ | $-20.2\%$ | $-3.41\to -1.64$ | $-5.50^*\to -2.77$ | $-2.30\to -2.45$ | $-14.52\to -2.62$ |
| `pl_ar_m1.8_fit1e18` | 0.64, 2.08 (3.23×) | $7.20\times 10^{18}$ | $-19.7\%$ | $-3.41\to -1.65$ | $-5.50^*\to -2.67$ | $-2.30\to -2.47$ | $-14.52\to -2.48$ |
| `pl_ar_m2.0_F7e22` | 0.64, 2.83 (4.40×) | $7.36\times 10^{18}$ | $-27.0\%$ | $-3.41\to -1.49$ | $-5.50^*\to -2.78$ | $-2.30\to -2.54$ | $-14.52\to -2.48$ |
| **`pl_both_m1.75_m1.9`** | **0.72, 2.46 (3.43×)** | **$8.96\times 10^{18}$** | **$-22.6\%$** | $-2.35\to -1.64$ | **$-5.50^*\to -2.73$** | **$-1.71\to -1.76$** | **$-13.82\to -2.48$** |

$^*$Hit MLE lower bound $-5.5$ because the strictly quiet $a=0$ steady state has virtually zero flux above $10^{20}$ Mx (local slope $\sim -13.6$ to $-14.5$). With power-law sources (`pl_both_m1.75_m1.9`), the small-scale slope at $3\times 10^{18}$ Mx stays **nearly invariant ($-1.71\to -1.76$)** matching Noble+2026 ($\alpha\in[-1.8, -1.7]$), while the high-flux slope at $3\times 10^{20}$ Mx **flattens to $-2.48$** (DPL $\beta_{\max}=-2.73$, vs $-3.20$ for Gaussian AR).

### 4.5 2D Supergranular Synthetic Magnetograms & Resolution-Shift Diagnosis (`sg2d_summary.csv`, `sg2d_convergence.csv`, `resolution_shift_test.csv`)

In the self-consistent sparse 2D simulation (`N_seeds=8`, 24 snaps/phase, `~143` elements/$200''\times 200''$; `fig3_mdi_hmi_synthetic_maps.png`):
- **$q=0.00$:** `true` $\Phi_c=1.51\times 10^{19}$ Mx ($-10.5\%, +166.8\%$, $F=[1.34, 3.31]\times 10^{23}$ Mx, cnt `[143, 139]`); `HMI` $\Phi_c=1.46\times 10^{19}$ Mx ($-12.1\%, +170.3\%$, cnt `[134, 131]`); `MDI` $\Phi_c=1.35\times 10^{19}$ Mx ($-8.6\%, +219.9\%$, $F=[0.83, 2.81]\times 10^{23}$, cnt `[23, 28]`).
- **$q=0.25$:** `HMI` $\Phi_c=1.15\times 10^{19}$ Mx ($-16.1\%, +124.0\%$); `MDI` $1.10\times 10^{19}$ ($-7.8\%$).
- **$q=0.45$:** `HMI` $\Phi_c=1.46\times 10^{19}$ Mx ($-31.6\%, +133.2\%$); `MDI` $1.20\times 10^{19}$ ($-18.1\%$).
- **Convergence (independent seeds, `q=0`):** `seed4 -> 8 -> 16` gives `HMI` $\Phi_c=1.08\to 1.17\to 1.74\times 10^{19}$ Mx (`-8.2, -9.8, -10.1%`), `MDI` $5.29\times 10^{18}\to 5.96\times 10^{18}\to 1.17\times 10^{19}$ Mx (still below HMI); `sub_arcsec` $0.25''\to 0.125''$ agrees tightly (`HMI` $1.17\to 1.15\times 10^{19}$, `-9.8 -> -11.5%`); `MDI min_pix=5` flips noisy 23-clump `MDI` $\Delta F_{\rm anti}$ to $+7.8\%$ (demonstrating small-number clumping fragility at `2"/px`); `r_capture=1.5 -> 3.5` amplifies `HMI` $\Delta F_{\rm anti}$ from $-18.7\%$ to $-25.2\%$ at $q=0$!

**Why did sparse `sg2d` fail to shift $\Phi_c^{\rm MDI} > \Phi_c^{\rm HMI}$?** Controlled experiment (`resolution_shift_test.csv`, 30 snaps/phase, 450 elements/$200''\times 200''$, $F_{\min}\approx 4.3\text{--}4.6\times 10^{23}$ Mx, intrinsic $-30\%$ weak drop; `fig3(e)`):

| Spatial configuration | `true` $\Phi_c$ [Mx] | `HMI Mod-L` (6 G) | `HMI pre-2016` (8 G) | `MDI` (2″/px, 16 G) | `MDI / true` | `MDI / HMI_pre` |
|---|---:|---:|---:|---:|---:|---:|
| `uniform_1.5x` | $6.57\times 10^{18}$ | $6.63\times 10^{18}$ | $6.62\times 10^{18}$ | $5.06\times 10^{18}$ | **0.77× (down)** | **0.76×** |
| `mixed_lane_1.5x` (25 hubs) | $7.09\times 10^{18}$ | $1.10\times 10^{19}$ | $1.08\times 10^{19}$ | **$1.74\times 10^{19}$** | **2.45× (up)** | **1.61×** |
| `rosette_sig1.2_c4_1.5` | $6.64\times 10^{18}$ | $1.21\times 10^{19}$ | $1.17\times 10^{19}$ | $1.01\times 10^{19}$ | 1.52× (mixed) | 0.86× |
| `rosette_sig1.6_c6_1.5` | $6.64\times 10^{18}$ | $1.71\times 10^{19}$ | $1.68\times 10^{19}$ | **$1.79\times 10^{19}$** | **2.69× (up)** | **1.06×** |
| `rosette_sig1.6_c6_3.0` | $5.75\times 10^{18}$ | $2.14\times 10^{19}$ | $2.04\times 10^{19}$ | **$2.49\times 10^{19}$** | **4.33× (up)** | **1.22×** |

*(Corresponding `MDI / HMI_ModL` ratios are $0.76\times, 1.57\times, 0.84\times, 1.05\times, 1.16\times$, because `HMI_pre / true` is already $1.01\times, 1.52\times, 1.76\times, 2.53\times, 3.55\times$; thus the 450-element clustering test explains **part of**, rather than the full, observed $\sim 2.9\times$ `MDI/HMI` shift. Note also that dense blending deepens apparent `anti_chg_pct` in `rosette_sig1.6_c6_3.0` from $-29.5\%$ [`true`] to $-60.1\%$ [`HMI_pre`] and $-87.1\%$ [`MDI`], and in `rosette_sig1.6_c6_1.5` from $-28.7\%$ to $-62.5\%$ / $-39.5\%$.)*

Thus, degrading resolution from `0.5"/px` to `2.0"/px` shifts $\Phi_c$ **upward** only when unipolar or dense lane clustering causes **same-polarity PSF blending** to dominate over opposite-polarity PSF cancellation (and note `HMI Mod-L 6 G` vs `pre-2016 8 G` shifts $\Phi_c$ by only $0.23\text{--}4.64\%$, confirming the April 2016 HMI scheme change does not bias $\Phi_c$).

---

## 5. Limitations & Weakest Step

1. **Sparse 2D simulation lacks the observed upward $\Phi_c^{\rm MDI} > \Phi_c^{\rm HMI}$ shift (`weakest step`):** Achieving $\sim 450$+ clustered elements per $200''\times 200''$ dynamically (with realistic supergranular network rosettes and MDI-specific threshold/noise calibration from Cycle 23 FITS maps) was beyond our 1-core runtime budget and public-data scope; we instead isolated the exact blending-vs-cancellation condition in `05_resolution_shift_test.py`.
2. **Summary-metric calibration, not raw FITS:** No public Jin et al. (2026) or Noble et al. (2026) element catalog was found, and bulk 15-yr full-disk HMI/MDI magnetograms are out of scope.
3. **Phenomenological quenching & flux-ratio tension:** The quenching parameter $q$ is not derived from 3D stratified MHD magnetoconvection (cf. Karak & Brandenburg 2015); matching Jin+2011's $F_{\max}/F_{\min}\approx 1.53\times$ puts $F_{\min}\approx 0.75\times 10^{23}$ Mx (20% below $0.94\times 10^{23}$ Mx), and in-phase percentage rises (`+655%` PDE, `+170%` `sg2d`) are sensitive to the near-zero solar-min high-flux tail.
4. **Finite-box noise & parameter sensitivity:** `MDI` in the $200''\times 200''$ box detects only `23–28` clumps per snapshot (sensitive to `min_pix`), and `kernel_p` shifts the $q=0$ antiphase drop substantially ($-12.7\%$ to $-24.8\%$, while `r_capture=1.5->3.5` in 2D shifts `-18.7% -> -25.2%`), meaning the exact reprocessing/quenching split depends on the true photospheric encounter kernel exponent $p$ and AR-to-SSD flux ratio.
5. **Minor PDE approximation:** Binary fragmentation preserves flux to machine precision (`7.16e-18`), while daughter count matches $2$ only in the continuum limit ($\Delta\ln\Phi\to 0$). The Gaussian-AR `[5e17, 1e21]` DPL fits hit bounds at high $F_{\rm AR}/F_{\rm SSD}$ (addressed in §4.4).

---

## 6. Deliverables & Offline Reproduction

Files in `submission/PC-008978/`:
- `code/`: `01_smoluchowski_model.py`, `02_supergranule_2d_synth.py`, `03_make_figures.py`, `04_analytical_and_powerlaw_check.py`, `05_resolution_shift_test.py`
- `data/`: `SN_m_tot_V2.0.csv`, `smoluchowski_{q_sweep,2d_grid,sensitivity_q0,convergence}.csv`, `smoluchowski_profiles.npz`, `sg2d_{summary,profiles,convergence}.csv`, `sg2d_sample_maps.npz`, `analytical_linear_response.csv`, `analytical_summary.json`, `rk4_order_check.csv`, `powerlaw_ar_test.csv`, `powerlaw_ar_profile.npz`, `resolution_shift_test.csv`
- `figures/`: `fig1_cycle23_25_and_phase.png`, `fig2_dpl_and_ablation.png`, `fig3_mdi_hmi_synthetic_maps.png`, `fig4_quenching_vs_cancellation.png`, `fig5_analytical_decomposition.png`

Reproduce completely offline (1 CPU core; ~28 min total, or ~3 min excluding `01`'s 25-point grid):
```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 submission/PC-008978/code/01_smoluchowski_model.py
python3 submission/PC-008978/code/02_supergranule_2d_synth.py
python3 submission/PC-008978/code/04_analytical_and_powerlaw_check.py
python3 submission/PC-008978/code/05_resolution_shift_test.py
python3 submission/PC-008978/code/03_make_figures.py
```
*(To regenerate figures only from saved CSV/NPZ outputs in ~3 s, run `03_make_figures.py` alone.)*
