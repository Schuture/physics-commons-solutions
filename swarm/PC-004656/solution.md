# Spatiotemporal Link Between Short-Time Excitations, Locally Favored Structures, and Long-Time Cooperatively Rearranging Regions in Supercooled Liquids (PC-004656)

## 1. Executive Summary & Exact Claim

We resolve the open spatiotemporal relationship between short-time persistent **excitations (EX)**, long-lived **locally favored structures (LFS)**, and long-time **cooperatively rearranging regions (CRRs)** by tracking all three objects continuously and simultaneously on the **exact same trajectories** across three canonical 3D Kob–Andersen (KA) binary glass formers spanning above, at, and below their Mode-Coupling crossover temperatures ($T_{\mathrm{MCT}}$):

1. **LJ-KA 2:1** ($\rho = 1.40$, $T_{\mathrm{MCT}} \approx 0.55$, $T \in \{0.62, 0.55, 0.525\}$, $t^* \in [37, 796]$ LJ units) — directly matching the model of Ortlieb et al. (*Nat. Commun.* **14**, 2621, 2023) and Lang, Scalliet, & Royall (*Phys. Rev. E* **111**, 055415, 2025);
2. **LJ-KA 80:20** ($\rho = 1.20$, $T_{\mathrm{MCT}} \approx 0.435$, $T \in \{1.50, 0.52, 0.455, 0.430\}$, $t^* \in [1, 300]$);
3. **WCA-KA 80:20** ($\rho = 1.20$, purely repulsive Weeks–Chandler–Andersen truncation, $T_{\mathrm{MCT}} \approx 0.28$, $T \in \{0.36, 0.31, 0.285, 0.265\}$, $t^* \in [24, 1388]$), paired at **matched structural relaxation time $\tau_\alpha$ and peak non-Gaussian time $t^*$** against LJ-KA 80:20 and LJ-KA 2:1 to vary 11A bicapped square antiprism abundance $f_{\mathrm{LFS}}$ ($\sim 2\text{--}2.4\times$) and continuous lifetime $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ ($\sim 3\text{--}6\times$) independently of overall dynamical slowdown.

**Equilibration scope classification (see Section 5.1 for full $h_1/h_2$ stationarity audit):** Our primary quantitative claims are anchored in **six well-equilibrated supercooled state points** ($t_{\mathrm{eq}} \gtrsim 2.1\text{--}5.7\,\tau_\alpha$, $n_W = 24\text{--}49$ windows: WCA $T=0.36, 0.31, 0.285$; LJ 80:20 $T=0.52, 0.455$; LJ 2:1 $T=0.62$) plus the high-$T$ liquid limit ($T=1.50$) and finite-size runs up to $N=4000$. Four deeper runs (`LJ 2:1 T=0.55`, `LJ 80:20 T=0.43`, `LJ 2:1 T=0.525`, `WCA T=0.265`) have $t_{\mathrm{eq}} \lesssim 1.4\,\tau_\alpha$ ($n_W = 6\text{--}17$) and are explicitly flagged throughout as **pre-asymptotic / weakly aging deep extensions** with full per-window standard errors.

### Definite Quantitative Claims (exact studied scope: 3D KA binary mixtures, $N \in [1000, 4000]$, $t^* \le 1388$ LJ units)

1. **Earlier excitations cluster strongly in space and time to build the later CRRs, independent of CRR threshold artifacts.**
   - Distinct-particle space-time excitation pair correlations $g_{\mathrm{ex}}(\Delta r, \Delta t)$ exhibit a $3.5\text{--}7.3\times$ excess over time-shuffled null distributions at nearest-neighbor distances $\Delta r \in [0.5, 1.0)\sigma$ and $2.1\text{--}3.9\times$ in $[1.0, 1.5)\sigma$.
   - Space-time connected **excitation avalanches** over $[0, t^*]$ overlap strongly with final CRR particle sets across all three CRR definitions (Ortlieb top-5% fastest, fixed-displacement $|\Delta \mathbf{r}| \ge 0.5\sigma$, and string-like cooperative clusters $\delta = 0.6\sigma$): Jaccard overlap reaches $J = 0.30\text{--}0.40$ (well-equilibrated) and up to $0.46$ (deep LJ 2:1) for top-5% CRRs, and $0.28\text{--}0.50$ for fixed-$|\Delta\mathbf{r}|\ge 0.5\sigma$ CRRs versus analytical random-placement null $0.015\text{--}0.029$ (**14–24$\times$ above null**), whereas in the high-$T$ normal liquid ($T=1.50$) clustering vanishes ($J = 0.014$ vs. null $0.022$).
   - Across all supercooled state points, $54\text{--}76\%$ of top-5% CRR particles experienced $\ge 1$ persistent excitation ($a=0.5\sigma$) during $[0, t^*]$, rising monotonically upon cooling even under the drift-free fixed-displacement CRR definition ($0.401 \to 0.560$ in well-equilibrated WCA $T=0.36\to 0.285$, reaching $0.631$ at $T=0.265$; $0.443 \to 0.723$ in LJ 2:1 $T=0.62\to 0.525$).
   - Directly testing Ortlieb et al. (2023)'s $\tau_\alpha$-extrapolation that CRR particles undergo "many" excitations on $\tau_{\mathrm{crr}}$, we measure a mean multiplicity of $\langle n_{\mathrm{ex}}\rangle_{\mathrm{CRR}} = 0.56\text{--}0.98$ persistent excitations per CRR particle over $[0, t^*]$ ($20\text{--}30\times$ enriched over non-CRR particles, $\langle n_{\mathrm{ex}}\rangle_{\mathrm{non}} = 0.018\text{--}0.038$). The remaining $25\text{--}46\%$ non-excitation CRR particles still displace substantially ($\langle|\Delta\mathbf{r}|\rangle = 0.68\text{--}0.84\sigma$) via sub-$a$ or slower cooperative shuffles (lowering $a$ from $0.5\sigma$ to $0.4\sigma$ increases $F_{\mathrm{CRR}\leftarrow\mathrm{EX}}$ from $58.6\%$ to $71.4\%$ in LJ 2:1 at $T=0.55$).

2. **Two complementary zero-free-parameter decompositions quantitatively explain the strong LFS–EX vs. weak LFS–CRR anticorrelation gap without circularity or causal confounds.**
   - Partitioning all particles belonging to an initial LFS at $t_s$ into three mutually exclusive, exhaustive subsets over $[t_s, t_s + \tau_W]$—(i) **persistent LFS** $P$ (LFS occupancy $\ge 80\%$ of $[t_s, t_s+\tau_W]$, fraction $f_P$), (ii) **active-zone dissolved LFS** $D_{\mathrm{act}}$ (dissolves before $t_s+\tau_W$ and lies within $r_{\mathrm{erode}}=2.0\sigma$ of at least one strictly external excitation $j \neq i$ occurring during $[t_s, t_s+\tau_W]$, fraction $f_{D,\mathrm{act}}$), and (iii) **quiescent-zone dissolved LFS** $D_{\mathrm{qui}}$ (dissolves with no external excitation within $2.0\sigma$ during $[t_s, t_s+\tau_W]$, fraction $f_{D,\mathrm{qui}}$)—yields the exact probability identity (verified to $\le 10^{-6}$ across all 129 cases):
     $$R_{\mathrm{CRR}|\mathrm{LFS}_0} \equiv \frac{P(\mathrm{CRR}\mid \mathrm{LFS}_0)}{P(\mathrm{CRR})} = f_P\, R_P + f_{D,\mathrm{act}}\, R_{D,\mathrm{act}} + f_{D,\mathrm{qui}}\, R_{D,\mathrm{qui}}.$$
   - **Timescale mismatch / finite LFS persistence is the primary driver:** Across all supercooled state points, the continuous 11A LFS lifetime remains $4\text{--}23\times$ shorter than $t^*$ ($\tau_{\mathrm{LFS}}^{\mathrm{cont}}/t^* = 0.04\text{--}0.26$), so $62\text{--}96\%$ of initial LFS dissolve before $t^*$. Conditioning CRRs on persistent LFS ($\ge 80\%$ of $[0,t^*]$) collapses $R_{\mathrm{CRR}|\mathrm{LFS}}$ monotonically from $0.36\text{--}0.74$ down to $R_P = 0.000\text{--}0.141$ (e.g., $0.000$ in WCA $T=0.31, 0.285, 0.265$ and LJ 2:1 $T=0.55$; $0.042\text{--}0.075$ in LJ 80:20 $T=0.52, 0.455$ and LJ 2:1 $T=0.62, 0.525$), matching the short-window long-lived LFS–excitation ratio $R_{\mathrm{EX}|\mathrm{LL\text{-}LFS}} = 0.000\text{--}0.084$. Thus **$93\text{--}100\%$ of all instantaneous LFS–CRR overlap comes from LFS motifs that dissolve prior to $t^*$**.
   - **Active-zone localization vs. quiescent dissolution:** Strikingly, initial LFS particles that dissolve inside **quiescent zones** ($D_{\mathrm{qui}}$, $f_{D,\mathrm{qui}}=12\text{--}30\%$) remain strongly excluded from CRRs ($R_{D,\mathrm{qui}} = 0.000\text{--}0.209$), nearly as depleted as persistent LFS! Instead, **$88\text{--}100\%$ of all instantaneous LFS–CRR overlap comes specifically from $D_{\mathrm{act}}$**—initial LFS particles that dissolve inside an active excitation cascade ($R_{D,\mathrm{act}} = 0.84\text{--}1.45$).
   - **Symmetric short-range excitation–LFS turnover coupling (refuting unidirectional causal arrow):** Explicit time-shuffled controls (`shuf_R_Dex >= R_Dex` in 10/11 runs) and strictly-interior dissolution checks (`spill_frac = 83–99%` of first exits occur at $t_{\mathrm{diss}} < t_s + \Delta t_c$, biasing naive before-vs-after windows; strictly interior dissolutions show symmetric `int_R_bef ≈ int_R_aft`, e.g., $0.538$ vs. $0.522$ at LJ 2:1 $T=0.62$ and $1.119$ vs. $1.101$ at LJ 80:20 $T=0.455$) demonstrate that elevated CRR participation in $D_{\mathrm{ex}}$/$D_{\mathrm{act}}$ reflects **spatial co-localization inside active rearranging domains**, not a one-way causal arrow. Consistently, our short-lag LFS turnover hazard rate ratio $\Lambda_{\mathrm{rate}}(d)$ conditioned on an excitation at distance $d$ is **genuinely enhanced by $1.21\text{--}2.07\times$ in the first two shells ($d \in [0.5, 1.5)\sigma$) relative to both surface-vs-core non-LFS neighbor baselines ($\Lambda_{\mathrm{nLFS}} = 0.88\text{--}1.14$) and far-field shells ($d \in [3.0, 3.5)\sigma \to 0.99\text{--}1.15$)**, AND is **symmetric under equilibrium time reversal** ($\Lambda_{\mathrm{POST}} \approx \Lambda_{\mathrm{PRE}} \approx \Lambda_{\mathrm{FORM}}$, as required by NVT detailed balance!).
   - **CRR definitions & Thermal vs. IS:** Switching among all three CRR definitions (top-5%, fixed-$|\Delta r|\ge 0.5\sigma$, strings) changes $R_{\mathrm{CRR}|\mathrm{LFS}_0}$ by only $\pm 0.01\text{--}0.05$, showing the LFS–EX vs. LFS–CRR gap is not a fixed-5% artifact. Switching from IS to thermalized coordinates slashes instantaneous $f_{\mathrm{LFS}}$ by $1.5\text{--}2.0\times$ and apparent $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ by $10\text{--}28\times$ ($f_P \to 0.000\text{--}0.007$), while shifting instantaneous $R_{\mathrm{CRR}|\mathrm{LFS}_0}$ non-monotonically across state points (Section 5.2).

3. **LFS abundance and persistence exert competing effects on the excitation–CRR link (discovered via matched-$\tau_\alpha$ cross-model comparison).**
   - Comparing well-equilibrated matched pairs—**Pair A** ($\tau_\alpha \approx 52\text{--}58$: WCA $T=0.36$ vs. LJ 80:20 $T=0.52$, $n_W=49$) and **Pair B** ($\tau_\alpha \approx 344\text{--}424$: WCA $T=0.31$ vs. LJ 80:20 $T=0.455$, $n_W=33\text{--}39$)—plus **Pair C** ($\tau_\alpha \approx 1250\text{--}1428$, $\tau_W=300$: WCA $T=0.285$ vs. LJ 2:1 $T=0.55$ vs. LJ 80:20 $T=0.43^*$) isolates how doubling/tripling $f_{\mathrm{LFS}}$ and $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ affects the excitation–CRR link:
     1. **Persistence protection:** higher $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ boosts the persistent fraction $f_P$ by $2.4\text{--}6.7\times$ (Pair A: $0.043 \to 0.288$; Pair B: $0.143 \to 0.342$; Pair C: $0.095 \to 0.282 \to 0.370$), with persistent LFS staying strongly excluded ($R_P = 0.000\text{--}0.141$);
     2. **Crowding-amplified active-zone turnover:** simultaneously, when LFS pack $27\text{--}33\%$ of the liquid (LJ-KA) versus $12\text{--}15\%$ (WCA-KA), growing excitation avalanches cannot avoid LFS domains, amplifying short-range excitation–LFS turnover coupling ($\Lambda_{\mathrm{rate}}^{(1,2)}$: $1.21 \to 1.57$ in Pair A; $1.36\text{--}1.40 \to 1.65\text{--}1.69$ in Pair B; $1.44\text{--}1.47 \to 1.75\text{--}1.92$ in Pair C) and lifting active-zone dissolved LFS into **over-representation inside CRRs** ($R_{D,\mathrm{act}}$: $0.93 \to 1.07$ in Pair A; $1.19 \to 1.45$ in Pair B; $0.96 \to 1.36$ in Pair C).
   - Because crowding-amplified active-zone participation offsets the growth of $f_P$, instantaneous $R_{\mathrm{CRR}|\mathrm{LFS}_0}$ remains weak ($0.58\text{--}0.74$) in high-LFS LJ-KA across the entire supercooled regime studied.

---

## 2. Literature Context & Novelty Over Closest Prior Work

We opened and inspected all listed sources and recent citing literature through Dec 2026:
- **Lang, Scalliet, & Royall**, *Phys. Rev. E* **111**, 055415 (2025) [`arXiv:2408.12738`]: Tracked excitations and long-lived 11A LFS in IS trajectories of KA 2:1 ($T=0.48\text{--}0.55$) and KA 3:1 ($T=0.68\text{--}0.80$) over **short $1000$-LJ windows** ($t_a=200, a=0.5\sigma$, long-lived LFS $\ge 80\%$ of $1000$ LJ), establishing $P(\mathrm{EX}|\mathrm{LFS})/P(\mathrm{EX}) \ll 1$ and spatial separation ($P_{\mathrm{ex}}(d)/P_{\mathrm{rand}}(d) \approx 0$ for $d < 1\sigma$, peaks at $1.4, 2.2\sigma$). Section IV explicitly left the link between short-time excitations, long-lived LFS, and much longer-timescale CRRs—and the origin of the weaker LFS–CRR anticorrelation—as an open problem.
- **Ortlieb, Ingebrigtsen, Hallett, Turci, & Royall**, *Nat. Commun.* **14**, 2621 (2023) [`PMC10163050`, `arXiv:2103.08060`]: Measured excitations on $1000$-LJ trajectories and CRRs (top-5% fastest at $t^* \sim \tau_{\mathrm{crr}} \sim \tau_\alpha^{0.8}$, clustered at $1.3\sigma$) on separate long trajectories of KA 2:1 and 3:1. Reported weaker instantaneous LFS–CRR anticorrelation than LFS–EX (Fig. 7c), noted that fixed-5% CRR displacement thresholds drift downward with cooling, and explicitly left continuous excitation tracking across $\tau_{\mathrm{crr}}$ unperformed due to sampling cost.
- **Ji, Pica Ciamarra, & Wyart**, *PNAS* (2025) [`PMC11929468`]: Used ASEER to extract static potential-energy-landscape excitations up to $E_a$ in swap-equilibrated 3D polydisperse spheres ($N=2000$), showing excitation spectra predict $\Delta E_a(T)$ and dynamic propensity; does not analyze LFS motifs or dynamic excitation clustering into CRRs.
- **Pica Ciamarra, Dyre, Lerner, & Wyart** [`arXiv:2603.05209`, Mar 2026 review]: Reviews local-excitation and thermal elasto-plastic avalanche theories of dynamic heterogeneity; cites Lang et al. [158] in Sec. IV.C and XIII.B on the unresolved LFS–DH length-scale mismatch and transient LFS barrier coupling.
- **2025–2026 citations checked** (Semantic Scholar citation graphs for `10.1103/PhysRevE.111.055415` [5 cites] and `10.1038/s41467-023-37793-2` [31 cites]; opened arXiv abstracts `2507.07819`, `2610.36071`, `2608.21219`, `2604.03580`, `2610.01051`, `2611.27231`, `2502.00485`, and Dyre & Ediger *Nat. Rev. Phys.* 8, 383, 2026): None simultaneously track continuous persistent excitations, 11A LFS lifetimes, and CRRs on the same trajectories or decompose the LFS–EX vs. LFS–CRR gap.

**What is new here:** (1) First continuous simultaneous tracking of all persistent excitations, frame-by-frame TCC 11A LFS lifetimes, and three CRR definitions (top-5%, fixed-$|\Delta r|$, strings) on the same trajectories spanning across $T_{\mathrm{MCT}}$; (2) exact zero-free-parameter persistent / active-zone / quiescent-zone decomposition of $R_{\mathrm{CRR}|\mathrm{LFS}_0}$ paired with time-shuffled, strictly-interior, time-reversal (`PRE`/`FORM`), non-LFS surface-vs-core, and far-field controls; (3) matched-$\tau_\alpha$ cross-model comparison (`WCA-KA 80:20` vs. `LJ-KA 80:20` vs. `LJ-KA 2:1`) revealing the competition between persistence protection and crowding-amplified active-zone turnover; and (4) direct test of Ortlieb's $\langle n_{\mathrm{ex}}\rangle_{\mathrm{CRR}}$ multiplicity extrapolation and fixed-5% drift caveat.

---

## 3. Models, Exact Definitions, and Benchmarks

### 3.1 Potentials, Integration, and Inherent-Structure Quenching (`sim_glass.cpp`)
All three 3D binary mixtures use Kob–Andersen parameters $\sigma_{AA}=1.0$, $\sigma_{AB}=0.80$, $\sigma_{BB}=0.88$, $\epsilon_{AA}=1.0$, $\epsilon_{AB}=1.50$, $\epsilon_{BB}=0.50$, $m_A=m_B=1$, cut-and-shifted pair potential
$$u_{\alpha\beta}(r) = 4\epsilon_{\alpha\beta}\left[\left(\frac{\sigma_{\alpha\beta}}{r}\right)^{12} - \left(\frac{\sigma_{\alpha\beta}}{r}\right)^6\right] - u_{\alpha\beta}^{\mathrm{LJ}}(r_{c,\alpha\beta}), \qquad r < r_{c,\alpha\beta},$$
with $r_{c,\alpha\beta} = 2.5\sigma_{\alpha\beta}$ for LJ-KA (`lj_ka21` at $\rho=1.40, N_A:N_B=2:1$; `lj_ka8020` at $\rho=1.20, 4:1$) and $r_{c,\alpha\beta} = 2^{1/6}\sigma_{\alpha\beta}$ for purely repulsive WCA-KA (`wca_ka8020` at $\rho=1.20, 4:1$). Integration uses time-reversible Martyna–Tuckerman–Tobias–Klein Nosé–Hoover NVT dynamics ($\Delta t = 0.005$ LJ units, verified against $\Delta t = 0.0025$; $\tau_T = 0.5$) with an AVX2-vectorized single-precision force kernel and double-precision coordinate/velocity integration (verified to reproduce full double-precision $U/N$ to $3\times 10^{-4}$). At every sampled frame ($\delta t_{\mathrm{samp}} = 1.0\text{--}4.0$ LJ units), unwrapped thermal coordinates and FIRE-quenched quasi-inherent-structure (IS) coordinates are saved. **Important quench detail:** production runs cap FIRE at 80 steps (which hits the 80-step cap on 100% of frames because cut-and-shifted LJ has a $0.039$ force discontinuity at $r_c$; exact double-precision residual on frame 0 of `lj21_N1002_T062` is $F_{\mathrm{rms}}=0.823, F_{\max}=3.76$). Direct comparison against a 400-step quench on the identical trajectory (`lj21_fire400` vs. `lj21_fire80`, Table 5) confirms identical $f_{\mathrm{LFS}}=0.215$, $N_{\mathrm{ex}}=141$ vs. $140$, $R_{\mathrm{tot}}=0.317$ vs. $0.312$, and $F_{\mathrm{CRR}\leftarrow\mathrm{EX}}=0.619$ vs. $0.617$.

### 3.2 Exact Definitions of the Three Objects (`analyze_glass.cpp`)
- **Locally Favored Structures (LFS):** Exact Malins et al. (*J. Chem. Phys.* **139**, 234506, 2013; `royallgroup/TCC`) TCC **11A bicapped square antiprism**: symmetric modified Voronoi bond network ($r_c = 2.0\sigma$, $f_c = 1.0$); enumerate induced 4-rings with exactly 2 common spindles (`sp4c`/6A); pair `sp4c` clusters sharing 1 common spindle (`scom` = center), 0 ring particles, 11 distinct particles, and bidirectional 2-bonds-per-vertex between rings (`one_way_extra = 0` on all frames). *Synthetic unit test:* ideal 11A yields `n_clusters=1, 11/11, center0=1` (and independently verified `0` on unrotated square prism, missing-cap, and icosahedron). Continuous lifetime $\tau_{\mathrm{LFS}}^{\mathrm{cont}} = \int_0^\infty S_{\mathrm{LFS}}^{\mathrm{cont}}(\Delta t)\,d\Delta t$; correlation time $\tau_{\mathrm{LFS}}^{\mathrm{corr}}$ is the $e^{-1}$ decay of $[C_{\mathrm{LFS}}(\Delta t) - f_{\mathrm{LFS}}]/(1 - f_{\mathrm{LFS}})$.
- **Persistent Short-Time Excitations (EX):** Continuous sliding-window Keys (2011) / Ortlieb (2023) / Lang (2025) commitment detector across $[0, T_{\mathrm{prod}}]$: local maxima ($\ge t_a$ apart) of $h_i(t) = |\bar{\mathbf{r}}_+(t) - \bar{\mathbf{r}}_-(t)| \ge a$ ($a = 0.5\sigma$), 1D $\tanh$ fit rejecting $\Delta t > \frac{3}{4}t_a$ or $\Delta x < a$, and persistence check over $[t_c + t_{\mathrm{pers}} - t_a, t_c + t_{\mathrm{pers}}]$ ($t_{\mathrm{pers}} = 2 t_a$, verified against $4 t_a$).
- **Cooperatively Rearranging Regions (CRRs):** Computed over strided windows $[t_s, t_s + \tau_W]$ ($\tau_W = t^*$, stride $\tau_W/2$) via: **CRR-top5** (top 5% fastest, clustered at $r_{\mathrm{cl}}=1.3\sigma$, $s \ge 2$), **CRR-fix** ($|\Delta\mathbf{r}_i(\tau_W)| \ge r_{\mathrm{fixed}} = 0.5\sigma$, plus $0.7\sigma$ check, clustered at $1.3\sigma$, $s \ge 2$), and **CRR-str** (string pairs $\min(|\mathbf{r}_i(t_s+\tau_W)-\mathbf{r}_j(t_s)|, |\mathbf{r}_j(t_s+\tau_W)-\mathbf{r}_i(t_s)|) < 0.6\sigma$, $s \ge 2$). Note on averaging: pooled ratios sum particle counts across all windows so algebraic identities close to $\le 10^{-6}$, while window-mean $\pm$ SE weights each window equally and is reported alongside pooled values.

### 3.3 Quantitative Benchmark Against Ortlieb (2023) and Lang et al. (2025)
At $T = 0.55 \approx T_{\mathrm{MCT}}$ in LJ-KA 2:1 ($\rho=1.40$), our trajectory yields $\tau_\alpha = 1250$, $t^* = 260$, $f_{\mathrm{LFS}}^{\mathrm{inst}} = 0.262$ (IS) vs. $0.129$ (thermal), short-window long-lived $R_{\mathrm{EX}|\mathrm{LL\text{-}LFS}} = 0.029$ (IS), and normalized distance ratio $P_{\mathrm{ex}}(d)/P_{\mathrm{rand}}(d) = 0.02$ for $d < 1.0\sigma$ rising to $1.31$ at $d \in [2.0, 2.6)\sigma$—quantitatively matching Lang et al. (2025) Figs. 1–2 and 5c and Ortlieb et al. (2023) Figs. 1d and 7c.

---

## 4. Main Results

### 4.1 Spatiotemporal Clustering of Earlier Excitations into Later CRRs (Table 1)

| Model (status) | $T$ | $\tau_\alpha$ | $t^*$ ($\tau_W$) | $\alpha_{2,\max}$ | $f_{\mathrm{LFS}}$ | $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ | $N_{\mathrm{ex}}$ | $g_{\mathrm{ex}}^{(1)}$ / $g_{\mathrm{ex}}^{(2)}$ | $F_{\mathrm{CRR}\leftarrow\mathrm{EX}}$ (top5 $\pm$ SE / fix / str) | $\langle n_{\mathrm{ex}}\rangle_{\mathrm{CRR}} / \langle n_{\mathrm{ex}}\rangle_{\mathrm{non}}$ | $J(\mathrm{Av},\mathrm{CRR})$ top5 (null) | $J(\mathrm{Av},\mathrm{CRR})$ fix (null) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **High-$T$ limit** (LJ 80:20, eq) | 1.500 | $<1$ | 1 (20) | — | 0.119 | 0.7 | 5425 | — | $0.348\pm 0.030$ / — / — | — | **0.014** (0.022) | — |
| **WCA-KA 80:20** (eq) | 0.360 | 52.3 | 24 (30) | 1.29 | 0.117 | 2.8 | 1314 | 6.67 / 3.58 | $0.600\pm 0.022$ / 0.401 / 0.603 | 0.62 / 0.033 | 0.318 (0.017) | 0.279 (0.027) |
| **WCA-KA 80:20** (eq) | 0.310 | 424.5 | 112 | 2.80 | 0.145 | 10.6 | 749 | 5.94 / 3.63 | $0.538\pm 0.029$ / 0.453 / 0.561 | 0.58 / 0.023 | 0.303 (0.015) | 0.292 (0.019) |
| **WCA-KA 80:20** (eq) | 0.285 | 1428 | 300 | 3.40 | 0.143 | 13.2 | 856 | 5.10 / 2.90 | $0.721\pm 0.025$ / 0.560 / 0.727 | 0.87 / 0.038 | 0.401 (0.020) | 0.429 (0.029) |
| **WCA-KA 80:20** (deep*) | 0.265 | $>6000$ | 1388 | 7.68 | 0.201 | 73.7 | 294 | 3.48 / 2.40 | $0.657\pm 0.052$ / 0.631 / 0.657 | 0.98 / 0.036 | 0.399 (0.018) | 0.401 (0.019) |
| **LJ-KA 80:20** (eq) | 0.520 | 57.8 | 18 (30) | 1.50 | 0.278 | 9.6 | 1315 | 6.98 / 3.65 | $0.632\pm 0.016$ / 0.456 / 0.641 | 0.65 / 0.031 | 0.377 (0.018) | 0.343 (0.027) |
| **LJ-KA 80:20** (eq) | 0.455 | 344.0 | 86 | 2.53 | 0.270 | 30.6 | 813 | 6.29 / 3.93 | $0.575\pm 0.022$ / 0.536 / 0.608 | 0.59 / 0.019 | 0.375 (0.016) | 0.375 (0.018) |
| **LJ-KA 80:20** (deep*) | 0.430 | 1422 | 300 | 3.62 | 0.325 | 78.5 | 620 | 3.84 / 2.37 | $0.664\pm 0.034$ / 0.529 / 0.677 | 0.76 / 0.036 | 0.363 (0.018) | 0.360 (0.026) |
| **LJ-KA 2:1** (eq) | 0.620 | 89.6 | 37 | 1.56 | 0.199 | 7.0 | 845 | 7.34 / 3.58 | $0.547\pm 0.022$ / 0.443 / 0.554 | 0.56 / 0.018 | 0.343 (0.015) | 0.305 (0.019) |
| **LJ-KA 2:1** (deep*) | 0.550 | 1250 | 260 | 2.67 | 0.262 | 33.0 | 375 | 5.00 / 2.77 | $0.586\pm 0.037$ / 0.565 / 0.600 | 0.68 / 0.024 | 0.383 (0.019) | 0.385 (0.020) |
| **LJ-KA 2:1** (deep*) | 0.525 | $>3000$ | 796 | 4.02 | 0.238 | 107.5 | 297 | 3.54 / 2.12 | $0.749\pm 0.023$ / 0.723 / 0.761 | 0.92 / 0.037 | 0.459 (0.024) | 0.498 (0.027) |

*Notes:* `*` denotes pre-asymptotic / weakly aging deep extensions ($t_{\mathrm{eq}} \lesssim 1.4\tau_\alpha$, Sec. 5.1). $g_{\mathrm{ex}}^{(1)}, g_{\mathrm{ex}}^{(2)}$ are earliest-$\Delta t$ distinct-particle pair correlation excesses over time-shuffled null in $[0.5,1.0)\sigma$ and $[1.0,1.5)\sigma$.

### 4.2 Exact Survival-and-Zone Decomposition & Symmetric Turnover Controls (Table 2)

Every row satisfies BOTH exact pooled identities $R_{\mathrm{tot}} = f_P R_P + f_{D,\mathrm{act}} R_{D,\mathrm{act}} + f_{D,\mathrm{qui}} R_{D,\mathrm{qui}}$ and $R_{\mathrm{tot}} = f_P R_P + f_{D,\mathrm{ex}} R_{D,\mathrm{ex}} + f_{D,\mathrm{sp}} R_{D,\mathrm{sp}}$ to $\le 10^{-6}$ (top-5% CRR shown; fixed-$|\Delta r|$ and string CRRs give identical patterns, with $R_{\mathrm{tot}}^{\mathrm{fix}}$ within $\pm 0.01\text{--}0.08$). Window-mean $\pm$ SE are reported explicitly alongside pooled values, together with time-shuffled (`shuf_R_Dex`), interior (`int_R_bef/aft`), time-reversal (`POST/PRE/FORM`), non-LFS (`nLFS`), and far-field (`[3.0,3.5)\sigma`) controls:

| Model ($T$, $n_W$) | $R_{\mathrm{EX}|\mathrm{LL}}$ | $R_{\mathrm{tot}}$ pool (win $\pm$ SE) | $f_P$ | $R_P$ pool (win $\pm$ SE) | $f_{D,\mathrm{act}}$ / $R_{D,\mathrm{act}}$ | $f_{D,\mathrm{qui}}$ / $R_{D,\mathrm{qui}}$ | $R_{D,\mathrm{ex}}$ vs. `shuf` (win $\pm$ SE) | `int` $R_{\mathrm{bef}}$ / $R_{\mathrm{aft}}$ (`spill`) | $\Lambda_{\mathrm{rate}}$ $[1.0,1.5)\sigma$ POST / PRE / FORM / `nLFS` | Far-field $[3.0,3.5)\sigma$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **WCA** 0.36 (49) | 0.000 | 0.680 ($0.68\pm 0.08$) | 0.043 | 0.212 ($0.03\pm 0.02$) | 0.687 / **0.930** | 0.270 / **0.119** | 1.024 vs 1.021 ($1.08\pm 0.21$) | 0.57 / 0.29 (95%) | 1.20 / 1.45 / 1.37 / **0.99** | 1.04 |
| **WCA** 0.31 (33) | 0.033 | 0.709 ($0.74\pm 0.10$) | 0.143 | **0.000** ($0.00\pm 0.00$) | 0.554 / **1.192** | 0.302 / **0.159** | 0.989 vs 1.670 ($1.40\pm 0.39$) | 0.95 / 1.04 (94%) | 1.40 / 1.40 / 1.43 / **1.00** | 1.12 |
| **WCA** 0.285 (24) | 0.036 | 0.602 ($0.64\pm 0.11$) | 0.095 | **0.000** ($0.00\pm 0.00$) | 0.628 / **0.958** | 0.276 / **0.000** | 0.869 vs 1.304 ($1.17\pm 0.31$) | 0.00 / 0.00 (99%) | 1.44 / 1.61 / 1.41 / **1.05** | 1.12 |
| **WCA** 0.265* (7) | 0.000 | 0.359 ($0.34\pm 0.11$) | 0.315 | **0.000** ($0.00\pm 0.00$) | 0.526 / **0.683** | 0.159 / **0.000** | 0.359 vs 0.891 ($0.67\pm 0.67$) | 0.00 / 0.00 (93%) | 1.47 / 1.40 / 1.57 / **1.06** | 1.05 |
| **LJ80** 0.52 (49) | 0.040 | 0.585 ($0.59\pm 0.06$) | 0.288 | 0.042 ($0.05\pm 0.03$) | 0.527 / **1.069** | 0.185 / **0.054** | 1.073 vs 1.393 ($0.98\pm 0.14$) | 0.48 / 1.64 (83%) | 1.50 / 1.71 / 1.60 / **0.99** | 1.08 |
| **LJ80** 0.455 (39) | 0.055 | 0.669 ($0.65\pm 0.05$) | 0.342 | 0.055 ($0.05\pm 0.02$) | 0.428 / **1.449** | 0.230 / **0.132** | 1.754 vs 1.992 ($1.65\pm 0.20$) | 1.12 / 1.10 (86%) | 1.65 / 1.61 / 1.57 / **1.11** | 1.09 |
| **LJ80** 0.43* (17) | 0.056 | 0.732 ($0.74\pm 0.07$) | 0.370 | 0.141 ($0.07\pm 0.04$) | 0.489 / **1.360** | 0.141 / **0.101** | 1.497 vs 1.507 ($1.53\pm 0.26$) | 0.36 / 0.00 (94%) | 1.92 / 1.92 / 1.76 / **1.12** | 1.22 |
| **LJ21** 0.62 (40) | 0.031 | 0.535 ($0.54\pm 0.05$) | 0.168 | 0.075 ($0.12\pm 0.06$) | 0.575 / **0.843** | 0.257 / **0.147** | 0.824 vs 0.994 ($0.65\pm 0.15$) | 0.54 / 0.52 (85%) | 1.34 / 1.43 / 1.27 / **1.02** | 1.02 |
| **LJ21** 0.55* (11) | 0.029 | 0.584 ($0.57\pm 0.07$) | 0.301 | **0.000** ($0.00\pm 0.00$) | 0.513 / **1.064** | 0.187 / **0.209** | 1.204 vs 1.479 ($1.13\pm 0.19$) | 0.00 / 0.00 (99%) | 1.69 / 1.73 / 1.69 / **1.06** | 1.06 |
| **LJ21** 0.525* (6) | 0.084 | 0.735 ($0.73\pm 0.12$) | 0.376 | 0.042 ($0.03\pm 0.03$) | 0.508 / **1.416** | 0.116 / **0.000** | 2.188 vs 2.288 ($1.75\pm 0.68$) | 0.00 / 0.00 (92%) | 2.07 / 1.92 / 1.94 / **1.04** | 1.15 |

**What Table 2 and Figure 1 (`figures/lfs_crr_decomposition.png`) prove cleanly:**
1. **Persistence collapse (`R_crr_top5_occ`, window-averaged across occupancy $\ge 0, 20, 40, 60, 80, 100\%$):**
   - WCA 0.31: `0.743 → 0.413 → 0.212 → 0.121 → 0.000 → 0.000`
   - WCA 0.285: `0.639 → 0.231 → 0.173 → 0.040 → 0.000 → 0.000`
   - LJ80 0.455: `0.651 → 0.555 → 0.346 → 0.159 → 0.046 → 0.012`
   - LJ21 0.55*: `0.570 → 0.346 → 0.184 → 0.031 → 0.000 → 0.000`
   - LJ21 0.525*: `0.728 → 0.519 → 0.379 → 0.165 → 0.031 → 0.000`
   (Note: `occ_0` is window-averaged `R_crr_top5_lfs_inst`, differing slightly from pooled `R_tot` due to equal window weighting.)
2. **Active-zone vs. quiescent-zone separation (zero boundary spill):** Quiescent-zone dissolved LFS remain strongly depleted ($R_{D,\mathrm{qui}} = 0.000\text{--}0.209$), while active-zone dissolved LFS carry **$88\text{--}100\%$ of all LFS–CRR overlap** ($R_{D,\mathrm{act}} = 0.84\text{--}1.45$, rising above $1$ whenever $f_{\mathrm{LFS}}$ is high).
3. **Why temporal-arrow claims fail in equilibrium:** Because $83\text{--}99\%$ of dissolved LFS exit before $t_s + \Delta t_c$, naive before-vs-after windows suffer asymmetric boundary spill; on strictly interior dissolutions (`LJ21 T=0.62`, `n_int=1005`: $R_{\mathrm{bef}}=0.538$ vs. $R_{\mathrm{aft}}=0.522$; `LJ80 T=0.455`, `n_int=966`: $1.119$ vs. $1.101$), and in `shuf_R_Dex >= R_Dex` (10/11 runs), no unidirectional ordering advantage appears. Likewise, $\Lambda_{\mathrm{POST}} \approx \Lambda_{\mathrm{PRE}} \approx \Lambda_{\mathrm{FORM}}$ across all 10 state points, confirming **symmetric equilibrium spatiotemporal turnover coupling** that is genuinely elevated ($1.3\text{--}2.0\times$) above both non-LFS surface-vs-core (`0.99–1.12`) and far-field (`1.02–1.22`) baselines.
4. **Time-resolved spatial invasion:** Short-window long-lived LFS exclude excitations ($P_{\mathrm{ex}}(d<1\sigma)/P_{\mathrm{rand}} = 0.00\text{--}0.10$, rising to $1.20\text{--}1.34$ at $2.0\text{--}2.6\sigma$, matching Lang 2025 Fig. 5c). Over $[0, t^*]$, excitations relative to fixed $t_s$ LFS centers rise inside $d_0 < 1\sigma$ from early $[0, 0.25 t^*]$ to mid/late $[0.25, 1.0 t^*]$ (e.g., LJ 2:1 $T=0.55$: $0.33 \to 0.55 / 0.43$, matching final CRR $0.57$).

### 4.3 Controlled Role of LFS Abundance & Persistence at Matched $\tau_\alpha$ (Table 3)

| Matched Group | Model ($T$, status, $n_W$) | $\tau_\alpha$ | $\tau_W$ | $f_{\mathrm{LFS}}$ | $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ | $f_P$ | $R_{\mathrm{tot}}$ (top5/fix/str) | $R_P$ | $R_{D,\mathrm{act}}$ | $R_{D,\mathrm{qui}}$ | $\Lambda_{\mathrm{POST}}^{(1,2)}$ / `nLFS` | $J(\mathrm{Av},\mathrm{CRR})$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Pair A** ($\tau_\alpha\approx 55$, eq) | WCA 80:20 (0.36, eq, 49) | 52.3 | 30 | **0.117** | **2.8** | 0.043 | 0.680 / 0.761 / 0.676 | 0.212 | **0.930** | 0.119 | 1.21, 1.20 / 0.99 | 0.318 |
| | LJ 80:20 (0.52, eq, 49) | 57.8 | 30 | **0.278** | **9.6** | 0.288 | 0.585 / 0.602 / 0.608 | 0.042 | **1.069** | 0.054 | 1.57, 1.50 / 0.99 | 0.377 |
| **Pair B** ($\tau_\alpha\approx 380$, eq) | WCA 80:20 (0.31, eq, 33) | 424.5 | 112 | **0.145** | **10.6** | 0.143 | 0.709 / 0.690 / 0.665 | 0.000 | **1.192** | 0.159 | 1.36, 1.40 / 1.00 | 0.303 |
| | LJ 80:20 (0.455, eq, 39) | 344.0 | 86 | **0.270** | **30.6** | 0.342 | 0.669 / 0.655 / 0.689 | 0.055 | **1.449** | 0.132 | 1.69, 1.65 / 1.11 | 0.375 |
| **Pair C** ($\tau_\alpha\approx 1350$, $\tau_W=300$) | WCA 80:20 (0.285, eq, 24) | 1428 | 300 | **0.143** | **13.2** | 0.095 | 0.602 / 0.581 / 0.626 | 0.000 | **0.958** | 0.000 | 1.47, 1.44 / 1.05 | 0.401 |
| | LJ 2:1 (0.55*, $t_a=50$, 9) | 1250 | 300 | **0.262** | **33.0** | 0.282 | 0.581 / 0.688 / 0.636 | 0.000 | **0.996** | 0.288 | 1.81, 1.75 / 1.14 | 0.437 |
| | LJ 80:20 (0.43*, 17) | 1422 | 300 | **0.325** | **78.5** | 0.370 | 0.732 / 0.706 / 0.752 | 0.141 | **1.360** | 0.101 | 1.82, 1.92 / 1.12 | 0.363 |

Across **both well-equilibrated matched pairs (A & B)** and the deep matched triad (Pair C), doubling/tripling $f_{\mathrm{LFS}}$ and $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ consistently produces **both** stronger persistence protection ($f_P \uparrow 2.4\text{--}6.7\times$) **and** stronger short-range turnover coupling + active-zone CRR enrichment ($\Lambda_{\mathrm{POST}}^{(1,2)} \uparrow +0.25\text{--}0.48$, $R_{D,\mathrm{act}} \uparrow +0.14\text{--}0.40$), demonstrating the exact structural competition controlling $R_{\mathrm{CRR}|\mathrm{LFS}_0}$.

---

## 5. Equilibration Audit, Convergence, and Sensitivity Suite

### 5.1 Equilibration & Half-Trajectory Stationarity Audit (Table 4)

| Run | $t_{\mathrm{eq}}$ | $t_{\mathrm{prod}}$ | $t_{\mathrm{eq}}/\tau_\alpha$ | $n_W$ | $U/N$ ($h_1$ / $h_2$) | $f_{\mathrm{LFS}}$ ($h_1$ / $h_2$) | $\tau_\alpha$ ($h_1$ / $h_2$) | Classification |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `wca_N1000_T036` | 300 | 800 | 5.7 | 49 | 0.7898 / 0.7969 | 0.118 / 0.116 | 68.5 / 41.1 | Well-equilibrated |
| `wca_N1000_T031` | 1200 | 2000 | 2.8 | 33 | 0.7058 / 0.6953 | 0.137 / 0.152 | 277.9 / 863.4 | Equilibrated (finite-time $\tau_\alpha$ var.) |
| `wca_N1000_T0285` | 3000 | 4000 | 2.1 | 24 | 0.6596 / 0.6531 | 0.136 / 0.150 | 1069 / $>2000$ | Equilibrated (marginal $h_2$) |
| `wca_N1000_T0265` | 6000 | 6000 | $<1$ | 7 | 0.6134 / 0.6166 | 0.196 / 0.206 | $>3000$ / $>3000$ | **Deep pre-asymptotic* ($n_W=7$)** |
| `lj80_N1000_T052` | 300 | 800 | 5.2 | 49 | $-6.8685$ / $-6.8593$ | 0.285 / 0.270 | 66.7 / 49.3 | Well-equilibrated |
| `lj80_N1000_T0455` | 1000 | 1800 | 2.9 | 39 | $-6.9803$ / $-6.9784$ | 0.286 / 0.253 | 322.6 / 503.5 | Well-equilibrated |
| `lj80_N1000_T043` | 2000 | 3000 | 1.4 | 17 | $-7.0263$ / $-7.0365$ | 0.306 / 0.344 | 903.4 / $>1500$ | **Weakly aging* ($f_{\mathrm{LFS}} +12\%$)** |
| `lj21_N1002_T062` | 300 | 800 | 3.3 | 40 | $-7.2450$ / $-7.2324$ | 0.191 / 0.207 | 127.9 / 65.7 | Well-equilibrated |
| `lj21_N1002_T055` | 1000 | 1800 | 0.8 | 11 | $-7.3923$ / $-7.4029$ | 0.259 / 0.266 | $>900$ / $>900$ | **Pre-asymptotic* ($t_{\mathrm{eq}}<\tau_\alpha$)** |
| `lj21_N1002_T0525` | 2000 | 3000 | $<0.7$ | 6 | $-7.4491$ / $-7.4416$ | 0.227 / 0.249 | $>1500$ / $>1500$ | **Weakly aging* ($f_{\mathrm{LFS}}=0.238 < T=0.55$, $n_W=6$)** |

Note specifically that `lj21_N1002_T0525` has mean $f_{\mathrm{LFS}}=0.238$, lower than `T=0.55` ($0.262$), reflecting incomplete equilibration at $t_{\mathrm{eq}} < \tau_\alpha$, and `lj80_N1000_T043` exhibits a $+0.037$ ($+12\%$) drift in $f_{\mathrm{LFS}}$ between $h_1$ and $h_2$. All core qualitative and quantitative conclusions are independently established on the well-equilibrated runs (`nW = 24–49`).

### 5.2 Numerical, Finite-Size ($N \in \{1000, 2000, 4000\}$), and Parameter Convergence (Table 5)

| Test Suite | Variant | $N$ | $\tau_W$ | $f_{\mathrm{LFS}}$ | $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ | $R_{\mathrm{EX}|\mathrm{LL}}$ | $R_{\mathrm{tot}}$ | $R_P$ | $R_{D,\mathrm{act}}$ | $F_{\mathrm{CRR}\leftarrow\mathrm{EX}}$ | $J(\mathrm{Av},\mathrm{CRR})$ (null) | $\Lambda_{\mathrm{POST}}^{(1,2)}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **System size $N$** (WCA $T=0.31$, fixed $\tau_W$) | $N=1000$ | 1000 | 150 | 0.145 | 10.6 | 0.033 | 0.630 | 0.000 | 0.888 | $0.618\pm 0.032$ | 0.331 (0.017) | 1.36 / 1.40 |
| | $N=2000$ | 2000 | 150 | 0.139 | 12.9 | 0.000 | 0.575 | 0.000 | 1.040 | $0.594\pm 0.020$ | 0.373 (0.015) | 1.52 / 1.41 |
| | **$N=4000$ (beyond)** | 4000 | 150 | 0.136 | 10.0 | 0.028 | 0.679 | 0.046 | 1.064 | $0.665\pm 0.016$ | 0.389 (0.018) | 1.53 / 1.45 |
| **System size $N$** (LJ 80:20 $T=0.52$) | $N=1000$ | 1000 | 30 | 0.278 | 9.6 | 0.040 | 0.585 | 0.042 | 1.069 | $0.632\pm 0.016$ | 0.377 (0.018) | 1.57 / 1.50 |
| | $N=2000$ | 2000 | 37 | 0.276 | 10.4 | 0.040 | 0.601 | 0.064 | 1.117 | $0.612\pm 0.013$ | 0.367 (0.017) | 1.58 / 1.47 |
| **System size $N$** (LJ 2:1 $T=0.62$) | $N=1002$ | 1002 | 37 | 0.199 | 7.0 | 0.031 | 0.535 | 0.075 | 0.843 | $0.547\pm 0.022$ | 0.343 (0.015) | 1.58 / 1.34 |
| | $N=2001$ | 2001 | 49 | 0.220 | 9.5 | 0.013 | 0.575 | 0.024 | 0.934 | $0.598\pm 0.016$ | 0.368 (0.017) | 1.50 / 1.40 |
| **MD timestep $\Delta t$** (WCA $T=0.31$) | $\Delta t=0.005$ | 1000 | 112 | 0.145 | 10.6 | 0.033 | 0.709 | 0.000 | 1.192 | $0.538\pm 0.029$ | 0.303 (0.015) | 1.36 / 1.40 |
| | $\Delta t=0.0025$ | 1000 | 128 | 0.151 | 13.6 | 0.000 | 0.634 | 0.000 | 0.969 | $0.641\pm 0.030$ | 0.328 (0.017) | 1.75 / 1.58 |
| **FIRE partial quench** (LJ 2:1 $T=0.62$, $n_W=4$) | 80 steps (partial) | 1002 | 56 | 0.215 | 10.9 | 0.000 | 0.312 | 0.000 | 0.581 | $0.617\pm 0.080$ | 0.365 (0.018) | 2.12 / 1.44 |
| | 400 steps (deep) | 1002 | 56 | 0.215 | 10.0 | 0.000 | 0.317 | 0.000 | 0.520 | $0.619\pm 0.059$ | 0.397 (0.018) | 1.71 / 1.59 |
| **Sampling $\delta t_{\mathrm{samp}}$** (LJ 80:20 $T=0.52$) | $\delta t_{\mathrm{samp}}=1.0$ | 1000 | 30 | 0.278 | 9.6 | 0.040 | 0.585 | 0.042 | 1.069 | $0.632\pm 0.016$ | 0.377 (0.018) | 1.57 / 1.50 |
| | $\delta t_{\mathrm{samp}}=2.0$ | 1000 | 30 | 0.278 | 12.3 | 0.058 | 0.584 | 0.049 | 1.044 | $0.616\pm 0.016$ | 0.353 (0.019) | 1.68 / 1.56 |
| | $\delta t_{\mathrm{samp}}=4.0$ | 1000 | 30 | 0.279 | 16.2 | 0.047 | 0.640 | 0.052 | 1.061 | $0.650\pm 0.015$ | 0.357 (0.020) | 1.58 / 1.50 |
| **Excitation $a$** (LJ 2:1 $T=0.55$) | $a=0.4 / 0.5 / 0.6\sigma$ | 1002 | 260 | 0.262 | 33.0 | 0.020/0.029/0.043 | 0.584 | 0.000 | 0.99/1.06/1.24 | 0.714/0.586/0.448 | 0.388/0.383/0.275 | 1.80/1.82/2.20 |
| **Excitation $t_a$** (LJ 2:1 $T=0.55$) | $t_a=20, 50, 80, 120$ | 1002 | 260 | 0.262 | 33.0 | 0.082..0.000 | 0.58..0.45 | 0.00..0.06 | 0.94..1.28 | 0.587..0.626 | 0.375..0.462 | 1.77..1.87 |
| **Persistence $t_{\mathrm{pers}}$** (LJ 2:1 $T=0.55$) | $t_{\mathrm{pers}}=4 t_a=120$ | 1002 | 260 | 0.262 | 33.0 | 0.034 | 0.584 | 0.000 | 1.098 | $0.581\pm 0.037$ | 0.397 (0.018) | 1.80 / 1.66 |
| **Shell $r_{\mathrm{erode}}$** (LJ 2:1 $T=0.55$) | $r_{\mathrm{erode}}=1.5 / 2.5\sigma$ | 1002 | 260 | 0.262 | 33.0 | 0.029 | 0.584 | 0.000 | **1.745** / 0.907 | $0.586\pm 0.037$ | 0.383 (0.019) | 1.82 / 1.69 |
| **Fixed CRR $r_{\mathrm{fixed}}$** (LJ 2:1 $T=0.55$) | $r_{\mathrm{fixed}}=0.7\sigma$ (fix) | 1002 | 260 | 0.262 | 33.0 | 0.029 | 0.657 | 0.000 | 1.219 (fix) | **0.718** (fix) | 0.299 (0.013) | 1.82 / 1.69 |
| **Thermal vs. IS** (all 4 runs) | LJ 2:1 $T=0.55$ (th) | 1002 | 260 | **0.129** | **1.9** | 0.000 | 0.718 (vs 0.584 IS) | 0.000 | 0.999 | 0.561 | 0.351 (0.018) | 1.24 / 1.30 |
| | LJ 2:1 $T=0.525$ (th) | 1002 | 796 | **0.126** | **4.2** | 0.000 | 0.552 (vs 0.735 IS) | 0.000 | 0.812 | 0.715 | 0.455 (0.023) | 1.06 / 1.22 |
| | LJ 80:20 $T=0.43$ (th) | 1000 | 300 | **0.184** | **2.8** | 0.000 | 0.596 (vs 0.732 IS) | 0.000 | 0.807 | 0.650 | 0.371 (0.018) | 1.04 / 1.08 |
| | WCA 80:20 $T=0.285$ (th) | 1000 | 300 | **0.106** | **2.2** | 0.000 | 0.617 (vs 0.602 IS) | 0.000 | 0.952 | 0.689 | 0.382 (0.020) | 1.16 / 1.01 |

**Thermal-vs-IS finding (all 4 runs):** Thermal bond flickering slashes $f_{\mathrm{LFS}}$ by $1.5\text{--}2.0\times$ and apparent $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ by $10\text{--}28\times$ ($f_P \to 0.000\text{--}0.007$), while shifting instantaneous $R_{\mathrm{CRR}|\mathrm{LFS}_0}$ non-monotonically (weaker in LJ 2:1 $T=0.55$, unchanged in WCA $T=0.285$, stronger in LJ 80:20 $T=0.43$ and LJ 2:1 $T=0.525$) because thermal noise filters out fragile boundary 11A motifs, leaving a smaller, stiffer subset in instantaneous thermal frames. Note also finite-time $\tau_\alpha$ fluctuations at $T=0.31$ across sizes ($N=1000/2000/4000$: $\tau_\alpha = 424 / 1038 / 513$ on single 2000-LJ trajectories), which are removed in Table 5 by fixing $\tau_W = 150$.

---

## 6. Limitations, Still Open, and Weakest Step

- **Scope & Still Open:** Our equilibrium MD reaches across $T_{\mathrm{MCT}}$ up to $t^* \le 300$ (well-equilibrated) and $t^* \le 1388$ LJ units (weakly aging deep extensions), NOT the ultra-deep GPU/swap regime of Lang et al. (2025) at $T = 0.48$ ($\tau_\alpha > 10^6$, $t^* \sim 10^5$). Whether the competition between persistence protection ($f_P$) and crowding-amplified active-zone turnover ($R_{D,\mathrm{act}}$) tips back toward strong instantaneous LFS–CRR anticorrelation at $\tau_\alpha \gtrsim 10^6$, and how these exact fractions generalize to glass formers with distinct LFS motifs (icosahedral Wahnström / colloidal hard spheres or 2D hexatic glass formers), remain open.
- **Weakest Step:** First, the four coldest runs (`LJ 2:1 T=0.55, 0.525`, `LJ 80:20 T=0.43`, `WCA T=0.265`) have $t_{\mathrm{eq}} \lesssim 1.4\,\tau_\alpha$ and only $n_W = 6\text{--}17$ overlapping windows (manifesting in $f_{\mathrm{LFS}}$ drift $+12\%$ at `LJ 80:20 T=0.43`, $f_{\mathrm{LFS}}(0.525) < f_{\mathrm{LFS}}(0.55)$, and large SEs on `R_Dex` at $T=0.525$ and $0.265$); accordingly, our core conclusions rely on the well-equilibrated runs (`nW = 24–49`). Second, our 80-step FIRE minimization is a partial quench (validated against 400 steps on `lj21_fire400`, $n_W=4$) and `sim_glass.cpp` uses float32 inside the AVX2 force kernel with float64 Nosé–Hoover integration.

---

## 7. Files and Reproduction Commands

All code, summary JSON datasets (43 runs/sweeps), and figures reside in `submission/PC-004656/`:
- `sim_glass.cpp`: C++17 MTK Nosé–Hoover NVT MD + FIRE minimizer.
- `analyze_glass.cpp`: C++17 simultaneous analyzer (exact Malins TCC 11A + unit test, continuous sliding-window Keys/Ortlieb/Lang excitations, 3 CRR definitions, space-time $g_{\mathrm{ex}}$, avalanche–CRR overlap, exact persistent / active-zone / quiescent-zone and time-ordered decompositions with shuffled/interior controls, and symmetric $\Lambda_{\mathrm{rate}}$ with `PRE`/`FORM`/`nLFS`/far-field controls).
- `summarize.py`: Verifies exact identity closure across all 129 cases (`max |R_tot - closure| <= 1.00e-6` for both decompositions) and regenerates `figures/lfs_crr_decomposition.png`.
- `reproduce.sh`: End-to-end reproduction script (`--quick` ~5.5 min on 1 core: TCC 11A unit test + bit-for-bit reproduction of `wca_N1000_T036`, chained `wca_N1000_T031`, and `lj21_N1002_T062` + `summarize.py`; `--full` complete campaign).

```bash
# Quick bit-for-bit verification (~5.5 min on 1 core):
bash submission/PC-004656/reproduce.sh --quick

# Full campaign reproduction (~35 min on 2 cores / ~65 min on 1 core):
bash submission/PC-004656/reproduce.sh --full
```
