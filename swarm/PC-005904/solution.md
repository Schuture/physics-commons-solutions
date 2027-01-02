# PC-005904: Turbulent Coalescence Versus Giant Aerosol Nuclei in Shallow Warm-Cloud Drizzle

## 1. Executive Summary & Main Quantitative Claims

We quantify how small-scale turbulent collision–coalescence and giant cloud condensation nuclei (GCCN) individually and interactively alter **drizzle onset time**, **abundance of the first collecting drops** ($r > 20, 25\,\mu\text{m}$), and **1 h accumulated rainfall** across idealized shallow marine stratocumulus regimes ($N_a \in \{50, 100, 200\}\,\text{cm}^{-3}$, $\text{LWP} \in \{100, 385\}\,\text{g\,m}^{-2}$, $\varepsilon \in [0, 400]\,\text{cm}^2\,\text{s}^{-3}$, $M_{d>2} \in [0, 30]\,\mu\text{g\,m}^{-3}$, $D_{e,\text{dry}} \in [2, 8]\,\mu\text{m}$, $R_\lambda \in [75, 1000]$) using **two independent microphysics solvers**:
1. **Solver A (0D Deterministic Bin-SCE):** Jacobson (1997) zero-diffusion Moving-Center Köhler condensational growth coupled to Bott (1998) Linear Flux Method (LFM) with exact exponential continuous-accretion handling (mass conservation $< 7\times 10^{-14}$, Golovin $L_2$ error $0.81\%$ at $N_{\text{bin}}=240$ and $0.17\%$ at $N_{\text{bin}}=480$, $\Delta t$-converged to $1.0\%$ from $1.0\text{ s}$ to $0.25\text{ s}$).
2. **Solver B (Lagrangian Super-Droplet Method, Shima et al. 2009):** Both 0D parcel (cross-validating Solver A across 9 test cases to $0.3\text{–}5.7\%$ relative to Bin-SCE [$0.3\text{–}6.1\%$ relative to SDM] on onset times $t_{q1}$, and $0.05\text{–}3.6\%$ on final drizzle fractions $q_{r,\text{final}}$ across 8 cases, with a $10.8\%$ discrepancy [$0.299$ vs $0.266$; $12.1\%$ relative to SDM] for `Na100_GCCN5`) and 1D 400 m kinematic stratocumulus column with vertical sedimentation (extending Mifsud, Barr, Wood et al., *Atmos. Chem. Phys.* 26, 14881–14903, 2026; converged to $\le 2\%$ from $N_{\text{SD}} = 20{,}000 \to 80{,}000$ and $n_z = 16 \to 64$ at fixed $1250\text{ SD/cell}$).

**Four main quantitative findings (with explicit separation of scheme-conditional and robust conclusions):**

1. **Code Audit of `SDM_GCCN/K_Ayala.py` & Conditional Sensitivity of 1D Thick-Stratocumulus Rainfall to Near-Equal-Size Turbulent Collision Efficiencies:**
   - Auditing the published model code (`github.com/jbarr444/SDM_GCCN`) against Ayala, Rosa & Wang (2008, *New J. Phys.* 10, 075016, pp. 37–39 & Table 2) and Hall (1980) reveals four concrete discrepancies: (i) `tau_T` multiplies by Kolmogorov velocity $v_k$ ($\text{m\,s}^{-1}$) instead of Kolmogorov time $\tau_k$ ($\text{s}$), underestimating $\tau_T$ by $3.3\times$ at $\varepsilon=50\,\text{cm}^2\,\text{s}^{-3}$; (ii) `C_1` omits parentheses around the quartic $y(\mathrm{St})$ polynomial and lacks the $\max(0, y(\mathrm{St}))$ clamp, creating artificial anti-clustering ($g_{12} < 1$) at $\mathrm{St} \gtrsim 0.6$ ($K_{\text{geom,Barr}}/K_{\text{geom,exact}} = 0.387$ at $(50,50)\,\mu\text{m}, \varepsilon=50$, and $0.055$ at $\varepsilon=400$); (iii) `r_c = sqrt(eta * |St_R - St_r| * F)` places $\eta$ inside the square root (wrong units $\text{m}^{1/2}$), inflating $r_c^2$ by $\sim 10^3\times$ and collapsing bidisperse $g_{12} \to 1.000$; and (iv) `SDM_GCCN.py` disables turbulence for $r \le 10\,\mu\text{m}$ and replaces Hall (1980) with a smooth fit $E_{\text{Barr}}$ that underestimates Hall by $8.4\text{–}30\times$ at $10\,\mu\text{m}$ while overestimating $E(20,20)$ by $3.9\times$ ($0.1055$ vs $0.0270$).
   - **In thick marine stratocumulus ($\text{LWP} = 385\,\text{g\,m}^{-2}$, 1D SDM), the 1 h rainfall comparison between $\varepsilon = 50\,\text{cm}^2\,\text{s}^{-3}$ turbulence and $M_{d>2} = 10\,\mu\text{g\,m}^{-3}$ GCCN remains conditional on the turbulent collision-efficiency parameterization—and specifically on the near-equal-size ($a_2/a_1 \in (0.9, 1.0]$) enhancement values—consistent with Mifsud et al.'s (ACP 2026 §4) conditional framing rather than overturning it:**
     - **Without turbulent collision-efficiency enhancement** (`5_Turb_Ayala_Hall50`, $\eta_E \equiv 1$, fixing the three geometric-kernel bugs alone): pure turbulence at $\varepsilon=50\,\text{cm}^2\,\text{s}^{-3}$ gives $0.0883 \pm 0.0102\,\text{mm}$ at $N_a=50$ ($n=15$: $0.0823 \pm 0.0072\,\text{mm}$) and $0.0066 \pm 0.0023\,\text{mm}$ at $N_a=100$ ($n=15$: $0.0081 \pm 0.0027\,\text{mm}$), showing **no advantage over $10\,\mu\text{g\,m}^{-3}$ GCCN** ($0.0761 \pm 0.0141\,\text{mm}$ at $N_a=50$, $p=0.50$; $0.0129 \pm 0.0018\,\text{mm}$ at $N_a=100$, where GCCN is $1.95\times$ higher at $n=5$ and $1.58\times$ higher at $n=15$).
     - **With Wang & Grabowski (2009) Table 1 linearly interpolated across $a_2/a_1 \in [0.9, 1.0]$** (`6_Turb_FullWG`): pure turbulence at $\varepsilon=50\,\text{cm}^2\,\text{s}^{-3}$ yields $0.1841 \pm 0.0047\,\text{mm}$ ($n=15$: $0.1752 \pm 0.0045\,\text{mm}$) and $N_{>25}(1200\,\text{s}) = 60.2 \pm 7.2\,\text{L}^{-1}$ at $N_a=50$, and $0.0265 \pm 0.0065\,\text{mm}$ ($n=15$: $0.0304 \pm 0.0036\,\text{mm}$) and $N_{>25,\text{peak}} = 109.4 \pm 10.8\,\text{L}^{-1}$ at $N_a=100$, exceeding $10\,\mu\text{g\,m}^{-3}$ GCCN in both cases.
     - **Strong dependence on the equal-size ($a_2/a_1 = 1$) row:** In Wang & Grabowski (2009) Table 1 ($10\text{–}20\,\mu\text{m}$, $\varepsilon=100\,\text{cm}^2\,\text{s}^{-3}$), $\eta_E$ jumps from $1.57$ at $a_2/a_1=0.9$ to $20.3$ at $a_2/a_1=1.0$. Because post-lifting cloud spectra are narrow ($\sigma_r/\bar{r} = 0.024\text{–}0.030$, $>97.7\%$ of pairs in $a_2/a_1 > 0.90$), $84.3\%$ ($N_a=50$) to $93.7\%$ ($N_a=100$) of all initial `Turb_FullWG` collisions occur in $a_2/a_1 > 0.90$. Replacing the $a_2/a_1=1.0$ row by the $a_2/a_1=0.9$ row (`WG_cap09`, seeds 2000–2004) drops $\varepsilon=50$ turbulent rain from $0.1841$ to **$0.1220 \pm 0.0129\,\text{mm}$** at $N_a=50$ ($n=15$: $0.1037 \pm 0.0075\,\text{mm}$; $N_{>25}(1200)$ drops $5.1\times$ to $11.8 \pm 2.5\,\text{L}^{-1}$, comparable to GCCN $9.6 \pm 1.8\,\text{L}^{-1}$) and from $0.0265$ to **$0.0075 \pm 0.0017\,\text{mm}$** at $N_a=100$ ($n=15$: $0.0090 \pm 0.0014\,\text{mm}$, Welch $t = -2.25, p = 0.035$ vs GCCN $0.0127 \pm 0.0009\,\text{mm}$), **shrinking the advantage at $N_a=50$ and reversing it back to GCCN at $N_a=100$**. Applying the same replacement to the $\sqrt{\varepsilon}$ variant (`WG_sqrt_cap09`) similarly collapses rain from $0.2022$ to $0.1177 \pm 0.0095\,\text{mm}$ ($N_a=50$) and from $0.0377$ to $0.0074 \pm 0.0025\,\text{mm}$ ($N_a=100$). Keeping exact $\eta_E(1.0)=20.3$ while narrowing or log-interpolating the $[0.9, 1.0]$ transition yields intermediate values ($0.1320\text{–}0.1730\,\text{mm}$ at $N_a=50$; $0.0191\text{–}0.0208\,\text{mm}$ at $N_a=100$).
     - **1D Hall–Pinsky–Khain efficiency tables span the same divergence:** Running Pinsky et al. (2008) tables directly in the 1D column SDM shows that `Pinsky_Sc` (stratocumulus table) produces $0.0777 \pm 0.0136\,\text{mm}$ ($N_a=50$) and $0.0064 \pm 0.0043\,\text{mm}$ ($N_a=100$) with native `libcloudphxx` gravitational sweep, and $0.0814 \pm 0.0115\,\text{mm}$ ($n=15$: $0.0857 \pm 0.0064\,\text{mm}$, $p=0.077$ vs GCCN) and $0.0056 \pm 0.0014\,\text{mm}$ ($n=15$: $0.0052 \pm 0.0007\,\text{mm}$, Welch $t=-6.67, p=3.5\times 10^{-7}$ below GCCN) when paired with Ayala geometric kernel at $\varepsilon=50$, tracking `Turb_Ayala_Hall` and `WG_cap09`. Conversely, `Pinsky_Cb` (convective/cumulonimbus upper-bound table) produces $0.1653 \pm 0.0054$ and $0.0572 \pm 0.0045\,\text{mm}$ with gravitational sweep and $0.1938 \pm 0.0083$ and $0.0803 \pm 0.0082\,\text{mm}$ with Ayala geometric kernel at $\varepsilon=50$.
     - **Continuous equal-size enhancement threshold (`exp4_eqsize_blend_curve.csv`):** Blending the WG09 $a_2/a_1=1.0$ row linearly by $\alpha \in \{0.10, 0.25, 0.50, 0.75\}$ between the $0.9$ and $1.0$ rows ($\eta_E(1.0; \varepsilon=50) = 2.22, 3.63, 5.97, 8.31$) smoothly bridges `WG_cap09` to `Turb_FullWG` at $N_a=50$ ($0.1238 \to 0.1312 \to 0.1579 \to 0.1698\,\text{mm}$), while at $N_a=100$ ($n=10$) even $\alpha=0.50$ ($\eta_E(1.0; \varepsilon=50)=5.97$) yields $0.0138 \pm 0.0019\,\text{mm}$—indistinguishable from $10\,\mu\text{g\,m}^{-3}$ GCCN ($0.0127 \pm 0.0009\,\text{mm}$)—with a clear $>2\times$ turbulent rain advantage emerging only for $\alpha \gtrsim 0.75$ ($\eta_E(1.0; \varepsilon=50) \gtrsim 8.3$).
     - **Null 1 h rainfall signal from GCCN at $N_a = 50\,\text{cm}^{-3}$:** In Clean Thick Sc ($N_a=50, \text{LWP}=385$) with gravitational Hall efficiency, $10\,\mu\text{g\,m}^{-3}$ GCCN halves drizzle onset time ($1972 \pm 91 \to 990 \pm 7\,\text{s}$; $n=15$: $1940 \pm 42 \to 990 \pm 4\,\text{s}$), but its 1 h rainfall ($0.0761 \pm 0.0141\,\text{mm}$ at $n=5$; $0.0684 \pm 0.0069\,\text{mm}$ at $n=15$) **cannot be distinguished from the no-GCCN gravitational control** ($0.0714 \pm 0.0119\,\text{mm}$ at $n=5$, $p=0.80$; $0.0683 \pm 0.0052\,\text{mm}$ at $n=15$, $p=0.992$), because spontaneous background drizzle already precipitates $\sim 0.07\,\text{mm}$ while early GCCN drops fall out rapidly. By contrast, at $N_a=100$, $10\,\mu\text{g\,m}^{-3}$ GCCN significantly triples 1 h rain over control ($0.0127 \pm 0.0009$ vs $0.0042 \pm 0.0009\,\text{mm}$ at $n=15$, $p = 3.3\times 10^{-7}$).
     - **Robust low-LWP GCCN dominance:** In **thin low-LWP stratocumulus** ($N_a=50\,\text{cm}^{-3}, \text{LWP}=100\,\text{g\,m}^{-2}$), **GCCN dominates across all tested schemes**, even at $\varepsilon = 400\,\text{cm}^2\,\text{s}^{-3}$ with the full WG09 equal-size row (pure turbulence gives $R_{\text{acc}} = 0.0000\,\text{mm}$, $N_{>25,\text{peak}} = 0.05\,\text{L}^{-1}$ vs GCCN $0.0008\text{–}0.0011\,\text{mm}$, $5.0\,\text{L}^{-1}$).

2. **Decoupled Regime-Crossover Boundaries $\varepsilon_*(M_{d>2}; N_a, \text{LWP})$ Across Observables and Efficiency Schemes:**
   - GCCN acts as a **rare-embryo condensational shortcut** (few drops bypass $r=25\,\mu\text{m}$ rapidly), whereas turbulence broadens the bulk cloud peak. Across **all** tested collision-efficiency schemes, the crossover dissipation rate $\varepsilon_*$ where pure turbulence matches pure GCCN is much larger for drizzle onset time ($t_{q1}$) than for early collector abundance ($N_{>25}(1200\,\text{s})$) in Clean Thick Sc, while the **absolute values of $\varepsilon_*$ shift upward by $3\text{–}5\times$** when the WG09 equal-size row is removed:
     - **Clean Thick Sc ($N_a=50, \text{LWP}=385$, 0D Bin-SCE):** At production resolution ($N_{\text{bin}}=240$), baseline `Turb_Full_WG` gives $\varepsilon_*^{t_{q1}} = 33.2, 69.2, 92.1, 156.9, 305.5, >400\,\text{cm}^2\,\text{s}^{-3}$ vs $\varepsilon_*^{N25(1200)} = 0.2, 1.4, 3.5, 10.3, 25.5, 47.2\,\text{cm}^2\,\text{s}^{-3}$ for $M_{d>2} = 0.1, 0.5, 1, 3, 10, 30\,\mu\text{g\,m}^{-3}$ ($12\text{–}48\times$ separation). Under `WG_cap09`, $\varepsilon_*^{t_{q1}}$ rises to $228.6$ ($M_g=0.5$) and $>400\,\text{cm}^2\,\text{s}^{-3}$ ($M_g \ge 3$), while $\varepsilon_*^{N25(1200)}$ rises to $5.7, 45.5, 106.5\,\text{cm}^2\,\text{s}^{-3}$ for $M_g=0.5, 3, 10$ (still a $40\times$ separation at $M_g=0.5$ and $>8.8\times$ at $M_g=3$). Importantly, the Table 5a collector crossovers $\varepsilon_*^{N25(1200)}$ and onset-to-collector ratios are **grid-dependent estimates**: doubling $N_{\text{bin}}$ from $240$ to $480$ at $N_a=50, M_g=10\,\mu\text{g\,m}^{-3}$ shifts the exact continuous-$\varepsilon$ root $\varepsilon_*^{N25(1200)}$ from $25.8$ to $20.1\,\text{cm}^2\,\text{s}^{-3}$ (grid-interpolated $25.5 \to 17.9\,\text{cm}^2\,\text{s}^{-3}$) while $\varepsilon_*^{t_{q1}}$ changes by only $\sim 1\%$ ($303.0 \to 305.7$ exact; $305.5 \to 309.0$ grid-interpolated), shifting the ratio from $11.7\times \to 15.2\times$ exact ($12.0\times \to 17.3\times$ grid-interpolated; see §4.3). In 1D Column SDM at $M_g = 10\,\mu\text{g\,m}^{-3}$, $\varepsilon_*^{t_{q1}}$ shifts from $111\,\text{cm}^2\,\text{s}^{-3}$ (`Turb_Full_WG`) to $>400\,\text{cm}^2\,\text{s}^{-3}$ (`WG_cap09` and `Turb_Ayala_Hall`), while $\varepsilon_*^{\text{rain}}$ at $N_a=50$ is ill-conditioned because GCCN adds negligible 1 h rain above the no-GCCN control.
     - **Moderate Thick Sc ($N_a=100, \text{LWP}=385$):** In 0D Bin-SCE at $M_g=10\,\mu\text{g\,m}^{-3}$, $\varepsilon_*^{t_{q1}} > 400\,\text{cm}^2\,\text{s}^{-3}$ for every scheme, while final drizzle conversion crossover $\varepsilon_*^{q_f}$ shifts from $44.3\,\text{cm}^2\,\text{s}^{-3}$ (`Turb_Full_WG`) to $53.3\text{–}63.8$ (`WG_log`/`narrow95`/`narrow98`), $146.6$ (`WG_cap09`/`WG_sqrt_cap09`), and $>400\,\text{cm}^2\,\text{s}^{-3}$ (`Turb_Geom_Only`). In 1D Column SDM at $M_g=10\,\mu\text{g\,m}^{-3}$, $\varepsilon_*^{\text{rain}}$ shifts correspondingly from $\sim 14\text{–}22\,\text{cm}^2\,\text{s}^{-3}$ (`Turb_Full_WG`, bracket $10\text{–}50$) to $\sim 78\,\text{cm}^2\,\text{s}^{-3}$ (`WG_cap09`, bracket $50\text{–}100$) and $\sim 268\,\text{cm}^2\,\text{s}^{-3}$ (`Turb_Ayala_Hall`, bracket $100\text{–}400$).
     - **Polluted Thick Sc ($N_a=200$) & Thin Low-LWP Sc ($\text{LWP}=100$):** GCCN controls onset timing across all realistic stratocumulus $\varepsilon$ ($\varepsilon_*^{t_{q1}} > 400\,\text{cm}^2\,\text{s}^{-3}$ for $M_g \ge 0.5\text{–}3\,\mu\text{g\,m}^{-3}$) across all schemes.

3. **Exact $2\times 2$ Factorial Interaction Decomposition ($\Delta_{\text{int}}$): Redundancy on Onset, Scavenging Antagonism in Clean Strong Turbulence, and Positive Synergy in Bottleneck Regimes:**
   - **Onset time ($t_{q1}$):** In 0D Bin-SCE (`Turb_Full_WG`), uncensored onset interactions are predominantly positive (**sub-additive redundancy**, $\Delta_{\text{int}}(t_{q1}) > 0$ across 138 of 144 uncensored pairs: $+1.8\text{ to }+1174.0\,\text{s}$ across the full grid, $+24.0\text{ to }+1099.8\,\text{s}$ on the $\varepsilon \in \{10, 50, 100, 400\}, M_g \in \{0.5, 3, 10\}$ subset, and $+17.6\text{ to }+852.5\,\text{s}$ across all 24 tested Clean/Moderate `WG_cap09` pairs), with a small negative exception (weak onset synergy) confined to Polluted Thick Sc ($N_a=200\,\text{cm}^{-3}$) at trace GCCN $M_{d>2}=0.1\,\mu\text{g\,m}^{-3}$ and $\varepsilon \in [1, 100]\,\text{cm}^2\,\text{s}^{-3}$, reaching $\Delta_{\text{int}}(t_{q1}) = -17.23\,\text{s}$ ($\mathcal{I}=-0.024$) at $\varepsilon=100\,\text{cm}^2\,\text{s}^{-3}, M_{d>2}=0.1\,\mu\text{g\,m}^{-3}$. In 1D-SDM, all uncensored Clean Sc pairs ($5/5$ crossings in every cell) show positive onset redundancy ($+155\text{ to }+970\,\text{s}$ under `Turb_Full_WG`; $+166\text{ to }+256\,\text{s}$ at $\varepsilon=50$ under `WG_cap09`); on Moderate Sc—where the $Y_{00}$ control crosses within 1 h in only $3/5$ realizations—applying a common 1 h restriction $\tilde{t}_{q1} = \min(t_{q1}, 3600\,\text{s})$ removes non-crossing survivorship bias and yields positive redundancy at $M_g=10\,\mu\text{g\,m}^{-3}$ ($\tilde{\Delta}_{\text{int}} = +141\text{ to }+1549\,\text{s}$ under `Turb_Full_WG`; $+62\text{ to }+421\,\text{s}$ under `WG_cap09`) while lower-$M_g$ ($0.5\text{–}3\,\mu\text{g\,m}^{-3}$) contrasts span $-68\text{ to }+340\,\text{s}$ (`Turb_Full_WG`) and $-108\text{ to }+83\,\text{s}$ (`WG_cap09`), with $M_g=0.5, \varepsilon=100$ near zero within ensemble noise ($-68\,\text{s}$ and $+10\,\text{s}$; Table 6).
   - **Positive synergy** ($\Delta_{\text{int}} > 0$ on rain/drizzle mass) appears in **marginally precipitating bottleneck regimes**: in Moderate Sc 1D SDM at $\varepsilon=100\,\text{cm}^2\,\text{s}^{-3}$, baseline `Turb_Full_WG` gives $\Delta_{\text{int}}(R_{\text{acc}}) = +0.0107\text{ to }+0.0127\,\text{mm}$ ($+18\text{–}21\%$ above additive $Y_{10}+Y_{01}-Y_{00}$, $\mathcal{I} = +19.7\%\text{ to }+23.5\%$) across $M_g = 0.5, 3, 10\,\mu\text{g\,m}^{-3}$; under `WG_cap09`, $\Delta_{\text{int}}(R_{\text{acc}})$ is $+0.0062\,\text{mm}$ ($M_g=0.5$), $+0.0057\,\text{mm}$ ($M_g=3.0$), and $+0.0003\,\text{mm}$ ($M_g=10.0$, nearly additive, with $n=5$ SEMs of $0.003\text{–}0.006\,\text{mm}$). In Thin Low-LWP Sc, 1D SDM reaches $1\%$ drizzle onset within 1 h ($t_{q1} = 2031 \pm 20\,\text{s}$) only when both $\varepsilon=400$ and $M_g=10$ act together ($\Delta_{\text{int}}(q_f) = +0.077$ in 0D Bin-SCE).
   - **Collector scavenging / cloud-depletion antagonism** occurs in non-sedimenting strong-turbulence parcels under both `Turb_Full_WG` and `WG_cap09`: adding $M_g=10\,\mu\text{g\,m}^{-3}$ at $\varepsilon=400\,\text{cm}^2\,\text{s}^{-3}$ reduces $N_{>25}(1200\,\text{s})$ on Clean Sc by $\Delta_{\text{int}} = -206.1\,\text{L}^{-1}$ (`Turb_Full_WG`) or $-37.5\,\text{L}^{-1}$ (`WG_cap09`), and reduces final $q_f$ on Moderate Sc by $-0.469$ (`Turb_Full_WG`) or $-0.473$ (`WG_cap09`).

4. **Microphysical Sensitivity to GCCN Size Slope ($D_{e,\text{dry}}$) and Taylor Reynolds Number ($R_\lambda$):**
   - **Mass vs. Number control ($D_{e,\text{dry}}$ at fixed nominal input $M_{d>2}$, purely gravitational $\varepsilon=0$, independent of turbulent $\eta_E$):** Because Eq. (9) normalizes $N_{0,\text{dry}}$ over $[2\,\mu\text{m}, \infty)$ while the numerical dry-size grid truncates at $r_{d,\max}=20\,\mu\text{m}$ ($D_{d,\max}=40\,\mu\text{m}$), a fixed **nominal** input $M_{d>2} = 5\,\mu\text{g\,m}^{-3}$ retains $5.000, 4.996, 4.948, 4.495, 3.675\,\mu\text{g\,m}^{-3}$ ($100.00\%, 99.92\%, 98.96\%, 89.91\%, 73.49\%$) below $40\,\mu\text{m}$ dry diameter across $D_{e,\text{dry}} = 2, 3, 4, 6, 8\,\mu\text{m}$. Limited to this fixed nominal input (Moderate Sc, $\varepsilon=0$), varying $D_{e,\text{dry}}$ from $2\text{ to }8\,\mu\text{m}$ shifts $t_{q1}$ within $\pm 5.4\%$ of the midpoint ($1171, 1095, 1060, 1051, 1091\,\text{s}$, where the $8\,\mu\text{m}$ upturn reflects both the reduced GCCN number concentration and the $26.5\%$ tail truncation above $40\,\mu\text{m}$) while reducing first-collector abundance $N_{>25}(1200\,\text{s})$ by **$11.4\times$** ($15.9 \to 1.4\,\text{L}^{-1}$) and final drizzle conversion $q_f$ by **$3.3\times$** ($0.474 \to 0.143$). When the represented dry mass on $D_d \in [2, 40]\,\mu\text{m}$ is instead normalized to $5.0\,\mu\text{g\,m}^{-3}$ (`exp5_revision_checks.json`), $t_{q1}$ decreases monotonically from $1171$ to $1019\,\text{s}$ ($-13.0\%$), while $N_{>25}(1200\,\text{s})$ still drops **$8.8\times$** ($15.9 \to 1.8\,\text{L}^{-1}$) and $q_f$ drops **$3.0\times$** ($0.474 \to 0.159$), confirming that number concentration strongly controls collector abundance and conversion efficiency.
   - **Reynolds number ($R_\lambda = 75 \to 1000$, 0D Bin-SCE, `Turb_Full_WG`):** Raising $R_\lambda$ from DNS value $75$ to cloud-realistic $1000$ accelerates Moderate Sc turbulent onset by $-7.4\%$ ($\varepsilon=100$) to $-14.4\%$ ($\varepsilon=400$) and increases $N_{>25}(1200\,\text{s})$ by $1.7\text{–}3.0\times$, meaning $R_\lambda = 75$ gives a conservative geometric-kernel lower bound on turbulent coalescence.

---

## 2. Governing Equations, Collision Physics & Code Audit

### 2.1 Thermodynamics & Aerosol Initialization
Following Mifsud et al. (ACP 2026, Sec. 2.4), we simulate a 400 m shallow marine stratocumulus layer at $T = 300\,\text{K}$, $p_0 = 1000\,\text{hPa}$, $\rho_a = 1.2\,\text{kg\,m}^{-3}$, $\nu_a = 1.5\times 10^{-5}\,\text{m}^2\,\text{s}^{-1}$, hygroscopicity $\kappa = 0.7$, initial $\text{RH}_0 = 99\%$, lifted by $w(t) = w_0(1 - t/800\,\text{s})$ for $t < 800\,\text{s}$ and $w(t) = 0$ for $800 \le t \le 3600\,\text{s}$. Setting $w_0 = 1.0\,\text{m\,s}^{-1}$ yields $\text{LWP} \approx 388\,\text{g\,m}^{-2}$ ($\text{LWC}_{\text{peak}} = 0.970\,\text{g\,m}^{-3}$); $w_0 = 0.26\,\text{m\,s}^{-1}$ yields $\text{LWP} \approx 101\,\text{g\,m}^{-2}$ ($\text{LWC}_{\text{peak}} = 0.252\,\text{g\,m}^{-3}$).

Dry aerosols ($r_d \in [0.1, 20]\,\mu\text{m}$) consist of a truncated submicron lognormal mode ($r_g = 0.1\,\mu\text{m}$, $\sigma_g = 1.835$, total concentration $N_a \in \{50, 100, 200\}\,\text{cm}^{-3}$) plus an exponential coarse/GCCN sea-salt mode ($\rho_s = 2200\,\text{kg\,m}^{-3}$) for $D_d \ge 2\,\mu\text{m}$ ($r_d \ge 1\,\mu\text{m}$):
$$n_D(D_d) = N_{0,\text{dry}} \exp(-D_d / D_{e,\text{dry}}), \qquad M_{d>2} = \frac{\pi}{6}\rho_s N_{0,\text{dry}} \int_{2\,\mu\text{m}}^\infty D^3 e^{-D/D_{e,\text{dry}}}\,dD,$$
matching Mifsud et al. (ACP 2026) Eq. (9). Because $N_{0,\text{dry}}$ is normalized using the untruncated $[2\,\mu\text{m}, \infty)$ integral whereas the numerical dry-radius domain stops at $r_{d,\max} = 20\,\mu\text{m}$ ($D_{d,\max} = 40\,\mu\text{m}$), the represented GCCN dry mass retained below $40\,\mu\text{m}$ is $98.96\%$ of nominal $M_{d>2}$ at the baseline slope $D_{e,\text{dry}} = 4\,\mu\text{m}$, and $100.00\%, 99.92\%, 98.96\%, 89.91\%, 73.49\%$ across $D_{e,\text{dry}} = 2, 3, 4, 6, 8\,\mu\text{m}$ (§4.5). Each droplet starts at exact Köhler equilibrium at $\text{RH}_0 = 99\%$ and grows via $dv/dt = 4\pi r G_{\text{th}}(S - 1 - a_{\text{Kel}}/r + \kappa v_d/v)$ coupled to $dS/dt = Q_1 w(t) - \rho_w Q_2 \sum n_i dv_i/dt$.

### 2.2 Collision Kernel Hierarchy, Near-Equal-Size Sensitivity Variants & Code Audit
The general turbulent collection kernel is
$$K(r_1, r_2; \varepsilon, R_\lambda) = E_{\text{turb}}(r_1, r_2; \varepsilon)\, K^{\text{tg}}(r_1, r_2; \varepsilon, R_\lambda), \qquad K^{\text{tg}} = 2\pi(r_1 + r_2)^2 \langle |w_r| \rangle g_{12}(r_1+r_2),$$
where $\langle |w_r| \rangle$ and $g_{12}$ are implemented verbatim from **Ayala, Rosa & Wang (2008, *New J. Phys.* 10, 075016, pp. 37–39 & Table 2)** using Khvorostyanov–Curry terminal velocity $v_t(r)$ ($\tau_p = v_t/g$, guaranteeing exact $\varepsilon \to 0^+$ convergence to $K_g = \pi(r_1+r_2)^2|v_t(r_1)-v_t(r_2)|$).

To evaluate the full range of turbulent collision-efficiency assumptions in **both** 0D Bin-SCE and 1D Column SDM, `kernels.py` implements:
- **`Turb_Ayala_Hall` ($\eta_E \equiv 1$):** Exact Ayala (2008) geometric kernel multiplied by bilinearly interpolated **Hall (1980)** laminar efficiencies (`libcloudphxx` `hall_efficiencies.hpp`).
- **`Turb_Full_WG` & `Turb_Full_WG_Sqrt`:** Exact Hall (1980) multiplied by the **Wang & Grabowski (2009) Table 1** enhancement factor $\eta_E(a_1, a_2/a_1, \varepsilon)$ (printed verbatim in **Wyszogrodzki et al. 2013, *ACP* 13, 8473, Table 1**), interpolated linearly in $\varepsilon$ (or as $\sqrt{\varepsilon}$ on $[0, 100]\,\text{cm}^2\,\text{s}^{-3}$ for `Sqrt`), with $E_{\text{turb}} = E_{\text{Hall}}$ where $E_{\text{Hall}} \ge 1$ and $E_{\text{turb}} = \min(1, E_{\text{Hall}}\eta_E)$ where $E_{\text{Hall}} < 1$ to avoid multiplying Hall's equal-drop wake-capture peak ($R = 40\text{–}80\,\mu\text{m}$).
- **Equal-size ($a_2/a_1 \in (0.9, 1.0]$) sensitivity family for WG09 Table 1:** Because WG09 Table 1 has coarse spacing $\Delta(a_2/a_1) = 0.1$ and jumps sharply from $a_2/a_1 = 0.9$ ($1.57$ at $10\text{–}20\,\mu\text{m}, \varepsilon=100$; $3.788$ at $\varepsilon=400$) to $a_2/a_1 = 1.0$ ($20.3$ at $\varepsilon=100$; $36.52$ at $\varepsilon=400$), we add five explicit variants in `kernels.py`:
  1. **`WG_cap09`** (`MODE_TURB_WG_CAP09`): replaces the $a_2/a_1 = 1.0$ row with the $a_2/a_1 = 0.9$ row (equivalently capping $a_2/a_1 \le 0.9$ in $\eta_E$), retaining all off-diagonal enhancements while removing the equal-size jump.
  2. **`WG_sqrt_cap09`** (`MODE_TURB_WG_SQRT_CAP09`): applies the same $a_2/a_1 = 1.0 \to 0.9$ replacement to `Turb_Full_WG_Sqrt`.
  3. **`WG_log_09_10`** (`MODE_TURB_WG_LOG_09_10`): retains exact tabulated values at both $0.9$ and $1.0$, replacing linear interpolation on $[0.9, 1.0]$ with geometric (log-linear) interpolation $\eta = \eta_{0.9}^{1-f}\eta_{1.0}^f$.
  4. **`WG_narrow95`** & **`WG_narrow98`** (`MODE_TURB_WG_NARROW95`, `MODE_TURB_WG_NARROW98`): retain exact tabulated $\eta_E(1.0)$, holding the $0.9$ row flat up to $a_2/a_1 = 0.95$ or $0.98$ and ramping linearly only over $[0.95, 1.0]$ or $[0.98, 1.0]$ (evaluated with `n_lut=2048` in 1D SDM so the $0.43\%$ radius grid resolves the narrow ramp cleanly).
- **Hall–Pinsky–Khain tables (`Pinsky_Grav`, `Pinsky_Sc`, `Pinsky_Cb`):** Exact `libcloudphxx` lookup tables (Pinsky et al. 2001, 2008), which replace Hall (1980) for $R \le 21\,\mu\text{m}$ with turbulent efficiencies for stratocumulus (`Pinsky_Sc`, smoothly varying $E_c \approx 0.031\text{–}0.039$ across $a_2/a_1 \in [0.9, 1.0]$ at $R=10\text{–}20\,\mu\text{m}$, representative of weak stratocumulus turbulence $\varepsilon \approx 10\,\text{cm}^2\,\text{s}^{-3}$) and cumulonimbus (`Pinsky_Cb`, $E_c \approx 0.146\text{–}0.197$ across $a_2/a_1 \in [0.9, 1.0]$, representative of strong convective turbulence $\varepsilon \sim 10^2\text{–}10^3\,\text{cm}^2\,\text{s}^{-3}$). We evaluate both native `libcloudphxx` gravitational-sweep pairings (`Pinsky_Sc_grav`, `Pinsky_Cb_grav`, which avoid any risk of double-counting turbulent geometric sweep) and Ayala-geometric pairings at $\varepsilon \in \{10, 50, 100\}\,\text{cm}^2\,\text{s}^{-3}$ (which keep equal-size collisions active and isolate the collision-efficiency table directly against `Turb_Ayala_Hall` and `WG`). We also include continuous blend modes (`WG_blend10`/`25`/`50`/`75`, replacing the $a_2/a_1=1.0$ row with $\eta_{0.9} + \alpha(\eta_{1.0}-\eta_{0.9})$) to map the threshold $\eta_E(1.0)$ where turbulence matches GCCN.

**Table 1: Quantitative Kernel Audit — Barr's Published `K_Ayala.py`/`SDM_GCCN.py` vs. Exact Ayala (2008) & Full Turbulence (`Turb_Full_WG`) ($R_\lambda = 75$)**

| $\varepsilon$ ($\text{cm}^2\,\text{s}^{-3}$) | Pair $(a_1,a_2)$ ($\mu\text{m}$) | $K_{\text{geom,Barr}} / K_{\text{geom,exact}}$ | $K_{\text{Turb,Barr}} / K_{\text{Ayala+Hall}}$ | $K_{\text{FullWG}} / K_{\text{Ayala+Hall}}$ ($\eta_E$) | $K_{\text{FullWG}} / K_{\text{Grav,Hall}}$ |
|---:|:---:|---:|---:|---:|---:|
| 50 | $(10, 10)$ | 0.999 | **0.000** ($r\le 10$ cutoff) | **10.65** | $\infty$ ($K_g=0$) |
| 50 | $(15, 15)$ | 0.989 | 0.979 | **10.65** | $\infty$ |
| 50 | $(20, 20)$ | 0.963 | **3.765** ($E_{\text{Barr}}$ $3.9\times$ high) | **10.65** | $\infty$ |
| 50 | $(30, 30)$ | 0.835 | 0.762 | 1.92 | $\infty$ |
| 50 | $(40, 40)$ | **0.616** | 0.349 | 1.00 (wake cap) | $\infty$ |
| 50 | $(50, 50)$ | **0.387** | 0.155 | 1.00 | $\infty$ |
| 50 | $(15, 20)$ | 1.018 | 1.571 | 1.06 | 1.10 |
| 50 | $(25, 30)$ | 1.016 | 1.009 | 1.08 | 1.16 |
| 400 | $(20, 20)$ | 0.836 | 3.266 | **36.52** | $\infty$ |
| 400 | $(30, 30)$ | **0.472** | 0.430 | 1.92 | $\infty$ |
| 400 | $(50, 50)$ | **0.055** | 0.022 | 1.00 | $\infty$ |
| 400 | $(20, 30)$ | 0.915 | 0.760 | 1.24 | 1.57 |
| 400 | $(30, 40)$ | 0.927 | 0.952 | 1.19 | 1.58 |

*Validation against Wang et al. (2008, NJP 10, 075015, Tables 6–8, $\varepsilon=400\,\text{cm}^2\,\text{s}^{-3}, R_\lambda=72.4$):* Our exact Ayala (2008) implementation reproduces Part 1 DNS within $5\text{–}15\%$: e.g., $(10,20)\,\mu\text{m}$ $K/K_g = 1.185$ (DNS $1.145$); $(20,30)\,\mu\text{m}$ $K/K_g = 1.253$ (DNS $1.314$), $g_{12} = 1.169$ (DNS $1.125$); $(20,20)\,\mu\text{m}$ $g_{12}=5.91$ (DNS $5.09$); $(30,30)\,\mu\text{m}$ $g_{12}=13.22$ (DNS $16.82$).

---

## 3. Verification, Limiting Cases & Convergence Tables

### 3.1 Analytic Golovin (1963) Benchmark & $\varepsilon \to 0^+$ Limit
For $K(v_1, v_2) = B(v_1+v_2)$ ($B=1500\,\text{s}^{-1}$, $r_0=9.3\,\mu\text{m}$, $\text{LWC}=1\,\text{g\,m}^{-3}$, $T=1800\,\text{s}$):
- **Solver A (Bott 1998 LFM):**
  - $N_{\text{bin}} = 60$: $|\Delta M/M_0| = 1.17\times 10^{-14}$, $|\Delta N/N| = 0.0201$, spectrum $L_2 = 0.0690$
  - $N_{\text{bin}} = 120$: $|\Delta M/M_0| = 1.99\times 10^{-14}$, $|\Delta N/N| = 0.0046$, spectrum $L_2 = 0.0266$
  - $N_{\text{bin}} = 240$ (production): $|\Delta M/M_0| = 3.92\times 10^{-14}$, $|\Delta N/N| = 0.0000$, spectrum $L_2 = \mathbf{0.0081}$
  - $N_{\text{bin}} = 480$ (beyond production): $|\Delta M/M_0| = 6.51\times 10^{-14}$, $|\Delta N/N| = 0.0013$, spectrum $L_2 = \mathbf{0.0017}$
- **Solver B (Shima 2009 SDM, 4-seed mean):**
  - $N_{\text{SD}} = 2{,}000 \to 8{,}000 \to 32{,}000 \to 64{,}000$: $|\Delta M/M_0| \le 2.2\times 10^{-16}$; spectrum $L_2$ converges at exact $N_{\text{SD}}^{-1/2}$ rate: $0.3637 \to 0.1828 \to 0.0774 \to 0.0603$; $|\Delta N/N| = 0.0671 \to 0.0128 \to 0.0094 \to 0.0111$.
- **$\varepsilon \to 0^+$ limit:** At $\varepsilon = 10^{-12}\,\text{m}^2\,\text{s}^{-3}$, both `Turb_Ayala_Hall` and `Turb_Full_WG` match `Grav_Hall` to $\max |\Delta K|/K = \mathbf{6.33\times 10^{-10}}$.

### 3.2 Resolution, Timestep & LUT Convergence Tables (Running Beyond Production Resolution)

**Table 2a: Solver A (0D Bin-SCE) Convergence on Moderate Sc ($N_a=100\,\text{cm}^{-3}, M_{d>2}=1\,\mu\text{g\,m}^{-3}, \varepsilon=50\,\text{cm}^2\,\text{s}^{-3}$, `Turb_Full_WG`)**

| Sweep | $N_{\text{bin}}$ | $\Delta t$ (s) | $t_{q1}$ (s) | $t_{q40}$ (s) | $t_{Z\text{drz}}$ (s) | $N_{>25}(1200\,\text{s})$ ($\text{L}^{-1}$) | $q_{r,\text{final}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Grid | 120 | 1.00 | 1395.6 | 1397.8 | 908.2 | 1.45 | 0.2573 |
| Grid | 180 | 1.00 | 1365.9 | 1368.7 | 899.7 | 1.55 | 0.2771 |
| **Grid (prod)** | **240** | **1.00** | **1355.1** | **1357.8** | **893.4** | **1.52** | **0.3031** |
| Grid | 360 | 1.00 | 1331.2 | 1333.9 | 882.6 | 1.55 | 0.3034 |
| Grid (beyond) | 480 | 1.00 | 1313.7 | 1316.4 | 873.3 | 1.56 | 0.3146 |
| $\Delta t$ | 240 | 2.00 | 1337.9 | 1340.9 | 863.4 | 1.57 | 0.3254 |
| **$\Delta t$ (prod)** | **240** | **1.00** | **1355.1** | **1357.8** | **893.4** | **1.52** | **0.3031** |
| $\Delta t$ | 240 | 0.50 | 1364.2 | 1367.1 | 917.0 | 1.57 | 0.3114 |
| $\Delta t$ (beyond) | 240 | 0.25 | 1368.6 | 1371.2 | 929.1 | 1.52 | 0.2952 |

*Production ($N_{\text{bin}}=240, \Delta t=1\,\text{s}$) matches $N_{\text{bin}}=480$ within $3.1\%$ ($t_{q1}$) and $2.6\%$ ($N_{>25}$) on this Moderate Sc test case, and matches $\Delta t=0.25\,\text{s}$ within $1.0\%$ ($t_{q1}$) and $2.6\%$ ($q_{r,\text{final}}$). However, on Clean Thick Sc ($N_a=50$)—where the $r=25\,\mu\text{m}$ collector cutoff sits on the steep growing shoulder of the cloud peak—$N_{>25}(1200\,\text{s})$ and the resulting Table 5a collector crossovers $\varepsilon_*^{N25(1200)}$ exhibit $20\text{–}30\%$ bin-grid sensitivity between $N_{\text{bin}}=240$ and $480$ (quantified in §4.3 and `exp5_revision_checks.json`).*

**Table 2b: Solver B (1D Column SDM) Convergence on Clean Sc ($N_a=50\,\text{cm}^{-3}, M_{d>2}=3\,\mu\text{g\,m}^{-3}, \varepsilon=50\,\text{cm}^2\,\text{s}^{-3}$, `Turb_Full_WG`)**

| Sweep | Parameter | $N_{\text{ens}}$ | $t_{q1}$ (s) | $t_{q40}$ (s) | $N_{>25}(1200\,\text{s})$ ($\text{L}^{-1}$) | $R_{\text{acc}}$ (mm) |
|---|---|---:|---:|---:|---:|---:|
| $N_{\text{SD}}$ ($n_z=16$) | 10,000 | 4 | $1115.9 \pm 20.7$ | $1328.8 \pm 50.0$ | $62.7 \pm 8.0$ | $0.1848 \pm 0.0100$ |
| **$N_{\text{SD}}$ (prod)** | **20,000** | **4** | **$1141.2 \pm 21.2$** | **$1322.0 \pm 13.6$** | **$59.7 \pm 11.9$** | **$0.1722 \pm 0.0050$** |
| $N_{\text{SD}}$ | 40,000 | 4 | $1144.8 \pm 40.4$ | $1342.3 \pm 64.6$ | $55.8 \pm 6.8$ | $0.1667 \pm 0.0067$ |
| $N_{\text{SD}}$ (beyond) | 80,000 | 3 | $1144.2 \pm 8.7$ | $1369.2 \pm 4.9$ | $60.5 \pm 6.5$ | $0.1707 \pm 0.0057$ |
| Fixed SD/cell (1250) | $n_z=16, N=20\text{k}$ | 4 | $1141.2 \pm 21.2$ | $1322.0 \pm 13.6$ | $59.7 \pm 11.9$ | $0.1722 \pm 0.0050$ |
| Fixed SD/cell (1250) | $n_z=32, N=40\text{k}$ | 3 | $1150.8 \pm 14.9$ | $1300.1 \pm 20.7$ | $43.2 \pm 2.9$ | $0.1692 \pm 0.0046$ |
| Fixed SD/cell (beyond) | $n_z=64, N=80\text{k}$ | 3 | $1128.1 \pm 17.3$ | $1304.1 \pm 15.6$ | $58.5 \pm 5.6$ | $0.1690 \pm 0.0038$ |
| $\Delta t$ | $2.0\,\text{s}$ | 3 | $1123.2 \pm 32.1$ | $1382.7 \pm 65.8$ | $67.8 \pm 16.5$ | $0.1761 \pm 0.0066$ |
| **$\Delta t$ (prod)** | **$1.0\,\text{s}$** | **3** | **$1158.7 \pm 16.9$** | **$1330.0 \pm 15.6$** | **$55.6 \pm 15.8$** | **$0.1691 \pm 0.0057$** |
| $\Delta t$ (beyond) | $0.5\,\text{s}$ | 3 | $1139.5 \pm 43.7$ | $1365.4 \pm 45.9$ | $59.8 \pm 19.4$ | $0.1687 \pm 0.0083$ |
| Kernel LUT | `lut256` | 2 | $1129.5 \pm 3.5$ | $1365.5 \pm 51.4$ | $67.6 \pm 7.3$ | $0.1598 \pm 0.0068$ |
| **Kernel LUT (prod)** | **`lut512`** | **2** | **$1143.1 \pm 11.2$** | **$1334.7 \pm 25.8$** | **$66.7 \pm 19.4$** | **$0.1740 \pm 0.0049$** |
| Kernel LUT (exact) | `exact` | 2 | $1088.3 \pm 34.9$ | $1324.6 \pm 57.7$ | $64.6 \pm 20.3$ | $0.1676 \pm 0.0008$ |

*(Note: Refining $n_z \to 64$ at fixed $N_{\text{SD}}=20\text{k}$ drops SD/cell to $312$, biasing $N_{>25}$ high via small-cell multiplicity noise; holding $1250\text{ SD/cell}$ via $n_z=64, N_{\text{SD}}=80\text{k}$ eliminates that bias, matching $n_z=16$ to $1.1\%$ in $t_{q1}$ and $1.8\%$ in $R_{\text{acc}}$. In the 2-seed kernel-LUT check, `lut512` agrees with `exact` within $3.8\%$ on $R_{\text{acc}}$ and $5.0\%$ on $t_{q1}$. For the sharp-ramp sensitivity variants `WG_narrow95` and `WG_narrow98`, we use `lut2048` ($\Delta r/r = 0.43\%$) to resolve the narrow $[0.98, 1.0]$ ramp without LUT smearing.)*

### 3.3 Direct 0D Cross-Solver Verification (Solver A Bin-SCE vs. Solver B 0D SDM)

**Table 3: Direct 0D Parcel Agreement Between Independent Solvers ($N_{\text{bin}}=240$ vs. $N_{\text{SD}}=20{,}000$, 6-seed mean $\pm$ SEM)**

| Case | BIN $t_{q1}$ (s) | SDM $t_{q1}$ (s) | BIN $N_{>25}(1200)$ ($\text{L}^{-1}$) | SDM $N_{>25}(1200)$ ($\text{L}^{-1}$) | BIN $q_{r,\text{final}}$ | SDM $q_{r,\text{final}}$ |
|---|---:|---:|---:|---:|---:|---:|
| `Na50_Ctrl` ($\varepsilon=0, M_g=0$) | 1988.9 | $1909.6 \pm 52.0$ | 1.4 | $5.4 \pm 2.5$ | 0.986 | 0.976 |
| `Na50_GCCN5` ($\varepsilon=0, M_g=5$) | 944.4 | $941.9 \pm 3.4$ | 6.5 | $8.9 \pm 2.2$ | 1.000 | 0.999 |
| `Na50_TGeom50` ($\varepsilon=50, \eta_E=1$) | 1828.3 | $1748.3 \pm 102.1$ | 3.5 | $9.7 \pm 2.5$ | 0.994 | 0.987 |
| `Na50_TFull50` ($\varepsilon=50$, WG09) | 1423.0 | $1341.4 \pm 31.2$ | 28.5 | $43.1 \pm 2.9$ | 0.999 | 0.999 |
| `Na50_Both` ($\varepsilon=50, M_g=5$) | 915.0 | $905.1 \pm 8.1$ | 29.5 | $52.3 \pm 7.9$ | 1.000 | 0.999 |
| `Na100_Ctrl` ($\varepsilon=0, M_g=0$) | 2606.9 | $2593.9 \pm 15.4$ | 0.2 | $0.2 \pm 0.0$ | 0.135 | 0.130 |
| `Na100_GCCN5` ($\varepsilon=0, M_g=5$) | 1060.3 | $1047.1 \pm 0.3$ | 5.5 | $4.5 \pm 0.0$ | 0.299 | 0.266 |
| `Na100_TFull100` ($\varepsilon=100, M_g=0$) | 2120.6 | $2176.6 \pm 22.4$ | 0.9 | $1.1 \pm 0.6$ | 0.633 | 0.625 |
| `Na100_Both` ($\varepsilon=100, M_g=5$) | 1018.2 | $1008.7 \pm 1.0$ | 6.4 | $6.0 \pm 0.7$ | 0.438 | 0.422 |

Across all 9 test cases, the two independent solvers agree within $0.3\text{–}5.7\%$ relative to Bin-SCE ($0.3\text{–}6.1\%$ relative to 0D SDM) on drizzle onset times $t_{q1}$, and within $0.05\text{–}3.6\%$ ($0.05\text{–}3.8\%$ relative to SDM) on final drizzle conversions $q_{r,\text{final}}$ across 8 of 9 cases, with a **$10.8\%$** discrepancy relative to Bin-SCE ($12.1\%$ relative to SDM; $0.299$ vs $0.266$, exact $0.2985$ vs $0.2663$) for `Na100_GCCN5`. Refining the Bin-SCE resolution across $N_{\text{bin}}=240 \to 480 \to 960$ (`exp5_revision_checks.json`) lowers `Na100_GCCN5` $q_{r,\text{final}}$ from $0.2985 \to 0.2859 \to 0.2765$ (with a minor dip to $0.2836$ at $N_{\text{bin}}=360$), shrinking the Bin-vs-SDM discrepancy against archived 0D SDM ($0.2663$) from $10.8\% \to 6.9\% \to 3.7\%$ and pointing to finite-bin Bott LFM broadening as the main source of the offset. Early threshold-crossing collector counts $N_{>25}(1200\,\text{s})$ show larger solver differences (up to $34\text{–}44\%$ relative to SDM [$51\text{–}77\%$ relative to Bin-SCE] on `Na50_TFull50`/`Na50_Both`, and factors of $2.7\text{–}3.8\times$ at low counts in `Na50_Ctrl`/`Na50_TGeom50`) where $r=25\,\mu\text{m}$ falls on the steep upper tail of the cloud peak.

---

## 4. Quantitative Results

### 4.1 7-Level Audit of Mifsud et al. (ACP 2026 Fig. 5) in 1D Column SDM

**Table 4a: Step-by-Step Kernel Hierarchy in the 1D 400 m Stratocumulus Column SDM ($N_{\text{SD}}=20{,}000, n_z=16, N_{\text{ens}}=5$, seeds 2000–2004, $D_{e,\text{dry}}=4\,\mu\text{m}$)**

| Cloud Regime | $M_{d>2}$ ($\mu\text{g\,m}^{-3}$) | Kernel Level | $\varepsilon$ ($\text{cm}^2\,\text{s}^{-3}$) | $R_{\text{acc}}$ (mm) | $t_{q1}$ (s) | $N_{>25}(1200\,\text{s})$ ($\text{L}^{-1}$) | $N_{>25,\text{peak}}$ ($\text{L}^{-1}$) | $q_{r,\text{final}}$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| Clean Thick Sc ($N_a=50$, LWP 385) | 0.0 | `1_Grav_Barr` | 0 | $0.1056 \pm 0.0132$ | $1682 \pm 91$ | $18.7 \pm 6.3$ | $160.3 \pm 20.4$ | 0.330 |
| | 0.0 | `2_Turb_Barr_eps50` | 50 | $0.1331 \pm 0.0093$ | $1541 \pm 42$ | $23.6 \pm 4.7$ | $150.4 \pm 15.8$ | 0.397 |
| | 0.0 | `3_Turb_Ayala_BarrFit` | 50 | $0.1165 \pm 0.0094$ | $1614 \pm 73$ | $17.1 \pm 3.2$ | $181.9 \pm 15.0$ | 0.371 |
| | 0.0 | `4_Grav_Hall` | 0 | $0.0714 \pm 0.0119$ | $1972 \pm 91$ | $5.2 \pm 2.2$ | $107.6 \pm 20.7$ | 0.229 |
| | 0.0 | `5_Turb_Ayala_Hall50` | 50 | $0.0883 \pm 0.0102$ | $1776 \pm 80$ | $12.1 \pm 4.2$ | $96.7 \pm 15.0$ | 0.266 |
| | 0.0 | `6_Turb_FullWG` | 50 | $0.1841 \pm 0.0047$ | $1272 \pm 17$ | $60.2 \pm 7.2$ | $290.8 \pm 15.8$ | 0.542 |
| | 0.0 | `7_Turb_FullWG_sqrt50` | 50 | $0.2022 \pm 0.0051$ | $1175 \pm 16$ | $93.1 \pm 6.4$ | $358.4 \pm 14.7$ | 0.589 |
| Clean Thick Sc | 10.0 | `1_Grav_Barr` | 0 | $0.1264 \pm 0.0115$ | $941 \pm 4$ | $23.0 \pm 2.6$ | $150.7 \pm 21.1$ | 0.379 |
| | 10.0 | `2_Turb_Barr_eps50` | 50 | $0.1388 \pm 0.0149$ | $891 \pm 13$ | $23.5 \pm 3.9$ | $152.5 \pm 29.1$ | 0.408 |
| | 10.0 | `4_Grav_Hall` | 0 | $0.0761 \pm 0.0141$ | $990 \pm 7$ | $9.6 \pm 1.8$ | $100.7 \pm 7.1$ | 0.248 |
| | 10.0 | `5_Turb_Ayala_Hall50` | 50 | $0.1050 \pm 0.0094$ | $961 \pm 7$ | $12.4 \pm 2.8$ | $104.1 \pm 4.7$ | 0.310 |
| | 10.0 | `6_Turb_FullWG` | 50 | $0.1905 \pm 0.0037$ | $917 \pm 9$ | $70.7 \pm 7.7$ | $276.4 \pm 18.0$ | 0.548 |
| Moderate Thick Sc ($N_a=100$, LWP 385) | 0.0 | `1_Grav_Barr` | 0 | $0.0036 \pm 0.0011$ | $3209 \pm 48$ | $0.2 \pm 0.0$ | $14.4 \pm 2.3$ | 0.012 |
| | 0.0 | `2_Turb_Barr_eps50` | 50 | $0.0022 \pm 0.0004$ | $3472 \pm 98$ | $0.2 \pm 0.0$ | $12.6 \pm 2.9$ | 0.010 |
| | 0.0 | `4_Grav_Hall` | 0 | $0.0063 \pm 0.0025$ | $2966 \pm 220$ | $0.3 \pm 0.1$ | $20.3 \pm 3.6$ | 0.020 |
| | 0.0 | `5_Turb_Ayala_Hall50` | 50 | $0.0066 \pm 0.0023$ | $2985 \pm 155$ | $0.3 \pm 0.1$ | $35.4 \pm 11.2$ | 0.028 |
| | 0.0 | `6_Turb_FullWG` | 50 | $0.0265 \pm 0.0065$ | $2472 \pm 121$ | $2.9 \pm 2.6$ | $109.4 \pm 10.8$ | 0.106 |
| | 0.0 | `7_Turb_FullWG_sqrt50` | 50 | $0.0377 \pm 0.0084$ | $2458 \pm 98$ | $0.6 \pm 0.2$ | $153.7 \pm 26.6$ | 0.147 |
| Moderate Thick Sc | 10.0 | `4_Grav_Hall` | 0 | $0.0129 \pm 0.0018$ | $1206 \pm 5$ | $5.0 \pm 0.0$ | $25.4 \pm 4.3$ | 0.038 |
| | 10.0 | `5_Turb_Ayala_Hall50` | 50 | $0.0136 \pm 0.0024$ | $1172 \pm 3$ | $5.0 \pm 0.1$ | $31.1 \pm 7.2$ | 0.044 |
| | 10.0 | `6_Turb_FullWG` | 50 | $0.0333 \pm 0.0045$ | $1150 \pm 3$ | $5.3 \pm 0.2$ | $109.2 \pm 8.6$ | 0.116 |
| Thin Low-LWP Sc ($N_a=50$, LWP 100) | 0.0 | `4_Grav_Hall` / `6_Turb_FullWG` | 0 / 50 | $0.0000 / 0.0000$ | $>3600 / >3600$ | $0.0 / 0.0$ | $0.02 / 0.03$ | $0.000 / 0.000$ |
| | 10.0 | `4_Grav_Hall` / `6_Turb_FullWG` | 0 / 50 | $0.0008 / 0.0009$ | $>3600 / >3600$ | $4.5 / 4.5$ | $5.04 / 5.06$ | $0.009 / 0.010$ |

Two critical features emerge directly from Table 4a before testing equal-size sensitivity:
1. **Without turbulent collision-efficiency enhancement (`5_Turb_Ayala_Hall50`), turbulence does NOT surpass GCCN at $N_a = 100$** ($0.0066 \pm 0.0023$ vs $0.0129 \pm 0.0018\,\text{mm}$ for $10\,\mu\text{g\,m}^{-3}$ GCCN) and is statistically indistinguishable from both GCCN ($0.0761 \pm 0.0141\,\text{mm}$) and the no-GCCN control ($0.0714 \pm 0.0119\,\text{mm}$) at $N_a = 50$ ($0.0883 \pm 0.0102\,\text{mm}$).
2. **At $N_a = 50$, $10\,\mu\text{g\,m}^{-3}$ GCCN does not produce a statistically distinguishable 1 h rainfall increase over the no-GCCN control** ($0.0761 \pm 0.0141$ vs $0.0714 \pm 0.0119\,\text{mm}$ at $n=5$, Welch $t = +0.26, p = 0.80$; confirmed at $n=15$ below: $0.0684 \pm 0.0069$ vs $0.0683 \pm 0.0052\,\text{mm}$, $p = 0.992$), even though it halves drizzle onset time $t_{q1}$ ($1972 \to 990\,\text{s}$).

*(Note on Table 4a–4b onset times: in `Moderate_Thick_Sc` at $M_g=0$, weak/control realizations do not always reach $q_r \ge 1\%$ within 1 h—e.g., `4_Grav_Hall` crosses in $3/5$ runs on seeds 2000–2004 and $10/15$ on seeds 2000–2014, `5_Turb_Ayala_Hall50` in $4/5$ and $10/15$, and `Pinsky_Sc_eps50` in $4/5$ and $12/15$—so Table 4a–4b $t_{q1}$ means are conditional on crossing realizations. Factorial onset contrasts in Table 6 flag all cells with non-crossings and apply a common 1 h restriction $\tilde{t}_{q1} = \min(t_{q1}, 3600\,\text{s})$.)*

### 4.2 Equal-Size ($a_2/a_1 \in (0.9, 1.0]$) Sensitivity, 1D Hall–Pinsky–Khain Schemes & $n=15$ Precision Check

To determine how much the `6_Turb_FullWG` 1D rainfall increase depends on the equal-size ($a_2/a_1 = 1$) row of Wang & Grabowski (2009) Table 1—where $\eta_E$ jumps from $1.57$ ($a_2/a_1 = 0.9$) to $20.3$ ($a_2/a_1 = 1.0$) at $10\text{–}20\,\mu\text{m}, \varepsilon = 100\,\text{cm}^2\,\text{s}^{-3}$—and how independent Hall–Pinsky–Khain tables behave directly in the 1D column SDM, we ran Experiment 4 (`exp4_eqsize_and_1d_schemes.csv`, `exp4_headline_n15_summary.csv`, `exp4_diagnostics.json`).

**Physical origin of the sensitivity (`exp4_diagnostics.json`):** Immediately after the 800 s adiabatic lifting phase ($t = 860\,\text{s}$, $M_{d>2} = 0$), the condensational droplet spectrum is very narrow:
- **Clean Thick Sc ($N_a=50$):** $r_{\text{mode}} = 16.6\,\mu\text{m}$, $\bar{r} = 16.70\,\mu\text{m}$, $\sigma_r = 0.40\,\mu\text{m}$ ($\sigma_r / \bar{r} = 0.024$). **$98.6\%$ of all droplet pairs** have $a_2/a_1 > 0.90$ ($78.9\%$ in $(0.98, 1.0]$, $19.0\%$ in $(0.95, 0.98]$). At $\varepsilon = 50\,\text{cm}^2\,\text{s}^{-3}$, the instantaneous total collision rate $R_{\text{tot}}$ is $1078\,\text{m}^{-3}\,\text{s}^{-1}$ under `Turb_Full_WG` ($84.3\%$ from $a_2/a_1 > 0.90$), compared with $309\,\text{m}^{-3}\,\text{s}^{-1}$ under `WG_cap09` ($3.49\times$ lower), $270\,\text{m}^{-3}\,\text{s}^{-1}$ under `Pinsky_Sc_eps50`, $266\,\text{m}^{-3}\,\text{s}^{-1}$ under `Turb_Ayala_Hall`, and $212\,\text{m}^{-3}\,\text{s}^{-1}$ under `Grav_Hall`.
- **Moderate Thick Sc ($N_a=100$):** $r_{\text{mode}} = 13.4\,\mu\text{m}$, $\bar{r} = 13.25\,\mu\text{m}$, $\sigma_r = 0.39\,\mu\text{m}$ ($\sigma_r / \bar{r} = 0.030$). **$97.8\%$ of all pairs** have $a_2/a_1 > 0.90$ ($47.3\%$ in $(0.98, 1.0]$, $48.1\%$ in $(0.95, 0.98]$). Under `Turb_Full_WG` ($\varepsilon=50$), $R_{\text{tot}} = 2459\,\text{m}^{-3}\,\text{s}^{-1}$ ($93.7\%$ from $a_2/a_1 > 0.90$, including **$71.6\%$ in the interpolated interior $a_2/a_1 \in (0.95, 0.98]$** where no WG09 table node exists), vs $921\,\text{m}^{-3}\,\text{s}^{-1}$ under `WG_narrow98` ($2.67\times$ lower despite retaining exact $\eta_E(1.0)=20.3$), $550\,\text{m}^{-3}\,\text{s}^{-1}$ under `WG_cap09` ($4.47\times$ lower), $481\,\text{m}^{-3}\,\text{s}^{-1}$ under `Pinsky_Sc_eps50`, and $445\,\text{m}^{-3}\,\text{s}^{-1}$ under `Turb_Ayala_Hall`. Similarly, replacing the equal-size row in `Turb_FullWG_sqrt` (`WG_sqrt_cap09`) cuts initial $R_{\text{tot}}$ by $4.33\times$ ($N_a=50$) and $5.55\times$ ($N_a=100$), confirming that the $\sqrt{\varepsilon}$ variant shares the exact same equal-size leverage.

**Table 4b: 1D Column SDM Sensitivity to Equal-Size ($a_2/a_1 \in (0.9, 1.0]$) Treatment & 1D Hall–Pinsky–Khain Tables ($M_{d>2} = 0$ Pure Turbulence vs. Pure $10\,\mu\text{g\,m}^{-3}$ GCCN; seeds 2000–2004, $n=5$)**

| Scheme (1D SDM, $N_{\text{SD}}=20\text{k}, n_z=16$) | $\varepsilon$ ($\text{cm}^2\,\text{s}^{-3}$) | $N_a=50$: $R_{\text{acc}}$ (mm) | $N_a=50$: $t_{q1}$ (s) | $N_a=50$: $N_{>25}(1200)$ ($\text{L}^{-1}$) | $N_a=100$: $R_{\text{acc}}$ (mm) | $N_a=100$: $t_{q1}$ (s) | $N_a=100$: $N_{>25,\text{peak}}$ ($\text{L}^{-1}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| *Reference: `4_Grav_Hall` ($M_g=0$, Control)* | 0 | $0.0714 \pm 0.0119$ | $1972 \pm 91$ | $5.2 \pm 2.2$ | $0.0063 \pm 0.0025$ | $2966 \pm 220$ | $20.3 \pm 3.6$ |
| *Reference: `4_Grav_Hall` ($M_g=10$, Pure GCCN)* | 0 | **$0.0761 \pm 0.0141$** | **$990 \pm 7$** | **$9.6 \pm 1.8$** | **$0.0129 \pm 0.0018$** | **$1206 \pm 5$** | **$25.4 \pm 4.3$** |
| *Reference: `Pinsky_Grav` ($M_g=0$ / $M_g=10$)* | 0 | $0.0696$ / $0.0735$ | $1876$ / $984$ | $5.9$ / $11.5$ | $0.0027$ / $0.0108$ | $3319$ / $1205$ | $12.9$ / $15.0$ |
| `5_Turb_Ayala_Hall50` ($\eta_E \equiv 1$, geom. only) | 50 | $0.0883 \pm 0.0102$ | $1776 \pm 80$ | $12.1 \pm 4.2$ | $0.0066 \pm 0.0023$ | $2985 \pm 155$ | $35.4 \pm 11.2$ |
| `Pinsky_Sc_grav` (native grav. sweep) | 0 | $0.0777 \pm 0.0136$ | $1862 \pm 78$ | $5.9 \pm 0.8$ | $0.0064 \pm 0.0043$ | $3102 \pm 268$ | $18.5 \pm 8.0$ |
| `Pinsky_Sc_eps10` (Hall–Pinsky Sc + Ayala) | 10 | $0.0734 \pm 0.0122$ | $1869 \pm 69$ | $5.1 \pm 1.5$ | $0.0074 \pm 0.0040$ | $3104 \pm 210$ | $28.1 \pm 7.7$ |
| `Pinsky_Sc_eps50` (Hall–Pinsky Sc + Ayala) | 50 | $0.0814 \pm 0.0115$ | $1801 \pm 86$ | $10.4 \pm 4.4$ | $0.0056 \pm 0.0014$ | $3053 \pm 45$ | $30.5 \pm 5.0$ |
| **`WG_cap09`** ($a_2/a_1=1$ row $\to 0.9$ row, linear $\varepsilon$) | 50 | **$0.1220 \pm 0.0129$** | **$1679 \pm 46$** | **$11.8 \pm 2.5$** | **$0.0075 \pm 0.0017$** | **$3103 \pm 76$** | **$32.6 \pm 6.9$** |
| **`WG_sqrt_cap09`** ($a_2/a_1=1$ row $\to 0.9$ row, $\sqrt{\varepsilon}$) | 50 | **$0.1177 \pm 0.0095$** | **$1551 \pm 69$** | **$20.9 \pm 4.0$** | **$0.0074 \pm 0.0025$** | **$3013 \pm 126$** | **$40.1 \pm 6.8$** |
| `WG_blend10` ($\alpha=0.10$, $\eta_E(1.0)=2.22$; $n=5$/$10$) | 50 | $0.1238 \pm 0.0088$ | $1667 \pm 89$ | $15.1 \pm 4.8$ | $0.0140 \pm 0.0024$ | $2717 \pm 87$ | $53.2 \pm 5.1$ |
| `WG_blend25` ($\alpha=0.25$, $\eta_E(1.0)=3.63$; $n=5$/$10$) | 50 | $0.1312 \pm 0.0047$ | $1539 \pm 39$ | $24.5 \pm 5.4$ | $0.0199 \pm 0.0071$ | $2750 \pm 111$ | $64.9 \pm 8.1$ |
| `WG_blend50` ($\alpha=0.50$, $\eta_E(1.0)=5.97$; $n=5$/$10$) | 50 | $0.1579 \pm 0.0091$ | $1417 \pm 21$ | $32.5 \pm 3.7$ | $0.0138 \pm 0.0019$ | $2702 \pm 56$ | $79.7 \pm 7.2$ |
| `WG_blend75` ($\alpha=0.75$, $\eta_E(1.0)=8.31$; $n=5$/$10$) | 50 | $0.1698 \pm 0.0089$ | $1297 \pm 51$ | $36.9 \pm 8.7$ | $0.0242 \pm 0.0043$ | $2516 \pm 73$ | $113.0 \pm 7.9$ |
| `WG_narrow98` (exact 20.3 on $[0.98, 1.0]$, `lut2048`) | 50 | $0.1320 \pm 0.0102$ | $1584 \pm 50$ | $16.3 \pm 3.7$ | $0.0191 \pm 0.0049$ | $2739 \pm 45$ | $68.4 \pm 9.6$ |
| `WG_narrow95` (exact 20.3 on $[0.95, 1.0]$, `lut2048`) | 50 | $0.1565 \pm 0.0069$ | $1410 \pm 45$ | $29.9 \pm 7.0$ | $0.0208 \pm 0.0055$ | $2661 \pm 80$ | $80.0 \pm 10.6$ |
| `WG_log_09_10` (exact 20.3, log-linear $[0.9, 1.0]$) | 50 | $0.1730 \pm 0.0047$ | $1289 \pm 27$ | $51.1 \pm 3.9$ | $0.0207 \pm 0.0047$ | $2658 \pm 98$ | $87.3 \pm 8.6$ |
| `6_Turb_FullWG` (baseline WG09 linear $[0.9, 1.0]$) | 50 | $0.1841 \pm 0.0047$ | $1272 \pm 17$ | $60.2 \pm 7.2$ | $0.0265 \pm 0.0065$ | $2472 \pm 121$ | $109.4 \pm 10.8$ |
| `7_Turb_FullWG_sqrt50` (baseline WG09 $\sqrt{\varepsilon}$) | 50 | $0.2022 \pm 0.0051$ | $1175 \pm 16$ | $93.1 \pm 6.4$ | $0.0377 \pm 0.0084$ | $2458 \pm 98$ | $153.7 \pm 26.6$ |
| `Pinsky_Cb_grav` (native grav. sweep) | 0 | $0.1653 \pm 0.0054$ | $1244 \pm 45$ | $75.6 \pm 11.6$ | $0.0572 \pm 0.0045$ | $2003 \pm 53$ | $268.3 \pm 23.4$ |
| `Pinsky_Cb_eps50` (Hall–Pinsky Cb + Ayala) | 50 | $0.1938 \pm 0.0083$ | $1186 \pm 27$ | $85.3 \pm 9.7$ | $0.0803 \pm 0.0082$ | $1860 \pm 63$ | $279.5 \pm 35.9$ |
| `Pinsky_Cb_eps100` (Hall–Pinsky Cb + Ayala) | 100 | $0.2051 \pm 0.0044$ | $1070 \pm 15$ | $137.2 \pm 14.8$ | $0.1037 \pm 0.0084$ | $1871 \pm 36$ | $316.4 \pm 18.8$ |

**Table 4c: Extended-Ensemble Statistical Precision Check ($n = 15$, seeds 2000–2014) for Core 1D Headline Comparisons (`exp4_headline_n15_summary.csv`)**

| Regime | Comparison (1D SDM, $n=15$) | Mean A (mm) | Mean B (mm) | Difference (mm) | Ratio A/B | Welch $t$ | Two-sided $p$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Clean Thick Sc ($N_a=50$) | `GCCN10` vs `Control` ($\varepsilon=0$) | $0.0684 \pm 0.0069$ | $0.0683 \pm 0.0052$ | $+0.0001 \pm 0.0087$ | $1.00\times$ | $+0.01$ | $0.992$ |
| | `Turb_Ayala_Hall50` vs `GCCN10` | $0.0823 \pm 0.0072$ | $0.0684 \pm 0.0069$ | $+0.0139 \pm 0.0100$ | $1.20\times$ | $+1.40$ | $0.173$ |
| | `Pinsky_Sc_eps50` vs `GCCN10` | $0.0857 \pm 0.0064$ | $0.0684 \pm 0.0069$ | $+0.0173 \pm 0.0094$ | $1.25\times$ | $+1.83$ | $0.077$ |
| | `WG_cap09` ($\varepsilon=50$) vs `GCCN10` | $0.1037 \pm 0.0075$ | $0.0684 \pm 0.0069$ | $+0.0353 \pm 0.0102$ | $1.52\times$ | $+3.46$ | $0.0018$ |
| | `Turb_FullWG` ($\varepsilon=50$) vs `GCCN10` | $0.1752 \pm 0.0045$ | $0.0684 \pm 0.0069$ | $+0.1068 \pm 0.0082$ | $2.56\times$ | $+12.97$ | $2.2\times 10^{-12}$ |
| | `Turb_FullWG` vs `WG_cap09` ($\varepsilon=50$) | $0.1752 \pm 0.0045$ | $0.1037 \pm 0.0075$ | $+0.0715 \pm 0.0088$ | $1.69\times$ | $+8.14$ | $3.3\times 10^{-8}$ |
| Moderate Thick Sc ($N_a=100$) | `GCCN10` vs `Control` ($\varepsilon=0$) | $0.0127 \pm 0.0009$ | $0.0042 \pm 0.0009$ | $+0.0085 \pm 0.0013$ | $3.01\times$ | $+6.66$ | $3.3\times 10^{-7}$ |
| | `Turb_Ayala_Hall50` vs `GCCN10` | $0.0081 \pm 0.0027$ | $0.0127 \pm 0.0009$ | $-0.0047 \pm 0.0029$ | $0.63\times$ | $-1.62$ | $0.123$ |
| | `Pinsky_Sc_eps50` vs `GCCN10` | $0.0052 \pm 0.0007$ | $0.0127 \pm 0.0009$ | $-0.0075 \pm 0.0011$ | $0.41\times$ | $-6.67$ | $3.5\times 10^{-7}$ |
| | `WG_cap09` ($\varepsilon=50$) vs `GCCN10` | $0.0090 \pm 0.0014$ | $0.0127 \pm 0.0009$ | $-0.0037 \pm 0.0016$ | $0.71\times$ | $-2.25$ | $0.0346$ |
| | `Turb_FullWG` ($\varepsilon=50$) vs `GCCN10` | $0.0304 \pm 0.0036$ | $0.0127 \pm 0.0009$ | $+0.0176 \pm 0.0037$ | $2.39\times$ | $+4.77$ | $0.00023$ |
| | `Turb_FullWG` vs `WG_cap09` ($\varepsilon=50$) | $0.0304 \pm 0.0036$ | $0.0090 \pm 0.0014$ | $+0.0214 \pm 0.0039$ | $3.37\times$ | $+5.52$ | $3.0\times 10^{-5}$ |

Tables 4b and 4c establish the exact conditional structure of the 1D thick-stratocumulus rainfall comparison:
- **At $N_a = 100\,\text{cm}^{-3}$:** Removing the $a_2/a_1=1.0$ jump (`WG_cap09` and `WG_sqrt_cap09`) cuts $\varepsilon=50$ turbulent rain by $3.4\text{–}5.1\times$ and **statistically reverses the ranking back to GCCN** ($0.0090 \pm 0.0014$ vs $0.0127 \pm 0.0009\,\text{mm}$ at $n=15$, $p=0.035$), aligning with both `Turb_Ayala_Hall50` ($0.0081 \pm 0.0027\,\text{mm}$) and 1D `Pinsky_Sc_eps50` ($0.0056 \pm 0.0014\,\text{mm}$). Because rare stochastic "lucky-droplet" realizations right-skew the weakly turbulent ensembles at $N_a=100$, the $n=15$ medians (`exp4_headline_n15_raw.csv`) separate even more sharply: `Control` $0.0028$, `Turb_Ayala_Hall50` $0.0039$, `WG_cap09` $0.0073$, `GCCN10` $0.0114$ (tight range $0.0102\text{–}0.0212\,\text{mm}$), and `Turb_FullWG` $0.0296\,\text{mm}$. Retaining exact $\eta_E(1.0)=20.3$ with log-linear or narrow ramps (`WG_log_09_10`, `WG_narrow95`, `WG_narrow98`) yields $0.0191\text{–}0.0208\,\text{mm}$, above GCCN ($0.0129\,\text{mm}$) but $22\text{–}28\%$ below linear `Turb_FullWG` ($0.0265\,\text{mm}$), while `Pinsky_Cb` sits much higher ($0.0803\,\text{mm}$).
- **At $N_a = 50\,\text{cm}^{-3}$:** Removing the equal-size jump (`WG_cap09`) reduces turbulent rain by $34\%$ ($n=5$: $0.1841 \to 0.1220\,\text{mm}$) to $41\%$ ($n=15$: $0.1752 \to 0.1037\,\text{mm}$), while `WG_narrow98` ($0.1320\,\text{mm}$) recovers only $16\%$ of the jump in continuous-radius SDM because linear interpolation spillover over $a_2/a_1 \in (0.90, 0.98]$ drives most of the `Turb_FullWG` enhancement. At $n=15$, `Turb_Ayala_Hall50` ($0.0823\,\text{mm}$) shows no statistically significant rain gain over either `GCCN10` ($0.0684\,\text{mm}, p=0.173$) or `Control` ($0.0683\,\text{mm}, p=0.128$), and `Pinsky_Sc_eps50` ($0.0857\,\text{mm}$; $0.0814\,\text{mm}$ at $n=5$) is statistically indistinguishable from `GCCN10` ($p=0.077$) and only marginally above `Control` ($p=0.046$).

### 4.3 Regime-Crossover Boundaries $\varepsilon_*(M_{d>2}; N_a, \text{LWP})$ Across Efficiency Schemes

**Table 5a: 0D Bin-SCE Regime-Crossover Dissipation Rate $\varepsilon_*$ ($\text{cm}^2\,\text{s}^{-3}$) Across Equal-Size and Efficiency Schemes at $N_{\text{bin}}=240$ (`exp3a_bin_maps.csv` & `exp4_bin_eqsize_maps.csv`; collector crossovers $\varepsilon_*^{N25(1200)}$ and onset-to-collector ratios are grid-dependent estimates—see note below)**

| Regime & $M_{d>2}$ ($\mu\text{g\,m}^{-3}$) | Scheme | $\varepsilon_*^{t_{q1}}$ | $\varepsilon_*^{N25(1200)}$ (grid-dep.) | Ratio $\varepsilon_*^{t_{q1}} / \varepsilon_*^{N25(1200)}$ (grid-dep.) | $\varepsilon_*^{q_f}$ |
|---|---|---:|---:|---:|---:|
| Clean Thick Sc ($N_a=50$), $M_g=0.5$ | `Turb_Full_WG` | 69.2 | 1.4 | $48.2\times$ | 62.1 |
| | `WG_log_09_10` / `WG_narrow98` | 71.9 / 76.7 | 1.7 / 2.4 | $41.4\times$ / $32.6\times$ | 66.4 / 71.7 |
| | `WG_cap09` / `WG_sqrt_cap09` | **228.6** / **228.6** | **5.7** / **2.7** | **$40.0\times$ / $84.5\times$** | **185.0** / **185.0** |
| | `Turb_Geom_Only` ($\eta_E\equiv 1$) | $>400$ | 7.3 | $>55\times$ | $>400$ |
| Clean Thick Sc ($N_a=50$), $M_g=3.0$ | `Turb_Full_WG` | 156.9 | 10.3 | $15.2\times$ | 160.1 |
| | `WG_log_09_10` / `WG_narrow98` | 159.9 / 167.4 | 11.3 / 13.0 | $14.1\times$ / $12.9\times$ | 162.5 / 170.3 |
| | `WG_cap09` / `WG_sqrt_cap09` | **$>400$** / **$>400$** | **45.5** / **36.3** | **$>8.8\times$ / $>11\times$** | **370.5** / **370.5** |
| | `Turb_Geom_Only` ($\eta_E\equiv 1$) | $>400$ | 86.5 | $>4.6\times$ | $>400$ |
| Clean Thick Sc ($N_a=50$), $M_g=10.0$ | `Turb_Full_WG` | 305.5 | 25.5 | $12.0\times$ | 269.2 |
| | `WG_log_09_10` / `WG_narrow98` | 312.0 / 323.2 | 27.0 / 29.3 | $11.6\times$ / $11.0\times$ | 278.0 / 291.2 |
| | `WG_cap09` / `WG_sqrt_cap09` | **$>400$** / **$>400$** | **106.5** / **106.5** | **$>3.8\times$** | **$>400$** |
| | `Turb_Geom_Only` ($\eta_E\equiv 1$) | $>400$ | 230.8 | $>1.7\times$ | $>400$ |
| Moderate Thick Sc ($N_a=100$), $M_g=3.0$ | `Turb_Full_WG` / `WG_narrow98` | $>400$ / $>400$ | 200.6 / 207.8 | — | 14.9 / 27.4 |
| | `WG_cap09` / `WG_sqrt_cap09` | $>400$ / $>400$ | $>400$ / $>400$ | — | **56.0** / **47.3** |
| | `Turb_Geom_Only` ($\eta_E\equiv 1$) | $>400$ | $>400$ | — | 123.0 |
| Moderate Thick Sc ($N_a=100$), $M_g=10.0$ | `Turb_Full_WG` / `WG_log_09_10` / `WG_narrow98` | $>400$ | 244.7 / 257.8 / 277.7 | — | 44.3 / 53.3 / 63.8 |
| | `WG_cap09` / `WG_sqrt_cap09` | $>400$ | $>400$ | — | **146.6** / **146.6** |
| | `Turb_Geom_Only` ($\eta_E\equiv 1$) | $>400$ | $>400$ | — | $>400$ |

*(Note on bin-grid dependence & discrete self-collection: In discrete-bin 0D Bin-SCE, diagonal self-collection $i=j$ samples $a_2/a_1 \equiv 1.000$ directly inside each bin, so `WG_log_09_10`, `WG_narrow95`, and `WG_narrow98` stay close to `Turb_Full_WG` in 0D while continuous-radius 1D SDM responds much more strongly to the ramp width across $[0.9, 1.0]$. Moreover, while onset crossovers $\varepsilon_*^{t_{q1}}$ change by only $1\text{–}4.4\%$ exact ($1.2\text{–}2.8\%$ grid-interpolated) upon doubling the bin count from $N_{\text{bin}}=240$ to $480$, the collector crossovers $\varepsilon_*^{N25(1200)}$ and onset-to-collector ratios in Table 5a are **$N_{\text{bin}}=240$ grid-dependent estimates** (`exp5_revision_checks.json`): at $N_a=50, M_g=10\,\mu\text{g\,m}^{-3}$ (`Turb_Full_WG`), doubling $N_{\text{bin}}$ from $240$ to $480$ shifts the exact continuous-$\varepsilon$ root $\varepsilon_*^{N25(1200)}$ from **$25.8$ to $20.1\,\text{cm}^2\,\text{s}^{-3}$** ($-22\%$; discrete $\varepsilon$-grid log-interpolation shifts from $25.5$ to $17.9\,\text{cm}^2\,\text{s}^{-3}$), while $\varepsilon_*^{t_{q1}}$ shifts only from $303.0$ to $305.7\,\text{cm}^2\,\text{s}^{-3}$ exact ($305.5 \to 309.0$ grid-interpolated), shifting the ratio from $11.7\times \to 15.2\times$ exact ($12.0\times \to 17.3\times$ grid-interpolated). Across $M_g = 0.5, 3.0, 10.0\,\mu\text{g\,m}^{-3}$ (`Turb_Full_WG`), exact roots shift $\varepsilon_*^{N25(1200)}$ from $1.72, 10.57, 25.85$ to $1.37, 7.62, 20.10\,\text{cm}^2\,\text{s}^{-3}$ (ratios $40.6\times, 14.8\times, 11.7\times \to 50.4\times, 21.4\times, 15.2\times$), and refining further to $N_{\text{bin}}=720$ at $M_g=10\,\mu\text{g\,m}^{-3}$ shifts exact $\varepsilon_*^{N25(1200)}$ to $17.4\,\text{cm}^2\,\text{s}^{-3}$ and exact $\varepsilon_*^{t_{q1}}$ to $324.8\,\text{cm}^2\,\text{s}^{-3}$ (ratio $18.6\times$); under `WG_cap09`, grid-interpolated $\varepsilon_*^{N25(1200)}$ shifts from $5.7, 45.5, 106.5$ to $5.2, 35.7, 99.1\,\text{cm}^2\,\text{s}^{-3}$ (exact $M_g=10$ root: $113.4 \to 99.5 \to 94.1\,\text{cm}^2\,\text{s}^{-3}$ across $N_{\text{bin}}=240, 480, 720$; $M_g=0.5$ ratio $40.0\times \to 45.0\times$); and on Moderate Sc ($N_a=100$, `Turb_Full_WG`), grid-interpolated $\varepsilon_*^{N25(1200)}$ shifts from $200.6, 244.7$ to $153.4, 228.8\,\text{cm}^2\,\text{s}^{-3}$ ($\varepsilon_*^{q_f}$: $14.9, 44.3 \to 9.2, 35.4\,\text{cm}^2\,\text{s}^{-3}$). Thus, the large onset-vs-collector decoupling in Clean Thick Sc persists—and widens—under grid refinement, while the numerical values in Table 5a are resolution-dependent estimates rather than grid-converged constants.)*

**Table 5b: 1D Column SDM Regime-Crossover Dissipation Rate $\varepsilon_*$ ($\text{cm}^2\,\text{s}^{-3}$) Across Efficiency Schemes (`exp3b_sdm1d_maps.csv` & `exp4_eqsize_and_1d_schemes.csv`)**

| Regime & $M_{d>2}$ ($\mu\text{g\,m}^{-3}$) | Scheme | 1D $\varepsilon_*^{t_{q1}}$ | 1D $\varepsilon_*^{N25(1200)}$ | 1D $\varepsilon_*^{\text{rain}}$ (log-interp / bracket) |
|---|---|---:|---:|:---:|
| Clean Thick Sc ($N_a=50$), $M_g=3.0$ | `Turb_Full_WG` | 14.6 | 5.2 | *ill-cond. (GCCN $\approx$ Ctrl)* |
| | `WG_cap09` | **112.6** | **62.4** | *ill-cond. (GCCN $\approx$ Ctrl)* |
| | `Turb_Ayala_Hall` ($\eta_E\equiv 1$) | 203.4 | 109.0 | *ill-cond. (GCCN $\approx$ Ctrl)* |
| Clean Thick Sc ($N_a=50$), $M_g=10.0$ | `Turb_Full_WG` | 110.9 | 1.5 | *ill-cond. (GCCN $\approx$ Ctrl)* |
| | `WG_cap09` | **$>400$** | **16.0** | *ill-cond. (GCCN $\approx$ Ctrl)* |
| | `Turb_Ayala_Hall` ($\eta_E\equiv 1$) | $>400$ | 5.4 | *ill-cond. (GCCN $\approx$ Ctrl)* |
| Moderate Thick Sc ($N_a=100$), $M_g=3.0$ | `Turb_Full_WG` | 27.7 | 26.7 | $<10$ *(GCCN $0.0054 \le$ Ctrl $0.0063$)* |
| | `WG_cap09` | **102.4** | **172.2** | $<10$ *(GCCN $0.0054 \le$ Ctrl $0.0063$)* |
| | `Turb_Ayala_Hall` ($\eta_E\equiv 1$) | $>400$ | $>400$ | $<10$ *(GCCN $0.0054 \le$ Ctrl $0.0063$)* |
| Moderate Thick Sc ($N_a=100$), $M_g=10.0$ | `Turb_Full_WG` | $>400$ | 123.5 | **14.4** (bracket $10\text{–}50$) |
| | `WG_cap09` | $>400$ | **$>400$** | **78.2** (bracket $50\text{–}100$) |
| | `Turb_Ayala_Hall` ($\eta_E\equiv 1$) | $>400$ | $>400$ | **268.2** (bracket $100\text{–}400$) |
| Polluted Thick Sc ($N_a=200$), $M_g=10.0$ | `Turb_Full_WG` | $>400$ | $>400$ | $\sim 150$ (bracket $50\text{–}400$) |
| | `WG_cap09` | $>400$ | $>400$ | **$>400$** ($0.0039$ vs $0.0059\,\text{mm}$) |
| Thin Low-LWP Sc ($\text{LWP}=100$), $M_g\ge 3.0$ | All tested schemes (incl. `WG_cap09`) | $>400$ | $>400$ | **$>400$** |

### 4.4 Exact $2\times 2$ Factorial Interaction Decompositions (0D Bin-SCE & 1D Column SDM)

**Table 6: Selected $2\times 2$ Interaction Decompositions $\Delta_{\text{int}} = Y(\varepsilon, M_g) - Y(\varepsilon, 0) - Y(0, M_g) + Y(0, 0)$ (using common 1 h restriction $\tilde{t}_{q1} = \min(t_{q1}, 3600\,\text{s})$ for all runs; rows affected by non-crossings are flagged with `†`/`‡`)**

| Solver, Regime & Scheme | $\varepsilon$ | $M_{d>2}$ | $\tilde{t}_{q1}$ ($\le 3600\,\text{s}$): $\Delta_{\text{turb}} / \Delta_{\text{GCCN}} / \Delta_{\text{int}}$ (s) | $N_{>25}(1200)$: $\Delta_{\text{turb}} / \Delta_{\text{GCCN}} / \Delta_{\text{int}}$ ($\text{L}^{-1}$) | Rain or $q_f$: $Y_{00}, Y_{10}, Y_{01}, Y_{11} \to \Delta_{\text{int}}$ | Regime Character |
|---|---:|---:|:---:|:---:|:---:|---|
| 1D-SDM Clean (`Turb_Full_WG`) | 50 | 10.0 | $-700 / -982 / \mathbf{+627}$ | $+55.0 / +4.4 / +6.0$ | $R$: $0.0714, 0.1841, 0.0761, 0.1905 \to +0.0017\,\text{mm}$ | Strong onset redundancy (5/5 all cells) |
| 1D-SDM Clean (`WG_cap09`) | 50 | 10.0 | $-293 / -982 / \mathbf{+256}$ | $+6.6 / +4.4 / +9.0$ | $R$: $0.0714, 0.1220, 0.0761, 0.1209 \to -0.0059\,\text{mm}$ | Onset redundancy persists (5/5 all cells) |
| 1D-SDM Clean (`Turb_Full_WG`) | 400 | 10.0 | $-1279 / -982 / \mathbf{+970}$ | $+821.5 / +4.4 / -36.6$ | $R$: $0.0714, 0.2917, 0.0761, 0.2929 \to -0.0035\,\text{mm}$ | Near-complete redundancy (5/5 all cells) |
| 1D-SDM Moderate (`Turb_Full_WG`)`†` | 100 | 0.5 | $-1104 / -98 / -68$`†` | $+1.2 / +0.2 / +1.3$ | $R$: $0.0063, 0.0595, 0.0071, 0.0729 \to \mathbf{+0.0127\,\text{mm}}$ | Positive rain synergy (+21%, $\mathcal{I}=+23.5\%$); $Y_{00}$ 3/5 crossed |
| 1D-SDM Moderate (`Turb_Full_WG`)`†` | 100 | 10.0 | $-1104 / -2013 / \mathbf{+1008}$`†` | $+1.2 / +4.7 / -0.4$ | $R$: $0.0063, 0.0595, 0.0129, 0.0787 \to \mathbf{+0.0126\,\text{mm}}$ | Onset redundancy + rain synergy (+19%); $Y_{00}$ 3/5 crossed |
| 1D-SDM Moderate (`WG_cap09`)`†` | 100 | 0.5 | $-511 / -98 / +10$`†` | $-0.0 / +0.2 / -0.0$ | $R$: $0.0063, 0.0159, 0.0071, 0.0228 \to +0.0062\,\text{mm}$ | Mild rain synergy (SEM $\sim 0.005\,\text{mm}$); $Y_{00}$ 3/5 crossed |
| 1D-SDM Moderate (`WG_cap09`)`†` | 100 | 10.0 | $-511 / -2013 / \mathbf{+421}$`†` | $-0.0 / +4.7 / -0.0$ | $R$: $0.0063, 0.0159, 0.0129, 0.0228 \to +0.0003\,\text{mm}$ | Onset redundancy; near-additive rain; $Y_{00}$ 3/5 crossed |
| 1D-SDM Thin (`Turb_Full_WG` / `WG_cap09`)`‡` | 400 | 10.0 | $0 / 0 / \mathbf{-1569}\ (\mathbf{-1528})$`‡` | $0.0 / +4.5 / +0.1$ | $R$: $0.0000, 0.0000, 0.0008, 0.0011 \to +0.0003\,\text{mm}$ | Threshold-crossing synergy ($Y_{11}=2031 / 2072\,\text{s}$; others 0/5) |
| 0D-Bin Clean (`Turb_Full_WG` / `WG_cap09`) | 400 | 10.0 | $\Delta_{\text{int}}: \mathbf{+1085}$ / $\mathbf{+853\,\text{s}}$ | $\Delta_{\text{int}}: \mathbf{-206.1}$ / $\mathbf{-37.5\,\text{L}^{-1}}$ | $q_f$: $\Delta_{\text{int}} = -0.014$ / $-0.014$ | Collector scavenging antagonism (uncensored) |
| 0D-Bin Moderate (`Turb_Full_WG` / `WG_cap09`) | 400 | 10.0 | $\Delta_{\text{int}}: \mathbf{+1100}$ / $\mathbf{+671\,\text{s}}$ | $\Delta_{\text{int}}: -4.2$ / $+0.2\,\text{L}^{-1}$ | $q_f$: $\Delta_{\text{int}} = \mathbf{-0.469}$ / $\mathbf{-0.473}$ | Cloud-depletion antagonism (uncensored) |
| 0D-Bin Polluted (`Turb_Full_WG`) | 100 | 0.1 | $-413 / -318 / \mathbf{-17.2}$ | $+0.04 / +0.11 / -0.00$ | $q_f$: $0.014, 0.041, 0.020, 0.049 \to +0.0025$ | Uncensored weak onset synergy exception ($\mathcal{I}=-0.024$) |
| 0D-Bin Thin (`Turb_Full_WG`)`‡` | 400 | 10.0 | $0 / -2144 / \mathbf{-246}$`‡` | $+0.0 / +7.9 / +0.5$ | $q_f$: $0.000, 0.000, 0.081, 0.159 \to \mathbf{+0.077}$ | Positive synergy ($2.0\times$); $Y_{00}, Y_{10}$ 0/1 crossed |

*(Non-crossing flags & onset-sign note: `†` In 1D-SDM `Moderate_Thick_Sc`, the gravitational control $Y_{00}$ reaches $q_r \ge 1\%$ within 1 h in only $3/5$ realizations [conditional mean $2966 \pm 220\,\text{s}$], whereas $Y_{10}, Y_{01}, Y_{11}$ cross in $5/5$ realizations. Applying the common 1 h restriction $\tilde{t}_{q1} = \min(t_{q1}, 3600\,\text{s})$ yields $\tilde{Y}_{00} = 3219\,\text{s}$ and eliminates the survivorship-bias artifact seen in conditional crossing-only differences [where $M_g=0.5$ gave spurious $\Delta_{\text{GCCN}}=+156\,\text{s}$ and $\Delta_{\text{int}}=-322\,\text{s}$ for `Turb_Full_WG`, $-244\,\text{s}$ for `WG_cap09`, and $M_g=10$ gave $+754\,\text{s}$ and $+167\,\text{s}$; under the 1 h restriction, $M_g=0.5$ contrasts $-68\,\text{s}$ and $+10\,\text{s}$ are small relative to the $n=5$ onset spread and indistinguishable from zero]. `‡` In Thin Low-LWP Sc, non-crossing cells [$0/5$ in 1D for $Y_{00}, Y_{10}, Y_{01}$; $0/1$ in 0D for $Y_{00}, Y_{10}$] are restricted to $3600\,\text{s}$ [$Y_{01}=1456\,\text{s}, Y_{11}=1210\,\text{s}$ in 0D]. In 0D Bin-SCE `core_map`, 138 of 144 uncensored pairs have $\Delta_{\text{int}}(t_{q1}) > 0$; the only 6 negative uncensored pairs occur in Polluted Thick Sc [$N_a=200\,\text{cm}^{-3}$] at trace GCCN $M_{d>2}=0.1\,\mu\text{g\,m}^{-3}$ and $\varepsilon \in \{1, 5, 10, 25, 50, 100\}\,\text{cm}^2\,\text{s}^{-3}$ [$\Delta_{\text{int}} = -0.47, -4.32, -5.59, -10.78, -15.81, -17.23\,\text{s}$; the $\varepsilon=100$ exception persists at $-20.84\,\text{s}$ when doubling $N_{\text{bin}}=240 \to 480$, `exp5_revision_checks.json`].)*

### 4.5 Sensitivity to 0D Pinsky Tables, $D_{e,\text{dry}}$, and $R_\lambda$
- **0D vs. 1D Hall–Pinsky–Khain behavior:** In 0D Bin-SCE ($M_g=0$), `Pinsky_Grav` $\to$ `Pinsky_Sc` ($\varepsilon=10$) $\to$ `Pinsky_Cb` ($\varepsilon=100$) shifts Clean Sc $t_{q1}$ from $2040.9 \to 1930.3 \to 1261.1\,\text{s}$ and $N_{>25}(1200)$ from $1.0 \to 2.1 \to 59.5\,\text{L}^{-1}$, and Moderate Sc $t_{q1}$ from $2608.3 \to 2566.0 \to 1917.9\,\text{s}$ ($q_f$: $0.114 \to 0.149 \to 0.686$). As shown in Table 4b, running these same tables directly in the 1D column SDM reveals a sharp split between `Pinsky_Sc` (weak stratocumulus efficiency table, closely matching `Turb_Ayala_Hall` and `WG_cap09` with no $N_a=100$ turbulent rain advantage) and `Pinsky_Cb` (strong convective efficiency table, matching or exceeding `Turb_Full_WG`). Thus, the Pinsky tables do **not** validate a single thick-stratocumulus ranking at $\varepsilon = 50\,\text{cm}^2\,\text{s}^{-3}$; rather, they independently mirror the wide sensitivity seen between `WG_cap09` and `Turb_Full_WG`.
- **Slope sweep ($D_{e,\text{dry}} \in [2, 8]\,\mu\text{m}$, Moderate Sc, $\varepsilon=0$, dry cutoff $D_{d,\max}=40\,\mu\text{m}$):**
  - *Fixed nominal input ($M_{d>2} = 5\,\mu\text{g\,m}^{-3}$ integrated on $[2\,\mu\text{m}, \infty)$ via Eq. 9, truncated at $D_{d,\max}=40\,\mu\text{m}$; `exp3a_bin_maps.csv`):* The dry GCCN mass actually retained below $40\,\mu\text{m}$ dry diameter across $D_{e,\text{dry}} = 2, 3, 4, 6, 8\,\mu\text{m}$ is **$5.000, 4.996, 4.948, 4.495, 3.675\,\mu\text{g\,m}^{-3}$** ($100.00\%, 99.92\%, 98.96\%, 89.91\%, 73.49\%$ of nominal input; numerical quadrature in `initialize_bin_aerosol_equilibrium`: $5.000, 4.996, 4.948, 4.497, 3.677\,\mu\text{g\,m}^{-3}$). Limited to this fixed nominal input, $t_{q1} = 1171, 1095, 1060, 1051, 1091\,\text{s}$ (within $\pm 5.4\%$ of the midpoint, where the slight upturn at $D_{e,\text{dry}} = 8\,\mu\text{m}$ reflects both the lower GCCN number concentration and the $26.5\%$ tail mass truncated above $40\,\mu\text{m}$), whereas $N_{>25}(1200) = 15.9, 9.2, 5.5, 2.5, 1.4\,\text{L}^{-1}$ ($11.4\times$) and $q_f = 0.474, 0.381, 0.299, 0.192, 0.143$ ($3.3\times$).
  - *Represented-mass-normalized check ($M_{\text{ret}}([2, 40]\,\mu\text{m}) = 5.0\,\mu\text{g\,m}^{-3}$; `exp5_revision_checks.json`):* Normalizing the represented GCCN dry mass below $40\,\mu\text{m}$ to $5.0\,\mu\text{g\,m}^{-3}$ at every $D_{e,\text{dry}}$ yields monotonically decreasing onset times $t_{q1} = 1171, 1095, 1058, 1029, 1019\,\text{s}$ ($-13.0\%$), while $N_{>25}(1200) = 15.9, 9.2, 5.6, 2.8, 1.8\,\text{L}^{-1}$ still falls **$8.8\times$** and $q_f = 0.474, 0.381, 0.300, 0.202, 0.159$ falls **$3.0\times$**, confirming that coarse-mode number concentration dominates collector abundance and conversion even at strictly constant represented dry mass below $40\,\mu\text{m}$ (both the $11.4\times$ nominal and $8.8\times$ normalized collector ratios change by $<2\%$ at $N_{\text{bin}}=480$: $11.5\times$ and $9.0\times$, `exp5_revision_checks.json`).
- **Taylor Reynolds number ($R_\lambda = 75 \to 200 \to 1000$, Moderate Sc, $M_g=0$, 0D Bin-SCE, `Turb_Full_WG`):** At $\varepsilon=50$, $t_{q1} = 2348 \to 2313 \to 2240\,\text{s}$ ($q_f = 0.430 \to 0.456 \to 0.500$); at $\varepsilon=400$, $t_{q1} = 1404 \to 1319 \to 1202\,\text{s}$ and $N_{>25}(1200) = 28.5 \to 44.6 \to 84.4\,\text{L}^{-1}$.

---

## 5. Scope, Caveats & Weakest Step

- **Scope:** All quantitative results apply strictly to idealized 0D adiabatic/kinematic parcels and 1D 400 m kinematic marine stratocumulus columns ($T=300\,\text{K}, p_0=1000\,\text{hPa}$, $\kappa=0.7$, single 800 s updraft ramp without downdraft recirculation, lateral entrainment mixing, or 3D supersaturation fluctuations).
- **Weakest step:** The largest microphysical uncertainty is the turbulent collision-efficiency enhancement $\eta_E(a_1, a_2/a_1, \varepsilon)$ for near-equal cloud droplets ($r = 10\text{–}20\,\mu\text{m}$, $a_2/a_1 \in (0.9, 1.0]$) at weak-to-moderate stratocumulus dissipation ($\varepsilon = 1\text{–}50\,\text{cm}^2\,\text{s}^{-3}$). Wang & Grabowski (2009) / Wyszogrodzki et al. (2013) Table 1 tabulates $\eta_E$ only at $\varepsilon = 100$ and $400\,\text{cm}^2\,\text{s}^{-3}$ on a coarse $\Delta(a_2/a_1) = 0.1$ ratio grid where $\eta_E$ jumps from $1.57$ ($a_2/a_1 = 0.9$) to $20.3$ ($a_2/a_1 = 1.0$). Both linear and $\sqrt{\varepsilon}$ WG09 variants share this same $a_2/a_1 = 1.0$ row. Because $>97\%$ of post-lifting stratocumulus droplet pairs lie in $a_2/a_1 > 0.90$, replacing that row (`WG_cap09`, `WG_sqrt_cap09`), omitting $\eta_E$ (`Turb_Ayala_Hall`), or using `Pinsky_Sc` vs. `Pinsky_Cb` changes 1D 1 h rain at $\varepsilon=50\,\text{cm}^2\,\text{s}^{-3}$ by factors of $2\text{–}5\times$ and reverses the turbulence-vs-GCCN ranking at $N_a = 100\,\text{cm}^{-3}$. Consequently, the thick-stratocumulus rainfall ranking at $\varepsilon = 50\,\text{cm}^2\,\text{s}^{-3}$ is **scheme-dependent rather than closed**; first-principles DNS collision efficiencies resolved finely across $a_2/a_1 \in [0.9, 1.0]$ at $\varepsilon = 1\text{–}50\,\text{cm}^2\,\text{s}^{-3}$ and cloud-scale $R_\lambda$, together with 3D turbulent vertical cycling, remain open.

---

## 6. Reproduction Instructions

All code, pre-parsed efficiency tables, raw simulation outputs, and post-processed metrics reside in the submission folder:
- Core code & tables: `kernels.py`, `solvers.py`, `efficiency_tables.npz`
- Drivers & analysis: `run_experiments.py`, `analyze_results.py`
- Archived outputs: `exp1_validation.json`, `exp2_acp2026_audit.csv`, `exp3a_bin_maps.csv`, `exp3b_sdm1d_maps.csv`, `exp4_eqsize_and_1d_schemes.csv`, `exp4_eqsize_blend_curve.csv`, `exp4_extended_checks.csv`, `exp4_headline_n15_raw.csv`, `exp4_headline_n15_summary.csv`, `exp4_bin_eqsize_maps.csv`, `exp4_diagnostics.json`, `exp5_revision_checks.json`, `summary_metrics.json`

**Reproduce targeted revision checks ($D_{e,\text{dry}}$ mass retention/normalization and $N_{\text{bin}}=240\text{–}960$ grid sensitivity; ~5 min on 2 CPU cores):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_experiments.py --revision-checks --workers 2 && \
OMP_NUM_THREADS=1 python3 analyze_results.py
```
**Reproduce all Experiment 4 sensitivity runs (equal-size variants, 1D Pinsky tables, $n=15$ headline ensemble, pair-ratio diagnostics; ~38 min on 2 CPU cores):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_experiments.py --exp4-only --workers 2 --n-ens 5 --n-ens-headline 15 && \
OMP_NUM_THREADS=1 python3 analyze_results.py
```
**Reproduce the full Experiment 1–5 suite (~85 min on 2 CPU cores):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_experiments.py --workers 2 --n-ens 5 --n-ens-headline 15 && \
OMP_NUM_THREADS=1 python3 analyze_results.py
```
**Fast offline regeneration of all summary tables & Welch $t$-tests from archived CSV/JSON files (<2 s):**
```bash
OMP_NUM_THREADS=1 python3 analyze_results.py
```

---

## 7. References

### Directly Opened Primary Scientific Papers
1. **Ayala, O., Rosa, B., & Wang, L.-P. (2008).** Effects of turbulence on the geometric collision rate of sedimenting droplets. Part 2. Theory and parameterization. *New Journal of Physics*, 10, 075016 (pp. 1–43; summary equations pp. 37–39 & Table 2). `https://iopscience.iop.org/article/10.1088/1367-2630/10/7/075016/pdf`
2. **Ayala, O., Rosa, B., Wang, L.-P., & Grabowski, W. W. (2008).** Effects of turbulence on the geometric collision rate of sedimenting droplets. Part 1. Results from direct numerical simulation. *New Journal of Physics*, 10, 075015 (Tables 5–8, pp. 17–20). `https://iopscience.iop.org/article/10.1088/1367-2630/10/7/075015/pdf`
3. **Wyszogrodzki, A. A., Grabowski, W. W., Wang, L.-P., & Ayala, O. (2013).** Turbulent collision–coalescence in maritime shallow convection. *Atmospheric Chemistry and Physics*, 13, 8471–8487 (Table 1 reproducing Wang & Grabowski 2009 $\eta_E$ and Sec. 2 interpolation, p. 8473). `https://acp.copernicus.org/articles/13/8471/2013/acp-13-8471-2013.pdf`
4. **Dziekan, P., & Pawlowska, H. (2017).** Stochastic coalescence in Lagrangian cloud microphysics. *Atmospheric Chemistry and Physics*, 17, 13509–13520. `https://acp.copernicus.org/articles/17/13509/2017/acp-17-13509-2017.pdf`
5. **Chen, S., Xue, L., & Yau, M.-K. (2020).** Impact of aerosols and turbulence on cloud droplet growth: an in-cloud seeding case study using a parcel–DNS approach. *Atmospheric Chemistry and Physics*, 20, 10111–10124. `https://acp.copernicus.org/articles/20/10111/2020/acp-20-10111-2020.pdf`
6. **Chandrakar, K. K., Morrison, H., Grabowski, W. W., & Lawson, R. P. (2024).** Are turbulence effects on droplet collision–coalescence a key to understanding observed rain formation in clouds? *Proceedings of the National Academy of Sciences*, 121(27), e2319664121 (`PMC11228503`). `https://pmc.ncbi.nlm.nih.gov/articles/PMC11228503/`
7. **Mifsud, K., Barr, J., Wood, R., et al. (2026).** Coarse-mode sea spray aerosols enhance warm rain formation in marine low clouds. *Atmospheric Chemistry and Physics*, 26, 14881–14903 (Sec. 2.4, Sec. 3.2, Fig. 5, Sec. 4 p. 14897). `https://acp.copernicus.org/articles/26/14881/2026/acp-26-14881-2026.pdf`

### Directly Accessed Open-Source Code & Lookup Tables
8. **Barr, J. (2026).** `SDM_GCCN` (`SDM_GCCN.py` and `K_Ayala.py`), model repository for Mifsud et al. (ACP 2026). `https://github.com/jbarr444/SDM_GCCN`
9. **`libcloudph++` (`igfuw/libcloudphxx`).** Peer-reviewed collision efficiency lookup tables (`hall_efficiencies.hpp` [Hall 1980], `hall_pinsky_1000mb_grav_efficiencies.hpp`, `hall_pinsky_stratocumulus_efficiencies.hpp`, `hall_pinsky_cumulonimbus_efficiencies.hpp` [Pinsky et al. 2001, 2008], `wang_collision_enhancement.hpp` [Wang & Grabowski 2009], `kernel_interpolation.hpp`, `kernels.hpp`, `particles_impl_init_kernel.ipp`). `https://github.com/igfuw/libcloudphxx`

### Classical Algorithm & Parameterization Attribution (Accessed via Opened Papers & Open-Source Tables Above; Not Directly Opened)
- Golovin (1963) analytic additive-kernel solution; Hall (1980) gravitational collision-efficiency matrix (via `libcloudph++` #9); Jacobson (1997) Moving-Center bin structure; Bott (1998) Linear Flux Method (via Wyszogrodzki et al. 2013 #3); Pinsky, Khain & Shapiro (2001, 2008) turbulent collision-efficiency tables (via `libcloudph++` #9); Shima et al. (2009) Super-Droplet Method (via Mifsud et al. 2026 #7 & Chandrakar et al. 2024 #6); Wang & Grabowski (2009) Table 1 & Seifert et al. (2010) $\varepsilon$-interpolation (printed verbatim in Wyszogrodzki et al. 2013 #3, p. 8473).
