# Total Misalignment Dark-Matter Relic Abundance and Dark-Gluon Decays in Explicit F-theory Axiverse Compactifications (PC-005762)

## Exact Scope and Main Findings

We construct a self-contained, smooth, compact, projective toric threefold pipeline (without `CYTools`) and compute the full Ramond–Ramond $C_4$ axion effective field theory (masses $m_a$, decay constants $f_a$, and non-Higgsable-cluster [NHC] gauge couplings $c_{\beta,a}$) across **66 explicit F-theory ensemble compactifications** (plus **18 convergence and parameter-sensitivity variants**):

- **Tree ensemble** (`n = 28`, 50/50 split of $\Delta_1^\circ$ and $\Delta_2^\circ$ from Halverson–Long–Sung `1706.02299`, height $\le 6$): $h^{1,1}(B_3) \in \{35, 50, 75, 100, 140, 180\}$ (1 per polytope at $h^{1,1}=35$, 3 per polytope at $h^{1,1}=50,75,100,140$, 1 per polytope at $h^{1,1}=180$).
- **Skeleton ensemble** (`n = 38`, random blowups of $\mathbb{P}^3$ enforcing $(0,0,0)\in\mathrm{int}(\mathcal{P}_{\mathcal{G}})$ per Taylor–Wang `1710.11235`): $h^{1,1}(B_3) \in \{10, 25, 45, 70, 100, 140, 180\}$ (6 per bin up to $140$, 2 at $180$).
- **K2 ensemble ($h^{1,1}\sim 10^4\text{--}181{,}200$):** *not* explicitly constructed (Wang's `2001.07258` seed fan and J. Moritz's non-weak-Fano `CYTools` extension are not publicly available). We provide a **separate scaling-model extrapolation** from the published `arXiv:2511.20458` Eqs. (4.1)–(4.4) fits for $h^{1,1} \in [35, 10^5]$, strictly distinguished from the direct-geometry results.

All 84 constructed geometries pass exact checks for unimodularity ($|\det(u_a,u_b,u_c)|=1$ on every 3-cone), primitivity, Euler formula ($F=2V-4, E=3V-6$), completeness (solid angle $4\pi$ to $<10^{-13}$), finite-distance Weierstrass bounds ($\mathrm{mult}_D(f,g)<(4,6)$, $\mathrm{mult}_C(f,g)<(8,12)$, $\mathrm{mult}_p(f,g)<(12,18)$), self-consistent triple intersection numbers $\kappa_{IJK}$, and `mpmath` Rayleigh-quotient accuracy (`max |Δlog10(m)| = 0.0e+00`, `max |H^T H - I| <= 2.66e-15`, achieved on `tree_D2_h180_s18020`, across mass hierarchies up to $>2\times 10^4$ decades).

### Headline Quantitative Results

1. **First-principles reproduction of `arXiv:2511.20458` Eqs. (4.1)–(4.4):** At the $\ell_2$ tip of the dual Coxeter stretched Kähler cone $\mathcal{K}_{c_2}$ (`tol = 1e-4`), our explicit Skeleton ensemble ($h^{1,1}\in[10,180]$, $n=38$) yields:
   - $\log_{10}(f_{\max}/M_{\rm Pl}) = -2.017\log_{10}h^{1,1} - 0.363$ ($R^2=0.912$; `2511.20458`: $-2.13, -0.26$),
   - $\log_{10}(f_{\rm med}/M_{\rm Pl}) = -2.222\log_{10}h^{1,1} - 0.559$ ($R^2=0.918$; `2511.20458`: $-2.16, -0.82$),
   - $\log_{10}(f_{\min}/M_{\rm Pl}) = -2.876\log_{10}h^{1,1} - 0.196$ ($R^2=0.915$; `2511.20458`: $-2.84, -0.33$),
   - $\log_{10}(m_s/M_{\rm Pl}) = -2.082\log_{10}h^{1,1} + 0.046$ ($R^2=0.928$; `2511.20458`: $-2.08, -0.07$).
   Combined Tree+Skeleton ($n=66$) gives slopes $-1.875, -2.124, -2.856, -2.105$. (Tree alone over the narrower interval $[35,180]$ exhibits larger scatter due to the $\Delta_1^\circ$ vs. $\Delta_2^\circ$ volume offset, with $R^2=0.28\text{--}0.51$.)

2. **Standard radiation domination (RD) massively overproduces cold DM — both without *and* with dark-gluon decays:** Summing all oscillating mass eigenstates ($3H_0 < m_a < m_s$) with uniform $\theta_{a,\rm ini}\in[-\pi,\pi]$ and exact SM $g_*(T), g_{*S}(T)$ evolution (including anharmonicity):
   - **No decays:** Median $\log_{10}(\Omega_{\rm tot} h^2) = +17.72 \to +16.46$ (Tree, $h^{1,1}=35\to 180$) and $+21.03 \to +15.79$ (Skeleton, $h^{1,1}=10\to 180$); **100% overproduction** ($\Omega_{\rm DM}^{\rm obs} h^2 = 0.120$, $\log_{10}\Omega_{\rm DM}^{\rm obs}h^2 = -0.921$), dominated by heavy PeV–GUT modes ($m_a \sim 10^{12}\text{--}10^{15}\,$GeV, $f_a \sim 10^{13}\text{--}10^{15}\,$GeV). Even small-angle Gaussian tuning ($\sigma_\theta = 0.01$) still gives $+10.8$ to $+16.2$.
   - **With NHC dark-gluon decays (`sym_to_ym`, $m_b > 2\Lambda_{\rm dark,\beta}$):** Weak-Fano base models ($\Delta_1^\circ, \Delta_2^\circ$ at $h^{1,1}=35$) have **0 NHCs**, so decays vanish. Once blowups turn on NHCs ($h^{1,1}\ge 45\text{--}50$, $30\text{--}123$ NHCs per geometry), fast decays ($\tau \sim 10^{-36}\text{--}10^{-10}\,$s) of heavy axions into $E_8, F_4, G_2, Sp(1)$ dark gluons reduce $\log_{10}(\Omega_{\rm surv} h^2)$ by **11–13 orders of magnitude**:
     - Tree: $+17.89 \to +6.78$ ($h^{1,1}=50$), $+17.11 \to +4.79$ ($100$), $+16.61 \to +4.18$ ($140$), $+16.46 \to +3.60$ ($180$).
     - Skeleton: $+21.03 \to +13.84$ ($10$), $+18.50 \to +6.81$ ($45$), $+16.73 \to +4.53$ ($100$), $+16.24 \to +4.69$ ($140$), $+15.79 \to +4.94$ ($180$).
     - **Why overproduction persists (99–100% of RD geometries):** Intermediate-mass eigenstates ($m_a \sim 1\text{--}10^8\,$eV, e.g. mode 33 of `tree_D1_h50_s5010` at $m=1.30\,$MeV, $f=6.33\times 10^{13}\,$GeV) have **open** decay channels yet lifetimes $\tau_b \propto m_b^{-3} c_{\beta,b}^{-2} \gg t_0$ ($\tau_{33} = 2.06\times 10^{21}\,$s), surviving untouched with $\Omega_{33} h^2 = 10^{6.53}$.
   - **Secondary dark-sector hazard in RD:** Heavy modes that *do* decay into dark gluons satisfy $t_{\rm osc} < \tau_b < t_{\rm CMB}$ with pre-decay $\rho_a(T_{\rm dec})/\rho_R(T_{\rm dec}) \gg 1$ and $\Lambda_{\rm dark} \sim 10^{11}\text{--}10^{14}\,\text{GeV} \gg T_0$, triggering **dark-sector reheating** (perturbative $\Delta N_{\rm eff}$ estimate reaches $10^{7}\text{--}10^{13}$, signaling breakdown of the SM-dominated RD assumption) and **23–83 modes/geometry** that could hadronize into overclosing dark glueballs.
   - **Insensitivity to confinement/threshold prescription:** Changing $2\Lambda_{\rm dark} \to 12\Lambda_{\rm dark}$ (glueball threshold), `sym_to_ym` $\to$ pure `sym` ($b_0=3c_2$), or pure `ym0` ($b_0=\frac{11}{3}c_2$) changes **bin medians** of $\log_{10}(\Omega_{\rm surv} h^2)$ by $\le 0.162\,$dex for $h^{1,1}\ge 45$ (`0.1615 dex` for `sym` at Tree $h^{1,1}=100$; `0.0000 dex` for `gb12` and `ym0`), while **individual geometries** shift by up to `0.2920 dex` (`gb12`/`ym0`, `skel_h140_s1403`: $6.6406\to 6.9326$) and `0.7001 dex` (`sym`, `tree_D2_h100_s10021`: $3.9188\to 3.2187$), because most surviving modes sit near the lifetime boundary $\tau_b \sim t_0$, far below the heavy modes sensitive to $\Lambda_{\rm dark}$.

3. **Viable cosmology × $h^{1,1}$ phase boundary (early matter domination + dark-gluon decays):**
   - **Decaying-inflaton EMD ($T_{\rm RH}$) + decays** opens a largely viable window where $\Omega_{\rm surv} h^2 \le 0.12$, $\Delta N_{\rm eff} < 0.28$, and `gb_ov = 0` hold for most geometries (note `gb_ov` only flags decaying modes with pre-decay $\Omega_a h^2 > 0.12$ and $\Lambda_{\rm dark} > T_0$, not sub-`0.12` modes decaying into confined dark sectors):
     - $T_{\rm RH} = 10^3\,$GeV: still $84\text{--}100\%$ overproduced across $h^{1,1}\in[10,180]$.
     - $T_{\rm RH} = 1\,$GeV: sharp transition around $h^{1,1}\approx 70\text{--}100$ (overproduction fraction drops from $0.91$ at S45 to $0.29$ at S180, and $0.70$ at T50 to $0.07$ at T180).
     - **$T_{\rm RH} = 0.1\,$GeV:** `T180` gives $\log_{10}\Omega_{\rm surv} h^2 = -3.23$ (`ov=0.00`, $\max\Delta N_{\rm eff}=10^{-2.041}=0.0091$, `gb_ov = 0`); `S180` gives $-2.15$ (`ov=0.00`, `gb_ov = 0`), though `skel_h180_s1801` mode 117 has a post-reheating decay at $T_{\rm dec}\approx 5.5\,$meV yielding $\Delta N_{\rm eff}=0.327$. Across all 28 geometries with $h^{1,1}\ge 100$, 12/28 exceed $\Delta N_{\rm eff}=0.28$ (range $\log_{10}\Delta N_{\rm eff}\in[-7.053, +2.204]$).
     - **$T_{\rm RH} = 0.01\,$GeV (just above BBN):** Across all **28** geometries with $h^{1,1} \ge 100$, `gb_ov = 0` holds for **28/28**, `frac_overprod_surv = 0` holds for **27/28** (`skel_h100_s1001` has `0.0033` = 1/300 MC draws), and $\Delta N_{\rm eff} < 0.28$ holds for **24/28** (all `T100`, `T180`, and `S180` satisfy $\Delta N_{\rm eff} \le 0.089$; `log10 Omega_surv h^2` bin medians: `T100: -3.25`, `T180: -4.19`, `S100: -2.95`, `S180: -3.12`). **Four** geometries (`4/28`) exhibit genuine **post-reheating** decays ($T_{\rm dec}\approx 1.8\text{--}7.5\,\text{meV} \ll T_{\rm RH}=10\,\text{MeV}$) that violate $\Delta N_{\rm eff} < 0.28$ despite $\Omega_{\rm surv} h^2 \ll 0.12$: `skel_h100_s1001` mode 67 ($\log_{10}\Delta N_{\rm eff}=+1.032$, $\Delta N_{\rm eff}=10.77$), `skel_h140_s1400` mode 98 ($+0.318$, $2.08$), `skel_h140_s1403` mode 96 ($+1.204$, $16.00$, $\Lambda_{\rm dark}\approx 0.64\,$MeV), and `tree_D2_h140_s14022` mode 98 ($-0.264$, $0.545$). Across all 28, $\max\log_{10}\Delta N_{\rm eff}\in[-8.053, +1.204]$.
   - **Kination** amplifies RD overproduction by $+9$ to $+19\,$dex (even with decays, $\log_{10}\Omega_{\rm surv} h^2 = +4.5\text{--}+27.3$).
   - **Inflationary cutoff $H_I \ge 10^7\,$GeV in RD** does *not* eliminate overproduction at $h^{1,1}\le 180$ ($\log_{10}\Omega_{\rm surv} h^2 = +3.6\text{--}+12.5$), because intermediate-mass modes with $m_a \ll 10^7\,$GeV dominate the surviving abundance.
   - **Scaling-model extrapolation (NOT direct geometry, `2511.20458` Eqs. 4.1–4.4, no decays, anti-correlated $(m,f)$):** Predicts $\log_{10}\Omega_{\rm tot} h^2 = +2.32$ in RD even at $h^{1,1} = 10^5$, while EMD becomes viable without decays at $T_{\rm RH}=1\,$TeV for $h^{1,1}\gtrsim 5{,}000$, at $T_{\rm RH}=1\,$GeV for $h^{1,1}\gtrsim 500$, and at $T_{\rm RH}=10\,$MeV for $h^{1,1}\gtrsim 60$ (before accounting for additional decay depletion).

---

## 1. Setup, Equations, and Subtle Corrections

### 1.1 Toric Threefolds and Dual Coxeter Stretched Kähler Cone
- **Tree ensemble** (`toric_ftheory.py`): Exact boundary lattice points of $\Delta_1^\circ = \mathrm{conv}\{(-1,-1,-1),(-1,-1,5),(-1,5,-1),(1,-1,-1)\}$ and $\Delta_2^\circ = \mathrm{conv}\{(-1,-1,-1),(-1,-1,11),(-1,2,-1),(1,-1,-1)\}$ (`1706.02299`, each giving 38 nonzero boundary points, $h^{1,1}=35$, verified reflexive with exact polar duals $\min\langle m,v\rangle = -1$). Regular unimodular star triangulations are constructed by outward radial bulging and verified ($|\det|=1$ for all 72 3-cones). Point blowups (face phase) followed by curve blowups (edge phase) preserve height $h_v = a+b+c \le 6$ (`2511.20458` App. A.2.1), guaranteeing no $(4,6)$ divisors, $(8,12)$ curves, or $(12,18)$ points. *(Sampling caveat: we sample uniformly among eligible height-$\le 6$ blowups at each step up to target $h^{1,1}$, rather than uniformly over all $4.19\times 10^7$ face trees and $82$ edge trees.)*
- **Skeleton ensemble:** Random curve/point blowups starting from $\mathbb{P}^3$ (`1710.11235`), accepting each candidate iff $(0,0,0) \in \mathrm{int}(\mathrm{conv}(\mathcal{G}'))$ where $\mathcal{G} = \{m\in\mathbb{Z}^3 : \langle m, u_\rho\rangle \ge -6\;\forall\rho\}$ (`2511.20458` App. A.2.2).
- **Intersection numbers & Mori cone:** Exact sparse computation directly from the smooth complete fan ($u_k+u_l+\alpha u_i+\beta u_j = 0$ on every 2-cone, linear-equivalence cross-check at every ray). Note: `det_comp` (index of the selected $N$-divisor prime toric $\mathbb{Q}$-basis in $H_4(B_3,\mathbb{Z})$) equals $\pm 1$ for 44/66 geometries and takes values in $\{2,3,4,6,8\}$ for the remaining 22 (consistent with `2511.20458` App. B.2.2).
- **Dual Coxeter stretched Kähler cone $\mathcal{K}_{c_2}$:** Cutting-plane outer approximation (`2511.20458` App. C.1) minimizing $\|t\|_2$ (CVXPY/CLARABEL; $\ell_1$ via SciPy HiGHS for sensitivity checks) subject to $\mathrm{vol}(C_\tau)\ge 1$ and $\mathrm{vol}(D_I)\ge c_2(G_I)$ with tolerance $\epsilon = 10^{-4}$ (100× tighter than `2511.20458`'s $\epsilon = 0.01$).
- **NHC detection & Table 3 correction:** Generic vanishing orders follow `2511.20458` Eqs. (A.42)–(A.45) and Table 2. For ambiguous Kodaira fibers (`IV`, `I_0^*`, `IV^*`), the baseline uses minimal non-split gauge groups (`Sp(1)`, `G_2`, `F_4`), and we explicitly test `max` (`SU(3)`, `SO(8)`, `E_6`) and `auto` (monomial-count heuristic). **Typo corrected from `2511.20458` Table 3:** the paper lists doubled real Lie algebra dimensions for $G_2$ (28), $SO(8)$ (56), $F_4$ (104), $E_6$ (156), $E_7$ (266), $E_8$ (496); we use the true dimensions ($14, 28, 52, 78, 133, 248$).

### 1.2 Axion EFT and High-Precision Hierarchical Diagonalization (`axion_eft.py`)
In reduced Planck units ($M_{\rm Pl} = 2.435\times 10^{18}\,$GeV), following `2511.20458` Eqs. (B.15), (B.33)–(B.40), (3.14)–(3.26):
$$(K_{(T)}^{-1})^{ab} = 2(\tau^a\tau^b - \mathcal{V}\kappa^{abc}t_c) = (LL^T)^{ab}, \qquad \hat\Lambda_a^4 = \frac{g_s^4}{128}\frac{8\pi W_0}{\mathcal{V}^2}\frac{\tau^a}{c_2(D_a)} e^{-2\pi\tau^a/c_2(D_a)},$$
$$M_{ab} = (2\pi)^2 (L^T \mathrm{diag}(\hat\Lambda_c^4) L)_{ab}, \qquad \mathrm{diag}(m_a^2) = H^T M H, \qquad f_a = \sqrt{\frac{m_a^2}{\lambda_{aaaa}}},$$
$$c_{\beta,a} = \frac{1}{M_{\rm Pl}\tau^\beta}(Q_{\rm all} L H)_{\beta a}, \qquad \alpha_\beta(m_s) = \frac{1}{\tau^\beta}, \qquad m_s = \frac{g_s M_{\rm Pl}}{\sqrt{4\pi\mathcal{V}}}, \qquad m_{3/2} = \frac{g_s^2 W_0 M_{\rm Pl}}{\sqrt{128}\,\mathcal{V}}.$$
Baseline uses `2511.20458`'s $g_s = 1, W_0 = 1$; we separately test $g_s\in\{0.1,0.3,1.0\}$ and $W_0\in\{10^{-6},10^{-3},1.0\}$.

Because $\hat\Lambda_a^4$ spans $10^2\text{--}10^{40{,}000}$ decades, standard fixed-precision `mp.eigh` fails whenever $2\log_{10}(m_{\max}/m_{\min}) > \mathrm{dps}$. Our hierarchical block-QR / Gram–Schmidt deflation in `mpmath` (`dps = 80`, `block_ratio = 18`) resets the scale at each block and zeroes deflated heavy rows in `LH_act` (justified because the true heavy-row coupling is $\mathcal{O}(\Lambda_a^4/\Lambda_{\rm heavy}^4)$, avoiding $10^{-\mathrm{dps}}\Lambda_{\rm heavy}^4$ noise). On `Skeleton h11=25` (328 decades in $m_a$), it agrees with brute-force `direct mp.eigh` at `dps = 800` to `max |Δlog10 m| = 0.0e+00`, `max |Δlog10 f| = 0.0e+00`, and `max |Δ|c|| / |c| = 2.54e-14` (`|c|>1e-10`).

### 1.3 Cosmology Evolution and Dark-Gluon Decays (`cosmology_dm.py`)
- **Constants:** $T_0=2.7255\,$K, $g_{*S,0}=3.909$, $s_0=2.221\times 10^{-38}\,\text{GeV}^3$, $\rho_{c,0}/(s_0 h^2)=3.646\times 10^{-9}\,\text{GeV}$, $H_0=1.438\times 10^{-33}\,$eV, $t_0=13.79\,$Gyr $=6.61\times 10^{41}\,\text{GeV}^{-1}$, $t_{\rm CMB}=3.8\times 10^5\,$yr, $\Omega_{\rm DM}^{\rm obs} h^2 = 0.120$.
- **SM $g_*(T), g_{*S}(T)$:** 30-knot PCHIP log-space spline covering $10^{-6}\text{--}10^{19}\,$GeV (standard QCD/EW thresholds).
- **Exact Klein–Gordon ODE:** Evolved in $u=\ln a$ with `DOP853` (`rtol=1e-9, atol=1e-11` for tables). Exact RD constant-$g_*$ check reproduces the Bessel constant $2\sqrt{2}\Gamma(5/4)^2/\pi = 0.7396688$ to $0.013\%$ at $x_{\rm end}=5000$. Fuzzy-DM benchmark ($m=10^{-22}\,$eV, $f=10^{17}\,$GeV, $\theta_i=1$) gives $\Omega h^2 = 0.0718$.
- **Non-standard cosmologies:**
  - *Decaying-inflaton EMD:* Two-stage coupled $(\rho_\phi, \rho_r, \theta, \theta')$ ODE (`Gamma = H_RD(T_RH)`). Matches analytic $\frac{9}{32} = 0.28125$ with calibrated $c_{\rm emd} = 0.2751$ (constant to 4 digits across $m\in[1,10^6]\,$GeV at $T_{\rm RH}=100\,$GeV; constant-$g_*$ check gives $0.2665$, a $3\%$ shift; rises to $0.414$ at $m=0.01\,$GeV, $T_{\rm RH}=1\,$GeV due to the QCD $g_*(T)$ drop). We take $\min(\Omega_{\rm RD}, \Omega_{\rm EMD})$ for the smooth transition across $m\sim 1.5 H_{\rm RH}$.
  - *Kination:* $H(T) = H_{\rm kin}(T/T_{\rm kin})^3$ ($s a^3 = \mathrm{const}$) above $T_{\rm kin}$, using scaling enhancement $(H_{\rm osc,RD}/H_{\rm kin})^{1/2}$ (exact kination Bessel-$J_0$ prefactor differs by $-0.15\,$dex, negligible relative to the $+9\text{--}+19\,$dex enhancement).
  - *Inflationary cutoff:* Modes with $m_a > 1.5 H_I$ are damped to $\theta_{\rm ini}=0$; EFT cutoff drops modes with $m_a \ge m_s$.
- **Dark-gluon confinement and decay widths:**
  - From $\mathcal{L}\supset -\frac{1}{4}G^a_{\mu\nu}G^{a\mu\nu} - \frac{1}{4} c_{\beta,b} \varphi^b G^a_{\mu\nu}\tilde{G}^{a\mu\nu}$ (`2511.20458` Eqs. 3.20, 3.23, and B.37):
    $$\Gamma(\varphi^b \to g_\beta g_\beta) = \dim_{\mathbb{R}}(G_\beta)\,\frac{c_{\beta,b}^2 m_b^3}{64\pi},$$
    open when $m_b > 2\Lambda_{\rm dark,\beta}$ (baseline) or $m_b > 12\Lambda_{\rm dark,\beta} \approx 2 m_{\rm gb}$ (`gb12`).
  - Confinement scales (`sym_to_ym` baseline): $\Lambda_{\rm SYM,\beta} = m_s \exp\!\left(-\frac{2\pi\tau^\beta}{3 c_2(G_\beta)}\right)$; if $m_{3/2} > \Lambda_{\rm SYM,\beta}$, gauginos decouple at $m_{3/2}$ and pure-YM running ($b_0=\frac{11}{3}c_2$) gives $\Lambda_{\rm dark,\beta} = \Lambda_{\rm SYM,\beta}^{9/11} m_{3/2}^{2/11}$. Also tested: pure `sym` and pure `ym0`.
  - Surviving fraction: $\Omega_{\rm surv} h^2 = \sum_a \Omega_a h^2 \exp(-t_0/\tau_a)$.
  - Perturbative $\Delta N_{\rm eff}$ diagnostic (for $t_{\rm osc}\le t_{\rm dec}\le t_0$): $\Delta N_{\rm eff} = \frac{4}{7} g_*(T_{\rm dec})\left(\frac{11 g_{*S,0}}{4 g_{*S}(T_{\rm dec})}\right)^{4/3} \frac{\rho_a(T_{\rm dec})}{\rho_R(T_{\rm dec})}$, evaluated using the median draw of $\log_{10}(\theta^2 f_{\rm anh})$ (`~4%` sensitivity relative to mean). When $\Delta N_{\rm eff}\gg 1$, it signals failure of the SM-dominated RD assumption (axion-driven EMD reheating the dark sector); in EMD with $T_{\rm dec}>T_{\rm RH}$, this uses the post-reheating diluted yield and serves as a conservative upper bound (further diluted if $\rho_a/\rho_\phi \ll 1$ at $T_{\rm dec}$). When $T_{\rm dec} < T_{\rm RH}$ (post-reheating decays in late-meV windows), it is a direct estimate.

---

## 2. Entry Points (Mode-by-Mode Benchmarks)

Full tables saved in `entry_point_delta1_35.csv` and `entry_point_tree50.csv`.

1. **`tree_D1_h35_s3510`** (weak-Fano $\Delta_1^\circ$, $h^{1,1}=35$, $\mathcal{V}=1.680\times 10^4$, $\log_{10}(m_s/M_{\rm Pl})=-2.662$, `n_nhc = 0`, `n_below_ms = 32`, `n_osc = 27`):
   - Single sample draw: $\Omega_{\rm tot} h^2 = 4.460\times 10^{19}$ (top mode 3: $m=10^{24.26}\,$eV, $f=10^{-3.26} M_{\rm Pl}$, $\tau=1.50$, $\log_{10}\Omega h^2 = 19.53$).
   - 1,000-draw MC (uniform $[-\pi,\pi]$, RD, no decays): median $\log_{10}(\Omega_{\rm tot} h^2) = 19.140$ (16–84%: $[18.800, 19.485]$).
2. **`tree_D1_h50_s5010`** (blown-up $\Delta_1^\circ$, $h^{1,1}=50$, $\mathcal{V}=2.658\times 10^5$, $\log_{10}(m_s/M_{\rm Pl})=-3.262$, `n_nhc = 38`: 11 $E_8$, 11 $F_4$, 10 $G_2$, 4 $Sp(1)$, 2 $SU(2)$):
   - 1,000-draw MC (RD, uniform): no-decay median $\log_{10}(\Omega_{\rm tot} h^2) = 18.754$ $\longrightarrow$ with decays **`6.758`** ($[6.001, 7.351]$; single draw $1.274\times 10^{19} \to 3.389\times 10^6$).
   - Representative hand-verified modes:
     - Mode 11 (decays rapidly): $m = 9.557\times 10^{14}\,$GeV, $f = 4.474\times 10^{14}\,$GeV, 38 open channels, dom. $F_4$ ($\tau_\beta=46.57, |c M_{\rm Pl}|=18.61, \log_{10}\Lambda/\text{GeV}=10.69$), $\Gamma_{\rm tot} = 2.577\times 10^{10}\,$GeV, $\tau = 2.554\times 10^{-35}\,$s ($> t_{\rm osc}\approx 6.9\times 10^{-40}\,$s, so it oscillates before decaying).
     - Mode 33 (top survivor): $m = 1.300\times 10^{-3}\,$GeV, $f = 6.327\times 10^{13}\,$GeV, 12 open channels, dom. $F_4$ ($\tau_\beta=403.18, |c M_{\rm Pl}|=1.300, \log_{10}\Lambda/\text{GeV}=-18.80$), $\Gamma_{\rm tot} = 3.195\times 10^{-46}\,$GeV, $\tau = 2.060\times 10^{21}\,$s $\gg t_0$, surviving with $\Omega_{33} h^2 = 10^{6.529}$.

---

## 3. Main Results Across Ensembles, $h^{1,1}$, and Cosmologies

### 3.1 Direct Explicit Geometries: RD Baseline (`n_mc = 300`/geom, medians across bins)

| Ens. | $h^{1,1}$ | $n_{\rm g}$ | $\langle n_{\rm NHC}\rangle$ | $\langle\log_{10}\frac{f_{\rm med}}{M_{\rm Pl}}\rangle$ | $\langle\log_{10}\frac{m_s}{M_{\rm Pl}}\rangle$ | $\log_{10}\Omega_{\rm nodec}h^2$ | $\log_{10}\Omega_{\rm surv}h^2$ | $f_{\rm ov}^{\rm surv}$ | $\max\log_{10}\Delta N_{\rm eff}$ | $\langle n_{\rm gb}^{\rm ov}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skel | 10 | 6 | 2.8 | -2.68 | -1.97 | +21.03 | +13.84 | 0.99 | +12.7 | 6.7 |
| Skel | 25 | 6 | 14.8 | -3.81 | -2.98 | +18.68 | +7.00 | 1.00 | +11.9 | 10.7 |
| Skel | 45 | 6 | 31.0 | -4.28 | -3.39 | +18.50 | +6.81 | 1.00 | +12.0 | 20.3 |
| Skel | 70 | 6 | 52.3 | -4.60 | -3.74 | +17.62 | +5.90 | 1.00 | +10.9 | 28.7 |
| Skel | 100 | 6 | 73.2 | -5.04 | -4.18 | +16.73 | +4.53 | 1.00 | +11.2 | 39.5 |
| Skel | 140 | 6 | 91.5 | -5.29 | -4.40 | +16.24 | +4.69 | 1.00 | +11.0 | 54.0 |
| Skel | 180 | 2 | 114.0 | -5.49 | -4.58 | +15.79 | +4.94 | 1.00 | +8.7 | 73.0 |
| Tree | 35 | 2 | 0.0 | -3.99 | -3.09 | +17.72 | +17.72 | 1.00 | — | 0.0 |
| Tree | 50 | 6 | 37.0 | -4.68 | -3.59 | +17.89 | +6.78 | 1.00 | +12.3 | 23.0 |
| Tree | 75 | 6 | 59.8 | -4.98 | -4.03 | +17.10 | +5.27 | 1.00 | +10.3 | 29.5 |
| Tree | 100 | 6 | 75.7 | -4.98 | -4.21 | +17.11 | +4.79 | 1.00 | +9.2 | 41.3 |
| Tree | 140 | 6 | 97.3 | -5.16 | -4.45 | +16.61 | +4.18 | 0.99 | +10.0 | 60.7 |
| Tree | 180 | 2 | 109.0 | -5.23 | -4.60 | +16.46 | +3.60 | 1.00 | +7.2 | 83.0 |

### 3.2 Cosmology and Initial-Misalignment Phase Table (`log10(Omega_surv h^2) (frac_overprod_surv)`)

| Scenario | S45 | S100 | S180 | T50 | T100 | T180 |
|---|---:|---:|---:|---:|---:|---:|
| `RD_uniform` | +6.8 (1.00) | +4.5 (1.00) | +4.9 (1.00) | +6.8 (1.00) | +4.8 (1.00) | +3.6 (1.00) |
| `RD_basis_uniform` | +7.2 (1.00) | +5.0 (1.00) | +6.2 (1.00) | +7.6 (1.00) | +6.2 (1.00) | +5.4 (1.00) |
| `RD_gauss_0.1` | +3.9 (1.00) | +1.7 (0.99) | +2.1 (1.00) | +3.9 (1.00) | +1.9 (0.99) | +0.8 (0.92) |
| `RD_gauss_0.01` | +1.9 (1.00) | -0.3 (0.68) | +0.1 (0.97) | +1.9 (0.93) | -0.1 (0.63) | -1.2 (0.42) |
| `RD_hilltop` ($0.99\pi$) | +8.0 (1.00) | +5.7 (1.00) | +6.0 (1.00) | +8.1 (1.00) | +6.0 (1.00) | +4.9 (1.00) |
| `RD_HI_1e7` GeV | +6.8 (1.00) | +4.5 (1.00) | +4.9 (1.00) | +6.8 (1.00) | +4.8 (1.00) | +3.6 (1.00) |
| `EMD_1e3GeV` | +3.5 (1.00) | +1.8 (1.00) | +1.7 (1.00) | +2.6 (1.00) | +1.6 (1.00) | +0.5 (0.84) |
| `EMD_10GeV` | +1.6 (0.98) | -0.1 (0.90) | -0.2 (0.97) | +0.9 (0.96) | -0.4 (0.75) | -1.3 (0.48) |
| `EMD_1GeV` | +0.6 (0.91) | -1.1 (0.47) | -1.2 (0.29) | -0.1 (0.70) | -1.4 (0.36) | -2.2 (0.07) |
| `EMD_0.1GeV` | -0.4 (0.73) | -2.1 (0.20) | -2.2 (0.00) | -0.9 (0.50) | -2.3 (0.09) | -3.2 (0.00) |
| `EMD_0.01GeV` | -1.3 (0.21) | -3.0 (0.00) | -3.1 (0.00) | -1.9 (0.14) | -3.3 (0.00) | -4.2 (0.00) |
| `Kin_1e3GeV` | +10.4 (1.00) | +8.0 (1.00) | +9.1 (1.00) | +11.0 (1.00) | +8.7 (1.00) | +7.5 (1.00) |
| `Kin_0.01GeV` | +15.6 (1.00) | +13.3 (1.00) | +14.4 (1.00) | +16.3 (1.00) | +14.0 (1.00) | +12.7 (1.00) |

In `EMD_0.01GeV` across all 28 geometries with $h^{1,1}\ge 100$, `gb_ov = 0` holds for 28/28 (noting `gb_ov` only flags modes with pre-decay $\Omega_a h^2 > 0.12$ decaying into sectors with $\Lambda_{\rm dark} > T_0$, not sub-`0.12` modes), `frac_overprod_surv = 0` holds for 27/28 (`skel_h100_s1001` has `0.0033` = 1/300 draws), and $\Delta N_{\rm eff} < 0.28$ holds for 24/28 (all `T100`, `T180`, and `S180` satisfy $\Delta N_{\rm eff}\le 0.089$, while 4/28 — `tree_D2_h140_s14022`, `skel_h100_s1001`, `skel_h140_s1400`, `skel_h140_s1403` — have post-reheating decays at $T_{\rm dec}\approx 1.8\text{--}7.5\,$meV yielding $\log_{10}\Delta N_{\rm eff}\in[-0.264, +1.204]$; overall range $[-8.053, +1.204]$). In `EMD_0.1GeV`, `T180` gives `ov = 0.00`, `gb_ov = 0`, $\max\log_{10}\Delta N_{\rm eff}=-2.041$ ($\Delta N_{\rm eff}\le 0.0091$), whereas `skel_h180_s1801` mode 117 has a post-reheating decay at $T_{\rm dec}\approx 5.5\,$meV giving $\Delta N_{\rm eff}=0.327$. *(Note: `RD_basis_uniform` clips $|\varphi^a/f_a|$ to $0.9999\pi$ to suppress unphysical multi-winding spikes when projecting from the prime-toric fundamental domain; full table in `dm_scan_results.csv`.)*

### 3.3 Sensitivity to Kähler Tip, Fiber Monodromy, $g_s$, and $W_0$ (`variant_sensitivity.csv`)
On `tree_D1_h50_s5010` in `RD_uniform`:
- `l2` vs `l1` tip: $\log_{10}\Omega_{\rm nodec} = 18.771$ vs $18.763$; $\log_{10}\Omega_{\rm surv} = 6.726$ vs $5.072$ (1.65 dex shift from a single mode near $\tau_b\sim t_0$).
- `fiber_choice` (`min` / `auto` / `max`): `nodec` $= 18.771 / 18.536 / 18.560$; `surv` $= 6.726 / 5.177 / 5.106$.
- $g_s = 1.0 \to 0.3 \to 0.1$ ($W_0=1$): `nodec` shifts $18.771 \to 18.361 \to 17.884$ ($\propto g_s$ via $m_a^{1/2}$); `surv` shifts non-monotonically ($6.726 \to 6.203 \to 5.726$, and with $W_0=10^{-3}, g_s=0.1$ rises to $7.575$ because a mode near $\tau_b\sim t_0$ becomes longer-lived as $m_b$ drops!).
- $W_0 = 1.0 \to 10^{-3} \to 10^{-6}$ ($g_s=1$): `nodec` shifts $18.771 \to 18.134 \to 17.384$; `surv` shifts $6.726 \to 5.976 \to 7.113$.

### 3.4 Scaling-Model Extrapolation to $h^{1,1}=10^5$ (**NOT Direct Geometry**, `scaling_extrapolation.csv`)
Using `2511.20458` Eqs. (4.1)–(4.4) with anti-correlated $(m,f)$ quantiles (no decays):
- **RD:** $h^{1,1}=500$: $+12.18$; $10^3$: $+10.89$; $10^4$: $+6.61$; $10^5$: $+2.32$ (still overproduced without decays!).
- **EMD ($T_{\rm RH}=1\,$TeV):** crosses $\Omega h^2 = 0.12$ between $h^{1,1}=10^3$ ($+0.69$) and $h^{1,1}=3{,}000$ ($-0.88$, barely above $-0.92$, safe by $5{,}000$: $-1.60$).
- **EMD ($T_{\rm RH}=1\,$GeV):** safe for $h^{1,1}\gtrsim 500$ ($-1.31$).
- **EMD ($T_{\rm RH}=10\,$MeV):** safe for $h^{1,1}\gtrsim 60$ ($-0.27$ vs $h^{1,1}=35$: $+0.51$).

---

## 4. Convergence and Verification Checks (`convergence_checks.json`)

| Check | Refinement Ladder | Result |
|---|---|---|
| Pure-RD Bessel constant | $x_{\rm end} = 200, 1000, 5000$ | `0.7423744, 0.7394494, 0.7397675` (exact `0.7396688`, err `0.013%`) |
| SM $g_*(T)$ RD yield spline | `n_grid=80` vs `160` | max diff `0.0075 dex` |
| Spline vs direct nonlinear SM ODE | modes 11, 33, 35, 37 of `tree_D1_h50` | diff `+0.0022, +0.0025, +0.0025, +0.0101 dex` |
| Anharmonicity table | `n_pts=60` vs `120` | max diff `0.0169` (near $\pi$) |
| `mpmath` `dps` (`conv_skel25`) | `60, 120, 200` (and `direct 800`) | `max|Δlog10 m| <= 3.6e-15`, `max|Δlog10 f| <= 4.0e-15` |
| `block_ratio` (`conv_skel25`) | `12, 18, 30` | `max|Δlog10 m| <= 3.6e-15`, `max|Δlog10 f| <= 4.0e-15` |
| Tip tolerance (`conv_skel25`) | `1e-2` vs `1e-4` vs `1e-6` | `tol=1e-2` gives `Δm=3.08 dex`, `ΔΩ_surv=0.27 dex`; `1e-6` vs `1e-4` gives `Δm=0.032 dex`, `Δf=0.0012 dex`, `ΔΩ_nodec=0.0002 dex`, `ΔΩ_surv=0.0022 dex` |
| MC draws (`tree_D1_h50`) | `100, 300, 1000, 3000` | `nodec`: `18.716, 18.756, 18.754, 18.760`; `surv`: `6.660, 6.704, 6.758, 6.749` |
| Coupled vs decoupled 2-mode nonlinear cosine ODE | `skel_h10_s100` closest pair (`Δlog10 m = 0.405`, $\theta_i=(1.8,-1.5)$, 3 cosine terms) | $\rho_{\rm coupled}/\rho_{\rm dec} = 1.1168$ (`11.7%` diff) |
| Quality audit (all 84 cached geoms) | smoothness, $(4,6)/(8,12)/(12,18)$, `rq_diff`, `ortho_err`, `min_div_ratio` | 0 violations; only `conv_skel25_tol1e2` below 0.998 (`0.9943`, expected for `tol=0.01`) |

---

## 5. Limitations and Open Items
- **No explicit K2 ensemble** or $h^{1,1}>180$ geometries (beyond ~250s/geom in pure-Python `mpmath`); full K2 ($h^{1,1}\le 181{,}200$) and uniform sampling over the full $4.19\times 10^7$ face-tree / $82$ edge-tree combinatorics remain open.
- **No explicit moduli stabilization, $\alpha'/g_s$ Kähler corrections, or Pfaffian tuning** (we follow `2511.20458`'s prime toric model with unit Pfaffians and tree-level $\mathcal{K}=-2\log\mathcal{V}+\log(g_s^4/128)$); note also no SM/visible-sector embedding (so decays into photons/SM gluons are omitted, making surviving abundances upper bounds if SM channels open).
- **No full Boltzmann evolution of the decaying-axion / dark-glueball thermal sector** in RD where $\rho_a(T_{\rm dec})\gg \rho_R(T_{\rm dec})$ or where dark glueballs dominate (`gb_ov > 0`), and no topological defects / isocurvature constraints / thermal axion freeze-in.

---

## 6. References Actually Opened
- **arXiv:2511.20458v1** (HTML dated 24 Aug 2026): S. Vander Ploeg Fallon, J. Halverson, L. McAllister, Y. Zhu, *"F-theory Axiverse"* — §§2.1–2.2, 3.1–3.3, 4.1 (Eqs. 4.1–4.7, Figs. 2–4), 5, Apps. A.1–A.3, B.1–B.5, C.1–C.2.
- **arXiv:2606.14575v1** (HTML): S. Vander Ploeg Fallon, J. Halverson, L. McAllister, D. J. E. Marsh, *"A Supernova Constraint on F-theory"* (12 Jun 2026).
- **arXiv:1706.02299** (HTML & LaTeX source `paper11.tex`): J. Halverson, C. Long, B. Sung, *"Algorithmic universality in F-theory compactifications"*, *Phys. Rev. D* 96, 126006 (2017) — exact vertices of $\Delta_1^\circ, \Delta_2^\circ$.
- **arXiv:1710.11235** (InspireHEP metadata/abstract): W. Taylor, Y.-N. Wang, *"Scanning the skeleton of the 4D F-theory landscape"*, *JHEP* 01 (2018) 111.
- **arXiv:2001.07258** (InspireHEP metadata/abstract): Y.-N. Wang, *"On the Elliptic Calabi-Yau Fourfold with Maximal $h^{1,1}$"*, *JHEP* 05 (2020) 043.
- **Related 2026 papers checked (abstracts only):** `arXiv:2608.03678` (Li), `arXiv:2611.32925` (Li), `arXiv:2606.09982` (Nee–Reig–Weigand), `arXiv:2605.03963` (Chen–Lou–Wang).

---

## 7. Exact Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-005762/run_axiverse_study.py --workers 2
```
Wall time from scratch: ~20 minutes on 2 CPU cores (~14 min with the valid `skel_*` cache; peak RAM < 2 GB). Files produced in `submission/PC-005762/`: `toric_ftheory.py`, `axion_eft.py`, `cosmology_dm.py`, `run_axiverse_study.py`, `ensemble_scaling.csv`, `entry_point_delta1_35.csv`, `entry_point_tree50.csv`, `dm_scan_results.csv`, `variant_sensitivity.csv`, `scaling_extrapolation.csv`, `convergence_checks.json`, `summary.json`, `solution.md`.
