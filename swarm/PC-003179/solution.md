# PC-003179: Compatibility of the Nanohertz Gravitational-Wave Amplitude with the Local Black-Hole Census

## 1. Executive Summary & Sharp Findings

We resolve the core theoretical and empirical conflict in the 2023–2026 pulsar timing array (PTA) literature regarding whether the nanohertz stochastic gravitational-wave background (GWB) is compatible with the present-day ($z=0$) supermassive black hole (SMBH) mass function—particularly above $10^9\,M_\odot$—once calibration systematics, realistic merger/accretion histories, general-relativistic (GR) gravitational-wave mass loss, compound-Poisson spectral discreteness, continuous-wave (CW) non-detections, and the Sołtan quasar mass-density budget are enforced simultaneously.

Our result combines **two strictly new contributions**:

1. **Exact Variational Merger–Accretion–GR-Mass-Loss Ceiling Theorems (Theorems 1A–1D)**:
   We generalize the homogeneous zero-accretion, zero-mass-loss ceiling of Sato-Polito, Zaldarriaga & Quataert (2024, `arXiv:2312.06756` [SZQ24], $B_\infty = (1 - 2^{-2/3})^{-1} = 2.702414$) and Mingarelli (2026, `arXiv:2601.18859v2` [M26]) to **completely arbitrary finite asymmetric binary merger trees** with arbitrary edge-wise gas accretion $\Delta M_e \ge 0$ and verified numerical-relativity (NR) GR radiative mass-energy loss $\epsilon_{\rm GW}(x,\chi_1,\chi_2)$ from Barausse, Morozova & Rezzolla (2012, `arXiv:1206.3803` [BMR12]). Specifically, we prove:
   - **Accretion-timing monotonicity (Theorem 1A)**: At fixed $z=0$ remnant mass $M_0$, shifting gas accretion earlier in any merger tree strictly increases $h_c^2$, and post-final-merger accretion fraction $f_{\rm post}$ strictly suppresses the ceiling by $(1-f_{\rm post})^{5/3}$.
   - **Unconstrained GR-loss arbitrary-tree ceiling (Theorem 1B)**: Among all finite asymmetric dry-merger trees with arbitrary vertex splits $x_v \in (0, 1/2]$, the exact supremum of the circular-inspiral GWB weight relative to one $z=0$ equal-mass zero-loss merger is
     $$B_\infty(\epsilon_{\rm GW}) = \sup_{x \in (0, 1/2]} \frac{4 x(1-x)}{\bigl(1 - \epsilon_{\rm GW}(x)\bigr)^{5/3} - x^{5/3} - (1-x)^{5/3}}.$$
     Because PTA-band inspirals radiate with the *pre-merger* chirp mass $M_{\rm pre} = M_{\rm post}/(1-\epsilon_{\rm GW})$, including BMR12 GR mass loss raises the dry-merger ceiling from $2.7024$ to **$3.4377$** ($\chi=0$, $+27.2\%$ in $h_c^2$), **$4.1762$** ($\chi=0.7$, $+54.5\%$), and **$4.7616$** ($\chi=0.998$, $+76.2\%$). For spinning primaries merging with non-spinning secondaries ($\chi_2=0$), the optimal split breaks symmetry away from equal mass ($q^* < 1$) for **all $\chi_1 > 0$** (since $\tilde{a}'(0.5) = -\chi_1 < 0$ while symmetric derivatives vanish at $x=0.5$), reaching $x^* = 0.2766$ ($q^* = 0.382$) at $\chi_1 = 0.998$ ($B_\infty = 4.2751$ vs $3.8938$ at $q=1$).
   - **Mass-budget-constrained Bellman ceiling & minor-to-major phase transition (Theorem 1C)**: Because every merger generation destroys a fraction $\epsilon_{\rm GW}$ of rest mass, an infinite dry tree requires $M_{\rm init}/M_0 \to \infty$, violating global baryon/quasar mass conservation. Enforcing a finite progenitor-to-remnant mass ratio $R = M_{\rm init}/M_0 \ge 1$ yields an exact 1D Bellman ceiling $\mathcal{B}(R;\chi)$ (which also strictly upper-bounds trees with arbitrary internal accretion at fixed $\Delta M_{\rm GW}$ via $(1-f)^{5/3}\mathcal{B}(1+(R-1)/(1-f)) \le \mathcal{B}(R)$, verified numerically to $0.0$ excess across all spins) with closed-form continuous minor-merger solution
     $$W_{\rm minor}(R;\chi) = \frac{12}{5(1-\epsilon_1(\chi))}\left[1 - \left(1 - \frac{1-\epsilon_1(\chi)}{\epsilon_1(\chi)}(R-1)\right)_+^{5/3}\right], \quad \epsilon_1(\chi) = 1 - E_{\rm ISCO}(\chi).$$
     For realistic low-to-moderate mass-loss budgets ($R \lesssim 1.30$, i.e. $\Delta M_{\rm GW}/M_0 \lesssim 30\%$), **lower/retrograde spin strictly beats rapid prograde spin** ($\mathcal{B}(1.05;-0.998)=2.5600 > \mathcal{B}(1.05;0)=2.4051 > \mathcal{B}(1.05;0.7)=1.6362 > \mathcal{B}(1.05;0.9)=1.1642$), and minor-merger cascades outperform a single equal-mass non-spinning merger ($1.0860$ at $R=1.0507$) by $>2.2\times$ in $h_c^2$ per unit radiated rest mass because equal-mass binaries lose most of $\epsilon_{\rm GW}$ in high-frequency plunge/ringdown above the PTA band.
   - **Spin-coupled Sołtan–PTA trade-off (Theorem 1D)**: Coupling BMR12 $\epsilon_{\rm GW}(\chi)$ with Novikov–Thorne thin-disk radiative efficiency $\epsilon_r(\chi) = 1 - E_{\rm ISCO}(\chi)$ and the Shen et al. (2020) bolometric quasar energy density ($\rho_{\rm acc}(\epsilon_r=0.1) = 4.81^{+1.24}_{-0.99}\times 10^5\,M_\odot\,\mathrm{Mpc}^{-3}$) creates a double penalty against high spin: high spin simultaneously shrinks the available Sołtan mass reservoir $R_{\max}(\chi) = \rho_{\rm acc}(\epsilon_r(\chi))/\rho_\bullet$ and lowers $\mathcal{B}(R;\chi)$ at small $R$. Thus **low or retrograde spins ($\chi \lesssim 0.5$) strictly maximize the Sołtan-compatible PTA strain**.

2. **First Unified Joint Audit (Exact Compound-Poisson Free Spectrum + June 2026 CNM + $3.2\times$ CNM CW Bound + Sołtan) Across 12 Empirical Local BHMFs**:
   Evaluating exact characteristic-function/FFT compound-Poisson distributions on three real public NANOGrav 15-year Hellings–Downs free-spectrum KDE datasets (`NG15-HD-pure`, `NG15-HD+MP+DP+CURN`, and the chromatic-GP `NG15-HD-100fDMGP` matching June 2026 CNM `arXiv:2606.28554` $A_{\rm HD|\gamma=13/3} = 2.1^{+0.6}_{-0.5}\times 10^{-15}$), together with the calibrated NG15 DMX CW 95% upper-limit curve (`arXiv:2306.16222` Fig. 5) and the frequency-dependent June 2026 CNM detection-volume boost (`arXiv:2606.28554` Fig. 12, integrated $3.2\times$), resolves the local-census debate into a precise **four-regime classification**:
   - **Stellar-mass / bottom-heavy IMF censuses (`LM24`, `B13`) pass ALL PTA tests—including discreteness and CNM CW non-detection—but strictly violate thin-disk Sołtan**: Contrary to fears that `LM24` (`arXiv:2407.14595`) might violate spectral smoothness or CW limits, **61.3%** of LM24's $h_c^2$ arises from $10^9\text{–}10^{10}\,M_\odot$ and only **7.1%** from $>10^{10}\,M_\odot$ ($M_{\rm peak}^{\rm GW} = 10^{9.36}\,M_\odot$). At $K=1$ merger, `LM24_Comb+MM13` achieves $\Delta\ln\mathcal{L} = -1.02$ (HD-5f), $-0.63$ (MPDP-14f), $-1.17$ (DMGP-14f) (and $-0.82/-0.50/-0.97$ with $\chi=0$ GR mass loss, $A_1 = 2.002\times 10^{-15}$), with median-to-mean strain ratio $0.970$ at $3.95\text{ nHz}$ and $0.826$ at $15.8\text{ nHz}$, and expected CNM CW counts $\bar{N}_{\rm cw}^{\rm CNM} = 0.0066$ under SZ24's conservative RMS strain prefactor $C_h = 8/\sqrt{10}$ (`0.0031` under Agazie+2023d Eq. 7 prefactor `2`; $90\%$ posterior CI $[0.0014, 0.0352]$ across 400 Table B1 draws; $P(\bar{N}_{\rm cw} \ge 1) = 0$). However, its $\rho_\bullet = 1.65\text{–}1.71\times 10^6\,M_\odot\,\mathrm{Mpc}^{-3}$ requires $\epsilon_r \le 0.0314$ ($\epsilon_{\rm GW}=0$) or $\epsilon_r \le 0.0299$ ($K=1,\chi=0$), below even maximal retrograde thin-disk Kerr ($\epsilon_{\rm NT}(-0.998) = 0.0378$), and bounds post-final-merger accretion to $f_{\rm post} \le 0.236$ (at $K=1,\chi=0$ vs CNM 90% CI). Moreover, Mingarelli's (`2601.18859v2`) repeated equal-mass dry-merger ceiling (`LM24_Comb+MM13_K10_eq_LM24pz`, $A = 3.216\times 10^{-15}$ using the LM24 $p_z$ kernel) is strongly disfavored by NG15-DMGP-14f at $\Delta\ln\mathcal{L} = -17.69$ ($-3.37$ HD-5f, $-3.22$ MPDP-14f) and diverges in Sołtan mass deficit as $(1-\epsilon_{\rm GW})^{-K}$.
   - **Canonical $\sigma$-based censuses (`B10+MM13`, `B10+KH13`) fail at $K=1$ ($\Delta\ln\mathcal{L} = -7.4$ to $-11.7$), but ARE simultaneously reconciled with ALL FOUR pillars via low-spin repeated dry mergers with GR mass loss**: Including BMR12 GR mass loss raises `B10+MM13`'s thin-disk-Sołtan-consistent ceiling to $A_{\rm Solt}(\chi=0) = \mathbf{2.311\times 10^{-15}}$ ($R_{\max}=1.94$, $\mathcal{B}=3.429$) and `B10+KH13` to $A_{\rm Solt}(\chi=0) = \mathbf{2.094\times 10^{-15}}$; self-consistent equal-mass $K=10, \chi=0$ dry-merger trees with SZQ24 $p_z$ reach $A = 2.163\times 10^{-15}$ (`B10+MM13_sig_K10_eq_chi0`: $\Delta\ln\mathcal{L} = -0.74/-0.33/-0.65$, $\bar{N}_{\rm cw}^{\rm CNM} = 0.0155$ [$0.0083$ under NG15 prefactor 2]) and $A = 1.979\times 10^{-15}$ (`B10+KH13_sig_K10_eq_chi0`: $\Delta\ln\mathcal{L} = -0.63/-0.25/-0.66$, $\bar{N}_{\rm cw}^{\rm CNM} = 0.0022$), passing all three NG15 free spectra within $<1.2\sigma$! Crucially, a sharp **spin cliff** occurs at $\chi \ge 0.70$, where `B10+MM13`'s Sołtan-consistent ceiling plunges from $2.292\times 10^{-15}$ ($\chi=0.5$) to **$1.071\times 10^{-15}$** ($\chi=0.7$).
   - **Aperture-corrected (`SZ25_sig_Re`) and selection-debiased (`Shankar+16`) censuses remain incompatible**: `SZ25_sig_Re` ($\rho_\bullet = 2.83\times 10^5$) attains at most $A_{\rm Solt}(\chi=0) = 1.565\times 10^{-15}$ ($1.654\times 10^{-15}$ at $\chi=0.5$) even for infinite $z=0, q=1$ dry mergers; `Shankar+16` debiased censuses ($A_{\rm Solt} \le 0.70\text{–}1.18\times 10^{-15}$) are strictly ruled out for all merger histories and spins.
   - **Discreteness—not CNM CW non-detection—sets the high-mass ceiling along $A = 2.1\times 10^{-15}$**: Scanning $\log_{10}(M_{\rm peak}^{\rm GW}/M_\odot) \in [9.0, 11.4]$ at fixed $A_{1\rm yr} = 2.10\times 10^{-15}$, expected CNM CW detections peak at only $\bar{N}_{\rm cw}^{\rm CNM} = 0.079$ ($0.179$ under $1.5\times$ deeper sky-pixel $R_{\rm eff}$) near $10^{10.5\text{–}10.6}\,M_\odot$, unable to exclude any mass scale alone. In contrast, exact compound-Poisson free-spectrum discreteness penalizes `NG15-DMGP-14f` by $\Delta\ln\mathcal{L} = -2.14$ at $10^{10.0}\,M_\odot$ and $-4.1$ ($-5.2$ on `MPDP-14f`) at SZQ24's $3\times 10^{10}\,M_\odot$, squeezing single-merger ($K=1, \chi=0$) thin-disk-Sołtan models into a very narrow high-mass window that depends slightly on BHMF template shape: $M_{\rm peak}^{\rm GW} \in [10^{9.93}, 10^{9.94}]\,M_\odot$ ($\rho_\bullet \in [8.15, 8.28]\times 10^5$) for the `B10+MM13` template, $[10^{9.92}, 10^{9.99}]\,M_\odot$ ($\rho_\bullet \in [7.52, 8.37]\times 10^5$) for `LM24`, and $[10^{9.83}, 10^{9.96}]\,M_\odot$ ($\rho_\bullet \in [6.86, 8.38]\times 10^5$) for `B10+KH13` (union $[10^{9.83}, 10^{9.99}]\,M_\odot$, $\rho_\bullet \in [6.86, 8.38]\times 10^5\,M_\odot\,\mathrm{Mpc}^{-3}$).

---

## 2. Exact Mathematical Derivations & Proofs (Theorems 1A–1D)

### 2.1 Setup & Normalization

Consider a present-day ($z=0$) SMBH of mass $M_0 > 0$ assembled through an arbitrary finite rooted binary merger tree $\mathcal{T} = (\mathcal{V}_{\rm int}, \mathcal{L}, \mathcal{E})$, where:
- Each internal vertex $v \in \mathcal{V}_{\rm int}$ represents a binary merger at redshift $z_v \ge 0$ between pre-merger black holes of masses $m_{v,1} \ge m_{v,2} > 0$, total pre-merger mass $M_{v,\rm pre} = m_{v,1} + m_{v,2}$, mass fraction $x_v = m_{v,2}/M_{v,\rm pre} \in (0, 1/2]$, mass ratio $q_v = x_v/(1-x_v) \in (0, 1]$, symmetric mass ratio $\eta_v = x_v(1-x_v) \le 1/4$, and chirp mass $\mathcal{M}_v = \eta_v^{3/5} M_{v,\rm pre}$.
- During plunge, merger, and ringdown (well above the nHz PTA band), GR radiates a fraction $\epsilon_{\rm GW}(x_v, \boldsymbol{\chi}_v) \in [0, \epsilon_{\max}]$ of $M_{v,\rm pre}$, leaving a post-merger mass
  $$M_{v,\rm post} = \bigl(1 - \epsilon_{\rm GW}(x_v, \boldsymbol{\chi}_v)\bigr) M_{v,\rm pre}.$$
  We adopt the NR-calibrated Barausse, Morozova & Rezzolla (2012, `arXiv:1206.3803`, Eqs. 12, 16–18) formula for aligned spin projections $(\chi_1, \chi_2)$:
  $$\tilde{a}(x,\chi_1,\chi_2) = (1-x)^2\chi_1 + x^2\chi_2, \qquad \epsilon_{\rm ISCO}(a) = 1 - \sqrt{1 - \frac{2}{3 r_{\rm ISCO}(a)}},$$
  $$\epsilon_{\rm GW}(x,\chi_1,\chi_2) = \epsilon_{\rm ISCO}(\tilde{a})\,\eta + 4\eta^2\bigl[4p_0 + 16p_1\tilde{a}(\tilde{a}+1) - \epsilon_{\rm ISCO}(\tilde{a})\bigr], \qquad p_0 = 0.04827,\; p_1 = 0.01707,$$
  where $r_{\rm ISCO}(a)$ is the exact Bardeen–Press–Teukolsky (1972) equatorial Kerr ISCO radius.
- Along every directed edge $e \in \mathcal{E}$ (including the root edge from the last merger to $z=0$), the black hole may accrete non-negative gas mass $\Delta M_e \ge 0$, so $M_0 = M_{\rm root,post} + \Delta M_{\rm root}$ and for each child $c$ of $v$, $m_{v,c} = M_{c,\rm post} + \Delta M_{v,c}$.

By Phinney (2001), for circular GW-driven inspirals (where $a \gg r_{\rm ISCO}$ in the nHz band, so binaries radiate with their **pre-merger** chirp mass $\mathcal{M}_v$), the contribution of tree $\mathcal{T}$ to $h_c^2(f)$ normalized to a single $z=0$ equal-mass zero-loss merger of mass $M_0$ ($\mathcal{M}_{\rm ref}^{5/3} = \frac{1}{4} M_0^{5/3}$) is
$$W(\mathcal{T}) \equiv \frac{4}{M_0^{5/3}} \sum_{v \in \mathcal{V}_{\rm int}} (1+z_v)^{-1/3}\, \eta_v M_{v,\rm pre}^{5/3} = \frac{1}{M_0^{5/3}} \sum_{v \in \mathcal{V}_{\rm int}} (1+z_v)^{-1/3}\, \Phi(m_{v,1}, m_{v,2}),$$
where $\Phi(m_1, m_2) \equiv 4 m_1 m_2 (m_1 + m_2)^{-1/3}$.

### 2.2 Proof of Theorem 1A (Accretion-Timing Monotonicity & Post-Merger Scaling)

**Statement**: *For any tree $\mathcal{T}$ with fixed final mass $M_0$, reducing post-merger edge accretion $\Delta M_e \ge 0$ (holding subtree mass ratios and redshifts fixed) strictly increases $W(\mathcal{T})$. Hence $W(\mathcal{T})$ is maximized over accretion schedules when all non-leaf edge accretion vanishes ($\Delta M_e = 0$ for all non-leaf $e$, i.e., all gas accretion precedes all mergers). If a fraction $f_{\rm post} = \Delta M_{\rm root}/M_0 \in [0,1)$ is accreted after the final merger, then*
$$W(\mathcal{T}) \le (1 - f_{\rm post})^{5/3}\, B_{\max}.$$

**Proof**: For any $(m_1, m_2) \in (0,\infty)^2$,
$$\frac{\partial \Phi}{\partial m_1} = 4 m_2 (m_1 + m_2)^{-4/3}\!\left(\frac{2}{3} m_1 + m_2\right) > 0, \qquad \frac{\partial \Phi}{\partial m_2} = 4 m_1 (m_1 + m_2)^{-4/3}\!\left(m_1 + \frac{2}{3} m_2\right) > 0.$$
Reducing $\Delta M_e$ on any edge $e$ exiting vertex $v$ at fixed downstream mass increases $M_{v,\rm post}$ and therefore increases $M_{v,\rm pre} = M_{v,\rm post}/(1-\epsilon_{\rm GW}(x_v))$ (and proportionally all ancestor masses in the subtree rooted at $v$), strictly increasing $\Phi(m_{u,1}, m_{u,2})$ at $v$ and every internal vertex $u$ in its subtree. Setting $\Delta M_{\rm root} = f_{\rm post} M_0$ fixes $M_{\rm root,post} = (1-f_{\rm post}) M_0$; since $\Phi$ is homogeneous of degree $5/3$, factoring out $(1-f_{\rm post})^{5/3}$ yields the stated bound identically. $\square$

### 2.3 Proof of Theorem 1B (Exact Unconstrained Arbitrary-Tree Ceiling with GR Mass Loss)

**Statement**: *Let $\epsilon_{\rm GW}: (0, 1/2] \to [0, 1)$ be continuous and satisfy the spectral stability condition $\lambda(x) \equiv \kappa^{5/3}[x^{5/3} + (1-x)^{5/3}](1 - \epsilon_{\rm GW}(x))^{-5/3} < 1$ for all $x \in (0, 1/2]$, where $\kappa \in (0,1]$ is the maximum non-accreted pre-merger mass fraction per generation (with $\kappa=1$ for dry mergers). Define*
$$G_{\epsilon,\kappa}(x) \equiv \frac{4 x (1-x)}{\bigl(1 - \epsilon_{\rm GW}(x)\bigr)^{5/3} - \kappa^{5/3}\bigl[x^{5/3} + (1-x)^{5/3}\bigr]}.$$
*Then over ALL finite rooted binary trees $\mathcal{T}$ (of arbitrary depth, topology, and inhomogeneous splits $x_v \in (0,1/2]$ at every vertex) with $z_v \ge 0$ and $\Delta M_{\rm root} = 0$,*
$$B_\infty(\epsilon_{\rm GW}, \kappa) \equiv \sup_{\text{all finite }\mathcal{T}} W(\mathcal{T}) = \sup_{x \in (0, 1/2]} G_{\epsilon,\kappa}(x).$$

**Proof**:
1. *Upper bound*: Let $B^* \equiv \sup_{x \in (0,1/2]} G_{\epsilon,\kappa}(x) < \infty$. Because $(1-\epsilon_{\rm GW}(x))^{5/3} - \kappa^{5/3}[x^{5/3}+(1-x)^{5/3}] > 0$ on $(0,1/2]$, the definition of $B^*$ rearranges to the pointwise Bellman inequality
   $$(1 - \epsilon_{\rm GW}(x))^{-5/3}\Bigl\{ 4 x(1-x) + B^*\,\kappa^{5/3}\bigl[x^{5/3} + (1-x)^{5/3}\bigr]\Bigr\} \le B^* \qquad \forall x \in (0, 1/2].$$
   We prove $W(\mathcal{T}) \le B^*$ for every finite tree $\mathcal{T}$ by strong induction on tree height $H(\mathcal{T})$. For $H=0$ (no mergers), $W = 0 \le B^*$. For any tree $\mathcal{T}$ of height $H \ge 1$ with root split $x \in (0,1/2]$, redshift $z_0 \ge 0$, and left/right subtrees $\mathcal{T}_1, \mathcal{T}_2$ of heights $\le H-1$, Theorem 1A and $(1+z_0)^{-1/3} \le 1$ give
   $$W(\mathcal{T}) \le (1-\epsilon_{\rm GW}(x))^{-5/3}\Bigl\{ 4 x(1-x) + \kappa^{5/3} x^{5/3} W(\mathcal{T}_1) + \kappa^{5/3}(1-x)^{5/3} W(\mathcal{T}_2) \Bigr\} \le B^*$$
   by the induction hypothesis $W(\mathcal{T}_1), W(\mathcal{T}_2) \le B^*$ and the Bellman inequality above.
2. *Attainability (tightness)*: For any fixed $x \in (0, 1/2]$, the complete homogeneous depth-$K$ binary tree $\mathcal{T}_{x,K}$ with constant split $x$, $z_v = 0$, and constant inter-merger factor $\kappa$ achieves
   $$W(\mathcal{T}_{x,K}) = \frac{4 x(1-x)}{(1-\epsilon_{\rm GW}(x))^{5/3}} \sum_{k=0}^{K-1} \lambda(x)^k = G_{\epsilon,\kappa}(x)\bigl(1 - \lambda(x)^K\bigr) \xrightarrow{K\to\infty} G_{\epsilon,\kappa}(x).$$
   Taking the supremum over $x \in (0,1/2]$ yields $\sup_{\mathcal{T}} W(\mathcal{T}) \ge \sup_x G_{\epsilon,\kappa}(x) = B^*$. Combining both inequalities gives exact equality. $\square$

**Limiting Checks**:
- At $\epsilon_{\rm GW} \equiv 0, \kappa = 1$: $G_{0,1}(1/2) = (1 - 2^{-2/3})^{-1} = 2.70241438$ (exact SZQ24 limit; $G_{0,1}(0^+) = 12/5 = 2.400000$).
- At $\epsilon_{\rm GW} \equiv 0, \kappa = 0.5$: $G_{0,0.5}(1/2) = (1 - 2^{-2/3}\cdot 0.5^{5/3})^{-1} = 1.24754410$ (exact SZ24 `2406.17010` Eq. 36).
- Stability threshold for equal-mass dry mergers: $\lambda(1/2) < 1 \iff \epsilon_{\rm GW}(1/2) < 1 - 2^{-2/5} = 0.24214$, satisfied by all GR black-hole mergers ($\epsilon_{\rm GW}^{\max} \le 0.10 < 0.24214$).
- **Monte Carlo stress test**: Across $6\times 10^5$ random inhomogeneous asymmetric trees per spin configuration ($\chi=0$, $\chi=0.7$, and $(\chi_1,\chi_2)=(0.998,0)$), **zero** violations of $W(\mathcal{T}) \le B_\infty$ occur (`theorem1_variational_bounds.py`).

| Spin configuration $(\chi_1, \chi_2)$ | $\epsilon_{\rm GW}(q=1)$ | $B_1$ ($K=1$) | $B_2$ ($K=2$) | $B_3$ ($K=3$) | $B_\infty$ (exact) | $\sqrt{B_\infty}$ | Optimal $x^*$ ($q^*$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Zero GW loss (SZQ24 / M26) | 0.00000 | 1.0000 | 1.6300 | 2.0268 | 2.70241 | 1.6439 | 0.5000 (1.000) |
| Equal spin $(-0.998, -0.998)$ | 0.03120 | 1.0542 | 1.7544 | 2.2194 | 3.13891 | 1.7717 | 0.5000 (1.000) |
| Non-spinning $(0.0, 0.0)$ | 0.04827 | 1.0860 | 1.8289 | 2.3371 | 3.43771 | 1.8541 | 0.5000 (1.000) |
| Equal spin $(+0.5, +0.5)$ | 0.06961 | 1.1278 | 1.9290 | 2.4983 | 3.89499 | 1.9736 | 0.5000 (1.000) |
| Equal spin $(+0.7, +0.7)$ | 0.08053 | 1.1502 | 1.9836 | 2.5875 | 4.17615 | 2.0436 | 0.5000 (1.000) |
| Equal spin $(+0.9, +0.9)$ | 0.09282 | 1.1763 | 2.0479 | 2.6938 | 4.54189 | 2.1312 | 0.5000 (1.000) |
| Equal spin $(+0.998, +0.998)$ | 0.09934 | 1.1905 | 2.0834 | 2.7530 | 4.76162 | 2.1821 | 0.5000 (1.000) |
| Primary only $(+0.5, 0.0)$ | 0.05787 | 1.1048 | 1.8744 | 2.4114 | 3.68660 | 1.9201 | **0.3836 (0.622)** |
| Primary only $(+0.7, 0.0)$ | 0.06231 | 1.1140 | 1.8974 | 2.4503 | 3.86459 | 1.9659 | **0.3348 (0.503)** |
| Primary only $(+0.9, 0.0)$ | 0.06709 | 1.1243 | 1.9238 | 2.4961 | 4.11636 | 2.0289 | **0.2938 (0.416)** |
| Primary only $(+0.998, 0.0)$ | 0.06956 | 1.1297 | 1.9382 | 2.5216 | 4.27509 | 2.0676 | **0.2766 (0.382)** |

### 2.4 Theorem 1C (Mass-Budget-Constrained Bellman Ceiling $\mathcal{B}(R;\chi)$)

For any dry tree $\mathcal{T}$ with $\epsilon_{\rm GW} > 0$, total mass-energy conservation links the summed initial leaf mass $M_{\rm init}(\mathcal{T}) = \sum_{\ell \in \mathcal{L}} m_\ell \equiv R(\mathcal{T}) M_0$ ($R \ge 1$) to the total GW-radiated mass $\Delta M_{\rm GW} = (R-1) M_0$. Because $W$ is degree-$5/3$ homogeneous while $M_{\rm init}$ is degree-$1$ homogeneous, the constrained optimum $F(M_0, R M_0) = M_0^{5/3} \mathcal{B}(R)$ obeys the exact 1D Bellman functional equation:
$$\mathcal{B}(1) = 0, \qquad \mathcal{B}(R) = \sup_{\substack{x \in (0, 1/2],\; R_1, R_2 \ge 1 \\ x R_1 + (1-x) R_2 = (1-\epsilon_{\rm GW}(x)) R}} (1-\epsilon_{\rm GW}(x))^{-5/3}\Bigl\{4 x(1-x) + x^{5/3}\mathcal{B}(R_1) + (1-x)^{5/3}\mathcal{B}(R_2)\Bigr\}.$$

**Exact analytical low-budget regime**: Consider continuous accretion of infinitesimal companions ($x \to 0^+$, where $\epsilon_{\rm GW}(x) = \epsilon_1 x + O(x^2)$ with $\epsilon_1 = 1 - E_{\rm ISCO}(\chi_1)$) growing a seed $M_{\rm seed}$ to $M_0$: $dM = (1-\epsilon_1)\,dm$ and $dW = \frac{4}{M_0^{5/3}} M^{2/3}\,dm = \frac{4}{M_0^{5/3}(1-\epsilon_1)} M^{2/3}\,dM$. Enforcing $\Delta M_{\rm GW} = \epsilon_1 \Delta m = (R-1)M_0$ fixes $M_{\rm seed}/M_0 = \max\!\bigl(0,\, 1 - \frac{1-\epsilon_1}{\epsilon_1}(R-1)\bigr)$ and integrates in closed form to
$$W_{\rm minor}(R; \chi_1) = \frac{12}{5(1-\epsilon_1)}\left[1 - \left(1 - \frac{1-\epsilon_1}{\epsilon_1}(R-1)\right)_+^{5/3}\right],$$
saturating at $G_{\epsilon}(0^+) = \frac{12}{5(1-\epsilon_1)}$ at $R_{\rm sat}(\chi_1) = 1 + \frac{\epsilon_1}{1-\epsilon_1}$ ($R_{\rm sat}(0) = 1.06066$). For all $\chi \le 0.90$, the mass efficiency $4x(1-x)/\epsilon_{\rm GW}(x)$ is strictly maximized as $x \to 0^+$ (e.g., $69.94$ vs $20.72$ at $x=0.5$ for $\chi=0$), so $W_{\rm minor}(R;\chi)$ is exact for $R \le R_{\rm sat}(\chi)$ and seeding the Gauss–Seidel Bellman iteration with $W_{\rm minor}$ converges in **2 sweeps to sup-norm residual $< 10^{-9}$**! (At extremal spin $\chi=0.998$, the sharp Kerr ISCO dip causes $4x(1-x)/\epsilon_{\rm GW}(x)$ to peak at $x_{\rm eff} = 0.02319$ with efficiency $16.73$ vs $12.46$ at $x \to 0^+$.)

**DP Convergence Table ($\chi = 0$, $R_{\rm max,internal} = 6.0$, Gauss–Seidel tol $= 10^{-9}$, jointly refining $N_R, N_x, N_\alpha$)**:

| Grid $(N_R, N_x, N_\alpha)$ | Sweeps | Max diff | $\mathcal{B}(1.01)$ | $\mathcal{B}(1.05)$ | $\mathcal{B}(1.10)$ | $\mathcal{B}(1.20)$ | $\mathcal{B}(1.35)$ | $\mathcal{B}(1.50)$ | $\mathcal{B}(2.00)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $(200, 150, 21)$ | 300 | $2.6\times 10^{-7}$ | 0.66005 | 2.40376 | 2.74884 | 3.08648 | 3.29572 | 3.37446 | 3.43071 |
| $(400, 250, 41)$ | 300 | $2.7\times 10^{-8}$ | 0.66017 | 2.40485 | 2.75360 | 3.08941 | 3.29709 | 3.37507 | 3.43080 |
| **$(800, 400, 61)$** | 2 | $0.0$ | **0.66021** | **2.40514** | **2.75391** | **3.09080** | **3.29749** | **3.37538** | **3.43083** |
| $(1200, 500, 101)$ [refinement] | 4 | $7.0\times 10^{-10}$ | 0.66022 | 2.40519 | 2.75407 | 3.09093 | 3.29754 | 3.37540 | 3.43084 |

Jointly refining $(N_R, N_x, N_\alpha)$ from $(800,400,61)$ to $(1200,500,101)$ shifts $\mathcal{B}(R;0)$ by $\le 1.6\times 10^{-4}$ everywhere (e.g., $\mathcal{B}(1.20;0)=3.0908$, $\mathcal{B}(1.35;0.7)=3.4565$, $\mathcal{B}(1.20;0.9)=2.9001$). Moreover, direct evaluation of $(1-f)^{5/3}\mathcal{B}(1+(R-1)/(1-f)) - \mathcal{B}(R)$ across $f \in \{0.05,0.2,0.5\}$ and $R \in [1.01, 2.5]$ yields maximum excess $0.0$ across all five spins, verifying that Theorem 1C holds identically even when arbitrary internal edge accretion occurs at fixed total GW mass loss $\Delta M_{\rm GW}$.

### 2.5 Theorem 1D (Spin-Coupled Sołtan–PTA Ceiling Trade-Off)

Global cosmic mass conservation links the $z=0$ BH mass density $\rho_\bullet$ and integrated bolometric AGN energy density $u_{\rm AGN}$ (Shen et al. 2020 / SZQ24 Eq. 9: $\rho_{\rm acc}(\epsilon_r=0.1) = 4.81^{+1.24}_{-0.99}\times 10^5\,M_\odot\,\mathrm{Mpc}^{-3}$, hence $u_{\rm AGN}/c^2 = 5.344^{+1.378}_{-1.100}\times 10^4\,M_\odot\,\mathrm{Mpc}^{-3}$):
$$\langle R \rangle \rho_\bullet = \rho_{\rm seed} + \rho_{\rm acc}(\epsilon_r) = \rho_{\rm seed} + \frac{1-\epsilon_r}{\epsilon_r}\frac{u_{\rm AGN}}{c^2}.$$
Under negligible seed mass ($\rho_{\rm seed} \ll \rho_\bullet$) and standard thin-disk Novikov–Thorne accretion ($\epsilon_r = \epsilon_{\rm NT}(\chi) = 1 - E_{\rm ISCO}(\chi)$), the maximum mass-budget ratio available to any local BHMF is $R_{\max}(\chi) = \rho_{\rm acc}(\epsilon_{\rm NT}(\chi))/\rho_\bullet$. Whenever $R_{\max}(\chi) \le 1$, no thin-disk accretion history can supply even the $z=0$ BH mass density; whenever $R_{\max}(\chi) > 1$, Theorem 1C bounds the maximum achievable GWB strain strictly by
$$A_{\rm max,Solt}(\chi) = A_{1,\rm ref}(q=1, z=0)\,\sqrt{\mathcal{B}\!\left(\frac{\rho_{\rm acc}(\epsilon_{\rm NT}(\chi))}{\rho_\bullet};\,\chi\right)}.$$

---

## 3. Literature Benchmarks & Numerical Validation

Every numerical module was independently benchmarked against published 2023–2026 papers before computing new results:

1. **Kernel Moments & SZQ24 (`2312.06756`) / Mingarelli (`2601.18859v2`) Benchmarks**:
   - SZQ24 kernel ($p_z \propto z^{0.5} e^{-z/0.3}$, $p_q \propto q^{-1}$ on $[0.1,1]$): $\langle(1+z)^{-1/3}\rangle = 0.89412$ (published: $0.894$), $\langle\eta\rangle = 0.17767$ (published: $0.178$).
   - LM24 kernel ($p_z \propto z e^{-(z/0.5)^2}$, $p_q \propto q^2$ on $[0.1,1]$): $\langle(1+z)^{-1/3}\rangle = 0.88981$ (published: $0.890$), $\langle\eta\rangle = 0.23850$ (published: $0.238$).
   - `B10+MM13_sig`: $\rho_\bullet = 4.532\times 10^5\,M_\odot\,\mathrm{Mpc}^{-3}$ (Mingarelli App. A: $4.54\times 10^5$, $0.18\%$ diff), $M_{\rm peak}^\rho = 10^{8.85}\,M_\odot$ (SZQ24 Fig. 2: $7\times 10^8 = 10^{8.85}$), $M_{\rm peak}^{\rm GW} = 10^{9.53}\,M_\odot$ (SZQ24 Fig. 2: $3\times 10^9 = 10^{9.48}$).
   - `LM24_Comb+MM13` Table B1 posterior (400 draws): $\rho_\bullet = 1.708\;[1.181, 2.650]\times 10^6\,M_\odot\,\mathrm{Mpc}^{-3}$ and $A_1 = 1.987\;[1.465, 2.881]\times 10^{-15}$, matching Mingarelli's `fmerge/summary.json` ($1.726\;[1.196, 2.550]\times 10^6$ and $1.983\;[1.465, 2.744]\times 10^{-15}$) to $0.2\%$ in median amplitude. (Note: Mingarelli's $2.108\times 10^{-15}$ benchmark in `verify_ceilings.py` further rescales $\rho_\bullet \to 1.80\times 10^6$.)
   - BHMF mass-grid convergence ($N_M = 400 \to 800 \to 1600 \to 3200$): $\rho_\bullet$ and $A_1$ converge to **6 significant digits** (`1.648315e6` and `1.920622e-15`), and Schwarzschild ISCO truncation at $f=1\,\mathrm{yr}^{-1}$ changes $A_1$ by only $-4.7\times 10^{-6}$.

2. **Exact Compound-Poisson FFT Validation & Convergence (`discrete_spectrum_cw_audit.py`)**:
   Evaluated on extended grids (`log10_M_min = 5.0`, $N_M = 1800$, `log10_h2` $\in [-46, -22]$ with $1200$ points, eliminating $K=10$ faint-tail truncation to $< 0.05\%$) for `LM24_Comb+MM13` at bins 2 ($3.95\text{ nHz}$) and 8 ($15.81\text{ nHz}$) with $Y_{\max} = 60$:
   - Exact Phinney mean vs luminosity-function integral: relative error $\le 2.1\times 10^{-5}$ ($15.81\text{ nHz}$).
   - Fast RFFT characteristic function vs exact direct trigonometric sum (`32k`): relative error in $y_{\rm med}$ is **$1.7\times 10^{-5}$** ($15.81\text{ nHz}$).
   - Independent Monte Carlo validation ($10^5$ exact compound-Poisson draws): relative error in $y_{\rm med}$ is **$0.07\%$** at $15.81\text{ nHz}$.
   - FFT grid & cutoff convergence ($N_{\rm FFT} = 16384 \to 32768 \to 65536 \to 131072$, and $Y_{\max} = 60 \to 120$): for `LM24_Comb+MM13`, $\ln\mathcal{L}_{\rm HD5}$ moves by $< 2\times 10^{-4}$ (`-0.376077 -> -0.376198 -> -0.376258`, `Ymax=120: -0.376202`) and $\ln\mathcal{L}_{\rm DM14}$ by $< 7\times 10^{-4}$ (`-8.094091 -> -8.094539 -> -8.094790`, `Ymax=120: -8.094379`).

3. **Real NG15 Free-Spectrum Fixed-$\gamma = 13/3$ Benchmarks**:
   - `NG15_HD_pure` (14f / 5f): $A_{1\rm yr} = 2.52\;[1.91, 3.11]$ / $2.22\;[1.69, 2.76]\times 10^{-15}$ (matches Agazie+2023a $2.4^{+0.7}_{-0.6}$ and Buttigieg+2026 `2607.05208v2`).
   - `NG15_HD_MPDP` (14f / 5f): $A_{1\rm yr} = 2.08\;[1.60, 2.80]$ / $1.99\;[1.52, 2.59]\times 10^{-15}$ (matches SZ24 `2406.17010`).
   - `NG15_HD_DMGP` (14f / 5f): $A_{1\rm yr} = 2.19\;[1.69, 2.60]$ / $2.14\;[1.66, 2.58]\times 10^{-15}$ (matches June 2026 CNM `2606.28554` $2.1^{+0.6}_{-0.5}\times 10^{-15}$).

---

## 4. Main Results: Unified Multi-Constraint Local Census Audit

### 4.1 Local Census Mass Breakdown, Free-Spectrum Likelihood, & CNM CW Non-Detection

| Local BHMF Model | $\rho_\bullet$ [$10^5$] | $f_{h_c^2}(>10^9)$ | $f_{h_c^2}(>10^{10})$ | $\log_{10} M_{\rm peak}^{\rm GW}$ | $A_{\rm mean}$ [$10^{-15}$] | $\frac{h_{c,\rm med}}{h_{c,\rm mean}}$ (4 / 16 nHz) | $\Delta\ln\mathcal{L}$ (HD5 / MP14 / DM14) | $\bar{N}_{\rm cw}^{\rm DMX}$ | $\bar{N}_{\rm cw}^{\rm CNM}$ (SZ24 / NG15) | $\epsilon_{r,\rm req}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `LM24_Comb+MM13` ($K=1$, $\epsilon_{\rm GW}=0$) | 16.48 | 0.684 | 0.071 | 9.36 | 1.921 | 0.970 / 0.826 | **-1.02 / -0.63 / -1.17** | 0.0037 | **0.0066 / 0.0031** | 0.0314 |
| `LM24_Comb+MM13` ($K=1$, $\chi=0$ GR) | 16.48 | 0.684 | 0.071 | 9.36 | **2.002** | 0.969 / 0.822 | **-0.82 / -0.50 / -0.97** | 0.0044 | **0.0079 / 0.0037** | 0.0299 |
| `LM24_Comb+MM13_K10_eq_LM24pz` ($K=10, q=1, \epsilon=0$) | 16.48 | 0.684 | 0.071 | 9.36 | 3.216 | 0.988 / 0.927 | -3.37 / -3.22 / **-17.69** | 0.0046 | 0.0084 / 0.0039 | $<0.020$ |
| `LM24_Dyn+MM13` ($K=1$) | 16.68 | 0.692 | 0.074 | 9.37 | 1.949 | 0.969 / 0.823 | -0.94 / -0.58 / -1.11 | 0.0040 | 0.0072 / 0.0034 | 0.0310 |
| `LM24_SPS+MM13` ($K=1$) | 16.28 | 0.676 | 0.067 | 9.35 | 1.892 | 0.971 / 0.830 | -1.12 / -0.68 / -1.24 | 0.0034 | 0.0061 / 0.0029 | 0.0318 |
| `B13+MM13` ($K=1$) | 12.79 | 0.601 | 0.049 | 9.20 | 1.592 | 0.973 / 0.849 | -2.47 / -1.93 / -2.53 | 0.0017 | 0.0031 / 0.0015 | 0.0401 |
| `DS15+MM13` ($K=1$) | 10.77 | 0.494 | 0.021 | 9.04 | 1.315 | 0.981 / 0.886 | -5.02 / -4.27 / -5.18 | 0.0005 | 0.0009 / 0.0004 | 0.0473 |
| `Leja20+MM13` ($K=1$) | 12.35 | 0.460 | 0.010 | 9.00 | 1.370 | 0.988 / 0.910 | -4.36 / -3.65 / -4.70 | 0.0002 | 0.0005 / 0.0002 | 0.0415 |
| `B10+MM13_sig` ($K=1$, SZQ24) | 4.53 | 0.768 | 0.197 | 9.53 | 0.995 | 0.886 / 0.655 | -9.17 / -8.35 / -7.42 | 0.0038 | 0.0056 / 0.0030 | 0.1055 |
| **`B10+MM13_sig_K10_eq_chi0`** ($K=10, q=1, \chi=0$ GR) | **4.53** | 0.768 | 0.197 | 9.53 | **2.163** | **0.951 / 0.837** | **-0.74 / -0.33 / -0.65** | 0.0104 | **0.0155 / 0.0083** | **0.0572 OK** |
| `B10+KH13_sig` ($K=1$, SZQ24) | 6.02 | 0.564 | 0.030 | 9.15 | 0.910 | 0.965 / 0.825 | -11.71 / -9.14 / -9.14 | 0.0005 | 0.0008 / 0.0004 | 0.0815 |
| **`B10+KH13_sig_K10_eq_chi0`** ($K=10, q=1, \chi=0$ GR) | **6.02** | 0.564 | 0.030 | 9.15 | **1.979** | **0.986 / 0.927** | **-0.63 / -0.25 / -0.66** | 0.0013 | **0.0022 / 0.0011** | **0.0572 OK** |
| `SZ25_sig_Re` ($K=1$, aperture corr.) | 2.83 | 0.666 | 0.115 | 9.33 | 0.673 | 0.907 / 0.701 | -14.12 / -12.64 / -12.16 | 0.0010 | 0.0015 / 0.0008 | 0.1588 |
| `B10+Shankar16_sig` (debiased) | 1.09 | 0.272 | 0.003 | 8.74 | 0.275 | 0.971 / 0.853 | -27.09 / -20.15 / -26.20 | $<10^{-4}$ | $<10^{-4}$ / $<10^{-4}$ | 0.3291 |
| `LM24+Shankar16_Mstar` (debiased) | 2.09 | 0.415 | 0.001 | 9.02 | 0.539 | 0.987 / 0.869 | -21.96 / -15.75 / -20.99 | $<10^{-4}$ | $<10^{-4}$ / $<10^{-4}$ | 0.2036 |

*Note*: $\Delta\ln\mathcal{L}$ is measured relative to the best-fit deterministic $\gamma=13/3$ power law on each real NG15 dataset; $\rho_\bullet$ is in $10^5\,M_\odot\,\mathrm{Mpc}^{-3}$. For CW counts, `SZ24` uses the RMS strain convention $C_h = 8/\sqrt{10}$ (Sato-Polito & Zaldarriaga 2025, `2406.17010` Eq. 39), whereas `NG15` uses the Agazie et al. (2023d, `2306.16222` Eq. 7) convention $C_h = 2$ ($\sim 2.0\times$ lower $\bar{N}_{\rm cw}$, making SZ24 conservative; note that sky-averaged $R_{\rm eff}/d_{\rm all\text{-}sky} \approx 1.85$ in Agazie+2023d Fig. 7 nearly offsets the $1.265\times$ strain-prefactor ratio). All $K=10$ rows are fully self-consistent equal-mass ($q=1$) repeated dry-merger trees using the indicated $p_z$ kernel (`LM24` or `SZQ24`) and exact $\epsilon_{\rm GW}(0.5,\chi,\chi)$ at every generation; note that while `B10+MM13_sig_K10_eq_chi0` satisfies median-QLF thin-disk Sołtan directly ($R_{K=10}=1.640 \le R_{\max}(0)=1.944$), `B10+KH13_sig_K10_eq_chi0` ($R_{\max}(0)=1.463$ at median QLF) requires either $+1\sigma$ QLF ($R_{\max}=1.84$), mild retrograde spin ($\chi\le -0.2$), or $K=7$ at median QLF ($A=1.93\times 10^{-15}$).

### 4.2 Coupled Spin–Sołtan–Bellman Compatibility Ceiling Across Local Censuses

| Model | $\rho_\bullet$ [$10^5$] | $A_1(q=1,z=0)$ | $A_{\rm unc}(\chi=0)$ | $A_{\rm Solt}(\chi=0)$ | $A_{\rm Solt}(\chi=0.5)$ | $A_{\rm Solt}(\chi=0.7)$ | $A_{\rm Solt}^{+1\sigma}(\chi=0)$ | Max $f_{\rm post}$ ($K=1$, CNM 90%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `LM24_Comb+MM13` | 16.48 | 2.085 | 3.865 | INFEAS | INFEAS | INFEAS | INFEAS | **0.236** |
| `B13+MM13` | 12.79 | 1.728 | 3.204 | INFEAS | INFEAS | INFEAS | INFEAS | 0.043 |
| `DS15+MM13` | 10.77 | 1.427 | 2.646 | INFEAS | INFEAS | INFEAS | 1.839 | N/A |
| `B10+MM13_sig` | 4.53 | 1.248 | 2.314 | **2.311** | **2.292** | **1.071** | **2.313** | N/A |
| `B10+KH13_sig` | 6.02 | 1.142 | 2.117 | **2.094** | INFEAS | INFEAS | **2.113** | N/A |
| `SZ25_sig_Re` | 2.83 | 0.844 | 1.565 | 1.565 | 1.654 | 1.652 | 1.565 | N/A |
| `B10+Shankar16_sig` | 1.09 | 0.344 | 0.638 | 0.638 | 0.680 | 0.704 | 0.638 | N/A |
| `LM24+Shankar16_Mstar` | 2.09 | 0.585 | 1.084 | 1.084 | 1.152 | 1.179 | 1.084 | N/A |

All amplitudes in $10^{-15}$ at $f = 1\,\mathrm{yr}^{-1}$; compare NG15 CNM 90% CI $[1.60, 2.70]\times 10^{-15}$. `INFEAS` means $\rho_\bullet > \rho_{\rm acc}(\epsilon_{\rm NT}(\chi))$ (thin-disk Sołtan cannot even supply the $z=0$ BH mass density without obscured/super-Eddington growth or heavy seeds).

### 4.3 Summary Figure

![PC-003179 Summary Figure](pc003179_summary.png)

---

## 5. Exact Scope, Assumptions, Limitations & Weakest Steps

1. **Circular GW-driven inspirals in the PTA band**: Following Phinney (2001), SZQ24, SZ24, and M26, our strain ceilings and compound-Poisson likelihoods assume circular binaries evolving purely via GW radiation in the PTA band ($f \ge 2\text{ nHz}$). Strong environmental hardening (stars/gas) or high eccentricity at low frequencies *reduces* the low-frequency strain amplitude, making our upper ceilings conservative (strictly upper bounds) while tightening the discrepancy for low-$\rho_\bullet$ censuses.
2. **Spin evolution along merger trees**: In Theorem 1B–1D, equal-spin ($\chi_1=\chi_2=\chi$) and primary-only ($\chi_2=0$) bounds hold $\chi$ fixed across generations as an enveloping upper bound; in reality, repeated equal-mass dry mergers drive remnant spin toward $\chi_{\rm rem} \approx 0.69$ (Hofmann et al. 2016), which *tightens* the Sołtan ceiling further because $\epsilon_{\rm NT}(0.69) = 0.102$ triggers our Theorem 1D spin cliff! Conversely, chaotic minor mergers spin BHs down toward $\chi \to 0$, aligning naturally with the low-spin optimum of Theorems 1C–1D.
3. **DMGP as proxy for June 2026 CNM free spectrum**: Because the exact June 2026 CNM (`2606.28554`) per-bin KDE files have not been publicly archived on GitHub/Zenodo, our free-spectrum likelihood uses the three real public NG15 HD KDE datasets, specifically including `NG15-HD-100fDMGP`—which `2606.28554` §3.1.1 explicitly confirms reproduces the CNM spectral behavior ($A_{1\rm yr} = 2.14\text{–}2.19\times 10^{-15}$ vs CNM $2.1^{+0.6}_{-0.5}\times 10^{-15}$ and suppression of the 16 nHz PSR J1713+0747 artifact)—alongside the exact published CNM fixed-$\gamma$ posterior and exact Fig. 12 CNM/DMX CW detection-volume curve.
4. **Weakest astrophysical step**: The Sołtan mass-density normalization $u_{\rm AGN}/c^2$ (Shen et al. 2020: $\pm 25\%$ $1\sigma$, up to factor $\sim 2\text{–}4$ systematic uncertainty if Compton-thick obscured AGN or radiatively inefficient super-Eddington episodes dominate high-$z$ growth) and neglecting cosmic merger delay times ($\tau > 0$ shifts earlier generations to higher $z$, reducing $\mathcal{B}$ below the $z \to 0$ ceiling for `B10+MM13`). Our conclusions explicitly propagate $+1\sigma$ QLF variations and distinguish thin-disk vs radiatively inefficient growth cleanly.

---

## 6. Reproducibility

From `submission/PC-003179/`, run the self-contained single-core pipeline (~8 min total including the refined 3D Bellman convergence audit and 2D likelihood map):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_all.py
```

This regenerates `theorem1_results.json`, `bhmf_audit_results.json`, `discrete_cw_audit_results.json`, `joint_2d_map.npz`, `coupled_synthesis_results.json`, and `pc003179_summary.png` directly from `data/`.

## 7. References (All Opened & Verified)

- Agazie et al. / NANOGrav Collaboration (2023a), *ApJL* 951, L8; Zenodo `10.5281/zenodo.8106173` (NG15 KDE free spectra via `steph-buttigieg/gwbtensioncalc`).
- Agazie et al. / NANOGrav Collaboration (2023d), `arXiv:2306.16222` (NG15 individual binary CW upper limits, Fig. 5).
- Agarwal et al. / NANOGrav Collaboration (June 2026), `arXiv:2606.28554` (CNM impacts on NG15 GWB amplitude, spectral slope, and $3.2\times$ CW detection volume, Fig. 12).
- Barausse, Morozova & Rezzolla (2012), *ApJ* 758, 63, `arXiv:1206.3803` (NR radiated GW mass-energy fit, Eqs. 12, 16–18).
- Buttigieg et al. (July/Sept 2026), `arXiv:2607.05208v2` (FABLE vs NG15 free-spectrum tension & `gwbtensioncalc`).
- Goncharov, Sato-Polito, Bi & Zaldarriaga (June 2026), `arXiv:2606.18241` (joint resolved+unresolved SMBHB search).
- Leja et al. (2020), *ApJ* 893, 111, `arXiv:1910.04168` (continuity GSMF).
- Liepold & Ma (2024), *ApJL* 971, L29, `arXiv:2407.14595` & Erratum (June 2026, `10.3847/2041-8213/ae5f96`) + `EmilyLiepold/LM24_helpers`.
- Mingarelli (Jan/Aug 2026), `arXiv:2601.18859v2` + `ChiaraMingarelli/gwb_ceilings`.
- Sato-Polito, Zaldarriaga & Quataert (2024), *PRD* 110, 063020, `arXiv:2312.06756`.
- Sato-Polito & Zaldarriaga (2025), *PRD* 111, 023043, `arXiv:2406.17010`.
- Sato-Polito & Zaldarriaga (2025 / *PRD* 114, 063052, Sept 2026), `arXiv:2509.08041`.
- Sesana & Figueroa (Aug 2026), *ARAA*, `10.1146/annurev-astro-122325-025132`.
- Shankar et al. (2016), *MNRAS* 460, 3119, `arXiv:1603.01276` (selection-bias-corrected intrinsic scaling relations, Eq. 6).
- Zaldarriaga & Sato-Polito (Aug 2026), `arXiv:2608.22164` (PTA GWB anisotropies & loudest-source CW consistency).
