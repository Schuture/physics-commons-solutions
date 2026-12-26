# PC-004198: Gauge-Invariant Structure-Dependent $2\pi 3\gamma^{(*)}$ Amplitude and One-Loop / Double-Real Phenomenology for Radiative Pion-Pair Production

## 1. Executive Summary and Scope

**Verdict: `partial`.**

The full problem asks for (i) fully differential NNLO QED corrections matched to soft-photon resummation for tagged-photon $e^+e^-\to\pi^+\pi^-\gamma$ and $e^+e^-\to\mu^+\mu^-\gamma$, and (ii) a gauge-invariant structure-dependent $2\pi 3\gamma^{(*)}$ amplitude beyond dressed pointlike pions (`FsQED`/`F\times sQED`/`GVMD`), implemented in a generator with uncertainty estimates and the resulting shift in the extracted $\pi^+\pi^-$ spectrum (and $a_\mu^{\text{HVP}}$).

After auditing the 2025–2026 literature (Sec. 2), **both** parts remain genuinely open as of December 2026; in particular, `arXiv:2609.00912` (McMule disperon QED) explicitly highlights $\gamma^*\gamma^*\gamma\to\rho(770)\to\pi\pi$ and beyond-pion-pole $2\pi 3\gamma^{(*)}$ as open, while `arXiv:2607.24642` (BabaYaga@NLO FsQED) quotes only an unprinted qualitative estimate ("below the permille level") for neutral pseudoscalar poles.

Here we construct, verify, and execute in standalone C/Python generators:

1. **Exact gauge-invariant $2\pi 3\gamma^{(*)}$ amplitude library** (`verify_tensors.py`): 11 building blocks covering `FsQED`, neutral pseudoscalars $P=\pi^0,\eta,\eta'$, scalars $S=f_0(500),f_0(980)$ ($\rho^0\gamma$ and $\pi^\pm$-brem), axial-vectors $A=f_1(1285),f_1'(1420),a_1^0(1260)$ (3-multiplet VMD from Hoferichter–Kubis–Zanke `arXiv:2307.14413`), tensor $T=f_2(1270)$ (helicity-2, $\rho^0\gamma$ and $\pi^\pm$-brem), $\mathcal{O}(p^4)$ ChPT polarizability ($L_9+L_{10}$), exact $U(1)_{\text{em}}$-invariant charged $a_1^\pm$ and anomalous $\rho^\pm$ RChT exchanges, and the low-energy scalar-QED Euler–Heisenberg (EH) pion-box $\to\rho^0$ contact amplitude. All 11 pass off-shell Ward–Takahashi identities on all three photon legs ($W_{1,2,3}\le 2.1\times 10^{-16}$), Bose symmetry ($B_{12},B_{23}\le 3.4\times 10^{-16}$), $C$-parity $C(3\gamma)=-1$ ($\le 3.7\times 10^{-16}$), Landau–Yang ($|A\to\gamma(0)\gamma(0)|=0.0$), and Low's soft-photon scaling.
2. **Exact 1-loop $(2\gamma^*,\text{FSR})$ virtual generator** (`sd_1loop_fast.c`): computes the $C$-even ($\times\text{Born ISR}^*$, shifting $d\sigma/dM_{\pi\pi}$ and $a_\mu^{\pi\pi}$) and $C$-odd ($\times\text{Born FSR}^*$, shifting $A_{\text{FB}}$) interferences for all 11 channels ($P,S,A,T,\text{ChPT}_{\text{pol}},\pi\text{-box}_{\text{EH}}$) across the four RadioMonteCarLow 2 Phase I setups (`KLOE-I LA`, `KLOE-II SA`, `BESIII-like`, `B`), including $s$- and $t+u$-channels for $P,S,\text{ChPT}_{\text{pol}}$ and $s$-channel for $A,T,\pi\text{-box}_{\text{EH}}$. Validated against exact KPPR $\pi^0\to e^+e^-$ ($\text{Im }A_{\text{KPPR}}$ relative error $1.54\times 10^{-10}$, $\mathcal{B}=6.304\times 10^{-8}$), exact analytic $f_0,f_2$ coefficient tensors ($1.4\times 10^{-16}$–$1.4\times 10^{-15}$), direct 3D massive box limits for projective Cheng–Wu `mode=0/1` ($0.45\%$/$0.78\%$ at $M_v=0.01\text{ GeV}$), exact $u=\pm t(k^-\leftrightarrow k^+,W_{\text{sw}})$ crossing ($10^{-16}$), and MC + loop-grid + $\epsilon_{\text{cw}}$ convergence tables.
3. **Exact tree-level double-real generator** (`dr_2pi3g.c`): computes $e^+e^-\to\pi^+\pi^-\gamma\gamma$ (exact `ISR-ISR`, `FSR-FSR`, `ISR-FSR`, checked for zero positivity and zero Cauchy–Schwarz violations) interfered with all 14 $2\pi 3\gamma^*$ channels (including $S_{\text{brem}}$, $a_1^\pm$ RChT, and $\rho^\pm$ RChT) at $q_1^2=s, q_2^2=q_3^2=0$, with `2k → 10k → 40k` convergence.
4. **LO normalization benchmark** (`lo_bench.c`): reproduces McMule `arXiv:2610.09680` Table 1 LO $e^+e^-\to\mu^+\mu^-\gamma$ cross sections to $<1\sigma$ (`KLOE-LA`: $0.87745(406)$ vs $0.87920$, `BESIII`: $0.26760(183)$ vs $0.26802$, `B`: $0.01727(29)$ vs $0.01750$), while documenting a **1000× unit typo** in Table 1 of `arXiv:2610.09680` (`\mu b` printed instead of `nb`).

**Headline quantitative finding (controlled $\sqrt{s}=1.02\text{ GeV}$ regime, $N_{\text{acc}}=4000$, $N_s=12, N_{tu}=10, \epsilon_{\text{cw}}=10^{-6}$):**
- **KLOE-I large-angle (`KLOE-LA`, $0.10\le M_{\pi\pi}^2\le 0.85\text{ GeV}^2$):** The combined 1-loop $(2\gamma^*,\text{FSR})$ resonance sum (`P+S+A+T`, excluding un-unitarized `pi_box_EH`) shifts the integrated cross section by **`-4.686e-4`** (`-0.0469%`, model envelope from parameter scan below) and shifts the HVP integral by **`Delta a_mu^{pipi} = -2.547 × 10^-11`** (out of $a_\mu^{\pi\pi}=4820.01\times 10^{-11}$ in this window). It is overwhelmingly dominated by the broad scalar $f_0(500)/\sigma$ $t+u$-channel (`-4.655(86)e-4`, `-2.623 × 10^-11`), **27.5× larger** than the total neutral pseudoscalar sum $\pi^0+\eta+\eta' = +1.693\times 10^{-5}$ (`+0.202 × 10^-11`), while the unsuppressed $s$-channel $a_1^0(1260)$ (`-5.592(103)e-5`) and $f_2(1270)$ (`+5.849(111)e-5`) cancel strongly. The shift is **41.8% (~42%) of** (same sign as) McMule's `FsQED` `beyond (q_e^4 q_\pi^4)` estimate `-1.122(3)e-3` (`arXiv:2609.00912` Table `tab:impactbeyond`). Across the 11-variation hadronic parameter scan (Sec. 6.4), the `KLOE-LA` envelope spans `SUM P+S+A+T in [-5.872e-4, -2.272e-4]` ($\Delta a_\mu^{\pi\pi}\in[-3.209, -1.192]\times 10^{-11}$).
- **KLOE-II small-angle (`KLOE-SA`, $0.35\le M_{\pi\pi}^2\le 0.95\text{ GeV}^2$):** `SUM P+S+A+T` is **`-2.494e-6`** (`Delta a_mu^{pipi} = -0.0117 × 10^-11`), 10.7× smaller than McMule's `-2.66(1)e-5`.
- **High-energy breakdown (`BESIII` $\sqrt{s}=4\text{ GeV}$, `B` $\sqrt{s}=10\text{ GeV}$):** Naive fixed-pole VMD extrapolations of $t+u$-channel $P,S$ and the un-unitarized `pi_box_EH` contact operator grow sharply relative to Born $1/s$ (e.g. `pi_box_EH` reaches `+11.56%` at `BESIII` and `+95.5%` at `B`, and `f0(500)` `-1.14%` at `BESIII`), proving explicitly that asymptotic short-distance/pQCD damping is mandatory beyond $\sim 1\text{ GeV}$.
- **Double-real $e^+e^-\to\pi^+\pi^-\gamma\gamma$ ($N_{\text{acc}}=40000$):** In `KLOE-LA-2g` ($\sigma_{\text{LO}}^{(2\gamma)}/\sigma_{\text{LO}}^{(1\gamma)} = 9.42\%$), $f_0(500)$ brem reaches `-2.106(24)e-3` of $\sigma_{\text{LO}}^{(2\gamma)}$ (`-1.984e-4` of $\sigma_{\text{LO}}^{(1\gamma)}$), and charged $a_1^\pm$ RChT reaches `+2.932(39)e-4` — **8.9× larger** than $\mathcal{O}(p^4)$ `ChPT_pol` (`+3.287(32)e-5`), highlighting $\mathcal{O}(p^6)$ resonance enhancement. In `BESIII-2g`, $f_2(1270)\to\rho\gamma$ reaches `+1.77(17)%` of $\sigma_{\text{LO}}^{(2\gamma)}$ (`+8.97e-4` of $\sigma_{\text{LO}}^{(1\gamma)}$).

**What remains genuinely open (not claimed here):** full two-loop NNLO $2\to 3$ QED (virtual-virtual, real-virtual, double-real) for $e^+e^-\to\mu^+\mu^-\gamma$ and $e^+e^-\to\pi^+\pi^-\gamma$ matched to soft-photon resummation; full 1-loop dispersive (Khuri–Treiman / Muskhelishvili–Omnès) unitarization of $\gamma^*\gamma^*\gamma\to\pi\pi$ beyond narrow-width/Breit–Wigner poles; $t+u$-channel 1-loop pentagon/box integrals for $A,T$ (degree 7–8 in loop momentum $\ell$) and charged $a_1^\pm,\rho^\pm$ RChT; and full 1-loop scalar-QED pion box (replacing the low-energy EH limit).

---

## 2. Literature Audit (Opened Sources Only)

All papers below were downloaded and inspected directly from their arXiv source tarballs (plus the live PDG 2026 JSON API):

| Reference | Scope | Status of PC-004198 Gap |
|---|---|---|
| RadioMonteCarLow 2 Phase I, *SciPost Phys. Comm. Rep.* 9 (2025), [`arXiv:2410.22882`](https://arxiv.org/abs/2410.22882) | Benchmarked 7 MC codes at NLO / partial NNLO ISR | Sec. 6 (`outlook.tex`) poses missing NNLO $2\to 3$ QED and dispersive $2\pi 3\gamma^{(*)}$ |
| Budassi et al., *JHEP* 05 (2026) 221, [`arXiv:2601.19530`](https://arxiv.org/abs/2601.19530) | NLOPS matching in BabaYaga@NLO | No beyond-FsQED $2\pi 3\gamma^{(*)}$ |
| Petit Rosas, Shekhovtsova, Torres Bobadilla, *Phys. Lett. B* 881 (2026) 140864, [`arXiv:2603.13171`](https://arxiv.org/abs/2603.13171) | GVMD radiative return (excluding $1\gamma^*$ VP) | No beyond-FsQED $2\pi 3\gamma^{(*)}$ |
| Carloni Calame, Ghilardi, et al., [`arXiv:2603.28621`](https://arxiv.org/abs/2603.28621) | Full NLO GVMD for $e^+e^-\to\pi^+\pi^-\gamma$ in BabaYaga@NLO (Table 1 6-res BW VFF used here) | No beyond-FsQED $2\pi 3\gamma^{(*)}$ |
| Dave, Paltrinieri, et al., *Phys. Lett. B* 881 (2026) 140952, [`arXiv:2604.16251`](https://arxiv.org/abs/2604.16251) | 1-loop tensor decomposition of $e^+e^-\to\pi^+\pi^-\gamma$ to $\mathcal{O}(\epsilon^2)$ | Technical input for future 2-loop, not $2\pi 3\gamma^{(*)}$ |
| Pozzoli & Torres Bobadilla, [`arXiv:2607.03343`](https://arxiv.org/abs/2607.03343) | Planar 2-loop 4-point MIs for ISC | Partial 2-loop ISC integrals only |
| Carloni Calame, Ghilardi, et al., *Phys. Rev. D* 114 (2026) 076022, [`arXiv:2607.24642`](https://arxiv.org/abs/2607.24642) | Full NLO FsQED in BabaYaga@NLO + qualitative neutral pseudoscalar-pole remark | States only "below the permille level" with no formulas/tables; leaves other beyond-FsQED open |
| Fang, Kollatzsch, Signer, Zoller, [`arXiv:2609.00912`](https://arxiv.org/abs/2609.00912) | Disperon QED NLO for $e^+e^-\to\pi^+\pi^-\gamma$ in McMule (`ISC + q_e^5 q_\pi^3 + beyond q_e^4 q_\pi^4`) | Explicitly leaves $\gamma^*\gamma^*\gamma\to\rho(770)\to\pi\pi$ and beyond-pion-pole $2\pi 3\gamma^{(*)}$ open (`conclusion.tex`) |
| Fang, Gündogdu, Kollatzsch, et al., [`arXiv:2610.09680`](https://arxiv.org/abs/2610.09680) | NNLO ISC + resummed VPC for $e^+e^-\to\mu^+\mu^-\gamma$ in McMule | Leaves NNLO ISC for $\pi^+\pi^-\gamma$ and full NNLO $2\to 3$ open; **Table 1 prints `\mu b` instead of `nb` (1000× typo verified in Sec. 4)** |
| Delorme et al., [`arXiv:2611.07067`](https://arxiv.org/abs/2611.07067) | Amplitude-level YFS resummation (CEEX/ACRAIC) for $e^+e^-\to\pi^+\pi^-(\gamma)$ to $\mathcal{O}(\alpha^2 L)$ | No 2-loop boxes / 2-loop sQED pion vertex / full $2\to 3$ NNLO |
| Hoferichter, Kubis, Zanke, *JHEP* 08 (2023) 209, [`arXiv:2307.14413`](https://arxiv.org/abs/2307.14413) | Axial-vector BTT structures, 3-multiplet VMD, Table 3 couplings, $U(3)$ mixing | Hadronic input used here |
| Danilkin, Hoferichter, Stoffer (2021), [`arXiv:2105.01666`](https://arxiv.org/abs/2105.01666) | Scalar BTT structures $T_{1,2}^{\mu\nu}$, Schuler TFF, $f_0(980)$ $\Gamma_{\gamma\gamma}=0.31(5)\text{ keV}$ | Hadronic input used here |
| PDG 2026 live JSON API (`pdgapi.lbl.gov/summaries/...`) | Masses, widths, and branching fractions (`S009`, `S014`, `M002`, `M001`, `M004`, `M009`, `M003`, `M005`, `M008`, `M014`) | Hadronic input used here |

---

## 3. Exact $2\pi 3\gamma^{(*)}$ Amplitude Construction and Symmetry Verification

### 3.1 Conventions, $C$-Parity Selection Rule, and Hadronic Couplings

Metric $g=\mathrm{diag}(+1,-1,-1,-1)$, Levi-Civita $\epsilon^{0123}=+1$, all three photon momenta $q_1,q_2,q_3$ **incoming**, pion momenta $p_+,p_-$ **outgoing** ($q_1+q_2+q_3 = p_+ + p_- \equiv P$). We strip $e^3$ from $\mathcal{H}^{\mu_1\mu_2\mu_3}(q_1,q_2,q_3;p_+,p_-)$.

- **$C$-parity:** $C(3\gamma)=(-1)^3=-1 \implies \mathcal{H}^{\mu_1\mu_2\mu_3}(q_1,q_2,q_3;p_-,p_+) = -\mathcal{H}^{\mu_1\mu_2\mu_3}(q_1,q_2,q_3;p_+,p_-)$. Thus $\pi^+\pi^-$ is strictly $C$-odd ($P$-wave $\rho^0$-dominated). Consequently:
  - In **1-loop $e^+e^-\to\pi^+\pi^-\gamma$**, $(2\gamma^*,\text{FSR})\times \text{Born ISR}^*$ ($q_e^4 q_\pi^4$) is **$C$-even** and shifts $d\sigma/dM_{\pi\pi}$ and $a_\mu^{\text{HVP}}$; $(2\gamma^*,\text{FSR})\times \text{Born FSR}^*$ ($q_e^3 q_\pi^5$) is **$C$-odd** and shifts $A_{\text{FB}}$.
  - In **double-real $e^+e^-\to\pi^+\pi^-\gamma\gamma$**, $\mathcal{H}$ interferes with `ISR-ISR` ($q_e^4 q_\pi^4$) and `FSR-FSR` ($q_e^2 q_\pi^6$), while `ISR-FSR` ($C$-even in $\pi^+\pi^-$) vanishes identically upon $p_+\leftrightarrow p_-$ integration.
- **Helicity suppression & Landau–Yang:** In the $s$-channel ($q_1+q_2=Q$), $P$ and $S$ are helicity-suppressed ($\sim m_e/\sqrt{s}$), whereas $A$ ($1^{++}$, both loop photons off-shell so Landau–Yang does not forbid it) and $T$ ($2^{++}$) are unsuppressed. In the $t/u$-channels, none of $P,S,A,T$ are helicity-suppressed.
- **Relative sign fixing:** For every pole channel ($P,S,A,T$), the effective coupling enters squared ($F_P^2, (F_1^S)^2, C_{s,a_1,a_2}^2, g_{T\gamma\gamma}^2$), and the remaining sign of $g_{\rho\pi\pi}/g_{\rho\gamma}>0$ is fixed unambiguously by $F_\pi^V(0)=+1$.
- **Exact $U(3)$ and isospin assignments (verified against PDG 2026 widths):**
  - $\rho$: $M=0.77511$, $\Gamma=0.1491\text{ GeV}$ (energy-dependent $P$-wave width in $J_\rho^\tau$), $|g_{\rho\pi\pi}|=5.98$, $|g_{\rho\gamma}|=4.96$; $\rho'$: $(1.465, 0.400)$, $\rho''$: $(1.720, 0.250)$; $\omega$: $(0.78266, 0.00868, |g_{\omega\gamma}|=16.51)$; $\phi$: $(1.019460, 0.004249)$.
  - $\pi^0$: $M=0.1349768, \Gamma=7.81\text{ eV}, F_{\pi^0}=0.2739\text{ GeV}^{-1}$ ($\Gamma_{\pi^0\to\gamma\gamma}=7.72\text{ eV}$; $\Gamma_{\omega\to\pi^0\gamma}=681$ vs $729\text{ keV}$; $\Gamma_{\rho^0\to\pi^0\gamma}=59.6$ vs $70\text{ keV}$).
  - $\eta$: $M=0.547862, \Gamma=1.31\text{ keV}, F_\eta=0.2738\text{ GeV}^{-1}$; $U(3)$ flavor basis at $\phi_P=40^\circ$: $(c_{\rho\rho}, c_{\omega\omega}, c_{\phi\phi}) = (1.1801, 0.1311, -0.3112)$ (sum $=1.000000$, ensuring $F_\eta(0,0)=F_\eta$ identically in $V_1$, while $V_2$ uses $c_{\rho\rho} F_\eta g_{\rho\gamma}$; checks $\Gamma_{\rho^0\to\eta\gamma}=45.6$ vs PDG $45\text{ keV}$).
  - $\eta'$: $M=0.95778, \Gamma=0.188\text{ MeV}, F_{\eta'}=0.3438\text{ GeV}^{-1}$ (PDG 2026 `M002`: $\mathcal{B}(\gamma\gamma)=0.02307(33)$, $\mathcal{B}(\rho^0\gamma)=0.2948(35)$, $\mathcal{B}(\omega\gamma)=0.0252(7)$); $(c_{\rho\rho}, c_{\omega\omega}, c_{\phi\phi}) = (0.6731, 0.0748, 0.2521)$ (sum $=1.000000$; checks $\Gamma_{\eta'\to\rho^0\gamma}=43.4$ vs $55.4\text{ keV}$, $\Gamma_{\eta'\to\omega\gamma}=5.30$ vs $4.74\text{ keV}$).
  - $f_0(500)/\sigma$: $M=0.450, \Gamma=0.500\text{ GeV}, \Gamma_{\gamma\gamma}=1.7\text{ keV}\Rightarrow F_1^S=0.3005$, $g_{\sigma\pi\pi}=3.10\text{ GeV}$. $f_0(980)$: $M=0.990, \Gamma=0.050\text{ GeV}, \Gamma_{\gamma\gamma}=0.31(5)\text{ keV}$ (`2105.01666`) $\Rightarrow F_1^S=0.0865$. (In `sd_1loop_fast.c`, $S\to\gamma^*\gamma^*$ uses factorized monopole VMD $M_\rho^4/[(M_\rho^2-q_1^2)(M_\rho^2-q_2^2)]$, while `verify_tensors.py` and `dr_2pi3g.c` use the Schuler $F_1+F_2$ TFF.)
  - $f_1(1285)$: $M=1.2818, \Gamma=0.0230\text{ GeV}$, HKZ `2307.14413` Table 3 default (`no phi gamma` fit): $C_s=0.95(13), C_{a_1}=-0.16(18), C_{a_2}=0.47(25)$ (alternate `with phi gamma`: $0.76, -0.07, 0.09$). $f_1'(1420)$: $M=1.4263, \Gamma=0.0545\text{ GeV}$, $U(3)$ $\rho\rho$ amplitude ratio $-0.504$ ($\theta_A=62^\circ$). $a_1^0(1260)$: $M=1.230, \Gamma=0.420\text{ GeV}$, exact $I=1\times I=0$ $\rho^0\omega$ coupling (ratio $0.672$, since $a_1^0\to\rho^0\rho^0$ is forbidden by $G$-parity/isospin).
  - $f_2(1270)$: PDG 2026 $M=1.2754, \Gamma=0.1866\text{ GeV}, \mathcal{B}(\gamma\gamma)=1.42(24)\times 10^{-5}\Rightarrow \Gamma_{\gamma\gamma}=2.650\text{ keV}, g_{T\gamma\gamma}=0.2492$.
  - $\text{ChPT}_{\text{pol}}$ ($\mathcal{O}(p^4)$ $L_9+L_{10}$): $\mathcal{L}_{\text{pol}}=-\frac{c_{\text{pol}}}{2} F_{\mu\nu}F^{\mu\nu}\pi^+\pi^-$, $c_{\text{pol}}=\pi m_\pi(\alpha_\pi-\beta_\pi)=0.022826\text{ GeV}^{-2}$ (COMPASS $4.0\pm 1.8\times 10^{-4}\text{ fm}^3$; $\mathcal{O}(p^4)$ ChPT $5.29\times 10^{-4}\text{ fm}^3\Rightarrow 0.030204\text{ GeV}^{-2}$).
  - Charged RChT (`dr_2pi3g.c`): $a_1^\pm\to\pi^\pm\gamma$ ($\Gamma=640\text{ keV}\Rightarrow g_A=0.5422\text{ GeV}^{-1}$; note Proca derivative coupling $F_{\mu\nu}D^{[\mu}a_1^{\nu]}$ decouples as $M_A\to\infty$ to an $\mathcal{O}(p^6)$ operator, `shape_rel_diff = 0.331` vs $\mathcal{O}(p^4)$ $L_{10}$); $\rho^\pm\to\pi^\pm\gamma$ ($\Gamma=68\text{ keV}\Rightarrow g_{\rho\pi\gamma}=0.7281\text{ GeV}^{-1}$, $\omega$-VMD on each photon leg).
  - $\pi\text{-box}_{\text{EH}}\to\rho^0$: exact Schwinger complex-scalar Euler–Heisenberg Lagrangian $\mathcal{L}_{\text{EH}}=\frac{\alpha^2}{1440 m_\pi^4}[7(F^2)^2 + (F\tilde F)^2]$ (verified in `sympy`), replacing one photon leg by $\rho^0$ via VMD ($c_{\text{EH}}=g_{\rho\gamma}/(720\pi^2 m_\pi^4)$).

### 3.2 Off-Shell Verification Table (`data/verify_tensors.txt`)

All 11 tensors tested at generic off-shell kinematics ($q_1^2, q_2^2, q_3^2\neq 0$):

| Block | norm | $W_1$ | $W_2$ | $W_3$ | $B_{12}$ | $B_{23}$ | $C(-1)$ | Low $E_3\to 0$ scaling |
|---|---|---|---|---|---|---|---|---|
| 1. `FsQED` | 4.368e+02 | 1.1e-16 | 9.8e-17 | 1.6e-16 | 1.8e-16 | 1.0e-16 | 2.0e-16 | $E_3^{-1}$ |
| 2. `P (pi0)` | 2.216e+00 | 3.0e-17 | 3.2e-17 | 2.8e-17 | 1.0e-16 | 0.0e+00 | 0.0e+00 | $E_3^{+1}$ |
| 3a. `S->rho g` | 6.350e+02 | 2.2e-17 | 5.0e-17 | 6.5e-17 | 9.0e-17 | 1.4e-18 | 0.0e+00 | $E_3^{+1}$ |
| 3b. `S brem` | 3.020e+02 | 5.2e-17 | 5.3e-17 | 8.9e-17 | 9.7e-17 | 5.9e-18 | 0.0e+00 | $E_3^{-1}$ |
| 4. `A (f1)` | 1.602e+00 | 7.3e-17 | 6.9e-17 | 7.0e-17 | 6.9e-17 | 4.9e-17 | 0.0e+00 | $E_3^{+1}$ |
| 5a. `T->rho g` | 2.746e+01 | 1.7e-16 | 2.1e-16 | 1.2e-16 | 1.3e-16 | 1.3e-16 | 0.0e+00 | $E_3^{+1}$ |
| 5b. `T brem` | 1.626e+01 | 9.1e-17 | 1.2e-16 | 1.5e-16 | 1.2e-16 | 0.0e+00 | 0.0e+00 | — |
| 6a. `ChPT pol` | 1.472e+00 | 3.1e-17 | 5.1e-17 | 3.6e-17 | 1.7e-16 | 0.0e+00 | 0.0e+00 | $E_3^{-1}$ |
| 6b. `a1+- RChT` | 3.059e-01 | 1.1e-16 | 7.3e-17 | 1.7e-16 | 2.4e-16 | 1.6e-16 | 3.7e-16 | $E_3^{-1}$ |
| 6c. `rho+- RChT` | 5.254e+00 | 2.7e-17 | 6.5e-17 | 1.2e-16 | 1.7e-16 | 3.4e-16 | 3.4e-16 | — |
| 7. `pi-box->rho` | 5.291e+01 | 5.6e-17 | 3.8e-17 | 6.3e-17 | 9.5e-17 | 0.0e+00 | 0.0e+00 | — |

Landau–Yang check: $|A\to\gamma(0)\gamma(0)| = 0.0$.

---

## 4. LO Normalization Benchmark vs McMule `arXiv:2610.09680` (`data/lo_bench.txt`)

Using the exact cuts of `arXiv:2609.00912` Eqs. (3.8), (3.11)–(3.13) / `arXiv:2610.09680` ($N=80{,}000$; `pi+pi-gamma` uses the 6-resonance BW VFF of `arXiv:2603.28621` Table 1; Born Ward check `Ward_ISR=7.82e-8`, `Ward_FSR=1.21e-15`):

| Scenario ($\sqrt{s}$) | $\sigma_{\text{LO}}^{\mu\mu\gamma}$ (nb) | `2610.09680` T1 (relabeled nb) | Ratio | $\sigma_{\text{LO}}^{\pi\pi\gamma}$ (nb) | $A_{\text{FB,LO}}^{\pi\pi\gamma}$ |
|---|---|---|---|---|---|
| `KLOE-LA` (1.02 GeV) | $0.87745\pm 0.00406$ | $0.87920$ | $0.99801$ | $2.67755$ (ISR $2.40728$, FSR $0.26816$, IFI $2.11\times 10^{-3}$) | $-0.07582$ |
| `KLOE-SA` (1.02 GeV) | $3.72585\pm 0.01367$ | — | — | $16.70360$ (ISR $16.68713$, FSR $0.01800$, IFI $-1.52\times 10^{-3}$) | $+0.00131$ |
| `BESIII` (4.00 GeV) | $0.26760\pm 0.00183$ | $0.26802$ | $0.99844$ | $0.08434$ (ISR $0.08430$, FSR $0.00005$, IFI $-2.14\times 10^{-6}$) | $+0.00227$ |
| `B` (10.0 GeV) | $0.01727\pm 0.00029$ | $0.01750$ | $0.98725$ | $0.00998$ (ISR $0.00998$, FSR $0.00000$, IFI $2.79\times 10^{-8}$) | $-0.15018$ |

**Unit typo note:** Table 1 of `arXiv:2610.09680` (lines 344–349 of `main.tex`) prints `$\sigma_0~/~\mu b$` with entries `0.8792, 0.26802, 0.017498`. Since the Born total cross section $\sigma_0(e^+e^-\to\mu^+\mu^-) = 4\pi\alpha^2/(3s)$ is $83.48, 5.43, 0.869\text{ nb}$ at $\sqrt{s}=1.02, 4, 10\text{ GeV}$, those entries are unambiguously **nb**, not $\mu\text{b}$ ($1000\times$ typo).

---

## 5. One-Loop Integration Method, Self-Tests, and Convergence

### 5.1 Numerical Method (`sd_1loop_fast.c`)

- **$s$-channel triangles (all 11 channels):** Exact 1D analytic integration in Feynman parameter $t\in[0,1]$ (with numerically stable Vieta roots and 16-pt GL fallback for $|r_i|>2$), exact quadratic pinch root $u_*$ with square-root desingularization $u=u_*\pm v^2$, 24-cell Wick-rotated spherical 5-design tensor reduction (degree $\le 4$ for $A$ with HKZ 3-multiplet partial-fractioned VMD; degree $\le 3$ otherwise), and exact 15-node 2D polynomial precomputation in $(u,v=(1-u)(1-t))$ independent of $(M_1,M_2)$ (363× speedup, identical to direct evaluation to all 4 printed digits).
- **$t+u$-channel 4-point boxes ($P,S,\text{ChPT}_{\text{pol}}$):** Partial-fractioned into $(0,0)-(M_1,0)-(0,M_2)+(M_1,M_2)$. The fully massive $(M_1,M_2)$ box uses 2D analytic-in-$t$ integration; the three massless/semi-massless boxes use exact projective Cheng–Wu reduction (`mode=0`: $x_2$ linear; `mode=1`: $x_3$ linear, with exact analytic $I$-by-parts formulas and real breakpoints of $\mathrm{Re}\,A=0, \mathrm{Re}\,B=0$). Numerators are precomputed into the exact bilinear-linear tensor `C[a][b][c], D[a][c]`. Exact $C$-parity crossing $u=+t(k^-\leftrightarrow k^+, W_{\text{sw}})$ for ISR ($C$-even) and $u=-t(k^-\leftrightarrow k^+, W_{\text{sw}})$ for FSR ($C$-odd) is used (verified to $10^{-16}$).
- **Wick normalization:** By the optical theorem, $2\,\mathrm{Im}\,\mathcal{M} = \tfrac{1}{2!}\int d\Phi_2\,[\mathcal{H}_s+\mathcal{H}_t+\mathcal{H}_u](\ell,Q-\ell)[\mathcal{M}_0(\ell)+\mathcal{M}_0(Q-\ell)] = \int d\Phi_2\,[\mathcal{H}_s+\mathcal{H}_t+\mathcal{H}_u](\ell,Q-\ell)\mathcal{M}_0(\ell)$: the two internal photon attachments on the distinguishable $e^-\to e^+$ line cancel the identical-photon factor $\tfrac{1}{2!}$ ($S_{\text{sym}}=1$, confirmed independently by plugging `sd_1loop_fast.c`'s `eval_num_s_pt` directly into $\pi^0\to e^+e^-$ to obtain $\mathcal{B}=6.3042\times 10^{-8}$ rather than $1.5761\times 10^{-8}$). Including the spin average $\tfrac{1}{4}$, interference factor $2\,\mathrm{Re}$, and loop measure $+i/(16\pi^2)$, the interference is $\overline{|\mathcal{M}|^2_{\text{int}}} = -\frac{e^8}{32\pi^2}\mathrm{Im}(B^*\mathcal{I})$ (`norm = 0.5 * pow(4.0*PI*ALPHA, 4.0) / (16.0*PI*PI)` in `sd_1loop_fast.c:1172`; an earlier pre-audit draft carried a spurious $S_{\text{sym}}=\tfrac{1}{2}$ factor of $0.25$, caught by `@pc006586` and fixed before regenerating all `data/sd_*.{txt,csv}` files, with `sd_scan_500.txt` rescaled by exact linearity `2.0x`).
- **HVP shift:** $\Delta a_\mu^{\pi\pi} = \sum_{b} w_b\, \delta_{\text{ev}}(b)$ where $w_b = \frac{1}{4\pi^3} K(s_b)\sigma_0^{\pi\pi}(s_b)\Delta s_b$ with $K(s)=\int_0^1 dz\,\frac{z^2(1-z)}{z^2+(1-z)s/m_\mu^2}$. Check: on $[0.28,1.8]\text{ GeV}$ our 6-resonance BW VFF gives $a_\mu^{\pi\pi}=5120.27\times 10^{-11}$ (`512.0 × 10^-10`, peak $\sigma_0^{\pi\pi}=1337.5\text{ nb}$).

### 5.2 Validation and Grid/$\epsilon_{\text{cw}}$ Convergence (`data/selftest.txt`)

- **KPPR $\pi^0\to e^+e^-$ benchmark ($M_\rho=0.77511\text{ GeV}$):** $A_{\text{KPPR}}=+10.279476 - 17.519519 i$ vs exact Cutkosky $\mathrm{Im}=-17.519519$ (**rel. error $1.54\times 10^{-10}$**); $\mathcal{B}(\pi^0\to e^+e^-)=6.3042\times 10^{-8}$ (KPPR VMD $6.23\times 10^{-8}$, PDG $6.46\times 10^{-8}$).
- **Exact `lin3_form` vs direct Dirac-trace + 24-cell:** `pi0`: $|f_0-\text{ref}|/\text{ref}=1.33\times 10^{-15}$, $|f_2|=2.53\times 10^{-16}$; `f0(500)`: $1.36\times 10^{-15}$ / $1.40\times 10^{-16}$; `ChPT_pol`: $2.90\times 10^{-16}$ / $3.01\times 10^{-16}$.
- **Cheng–Wu vs massive box at smooth $M_v=0.01\text{ GeV}$:** `mode=0` rel. diff $4.46\times 10^{-3}$; `mode=1` rel. diff $7.83\times 10^{-3}$.
- **Pointwise loop-grid & $\epsilon_{\text{cw}}$ convergence (KLOE-LA $\rho$-peak point, $M_{\pi\pi}=0.7914\text{ GeV}$, $\delta_{\text{ev}}$):**

| Channel | $N(8,8)$ | $N(12,10)$ | $N(16,14)$ | $N(20,16)$ | $\epsilon_{\text{cw}}=10^{-4}\to 10^{-5}\to 10^{-6}\to 10^{-7}$ |
|---|---|---|---|---|---|
| `pi0` | `+2.862e-5` | `+2.841e-5` | `+2.817e-5` | `+2.808e-5` | `+2.0473e-5 → +2.7021e-5 → +2.8166e-5 → +2.8285e-5` |
| `eta` | `+4.439e-6` | `+4.095e-6` | `+3.552e-6` | `+3.347e-6` | `-1.0345e-6 → +1.5544e-6 → +3.5516e-6 → +3.9349e-6` |
| `eta'` | `-2.440e-5` | `-2.487e-5` | `-2.533e-5` | `-2.545e-5` | `-2.5274e-5 → -2.5324e-5 → -2.5329e-5 → -2.5330e-5` |
| `f0(500)` | `-6.831e-4` | `-6.871e-4` | `-6.910e-4` | `-6.920e-4` | `-6.9056e-4 → -6.9095e-4 → -6.9098e-4 → -6.9099e-4` |
| `f0(980)` | `-2.673e-6` | `-2.752e-6` | `-2.826e-6` | `-2.845e-6` | `-2.8217e-6 → -2.8249e-6 → -2.8253e-6 → -2.8253e-6` |
| `f1(1285)` | `+1.148e-5` | `+1.145e-5` | `+1.145e-5` | `+1.145e-5` | ($s$-channel only) |
| `f1'(1420)` | `-3.738e-7` | `-3.762e-7` | `-3.762e-7` | `-3.762e-7` | ($s$-channel only) |
| `a1^0(1260)` | `-6.084e-5` | `-6.084e-5` | `-6.084e-5` | `-6.084e-5` | ($s$-channel only) |
| `f2(1270)` | `+8.639e-5` | `+8.638e-5` | `+8.638e-5` | `+8.637e-5` | ($s$-channel only) |
| `ChPT_pol` | `+3.484e-6` | `+3.725e-6` | `+4.061e-6` | `+4.025e-6` | `+4.0087e-6 → +3.8658e-6 → +4.0615e-6 → +3.5168e-6` |
| `pi_box_EH` | `+9.333e-4` | `+9.329e-4` | `+9.328e-4` | `+9.329e-4` | ($s$-channel only) |

Residual $\epsilon_{\text{cw}}$ drift between $10^{-6}$ and $10^{-7}$ is `+0.42%` on `pi0`, **`+10.8%`** on `eta` (since $M_\eta\Gamma_\eta\approx 7.2\times 10^{-7}\text{ GeV}^2$ competes with $\epsilon_{\text{cw}}s$), and **`-13.4%`** on `ChPT_pol` (where $\Gamma_X=0$), while `eta'`, `f0(500)`, and `f0(980)` are stable to $\le 0.004\%$.

- **Integrated `KLOE-LA` MC & grid convergence (`data/sd_500_sc0.txt`, `sd_500f_sc0.txt`, `sd_2k_sc0.txt`, `sd_4k_sc0.txt`):**

| Run (`N_acc`, $N_s$, $N_{tu}$) | `pi0` | `f0(500)` | `a1^0` | `f2` | `SUM P+S+A+T` | $\Delta a_\mu^{\pi\pi}$ ($10^{-11}$) |
|---|---|---|---|---|---|---|
| `(500, 8, 8)` | `+2.349(122)e-5` | `-4.691(246)e-4` | `-5.653(296)e-5` | `+5.903(318)e-5` | `-4.726e-4` | `-2.5621` |
| `(500, 16, 14)` (same RNG) | `+2.321(121)e-5` | `-4.746(249)e-4` | `-5.654(296)e-5` | `+5.902(318)e-5` | `-4.797e-4` | `-2.6010` |
| `(2000, 12, 10)` | `+2.363(61)e-5` | `-4.668(122)e-4` | `-5.631(147)e-5` | `+5.887(158)e-5` | `-4.702e-4` | `-2.5384` |
| `(4000, 12, 10)` | `+2.335(43)e-5` | `-4.655(86)e-4` | `-5.592(103)e-5` | `+5.849(111)e-5` | `-4.686e-4` | `-2.5471` |

Loop-grid shift from $(8,8)\to(16,14)$ on the integrated `KLOE-LA` sum is $1.50\%$ (`-4.726e-4 → -4.797e-4`; $1.52\%$ on $\Delta a_\mu^{\pi\pi}$: `-2.5621 → -2.6010`); MC shift from $2000\to 4000$ is $0.34\%$.

---

## 6. Full One-Loop Results Across All Four Scenarios

### 6.1 `KLOE-LA` (`n_acc=4000`, $\sigma_{\text{LO}}=2.5500\pm 0.0408\text{ nb}$, $A_{\text{FB,LO}}=-0.06777$) and `KLOE-SA` (`n_acc=4000`, $\sigma_{\text{LO}}=16.344\pm 0.313\text{ nb}$, $A_{\text{FB,LO}}=-0.02254$)

| Channel | `KLOE-LA` $\delta_{\text{ev}}$ | `KLOE-LA` $\delta_{\text{ev}}(s)$ | `KLOE-LA` $\delta_{\text{ev}}(t+u)$ | `KLOE-LA` $\Delta A_{\text{FB}}$ | `KLOE-LA` $\Delta a_\mu$ ($10^{-11}$) | `KLOE-SA` $\delta_{\text{ev}}$ | `KLOE-SA` $\Delta a_\mu$ ($10^{-11}$) |
|---|---|---|---|---|---|---|---|
| `pi0` | `+2.335(43)e-5` | `+1.18e-10` | `+2.335e-5` | `+3.74e-6` | `+0.1659` | `+2.021(141)e-7` | `+0.0013` |
| `eta` | `+8.498(215)e-6` | `+3.52e-10` | `+8.498e-6` | `+4.90e-6` | `+0.1063` | `+1.217(182)e-7` | `+0.0009` |
| `eta'` | `-1.492(30)e-5` | `+2.17e-9` | `-1.492e-5` | `+1.44e-6` | `-0.0702` | `-6.269(1037)e-8` | `-0.0002` |
| `f0(500)` | `-4.655(86)e-4` | `-1.79e-9` | `-4.655e-4` | `-1.09e-5` | `-2.6231` | `-2.489(274)e-6` | `-0.0117` |
| `f0(980)` | `-1.904(35)e-6` | `-4.72e-10` | `-1.904e-6` | `-2.45e-7` | `-0.0109` | `-9.267(1927)e-9` | `-0.0000` |
| `f1(1285)` | `-1.771(58)e-5` | `-1.771e-5` | `0` (not incl.) | `+2.67e-6` | `-0.1616` | `-1.319(197)e-7` | `-0.0011` |
| `f1'(1420)` | `-3.044(69)e-6` | `-3.044e-6` | `0` (not incl.) | `+1.82e-7` | `-0.0230` | `-2.331(248)e-8` | `-0.0002` |
| `a1^0(1260)` | `-5.592(103)e-5` | `-5.592e-5` | `0` (not incl.) | `-3.02e-6` | `-0.3124` | `-4.430(432)e-7` | `-0.0025` |
| `f2(1270)` | `+5.849(111)e-5` | `+5.849e-5` | `0` (not incl.) | `-1.08e-6` | `+0.3819` | `+3.408(332)e-7` | `+0.0019` |
| **`SUM P+S+A+T`** | **`-4.686e-4`** | `-1.818e-5` | `-4.505e-4` | — | **`-2.5471`** | **`-2.494e-6`** | **`-0.0117`** |
| `ChPT_pol` | `+1.361(52)e-6` | `-4.18e-11` | `+1.361e-6` | `-1.57e-6` | `-0.0115` | `+1.703(516)e-8` | `+0.0001` |
| `pi_box_EH` (diag.) | `+6.482(125)e-4` | `+6.482e-4` | `0` | `-5.78e-6` | `+4.6130` | `+4.037(360)e-6` | `+0.0238` |
| *Ref: `2609.00912` beyond* | *`-1.122(3)e-3`* | — | — | — | — | *`-2.66(1)e-5`* | — |

*(Note: `sd_4k_sc0.txt` gives $\sigma_{\text{LO}}=2.55004\pm 0.04081\text{ nb}$, sitting $-3.00\sigma$ below `lo_bench.txt` $2.67755\pm 0.01207\text{ nb}$. An independent 80k-event check of `sd_1loop_fast.c`'s own `build_born_W`/`sample_ps3` by `@pc006586` yields $2.69084\pm 0.00942\text{ nb}$ ($+0.87\sigma$ from `lo_bench.txt`), confirming pure RNG seed variance; fractional ratios $\delta_{\text{ev}}=\Delta\sigma/\sigma_{\text{LO}}$ are unaffected.)*

### 6.2 High-Energy Extrapolation Diagnostic: `BESIII` ($\sqrt{s}=4\text{ GeV}$) and `B` ($\sqrt{s}=10\text{ GeV}$) (`n_acc=2000`)

At $\sqrt{s}\gg M_\rho$, the single-resonance VMD monopole on $V_1(\ell,-q_3)$ fails to supply asymptotic pQCD falloff and the EH operator grows as $s^2/m_\pi^4$. These values (`data/sd_2k_sc2.txt`, `data/sd_2kfix_sc3.txt`) serve as explicit diagnostics of where low-energy resonance/EFT models break down (MC errors are also large due to broad $M_{\pi\pi}$ sampling):

- **`BESIII` ($\sigma_{\text{LO}}=0.0728\pm 0.0118\text{ nb}$):** `pi0 = +1.12(75)e-3`, `eta = +1.33(126)e-4`, `eta' = +3.98(127)e-4`, `f0(500) = -1.144(347)e-2`, `f0(980) = -1.53(96)e-4`, `f1(1285) = -7.98(1209)e-5`, `f1'(1420) = -1.38(203)e-5`, `a1^0 = -4.67(147)e-5`, `f2 = -4.19(69)e-4`, `SUM P+S+A+T = -1.050e-2`, `ChPT_pol = -1.03(242)e-5`, `pi_box_EH = +1.156(200)e-1` (unphysical EFT growth!). Compare `2609.00912` `beyond`: `-1.4(3)e-6`.
- **`B` (fixed $-\cos(2.70)$ cut, $\sigma_{\text{LO}}=0.0128\pm 0.0029\text{ nb}$):** `pi0 = +3.20(400)e-2`, `eta = +8.72(530)e-3`, `eta' = +1.53(464)e-3`, `f0(500) = +4.77(798)e-2`, `f0(980) = +2.56(376)e-3`, `f1(1285) = -1.66(172)e-4`, `f1'(1420) = -2.77(286)e-5`, `a1^0 = -8.40(774)e-5`, `f2 = -5.18(172)e-4`, `SUM P+S+A+T = +9.165e-2`, `ChPT_pol = -2.16(110)e-3`, `pi_box_EH = +9.549(2108)e-1` (unphysical EFT growth!). Compare `2609.00912` `beyond`: `-3(4)e-8`.

### 6.3 Differential $M_{\pi\pi}$ Spectrum Shape (`KLOE-LA`, `data/sd_4k_kloe_la_bins.csv`)

In the 16-bin `KLOE-LA` spectrum ($M_{\pi\pi}\in[0.316,0.922]\text{ GeV}$, saved in `sd_4k_kloe_la_bins.csv`), `f0(500)` peaks broadly at $-6.56\times 10^{-4}$ (total `SUM P+S+A+T` reaches $-7.00\times 10^{-4}$) at $M_{\pi\pi}=0.676\text{ GeV}$; `pi0` peaks at $+6.22\times 10^{-5}$ ($0.487\text{ GeV}$), `f2(1270)` peaks at $+1.23\times 10^{-4}$ ($0.524\text{ GeV}$), `a1^0(1260)` peaks at $-8.83\times 10^{-5}$ ($0.638\text{ GeV}$; $-8.82\times 10^{-5}$ at $0.676\text{ GeV}$), and `f1(1285)` flips sign across the $\rho$ resonance ($-7.93\times 10^{-5}$ at $0.638\text{ GeV}$ to $+1.97\times 10^{-5}$ at $0.789\text{ GeV}$) due to the Breit–Wigner phase interference $\mathrm{Re}(\text{BW}_\rho^* \mathcal{A}_{f_1})$.

### 6.4 Model-Uncertainty Sensitivity Scan (`data/sd_scan_500.txt`, common random numbers, $N_{\text{acc}}=500$)

*(Rescaled by exact linearity `2.0x` from the identical-RNG $S_{\text{sym}}=\tfrac{1}{2}$ run; `--scan` uses `seed_rng(20261225ULL + sc*997)`, so its baseline differs slightly from `sd_500_sc0.txt` which uses `sc*10007ULL`.)*

| Variation | `KLOE-LA` `SUM P+S+A+T` | `KLOE-LA` $\Delta a_\mu$ ($10^{-11}$) | `f0(500)` | `f1(1285)` | `a1^0(1260)` | `f2(1270)` | `ChPT_pol` | `KLOE-SA` `SUM P+S+A+T` |
|---|---|---|---|---|---|---|---|---|
| `baseline` | `-4.762e-4` | `-2.5814` | `-4.718e-4` | `-1.802e-5` | `-5.654e-5` | `+5.902e-5` | `+1.496e-6` | `-3.674e-6` |
| `VMD_mass_x1.29` ($\sim 1.0\text{ GeV}$) | `-2.272e-4` | `-1.1920` | `-2.620e-4` | `+4.000e-5` | `-8.504e-5` | `+1.096e-4` | `+3.038e-6` | `-1.968e-6` |
| `f0_980_G030` | `-4.760e-4` | `-2.5812` | `-4.718e-4` | `-1.802e-5` | `-5.654e-5` | `+5.902e-5` | `+1.496e-6` | `-3.672e-6` |
| `f0_980_G070` | `-4.762e-4` | `-2.5818` | `-4.718e-4` | `-1.802e-5` | `-5.654e-5` | `+5.902e-5` | `+1.496e-6` | `-3.674e-6` |
| `f0_500_Ggg1.3` (keV) | `-3.652e-4` | `-1.9536` | `-3.608e-4` | `-1.802e-5` | `-5.654e-5` | `+5.902e-5` | `+1.496e-6` | `-2.752e-6` |
| `f0_500_Ggg2.1` (keV) | `-5.872e-4` | `-3.2092` | `-5.828e-4` | `-1.802e-5` | `-5.654e-5` | `+5.902e-5` | `+1.496e-6` | `-4.594e-6` |
| `f1_HKZ_phig` (HKZ w/ $\phi\gamma$) | `-4.278e-4` | `-2.2816` | `-4.718e-4` | `+2.768e-7` | `-2.900e-5` | `+5.902e-5` | `+1.496e-6` | `-3.414e-6` |
| `f1_Cs_plus1sig` ($1.08$) | `-4.914e-4` | `-2.6822` | `-4.718e-4` | `-1.890e-5` | `-7.050e-5` | `+5.902e-5` | `+1.496e-6` | `-3.746e-6` |
| `f1_Ca2_plus1sig` ($0.72$) | `-4.974e-4` | `-2.6988` | `-4.718e-4` | `-3.080e-5` | `-6.360e-5` | `+5.902e-5` | `+1.496e-6` | `-3.800e-6` |
| `f2_BR_plus1sig` ($1.66\times 10^{-5}$) | `-4.662e-4` | `-2.5154` | `-4.718e-4` | `-1.802e-5` | `-5.654e-5` | `+6.900e-5` | `+1.496e-6` | `-3.586e-6` |
| `ChPT_Op4_5.29` ($5.29\times 10^{-4}\text{ fm}^3$) | `-4.762e-4` | `-2.5814` | `-4.718e-4` | `-1.802e-5` | `-5.654e-5` | `+5.902e-5` | `+1.980e-6` | `-3.674e-6` |

The dominant model sensitivity is the VMD transition scale (`0.775 → 1.00 GeV`), which halves $|f_0(500)|$, flips `f1(1285)` from $-1.802\times 10^{-5}$ to $+4.000\times 10^{-5}$, and shifts `SUM P+S+A+T` to `-2.272e-4` ($\Delta a_\mu^{\pi\pi}=-1.1920\times 10^{-11}$). Across the full scan, `KLOE-LA` remains strictly negative in `[-5.872e-4, -2.272e-4]` ($\Delta a_\mu^{\pi\pi}\in[-3.209, -1.192]\times 10^{-11}$), and `KLOE-SA` in `[-4.594e-6, -1.968e-6]` ($\Delta a_\mu^{\pi\pi}\in[-0.0186, -0.0074]\times 10^{-11}$).

---

## 7. Double-Real Emission $e^+e^-\to\pi^+\pi^-\gamma\gamma$ (`data/dr_2k.txt`, `dr_40k.txt`)

All 14 SD channels + `FsQED (FSR-FSR)` pass exact on-shell Ward identities on both real photons ($W_1\le 3.3\times 10^{-17}$, $W_2\le 5.0\times 10^{-17}$, $W_3\le 7.9\times 10^{-17}$) and Bose symmetry $q_2\leftrightarrow q_3$ ($B_{23}\le 4.2\times 10^{-16}$). Positivity and Cauchy–Schwarz checks give **`n_neg = 0, n_cs = 0`** across 2000 `KLOE-SA-2g` events, and direct `-g_{\mu\nu}` vs orthonormal physical transverse polarization sums agree to `1.000000`.

Headline `N_acc=40000` results (`d/LO(2g)` and `d/LO(1g)`; `10k → 40k` convergence holds within $1\sigma$ on every channel):

| Channel | `KLOE-LA-2g` ($\sigma_{\text{LO}}^{(2\gamma)}=0.25255(222)\text{ nb}$, $9.42\%$ of LO 1$\gamma$) | `KLOE-SA-2g` ($\sigma_{\text{LO}}^{(2\gamma)}=0.44139(757)\text{ nb}$, $2.64\%$ of LO 1$\gamma$) | `BESIII-2g` ($\sigma_{\text{LO}}^{(2\gamma)}=0.00406(19)\text{ nb}$, $5.07\%$ of LO 1$\gamma$) |
|---|---|---|---|
| `pi0` | `+7.51(3.74)e-6` | `-6.00(3.64)e-7` | `+9.74(1.10)e-5` |
| `eta` | `-4.96(3.64)e-4` | `-1.71(3.36)e-5` | `+8.01(2.34)e-4` |
| `eta'` | `-1.62(1.85)e-3` | `-1.18(0.59)e-3` | `+6.37(5.23)e-3` |
| `f0(500)rho` | `+3.514(61)e-4` | `+9.72(1.86)e-6` | `+4.81(45)e-3` |
| `f0(980)rho` | `+4.69(61)e-7` | `+3.01(3.76)e-8` | `+1.73(29)e-4` |
| **`f0(500)brem`** | **`-2.106(24)e-3`** (`-1.98e-4` of LO 1$\gamma$) | `-5.33(85)e-5` | `-3.75(56)e-4` |
| `f1(1285)` | `-8.15(32)e-6` | `-2.76(67)e-7` | `-2.78(66)e-3` |
| `f1'(1420)` | `-7.61(34)e-8` | `+3.33(6.99)e-9` | `-3.37(62)e-4` |
| `a1^0(1260)` | `+2.783(30)e-5` | `+1.15(7)e-6` | `-6.48(56)e-4` |
| **`f2(1270)rho`** | `-2.587(33)e-5` | `-1.07(9)e-6` | **`+1.77(17)e-2`** (`+8.97e-4` of LO 1$\gamma$) |
| `ChPT_pol` | `+3.287(32)e-5` | `+9.31(1.11)e-7` | `+1.62(21)e-5` |
| **`a1+-_RChT`** | **`+2.932(39)e-4`** (**8.9× `ChPT_pol`**) | `+7.32(1.33)e-6` | `-8.61(1.13)e-4` |
| `rho+-_RChT` | `+8.560(221)e-5` | `+2.16(65)e-6` | `+1.92(22)e-4` |
| `pi_box_EH` (diag.) | `-9.819(129)e-4` | `-3.69(41)e-5` | `-7.83(62)e-2` |

Note: `KLOE-LA-2g` has large variance on `eta` and `eta'` because the narrow $\eta/\eta'\to\pi^+\pi^-\gamma$ poles sit inside the $M_{\pi\pi\gamma}$ acceptance window. Also, `dr_2pi3g.c:875` normalizes the `d/LO(1g)` column using rounded `lo1g_nb = {2.68, 16.70, 0.08}` rather than `lo_bench.txt` `{2.67755, 16.70360, 0.08434}`, introducing a $+0.09\%$, $-0.02\%$, and $-5.15\%$ rounding shift on `d/LO(1g)` for `KLOE-LA-2g`, `KLOE-SA-2g`, and `BESIII-2g` respectively (`d/LO(2g)` is unaffected).

---

## 8. Limitations and Open Items

1. **Missing full NNLO $2\to 3$ QED matched to soft resummation:** Not computed here; `arXiv:2610.09680` covers NNLO ISC+VPC for $\mu^+\mu^-\gamma$ only, and `arXiv:2611.07067` resums $\mathcal{O}(\alpha^2 L)$ only.
2. **Resonance/VMD model vs full dispersive unitarization:** Our 1-loop amplitudes use narrow-width/Breit–Wigner resonance poles with VMD / HKZ / DHS / PDG 2026 couplings rather than coupled-channel Muskhelishvili–Omnès / Khuri–Treiman $\pi\pi$–$K\bar K$ unitarization. This is the dominant theoretical uncertainty (factor $\sim 2$ for $f_0(500)$ and sign flip for $f_1(1285)$ under a $+29\%$ VMD mass shift).
3. **Omitted 1-loop sub-channels:** $t+u$-channel 4-point boxes for $A$ ($f_1,f_1',a_1^0$) and $T$ ($f_2(1270)$) (polynomial degree 7–8 in $\ell$), $S_{\text{brem}}$ 1-loop pentagon, and charged $a_1^\pm,\rho^\pm$ RChT 1-loop pentagons are evaluated at double-real tree level (`dr_2pi3g.c`) rather than 1-loop. (In `dr_2pi3g.c`, `a1+-` exceeds `ChPT_pol` by 8.9× in `KLOE-LA-2g`, so its 1-loop evaluation is a priority follow-up.)
4. **Low-energy `pi_box_EH` caveat:** The EH contact term is valid only for $E\ll 2m_\pi$; its $+6.48\times 10^{-4}$ (`KLOE-LA`), $+11.56\%$ (`BESIII`), and $+95.5\%$ (`B`) values are upper-bound/EFT-breakdown diagnostics and are **excluded** from `SUM P+S+A+T`.
5. **High-$\sqrt{s}$ damping:** The `BESIII` and `B` 1-loop $t+u$ numbers show that single-resonance VMD cannot be extrapolated above $\sim 1\text{ GeV}$ without short-distance/pQCD constraints.
6. **$\epsilon_{\text{cw}}$ residual regulator:** From $\epsilon_{\text{cw}}=10^{-6}\to 10^{-7}$ in `selftest.txt`, `eta` shifts by `+10.8%` (since $M_\eta\Gamma_\eta\approx 7.2\times 10^{-7}\text{ GeV}^2$ competes with $\epsilon_{\text{cw}}s$) and `ChPT_pol` shifts by `-13.4%` ($\Gamma_X=0$), while `pi0` shifts by `+0.42%` and `eta'`, `f0(500)`, `f0(980)` are stable to $\le 0.004\%$ (Sec. 5.2).

---

## 9. Exact Reproduction Commands (1 CPU core each)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd submission/PC-004198

# 1. Off-shell Ward / Bose / C-parity / Landau-Yang / Low / EH verification (~1 s)
<path> verify_tensors.py

# 2. LO mu+mu-gamma (vs 2610.09680 Table 1) & pi+pi-gamma benchmarks (~80 s)
gcc -O3 -Wall -o ../../.tmp/pc004198/lo_bench_nb lo_bench.c -lm && ../../.tmp/pc004198/lo_bench_nb

# 3. 1-loop 2pi3gamma(*) selftest (<1 s) and production runs (~10 min per scenario at N=4000)
gcc -O3 -Wall -Wno-unused-function -o ../../.tmp/pc004198/sd_1loop_fast sd_1loop_fast.c -lm
../../.tmp/pc004198/sd_1loop_fast --selftest
../../.tmp/pc004198/sd_1loop_fast --run 4000 12 10 1e-6 sd_4k 0   # KLOE-LA
../../.tmp/pc004198/sd_1loop_fast --run 4000 12 10 1e-6 sd_4k 1   # KLOE-SA
../../.tmp/pc004198/sd_1loop_fast --run 2000 12 10 1e-6 sd_2k 2   # BESIII
../../.tmp/pc004198/sd_1loop_fast --run 2000 12 10 1e-6 sd_2k 3   # B
../../.tmp/pc004198/sd_1loop_fast --scan 500                       # Model sensitivity scan

# 4. Double-real e+e- -> pi+pi-gamma gamma (~3 min at N=40000)
gcc -O3 -Wall -Wno-unused-function -o ../../.tmp/pc004198/dr_2pi3g dr_2pi3g.c -lm
../../.tmp/pc004198/dr_2pi3g 40000
```
