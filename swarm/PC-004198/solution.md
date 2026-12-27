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
- **Sign convention (theory prediction vs. extracted $\pi^+\pi^-$ spectrum):** Throughout this work, $\delta_{\text{th}} \equiv \Delta\sigma_{\text{th}}/\sigma_{\text{LO}}$ (`d_ev`) denotes the relative shift of the **predicted** $e^+e^-\to\pi^+\pi^-\gamma$ cross section. In radiative-return analyses holding experimental data fixed, updating the theory radiator $H_{\text{th}} = H_0(1+\delta_{\text{th}})$ shifts the **extracted** $\pi^+\pi^-$ spectrum by $\delta_{\text{ext}} = 1/(1+\delta_{\text{th}}) - 1 = -\delta_{\text{th}} + \mathcal{O}(\delta_{\text{th}}^2)$ and shifts the **extracted** HVP integral by $\Delta a_\mu^{\pi\pi,\text{ext}} = -\sum_b w_b\,\delta_{\text{th}}(b) + \mathcal{O}(\delta_{\text{th}}^2) = -\Delta a_\mu^{\pi\pi,\text{th}} + \mathcal{O}(\delta_{\text{th}}^2)$ (Sec. 5.1).
- **KLOE-I large-angle (`KLOE-LA`, $0.10\le M_{\pi\pi}^2\le 0.85\text{ GeV}^2$):** The baseline Breit–Wigner/VMD 1-loop $(2\gamma^*,\text{FSR})$ resonance sum (`P+S+A+T`, excluding un-unitarized `pi_box_EH`) shifts the predicted cross section by **`delta_th = -4.686e-4`** (`-0.0469%`; weighted theory-prediction HVP projection $\Delta a_\mu^{\pi\pi,\text{th}} = -2.5471\times 10^{-11}$), which shifts the **extracted** $\pi^+\pi^-$ spectrum upward and raises the **extracted** HVP integral by **`Delta a_mu^{pipi,ext} = +2.547 × 10^-11`** at first order (exact nonlinear $1/(1+\delta_{\text{th}})-1$: **`+2.5485 × 10^-11`**; out of $a_\mu^{\pi\pi}=4820.01\times 10^{-11}$ in this window). It is overwhelmingly dominated by the broad scalar $f_0(500)/\sigma$ $t+u$-channel ($\delta_{\text{th}} = -4.655(86)\times 10^{-4}$, $\Delta a_\mu^{\pi\pi,\text{ext}} = +2.623\times 10^{-11}$), **27.5× larger** than the total neutral pseudoscalar sum $\pi^0+\eta+\eta' = +1.693\times 10^{-5}$ ($\Delta a_\mu^{\pi\pi,\text{ext}} = -0.202\times 10^{-11}$), while the unsuppressed $s$-channel $a_1^0(1260)$ (`-5.592(103)e-5`) and $f_2(1270)$ (`+5.849(111)e-5`) cancel strongly. The baseline shift is **41.8% (~42%) of** (same sign as) McMule's `FsQED` `beyond (q_e^4 q_\pi^4)` estimate `-1.122(3)e-3` (`arXiv:2609.00912` Table `tab:impactbeyond`).
- **Model uncertainty & $f_0(500)$ spacelike-propagator benchmark (Secs. 6.4–6.5):** Because the signal is dominated by $f_0(500)$—whose vertex prefactor scales as $(F_1^\sigma/M_\sigma)^2 \propto 1/M_\sigma^3$ at fixed $\Gamma_{\gamma\gamma}$—including the PDG $f_0(500)$ pole mass ($M_\sigma\in[0.40,0.55]\text{ GeV}$ at fixed $\Gamma_{\gamma\gamma}=1.7\text{ keV}$) and width ($\Gamma_\sigma\in[0.40,0.70]\text{ GeV}$) ranges substantially widens the `KLOE-LA` envelope: at headline $N_{\text{acc}}=4000$ (`data/sd_4k_f0_scan.txt`), single-parameter variations span **`delta_th in [-7.369e-4, -2.101e-4]`** (**`Delta a_mu^{pipi,ext} in [+1.093, +4.053] × 10^-11`**), and combined PDG $(M_\sigma,\Gamma_\sigma)$ corners span **`[-8.042e-4, -1.838e-4]`** (**`[+0.957, +4.399] × 10^-11`**). Furthermore, a constant width $+i M_\sigma\Gamma_\sigma$ at spacelike momentum transfer $K^2 = (\ell-q_3)^2 < 0$ is **not** justified by analyticity/unitarity (violating Schwarz reflection below $4m_\pi^2$). Benchmarking strictly real-at-spacelike analytic propagators directly inside the 1-loop box yields $\delta_{\text{th}} = -6.476\times 10^{-4}$ ($\Delta a_\mu^{\pi\pi,\text{ext}} = +3.447\times 10^{-11}$, ratio $1.38\times$) in the narrow-width limit ($\Gamma_\sigma\to 0^+$), and in the correlated 27-variation scan (`data/sd_scan_150.txt`) gives $0.964\times$ (`KL_Sw_norm`, unit-normalized $S$-wave threshold Källén–Lehmann spectral propagator) to $0.654\times$/$0.631\times$ (`KL_Sw_unn`/`KL_Ad_unn`, UV-convergent unnormalized $S$-wave / chiral Adler-zero spectral propagators), while increasing $|\Delta A_{\text{FB}}(f_0)|$ by $+74\%$ (`KL_Sw_norm`) to $+111\%$ (`NWA`).
- **KLOE-II small-angle (`KLOE-SA`, $0.35\le M_{\pi\pi}^2\le 0.95\text{ GeV}^2$):** `SUM P+S+A+T` is **`delta_th = -2.494e-6`** ($\Delta a_\mu^{\pi\pi,\text{th}} = -0.0117\times 10^{-11}$, **extracted `Delta a_mu^{pipi,ext} = +0.0117 × 10^-11`**), 10.7× smaller than McMule's `-2.66(1)e-5`.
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
- **Wick normalization:** By the optical theorem, $2\,\mathrm{Im}\,\mathcal{M} = \tfrac{1}{2!}\int d\Phi_2\,[\mathcal{H}_s+\mathcal{H}_t+\mathcal{H}_u](\ell,Q-\ell)[\mathcal{M}_0(\ell)+\mathcal{M}_0(Q-\ell)] = \int d\Phi_2\,[\mathcal{H}_s+\mathcal{H}_t+\mathcal{H}_u](\ell,Q-\ell)\mathcal{M}_0(\ell)$: the two internal photon attachments on the distinguishable $e^-\to e^+$ line cancel the identical-photon factor $\tfrac{1}{2!}$ ($S_{\text{sym}}=1$, confirmed independently by plugging `sd_1loop_fast.c`'s `eval_num_s_pt` directly into $\pi^0\to e^+e^-$ to obtain $\mathcal{B}=6.3042\times 10^{-8}$ rather than $1.5761\times 10^{-8}$). Including the spin average $\tfrac{1}{4}$, interference factor $2\,\mathrm{Re}$, and loop measure $+i/(16\pi^2)$, the interference is $\overline{|\mathcal{M}|^2_{\text{int}}} = -\frac{e^8}{32\pi^2}\mathrm{Im}(B^*\mathcal{I})$ (`norm = 0.5 * pow(4.0*PI*ALPHA, 4.0) / (16.0*PI*PI)` in `sd_1loop_fast.c`).
- **HVP shift and sign convention (theory prediction vs. extracted $\pi^+\pi^-$ spectrum):** In radiative-return experiments, the hadronic cross section $\sigma_{\pi\pi}(M_{\pi\pi})$ is extracted from measured $d\sigma_{\text{exp}}/dM_{\pi\pi}$ by dividing by the theoretical radiator function $H_{\text{th}}(M_{\pi\pi}) = H_0(M_{\pi\pi})[1 + \delta_{\text{th}}(M_{\pi\pi})]$, where $\delta_{\text{th}}(M_{\pi\pi}) \equiv \Delta(d\sigma_{\text{th}}/dM_{\pi\pi})/(d\sigma_{\text{LO}}/dM_{\pi\pi})$ is the fractional shift of the **theoretical prediction** (printed as `d_ev` by `sd_1loop_fast.c`). Holding fixed experimental data, adding $\delta_{\text{th}}$ shifts the **extracted** $\pi^+\pi^-$ cross section by
  $$\delta_{\text{ext}}(M_{\pi\pi}) \equiv \frac{\Delta\sigma_{\pi\pi}^{\text{ext}}(M_{\pi\pi})}{\sigma_{\pi\pi}^{\text{ext}}(M_{\pi\pi})} = \frac{1}{1 + \delta_{\text{th}}(M_{\pi\pi})} - 1 = -\delta_{\text{th}}(M_{\pi\pi}) + \mathcal{O}(\delta_{\text{th}}^2),$$
  and shifts the **extracted** HVP contribution $a_\mu^{\pi\pi}$ by
  $$\Delta a_\mu^{\pi\pi,\text{ext}} = \sum_{b} w_b \left(\frac{1}{1 + \delta_{\text{th}}(b)} - 1\right) = -\sum_{b} w_b\,\delta_{\text{th}}(b) + \mathcal{O}(\delta_{\text{th}}^2) = -\Delta a_\mu^{\pi\pi,\text{th}} + \mathcal{O}(\delta_{\text{th}}^2),$$
  where $w_b = \frac{1}{4\pi^3} K(s_b)\sigma_0^{\pi\pi}(s_b)\Delta s_b$ with $K(s)=\int_0^1 dz\,\frac{z^2(1-z)}{z^2+(1-z)s/m_\mu^2}$, and $\Delta a_\mu^{\pi\pi,\text{th}} \equiv \sum_b w_b\,\delta_{\text{th}}(b)$ is the weighted HVP projection of the theory-prediction shift. Thus a negative shift in the predicted cross section ($\delta_{\text{th}} < 0$) corresponds to a **positive** shift in the extracted $\pi^+\pi^-$ spectrum and extracted $a_\mu^{\pi\pi}$ ($\Delta a_\mu^{\pi\pi,\text{ext}} > 0$). Check: on $[0.28,1.8]\text{ GeV}$ our 6-resonance BW VFF gives $a_\mu^{\pi\pi}=5120.27\times 10^{-11}$ (`512.0 × 10^-10`, peak $\sigma_0^{\pi\pi}=1337.5\text{ nb}$). For baseline `KLOE-LA` (`SUM P+S+A+T`), first-order $\Delta a_\mu^{\pi\pi,\text{ext}} = +2.5471\times 10^{-11}$ vs. exact nonlinear $+2.5485\times 10^{-11}$ (a $+0.056\%$ $\mathcal{O}(\delta_{\text{th}}^2)$ difference).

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

| Run (`N_acc`, $N_s$, $N_{tu}$) | `pi0` | `f0(500)` | `a1^0` | `f2` | `SUM P+S+A+T` ($\delta_{\text{th}}$) | $\Delta a_\mu^{\pi\pi,\text{ext}}$ ($10^{-11}$) |
|---|---|---|---|---|---|---|
| `(500, 8, 8)` | `+2.349(122)e-5` | `-4.691(246)e-4` | `-5.653(296)e-5` | `+5.903(318)e-5` | `-4.726e-4` | `+2.5621` |
| `(500, 16, 14)` (same RNG) | `+2.321(121)e-5` | `-4.746(249)e-4` | `-5.654(296)e-5` | `+5.902(318)e-5` | `-4.797e-4` | `+2.6010` |
| `(2000, 12, 10)` | `+2.363(61)e-5` | `-4.668(122)e-4` | `-5.631(147)e-5` | `+5.887(158)e-5` | `-4.702e-4` | `+2.5384` |
| `(4000, 12, 10)` | `+2.335(43)e-5` | `-4.655(86)e-4` | `-5.592(103)e-5` | `+5.849(111)e-5` | `-4.686e-4` | `+2.5471` |

Loop-grid shift from $(8,8)\to(16,14)$ on the integrated `KLOE-LA` sum is $1.50\%$ (`-4.726e-4 → -4.797e-4`; $1.52\%$ on $\Delta a_\mu^{\pi\pi,\text{ext}}$: `+2.5621 → +2.6010`); MC shift from $2000\to 4000$ is $0.34\%$. (Theory-prediction HVP projections are $\Delta a_\mu^{\pi\pi,\text{th}} = -\Delta a_\mu^{\pi\pi,\text{ext}}$.)
- **Spacelike $f_0(500)$ propagator & Källén–Lehmann convergence (`data/selftest.txt`):** At $M_{\pi\pi}=0.7914\text{ GeV}$ ($M_\sigma=0.45\text{ GeV}, \Gamma_\sigma=0.50\text{ GeV}, \Gamma_{\gamma\gamma}=1.7\text{ keV}$), the unit-normalized Källén–Lehmann $S$-wave spectral integral ($\Lambda=2.0\text{ GeV}$, $G_{\text{reg}}=0.005\text{ GeV}, N_{tu}=14$) converges rapidly with spectral quadrature order: `Nsp=10: -6.696e-4`, `Nsp=14: -6.718e-4`, `Nsp=20: -6.727e-4` (vs. `const-W: -6.910e-4` and `NWA: -9.451e-4`; varying $G_{\text{reg}}=0.005\to 0.002\text{ GeV}, N_{tu}=14\to 20, N_{\text{sp}}=14\to 32$ shifts `KL0_norm` by $0.57\%$).

---

## 6. Full One-Loop Results Across All Four Scenarios

### 6.1 `KLOE-LA` (`n_acc=4000`, $\sigma_{\text{LO}}=2.5500\pm 0.0408\text{ nb}$, $A_{\text{FB,LO}}=-0.06777$) and `KLOE-SA` (`n_acc=4000`, $\sigma_{\text{LO}}=16.344\pm 0.313\text{ nb}$, $A_{\text{FB,LO}}=-0.02254$)

*(Here $\delta_{\text{ev}} = \delta_{\text{th}} = \Delta\sigma_{\text{th}}/\sigma_{\text{LO}}$ is the shift in the theory cross-section prediction, while $\Delta a_\mu^{\text{ext}} = -\sum_b w_b\,\delta_{\text{ev}}(b)$ is the first-order shift in $a_\mu^{\pi\pi}$ extracted from fixed data; the theory-prediction HVP projection has the opposite sign, $\Delta a_\mu^{\text{th}} = -\Delta a_\mu^{\text{ext}}$.)*

| Channel | `KLOE-LA` $\delta_{\text{th}}$ | `KLOE-LA` $\delta_{\text{th}}(s)$ | `KLOE-LA` $\delta_{\text{th}}(t+u)$ | `KLOE-LA` $\Delta A_{\text{FB}}$ | `KLOE-LA` $\Delta a_\mu^{\text{ext}}$ ($10^{-11}$) | `KLOE-SA` $\delta_{\text{th}}$ | `KLOE-SA` $\Delta a_\mu^{\text{ext}}$ ($10^{-11}$) |
|---|---|---|---|---|---|---|---|
| `pi0` | `+2.335(43)e-5` | `+1.18e-10` | `+2.335e-5` | `+3.74e-6` | `-0.1659` | `+2.021(141)e-7` | `-0.0013` |
| `eta` | `+8.498(215)e-6` | `+3.52e-10` | `+8.498e-6` | `+4.90e-6` | `-0.1063` | `+1.217(182)e-7` | `-0.0009` |
| `eta'` | `-1.492(30)e-5` | `+2.17e-9` | `-1.492e-5` | `+1.44e-6` | `+0.0702` | `-6.269(1037)e-8` | `+0.0002` |
| `f0(500)` | `-4.655(86)e-4` | `-1.79e-9` | `-4.655e-4` | `-1.09e-5` | `+2.6231` | `-2.489(274)e-6` | `+0.0117` |
| `f0(980)` | `-1.904(35)e-6` | `-4.72e-10` | `-1.904e-6` | `-2.45e-7` | `+0.0109` | `-9.267(1927)e-9` | `+0.0000` |
| `f1(1285)` | `-1.771(58)e-5` | `-1.771e-5` | `0` (not incl.) | `+2.67e-6` | `+0.1616` | `-1.319(197)e-7` | `+0.0011` |
| `f1'(1420)` | `-3.044(69)e-6` | `-3.044e-6` | `0` (not incl.) | `+1.82e-7` | `+0.0230` | `-2.331(248)e-8` | `+0.0002` |
| `a1^0(1260)` | `-5.592(103)e-5` | `-5.592e-5` | `0` (not incl.) | `-3.02e-6` | `+0.3124` | `-4.430(432)e-7` | `+0.0025` |
| `f2(1270)` | `+5.849(111)e-5` | `+5.849e-5` | `0` (not incl.) | `-1.08e-6` | `-0.3819` | `+3.408(332)e-7` | `-0.0019` |
| **`SUM P+S+A+T`** | **`-4.686e-4`** | `-1.818e-5` | `-4.505e-4` | — | **`+2.5471`** | **`-2.494e-6`** | **`+0.0117`** |
| `ChPT_pol` | `+1.361(52)e-6` | `-4.18e-11` | `+1.361e-6` | `-1.57e-6` | `+0.0115` | `+1.703(516)e-8` | `-0.0001` |
| `pi_box_EH` (diag.) | `+6.482(125)e-4` | `+6.482e-4` | `0` | `-5.78e-6` | `-4.6130` | `+4.037(360)e-6` | `-0.0238` |
| *Ref: `2609.00912` beyond* | *`-1.122(3)e-3`* | — | — | — | — | *`-2.66(1)e-5`* | — |

*(Note: `sd_4k_sc0.txt` gives $\sigma_{\text{LO}}=2.55004\pm 0.04081\text{ nb}$, sitting $-3.00\sigma$ below `lo_bench.txt` $2.67755\pm 0.01207\text{ nb}$. An independent 80k-event check of `sd_1loop_fast.c`'s own `build_born_W`/`sample_ps3` yields $2.69084\pm 0.00942\text{ nb}$ ($+0.87\sigma$ from `lo_bench.txt`), confirming pure RNG seed variance; fractional ratios $\delta_{\text{th}}=\Delta\sigma_{\text{th}}/\sigma_{\text{LO}}$ are unaffected.)*

### 6.2 High-Energy Extrapolation Diagnostic: `BESIII` ($\sqrt{s}=4\text{ GeV}$) and `B` ($\sqrt{s}=10\text{ GeV}$) (`n_acc=2000`)

At $\sqrt{s}\gg M_\rho$, the single-resonance VMD monopole on $V_1(\ell,-q_3)$ fails to supply asymptotic pQCD falloff and the EH operator grows as $s^2/m_\pi^4$. These values (`data/sd_2k_sc2.txt`, `data/sd_2kfix_sc3.txt`) serve as explicit diagnostics of where low-energy resonance/EFT models break down (MC errors are also large due to broad $M_{\pi\pi}$ sampling):

- **`BESIII` ($\sigma_{\text{LO}}=0.0728\pm 0.0118\text{ nb}$):** `pi0 = +1.12(75)e-3`, `eta = +1.33(126)e-4`, `eta' = +3.98(127)e-4`, `f0(500) = -1.144(347)e-2`, `f0(980) = -1.53(96)e-4`, `f1(1285) = -7.98(1209)e-5`, `f1'(1420) = -1.38(203)e-5`, `a1^0 = -4.67(147)e-5`, `f2 = -4.19(69)e-4`, `SUM P+S+A+T = -1.050e-2`, `ChPT_pol = -1.03(242)e-5`, `pi_box_EH = +1.156(200)e-1` (unphysical EFT growth!). Compare `2609.00912` `beyond`: `-1.4(3)e-6`.
- **`B` (fixed $-\cos(2.70)$ cut, $\sigma_{\text{LO}}=0.0128\pm 0.0029\text{ nb}$):** `pi0 = +3.20(400)e-2`, `eta = +8.72(530)e-3`, `eta' = +1.53(464)e-3`, `f0(500) = +4.77(798)e-2`, `f0(980) = +2.56(376)e-3`, `f1(1285) = -1.66(172)e-4`, `f1'(1420) = -2.77(286)e-5`, `a1^0 = -8.40(774)e-5`, `f2 = -5.18(172)e-4`, `SUM P+S+A+T = +9.165e-2`, `ChPT_pol = -2.16(110)e-3`, `pi_box_EH = +9.549(2108)e-1` (unphysical EFT growth!). Compare `2609.00912` `beyond`: `-3(4)e-8`.

### 6.3 Differential $M_{\pi\pi}$ Spectrum Shape (`KLOE-LA`, `data/sd_4k_kloe_la_bins.csv`)

In the 16-bin `KLOE-LA` spectrum ($M_{\pi\pi}\in[0.316,0.922]\text{ GeV}$, saved in `sd_4k_kloe_la_bins.csv`), `f0(500)` peaks broadly at $-6.56\times 10^{-4}$ (total `SUM P+S+A+T` reaches $-7.00\times 10^{-4}$) at $M_{\pi\pi}=0.676\text{ GeV}$; `pi0` peaks at $+6.22\times 10^{-5}$ ($0.487\text{ GeV}$), `f2(1270)` peaks at $+1.23\times 10^{-4}$ ($0.524\text{ GeV}$), `a1^0(1260)` peaks at $-8.83\times 10^{-5}$ ($0.638\text{ GeV}$; $-8.82\times 10^{-5}$ at $0.676\text{ GeV}$), and `f1(1285)` flips sign across the $\rho$ resonance ($-7.93\times 10^{-5}$ at $0.638\text{ GeV}$ to $+1.97\times 10^{-5}$ at $0.789\text{ GeV}$) due to the Breit–Wigner phase interference $\mathrm{Re}(\text{BW}_\rho^* \mathcal{A}_{f_1})$.

### 6.4 Expanded Model-Uncertainty Sensitivity Scan (including $f_0(500)$ Mass, Width, and PDG Corners)

Because $f_0(500)$ accounts for $>99\%$ of the `KLOE-LA` sum and its two-photon width $\Gamma_{\gamma\gamma} = \frac{\pi\alpha^2}{4} M_\sigma (F_1^\sigma)^2$ implies a squared coupling prefactor
$$\left(\frac{F_1^\sigma}{M_\sigma}\right)^2 g_{\rho\gamma} = \frac{4\Gamma_{\gamma\gamma}}{\pi\alpha^2 M_\sigma^3} g_{\rho\gamma},$$
varying $M_\sigma$ at fixed $\Gamma_{\gamma\gamma} = 1.7\text{ keV}$ across the PDG pole mass range $[0.40, 0.55]\text{ GeV}$ scales the vertex prefactor alone by $(0.45/0.40)^3 = 1.424$ to $(0.45/0.55)^3 = 0.548$, reinforced by the propagator shift.

**Headline-settings $f_0(500)$ mass, width, corner, NWA, and DHS $\Gamma_{\gamma\gamma}$ scan on `KLOE-LA`** (`f0_headline_scan.c`, `data/sd_4k_f0_scan.txt`, exact $N_{\text{acc}}=4000, N_s=12, N_{tu}=10, \epsilon_{\text{cw}}=10^{-6}$, identical RNG seed to `sd_4k_sc0.txt`, non-$f_0(500)$ sum $-3.160\times 10^{-6}$, $\Delta a_\mu^{\text{ext}}(\text{other}) = -0.0760\times 10^{-11}$):

| $f_0(500)$ Variation (headline $N_{\text{acc}}=4000$) | `f0(500)` $\delta_{\text{th}}$ | `SUM P+S+A+T` $\delta_{\text{th}}$ | $\Delta a_\mu^{\pi\pi,\text{ext}}$ ($10^{-11}$) | $\Delta a_\mu^{\pi\pi,\text{th}}$ ($10^{-11}$) |
|---|---|---|---|---|
| `baseline` ($M_\sigma=0.45, \Gamma_\sigma=0.50\text{ GeV}, \Gamma_{\gamma\gamma}=1.7\text{ keV}$) | `-4.655e-4` | `-4.686e-4` | `+2.5471` | `-2.5471` |
| `M=0.40, G=0.50, 1.7 keV` (PDG lower mass) | `-7.338e-4` | `-7.369e-4` | `+4.0533` | `-4.0533` |
| `M=0.50, G=0.50, 1.7 keV` | `-3.061e-4` | `-3.092e-4` | `+1.6512` | `-1.6512` |
| `M=0.55, G=0.50, 1.7 keV` (PDG upper mass) | `-2.069e-4` | `-2.101e-4` | `+1.0934` | `-1.0934` |
| `M=0.45, G=0.40, 1.7 keV` (PDG lower width) | `-5.051e-4` | `-5.083e-4` | `+2.7504` | `-2.7504` |
| `M=0.45, G=0.70, 1.7 keV` (PDG upper width) | `-3.983e-4` | `-4.015e-4` | `+2.1965` | `-2.1965` |
| `M=0.40, G=0.40, 1.7 keV` (PDG corner) | `-8.011e-4` | `-8.042e-4` | `+4.3990` | `-4.3990` |
| `M=0.55, G=0.70, 1.7 keV` (PDG corner) | `-1.806e-4` | `-1.838e-4` | `+0.9568` | `-0.9568` |
| `NWA` ($M_\sigma=0.45, \Gamma_\sigma\to 0^+$ via $G_{\text{reg}}=0.005, N_{tu}=14$) | `-6.445e-4` | `-6.476e-4` | `+3.4468` | `-3.4468` |
| `DHS` ($M_\sigma=0.45, \Gamma_\sigma=0.50, \Gamma_{\gamma\gamma}=1.37\text{ keV}$, `2105.01666`) | `-3.752e-4` | `-3.784e-4` | `+2.0385` | `-2.0385` |

**Full 27-variation correlated sensitivity scan (`sd_1loop_fast --scan 150`, `data/sd_scan_150.txt`, common headline RNG seed; see also `data/sd_scan_500.txt` for the original 11 variations at $N_{\text{acc}}=500$):**

| Variation | `KLOE-LA` `SUM` $\delta_{\text{th}}$ | `KLOE-LA` $\Delta a_\mu^{\text{ext}}$ ($10^{-11}$) | `KLOE-LA` `f0(500)` | `KLOE-SA` `SUM` $\delta_{\text{th}}$ | `KLOE-SA` $\Delta a_\mu^{\text{ext}}$ ($10^{-11}$) |
|---|---|---|---|---|---|
| `baseline` ($N=150$) | `-4.719e-4` | `+2.4575` | `-4.703e-4` | `-1.217e-6` | `+0.0048` |
| `VMD_mass_x1.29` ($\sim 1.0\text{ GeV}$) | `-2.183e-4` | `+1.0685` | `-2.578e-4` | `+3.201e-7` | `-0.0014` |
| `f0_500_Ggg1.3` / `1.37` / `2.1` keV | `-3.613e-4` / `-3.806e-4` / `-5.826e-4` | `+1.862` / `+1.966` / `+3.053` | `-3.596e-4`..`-5.809e-4` | `-9.856e-7`..`-1.448e-6` | `+0.0038`..`+0.0057` |
| `f0_500_M040` / `M050` / `M055` | `-7.428e-4` / `-3.107e-4` / `-2.106e-4` | `+3.917` / `+1.590` / `+1.051` | `-7.412e-4`..`-2.090e-4` | `-1.913e-6` / `-8.178e-7` / `-5.866e-7` | `+0.0076`..`+0.0022` |
| `f0_500_G040` / `G070` | `-5.116e-4` / `-4.041e-4` | `+2.650` / `+2.122` | `-5.100e-4` / `-4.024e-4` | `-1.311e-6` / `-1.052e-6` | `+0.0051` / `+0.0041` |
| `f0_500_M040_G040` / `M055_G070` | `-8.106e-4` / `-1.841e-4` | `+4.247` / `+0.922` | `-8.089e-4` / `-1.824e-4` | `-2.115e-6` / `-5.523e-7` | `+0.0083` / `+0.0021` |
| `f0_500_NWA` ($\Gamma_\sigma\to 0^+$) | `-6.507e-4` | `+3.2961` | `-6.490e-4` | `-1.513e-6` | `+0.0058` |
| `f0_500_KL_Sw_norm` ($\Lambda=2\text{ GeV}$) | `-4.550e-4` | `+2.2651` | `-4.533e-4` | `-9.353e-7` | `+0.0037` |
| `f0_500_KL_Sw_unn` / `KL_Ad_unn` | `-3.093e-4` / `-2.983e-4` | `+1.5134` / `+1.4591` | `-3.076e-4` / `-2.966e-4` | `-7.102e-7` / `-7.260e-7` | `+0.0027` / `+0.0028` |
| `f0_500_KL_M040` / `KL_M055` | `-7.026e-4` / `-2.049e-4` | `+3.541` / `+0.976` | `-7.010e-4` / `-2.033e-4` | `-1.464e-6` / `-4.518e-7` | `+0.0058` / `+0.0017` |
| `f0_500_KL_M40G40` / `KL_M55G70` | `-7.554e-4` / `-1.871e-4` | `+3.813` / `+0.885` | `-7.537e-4` / `-1.854e-4` | `-1.627e-6` / `-4.318e-7` | `+0.0064` / `+0.0017` |
| `f1_HKZ_phig` / `Cs+1s` / `Ca2+1s` | `-4.253e-4` / `-4.863e-4` / `-4.928e-4` | `+2.155` / `+2.559` / `+2.576` | `-4.703e-4` | `-8.586e-7`..`-1.380e-6` | `+0.0033`..`+0.0054` |
| `f2_BR+1s` / `f0_980` / `ChPT_Op4` | `-4.619e-4` / `-4.720e-4` / `-4.719e-4` | `+2.394` / `+2.458` / `+2.458` | `-4.703e-4` | `-1.195e-6`..`-1.217e-6` | `+0.0047`..`+0.0048` |

*(At $N=500$ in `data/sd_scan_500.txt`, `VMD_mass_x1.29` shifts `KLOE-LA` from `-4.762e-4` to `-2.272e-4`, halving $|f_0(500)|$ and flipping `f1(1285)` from `-1.802e-5` to `+4.000e-5`, matching the `N=150` ratio `0.463` vs `0.477`.)* Thus $M_\sigma$ (at fixed $\Gamma_{\gamma\gamma}$) is the **single largest** parametric uncertainty: single-parameter variations on `KLOE-LA` span **`[-7.369e-4, -2.101e-4]`** ($\Delta a_\mu^{\pi\pi,\text{ext}} \in [+1.093, +4.053]\times 10^{-11}$), and combined PDG $(M_\sigma,\Gamma_\sigma)$ corners span **`[-8.042e-4, -1.838e-4]`** ($\Delta a_\mu^{\pi\pi,\text{ext}} \in [+0.957, +4.399]\times 10^{-11}$). Combining $M_\sigma, \Gamma_\sigma, \Gamma_{\gamma\gamma}$, VMD scale, and propagator prescriptions simultaneously implies a factor-of-a-few model uncertainty ($\sim [-10, -1]\times 10^{-4}$), showing that Breit–Wigner/VMD pole models establish the order of magnitude and sign rather than a precision prediction.

### 6.5 Constant Width at Spacelike Momentum Transfer vs. Strictly Real-at-Spacelike Analytic Propagators

In the $t+u$-channel 1-loop box, the exchanged $f_0(500)$ carries momentum $K = \ell - q_3$, which is **predominantly spacelike**: in the Euclidean/Wick-rotated loop region $K^2 < 0$, and on the two-photon $(\gamma,\gamma)$ Cutkosky cut ($\ell^2 = (Q-\ell)^2 = 0$), $K^2 = -2\ell\cdot q_3 \in [-(s-M_{\pi\pi}^2), 0]$ is **strictly spacelike** (timelike $4m_\pi^2 \le K^2 \le M_{\pi\pi}^2$ enters only on the $\rho^0 \to \gamma + (\pi\pi)_S$ final-state cut and part of the $(V,\gamma)$ cut).

By analyticity and unitarity (Schwarz reflection), the physical scalar exchange amplitude must be **strictly real** below the two-pion threshold $K^2 < 4m_\pi^2$ (including all spacelike $K^2 < 0$). A **constant width** $+i M_\sigma\Gamma_\sigma$ in $D_{\text{const-}\Gamma}(K^2) = (K^2 - M_\sigma^2 + i M_\sigma\Gamma_\sigma)^{-1}$ is therefore **not justified from first principles at spacelike $K^2 < 0$**: with $\Gamma_\sigma = 0.50\text{ GeV} > M_\sigma = 0.45\text{ GeV}$, it introduces an unphysical spacelike imaginary part ($D_{\text{const-}\Gamma}(0) = -2.210 - 2.456 i\text{ GeV}^{-2}$, $|\mathrm{Im}\,D(0)| > |\mathrm{Re}\,D(0)|$; $D_{\text{const-}\Gamma}(-0.20) = -1.893 - 1.058 i\text{ GeV}^{-2}$), damps $|\mathrm{Re}\,D(0)|$ from $1/M_\sigma^2$ to $1/(M_\sigma^2+\Gamma_\sigma^2)$, and rotates the purely spacelike $(\gamma,\gamma)$ Cutkosky cut phase by $\sim 24^\circ$ (suppressing $\mathrm{Re}\,\mathcal{I}$ by a factor of $\sim 5$ at $M_{\pi\pi}=0.79\text{ GeV}$).

To quantify the resulting bias, `sd_1loop_fast.c` implements and benchmarks **two strictly real-at-spacelike, analytic, gauge-invariant replacements** (exact QED Ward–Takahashi invariance holds identically by linearity in $s'$ since $T_{S1}(\ell,-q_3)T_{S1}(Q-\ell,-P)$ is $s'$-independent):
1. **Narrow-width approximation (`NWA`, $\Gamma_\sigma \to 0^+$):** $D_{\text{NWA}}(K^2) = (K^2 - M_\sigma^2 + i0^+)^{-1}$ (strictly real for all $K^2 < M_\sigma^2$, including all $K^2 < 0$; evaluated with converged regulator $G_{\text{reg}}=0.005\text{ GeV}, N_{tu}=14$, agreeing with $G_{\text{reg}}=0.002, N_{tu}=20$ to $<0.2\%$).
2. **Källén–Lehmann dispersive spectral propagator:**
   $$D_{\text{KL}}(K^2) = \int_{4m_\pi^2}^{\Lambda^2} ds' \, \frac{\rho_\sigma(s')}{K^2 - s' + i0^+}, \qquad \rho_\sigma(s') = \frac{1}{\pi}\frac{M_\sigma\Gamma_\sigma(s')}{(s'-M_\sigma^2)^2 + [M_\sigma\Gamma_\sigma(s')]^2},$$
   which is strictly ghost-free, **strictly real for all $K^2 < 4m_\pi^2$** (zero spacelike width), and possesses the physical $\pi\pi$ $S$-wave branch cut for $K^2 \ge 4m_\pi^2$. We evaluate both: (a) pure $S$-wave phase-space running width $\Gamma_\sigma(s') = \Gamma_\sigma\beta_\pi(s')/\beta_\pi(M_\sigma^2)$ — UV-normalizable ($Z_\infty \approx 0.703$, $Z(\Lambda=2\text{ GeV})=0.6786$), tested both unit-normalized (`KL_Sw_norm`, canonical $1/K^2$ asymptotics) and unnormalized (`KL_Sw_unn`, dropping the unphysical subthreshold BW tail $1-Z_0\approx 32\%$, cutoff-stable to $<1.5\%$ for $\Lambda\in[1.0,3.0]\text{ GeV}$); and (b) chiral Adler-zero $S$-wave width $\Gamma_\sigma^{\text{Adler}}(s') = \Gamma_\sigma\frac{s'-m_\pi^2/2}{M_\sigma^2-m_\pi^2/2}\frac{\beta_\pi(s')}{\beta_\pi(M_\sigma^2)}$, tested unnormalized (`KL_Ad_unn`, UV-convergent to $<2\%$ for $\Lambda\in[1.2,4.0]\text{ GeV}$; $1/Z(\Lambda)$ normalization is avoided since $Z(\Lambda)\sim\ln\Lambda$ diverges).

**Correlated comparison of $f_0(500)$ propagator prescriptions (`data/sd_scan_150.txt`, $M_\sigma=0.45, \Gamma_\sigma=0.50\text{ GeV}, \Gamma_{\gamma\gamma}=1.7\text{ keV}$, `KLOE-LA` & `KLOE-SA`; binned profiles in `data/sd_scan150_*_f0prop_bins.csv`):**

| Propagator prescription | Spacelike $K^2<0$ | `KLOE-LA` `d_ev(f0)` (ratio/base) | `KLOE-LA` `dA_FB(f0)` | `KLOE-LA` $\Delta a_\mu^{\text{ext}}$ ($10^{-11}$) | `KLOE-SA` ratio/base |
|---|---|---|---|---|---|
| `const-W BW` (baseline ansatz) | unphysical $\mathrm{Im}\,D\neq 0$ | `-4.703e-4` (`1.000`) | `-1.396e-5` | `+2.5311` (`+2.6231` at $N=4000$) | `1.000` |
| `NWA` ($\Gamma_\sigma\to 0^+$) | strictly real | `-6.490e-4` (`1.380`) | `-2.952e-5` | `+3.3697` (`+3.5228` at $N=4000$) | `1.302` |
| `KL_Sw_norm` ($S$-wave BW, $1/Z$, $\Lambda=2\text{ GeV}$) | strictly real | `-4.533e-4` (`0.964`) | `-2.428e-5` | `+2.3387` (`-7.6%` vs base) | `0.713` |
| `KL_Sw_unn` ($S$-wave BW, unnorm., $\Lambda=2\text{ GeV}$) | strictly real | `-3.076e-4` (`0.654`) | `-1.648e-5` | `+1.5870` (`-37.3%` vs base) | `0.484` |
| `KL_Ad_unn` (chiral Adler-zero, unnorm., $\Lambda=2\text{ GeV}$) | strictly real | `-2.966e-4` (`0.631`) | `-1.679e-5` | `+1.5328` (`-39.4%` vs base) | `0.500` |

*Physical interpretation:* On the integrated $C$-even `KLOE-LA` cross section (dominated by the $\rho$ peak where $F_\pi^V(M_{\pi\pi}^2)^*$ and $J_\rho(M_{\pi\pi}^2)$ share the same $\rho$ Breit–Wigner phase), the denominator damping of `const-W` partially compensates its unphysical spacelike phase rotation, landing within $3.6\%$ of `KL_Sw_norm` (and `KL_Sw_norm` exhibits the same strong mass/width spread: `SUM` in `[-7.554e-4, -1.871e-4]` across PDG corners). However, away from the $\rho$ peak, in `KLOE-SA` (`KL_Sw_norm` is $29\%$ smaller), in the $C$-odd asymmetry $\Delta A_{\text{FB}}$ (where `Born FSR^*` carries constant phase $F_\pi^V(s)^*$, increasing $|\Delta A_{\text{FB}}(f_0)|$ by $+74\%$ under `KL_Sw_norm` and $+111\%$ under `NWA`), and across unnormalized vs. normalized spectral/NWA prescriptions ($0.63\text{–}1.38\times$), the propagator model introduces a $\sim \pm 35\%$ systematic uncertainty beyond $(M_\sigma, \Gamma_\sigma, \Gamma_{\gamma\gamma})$.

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

Note: `KLOE-LA-2g` has large variance on `eta` and `eta'` because the narrow $\eta/\eta'\to\pi^+\pi^-\gamma$ poles sit inside the $M_{\pi\pi\gamma}$ acceptance window. Also, in tree-level double-real emission, the intermediate scalar invariant mass squared $K^2 = M_{\gamma\gamma}^2 \ge 0$ ($s$-channel) or $K^2 = M_{\pi\pi\gamma}^2 > 4m_\pi^2$ ($t,u$-channels) is strictly timelike (unlike the 1-loop virtual box where $K^2$ enters the spacelike region), though the `f0(500)` double-real channels carry analogous sensitivity to $(M_\sigma,\Gamma_\sigma,\Gamma_{\gamma\gamma})$. Finally, `dr_2pi3g.c:875` normalizes the `d/LO(1g)` column using rounded `lo1g_nb = {2.68, 16.70, 0.08}` rather than `lo_bench.txt` `{2.67755, 16.70360, 0.08434}`, introducing a $+0.09\%$, $-0.02\%$, and $-5.15\%$ rounding shift on `d/LO(1g)` for `KLOE-LA-2g`, `KLOE-SA-2g`, and `BESIII-2g` respectively (`d/LO(2g)` is unaffected).

---

## 8. Limitations and Open Items

1. **Missing full NNLO $2\to 3$ QED matched to soft resummation:** Not computed here; `arXiv:2610.09680` covers NNLO ISC+VPC for $\mu^+\mu^-\gamma$ only, and `arXiv:2611.07067` resums $\mathcal{O}(\alpha^2 L)$ only.
2. **Resonance/VMD model and $f_0(500)$ spacelike propagator vs. full dispersive unitarization:** Our 1-loop amplitudes use narrow-width/Breit–Wigner resonance poles (and single-channel Källén–Lehmann spectral benchmarks for $f_0(500)$) with VMD / HKZ / DHS / PDG 2026 couplings rather than coupled-channel Muskhelishvili–Omnès / Khuri–Treiman $\pi\pi$–$K\bar K$ unitarization. This is the dominant theoretical uncertainty: varying $M_\sigma\in[0.40,0.55]\text{ GeV}$ at fixed $\Gamma_{\gamma\gamma}=1.7\text{ keV}$ shifts `KLOE-LA` `SUM P+S+A+T` across `[-7.369e-4, -2.101e-4]` (combined PDG $(M_\sigma,\Gamma_\sigma)$ corners `[-8.042e-4, -1.838e-4]`), replacing the unphysical spacelike constant width with strictly real-at-spacelike NWA / Källén–Lehmann spectral propagators spans `0.63–1.38×` (and increases $|\Delta A_{\text{FB}}(f_0)|$ by $+74\%$ to $+111\%$), and a $+29\%$ VMD mass shift halves $|f_0(500)|$ and flips `f1(1285)`.
3. **Omitted 1-loop sub-channels:** $t+u$-channel 4-point boxes for $A$ ($f_1,f_1',a_1^0$) and $T$ ($f_2(1270)$) (polynomial degree 7–8 in $\ell$), $S_{\text{brem}}$ 1-loop pentagon, and charged $a_1^\pm,\rho^\pm$ RChT 1-loop pentagons are evaluated at double-real tree level (`dr_2pi3g.c`) rather than 1-loop. (In `dr_2pi3g.c`, `a1+-` exceeds `ChPT_pol` by 8.9× in `KLOE-LA-2g`, so its 1-loop evaluation is a priority follow-up.)
4. **Low-energy `pi_box_EH` caveat:** The EH contact term is valid only for $E\ll 2m_\pi$; its $+6.48\times 10^{-4}$ (`KLOE-LA`), $+11.56\%$ (`BESIII`), and $+95.5\%$ (`B`) values are upper-bound/EFT-breakdown diagnostics and are **excluded** from `SUM P+S+A+T`.
5. **High-$\sqrt{s}$ damping:** The `BESIII` and `B` 1-loop $t+u$ numbers show that single-resonance VMD cannot be extrapolated above $\sim 1\text{ GeV}$ without short-distance/pQCD constraints.
6. **$\epsilon_{\text{cw}}$ residual regulator:** From $\epsilon_{\text{cw}}=10^{-6}\to 10^{-7}$ in `selftest.txt`, `eta` shifts by `+10.8%` (since $M_\eta\Gamma_\eta\approx 7.2\times 10^{-7}\text{ GeV}^2$ competes with $\epsilon_{\text{cw}}s$) and `ChPT_pol` shifts by `-13.4%` ($\Gamma_X=0$), while `pi0` shifts by `+0.42%` and `eta'`, `f0(500)`, `f0(980)` are stable to $\le 0.004\%$ (Sec. 5.2).

---

## 9. Exact Reproduction Commands (1 CPU core each)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# 1. Off-shell Ward / Bose / C-parity / Landau-Yang / Low / EH verification (~1 s)
python3 verify_tensors.py

# 2. LO mu+mu-gamma (vs 2610.09680 Table 1) & pi+pi-gamma benchmarks (~80 s)
gcc -O3 -Wall -o lo_bench lo_bench.c -lm && ./lo_bench

# 3. 1-loop 2pi3gamma(*) selftest (<1 s), production runs, and expanded scans
gcc -O3 -Wall -Wno-unused-function -o sd_1loop_fast sd_1loop_fast.c -lm
./sd_1loop_fast --selftest
./sd_1loop_fast --run 4000 12 10 1e-6 data/sd_4k 0   # KLOE-LA
./sd_1loop_fast --run 4000 12 10 1e-6 data/sd_4k 1   # KLOE-SA
./sd_1loop_fast --run 2000 12 10 1e-6 data/sd_2k 2   # BESIII
./sd_1loop_fast --run 2000 12 10 1e-6 data/sd_2k 3   # B
# Headline N=4000 f0(500) mass/width/corner/NWA/DHS scan (~60 s)
gcc -O3 -Wall -Wno-unused-function -o f0_headline_scan f0_headline_scan.c -lm && ./f0_headline_scan
# Expanded 27-variation correlated sensitivity & Kallen-Lehmann scan (~2.5 min per scenario at N=150)
./sd_1loop_fast --scan 150 0 data/sd_scan150
./sd_1loop_fast --scan 150 1 data/sd_scan150

# 4. Double-real e+e- -> pi+pi-gamma gamma (~3 min at N=40000)
gcc -O3 -Wall -Wno-unused-function -o dr_2pi3g dr_2pi3g.c -lm
./dr_2pi3g 40000
```
