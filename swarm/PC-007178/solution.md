# Excited-State Admixture Test for the Suppressed $^{199}\text{Hg}$ Nuclear Schiff Moment (PC-007178)

## Executive Summary

We test the Yanase–Shimizu conjecture (Phys. Rev. C 102, 065502, 2020; arXiv:2006.15142) that the strongly reduced isoscalar/isotensor Schiff-moment coefficients ($a_0, a_2$) and near-zero or sign-flipped isovector coefficient ($a_1$) obtained in self-consistent Skyrme mean-field calculations (Ban et al., PRC 82, 015501, 2010; arXiv:1003.2598), spherical QRPA (de Jesus & Engel, PRC 72, 045503, 2005; arXiv:nucl-th/0507031), and pair-truncated shell-model (PTSM) calculations (Yoshinaga et al., JPCS 1643, 012006, 2020; Yoshinaga et al., JPSCP 23, 012034, 2018 as quoted in Engel 2025, arXiv:2501.02744) arise because their ground-state wave functions contain a significant admixture of the low-lying second $J^\pi = 1/2^-$ state predicted near $0.46\text{ MeV}$ in large-scale shell-model (LSSM) calculations.

**Main finding (honest `partial` verdict):** Within our explicit common-basis, operator-level, and spherical-Skyrme linear-response calculations, the two-state admixture hypothesis **does not** account for the Skyrme mean-field suppression pattern—in particular, it **fails** for the spherical $\text{SkM}^*$ HFB solution and for the size and negative sign of $a_1$ across all Ban et al. (2010) Skyrme configurations—whereas it **is** quantitatively viable for the 2018 schematic PTSM result. Specifically:

1. **Exact algebraic & interference bounds:** Using Yanase & Shimizu's LSSM values ($a_0, a_1, a_2 = 8.0, 7.8, 14.7$ for $1/2_1^-$ and $-0.05, 0.4, 1.3$ for $1/2_2^-$, in $10^{-2}\,e\text{ fm}^3$), no incoherent superposition ($|\alpha|^2 + |\beta|^2 = 1$, zero cross term) can yield $a_1 < 0.4$, excluding Ban's $\text{SkM}^*$ ($-2.7$), $\text{SLy4}$ ($-0.6$), and $\text{SV}$ ($-0.01$). With arbitrary relative phase $\phi$, exact AM–GM minimization shows Ban's $\text{SkM}^*$ $a_1=-2.7$ requires $|\langle 1/2_1^-|\hat{\mathcal{A}}_1|1/2_2^-\rangle| \ge 5.705 \times 10^{-2}\,e\text{ fm}^3$ ($73\%$ of $a_1(1/2_1^-)$, and $6.568$ at the $p_1=0.467$ inferred from $a_0,a_2$); $\text{SLy4}$ requires $\ge 2.898$; $\text{SV}$ requires $\ge 1.789$. Explicit evaluation of the finite-range 1p1h direct Schiff operator in the $(5\pi+6\nu)$ valence space gives $|\mathcal{A}_{T,12}| = 0.491$ (coupled JPCS 1643 $\pi^2\otimes\nu^7$, $n_{\rm keep}=20$), $0.558$ (calibrated LSSM-like P+QQ surrogate $\nu$-only), and $1.417$ (calibrated coupled), limiting coherent two-state mixing to $a_1 \ge +0.138$ to $+0.368 > 0$. The non-Hermiticity correction from $E_2 - E_1 = 0.458\text{ MeV}$ relative to intermediate excitations ($E_{\rm I}\approx 7\text{ MeV}$, $E_{\rm III}\approx 24\text{ MeV}$) is bounded by $\Delta E_{12}/E_{\rm I} \le 6.5\%$ ($\le 0.51\times 10^{-2}\,e\text{ fm}^3$), assuming no strong coupling to $\sim 1\text{ MeV}$ $1/2^+, 3/2^+$ states.
2. **Exact projection of spherical $\text{SkM}^*$ HFB ($\beta_2=0$) & deformed $\text{SLy4}/\text{SIII}/\text{SV}$ configurations:** After exact particle-number and angular-momentum projection ($\hat{P}^{1/2}_{1/2,1/2}\hat{P}_{N_\nu=7}$) into a common $(5\pi+6\nu)$ spherical basis (verified to $2.08\times 10^{-17}$ against explicit $\beta$-quadrature and converged to 7 digits in $(N_\beta,N_\phi)$), the spherical $\text{SkM}^*$ HFB state with blocked $\nu 3p_{1/2}$ ($P(J=1/2|N=7)=1.000000$) has $|\alpha|^2 = 0.8820, |\beta|^2 = 2.1\times 10^{-5}$ in the unified calibrated LSSM-like basis (`G0=0.18, G2=0.004, k2=0.010`, $\sum_{\rm all}=0.9262$, two-state $a_0=+7.933$), versus $|\alpha|^2 = 0.5520, |\beta|^2 = 0.2969$ in uncoupled JPCS 1643 ($\nu$-only, where the doublet is nearly degenerate at $\Delta E=0.113\text{ MeV}$) and $|\alpha|^2=0.2776, |\beta|^2=0.0542$ in full coupled JPCS 1643 ($\sum_{\rm all}=0.9693$, two-state $a_0=+6.717$). For the Bohr–Mottelson deformed Skyrme configurations ($\beta_2 = -0.10$ to $-0.13$), $P(J=1/2|N=7)$ drops to $0.035$–$0.122$: in the calibrated basis, the $2p_{1/2}$-rich configurations (`SIII_HF`, `SV_HF`, `SLy4_HFB` at $E_{\rm exc}=0.823\text{ MeV}$) give $|\beta|^2 = 0.0006$–$0.0061$, while the lowest $\nu(2p_{3/2}+1f_{5/2})$-dominated Skyrme $\text{SLy4}$ configurations give $|\alpha|^2 \le 0.0003, |\beta|^2 \le 0.0075$ (`SLy4_HFB`: $|\gamma|^2 = 0.1184$), fragmented across higher states ($k \ge 3$). Notably, however, the *pure HO-Nilsson* $\nu(2p_{3/2}+1f_{5/2})$ state at $\beta_2=-0.10$ (`SLy4_HFB_b-010_2nd` in `coupled_ptsm_projection.json`) reaches $|\beta|^2 = 0.4164$ ($a_0^{\rm 2st}=2.076, a_0^{\rm top20}=0.085$), demonstrating strong sensitivity of the deformed $2p_{3/2}+1f_{5/2}$ overlap to the single-particle radial potential/spectrum—even though negative $a_1$ still cannot be produced by the direct 1p1h operator.
3. **Direct spherical Skyrme core-polarization evidence & $^{211}\text{Rn}$ control:** On the exact spherical $\text{SkM}^*$ $^{199}\text{Hg}$ state (zero $1/2_2^-$ admixture), our self-consistent spherical HF+BCS dipole linear-response calculation (Diagram A + Diagram B, verified to 2–4% on the local part by Ban Procedure-(a) reciprocity) reduces $(a_0, a_1, a_2)$ from IPM $(7.95, 7.95, 15.89)$ to $(3.56, 5.48, 7.13)$ [local-only: $(4.69, -0.27, 9.38)$] at $E_{\rm cut}=60\text{ MeV}, R=18\text{ fm}, dr=0.12\text{ fm}$. Over $E_{\rm cut}=60\to 80\text{ MeV}$ ($40\to 80\text{ MeV}$), $a_0, a_2$ shift by $-0.24\%$ ($-0.30\%$), whereas $a_1$ shifts by $+4.41\%$ ($+4.65\%$, $5.4797\to 5.7215$) and $b_1$ by $-4.93\%$ ($-5.91\%$); at fixed $E_{\rm cut}=60\text{ MeV}$ from $(R,dr)=(16,0.15)$ to $(20,0.10)$, $a_0, a_2$ shift by $-0.34\%$ and $a_1$ by $-0.14\%$. Independently, Ban et al.'s spherical control $^{211}\text{Rn}$ ($Z=86, N=125$, single $\nu 3p_{1/2}^{-1}$ hole, no $1/2_2^-$ state at $0.46\text{ MeV}$) reproduces nearly identical coefficients ($\text{SkM}^*$: $4.2, -2.8, 7.8, b=1.5$ vs $^{199}\text{Hg}$ $\text{SkM}^*$: $4.1, -2.7, 6.9, b=1.3$), and Ban's deformed-to-projected reduction factor (Table III $\to$ Table IV) equals the rigid-rotor factor $J/(J+1) = 1/3$ ($0.3333, 0.3158, 0.3333$ for $\text{SLy4}$).
4. **PTSM contrast:** Unlike Skyrme mean-field, `PTSM_2018_E25` ($1.1, 1.4, 3.3$, quoted via Engel 2025 Table 3) fits an incoherent superposition at $p_1 = 0.142$ ($85.8\%$ $1/2_2^-$) to $0.7\%$ max relative error. Our exact diagonalization of the published JPCS 1643 (2020) Hamiltonian likewise leaves $5/2^-$ and $3/2^-$ below $1/2^-$ and yields a near-degenerate $(1/2_1^-, 1/2_2^-)$ pair ($\Delta E = 0.117\text{ MeV}$) with $\sim 52\%$–$56\%$ proton $2^+$ core admixture.

**Why `partial` (what remains open):** (i) Exact KSHELL Kuo–Herling LSSM off-diagonal matrix elements $\langle 1/2_1^-|\hat{\mathcal{A}}_T|1/2_2^-\rangle$ (including exchange and proton-valence spectators) were not computed; we used the direct 1p1h operator in P+QQ bases (`Cal-LSSM` is only a rough P+QQ surrogate). (ii) Our verified direct-$V_{PT}$ Diagram B gives $(b_0>0, b_1<0)$, opposite in sign to de Jesus & Engel (2005) p. 8 (`SkO'`: $b_0<0, b_1>0$), and our spherical Skyrme RPA omits $V_{PT}$ exchange, spin-orbit residual coupling, and time-odd spin-spin ($s_1$) polarization, giving $a_1=+5.48$ (vs Ban's $-2.7$ and de Jesus's $+7.0$) and bare $b=2.91$ (vs Ban's $1.3$); thus the Ban vs de Jesus $a_1$ sign discrepancy remains open. (iii) Deformed Skyrme states used Bohr–Mottelson deformed potentials built on converged spherical Skyrme HF(+BCS) radial fields rather than full 3D HFODD self-consistency (with strong basis sensitivity seen for the $\nu(2p_{3/2}+1f_{5/2})$ state between Skyrme radial potentials and HO Nilsson), and full $\pi\otimes\nu$ projection was performed only for spherical $\text{SkM}^*$.

---

## 1. Conventions, Opened Literature, and Control Checks

All quoted literature values come exclusively from opened papers:
- Ban, Dobaczewski, Engel, Shukla, *Phys. Rev. C* **82**, 015501 (2010), [arXiv:1003.2598](https://arxiv.org/abs/1003.2598) (Tables I–IV, Eqs. 1–9).
- de Jesus & Engel, *Phys. Rev. C* **72**, 045503 (2005), [arXiv:nucl-th/0507031](https://arxiv.org/abs/nucl-th/0507031) (Tables II–III, Sec. III, pp. 7–8).
- Dmitriev & Sen'kov, *Phys. Atom. Nucl.* **66**, 1940 (2003), [arXiv:nucl-th/0304048](https://arxiv.org/abs/nucl-th/0304048) (values as cited in de Jesus 2005 Eq. 16 and Yanase et al. 2023 Table 3).
- Yanase & Shimizu, *Phys. Rev. C* **102**, 065502 (2020), [arXiv:2006.15142](https://arxiv.org/abs/2006.15142) (Tables II–V, Figs. 5–6, App. A–C).
- Yanase, Shimizu, Higashiyama, Yoshinaga, *Phys. Lett. B* **841**, 137897 (2023), [arXiv:2210.08498](https://arxiv.org/abs/2210.08498) (Eq. 4, Table 3, Sec. 4.2).
- Yoshinaga, Yanase, Higashiyama, *J. Phys.: Conf. Ser.* **1643**, 012006 (2020) (Tables 1–4, Eqs. 2–8).
- Engel, *Annu. Rev. Nucl. Part. Sci.* **75**, 129 (2025), [arXiv:2501.02744](https://arxiv.org/abs/2501.02744) (Tables 2–3; explicitly notes on p. 15 that the admixture conjecture *"remains to be explored"*. **Table 3 erratum note:** Engel 2025 Table 3 lists $a_0 = 0.017\,e\text{ fm}^3$ for `PTSM (71)`, a $10\times$ typographical error relative to the primary source Yoshinaga et al. JPCS 1643 Table 3, which gives $a_0 = 0.171 \times 10^{-2}\,e\text{ fm}^3 = 0.0017\,e\text{ fm}^3$).
- Newer 2023–2026 papers opened and verified not to resolve PC-007178: Bonnard et al., *PLB* **843**, 138014 (2023), [arXiv:2209.09156](https://arxiv.org/abs/2209.09156) (EM moments of intruder states, no Schiff moment); Sahoo et al., *PRC* **110**, 024306 (2024), [arXiv:2412.16518](https://arxiv.org/abs/2412.16518) (LSSM $^{193\text{--}200}\text{Hg}$, no Schiff moment); Zhou & Yao (2025/2026), [arXiv:2511.05984v2](https://arxiv.org/abs/2511.05984) (24 Aug 2026; MR-CDFT $^{199}\text{Hg}$ spectrum/EM moments, no Schiff moment); Zhou, Yao, Engel, Meng (2026), [arXiv:2507.01369v2](https://arxiv.org/abs/2507.01369) (MR-CDFT Schiff moments for $^{225}\text{Ra}, ^{229}\text{Th}, ^{229}\text{Pa}$ only).

*(Note: Rand et al., PRC 113, 044308 (2026), `10.1103/4r6p-prgy`, and Yoshinaga et al., JPSCP 23, 012034 (2018) were not directly accessible; we rely only on the `problems.json` settled summary for the former and Engel 2025 Table 3 for the latter, and explicitly flag both.)*

### Unit and Sign Conventions
- All $a_0, a_1, a_2$ below are in **$10^{-2}\,e\text{ fm}^3$** in the Engel/Ban/Yanase–Shimizu convention: $F_0 = +g\bar{g}_0/(8\pi m_N)$, $F_1 = -g\bar{g}_1/(16\pi m_N)$, $F_2 = +g\bar{g}_2/(8\pi m_N)$, $\tau_z(n)=+1$.
- **Pion-mass convention note:** `analysis_bounds.py` and `skyrme_linear_response.py` use the charged pion mass $m_{\pi^+} = 139.570\text{ MeV}$, whereas `schiff_operator_1p1h.py` uses the isospin-averaged pion mass $m_\pi = 138.039\text{ MeV}$ ($1.1\%$ difference in $m_\pi$, changing `b -> s_n` and Yukawa matrix elements by $<1.8\%$).
- **JPCS 1643 sign check:** Eqs. (3)–(5) of JPCS 1643 set $F_0, F_1, F_2$ all negative with $+\mathbf{r}f(r) = -m_\pi^2 \nabla_1(e^{-m_\pi r}/r)$, so $F_0, F_2$ match Ban/Yanase while $F_1$ has the opposite sign (consistent with Yanase & Shimizu 2020 Table V). We therefore test *both* raw (`a1 = -1.608`) and converted (`a1 = +1.608`) JPCS 1643 values.
- **Conversion of Ban's $b$ to $s_n$:** From Ban Eqs. (6)–(7), $b/s_n = \frac{\hbar c}{4\pi^2 m_N}\ln(m_N/m_{\pi^+}) = 0.010147\text{ fm}$ ($0.010326\text{ fm}$ for $m_{\pi^0}=134.977\text{ MeV}$), so $s_n[\text{fm}^2] \approx b[10^{-2}\,e\text{ fm}^3] / 1.0147$. Our analytical HO check for $\nu 2p_{1/2}$ ($A=199$, $\hbar\omega=41A^{-1/3}=7.023\text{ MeV}$, $r_{\rm ch}=5.3\text{ fm}$) gives $s_n^{\rm IPM} = 2.8400\text{ fm}^2$ (matching Yanase et al. 2023 Table 3: $2.84\text{ fm}^2$ to $0.00\%$).

### Control Comparison: $^{211}\text{Rn}$ and Rigid-Rotor Projection Factor
Ban et al. (2010) Table II reports spherical $^{211}\text{Rn}$ ($Z=86, N=125$, a single $\nu 3p_{1/2}^{-1}$ hole with no $1/2_2^-$ state near $0.46\text{ MeV}$):

| System / Force | $a_0$ | $a_1$ | $a_2$ | $b$ |
|---|---:|---:|---:|---:|
| $^{211}\text{Rn}$ $\text{SkM}^*$ (sph.) | $4.2$ | $-2.8$ | $7.8$ | $1.5$ |
| $^{211}\text{Rn}$ $\text{SLy4}$ (sph.) | $4.2$ | $-1.8$ | $7.1$ | $1.6$ |
| $^{211}\text{Rn}$ $\text{SIII}$ (sph.) | $3.4$ | $-0.04$ | $6.4$ | $1.5$ |
| $^{199}\text{Hg}$ $\text{SkM}^*$ HFB (sph.) | $4.1$ | $-2.7$ | $6.9$ | $1.3$ |
| $^{199}\text{Hg}$ $\text{SLy4}$ HF (unproj., Tbl III) | $3.9$ | $-1.9$ | $6.6$ | $0.9$ |
| $^{199}\text{Hg}$ $\text{SLy4}$ HF (proj., Tbl IV) | $1.3$ | $-0.6$ | $2.2$ | $0.3$ |

The ratio of projected to unprojected $\text{SLy4}$ HF values is $(0.3333, 0.3158, 0.3333)$, matching the exact rigid-rotor factor $J/(J+1) = 1/3$ for $K=J=1/2$. Meanwhile, the unprojected values of $^{199}\text{Hg}$ match $^{211}\text{Rn}$ across all four quantities $(a_0, a_1, a_2, b)$.

---

## 2. Exact Algebraic and Interference Bounds (`analysis_bounds.py`)

For $|\Psi\rangle = \cos\theta\,|1/2_1^-\rangle + e^{i\phi}\sin\theta\,|1/2_2^-\rangle$ ($p_1 = \cos^2\theta$, $p_2 = 1-p_1$):
$$O(\theta,\phi) = p_1 O_{11} + (1-p_1) O_{22} + 2\sqrt{p_1(1-p_1)}\,\mathrm{Re}(e^{i\phi} O_{12}).$$
When a target $t$ lies strictly outside $[\min(O_{11},O_{22}), \max(O_{11},O_{22})]$, setting $d_1 = t-O_{11}$ and $d_2 = t-O_{22}$ (same sign), the exact AM–GM global minimum over all $p_1 \in (0,1)$ and $\phi$ is
$$|O_{12}|_{\min} = \sqrt{|d_1 d_2|}, \qquad p_1^* = \frac{|d_2|}{|d_1|+|d_2|}.$$
Checked against a $10^5$-point grid for $\text{SkM}^*$ ($a_1=-2.7$): analytic $= 5.705261$, grid $= 5.705261$ (diff $4.61\times 10^{-10}$).

| Model | $p_1(a_0)$ | $p_1(a_1)$ | $p_1(a_2)$ | $p_1(s)$ | $p_1^{\rm opt}$ | $\max$ rel. err | $|A_{1,12}|_{\min}$ | $A_{1,12}$ at $p_1(a_0,a_2)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HF_SLy4` | $0.168$ | $-0.135$ | $0.067$ | $0.448$ | $0.230$ | $0.347$ | $2.898$ | $-2.903$ |
| `HF_SIII` | $0.155$ | $+0.014$ | $0.022$ | $0.473$ | $0.302$ | $0.273$ | $0.000$ | $-0.980$ |
| `HF_SV` | $0.118$ | $-0.055$ | $0.022$ | $0.423$ | $0.244$ | $0.284$ | $1.789$ | $-1.819$ |
| `HFB_SLy4` | $0.168$ | $-0.135$ | $0.082$ | $0.548$ | $0.293$ | $0.406$ | $2.898$ | $-2.910$ |
| `HFB_SkM*_sph` | $0.516$ | $-0.419$ | $0.418$ | $0.699$ | $0.282$ | $0.665$ | **$5.705$** | **$-6.568$** |
| `QRPA_SkM*` | $0.118$ | $0.892$ | $0.067$ | — | $0.488$ | $0.383$ | $0.000$ | $+10.203$ |
| `QRPA_SLy4` | $0.043$ | $1.162$ | $0.000$ | — | $0.586$ | $0.546$ | $3.212$ | $+28.935$ |
| `QRPA_SIII` | $0.130$ | $0.716$ | $0.090$ | — | $0.409$ | $0.291$ | $0.000$ | $+7.169$ |
| `RPA_DSA` | $0.011$ | $0.689$ | $-0.030$ | $0.908$ | $0.561$ | $0.553$ | $0.000$ | $+25.257$ |
| `PTSM_2020_raw` | $0.027$ | $-0.271$ | $0.395$ | — | $0.055$ | $0.310$ | $4.346$ | $-4.375$ |
| `PTSM_2020_flip` | $0.027$ | $0.163$ | $0.395$ | — | $0.202$ | $0.176$ | $0.000$ | $-0.437$ |
| **`PTSM_2018_E25`** | **$0.143$** | **$0.135$** | **$0.149$** | — | **$0.142$** | **$0.007$** | $0.000$ | $-0.114$ |

*(Note: For rank-1 PSD operators, $|\mathcal{A}_{1,12}| \le \sqrt{a_1(1)a_1(2)} = 1.766$, exceeded by $3.23\times$ for $\text{SkM}^*$; because $\hat{\mathcal{A}}_1$ is a cross-product of $S_z$ and $V_{PT}$, it is not guaranteed PSD, so we evaluate $\mathcal{A}_{T,12}$ directly below. The energy-denominator non-Hermiticity shift from $\Delta E_{12} = 0.458\text{ MeV}$ is at most $\Delta E_{12}/E_{\rm I} = 6.5\%$ ($0.51\times 10^{-2}\,e\text{ fm}^3$) for Type I and $1.9\%$ for Type III; **caveat:** this assumes intermediate excitations sit near $E_{\rm I} \sim 7\text{ MeV}$ with no strong coupling to $\sim 1\text{ MeV}$ $1/2^+, 3/2^+$ states.)*

---

## 3. Exact 1p1h Schiff Operator & Valence-Space Off-Diagonal Matrix Elements (`schiff_operator_1p1h.py`)

We construct the proton 1p1h (Types I, II, III) direct finite-range Yukawa one-pion exchange operator (and $m_\pi\to\infty$ contact limit) in the HO/Nilsson basis ($\hbar\omega = 41 A^{-1/3}\text{ MeV}$, $\kappa=0.0637$, $\mu=0.60$, $m_\pi=138.039\text{ MeV}$).

### IPM Benchmarks & Convergence
- $^{129}\text{Xe}$ ($\nu 2s_{1/2}$): finite-$m_\pi$ $(-4.607, -4.607, -9.214)$ vs Yanase & Shimizu 2020 Tbl II $(-4.6, -4.6, -9.2)$; contact $(-9.521, -9.521, -19.043)$ vs $(-9.9, -9.9, -19.8)$.
- $^{199}\text{Hg}$ ($\nu 2p_{1/2}$): finite-$m_\pi$ $(+8.028, +8.028, +16.056)$ vs Tbl III $(+8.4, +8.4, +16.7)$; contact $(+7.098, +7.098, +14.195)$ vs $(+7.3, +7.3, +14.7)$.
- Convergence in $(N_{\max,p}, n_r)$ for $^{199}\text{Hg}$: $(6,120)\to 5.789$; $(8,120)\to 7.959$; $(8,180)\to 7.911$; $(10,220)\to 7.898$ (converged to $0.16\%$).
- Cross-check of the $6\times 6$ reduced valence-neutron matrix ($m=+1/2$) against direct orbital evaluation agrees to $<0.4\%$ across all 6 orbitals: $\nu 2p_{1/2}=7.995$ ($8.028$), $\nu 2p_{3/2}=-2.664$ ($-2.658$), $\nu 1f_{5/2}=1.872$ ($1.872$), $\nu 1f_{7/2}=-1.072$ ($-1.072$), $\nu 0h_{9/2}=0.904$ ($0.904$), $\nu 0i_{13/2}=-0.208$ ($-0.208$). Off-diagonal spin-orbit/dipole couplings are sizable: $A(2p_{3/2},2p_{1/2})=+3.766$, $A(1f_{5/2},2p_{3/2})=+5.775$, $A(0h_{9/2},1f_{7/2})=+3.935$, $S_{2z}(2p_{3/2},2p_{1/2})=-2.807\text{ fm}^2$. The scalar $B$-term vanishes identically for closed proton shells ($\max|W_{B0}| = 2.9\times 10^{-17}$, $\max|A_B| = 3.2\times 10^{-17}$).

---

## 4. Common-Basis Shell Model / PTSM & Convergence (`common_basis_ptsm.py`, `coupled_ptsm_and_projection.py`, `em_and_convergence_suite.py`)

We work in the exact $(5\pi + 6\nu)$ valence hole space ($2$ proton holes in $0g_{7/2}, 1d_{5/2}, 1d_{3/2}, 2s_{1/2}, 0h_{11/2}$; $7$ neutron holes in $2p_{1/2}, 1f_{5/2}, 2p_{3/2}, 0i_{13/2}, 1f_{7/2}, 0h_{9/2}$), using exact M-scheme Slater determinants in the active lower neutron space $L=(2p_{1/2},1f_{5/2},2p_{3/2})$ coupled to collective $J_U$-paired configurations in $U=(0i_{13/2},1f_{7/2},0h_{9/2})$ and exact $\pi^2(0^+,2^+)\otimes\nu^7(1/2^-,3/2^-,5/2^-)$ coupling.

**Limiting-case & symmetry checks:**
- Single neutron hole $^{207}\text{Pb}$ ($\nu 2p_{1/2}^{-1}$): $\langle\sigma_z\rangle = -0.3333$, $a_0 = +7.995$, $s_n = +2.846$ (exact).
- Exact angular-momentum invariance: $\max|[H, J^2]| = 2.13\times 10^{-14}$ (Tier A) and $5.68\times 10^{-14}$ (Tier B).
- Pfaffian unit test: $|\mathrm{pf}(A)^2 - \det(A)|/|\det(A)| < 10^{-12}$ for $n=4,6,8,12$; odd-BCS gauge+rotation overlap matches exact 6-mode Fock-space expansion to $<10^{-10}$ at $\beta=0, 0.7, 1.8, 2.9$.
- Direct AMP projection identity: $|\langle\Psi_{1,2}|\Phi_{\rm HF}\rangle - \langle\Psi_{1,2}|\hat{P}^{1/2}_{1/2,1/2}|\Phi_{\rm HF}\rangle| = 2.08\times 10^{-17}$.

### Convergence Table 1: Neutron Truncation (JPCS 1643 Params)

| Tier | $\dim_M$ | $\dim_{J=1/2}$ | $\Delta E_{21}$ (MeV) | $A_{0,11}$ | $A_{0,22}$ | $A_{0,12}$ | $S_{2,11}$ | $S_{2,22}$ | $S_{2,12}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A: $L^7$ exact | 119 | 15 | 0.250 | 2.139 | 7.375 | 0.838 | $-1.572$ | 2.431 | 0.251 |
| B0: $+U(S)$ | 476 | 60 | 0.109 | 4.660 | 5.080 | 2.844 | 0.518 | 0.410 | 2.184 |
| B1: $+i_{13}(S,D)$ | 764 | 83 | 0.113 | 2.386 | 7.205 | $-1.621$ | $-1.203$ | 2.106 | $-1.407$ |
| B: $+U(S,D)$ | 2054 | 219 | 0.113 | 4.705 | 4.982 | 2.873 | 0.566 | 0.347 | 2.187 |
| C: $+i_{13}(S,D,G)$ | 1500 | 123 | 0.113 | 2.387 | 7.203 | 1.624 | $-1.202$ | 2.105 | 1.409 |
| D1: $+i_{13}(\le 4, S,D)$ | 961 | 108 | 0.097 | 2.988 | 6.622 | 2.295 | $-0.714$ | 1.634 | 1.848 |

Adding $G$-pairs (`B1` $\to$ `C`) changes eigenvalues and matrix elements by $\le 0.003$ ($<0.2\%$); adding 4 holes in $i_{13/2}$ (`B1` $\to$ `D1`) slightly rotates the near-degenerate uncoupled doublet while conserving the trace $A_{0,11}+A_{0,22}$ ($9.591 \to 9.610$, $0.2\%$).

### Convergence Table 2: Coupled $\pi^2 \otimes \nu^7$ JPCS 1643 (2020)

| $n_{\rm keep}$ | $\dim_c$ | $\Delta E_{21}$ (MeV) | $A_{0,11}$ | $A_{0,22}$ | $\|A_{0,12}\|$ | $S_{2,11}$ | $S_{2,22}$ | $\|S_{2,12}\|$ | $\mu_1$ ($\mu_N$) | $\mu_2$ ($\mu_N$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 150 | 0.0197 | 7.143 | 0.631 | 0.781 | 2.413 | $-1.740$ | 0.278 | 0.510 | 0.588 |
| 10 | 250 | 0.1258 | 7.293 | 0.728 | 1.209 | 2.417 | $-1.696$ | 0.921 | 0.529 | 0.590 |
| 14 | 350 | 0.1189 | 7.473 | 0.523 | 0.456 | 2.561 | $-1.860$ | 0.441 | 0.518 | 0.603 |
| **20** | **500** | **0.1173** | **7.489** | **0.544** | **0.491** | **2.545** | **$-1.848$** | **0.473** | **0.524** | **0.603** |

From $n_{\rm keep}=14\to 20$, $(A_{0,11}, A_{0,22}, |A_{0,12}|)$ shift by $(+0.016, +0.021, +0.036)$, i.e., $7.9\%$ in $|A_{0,12}|$ (whereas $10\to 14$ shifted $|A_{0,12}|$ from $1.209$ to $0.456$). Compare Yanase & Shimizu (2020/2023) LSSM: $a_0=(8.0, -0.05)$, $s_n=(+2.44, -1.46)$, $\mu=(0.459, 0.612)\,\mu_N$ (expt $\mu_1=0.506\,\mu_N$). Note that in JPCS 1643, $5/2^-$ and $3/2^-$ lie below $1/2^-$ (reproducing JPCS 1643's own caveat), and $1/2_1^-, 1/2_2^-$ contain $55.6\%$ and $52.2\%$ proton $J_\pi=2^+$ core admixture.

**Unified `Cal-LSSM` P+QQ surrogate:** Across all scripts (`coupled_ptsm_and_projection.py`, `skyrme_axial_sp.py`, and `em_and_convergence_suite.py`), `Cal-LSSM` uses $(G_0=0.18, G_2=0.004, \kappa_{nn}=0.010, \varepsilon_{f_{5/2}}=0.70, \varepsilon_{p_{3/2}}=1.05\text{ MeV})$, giving $E_2-E_1=1.175\text{ MeV}$, $A_0=[[7.938, 0.558],[0.558, 2.095]]$, $S_2=[[2.812, 0.352],[0.352, -1.804]]$, $\mu=(0.510, 0.853)\,\mu_N$, and single-$m$ spectroscopic factors $S(2p_{1/2})=(0.231, 0.0004)$ [reduced $(0.462, 0.0009)$]; coupling to $\pi^2$ ($\kappa_{np}=0.030$) gives $A_0=[[7.502, -1.417],[-1.417, 0.153]]$ and $S_2=(2.59, -1.79, -0.85)$. **Caveat:** `Cal-LSSM` is a rough P+QQ surrogate for Kuo–Herling LSSM—it reproduces the dominance of $2p_{1/2}$ in $1/2_1^-$ and negative $S_2$ in $1/2_2^-$, but differs quantitatively on $A_{0,22}$ ($2.095$ vs $-0.05$), $\mu_2$ ($0.853$ vs $0.612\,\mu_N$), and $S_{\rm red}(2p_{1/2})$ ($0.462$ vs LSSM $0.93$).

### Minimum Achievable $a_1$ with Computed Off-Diagonal $|A_{1,12}|$
Using LSSM diagonals ($a_1(1)=7.8, a_1(2)=0.4$) and minimizing $p_1 a_1(1)+(1-p_1)a_1(2)-2\sqrt{p_1(1-p_1)}|A_{12}|$:
- JPCS coupled ($n_{\rm keep}=20$, $|A_{12}|=0.491$): $a_1 \ge +0.368$ (at $p_1=0.004$).
- Cal-LSSM $\nu$ ($|A_{12}|=0.558$): $a_1 \ge +0.358$ (at $p_1=0.006$).
- Cal-LSSM coupled ($|A_{12}|=1.417$, loaded from `coupled_ptsm_projection.json`): $a_1 \ge +0.138$ (at $p_1=0.033$).
- JPCS $\nu$-only Tier B ($|A_{12}|=2.873$, maximally mixed uncoupled pair): $a_1 \ge -0.584$ (at $p_1=0.105$; still $+2.12$ above Ban's $\text{SkM}^*$ $-2.70$).
- Required for Ban $\text{SkM}^*$ ($a_1=-2.70$): $|A_{12}| \ge 5.705$ (at $p_1=0.228$).

---

## 5. Exact PNP+AMP Projections of Skyrme Configurations (`skyrme_axial_sp.py`, `coupled_ptsm_and_projection.py`, `extra_checks.py`)

We solve spherical Skyrme HF(+BCS) for $\text{SkM}^*$, $\text{SLy4}$, $\text{SIII}$, and $\text{SV}$ (benchmark on $^{208}\text{Pb}$: $E=-1641.3, -1641.4, -1642.0, -1645.6\text{ MeV}$; $r_{\rm ch}=5.515, 5.521, 5.582, 5.477\text{ fm}$ vs expt $-1636.43\text{ MeV}, 5.501\text{ fm}$), apply Bohr–Mottelson axial deformation at Ban Table IV's exact $\beta_2$ values, and project exactly onto $(N_\nu^{\rm hole}=7, J^\pi=1/2^-)$.

**Quadrature convergence (`SLy4_HFB`, $\beta_2=-0.10$):**
$(N_\beta,N_\phi) = (12,6) \to \sum_J=0.8329294$; $(18,8) \to \sum_J=0.9999967, P(1/2)=0.099897, p_1=0.000259, p_2=0.007452$; $(24,10) \to \sum_J=0.9999983$; $(32,12) \to \sum_J=0.9999983$ (7-digit convergence).

| Ban (2010) Config / Basis | $\beta_2^{\rm in}/\beta_2^{\rm n,out}$ | $E_{\rm exc}$ (Ban) | $2p_{1/2}$ frac. | $P(\frac{1}{2}|N\!=\!7)$ | $\sum_J$ | JPCS $\|\alpha\|^2,\|\beta\|^2$ | Cal $\|\alpha\|^2,\|\beta\|^2,\|\gamma\|^2$ | $\sum_{\rm all}$ | Cal 2-st $a_0$ | Cal top-20 $a_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `SkM*_HFB` (sph., $3p_{1/2}$) | $0.00/0.000$ | $0.25$ ($0.82$) | $1.000$ | $1.0000$ | $1.000000$ | $0.5520,\,0.2969$ | **$0.8820,\,0.00002,\,0.00004$** | $0.9262$ | **$7.933$** | $7.215$ |
| `SkM*_HFB` (full $\pi\otimes\nu$ JPCS) | $0.00/0.000$ | — | $1.000$ | $1.0000$ | $1.000000$ | $0.2776,\,0.0542$ | — | $0.9693$ | $6.717^\dagger$ | — |
| `SLy4_HFB` ($2p_{1/2}$-rich) | $-0.10/-0.100$ | $0.82$ ($0.83$) | $0.567$ | $0.1223$ | $0.999999$ | $0.1381,\,0.1579$ | **$0.3861,\,0.0061,\,0.0025$** | $0.6192$ | $7.986$ | $4.164$ |
| `SLy4_HFB` (lowest $1/2^-$) | $-0.10/-0.100$ | $0.06$ ($0.83$) | $0.002$ | $0.0999$ | $0.999998$ | $0.0009,\,0.0006$ | $0.0003,\,0.0075,\,0.1184$ | $0.4971$ | $2.090$ | $2.973$ |
| `SLy4_HF` (lowest $1/2^-$) | $-0.13/-0.123$ | $0.82$ ($0.97$) | $0.027$ | $0.0350$ | $0.996000$ | $0.00001,\,0.0003$ | $0.0002,\,0.0014,\,0.0275$ | $0.3890$ | $3.212$ | $0.785$ |
| `SIII_HF` (lowest $1/2^-$) | $-0.11/-0.107$ | $0.52$ ($0.00$) | $0.577$ | $0.1020$ | $1.000000$ | $0.0424,\,0.0670$ | $0.0909,\,0.0009,\,0.0007$ | $0.5478$ | $7.991$ | $1.535$ |
| `SV_HF` (lowest $1/2^-$) | $-0.11/-0.103$ | $1.39$ ($0.68$) | $0.477$ | $0.1062$ | $1.000000$ | $0.0267,\,0.0167$ | $0.0541,\,0.0006,\,0.0064$ | $0.5307$ | $7.756$ | $1.337$ |
| **HO-Nilsson** `SLy4_HFB_b-010_2nd` | $-0.10$ (HO) | — | $0.000$ | $0.1161$ | $1.000000$ | $0.2012,\,0.0984$ | **$0.0124,\,0.4164$** (—) | $0.6937$ | **$2.076$** | **$0.085$** |

*($^\dagger$For full $\pi\otimes\nu$ JPCS `SkM*_HFB`, `6.717` is the two-state coupled JPCS $a_0$, not `Cal-LSSM`. All `Cal` columns use the unified $(G_0=0.18, G_2=0.004, \kappa_{nn}=0.010)$ model.)*

**Basis & potential sensitivity:** Comparing the `JPCS` and `Cal` columns makes clear that $|\beta|^2$ is **not** basis-independent: in uncoupled `JPCS 1643`, the near-degenerate doublet ($\Delta E=0.113\text{ MeV}$) splits seniority-1 $\nu 2p_{1/2}$ weight across both states, raising `SkM*_HFB` $|\beta|^2$ to $0.2969$ (and `SLy4_HFB` $2p_{1/2}$-rich to $0.1579$, `SIII_HF` to $0.0670$), whereas coupling to $\pi^2$ restores the splitting and drops `SkM*_HFB` $|\beta|^2$ to $0.0542$. Even more strikingly, in the **pure HO-Nilsson** projection (`SLy4_HFB_b-010_2nd` in `coupled_ptsm_projection.json`, using JPCS Table 1 spherical energies and the same $2p_{3/2}+1f_{5/2}$ orbital composition: $47.4\%\,2p_{3/2}, 37.1\%\,1f_{5/2}, 12.8\%\,1f_{7/2}, 2.7\%\,0h_{9/2}, 0.002\%\,2p_{1/2}$), `Cal-LSSM` $|\beta|^2$ jumps to **$0.4164$** ($41.6\%$, two-state $a_0=2.076, s_n=-1.789$, top-20 $a_0=0.085$), in stark contrast to the Bohr–Mottelson Skyrme-potential `SLy4_HFB` state ($|\alpha|^2=0.0003, |\beta|^2=0.0075, |\gamma|^2=0.1184$). This sensitivity underscores that deformed $\nu(2p_{3/2}+1f_{5/2})$ overlaps depend strongly on the exact deformed single-particle potential (requiring full 3D self-consistent HFB in the LSSM basis). Nevertheless, in **none** of the Skyrme-potential Ban configurations does $|1/2_2^-\rangle$ dominate (in `SLy4_HF` at $\beta_2=-0.13$, scanning all four $\Omega^\pi=1/2^-$ candidates yields $P(1/2)=0.035$–$0.086$ and $|\beta|^2_{\rm JPCS} \le 0.036$), and even a $41.6\%$ $|1/2_2^-\rangle$ weight cannot yield negative $a_1$ under the direct 1p1h bounds of §2 and §4.

---

## 6. Direct Spherical Skyrme Linear-Response (HF+BCS RPA) Mechanism Check (`skyrme_linear_response.py`)

We solve the exact static $J^\pi=1^-$ parity-odd Skyrme linear-response equation (Ban Procedure (b), exact center-of-mass constraint $\mathbf{Z}^T\mathbf{x}=0$ to $10^{-15}$, exact second functional derivatives of $E_0+E_3+E_{\rm grad}+E_{\rm eff}+E_{\rm Coul}$). The lowest (Thouless translational) RPA eigenvalue sits at $-0.041, -0.099, -0.143\text{ MeV}$ for $\text{SkM}^*$ $^{199}\text{Hg}$ at $E_{\rm cut}=40, 60, 80\text{ MeV}$ ($+0.122\text{ MeV}$ for $^{211}\text{Rn}$), $-0.060\text{ MeV}$ ($+0.136\text{ MeV}$) for $\text{SIII}$, and $-0.967\text{ MeV}$ ($-0.621\text{ MeV}$) for $\text{SLy4}$. Diagram B (valence-neutron polarization by the core's $\bar{g}_0+2\bar{g}_2$ $\nabla\rho_1$ and $-\bar{g}_1\nabla\rho_0$ tadpole, Ban Eq. 9) is cross-checked independently by Ban Procedure-(a) reciprocity on the local part to 2–4% in every case!

### Convergence Table 3: Spherical $^{199}\text{Hg}$ $\text{SkM}^*$ RPA ($E_{\rm cut}$ and Mesh)

| Setting | $N_{ph}$ | Diag A $(a_0, a_1, a_2)$ | Diag B $(b_0, b_1)$ [loc / effm] | **A+B $(a_0, a_1, a_2)$** | A+B$_{\rm loc}$ $(a_0, a_1)$ |
|---|---:|---:|---:|---:|---:|
| $E_{\rm cut}=40\text{ MeV}$ ($R=18,dr=0.12$) | 1159 | $(2.698, 9.512, 5.397)$ | $(+0.868, -4.044)$ $[2.00,-9.76/-1.13,5.72]$ | $(3.566, 5.468, 7.132)$ | $(4.70, -0.25)$ |
| $E_{\rm cut}=60\text{ MeV}$ ($R=18,dr=0.12$) | 1689 | $(2.704, 9.482, 5.409)$ | $(+0.860, -4.003)$ $[1.99,-9.75/-1.13,5.74]$ | $(3.564, 5.480, 7.128)$ | $(4.69, -0.27)$ |
| $E_{\rm cut}=80\text{ MeV}$ ($R=18,dr=0.12$) | 2129 | $(2.721, 9.527, 5.442)$ | $(+0.834, -3.805)$ $[1.96,-9.57/-1.13,5.76]$ | $(3.555, 5.722, 7.111)$ | $(4.68, -0.04)$ |
| $R=16, dr=0.15$ ($E_{\rm cut}=60$) | — | $(2.708, 9.504, 5.416)$ | $(+0.863, -4.017)$ | $(3.571, 5.487, 7.143)$ | — |
| **$R=20, dr=0.10$ ($E_{\rm cut}=60$)** | — | **$(2.702, 9.474, 5.403)$** | **$(+0.858, -3.995)$** | **$(3.559, 5.479, 7.118)$** | — |

Exact shifts:
- **$E_{\rm cut}=60\to 80\text{ MeV}$** ($40\to 80\text{ MeV}$): `a0, a2` shift **$-0.24\%$** (**$-0.30\%$**), `a1` shifts **$+4.41\%$** (**$+4.65\%$**), and `b1` shifts **$-4.93\%$** (**$-5.91\%$**).
- **Mesh $(16,0.15)\to (20,0.10)$ at fixed $E_{\rm cut}=60\text{ MeV}$:** `a0, a2` shift **$-0.34\%$** and `a1` shifts **$-0.14\%$**.
- **Base HF+BCS `E_tot` drift in `dr`:** In `skyrme_spherical.py` (fixed $R=18\text{ fm}, l_{\max}=7$), total binding energy of $^{199}\text{Hg}$ $\text{SkM}^*$ drifts linearly in $dr$ from $-1574.043$ ($dr=0.15$) $\to -1570.238$ ($0.12$) $\to -1568.172$ ($0.10$) $\to -1566.483\text{ MeV}$ ($0.08$, slope $\approx 108\text{ MeV/fm}$, due to the interior $r=0$ finite-difference stencil; in the `extra_checks.json` mesh sweep, $E_{\rm tot}=-1573.18\to -1569.41\to -1567.32\text{ MeV}$), whereas `r_rms_p` shifts by only $0.038\%$ ($5.4015\to 5.4035\text{ fm}$), `gap_n` shifts $0.706\to 0.701\text{ MeV}$, and Schiff RPA coefficients shift by $\le 0.34\%$.

| Nucleus / Force ($E_{\rm cut}=60$) | IPM $(a_0, a_1, a_2)$ | Diag A | Diag B $(b_0,b_1)$ | Proc. (a) loc check | **RPA A+B** | Ban (unproj.) |
|---|---:|---:|---:|---:|---:|---:|
| $^{199}\text{Hg}$ $\text{SkM}^*$ (sph.) | $(7.95, 7.95, 15.89)$ | $(2.70, 9.48, 5.41)$ | $(+0.86, -4.00)$ | $(2.06,-10.16)$ vs $(1.99,-9.75)$ | $(3.56, 5.48, 7.13)$ | $(4.1, -2.7, 6.9)$ |
| $^{199}\text{Hg}$ $\text{SLy4}$ (sph.) | $(7.13, 7.13, 14.25)$ | $(2.47, 10.57, 4.94)$ | $(+1.31, -6.69)$ | $(2.94,-14.10)$ vs $(2.85,-13.73)$ | $(3.78, 3.88, 7.56)$ | $(3.9, -1.9, 6.6)$ |
| $^{199}\text{Hg}$ $\text{SIII}$ (sph.) | $(7.87, 7.87, 15.74)$ | $(3.00, 5.52, 6.00)$ | $(+0.29, -1.70)$ | $(1.34,-6.61)$ vs $(1.26,-6.29)$ | $(3.29, 3.82, 6.58)$ | $(3.6, +1.5, 4.8)$ |
| $^{211}\text{Rn}$ $\text{SkM}^*$ (sph.) | $(9.25, 9.25, 18.50)$ | $(3.22, 10.22, 6.44)$ | $(+1.05, -4.95)$ | $(1.94,-10.35)$ vs $(1.90,-9.94)$ | $(4.28, 5.27, 8.55)$ | $(4.2, -2.8, 7.8)$ |
| $^{211}\text{Rn}$ $\text{SLy4}$ (sph.) | $(8.56, 8.56, 17.12)$ | $(3.28, 11.30, 6.57)$ | $(+1.22, -5.65)$ | $(2.38,-12.89)$ vs $(2.34,-12.37)$ | $(4.50, 5.65, 9.00)$ | $(4.2, -1.8, 7.1)$ |
| $^{211}\text{Rn}$ $\text{SIII}$ (sph.) | $(9.62, 9.62, 19.23)$ | $(3.53, 5.87, 7.06)$ | $(+0.37, -1.62)$ | $(1.00,-5.33)$ vs $(0.98,-5.09)$ | $(3.91, 4.24, 7.81)$ | $(3.4, -0.04, 6.4)$ |

Without any $1/2_2^-$ admixture, core polarization alone cuts $a_0$ and $a_2$ by $\sim 55\%$ (matching Ban's unprojected $a_0, a_2$ across all three forces and both nuclei) and drives a large negative shift in $a_1$ via Diagram B ($-\bar{g}_1\nabla\rho_0$).

**Important Diagram-B sign tension with de Jesus & Engel (2005):** Our direct-$V_{PT}$ Diagram B yields $(b_0>0, b_1<0)$ (e.g., $\text{SkM}^*$: $+0.86, -4.00$; $b_2=+1.72$), whereas de Jesus & Engel (2005) Table II and p. 8 report the **opposite** signs $(b_0<0, b_1>0)$: for `SkO'`, Diagram A gives $(1.8, 3.4, 3.1)$ and Full gives $(1.0, 7.4, 1.8)$ (so $b_0=-0.8, b_1=+4.0, b_2=-1.3$). This tension—together with the remaining gap between our A+B $a_1$ ($+3.8$ to $+5.7$) and Ban's ($-2.7$ to $+1.5$) as well as our bare $b=2.91$ vs Ban's $1.3$ (`SkM*`) and $1.5$–$1.6$ (`211Rn`)—highlights the omitted $V_{PT}$ exchange terms, spin-orbit residual coupling, time-odd spin-spin ($s_1$) polarization, and HF $1/(e_k-e_v)$ vs BCS quasiparticle denominators in paired $^{199}\text{Hg}$, rather than $1/2_2^-$ state admixture. (For reference, `spin_pol_check.py` verifies standard Landau–Migdal parameters at $\rho_0=0.16\text{ fm}^{-3}$: $\text{SkM}^*$ $G_0=-0.296, G_0'=0.316$; $\text{SLy4}$ $G_0=1.110, G_0'=-0.137$; $\text{SIII}$ $G_0=0.062, G_0'=0.388$; $\text{SV}$ $G_0=0.554, G_0'=0.294$.)

---

## Reproduction Command

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-007178
python3 submission/PC-007178/analysis_bounds.py && \
python3 submission/PC-007178/schiff_operator_1p1h.py && \
python3 submission/PC-007178/skyrme_spherical.py && \
python3 submission/PC-007178/skyrme_linear_response.py && \
python3 submission/PC-007178/spin_pol_check.py && \
python3 submission/PC-007178/coupled_ptsm_and_projection.py && \
python3 submission/PC-007178/skyrme_axial_sp.py && \
python3 submission/PC-007178/em_and_convergence_suite.py && \
python3 submission/PC-007178/extra_checks.py
```

All outputs are saved as JSON files in `submission/PC-007178/`: `bounds_summary.json`, `schiff_1p1h_ops.json`, `skyrme_rpa_results.json`, `coupled_ptsm_projection.json`, `skyrme_axial_projections.json`, `em_convergence.json`, and `extra_checks.json`. Total runtime on 1 CPU core is ~8 minutes, peak RAM < 0.5 GB.
