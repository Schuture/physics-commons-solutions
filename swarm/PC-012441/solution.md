# PC-012441: The $f_0(500)$ ($\sigma$) Scattering Pole in the Three-Flavor Chiral Limit of QCD

## 1. Summary of Result and Scope

**Main finding (scoped strictly to unitarized ChPT and LO dilaton-ChPT):** Within standard one-loop $\mathrm{SU}(3)$ Chiral Perturbation Theory (ChPT) unitarized by the coupled-channel Inverse Amplitude Method (IAM), the $f_0(500)/\sigma$ scattering pole **retains a finite, nonzero scale** in the three-flavor chiral limit ($m_u = m_d = m_s \to 0$, $M_\pi = M_K = M_\eta \to 0$, $f_\pi \to F_0$), on **every one of the eight Riemann sheets** of the three-channel $(\pi\pi, K\bar{K}, \eta\eta)$ $(I,J)=(0,0)$ amplitude. This result is **not** a numerical artifact, **not** specific to one low-energy constant (LEC) fit, **not** specific to one quark-mass path, and **not** an artifact of omitting coupled channels or using the IAM:

1. **Exact closed-form chiral-limit amplitudes (SymPy, verified to $10^{-6}\text{--}10^{-5}$ against the finite-mass $3\times 3$ amplitude at $M_0 = 1\text{ MeV}$ and to $10^{-51}$ in 50-digit `mpmath`):** At $M_\pi = M_K = M_\eta = 0$, the mass-dependent LECs $L_4^r,\dots,L_8^r$ drop out, the three channels decouple into exact $\mathbf{1}$, $\mathbf{8_s}$, and $\mathbf{27}$ irreps, and the one-loop partial waves reduce to exact functions of $z = s/(4\pi F_0)^2$ and one dimensionless LEC combination $A_R(\mu = 4\pi F_0)$.
2. **Exact no-zero-pole theorem & universal stationary maximum:** For any finite $F_0 > 0$ and any finite real $(L_1^r, L_2^r, L_3)$, no pole of one-loop $\mathrm{SU}(3)$ ChPT-IAM can reach $s = 0$ on any of the 8 sheets. An explicit rigorous lower bound gives $|\sqrt{s_p}| \ge 279.5\text{ MeV}$ for the singlet $\mathbf{1}$ (Sheet V) with GNP02 LECs at $F_0 = 80\text{ MeV}$ (actual $|E_p| = 343.9\text{ MeV}$). Moreover, the Cauchy argument-principle winding number confirms **zero missed poles** on all 8 sheets across $[1,1200]\times[-700,-1]\text{ MeV}$ (and zero poles in $[0.1,200]\times[-200,-0.1]\text{ MeV}$ on Sheet V). Across all real $A_{\mathbf{1}}(4\pi F_0) \in [-100,100]$, $\mathrm{Re}\sqrt{s_{\mathbf{1}}}/F_0$ attains a unique global maximum
   $$\frac{\sqrt{s_{\mathbf{1}}}^*}{F_0} = 3.9020 - 1.8784i \quad\text{at}\quad A_{\mathbf{1}}^*(4\pi F_0) = 1.2195,$$
   which sits directly inside the physical QCD window $A_{\mathbf{1}}(4\pi\cdot 80\text{ MeV}) \in [-0.936,\, +2.770]$ spanned by ten published LEC determinations (1985–2020).
3. **Quantitative three-flavor chiral-limit pole (with full LEC, $F_0$, sheet, path, scheme, and NNLO cross-check):**
   - **Symmetrically contiguous Sheet V $(-,-,-)$ pure singlet $\mathbf{1}$ (the $\sigma$-descended shadow pole of Peláez, Rabán & Ruiz de Elvira, arXiv:2606.14634):**
     - Across all 10 published LEC sets at $F_0 = 80\text{ MeV}$:
       $$\sqrt{s_{\mathbf{1}}}^{(\mathrm{V})} = (306.6\text{--}312.1) - i(126.9\text{--}184.9)\text{ MeV},$$
       i.e. a total spread of only **$5.5\text{ MeV}$ ($<2\%$)** in the pole mass $m_\sigma = \mathrm{Re}\sqrt{s_{\mathbf{1}}}$!
     - Benchmark GNP02 fit ($F_0 = 80\text{ MeV}$): **$312.02 - 144.72i\text{ MeV}$** (50-digit `mpmath`: $312.018065229 - 144.723174826i\text{ MeV}$), with MC uncertainty $m_\sigma = 311.8^{+0.3}_{-0.9}\text{ MeV}$, $\Gamma_\sigma/2 = 145.5^{+10.3}_{-10.6}\text{ MeV}$ (and with the widest GNP02 ChPT errors at $N=10^4$: $m_\sigma = 305.8^{+5.8}_{-19.7}\text{ MeV}$, $\Gamma_\sigma/2 = 177.8^{+43.5}_{-47.7}\text{ MeV}$).
     - Exact $F_0$ scaling: $\mathrm{Re}\sqrt{s_{\mathbf{1}}}/F_0 \in [3.874, 3.902]$ for $F_0 \in [67.0, 92.4]\text{ MeV}$. Thus, folding in $F_0 \in [70, 86]\text{ MeV}$ (spanning $\bar{F}_\pi = 70(3)\text{ MeV}$ cited in arXiv:2508.18537, MRE20 $80\text{ MeV}$, and BE14 NLO $81(5)\text{ MeV}$ up to $86\text{ MeV}$) gives:
       - $F_0 = 70\text{ MeV}$: $\sqrt{s_{\mathbf{1}}}^{(\mathrm{V})} = 271.8 - 115.6i\text{ MeV}$ (GNP02);
       - $F_0 = 80\text{ MeV}$: $\sqrt{s_{\mathbf{1}}}^{(\mathrm{V})} = 312.0 - 144.7i\text{ MeV}$ (GNP02);
       - $F_0 = 86\text{ MeV}$: $\sqrt{s_{\mathbf{1}}}^{(\mathrm{V})} = 335.6 - 163.2i\text{ MeV}$ (GNP02);
       - Self-consistent NLO running $f_\pi(M_\pi,M_K)\to F_0$: $339.0 - 166.0i\text{ MeV}$ (GNP02, $F_0 = 86.87\text{ MeV}$) and $296.3 - 118.3i\text{ MeV}$ (BE14 NLO, $F_0 = 76.77\text{ MeV}$).
     - Combining all 10 LEC sets with $F_0 \in [70, 86]\text{ MeV}$ spans roughly $m_\sigma \in [268, 336]\text{ MeV}$ and $\Gamma_\sigma/2 \in [102, 208]\text{ MeV}$ (note the exact scaling table in Section 4; the half-width scales slightly faster than $F_0$ due to $\ln(4\pi F_0/\mu)$).
   - **Physically contiguous Sheet II $(-,+,+)$ pole (which retains 63.0% $\mathbf{1}$, 36.7% $\mathbf{8_s}$, 0.4% $\mathbf{27}$ mixing even at $M_0 = 0$ because continuing only the $\pi\pi$ cut breaks $\mathrm{SU}(3)_F$):** at $F_0 = 80\text{ MeV}$, **$415.0 - 218.0i\text{ MeV}$** (GNP02; range $(378.9\text{--}433.0) - i(203.2\text{--}278.9)\text{ MeV}$ across all 10 LEC sets).
   - **Degenerate scalar octet $\mathbf{8_s}$ (Sheet V) and vector octet $\mathbf{8_a}$ (Sheet III)** at $F_0 = 80\text{ MeV}$ (GNP02): $\sqrt{s_{\mathbf{8_s}}}^{(\mathrm{V})} = 421.51 - 324.90i\text{ MeV}$, $\sqrt{s_{\mathbf{8_a}}}^{(\mathrm{III})} = 678.37 - 130.43i\text{ MeV}$.
   - **Cross-scheme and two-loop checks:**
     - LO chiral unitary (Oller–Oset N/D) at $F_0 = 80\text{ MeV}$, $a(1\text{ GeV}) \in [-3.0, -0.5]$: $\mathbf{1}(\mathrm{V}) = (307.3\text{--}325.5) - i(98.6\text{--}184.4)\text{ MeV}$ (at $a=-1.0$, where the physical $\sigma$ is $468.9-216.0i\text{ MeV}$, the chiral limit is $325.5 - 164.0i\text{ MeV}$, matching NLO IAM without LHC: $325.5 - 167.3i\text{ MeV}$).
     - Exact two-loop $O(p^6)$ vs one-loop $O(p^4)$ IAM in the $\mathrm{SU}(2)$ chiral limit ($M_\pi \to 0$, $F = 86.2\text{ MeV}$, from BCEGS97 `hep-ph/9707291`): shifts the pole by $+37.4 + 0.9i\text{ MeV}$ ($7.8\%$, Set I), $+1.2 - 8.4i\text{ MeV}$ ($1.8\%$, Set II), and $+3.8 + 1.6i\text{ MeV}$ ($0.9\%$, CGL2001 $\bar{\ell}_i$)—in all three sets keeping the pole firmly massive ($\sim 356\text{--}427 - i(277\text{--}308)\text{ MeV}$).
4. **Sharp contrast with LO dilaton-ChPT ($\chi\mathrm{PT}_\sigma$, $\gamma_* = 1$):** Implementing the exact tree-level $\mathrm{SU}(3)$ LO d$\chi$PT amplitude (Zwicky, arXiv:2312.13761, Eq. 2.22), we show that a genuine massless dilaton behaves qualitatively differently in four testable ways:
   - In the chiral limit $M_0 = m_D = 0$, the exact tree-level $\mathrm{SU}(3)$ irrep slopes shift to $\alpha_{\mathbf{1}}^{\mathrm{d}\chi\mathrm{PT}} = \frac{3}{2} - \frac{7}{2}(F_0/F_D)^2$, $\alpha_{\mathbf{8_s}}^{\mathrm{d}\chi\mathrm{PT}} = \frac{3}{4} + \frac{1}{2}(F_0/F_D)^2$, $\alpha_{\mathbf{27}}^{\mathrm{d}\chi\mathrm{PT}} = -\frac{1}{2}(1 - F_0^2/F_D^2)$, and $\alpha_{\mathbf{8_a}}^{\mathrm{d}\chi\mathrm{PT}} = \frac{1}{4} - \frac{1}{6}(F_0/F_D)^2$ (so at $F_D = F_0$, $\mathbf{1}$ turns repulsive, $-2$, and $\mathbf{27}$ vanishes).
   - Along the $\mathrm{SU}(3)_F$ symmetric line $M_0 \to 0$ with $m_D = m_D^{\mathrm{GMOR}} = \sqrt{6}(F_0/F_D) M_0$, the dilaton is either a **strictly stable bound state** below $2M_0$ (for $F_D/F_0 > \sqrt{3/2} \approx 1.225$) or a **rapidly narrowing resonance** with $\Gamma_D/(2m_D) = \frac{m_D^2}{8\pi F_D^2}\sqrt{1 - \frac{2}{3}(F_D/F_0)^2} \propto M_0^2 \to 0$ (verified via unitarized K-matrix: $278.8 - 36.5i\text{ MeV}$ at $M_0 = 140\text{ MeV}$ down to $12.25 - 0.007i\text{ MeV}$ at $M_0 = 5\text{ MeV}$ for $F_D = F_0 = 80\text{ MeV}$). By contrast, UChPT puts the singlet at $323.9 - 90.3i\text{ MeV}$ at $M_0 = 140\text{ MeV}$ and **broadens** as $M_0 \to 0$ to $312.0 - 144.7i\text{ MeV}$.
   - Identifying the physical $450\text{ MeV}$ $\sigma$ directly with a tree-level $\gamma_*=1$ dilaton at $F_D = F_0 = 92.4\text{ MeV}$ yields $a_{00} = 0.329$, $b_{00} = 0.629$ (vs CGL2001 Roy equations $a_{00} = 0.220(5)$, $b_{00} = 0.276(6)$), and a tree-level matching contribution $\Delta L_1^{\mathrm{dil}} = F_0^4/(8 F_D^2 m_D^2) = +5.27\times 10^{-3}$ (5–10× larger than $L_1^r(M_\rho) \approx 0.5\text{--}1.0\times 10^{-3}$; at $F_0 = 80\text{ MeV}$, $\Delta L_1^{\mathrm{dil}} = +3.95\times 10^{-3}$).
   - Pulling the singlet pole down to $m_\sigma \le 115.4\text{ MeV}$ inside one-loop $\mathrm{SU}(3)$ ChPT-IAM requires $A_{\mathbf{1}}(4\pi F_0) \ge 100$ (e.g. $L_3 \approx +42.45\times 10^{-3}$ with GNP02 $L_1^r, L_2^r$, or $+44.50\times 10^{-3}$ at $\mu = 0.770\text{ GeV}$ with $L_1^r = L_2^r = 0$, roughly 14–16× larger and opposite in sign to QCD's $L_3 \approx -3.0\times 10^{-3}$).

**Why verdict is `partial` (strict scope):** Standard $\mathrm{SU}(3)$ ChPT assumes the $\mathrm{SU}(3)_L\times\mathrm{SU}(3)_R/\mathrm{SU}(3)_V$ coset without an explicit light dilaton field. Our results definitively resolve the quantitative three-flavor chiral-limit pole within one-loop unitarized $\mathrm{SU}(3)$ ChPT (and cross-check it with LO N/D, two-loop $\mathrm{SU}(2)$ IAM, and LO d$\chi$PT), extending Peláez, Rabán & Ruiz de Elvira (arXiv:2606.14634) from qualitative plots to exact closed-form equations, all-8-sheet completeness, rigorous lower bounds, multi-path verification, full LEC/$F_0$ uncertainty quantification, and quantitative d$\chi$PT discriminants. Because full nonperturbative QCD could in principle realize a light dilaton outside standard ChPT (e.g., if a genuine IRFP with large NLO d$\chi$PT corrections operates), the full QCD question remains open pending lattice QCD simulations with $m_u = m_d = m_s$ approaching the chiral limit ($M_0 \lesssim 140\text{ MeV}$), crossing-symmetric $\mathrm{SU}(3)$ dispersive/Roy equations, or nonperturbative S-matrix bootstrap calculations.

---

## 2. Exact One-Loop $\mathrm{SU}(3)$ ChPT Formalism and Validation

We implement all eight independent one-loop $\mathrm{SU}(3)$ ChPT meson-meson scattering amplitudes from Gómez Nicola & Peláez, *Phys. Rev. D* **65**, 054009 (2002) [arXiv:hep-ph/0109056, Appendix B] in [`su3_chpt_iam.py`](file://su3_chpt_iam.py), using the Gell-Mann–Okubo relation $M_\eta^2 = (4M_K^2 - M_\pi^2)/3$, the unitary partial-wave normalization $S_{J,a\to b}^{(I)} = \delta_{ab} + 2i\sqrt{\sigma_a \sigma_b}\, t_{J,a\to b}^{(I)}$ with $\sigma_{PQ}(s) = \sqrt{(s-(M_P+M_Q)^2)(s-(M_P-M_Q)^2)}/s$ (with $\sigma(s^*) = -\sigma(s)^*$ for $\mathrm{Im}\,s < 0$), and the coupled-channel IAM continued to any of the $2^3 = 8$ Riemann sheets labeled by $\boldsymbol{\epsilon} = (\epsilon_\pi, \epsilon_K, \epsilon_\eta) \in \{0,1\}^3$:
$$T_{\mathrm{IAM}}^{(\boldsymbol{\epsilon})}(s) = T_2(s)\Big[T_2(s) - T_4^{\mathrm{I}}(s) + 2i\,T_2(s)\,\mathrm{diag}(\epsilon_k \sigma_k(s))\,T_2(s)\Big]^{-1} T_2(s).$$
Note that $\epsilon_k = 0$ keeps the first sheet across cut $k$ and $\epsilon_k = 1$ crosses cut $k$ continuously from $\mathrm{Im}\,s > 0$ into $\mathrm{Im}\,s < 0$. The physically contiguous sheet is Sheet II = $(1,0,0)$ and the symmetrically contiguous sheet is Sheet V = $(1,1,1)$. (Also note a minor source typo in Eq. (B3) of `hep-ph/0109056`, lowercase $M_k^2 \to M_K^2$, and the isospin factor $\sqrt{3}$ relating $T^0_{\pi\pi\to\eta\eta} = \sqrt{3}\,T_{\pi^0\pi^0\to\eta\eta}$.)

**Verification battery (all passed in `su3_chpt_iam.py`):**
- Exact $\mu$-independence ($0.770 \to 1.350\text{ GeV}$) using Gasser–Leutwyler $\Gamma_i = (\frac{3}{32}, \frac{3}{16}, 0, \frac{1}{8}, \frac{3}{8}, \frac{11}{144}, 0, \frac{5}{48})$: relative error $\le 6.5 \times 10^{-16}$ for all 8 amplitudes.
- Closed-form $\bar{J}_{PQ}(s)$ vs. 25-digit `mpmath` adaptive Feynman-parameter integral (including near-cut points $s = 1.5 \pm 10^{-6}i\text{ GeV}^2$): relative error $< 10^{-9}$.
- Exact coupled-channel perturbative unitarity $\mathrm{Im}\,T_4^{IJ} = T_2^{IJ}\Sigma T_2^{IJ}$ at $\sqrt{s} = 1.35\text{ GeV}$: max relative error $2.9\times 10^{-11}$ for $(0,0)$ $3\times 3$, $5.4\times 10^{-11}$ for $(1,0)$ $2\times 2$, $3.6\times 10^{-11}$ for $(1/2,0)$ $2\times 2$, and $4.2\times 10^{-10}$ for $(1,1)$ $2\times 2$.
- Exact $\mathrm{SU}(3)_F$ degeneracy at $M_\pi = M_K(1-10^{-4}) = 0.14\text{ GeV}$: in the orthonormal basis $|1\rangle = \frac{1}{\sqrt{8}}(\sqrt{3}, 2, 1)^T$, $|8_s\rangle = \frac{1}{\sqrt{5}}(\sqrt{3}, -1, -1)^T$, $|27\rangle = |1\rangle\times|8_s\rangle$, off-diagonal mixing vanishes to $2.2\times 10^{-6}$ ($T_2$) and $1.9\times 10^{-5}$ ($T_4$), and the $\mathbf{8_s}$ eigenvalues match across $I=0, 1/2, 1$ to $O(10^{-5})$.
- Exact Riemann-sheet continuity above all cuts ($\sqrt{s} = 1.15\text{ GeV}$): $\mathrm{I}\leftrightarrow\mathrm{V}$ ($4.6\times 10^{-9}$), $\mathrm{II}\leftrightarrow\mathrm{VI}$ ($5.1\times 10^{-9}$), $\mathrm{III}\leftrightarrow\mathrm{VII}$ ($2.5\times 10^{-9}$).
- Physical-point benchmark (`GNP02_fit`, $f_\pi = 92.4\text{ MeV}$): $a_{00}^{\mathrm{IAM}} = 0.2282$ (GNP02 Table III: $0.231^{+0.003}_{-0.006}$), $a_{00}^{\mathrm{ChPT}} = 0.2072$ (GNP02: $0.20$), $\sigma(\mathrm{II}) = 443.45 - 218.96i\text{ MeV}$ (GNP02 text: $\simeq 440 - 225i\text{ MeV}$), $f_0(980)(\mathrm{II}) = 990.52 - 2.60i\text{ MeV}$, $\sigma(\mathrm{V}) = 383.11 - 121.33i\text{ MeV}$, and $f_0(980)(\mathrm{V}) = 469.6 - 309.4i\text{ MeV}$. (Note: below $4(M_\eta^2 - M_\pi^2) = (1.059\text{ GeV})^2$, the coupled-channel IAM has the well-known spurious $t,u$-channel cut in $K\bar{K}\to K\bar{K}$ and $\eta\eta\to\eta\eta$; all of these spurious cuts collapse to $s = 0$ in the exact $\mathrm{SU}(3)_F$ limit.)

---

## 3. Exact Closed-Form Chiral-Limit Amplitudes and No-Zero-Pole Theorem

In [`chiral_limit_exact.py`](file://chiral_limit_exact.py), we take the exact symbolic limit $M_i = c_i \epsilon \to 0$ (with arbitrary GMO ratio $r = c_K/c_\pi$) in SymPy. All infrared chiral logarithms $\ln(\epsilon^2/\mu^2)$, $\ln(r^2)$, and $\ln(c_\eta^2)$ cancel identically across all eight amplitudes, all $L_4^r,\dots,L_8^r$ terms vanish, and the $(I,J)=(0,0)$ partial-wave matrices diagonalize identically into $\mathbf{1}$, $\mathbf{8_s}$, and $\mathbf{27}$ (all six off-diagonal elements vanish identically).

Every irreducible representation $R \in \{\mathbf{1}, \mathbf{8_s}, \mathbf{27}, \mathbf{8_a}\}$ takes the exact closed form:
$$t_{2,R}(s) = \frac{\alpha_R\, s}{16\pi F_0^2}, \qquad t_{4,R}^{\mathrm{I}}(s) = \frac{s^2}{\pi(16\pi F_0^2)^2}\left[A_R(\mu) - \alpha_R^2 \ln\!\left(\frac{-s}{\mu^2}\right) - b_R^{(L)} \ln\!\left(\frac{s}{\mu^2}\right)\right],$$
where
$$A_R(\mu) = d_R + 16\pi^2\big(c_{R,1} L_1^r(\mu) + c_{R,2} L_2^r(\mu) + c_{R,3} L_3\big).$$

| Irrep $R$ | $\alpha_R$ | $\alpha_R^2$ | $b_R^{(L)}$ | $c_{R,1}$ | $c_{R,2}$ | $c_{R,3}$ | $d_R$ | Check $\frac{1}{2}(c_1\Gamma_1 + c_2\Gamma_2) = \alpha_R^2 + b_R^{(L)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $\mathbf{1}$ ($0^{++}$ singlet) | $3/2$ | $9/4$ | $7/8$ | $104/3$ | $16$ | $124/9$ | $51/16$ | $25/8 = 9/4 + 7/8$ |
| $\mathbf{8_s}$ ($0^{++}$ octet) | $3/4$ | $9/16$ | $1/16$ | $8/3$ | $16/3$ | $32/9$ | $17/32$ | $5/8 = 9/16 + 1/16$ |
| $\mathbf{27}$ ($0^{++}$ 27-plet) | $-1/2$ | $1/4$ | $3/8$ | $8/3$ | $16/3$ | $4/3$ | $119/144$ | $5/8 = 1/4 + 3/8$ |
| $\mathbf{8_a}$ ($1^{--}$ octet) | $1/4$ | $1/16$ | $-1/16$ | $-4/3$ | $2/3$ | $-1$ | $1/24$ | $0 = 1/16 - 1/16$ |

**Direct cross-check vs. finite-mass $3\times 3$ code at $M_0 = 1\text{ MeV}$, $F_0 = 80\text{ MeV}$, $s = 0.25 + 0.12i\text{ GeV}^2$:** relative errors are $8.0\times 10^{-7}$ ($T_2$) and $2.4\times 10^{-5}$ ($T_4$) for $\mathbf{1}$; $3.2\times 10^{-6}$ / $6.2\times 10^{-5}$ for $\mathbf{8_s}$; and $7.2\times 10^{-6}$ / $4.5\times 10^{-5}$ for $\mathbf{27}$.

**Exact universal equation on Sheet V (and Sheet III for $\mathbf{8_a}$):** Setting $\mu = 4\pi F_0$ and $z = s/(4\pi F_0)^2 = w^2$ ($\mathrm{Im}\,w < 0$, $\mathrm{Re}\,w > 0$), the pole condition $1 - t_{4,R}^{\mathrm{I}}/t_{2,R} - 2i\,t_{2,R} = 0$ simplifies to a strictly dimensionless equation in $A_R(4\pi F_0)$ alone:
$$1 - \frac{z}{\alpha_R}\Big[A_R(4\pi F_0) - \alpha_R^2\ln(-z) - b_R^{(L)}\ln z\Big] - 2i\pi\alpha_R\, z = 0.$$
Because $z\ln|z| \to 0$ as $z \to 0$, for any finite $F_0 > 0$ and any finite real $(L_1^r, L_2^r, L_3)$:
1. **No pole at or arbitrarily near $s = 0$ on any of the 8 sheets.** Writing $M_{\mathrm{red}}^{(\boldsymbol{\epsilon})}(s) = I - T_2^{-1} T_4^{\mathrm{I}} + 2i\,\mathrm{diag}(\epsilon_k \sigma_k) T_2$ (with $T_2 \propto s$, $\det T_2 \neq 0$ for $s \neq 0$), $M_{\mathrm{red}}^{(\boldsymbol{\epsilon})}(s) = I + \mathcal{O}(s\ln|s|) \to I$ as $s \to 0$ on all 8 sheets, so $\det M_{\mathrm{red}}^{(\boldsymbol{\epsilon})}(s) \to 1 \neq 0$, and $T_{\mathrm{IAM}}^{(\boldsymbol{\epsilon})}(s) = T_2(s)[1 + \mathcal{O}(s\ln|s|)] \to 0$.
2. **Explicit lower bound on $|\sqrt{s_p}|$** (on the lower half-plane $\mathrm{Im}\,s < 0$, where $\arg(-s) = \pi + \arg s \in (0,\pi)$): solving $\frac{\mu^2}{16\pi^2 F_0^2 |\alpha_R|} u\sqrt{(|A_R(\mu)| + (|\alpha_R^2| + |b_R^{(L)}|)|\ln u|)^2 + \Phi_{\max}^2} = 1$ for its smallest positive root $u_{\min}$ (with $\Phi_{\max} = \pi\max(|(1-2\epsilon)\alpha_R^2|, |-(2\epsilon\alpha_R^2 + b_R^{(L)})|)$) gives $|\sqrt{s_p}| \ge \mu\sqrt{u_{\min}}$. For `GNP02_fit`, $F_0 = 80\text{ MeV}$:
   - $\mathbf{1}$ (Sheet V): $|\sqrt{s_p}| \ge 279.5\text{ MeV}$ (actual $|312.02 - 144.72i| = 343.9\text{ MeV}$);
   - $\mathbf{8_s}$ (Sheet V): $|\sqrt{s_p}| \ge 444.3\text{ MeV}$ (actual $|421.51 - 324.90i| = 532.2\text{ MeV}$);
   - $\mathbf{8_a}$ (Sheet III): $|\sqrt{s_p}| \ge 670.7\text{ MeV}$ (actual $|678.37 - 130.43i| = 690.8\text{ MeV}$);
   - $\mathbf{1},\mathbf{8_s},\mathbf{27},\mathbf{8_a}$ (Sheet I, $\epsilon=0$): no poles exist (lower bounds $381.9, 645.1, 453.6, 670.7\text{ MeV}$).
3. **Near-cancellation in $\mathbf{1}$ vs. vector dominance in $\mathbf{8_a}$:** In $\mathbf{1}$, pure vector-meson resonance saturation ($L_1 = L_2/2$, $L_3 = -3L_2$) yields $c_1 L_1 + c_2 L_2 + c_3 L_3 = -8L_2 < 0$, and for `GNP02_fit` at $\mu = 0.770\text{ GeV}$ the LEC term is only $+0.053$, 60× smaller than $d_{\mathbf{1}} = 51/16 = 3.1875$! Thus $\mathbf{1}$ is **loop-dominated**, whereas in $\mathbf{8_a}$ the LEC combination $-\frac{2}{3}(2L_1 - L_2) - L_3 = +2.85\times 10^{-3}$ gives $+0.450$, 11× larger than $d_{\mathbf{8_a}} = 1/24 = 0.0417$.
4. **Unique global maximum of $\mathrm{Re}\sqrt{s_{\mathbf{1}}}/F_0$:** Scanning $A_{\mathbf{1}}(4\pi F_0) \in [-100, +100]$ (Fig. 2) shows a unique global maximum at $A_{\mathbf{1}}^* = 1.21947$:
   $$\frac{\sqrt{s_{\mathbf{1}}}^*}{F_0} = 3.90198 - 1.87842i.$$
   In the elementary-scalar limit $A_{\mathbf{1}} \to +\infty$ (e.g. $L_3 \gg 0$ from integrating out a light scalar $c_d^2/(2M_S^2)$), $s_p \simeq 16\pi^2 \alpha_{\mathbf{1}} F_0^2 / A_{\mathbf{1}}$ becomes narrow (at $F_0 = 80\text{ MeV}$: $A_{\mathbf{1}}(4\pi F_0) = 100 \implies \sqrt{s}/F_0 = 1.442 - 0.046i$, i.e. $115.38 - 3.69i\text{ MeV}$, requiring $L_3 = +42.45\times 10^{-3}$ with GNP02 $L_1^r, L_2^r$; $A_{\mathbf{1}}(4\pi F_0) = 500 \implies 54.08 - 0.37i\text{ MeV}$, requiring $L_3 = +226.30\times 10^{-3}$; at $\mu = 0.770\text{ GeV}$ with $L_1^r = L_2^r = 0$, $A_{\mathbf{1}} = 100\,[500]$ gives $116.26 - 3.78i\,[54.17 - 0.37i]\text{ MeV}$ and $L_3 = +44.50\,[+228.35]\times 10^{-3}$). At large negative $A_{\mathbf{1}} = -100$, the pole moves to $0.151 - 1.627i$ (in units of $F_0$), still far from zero.
5. **Modified IAM (mIAM) limit:** Because the Adler zero satisfies $s_A \to 0$ as $M_0 \to 0$ (as $t_{2,R}(s) = \alpha_R s/(16\pi F_0^2)$ vanishes at $s = 0$), the mIAM subtraction terms vanish identically in the three-flavor chiral limit, so mIAM reduces identically to standard IAM.

---

## 4. Complete 8-Sheet Spectrum, LEC/$F_0$ Uncertainties, and Multi-Path Trajectories

### 4.1 All 8 Riemann sheets at $M_0 = 0$ (`GNP02_fit`, $F_0 = 80\text{ MeV}$) + Cauchy winding proof

We evaluated the Cauchy argument-principle winding number $\frac{1}{2\pi i}\oint \frac{(\det M_{\mathrm{red}})'}{\det M_{\mathrm{red}}} dE$ over $[1,1200]\times[-700,-1]\text{ MeV}$ (300 pts/side, max $|\Delta\phi| \le 0.032\text{ rad}$), proving the exact pole counts below (plus winding $0.0000$ on $[0.1,200]\times[-200,-0.1]\text{ MeV}$ on Sheet V; `@ver-eft` independently enlarged the box to $[0.5,2500]\times[-1500,-0.5]\text{ MeV}$ and confirmed Sheet V remains $W=2$, with extra poles on Sheets I–IV lying in the UV $>1.2\text{ GeV}$):

| Sheet $(\epsilon_\pi,\epsilon_K,\epsilon_\eta)$ | Winding | Exact pole(s) $\sqrt{s_p}$ (MeV) | Residue fractions $(|g_{\mathbf{1}}|^2, |g_{\mathbf{8_s}}|^2, |g_{\mathbf{27}}|^2)$ |
|---|---:|---|---|
| I $(0,0,0)$ physical | $+0.0000$ | none | — |
| II $(1,0,0)$ phys-contiguous | $+1.0000$ | $415.00 - 217.99i$ | $63.0\%,\ 36.7\%,\ 0.4\%$ ($|g_{\mathbf{1}}|^2=6.404$) |
| III $(1,1,0)$ | $+2.0000$ | $343.12 - 143.67i$;\; $596.32 - 318.57i$ | $96.6\%,2.9\%,0.5\%$;\; $16.8\%,76.9\%,6.3\%$ |
| IV $(0,1,0)$ | $+1.0000$ | $473.63 - 91.20i$ | $85.6\%,\ 11.8\%,\ 2.6\%$ |
| **V $(1,1,1)$ sym-contiguous** | **$+2.0000$** | **$312.02 - 144.72i$;\; $421.51 - 324.90i$** | **$100.0\%,0\%,0\%$ ($3.802$);\; $0\%,100.0\%,0\%$ ($9.719$)** |
| VI $(0,1,1)$ | $+1.0000$ | $367.89 - 174.53i$ | $83.8\%,\ 16.2\%,\ 0.0\%$ |
| VII $(0,0,1)$ | $+0.0000$ | none | — |
| VIII $(1,0,1)$ | $+1.0000$ | $428.85 - 232.57i$ | $56.0\%,\ 43.4\%,\ 0.6\%$ |

Independent 50-digit `mpmath` roots (`GNP02_fit`, $F_0 = 80\text{ MeV}$, scale-invariance residual $|f(\mu=1.5\text{ GeV})| \le 2.8\times 10^{-51}$):
- $\mathbf{1}$ (Sheet V): $312.018065229 - 144.723174826i\text{ MeV}$;
- $\mathbf{8_s}$ (Sheet V): $421.511819465 - 324.901835581i\text{ MeV}$;
- $\mathbf{8_a}$ (Sheet III): $678.366992796 - 130.432625823i\text{ MeV}$.

Note the physical insight: crossing only the $\pi\pi$ cut (Sheet II) breaks $\mathrm{SU}(3)_F$ in the analytic continuation, leaving a large $36.7\%$ octet admixture in the Sheet-II pole even at $m_u = m_d = m_s = 0$! Only Sheet V $(-,-,-)$ preserves $\mathrm{SU}(3)_F$ and cleanly separates pure singlet $\mathbf{1}$ from pure octet $\mathbf{8_s}$. Note also that turning on the massless $K\bar{K}$ and $\eta\eta$ loops (Sheet II $\to$ Sheet V) shifts the $\sigma$ down by $103\text{ MeV}$ in mass and $73\text{ MeV}$ in half-width.

### 4.2 Ten published LEC sets + MRE20 Fit IV ($F_0 = 80\text{ MeV}$)

| LEC set (source opened) | $A_{\mathbf{1}}(4\pi F_0)$ | $\mathbf{1}$ (Sh. V, MeV) | $\mathbf{8_s}$ (Sh. V, MeV) | $\mathbf{8_a}$ (Sh. III, MeV) | Sheet II (MeV) |
|---|---:|---|---|---|---|
| GNP02 fit (`hep-ph/0109056`, Tab. II) | $+1.574$ | $312.0 - 144.7i$ | $421.5 - 324.9i$ | $678.4 - 130.4i$ | $415.0 - 218.0i$ |
| GNP02 ChPT (`hep-ph/0109056`, Tab. I) | $-0.493$ | $308.7 - 177.8i$ | $398.0 - 351.0i$ | $602.5 - 88.7i$ | $388.5 - 258.7i$ |
| IAM III (`1001.5237`, Tab. I) | $+1.317$ | $312.1 - 148.7i$ | $415.0 - 333.3i$ | $662.9 - 120.8i$ | $412.8 - 226.0i$ |
| NP10 Fit I (`1001.5237`, Tab. I) | $+1.579$ | $312.0 - 144.6i$ | $382.6 - 363.6i$ | $641.7 - 108.6i$ | $422.3 - 243.3i$ |
| NP10 Fit II (`1001.5237`, Tab. I) | $+1.411$ | $312.1 - 147.3i$ | $404.9 - 344.4i$ | $680.4 - 131.7i$ | $415.8 - 231.3i$ |
| BE14 $p^4$ (`1405.6488`, Tab. 1) | $+2.770$ | $309.7 - 126.9i$ | $418.2 - 329.3i$ | $624.9 - 99.7i$ | $433.0 - 203.2i$ |
| BE14 $p^6$ (`1405.6488`, Tab. 2) | $-0.211$ | $309.7 - 173.3i$ | $386.2 - 360.9i$ | $673.8 - 127.5i$ | $392.1 - 261.7i$ |
| BCT01 $p^6$ (`hep-ph/0109056`, Tab. I) | $+0.298$ | $311.2 - 165.1i$ | $394.6 - 354.0i$ | $711.7 - 153.4i$ | $400.0 - 251.4i$ |
| GL85 (`1405.6488`, Tab. 1) | $-0.936$ | $306.6 - 184.9i$ | $365.7 - 374.7i$ | $574.6 - 76.3i$ | $378.9 - 278.9i$ |
| BDM04 (`1001.5237`, Tab. I) | $+0.748$ | $311.9 - 157.8i$ | $372.9 - 370.3i$ | $593.6 - 84.6i$ | $407.7 - 258.6i$ |

**MRE20 Fit IV (`2005.13584`, Tab. IV: $2L_1^r - L_2^r = 0.36\times 10^{-3}$, $L_3 = -3.44\times 10^{-3}$):** scanning $L_2^r \in [0.70, 1.50]\times 10^{-3}$ leaves $\mathbf{8_a}(\mathrm{III}) = 649.6 - 113.1i\text{ MeV}$ strictly fixed and moves $\mathbf{1}(\mathrm{V})$ smoothly across the apex: $(304.6 - 190.5i)$ at $0.70$, $(312.1 - 147.6i)$ at $1.21$, and $(309.2 - 124.8i)$ at $1.50$.

**Monte Carlo LEC propagation ($F_0 = 80\text{ MeV}$, $N = 1000$ uncorrelated Gaussian draws; $N = 10000$ check for GNP02 ChPT):**
- `GNP02_fit` (1000/1000): $m_\sigma = 311.8^{+0.3}_{-0.9}\text{ MeV}$, $\Gamma_\sigma/2 = 145.5^{+10.3}_{-10.6}\text{ MeV}$ (min $|E| = 327.0\text{ MeV}$).
- `BE14_p4` (1000/1000): $m_\sigma = 309.7^{+2.0}_{-3.8}\text{ MeV}$, $\Gamma_\sigma/2 = 127.1^{+14.0}_{-13.6}\text{ MeV}$ (min $|E| = 305.2\text{ MeV}$).
- `BE14_p6` (1000/1000): $m_\sigma = 309.7^{+1.5}_{-2.4}\text{ MeV}$, $\Gamma_\sigma/2 = 173.6^{+9.2}_{-8.5}\text{ MeV}$ (min $|E| = 342.8\text{ MeV}$).
- `GNP02_ChPT` ($N=10000$, 9873/10000): $m_\sigma = 305.8^{+5.8}_{-19.7}\text{ MeV}$, $\Gamma_\sigma/2 = 177.8^{+43.5}_{-47.7}\text{ MeV}$. (Note: the rare 1.3% misses are extreme $3\sigma$ draws outside the initial search window, not poles approaching $0$.)

**Exact $F_0$ scaling (`GNP02_fit`, exact $\mathrm{SU}(3)$ chiral limit):**

| $F_0$ (MeV) | $\mathbf{1}$ (Sh. V, MeV) | $\sqrt{s_{\mathbf{1}}}/F_0$ | $\mathbf{8_s}$ (Sh. V, MeV) | $\mathbf{8_a}$ (Sh. III, MeV) | Sheet II (MeV) |
|---:|---|---|---|---|---|
| $67.0$ | $259.6 - 107.3i$ | $3.874 - 1.602i$ | — | — | $355.8 - 161.1i$ |
| $70.0$ | $271.8 - 115.6i$ | $3.883 - 1.651i$ | $377.2 - 271.7i$ | $593.6 - 114.1i$ | $369.9 - 173.9i$ |
| $80.0$ | $312.0 - 144.7i$ | $3.900 - 1.809i$ | $421.5 - 324.9i$ | $678.4 - 130.4i$ | $415.0 - 218.0i$ |
| $86.0$ | $335.6 - 163.2i$ | $3.902 - 1.898i$ | $447.0 - 357.1i$ | $729.2 - 140.2i$ | $440.8 - 245.2i$ |
| $92.4$ | $360.1 - 183.6i$ | $3.898 - 1.988i$ | $473.4 - 391.7i$ | $783.5 - 150.6i$ | $467.4 - 274.6i$ |

*(For the BE14 $p^4$ set with self-consistent NLO $f_\pi(M_\pi, M_K) = 92.4\text{ MeV}$, we obtain $F_0 = 76.77\text{ MeV}$ and $\mathbf{1}(\mathrm{V}) = 296.3 - 118.3i\text{ MeV}$, closely matching Fig. 6 bottom-right of arXiv:2606.14634, where the green square sits near $305 - 115i\text{ MeV}$.)*

### 4.3 Multi-path finite-mass trajectories (`trajectories_and_paths.py`)

We traced four distinct paths from $(M_\pi^{\mathrm{phys}}, M_K^{\mathrm{phys}}) = (139.57, 495.7)\text{ MeV}$ to $(0,0)$ using `GNP02_fit` (Fig. 1):
- **Path A** (as in arXiv:2606.14634: lower $M_K \to M_\pi^{\mathrm{phys}}$ at fixed $M_\pi$, then $M_0 \to 0$):
  - Fixed $f_\pi = 92.4\text{ MeV}$: $\sigma(\mathrm{II}): 443.5-219.0i \to 478.4-216.5i \to 467.4-274.6i$; $\sigma(\mathrm{V}): 383.1-121.3i \to 374.1-136.8i \to 360.1-183.6i$; $f_0(\mathrm{V}): 469.6-309.4i \to 487.7-324.1i \to 473.4-391.7i$ (= exact $\mathbf{8_s}$).
  - Self-consistent NLO running $f_\pi \to F_0 = 86.87\text{ MeV}$: $\sigma(\mathrm{II}) \to 444.5-249.2i$; $\sigma(\mathrm{V}) \to 339.0-166.0i$; $f_0(\mathrm{V}): 469.6-309.4i \to 450.7-361.8i$.
  - NLO running $f_\pi \to F_0 = 80.0\text{ MeV}$: $\sigma(\mathrm{II}): 417.2-188.5i \to 461.1-194.9i \to 415.0-218.0i$; $\sigma(\mathrm{V}): 356.4-95.2i \to 357.6-121.4i \to 312.0-144.7i$; $f_0(\mathrm{V}): 450.7-300.1i \to 421.5-324.9i$.
- **Path B** (simultaneous ray $M_i = \lambda M_i^{\mathrm{phys}}$): lands identically at $467.4-274.6i$ (II), $360.1-183.6i$ ($\sigma$, V), and $473.4-391.7i$ ($f_0$, V) for fixed $f_\pi = 92.4$, and $415.0-218.0i$ / $312.0-144.7i$ / $421.5-324.9i$ for running $f_\pi \to 80.0$.
- **Path C** ($\mathrm{SU}(2)$ chiral limit first, $M_\pi \to 0$ at $M_K = 495.7$, then $M_K \to 0$): $\sigma(\mathrm{II}): 443.5-219.0i \to 427.7-274.2i \to 467.4-274.6i$ (fixed $f_\pi$), and $417.2-188.5i \to 376.1-220.6i \to 415.0-218.0i$ (running $f_\pi \to 80.0$). (The Sheet-V branch hit the $M_\pi = 0$ removable coordinate singularity at step 19, $M_\pi = 7.3\text{ MeV}$, and was not continued past $M_\pi = 0$.)
- **Path D** (CLS $\mathrm{Tr}\,\mathcal{M} = C$ to $M_0 = 412.7\text{ MeV}$, then $M_0 \to 0$): $\sigma(\mathrm{V})$ reaches $360.1-183.6i$ (fixed $f_\pi = 92.4$). Along the pure-singlet $\mathrm{SU}(3)_F$ line at $F_0 = 80\text{ MeV}$, the complex resonance pair ($316.2-22.2i$ at $M_0 = 175\text{ MeV}$) collides on the real axis below threshold between $M_0 = 175$ and $177\text{ MeV}$ ($2M_0 \approx 352\text{ MeV}$), splitting into virtual-state poles ($299.8$ and $328.8\text{ MeV}$ at $M_0 = 177\text{ MeV}$), while a third virtual pole rises from $164.8\text{ MeV}$ ($M_0=170$) to $212.3\text{ MeV}$ ($M_0=182$).

**Leading chiral-mass approach as $M_0 \to 0$** (`GNP02_fit`, $F_0 = 80\text{ MeV}$, Sheet V pure $\mathbf{1}$): $|E(M_0) - E(0)|$ follows the expected $M_0^2 \ln(\mu^2/M_0^2)$ scaling cleanly: $|E-E(0)|/(M_0^2\ln(\mu/M_0)) = 0.00104, 0.00101, 0.00099, 0.00099\text{ MeV}^{-1}$ at $M_0 = 20, 10, 5, 2\text{ MeV}$.

---

## 5. Scheme Dependence and Two-Loop $O(p^6)$ Cross-Check

### 5.1 Unitarization schemes in the exact $\mathrm{SU}(3)$ chiral limit ($F_0 = 80\text{ MeV}$)

| Scheme | $\mathbf{1}$ (Sheet V, MeV) | $\mathbf{8_s}$ (Sheet V, MeV) |
|---|---|---|
| NLO $\mathrm{SU}(3)$ IAM (10 LEC sets) | $(306.6\text{--}312.1) - i(126.9\text{--}184.9)$ | $(365.7\text{--}421.5) - i(324.9\text{--}374.7)$ |
| NLO $\mathrm{SU}(3)$ IAM without LHC ($b_R^{(L)}=0$, GNP02, $\mu=0.770\text{ GeV}$) | $325.5 - 167.3i$ | $425.6 - 333.9i$ |
| NLO $\mathrm{SU}(3)$ IAM without LHC ($b_R^{(L)}=0$, GNP02, $\mu=4\pi F_0$) | $324.9 - 175.8i$ | $423.5 - 336.7i$ |
| LO Chiral Unitary / N/D, $a(1\text{ GeV}) = -0.5$ | $323.6 - 184.4i$ | $445.3 - 300.8i$ |
| LO Chiral Unitary / N/D, $a(1\text{ GeV}) = -1.0$ *(phys. $\sigma$: $468.9-216.0i$)* | $325.5 - 164.0i$ | $455.3 - 272.1i$ |
| LO Chiral Unitary / N/D, $a(1\text{ GeV}) = -1.5$ *(phys. $\sigma$: $469.0-181.8i$)* | $324.1 - 144.7i$ | $459.9 - 243.0i$ |
| LO Chiral Unitary / N/D, $a(1\text{ GeV}) = -2.0$ *(phys. $\sigma$: $462.8-150.4i$)* | $320.1 - 127.1i$ | $459.6 - 214.9i$ |
| LO Chiral Unitary / N/D, $a(1\text{ GeV}) = -3.0$ | $307.3 - 98.6i$ | $447.8 - 166.1i$ |
| LO K-matrix (zero free parameters, $s_p = -i\,16\pi F_0^2/\alpha_R$) | $327.5 - 327.5i$ | $463.1 - 463.1i$ |

*(Notes: dropping the left-hand cut $b_R^{(L)}\ln(s/\mu^2)$ breaks exact $\mu$-invariance, so both $\mu = 0.770\text{ GeV}$ and $\mu = 4\pi F_0 = 1.0053\text{ GeV}$ are reported. The LO N/D chiral-limit loop function is $g_{\mathrm{CL}}(s) = [a(\mu) + \ln(-s/\mu^2)]/(16\pi^2)$ with no $-1$ constant, matching the finite-mass dimensional-regularization loop $g(s) = [a(\mu) + \ln(m^2/\mu^2) + \sigma\ln((\sigma+1)/(\sigma-1))]/(16\pi^2)$. Driving $m_\sigma \to 0$ in LO N/D requires $a(1\text{ GeV}) \to -\infty$ since $s_p \sim 16\pi^2 F_0^2 / (\alpha_{\mathbf{1}}|a|)$; achieving $m_\sigma < 50\text{ MeV}$ would need $|a| > 100$.)*

### 5.2 Exact two-loop $O(p^6)$ vs. one-loop $O(p^4)$ IAM in the $\mathrm{SU}(2)$ chiral limit

Using the exact two-loop $O(p^6)$ $\pi\pi$ amplitude of Bijnens, Colangelo, Ecker, Gasser & Sainio, *Nucl. Phys. B* **508**, 263 (1997) [arXiv:hep-ph/9707291, Eqs. (amptot)–(amptot1) and App. C] in [`nnlo_su2_check.py`](file://nnlo_su2_check.py):
- **Validation:** Exact reproduction of BCEGS97 Table I ($10^2 b_1 = -9.11$, $10^2 b_2 = 8.84$, $10^3 b_3 = -4.27$, $10^3 b_4 = 7.05$, $10^4 b_5 = 2.32$, $10^4 b_6 = 1.49$); two-loop perturbative unitarity at $E = 500\text{ MeV}$: $\mathrm{Im}\,t_4$ error $4.5\times 10^{-9}$, $\mathrm{Im}\,t_6$ error $7.6\times 10^{-9}$; smooth $M_\pi \to 0$ convergence ($M_\pi = 20, 10, 5, 2\text{ MeV}$ gives $426.53-274.82i$, $426.88-276.42i$, $427.00-276.85i$, $427.05-276.99i\text{ MeV}$ for Set I at $F = 86.2\text{ MeV}$).
- **Results ($M_\pi = 2\text{ MeV}$, $F = 86.2\text{ MeV}$; note $F = 80.0\text{ MeV}$ also computed in JSON):**

| $\mathrm{SU}(2)$ LEC set | Phys. $O(p^4)$ (MeV) | Phys. $O(p^6)$ (MeV) | CL $O(p^4)$ (MeV) | CL $O(p^6)$ (MeV) | Shift $\Delta E$ (rel.) |
|---|---|---|---|---|---|
| BCEGS Set I ($\bar{\ell}_1=-1.7,\bar{\ell}_2=6.1$) | $425.8-246.6i$ | $454.4-233.0i$ | $389.6-276.1i$ | $427.1-277.0i$ | $+37.4+0.9i$ ($7.8\%$) |
| BCEGS Set II ($\bar{\ell}_1=-1.5,\bar{\ell}_2=4.5$) | $390.2-282.9i$ | $394.1-266.4i$ | $354.7-316.1i$ | $355.9-307.6i$ | $+1.2-8.4i$ ($1.8\%$) |
| CGL2001 $\bar{\ell}_i$ ($\bar{\ell}_1=-0.4,\bar{\ell}_2=4.3$) | $408.7-269.2i$ | $412.8-261.9i$ | $372.1-299.5i$ | $375.9-301.1i$ | $+3.8+1.6i$ ($0.9\%$) |

In all three sets, going from $O(p^4)$ to $O(p^6)$ shifts the $\mathrm{SU}(2)$ chiral-limit $\sigma$ pole by only $0.9\text{--}7.8\%$ (and upward in mass, away from zero), providing a concrete quantitative benchmark that the chiral-truncation error in the scalar channel at $O(p^4)$ is modest—though a full two-loop $\mathrm{SU}(3)$ calculation remains undone.

---

## 6. Quantitative Comparison with LO Dilaton-ChPT ($\chi\mathrm{PT}_\sigma$)

From the LO d$\chi$PT Lagrangian in Zwicky (arXiv:2312.13761, Eq. 2.22; $\gamma_* = 1$, $\Delta_{\bar{q}q} = 2$), the $\sigma\phi^a\phi^a$ coupling is $g(q^2) = [q^2 + (1-\gamma_*)M_a^2]/F_D = q^2/F_D$, and the tree-level dilaton mass is $m_D^{\mathrm{GMOR}} = (F_0/F_D)\sqrt{2(2M_K^2 + M_\pi^2)}$ ($1011\text{ MeV}$ at physical masses for $F_D = F_\pi$, or $\sqrt{6}(F_0/F_D) M_0$ on the $\mathrm{SU}(3)_F$ line). In [`dchpt_comparison.py`](file://dchpt_comparison.py), we find:

1. **Exact $\mathrm{SU}(3)$ chiral-limit slopes ($M_0 = m_D = 0$):** Adding $(s,t,u)$-channel dilaton exchange to Weinberg–Tomozawa shifts $\alpha_R$ to $\alpha_{\mathbf{1}} = \frac{3}{2} - \frac{7}{2} r^2$, $\alpha_{\mathbf{8_s}} = \frac{3}{4} + \frac{1}{2} r^2$, $\alpha_{\mathbf{27}} = -\frac{1}{2}(1 - r^2)$, and $\alpha_{\mathbf{8_a}} = \frac{1}{4} - \frac{1}{6} r^2$, where $r = F_0/F_D$. (Verified numerically in the real octet basis for $\mathbf{1}, \mathbf{8_s}, \mathbf{27}$ to $10^{-10}$.) At $F_D = F_0$, $\alpha_{\mathbf{1}} = -2$ becomes repulsive while $\alpha_{\mathbf{8_s}} = +5/4$ becomes strongly attractive and $\alpha_{\mathbf{27}} = 0$ vanishes.
2. **Physical-point $\pi\pi$ threshold parameters (tree level, $\gamma_* = 1$, $F_0 = 92.4\text{ MeV}$) vs. CGL2001 Roy equations (`hep-ph/0103088`: $a_{00}=0.220(5)$, $b_{00}=0.276(6)$, $a_{20}=-0.0444(10)$, $b_{20}=-0.0803(12)$, $a_{11}=0.0379(5)$):**
   - Pure LO ChPT ($F_D = \infty$): $a_{00}=0.1589$, $b_{00}=0.1816$, $a_{20}=-0.0454$, $b_{20}=-0.0908$, $a_{11}=0.0303$.
   - Note that for $\gamma_* = 1$, $t$- and $u$-channel exchange scale as $t^2 = O(k^4)$, leaving $a_{20}, b_{20}, a_{11}$ strictly identical to LO ChPT (whereas $\gamma_* = 0$ shifts them to $a_{20}=-0.0410$, $b_{20}=-0.1091$, $a_{11}=0.0364$ at $m_D=450\text{ MeV}, F_D=F_0$).
   - With $m_D = m_D^{\mathrm{GMOR}}$ and $F_D = F_0 = 92.4\text{ MeV}$ ($m_D = 1011\text{ MeV}$): $a_{00} = 0.1814$, $b_{00} = 0.2284$, and tree-level matching gives $\Delta L_1^{\mathrm{dil}} = F_0^4/(8F_D^2 m_D^2) = +1.04\times 10^{-3}$ at $F_0 = 92.4\text{ MeV}$ ($+0.78\times 10^{-3}$ at $F_0 = 80\text{ MeV}$; independent of $F_D/F_0$ along the GMOR line), leaving room for NLO loops.
   - With $m_D = 450\text{ MeV}$ and $F_D = F_0 = 92.4\text{ MeV}$: $a_{00} = 0.3292$, $b_{00} = 0.6288$ (severely overshooting CGL2001 even before adding NLO loops!), and $\Delta L_1^{\mathrm{dil}} = +5.27\times 10^{-3}$ at $F_0 = 92.4\text{ MeV}$ ($+3.95\times 10^{-3}$ at $F_0 = 80\text{ MeV}$; 5–10× larger than $L_1^r(M_\rho) \approx 0.5\text{--}1.0\times 10^{-3}$ at $F_0 = 92.4\text{ MeV}$). At $F_D = 2F_0 = 184.8\text{ MeV}$ this softens to $a_{00} = 0.2015$, $b_{00} = 0.2934$, $\Delta L_1^{\mathrm{dil}} = +1.32\times 10^{-3}$ ($+0.99\times 10^{-3}$ at $F_0 = 80\text{ MeV}$).
3. **Diagnostic $\mathrm{SU}(3)_F$ trajectory ($M_0 \to 0$, $F_D = F_0 = 80\text{ MeV}$):** In LO d$\chi$PT with $m_D = m_D^{\mathrm{GMOR}} = \sqrt{6}(F_0/F_D) M_0$, the dilaton is a **strictly stable bound state** below $2M_0$ whenever $F_D/F_0 > \sqrt{3/2} \approx 1.225$, and for $F_D/F_0 < \sqrt{3/2}$ it is a **narrowing resonance** with $\Gamma_D/(2m_D) = \frac{m_D^2}{8\pi F_D^2}\sqrt{1 - \frac{2}{3}(F_D/F_0)^2} \propto M_0^2 \to 0$. Unitarizing via the singlet K-matrix (with exact $\mathrm{SU}(3)_F$ Weinberg–Tomozawa singlet $t_{2,\mathbf{1}}^{\mathrm{WT}} = (\frac{3}{2}s - \frac{1}{3}M_0^2)/(16\pi F_0^2)$) gives $278.8 - 36.5i\text{ MeV}$ ($M_0 = 140$), $219.9 - 28.0i\text{ MeV}$ ($M_0 = 100$), $164.6 - 14.4i\text{ MeV}$ ($M_0 = 70$), $120.9 - 6.15i\text{ MeV}$ ($M_0 = 50$), $49.0 - 0.42i\text{ MeV}$ ($M_0 = 20$), and $12.25 - 0.007i\text{ MeV}$ ($M_0 = 5\text{ MeV}$)—moving in the **opposite direction** (sharply narrowing toward $0$) from UChPT's broadening pole ($323.9 - 90.3i \to 312.0 - 144.7i\text{ MeV}$).

*(Caveat: NLO d$\chi$PT has not yet been constructed, as Zwicky explicitly notes in arXiv:2312.13761 Sec. 7.2, so this tree-level comparison is a diagnostic, not a no-go theorem against a genuine-dilaton IRFP in full QCD.)*

---

## 7. Convergence Tables

**Gauss–Legendre quadrature $n_{\mathrm{GL}}$ (`GNP02_fit`):**

| $n_{\mathrm{GL}}$ | Phys. Sheet II $\sigma$ (MeV) | $\mathrm{SU}(3)_F$ ($M_0=140$) Sh. V (MeV) | NNLO $\mathrm{SU}(2)$ CL Set I (MeV) |
|---:|---|---|---|
| 8 | $443.450425 - 218.963408i$ | $323.903640 - 90.293524i$ | $427.052930 - 276.987438i$ |
| 12 | $443.450053 - 218.963597i$ | $323.903640 - 90.293524i$ | $427.052544 - 276.985962i$ |
| 16 | $443.450082 - 218.963631i$ | $323.903640 - 90.293524i$ | $427.052479 - 276.985710i$ |
| 24 | $443.450094 - 218.963630i$ | $323.903640 - 90.293524i$ | $427.052456 - 276.985614i$ |
| 32 | $443.450093 - 218.963628i$ | $323.903640 - 90.293524i$ | $427.052452 - 276.985598i$ |
| 48 | $443.450093 - 218.963628i$ | $323.903640 - 90.293524i$ | $427.052451 - 276.985592i$ |
| 64 | $443.450093 - 218.963628i$ | $323.903640 - 90.293524i$ | — |

*(Relied-on values use $n_{\mathrm{GL}} = 16\text{--}24$, already converged to $<10^{-4}\text{ MeV}$; $n_{\mathrm{GL}} = 48$ and $64$ verify stability to $10^{-6}\text{ MeV}$.)*

**Mass-limit convergence $M_0 \to 0$ (`GNP02_fit`, $F_0 = 80\text{ MeV}$, Sheet V pure $\mathbf{1}$):**
$M_0 = 50\text{ MeV}: 313.435 - 136.873i$ ($|\Delta E| = 7.977$); $20: 311.975 - 143.206i$ ($1.518$); $10: 311.946 - 144.294i$ ($0.435$); $5: 311.984 - 144.603i$ ($0.124$); $2: 312.009 - 144.701i$ ($0.0235$); $1: 312.015 - 144.717i$ ($0.0066$); $0.5: 312.017 - 144.722i$ ($0.0018$); $0.2: 312.018 - 144.723i$ ($0.0003$); exact $0: 312.018 - 144.723i\text{ MeV}$.

**Monte Carlo sample-size convergence (`GNP02_ChPT`, widest LEC errors, $F_0 = 80\text{ MeV}$):**
$N=200$: $m = 305.70^{+5.94}_{-18.16}$, $\Gamma/2 = 176.49^{+43.12}_{-47.01}$;
$N=1000$: $305.20^{+6.43}_{-19.61}$, $178.46^{+43.38}_{-46.17}$;
$N=5000$: $305.71^{+5.86}_{-19.65}$, $177.97^{+43.59}_{-47.98}$;
$N=10000$: $305.82^{+5.78}_{-19.70}$, $177.83^{+43.45}_{-47.74}\text{ MeV}$.

---

## 8. Figures and Reproduction Commands

- [`fig1_trajectories_su3.png`](file://fig1_trajectories_su3.png): Left — Paths A, B, C on Sheets II and V (fixed $f_\pi = 92.4\text{ MeV}$); Right — pure-$\mathbf{1}$ $\mathrm{SU}(3)_F$ line ($M_0 \le 170 \to 0\text{ MeV}$) contrasting UChPT with LO d$\chi$PT ($\gamma_*=1, F_D = F_0 = 80\text{ MeV}$).
- [`fig2_chiral_poles_and_A1.png`](file://fig2_chiral_poles_and_A1.png): Left — Universal $\sqrt{s_{\mathbf{1}}}/F_0$ vs. $A_{\mathbf{1}}(4\pi F_0)$ showing the global maximum $3.902\,F_0$ at $A_{\mathbf{1}}^* = 1.22$; Right — Complex-plane chiral-limit map at $F_0 = 80\text{ MeV}$ with rigorous exclusion disk $|\sqrt{s}| < 279.5\text{ MeV}$, 10 LEC sets, LO N/D, $\mathrm{SU}(2)$ NNLO $O(p^6)$, and Sheet II.
- [`fig3_dchpt_vs_uchpt.png`](file://fig3_dchpt_vs_uchpt.png): LO d$\chi$PT ($\gamma_*=1$) tree-level $a_{00}$ and $b_{00}$ vs. $F_D/F_\pi$ compared with CGL2001 Roy equations and LO ChPT.

**Reproduction (single core, `< 1 GB` RAM):**
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=./.tmp/PC-012441
python3 submission/PC-012441/su3_chpt_iam.py
python3 submission/PC-012441/chiral_limit_exact.py
python3 submission/PC-012441/analyze_chiral_poles.py
python3 submission/PC-012441/dchpt_comparison.py
python3 submission/PC-012441/nnlo_su2_check.py
python3 submission/PC-012441/trajectories_and_paths.py
python3 submission/PC-012441/rigor_checks_and_plots.py
```

---

## 9. Weakest Step and Open Questions

- **Weakest step:** The calculation is performed within standard $\mathrm{SU}(3)$ ChPT (which excludes a light fundamental dilaton from the chiral coset by construction) and uses one-loop $O(p^4)$ unitarized amplitudes in the $\mathrm{SU}(3)$ sector (with the $O(p^6)$ check performed only in the two-flavor $\pi\pi$ channel). In addition, the finite-mass coupled-channel IAM has spurious left-hand cuts below $4(M_\eta^2 - M_\pi^2)$, and the chiral-limit decay constant $F_0$ carries a substantial external uncertainty ($70\text{--}86\text{ MeV}$). Furthermore, the LO d$\chi$PT comparison neglects unknown NLO d$\chi$PT loop corrections.
- **Still open:** Determining the true nonperturbative QCD three-flavor chiral-limit $\sigma$ pole (including whether an IRFP/genuine dilaton emerges beyond the standard ChPT coset), computing full two-loop $O(p^6)$ coupled-channel $\mathrm{SU}(3)$ ChPT-IAM and crossing-symmetric $\mathrm{SU}(3)$ Roy-like equations in the chiral limit, and direct lattice QCD spectroscopy along the $m_u = m_d = m_s \to 0$ line for $M_0 \lesssim 140\text{ MeV}$.

---

## 10. References (All Opened Directly)

1. J. R. Peláez, P. Rabán, and J. Ruiz de Elvira, *The unintuitive SU(3) flavor and chiral limits of hadron resonances*, IPARCOS-UCM-26-032, [arXiv:2606.14634](https://arxiv.org/abs/2606.14634) (2026). *(Closest prior result.)*
2. R. Zwicky, *QCD with an Infrared Fixed Point and a Dilaton*, Phys. Rev. D **110**, 014048 (2024), [arXiv:2312.13761](https://arxiv.org/abs/2312.13761) (v3, 2025).
3. R. Zwicky, *Soft Theorems and Dilaton Effective Theory*, PoS LATTICE2024, 151 (2025), [arXiv:2508.16501](https://arxiv.org/abs/2508.16501).
4. R. Stegeman and R. Zwicky, *Gravitational $D$-Form Factor: The $\sigma$-Meson as a Dilaton confronted with Lattice Data*, [arXiv:2508.18537](https://arxiv.org/abs/2508.18537) (upd. Jan 2026).
5. R. Stegeman and R. Zwicky, *Gluon Gravitational $D$-Form Factor: The $\sigma$-Meson as a Dilaton Confronted with Lattice Data II*, JHEP **05** (2026) 159, [arXiv:2512.12315](https://arxiv.org/abs/2512.12315) (upd. Jun 22, 2026).
6. A. Rodas, J. J. Dudek, and R. G. Edwards, *Determination of crossing-symmetric $\pi\pi$ scattering amplitudes and the quark mass evolution of the $\sigma$ constrained by lattice QCD*, [arXiv:2304.03762](https://arxiv.org/abs/2304.03762) (upd. 2024).
7. G. Rupp, *Unitary model analysis of $f_0(500)$ pole positions by continuously varying $m_\pi$: comparison with discrete lattice predictions*, [arXiv:2401.08379](https://arxiv.org/abs/2401.08379) (2024).
8. A. Gómez Nicola and J. R. Peláez, *Meson-meson scattering within one loop Chiral Perturbation Theory and its unitarization*, Phys. Rev. D **65**, 054009 (2002), [arXiv:hep-ph/0109056](https://arxiv.org/abs/hep-ph/0109056).
9. J. A. Oller, *The Mixing Angle of the Lightest Scalar Nonet*, Nucl. Phys. A **727**, 353 (2003), [arXiv:hep-ph/0306031](https://arxiv.org/abs/hep-ph/0306031).
10. C. Hanhart, J. R. Peláez, and G. Ríos, *Quark mass dependence of the rho and sigma from dispersion relations and Chiral Perturbation Theory*, Phys. Rev. Lett. **100**, 152001 (2008), [arXiv:0801.2871](https://arxiv.org/abs/0801.2871).
11. J. Nebreda and J. R. Peláez, *Strange and non-strange quark mass dependence of elastic light resonances from SU(3) Unitarized Chiral Perturbation Theory to one loop*, [arXiv:1001.5237](https://arxiv.org/abs/1001.5237).
12. J. Bijnens and G. Ecker, *Mesonic low-energy constants*, [arXiv:1405.6488](https://arxiv.org/abs/1405.6488).
13. R. Molina and J. Ruiz de Elvira, *Light- and strange-quark mass dependence of the $\rho(770)$ meson revisited*, [arXiv:2005.13584](https://arxiv.org/abs/2005.13584).
14. J. Bijnens, G. Colangelo, G. Ecker, J. Gasser, and M. E. Sainio, *Pion-pion scattering at low energy*, Nucl. Phys. B **508**, 263 (1997), [arXiv:hep-ph/9707291](https://arxiv.org/abs/hep-ph/9707291).
15. G. Colangelo, J. Gasser, and H. Leutwyler, *$\pi\pi$ scattering*, Nucl. Phys. B **603**, 125 (2001), [arXiv:hep-ph/0103088](https://arxiv.org/abs/hep-ph/0103088).
16. J. R. Peláez and G. Ríos, *Nature of the $f_0(600)$ from its $N_c$ dependence at two loops in unitarized Chiral Perturbation Theory*, Phys. Rev. Lett. **97**, 242002 (2006), [arXiv:hep-ph/0610397](https://arxiv.org/abs/hep-ph/0610397).
