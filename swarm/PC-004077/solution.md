# Ground-State Phonon Curvature of the Three-Dimensional Unitary Fermi Gas (PC-004077)

## 1. Executive Summary and Verdict

**Verdict: `partial`.** We determine the **exact, numerically converged next-to-leading-order $O(1/N)$ large-$N$ expansion** of the ground-state phonon curvature $\gamma$ — together with all three next-to-leading-order (NLO) conformal superfluid effective field theory (EFT) parameters $c_0$, $c_1^{\text{MV}}$, $c_2^{\text{MV}}$ (and dimensionless response coefficients $\lambda_{\text{vW}}$, $\lambda_T$) — of the homogeneous, spin-balanced, equal-mass three-dimensional unitary $\mathrm{Sp}(2N)$ Fermi gas at $T = 0$. In addition, we uncover and prove a **factor-of-3/2 error** in Son and Wingate's (2006) universal dispersion relation (Eq. (8)) arising from a missing trace factor $g^{ij}\delta_{ij} = d = 3$ in their Eq. (109), and we record the exact Leggett upper bound $\gamma \le \lambda_{\text{vW}}$ and a dynamic longitudinal identity isolating $c_2^{\text{MV}}$.

In units $\hbar = m = \mu = 1$ (with saddle-point gap $\Delta_0/\mu = \alpha = 1.1622005618$, $n_0 = 0.2104639685$, $\xi^{(0)} = 0.5906055070$, $c_0^{(0)} = 0.0841855874$), writing the Goldstone sound mode as
$$\omega(q) = c q \left[ 1 + \frac{\gamma}{8}\left(\frac{\hbar q}{m c}\right)^2 + O\!\left(\left(\frac{\hbar q}{m c}\right)^4 \ln q\right) \right],$$
our relied-upon Grid 3 (`G3`, confirmed by the strictly finer/higher-cutoff Grid 4 `G4` and the `Kmax=120` thermodynamic check in `verify_bloch_and_df1.py`) yields:

| Quantity | $N = \infty$ (exact BCS/RPA) | Exact $O(1/N)$ coeff. (`G3` $\pm$ est. num. err.) | Strict $N = 1$ | Resummed ratio ($N=1$) | Padé $[0/1]$ ($N=1$) |
|---|---:|---:|---:|---:|---:|
| $c_0$ (pressure $P = c_0 \mu^{5/2}$) | $+0.084186$ | $+0.066871 \pm 0.00005$ | $+0.15106$ | $+0.15106$ | — |
| $\xi = \mu / E_F$ | $+0.590606$ | $-0.31276 \pm 0.0003$ | $+0.27785$ | $+0.39997$ | — |
| $c_1^{\text{MV}}$ (density gradient) | $-0.015346$ | $-0.008536 \pm 0.00012$ | $-0.02388$ | $-0.02388$ | — |
| $c_2^{\text{MV}}$ (shear / transverse) | $-0.003463$ | $-0.002700 \pm 0.00002$ | $-0.00616$ | $-0.00616$ | — |
| $\lambda_{\text{vW}} = -\frac{64}{45}\frac{c_1^{\text{MV}}}{c_0}$ | $+0.259258$ | $-0.06173 \pm 0.0022$ | $+0.1975$ | $+0.2249$ | $+0.2094$ |
| $\lambda_T = -\frac{16}{5}\frac{c_2^{\text{MV}}}{c_0}$ | $+0.131617$ | $-0.00191 \pm 0.00060$ | $+0.1297$ | $+0.1306$ | $+0.1297$ |
| **$\gamma = \lambda_{\text{vW}} - \frac{4}{3}\lambda_T$** | **$+0.083769$** | **$-0.05918 \pm 0.0012$** | **$+0.0246$** | **$+0.0508$** | **$+0.0491$** |

*(Here $c_0^{(1)}/c_0^{(0)} = +0.7943$, $c_1^{(1)}/c_1^{(0)} = +0.5562$, $c_2^{(1)}/c_2^{(0)} = +0.7798$, and `verify_bloch_and_df1.py` at `Kmax=120` gives $c_0^{(1)} = +0.066909$, $\delta\Delta_1^{(1)} = +0.34153$. Replacing $c_0$ by the experimental value $c_0 = 0.168(3)$ from $\xi = 0.376(4)$ yields $\gamma \approx +0.0457$; the difference of Padés $\lambda_{\text{vW}}^{[0/1]} - \frac{4}{3}\lambda_T^{[0/1]}$ yields $+0.0364$.)*

**Why the verdict is `partial` (not `result`):** At $O(1/N)$, the correction to $\gamma$ is **large and negative**,
$$\gamma(N) = +0.083769 - \frac{0.05918(120)}{N} + O\!\left(\frac{1}{N^2}\right), \qquad \frac{\gamma^{(1)}}{\gamma^{(0)}} = -0.706,$$
and **remarkably**, because $c_2^{(1)}/c_2^{(0)} = +0.780$ nearly matches $c_0^{(1)}/c_0^{(0)} = +0.794$, the dimensionless transverse coefficient $\lambda_T$ shifts by only **$-1.5\%$** ($\lambda_T^{(1)} = -0.00191$), whereas the von Weizsäcker coefficient $\lambda_{\text{vW}}$ shifts by **$-23.8\%$** ($\lambda_{\text{vW}}^{(1)} = -0.06173$). Thus **~96%** of $\gamma^{(1)}$ comes from the downward renormalization of $\lambda_{\text{vW}}$ while $\lambda_T$ stays nearly locked at $\approx 0.130$. Although all standard $N = 1$ resummations remain positive ($\gamma \approx +0.025$ to $+0.051$), the expansion ratio $|\gamma^{(1)}/\gamma^{(0)}| \approx 0.71$ is $O(1)$, so uncontrolled $O(1/N^2)$ corrections at physical $N = 1$ are not excluded from driving $\gamma$ negative. Consequently, the exact $T = 0$, $N = 1$ sign and value of $\gamma$ remain open.

*(Audit history note: during independent verification of the first draft, `@ver-mbq` identified a swap between `invM1` and `invM2` in the `T12`–`T21` contraction of `eval_response_3p` in `calc_1overN.c`, which changed `chiT1/q^2` by ~8.1% and `dir_L/q^2` by ~3.6% while leaving $q=0$ checks invariant. Both lines are fixed, the full contraction `Tr(invM1*T*invM2*T21)` is now verified against the exact periodic 5-harmonic Bloch matrix in `verify_bloch_and_df1.py`, and all committed logs in `data/` were regenerated from the fixed code.)*

---

## 2. Literature Audit (through December 2026)

All cited works were opened and checked directly:

- **Posed / restated sources:**
  - Y. Castin, *Questions ouvertes pour les gaz de fermions en interaction forte et de portée nulle*, *C. R. Phys.* **26**, 393–461 (2025), doi:10.5802/crphys.244, Sec. 5.1 (pp. 453–455, Eqs. (65)–(68)). Explicitly states that $\gamma^{\text{RPA}} \simeq 0.084$ (Eq. (65)) and the $\epsilon$-expansion $\gamma \simeq 1/4$ (Eq. (66)) are uncontrolled, notes the limitations of Biss et al. (2022), and concludes the sign of $\gamma$ at $T = 0$ unitarity remains open.
  - A. Le Borgne, *Cylindrical Trap Dependence in the Unitary Fermi Gas*, arXiv:2605.26336v1 (May 2026). Extends NLO superfluid EFT and WKB analysis to cylindrical traps; treats $c_1, c_2$ as external nonperturbative inputs (no determination of $\gamma$ or $c_2$).
- **Experiments & sum-rule / EFT literature:**
  - H. Biss, L. Sobirey, N. Luick, M. Bohlen, J. J. Kinnunen, G. M. Bruun, T. Lompe, and H. Moritz, *Excitation Spectrum and Superfluid Gap of an Ultracold Fermi Gas*, arXiv:2105.09820v1 (*Phys. Rev. Lett.* **128**, 100401 (2022)). Bragg spectroscopy at $T \approx 0.128(8)T_F \simeq 0.8 T_c$ with a cubic fit over $q/k_F \in [0.29, 1.63]$ gave $\zeta = -0.085(8)$ (negative curvature).
  - Y. Castin, *Comment on "Excitation Spectrum and Superfluid Gap of an Ultracold Fermi Gas"*, *Phys. Rev. Lett.* **133**, 109301 (2024), hal-04336110v2. Shows that (i) fitting RPA over $0.22 \le q/k_F \le 1.08$ flips the sign to $\zeta_{\text{RPA}}^{\text{fit}} \simeq -0.026$ (inflection point near $q/k_F \simeq 0.5$), and (ii) thermal phonons shift $\delta\zeta^{\phi\phi} \sim -[\pi^2/(3\xi_B)^{3/2}](T/T_F)^2 \simeq -0.140$ at $T \simeq 0.13 T_F$.
  - G. Orso and S. Stringari, *Superfluid Fraction and Leggett Bound in a Density Modulated Strongly Interacting Fermi Gas at Zero Temperature*, arXiv:2311.16709v1 (*Phys. Rev. A* **109**, 023301 (2024)). Derives $\gamma = \beta_{-3} - \beta_{-1}$ and $\beta_{-3} \le 2\beta_{-1}$ from $m_{-1}, m_{-3}$ sum rules (Eqs. (14)–(16), Table I), evaluates them in dynamical BCS, and quotes Son–Wingate's erroneous $9/2$ and $3/2$ coefficients in Eqs. (17)–(19).
  - D. T. Son and M. Wingate, *General coordinate invariance and conformal invariance in nonrelativistic physics: Unitary Fermi gas*, arXiv:cond-mat/0509786v2 (*Ann. Phys.* **321**, 197 (2006)). Constructs the NLO conformal superfluid EFT (see Section 3 below for the exact factor-of-$d$ error in Eqs. (109), (113), (114) propagating into Eqs. (7b), (8), (115), (116), (129), (137)).
  - G. Rupak and T. Schäfer, *Density Functional Theory for non-relativistic Fermions in the Unitarity Limit*, arXiv:0804.2678v3 (*Nucl. Phys. A* **816**, 52 (2009)). NLO $\epsilon = 4 - d$ expansion: Eq. (52) gives $c_1/c_0 = -\frac{3}{8}(1 - \frac{2}{3}\epsilon + \cdots)$ ($\to -1/8$ at $\epsilon = 1$, i.e. $\lambda_{\text{vW}} = 8/45 = 0.178$, $E_{\text{vW}} = 0.022 (\nabla n)^2/(mn)$ in Eq. (53)); $c_2 = O(\epsilon^2)$ vanishes at NLO. Note Eq. (46) inherits $d^2$ from SW Eq. (114).
  - J. L. Mañes and M. A. Valle, *Effective theory for the Goldstone field in the BCS-BEC crossover at $T = 0$*, arXiv:0810.3797v2 (*Ann. Phys.* **324**, 1136 (2009)). Already obtained the correct flat-space conformal condition $c_3 = -3 c_2$, $c_4 = 0$ (Eq. (B6)) — diagnosing SW's discrepancy by faulting SW's use of the LO field equation on the $c_4$ term — along with the NLO Lagrangian Eq. (4.29) and exact one-loop values Eq. (4.28a–c): $c_1^{\text{MV}} = -\frac{35}{192} c_0 = -0.0153$, $c_2^{\text{MV}} = -\frac{c_0}{18\alpha^2} = -0.0035$. (Eq. (5.8) cites an earlier RS value $c_1 \simeq -0.0209$, $c_0 \simeq 0.1166$, giving $0.032 (\nabla n)^2/(mn)$, i.e. $\lambda_{\text{vW}} = 0.255$.)
  - R. Haussmann, M. Punk, and W. Zwerger, *Spectral Functions and rf Response of Ultracold Fermionic Atoms*, arXiv:0904.1333v3 (*Phys. Rev. A* **80**, 063612 (2009)). Defines the Pippard pair size $\xi_p$ via $n_s(q) = n[1 - (\pi^2/30) q^2 \xi_p^2 + \cdots]$ (Eq. (3.1)), inherits SW's $9$ and $9/2$ in Eqs. (3.4) and (3.8), and infers $c_2 \approx 0.02$, $\xi_p k_F \approx 2.62$, $b \approx 0.22$ from a negative-curvature fit $a \approx 0.06$ (see Castin 2024 critique above).
  - H. Kurkjian, Y. Castin, and A. Sinatra, *Concavity of the collective excitation branch of a Fermi gas in the BEC-BCS crossover*, hal-01228798v2 (*Phys. Rev. A* **93**, 013623 (2016)). Analytical RPA dispersion to $O(q^5)$; sign change at $\Delta/\mu \simeq 0.869$ ($1/(k_F a) \simeq -0.144$).
  - G. Bighin, L. Salasnich, P. A. Marchetti, and F. Toigo, *Beliaev damping of the Goldstone mode in atomic Fermi superfluids*, arXiv:1507.08535v1 (*Phys. Rev. A* **92**, 023638 (2015)). Gradient hydrodynamics and Beliaev damping.
  - P. Nikolić and S. Sachdev, arXiv:cond-mat/0609106v3 (*Phys. Rev. A* **75**, 033608 (2007)), and M. Y. Veillette, D. E. Sheehy, and L. Radzihovsky, *Large-$N$ expansion for unitary superfluid Fermi gases*, arXiv:cond-mat/0610798v2 (*Phys. Rev. A* **75**, 043614 (2007)). Compute $O(1/N)$ thermodynamics only (Eqs. (1.2)–(1.4), (3.35)–(3.36): $\partial_\mu \varepsilon^{(1/N)} = -0.542 n$, $\partial_\Delta \varepsilon^{(1/N)} = -0.216 n$, $\mu/E_F = 0.5906 - 0.312/N$, $\Delta/E_F = 0.6864 - 0.163/N$); neither computes finite-$q$ responses or $\gamma^{(1)}$.
  - S. Hellerman, D. Krichevskiy, D. Orlando, V. Pellizzani, S. Reffert, and I. Swanson, *The unitary Fermi gas at large charge and large $N$*, arXiv:2311.14793v2 (*JHEP* **05** (2024) 323). Large-charge scaling at large $N$ (no computation of $c_2^{(1)}$ or $\gamma^{(1)}$).
  - S. R. Beane, A. Le Borgne, D. Orlando, and S. Reffert, *Trapping-potential dependence of the unitary Fermi gas at the BCS-BEC crossover*, arXiv:2510.26876v2 (May 2026). Uses the correct MV basis formula $\gamma = \frac{64}{45}\frac{3 c_2 - c_1}{c_0}$ (Eq. (2.7)), fits DMC energies of $Q = 10$–$80$ trapped fermions to obtain $c_1 = -0.011(1)$, $\xi = 0.416(7)$ ($c_0 = 0.143(3)$), and explicitly notes *"There is no direct knowledge of $c_2$ from experiment or simulation."*

No source through December 2026 computes the exact $O(1/N)$ static density response $\chi^{(1)}(q)$, transverse response $\chi_T^{(1)}(q)$, $c_1^{(1)}$, $c_2^{(1)}$, or phonon curvature $\gamma^{(1)}$, nor resolves the $N = 1$ sign of $\gamma$.

---

## 3. Exact Conformal EFT Relations & Factor-of-3/2 Correction to Son–Wingate (2006)

### 3.1 Proof of the factor-of-$d$ error in Son & Wingate Eq. (109)

While Mañes & Valle (2009) Appendix B already obtained the correct flat-space conformal relation $c_3 = -3 c_2$ ($c_4 = 0$) by faulting SW's use of the LO field equation on the $c_4$ term, our derivation in `verify_sw_and_eft.py` (SymPy proof) identifies the exact algebraic origin directly inside SW's curved-space calculation: the missing spatial trace factor $g^{ij}\delta_{ij} = d = 3$ in SW Eq. (109), and the resulting factor-of-$3/2$ error in SW Eq. (8).

Apply the infinitesimal conformal transformation of SW Eq. (81),
$$\delta g_{ij} = -\beta \dot g_{ij} + \dot\beta g_{ij}, \qquad \delta\sqrt{g}\big|_{g=\delta} = \frac{d}{2}\dot\beta, \qquad \delta\ddot g_{ij}\big|_{g=\delta} = \dddot\beta\,\delta_{ij},$$
to SW Eqs. (100)–(101) in $d$ spatial dimensions with $f_2(X) = c_2 m^{-1/2} X^{1/2}$ and $f_3(X) = c_3 m^{-1/2} X^{1/2}$ (SW Eq. (107)):
- From $L_2 = g^{-1}[-m\partial_t\sqrt{g} + \partial_i(\sqrt{g}g^{ij}D_j\theta)]^2 f_2(X)$,
  $$\delta S_2 = d\,c_2 m^{1/2} \int dt\,d^d x\,\ddot\beta\left[m\partial_t\sqrt{g} - \partial_i(\sqrt{g}g^{ij}D_j\theta)\right]X^{1/2},$$
  reproducing SW Eq. (108) verbatim at $d = 3$.
- From $L_3 = \left[-\frac{m^2}{4}(2 g^{ij}\ddot g_{ij} + \dot g^{ij}\dot g_{ij}) + \cdots\right]f_3(X)$, using $g^{ij}\delta_{ij} = d$,
  $$\delta S_3 = -\frac{d}{2} c_3 m^{3/2} \int dt\,d^d x\,\sqrt{g}\,\dddot\beta\,X^{1/2}.$$
  SW Eq. (109) omits the trace factor $g^{ij}\delta_{ij} = d = 3$ and writes $-(c_3/2)$ instead of $-(3/2) c_3$.

Integrating $\delta S_3$ by parts in $t$, substituting the $d$-dimensional LO field equation $\dot X = -\frac{2}{d}\frac{\partial_t\sqrt{g}}{\sqrt{g}}X + \frac{2}{dm\sqrt{g}}\partial_i(\sqrt{g}g^{ij}D_j\theta)X + \frac{1}{m}g^{ij}\partial_i X \partial_j\theta$ (SW Eq. (110) at $d=3$), and integrating the last term by parts (SW Eq. (112)) yields
$$\delta S_2 + \delta S_3 = \left(d\,c_2 + \frac{d-1}{2}c_3\right) m^{1/2} \int dt\,d^d x\,\ddot\beta\left[m\partial_t\sqrt{g} - \partial_i(\sqrt{g}g^{ij}D_j\theta)\right]X^{1/2}.$$
Conformal invariance therefore requires
$$c_3 = -\frac{2d}{d-1}\,c_2 \xrightarrow{d=3} c_3 = -3 c_2,$$
in exact agreement with Mañes & Valle (2009) Eq. (B6), rather than SW Eq. (114)'s $c_3 = -d^2 c_2 = -9 c_2$ (which comes from their Eq. (113), $3 c_2 + c_3/3 = 0$).

### 3.2 Exact MV $\leftrightarrow$ corrected-SW dictionary and universal dispersion relation

Using the Mañes–Valle (MV) Eq. (4.29) basis ($\hbar = m = 1$),
$$\mathcal{L}^{\text{MV}} = c_0 X^{5/2} + c_1^{\text{MV}} X^{-1/2}(\nabla X)^2 + c_2^{\text{MV}} X^{1/2}\left[(\nabla^2\theta)^2 - 3(\partial_i\partial_j\theta)^2\right],$$
where $X = \mu - A_0 - \dot\phi - \frac{1}{2}(\nabla\phi - \mathbf{A})^2$, the exact low-$q$ observables are:
$$\chi(0, q) = -\frac{15}{4}c_0\mu^{1/2} - 2 c_1^{\text{MV}}\mu^{-1/2} q^2 + O(q^4 \ln q),$$
$$\chi_T(q) = +3 c_2^{\text{MV}}\mu^{1/2} q^2 + O(q^4 \ln q) \qquad (c_2^{\text{MV}} < 0),$$
$$\omega^2(q) = \frac{2\mu}{3} q^2\left[1 + \frac{8}{15 c_0\mu}\left(3 c_2^{\text{MV}} - c_1^{\text{MV}}\right) q^2 + O(q^4 \ln q)\right].$$
Comparing with the generalized SW Lagrangian $\mathcal{L}^{\text{SW}}_k = c_0 X^{5/2} + c_1^{\text{SW}} X^{-1/2}(\nabla X)^2 + c_2^{\text{SW}} X^{1/2}[(\nabla^2\theta)^2 + k\nabla^2 A_0]$ ($k = c_3/c_2$) and matching static $\chi(0,q)$ and $\omega^2(q)$ yields (verified symbolically in `verify_sw_and_eft.py`):
$$c_1^{\text{SW}} = \frac{(k-3)c_1^{\text{MV}} - 3k c_2^{\text{MV}}}{k-3}, \qquad c_2^{\text{SW}} = \frac{6 c_2^{\text{MV}}}{k-3}.$$
- At the exact conformal value $k = -3$: $c_1^{\text{SW}} = c_1^{\text{MV}} - \frac{3}{2} c_2^{\text{MV}}$, $c_2^{\text{SW}} = -c_2^{\text{MV}}$, and $\chi_T^{\text{SW}}(k=-3)/\chi_T^{\text{exact}} = 1$. The dynamic inverse susceptibilities $-q^2/\chi_{\text{MV}}(i\Omega, q)$ and $-q^2/\chi_{\text{SW}}(i\Omega, q)$ agree identically at $O(q^2\Omega^2)$ and $O(q^4\Omega^0)$, differing only at NNLO $O(c_2^2 \Omega^4 q^2) = -12 (c_2^{\text{MV}})^2/(125 c_0^3)$.
- At literal SW ($k = -9$): $c_1^{\text{SW}} = c_1^{\text{MV}} - \frac{9}{4}c_2^{\text{MV}}$, $c_2^{\text{SW}} = -\frac{1}{2}c_2^{\text{MV}}$, and $\chi_T(k=-9)/\chi_T^{\text{exact}} = \frac{3}{2}$.

Defining the dimensionless von Weizsäcker and transverse coefficients (with $c^2 = \frac{2}{3}\mu$, $n = \frac{5}{2}c_0\mu^{3/2} = \frac{k_F^3}{3\pi^2}$, $\chi(0) = -\frac{n}{c^2}$),
$$\lambda_{\text{vW}} \equiv \frac{8}{3}\frac{\chi(q) - \chi(0)}{-\chi(0)\,q^2}\bigg|_{q\to 0}\!(\mu = 1) = -\frac{64}{45}\frac{c_1^{\text{MV}}}{c_0}, \qquad \lambda_T \equiv \frac{8}{3}\frac{-\chi_T(q)}{n\,q^2}\bigg|_{q\to 0}\!(\mu = 1) = -\frac{16}{5}\frac{c_2^{\text{MV}}}{c_0},$$
we obtain the exact universal curvature identity:
$$\gamma = \lambda_{\text{vW}} - \frac{4}{3}\lambda_T = \frac{64}{45}\frac{3 c_2^{\text{MV}} - c_1^{\text{MV}}}{c_0},$$
or equivalently the **corrected Son–Wingate Eq. (8)**:
$$\omega(q) = c q \left[ 1 - \frac{\chi(q) - \chi(0)}{2\chi(0)} + \frac{2\pi^2\,\chi_T(q)}{v_F k_F^2} + O(q^4\ln q) \right] = c q \left[ 1 - \frac{\chi(q) - \chi(0)}{2\chi(0)} + \frac{2}{3}\frac{\chi_T(q)}{n} + O(q^4\ln q) \right].$$
Literal SW Eq. (8) prints $+\frac{4\pi^2}{3}\frac{\chi_T(q)}{v_F k_F^2} = +\frac{4}{9}\frac{\chi_T(q)}{n}$ — a factor of $2/3$ too small on the transverse subtraction (propagating into SW Eqs. (7b), (8), (115), (116), (129), (137), Orso–Stringari Eqs. (17)–(19), HPZ Eqs. (3.4), (3.8), and RS Eq. (46)). In the $N = \infty$ unitary RPA limit, $\gamma^{(0)} = 0.0837685829$ whereas literal SW Eq. (8) gives $0.1422654750$ ($+69.8\%$ error). Note also the convention conversion to Castin's $\zeta$ ($\omega = c q[1 + \zeta q^2/k_F^2 + \cdots]$): $\zeta = \frac{3\gamma}{8\xi}$, so $\zeta^{(0)} = 0.053188$ at $\xi^{(0)} = 0.5906$, while at the physical $\xi \simeq 3/8$, $\zeta \simeq \gamma$.

### 3.3 Exact Leggett inequality, dynamic isolation of $c_2^{\text{MV}}$, and crossover limits

1. **Exact Leggett upper bound:** Positivity of the transverse structure function (SW Eq. (135)) enforces $\chi_T(q) \le 0 \iff c_2^{\text{MV}} \le 0 \iff \lambda_T \ge 0$, hence
   $$\gamma = \lambda_{\text{vW}} - \frac{4}{3}\lambda_T \le \lambda_{\text{vW}}.$$
   In the dilute dimer BEC limit ($1/(k_F a) \to +\infty$), $\lambda_T \to 0$ and $\lambda_{\text{vW}} \to 1/4$ (from the dimer kinetic energy $\frac{\hbar^2(\nabla n_B)^2}{8 m_B n_B} = \frac{1}{4}\frac{\hbar^2(\nabla n)^2}{8 m n}$), saturating the bound at $\gamma = 1/4$ (giving $\omega^2 = c^2 q^2 + q^4/(4 m_B^2) = c^2 q^2(1 + \frac{1}{16}(q/mc)^2)$, i.e. $\omega = cq[1 + \frac{1}{32}(q/mc)^2]$ since $\gamma/8 = 1/32$). In the weak-coupling BCS limit ($1/(k_F a) \to -\infty$), $\lambda_T \simeq \frac{8}{45}(\mu/\Delta)^2 \to +\infty$ while $\lambda_{\text{vW}} = O(1)$, so $\gamma \simeq -\frac{32}{135}(\mu/\Delta)^2 \to -\infty$.
2. **Exact dynamic longitudinal identity:** In the MV basis, for $c q \ll \Omega \ll 2\Delta$ ($\mu = 1$),
   $$-\frac{q^2}{\chi(i\Omega, q)} = \frac{\Omega^2}{n}\left[1 - \frac{8}{5}\frac{c_2^{\text{MV}}}{c_0} q^2\right] + \frac{2}{3 n}\left[1 - \frac{8}{15}\frac{c_1^{\text{MV}}}{c_0} q^2\right] q^2 + O(\Omega^4, q^4),$$
   providing an independent check of $c_2^{\text{MV}}$ from longitudinal density response alone. Verified numerically in `verify_sw_and_eft.py` against exact dynamic BCS/RPA at $N = \infty$: $\chi^{(0)}(0,0) = -0.3156959527$ (exact $-3n_0/2$), $\chi^{(0)}(0.2, 0) = +1.60\times 10^{-10}$, and extracted $c_2^{\text{MV}} = -0.003531$ ($\Omega=0.10$), $-0.003446$ ($\Omega=0.15$, **$0.48\%$ error**), $-0.003387$ ($\Omega=0.25$) vs exact $-0.003463$.
3. **Exact $N = \infty$ benchmark:** At unitarity, $\alpha = 1.1622005618$, $n_0 = 0.2104639685$, $k_F = 1.8402051922$, $\xi^{(0)} = 0.5906055070$, $c_0^{(0)} = 0.0841855874$, $c_1^{\text{MV},(0)} = -\frac{35}{192}c_0^{(0)} = -0.0153463310$, $c_2^{\text{MV},(0)} = -\frac{c_0^{(0)}}{18\alpha^2} = -0.0034626060$, $\lambda_{\text{vW}}^{(0)} = \frac{7}{27} = 0.2592592593$, $\lambda_T^{(0)} = \frac{8}{45\alpha^2} = 0.1316180073$, $\gamma^{(0)} = 0.0837685829$.

---

## 4. Exact $O(1/N)$ $\mathrm{Sp}(2N)$ Formalism and Implementation (`calc_1overN.c`)

Following Veillette, Sheehy, and Radzihovsky (2007), the $2N$-flavor $\mathrm{Sp}(2N)$ effective action in imaginary time (coupled to a static external scalar potential $A_0(\mathbf{x}) = A_q e^{i q z} + A_q^* e^{-i q z}$ or static transverse vector potential $\mathbf{A}(\mathbf{x}) = A_q e^{i q z}\hat{\mathbf{e}}_\perp + \text{c.c.}$) takes the form
$$S_{\text{eff}}[b, A] = N\left[S_0[b, A] + \frac{1}{N} S_1[b, A] + O\!\left(\frac{1}{N^2}\right)\right], \qquad S_1[b, A] = \frac{1}{2}\operatorname{Tr}\ln \mathcal{M}[b, A],$$
where $b(\mathbf{x}, \tau)$ is the complex pairing Hubbard–Stratonovich field and $\mathcal{M}[b, A]$ is the $2\times 2$ Nambu–particle–particle fluctuation operator (with momentum $K$, bosonic Matsubara frequency $W$, and pairing basis $\tau_0 = -\sigma_1$, $\tau_1 = \sigma_2$).

Expanding around the uniform $N = \infty$ saddle point $\Delta_0$ with $\Delta = \Delta_0 + \delta\Delta_1/N$, where $\delta\Delta_1 = -(\partial_\Delta f_1)/M_{11}(0,0)$ solves the $O(1/N)$ gap equation (here $f_1 = S_1/(\beta V)$ is the renormalized $O(1/N)$ free-energy density), the static response function $\chi(q) = \chi_0(q) + \chi^{(1)}(q)/N + O(1/N^2)$ splits cleanly into a **direct fluctuation piece** and an **exact 1PR tadpole (gap-shift) piece**:
$$\chi^{(1)}(q) = \chi_{\text{dir}}^{(1)}(q) + \delta\Delta_1 \left.\frac{\partial \chi_0(q; \Delta, r_0)}{\partial \Delta}\right|_{r_0\text{ fixed}},$$
where for the longitudinal channel the linear saddle-point response to $A_0$ is $V_L = \sigma_3 - r_0(q)\sigma_1$ with $r_0(q) = -I_{n1}(q)/I_{11}(q)$ (at $q = 0$ unitarity, $r_0(0) = -\alpha$; away from unitarity, $I_{11}$ includes the exact renormalized scattering-length term $-a^{-1}/(2\pi)$ since $\int\frac{d^3k}{(2\pi)^3}(2/k^2 - 1/E_k) = +a^{-1}/(2\pi)$). By the exact 1PR tadpole identity, the second-order RPA gap shift $\Delta_0^{(2)}(q) = -\frac{1}{M_{11}(0,0)}\partial_\Delta \chi_0|_{r_0}$ couples to $\partial_\Delta f_1 = -M_{11}(0,0)\delta\Delta_1$ to give $\Delta_0^{(2)}\partial_\Delta f_1 = \delta\Delta_1\,\partial_\Delta \chi_0|_{r_0}$ exactly.

For the transverse channel, $r_0 = 0$ by parity and the paramagnetic vertex is $\mathbf{V}_T = -p_\perp \sigma_0$. The diamagnetic vertex $+\frac{1}{2}|\mathbf{A}(\mathbf{x})|^2\sigma_3 = |A_q|^2\sigma_3 + \text{(oscillatory } 2q\text{)}$ is strictly uniform ($q = 0$) at quadratic order in $|A_q|^2$: shifting $\mu \to \mu - |A_q|^2$ contributes $-\partial_\mu f_1 = +n_1$ (the $O(1/N)$ density) to the total response $G_\perp^{(1)}(0, q)$, which cancels identically against $-n_1$ in $\chi_T^{(1)}(q) = G_\perp^{(1)}(0, q) - n_1$ (leaving $P(0) = \chi_T^{(1)}(0) = 0$ by Galilean invariance and $n_s^{(1)}(0) = n_1$).

In the direct term, expanding $\frac{1}{2}\operatorname{Tr}\ln\mathcal{M}[A_q]$ to order $|A_q|^2$ yields
$$\chi_{\text{dir}}^{(1)}(q) = \int \frac{d^3 K}{(2\pi)^3}\int_0^\infty \frac{dW}{\pi}\,\operatorname{Re}\left\{\operatorname{Tr}\!\left[M_0^{-1}(K, iW) B(K, iW; q) - M_0^{-1}(K, iW) T_{01}(K, iW; q) M_0^{-1}(K+q\hat z, iW) T_{21}(K, iW; q)\right] - \text{(UV ref.)}\right\},$$
where $T_{01}$ maps pair momentum $K \to K + q\hat z$ (row index at $K$, column index at $K + q\hat z$) and $T_{21} = \sigma_3 T_{01}^T \sigma_3$ by exact charge-conjugation / particle-hole symmetry (with `invM1 = M_0(K)^{-1}` multiplying `T_{01}` on the left and `invM2 = M_0(K+q\hat z)^{-1}` multiplying `T_{21}` on the left, matching lines 865 and 877 of `calc_1overN.c`). Key algorithmic ingredients in `calc_1overN.c`:

1. **Exact Matsubara evaluation (`I3_val`, `I4_val`):** All internal fermionic Matsubara sums over triangle (`T`) and box (`B`) diagrams are evaluated analytically by contour integration using real $2\times 2$ Nambu spectral projectors $P_\pm(\mathbf{p})$ and $p_y \to -p_y$ reflection symmetry ($\phi \in [0, \pi]$).
2. **Exact UV regularization & subtraction:**
   - *Transverse channel ($\mathbf{A} \parallel \hat x$ and $\mathbf{A} \parallel \hat y$ merged in one pass):* Causal particle-particle reference subtraction $A_+(K, iW)$ with exact $T_+, B_+$ counterterms cancels the $O(1/K^2)$ and $O(1/K^4)$ UV tails pointwise; averaging $\frac{1}{2}(\chi_{Tx} + \chi_{Ty})$ preserves rotational symmetry and confirms $T(\mathbf{A}\parallel \hat y) \equiv 0$ identically by $p_y \to -p_y$.
   - *Longitudinal channel:* Because $P_+ V_L P_- \neq 0$, a pure causal $A_+$ subtraction misses eigenstate-rotation terms. We instead subtract the exact free two-body reference propagator $A_{\text{ref}}(K, iW; \mu_{\text{ref}}) = -\frac{a^{-1}}{4\pi} + \frac{1}{4\pi}\sqrt{\frac{K^2}{4} - 2\mu_{\text{ref}} - iW}$ with exact analytical `J2_ana`, `J3_1_ana`, and 16-point Gauss–Legendre Feynman-parameter `J3_2` vertices ($\mu_{\text{ref}} = -0.5$ for $K < 4$, and $\mu_{\text{ref}} = \mu$ for $K \ge 4$ or $\mu < 0$).
3. **Smooth two-center fermion grid and 3-panel $(K, W)$ quadrature:** For $K > 2$, a smooth partition of unity $w_1 = p_2^4/(p_1^4 + p_2^4)$ resolves both Fermi spheres $|\mathbf{p}| \approx k_F$ and $|\mathbf{p} - \mathbf{K}| \approx k_F$. The pair momentum $K$ uses three Gauss–Legendre panels: $[0, 0.5]$ (resolving the Goldstone IR region $K \sim q$), $[0.5, 5.0]$, and $[5.0, K_{\max}]$ (mapped via $1/K$). The pair frequency $W$ uses two panels: $[0, s_c]$ and $[s_c, \infty)$ (mapped via $s = \sqrt{s_c/W}$), with $s_c = \max(1, K^2/4 + 2|\mu|)$ for $\mu > 0$ (and Bogoliubov scaling $s_c = \max(0.05, K^2/4 + 0.6 K)$ for $\mu < 0$), and $2 n_W$ nodes on $K \ge 5.0$. A separate high-resolution 1D grid (`np1d`, `nct1d`) computes $M_0(K, iW)$ and $\chi_0(q)$.
4. **Shifted-grid $O(1/N)$ thermodynamics (`eval_f1_thermo`):** Evaluates $f_1$, $\partial_\mu f_1|_\Delta$ (backward difference $h = 0.002$), and $\partial_\Delta f_1|_\mu$ (forward difference $h = 0.002$, avoiding the $\Delta < \Delta_0$ Thouless instability) on a single-center shifted $M_0$ grid at $K_{\max} = 40$; convergence up to $K_{\max} = 120$ is independently checked in `verify_bloch_and_df1.py`.

---

## 5. Validation Suite

1. **Exact EFT & Son–Wingate SymPy verification (`verify_sw_and_eft.py`, < 1 s):**
   - Exact symbolic proof of $c_3 = -\frac{2d}{d-1} c_2$ ($-3 c_2$ at $d = 3$) vs SW Eq. (114) ($-9 c_2$).
   - Exact MV $\leftrightarrow$ SW($k = -3$) match of $-q^2/\chi(i\Omega, q)$ at $O(q^2\Omega^2)$ and $O(q^4\Omega^0)$ (NNLO residual $-12(c_2^{\text{MV}})^2/(125 c_0^3)$ at $O(q^2\Omega^4)$).
   - Dynamic $N = \infty$ RPA extraction of $c_2^{\text{MV}}$ to $0.48\%$ at $\Omega = 0.15$ ($\chi^{(0)}(0.2, 0) = +1.60\times 10^{-10}$).
2. **Exact periodic 5-harmonic Nambu–Bloch test including full `invM1`/`invM2` contraction (`verify_bloch_and_df1.py`, Check 3):**
   - At $q = 0.2$, $\mathbf{K} = (0.7, 0, 0.9)$, $W = 1.3$, comparing finite differences of a periodic 10$\times$10 ($N_h = 2$, zero boundary error) Nambu–Bloch matrix against the exact `I3_val`/`I4_val` kernels and the full contraction $\operatorname{Tr}[M_0(K)^{-1} T_{01} M_0(K+q)^{-1} T_{21}]$ gives:
     - `mode=0` ($\mathbf{A}\parallel\hat x$): $\max|T_{01} - T_{\text{tb}}| = 7.31\times 10^{-10}$, $\max|B/2 - B_{\text{tb}}| = 4.89\times 10^{-8}$, $\max|T_{01} - \sigma_3 T_{10}^T \sigma_3| = 1.55\times 10^{-13}$, contraction err (right/swapped) $= 2.56\times 10^{-10} / 8.05\times 10^{-6}$.
     - `mode=1` ($\mathbf{A}\parallel\hat y$): $\max|T_{01} - T_{\text{tb}}| = 2.37\times 10^{-11}$, $\max|B/2 - B_{\text{tb}}| = 3.93\times 10^{-8}$, $\max|T_{01} - \sigma_3 T_{10}^T \sigma_3| = 1.55\times 10^{-13}$, contraction err (right/swapped) $= 9.33\times 10^{-14} / 1.44\times 10^{-8}$.
     - `mode=2` (longitudinal): $\max|T_{01} + T_{\text{tb}}| = 7.13\times 10^{-8}$, $\max|B/2 - B_{\text{tb}}| = 1.72\times 10^{-7}$, $\max|T_{01} - \sigma_3 T_{10}^T \sigma_3| = 1.55\times 10^{-13}$, contraction err (right/swapped) $= 4.94\times 10^{-8} / 5.62\times 10^{-7}$.
3. **Exact $O(1/N)$ thermodynamics vs VSR (2007) and $K_{\max}$ convergence (`verify_bloch_and_df1.py`, Check 1, $80\times 80\times 40$ grid):**
   - $K_{\max} = 40$: $f_1 = -0.0668671$, $\partial_\mu f_1 / n_0 = -0.54393$, $\partial_\Delta f_1 / n_0 = -0.21683$, $\delta\Delta_1 = +0.33980$, Euler error $0.207\%$.
   - $K_{\max} = 60$: $f_1 = -0.0668876$, $\partial_\mu f_1 / n_0 = -0.54272$, $\partial_\Delta f_1 / n_0 = -0.21724$, $\delta\Delta_1 = +0.34044$, Euler error $0.084\%$.
   - $K_{\max} = 80$: $f_1 = -0.0669057$, $\partial_\mu f_1 / n_0 = -0.54384$, $\partial_\Delta f_1 / n_0 = -0.21603$, $\delta\Delta_1 = +0.33855$, Euler error $0.021\%$.
   - $K_{\max} = 120$: $f_1 = -0.0669091$, $\partial_\mu f_1 / n_0 = -0.54146$, $\partial_\Delta f_1 / n_0 = -0.21793$, $\delta\Delta_1 = +0.34153$, Euler error $0.005\%$.
   *(Compare VSR (2007) Eqs. (3.35)–(3.36): $-0.542$, $-0.216$, and Eq. (1.4) $\xi^{(1)} = -0.312$ vs our $-0.3128$. `G3` reports $+0.336613$ and `G4` reports $+0.340279$, spanning $\delta\Delta_1 = +0.339 \pm 0.003$.)*
4. **Exact $q = 0$ Ward identities at unitarity (`uni_g1b.log`–`uni_g4.log`):**
   - Transverse $P(0)$ (must vanish by Galilean invariance / $n_n(T=0) = 0$): $+7.12\times 10^{-7}$ (`G1B`) $\to$ $-2.90\times 10^{-8}$ (`G2`) $\to$ $-4.53\times 10^{-9}$ (`G3`) $\to$ $+3.26\times 10^{-9}$ (`G4`), with $P_y(0) \sim 10^{-14}$–$10^{-16}$.
   - Longitudinal compressibility sum rule $\chi^{(1)}(0) = -\frac{15}{4}c_0^{(1)} = -0.250766$: $-0.250663$ (`G1B`, $0.053\%$) $\to$ $-0.250296$ (`G2`, $0.200\%$) $\to$ $-0.250906$ (`G3`, $0.056\%$) $\to$ $-0.250676$ (`G4`, $0.035\%$).
5. **BEC and BCS crossover controls (`bec_fine.log`, `bcs_fine.log`):**
   - **BEC4_fine** ($\mu = -2.0$, $a^{-1} = 2.08$, $1/(k_F a) = +1.3992$, $\Delta = 1.7183$, $n_0 = 0.110955$, $f_1 = -0.016798$, exact $n_1/n_0 = +1.74956$): $r_0 = -5.485164$ (exact $-\partial\Delta/\partial\mu = -5.485188$), $\chi_0(0) = -0.696810$, $P(0) = -7.44\times 10^{-10}$, $\chi^{(1)}(0) = -1.040827$ vs exact $+\partial^2 f_1/\partial\mu^2 = -1.041953$ (**$0.11\%$ match** despite $43\%$ dir+gap cancellation and $r_0^2 = 30$). The longitudinal momentum dependence is completely smooth: $(\chi^{(1)}(q) - \chi^{(1)}(0))/q^2 = +0.2505$ ($q=0.05$) and $+0.2475$ ($q=0.10$) (direct part $+0.9867$, $+0.9800$). Transverse response is strongly suppressed: $\lambda_T^{(0)}(q=0.05) = 0.01218$ ($10.8\times$ smaller than unitarity), $\lambda_T^{(1)} = +0.02222$, and $\lambda_T^{\text{resum}} = 0.02026$ ($6.4\times$ smaller than unitarity), with smooth $\chi_T^{(1)}/q^2 = -0.0018109$ ($q=0.05$) and $-0.0018045$ ($q=0.10$).
   - **BCS3_fine** ($\mu = 1.0$, $a^{-1} = -1.0$, $1/(k_F a) = -0.6699$, $\Delta = 0.3626$, $n_0 = 0.112360$, $f_1 = -0.019323$, exact $n_1/n_0 = +0.49872$): $P(0) = +2.50\times 10^{-6}$, $\chi^{(1)}(0) = -0.102653$ vs exact $-0.105606$ (**$2.80\%$**). Because $\Delta/E_F = 0.325$ produces a much sharper Fermi surface than unitarity ($\Delta/E_F = 0.686$), the 3D momentum grid converges more slowly here, so `BCS3_fine` serves solely as a qualitative control confirming $\lambda_T \sim O(1)$ ($59\times$ larger than `BEC4_fine`, $\lambda_T^{(0)} = 1.2845$, $\lambda_T^{(1)} = -0.1433$, $\lambda_T^{\text{resum}} = 1.1889$) and strongly negative $\gamma$.

---

## 6. Unitary Convergence Tables, Error Budget, and Physical Discussion

### 6.1 Grid and cutoff convergence (`G4` strictly beyond relied-upon `G3`)

Configurations `(np1, np2, nct, nphi; np1d, nct1d; nKir, nKmid, nKhi, nW, nctK; Kmax)` (all with `ps = 3.0`, `Kir = 0.5`, `Kmid = 5.0`, `mu = 1.0`, `inv_a = 0.0`):
- **`G1B`:** `(14, 14, 10, 6; 80, 40; 6, 10, 6, 12, 4; 40.0)`
- **`G2`:** `(16, 16, 12, 8; 80, 40; 6, 12, 8, 14, 4; 40.0)` (also includes $q = 0.15, 0.30$; 2 parallel shards merged into `data/uni_g2.log`)
- **`G3` (relied-upon):** `(20, 20, 14, 10; 96, 48; 6, 14, 10, 16, 4; 60.0)` (4 parallel shards merged into `data/uni_g3.log`)
- **`G4` (one full step beyond `G3` in every parameter):** `(22, 22, 16, 11; 112, 56; 7, 15, 11, 18, 5; 80.0)` (4 parallel shards merged into `data/uni_g4.log`)

**Extrapolated $q \to 0$ values (linear fit in $q^2$ over $q \le 0.20$):**

| Grid | $P(0)$ | $|\chi^{(1)}(0)\text{ err}|$ | $\delta\Delta_1$ | $c_1^{\text{MV},(1)}$ | $c_2^{\text{MV},(1)}$ | $\lambda_{\text{vW}}^{(1)}$ | $\lambda_T^{(1)}$ | $\gamma^{(1)}$ | $\gamma_{\text{strict}}(1)$ | $\gamma_{\text{resum}}(1)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `G1B` | $+7.12\times 10^{-7}$ | $0.053\%$ | $+0.33761$ | $-0.008544$ | $-0.002624$ | $-0.06162$ | $-0.00483$ | $-0.05518$ | $+0.02859$ | $+0.05302$ |
| `G2` | $-2.90\times 10^{-8}$ | $0.200\%$ | $+0.33761$ | $-0.008460$ | $-0.002698$ | $-0.06304$ | $-0.00200$ | $-0.06037$ | $+0.02340$ | $+0.05013$ |
| `G3` | $-4.53\times 10^{-9}$ | $0.056\%$ | $+0.33661$ | $-0.008536$ | $-0.002700$ | $-0.06173$ | $-0.00191$ | $-0.05918$ | $+0.02459$ | $+0.05079$ |
| `G4` | $+3.26\times 10^{-9}$ | $0.035\%$ | $+0.34028$ | $-0.008471$ | $-0.002689$ | $-0.06283$ | $-0.00232$ | $-0.05974$ | $+0.02403$ | $+0.05048$ |

**Direct (gap-shift-independent) comparison at matched $q = 0.05, 0.10, 0.20$ (`G3` vs `G4`):**

| $q$ | `G3` $P/q^2$ | `G4` $P/q^2$ | rel. diff. | `G3` $\text{dir}_L/q^2$ | `G4` $\text{dir}_L/q^2$ | rel. diff. |
|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $-0.0108699$ | $-0.0108674$ | $0.023\%$ | $+0.0311880$ | $+0.0312112$ | $0.074\%$ |
| $0.10$ | $-0.0108472$ | $-0.0108470$ | $0.0015\%$ | $+0.0310763$ | $+0.0311011$ | $0.080\%$ |
| $0.20$ | $-0.0107656$ | $-0.0107656$ | $0.0007\%$ | $+0.0306853$ | $+0.0307041$ | $0.061\%$ |

*(Using the common `verify_bloch_and_df1.py` `Kmax=120` gap shift $\delta\Delta_1 = +0.341531$, `G3` and `G4` agree to **$0.15\%$** in $c_1^{(1)}$ [$-0.008433$ vs $-0.008445$], **$0.02\%$** in $c_2^{(1)}$ [$-0.002687$ vs $-0.002686$], **$0.33\%$** in $\lambda_{\text{vW}}^{(1)}$ [$-0.06348$ vs $-0.06327$], **$0.88\%$** in $\lambda_T^{(1)}$ [$-0.00243$ vs $-0.00245$], **$0.39\%$** in $\gamma^{(1)}$ [$-0.06024$ vs $-0.06001$], and **$0.26\%$** in $\gamma_{\text{resum}}$ [$+0.05020$ vs $+0.05033$].)*

### 6.2 Momentum-extrapolation and $\delta\Delta_1$ sensitivity

| Fit model / $\delta\Delta_1$ test (`verify_bloch_and_df1.py` $80\times 80\times 40$) | $c_1^{\text{MV},(1)}$ | $c_2^{\text{MV},(1)}$ | $\lambda_{\text{vW}}^{(1)}$ | $\lambda_T^{(1)}$ | $\gamma^{(1)}$ | $\gamma_{\text{resum}}(1)$ |
|---|---:|---:|---:|---:|---:|---:|
| `G2`, $q \le 0.20$, $a_0 + a_2 q^2$ | $-0.008460$ | $-0.002698$ | $-0.06304$ | $-0.00200$ | $-0.06037$ | $+0.05013$ |
| `G2`, $q \le 0.15$, $a_0 + a_2 q^2$ | $-0.008463$ | $-0.002699$ | $-0.06299$ | $-0.00197$ | $-0.06037$ | $+0.05013$ |
| `G2`, $q \le 0.30$, $a_0 + a_2 q^2$ | $-0.008453$ | $-0.002697$ | $-0.06316$ | $-0.00204$ | $-0.06044$ | $+0.05009$ |
| `G2`, $q \le 0.30$, $a_0 + a_2 q^2 + a_4 q^4$ | $-0.008463$ | $-0.002699$ | $-0.06299$ | $-0.00197$ | $-0.06035$ | $+0.05014$ |
| `G2`, $q \le 0.30$, $a_0 + a_2 q^2 + a_L q^2 \ln q$ | $-0.008468$ | $-0.002700$ | $-0.06290$ | $-0.00194$ | $-0.06032$ | $+0.05016$ |
| `G3`, $q \le 0.20$, $a_0 + a_2 q^2$ | $-0.008536$ | $-0.002700$ | $-0.06173$ | $-0.00191$ | $-0.05918$ | $+0.05079$ |
| `G3`, $q \le 0.20$, $a_0 + a_2 q^2 + a_4 q^4$ | $-0.008541$ | $-0.002701$ | $-0.06165$ | $-0.00189$ | $-0.05913$ | $+0.05082$ |
| `G3`, $q \le 0.10$, $a_0 + a_2 q^2$ | $-0.008540$ | $-0.002701$ | $-0.06166$ | $-0.00189$ | $-0.05913$ | $+0.05082$ |
| `G3`, $\delta\Delta_1 = 0.339800$ (`Kmax=40`) | $-0.008469$ | $-0.002691$ | $-0.06286$ | $-0.00225$ | $-0.05987$ | $+0.05040$ |
| `G3`, $\delta\Delta_1 = 0.340445$ (`Kmax=60`) | $-0.008455$ | $-0.002690$ | $-0.06309$ | $-0.00231$ | $-0.06001$ | $+0.05033$ |
| `G3`, $\delta\Delta_1 = 0.338552$ (`Kmax=80`) | $-0.008495$ | $-0.002695$ | $-0.06242$ | $-0.00212$ | $-0.05960$ | $+0.05055$ |
| `G3`, $\delta\Delta_1 = 0.341531$ (`Kmax=120`) | $-0.008433$ | $-0.002687$ | $-0.06348$ | $-0.00243$ | $-0.06024$ | $+0.05020$ |
| `G4`, $\delta\Delta_1 = 0.341531$ (`Kmax=120`) | $-0.008445$ | $-0.002686$ | $-0.06327$ | $-0.00245$ | $-0.06001$ | $+0.05033$ |

The dominant numerical uncertainty in the $O(1/N)$ coefficients is **not** the 4D quadrature or $q \to 0$ fit ($\lesssim 0.1\%$), but the $\sim 1\%$ forward-difference / `Kmax` uncertainty on $\delta\Delta_1 \in [0.3366, 0.3415]$, yielding the conservative numerical error bars summarized in Section 1: $c_1^{\text{MV},(1)} = -0.00854 \pm 0.00012$, $c_2^{\text{MV},(1)} = -0.00270 \pm 0.00002$, $\lambda_{\text{vW}}^{(1)} = -0.0617 \pm 0.0022$, $\lambda_T^{(1)} = -0.0019 \pm 0.0006$, $\gamma^{(1)} = -0.0592 \pm 0.0012$. (By contrast, the **physical** truncation error from omitted $O(1/N^2)$ terms at $N = 1$ is $O(1)$ and dominates overwhelmingly.)

### 6.3 Comparison with prior literature and physical implications

| Method / Source | $c_0$ | $c_1^{\text{MV}}$ | $c_2^{\text{MV}}$ | $\lambda_{\text{vW}}$ | $\lambda_T$ | $\gamma$ |
|---|---:|---:|---:|---:|---:|---:|
| $N = \infty$ BCS/RPA (exact) | $0.0842$ | $-0.01535$ | $-0.00346$ | $0.2593$ | $0.1316$ | $+0.0838$ |
| **This work: $O(1/N)$ strict ($N=1$)** | **$0.1511$** | **$-0.02388$** | **$-0.00616$** | **$0.1975$** | **$0.1297$** | **$+0.0246$** |
| **This work: $O(1/N)$ resummed ($N=1$)** | **$0.1511$** | **$-0.02388$** | **$-0.00616$** | **$0.2249$** | **$0.1306$** | **$+0.0508$** |
| **This work: $O(1/N)$ + exp. $c_0 = 0.168$** | $0.168$ | $-0.02388$ | $-0.00616$ | $0.2022$ | $0.1174$ | $+0.0457$ |
| RS (2009) NLO $\epsilon$-expansion (Eqs. (52)–(53)) | $0.1166$ | $-0.0146$ | $0$ ($O(\epsilon^2)$) | $0.1778$ | $0$ | $+0.178$ (or $+0.25$ via Eq. (44)) |
| Beane et al. (2025) trap DMC fit | $0.143(3)$ | $-0.011(1)$ | unknown | $0.109(10)$ | unknown | unknown |
| Biss et al. (2022), $T \approx 0.13 T_F$, finite $q$ | — | — | — | — | — | $\approx -0.085(8)$ (thermal/fit bias) |

Notice the striking contrast between the two channels at $O(1/N)$:
- The dimensionless transverse stiffness $\lambda_T$ is **virtually invariant** ($0.1316 \to 0.1297$ strict / $0.1306$ resummed; only $-1.5\%$ shift), corresponding to Pippard pair size $\xi_p k_F = \sqrt{\frac{30}{\pi^2}\frac{3\lambda_T}{4\xi}}$ moving from $0.713$ ($N = \infty$) to $0.863$ ($N = 1$ resummed, $\xi = 0.400$).
- The von Weizsäcker stiffness $\lambda_{\text{vW}}$ accounts for **~96%** of $\gamma^{(1)}$, dropping by $24\%$ ($0.2593 \to 0.1975$ strict / $0.2249$ resummed). Together with the tension between $c_1^{\text{MV}}(N=1) = -0.0239$ (and RS's $-0.0209$ cited in MV Eq. (5.8)) and the trap DMC fit $c_1 = -0.011(1)$ of Beane et al. (2025), this sharpens the physical stake: if $\lambda_{\text{vW}}$ drops to $\sim 0.11$–$0.14$ (near the free-fermion value $1/9 = 0.111$) while $\lambda_T$ stays locked near $\approx 0.13$, the exact identity $\gamma = \lambda_{\text{vW}} - \frac{4}{3}\lambda_T$ tips **negative** ($\gamma < 0$). Resolving PC-004077 conclusively therefore centers on computing $O(1/N^2)$ corrections, direct QMC evaluation of $\chi_T(q)$ (or dynamic $-q^2/\chi(i\Omega, q)$), or narrow low-$q$, ultra-low-$T$ Bragg spectroscopy.

---

## 7. Exact Reproduction Commands

All runs use a single CPU core (`< 100 MB` RAM) with BLAS/OpenMP threads pinned to 1.

```bash
export TMPDIR=$PWD/.tmp/p-004077 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$TMPDIR"

# 1. Exact SymPy proof of SW factor-of-3/2 error & N=inf dynamic RPA check (~1 s)
python3 submission/PC-004077/verify_sw_and_eft.py

# 2. Exact periodic Bloch test (incl. invM1/invM2 contraction), Kmax=40..120 thermo, BEC4/BCS3 chi^(1)(0) (~45 s)
python3 submission/PC-004077/verify_bloch_and_df1.py

# 3. Parse all committed logs & regenerate data/results.json (< 1 s)
python3 submission/PC-004077/analyze_results.py

# 4. Compile fixed C solver (zero warnings expected) and reproduce exact committed logs
gcc -O3 -Wall -march=native -o "$TMPDIR/calc_1overN" submission/PC-004077/calc_1overN.c -lm

# Unitary G1B (~3.7 min), G2 (2 shards merged into uni_g2.log, ~7.8 min each):
"$TMPDIR/calc_1overN" run 14 14 10 6 6 10 6 12 4 40.0 1.0 0.0 0 0.0,0.05,0.10,0.20 3.0 80 40
"$TMPDIR/calc_1overN" run 16 16 12 8 6 12 8 14 4 40.0 1.0 0.0 0 0.0,0.05,0.10 3.0 80 40
"$TMPDIR/calc_1overN" run 16 16 12 8 6 12 8 14 4 40.0 1.0 0.0 0 0.15,0.20,0.30 3.0 80 40

# Unitary G3 (4 shards merged into uni_g3.log, ~4.5-7.6 min each):
for q in 0.0 0.05 0.10 0.20; do
  "$TMPDIR/calc_1overN" run 20 20 14 10 6 14 10 16 4 60.0 1.0 0.0 0 "$q" 3.0 96 48
done

# Unitary G4 (4 shards merged into uni_g4.log, ~7.6-13.4 min each):
for q in 0.0 0.05 0.10 0.20; do
  "$TMPDIR/calc_1overN" run 22 22 16 11 7 15 11 18 5 80.0 1.0 0.0 0 "$q" 3.0 112 56
done

# BEC4_fine (2 shards merged into bec_fine.log, ~7.2-9.8 min) & BCS3_fine (~12.2 min):
"$TMPDIR/calc_1overN" run 18 18 14 10 6 12 8 20 4 40.0 -2.0 2.08 0 0.0,0.05 3.0 96 48
"$TMPDIR/calc_1overN" run 18 18 14 10 6 12 8 20 4 40.0 -2.0 2.08 0 0.10 3.0 96 48
"$TMPDIR/calc_1overN" run 22 22 16 10 6 14 8 18 4 40.0 1.0 -1.0 0 0.0,0.05 3.0 96 48
```
