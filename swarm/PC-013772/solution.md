# Discriminating Pion and Light-Scalar EFTs in Eight-Flavor SU(3) (PC-013772)

## 1. Verdict, Scope, and Literature Status (through December 2026)

**Verdict: `partial`.**

We perform a head-to-head analytical and numerical comparison of the leading-order (and NLO-$l_a$) dilaton effective field theory (dEFT with general potential $V_\Delta$ and dChPT with $\Delta = 4$), mass-deformed CFT (mdCFT), and the generalized linear sigma EFT (LSM, both with $a_0$ decoupled and with dynamical $a_0$) on published $SU(3)$, $N_f = 8$ lattice data from the LSD Collaboration (nHYP-smeared staggered fermions) and cross-action HISQ data from the LatKMI Collaboration.

Why this is `partial` rather than `result`:
1. **No published lattice pion form-factor data exist for $N_f = 8$ $SU(3)$** through December 2026 (neither vector $F_V^\pi(q^2)$ nor scalar $F_S^\pi(q^2)$). In particular, the latest LatKMI vector-channel paper (`arXiv:2609.35371`) reports the Peskin–Takeuchi $S$ parameter, $L_{10}^r(M_\rho)$, and KSRF estimates of $g_{\rho\pi\pi}$, with no $N_f=8$ lattice form-factor data (only 1 passing citation to the axial vector form factor of $\pi \to e\nu\gamma$ in `section/fourier.tex:82`).
2. **No published lattice $I = 0$ $\pi\pi$ scattering data** exist for $N_f = 8$ $SU(3)$, which is where dEFT and LSM-O3 disagree by a factor of $\sim 3.8\text{--}8.5$.
3. **$\Delta < 4$ ($V_\Delta$) vs $\Delta = 4$ (dChPT) is not decisively resolved** on the available data: $V_\Delta$ is preferred by $\Delta\chi^2 = 5.56\text{--}7.02$ ($2.36\sigma\text{--}2.65\sigma$) on LSD datasets, whereas on LatKMI HISQ data $\Delta$ drifts toward $4$ as the mass window expands and dChPT has lower AIC for $m_f \le 0.040$ and $m_f \le 0.060$.
4. **All fits are at a single lattice spacing per collaboration** (nHYP-staggered for LSD, $\beta = 3.8$ HISQ for LatKMI), omit published cross-observable covariances (not publicly available because Zenodo API requests for records `8007955` and `17966696` returned HTTP 403 and were not bypassed), and rely on tree-level truncations (apart from the single NLO counterterm $l_a$ in $I=2$ scattering) in a regime where $N_f M_\pi^2 / (4\pi F_\pi)^2 \in [0.71, 0.93]$.

### Main New Results Established Here
1. **Exact parameter-free sum rule in the generalized LSM (`arXiv:1809.02624`)**: For $D \le 4$ at $\alpha = 1$ and all $N_f > 4$, $Y(m) \equiv M_\sigma^2(1 - F_S/F) = m_\sigma^2 + 4 B f m / F$ (with $F = \sqrt{N_f/2}\,F_\pi = 2 F_\pi$ for $N_f = 8$) is independent of all eight higher-order couplings $c_2, \dots, c_9$, independent of $m_a$, and independent of $M_\pi$ (insulating it from staggered $\pi_5$-vs-$\pi_{ij}$ taste splitting). Testing it on LSD Tables IX and VIII yields $m_\sigma^2 = -0.00359(181)$ ($\Delta\chi^2 = 3.96$ against $m_\sigma^2 \ge 0$) and $-0.00358(168)$ ($2.13\sigma$ negative, $\Delta\chi^2 = 4.53$), respectively.
2. **Correction of a factor-of-2 typo in `arXiv:1809.02624` Eq. (19) [`\label{eq:SB4}`] for $M_a^2$**: Substituting the vacuum condition Eq. (16) [`\label{eq:SB1}`] into Eq. (8) [`\label{eq:LO3}`] introduced an extraneous $+\mathrm{rhs}_{\mathrm{SB1}}$ term in Eq. (19), violating exact $O(2N_f^2)$ symmetry at $m_a = 0, c_{2..9} = 0$. In 39-point LSD fits with dynamical $a_0$, the typo leaves $\chi^2 = 145.60/27$ invariant by shifting $m_a^2/f^2$ downward by exactly $\lambda/2 = 3.51$ (`12.68` corrected vs `9.17` typo, a 38% shift).
3. **Correction of a factor-of-2 typo in `arXiv:2106.13534` Eq. (`eq:rpp`) for $M_\pi r^{I=2}$**: While the paper's $s$-wave partial wave Eq. (`eq:i2l0amp`) is exact, expanding it to $O(k^2)$ gives numerator $1 + 2\frac{(y-2)f_\pi^2 M_\pi^2}{f_d^2 M_d^2} + \frac{(y-2)^2 f_\pi^2 M_\pi^4}{f_d^2 M_d^4}$ in the second term of $M_\pi r^{I=2}$, whereas published Eq. (`eq:rpp`) drops a factor of 2 on both dilaton terms (printing $1 + \frac{(y-2)f_\pi^2 M_\pi^2}{f_d^2 M_d^2} + \frac{(y-2)^2 f_\pi^2 M_\pi^4}{2 f_d^2 M_d^4}$). All fits here use the exact `eq:i2l0amp`, so fit $\chi^2$ and parameters are unaffected; predicted $M_\pi r^{I=2}$ shifts by $+0.064$ to $+0.073$ ($+0.7\%\text{--}0.8\%$).
4. **Documentation of a digit typo in `arXiv:2306.06095` Tables VIII and IX**: At $m_q = 0.00500$, $\widehat{F}_{a_{0,1}}$ is printed as `0.1480(27)` / `0.1480(36)` in lines 1361 and 1698 of `main.tex`, whereas the commented-out table lines 1386 and 1721 have `0.01480(27)` / `0.01480(36)`, matching the monotonic sequence `0.00691, 0.00944, 0.01480, 0.01829, 0.02047`.
5. **First head-to-head global fit** comparing dEFT ($V_\Delta$, LO and NLO+$l_a$), dChPT ($\Delta = 4$, LO and NLO+$l_a$), mdCFT, and generalized LSM (up to $\mathcal{O}_1\text{--}\mathcal{O}_9$, $+g_6\sigma^6/6$, free $\kappa_S$, and dynamical $a_0$) across:
   - **LSD-29**: 20 points from `arXiv:2306.06095` Table IX plus **all 9 finite-$k^2$ $I=2$ scattering ensembles** from `arXiv:2106.13534` Table II using the exact tree-level $s$-wave partial wave $t_0(k^2)$ (improving over $k^2 = 0$ by $\Delta\chi^2 = -7.15$ for $V_\Delta$ and $-7.11$ for dChPT).
   - **LSD-39**: LSD-29 plus $M_{a_0}, \widehat{F}_{a_0}$ (10 points) with corrected dynamical-$a_0$ LSM (polar and Cartesian amplitudes verified identical in SymPy for $N_f = 6, 8, 10$).
   - **Cross-action LatKMI HISQ $N_f = 8$** (`arXiv:1610.07011` + `arXiv:2505.08658` v2, $m_f = 0.009\text{--}0.060$, $<5\%$ taste splitting per `tastebreaking.tex`).
6. **Diagnosis of why the generalized LSM fails on LSD**: The failure is dominated by $F_S$, worsens monotonically toward the *lightest* quark mass (pulls `-5.64` / `-37.7%` at $am = 0.00125$ vs `-1.62` / `-12.3%` at $am = 0.00889$ in 20-pt `Spec+FS`), and persists out-of-sample (15-pt spectrum-only fits predict $F_S$ $\chi^2 = 112.97$ for LSM-O3 SSB vs `3.21` for dEFT) and even without $F_S$ (`Spec+Scat9_24pt`: `48.19/16` LSM-O3 SSB vs `16.08/18` dEFT).
7. **FV-input diagnostic on LSD-29**: Plugging the measured finite-volume $M_\pi(L), F_\pi(L)$ from `arXiv:2106.13534` Table II directly into $t_0(k^2)$ exposes a $+5.79\sigma$ LO residual at `48^3x96, am=0.00750` ($\chi^2 = 39.81/23$ for $V_\Delta$ LO), fully healed by NLO $l_a = 0.415(85)$ (`15.72/22`; dChPT NLO `22.74/23`, $\Delta\chi^2 = 7.02$). Table IX's $\rho = 1.65\%$ systematic uncertainty absorbs this gap in infinite-volume fits.
8. **Tree-level $F_S^\pi(q^2)$ derivations and falsifiable predictions** for $M_\pi a^{I=0}$, $M_\pi r^{I=2}$, $\langle r^2\rangle_S^\pi M_\sigma^2$, $F_S^\pi(q^2)/M_\pi^2$, and $g_{\sigma\pi\pi}^{\text{on-shell}}$.

### Papers Opened and Cited
Only arXiv sources downloaded and inspected locally under `./.tmp/PC-013772/papers/` are cited:
- `arXiv:1610.07011` — LatKMI Collaboration, *Light flavor-singlet scalars and walking signals in $N_f=8$ QCD on the lattice*
- `arXiv:1807.08411` — LSD Collaboration, *Nonperturbative investigations of SU(3) gauge theory with eight dynamical flavors*
- `arXiv:1809.02624` — T. Appelquist et al. (LSD Collaboration), *Linear Sigma EFT for Nearly Conformal Gauge Theories*
- `arXiv:2003.00114` — M. Golterman, E. T. Neil, Y. Shamir, *Application of dilaton chiral perturbation theory to $N_f=8$, SU(3) spectral data*
- `arXiv:2009.13846` — M. Golterman, Y. Shamir, *Explorations beyond dilaton chiral perturbation theory in the eight-flavor SU(3) gauge theory*
- `arXiv:2106.13534` — LSD Collaboration, *Goldstone Boson Scattering with a Light Composite Scalar*
- `arXiv:2209.14867` — T. Appelquist, J. Ingoldby, M. Piai, *Dilaton Effective Field Theory*
- `arXiv:2305.03665` — LSD Collaboration, *Hidden Conformal Symmetry from the Lattice*
- `arXiv:2306.06095` — LSD Collaboration, *Light Scalar Meson and Decay Constant in SU(3) Gauge Theory with Eight Dynamical Flavors*
- `arXiv:2401.00267` — J. Ingoldby, *Hidden Conformal Symmetry from Eight Flavors*
- `arXiv:2407.15606` — M. Golterman, Y. Shamir, *Power counting of the pion-dilaton effective field theory*
- `arXiv:2505.08658` — LatKMI Collaboration (v2, Sep 2026), *A novel view of the flavor-singlet spectrum from multi-flavor QCD on the lattice*
- `arXiv:2512.16863` — T. Appelquist, J. Ingoldby, M. Piai (v3, Jul 2026), *Dilaton Effective Field Theory across the Conformal Edge*
- `arXiv:2609.35371` — Y. Aoki, T. Aoyama et al. (LatKMI Collaboration, Sep 2026), *The Peskin-Takeuchi $S$ parameter and vector meson decay constants in $N_f=8$ QCD*

---

## 2. Analytical Derivations (Verified Symbolically in SymPy for $N_f = 6, 8, 10$)

All identities below are checked exactly in `submission/PC-013772/derive_efts.py`.

### 2.1 Generalized Linear Sigma EFT (`arXiv:1809.02624`)

In the polar basis $M = U S$ with $S = \frac{F+\phi}{\sqrt{N_f}}\mathbb{1} + a_0^i T^i$, $\Tr(T^i T^j) = \delta^{ij}$, $\eta' = 0$, $V_0 = -\frac{m_\sigma^2}{4}\Tr(M^\dagger M) + \frac{m_\sigma^2 - m_a^2}{8f^2}(\Tr M^\dagger M)^2 + \frac{N_f m_a^2}{8f^2}\Tr[(M^\dagger M)^2]$, and $V_{\SB} = -\sum_{i=1}^9 \tilde c_i \mathcal{O}_i$ with $c$-normalizations of `arXiv:1809.02624` ($\tilde c_1 = f/\sqrt{N_f}$, $\chi = B m \mathbb{1}$, $F_\pi = \sqrt{2/N_f}\,F = F/2$ for $N_f = 8$):

- **Vacuum condition (`eq:SB1`, Eq. 16)**:
  $$\frac{m_\sigma^2}{2}\left(\frac{F^2}{f^2} - 1\right) = \mathrm{rhs}_{\mathrm{SB1}} \equiv 2Bm\frac{f}{F} + 6Bm(c_2+c_3)F + 2B^2m^2(4c_4+c_5+c_6+2c_7) + 2B^3m^3\frac{c_8+c_9}{F}.$$
- **Pion and $\sigma$ masses (`eq:SB2`, `eq:SB3`, Eqs. 17–18)**:
  $$M_\pi^2 = 2Bm\frac{f}{F} + 2Bm(c_2+c_3)F + 8B^2m^2(c_4+c_7) + 2B^3m^3\frac{c_8+c_9}{F},$$
  $$M_\sigma^2 = m_\sigma^2 + 6Bm\frac{f}{F} + 6Bm(c_2+c_3)F + 4B^2m^2(4c_4+c_5+c_6+2c_7) + 6B^3m^3\frac{c_8+c_9}{F}.$$
- **Factor-of-2 typo in `arXiv:1809.02624` Eq. (19) [`\label{eq:SB4}`] for $M_a^2$**:
  Equation (8) [`\label{eq:LO3}`] is correct: $M_a^2 = m_a^2 \frac{F^2}{f^2} + \frac{m_\sigma^2}{2}\left(\frac{F^2}{f^2} - 1\right) + \left.\partial_{a_0^i}^2 V_{\SB}\right|_0$. Substituting Eq. (16) [`\label{eq:SB1}`] requires adding $1 \times \mathrm{rhs}_{\mathrm{SB1}}$, **not** $2 \times \mathrm{rhs}_{\mathrm{SB1}}$. The published Eq. (19) contains an extraneous $+\mathrm{rhs}_{\mathrm{SB1}}$:
  $$M_a^{2,\text{pub}} = m_a^2\frac{F^2}{f^2} + 4Bm\frac{f}{F} + 8Bmc_2 F + 2B^2m^2(8c_4+c_5+c_6+2c_7) + 4B^3m^3\frac{c_8+c_9}{F}.$$
  At $m_a = 0, c_{2..9} = 0$, this gives $M_a^2 = 2 M_\pi^2$, violating the exact $O(2N_f^2)$ symmetry of $V_0 + V_{\SB}(\mathcal{O}_1)$ that forces $M_a^2 = M_\pi^2$. The **exact corrected Eq. (19)** is:
  $$M_a^{2,\text{corr}} = m_a^2\frac{F^2}{f^2} + 2Bm\frac{f}{F} + 2Bm(c_2 - 3c_3)F + 8B^2m^2 c_4 + 2B^3m^3\frac{c_8+c_9}{F}.$$
  Verified symbolically via both $\partial_{a_3}^2 V$ and $\partial_{a_S}^2 V$ in SymPy for $N_f = 6, 8, 10$, and via the $O(2N_f^2)$ limit.
- **Exact scalar decay constants (LSD normalization)**:
  $$F_S M_\sigma^2 = -Bm\,\partial_{Bm}\partial_\phi V_{\SB}\big|_0 = 2Bm\Big[f + 3(c_2+c_3)F^2 + 2Bm(4c_4+c_5+c_6+2c_7)F + 3B^2m^2(c_8+c_9)\Big],$$
  $$\widehat{F}_{a_{0,1}} M_a^2 = -\sqrt{2}\,Bm\,\partial_{\delta m_3}\partial_{a_3} V_{\SB}\big|_0 = Bmf + Bm(c_2+3c_3)F^2 + 2B^2m^2(2c_4+c_5+2c_7)F + B^3m^3(c_8+3c_9).$$
  Checked against `arXiv:2305.03665` ($F_S$ normalization), `arXiv:2512.16863` ($P = 0.1051$ vs `0.1050`), and the $O(2N_f^2)$ limit ($\widehat{F}_{a_{0,1}} = F_\pi$).
- **Exact parameter-free sum rule (all $N_f > 4$)**:
  Subtracting $F_S M_\sigma^2 / F$ from Eq. (18) [`\label{eq:SB3}`] cancels **all eight** couplings $c_2, \dots, c_9$ identically:
  $$Y(m) \equiv M_\sigma^2\left(1 - \frac{F_S}{F}\right) = m_\sigma^2 + \frac{4Bf\,m}{F}, \qquad F = \sqrt{\frac{N_f}{2}}\,F_\pi \ (= 2 F_\pi\text{ for }N_f = 8).$$
  With an optional $D = 6$ operator $\frac{g_6}{6}\sigma^6$ added to $V_0$, the right-hand side acquires $+2 g_6 F^4$. Because $M_\pi$ does not appear, this test is insulated from staggered $\pi_5$-vs-$\pi_{ij}$ taste splitting in $M_\pi$.
- **Exact tree-level $\pi\pi$ scattering amplitude (dual-basis verified)**:
  For $\pi_1\pi_1 \to \pi_3\pi_3$, with the diagonal $SU(2)$-singlet adjoint generator $T^S = \mathrm{diag}(\alpha_S, \alpha_S, \beta_S, \dots, \beta_S)$, $\alpha_S = \sqrt{(N_f-2)/(2N_f)}$, $\beta_S = -\sqrt{2/[N_f(N_f-2)]}$:
  $$A(s,t,u) = \frac{s - M_\pi^2}{F_\pi^2} + \Delta A_{\text{cnt}} - \frac{g_\sigma(s)^2}{s - M_\sigma^2} - \frac{g_{a_S}(s)^2}{s - M_a^2},$$
  where $\Delta A_{\text{cnt}} F^2 = 8 B^2 m^2 c_4 + 4 N_f B^2 m^2 c_7$ (verified for $N_f = 6, 8, 10$: $8c_4 + 24c_7$, $8c_4 + 32c_7$, $8c_4 + 40c_7$), $g_\sigma(s) = (s + y_\sigma M_\pi^2 - 2 M_\pi^2)/F$, $g_{a_S}(s) = \sqrt{(N_f-2)/2}\,(s + y_{a_S} M_\pi^2 - 2 M_\pi^2)/F$, with
  $$y_\sigma M_\pi^2 = 2Bm\frac{f}{F} + 6Bm(c_2+c_3)F + 16B^2m^2(c_4+c_7) + 2B^3m^3\frac{c_8+c_9}{F},$$
  $$y_{a_S} M_\pi^2 = 2Bm\frac{f}{F} + 2Bm(c_2+3c_3)F + 8B^2m^2(c_4+2c_7) + 2B^3m^3\frac{c_8+c_9}{F}.$$
  Because $1/F^2 + (N_f-2)/(2F^2) = 1/F_\pi^2$, finite-$m_a$ $a_0^S$ exchange cancels $O(s)$ growth in $\mathcal{M}^{I=2}(s,t,u) = A(t,s,u) + A(u,t,s)$. The polar amplitude matches the independent Cartesian matrix-basis amplitude identically (exact zero) at three generic rational parameter points for each of $N_f = 6, 8, 10$.
- **Exact tree-level pion scalar form factor $F_S^\pi(q^2)$**:
  $$F_S^{\pi,\text{LSM}}(q^2) = c_S^{\text{cnt}} + \frac{F_S}{F}\frac{q^2 + (y_\sigma - 2)M_\pi^2}{1 - q^2/M_\sigma^2},$$
  where $c_S^{\text{cnt}} = Bm\,\partial_{Bm}\partial_{\pi_3}^2 V_{\SB}\big|_0$, verified via the Feynman–Hellmann identity $F_S^\pi(0) = Bm\,\partial_{Bm}M_\pi^2 + (\partial_F M_\pi^2)(F_S)$. In the pure-$\mathcal{O}_1$ limit this simplifies to $M_\pi^2 (M_\sigma^2 - M_\pi^2)/(M_\sigma^2 - q^2)$.

### 2.2 Dilaton EFT (`arXiv:2106.13534`, `arXiv:2305.03665`, `arXiv:2401.00267`)

With $r = F_d/f_d > 1$ solving Eq. (5) of `arXiv:2305.03665`, $F_\pi = f_\pi r$, $M_\pi^2 = 2 B_\pi m\,r^{y-2}$, $M_d^2 = F_d^2 (m_d^2/f_d^2) \frac{4-y+(y-\Delta)r^{\Delta-4}}{4-\Delta}$ (smooth limit $1 + (4-y)\ln r$ as $\Delta \to 4$, matching $V_4$ of `arXiv:2401.00267`), $F_S = \frac{y N_f}{2} M_\pi^2 F_\pi \sqrt{f_\pi^2/f_d^2} / M_d^2$, and NLO counterterm $l_a$ entering $M_\pi a^{I=2}$ as $-\frac{M_\pi^2}{16\pi F_\pi^2}\frac{l_a M_\pi^2}{(4\pi F_\pi)^2}$:
- The $I=2$ $s$-wave partial wave $t_0(k^2) = \frac{1}{64\pi}\int_{-1}^1 dx\,\mathcal{M}^{I=2}(s,t,u)$ (`arXiv:2106.13534` `eq:i2l0amp`) yields the exact closed-form $M_\pi a^{I=2}$, the **2-flavor isospin** $I=0$ scattering length $M_\pi a^{I=0} = (3A(s)+A(t)+A(u))\big|_{k=0}/(32\pi)$ (not the $SU(8)$ flavor singlet; Weinberg limit $7M_\pi^2/(32\pi F_\pi^2)$, suppressed here because $M_d < 2 M_\pi$ on all 5 LSD masses), and (corrected relative to `eq:rpp`!) $M_\pi r^{I=2}$:
  $$M_\pi r^{I=2}_{\text{exact}} = -\frac{16\pi F_\pi^2}{M_\pi^2}\frac{1}{1-\epsilon} + \frac{64\pi F_\pi^2}{M_\pi^2}\frac{1 + 2\frac{(y-2)f_\pi^2 M_\pi^2}{f_d^2 M_d^2} + \frac{(y-2)^2 f_\pi^2 M_\pi^4}{f_d^2 M_d^4}}{(1-\epsilon)^2}, \qquad \epsilon = \frac{(y-2)^2 f_\pi^2 M_\pi^2}{f_d^2 M_d^2},$$
  all verified symbolically (and against finite-difference derivatives of `eq:i2l0amp`) in `derive_efts.py`. Published `eq:rpp` in `arXiv:2106.13534` drops a factor of 2 in both dilaton terms of the numerator (`1 + x + x^2/2` instead of `1 + 2x + x^2`).
- Tree-level pion scalar form factor:
  $$F_S^{\pi,\text{dEFT}}(q^2) = M_\pi^2\left[1 + \frac{y N_f}{2}\frac{F_\pi^2}{F_d^2}\frac{q^2 + (y-2)M_\pi^2}{M_d^2 - q^2}\right],$$
  yielding $\langle r^2\rangle_S^\pi = 48 F_\pi^2 / (F_d^2 M_d^2)$ at $y = 2, N_f = 8$.
- Vector form factor: $F_V^\pi(q^2) = 1$ at LO in dEFT, dChPT, and LSM. (A resonance VMD estimate uses $\langle r^2\rangle_{V,\text{VMD}}^\pi = 6 / M_\rho^2$.)

---

## 3. Data and Benchmark Reproduction

All datasets are stored verbatim in `submission/PC-013772/data_nf8.py`:
- **LSD Table IX** (`arXiv:2306.06095`, stat+sys with $\rho = 0.0165$, $F_\pi$ in 92.2 MeV convention) and **Table VIII** (stat-only) at $am \in \{0.00125, 0.00222, 0.00500, 0.00750, 0.00889\}$. Typo at $am = 0.00500$ $\widehat{F}_{a_{0,1}}$ corrected from `0.1480` to `0.01480`.
- **LSD $I=2$ scattering Table II** (`arXiv:2106.13534`, all 9 finite-volume ensembles; largest-volume 5 used for LSD-25 benchmarks).
- **LatKMI HISQ** (`arXiv:1610.07011` + `arXiv:2505.08658` v2 for $m_f = 0.009, 48^3\times 64$): $m_f \in \{0.009, 0.012, 0.015, 0.020, 0.030, 0.040, 0.060\}$, $F_\pi$ divided by $\sqrt{2}$ to match LSD's 92.2 MeV convention; $M_\sigma$ asymmetric errors combined as $\sqrt{\sigma_{\text{stat}}^2 + \max(\sigma_+,\sigma_-)^2}$ (with stat-only check at $m_f \le 0.030$). For $m_f = 0.015$, all observables are matched on $L = 36$ (where $M_\sigma$ is measured; $M_\pi, F_\pi$ differ from $L = 42$ by $<0.15\%$).
- **LatKMI 2026** (`arXiv:2609.35371`): $S_{\text{TM},\infty}$, $L_{10}^r(M_\rho)$, $g_{\rho\pi\pi}^{\text{KSRF-I,II}}$ for $m_f = 0.009\text{--}0.040$.

| Benchmark | Published ($\chi^2/\text{dof}$, AIC) | Ours ($\chi^2/\text{dof}$, AIC) | Key parameters (pub vs ours) |
|---|---|---|---|
| `arXiv:2305.03665` dEFT LO (25 pt) | `21.3/19`, `33.3` | `21.06/19`, `33.06` | $y$: `2.091(32)` vs `2.096(31)`; $\Delta$: `3.06(41)` vs `3.06(42)`; $f_\pi^2/f_d^2$: `0.1023(35)` vs `0.1028(36)`; $m_d^2/f_d^2$: `1.94(65)` vs `1.97(67)` |
| `arXiv:2305.03665` dEFT NLO+$l_a$ (25 pt) | `10.3/18`, `24.3` | `10.20/18`, `24.20` | $y$: `2.069(32)` vs `2.069(31)`; $\Delta$: `2.88(49)` vs `2.87(49)`; $l_a$: `0.78(27)` vs `0.784(262)` |
| `arXiv:2401.00267` $V_4$ ($\Delta=4$, 25 pt) | `26.7/20`, `36.7` | `26.62/20`, `36.62` | $y$: `2.087(32)` vs `2.092(31)`; $f_\pi^2/f_d^2$: `0.1011(35)` vs `0.1018(35)`; $m_d^2/f_d^2$: `0.499(54)` vs `0.501(52)` |
| `arXiv:2512.16863` 15-pt (no $F_S$, no scat) | `2.70/9` | `2.84/9` | $y$: `2.081` vs `2.089`; $\Delta$: `3.237` vs `3.210`; $P=f_\pi^2/f_d^2$: `0.1050` vs `0.1051` |
| `arXiv:2305.03665` mdCFT LO (25 pt) | `48.1/19` | `84.71/19` ($M_\pi a_0$); `55.64/19` ($k\cot\delta$) | Difference arises from fitting $M_\pi/k\cot\delta$ vs $k\cot\delta$ directly (and $k^2=0$ vs Table IX input). |

All dilaton EFT benchmarks agree to $\le 0.24$ in $\chi^2$ and well within $0.2\sigma$ on every parameter.

---

## 4. Main Quantitative Results

### 4.1 Exact Parameter-Free LSM Sum Rule

Linear fit to $Y_j = M_{\sigma,j}^2 (1 - F_{S,j}/F_j) = m_\sigma^2 + (4Bf)\,x_j$ with $x_j = am_j / F_j$ and $F_j = 2 F_{\pi,j}$ (propagated diagonal uncertainties on $Y_j$):

| Dataset | Constraint | $m_\sigma^2$ (lat. units) | $4Bf$ | $g_6$ | $\chi^2/\text{dof}$ | $\Delta\chi^2$ vs unc. |
|---|---|---|---|---|---|---|
| Table IX (stat+sys) | Unconstrained | `-0.00359(181)` | `0.3214(491)` | — | `1.07/3` | — |
| Table IX (stat+sys) | SSB ($m_\sigma^2 \ge 0$) | `0` (bound) | `0.2301` | — | `5.03/3` | `+3.96` |
| Table IX (stat+sys) | $+g_6\sigma^6/6$ unc. | `-0.00541(469)` | `0.3873(1647)` | `-20.9(49.9)` | `0.89/2` | — |
| Table IX (stat+sys) | $+g_6\sigma^6/6$ SSB ($m_\sigma^2,g_6\ge 0$) | `0` (bound) | `0.1996` | `32.16` | `2.22/2` | — |
| Table VIII (stat-only) | Unconstrained | `-0.00358(168)` | `0.3211(453)` | — | `1.24/3` | — |
| Table VIII (stat-only) | SSB ($m_\sigma^2 \ge 0$) | `0` (bound) | `0.2312` | — | `5.77/3` | `+4.53` |
| Table VIII (stat-only) | $+g_6\sigma^6/6$ unc. | `-0.00561(444)` | `0.3947(1561)` | `-23.3(47.3)` | `0.99/2` | — |
| Table VIII (stat-only) | $+g_6\sigma^6/6$ SSB | `0` (bound) | `0.2000` | `31.94` | `2.59/2` | — |

The negative intercept ($-2.0\sigma$ in Table IX, $-2.13\sigma$ in Table VIII) persists independently of all $c_2\text{--}c_9$, of $m_a$, and of $M_\pi$. Adding a stabilizing $D = 6$ $\sigma^6$ term reduces the SSB penalty only modestly ($\chi^2 = 2.22/2$, with $g_6 = 32.16$).

### 4.2 Head-to-Head Fits on LSD-29 (20 Table IX pts + all 9 finite-$k^2$ $I=2$ ensembles)

Exact $t_0(k^2)$ is evaluated using the model's infinite-volume $(M_\pi, F_\pi, M_S)$ (finite-volume input sensitivity is tested in §4.4). For LSM, parameters are scaled to $O(1)$ using $M_0 = 0.005, F_0 = 0.08$ (`run_analysis.py` lines 173–183).

| Model | $k$ | $\chi^2/\text{dof}$ | $p$-value | AIC | $\Delta\text{AIC}$ vs `VDelta_LO` | Key parameters |
|---|---|---|---|---|---|---|
| `dEFT_VDelta_NLO_la` | 7 | **`12.26/22`** | `0.952` | **`26.26`** | `-4.27` | $y=2.084(32), \Delta=2.94(45), l_a=0.588(254)$ |
| `dEFT_VDelta_LO` | 6 | **`18.53/23`** | `0.728` | **`30.53`** | `0.00` | $y=2.106(31), B_\pi=2.390(133), \Delta=3.068(396), f_\pi^2/f_d^2=0.1026(35), m_d^2/f_d^2=1.952(631)$ |
| `dChPT_Delta4_NLO_la` | 6 | `18.63/23` | `0.722` | `30.63` | `+0.10` | $y=2.079(32), f_\pi^2/f_d^2=0.1062(40), m_d^2/f_d^2=0.470(54), l_a=0.577(253)$ |
| `dChPT_Delta4_LO` | 5 | `24.63/24` | `0.426` | `34.63` | `+4.09` | $y=2.102(32), B_\pi=2.086(175), f_\pi^2/f_d^2=0.1016(35), m_d^2/f_d^2=0.524(52)$ |
| `dEFT_VDelta_y2_LO` | 5 | `29.59/24` | `0.199` | `39.59` | `+9.06` | $y=2$ fixed, $\Delta=2.961(486), f_\pi^2/f_d^2=0.1032(36)$ |
| `dChPT_D4_y2_LO` | 4 | `34.65/25` | `0.095` | `42.65` | `+12.12` | $y=2, \Delta=4$ fixed, $m_d^2/f_d^2=0.440(43)$ |
| `mdCFT_LO_kcotd` | 6 | `58.30/23` | `6.7\times 10^{-5}` | `70.30` | `+39.77` | $\gamma_* = 1.081$ |
| `mdCFT_LO_Mpia0` | 6 | `89.59/23` | `8.3\times 10^{-10}` | `101.59` | `+71.06` | $\gamma_* = 1.048$ |
| `LSM_gen_O3_freeKapS` | 9 | `56.00/20` | `2.9\times 10^{-5}` | `74.00` | `+43.47` | $\kappa_S = 1.417$, $\mu^2 = 10^{-8}$ (bound) |
| `LSM_gen_O3_any_mu2` | 8 | `103.53/21` | `6.8\times 10^{-13}` | `119.53` | `+89.00` | $\mu^2 = -0.799$ (unbroken chiral limit!) |
| `LSM_gen_O3_SSB` | 8 | `123.16/21` | `1.9\times 10^{-16}` | `139.16` | `+108.63` | $\mu^2 = 10^{-8}$ (bound) |
| `LSM_gen_O3_g6_SSB` | 9 | `123.09/20` | `7.6\times 10^{-17}` | `141.09` | `+110.55` | $g_6 = 0.026$, $\mu^2 = 10^{-8}$ |
| `LSM_gen_O2_SSB` | 7 | `126.71/22` | `1.0\times 10^{-16}` | `140.71` | `+110.17` | $\mu^2 = 10^{-8}$ |
| `LSM_gen_O1_SSB` | 4 | `831.68/25` | — | `839.68` | `+809.15` | $\mu^2 = 1.924$ |
| `LSM_O1_SSB` | 3 | `1267.73/26` | — | `1273.73` | `+1243.20` | fails $M_\sigma^2 \ge 3 M_\pi^2$ |

**Key quantitative observations on LSD-29:**
- Using the exact finite-$k^2$ $s$-wave partial wave $t_0(k^2)$ improves over $k^2 = 0$ by **$\Delta\chi^2 = -7.15$** for `dEFT_VDelta_LO` (`25.68/23 -> 18.53/23`) and **$\Delta\chi^2 = -7.11$** for `dChPT_Delta4_LO` (`31.73/24 -> 24.63/24`).
- In `dEFT_VDelta_LO`, Table IX pulls are all within $[-1.22, +0.92]$, and scattering pulls are all within $[-1.50, +1.49]$. The chiral-limit derived quantities are $f_\pi = 0.00813$ ($f_\pi^2 = 6.60(3.20)\times 10^{-5}$), $m_d = 0.0354$, $m_d/f_\pi = 4.363(724)$ (dChPT: $f_\pi = 0.00202$, $m_d = 0.00459$, $m_d/f_\pi = 2.272(113)$), $b_0 \equiv m_d^2 / [4 f_d^2 (4-\Delta)] = 0.524$ (MC median `0.522`, 16–84% `[0.474, 0.623]`), and $m_d^2/(4\pi f_d)^2 = 0.0124$ (dChPT: `0.00332`).
- In `dEFT_VDelta_NLO_la`, the NLO-$l_a$ correction to $a^{I=2}$ is `5.15%–6.81%` of LO across $am = 0.00125\text{--}0.00889$, while the tree-level dilaton-exchange contribution $(y-2)^2 (f_\pi^2/f_d^2)(M_\pi^2/M_d^2)$ is only `0.0343%–0.0408%` (`0.053%–0.063%` in `dEFT_VDelta_LO`).
- **LSD-25** (5 largest-volume scattering points only) reproduces the exact same hierarchy: `dEFT_VDelta_LO` `21.06/19`, `dEFT_VDelta_NLO_la` `10.20/18`, `dChPT_Delta4_LO` `26.62/20`, `dChPT_Delta4_NLO_la` `16.07/19`, `LSM_gen_O3_SSB` `123.31/17` (`AIC 139.31`), `LSM_gen_O3_any_mu2` `104.38/17`, `LSM_gen_O3_freeKapS` `57.99/16` ($\kappa_S = 1.409$).

### 4.3 Full LSD-39 Fits (with Dynamical $a_0$ and Eq. (19) [`eq:SB4`] Typo Check)

Adding $M_{a_0}$ and $\widehat{F}_{a_{0,1}}$ (10 pts, typo at $am = 0.00500$ fixed to `0.01480`):

| Model | $k$ | $\chi^2/\text{dof}$ | $p$-value | AIC | Notes |
|---|---|---|---|---|---|
| `mdCFT_LO_Mpia0` | 8 | `104.24/31` | — | `120.24` | $\gamma_* = 0.999$ |
| `LSM_gen_dyn_any_corr` | 12 | `131.43/27` | `1.1\times 10^{-15}` | `155.43` | $\mu^2 = -0.648$ |
| `LSM_gen_dyn_SSB_corr` | 12 | `145.60/27` | `3.2\times 10^{-18}` | `169.60` | $\ln\lambda = 1.9484$, $\ln(m_a^2/f^2) = 2.5400$ ($m_a^2/f^2 = 12.68$) |
| `LSM_gen_dyn_SSB_typo14` | 12 | `145.60/27` | `3.2\times 10^{-18}` | `169.60` | Published Eq. (19) [`eq:SB4`]: $m_a^2/f^2 = 9.17$ (shifted by $-\lambda/2 = -3.51$) |
| `LSM_O1_dyn_SSB` | 4 | `2614.28/35` | `0` | `2622.28` | — |

The Eq. (19) [`eq:SB4`] typo is absorbed in $\chi^2$ by shifting $m_a^2/f^2$ from `12.68` to `9.17`, difference `3.5088` matching $\lambda/2 = \exp(1.9484)/2 = 3.5088$ to 5 digits. (The key name `typo14` in `fit_results.json` refers to this Eq. (19) [`\label{eq:SB4}`] typo.)

### 4.4 Diagnostics: $F_S$ Ablation, Out-of-Sample Check, FV Inputs, Profile $\Delta$, and Leave-One-Mass-Out

**$F_S$ ablation and out-of-sample prediction (LSD Table IX):**

| Subset | `dEFT_VDelta` | `dChPT_Delta4` | `LSM_O3_SSB` | `LSM_O3_any_mu2` |
|---|---|---|---|---|
| `Spec_only_15pt` ($M_\pi, F_\pi, M_\sigma$) | `2.84/9` (AIC `14.84`) | `4.33/10` (AIC `14.33`) | `28.06/8` (AIC `42.06`) | `11.06/8` (AIC `25.06`) |
| **Out-of-sample $F_S$ $\chi^2$ (5 pts)** | **`3.21`** | — | **`112.97`** | **`100.74`** |
| `Spec+FS_20pt` | `4.98/14` (AIC `16.98`) | `12.01/15` (AIC `22.01`) | `113.89/13` (AIC `127.89`) | `86.01/13` (AIC `100.01`) |
| `Spec+Scat9_24pt` (no $F_S$) | `16.08/18` (AIC `28.08`) | `17.08/19` (AIC `27.08`) | `48.19/16` (AIC `64.19`) | `38.03/16` (AIC `54.03`) |

Crucially, the `LSM_O3_SSB` failure on $F_S$ **worsens toward lighter quark mass** — opposite to a heavy-mass truncation artifact:

| $am$ | `LSM_O3_SSB` (`Spec+FS 20pt`) pred vs lat | Pull (rel.) | `LSM_O3_SSB` (`LSD-29`) pull (rel.) |
|---|---|---|---|
| `0.00125` | `0.01581` vs `0.0254(17)` | **`-5.64` (`-37.7%`)** | `-5.44` (`-36.4%`) |
| `0.00222` | `0.02266` vs `0.0361(37)` | **`-3.63` (`-37.2%`)** | `-3.51` (`-35.9%`) |
| `0.00500` | `0.04249` vs `0.0536(33)` | **`-3.37` (`-20.7%`)** | `-3.21` (`-19.8%`) |
| `0.00750` | `0.05982` vs `0.0711(38)` | **`-2.97` (`-15.9%`)** | `-2.86` (`-15.3%`) |
| `0.00889` | `0.06900` vs `0.0787(60)` | **`-1.62` (`-12.3%`)** | `-1.56` (`-11.9%`) |

**FV-input sensitivity on LSD-29** (using `arXiv:2106.13534` Table II measured $M_\pi(L), F_\pi(L)$ directly inside $t_0(k^2)$):
- `dEFT_VDelta_LO`: $\chi^2 = 39.81/23$ (AIC `51.81`), scattering $\chi^2$ sum `34.80`, dominated by `48^3x96, am=0.00750` (`pred=-0.3650` vs `lat=-0.3887(41)`, **`+5.79\sigma`**, while all other 8 ensembles lie within $[-0.57, +0.36]\sigma$).
- `dChPT_Delta4_LO`: $\chi^2 = 46.77/24$ (AIC `56.77`).
- `dEFT_VDelta_NLO_la`: **`15.72/22`** (AIC `29.72`), $l_a = 0.415(85)$, $y=2.087(40), \Delta=2.87(48), f_\pi^2/f_d^2=0.1069(48)$.
- `dChPT_Delta4_NLO_la`: `22.74/23` (AIC `34.74`), $l_a = 0.415(85)$, $\Delta\chi^2(\Delta=4) = 7.02$ ($2.65\sigma$).

**Profile $\chi^2(\Delta)$**:
Minimum at $\Delta \approx 3.07$ (`LSD25_LO`: `21.06`, `LSD29_LO`: `18.53`), rising to $\Delta = 4.0$ (`26.62`, $\Delta\chi^2 = 5.56$; `24.63`, $\Delta\chi^2 = 6.09$; `LSD29_NLO`: `12.28` at $\Delta=3.0$ vs `18.63` at $\Delta=4.0$, $\Delta\chi^2 = 6.38$ above `12.26`), and rising sharply for $\Delta > 4.2$ (`LSD29_LO`: `51.61` at $\Delta=4.5$, `228.13` at $\Delta=5.0$).

**Leave-one-mass-out stability (LSD-29)**:
For every dropped $am \in \{0.00125, 0.00222, 0.00500, 0.00750, 0.00889\}$, `dEFT_VDelta_LO` yields `14.37/18, 16.50/18, 11.47/17, 7.54/16, 14.48/17`; `dChPT_Delta4_LO` yields `17.30/19, 23.32/19, 19.95/18, 11.29/17, 17.57/18`; and `LSM_O3_SSB` remains ruled out at `69.40/16, 95.08/16, 97.93/15, 105.38/14, 98.01/15`.

### 4.5 Cross-Action Check: LatKMI HISQ $N_f = 8$ (`arXiv:1610.07011` + `arXiv:2505.08658` v2)

LatKMI HISQ data have small taste splitting ($<5\%$; `arXiv:2505.08658` `tastebreaking.tex` confirms replacing $\pi_5$ with $\pi_{ij}$ leaves LatKMI nearly unchanged while shifting LSD substantially). Note LatKMI lacks $F_S$ and $I=2$ scattering data, so this tests the 3-observable spectrum $(M_\pi, F_\pi, M_\sigma)$ across four mass cutoffs:

| Mass window ($N$) | `dEFT_VDelta` ($\chi^2/\text{dof}$, AIC; $y, \Delta, f_\pi^2/f_d^2$) | `dChPT_Delta4` ($\chi^2/\text{dof}$, AIC; $y, f_\pi^2/f_d^2$) | `LSM_O3_SSB` ($\chi^2/\text{dof}$, AIC) | `mdCFT_LO` | `dEFT_y2` | `LSM_O1_SSB` |
|---|---|---|---|---|---|---|
| $m_f \le 0.020$ (12) | `2.97/6`, `14.97`; `2.323, 1.671, 0.0399` | `7.57/7`, `17.57`; `2.327, 0.0403` | `19.13/5`, `33.13` | `143.38/8` | `366.34/7` | `3952.39/9` |
| $m_f \le 0.030$ (15) | `13.11/9`, `25.11`; `2.368, 3.370, 0.0453` | `16.33/10`, `26.33`; `2.369, 0.0455` | `22.87/8`, `36.87` | `722.95/11` | `2480.94/10` | `21794.3/12` |
| $m_f \le 0.040$ (18) | `29.39/12`, `41.39`; `2.390, 3.799, 0.0494` | **`30.52/13`, `40.52`**; `2.391, 0.0495` | `65.78/11`, `79.78` | `1649.68/14` | `6621.83/13` | `52103.0/15` |
| $m_f \le 0.060$ (21) | `72.42/15`, `84.42`; `2.415, 3.952, 0.0492` | **`72.66/16`, `82.66`**; `2.415, 0.0493` | `267.22/14`, `281.22` | `3281.77/17` | `15182.2/16` | `101312/18` |

With stat-only $M_\sigma$ errors at $m_f \le 0.030$: `dEFT` `15.04/9`, `dChPT` `17.91/10`, `LSM_O3_SSB` `105.69/8`.

**LSD vs LatKMI parameter shift and taste-breaking proxy:**
Replacing LSD $M_\pi \to 1.20\,M_\pi$ (15-pt spectrum-only) keeps $\chi^2 = 2.84/9$ unchanged and shifts $f_\pi^2/f_d^2$ from `0.1051` to `0.0730` (`0.0812` on 20-pt including $F_S$, `36.71/14`), accounting for roughly half of the gap between LSD (`0.105`) and LatKMI (`0.045`). However, $y$ remains `2.089` (direct GMOR-scaling slope `2.093` on LSD vs `2.341` on LatKMI $m_f \le 0.030$), so taste splitting in $M_\pi$ alone does not account for the $\Delta y \approx 0.25$ difference.

### 4.6 Power-Counting Diagnostics (`arXiv:2407.15606`)

Across the 5 LSD masses ($am = 0.00125 \to 0.00889$):
- $M_\pi / M_\rho = 0.475 \text{--} 0.557$ (peak at $0.00750$), $M_\sigma / M_\rho = 0.687 \text{--} 0.796$, $M_{a_0} / M_\rho = 0.899 \text{--} 1.031$.
- $M_\pi^2 / (4\pi F_\pi)^2 = 0.0886 \text{--} 0.1161$, so the $N_f$-enhanced chiral loop parameter is **$N_f M_\pi^2 / (4\pi F_\pi)^2 = 0.709 \text{--} 0.929 = O(1)$**.
- By contrast, the dilaton loop parameter is small: $M_\sigma^2 / (4\pi F_d)^2 = 0.0190 \text{--} 0.0238$ at finite mass, extrapolating to `0.0124` in the chiral limit for $V_\Delta$ (`0.00332` for dChPT), with $b_0 = 0.524$ and $4 - \Delta = 0.932$.

This explains why tree-level dEFT reproduces $I=2$ scattering accurately while requiring a modest $O(5\%\text{--}7\%)$ NLO term $l_a$ (and why neglecting $N_f$-enhanced pion loops at $M_\pi/M_\rho \sim 0.5$ remains a major theoretical caveat for all three EFTs).

---

## 5. Falsifiable Predictions for Future Lattice Measurements

From the LSD-29 fits (400 MC draws for dEFT/dChPT 16–84% intervals; central values for `LSM_O3_SSB`):

| $am$ | $M_\pi a^{I=0}$ (`VDelta`) | $M_\pi a^{I=0}$ (`dChPT`) | $M_\pi a^{I=0}$ (`LSM_O3`) | $M_\pi r^{I=2}$ (`VDelta`) | $\langle r^2\rangle_S^\pi M_\sigma^2$ (`VDelta` / `LSM_O3`) | $g_{\sigma\pi\pi}^{\text{on-shell}}$ (`VDelta` / `LSM_O3`) | $\langle r^2\rangle_S^\pi / \langle r^2\rangle_{V,\text{VMD}}^\pi$ |
|---|---|---|---|---|---|---|---|
| `0.00125` | `+0.585 [0.533, 0.625]` | `+0.635 [0.610, 0.687]` | **`+0.154`** | `10.82 [10.48, 11.22]` | `5.22 / 5.27` | `0.224 / 0.303` | `1.76` |
| `0.00222` | `+0.699 [0.660, 0.732]` | `+0.709 [0.688, 0.757]` | **`+0.175`** | `9.56 [9.32, 9.83]` | `5.22 / 5.20` | `0.299 / 0.391` | `1.72` |
| `0.00500` | `+0.825 [0.786, 0.854]` | `+0.814 [0.795, 0.865]` | **`+0.159`** | `8.43 [8.29, 8.63]` | `5.22 / 5.21` | `0.455 / 0.606` | `1.50` |
| `0.00750` | `+0.875 [0.838, 0.901]` | `+0.868 [0.849, 0.919]` | **`+0.123`** | `8.04 [7.93, 8.25]` | `5.22 / 5.26` | `0.563 / 0.782` | `1.50` |
| `0.00889` | `+0.894 [0.856, 0.920]` | `+0.891 [0.871, 0.944]` | **`+0.105`** | `7.91 [7.80, 8.12]` | `5.22 / 5.28` | `0.615 / 0.877` | `1.56` |

**Tree-level scalar form factor $F_S^\pi(q^2)/M_\pi^2$** (from `supplement_results.json`):

| $am$ | $q^2 = 0$ (`VDelta` / `dChPT` / `LSM_O3`) | $q^2 = -M_\pi^2$ (`VDelta` / `dChPT` / `LSM_O3`) | $q^2 = -4M_\pi^2$ (`VDelta` / `dChPT` / `LSM_O3`) |
|---|---|---|---|
| `0.00125` | `1.042 / 1.044 / 0.822` | `0.757 / 0.743 / 0.631` | `0.455 / 0.444 / 0.396` |
| `0.00222` | `1.045 / 1.045 / 0.934` | `0.744 / 0.740 / 0.708` | `0.441 / 0.440 / 0.442` |
| `0.00500` | `1.049 / 1.045 / 1.153` | `0.731 / 0.736 / 0.829` | `0.427 / 0.437 / 0.496` |
| `0.00750` | `1.050 / 1.046 / 1.266` | `0.727 / 0.735 / 0.864` | `0.423 / 0.435 / 0.496` |
| `0.00889` | `1.050 / 1.046 / 1.308` | `0.725 / 0.734 / 0.866` | `0.421 / 0.434 / 0.487` |

**Sharpest experimental/lattice discriminators:**
1. **$M_\pi a^{I=0}$ (2-flavor isospin $I=0$ channel, not $SU(8)$ flavor singlet)**: `dEFT`/`dChPT` predict `+0.59` to `+0.89`, whereas `LSM_O3` predicts `+0.105` to `+0.175` (factor `3.8x–8.5x` smaller). (Because $M_d < 2 M_\pi$ on all 5 LSD masses, the $s$-channel pole sits below threshold and reduces $M_\pi a^{I=0}$ relative to the pure Weinberg term $7 M_\pi^2 / (32\pi F_\pi^2)$.)
2. **$F_S^\pi(0)/M_\pi^2$ mass trend**: `dEFT`/`dChPT` stay nearly flat at `1.042–1.050` (as required by near-constant $y \approx 2.1$ via Feynman–Hellmann), whereas `LSM_O3` swings from `0.822` at $am = 0.00125$ to `1.308` at $am = 0.00889$.
3. **$\langle r^2\rangle_S^\pi M_\sigma^2$**: both `dEFT` (`5.22`) and `LSM_O3` (`5.20–5.28`) are nearly insensitive to the model once $M_\sigma$ is matched (scalar-pole dominance), so the *normalization* $F_S^\pi(0)/M_\pi^2$ and $M_\pi a^{I=0}$ are far stronger discriminators than the normalized scalar slope alone.
4. **Vector channel (`arXiv:2609.35371`)**: LatKMI's $g_{\rho\pi\pi}^{\text{KSRF-II}} = 5.628(121)$ at $m_f = 0.009, L = 48$ (and $S_{\text{TM},\infty} = 0.281(18)$, $L_{10}^r(M_\rho) = -5.73(35)\times 10^{-3}$) motivates direct lattice measurement of $F_V^\pi(q^2)$ to test VMD vs $\langle r^2\rangle_S^\pi / \langle r^2\rangle_{V,\text{VMD}}^\pi = 1.50\text{--}1.76$.

---

## 6. Caveats and Weakest Steps

1. **Diagonal errors only**: Cross-observable and cross-ensemble covariances in LSD Table IX and Table II are not publicly accessible (Zenodo API returned HTTP 403). Treating Table IX's common $\rho = 0.0165$ systematic error as uncorrelated could shift absolute $\chi^2$ values and parameter error bars, although relative $\Delta\text{AIC} \approx 109$ between dEFT and LSM-O3 and the $-5.6\sigma$ $F_S$ deficit are far larger than plausible correlation effects.
2. **Staggered taste breaking & single lattice spacing**: Both LSD (nHYP-staggered) and LatKMI ($\beta = 3.8$ HISQ) are at single lattice spacings. Replacing $M_\pi \to 1.20\,M_\pi$ shifts $f_\pi^2/f_d^2$ from `0.105` to `0.073`, so quantitative parameter values (especially $y = 2.10$ vs $2.34$ and $f_\pi^2/f_d^2 = 0.103$ vs $0.045$) remain subject to continuum extrapolation.
3. **Missing observables**: Neither $F_V^\pi(q^2)$, $F_S^\pi(q^2)$, nor $I = 0$ $\pi\pi$ scattering has been measured on the lattice in $N_f = 8$ $SU(3)$.
4. **Power counting & loop truncation**: $N_f M_\pi^2 / (4\pi F_\pi)^2 \in [0.71, 0.93]$ is $O(1)$, so uncomputed 1-loop pion contributions (beyond the single counterterm $l_a$) could shift $\Delta$, $y$, and the LSM-O3 parameters; however, the LSM-O3 $F_S$ discrepancy *increases* toward lighter $m_q$, disfavoring a pure heavy-mass truncation explanation.

---

## 7. Files and Reproduction Commands

All files live in `submission/PC-013772/`:
- `data_nf8.py`: verbatim extracted datasets (`LSD_TAB9`, `LSD_TAB8_STAT`, `LSD_SCAT_ALL9`, `LSD_SCAT_LARGEST5`, `LATKMI_DATA`, `LATKMI_2026_S`)
- `derive_efts.py`: SymPy dual-basis symbolic verification ($N_f = 6, 8, 10$ LSM + $N_f = 8$ dEFT)
- `run_analysis.py` $\to$ `fit_results.json`: full benchmark, sum-rule, LSD-25, LSD-29, LSD-39, LatKMI, LOMO, ablation, and MC prediction pipeline (~5 min on 1 core)
- `supplement_checks.py` $\to$ `supplement_results.json`: FV-input pulls, derived $b_0$ and $m_d/f_\pi$, no-$k^2$ comparison, taste-shift proxy, $F_S^\pi(q^2)$ table, and Eq. (19) [`eq:SB4`] typo shift (~10 s on 1 core)

Exact reproduction commands (1 CPU core, $<4$ GB RAM, no network required):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=./.tmp/PC-013772 python3 submission/PC-013772/derive_efts.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=./.tmp/PC-013772 python3 submission/PC-013772/run_analysis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=./.tmp/PC-013772 python3 submission/PC-013772/supplement_checks.py
```
