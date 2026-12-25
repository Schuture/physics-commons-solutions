# PC-004999: Incidental Strong CP Conservation from Flavor or Dark-Matter Structure

**Verdict proposed:** `partial`

## 1. Summary

We investigate whether modular quark flavor structure forces $\arg\det(Y^u Y^d)$ to cancel against the QCD threshold function in $\mathcal{N}=1$ supergravity without coefficient tuning, and whether the resulting $\bar{\theta}=0$ survives radiative, supergravity, Giudice–Masiero, and higher-dimension corrections.

Our main verified contributions are fourfold:

1. **Exact characterization of forced pure-$\eta$ determinants (Theorem 1 & Corollary 1).** For $\mathrm{SL}(2,\mathbb{Z})$ modular forms with one-dimensional finite-image multiplier $\chi_\eta^n$ ($n\in\{0,\dots,11\}$), the space $M_K(\mathrm{SL}(2,\mathbb{Z}),\chi_\eta^n)$ is one-dimensional and spanned by $\eta(\tau)^{2K}$ (hence zero-free in the upper half-plane $\mathbb{H}$) **if and only if** $0\le K\le 11$ and $n\equiv K\pmod{12}$. Combined with the two-layer supergravity modular anomaly conditions of Liu, Ratz, and Stewart (arXiv:2608.13796), any model whose quark Yukawa determinants satisfy $\det Y^q = c_q \eta^{2K_q}$ ($c_q\in\mathbb{R}^\times$, $K_Y = K_u+K_d$) automatically fixes $\chi_3^\rho = \chi_\eta^{-K_Y}$, $\widetilde{B}_3 = K_Y$, $\mathcal{A}_3 = K_Y + 3$ (for $k_{\mathscr{W}}=1$, $k_{H_u}=k_{H_d}=0$, $\kappa_3=1$), and $\delta_{\mathrm{GS}} = -3$, independent of the overall shift $k_Q$.

2. **Audit of six published modular flavor models (addressing the entry point directly).** Using exact symbolic reduction (`sympy`) and 50-digit `mpmath` evaluation:
   - *Okada & Tanimoto* (arXiv:1905.13421, $A_4$): $\det Y_d = \alpha_d\beta_d\gamma_d E_6(\tau)$, giving $\arg\det Y_d = +0.5268\text{ rad}$ ($30.18^\circ$) at $\tau=-0.038+1.05i$ (plus explicitly complex $g_{ui}$). Does **not** force $\bar{\theta}=0$.
   - *Petcov & Tanimoto* (arXiv:2212.13336, $A_4$ near $\tau=\omega$): $\det M_q = v_q^3 \hat{\alpha}_q \hat{\beta}_q \hat{\gamma}_q E_4(\tau)^3$ identically for all $g_q\in\mathbb{C}$, giving $\arg\det(M_u M_d) = +0.9649\text{ rad}$ ($55.29^\circ$) at Table 2 ($\tau=\omega+0.03188+0.02151i$). Does **not** force $\bar{\theta}=0$ (and $E_4$ vanishes at $\tau=\omega$).
   - *Petcov & Tanimoto* (arXiv:2306.05730, $A_4$ near $\tau=i\infty$, no mention of strong CP): **we prove** $\det M_q = +1728\,v_q^3 \hat{\alpha}'_q \hat{\beta}_q \hat{\gamma}_q\,\eta(\tau)^{24}$ identically for all $g_q\in\mathbb{C}$ (since the $g_q$ term is $E_4$ times Row 3 and $Y^{(4)}_{\mathbf{1}'}=-12\eta^8$). Thus $\det(Y_u Y_d)\propto \eta(\tau)^{48}$ with $\chi_3^\rho=1$, $\widetilde{B}_3=24$, $\delta_{\mathrm{GS}}=-3$ gives $\bar{\theta}=0$ for real couplings. **However**, with real $g_u,g_d$ at Table 2 ($\tau=-0.493+2.459i$), $|J_{\mathrm{CP}}|=1.95\times 10^{-10}$ (five orders of magnitude below the observed $\sim 2.8\times 10^{-5}$), because $u^c$ and $d^c$ share the same $A_4$ singlet $\mathbf{1}'$ so $\mathrm{Re}\,\tau$ cancels out of $V_{\mathrm{CKM}}$ at leading order in $q^{1/3}$.
   - *Liu, Yao, & Ding* (arXiv:2006.10722, $S'_4$ Models VII/VIII down sector): $\det M_d = -\sqrt{2}\,\alpha_d\beta_d\gamma_{d2}\,E_6(\tau)\eta(\tau)^6$ (where $\gamma_{d1}$ drops out identically), giving $\arg[E_6(\tau)\eta(\tau)^6] = +0.0820\text{ rad}$ at Model VIII's $\tau=0.0617+1.5127i$. Not pure $\eta$.
   - *Centelles Chuliá, Li, Liu, Medina, & Penedo* (arXiv:2606.25027, one-parameter $\Delta(96)$ and $\Delta(384)$ hierarchy models, no strong-CP design): all 10 models (`H1`–`H5`) have $K_q=6$ and cusp order $v_\infty = 1/2 = K_q/12$, so by the valence formula $\det Y_q \propto \eta(\tau)^{12}$ automatically (verified to 50 digits for `H2` and `H5`: $\det \mathcal{Y}_2 = \det \mathcal{Y}_5 = 32\,\eta(\tau)^{12}$). However, a pair of one-parameter models has only 4 real parameters and cannot fit quark masses and CKM mixing (consistent with arXiv:2608.13796, which uses `H2+H3`).
   - *Feruglio, Marrone, Strumia, & Titov* (arXiv:2505.20395, $\mathrm{SL}(2,\mathbb{Z})$ positive-weight model): $\det Y = -\frac{250}{691}(E_4^3 - E_6^2)^2 = -\frac{250\cdot 1728^2}{691}\Delta(\tau)^2$, which requires tuning 9 coefficients per sector to exact Hankel Eisenstein ratios.
   - We also note that zero-weight-determinant constructions (arXiv:2404.00858, arXiv:2404.08032) automatically satisfy $\chi_3^\rho = 1$, because their three nonzero constant entries require $\det\rho_Q \det\rho_{q^c} = 1$.

3. **Explicit minimal realistic $S'_4$ modular strong-CP quark model (10 real parameters, strictly positive weights, zero coefficient tuning).** Assigning $Q\sim(\mathbf{3}, 1)$, $(u^c,c^c,t^c)\sim(\hat{\mathbf{1}}',\hat{\mathbf{1}}',\mathbf{1}')$ with weights $(1,5,6)$, $(d^c,s^c,b^c)\sim(\mathbf{1},\mathbf{1},\mathbf{1})$ with weights $(2,4,6)$, and $H_{u,d}\sim(\mathbf{1},0)$ in $\mathcal{N}=1$ supergravity ($k_{\mathscr{W}}=1$) with gCP:
   - An elementary 3-line proof (verified symbolically and to 50 digits) shows $\det Y^u = -\frac{288}{5}\alpha_u^3(\beta_{u2}/\alpha_u)(\gamma_u/\alpha_u)\eta^{24}$ and $\det Y^d = -288\alpha_d^3(\beta_d/\alpha_d)(\gamma_{d2}/\alpha_d)\eta^{24}$ **identically for all real couplings** ($\beta_{u1},\gamma_{d1}$ drop out identically).
   - It satisfies the two-layer anomaly conditions with $\mathcal{A}_3=27$, $\chi_3^\rho=1$, $\widetilde{B}_3=24$, $\delta_{\mathrm{GS}}=-3$, matched to a minimal pure $\mathrm{SU}(3)_h$ condensate $\mathscr{W}_0 = A e^{-8\pi^2 S/3}$ (plus an explicit singlet lepton sector illustrating simultaneous cancellation of $\mathcal{A}_{1,2,3}$ and $\chi_{1,2,3}^\rho$).
   - At $\tau = -0.474626284803 + 0.923448132086\,i$ (strictly inside the fundamental domain $\mathcal{F}$, $|\tau|=1.03828>1$), it fits all 8 dimensionless GUT-scale quark observables of arXiv:2505.20395 Table 1 plus $m_t,m_b$ with $\chi^2 = 1.19\times 10^{-21}$, $\delta_{\mathrm{CKM}} = +69.30^\circ$, $J_{\mathrm{CP}} = +2.877\times 10^{-5}$, and $\det(Y^u Y^d)/\eta^{48} > 0$ ($\bar{\theta}=0$, not $\pi$).

4. **Survival and failure audit under UV, radiative, supergravity, Giudice–Masiero, and higher-dimension corrections.** We establish what survives (SUSY holomorphy, non-minimal matter Kähler metrics in SUSY and dilaton domination, all $(H_u H_d)^n Q q^c H_q/\Lambda^{2n}$ operators for $n\ge 1$, and exact no-scale $F^\tau\equiv 0$ for $\widetilde{B}_h=0, n=1, C_h=-\delta_{\mathrm{GS}}=3$) and prove sharp obstructions showing why extra UV assumptions are still required: (i) holomorphic stabilization no-go lemma; (ii) generic hidden threshold $\widetilde{B}_h\neq 0 \implies F^\tau\neq 0$ inducing tree-level $\Delta\bar{\theta}_{\mathrm{gluino}}^{\mathrm{tree}}\sim 10^{-5}$–$10^{-4}$ and 1-loop Kaplunovsky–Louis $\Delta\bar{\theta}_{\mathrm{gluino}}^{\mathrm{KL}}\sim 10^{-8}$–$10^{-7}$ at moderate $\mathrm{Im}\,\tau\sim 1$ (exponentially suppressed as $|q|=e^{-2\pi\mathrm{Im}\,\tau}<10^{-11}$ for $\mathrm{Im}\,\tau\gtrsim 4.0$, motivating high-level $N\ge 16$ cusp hierarchies $\varepsilon=e^{-2\pi\mathrm{Im}\,\tau/N}$); (iii) 1-loop non-degenerate-weight ($\sim 6\times 10^{-8}$) and 2-loop RG $Y^{u\dagger}Y^u$ ($\sim 4\times 10^{-6}$, order-of-magnitude estimate) $F^\tau$ shifts; (iv) marginal $\mathrm{SL}(2,\mathbb{Z})$-, $\mathbb{Z}_4^R$-, and CP-invariant Giudice–Masiero terms such as $c_{\mathrm{GM}}(2\,\mathrm{Im}\,\tau)^{12} E_4^3 \overline{E_6}^2 H_u H_d + \mathrm{h.c.}$ shifting $\bar{\theta}$ by $-3\arg(B\mu)=\mathcal{O}(1)$ unless forbidden/suppressed; and (v) discrete selection of modular weights/representations (only 12 of 120 $S'_4$ single-sector assignments with $Q\sim\mathbf{3}$ and $1\le k\le 6$ force pure-$\eta$ determinants, and 1 of 15 $(4\text{-param})^2$ pairs achieved $\chi^2<20$).

Because discrete weight/representation selection and UV assumptions (stabilization, $\widetilde{B}_h=0$ or large $\mathrm{Im}\,\tau$, and suppression of modular-dependent Giudice–Masiero terms) remain needed, this does **not** fully resolve PC-004999 in the strongest sense, and we mark the verdict `partial`.

---

## 2. Literature Search & Prior Work (through Dec 2026)

We opened and read the HTML/abs pages of the cited and related papers (only papers actually opened are cited here):
- M. Dine and P. Draper, *Challenges for the Nelson-Barr Mechanism*, arXiv:1506.05433 (v2, Oct 2015).
- H. Okada and M. Tanimoto, *Towards unification of quark and lepton flavors in $A_4$ modular invariance*, arXiv:1905.13421 (v6, Jul 2021).
- X.-G. Liu, C.-Y. Yao, and G.-J. Ding, *Modular Invariant Quark and Lepton Models in Double Covering of $S_4$ Modular Group*, arXiv:2006.10722 (v2, Mar 2021).
- C.-Y. Yao, J.-N. Lu, and G.-J. Ding, *Modular Invariant $A_4$ Models for Quarks and Leptons with Generalized CP Symmetry*, arXiv:2012.13390 (v1, Dec 2020).
- P. P. Novichkov, J. T. Penedo, and S. T. Petcov, *Fermion Mass Hierarchies, Large Lepton Mixing and Residual Modular Symmetries*, arXiv:2102.07488.
- B.-Y. Qu, X.-G. Liu, P.-T. Chen, and G.-J. Ding, *Flavor mixing and CP violation from the interplay of $S_4$ modular group and gCP*, arXiv:2106.11659 (v1, Jun 2021).
- S. T. Petcov and M. Tanimoto, *$A_4$ Modular Flavour Model of Quark Mass Hierarchies close to the Fixed Point $\tau=\omega$*, arXiv:2212.13336 (v2, Mar 2023).
- H. B. Câmara, F. R. Joaquim, and J. W. F. Valle, *Dark-sector seeded solution to the strong CP problem*, arXiv:2303.00705 (v2, Nov 2023).
- S. T. Petcov and M. Tanimoto, *$A_4$ Modular Flavour Model of Quark Mass Hierarchies close to the Fixed Point $\tau=i\infty$*, arXiv:2306.05730 (v2, Jul 2023).
- I. de Medeiros Varzielas, M. Levy, J. T. Penedo, and S. T. Petcov, *Quarks at the modular $S_4$ cusp*, arXiv:2307.14410 (v1, Jul 2023).
- S. T. Petcov and M. Tanimoto, *$A_4$ modular invariance and the strong CP problem*, arXiv:2404.00858.
- J. T. Penedo and S. T. Petcov, *Finite modular symmetries and the strong CP problem*, arXiv:2404.08032.
- F. Feruglio, M. Parriciatu, A. Strumia, and A. Titov, *Solving the strong CP problem without axions*, arXiv:2406.01689 (v2, Aug 2024).
- F. Feruglio, A. Marrone, A. Strumia, and A. Titov, *Solving the strong CP problem in string-inspired theories with modular invariance*, arXiv:2505.20395 (v2, Aug 2025).
- M.-C. Chen, X. Li, X.-G. Liu, and M. Ratz, *Modular Flavor Symmetries and Fermion Mass Hierarchies*, arXiv:2506.23343.
- K. S. Babu, S. C. Chandrasekar, and Z. Tavartkiladze, *Fermion Mass Hierarchy and a High Quality Axion From Gauged $U(1)$ Flavor Symmetry*, arXiv:2602.24253 (v2, Oct 2026) — achieves an accidental high-quality axion ("flaccion") in a 2HDM+$X$+$S$ setup where $S$ is introduced for the pseudoscalar Higgs mass and $U(1)_F$ charges are chosen for axion quality.
- S. Centelles Chuliá, X. Li, X.-G. Liu, O. Medina, and J. T. Penedo, *Fermion mass relations in one-parameter modular models*, arXiv:2606.25027 (v2, Nov 2026).
- M. J. Baldwin, K. Harigaya, and I. R. Wang, *Accidentally Stable Dark Matter in a Parity Solution to the Strong CP Problem*, arXiv:2607.20600 (Jul 2026) — derives accidentally stable bi-triplet DM from Parity (imposed for strong CP), rather than strong CP from DM stability.
- N. Arkani-Hamed, C. Figueiredo, L. J. Hall, and C. A. Manzari, *The Very Nearly Right Theory of Flavor*, arXiv:2607.27315 (Jul 2026) — sparse 9-link textures with real determinants, UV completion deferred.
- X.-G. Liu, M. Ratz, and A. Stewart, *Strong $\mathcal{CP}$ and Quark Mass Hierarchies from Modular Invariance*, arXiv:2608.13796 (v1, Aug 2026) — introduces the finite-representation character anomaly $\chi_a^\rho\chi_\eta^{\widetilde{B}_a}=1$ and the supergravity invariant $A_{\mathrm{SG}}$; its explicit $\Delta(384)$ model (`H2+H3`) has only 4 real parameters and does not fit quark observables.
- W.-Y. Ai, *Status of the strong $CP$ problem*, arXiv:2609.00620 (Sep 2026).

No opened paper through Dec 2026 contains Theorem 1's exact iff criterion, the proof that arXiv:2306.05730 identically yields $\det M_q = +1728\,v_q^3\hat{\alpha}'_q\hat{\beta}_q\hat{\gamma}_q\eta^{24}$, the proof that arXiv:2006.10722 Model VII/VIII $M_d$ identically yields $-\sqrt{2}\,\alpha_d\beta_d\gamma_{d2}E_6\eta^6$, the minimal realistic 10-parameter $S'_4$ strong-CP model, or the explicit $\widetilde{B}_h\neq 0$ / $F^\tau$ / Giudice–Masiero audit below.

---

## 3. Conventions, Theorem 1, and Anomaly Corollary

We use the standard $\mathrm{SL}(2,\mathbb{Z})$ generators $S=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$ and $T=\begin{pmatrix}1&1\\0&1\end{pmatrix}$ ($S^2=-\mathbb{1}$, $(ST)^3=-\mathbb{1}$), with $j_\gamma(\tau)=c\tau+d$ and $q=e^{2\pi i\tau}$. The Dedekind eta function obeys $\eta(\tau+1)=e^{i\pi/12}\eta(\tau)$ and $\eta(-1/\tau)=\sqrt{-i\tau}\,\eta(\tau)$, so $\eta^2(\gamma\tau)=\chi_\eta(\gamma)j_\gamma(\tau)\eta^2(\tau)$ with $\chi_\eta(T)=e^{i\pi/6}$ and $\chi_\eta(S)=-i$. (Switching to the convention $S'=-S$ of arXiv:2608.13796 sends $\chi_\eta(S)\mapsto +i$, leaving $\chi_\eta(T)$, $n\bmod 12$, and all anomaly conditions unchanged.)

**Theorem 1.** *Let $K\in\mathbb{Z}_{\ge 0}$ and $n\in\{0,1,\dots,11\}$. The space $M_K(\mathrm{SL}(2,\mathbb{Z}),\chi_\eta^n)$ of holomorphic weight-$K$ modular forms on $\mathrm{SL}(2,\mathbb{Z})$ with multiplier $\chi_\eta^n$ is one-dimensional and spanned by $\eta(\tau)^{2K}$ if and only if*
$$0 \le K \le 11 \quad\text{and}\quad n \equiv K \pmod{12}.$$

*Proof.* Every $f\in M_K(\mathrm{SL}(2,\mathbb{Z}),\chi_\eta^n)$ is a $\mathbb{C}$-linear combination of monomials $\eta(\tau)^{2c}E_4(\tau)^a E_6(\tau)^b$ with $a,b,c\in\mathbb{Z}_{\ge 0}$, $4a+6b+c=K$, and $c\equiv n\pmod{12}$ (cf. arXiv:2608.13796 App. A; indeed, dividing by $\eta^{2n}$ yields a holomorphic form of weight $K-n$ for $\mathrm{SL}(2,\mathbb{Z})$ with trivial multiplier, generated by $E_4, E_6$, and $\Delta=\eta^{24}$). The monomial $(a,b,c)=(0,0,K)$ occurs iff $n\equiv K\pmod{12}$. Assuming $n\equiv K\pmod{12}$, another monomial exists iff there exist $a,b\in\mathbb{Z}_{\ge 0}$ not both zero with $4a+6b = K-c \in 12\mathbb{Z}_{>0}$ and $4a+6b \le K$. Since the smallest positive integer of the form $4a+6b$ divisible by $12$ is $12$ (attained by both $(3,0)$ and $(0,2)$), no second monomial exists iff $K<12$. $\square$

*(Exhaustively cross-checked in `verify_pc004999.py` for $0\le K\le 24$, $0\le n\le 11$.)*

**Corollary 1 (Two-layer SUGRA anomaly matching).** Consider $\mathcal{N}=1$ supergravity with $K=-\ln Y - \ln y + \sum_I y^{-k_I}|\Phi^{(I)}|^2$, $Y=S+\bar{S}-\frac{\delta_{\mathrm{GS}}}{8\pi^2}\ln y$, $y=2\,\mathrm{Im}\,\tau$, $k_{\mathscr{W}}=1$, $k_{H_u}=k_{H_d}=0$, $\chi_{H_u}=\chi_{H_d}=1$, $\kappa_3=1$, and $f_3 = S + \frac{\widetilde{B}_3}{8\pi^2}\ln\eta^2 + c$. In the convention of arXiv:2608.13796 Eqs. (9)–(19),
$$\mathcal{A}_3 = k_{\mathscr{W}}\Bigl[C_3 - \sum_I \ell_3(\mathbf{R}^{(I)}) d_I m_I^{(3)}\Bigr] + \sum_I 2\ell_3(\mathbf{R}^{(I)}) d_I m_I^{(3)} k_I = K_Y + 3,$$
where $K_Y = K_u + K_d = \sum_i(2k_{Q_i}+k_{u_i^c}+k_{d_i^c}-2k_{\mathscr{W}})$ is the modular weight of $\det(Y^u Y^d)$. If $\det Y^q = c_q \eta^{2K_q}$ ($c_q\in\mathbb{R}^\times$), then $\det(Y^u Y^d)$ transforms with character $\chi_Y = (\chi_3^\rho)^{-1} = \chi_\eta^{K_Y}$, so $\chi_3^\rho = \chi_\eta^{-K_Y}$. The finite-character condition $\chi_3^\rho \chi_\eta^{\widetilde{B}_3}=1$ holds with $\widetilde{B}_3 = K_Y$, and the continuous condition $\mathcal{A}_3 = \widetilde{B}_3 - \kappa_3\delta_{\mathrm{GS}}$ fixes $\delta_{\mathrm{GS}} = -3$ (independent of any uniform shift of $k_Q$ with opposite shift of $k_{u^c},k_{d^c}$). Coupling to a threshold-free pure $\mathrm{SU}(3)_h$ hidden sector ($C_h=-\delta_{\mathrm{GS}}=3$, $\widetilde{B}_h=0$, $\kappa_h=1$) with $\mathscr{W}_0 = A e^{-8\pi^2 S/3}$ ($A\in\mathbb{R}$) makes the holomorphic supergravity invariant
$$A_{\mathrm{SG}} = e^{-8\pi^2 f_3}\det(Y^u Y^d)\mathscr{W}_0^{-C_3} = c_u c_d e^{-8\pi^2 c} A^{-3}$$
a real constant, giving $\bar{\theta}=0\pmod{\pi}$ when the gluino phase satisfies $\arg M_3 = -\arg\mathscr{W}_0\pmod{\pi}$.

---

## 4. Audit of Published Modular Flavor Models

All identities below were proved symbolically in `sympy` (modulo the exact modular-form algebraic relations $Y_2^2+2Y_1Y_3=0$ for $A_4$ and $y^2=2xz$ for $S'_4$) and verified to $<5\times 10^{-48}$ in 50-digit `mpmath`:

| Paper | Group | Determinant identity (exact) | $\arg\det(Y^u Y^d)$ / $\arg\det Y^q$ at published $\tau$ | Forces $\bar{\theta}=0$ w/ $\mathcal{O}(1)$ $\delta_{\mathrm{CKM}}$? |
|---|---|---|---|---|
| Okada & Tanimoto (arXiv:1905.13421) | $A_4$ | $\det Y_d = \alpha_d\beta_d\gamma_d E_6(\tau)$ | $\arg\det Y_d = +0.5268\text{ rad}$ ($30.18^\circ$) at $\tau=-0.038+1.05i$ (rel. err. $2.4\times 10^{-48}$) | **No** ($E_6$ phase; $g_{ui}$ complex) |
| Petcov & Tanimoto (arXiv:2212.13336) | $A_4$ | $\det M_q = v_q^3\hat{\alpha}_q\hat{\beta}_q\hat{\gamma}_q E_4(\tau)^3$ ($\forall g_q\in\mathbb{C}$) | $\arg\det(M_u M_d) = +0.9649\text{ rad}$ ($55.29^\circ$) at Table 2 (rel. err. $\le 2.1\times 10^{-48}$) | **No** ($E_4^3$ phase; zero at $\tau=\omega$) |
| Petcov & Tanimoto (arXiv:2306.05730) | $A_4$ | $\det M_q = +1728\,v_q^3\hat{\alpha}'_q\hat{\beta}_q\hat{\gamma}_q\,\eta(\tau)^{24}$ ($\forall g_q\in\mathbb{C}$) | Constant phase ($\chi_3^\rho=1,\widetilde{B}_3=24,\delta_{\mathrm{GS}}=-3$; rel. err. $\le 7.8\times 10^{-50}$) | **$\bar{\theta}=0$, but fails $J_{\mathrm{CP}}$** ($1.95\times 10^{-10}$ at Table 2 with real $g_q$) |
| Liu, Yao, & Ding (arXiv:2006.10722, VII/VIII $M_d$) | $S'_4$ | $\det M_d = -\sqrt{2}\,\alpha_d\beta_d\gamma_{d2}\,E_6(\tau)\eta(\tau)^6$ ($\gamma_{d1}$ drops out) | $\arg(E_6\eta^6) = +0.0820\text{ rad}$ at Model VIII $\tau=0.0617+1.5127i$ (rel. err. $5.4\times 10^{-51}$) | **No** ($E_6$ factor, zero at $\tau=i$) |
| Centelles Chuliá et al. (arXiv:2606.25027, H1–H5) | $\Delta(96)$, $\Delta(384)$ | $K_q=6$, $v_\infty=\tfrac{1}{2}=K_q/12 \implies \det Y_q \propto \eta^{12}$ (H2, H5: $32\,\eta^{12}$) | Constant phase (H2, H5 rel. err. $\le 7.5\times 10^{-50}$ at $\tau=0.21+1.37i$) | **$\bar{\theta}=0$, but overconstrained** (4 real params for pair) |
| Feruglio et al. (arXiv:2505.20395, Eq. 35) | $\mathrm{SL}(2,\mathbb{Z})$ | $\det Y = -\frac{250}{691}(E_4^3-E_6^2)^2 = -\frac{250\cdot 1728^2}{691}\Delta^2$ | Constant phase (rel. err. $4.9\times 10^{-48}$ at $\tau=-0.286+1.096i$) | **Requires tuning** 9 coeffs/sector to Hankel Eisenstein ratios |

*Notes:*
- In arXiv:2306.05730 Eq. (31), Row 1 is $g_q (Y_1^2+2Y_2Y_3)(Y_3,Y_2,Y_1) + (Y_3^2+2Y_1Y_2)(Y_2,Y_1,Y_3)$, so the $g_q$ part is $E_4(\tau)\times(\text{Row 3})$ and drops out of $\det M_q$. The remaining determinant reduces mod $Y_2^2+2Y_1Y_3=0$ to $-(Y_3^2+2Y_1Y_2)^3 = -(Y^{(4)}_{\mathbf{1}'})^3$. By Theorem 1 ($K=4, n=4$), $Y^{(4)}_{\mathbf{1}'}=-12\eta^8$, yielding $+1728\,\eta^{24}$ identically. At Table 2 ($\tau=-0.493+2.459i$, $\beta_d/\alpha'_d=3.33$, $\gamma_d/\alpha'_d=0.98$, $g_d=-0.70$, $\beta_u/\alpha'_u=2.43$, $\gamma_u/\alpha'_u=1.07$, $g_u=-11.8$, with canonical row rescaling $(1, 1/y, 1/y^2)$ where $y=2\,\mathrm{Im}\,\tau$), we reproduce $|V_{us}|=0.2246$, $|V_{cb}|=0.0786$, $|V_{ub}|=0.00366$, and $J_{\mathrm{CP}}=1.95\times 10^{-10}$. Our 120-trial scan of real-$g$ arXiv:2306.05730 (`fit_2306.py`) likewise found $|J_{\mathrm{CP}}|\sim 2\times 10^{-10}$ at best $\chi^2=370.5$ ($\tau=+0.018+2.50i$).
- In arXiv:2606.25027 Table 2, every hierarchy pattern `H1`–`H5` has weight $K_q=3\times 2=6$ and cusp order $p+q$ equal to $N/2$ (`H1`: $3+1=4=8/2$; `H2`: $6+2=8=16/2$; `H3`: $4+1+3=8=16/2$; `H4`: $7+1=8=16/2$; `H5`: $5+3=8=16/2$), hence $v_\infty = 1/2 = K_q/12$. By the valence formula $v_\infty + \frac{1}{2}v_i + \frac{1}{3}v_\omega + \sum_{\tau\in\mathcal{F}^\circ} v_\tau = K_q/12$, all interior and elliptic-point orders vanish, forcing $\det Y_q \propto \eta(\tau)^{12}$ purely from the cusp hierarchy. (For `H2` and `H5`, the explicit theta-constant expressions in Eqs. (52)–(53) give $\det\mathcal{Y}_2 = \det\mathcal{Y}_5 = 32\,\eta^{12}$.)
- For arXiv:2404.00858 and arXiv:2404.08032, every texture with $\det(Y^u Y^d)=\mathrm{const}\neq 0$ contains three nonzero constant entries in each sector, forcing $\det\rho_Q\det\rho_{q^c}=1$ and therefore $\chi_3^\rho = 1$ automatically (hence $\widetilde{B}_3\equiv 0\pmod{12}$ in arXiv:2608.13796 Eq. (13b)).
- In a scan of all $\binom{12}{3}=220$ single-sector $A_4$ quark matrices with $Q\sim\mathbf{3}$ and $q_i^c\sim\mathbf{1}^{l_i}$, $k_Q+k_{q_i^c}\in\{2,4,6,8\}$ (as in arXiv:2012.13390), exactly 6 force pure-$\eta$ determinants identically (3 with $K=8, n_Y=8$, 3 parameters; 3 with $K=12, n_Y=0$, 4 parameters of the arXiv:2306.05730 type); none of the 12 inequivalent pairs achieved $\chi^2<49$ in a 40-trial scan (best was $K=(12,12)$ with shifted $u^c,d^c$ singlets at $\chi^2=49.6$, $\tau=+0.450+0.927i$).

---

## 5. Minimal Realistic 10-Parameter $S'_4$ Strong-CP Quark Model

### 5.1 Basis of $S'_4$ modular forms

Following arXiv:2006.10722 Eq. (17), define the weight-1 eta quotients
$$e_1(\tau)=\frac{\eta^4(4\tau)}{\eta^2(2\tau)},\qquad e_2(\tau)=\frac{\eta^{10}(2\tau)}{\eta^4(4\tau)\eta^4(\tau)},\qquad e_3(\tau)=\frac{\eta^4(2\tau)}{\eta^2(\tau)},$$
and set $(x,y,z) := (e_2,\,2\sqrt{2}\,e_3,\,4e_1)$, which satisfy the exact quadratic relation $y^2 = 2xz$. (Note the minor typographical denominator $\eta^2(2\tau)$ in the HTML of arXiv:2006.10722 Eq. (17) for $e_3$; the $q$-expansion in Eq. (18) confirms $\eta^2(\tau)$.)

In this basis, $Y^{(1)}_{\hat{\mathbf{3}}'}=(x,y,z)^T$ transforms as $Y(\gamma\tau)=j_\gamma(\tau)\rho_{\hat{\mathbf{3}}'}(\gamma)Y(\tau)$ with
$$\rho_{\hat{\mathbf{3}}'}(T)=\mathrm{diag}(1,i,-1),\qquad \rho_{\hat{\mathbf{3}}'}(S)=-i\begin{pmatrix}\tfrac{1}{2}&\tfrac{1}{\sqrt{2}}&\tfrac{1}{2}\\\tfrac{1}{\sqrt{2}}&0&-\tfrac{1}{\sqrt{2}}\\\tfrac{1}{2}&-\tfrac{1}{\sqrt{2}}&\tfrac{1}{2}\end{pmatrix}.$$
We label the 1D characters by $\chi_n(T)=e^{i\pi n/6}$, $\chi_n(S)=(-i)^n$ ($n\in\{0,3,6,9\}$): $\mathbf{1}=\chi_0$, $\hat{\mathbf{1}}=\chi_3$, $\mathbf{1}'=\chi_6$, $\hat{\mathbf{1}}'=\chi_9$, and write $\mathbf{3}_m := \hat{\mathbf{3}}'\otimes\chi_m$ ($\hat{\mathbf{3}}'=\mathbf{3}_0$, $\mathbf{3}'=\mathbf{3}_3$, $\hat{\mathbf{3}}=\mathbf{3}_6$, $\mathbf{3}=\mathbf{3}_9$). With $P=\begin{pmatrix}0&0&1\\0&-1&0\\1&0&0\end{pmatrix}$, one has $\rho_{\mathbf{3}}^T P \rho_{\mathbf{3}} = P$, so the invariant bilinear of $Q\sim\mathbf{3}$ and $Y\sim\mathbf{3}_m$ is $Q^T P Y = Q_1 Y_3 - Q_2 Y_2 + Q_3 Y_1$ transforming as $\chi_{(m-9)\bmod 12}$.

Exact polynomial forms (all verified under $S$ and $T$ to $2.3\times 10^{-49}$ in `verify_pc004999.py`):
- $E_4 = x^4 + 14x^2 z^2 + z^4$, $\quad E_6 = x^6 - 33x^4 z^2 - 33x^2 z^4 + z^6$,
- $Y^{(3)}_{\hat{\mathbf{1}}} = y(x^2-z^2) = 2\sqrt{2}\,\eta(\tau)^6$,
- $Y^{(1)}_{\hat{\mathbf{3}}'} = (x,\,y,\,z)^T$,
- $Y^{(2)}_{\mathbf{3}} = \bigl(-yz,\,\tfrac{1}{2}(-x^2+z^2),\,xy\bigr)^T$,
- $Y^{(3)}_{\hat{\mathbf{3}}'} = \bigl(x(-\tfrac{1}{5}x^2+z^2),\,\tfrac{2}{5}y(x^2+z^2),\,z(x^2-\tfrac{1}{5}z^2)\bigr)^T$,
- $Y^{(3)}_{\hat{\mathbf{3}}} = \bigl(z(3x^2+z^2),\,-4xyz,\,x(x^2+3z^2)\bigr)^T$,
- $Y^{(4)}_{\mathbf{3}} = \bigl(yz(-7x^2-z^2),\,x^4-z^4,\,xy(x^2+7z^2)\bigr)^T$,
- Weight-5 basis for $\hat{\mathbf{3}}'$: $Y^{(5)}_{\hat{\mathbf{3}}',a} = E_4 Y^{(1)}_{\hat{\mathbf{3}}'}$, $Y^{(5)}_{\hat{\mathbf{3}}',b} = Y^{(3)}_{\hat{\mathbf{1}}} Y^{(2)}_{\mathbf{3}}$,
- Weight-6 singlet-coupled $\mathbf{3}'$: $Y^{(6)}_{\mathbf{3}'} = Y^{(3)}_{\hat{\mathbf{1}}} Y^{(3)}_{\hat{\mathbf{3}}'}$,
- Weight-6 basis for $\mathbf{3}$: $Y^{(6)}_{\mathbf{3},a} = E_4 Y^{(2)}_{\mathbf{3}}$, $Y^{(6)}_{\mathbf{3},b} = Y^{(3)}_{\hat{\mathbf{1}}} Y^{(3)}_{\hat{\mathbf{3}}}$.

### 5.2 Field assignments, superpotential, and 3-line determinant proof

We found the model by scanning all $\binom{10}{3}=120$ valid single-sector $S'_4$ assignments with $Q\sim\mathbf{3}$ and $q_i^c$ in 1D irreps of effective weight $1\le k'_i\le 6$: exactly 12 force $\det Y^q\propto\eta^{2K_q}$ identically (7 with 3 real parameters, 5 with 4 real parameters). Of the $\binom{5}{2}+5=15$ unordered $(4\text{-param})^2$ pairs (10 real parameters total), the unique pair reaching $\chi^2<20$ in a 45-trial scan per pair is:

- $Q \sim (\mathbf{3}, k_Q=1)$, $H_u, H_d \sim (\mathbf{1}, 0)$, $k_{\mathscr{W}} = 1$ (so every quark has strictly positive integer modular weight),
- $(u^c, c^c, t^c) \sim (\hat{\mathbf{1}}', \hat{\mathbf{1}}', \mathbf{1}')$ with $k_{u^c} = (1, 5, 6)$ (effective Yukawa weights $k_Q+k_{u^c}-k_{\mathscr{W}} = (1, 5, 6)$),
- $(d^c, s^c, b^c) \sim (\mathbf{1}, \mathbf{1}, \mathbf{1})$ with $k_{d^c} = (2, 4, 6)$ (effective Yukawa weights $(2, 4, 6)$).

Under $\gamma=-\mathbb{1}$ ($\mathbb{Z}_4^R$ of arXiv:2608.13796), $Q$ transforms with $(-1)^{-1}(+1)=-1$, $u_{1,2}^c$ with $(-1)^{-1,-5}(-1)=+1$, $u_3^c$ with $(-1)^{-6}(+1)=+1$, $d_{1,2,3}^c$ with $(-1)^{-2,-4,-6}(+1)=+1$, and $H_{u,d}$ with $+1$, so every Yukawa operator transforms by $-1=(-1)^{-k_{\mathscr{W}}}$. Imposing gCP forces all 8 superpotential couplings $\alpha_u, \beta_{u1}, \beta_{u2}, \gamma_u, \alpha_d, \beta_d, \gamma_{d1}, \gamma_{d2}$ to be real, leaving $\tau$ as the sole CP-breaking spurion.

Writing $r(Y) := (PY)^T = (Y_3, -Y_2, Y_1)$, the quark Yukawa matrices are (in RL convention $W_q = (q^c)^T Y^q Q H_q$):
$$Y^u(\tau) = \alpha_u \begin{pmatrix} r\bigl(Y^{(1)}_{\hat{\mathbf{3}}'}\bigr) \\ \tilde{\beta}_{u1}\,r\bigl(E_4 Y^{(1)}_{\hat{\mathbf{3}}'}\bigr) + \tilde{\beta}_{u2}\,r\bigl(Y^{(3)}_{\hat{\mathbf{1}}} Y^{(2)}_{\mathbf{3}}\bigr) \\ \tilde{\gamma}_u\,r\bigl(Y^{(3)}_{\hat{\mathbf{1}}} Y^{(3)}_{\hat{\mathbf{3}}'}\bigr) \end{pmatrix},\qquad
Y^d(\tau) = \alpha_d \begin{pmatrix} r\bigl(Y^{(2)}_{\mathbf{3}}\bigr) \\ \tilde{\beta}_d\,r\bigl(Y^{(4)}_{\mathbf{3}}\bigr) \\ \tilde{\gamma}_{d1}\,r\bigl(E_4 Y^{(2)}_{\mathbf{3}}\bigr) + \tilde{\gamma}_{d2}\,r\bigl(Y^{(3)}_{\hat{\mathbf{1}}} Y^{(3)}_{\hat{\mathbf{3}}}\bigr) \end{pmatrix},$$
with $\tilde{\beta}_{ui}=\beta_{ui}/\alpha_u$, $\tilde{\gamma}_u=\gamma_u/\alpha_u$, $\tilde{\beta}_d=\beta_d/\alpha_d$, $\tilde{\gamma}_{di}=\gamma_{di}/\alpha_d$.

**Proposition 1 (Exact determinant identity).** *For all $\tau\in\mathbb{H}$ and all $\alpha_q,\tilde{\beta},\tilde{\gamma}\in\mathbb{C}$,*
$$\det Y^u(\tau) = -\frac{288}{5}\,\alpha_u^3 \tilde{\beta}_{u2} \tilde{\gamma}_u\,\eta(\tau)^{24},\qquad \det Y^d(\tau) = -288\,\alpha_d^3 \tilde{\beta}_d \tilde{\gamma}_{d2}\,\eta(\tau)^{24}.$$

*Proof.* In $Y^u$, subtract $\tilde{\beta}_{u1} E_4$ times Row 1 from Row 2 (eliminating $\tilde{\beta}_{u1}$), then factor $Y^{(3)}_{\hat{\mathbf{1}}}=2\sqrt{2}\,\eta^6$ from Rows 2 and 3. The remaining determinant lies in $M_6(\mathrm{SL}(2,\mathbb{Z}), \chi_\eta^6)$, which by Theorem 1 is $\mathbb{C}\cdot\eta^{12}$. Thus $\det Y^u \propto \eta^{24}$; expanding in $(x,y,z)$ mod $y^2=2xz$ (`verify_pc004999.py`) yields $-\frac{9}{10}\tilde{\beta}_{u2}\tilde{\gamma}_u (Y^{(3)}_{\hat{\mathbf{1}}})^4 = -\frac{288}{5}\tilde{\beta}_{u2}\tilde{\gamma}_u\eta^{24}$ (times $\alpha_u^3$). Likewise, in $Y^d$, subtract $\tilde{\gamma}_{d1} E_4$ times Row 1 from Row 3 (eliminating $\tilde{\gamma}_{d1}$) and factor $Y^{(3)}_{\hat{\mathbf{1}}}$ from Row 3; the remaining determinant lies in $M_9(\mathrm{SL}(2,\mathbb{Z}), \chi_\eta^9)=\mathbb{C}\cdot\eta^{18}$ by Theorem 1, giving $-\frac{9}{2}\tilde{\beta}_d\tilde{\gamma}_{d2}(Y^{(3)}_{\hat{\mathbf{1}}})^4 = -288\tilde{\beta}_d\tilde{\gamma}_{d2}\eta^{24}$ (times $\alpha_d^3$). $\square$

### 5.3 Full anomaly cancellation (including an illustrative lepton sector)

For $\mathrm{SU}(3)_c$ with $\kappa_3=1$, $k_{\mathscr{W}}=1$, $k_{H_u}=k_{H_d}=0$:
$$\mathcal{A}_3 = 1\cdot\bigl[3 - (3+\tfrac{3}{2}+\tfrac{3}{2})\bigr] + \bigl(6\cdot 1 + 12 + 12\bigr) = 27,\qquad \chi_3^\rho = (\det\rho_{\mathbf{3}})^2 (\chi_9^2\chi_6)(1^3) = \chi_{24} = 1.$$
Thus $\widetilde{B}_3 = 24$ satisfies $\chi_3^\rho \chi_\eta^{\widetilde{B}_3}=1$ and fixes $\delta_{\mathrm{GS}}=\widetilde{B}_3-\mathcal{A}_3 = -3$, matching a threshold-free pure $\mathrm{SU}(3)_h$ condensate $\mathscr{W}_0 = A e^{-8\pi^2 S/3}$ ($C_h=3$, $\widetilde{B}_h=0$, $\kappa_h=1$). Then
$$A_{\mathrm{SG}} = \frac{288^2}{5}\,e^{-8\pi^2 c}\,\alpha_u^3 \alpha_d^3 \tilde{\beta}_{u2}\tilde{\gamma}_u\tilde{\beta}_d\tilde{\gamma}_{d2}\,A^{-3}\in\mathbb{R}.$$
Flipping the overall sign $\alpha_u\to -\alpha_u$ leaves all quark masses, mixing angles, and $\delta_{\mathrm{CKM}}$ invariant and sets the coefficient strictly positive ($\bar{\theta}=0$, not $\pi$).

To verify that electroweak anomalies can also be cancelled simultaneously with non-negative weights (without claiming a lepton mass fit), take e.g. singlet leptons $L\sim(\hat{\mathbf{1}}', 2)\oplus(\mathbf{1}, 0)\oplus(\mathbf{1}, 0)$ ($\sum k_L = 2$, $n_L=9$) and $e^c\sim(\mathbf{1}, 2)\oplus(\mathbf{1}, 1)\oplus(\mathbf{1}, 1)$ ($\sum k_{e^c}=4$, $n_{e^c}=0$):
- $\mathrm{SU}(2)_L$: $\mathcal{A}_2 = 6$, $\chi_2^\rho = \chi_9$, $\widetilde{B}_2 = \mathcal{A}_2 + \delta_{\mathrm{GS}} = 3$, and $\chi_2^\rho \chi_\eta^{\widetilde{B}_2} = \chi_{12} = 1$.
- $\mathrm{U}(1)_Y$: in $Y$-normalization ($\ell_Y = Y^2$, $\kappa_Y = 5/3$), $\mathcal{A}_Y = 40$, $\widetilde{B}_Y = 40 + \frac{5}{3}(-3) = 35$ (in GUT normalization $\frac{3}{5}Y^2$: $\mathcal{A}_1=24$, $\widetilde{B}_1=21$, $\kappa_1=1$), and $\sum_I 2 Y_I^2 m_I n_I = 64 + 9 = 73 \equiv 1\pmod{12}$ cancels $\widetilde{B}_Y \equiv 11\pmod{12}$ (noting the usual $\mathrm{U}(1)_Y$ branch subtlety: in the integer-$6Y$ normalization $2(6Y)^2 m_I\in\mathbb{Z}$, both sides are $0\pmod{12}$).

### 5.4 Benchmark fit to GUT-scale quark data (50-digit verification)

Fitting the 8 dimensionless observables of arXiv:2505.20395 Table 1 ($M_{\mathrm{GUT}}\approx 2\times 10^{16}\text{ GeV}$, $M_{\mathrm{SUSY}}=10\text{ TeV}$, $\tan\beta=10$, $v=174\text{ GeV}$):
$$\begin{aligned}
\tau &= -0.4746262848030465 + 0.9234481320858098\,i \quad (|\tau|=1.03828>1,\; |q|=3.021\times 10^{-3}), \\
\alpha_u &= -1.185301\times 10^{-3},\quad \tilde{\beta}_{u1} = -44.129287,\quad \tilde{\beta}_{u2} = +748.707693,\quad \tilde{\gamma}_u = +8.503577\times 10^{-3}, \\
\alpha_d &= +1.716429\times 10^{-2},\quad \tilde{\beta}_d = +4.158582\times 10^{-2},\quad \tilde{\gamma}_{d1} = -11.646703,\quad \tilde{\gamma}_{d2} = -1.497191\times 10^{-2}.
\end{aligned}$$
All 8 dimensionless observables reproduce Table 1 central values to 10+ digits ($\chi^2 = 1.187\times 10^{-21}$):
- $m_u/m_c = 1.930\times 10^{-3}$, $m_c/m_t = 2.820\times 10^{-3}$, $m_d/m_s = 5.050\times 10^{-2}$, $m_s/m_b = 1.820\times 10^{-2}$,
- $\sin^2\theta_{12}=5.080\times 10^{-2}$ ($|V_{us}|=0.22539$), $\sin^2\theta_{13}=1.220\times 10^{-5}$ ($|V_{ub}|=0.003493$), $\sin^2\theta_{23}=1.610\times 10^{-3}$ ($|V_{cb}|=0.04012$),
- $\delta_{\mathrm{CKM}}/\pi = +0.38500$ ($+69.30^\circ$), $J_{\mathrm{CP}} = +2.8765\times 10^{-5}$,
- Physical GUT-scale singular values: $y_{u,c,t} = (2.751\times 10^{-6},\,1.425\times 10^{-3},\,0.5054)$ ($m_t=87.5\text{ GeV}$), $y_{d,s,b} = (5.149\times 10^{-5},\,1.020\times 10^{-3},\,0.05603)$ ($m_b=0.97\text{ GeV}$),
- Relative error of $\det(Y^u Y^d)$ vs $\frac{288^2}{5}\alpha_u^3\alpha_d^3\tilde{\beta}_{u2}\tilde{\gamma}_u\tilde{\beta}_d\tilde{\gamma}_{d2}\eta^{48}$: $1.02\times 10^{-48}$, with coefficient sign $+1$ ($\bar{\theta}=0$).

*(Caveat on parameter naturalness: in the canonically normalized basis $y^{k_I/2}$, the ratios span $0.039$ to $2554$ for $Y^u$ and $0.051$ to $39.7$ for $Y^d$, partly reflecting the unnormalized polynomial norms of $Y^{(5)}_{\hat{\mathbf{3}}',b}$ and $Y^{(6)}_{\mathbf{3}'} \propto q^{1/4}$ near $\tau$ — comparable to hierarchy factors in other weight-6 modular fits such as arXiv:2006.10722.)*

### 5.5 Convergence check

| `mp.dps` | $N_{\mathrm{terms}}$ | Rel. err. of $\det(Y^uY^d)$ identity | Rel. err. $\det$ vs ref | Rel. err. $J_{\mathrm{CP}}$ vs ref | $|\delta-\delta_{\mathrm{ref}}|$ [deg] |
|---:|---:|---:|---:|---:|---:|
| 30 | 60 | $2.91\times 10^{-29}$ | $8.59\times 10^{-30}$ | $1.52\times 10^{-25}$ | $9.60\times 10^{-24}$ |
| 30 | 120 | $2.91\times 10^{-29}$ | $8.59\times 10^{-30}$ | $1.52\times 10^{-25}$ | $9.60\times 10^{-24}$ |
| 50 | 120 | $9.70\times 10^{-49}$ | $6.99\times 10^{-49}$ | $4.42\times 10^{-46}$ | $5.25\times 10^{-46}$ |
| 50 | 180 | $9.70\times 10^{-49}$ | $6.99\times 10^{-49}$ | $4.42\times 10^{-46}$ | $5.25\times 10^{-46}$ |
| 80 | 240 | $5.77\times 10^{-79}$ | 0 (ref) | 0 (ref) | 0 (ref) |

Results are completely converged to the working precision (and unchanged when going beyond our relied-on `dps=50, N=180` to `dps=80, N=240`).

---

## 6. Radiative, Supergravity, Giudice–Masiero, and Higher-Dimension Audit

### 6.1 What survives

1. **Exact SUSY and non-minimal matter Kähler metrics.** Canonical normalization $K_{I\bar{J}}=(Z^\dagger Z)_{I\bar{J}}$ multiplies $\det(Y^u Y^d)$ by $\det(Z^\dagger Z)^{-1}>0$, leaving $\arg A_{\mathrm{SG}}$ invariant.
2. **Higher-dimension superpotential operators $(H_u H_d)^n Q q^c H_q/\Lambda^{2n}$ ($n\ge 1$).** Because $k_{H_u}=k_{H_d}=0$ and $\rho_{H_u}=\rho_{H_d}=\mathbf{1}$, every insertion of $(H_u H_d)^n$ carries zero modular weight and trivial $S'_4$ representation; thus it shifts only the real couplings $(\alpha_q,\beta_{q},\gamma_{q})$ in the same modular-form bases and preserves Proposition 1 identically to all orders in $n$.
3. **Exact no-scale $F^\tau\equiv 0$ for $\widetilde{B}_h=0$, $n=1$, $C_h=-\delta_{\mathrm{GS}}=3$.** For $K=-\ln Y - \ln y$ and $\mathscr{W}_0 = A e^{-8\pi^2 S/3}$, $G = K + \ln|\mathscr{W}_0|^2 = -\frac{8\pi^2}{3}Y - \ln Y + \ln|A|^2$ depends solely on $Y$. Direct inversion of $K_{I\bar{J}}$ gives $K^{\tau\bar{S}}G_{\bar{S}} + K^{\tau\bar{\tau}}G_{\bar{\tau}} = +iy - iy \equiv 0$, so $F^\tau\equiv 0$ identically (verified to $<10^{-50}$). Hence $M_3^{\mathrm{tree}}$ and $M_3^{\mathrm{KL}}$ align strictly with $\overline{\mathscr{W}}_0$, and dilaton-dominated soft terms remain universal ($m_{\tilde{q}}^2=m_{3/2}^2\mathbf{1}_3$, $A^q=A_0 Y^q$) even with non-minimal $S$-independent matter Kähler metrics.
4. **Heavy vector-like colored thresholds.** Modular-covariant pairs with mass $M(\tau)$ shift $f_3^{\mathrm{IR}} = f_3^{\mathrm{UV}} - \frac{1}{8\pi^2}\ln M(\tau)$, leaving $A_{\mathrm{UV}}=A_{\mathrm{IR}}$ (as in arXiv:2608.13796 App. E).

### 6.2 Sharp obstructions (why extra UV assumptions remain necessary)

1. **Holomorphic moduli-stabilization no-go.** To keep $A_{\mathrm{SG}}$ invariant while stabilizing $\tau$ via $\mathscr{W}_0(S,\tau) = A e^{-8\pi^2 S/3} H(\tau)$, $H$ must be modular-invariant and holomorphic on $\mathbb{H}^*$. If $H$ is non-constant, it either possesses a zero in $\mathcal{F}$ (introducing a pole in $A_{\mathrm{SG}}$ and spoiling $\operatorname{div} A_{\mathrm{SG}}=0$) or a pole/essential singularity at $\tau=i\infty$. Meanwhile, with $H=1$ and $\widetilde{B}_h=0$, the scalar potential $V=|A|^2 e^{-8\pi^2 Y/3}Y^{-1}[(1+\frac{8\pi^2}{3}Y)^2-3]$ is completely flat in $\mathrm{Re}\,\tau$ and exhibits Dine–Seiberg runaway in $Y$.
2. **Generic hidden threshold $\widetilde{B}_h\neq 0$ generates $F^\tau\neq 0$ and gluino phase misalignment.** With $\mathscr{W}_0 = A e^{-8\pi^2 S/C_h}\eta^{-2\widetilde{B}_h/C_h}$ ($C_h=\widetilde{B}_h-\delta_{\mathrm{GS}}$), $G_\tau$ acquires $-\frac{i\pi\widetilde{B}_h}{6 C_h}E_2(\tau)$, so $F^\tau\neq 0$. Evaluating $\Delta\bar{\theta}_{\mathrm{gluino}}^{\mathrm{tree}} = 3\arctan(\mathrm{Im}\,M_3^{\mathrm{tree}}/\mathrm{Re}\,M_3^{\mathrm{tree}})$ and the modular-invariant 1-loop Kaplunovsky–Louis combination
   $$M_3^{\mathrm{KL}} \propto F^S \kappa_3 + F^\tau\Bigl(\frac{i\widetilde{B}_3}{48\pi}\widehat{E}_2 + \frac{i\kappa_3\delta_{\mathrm{GS}}}{8\pi^2 y} + \frac{ic_3 a}{8\pi^2 y Y}\Bigr),\qquad \widehat{E}_2 = E_2 - \frac{3}{\pi\,\mathrm{Im}\,\tau},$$
   at $\mathrm{Re}\,S=2$ and $\tau=\tau_{\mathrm{bf}}$ (and at arXiv:2505.20395's $\tau=-0.286+1.096i$):

   | Case | $|F^\tau/F^S|$ | $\Delta\bar{\theta}_{\mathrm{gluino}}^{\mathrm{tree}}$ | $\Delta\bar{\theta}_{\mathrm{gluino}}^{\mathrm{KL}}$ |
   |---|---:|---:|---:|
   | $S'_4$: $\widetilde{B}_h=0, C_h=3, \delta_{\mathrm{GS}}=-3, \widetilde{B}_3=24$ | $0$ | $0$ | $0$ |
   | $S'_4$: $\widetilde{B}_h=-3, C_h=3, \delta_{\mathrm{GS}}=-6, \widetilde{B}_3=21$ | $1.55\times 10^{-4}$ | $+2.53\times 10^{-5}$ | $+5.28\times 10^{-8}$ |
   | $S'_4$: $\widetilde{B}_h=+3, C_h=3, \delta_{\mathrm{GS}}=0, \widetilde{B}_3=27$ | $1.62\times 10^{-4}$ | $-2.64\times 10^{-5}$ | $+7.5\times 10^{-56}$ |
   | $S'_4$: $\widetilde{B}_h=+6, C_h=9, \delta_{\mathrm{GS}}=-3, \widetilde{B}_3=26$ | $3.11\times 10^{-4}$ | $-5.45\times 10^{-5}$ | $-5.32\times 10^{-8}$ |
   | arXiv:2505.20395: $\widetilde{B}_h=-3, C_h=3, \delta_{\mathrm{GS}}=-6, \widetilde{B}_3=45$ | — | $+1.19\times 10^{-4}$ | $+1.31\times 10^{-7}$ |

   (When $\delta_{\mathrm{GS}}=0$, $F^\tau\propto\overline{\widehat{E}_2}$, so $F^\tau\widehat{E}_2\in\mathbb{R}$ cancels $\Delta\bar{\theta}^{\mathrm{KL}}$ while leaving $\Delta\bar{\theta}^{\mathrm{tree}}\sim 10^{-5}$ nonzero; when $\delta_{\mathrm{GS}}\neq 0$, both exceed $10^{-10}$ by 2–6 orders of magnitude.)
   **Level-$N$ cusp decoupling:** because $\mathrm{Im}\,E_2(\tau)\sim -24|q|\sin(2\pi\mathrm{Re}\,\tau)$ is level-1, scanning $\mathrm{Im}\,\tau$ at $\mathrm{Re}\,\tau=0.25$ ($\widetilde{B}_h=-3,\delta_{\mathrm{GS}}=-6,\widetilde{B}_3=21,\mathrm{Re}\,S=2$) yields:
   - $\mathrm{Im}\,\tau = 2.0$: $|q|=3.49\times 10^{-6}$, $\Delta\bar{\theta}^{\mathrm{tree}}=-3.95\times 10^{-7}$, $\Delta\bar{\theta}^{\mathrm{KL}}=-8.12\times 10^{-10}$;
   - $\mathrm{Im}\,\tau = 3.0$: $|q|=6.51\times 10^{-9}$, $\Delta\bar{\theta}^{\mathrm{tree}}=-1.09\times 10^{-9}$, $\Delta\bar{\theta}^{\mathrm{KL}}=-2.23\times 10^{-12}$;
   - $\mathrm{Im}\,\tau = 4.0$: $|q|=1.22\times 10^{-11}$, $\Delta\bar{\theta}^{\mathrm{tree}}=-2.70\times 10^{-12}$, $\Delta\bar{\theta}^{\mathrm{KL}}=-5.48\times 10^{-15}$ (while a level-16 expansion parameter $\varepsilon = e^{-\pi\mathrm{Im}\,\tau/8}$ remains $0.208$).
   - $\mathrm{Im}\,\tau = 5.5$: $|q|=9.81\times 10^{-16}$, $\Delta\bar{\theta}^{\mathrm{tree}}=-2.99\times 10^{-16}$, $\Delta\bar{\theta}^{\mathrm{KL}}=-6.02\times 10^{-19}$ ($\varepsilon=0.115$).
   Thus moderate-$\mathrm{Im}\,\tau$ models require $\widetilde{B}_h=0$, whereas large-$\mathrm{Im}\,\tau$ high-level ($N\ge 16$) models automatically suppress $\Delta\bar{\theta}_{\mathrm{gluino}}$ even with $\widetilde{B}_h\neq 0$.

3. **1-loop and 2-loop $F^\tau$-mediated quark-mass phases (order-of-magnitude estimates).** For $\widetilde{B}_h=-3,\delta_{\mathrm{GS}}=-6,\widetilde{B}_3=21,\mathrm{Re}\,S=2$ at $\tau_{\mathrm{bf}}$ (where $|F^\tau/M_3|=5.82\times 10^{-4}$ and $|F^\tau|^2/(y^2 m_{3/2}^2)=1.34\times 10^{-3}$), the non-degenerate weights $k_{u^c}=(1,5,6)$, $k_{d^c}=(2,4,6)$ split soft squark masses by $-k_i |F^\tau|^2/y^2$ while $A^q_{ij}\supset F^\tau\partial_\tau Y^q_{ij}$. The weighted trace $\mathrm{Tr}[\mathrm{diag}(k_{q^c})(\partial_\tau Y^q)(Y^q)^{-1}]$ is $(-0.37+34.77i)$ for $u$ and $(-0.33+31.40i)$ for $d$ (while the unweighted trace satisfies Jacobi's identity $\mathrm{Tr}[(Y^q)^{-1}\partial_\tau Y^q]=2\pi i E_2(\tau)$ to $<10^{-21}$). Using $\alpha_s=0.04$ and $\ln(M_{\mathrm{Pl}}/M_{\mathrm{SUSY}})=32$:
   - 1-loop estimate: $\frac{\alpha_s}{3\pi}\frac{|F^\tau|^2}{y^2 m_{3/2}^2}\bigl|\mathrm{Im}[(F^\tau/M_3)\sum_q\mathrm{Tr}(k_{q^c}\partial_\tau Y^q (Y^q)^{-1})]\bigr| \approx 6.2\times 10^{-8}$;
   - 2-loop RG $Y^{u\dagger}Y^u$ estimate (using $Q$-space trace $\mathrm{Tr}[(Y^{u\dagger}Y^u)(Y^d)^{-1}\partial_\tau Y^d]=-5.46-6.08i$): $\frac{\alpha_s}{3\pi}\frac{32}{16\pi^2}\bigl|\mathrm{Im}[(F^\tau/M_3)\mathrm{Tr}(Y^{u\dagger}Y^u (Y^d)^{-1}\partial_\tau Y^d)]\bigr| \approx 3.5\times 10^{-6}$.
   Both are order-of-magnitude single-insertion estimates (not exact multi-loop matching coefficients) that exceed $10^{-10}$ when $\widetilde{B}_h\neq 0$, reinforcing the need for $F^\tau=0$ (or cusp suppression).

4. **Marginal Giudice–Masiero operator.** With $k_{H_u}=k_{H_d}=0$ and $\rho_{H_u}=\rho_{H_d}=\mathbf{1}$, the dimension-2 Kähler operator
   $$\mathscr{K} \supset c_0 H_u H_d + c_{\mathrm{GM}}\,f_{\mathrm{GM}}(\tau,\bar{\tau})\,H_u H_d + \mathrm{h.c.},\qquad f_{\mathrm{GM}} = (2\,\mathrm{Im}\,\tau)^{12} E_4(\tau)^3\overline{E_6(\tau)^2},$$
   with $c_0, c_{\mathrm{GM}}\in\mathbb{R}$, is invariant under $G_{\mathrm{SM}}$, $\mathrm{SL}(2,\mathbb{Z})$, $\mathbb{Z}_4^R$, and CP, and is smooth everywhere on $\mathbb{H}$. It induces a complex $B\mu$ and shifts $\bar{\theta}$ by $-3\arg(B\mu)$. At $\tau_{\mathrm{bf}}$ (for $c_0=c_{\mathrm{GM}}=1$), $|f_{\mathrm{GM}}|=294.7$ and $-3\arg(1+f_{\mathrm{GM}})=+3.60\text{ rad}$ (and even a bounded modular-invariant variant $E_4^3\overline{E_6}^2/(|E_4|^6+|E_6|^4)$ gives $|f|=5.93\times 10^{-3}$ and $-3\arg(1+f)=+1.66\times 10^{-2}\text{ rad}$). Suppressing this term requires UV structure beyond bottom-up modular invariance (e.g., sequestering or a Kim–Nilles completion with real singlet VEV).

5. **Discrete representation/weight selection.** While zero superpotential coefficients are tuned, the pure-$\eta$ determinant still depends on choosing one of the 12 (out of 120) $S'_4$ single-sector assignments (and 1 of 15 $(4\text{-param})^2$ pairs fitted the data). We did not derive those weights from an independent UV principle or from fitting quark data alone.

---

## 7. Reproduction

Single CPU core, `<4 GB` RAM, ~20 s runtime:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=./.tmp/PC-004999 python3 submission/PC-004999/verify_pc004999.py
```
Outputs `submission/PC-004999/results_data.json` containing every numerical value quoted above.
