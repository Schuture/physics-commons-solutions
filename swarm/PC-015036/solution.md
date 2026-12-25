# PC-015036: Universal Quantum Contribution to the Schwarzschild Gravitational Quadrupolar Love Number

**Verdict: `partial`.** We establish the exact PM/loop classification, UV-versus-IR non-renormalization structure on Ricci-flat Schwarzschild, quantum-state separation, and low-frequency on-shell graviton Compton mapping (including exact algebraic verification of prior 1PM and Hawking-sum-rule benchmarks); we compute exactly the 1-loop **conformal-anomaly (Riegert/Page)** contribution to both polar ($\lambda_E$) and axial ($\lambda_B$) $\ell=2$ tidal actions at $\mathcal{O}(\hbar r_{\rm h}^3 \ln(L_{\rm IR}/r_{\rm h}))$ **and prove rigorously via Weyl-splitting dependence that $\Gamma_{\rm anom}$ alone is incomplete** because $\Gamma^{(1)}[\tilde{g}]$ contributes at the same order; and we compute a complete, gauge-invariant, IR-finite **1-loop 2PM** quantum spin-2 Compton absorptive observable $\mathrm{Im}_s\mathcal{M}_{\rm WL}(\omega,\theta)$ at $\mathcal{O}(G^3 M^2 \hbar \omega^3)$ for minimal scalar and photon loops (distinct from the static 3PM $\omega^4$ Love operator). The **complete** 3PM (1 quantum + 2 classical loops) graviton+ghost+matter beta functions $\beta_{\lambda_E},\beta_{\lambda_B}$ (equivalently the non-anomaly functional $\Gamma^{(1)}[\tilde{g}]$ in the Boulware vacuum) and the finite local matching constants remain **open**.

All scripts live in `submission/PC-015036/` and reproduce every numerical and symbolic claim below with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` (commands in §6).

---

## 1. Conventions, Definitions, and Exact PM/Loop Classification

Work in $D=4$ asymptotically flat spacetime with $c=1$, Schwarzschild radius $r_{\rm h}=2GM$, Planck length $\ell_{\rm pl}^2 = G\hbar$, **unreduced** Planck mass $M_{\rm pl}^2 = \hbar/G = \ell_{\rm pl}^{-2}$ (as in arXiv:2609.25875v2), and **reduced** Planck mass $m_{\rm Pl}^2 = \hbar/(8\pi G) = M_{\rm pl}^2/(8\pi)$ (as in Kim & Shim, PRD 104, 046022, 2021 / arXiv:2011.03337).

The leading worldline quadrupolar tidal action is
$$S_{\rm tidal} \supset \int d\tau \left[ C_E\, E_{\mu\nu} E^{\mu\nu} + C_B\, B_{\mu\nu} B^{\mu\nu} \right], \qquad E_{\mu\nu} = R_{\mu\alpha\nu\beta} u^\alpha u^\beta, \quad B_{\mu\nu} = \widetilde{R}_{\mu\alpha\nu\beta} u^\alpha u^\beta.$$
Since $E_{\mu\nu}E^{\mu\nu} = E_{ij}E^{ij} > 0$ in the rest frame $u^\mu = (1,0,0,0)$ in both signatures, minimizing the static Newtonian deformation plus tidal energy $U_{\rm tot} = \frac{1}{4\lambda_E} Q_{ij}Q^{ij} + \frac{1}{2} Q_{ij} E^{ij}$ gives $Q_{ij} = -\lambda_E E_{ij}$ and $L_{\rm tidal} = -U_{\rm tot} = \frac{1}{4}\lambda_E E_{ij}E^{ij}$, hence
$$\lambda_E = 4 C_E, \qquad \lambda_B = 4 C_B, \qquad k_2 = \frac{3}{2}\frac{G\lambda_E}{r_{\rm h}^5} = \frac{3 C_E}{M r_{\rm h}^4}.$$
(For $Q_{ij} = -\frac{2}{3} k_2 \frac{r_{\rm h}^5}{G} E_{ij}$, cf. Kim & Shim, arXiv:2011.03337, Eq. (42), `\label{eq:HRlovePlanck}`, with $R=r_{\rm h}$.) Note the sign convention difference in Kim & Shim's definition $E_{ij} = -\partial_i\partial_j\Phi$ ($V_{\rm int}=-\frac{1}{2}Q_{ij}E_{ij}\Rightarrow \langle Q_{ij}\rangle = +4 C_E \langle E_{ij}\rangle$), which yields the same positive magnitude $k_2 = 3 C_E/(M r_{\rm h}^4)$ in Eq. (42).

### Dimensional / PM / Loop Classification (`verify_prior_results.py`)
From $[E_{\mu\nu}]=L^{-2}$ and $[S]=ML$, we have $[C_E]=[\lambda_E]=ML^4$. For a monomial $G^p M^q \hbar^r$ ($[G]=L/M$, $[\hbar]=ML$), mass and length dimensions fix $p = 4-r$ and $q = 5-2r$. In the worldline-normalized graviton Compton amplitude $\mathcal{M}_{\rm WL} = \mathcal{M}_4/(2M) \sim \kappa^2 C_E \omega^4$ ($\kappa^2 = 32\pi G$), where $n\text{PM}$ counts powers of $(GM)$:

| $\hbar$ order $r$ | $C_E, \lambda_E$ scaling | $\mathcal{M}_{\rm WL}$ scaling | PM order | Total loops ($L = \text{PM}+r-1$) | $k_2$ scaling | Status in 4D vacuum Schwarzschild |
|---|---|---|---|---|---|---|
| $r=0$ (classical) | $G^4 M^5 \sim M r_{\rm h}^4$ | $G^5 M^5 \omega^4$ | 5PM | 4 (4 cl) | $\mathcal{O}(1)$ | Vanishes identically; no static log |
| **$r=1$ (leading quantum)** | **$G^3 M^3 \hbar = \frac{1}{4} M r_{\rm h}^2 \ell_{\rm pl}^2$** | **$G^4 M^3 \hbar \omega^4$** | **3PM** | **3 (1 q + 2 cl)** | **$\ell_{\rm pl}^2/r_{\rm h}^2 = \frac{1}{4} M_{\rm pl}^2/M^2$** | **Leading quantum target** |
| $r=2$ (subleading quantum) | $G^2 M \hbar^2 = M \ell_{\rm pl}^4$ | $G^3 M \hbar^2 \omega^4$ | 1PM | 2 (2 q + 0 cl) | $\ell_{\rm pl}^4/r_{\rm h}^4$ | Subleading 2-quantum-loop |

**No lower-PM local static $E^2$ operator exists at $\mathcal{O}(\hbar^1)$:**
- **1PM, 1-loop ($\mathcal{O}(G^2 M \hbar \omega^2)$):** Only two powers of $\omega$ appear; local operators with two derivatives on two gravitons are forbidden as finite-size tidal couplings by diffeomorphism invariance / field redefinitions (cf. arXiv:2609.25875v2 §3.3). The 1-loop 1PM result is purely nonlocal light-bending $\propto b_u^X \omega^2 \ln(\boldsymbol{q}^2/\mu^2)$ with $b_u^\varphi = 3/40$, $b_u^\gamma = -161/120$, $b_u^\chi = -31/30$ (Bjerrum-Bohr et al., arXiv:1609.07477, Eq. (4.3)).
- **2PM, 1-loop ($\mathcal{O}(G^3 M^2 \hbar \omega^3)$):** Odd in $\omega$; encodes dissipative/absorptive processes (such as graviton splitting $h + \text{BH} \to X\bar{X} + \text{BH}$, computed in §5) rather than a conservative static $E^2$ operator ($\omega^4$).

---

## 2. UV-vs-IR Structure, Vacuum BH vs Point Mass, and Quantum-State Dependence

1. **Ricci-flat non-renormalization of $\langle T_{\mu\nu}\rangle_{\rm ren}$ (UV $\mu$ vs IR $L_{\rm IR}$):**
   For any smooth Ricci-flat background $g_{\mu\nu} = \bar{g}^{\rm Schw}_{\mu\nu} + h^{\rm tidal}_{\mu\nu}$ ($R_{\mu\nu}=0$ outside the horizon), the 1-loop UV divergence of massless fields and gravitons is
   $$\Gamma^{(1)}_{\rm div}[g] = \frac{\hbar}{16\pi^2 \epsilon} \int d^4x \sqrt{-g}\left[ c_W C_{\mu\nu\rho\sigma} C^{\mu\nu\rho\sigma} - a\,\mathcal{G} + c_R R^2 \right],$$
   where $\mathcal{G} = R_{\mu\nu\rho\sigma}^2 - 4 R_{\mu\nu}^2 + R^2$ is the Gauss-Bonnet density. In $D=4$, $\int\sqrt{-g}\,\mathcal{G}$ is topological, $C^2 = \mathcal{G} + 2 R_{\mu\nu}^2 - \frac{2}{3}R^2$, and the metric variations of both $\int\sqrt{-g}\,R_{\mu\nu}^2$ and $\int\sqrt{-g}\,R^2$ (Wald's $H^{(1)}_{\mu\nu}, H^{(2)}_{\mu\nu}$) vanish identically on every Ricci-flat metric. Moreover, the 1-loop effective action of a free scalar field with $\xi R \phi^2$ is $\xi$-independent on a Ricci-flat background (though in point-mass EFT $\bar{R}\propto M\delta^{(3)}(\boldsymbol{r})$ introduces contact terms; see §5). Consequently, outside a vacuum Schwarzschild horizon there is **no** $\ln\mu$ UV running of $\langle T_{\mu\nu}\rangle_{\rm ren}$: the worldline-EFT running $\beta_{\lambda_E} = \mu\,d\lambda_E/d\mu$ instead encodes the **long-distance IR logarithm** $\ln(L_{\rm IR}/r_{\rm h})$ (equivalently $\ln(\omega r_{\rm h})^{-1}$ in scattering or $\ln(r/r_{\rm h})$ in the buffer zone $r_{\rm h}\ll r\ll L_{\rm IR}$), with $\mu$ identified with $L_{\rm IR}^{-1}$ (or $\omega$).

2. **Vacuum black hole vs point-mass / star $1/r^3$ metric shift:**
   In point-mass quantum gravity (Khriplovich & Kirilin, gr-qc/0402018, JETP 98, 1063, 2004, Eqs. (35)–(37)), the leading quantum Schwarzschild correction $h_{00}^{(q)} = \frac{107}{15}\frac{G^2 M\hbar}{\pi r^3}$ (and Newtonian potential $U^q = -\frac{41}{10}\frac{G^2 M m \hbar}{\pi r^3}$; cf. Bjerrum-Bohr, Donoghue & Holstein, hep-th/0211071) arises from vacuum polarization and vertex corrections dressing the singular source $R_{\mu\nu} = 8\pi G(T_{\mu\nu} - \frac{1}{2}g_{\mu\nu}T) \propto M\delta^{(3)}(\boldsymbol{r})$. Outside a vacuum Schwarzschild black hole ($R_{\mu\nu}=0$), the Boulware stress tensor falls off as $\langle T^\mu{}_\nu\rangle_{\rm B} \sim \hbar M^2/r^6$ (no $M/r^5$ term), yielding a metric shift $\sim G^3 M^2\hbar/r^4$ rather than $G^2 M\hbar/r^3$. (Note: on a background metric perturbation $\delta g_{\mu\nu}$ alone without solving $\delta G_{\mu\nu}[\delta g] = 8\pi G\,\delta\langle T_{\mu\nu}[h]\rangle$, Frobenius/ansatz deformations give ansatz-dependent $r^{-3}$ coefficients.)

3. **Quantum-state dependence (Boulware vs Unruh vs Hartle-Hawking):**
   - **Boulware vacuum** ($T=0$ at $r\to\infty$): the unique static asymptotically flat vacuum state; isolates the vacuum-polarization tidal response without a thermal bath.
   - **Unruh vacuum** (gravitational collapse): differs by Hawking radiation flux and finite $T_H$-dependent horizon effects, including the finite sum-rule estimate of Kim & Shim (arXiv:2011.03337, Eq. (5) [`\label{eq:HRlove}`] and Eq. (42) [`\label{eq:HRlovePlanck}`]):
     $$C_E^{\rm HR} = \frac{G^3 M^3 \hbar}{135\pi c^9}, \qquad \lambda_E^{\rm HR} = \frac{4 G^3 M^3 \hbar}{135\pi c^9}, \qquad k_2^{\rm HR} = \frac{1}{90}\left(\frac{m_{\rm Pl}}{M}\right)^2 = \frac{1}{720\pi}\left(\frac{M_{\rm pl}}{M}\right)^2 = \frac{1}{180\pi}\frac{\ell_{\rm pl}^2}{r_{\rm h}^2}.$$
     As Kim & Shim explicitly caveat (footnote 10 of arXiv:2011.03337), this uses a thermal (nonunitary) emission spectrum in a unitary sum rule, omits quasinormal-mode contributions, and does not capture UV/IR logarithmic running.
   - **Hartle-Hawking state:** fills asymptotic flat space with a thermal bath at $T_H = \hbar/(4\pi r_{\rm h})$ ($\langle T^\mu{}_\nu\rangle_{\rm HH} \to \frac{\pi^2}{90}T_H^4\,\mathrm{diag}(-3,1,1,1)$ per scalar d.o.f.), causing an IR-divergent box-volume tidal response ($\sim T_H^4 R_{\rm box}^7$).

4. **Contrast with classical tail running and massive-field EFT:**
   Goldberger & Ross (arXiv:0912.4254, PRD 81, 124015, 2010, Eq. (44)) derived the classical quadrupole tail RG equation $\mu\,dI_{ij}^R/d\mu = -\frac{214}{105}(GM\omega)^2 I_{ij}^R$, which is **multiplicative** and leaves $C_E = 0$ invariant classically. By contrast, quantum loops generate an **inhomogeneous** running ($\beta_\lambda \neq 0$ even when $\lambda = 0$), as demonstrated at 1PM for scalar and electromagnetic Love operators in arXiv:2609.25875v2. Higher-derivative massive-field EFT operators ($\alpha\kappa^2\partial^6$) produce a constant neutral-BH $\ell=2$ Love number $k_2 = -\frac{219\alpha\kappa^2}{20 r_{\rm h}^4}$ and run only for $\ell\ge 3$ (Barbosa, Brax, Fichet & de Souza, arXiv:2501.18684, §5). Spectrum-dependent model estimates (Brustein & Sherf, arXiv:2008.02738v2) give negative, level-dependent $k_2$, and near-extremal Reissner-Nordström Schwarzian corrections (arXiv:2610.03708v3) do not address neutral Schwarzschild spin-2.

---

## 3. Mapping to Low-Frequency On-Shell Graviton Compton Scattering & Prior Benchmarks

In the heavy-mass limit $M\to\infty$ with incoming/outgoing gravitons $p_1, p_2$ ($p_1^2=p_2^2=0$, $p_1\cdot u = p_2\cdot u = \omega$, scattering angle $\theta$), the tidal operators contribute to the two independent gravitational Compton helicity amplitudes as (Kim & Shim, arXiv:2011.03337, `\label{eq:GravComptonEff}` — the spin-2 counterpart of the photon Eqs. (17)–(18) — dividing by $2M$ for $\mathcal{M}_{\rm WL}$):
$$\Delta \mathcal{M}_{\rm WL}^{+-}(\omega,\theta) = \frac{\kappa^2 (C_E(\mu) + C_B(\mu))}{32 M^4} \langle 2 | P_1 | 3 ]^4 = \frac{\kappa^2 (\lambda_E(\mu) + \lambda_B(\mu))}{8}\,\omega^4 \cos^4\!\frac{\theta}{2},$$
$$\Delta \mathcal{M}_{\rm WL}^{++}(\omega,\theta) = \frac{\kappa^2 (C_E(\mu) - C_B(\mu))}{32} [23]^4 = \frac{\kappa^2 (\lambda_E(\mu) - \lambda_B(\mu))}{8}\,\omega^4 \sin^4\!\frac{\theta}{2}.$$
(Here $2,3$ label the gravitons and $P_1 = M u$.) Decomposing $E_{\mu\nu}, B_{\mu\nu}$ into self-dual/anti-self-dual combinations $E^\pm_{\mu\nu} = \frac{1}{2}(E_{\mu\nu} \mp i B_{\mu\nu})$ separates the helicity-preserving ($\lambda_E+\lambda_B$) and helicity-flip ($\lambda_E-\lambda_B$) channels, exactly analogous to the photon case in arXiv:2609.25875v2 Eq. (3.24).

For the forward helicity-preserving amplitude ($\theta=0$), a twice-subtracted dispersion relation links the coefficient of $\omega^4\ln(\mu/\omega)$ directly to the $\omega^4$ term in the forward absorptive part $\mathrm{Im}\,\mathcal{M}_{\rm WL}^{+-}(\omega,0) = c_{\rm Im}\omega^4 + \dots$:
$$\mathcal{M}_{\rm WL}^{+-}(\omega,0) = c_0 + c_2\omega^2 + \frac{2\omega^4}{\pi}\int_0^\Lambda \frac{d\omega'\,\mathrm{Im}\,\mathcal{M}_{\rm WL}^{+-}(\omega',0)}{\omega'^3(\omega'^2-\omega^2-i0)} \supset \frac{c_{\rm Im}}{\pi}\omega^4\left(2\ln\frac{\Lambda}{\omega} + i\pi\right),$$
so $\mu\,d(\lambda_E+\lambda_B)/d\mu = \frac{16}{\pi\kappa^2} c_{\rm Im}$ (while local finite matching data $c_4(\mu_0)$ sits in the $\mu$-dependent subtraction constant). Notice:
- A 2PM absorptive term $\mathrm{Im}\,\mathcal{M}_{\rm WL}(\omega',0) = \alpha_3 \omega'^3$ gives $i\alpha_3\omega^3$ plus analytic $\mathcal{O}(\omega^4/\Lambda)$ — **no** $\omega^4\ln(\Lambda/\omega)$!
- **Crucial caution on $s$-channel unitarity alone:** Reproducing arXiv:2609.25875v2 Eqs. (3.10)–(3.15) algebraically (`verify_prior_results.py`, `data_prior_checks.json`):
  - The $1/\epsilon^2$ pole cancels: $(-\frac{3}{4} + \frac{1}{4} + \frac{1}{2})\omega^2 = 0$.
  - Subtracting the soft IR pole $-\frac{1}{8}\omega^2[\ln(\frac{p_i\cdot p_f}{2\omega^2}) - \frac{1}{6}]$ from the real $1/\epsilon$ part $\frac{193}{480}\omega^2 - \frac{1}{160}(p_i\cdot p_f) - \frac{1}{8}\omega^2\ln(\frac{p_i\cdot p_f}{2\omega^2})$ yields the exact UV pole $\frac{61}{160}\omega^2 - \frac{1}{160}(p_i\cdot p_f) = \frac{60\omega^2 - (p_i\cdot p_f - \omega^2)}{160}$ (Eq. (3.15)).
  - Forward positivity holds: $\frac{61}{160} > 0$.
  - However, the $-\frac{1}{160}(p_i\cdot p_f)$ piece originates purely from the $t$-channel master integral $c_q J_{1100} \propto \ln(\mu^2/(-q^2))$, which is **invisible to the $s$-channel forward cut alone**. Hence a full 3PM $\beta_{\lambda_{E,B}}$ calculation requires **both** $s$- and $t$-channel cuts (or full 3-loop matching).
  - For photon 1PM, $\delta\hat\lambda_E = \delta\hat\lambda_B = -\frac{39}{320\pi\epsilon}\frac{M_{\rm pl}^2}{M^2}$ gives $\beta_{\hat\lambda_E} = \beta_{\hat\lambda_B} = \frac{39}{40\pi}\frac{\ell_{\rm pl}^2}{r_{\rm h}^2}$ (and $\beta_{\hat\lambda_E - \hat\lambda_B} = 0$ by EM duality). For scalar 1PM, $\beta_{\hat\lambda_0^{(1)}} = \frac{3}{2\pi}\frac{\ell_{\rm pl}^2}{r_{\rm h}^2}$ and $\beta_{\hat\lambda_1^{(0)}} = -\frac{1}{40\pi}\frac{\ell_{\rm pl}^2}{r_{\rm h}^2}$.

---

## 4. Exact 1-Loop Conformal-Anomaly (Riegert / Page) Contribution & Non-Completeness Proof

For massless conformal fields ($\xi=1/6$ real scalar, Weyl/Dirac fermion, Maxwell photon), write the 4D metric as $g_{\mu\nu} = e^{2\sigma}\tilde{g}_{\mu\nu}$. In Page's ultrastatic gauge (choice A), $\sigma = \frac{1}{2}\ln(-g_{00})$ makes $\tilde{g}_{00} = -1$, and the 1-loop effective action decomposes identically as
$$\Gamma^{(1)}[g] = \Gamma^{(1)}[\tilde{g}] + \Gamma_{\rm anom}[\tilde{g},\sigma].$$
In mostly-plus signature $(-,+,+,+)$, $\langle T^\mu{}_\mu\rangle = \frac{1}{\sqrt{-g}}\frac{\delta\Gamma_{\rm anom}}{\delta\sigma} = +\frac{\hbar}{16\pi^2}(c\,C^2 - a\,\mathcal{G})$ (up to $b\,\Box R$, which shifts only the local $R^2$ counterterm vanishing on Ricci-flat metrics). This sign is cross-checked three ways: (i) Euclidean heat-kernel Wick rotation $\Gamma_L = -\Gamma_E$ with $\Gamma_E^{\rm UV} = -\frac{1}{16\pi^2}\ln(\Lambda/\mu)\int\sqrt{g_E}(c\,C^2-a\,\mathcal{G})$, giving $\Gamma_L \supset -\frac{\hbar c}{32\pi^2}\int\sqrt{-g}\,C\ln(-\Box/\mu^2)C$ whose Weyl variation ($\ln(-\Box)\to\ln(-\Box)-2\sigma$) gives $+\frac{\hbar c}{16\pi^2}\sqrt{-g}\,C^2$; (ii) QED magnetic pressure $T^\mu{}_\mu = -\rho+3p = -\frac{\beta(e)}{2e}F^2$; and (iii) negative Boulware energy density $T^{00} = -\frac{\hbar c}{16\pi^2}C^2 < 0$ at large $r$. The anomaly coefficients are $(c,a) = (\frac{1}{120},\frac{1}{360})$ for a real conformal scalar, $(\frac{1}{20},\frac{11}{360})$ for a Dirac fermion (half for Weyl), and $(\frac{1}{10},\frac{31}{180})$ for a Maxwell photon; on Schwarzschild $c-a = \frac{1}{180}, \frac{7}{360}, -\frac{13}{180}$ match Christensen-Fulling (1977).

The exact integrated Riegert/Wess-Zumino anomaly action is
$$\Gamma_{\rm anom}[\tilde{g},\sigma] = \frac{\hbar}{16\pi^2}\int d^4x\,\sqrt{-\tilde{g}}\left[ c\,\sigma\,\tilde{C}^2 - a\left(\sigma\,\tilde{\mathcal{G}} - 4\tilde{G}^{\mu\nu}\tilde{\nabla}_\mu\sigma\tilde{\nabla}_\nu\sigma - 4(\tilde{\nabla}\sigma)^2\tilde{\Box}\sigma - 2(\tilde{\nabla}\sigma)^4\right) \right].$$
We verified $\delta\Gamma_a/\delta\sigma = -\frac{\hbar a}{16\pi^2}\sqrt{-g}\,\mathcal{G}$ numerically to $-2.55\times 10^{-57}$ on 1D radial Schwarzschild and to relative error $9.12\times 10^{-10}$ in full 2D $(r,x)$ with nonzero off-diagonal $g_{03}$ (`conformal_anomaly_love.py`, `data_conformal_anomaly.json`). Note the critical inclusion of $\phi$-index Christoffel terms $\tilde\Gamma^a_{\phi\phi}$ in $\tilde{\Box}\sigma$.

### Exact Vacuum Tidal Metrics and $l=0$ Second-Order Completions ($r_{\rm h}=1$, $x=\cos\theta$, $f=1-1/r$)
1. **Polar $\ell=2$ (electric, $E^2 = \frac{3}{2}\varepsilon^2$, checked by $\langle\sqrt{-g}\,C^2\rangle|_{r^2} = 8 E^2 = 12\varepsilon^2$):**
   $$g_{tt} = -f + \varepsilon(r-1)^2 P_2(x) - \varepsilon^2 a_2^{\rm pol}(r), \qquad g_{rr} = f^{-1} + \varepsilon r^2 P_2(x) - \varepsilon^2 \frac{b_2^{\rm pol}(r)}{f^2},$$
   $$g_{\theta\theta}\sin^2\theta = g_{\phi\phi} = r^2\sin^2\theta\left[1 + \varepsilon\left(r^2 - \frac{1}{2}\right)P_2(x)\right],$$
   with $a_2^{\rm pol} = \frac{1}{10}r^4 - \frac{1}{5}r^3 + \frac{1}{5}r - \frac{1}{10}$ and $b_2^{\rm pol} = \frac{3}{10}r^4 - \frac{2}{5}r^3 - \frac{1}{5}r^2 + \frac{2}{5}r - \frac{1}{10}$. Verified: $\max|R^{(1)}_{\mu\nu}|/\varepsilon \le 1.04\times 10^{-15}$ and $\langle G^\mu_\nu\rangle_{l=0}|_{\varepsilon^2} \le 6.1\times 10^{-26}$ at $r=3.7, 10$.

2. **Axial $\ell=2$ (magnetic, $B^2 = \frac{27}{2}\varepsilon^2$, checked by $\langle\sqrt{-g}\,C^2\rangle|_{r^2} = -8 B^2 = -108\varepsilon^2$):**
   $$g_{tt} = -f - \varepsilon^2 a_2^{\rm ax}(r), \qquad g_{rr} = f^{-1} - \varepsilon^2 \frac{b_2^{\rm ax}(r)}{f^2}, \qquad g_{t\phi} = 3\varepsilon r^2(r-1) x(1-x^2),$$
   with $a_2^{\rm ax} = -\frac{9}{10}r^4 + \frac{21}{10}r^3 - \frac{6}{5}r^2$ and $b_2^{\rm ax} = -\frac{3}{10}r^4 + \frac{3}{10}r^3$. Verified: $\max|R^{(1)}_{\mu\nu}|/\varepsilon \le 3.86\times 10^{-15}$ and $\langle G^\mu_\nu\rangle_{l=0}|_{\varepsilon^2} \le 5.8\times 10^{-25}$ at $r=3.7, 10$.

By spherical-harmonic orthogonality, $l=2$ and $l=4$ components of $g^{(2)}$ drop out identically from the $\mathcal{O}(\varepsilon^2)$ angular average $\langle\mathcal{L}_{\rm anom}\rangle = \frac{1}{2}\int_{-1}^1 dx\,\mathcal{L}_{\rm anom}$ because the background $\sigma_0, C_0, \tilde{G}^{\mu\nu}_0$ are purely $l=0$. Extracting the Laurent coefficients via 10-point radial fit ($r\in[20,1800]$, `mpmath` 60 digits), the $r^{-1}$ coefficient multiplies $r_{\rm h}^3 \ln(L_{\rm IR}/r_{\rm h})$:

### Exact Laurent Coefficients (Page Gauge A, $\sigma=\frac{1}{2}\ln(-g_{00})$, $r_{\rm h}=1$, per $\varepsilon^2$)

| Term | Polar $r^{+1}$ | Polar $r^0$ | Polar $r^{-1}$ (GL12) | Polar $r^{-1}$ (GL16) | Axial $r^{+1}$ | Axial $r^0$ | Axial $r^{-1}$ (GL10) | Axial $r^{-1}$ (GL14) |
|---|---|---|---|---|---|---|---|---|
| $\sqrt{-g}\,C^2$ (check: $r^{-1}=0$) | $-7.2$ | $-2.4$ | $1.72\times 10^{-18}$ | $7.45\times 10^{-19}$ | $+108.0$ | $-18.0$ | $1.93\times 10^{-12}$ | $8.49\times 10^{-14}$ |
| $\sqrt{-g}\,\mathcal{G}$ (check: $r^{-1}=0$) | $-7.2$ | $-2.4$ | $1.72\times 10^{-18}$ | $7.45\times 10^{-19}$ | $+108.0$ | $-18.0$ | $1.93\times 10^{-12}$ | $8.49\times 10^{-14}$ |
| $\sqrt{-\tilde g}\,\tilde{\mathcal{G}}$ (check: $r^{-1}=0$) | $\sim 10^{-24}$ | $\sim 10^{-21}$ | $1.10\times 10^{-18}$ | $5.67\times 10^{-19}$ | $+50.4$ | $+43.2$ | $-4.77\times 10^{-13}$ | $1.20\times 10^{-13}$ |
| $\mathcal{L}_c = \sqrt{-\tilde g}\,\sigma\,\tilde{C}^2$ | $-8.4$ | $+1.8$ | **$+2.8 = \frac{14}{5}$** | **$+2.8 = \frac{14}{5}$** | $+54.0$ | $-32.4$ | **$+7.2 = \frac{36}{5}$** | **$+7.2 = \frac{36}{5}$** |
| $\sqrt{-\tilde g}\,\sigma\,\tilde{\mathcal{G}}$ | $0$ | $0$ | $-4.32\times 10^{-22}$ | $-3.18\times 10^{-22}$ | $+54.0$ | $+1.8$ | $-16.2 = -\frac{81}{5}$ | $-16.2 = -\frac{81}{5}$ |
| $\sqrt{-\tilde g}\,\tilde{G}^{\mu\nu}\tilde{\nabla}_\mu\sigma\tilde{\nabla}_\nu\sigma$ | $+0.9$ | $+0.6$ | $-1.05 = -\frac{21}{20}$ | $-1.05 = -\frac{21}{20}$ | $0$ | $+5.4$ | $-6.75 = -\frac{27}{4}$ | $-6.75 = -\frac{27}{4}$ |
| $\sqrt{-\tilde g}\,(\tilde{\nabla}\sigma)^2\tilde{\Box}\sigma$ | $0$ | $-0.9$ | $+0.70 = +\frac{7}{10}$ | $+0.70 = +\frac{7}{10}$ | $0$ | $-2.25$ | $+3.15 = +\frac{63}{20}$ | $+3.15 = +\frac{63}{20}$ |
| $\sqrt{-\tilde g}\,(\tilde{\nabla}\sigma)^4$ | $0$ | $+0.45$ | $-0.35 = -\frac{7}{20}$ | $-0.35 = -\frac{7}{20}$ | $0$ | $0$ | $-0.90 = -\frac{9}{10}$ | $-0.90 = -\frac{9}{10}$ |
| **$\mathcal{L}_a$ (exact Riegert)** | **$-3.6$** | **$+0.3$** | **$+2.1 = \frac{21}{10}$** | **$+2.1 = \frac{21}{10}$** | **$+54.0$** | **$-10.8$** | **$-2.84\times 10^{-14} = 0$** | **$-2.85\times 10^{-14} = 0$** |
| $\sqrt{-\tilde g}\,\tilde{R}^2$ (for $\xi=0$ check) | $0$ | $+16.2$ | $-12.6 = -\frac{63}{5}$ | $-12.6 = -\frac{63}{5}$ | $0$ | $+162.0$ | $-129.6 = -\frac{648}{5}$ | $-129.6 = -\frac{648}{5}$ |

Check exact cancellation in axial $\mathcal{L}_a$: $-\frac{81}{5} - 4(-\frac{27}{4}) - 4(\frac{63}{20}) - 2(-\frac{9}{10}) = -\frac{81}{5} + 27 - \frac{63}{5} + \frac{9}{5} = 0$ identically! Radial gauge shifts $r\to r+\varepsilon^2 r^3$ leave all polar $r^{-1}$ values unchanged to $<1.5\times 10^{-12}$.

Normalizing by $E^2=\frac{3}{2}\varepsilon^2$ and $B^2=\frac{27}{2}\varepsilon^2$, with $\frac{4\pi}{16\pi^2}=\frac{1}{4\pi}$ and $k_2 = \frac{3C}{Mr_{\rm h}^4} = \frac{6C\ell_{\rm pl}^2}{\hbar r_{\rm h}^5}$:
$$\mathcal{L}_c|_{r^{-1}} = \frac{28}{15} r_{\rm h}^3 E^2 + \frac{8}{15} r_{\rm h}^3 B^2, \qquad \mathcal{L}_a|_{r^{-1}} = \frac{7}{5} r_{\rm h}^3 E^2 + 0\cdot B^2,$$
$$\Delta C_E^{\rm anom}\Big|_{\ln} = \frac{7(4c-3a)}{60\pi}\,\hbar r_{\rm h}^3 \ln\frac{L_{\rm IR}}{r_{\rm h}}, \qquad \Delta C_B^{\rm anom}\Big|_{\ln} = \frac{2c}{15\pi}\,\hbar r_{\rm h}^3 \ln\frac{L_{\rm IR}}{r_{\rm h}},$$
$$\Delta k_{2,E}^{\rm anom}\Big|_{\ln} = \frac{7(4c-3a)}{10\pi}\,\frac{\ell_{\rm pl}^2}{r_{\rm h}^2}\ln\frac{L_{\rm IR}}{r_{\rm h}}, \qquad \Delta k_{2,B}^{\rm anom}\Big|_{\ln} = \frac{4c}{5\pi}\,\frac{\ell_{\rm pl}^2}{r_{\rm h}^2}\ln\frac{L_{\rm IR}}{r_{\rm h}}.$$
Per field species (Page gauge **anomaly part only**, NOT total $\beta$):

| Species | $(c, a)$ | $\Delta C_E^{\rm anom}/(\hbar r_{\rm h}^3\ln)$ | $\Delta C_B^{\rm anom}/(\hbar r_{\rm h}^3\ln)$ | $\Delta k_{2,E}^{\rm anom}/(\frac{\ell_{\rm pl}^2}{r_{\rm h}^2}\ln)$ | $\Delta k_{2,B}^{\rm anom}/(\frac{\ell_{\rm pl}^2}{r_{\rm h}^2}\ln)$ |
|---|---|---|---|---|---|
| Real conformal scalar ($N_0=1$) | $(\frac{1}{120},\frac{1}{360})$ | $\frac{7}{2400\pi}$ | $\frac{1}{900\pi}$ | $\frac{7}{400\pi}$ | $\frac{1}{150\pi}$ |
| Dirac fermion ($N_{1/2}=1$) | $(\frac{1}{20},\frac{11}{360})$ | $\frac{91}{7200\pi}$ | $\frac{1}{150\pi}$ | $\frac{91}{1200\pi}$ | $\frac{1}{25\pi}$ |
| Weyl fermion | $(\frac{1}{40},\frac{11}{720})$ | $\frac{91}{14400\pi}$ | $\frac{1}{300\pi}$ | $\frac{91}{2400\pi}$ | $\frac{1}{50\pi}$ |
| Maxwell photon ($N_1=1$) | $(\frac{1}{10},\frac{31}{180})$ | $-\frac{49}{3600\pi}$ | $\frac{1}{75\pi}$ | $-\frac{49}{600\pi}$ | $\frac{2}{25\pi}$ |

### Rigorous Proof That $\Gamma_{\rm anom}$ Alone Is NOT Complete
Replacing Page's Weyl factor choice A ($\sigma = \frac{1}{2}\ln(-g_{00})$) by the pure-Schwarzschild background factor choice B ($\sigma = \frac{1}{2}\ln(1-r_{\rm h}/r)$) leaves the physical metric $g$ unchanged, yet changes the polar $r^{-1}$ coefficients of $\Gamma_{\rm anom}$ from:
- $\mathcal{L}_c|_{r^{-1}}: \frac{14}{5}\varepsilon^2$ (choice A) $\longrightarrow 1\cdot\varepsilon^2$ (choice B, confirmed analytically by $\big[\frac{1}{2}\ln(1-1/r)(12r^2 - \frac{36}{5}r - \frac{12}{5})\big]_{r^{-1}} = 1$),
- $\mathcal{L}_a|_{r^{-1}}: \frac{21}{10}\varepsilon^2$ (choice A) $\longrightarrow \frac{4}{5}\varepsilon^2$ (choice B).

Since $\Gamma^{(1)}[g] = \Gamma^{(1)}[\tilde{g}] + \Gamma_{\rm anom}[\tilde{g},\sigma]$ is strictly independent of the splitting $\sigma$, the omitted nonlocal functional $\Gamma^{(1)}[\tilde{g}]$ **must** contain an $\mathcal{O}(\hbar r_{\rm h}^3 E^2 \ln(L_{\rm IR}/r_{\rm h}))$ term compensating this difference (and similarly receives $\mathcal{R}^2,\ldots,\mathcal{R}^5$ contributions in the Boulware state; also note for a non-conformal minimal scalar $\xi=0$, $\sqrt{-\tilde g}\,\tilde R^2|_{r^{-1}} = -\frac{63}{5}\varepsilon^2 \neq 0$). Thus the table above is an exact **sub-component** (the Page-gauge conformal-anomaly piece), **not** the full Boulware $\beta_{\lambda_E,\lambda_B}$.

---

## 5. Exact 1-Loop, 2PM Quantum Spin-2 Compton Absorptive Amplitude ($\mathcal{O}(G^3 M^2 \hbar \omega^3)$)

To exhibit a complete, gauge-invariant, non-static 1-loop quantum observable in the **same spin-2 graviton scattering channel** without missing diagrams, we compute the 2-body $s$-channel unitarity cut at **2PM, 1 quantum loop** ($\mathcal{O}(G^3 M^2 \hbar \omega^3)$):
$$2\,\mathrm{Im}_s\mathcal{M}_4(p_1^{\lambda_1}\to p_2^{\lambda_2}) = \frac{1}{2M}\sum_X \frac{1}{S_X}\int d\Phi_2^{\rm static}(k_1,k_2)\,\mathcal{M}_5(p_1^{\lambda_1}\to X\bar X)\,\mathcal{M}_5^*(p_2^{\lambda_2}\to X\bar X),$$
where $d\Phi_2^{\rm static} = \frac{1}{4(2\pi)^5}\omega_1\omega_2\,d\omega_1\,d\Omega_1\,d\Omega_2$ with $\omega_1+\omega_2=\omega$ ($x=\omega_1/\omega$). Writing $\mathcal{M}_5 = (\frac{\kappa}{2})^3 M^2 \widehat{K}_5(\hat p,\hat k_1,\hat k_2)$ ($\kappa^2=32\pi G$), the optical theorem gives
$$\mathrm{Im}_s\mathcal{M}_{\rm WL}(\omega,\theta) = \frac{G^3 M^2 \hbar \omega^3}{2\pi^2}\,I_X(\theta), \qquad I_X(\theta) = \frac{1}{S_X}\int_0^1 dx\,x(1-x)\int d\Omega_1 d\Omega_2\,\widehat{K}_5(p_1^{\lambda_1})\widehat{K}_5^*(p_2^{\lambda_2}).$$
(Note that at $\theta=0$, $\sigma_{\rm tot}(h+\text{BH}\to X\bar X+\text{BH}) = \omega^{-1}\mathrm{Im}_s\mathcal{M}_{\rm WL}(\omega,0)$. For matter $X=\chi,\gamma$, no 1-body matter cut exists at 2PM; for $X=h$, 1-body cuts and the soft-graviton Weinberg $1/x$ divergence enter.)

We compute $\widehat{K}_5$ using an exact **7D pure Yang-Mills Berends-Giele + 5-point KLT** double copy (`compute_2pm_compton.py`, `data_2pm_compton.json`) with massive black-hole legs carrying $p_4 = \pm M$, polarization $e_6$, and massless scalar/photon right-copy legs carrying $e_5$. Every consistency check passes to machine precision:
- 7D YM Ward identity: $1.32\times 10^{-15}$; fundamental BCJ relation: $1.06\times 10^{-14}$.
- KLT5 reference-vector independence: $|m_5(\text{ref}_2)/m_5(\text{ref}_1)| = 1 + 1.3\times 10^{-15}$; $3\leftrightarrow 4$ symmetry: $1 - 3\times 10^{-16}$.
- 4-pt single-dilaton and B-field decoupling: $\le 6.00\times 10^{-15}$ across $h^+\chi\chi$, $h^+\gamma^+\gamma^-$, and $h^+h^+h^-$.
- Forward-limit equivalence principle: $\mathrm{KLT}_4(-s_{12})/(M^2\omega^2) \to 4.00000$ for $h, \gamma, \chi$, giving $\mathcal{M}_4 = (\kappa/2)^2\mathrm{KLT}_4 = \kappa^2 M^2\omega^2/\boldsymbol{q}^2$.
- $s_{34}\to 0$ factorization residue check verifying $\mathcal{M}_5 = (\kappa/2)^3\mathrm{KLT}_5$ to $0.06\%$ at $\epsilon=10^{-5}$ for $hhh$, $h\gamma\gamma$, and $h\chi\chi$.
- **Independent 4D TT-gauge Feynman cross-check** (4 diagrams $D_1\ldots D_4$ from exact $-\frac{1}{4}\sqrt{-g}F^2$, $\frac{1}{2}\sqrt{-g}(\partial\chi)^2$, and $-2\sqrt{-g}R$ in harmonic Schwarzschild $\bar h_{\mu\nu} \propto 2u_\mu u_\nu - \eta_{\mu\nu}$, with on-shell 4-pt Ward-pinned coefficients $c_2=1,c_4=-1$ for EM and $c_2=2,c_4=-1$ for scalar):
  - Pure Einstein-Maxwell $h^+\to\gamma^+\gamma^+$: $6.34\times 10^{-17}$ (exact EM duality; note 7D KLT5 has an off-shell dilaton contribution in $h^+\to\gamma^+\gamma^+$, whereas in $h^\pm\to\gamma^+\gamma^-$ it decouples completely!).
  - $\mathrm{KLT}_5/(4\,\mathcal{M}_{\rm EM,GR}) = 1.000032$ at $M=10^4$ ($h^+\to\gamma^+\gamma^-$).
  - $\mathrm{KLT}_5/(4\,\mathcal{M}_{\chi,\rm GR}^{\xi=0}) = 1.000007$ at $M=10^4$ ($h^+\to\chi\chi$, canonical 1 real minimal scalar $\xi=0$ with $S_\chi = 2$; contrast $\xi=1/6$ differs by the contact $\bar R\chi^2$ vertex, ratio $0.9761$ at the sample kinematic point).
  - Canonical 3-pt check: $|\mathcal{M}_3(h^-,\gamma^+(k_1),\gamma^-(k_2))|/|\mathcal{M}_3(h^-,\chi(k_1),\chi(k_2))| = \frac{2}{3} = \omega_1/\omega_2$ to $10^{-15}$.

### Collinear, Soft, and Non-Forward Finite Results
- **Collinear limit ($k_1\parallel k_2\parallel p_1$, $\boldsymbol{q}_1\to 0$):** $|\widehat{K}_5|^2 \sim 1/|\boldsymbol{q}_{1,\perp}|^4$ with universal spin-splitting ratios verified at $x=0.4$: $|\widehat{K}_\gamma|^2/|\widehat{K}_\chi|^2 = 2.249988$ (exact $((1-x)/x)^2 = 9/4 = 2.25$) and $|\widehat{K}_h|^2/|\widehat{K}_\chi|^2 = 5.062446$ (exact $((1-x)/x)^4 = 81/16 = 5.0625$). Thus $\theta=0$ diverges as $\int d^2q_\perp/q_\perp^4$ (1PM Coulomb/collinear IR).
- **Non-forward finite angles ($\theta > 0$):** $q_1$ and $q_2$ cannot vanish simultaneously; near $q_1\to 0$ with generic angles $\theta_1,\theta_2\sim r\to 0$ (and analogously near $q_2\to 0$), $|\widehat{K}_1|\sim 1/|q_1|^2\sim 1/r^2$ while $|\widehat{K}_2|=\mathcal{O}(1)$ (verified numerically: $r^2\,\mathrm{Re}(\widehat{K}_1\widehat{K}_2^*)\to +0.2303$ for $\chi$ and $+0.5183$ for $\gamma$ at $x=0.4,\theta_1=r,\theta_2=1.5r$). With the 4D angular measure $d\Omega_1 d\Omega_2\sim r^3\,dr$, the integral itself is strictly UV- and IR-finite ($\int r^3\cdot r^{-2}\,dr = \int r\,dr < \infty$) for $X=\chi,\gamma$ (soft limits vanish as $x^3$ for $\chi$ and $x$ for $\gamma$; $X=h$ diverges as $1/x$, Weinberg soft theorem). However, the **variance of plain uniform Monte Carlo** behaves as $\int r^3\cdot (r^{-2})^2\,dr = \int dr/r = +\infty$ (logarithmically divergent variance), so the plain-MC standard errors below are formally non-asymptotic.
- **Exact helicity-flip finding:** Unlike photon 1PM duality protection ($\beta_{\hat\lambda_E-\hat\lambda_B}=0$), even minimally coupled massless scalar and photon loops generate a **nonzero** finite helicity-flip absorptive amplitude $h^+\to h^-$ at 2PM $\mathcal{O}(G^3 M^2\hbar\omega^3)$. (For spin-2, flipping $\varepsilon_2\to -\varepsilon_2$ leaves $\mathcal{M}_5^*$ unchanged, so the sign $I_X(\pi)>0$ is phase-unambiguous.)

| Channel & angle | $N=4\times 10^4$ | $N=1.6\times 10^5$ | $N=4.8\times 10^5$ | $I/(2\pi^2)$ (highest $N$) |
|---|---|---|---|---|
| Real minimal scalar $\chi$, $\theta=\pi$ ($h^+\to h^-$) | $2.726 \pm 0.034$ | $2.690 \pm 0.016$ | **$2.687 \pm 0.011$** | $0.1361 \pm 0.0005$ |
| Maxwell photon $\gamma$, $\theta=\pi$ ($h^+\to h^-$) | $11.200 \pm 0.258$ | $11.024 \pm 0.122$ | **$11.028 \pm 0.073$** | $0.5587 \pm 0.0037$ |
| Real minimal scalar $\chi$, $\theta=\pi/2$ ($h^+\to h^+$) | $1.025 \pm 0.059$ | **$1.069 \pm 0.035$** | — | $0.0542 \pm 0.0018$ |
| Real minimal scalar $\chi$, $\theta=\pi/2$ ($h^+\to h^-$) | $1.038 \pm 0.057$ | **$1.156 \pm 0.037$** | — | $0.0586 \pm 0.0019$ |
| Maxwell photon $\gamma$, $\theta=\pi/2$ ($h^+\to h^+$) | $5.273 \pm 0.255$ | **$5.510 \pm 0.125$** | — | $0.2791 \pm 0.0063$ |
| Maxwell photon $\gamma$, $\theta=\pi/2$ ($h^+\to h^-$) | $3.472 \pm 0.146$ | **$3.375 \pm 0.070$** | — | $0.1710 \pm 0.0036$ |

*(Plain uniform MC standard errors quoted from `data_2pm_compton.json` are formally non-asymptotic because the integrable $1/|q_1|^2$ cusp produces a logarithmically divergent variance $\int dr/r$; independent polar-cap stratified MC by verifier-2 confirms both backscattering values cleanly: $I_\chi(\pi)=2.714\pm 0.021$ and $I_\gamma(\pi)=11.059\pm 0.139$, agreeing within $\sim 1.1\sigma$ and $\sim 0.2\sigma$, with each polar cap $r<0.2$ contributing $<1\%$ of the total.)* **Caveat:** As proved in §1 and §3, this 2PM $\mathcal{O}(\omega^3)$ effect is odd/dissipative and does **not** determine the static 3PM $\mathcal{O}(\omega^4)$ Love number $\lambda_E$.

---

## 6. Reproduction Commands & References

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015036/verify_prior_results.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015036/conformal_anomaly_love.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015036/compute_2pm_compton.py
```
Outputs are saved to `data_prior_checks.json`, `data_conformal_anomaly.json`, and `data_2pm_compton.json` in `submission/PC-015036/`.

**Opened primary sources cited:**
1. A. Elkhidir, G. Martin, J. Parra-Martinez, and M. V. S. Saketh, *Quantum Love Numbers are Non-Zero*, arXiv:2609.25875v2 (Dec 2026).
2. J.-W. Kim and M. Shim, *Quantum corrections to tidal Love number for Schwarzschild black holes*, Phys. Rev. D **104**, 046022 (2021), arXiv:2011.03337.
3. R. Brustein and Y. Sherf, *Quantum Love*, arXiv:2008.02738v2.
4. S. Chakraborty and P. Pani, review on tidal response of compact objects, arXiv:2604.08679 (partial: abstract + quantum-corrections section).
5. S. Barbosa, P. Brax, S. Fichet, and L. de Souza, *Running Love Numbers*, arXiv:2501.18684 (partial: abstract + neutral-BH $\ell=1,2,\ge 3$ section).
6. A. Bhattacharjee, M. Saha, and M. V. S. Saketh, *Quantum Love and ringdown near extremality*, arXiv:2610.03708v3 (abstract + headers).
7. W. D. Goldberger and A. Ross, *Gravitational radiative corrections from effective field theory*, Phys. Rev. D **81**, 124015 (2010), arXiv:0912.4254 (partial: RG running section).
8. M. M. Ivanov and Z. Zhou, *Revisiting the matching of black hole tidal responses*, arXiv:2208.08459 (partial: summary of absence of classical logs).
9. I. B. Khriplovich and G. G. Kirilin, *Quantum long-range interactions in general relativity*, JETP **98**, 1063 (2004), arXiv:gr-qc/0402018 (partial: metric & Newtonian potential sections).
10. N. E. J. Bjerrum-Bohr, J. F. Donoghue, and B. R. Holstein, *Quantum corrections to the Schwarzschild and Kerr metrics*, arXiv:hep-th/0211071 (partial).
11. N. E. J. Bjerrum-Bohr, J. F. Donoghue, B. R. Holstein, L. Planté, and P. Vanhove, *Light-like Scattering in Quantum Gravity*, arXiv:1609.07477 (partial: $b_u$ coefficients).
12. J. F. Donoghue and B. K. El-Menoufi, *Covariant non-local action for massless QED and the curvature expansion*, arXiv:1507.06321 (partial: $\ln\Box$ and trace anomaly).
13. A. Codello and O. Zanusso, *On the non-local heat kernel expansion*, arXiv:1203.2034 (partial: Weyl and BV bases).
