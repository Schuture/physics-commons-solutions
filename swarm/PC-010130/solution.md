# PC-010130 — Location-Prior Independence of Conditional Predictions in Quantum Eternal Inflation

## Summary of Result

We answer PC-010130 positively (with exact necessary-condition trade-off theorems and a complementary no-go for disjoint and symmetric equal-variance Gaussian observables in unscreened single-field open-bubble modes) by establishing three results:

1. **Exact Information-Theoretic Trade-Off Theorems (Section 1).** For arbitrary $M \ge 2$ patches and arbitrary location-prior weights $w = (w_1, \dots, w_M)$ with $w_i > 0$, conditioning on a local observable $Z$ cannot reduce the worst-case prediction discrepancy from $\Delta_{Y,ij} = d_{\rm TV}(P_i(Y \mid D), P_j(Y \mid D))$ to $\epsilon_{ij} = \sup_{z \in S_{ij}} d_{\rm TV}(P_i(Y \mid D, z), P_j(Y \mid D, z))$ without $Z$ carrying at least
   $$\Delta_{Z,ij} \ge \frac{\Delta_{Y,ij} - \epsilon_{ij}}{1 - \epsilon_{ij}}, \qquad I(i; Z \mid D) \ge \frac{I(i; Y \mid D) - \epsilon\, h_2(w)}{1 - \epsilon} \quad (M = 2,\ \epsilon < 1).$$
   We prove both bounds (plus sharper averaged variants and the $M$-patch mutual-information extension) and demonstrate exact tightness. Crucially, while $Z$ cannot carry *zero* patch information ($\Delta_Z = 0 \implies \epsilon \ge \Delta_Y$), it can still avoid *revealing* the patch: whenever $\Delta_Z < 1$ and the likelihood ratio $P_1(z\mid D)/P_2(z\mid D)$ is uniformly bounded in $[\Lambda^{-1}, \Lambda]$ over the entire support, every possible outcome leaves substantial posterior ambiguity about $i$.

2. **Explicit Asymmetric Semiclassical Two-Parent-Vacuum CDL Open-Bubble Construction (Section 2).** We construct a concrete four-scalar model in Einstein gravity with two distinct metastable parent de Sitter vacua ($H_1 = 3.5\times 10^{-5}\,M_{\rm Pl}$, $H_2 = 1.5\times 10^{-5}\,M_{\rm Pl}$, no $\mathbb{Z}_2$ or de Sitter symmetry relating them) tunneling via thin-wall Coleman–de Luccia (CDL) instantons ($S_1 = 10^{-6}\,M_{\rm Pl}^3$, giving $H_1 R_{B,1} = 0.0311$, $B_1 = 3464.1$ and $H_2 R_{B,2} = 0.1194$, $B_2 = 2.5006\times 10^6$) into the *same* target inflationary pocket vacuum ($H_I = 1.0\times 10^{-5}\,M_{\rm Pl}$). A $\sigma$-portal term $-\frac{1}{2}\lambda_{\sigma\psi}(\sigma - \sigma_0)^2 \psi^2$ gives $\psi$ a large equal mass $M_{\psi,1} = M_{\psi,2} = 10\,H_1$ in both parent vacua (exponentially suppressing parent IR fluctuations by $e^{-20\pi} \approx 5.2\times 10^{-28}$ and suppressing the differential curved-space loop shift on $m_\chi^2$ to $1.69\times 10^{-3}$) while vanishing identically inside the pocket ($\sigma = \sigma_0$). A light minimally coupled spectator modulus $\chi$ ($m_\chi = 0.05\,H_I$) decoupled from $\sigma$ therefore inherits exact parent-vacuum Euclidean/$S^4$ equilibrium variances $\sigma_i^2 = 3 H_i^4/(8\pi^2 m_\chi^2)$ ($\sigma_1 = 47.76\,H_I$, $\sigma_2 = 8.77\,H_I$) with negligible backreaction ($\rho_\chi / V \le 1.35\times 10^{-11}$). Conditioned on the local record $D$ including $|\chi_0| \le \chi_{\max}$:
   - **Model 2A (continuous portal-coupled later quantum mode $Y = \psi_{\mathbf{k}_2}$):** Inside the pocket ($\sigma = \sigma_0$), $m_\psi^2(\chi_0) = m_0^2 + g^2 \chi_0^2$ ($m_0 = 0.06\,H_I$, $g = 0.075$, $\chi_{\max} = 18\,H_I = 1.8\times 10^{-4}\,M_{\rm Pl}$, $x_2 = -k_2 \eta_Y = e^{-3.5}$), so the exact Bunch–Davies de Sitter mode variance varies by a factor of $497.98$. Measuring $Z = \chi_0$ gives **exact** prior independence ($\epsilon = 0$), while under Gaussian readout/local fluctuation noise $\sigma_Z = H_I/(2\pi)$ (corresponding to $\Delta N_1 = 1$ e-fold) we obtain
     $$\Delta_Y = 0.1366, \qquad \epsilon_{\sup}(\sigma_{Z,\rm nat}) = 1.0954\times 10^{-3} \le 1.2180\times 10^{-3}\text{ (exact LSI bound)}, \qquad \epsilon_{\rm avg}(w=\tfrac{1}{2}) = 2.441\times 10^{-4}.$$
     Patch non-revelation holds *uniformly* over all $z \in \mathbb{R}$: $\Delta_Z = 0.2153$, true global $\Lambda = 4.590$ (grid max $4.559$ on $[0, 18+5\sigma_Z]$), $I(i; Z \mid D) = 0.0491$ bits, and Bayes patch-identification error $P_{\rm err}^{\rm Bayes}(w=\tfrac{1}{2}) = 0.3924$ (vs. $0.50$ blind). Non-recording of $Y$ holds: $\mathrm{Cov}(Y, Z \mid D, i) = 0$ identically, $\mathbb{E}[\mathrm{Var}(Y \mid D, Z, i)]/\mathrm{Var}(Y \mid D, i) = 1$, $I(Y; Z \mid D, 1) = 0.473$ bits ($0.275$ bits in patch 2), and for noiseless $Z = \chi_0$ the conditional differential entropy $h(Y \mid D, Z, 1) = 0.697$ bits ($1.289$ bits in patch 2; cf. $\sigma_{Y|D,1} = 0.621$, $\sigma_{Y|D,2} = 0.742$) remains large.
   - **Model 2B (discrete two-body kinematic-threshold decay $Y \in \{0,1\}$ and 1-bit observable $Z_{\rm bin}$):** For a local unstable state $\Phi_{\rm loc} \to \psi\psi$ with threshold $M_\Phi = 2 m_\psi(\tau)$ placed at the exact density crossing $\tau$ ($p_{\rm lo} = 0.15, p_{\rm hi} = 0.85$), the coarse 1-bit observable $Z_{\rm bin} = \mathbf{1}[|\chi_0| > \tau]$ yields **exact** $\epsilon_{\sup} = 0$ (within $6.9\times 10^{-17}$ float roundoff) with **large** $\Delta_Y$:
     - at $\chi_{\max} = 18\,H_I$: $\Delta_Y = 0.1508$, $\Delta_Z = 0.2154$, $\Lambda = 1.784$ (every outcome keeps $P(i=1 \mid D, z) \in [0.359, 0.641]$), $I(i; Z \mid D) = 0.0358$ bits, $H(Y \mid D, Z, i) = 0.6098$ bits;
     - at $\chi_{\max} = 30\,H_I$: $\Delta_Y = 0.2851$, $\Delta_Z = 0.4074$, $\Lambda = 3.508$ (every outcome keeps $P(i=1 \mid D, z) \in [0.222, 0.778]$), $I(i; Z \mid D) = 0.1346$ bits, $H(Y \mid D, Z, i) = 0.6098$ bits;
     - even with **no cutoff** ($\chi_{\max} = \infty$): $\Delta_Y = 0.4688$, $\Delta_Z = 0.6698$, $\epsilon_{\sup} = 0$, $\Lambda = 11.963$, $P_{\rm err}^{\rm Bayes} = 0.1651$, $I(i; Z \mid D) = 0.3825$ bits, $H(Y \mid D, Z, i) = 0.6098$ bits.

3. **Unscreened Single-Field Open-Bubble (STY/GMST) Characterization & Disjoint/Symmetric No-Go (Section 3).** In a zero-mean Gaussian state without a screening field $\chi_0$, exact location-prior independence $P_1(Y \mid D, z) = P_2(Y \mid D, z)$ holds if and only if the regression matrices $B_i = \Sigma_{YZ}^{(i)}(\Sigma_{ZZ}^{(i)})^{-1}$ and Schur complements $S_i = \Sigma_{YY}^{(i)} - B_i \Sigma_{ZY}^{(i)}$ agree across patches—equivalently $Y = B Z + \eta$ with $\eta \perp Z$ patch-independent. Consequently:
   - Disjoint open-bubble $(p, \ell, m)$ modes satisfy $B_i = 0$ by $O(3,1)$ orthogonality, giving $\epsilon = \Delta_Y$ (zero reduction).
   - Symmetric equal-variance observables (such as two-direction CMB temperatures $Z = \Delta T(\hat{n}_1)$, $Y = \Delta T(\hat{n}_2)$ on an isotropic open-bubble sky with $\sigma_1^2 \neq \sigma_2^2$) satisfy exact equality iff $B_1 = B_2 = \pm 1$ ($Y = \pm Z$, trivial case (c)). Evaluating the exact GMST Eqs. (123)+(144) continuum spectrum (`astro-ph/9811257`, correcting Eq. (146)'s sign typo and restoring $|\varrho_+|$ from Eq. (123)) projected onto $H^3$ radial harmonics up to $p_{\max} = 80$ ($\zeta = 0.8$ and $0.4$, $\ell \in [2, 12]$) yields $B_1 \neq B_2$ at every tested angle $\theta \in \{30^\circ, 60^\circ, 90^\circ, 120^\circ, 180^\circ\}$, so $\epsilon_{\sup} = 1.0 \gg \Delta_Y$, and even $\mathbb{E}_{Z \sim P_{1/2}}[d_{\rm TV}]/\Delta_Y \in [0.991, 1.310]$ fails to shrink substantially.

All calculations are reproducible in ~20 seconds on 1 CPU core (<200 MB RAM) via:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-010130/solve_pc010130.py
```

---

## 1. Exact Information-Theoretic Trade-Off Theorems

Let $M \ge 2$ patches carry conditional Born laws $P_i(Z, Y \mid D)$ (with $P_i(D) > 0$) on standard Borel spaces $(\mathcal{Z}, \mathcal{Y})$, and let $w = (w_1, \dots, w_M)$ be any location prior with $w_i > 0$, $\sum_i w_i = 1$. For any $z$ occurring in at least one patch, letting $A_z = \{k : P_k(z \mid D) > 0\}$ denote the set of active patches at $z$:
$$\sup_{w} d_{\rm TV}\!\big(P_w(Y \mid D, z), P_i(Y \mid D, z)\big) = \max_{j \in A_z} d_{\rm TV}\!\big(P_j(Y \mid D, z), P_i(Y \mid D, z)\big) \qquad (i \in A_z),$$
so predictions for $Y$ are independent of every weight vector $w$ if and only if $P_i(Y \mid D, z)$ coincides for all patches $i \in A_z$.

For any pair $(i, j)$, define $\Delta_{Y,ij} = d_{\rm TV}(P_i(Y \mid D), P_j(Y \mid D))$, $\Delta_{Z,ij} = d_{\rm TV}(P_i(Z \mid D), P_j(Z \mid D))$, the shared support $S_{ij} = \{z : P_i(z \mid D) > 0 \text{ and } P_j(z \mid D) > 0\}$, the worst-case shared-support conditional TV distance $\epsilon_{ij} = \sup_{z \in S_{ij}} d_{\rm TV}(P_i(Y \mid D, z), P_j(Y \mid D, z))$, and the minimum-measure average $\epsilon_{ij}^{\min} = \mathbb{E}_{z \sim \bar q_{ij}}[d_{\rm TV}(P_i(Y \mid D, z), P_j(Y \mid D, z))]$ where $q_{ij} = \min(p_i(\cdot|D), p_j(\cdot|D))$, $\int q_{ij} = 1 - \Delta_{Z,ij}$, and $\bar q_{ij} = q_{ij}/(1 - \Delta_{Z,ij})$ (for $\Delta_{Z,ij} < 1$).

### Theorem 1a (Total-Variation Trade-Off)
For every pair $(i, j)$:
$$\Delta_{Y,ij} \le \Delta_{Z,ij} + (1 - \Delta_{Z,ij})\,\epsilon_{ij}^{\min} \le \Delta_{Z,ij} + (1 - \Delta_{Z,ij})\,\epsilon_{ij}.$$
Hence whenever $\epsilon_{ij} < 1$,
$$\Delta_{Z,ij} \ge \frac{\Delta_{Y,ij} - \epsilon_{ij}^{\min}}{1 - \epsilon_{ij}^{\min}} \ge \frac{\Delta_{Y,ij} - \epsilon_{ij}}{1 - \epsilon_{ij}}.$$
Furthermore, for $M = 2$ and *any* prior $w \in (0, 1)$, letting $\bar\epsilon_w = \mathbb{E}_{z \sim P_w(\cdot|D)}[d_{\rm TV}(P_1(Y \mid D, z), P_2(Y \mid D, z))]$:
$$\Delta_Y \le \Delta_Z + \bar\epsilon_w.$$

**Proof.** Write $r_i(z) = p_i(z \mid D) - q_{ij}(z) \ge 0$ and $r_j(z) = p_j(z \mid D) - q_{ij}(z) \ge 0$, so $\int r_i = \int r_j = \Delta_{Z,ij}$. Decomposing
$$p_i(y \mid D) - p_j(y \mid D) = \int_{S_{ij}} q_{ij}(z)\big[p_i(y \mid D, z) - p_j(y \mid D, z)\big]\,dz + \int \big[r_i(z) p_i(y \mid D, z) - r_j(z) p_j(y \mid D, z)\big]\,dz$$
and taking $\frac{1}{2}\int |\cdot|\,dy$ via the triangle inequality gives: the first term is bounded by $\int_{S_{ij}} q_{ij}(z)\, d_{\rm TV}(P_i(Y \mid D, z), P_j(Y \mid D, z))\,dz = (1 - \Delta_{Z,ij})\epsilon_{ij}^{\min} \le (1 - \Delta_{Z,ij})\epsilon_{ij}$, while the second term equals $\Delta_{Z,ij}\, d_{\rm TV}(\tilde P_i, \tilde P_j) \le \Delta_{Z,ij}$ (where $\tilde P_k(y) = \Delta_{Z,ij}^{-1}\int r_k(z) p_k(y \mid D, z)\,dz$). For the averaged $M=2$ bound, note $q_{12}(z) = \min(p_1, p_2) \le w p_1 + (1-w) p_2 = p_w(z \mid D)$ for all $w \in [0, 1]$, so $\int_{S_{12}} q_{12}(z) d_z\,dz \le \bar\epsilon_w$. $\square$

*(Tightness: With $P_1(Z) = (0.4, 0.6, 0)$, $P_2(Z) = (0.4, 0, 0.6)$, $P_1(Y|0)=(1,0,0,0)$, $P_2(Y|0)=(1-\epsilon, \epsilon, 0, 0)$, $P_1(Y|1)=(0,0,1,0)$, $P_2(Y|2)=(0,0,0,1)$ and $\epsilon = 0.25$, we get $\Delta_Z = 0.6$, $\Delta_Y = 0.7 = \Delta_Z + (1-\Delta_Z)\epsilon$ identically. At $\epsilon = 0$, equality $\Delta_Z = \Delta_Y$ holds whenever $Y$ is a non-collapsing deterministic function of $Z$, while with stochastic $Y = \mathrm{Bern}(p(Z))$ at $p(0)=0.15, p(1)=0.85$ and $P_1(Z)=(0.7,0.3), P_2(Z)=(0.3,0.7)$ we get $\Delta_Z = 0.4, \Delta_Y = 0.28, \epsilon = 0, H(Y|D,Z,i) = 0.6098$ bits.)*

### Theorem 1b (Mutual-Information Trade-Off and Bayes Identification Error)
Let $I$ take values in $\{1, \dots, M\}$ with prior $P(I = i \mid D) = w_i$ ($H(I \mid D) = -\sum_i w_i \log_2 w_i$ in bits).

1. **Generalized Jensen–Shannon bound ($M = 2$):** For any $p \in [0, 1]$ and any two probability measures $P_1, P_2$ on $\mathcal{Y}$,
   $$\mathrm{JS}_p(P_1, P_2) \le h_2(p)\, d_{\rm TV}(P_1, P_2).$$
   *Proof.* Construct a maximal coupling $(Y_1, Y_2)$ of $(P_1, P_2)$ independent of $I \sim \mathrm{Bern}(p)$ so that $\mathbb{P}(Y_1 \neq Y_2) = d_{\rm TV}(P_1, P_2)$. Set $Y = Y_I$ and $E = \mathbf{1}[Y_1 \neq Y_2]$. Since $I \perp (Y_1, Y_2, E)$, we have $I(I; E) = 0$ and $I(I; Y \mid E = 0) = I(I; Y_1 \mid E = 0) = 0$. By the chain rule and data processing,
   $$\mathrm{JS}_p(P_1, P_2) = I(I; Y) \le I(I; Y, E) = \mathbb{P}(E = 1)\, I(I; Y \mid E = 1) \le d_{\rm TV}(P_1, P_2)\, H(I \mid E = 1) = h_2(p)\, d_{\rm TV}(P_1, P_2).$$
2. **Lower bound on $I(I; Z \mid D)$ ($M = 2$):** For any $w \in (0, 1)$, noting $h_2(P_w(I=1 \mid D, z)) = 0$ outside $S_{12}$ and $h_2(\cdot) \le 1$ bit, the chain rule $I(I; Z \mid D) + I(I; Y \mid D, Z) = I(I; Z, Y \mid D) \ge I(I; Y \mid D)$ implies
   $$I(I; Z \mid D) \ge \max\!\left(\frac{I(I; Y \mid D) - \epsilon\, h_2(w)}{1 - \epsilon},\; I(I; Y \mid D) - \bar\epsilon_w\right) \qquad (\epsilon < 1).$$
3. **$M$-patch extension:** Coupling $(Y_k)_{k \in A_z}$ via common sub-measure $q = \min_{k \in A_z} p_k$ on the active patch set $A_z = \{k : P_k(z \mid D) > 0\}$ gives $1 - \int q \le \sum_{k \neq k_0} d_{\rm TV}(P_{k_0}, P_k) \le (M - 1)\epsilon$, hence for $(M-1)\epsilon < 1$ (with $c = \min(1, (M-1)\epsilon)$):
   $$I(I; Z \mid D) \ge \frac{I(I; Y \mid D) - c\, H(I \mid D)}{1 - c}.$$
4. **Bayes minimum patch-identification error ($M = 2$):** $P_{\rm err}^{\rm Bayes}(I \mid D, Z) = \int \min(w p_1(z\mid D), (1-w) p_2(z\mid D))\,dz \ge \min(w, 1-w)(1 - \Delta_Z)$, with exact equality $P_{\rm err}^{\rm Bayes} = (1 - \Delta_Z)/2$ at $w = 1/2$.

**Numerical verification (`results.json`, `part1_dpi_theorems`):** Across 5,000 random 2-patch discrete distributions ($|\mathcal{Z}|, |\mathcal{Y}| \in \{2,\dots,5\}$, $w \in [0.05, 0.95]$) and 1,000 random $M \in \{3,4\}$-patch distributions, every bound had maximum violation `0.00e+00`.

**Conceptual implication for PC-010130.** Theorem 1a rules out the naive hope that $Z$ can carry zero information about the patch $i$ while enforcing $\epsilon \ll \Delta_Y$. However, it leaves open a sharp, physically meaningful positive construction in which $Z$ carries modest information ($\Delta_Z \ll 1$, small $I(i; Z \mid D)$, uniformly bounded likelihood ratio $P_1(z\mid D)/P_2(z\mid D) \in [\Lambda^{-1}, \Lambda]$ everywhere on $\mathcal{Z}$ so no outcome ever reveals $i$), while leaving $Y$ genuinely uncertain given $(D, Z)$ and driving $\epsilon$ to $0$ (or $\ll 10^{-2}\Delta_Y$).

---

## 2. Explicit Asymmetric Two-Parent-Vacuum CDL Open-Bubble Construction

### 2.1 Background Action, Thin-Wall Bounces, and Absence of Symmetry

Consider four canonical scalars coupled to Einstein gravity (reduced Planck units $M_{\rm Pl} = (8\pi G)^{-1/2} = 1$):
$$\mathcal{L} = \frac{1}{2} R - \frac{1}{2}(\partial\sigma)^2 - \frac{1}{2}(\partial\phi)^2 - \frac{1}{2}(\partial\chi)^2 - \frac{1}{2}(\partial\psi)^2 - V_{\rm tun}(\sigma) - V_{\rm inf}(\phi) - \frac{1}{2} m_\chi^2 \chi^2 - \frac{1}{2}\Big[m_0^2 + g^2 \chi^2 + \lambda_{\sigma\psi}(\sigma - \sigma_0)^2\Big]\psi^2.$$
The tunneling potential $V_{\rm tun}(\sigma)$ has two inequivalent metastable false vacua $\sigma_{+,1} = \sigma_0 + v_\sigma$ and $\sigma_{+,2} = \sigma_0 - v_\sigma$ with $V_{+,1} = 3 H_1^2 > V_{+,2} = 3 H_2^2 > 0$ (asymmetric tilt breaking $\mathbb{Z}_2$ completely, while keeping $(\sigma_{+,i} - \sigma_0)^2 = v_\sigma^2$ equal), separated by barriers of tension $S_1$ from a common pocket valley $\sigma_0$ with $V_{\rm tun}(\sigma_0) = 0$. Inside the nucleated open bubble ($\sigma = \sigma_0$), $\phi$ drives slow-roll inflation at Hubble scale $H_I$ ($V_{\rm inf} \simeq 3 H_I^2$) with $H_1 > H_2 > H_I$, and the $\sigma$-portal term vanishes identically so $m_\psi^2(\chi) = m_0^2 + g^2 \chi^2$. In both parent vacua ($\sigma = \sigma_{+,i}$), setting $\lambda_{\sigma\psi} v_\sigma^2 = (10 H_1)^2 - m_0^2$ gives $\psi$ a large identical mass $M_{\psi,1} = M_{\psi,2} = 10\,H_1 \gg H_1$, while leaving $\psi = 0$ identically on the classical CDL bounce solutions. Because $V_{+,1} \neq V_{+,2}$, the two parent-pocket patches have distinct Ricci curvatures ($R_1 = 12 H_1^2 \neq 12 H_2^2 = R_2$), bubble radii, and bounce actions—explicitly breaking any symmetry between patch 1 and patch 2.

In the thin-wall dS $\to$ dS limit, extremizing the Euclidean action difference
$$B_i(R) = 2\pi^2 R^3 S_1 + \frac{4\pi^2}{H_I^2}\big[(1 - H_I^2 R^2)^{3/2} - 1\big] - \frac{4\pi^2}{H_i^2}\big[(1 - H_i^2 R^2)^{3/2} - 1\big]$$
yields the Israel junction condition $\sqrt{1 - H_I^2 R_{B,i}^2} - \sqrt{1 - H_i^2 R_{B,i}^2} = \frac{S_1}{2} R_{B,i}$, solved exactly by
$$R_{B,i} = \frac{\rho_{0,i}}{\sqrt{\big(1 - \frac{1}{4} S_1 \rho_{0,i}\big)^2 + \rho_{0,i}^2 H_i^2}}, \qquad \rho_{0,i} = \frac{S_1}{H_i^2 - H_I^2}.$$
Choosing $H_I = 1.0\times 10^{-5}$, $H_2 = 1.5\times 10^{-5}$, $H_1 = 3.5\times 10^{-5}$, and $S_1 = 1.0\times 10^{-6}$ (all in $M_{\rm Pl} = 1$ units):

| Patch | $H_i / M_{\rm Pl}$ | $\Delta V_i / M_{\rm Pl}^4$ | $R_{B,i} M_{\rm Pl}$ | $H_i R_{B,i}$ | $B_{\rm CDL}$ | $B_{\rm flat}$ | Junction Residual |
|---|---|---|---|---|---|---|---|
| 1 | $3.5\times 10^{-5}$ | $3.375\times 10^{-9}$ | $888.66$ | $0.0311$ | $3.4641\times 10^{3}$ | $3.4659\times 10^{3}$ | $6.39\times 10^{-17}$ |
| 2 | $1.5\times 10^{-5}$ | $3.750\times 10^{-10}$ | $7958.71$ | $0.1194$ | $2.5006\times 10^{6}$ | $2.5266\times 10^{6}$ | $-3.21\times 10^{-17}$ |

Both bounces lie firmly in the semiclassical eternal-inflation regime ($B_i \gg 1$, $H_i R_{B,i} \ll 1$), and $dB_i/dR$ vanishes at $R_{B,i}$ to numerical precision ($|dB/dR| \le 1.2\times 10^{-10}$).

### 2.2 Parent-Vacuum State, Loop-Backreaction Audit, and Born Probabilities

The free light spectator $\chi$ ($m_\chi = 0.05\,H_I \ll H_I < H_2 < H_1$) does not couple to $\sigma$, so it matches smoothly across the thin wall. Because the $\sigma$-portal lifts $\psi$ to $M_{\psi,i} = 10\,H_1$ in both parent vacua, parent $\psi$ IR/thermal fluctuations are exponentially suppressed ($e^{-2\pi M_\psi / H_1} = 5.16\times 10^{-28}$), the identical flat-space 1-loop Coleman–Weinberg shift of $m_\chi^2$ is renormalized away identically into the bare mass $m_\chi^2$ in both parent vacua, and the remaining differential curved-space loop shift satisfies $\frac{g^2 (H_1^4 - H_2^4)}{16\pi^2 M_\psi^2 m_\chi^2} = 1.69\times 10^{-3} \ll 1$! (This completely eliminates the unscreened two-field Starobinsky–Yokoyama $\psi$ Hartree backreaction that would otherwise shift $m_\chi^2$ by $\mathcal{O}(1\text{--}3564)$ in the parent vacua.)

In the parent Euclidean de Sitter sphere $S^4_{H_i^{-1}}$ (volume $8\pi^2/(3 H_i^4)$), the zero-mode action $S_E(\chi_0) = \frac{4\pi^2 m_\chi^2}{3 H_i^4}\chi_0^2$ (matching the Starobinsky–Yokoyama equilibrium variance and the $\nu' \to 1$ pole of the open-dS Euclidean Wightman function, `gr-qc/9412025` Eq. (89), with $\nu' = \sqrt{9/4 - m^2/H^2} - 1/2$) therefore yields the Gaussian distribution
$$\chi_0 \mid i \sim \mathcal{N}(0, \sigma_i^2), \qquad \sigma_i^2 = \frac{3 H_i^4}{8\pi^2 m_\chi^2},$$
with $\sigma_1 = 47.756\,H_I$ and $\sigma_2 = 8.772\,H_I$ ($\sigma_1/\sigma_2 = 5.444$). Backreaction checks in $M_{\rm Pl} = 1$ units (`results.json`, `part2_cdl_background.backreaction`):
- Parent $\chi$ energy fraction: $7.76\times 10^{-12}$ (patch 1), $1.42\times 10^{-12}$ (patch 2);
- Pocket $\chi$ energy fraction at $\chi_{\max} = 18\,H_I = 1.8\times 10^{-4}\,M_{\rm Pl}$: $1.35\times 10^{-11}$ (and $3.75\times 10^{-11}$ at $30\,H_I$);
- Pocket $\psi$ energy fraction at $\chi_0 = 0$: $1.52\times 10^{-15}$ (1 e-fold), $9.12\times 10^{-14}$ (60 e-folds), $6.33\times 10^{-13}$ (SY equilibrium);
- Pocket $\psi$ 1-loop Hartree shift on $m_\chi^2$ over $\Delta N_1 = 1$ e-fold: $g^2 H_I^2/(4\pi^2 m_\chi^2) = 0.0570 \ll 1$;
- Pocket 1-loop CW shift on $m_\chi^2$ at $\chi_{\max} = 18\,H_I$: $g^4 \chi_{\max}^2 / (16\pi^2 m_\chi^2) = 0.0260 \ll 1$.

The local record $D$ specifies: (i) residing in a reheated pocket of vacuum $\sigma_0, V_{\rm inf}$ with identical interior couplings $(m_\chi, m_0, g, H_I)$ after curvature has inflated away ($(a H_I)^{-2} \ll 1$), (ii) a coarse local window $|\chi_0| \le \chi_{\max}$ (representing an extra local bound or a stability/waterfall threshold at $|\chi| = \chi_{\max}$, since the base Lagrangian itself has no instability there; note that **Model 2B requires no cutoff at all**, working cleanly at $\chi_{\max} = \infty$!), giving $P_i(\chi_0 \mid D) = \mathcal{N}(0, \sigma_i^2)\,\mathbf{1}_{|\chi_0|\le\chi_{\max}} / \mathrm{erf}(\chi_{\max}/(\sqrt{2}\sigma_i))$, and (iii) time ordering $t_D < t_Z < t_Y$. On super-horizon scales, cosmological squeezing decoheres the pointer basis $|\chi_0\rangle$, yielding $\hat\rho_i(\mid D) = \int_{-\chi_{\max}}^{\chi_{\max}} d\chi_0\, P_i(\chi_0 \mid D)\, |\chi_0\rangle\langle\chi_0| \otimes \hat\rho_{\psi}(\chi_0)$, where $\hat\rho_\psi(\chi_0)$ is the patch-independent Bunch–Davies/local state of the $\psi$ sector at background $\chi_0$. With a local POVM $E_Z(z) = \int K_{\sigma_Z}(z \mid \chi_0)|\chi_0\rangle\langle\chi_0|\,d\chi_0 \otimes \mathbb{I}_\psi$ acting solely on $\chi$ and a later projective measurement $E_Y(y) = \mathbb{I}_\chi \otimes \Pi_\psi(y)$ acting solely on $\psi$, the Born probability factorizes as
$$P_i(z, y \mid D) = \int_{-\chi_{\max}}^{\chi_{\max}} d\chi_0\, P_i(\chi_0 \mid D)\, K_{\sigma_Z}(z \mid \chi_0)\, P(y \mid \chi_0, D).$$

### 2.3 Model 2A: Continuous Portal-Coupled Later Quantum Mode ($Y = \psi_{\mathbf{k}_2}$)

Inside the pocket, $\psi$ has effective mass $m_\psi(\chi_0) = \sqrt{m_0^2 + g^2 \chi_0^2}$. Taking $m_0 = 0.06\,H_I$, $g = 0.075$, and $\chi_{\max} = 18\,H_I$, we have $m_\psi(\chi_0) \in [0.060, 1.351]\,H_I < \frac{3}{2} H_I$ ($\nu(\chi_0) = \sqrt{\frac{9}{4} - m_\psi^2/H_I^2} \in [0.651, 1.499]$ real, giving standard super-horizon squeezing). We take $Y$ to be the normalized real quadrature of a later-exiting Fourier mode $\psi_{\mathbf{k}_2}$ frozen at $x_2 = -k_2 \eta_Y = e^{-3.5} \approx 0.0302$ (and measured locally by a late-time observer after horizon re-entry post-reheating; linear transfer rescales $Y$ without changing $d_{\rm TV}$). Its exact Bunch–Davies Gaussian law is $Y \mid (\chi_0, D) \sim \mathcal{N}(0, v(\chi_0))$ with
$$v(\chi_0) = \frac{\pi x_2^3}{2}\big|H_{\nu(\chi_0)}^{(1)}(x_2)\big|^2 \in [0.001990, 0.990802] \qquad (v_{\max}/v_{\min} = 497.98\text{ at endpoints } [0, 18]\,H_I).$$

**Analytic uniform bound for finite noise $\sigma_Z > 0$.** Let $K_{\sigma_Z}(z \mid \chi_0) = \mathcal{N}(z; \chi_0, \sigma_Z^2)$. Note on the noise interpretation: measuring $Z = \chi(t_Z) + \eta_Z$ screens $i$ from $\chi(t_Y)$ with $\epsilon$ governed by the readout error $\eta_Z$; $\sigma_Z = \sqrt{\Delta N_1}\, H_I/(2\pi)$ applies when $m_\psi$ reflects $\chi_{\rm nuc}$ while $\chi$ fluctuates by $\Delta N_1$ before $t_Z$ (for reference we tabulate both $\Delta N_1 = 1$, $\sigma_Z = 0.159\,H_I$, and $\Delta N_1 = 60$, $\sigma_Z = 1.233\,H_I$). Two exact properties hold **uniformly for all $z \in \mathbb{R}$**:
1. *Uniform patch non-revelation:* By positivity of $K_{\sigma_Z}$, $\Lambda^{-1} \le P_1(z \mid D)/P_2(z \mid D) \le \Lambda$ for all $z \in \mathbb{R}$, with global supremum $\Lambda = \sup_{|\chi_0|\le\chi_{\max}} \max(P_1(\chi_0\mid D)/P_2(\chi_0\mid D),\, \text{inv}) = 4.5900$ (approached as $|z| \to \infty$).
2. *Log-Sobolev / Bakry–Émery $\mathcal{O}(\sigma_Z^2)$ TV bound:* On the convex interval $[-\chi_{\max}, \chi_{\max}]$, each posterior $p_i(\chi_0 \mid D, z)$ is $\rho_i$-strongly log-concave with $\rho_i = \sigma_Z^{-2} + \sigma_i^{-2} \ge \rho := \sigma_Z^{-2} + \max(\sigma_1,\sigma_2)^{-2}$, and $f(\chi_0) = \ln(p_1(\chi_0 \mid D, z)/p_2(\chi_0 \mid D, z))$ is $M$-Lipschitz with $M = \chi_{\max}|\sigma_2^{-2} - \sigma_1^{-2}|$. By Bakry–Émery LSI and Talagrand $T_2$/$T_1$, $W_1(p_1, p_2) \le \sqrt{\frac{2}{\rho} D_{\rm KL}(p_1 \| p_2)} \le M/\rho$. Combined with $d_{\rm TV}(\mathcal{N}(0, v_1), \mathcal{N}(0, v_2)) \le (2\pi e)^{-1/2}|\ln(v_1/v_2)|$ (verified numerically to $10^{-10}$),
   $$\epsilon_{\sup}(\sigma_Z) := \sup_{z \in \mathbb{R}} d_{\rm TV}\big(P_1(Y \mid D, z), P_2(Y \mid D, z)\big) \le \frac{L_Y M}{\sigma_Z^{-2} + \sigma_1^{-2}}, \qquad L_Y = \frac{1}{\sqrt{2\pi e}}\sup_{|\chi_0|\le\chi_{\max}}\left|\frac{d\ln v}{d\chi_0}\right|.$$
   Using exact `mpmath.diff` (capturing the boundary maximum at $\chi_0 = 18\,H_I$), $L_Y = 0.21272$ and $M = 0.22605$, giving at $\sigma_{Z,\rm nat} = H_I/(2\pi) = 0.15915\,H_I$:
   $$\epsilon_{\sup}(\sigma_{Z,\rm nat}) = 1.09540\times 10^{-3} \le 1.21802\times 10^{-3} \quad (\text{ratio } = 0.899).$$

**Model 2A headline audit ($\chi_{\max} = 18\,H_I$, $w = 0.5$):**
- Unconditioned discrepancy: $\Delta_Y = 0.13661$, $I(i; Y \mid D) = 0.01792$ bits ($\mathrm{Var}_1(Y) = 0.3858$, $\mathrm{Var}_2(Y) = 0.5506$).
- Conditioned (noiseless $Z = \chi_0$): $\epsilon_{\sup} = 0$ identically.
- Conditioned ($\sigma_{Z,\rm nat} = H_I/(2\pi)$): $\epsilon_{\sup} = 1.0954\times 10^{-3}$ (attained at $z = 17.508\,H_I$; at $z=0$, $d_{\rm TV} = 3.06\times 10^{-8}$; at $z = \chi_{\max}+5\sigma_Z$, $3.97\times 10^{-5}$; at $2z_{\sup,\rm hi}$, $7.62\times 10^{-8}$), $\epsilon_{\rm avg}(w=\tfrac{1}{2}) = 2.441\times 10^{-4}$.
- Patch non-revelation: $\Delta_Z = 0.2153$ (noiseless $0.2154$), true global $\Lambda = 4.590$ (grid max $4.559$ on $[0, 18+5\sigma_Z]$; at the endpoints of $[-\chi_{\max}, \chi_{\max}]$, $p_2(0)/p_1(0) = 1.666$ and $p_1(\chi_{\max})/p_2(\chi_{\max}) = 4.590$), $I(i; Z \mid D) = 0.04911$ bits (noiseless $0.04916$ bits), $P_{\rm err}^{\rm Bayes}(w=\tfrac{1}{2}) = 0.3924$.
- Non-recording of $Y$: $\mathrm{Cov}(Y, Z \mid D, i) = 0$ identically by parity, $\mathbb{E}[\mathrm{Var}(Y \mid D, Z, i)]/\mathrm{Var}(Y \mid D, i) = 1.000$ (scale-free), $I(Y; Z \mid D, 1) = 0.473$ bits and $I(Y; Z \mid D, 2) = 0.275$ bits (scale-free); for noiseless $Z = \chi_0$ in the dimensionless normalization above ($\sigma_{Y|D,1} = 0.621, \sigma_{Y|D,2} = 0.742$), $h(Y \mid D, 1) = 1.171$ vs. $h(Y \mid D, Z, 1) = 0.697$ bits and $h(Y \mid D, 2) = 1.564$ vs. $h(Y \mid D, Z, 2) = 1.289$ bits.

**Noise scan (`model2a_noise_scan.csv`; peak refined via `minimize_scalar` over extended $z$):**

| $\sigma_Z / H_I$ | $\Delta_Z$ | $\epsilon_{\sup}$ | $z_{\rm peak}/H_I$ | $\epsilon_{\rm avg}(w=\tfrac{1}{2})$ | LSI Bound $L_Y M/\rho$ | Actual / Bound | $\Lambda_{\rm grid}$ (global $4.590$) |
|---|---|---|---|---|---|---|---|
| $0.050$ | $0.2154$ | $1.1595\times 10^{-4}$ | $17.824$ | $2.075\times 10^{-5}$ | $1.2021\times 10^{-4}$ | $0.965$ | $4.580$ |
| $0.159$ ($1/2\pi$) | $0.2153$ | $1.0954\times 10^{-3}$ | $17.508$ | $2.441\times 10^{-4}$ | $1.2180\times 10^{-3}$ | $0.899$ | $4.559$ |
| $0.500$ | $0.2146$ | $8.8258\times 10^{-3}$ | $16.733$ | $2.260\times 10^{-3}$ | $1.2020\times 10^{-2}$ | $0.734$ | $4.494$ |
| $1.000$ | $0.2122$ | $2.6791\times 10^{-2}$ | $15.901$ | $8.087\times 10^{-3}$ | $4.8065\times 10^{-2}$ | $0.557$ | $4.399$ |
| $1.233$ ($\sqrt{60}/2\pi$) | $0.2106$ | $3.6097\times 10^{-2}$ | $15.575$ | $1.163\times 10^{-2}$ | $7.3033\times 10^{-2}$ | $0.494$ | $4.355$ |
| $2.000$ | $0.2030$ | $6.6017\times 10^{-2}$ | $14.905$ | $2.536\times 10^{-2}$ | $1.9201\times 10^{-1}$ | $0.344$ | $4.211$ |
| $5.000$ | $0.1508$ | $1.3983\times 10^{-1}$ | $15.671$ | $7.935\times 10^{-2}$ | $1.1891$ | $0.118$ | $3.682$ |
| $15.000$ | $0.0405$ | $1.8316\times 10^{-1}$ | $47.104$ | $1.317\times 10^{-1}$ | $9.8478$ | $0.019$ | $2.377$ |
| $50.000$ | $0.0043$ | $1.8916\times 10^{-1}$ | $427.203$ | $1.365\times 10^{-1}$ | $57.350$ | $0.003$ | $1.220$ |

As $\sigma_Z \to \infty$, $\Delta_Z \to 0$ and $\epsilon_{\rm avg} \to 0.1365 = \Delta_Y$, confirming Theorem 1a. (At $\sigma_Z = 50\,H_I$, the extended peak occurs at $z = 427.2\,H_I$ where $z/\sigma_Z^2$ tilts both posteriors toward $+\chi_{\max}$ before decaying to $0.0261$ at $2 z_{\sup,\rm hi}$ and $0$ as $z \to +\infty$.)

**Pareto frontier over cutoff $\chi_{\max}$ (`model2a_pareto.csv`, with $g = \min(0.075, 1.35/\chi_{\max})$):**

| $\chi_{\max}/H_I$ | $g$ | $\Delta_Y$ | $\Delta_Z^0$ | $\Lambda_0$ | $I(i; Z\mid D)$ (bits) | $P_{\rm err}^{\rm Bayes}$ | $\epsilon_{\sup}(\sigma_{Z,\rm nat})$ | $I(Y; Z\mid D,1)$ (bits) |
|---|---|---|---|---|---|---|---|---|
| $12.0$ | $0.0750$ | $0.0390$ | $0.1075$ | $1.89$ | $0.0117$ | $0.446$ | $3.64\times 10^{-4}$ | $0.132$ |
| $15.0$ | $0.0750$ | $0.0822$ | $0.1598$ | $2.79$ | $0.0264$ | $0.420$ | $6.38\times 10^{-4}$ | $0.274$ |
| $18.0$ | $0.0750$ | $0.1366$ | $0.2154$ | $4.59$ | $0.0492$ | $0.392$ | $1.10\times 10^{-3}$ | $0.473$ |
| $22.0$ | $0.0614$ | $0.1759$ | $0.2880$ | $10.68$ | $0.0905$ | $0.356$ | $1.12\times 10^{-3}$ | $0.470$ |
| $28.0$ | $0.0482$ | $0.2181$ | $0.3814$ | $56.98$ | $0.1630$ | $0.309$ | $1.13\times 10^{-3}$ | $0.464$ |
| $40.0$ | $0.0338$ | $0.2511$ | $0.5039$ | $7093$ | $0.2815$ | $0.248$ | $1.16\times 10^{-3}$ | $0.446$ |
| $150.0$ | $0.0090$ | $0.1077$ | $0.6693$ | $4.20\times 10^{60}$ | $0.4623$ | $0.165$ | $6.47\times 10^{-3}$ | $0.116$ |

Without the cutoff ($\chi_{\max} = 150$), $\Lambda_0$ explodes exponentially so rare tail values of $Z$ uniquely reveal patch 1.

### 2.4 Model 2B: Discrete Two-Body Kinematic-Threshold Decay ($Y \in \{0,1\}$, 1-bit $Z_{\rm bin}$)

In the same two-parent-vacuum open-bubble background, consider a local unstable particle $\Phi_{\rm loc}$ decaying via $\Phi_{\rm loc} \to \psi\psi$ (open when $2 m_\psi(\chi_0) < M_\Phi$, i.e., $|\chi_0| < \tau$) versus a slower loop/three-body channel ($|\chi_0| \ge \tau$). (Note that Model 2B also remains loop-clean even without the $\sigma$-portal if $m_0 > H_1, g \ll 1$, taking $M_\Phi > 2 m_0$.) Letting $Y \in \{0, 1\}$ indicate whether decay occurs within a fixed local proper time $T$ ($P(Y=1 \mid \chi_0, D) = p_{\rm hi} = 0.85$ for $|\chi_0| < \tau$, $p_{\rm lo} = 0.15$ for $|\chi_0| \ge \tau$), and placing the threshold at the exact density crossing $\tau$ where $p_1(\tau \mid D) = p_2(\tau \mid D)$, the coarse 1-bit observable $Z_{\rm bin} = \mathbf{1}[|\chi_0| > \tau]$ yields (`model2b_threshold.csv`):

| $\chi_{\max}/H_I$ | $p_{\rm flip}$ | $\tau / H_I$ | $\Delta_Y$ | $\Delta_Z$ | $\epsilon_{\sup}$ | $\Lambda$ | $P_{\rm err}^{\rm Bayes}$ | $I(i; Z\mid D)$ (bits) | $H(Y \mid D, Z, 1)$ (bits) |
|---|---|---|---|---|---|---|---|---|---|
| $14.0$ | $0.00$ | $7.408$ | $0.0992$ | $0.1418$ | $5.55\times 10^{-17}$ | $1.438$ | $0.4291$ | $0.0152$ | $0.6098$ |
| **$18.0$** | **$0.00$** | **$9.018$** | **$0.1508$** | **$0.2154$** | **$0.000$** | **$1.784$** | **$0.3923$** | **$0.0358$** | **$0.6098$** |
| $18.0$ | $0.01$ | $9.018$ | $0.1508$ | $0.2111$ | $1.090\times 10^{-2}$ | $1.756$ | $0.3945$ | $0.0343$ | $0.6271$ |
| $18.0$ | $0.05$ | $9.018$ | $0.1508$ | $0.1938$ | $4.904\times 10^{-2}$ | $1.652$ | $0.4031$ | $0.0286$ | $0.6909$ |
| $22.0$ | $0.00$ | $10.338$ | $0.2016$ | $0.2880$ | $0.000$ | $2.256$ | $0.3560$ | $0.0652$ | $0.6098$ |
| **$30.0$** | **$0.00$** | **$12.238$** | **$0.2851$** | **$0.4074$** | **$6.94\times 10^{-17}$** | **$3.508$** | **$0.2963$** | **$0.1346$** | **$0.6098$** |
| $150.0$ | $0.00$ | $16.420$ | $0.4685$ | $0.6693$ | $5.55\times 10^{-17}$ | $11.933$ | $0.1653$ | $0.3820$ | $0.6098$ |
| **$\infty$** | **$0.00$** | **$16.428$** | **$0.4688$** | **$0.6698$** | **$0.000$** | **$11.963$** | **$0.1651$** | **$0.3825$** | **$0.6098$** |

Even with **no cutoff** ($\chi_{\max} = \infty$), $\Lambda = 11.963$ stays uniformly finite across all outcomes, while at $\chi_{\max} = 30\,H_I$, $\Delta_Y = 0.2851$, $\epsilon_{\sup} = 0$, every outcome keeps $P(i=1 \mid D, z) \in [0.222, 0.778]$, and $Y$ retains $H(Y \mid D, Z, i) = h_2(0.15) = 0.6098$ bits of intrinsic quantum randomness. (With a smooth kinematic phase-space turn-on $\sqrt{1 - 4 m_\psi^2/M_\Phi^2}$, the 1-bit observable picks up a small nonzero $\epsilon$ from the transition layer, whereas measuring $Z = \chi_0$ as in Model 2A restores exact $\epsilon = 0$.)

---

## 3. Unscreened Single-Field Open-Bubble (STY/GMST) Characterization & Disjoint/Symmetric No-Go

Consider now the single-field thin-wall CDL open-bubble model without a spectator screening field $\chi_0$. Combining Garriga, Montes, Sasaki & Tanaka (`astro-ph/9811257`) Eqs. (123) and (144), distinct parent vacua enter the zero-mean Gaussian Euclidean continuum spectrum directly through the bubble-wall reflection amplitude $\varrho_{+,i}(p)$ and phase $\delta_{p,i}$:
$$\langle |\mathcal{R}_c^p|^2 \rangle_i \propto \frac{2\big(\cosh\pi p + |\varrho_{+,i}(p)|\cos\delta_{p,i}\big)}{\sinh^2\pi p}\left|\frac{\Gamma(\nu' + \tfrac{1}{2})}{\Gamma(\nu' + ip + 1)}\right|^2, \qquad e^{i\delta_{p,i}} = \frac{\varrho_{+,i}}{|\varrho_{+,i}|}\,\frac{\overline{\mathcal{T}_S^p}}{\mathcal{T}_S^p} = \frac{\varrho_{+,i}}{|\varrho_{+,i}|}\,\frac{(2-ip)\Gamma(1-ip)\Gamma(\nu'+ip+1)}{(2+ip)\Gamma(1+ip)\Gamma(\nu'-ip+1)}.$$
*(Footnote on `astro-ph/9811257`: Eq. (145) omits the factor $|\varrho_+|$ present in Eq. (123), and Eq. (146) swaps $\pm ip$ in $\Gamma(\nu' \pm ip + 1)$. Using Eqs. (123)+(144) directly via `T_fac = (2+ip)*Gamma(1+ip)/Gamma(nu'+ip+1)` and `delta_p = arg(r * conj(T_fac) / T_fac)` fixes both issues and avoids squaring the reflection phase. With $\nu' = 0.98$, the UV normalization converges to $\Pi_i(p = 80) = 0.999850$.)*

### Theorem 2 (Exact Gaussian Schur-Complement Characterization)
For any zero-mean jointly Gaussian local observables $(Z, Y) \in \mathbb{R}^{d_Z} \times \mathbb{R}^{d_Y}$ with positive-definite patch covariances $\Sigma^{(1)}, \Sigma^{(2)} \succ 0$, let $B_i = \Sigma_{YZ}^{(i)}(\Sigma_{ZZ}^{(i)})^{-1}$ and $S_i = \Sigma_{YY}^{(i)} - B_i \Sigma_{ZY}^{(i)}$. Then:
1. $P_1(Y \mid D, z) = P_2(Y \mid D, z)$ for all $z \in \mathbb{R}^{d_Z}$ if and only if $B_1 = B_2$ and $S_1 = S_2$.
2. Equivalently, $Y = B Z + \eta$ where $\eta \sim \mathcal{N}(0, S)$ is independent of $Z$ and independent of patch $i$.
3. **Symmetric equal-variance corollary:** If $d_Z = d_Y = 1$ and $\Sigma_{ZZ}^{(i)} = \Sigma_{YY}^{(i)} = \sigma_i^2$ with $\sigma_1 \neq \sigma_2$, then exact prior independence holds iff $B_1 = B_2 = \pm 1$ ($Y = \pm Z$, trivial case (c)). Moreover, whenever $B_1 \neq B_2$, $\sup_{z \in \mathbb{R}} d_{\rm TV}(P_1(Y \mid D, z), P_2(Y \mid D, z)) = 1$; whenever $B_1 = B_2 = r \in (-1, 1)$, scale invariance of centered Gaussian TV gives $d_{\rm TV}(P_1(Y \mid D, z), P_2(Y \mid D, z)) = \Delta_Y$ for every $z$.

*Proof.* Conditional Gaussian laws are $\mathcal{N}(B_i z, S_i)$, coinciding for all $z$ iff $B_1 z = B_2 z\ \forall z$ and $S_1 = S_2$. Setting $\eta = Y - B Z$ gives $\mathrm{Cov}_i(\eta, Z) = 0$ and $\mathrm{Cov}_i(\eta) = S_i = S$. For (3), $S_i = \sigma_i^2(1 - B_i^2)$, so $B_1 = B_2 = B$ and $S_1 = S_2$ with $\sigma_1^2 \neq \sigma_2^2$ force $B^2 = 1$. $\square$

### Numerical Test on Open-Bubble Continuum Modes and Low-$\ell$ CMB Sky

Using the unitary Dirac-delta barrier reflection model $\varrho_{+,i}(p) = -i\lambda_i/(p + i\lambda_i)$ ($|\varrho_{+,i}| < 1$) with $\lambda_1 = 4.0$, $\lambda_2 = 0.2$, and $\nu' = 0.98$, destructive interference suppresses low-$p$ power in patch 1 relative to patch 2 while UV modes converge exponentially to flat dS:
- $p = 0.2$: $|\varrho_1| = 0.999$, $|\varrho_2| = 0.707$, $F_1/F_2 = 0.289641$, $\mathrm{TV}_{\rm mode} = 0.2906$;
- $p = 0.5$: $|\varrho_1| = 0.992$, $|\varrho_2| = 0.371$, $F_1/F_2 = 0.658367$, $\mathrm{TV}_{\rm mode} = 0.1008$;
- $p = 1.0$: $F_1/F_2 = 0.939212$, $\mathrm{TV}_{\rm mode} = 0.0152$;
- $p = 2.0$: $F_1/F_2 = 0.998217$, $\mathrm{TV}_{\rm mode} = 0.0004$;
- $p = 10.0$: $F_1/F_2 = 1.000000$, $\mathrm{TV}_{\rm mode} = 0.0000$.

Projecting onto exact $H^3$ Sachs–Wolfe radial eigenfunctions $|\Phi_{p\ell}(\zeta)|^2 = \frac{\pi}{2\sinh\zeta}\prod_{m=1}^\ell(p^2+m^2)\,|P_{ip-1/2}^{-\ell-1/2}(\cosh\zeta)|^2$ integrated over $p \in [0.05, 80.0]$ ($n_p = 120$; flat limit verified at $\zeta = 10^{-3}, p = 10^3$ to max rel. err $1.32\times 10^{-5}$ for $\ell=0..3$; quadrature convergence $n_p = 120 \to 240$ is $4.54\times 10^{-5}$; $p_{\max} = 40 \to 80$ is $1.29\times 10^{-2}$ for $\ell = 2\dots 6$ and $5.07\times 10^{-2}$ for $\ell = 2\dots 12$) gives:

| $\zeta$ | Pair | $\Delta_Y$ | $\epsilon_{\rm avg}(w=\tfrac{1}{2})$ | $\epsilon_{\rm avg}/\Delta_Y$ | $\epsilon_{\sup}$ |
|---|---|---|---|---|---|
| $0.8$ | Disjoint $(a_{2,0}, a_{3,0})$ ($C_{2,1}/C_{2,2} = 0.9890$) | $5.85\times 10^{-4}$ | $5.85\times 10^{-4}$ | $1.000$ | $5.85\times 10^{-4}$ |
| $0.8$ | Two-spot $\Delta T(\hat n_1), \Delta T(\hat n_2)$, $\theta = 30^\circ$ | $6.74\times 10^{-4}$ | $7.64\times 10^{-4}$ | $1.135$ | **$1.000$** |
| $0.8$ | Two-spot, $\theta = 60^\circ$ | $6.74\times 10^{-4}$ | $6.68\times 10^{-4}$ | $0.991$ | **$1.000$** |
| $0.8$ | Two-spot, $\theta = 90^\circ$ | $6.74\times 10^{-4}$ | $7.17\times 10^{-4}$ | $1.065$ | **$1.000$** |
| $0.8$ | Two-spot, $\theta = 120^\circ$ | $6.74\times 10^{-4}$ | $6.78\times 10^{-4}$ | $1.007$ | **$1.000$** |
| $0.8$ | Two-spot, $\theta = 180^\circ$ | $6.74\times 10^{-4}$ | $7.84\times 10^{-4}$ | $1.164$ | **$1.000$** |
| $0.4$ | Two-spot, $\theta = 30^\circ\dots 180^\circ$ | $5.15\times 10^{-5}$ | $(5.12\text{--}6.75)\times 10^{-5}$ | $0.994\text{--}1.310$ | **$1.000$** |

*(The projection suppresses mode-level $\mathrm{TV} = 0.291$ at $p=0.2$ down to $\Delta_Y \sim 6.7\times 10^{-4}$ at $\ell \ge 2$, matching `astro-ph/9811257` Sec. VI. Asymmetric multi-mode combinations such as $Z = a_2, Y = a_2 + a_{10}$ with common $C_{10}$ satisfy Theorem 2 algebraically with $\epsilon_{\sup} = 0$, but merely share an additive summand—contrasting sharply with Models 2A and 2B where $Z$ and $Y$ belong to distinct physical fields with $\mathrm{Cov}(Y, Z \mid D, i) = 0$. A 2D random-matrix check of Theorem 2 yields $\max|B_1 - B_2| = 1.39\times 10^{-17}$ and $\max|S_1 - S_2| = 1.78\times 10^{-15}$.)*

---

## 4. Convergence, Limiting Cases, and Independent Cross-Checks

### 4.1 Quadrature Convergence (Model 2A Headline, `model2a_convergence.csv`)

| $n_{\rm GL}$ | $\Delta_Y$ | $\Delta_Z^0$ (exact) | $\epsilon_{\sup}(\sigma_{Z,\rm nat})$ | $\epsilon_{\rm avg}(w=\tfrac{1}{2})$ | $|1 - \int p_1(y)|$ | $I(i; Y\mid D)$ (bits) | $I(i; Z\mid D)$ (bits) |
|---|---|---|---|---|---|---|---|
| $64$ | $0.13663693$ | $0.21536218$ | $1.7678\times 10^{-3}$ | $1.6349\times 10^{-4}$ | $6.66\times 10^{-16}$ | $0.01791531669827$ | $0.0491319494$ |
| $128$ | $0.13663828$ | $0.21536218$ | $1.09543\times 10^{-3}$ | $2.4265\times 10^{-4}$ | $4.44\times 10^{-16}$ | $0.01791531669827$ | $0.0491116849$ |
| $256$ | $0.13661070$ | $0.21536218$ | $1.09540\times 10^{-3}$ | $2.44136\times 10^{-4}$ | $4.44\times 10^{-16}$ | $0.01791531669827$ | $0.0491112755$ |
| $512$ | $0.13660370$ | $0.21536218$ | $1.09536\times 10^{-3}$ | $2.44136\times 10^{-4}$ | $2.11\times 10^{-15}$ | $0.01791531669827$ | $0.0491112755$ |

*(Note: $n_{\rm GL} = 64$ under-resolves the narrow $\sigma_{Z,\rm nat} = 0.159$ kernel on $[-18, 18]$; by $n_{\rm GL} = 256 \to 512$, $\epsilon_{\sup}$ agrees to $3.7\times 10^{-8}$, $\epsilon_{\rm avg}$ to $<10^{-9}$, $I(i; Y\mid D)$ to $10^{-14}$, and $\Delta_Y$ to $7.0\times 10^{-6}$ due to the integrable $|p_1 - p_2|$ crossing cusp. Tail truncation at $z_{\max} = \chi_{\max} + 5\sigma_Z$ gives norm error $5.39\times 10^{-10}$.)*

### 4.2 Limiting Cases & Monte Carlo Cross-Check

- **Symmetry limit ($H_1 \to H_2 = 1.5\,H_I$):** $\Delta_Y = 0$, $\Delta_Z^0 = 0$, $\Lambda_0 = 1.0$, $\epsilon_{\sup}(\sigma_{Z,\rm nat}) = 0.0$. As $H_1/H_2$ grows from $1.033$ to $2.667$, $\Delta_Y$ grows monotonically from $0.0132$ to $0.1391$, $\Lambda_0$ from $1.232$ to $4.682$, and $\epsilon_{\sup}$ from $1.39\times 10^{-4}$ to $1.11\times 10^{-3}$.
- **Varying location prior $w \in [0.01, 0.99]$:** $\epsilon_{\sup}(\sigma_{Z,\rm nat}) = 1.0954\times 10^{-3}$ is strictly independent of $w$; $I(i; Z\mid D)$ and $I(i; Y\mid D)$ peak at $w = 0.5$ and satisfy Theorem 1b everywhere.
- **Monte Carlo cross-check ($2\times 10^5$ independent samples per patch, `seed=42`):** $\mathrm{Var}_1(Y) = 0.38549$ vs. GL $0.38577$ (rel. err $7.4\times 10^{-4}$), $\mathrm{Var}_2(Y) = 0.55119$ vs. GL $0.55058$ (rel. err $1.1\times 10^{-3}$), 40-bin $\Delta_Y^{\rm MC} = 0.13658$ vs. GL $0.13661$, 40-bin $\Delta_Z^{\rm MC} = 0.21689$ vs. exact $0.21536$, sample covariances $\mathrm{Cov}(Y, Z) = 0.0114, 0.0084$ (consistent with zero at $N=2\times 10^5$). In the finite slice $|Z - 0.3\chi_{\max}| < 0.05\chi_{\max}$ ($n_1=10135, n_2=14077$, 14 bins), $\Delta_Y^{\rm cond,MC} = 0.0114$, matching expected finite-sample histogram noise $\sim 0.013$.

---

## 5. Limitations, Weakest Step, and Still Open

1. **Interpretation of "Z does not reveal the patch":** Theorem 1a proves *no* observable $Z$ can have $\Delta_Z = 0$ while reducing $\epsilon$ below $\Delta_Y$. Our constructions avoid patch revelation in the strong uniform pointwise and Bayesian sense ($\Lambda = 1.78\text{--}4.59$ uniformly over all $z \in \mathbb{R}$, $P_{\rm err}^{\rm Bayes} = 0.30\text{--}0.39$, $I(i; Z\mid D) = 0.036\text{--}0.135$ bits; and even $\Lambda = 11.96$ with no cutoff in Model 2B).
2. **Thin-wall matching and interior loop window:** In Models 2A–2B, $P_i(\chi_0)$ uses the exact $S^4$/Starobinsky–Yokoyama zero-mode variance matched smoothly across a small thin-wall CDL bubble ($H_i R_{B,i} \le 0.12$) with the $\sigma$-portal suppressing parent $\psi$ fluctuations ($M_{\psi,i} = 10\,H_1$), rather than a full numerical bounce-wall Green's function. In Model 2A, keeping interior $\psi$ Hartree backreaction small requires $\Delta N_1 \sim \mathcal{O}(1)$ e-folds (or smaller $g$), and in Model 2B exact $\epsilon = 0$ for 1-bit $Z_{\rm bin}$ assumes a sharp kinematic step threshold.
3. **Still open:** Whether non-trivial location-prior independence can occur in a *single-field* inflaton model (without a spectator/modulus screening field $\chi$), or via a genuinely non-Markovian quantum state beyond thin-wall Gaussian perturbation theory and exact CDL wall Green's functions.

## Files in `submission/PC-010130/`
- `solve_pc010130.py`: standalone reproducible script generating all tables and checks.
- `results.json`: full structured numerical output.
- `model2a_noise_scan.csv`, `model2a_pareto.csv`, `model2a_convergence.csv`, `model2b_threshold.csv`: tabular summaries.
- `solution.md`: this report.

## Primary References Opened
- A. Albrecht and D. Phillips, *Origin of probabilities and their application to the multiverse*, Phys. Rev. D 90, 123514 (2014), `arXiv:1212.0953`.
- J. Hartle and T. Hertog, *One Bubble to Rule Them All*, Phys. Rev. D 95, 123502 (2017), `arXiv:1604.03580`.
- J. Khoury and S. S. C. Wong, *Bayesian Reasoning in Eternal Inflation: A Solution to the Measure Problem*, Phys. Rev. D 108, 023506 (2023), `arXiv:2205.11524`.
- M. Sasaki, T. Tanaka, and K. Yamamoto, *Euclidean Vacuum Mode Functions for a Scalar Field on Open de Sitter Space*, Phys. Rev. D 51, 2979 (1995), `arXiv:gr-qc/9412025`.
- J. Garriga, X. Montes, M. Sasaki, and T. Tanaka, *Spectrum of Cosmological Perturbations in the One-Bubble Open Universe*, Nucl. Phys. B 551, 317 (1999), `arXiv:astro-ph/9811257`.
