# PC-002216: Screened-Plasmon Pairing Mechanism in Superconducting Doped Topological Insulators ($\mathrm{Cu}_x\mathrm{Bi}_2\mathrm{Se}_3$)

## Executive Summary

We answer the question posed by Ruhman and Lee (2016) [Phys. Rev. B 94, 224515; arXiv:1605.01737] for the prototypical superconducting doped topological insulator $\mathrm{Cu}_x\mathrm{Bi}_2\mathrm{Se}_3$ ($n \approx 1.0\text{--}2.0 \times 10^{20}\ \mathrm{cm}^{-3}$, $T_c \approx 3.2\text{--}3.8\ \mathrm{K}$) using a realistic 4-band massive Dirac $\mathbf{k}\cdot\mathbf{p}$ model, the full UV-finite subtracted intraband + interband Dirac RPA polarizability, published anisotropic high-frequency and polar-phonon dielectric tensors, exact 4-band Dirac spinor form factors across all four $D_{3d}$ pairing channels ($A_{1g}, A_{1u}, A_{2u}, E_u$), and an off-shell linearized Matsubara Eliashberg solver with explicit per-spin DOS $N_\sigma(\xi) = \frac{1}{2} N_{\mathrm{tot}}(\xi)$, normal-state renormalization $Z(p, i\omega_n)$, and sensitivity checks including the energy shift $\chi(p, i\omega_n)$.

**Main quantitative findings at $n = 1.4 \times 10^{20}\ \mathrm{cm}^{-3}$ (baseline: $M = 0.15\ \mathrm{eV}$, $v_\perp = 3.33\ \mathrm{eV}\cdot\text{\AA}$, $v_z = 2.26\ \mathrm{eV}\cdot\text{\AA}$, WBF2015 dielectric tensor):**

1. **Yes, the screened carrier plasmon lies below $E_F$:** $E_F = 343.4\ \mathrm{meV}$ (measured from the conduction-band edge), and the long-wavelength carrier plasmon sits at $\hbar\omega_p^\perp = 144.6\ \mathrm{meV} = 0.421\,E_F$ and $\hbar\omega_p^z = 125.5\ \mathrm{meV} = 0.365\,E_F$ (analytic $q\to 0$ check: $145.0$ and $125.7\ \mathrm{meV}$), well above the polar LO phonons ($15.4\text{--}20.3\ \mathrm{meV}$). Unlike dilute $\mathrm{SrTiO}_3$ ($\omega_\infty \ll \omega_{\mathrm{LO}}$), superconducting $\mathrm{Cu}_x\mathrm{Bi}_2\mathrm{Se}_3$ lies in the opposite regime ($\omega_\infty \gg \omega_{\mathrm{LO}}$), so the plasmon is screened by $\epsilon_\infty^\perp = 29.0$ ($\epsilon_{\mathrm{eff}}^\perp = 27.58$ with Pauli-blocked interband correction) and $\epsilon_\infty^z = 17.4$ ($\epsilon_{\mathrm{eff}}^z = 16.75$), *not* by the large static in-plane lattice permittivity $\epsilon_0^\perp \approx 114\text{--}150$.
2. **No, pure dynamically screened plasmon pairing is far too weak to account for $T_c \approx 3.8\ \mathrm{K}$:** At $T = 3.8\ \mathrm{K}$ and $\omega_{\mathrm{cut}} = E_{\mathrm{cut}} = 1.0\,E_F$ (Ruhman–Lee retarded cutoff), the leading linearized Eliashberg eigenvalues for pure electronic dynamical screening (`plasmon_only`) are $\lambda_{A_{1g}} = 0.05888$, $\lambda_{A_{1u}} = 0.05912$, and $\lambda_{A_{2u}} = \lambda_{E_u} = 0.05959$ (far below the transition threshold $\lambda = 1$). Extending to a full-bandwidth cutoff $\omega_{\mathrm{cut}} = E_{\mathrm{cut}} = 15.0\,E_F$ raises these only to $0.08754, 0.08784, 0.08821$. Down to $T = 1\ \mu\mathrm{K}$, $\lambda$ grows with decaying logarithmic increments and reaches only $0.0898\text{--}0.0936$ (`cut = 1.0 E_F`) or $0.1396\text{--}0.1451$ (`cut = 15.0 E_F`), remaining far below unity.
3. **Combined plasmon + polar-phonon Coulomb kernel (`full`) is also subcritical on its own:** At $T = 3.8\ \mathrm{K}$, $\lambda_{A_{1g}} = 0.11475$, $\lambda_{A_{1u}} = 0.10982$, $\lambda_{A_{2u}} = \lambda_{E_u} = 0.09932$ (`cut = 1.0 E_F`), and $0.14731, 0.14203, 0.13045$ (`cut = 15.0 E_F`). At $T = 1\ \mu\mathrm{K}$, `full` remains well below unity ($0.2498$ at `1.0 E_F`, $0.3252$ at `15.0 E_F`).
4. **Dynamical plasmon screening slightly *suppresses* phonon-mediated pairing ($\omega_D = 15\ \mathrm{meV}$):** Compared against static $\epsilon_\infty$-screened Coulomb repulsion at $T_c = 3.8\ \mathrm{K}$, turning on plasmon dynamics *raises* the required $\lambda_{\mathrm{ph}}$ by $+0.0141$ (`cut = 1.0 E_F`, reducing $T_c$ from $3.80\ \mathrm{K}$ to $3.49\ \mathrm{K}$, $-8.0\%$) and $+0.0120$ (`cut = 15.0 E_F`, reducing $T_c$ from $3.80\ \mathrm{K}$ to $3.55\ \mathrm{K}$, $-6.5\%$). Similarly, adding plasmon dynamics on top of polar phonons raises $\lambda_{\mathrm{ph}}^{\mathrm{req}}$ by $+0.0130$ (`cut = 1.0 E_F`, $T_c: 4.85 \to 4.50\ \mathrm{K}$, $-7.1\%$) and $+0.0109$ (`cut = 15.0 E_F`, $T_c: 4.75 \to 4.48\ \mathrm{K}$, $-5.8\%$). By contrast, screening by the polar LO phonons themselves ($\epsilon_0^\perp = 150.2$ vs. $\epsilon_\infty^\perp = 29.0$) reduces $\lambda_{\mathrm{ph}}^{\mathrm{req}}$ by $-0.0445$ (`1.0 E_F`) and $-0.0430$ (`15.0 E_F`), over $3\times$ larger and opposite in sign to the dynamical plasmon shift.
5. **Robustness across models and parameters:** Across carrier densities $n \in [10^{17}, 4 \times 10^{20}]\ \mathrm{cm}^{-3}$, dielectric parameter sets (WBF2015 vs. Sushkov2010 vs. isotropic $\epsilon_\infty \in [10, 40]$), gap $M \in [0.10, 0.28]\ \mathrm{eV}$, velocities/anisotropy ($v_z \in [0.5, 3.8]\ \mathrm{eV}\cdot\text{\AA}$), exact sphere-averaged anisotropic dielectric screening, inclusion of Hartree–Fock/self-energy shift $\chi(p, i\omega_n)$, Hubbard local-field factor $G(q)$, a quasi-2D open-cylinder Fermi surface ($v_z = 0, c_{\mathrm{QL}} = 9.55\ \text{\AA}$), and even the extreme parabolic specific-heat mass $m^* = 2.6\,m_e$ ($r_s = 2.29$), pure plasmon pairing stays well below $\lambda = 1$ (at $m^* = 2.6\,m_e$, $\lambda(3.8\ \mathrm{K}) = 0.0843$ at `1.0 E_F` and $0.3535$ at `15.0 E_F`; even at $T = 0.1\ \mathrm{mK}$, $\lambda = 0.1426$ at `1.0 E_F` and $0.6343$ at `15.0 E_F`).

**Scope caveat:** These conclusions apply to bulk doped $\mathrm{Bi}_2\mathrm{Se}_3$ ($\mathrm{Cu}_x\mathrm{Bi}_2\mathrm{Se}_3$) within continuum 4-band massive Dirac $\mathbf{k}\cdot\mathbf{p}$ and parabolic models treated in RPA linearized Eliashberg theory (without vertex corrections, full ab initio multi-band $W(\mathbf{q}, i\nu)$, dopant disorder/inhomogeneity, or other doped topological insulators such as $\mathrm{SnTe}$ or $\mathrm{Bi}_2\mathrm{Te}_3$).

---

## 1. Material Parameters & Literature Provenance

All parameters below were taken directly from opened source preprints:

| Quantity | Value(s) used | Source (opened) |
|---|---|---|
| Observed $T_c$ ($\mathrm{Cu}_x\mathrm{Bi}_2\mathrm{Se}_3$) | $3.2\text{--}3.8\ \mathrm{K}$ ($0.10 \le x \le 0.30$) | Kriener et al., PRL 106, 127004 (2011) [arXiv:1103.4750]; Wray et al., Nat. Phys. 6, 855 (2010) [arXiv:1104.3881] |
| Carrier density $n$ | $1.0\text{--}4.0 \times 10^{20}\ \mathrm{cm}^{-3}$ (baseline $1.4 \times 10^{20}$; scan $10^{17}\text{--}4\times 10^{20}$) | Lahoud et al., PRB 88, 195107 (2013) [arXiv:1310.1001]; Kriener et al. [arXiv:1103.4750] ($k_F = 1.6\ \mathrm{nm}^{-1} \Rightarrow n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}$) |
| ARPES $E_F$, $k_F$, $v_C$, gap | $E_F \approx 0.25\ \mathrm{eV}$, $k_F \approx 0.106\text{--}0.12\ \text{\AA}^{-1}$, $v_C = 3.5\text{--}4.1\ \mathrm{eV}\cdot\text{\AA}$, $2M \approx 0.30\ \mathrm{eV}$ | Wray et al. [arXiv:1104.3881] |
| Effective mass $m^*$ | $m_{\mathrm{cb}} = 0.16\pm 0.01\,m_e$, $m_{\mathrm{SdH}} = 0.15\pm 0.01\,m_e$ (low $n$); $0.24\,m_e$ ($n \simeq 10^{20}$); $\gamma_n \to 2.6\,m_e$ | Sushkov et al. [arXiv:1006.1008]; Lahoud et al. [arXiv:1310.1001]; Kriener et al. [arXiv:1103.4750] |
| 4-band linear $\mathbf{k}\cdot\mathbf{p}$ | $M = 0.15\ \mathrm{eV}$, $v_\perp = A_0 = 3.33\ \mathrm{eV}\cdot\text{\AA}$, $v_z = B_0 = 2.26\ \mathrm{eV}\cdot\text{\AA}$ | Liu et al., PRB 82, 045122 (2010) [arXiv:1005.1682], Table I (quadratic fit valid only for $k_{x,z} < 0.04\ \text{\AA}^{-1}$; tested separately at $n \le 10^{18}\ \mathrm{cm}^{-3}$) |
| Anisotropic dielectric (WBF2015) | $\epsilon_\infty^\perp = 29.0$, $\epsilon_\infty^z = 17.4$; $E_u$: $(\omega_{\mathrm{TO}}, \omega_p) = (64, 704),\ (125, 55)\ \mathrm{cm}^{-1}$; $A_{2u}$: $(135, 283),\ (154, 156)\ \mathrm{cm}^{-1}$; $\gamma = 3.5\ \mathrm{cm}^{-1}$ ($\epsilon_0^\perp = 150.19$, $\epsilon_0^z = 22.82$) | Wu, Basov, Fogler, Phys. Rev. B (2015) [arXiv:1509.02642], Sec. II |
| In-plane dielectric (Sushkov2010) | $\epsilon_\infty^\perp = 25.6$; $\omega_1 = 67\ \mathrm{cm}^{-1}$, $S_1 = 3.94\times 10^5\ \mathrm{cm}^{-2}$; $\omega_2 = 134\ \mathrm{cm}^{-1}$, $S_2 = 7056\ \mathrm{cm}^{-2}$ ($\epsilon_0^\perp = 113.76$) | Sushkov et al. [arXiv:1006.1008], Table I fn. 1; Kogar et al. [arXiv:1505.03784] gives $\epsilon_\infty = 26 \pm 2$ |
| Specific heat Debye scale | $A_3 = 2.22\ \mathrm{mJ\,mol^{-1}\,K^{-4}}$ ($\Theta_D \approx 170\ \mathrm{K} \approx 15\ \mathrm{meV}$) | Kriener et al. [arXiv:1103.4750] |

---

## 2. Formalism

### 2.1 Four-Band Massive Dirac Model & Symmetries
In the parity eigenbasis (orbital $\tau \otimes$ spin $\sigma$, with inversion $P = \tau_z \sigma_0$ and time reversal $\Theta = i\tau_0 \sigma_y K$):
$$H_0(\mathbf{k}) = M \tau_z + v_\perp (k_x \tau_x \sigma_y - k_y \tau_x \sigma_x) + v_z k_z \tau_y \sigma_0.$$
The four Gamma matrices mutually anticommute and square to $I_4$, giving $E_{\mathbf{k}} = \sqrt{M^2 + \tilde{k}^2}$ with rescaled momentum $\tilde{\mathbf{k}} = (v_\perp k_x, v_\perp k_y, v_z k_z)$. In units $\hbar = 1$:
$$p_F = (3\pi^2 n v_\perp^2 v_z)^{1/3}, \qquad \mu = \sqrt{M^2 + p_F^2}, \qquad E_F = \mu - M, \qquad N_{\mathrm{tot}}(0) = \frac{\mu p_F}{\pi^2 v_\perp^2 v_z}, \qquad N_\sigma(0) = \frac{1}{2} N_{\mathrm{tot}}(0).$$
Here $N_{\mathrm{tot}}$ includes both Kramers pseudospins (used inside the RPA polarization bubble) while $N_\sigma = \frac{1}{2} N_{\mathrm{tot}}$ is the per-spin DOS (used in the Eliashberg $Z$, $\chi$, and pairing equations, which contain no spin trace). We construct globally smooth, manifestly covariant conduction-band pseudospinors $u_{\mathbf{k},s}$ ($s = \uparrow, \downarrow$) satisfying $P u_{\mathbf{k},s} = u_{-\mathbf{k},s}$, $\Theta u_{\mathbf{k},\uparrow} = -u_{-\mathbf{k},\downarrow}$, and $\Theta u_{\mathbf{k},\downarrow} = u_{-\mathbf{k},\uparrow}$.

### 2.2 UV-Finite Subtracted Dirac RPA Dielectric Function & Polar Phonons
The bare 4-band charge-density polarization bubble (including the pseudospin trace) splits into intraband and interband parts:
$$\Pi(\mathbf{q}, i\nu) = \sum_{\lambda,\lambda'=\pm} \int \frac{d^3 k}{(2\pi)^3} \mathcal{O}_{\lambda\lambda'}(\mathbf{k}, \mathbf{k}+\mathbf{q}) \frac{f(\lambda E_{\mathbf{k}} - \mu) - f(\lambda' E_{\mathbf{k}+\mathbf{q}} - \mu)}{i\nu + \lambda E_{\mathbf{k}} - \lambda' E_{\mathbf{k}+\mathbf{q}}},$$
with $\mathcal{O}_{\lambda\lambda'}(\mathbf{k},\mathbf{k}') = \mathrm{Tr}[P_\lambda(\mathbf{k}) P_{\lambda'}(\mathbf{k}')] = 1 + \lambda\lambda' (M^2 + \tilde{\mathbf{k}}\cdot\tilde{\mathbf{k}}')/(E_{\mathbf{k}} E_{\mathbf{k}'})$.

Because the measured $\epsilon_\infty^\alpha$ of undoped $\mathrm{Bi}_2\mathrm{Se}_3$ already contains the static long-wavelength interband screening $\Pi_{\mathrm{inter}}(0,0;\mu=0)$, double counting is avoided by writing:
$$\epsilon_{\mathrm{RPA}}(\mathbf{q}, i\nu) = \epsilon_{\mathrm{lat}}(\hat{\mathbf{q}}, i\nu) - V_0(\mathbf{q})\Big[\Pi_{\mathrm{intra}}(\tilde{q}, i\nu) + \Delta\Pi_{\mathrm{Pauli}}(\tilde{q}, i\nu) + \Delta\Pi_{\mathrm{vac}}(\tilde{q}, i\nu)\Big],$$
where $V_0(\mathbf{q}) = 4\pi e^2 / (4\pi\epsilon_0 q^2)$ ($e^2/(4\pi\epsilon_0) = 14.39965\ \mathrm{eV}\cdot\text{\AA}$), $\epsilon_{\mathrm{lat}}(\hat{\mathbf{q}}, i\nu) = \epsilon^\perp(i\nu)\sin^2\theta_q + \epsilon^z(i\nu)\cos^2\theta_q$ with $\epsilon^\alpha(i\nu) = \epsilon_\infty^\alpha + \sum_j (\omega_{p,j}^\alpha)^2/[(\omega_{to,j}^\alpha)^2 + \nu^2]$, $\Delta\Pi_{\mathrm{Pauli}} = \Pi_{\mathrm{inter}}(\tilde{q}, i\nu; \mu) - \Pi_{\mathrm{inter}}(\tilde{q}, i\nu; 0) > 0$ (UV-finite integral over $p < p_F$), and:
$$\Delta\Pi_{\mathrm{vac}}(\tilde{q}, i\nu)\, v_\perp^2 v_z = \frac{\tilde{q}^2}{2\pi^2} \int_0^1 dx\, x(1-x) \ln\!\left(1 + x(1-x)\frac{\tilde{q}^2 + \nu^2}{M^2}\right).$$

### 2.3 Exact 4-Band Spinor Pairing Form Factors
Projecting the dynamically screened density-density interaction $W(\mathbf{k}-\mathbf{k}', i\omega_n - i\omega_{n'})$ onto the conduction band with $\Delta(\mathbf{k}) = [\psi(\mathbf{k})\sigma_0 + \mathbf{d}(\mathbf{k})\cdot\boldsymbol{\sigma}](i\sigma_y)$ gives the pairing kernel $\Lambda(\mathbf{k},\mathbf{k}')[\psi' + \mathbf{d}'\cdot\boldsymbol{\sigma}]\Lambda^\dagger(\mathbf{k},\mathbf{k}')$, $\Lambda = u^\dagger(\mathbf{k}) u(\mathbf{k}')$. Writing $a = \sqrt{(1+M/E)/2}$, $b = \sqrt{(1-M/E)/2}$, and $x = \tilde{\mathbf{k}}\cdot\tilde{\mathbf{k}}'/(|\tilde{\mathbf{k}}||\tilde{\mathbf{k}}'|)$, the angularly reduced form factors (in normalized $\hat{\mathbf{d}}(\mathbf{k})$ basis) for Fu–Berg (2010) pairing matrices are:
- $A_{1g}$ ($\Delta_{1a} = \tau_0\sigma_0$, even singlet): $F_{A_{1g}}(p,p',x) = (a^2 a'^2 + b^2 b'^2) + 2 a a' b b' x$.
- $A_{1u}$ ($\Delta_2 = \tau_y\sigma_z$, odd pseudoscalar, $\hat{\mathbf{d}} = (-\tilde{k}_x,-\tilde{k}_y,\tilde{k}_z)/|\tilde{\mathbf{k}}|$): $F_{A_{1u}}(p,p',x) = 2 a a' b b' + (a^2 a'^2 + b^2 b'^2) x$.
- $A_{2u}$ ($\Delta_3 = \tau_x\sigma_0$, $\mathbf{d} \propto (-\tilde{k}_y,\tilde{k}_x,0)$) and $E_u$ ($\Delta_{4x,4y} = \tau_y\sigma_{x,y}$, $\mathbf{d} \propto (\tilde{k}_z,0,\tilde{k}_x), (0,\tilde{k}_z,\tilde{k}_y)$):
  $$F_{A_{2u}}(p,p',x) = F_{E_u}(p,p',x) = (a^2 a'^2 + b^2 b'^2) x + a a' b b' (1 + x^2).$$
All four equal $+1$ at $x = 1, p = p'$, satisfy $F_{A_{1g}} = F_{A_{1u}} = (1+x)/2$ at $M = 0$, and suppress backscattering at $x = -1$: $F_{A_{1g}}(-1) = +M^2/(EE')$, $F_{A_{1u}}(-1) = F_{A_{2u}}(-1) = F_{E_u}(-1) = -M^2/(EE')$.

### 2.4 Linearized Off-Shell Matsubara Eliashberg Equations (Per-Spin DOS)
Using the **per-spin** DOS $N_\sigma(\xi') = \frac{1}{2} N_{\mathrm{tot}}(\xi')$ (with ratio $N_\sigma(\xi')/N_\sigma(0) = E(\xi') p(\xi')/(\mu p_F)$) and dimensionless per-spin kernel $\bar{W}_c(p,p';\nu) \equiv N_\sigma(0) \int_{q_{\min}}^{q_{\max}} \frac{q\,dq}{2pp'} W(q, i\nu) F_c(p,p',x) = \frac{1}{2} N_{\mathrm{tot}}(0) \langle W F_c\rangle$:
$$Z(p, i\omega_n) = 1 + \frac{T}{\omega_n} \sum_{\omega_{n'} > 0} \int_{-E_F}^{E_{\mathrm{cut}}} d\xi'\, \frac{N_\sigma(\xi')}{N_\sigma(0)} \big[\bar{W}_0(p, p'; \omega_n+\omega_{n'}) - \bar{W}_0(p, p'; |\omega_n-\omega_{n'}|)\big] \frac{Z' \omega_{n'}}{(Z'\omega_{n'})^2 + (\xi'+\chi')^2},$$
$$\lambda(T)\,\phi(p, i\omega_n) = -T \sum_{\omega_{n'} > 0} \int_{-E_F}^{E_{\mathrm{cut}}} d\xi'\, \frac{N_\sigma(\xi')}{N_\sigma(0)} \big[\bar{W}_c(p, p'; \omega_n+\omega_{n'}) + \bar{W}_c(p, p'; |\omega_n-\omega_{n'}|)\big] \frac{\phi(p', i\omega_{n'})}{(Z'\omega_{n'})^2 + (\xi'+\chi')^2},$$
where $\phi = Z\Delta$ and $\chi(p, i\omega_n)$ (with $\chi(p_F, \omega_0) = 0$ absorbing $\delta\mu$) is included in sensitivity tests. Diagonal $p = p'$ angular averages use exact cell-average regularization $q_{\min,\mathrm{eff}} = \Delta p / (2e)$. For Matsubara sums, we combine exact discrete points ($n < M_{\mathrm{disc}}$) with composite Gauss–Legendre quadrature in $\ln \omega$. When adding a conventional $s$-wave phonon kernel $-\lambda_{\mathrm{ph}} \omega_D^2/(\omega_D^2 + \nu^2)$ (already defined per spin), it enters directly into $\bar{W}_{A_{1g}}$ and $Z$ (with full double sum over both $\omega_{n'}$ and $\xi'$).

---

## 3. Analytic & Benchmark Verification

| Test | Numerical result | Exact / benchmark | Status |
|---|---|---|---|
| Clifford algebra, $P$, $\Theta$, covariant spinors, `overlap_matrix_vec` | Max error $< 10^{-14}$ | Exact identities | PASS |
| Nonrelativistic limit of Dirac $\Pi_{\mathrm{intra}}$ ($M/p_F = 500$) | Max rel. diff $1.9\times 10^{-6}$ ($\nu>0$), $1.2\times 10^{-3}$ ($\nu=0$) | Exact 3D UEG Lindhard | PASS |
| Static DOS $-\Pi_{\mathrm{intra}}(q\to 0,0)/N_{\mathrm{tot}}(0)$ | $0.999716$ | $1.000000$ | PASS |
| Small-$q$ plasmon limit $\Pi_{\mathrm{intra}} / (-n q^2/\mu\nu^2)$ | $0.99999997$ | $1.00000000$ | PASS |
| Vacuum interband $[\Pi_{\mathrm{vac}}(q,\nu)-\Pi_{\mathrm{vac}}(q,0)]$ vs. 2D cutoff integral | ratio $0.999975$ | $1.000000$ | PASS |
| Vacuum interband $[\Pi_{\mathrm{vac}}(q,0)-\Pi_{\mathrm{vac}}(0,0)]$ vs. 2D cutoff integral | ratio $1.000002$ | $1.000000$ | PASS |
| Kramers–Kronig ($\Pi_{\mathrm{intra}}$ vs. $\mathrm{Im}\,\Pi^R$, $\eta = 2\ \mathrm{meV}$) | rel. diff $0.36\text{--}1.11\%$ | Analytic continuation | PASS |
| Strict negativity of $\Pi_{\mathrm{Lind}}(q, i\nu)$ and $\Pi_{\mathrm{intra}}(q, i\nu)$ | $\le -2.75\times 10^{-25}$ / $-1.77\times 10^{-17}$ | Exact sign | PASS |
| Al ($r_s = 2.07$) per-spin static $\mu_{\mathrm{RPA}} = N_\sigma(0)\langle W(q,0)\rangle$ | $0.24953$ | $0.2495$ | PASS |
| 3D UEG $G_0W_0$ $Z(k_F, \omega_0)$ (`cut=15 E_F`, `max_sc_iter=1`) | $r_s=1..5$: $1.1615, 1.3066, 1.4403, 1.5649, 1.6825$ | Indep. $1.1628..1.6924$ (Hedin $r_s=1$: $\sim 1.16$) | PASS |
| Pure-phonon `DiracEliashbergSolver` ($\lambda_{\mathrm{ph}}=0.5, \omega_D=15\ \mathrm{meV}, W=0$) | $Z=1.4841$, $\lambda=1.1980$ | FS: $Z=1.4991$, $\lambda=1.1925$ | PASS |
| Palle–Schmalian Table I ($\hat{m}=0.8, \hat{\eta}=0$): $A_{1g}, A_{1u}, A_{2u}$ | ratio $1/\sqrt{1+\hat{m}^2} = 0.780869$ | Exact | PASS |
| Palle–Schmalian dipole vertex ($\hat{m}=1, \hat{\eta}=0.3$, $\tau_x$ vertex) | $w_5 = +0.10607$ | $+0.3/(2\sqrt{2}) = +0.10607$ | PASS |
| Sharp BCS limit (no $Z$, $\lambda_0 = 0.25, \omega_D = 20\ \mathrm{meV}$) | $\lambda(T_c^{\mathrm{BCS}}) = 1.0109$ | $1.0000$ | PASS |
| Uniform vs. hybrid Matsubara ($\mathrm{Bi}_2\mathrm{Se}_3$, $T = 3.8\ \mathrm{K}$, `cut = 1.0 E_F`) | Uniform(167): $0.058877$; Hybrid(48): $0.058894$ | Diff $1.69\times 10^{-5}$ | PASS |

*Bugs caught and fixed during audit:* (i) IEEE-754 cancellation in `ueg_lindhard_imag` for $v_F q/\nu \ll 1$ (fixed via exact 5-term series in $w = v_F q/\nu$); (ii) missing factor of $\frac{1}{2}$ converting total DOS $N_{\mathrm{tot}}$ to per-spin DOS $N_\sigma$ in the Eliashberg $Z, \chi, M$ equations (fixed in all 3D and quasi-2D solvers without altering the RPA denominator); and (iii) missing $\xi'$ sum in the `extra_phonon_lam` contribution to $Z$ in `DiracEliashbergSolver.solve`. All tables below were regenerated with all fixes applied.

---

## 4. Results

### 4.1 Screened Plasmon Scale and Dispersion (`plasmons.json`)

For the baseline 3D massive Dirac model ($M = 0.15\ \mathrm{eV}$, $v_\perp = 3.33$, $v_z = 2.26\ \mathrm{eV}\cdot\text{\AA}$, WBF2015 polar phonons):

| $n$ ($\mathrm{cm}^{-3}$) | $E_F$ (meV) | $\epsilon_{\mathrm{eff}}^\perp(0)$ | $\hbar\omega_\infty^\perp$ (meV) | $\hbar\omega_{\mathrm{el}}^\perp$ (meV) | $\hbar\omega_{\mathrm{tot}}^\perp$ (meV) | $\omega_{\mathrm{tot}}^\perp/E_F$ | $\hbar\omega_{\mathrm{tot}}^z$ (meV) | $\omega_{\mathrm{tot}}^z/E_F$ | All $\perp$ roots (meV) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $1.0\times 10^{17}$ | 5.8 | 28.99 | 6.7 | 6.7 | 19.1 | 3.315 | 20.4 | 3.539 | 2.8, 15.4, 19.1 |
| $3.0\times 10^{17}$ | 11.8 | 28.96 | 11.3 | 11.3 | 21.0 | 1.779 | 20.8 | 1.768 | 4.3, 15.4, 21.0 |
| $1.0\times 10^{18}$ | 25.2 | 28.89 | 19.9 | 19.9 | 26.2 | 1.041 | 22.9 | 0.910 | 6.0, 15.5, 26.2 |
| $3.0\times 10^{18}$ | 48.9 | 28.76 | 32.3 | 32.4 | 36.5 | 0.747 | 30.7 | 0.628 | 7.1, 15.5, 36.5 |
| $1.0\times 10^{19}$ | 96.1 | 28.50 | 53.0 | 53.5 | 56.0 | 0.583 | 47.9 | 0.499 | 7.6, 56.0 |
| $3.0\times 10^{19}$ | 168.8 | 28.16 | 80.7 | 81.9 | 83.5 | 0.495 | 72.2 | 0.428 | 7.8, 83.5 |
| $1.0\times 10^{20}$ | 296.2 | 27.71 | 124.5 | 127.4 | 128.4 | 0.434 | 111.4 | 0.376 | 128.4 |
| **$1.4\times 10^{20}$** | **343.4** | **27.58** | **140.1** | **143.6** | **144.6** | **0.421** | **125.5** | **0.365** | **144.6** |
| $2.0\times 10^{20}$ | 400.3 | 27.43 | 158.6 | 163.0 | 163.9 | 0.409 | 142.2 | 0.355 | 163.9 |
| $4.0\times 10^{20}$ | 533.7 | 27.14 | 201.2 | 207.9 | 208.6 | 0.391 | 181.0 | 0.339 | 208.6 |

Notes:
- Polar phonon LO roots (undoped WBF2015): $\perp$: $15.40, 18.18\ \mathrm{meV}$; $z$: $18.05, 20.28\ \mathrm{meV}$. Above $n \approx 10^{18}\ \mathrm{cm}^{-3}$, the carrier plasmon overtakes the LO phonons and screens them out.
- Pauli blocking reduces $\epsilon_\infty^\perp$ by $4.9\%$ ($29.00 \to 27.58$) at $n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}$, raising $\hbar\omega_p^\perp$ from $140.1$ to $143.6\ \mathrm{meV}$ ($+2.5\%$).
- Finite-$q$ loss-function peak $-\mathrm{Im}[1/\epsilon(\mathbf{q},\omega)]$ at $n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}$ disperses from $145.2\ \mathrm{meV}$ ($q/k_F = 0.05$) to $238.7\ \mathrm{meV}$ ($q/k_F = 0.50$) along $ab$ ($126.9$ to $232.6\ \mathrm{meV}$ along $c$), entering the intraband particle-hole continuum near $q/k_F \approx 0.70$. At $q = k_F$, only the screened polar LO phonon peaks remain ($17.2\ \mathrm{meV}$ along $ab$, $19.2\ \mathrm{meV}$ along $c$).
- Smaller $\epsilon_\infty^z = 17.4$ largely compensates smaller $v_z = 2.26\ \mathrm{eV}\cdot\text{\AA}$, keeping $\omega_p^z/\omega_p^\perp \approx 0.87$.
- At low $n \le 10^{18}\ \mathrm{cm}^{-3}$ ($k_F \le 0.04\ \text{\AA}^{-1}$), Liu et al. (2010)'s full quadratic 4-band parameters give heavier band-edge masses $m_\perp = 0.668\,m_e$, $m_z = 0.476\,m_e$ ($2|M_0| = 0.560\ \mathrm{eV}$), giving $E_F = 6.11\ \mathrm{meV}$ and $\hbar\omega_\infty^\perp = 8.44\ \mathrm{meV}$ ($\omega_\infty^\perp/E_F = 1.38$) at $n = 10^{18}\ \mathrm{cm}^{-3}$.

### 4.2 Multi-Channel Linearized Eliashberg Results at $n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}, T = 3.8\ \mathrm{K}$

| Mode | Channel | $\lambda$ (`cut=1.0 E_F`) | $Z(k_F, \omega_0)$ | $\lambda$ (`cut=15.0 E_F`) | $Z(k_F, \omega_0)$ |
|---|---|---:|---:|---:|---:|
| `plasmon_only` | $A_{1g}$ | $+0.05888$ | $1.0610$ | $+0.08754$ | $1.0676$ |
| `plasmon_only` | $A_{1u}$ | $+0.05912$ | $1.0610$ | $+0.08784$ | $1.0676$ |
| `plasmon_only` | $A_{2u}, E_u$ | $+0.05959$ | $1.0610$ | $+0.08821$ | $1.0676$ |
| `phonon_only` | $A_{1g}$ | $+0.05807$ | $1.0433$ | $+0.06343$ | $1.0448$ |
| `phonon_only` | $A_{1u}$ | $+0.05251$ | $1.0433$ | $+0.05726$ | $1.0448$ |
| `phonon_only` | $A_{2u}, E_u$ | $+0.04087$ | $1.0433$ | $+0.04433$ | $1.0448$ |
| `full` | $A_{1g}$ | $+0.11475$ | $1.1031$ | $+0.14731$ | $1.1111$ |
| `full` | $A_{1u}$ | $+0.10982$ | $1.1031$ | $+0.14203$ | $1.1111$ |
| `full` | $A_{2u}, E_u$ | $+0.09932$ | $1.1031$ | $+0.13045$ | $1.1111$ |
| `static_inf` | $A_{1g}$ / $A_{1u}$ | $+0.00004$ / $+0.00004$ | $1.0000$ | $+0.00004$ / $+0.00004$ | $1.0000$ |
| `static_0` | $A_{1g}$ / $A_{1u}$ | $+0.00000$ / $+0.00000$ | $1.0000$ | $+0.00001$ / $+0.00001$ | $1.0000$ |
| `no_interband` | $A_{1g}$ / $A_{1u}$ | $+0.05678$ / $+0.05700$ | $1.0585$ | $+0.08294$ / $+0.08322$ | $1.0624$ |

Key checks at $n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}, T = 3.8\ \mathrm{K}$ (`A_{1g}`):
- Pure plasmon pairing is nearly degenerate across all four channels, with odd-parity $A_{2u}/E_u$ and $A_{1u}$ ahead of $A_{1g}$ by $\sim 1\%$ because Dirac backscattering suppresses $F_{A_{2u}, E_u} \le F_{A_{1u}} \le F_{A_{1g}}$ at $q \sim 2k_F$ while keeping $F = 1$ at $q = 0$. Polar LO phonons instead favor $A_{1g}$.
- Including the normal-state energy shift $\chi(p, i\omega_n)$ gives `plasmon_chi`: $\lambda = 0.05788$ ($Z = 1.0599$, $m^*/m = 1.0111$) at `1.0 E_F`, and $\lambda = 0.08406$ ($Z = 1.0647$, $m^*/m = 0.9480$) at `15.0 E_F`; `full_chi`: $\lambda = 0.11180$ ($m^*/m = 1.0509$) at `1.0 E_F` and $0.13877$ ($m^*/m = 0.9846$) at `15.0 E_F` — matching the weak many-body mass enhancement observed in $\mathrm{Bi}_2\mathrm{Se}_3$ (Sushkov et al. [arXiv:1006.1008]: $m_{\mathrm{cb}} = 0.16\pm 0.01\,m_e$, $m_{\mathrm{SdH}} = 0.15\pm 0.01\,m_e$).
- Hubbard local-field factor $G(q) = \frac{1}{2}q^2/(q^2 + \bar{k}_F^2)$ shifts `plasmon_only` by $-1.5\%$ (`0.05802` at `1.0 E_F`, `0.08564` at `15.0 E_F`) and `full` by $+1.4\%$ (`0.11639` at `1.0 E_F`, `0.14808` at `15.0 E_F`).
- Exact 16-angle sphere average of the anisotropic Coulomb + dielectric kernel shifts `plasmon_only` $A_{1g}$ from $0.05888$ to $0.06133$ (`1.0 E_F`, $+4.2\%$) and $0.08754$ to $0.09240$ (`15.0 E_F`, $+5.6\%$), and `full` $A_{1g}$ from $0.11475$ to $0.11573$ (`1.0 E_F`, $+0.9\%$) and $0.14731$ to $0.15066$ (`15.0 E_F`, $+2.3\%$).

### 4.3 Ultra-Low-Temperature Asymptotics (`main_scan.json`)

| $T$ (K) | `pl` $A_{1g}$ (`1.0 E_F`) | `pl` $A_{1u}$ | `pl` $E_u$ | `ph` $A_{1g}$ | `full` $A_{1g}$ | `pl` $A_{1g}$ (`15.0 E_F`) | `full` $A_{1g}$ (`15.0 E_F`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-6}$ | 0.0898 | 0.0909 | 0.0936 | 0.1283 | 0.2498 | 0.1396 | 0.3252 |
| $10^{-4}$ | 0.0881 | 0.0891 | 0.0916 | 0.1228 | 0.2385 | 0.1360 | 0.3098 |
| $10^{-2}$ | 0.0802 | 0.0810 | 0.0827 | 0.1028 | 0.1974 | 0.1224 | 0.2545 |
| $10^{-1}$ | 0.0744 | 0.0749 | 0.0762 | 0.0891 | 0.1711 | 0.1124 | 0.2196 |
| $1.0$ | 0.0658 | 0.0662 | 0.0670 | 0.0713 | 0.1382 | 0.0984 | 0.1770 |
| $3.8$ | 0.0589 | 0.0591 | 0.0596 | 0.0581 | 0.1147 | 0.0875 | 0.1472 |
| $10.0$ | 0.0524 | 0.0526 | 0.0528 | 0.0463 | 0.0949 | 0.0777 | 0.1225 |

Over 6 decades in temperature ($10^{-6}\text{--}10\ \mathrm{K}$), the increment per decade of $\ln(1/T)$ steadily shrinks (`pl_A1g` at `1.0 E_F`: $+0.0017$ from $10^{-4}$ to $10^{-6}\ \mathrm{K}$), consistent with the two-well Tolmachev criterion $\lambda_+(T\to 0) < 1$ when $\mu_\infty(\mu_\infty-\mu_0)L_1 < \mu_0$. Pure plasmon pairing never approaches $\lambda = 1$ at any accessible temperature.

### 4.4 Cutoff Dependence

At $n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}, T = 3.8\ \mathrm{K}$, `pl_A1g` saturates smoothly with cutoff $\omega_{\mathrm{cut}} = E_{\mathrm{cut}}$: $0.01180$ (`0.2 E_F`), $0.03664$ (`0.5 E_F`), $0.05889$ (`1.0 E_F`), $0.07358$ (`2.0 E_F`), $0.08316$ (`5.0 E_F`), $0.08643$ (`10.0 E_F`), $0.08755$ (`15.0 E_F`), and $0.08889$ (`30.0 E_F`).

### 4.5 Cooperative Effect Alongside a Conventional Phonon Glue ($\omega_D = 15\ \mathrm{meV}$)

Adding an $s$-wave Lorentzian phonon kernel $-\lambda_{\mathrm{ph}}\omega_D^2/(\omega_D^2+\nu^2)$ ($\omega_D = 15\ \mathrm{meV}$, defined per spin) to the off-shell 3D Dirac solver at $n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}$:

| Cutoff | Mode | $\lambda_{\mathrm{ph}}^{\mathrm{req}}$ ($T_c = 3.8\ \mathrm{K}$) | $\Delta\lambda_{\mathrm{ph}}$ vs. Dirac bare ($W=0$) | $\Delta\lambda_{\mathrm{ph}}$ vs. `static_inf` | $T_c$ at fixed $\lambda_{\mathrm{ph}}^{\mathrm{ref}}$ (K) |
|---|---|---:|---:|---:|---:|
| `1.0 E_F` | Dirac bare ($W=0$) | 0.3876 | 0.0000 | — | — |
| `1.0 E_F` | `static_0` | 0.4314 | +0.0438 | $-0.0708$ | — |
| `1.0 E_F` | `phonon_only` | 0.4578 | +0.0702 | $-0.0445$ | 4.85 |
| `1.0 E_F` | `full` | 0.4708 | +0.0832 | $-0.0315$ | 4.50 |
| `1.0 E_F` | `static_inf` ($\lambda_{\mathrm{ph}}^{\mathrm{ref}}$) | 0.5022 | +0.1146 | 0.0000 | **3.80** |
| `1.0 E_F` | `plasmon_only` | 0.5164 | +0.1288 | **+0.0141** | **3.49** |
| `15.0 E_F` | Dirac bare ($W=0$) | 0.4037 | 0.0000 | — | — |
| `15.0 E_F` | `static_0` | 0.4469 | +0.0432 | $-0.0697$ | — |
| `15.0 E_F` | `phonon_only` | 0.4736 | +0.0699 | $-0.0430$ | 4.75 |
| `15.0 E_F` | `full` | 0.4845 | +0.0808 | $-0.0321$ | 4.48 |
| `15.0 E_F` | `static_inf` ($\lambda_{\mathrm{ph}}^{\mathrm{ref}}$) | 0.5166 | +0.1129 | 0.0000 | **3.80** |
| `15.0 E_F` | `plasmon_only` | 0.5286 | +0.1249 | **+0.0120** | **3.55** |

(For comparison, the flat-DOS FS-restricted baseline without Coulomb gives $\lambda_{\mathrm{ph}}^{\mathrm{req}} = 0.3892$, matching `bare_dirac_offshell` $= 0.3876$ at `1.0 E_F` to $0.4\%$.) Crucially, under **both** cutoffs (`1.0 E_F` and `15.0 E_F`), turning on dynamical plasmon screening **slightly suppresses** $T_c$ (by $-6.5\%$ to $-8.0\%$ relative to `static_inf`, and $-5.8\%$ to $-7.1\%$ relative to `phonon_only`), because the added mass renormalization $Z_{\mathrm{pl}}$ and intermediate-frequency repulsion outweigh the high-frequency Tolmachev reduction.

### 4.6 Density Scan, Sensitivity, Anisotropy Brackets, UEG Benchmark, and Quasi-2D Cylinder

**Density scan ($T = 3.8\ \mathrm{K}$, baseline WBF2015):** Across $n \in [10^{17}, 4\times 10^{20}]\ \mathrm{cm}^{-3}$, `pl_A1g` (`1.0 E_F`) varies smoothly from $0.0429$ to $0.0625$ (`15.0 E_F`: $0.0861\text{--}0.1394$), and `full_A1g` (`1.0 E_F`) from $0.0181$ ($10^{17}$) to $0.1191$ ($4\times 10^{20}$) (`15.0 E_F`: $0.1441\text{--}0.1656$).

**Parameter sensitivity & anisotropy brackets ($n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}, T = 3.8\ \mathrm{K}$, $A_{1g}$):**
- Dielectric set: Sushkov2010 ($\epsilon_\infty^\perp = 25.6$) gives `pl1 = 0.0636, pl15 = 0.0968, fl1 = 0.1172, fl15 = 0.1541`. Constant $\epsilon_\infty = 15$ gives `pl1 = 0.0880, pl15 = 0.1518`; $\epsilon_\infty = 10$ gives `pl1 = 0.1165, pl15 = 0.2349`; $\epsilon_\infty = 40$ gives `pl1 = 0.0396, pl15 = 0.0535`.
- Velocities & gap: Wray isotropic ($v = 3.80$) gives `pl1 = 0.0492, pl15 = 0.0677`; Liu isotropic ($v = 3.33$) gives `pl1 = 0.0540, pl15 = 0.0770`; strongly anisotropic $v_z = 1.00$ gives `pl1 = 0.0693, pl15 = 0.1147`; $v_z = 0.50$ gives `pl1 = 0.0778, pl15 = 0.1449`; $M = 0.10\text{--}0.28\ \mathrm{eV}$ gives `pl1 = 0.0572--0.0607, pl15 = 0.0873--0.0930`.
- Anisotropy bounds: purely in-plane (`v=3.33, eps_p`) gives `pl1 = 0.0478, fl1 = 0.1011, pl15 = 0.0662, fl15 = 0.1229`; purely $c$-axis (`v=2.26, eps_z`) gives `pl1 = 0.0895, fl1 = 0.1058, pl15 = 0.1666, fl15 = 0.1854`.

**3D UEG benchmark ($\epsilon_\infty = 1, T = 10^{-3}\,E_F$, `cut = 15.0 E_F`):**
$\lambda = 0.0321$ ($r_s = 0.15$), $0.0652$ ($0.30$), $0.1088$ ($0.50$), $0.2127$ ($1.0$), $0.3997$ ($2.0$), $0.5638$ ($3.0$), $0.7095$ ($4.0$), $0.8402$ ($5.0$, $T_c/E_F = 7.23\times 10^{-5}$), $0.9561$ ($6.0$, crossing $\lambda = 1$ between $T/E_F = 10^{-3}$ and $10^{-4}$). With `cut = 1.0 E_F`, even $r_s = 5.0$ gives only $\lambda = 0.1312$. This matches the qualitative behavior discussed in Rietschel & Sham (PRB 28, 5100, 1983), Ruhman & Lee (2016), and Das Sarma et al. (2025/2026, arXiv:2511.00625).

**Parabolic $\mathrm{Bi}_2\mathrm{Se}_3$ effective-mass scan ($n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}, \epsilon_\infty = 25.6, T = 3.8\ \mathrm{K}$):**
$m^* = 0.155\,m_e$ ($r_s = 0.137$): `l1 = 0.0221, l15 = 0.0310`; $0.24\,m_e$ ($0.212$): `0.0303, 0.0467`; $0.50\,m_e$ ($0.441$): `0.0478, 0.0914`; $1.00\,m_e$ ($0.882$): `0.0658, 0.1670`; $1.80\,m_e$ ($1.587$): `0.0787, 0.2688`; $2.60\,m_e$ ($2.293$, Kriener $\gamma_n$ extreme): `0.0843, 0.3533` (`0.3271` with $\chi$). Even at $T = 0.1\ \mathrm{mK}$ for $m^* = 2.60\,m_e$, $\lambda = 0.1426$ (`1.0 E_F`) and $0.6343$ (`15.0 E_F`), still far below $1$.

**Quasi-2D open-cylinder check (Lahoud 2013 geometry, $v_z = 0, c_{\mathrm{QL}} = 9.55\ \text{\AA}, T = 3.8\ \mathrm{K}$, `cut = 1.0 E_F`):**
Using exact 2D massive Dirac intraband polarizability and periodic $q_z \in [0, \pi/c_{\mathrm{QL}}]$ Coulomb kernel (converged in $\delta\theta_{\mathrm{IR}} = 10^{-3} \to 10^{-4}$ to $0.4\text{--}0.5\%$): at $n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}$, `pl_A1g = 0.1743`; at $n = 2.0\times 10^{20}\ \mathrm{cm}^{-3}$ ($k_F = 0.110\ \text{\AA}^{-1}$), `pl_A1g = 0.1956`. Adding Palle & Schmalian (2024)'s $z$-axis dipole coupling $\hat{\eta}_z = 0.3, 0.5$ via the verified 4-band $\tau_x$ vertex yields $\bar{\mu}_c(0) = -0.0076$ ($\lambda_{\mathrm{static}} = 0.0496$) at $\hat{\eta}_z = 0.5$ and $\lambda_{\mathrm{pl}} = 0.1780$ (`full = 0.1698`) at $T = 3.8\ \mathrm{K}$.

---

## 5. Convergence Tables (`extras.json`, `checks_final.json`)

Parameters varied jointly: $(n_{k,\mathrm{pol}}, n_{x,\mathrm{pol}}, M_{\mathrm{disc}}, n_{\mathrm{log}}, n_\xi, n_{\mathrm{ang}})$ at $n = 1.4\times 10^{20}\ \mathrm{cm}^{-3}, T = 3.8\ \mathrm{K}$:

**Table A: `cut = 1.0 E_F`**

| Level | Grid $(n_{k,\mathrm{pol}}, n_{x,\mathrm{pol}}, M_d, n_{\mathrm{log}}, n_\xi, n_{\mathrm{ang}})$ | $N_{\mathrm{tot}}$ | `pl_A1g` | `pl_A1u` | `full_A1g` | $Z_{\mathrm{pl}}$ | $Z_{\mathrm{full}}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| coarse | (24, 16, 8, 24, 8, 12) | 768 | 0.058908 | 0.059138 | 0.114851 | 1.06123 | 1.10324 |
| medium | (36, 24, 12, 28, 12, 18) | 1248 | 0.058883 | 0.059115 | 0.114748 | 1.06152 | 1.10354 |
| **relied_on** | (48, 32, 16, 32, 16, 24) | 1920 | **0.058879** | **0.059114** | **0.114745** | **1.06100** | **1.10312** |
| fine | (64, 48, 24, 48, 22, 36) | 3960 | 0.058860 | 0.059097 | 0.114717 | 1.06121 | 1.10327 |
| **finer_beyond** | (80, 64, 32, 64, 28, 48) | 6720 | **0.058855** | **0.059092** | **0.114715** | **1.06110** | **1.10314** |

Max relative change `relied_on` $\to$ `finer_beyond`: $0.041\%$ (`pl_A1g`), $0.037\%$ (`pl_A1u`), $0.026\%$ (`full_A1g`), $0.009\%$ ($Z_{\mathrm{pl}}$).

**Table B: `cut = 15.0 E_F`**

| Level | $N_{\mathrm{tot}}$ | `pl_A1g` | `full_A1g` | $Z_{\mathrm{pl}}$ | $Z_{\mathrm{full}}$ |
|---|---:|---:|---:|---:|---:|
| medium | 1248 | 0.087559 | 0.147361 | 1.06774 | 1.11111 |
| **relied_on** | 1920 | **0.087537** | **0.147309** | **1.06764** | **1.11116** |
| fine | 3960 | 0.087501 | 0.147254 | 1.06732 | 1.11091 |
| **finer_beyond** | 6720 | **0.087479** | **0.147219** | **1.06783** | **1.11135** |

Max relative change `relied_on` $\to$ `finer_beyond`: $0.066\%$ (`pl_A1g`), $0.061\%$ (`full_A1g`), $0.018\%$ ($Z_{\mathrm{pl}}$).

*Polarizability interpolation-table residual:* Refining the fixed `72x48` polarizability interpolation table (not varied in Tables A–B) to `120x96` shifts `pl_A1g` (`cut = 1.0 E_F`) from `0.058879` to `0.059693` (`+0.00081`, `+1.38%`), accounting for the `~0.0007` offset vs `@verifier-sc`'s independent check (`0.05960`) without affecting any conclusion.

---

## 6. Limitations & Reproducibility

**Weakest step:** The RPA linearized Eliashberg approximation omits vertex corrections even though $\hbar\omega_p / E_F \approx 0.37\text{--}0.42$ (Migdal's ratio is not small), and the continuum 4-band linear massive Dirac model omits higher-band warping, valence-band asymmetry, conduction-band flattening near $Z$ (which increases specific-heat $\gamma_n$ in Kriener et al. 2011), and Cu-intercalant disorder/inhomogeneity.

**Reproducibility (1 CPU core, ~15 min total for all scans):**
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd submission/PC-002216
python3 dirac_rpa.py
python3 eliashberg.py
python3 run_plasmons.py
python3 run_main_scan.py
python3 run_extras.py
python3 run_aniso_and_q2d_check.py
python3 diag_bi2se3.py
```
Pre-computed outputs are saved in `plasmons.json`, `main_scan.json`, `extras.json`, and `checks_final.json`.
