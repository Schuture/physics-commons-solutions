# Threshold Scaling, Radiative Shift, and Non-Uniformity of the $\alpha$-Expansion for Supercritical Spontaneous Pair Creation

## Summary of Main Results

We consider external-field QED in the static, spherically symmetric potential of a finite nucleus with a Gaussian charge density of RMS charge radius $R_{\rm rms}$ (units $\hbar = c = m_e = 1$, $\alpha = 1/137.035999084$, $\lambdabar_C = 386.15926796\text{ fm}$, $m_e c^2 = 510.99895\text{ keV}$):
$$V_{\rm nuc}(r) = -\frac{Z\alpha}{r}\,\mathrm{erf}\!\left(\sqrt{\frac{3}{2}}\frac{r}{R_{\rm rms}}\right), \qquad \rho_{\rm nuc}(r) = \left(\frac{3}{2\pi R_{\rm rms}^2}\right)^{3/2}\exp\!\left(-\frac{3 r^2}{2 R_{\rm rms}^2}\right).$$
Let $E_{\rm res} = -1 - \Delta + i\Gamma/2$ ($\Delta > 0$) be the complex pole of the vacant $1s_{1/2}$ ($\kappa = -1$) Gamow resonance submerged in the lower Dirac continuum. We establish four definite results:

1. **Leading Dirac threshold width and exact WKB/Popov prefactor.** For any finite $R_{\rm rms}$, as $\Delta \to 0^+$,
   $$\Gamma_D(\Delta) = \Gamma_0\,e^{-2\pi\eta(\Delta)}\bigl[1 + O(\Delta)\bigr], \qquad \eta(\Delta) = \frac{Z\alpha(1+\Delta)}{\sqrt{2\Delta+\Delta^2}}, \qquad \Gamma_0 = \frac{\pi}{2 Z_{\rm cr}\alpha}\,C_0^2,$$
   where $C_0$ is the asymptotic coefficient of $K_{2i\nu_0}(\sqrt{8 Z_{\rm cr}\alpha r})$ ($\nu_0 = \sqrt{(Z_{\rm cr}\alpha)^2 - 1}$) in the normalized critical $1s_{1/2}$ wave function at $Z = Z_{\rm cr}$, $E = -1$. Consequently $\frac{d\ln\Gamma_D}{d\Delta} = \frac{\pi Z_{\rm cr}\alpha}{\sqrt{2}\,\Delta^{3/2}}[1 + O(\Delta)]$. For Model A ($R_{\rm rms} = \sqrt{3/5}\,1.2\,(2.5Z)^{1/3}\text{ fm}$, matching arXiv:2409.08121v2), $Z_{\rm cr}(1s_{1/2}) = 169.398154$, $Z_{\rm cr}(2p_{1/2}) = 182.107286$, $\beta_1 = -dE_R/dZ|_{Z_{\rm cr}} = 0.062023$, $C_0 = 6.30641$, and $\Gamma_0 = 50.5371$ (extrapolated $50.4244$, ratio $1.00223$; verified within $0.22\%$–$0.32\%$ across five radii $R_{\rm rms} \in [1.5, 7.0]\text{ fm}$).

2. **Leading threshold one-photon emission (RSPC) spectrum and inclusive photon sum.** Energy conservation restricts emitted real photons to $0 < \omega < \Delta$. Short-distance nuclear/Compton-core ($r \le r_{\rm cut} \sim 1$) E1 transitions are suppressed as $\Gamma_{1\gamma}^{\rm (core)}/\Gamma_D = O(\alpha \Delta^6)$ (for $r_{\rm cut}=1.0$, $\simeq 0.001337\,\alpha\Delta^6$). The dominant real-photon emission occurs in the barrier-exit / escaping-positron region ($r \gtrsim r_{\rm turn} = Z\alpha/(2\Delta)$), where at fixed $u = \omega \tau_c = \frac{Z\alpha\omega}{(2\Delta)^{3/2}}$ as $\Delta \to 0^+$ ($\eta \to \infty$),
   $$\frac{d\Gamma_{1\gamma}}{d\omega} = \Gamma_D(\Delta)\,\frac{\alpha}{\pi\omega}\left[\frac{1}{v}\ln\!\left(\frac{1+v}{1-v}\right) - 2\right]\,F_C(\eta, u)\bigl[1 + O(\Delta)\bigr], \qquad F_C(\eta, u) = F_{C,\mathrm{scat}}(\eta, u) + F_{C,\mathrm{tun}}(\eta, u),$$
   with $v = \sqrt{2\Delta+\Delta^2}/(1+\Delta)$. Decomposing the outgoing Gamow wave $H_0^+ = G_0 + i F_0$ separates the matrix element into the standing-wave scattering part $F_{C,\mathrm{scat}}(\eta, u) \propto |\langle F_1|\rho|F_0\rangle|^2$, whose exact $\eta \to \infty$ limit is the closed-form Sommerfeld / Landau–Lifshitz dipole factor $F_{C,\mathrm{scat}}^{\infty}(u) = e^{-\pi u}\,|u\,K'_{iu}(u)|^2$ ($K'_{iu}(u) \equiv \partial_u K_{iu}(u)$; contour identity verified to $\le 4.3\times 10^{-16}$; $F_{C,\mathrm{scat}}^{\infty}(0) = 1$; Airy tail $\pi^2 2^{4/3}[\mathrm{Ai}'(0)]^2 u^{2/3} e^{-2\pi u} \approx 1.665968\,u^{2/3} e^{-2\pi u}$; Richardson $\to\infty$ ratios $1.0005, 1.0000, 0.9995, 0.9943, 0.9750$ for $u=0.05,0.25,0.50,1.00,1.50$), plus a genuine $R_{\rm rms}$-independent Gamow tunneling/out-of-phase part $F_{C,\mathrm{tun}}(\eta, u) \propto |\langle F_1|\rho|G_0\rangle|^2$ that stays modest ($\simeq 1.2\%, 6.5\%, 10.7\%, 15.5\%, 18.1\%$ of $F_{C,\mathrm{scat}}^{\infty}$ at $u = 0.05, 0.25, 0.50, 1.00, 1.50$, extrapolated from $\eta=32,64$ or $64,128$) and vanishes linearly as $u \to 0^+$ ($0.47\%, 0.86\%$ at $u=0.01, 0.02, \eta=32$). Thus $F_C^{\infty}(0) = 1$ and:
   - Above any cutoff $\omega_{\rm min} \ll \tau_c^{-1}$: $\Gamma_{1\gamma}(\Delta; \omega > \omega_{\rm min})/\Gamma_D(\Delta) \simeq \frac{4\alpha}{3\pi}\Delta\bigl[\ln\frac{1}{\omega_{\rm min}\tau_c} + c_{\rm brem}\bigr]$, with $c_{\rm brem}^{\rm (scat)} = -2.048690$ (shifted by $\Delta c_{\rm brem} \approx +0.0605$ over $u\in[0,1.5]$ with small-$u$ anchors, or $+0.0499$ Richardson-only, from $F_{C,\mathrm{tun}}$).
   - Even down to $\omega_{\rm min} = \Gamma_D(\Delta)/2 \propto e^{-2\pi\eta(\Delta)}$: $\Gamma_{1\gamma}(\Delta; \omega > \Gamma_D/2)/\Gamma_D(\Delta) = \frac{4\sqrt{2}}{3}\alpha(Z_{\rm cr}\alpha)\sqrt{\Delta}[1 + O(\sqrt{\Delta}\ln\Delta)] \to 0$.
   - Under Bloch–Nordsieck / YFS soft-photon resummation over all unobserved photons $0 \le \omega \le \Delta$, the IR radiator $B(\Delta) = \frac{\alpha}{\pi}[\frac{1}{v}\ln\frac{1+v}{1-v}-2] = \frac{4\alpha}{3\pi}\Delta - \frac{2\alpha}{5\pi}\Delta^2 + O(\Delta^3) \to 0$ cancels identically against virtual soft photons, giving $\Gamma_{\rm incl}^{\rm (phot)}(\Delta)/\Gamma_{0\gamma}^{\rm (hard)}(\Delta) = 1 + O(\alpha\Delta) \to 1$.

3. **Resolution of the threshold growth of ${\cal R}_{1s}$ in arXiv:2409.08121v2 (PRD 114, 056006, 2026).** On a complex-scaled Gamow state normalized by the $c$-product $\langle \psi_a^c | \psi_a \rangle = 1$, *any* short-range Hermitian perturbation $\delta V$ (even Uehling vacuum polarization $V_{\rm Ue}$, which emits no real photon) acquires an imaginary energy shift obeying the exact Hellmann–Feynman identity
   $$\mathrm{Im}\langle \psi_a^c | \delta V | \psi_a \rangle = \frac{1}{2}\frac{d\Gamma_D}{dE}\,\mathrm{Re}\,\Delta E + O(\alpha\Gamma_D) = -\frac{\pi Z\alpha}{\sqrt{2}\,\Delta^{3/2}}\,\mathrm{Re}\,\Delta E \cdot \mathrm{Im}\,E_D\bigl[1 + O(\Delta)\bigr].$$
   Hence $\mathrm{Im}\,\Delta E_{\rm SE}$ mixes the true radiative width change with the derivative $-\frac{1}{2}\Gamma_D'(\Delta_D)\,\mathrm{Re}\,\Delta E_{\rm SE} \propto \alpha\Delta_D^{-3/2}\Gamma_D(\Delta_D)$, which exceeds the true real-photon RSPC rate by two to four orders of magnitude near threshold ($92\times$ at $Z=175$, $351\times$ at $Z=172$). Quantitatively, the digitized $|\mathrm{Im}(\mathrm{SE})|$ curve of arXiv:2409.08121v2 Fig. 2 tracks $\frac{\mathrm{Im}(dE)}{\mathrm{Re}(dE)}\,\mathrm{Re}(\mathrm{SE}+\mathrm{WK})$ across $1360\times$ variation in $\mathrm{Im}\,E_D$ for $1s_{1/2}$ ($Z=172\text{–}185$, ratio $1.42\text{–}1.68$) and $362\times$ for $2p_{1/2}$ ($Z=185\text{–}200$, ratio $2.27\text{–}2.36$), reproducing even the rollover near $E_R \approx -2.2$. Note that this observed excess factor above $1.00$ is numerically close to the $Z=170$ potential-expansion ratios $\mathrm{Re}(\mathrm{SE}^{(1)}+\mathrm{SE}^{(2+)})/\mathrm{Re}(\mathrm{SE}+\mathrm{WK})$ ($1.90$ for $1s_{1/2}$, $2.43$ for $2p_{1/2}$) and $\mathrm{Re}(\mathrm{SE}^{(1)})/\mathrm{Re}(\mathrm{SE})$ ($1.63$ for $1s_{1/2}$, $2.24$ for $2p_{1/2}$) in arXiv:2209.00463; we report this strictly as a diagnostic observation because we did not compute the full complex-scaled $\Delta E^{(1)}+\Delta E^{(2+)}$ diagrams.

4. **Radiative threshold shift and non-uniformity of the $\alpha$-expansion as $\Delta \to 0^+$.** For Model A at $Z_{\rm cr} = 169.398$, $\delta E_{\rm rad} = \mathrm{Re}(\Delta E_{\rm SE}+\Delta E_{\rm VP}) \approx -0.001935\,m_e c^2$ ($-0.989\text{ keV}$), giving $\delta Z_{\rm cr} = \delta E_{\rm rad}/\beta_1 \approx -0.03120$ (lowering the diving charge; cross-checked against arXiv:2209.00463 + our exact Gaussian Uehling shift $\Delta E_{\rm Ue} = -0.02584$ at $Z=170$). The fixed-order expansion in $\alpha$ is **not uniform** as $\Delta \to 0^+$:
   - **At fixed $Z$** (bare detuning $\Delta_D = -1 - E_D(Z)$): $\Gamma_{\rm incl}(Z)/\Gamma_D(Z) \sim \exp\!\bigl[\frac{\pi Z_{\rm cr}\alpha}{\sqrt{2}\Delta_D^{3/2}}(-\delta E_{\rm rad}) + \frac{\pi\sqrt{2}\alpha}{\sqrt{\Delta_D}}\bigr]$, breaking down at $\Delta_D^* = \bigl(\frac{\pi Z_{\rm cr}\alpha|\delta E_{\rm rad}|}{\sqrt{2}}\bigr)^{2/3} \approx 0.03045$ ($15.56\text{ keV}$), and diverging to $+\infty$ for $Z_{\rm cr}^{\rm (full)} < Z < Z_{\rm cr}$.
   - **At matched physical detuning $\Delta = -1 - E_{\rm res}^{\rm (full)}$ in full external-field QED** (including the $O(\alpha)$ one-photon-exchange final-state Coulomb attraction $-\alpha/|\mathbf{r}_1-\mathbf{r}_2|$ between the created bound $1s_{1/2}$ electron and the escaping positron, which screens the barrier charge from $Z$ to $Z-1$ for $r \gg 1$):
     $$\frac{\Gamma_{\rm incl}(\Delta)}{\Gamma_D(Z, \Delta)} = \exp\!\left(+\frac{2\pi\alpha(1+\Delta)}{\sqrt{2\Delta+\Delta^2}}\right)\bigl[1 + O(\alpha)\bigr] = \exp\!\left(+\frac{\pi\sqrt{2}\,\alpha}{\sqrt{\Delta}}\right)\bigl[1 + O(\alpha, \alpha\sqrt{\Delta})\bigr],$$
     which **enhances** the rate and breaks fixed-order $\alpha$-perturbation theory at $\Delta_{\rm scr}^* = 2\pi^2\alpha^2 \approx 1.051\times 10^{-3}$ ($0.537\text{ keV}$).
   - **In the restricted one-particle problem** (omitting $e^-(1s)$–$e^+(E_+)$ final-state screening): matching $\Delta$ completely removes the $\alpha/\Delta_D^{3/2}$ singularity; Uehling ($e^{-2r}$), Wichmann–Kroll ($r^{-5}$), anomalous magnetic moment ($r^{-2}$), and Lamb-form-factor ($r^{-3}$) tails all have convergent WKB barrier integrals and yield only a uniform $O(\alpha)$ shift of $\Gamma_0$, while soft+virtual photon emission gives $1 + O(\alpha\Delta)$. Comparing across shifted $Z = Z_{\rm cr}^{\rm (full)} + \Delta/\beta_1$ vs $Z_D = Z_{\rm cr} + \Delta/\beta_1$ leaves a residual $\exp(-\frac{\pi\sqrt{2}\alpha\,\delta Z_{\rm cr}}{\sqrt{\Delta}}) = 1 + O(\alpha^2/\sqrt{\Delta})$ non-uniformity, which becomes $O(1)$ only at $\Delta_{\rm res}^* = 2\pi^2(\alpha\,\delta Z_{\rm cr})^2 \approx 1.023\times 10^{-6}$ ($0.523\text{ eV}$).

---

## 1. Dirac Resonance Threshold Law and Exact Popov Prefactor

In the convention of arXiv:2409.08121v2 (Appendix B), the radial Dirac equation is
$$\begin{pmatrix} \frac{d}{dr} + \frac{\kappa}{r} & -(1 + E - V_{\rm nuc}(r)) \\ -(1 - E + V_{\rm nuc}(r)) & \frac{d}{dr} - \frac{\kappa}{r} \end{pmatrix}\begin{pmatrix} G \\ F \end{pmatrix} = 0.$$
For a submerged resonance ($\mathrm{Re}\,E_D < -1$), the outgoing-positron solution corresponds to $E_D = -1 - \Delta_D + i\Gamma_D/2$ ($\Delta_D, \Gamma_D > 0$; positron energy $E_+ = -E_D = 1 + \Delta_D - i\Gamma_D/2$ decays as $e^{-\Gamma_D t/2}$). Setting $k = \sqrt{E_D^2 - 1}$ ($\mathrm{Re}\,k > 0, \mathrm{Im}\,k < 0$), $p = -ik$ (the analytic continuation from $p = \sqrt{e^{2i\theta}(1 - E_D^2)}$, $\mathrm{Re}\,p > 0$ at $\theta > \arctan(|\mathrm{Im}\,k|/\mathrm{Re}\,k)$), $\nu = Z\alpha E_D/p$, and $\gamma = \sqrt{\kappa^2 - (Z\alpha)^2}$, the exact Coulomb-region ($r \gg R_{\rm rms}$) outgoing solution is
$$\begin{pmatrix} G_{\rm out} \\ F_{\rm out} \end{pmatrix} = \frac{1}{\sqrt{2pr}}\begin{pmatrix} (\kappa + \nu/E_D)W_{\nu-1/2,\gamma}(2pr) + W_{\nu+1/2,\gamma}(2pr) \\ \frac{p}{1+E_D}\bigl[(\kappa + \nu/E_D)W_{\nu-1/2,\gamma}(2pr) - W_{\nu+1/2,\gamma}(2pr)\bigr] \end{pmatrix}.$$

**Derivation of $\Gamma_0$.** At $Z = Z_{\rm cr}$, $E = -1$, $\kappa = -1$, the pure-Coulomb equation reduces to $F = +\frac{1}{Z_{\rm cr}\alpha}(rG' - G)$ and $r^2 G'' + r G' + (\nu_0^2 - 2 Z_{\rm cr}\alpha r)G = 0$, where $\nu_0 = \sqrt{(Z_{\rm cr}\alpha)^2 - 1}$. The normalized critical $1s_{1/2}$ state ($\int_0^\infty (G_{\rm crit}^2 + F_{\rm crit}^2)\,dr = 1$) satisfies, for $r \gg R_{\rm rms}$,
$$G_{\rm crit}(r) = C_0\,K_{2i\nu_0}(z), \qquad F_{\rm crit}(r) = \frac{C_0}{Z_{\rm cr}\alpha}\left[-K_{2i\nu_0}(z) + \frac{z}{2}K'_{2i\nu_0}(z)\right], \qquad z = \sqrt{8 Z_{\rm cr}\alpha r}.$$
For $1 \ll r \ll r_{\rm turn} = \frac{2 Z\alpha(1+\Delta)}{k^2}$, $K_{2i\nu_0}(z) \simeq \sqrt{\frac{\pi}{2z}}e^{-z}$ and $K'_{2i\nu_0}(z) \simeq -\sqrt{\frac{\pi}{2z}}e^{-z}$, so
$$|F_{\rm crit}(r)| \simeq C_0\sqrt{\frac{\pi}{2 Z_{\rm cr}\alpha}}\,|p(r)|^{-1/2}\,e^{-\sqrt{8 Z_{\rm cr}\alpha r}}, \qquad |p(r)| = \sqrt{\frac{2 Z_{\rm cr}\alpha}{r}}.$$
For small $\Delta > 0$, propagating $F$ via WKB across the barrier $[r, r_{\rm turn}]$ where $|p(r)| = \sqrt{\frac{2 Z\alpha(1+\Delta)}{r} - k^2}$ (and $\int_r^{r_{\rm turn}} |p(r')|\,dr' = \pi\eta(\Delta) - \sqrt{8 Z\alpha r} + O(kr^{3/2})$ with $\eta(\Delta) = \frac{Z\alpha(1+\Delta)}{k}$, $k = \sqrt{2\Delta+\Delta^2}$) yields the asymptotic outgoing amplitude $|F_{\rm Gamow}(\infty)| \simeq C_0\sqrt{\frac{\pi}{2 Z_{\rm cr}\alpha}}\,k^{-1/2}\,e^{-\pi\eta(\Delta)}$. Since $G = \frac{1}{1-E+V}(F' + F/r) \simeq -\frac{ik}{2+\Delta}F$ as $r \to \infty$, the outgoing probability flux gives
$$\Gamma_D(\Delta) = 2\,\mathrm{Im}(F^* G) = \frac{2k}{2+\Delta}|F_{\rm Gamow}(\infty)|^2 = \frac{\pi}{2 Z_{\rm cr}\alpha}\,C_0^2\,e^{-2\pi\eta(\Delta)}\bigl[1 + O(\Delta)\bigr].$$
Note the relativistic expansion of the Gamow exponent:
$$2\pi\eta(\Delta) = \frac{\pi\sqrt{2}\,Z\alpha}{\sqrt{\Delta}} + \frac{3\pi Z\alpha}{2\sqrt{2}}\sqrt{\Delta} + O(\Delta^{3/2}), \qquad \frac{d\ln\Gamma_D}{d\Delta} = \frac{2\pi Z\alpha}{(2\Delta+\Delta^2)^{3/2}} + O(1) = \frac{\pi Z_{\rm cr}\alpha}{\sqrt{2}\,\Delta^{3/2}}\bigl[1 + O(\Delta)\bigr].$$

### Table 1. Gaussian-nucleus critical charges and threshold parameters

We solve the radial Dirac equation using `DOP853` outward to $r_{\rm match}$ and match to 45-digit `mpmath.whitw` (or `besselk` at $E=-1$) across three nuclear-radius models:
- **Model A** (matches arXiv:2409.08121v2 Fig. 1 & Table I): $R_{\rm rms} = \sqrt{3/5}\,1.2\,(2.5 Z)^{1/3}\text{ fm}$.
- **Model B** (Angeli-type): $R_{\rm rms} = \bigl[0.836\,(2.5 Z)^{1/3} + 0.570\bigr]\text{ fm}$.
- **Model C** (fixed radius): $R_{\rm rms} = 7.0\text{ fm}$.

| Model | $R_{\rm rms}(Z_{\rm cr})$ [fm] | $Z_{\rm cr}(1s_{1/2})$ | $Z_{\rm cr}(2p_{1/2})$ | $\beta_1$ [$m_e c^2$] | $C_0$ ($r_{\rm end}=6$) | $\Gamma_0^{\rm Popov}$ | $\Gamma_0^{\rm fit}$ | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 6.9803 | 169.398154 | 182.107286 | 0.062023 | 6.30641 | 50.5371 | 50.4244 | 1.00223 |
| B | 6.8451 | 169.165760 | 181.723254 | 0.062695 | 6.25303 | 49.7534 | 49.6419 | 1.00225 |
| C | 7.0000 | 169.431874 | 181.731464 | 0.063436 | 6.31418 | 50.6517 | 50.5194 | 1.00262 |
| Extra ($R=1.5\text{ fm}$) | 1.5000 | 156.4213 | — | — | 3.83120 | 20.1989 | 20.1342 | 1.00321 |
| Extra ($R=3.0\text{ fm}$) | 3.0000 | 161.1494 | — | — | 4.62263 | 28.5433 | 28.4623 | 1.00284 |

For Model C (fixed $R_{\rm rms}$), Hellmann–Feynman gives $-\langle V_{\rm nuc}/Z\rangle_{\rm crit} = 0.063342$, matching $\beta_1 = 0.063436$ to $0.15\%$. (Models A and B include the small $dR_{\rm rms}/dZ$ term.) Note that arXiv:2409.08121v2 quotes the nominal textbook diving charges $Z_{\rm cr}(1s_{1/2}) \approx 173$ and $Z_{\rm cr}(2p_{1/2}) \approx 184$ in prose without stating its explicit $R_{\rm rms}(Z)$ parameterization, whereas its plotted curves (`graph_energies_re_2.pdf`, `qed_re_im.pdf`) already show diving at $Z = 172$ ($1s_{1/2}$) and $Z = 185$ ($2p_{1/2}$) and match Model A ($R_{\rm rms}(Z_{\rm cr}) = 6.9803\text{ fm}$, $Z_{\rm cr}(1s_{1/2}) = 169.40$, $Z_{\rm cr}(2p_{1/2}) = 182.11$): our $1s_{1/2}$ energies match Fig. 1 (`graph_energies_re_2.pdf`) to $\le 0.002$, and at $Z = 160$ our direct 3D relativistic $2p_{1/2}\to 1s_{1/2}$ decay half-width gives $\Gamma_{2p\to 1s}/2 = 7.08355\times 10^{-5}\,m_e c^2$, matching arXiv:2409.08121v2 Fig. 2 (`-7.12e-5`) to $0.5\%$. Our analytic threshold formulas hold for any finite Gaussian $R_{\rm rms}$.

**Convergence table (Model A).** At $Z = 172$:
| $r_{\rm match}$ | $r_0 / R_{\rm rms}$ | `rtol` | $\mathrm{Re}\,E_D$ | $\mathrm{Im}\,E_D$ |
|---:|---:|---:|---:|---:|
| 0.15 | $10^{-5}$ | $10^{-11}$ | $-1.1672167833$ | $7.9669854329\times 10^{-6}$ |
| 0.20 | $10^{-6}$ | $10^{-13}$ | $-1.1672167833$ | $7.9669854333\times 10^{-6}$ |
| 0.35 | $10^{-6}$ | $10^{-13}$ | $-1.1672167833$ | $7.9669854334\times 10^{-6}$ |
| 0.50 | $10^{-7}$ | $5\times 10^{-14}$ | $-1.1672167833$ | $7.9669854336\times 10^{-6}$ |

Critical normalization $C_0$ (Model A, $Z = Z_{\rm cr}$):
| $r_{\rm end}$ | $N_{\rm pts}$ | $C_0$ | $\Gamma_0^{\rm Popov}$ | $|G_{\rm crit}(r_{\rm end})|$ |
|---:|---:|---:|---:|---:|
| 3.0 | 2000 | 6.31577506 | 50.687303 | $1.20\times 10^{-2}$ |
| 4.5 | 3000 | 6.30886327 | 50.576422 | $3.29\times 10^{-3}$ |
| 6.0 | 4000 | 6.30640772 | 50.537059 | $1.11\times 10^{-3}$ |
| 8.0 | 6000 | 6.30410684 | 50.500189 | $3.20\times 10^{-4}$ |

(Convergence is $0.04\%$ between $r_{\rm end}=6.0$ and $8.0$; notice the tiny decrease brings $\Gamma_0^{\rm Popov} = 50.500$ even closer to $\Gamma_0^{\rm fit} = 50.424$.)

---

## 2. One-Photon Radiative Spontaneous Pair Creation (RSPC) and Inclusive Photon Sum

In the decay of a vacant $1s_{1/2}$ resonance at $E_{\rm res} = -1 - \Delta$ into a filled $1s_{1/2}$ state, an escaping positron of kinetic energy $\varepsilon = E_+ - 1 > 0$, and a real photon of energy $\omega > 0$, energy conservation enforces $\varepsilon = \Delta - \omega$ and hence $0 < \omega < \Delta$.

### 2.1 Short-distance core emission ($r \le r_{\rm cut} \sim 1$)

For $r \le r_{\rm cut}$ (with $r_{\rm cut}$ fixed independent of $\Delta$), the $1s_{1/2}$ state approaches $G_{\rm crit}, F_{\rm crit}$, and the energy-normalized lower-continuum $p_{1/2}$ ($\kappa=+1$) and $p_{3/2}$ ($\kappa=-2$) states at $E_- = -1 - \varepsilon$ scale as $e^{-\pi\eta(\varepsilon)}$ times finite $\varepsilon$-independent limits. Thus $D_{E1}(\varepsilon) \equiv \bigl(\frac{1}{3}|\langle 1s_{\rm crit}|r|p_{1/2}\rangle|^2 + \frac{2}{3}|\langle 1s_{\rm crit}|r|p_{3/2}\rangle|^2\bigr)e^{2\pi\eta(\varepsilon)}$ approaches a finite constant as $\varepsilon \to 0^+$ (computed in `compute_pc002342.py`, Model A):
- $r_{\rm cut} = 1.0$: $D_{E1} = 0.480, 0.550, 0.706, 0.885$ at $\varepsilon = 0.05, 0.10, 0.20, 0.30$;
- $r_{\rm cut} = 1.5$: $D_{E1} = 4.177, 4.715, 5.909, 7.265$;
- $r_{\rm cut} = 2.0$: $D_{E1} = 17.666, 19.751, 24.284, 29.270$.

Integrating the E1 phase space $\frac{4}{3}\alpha\omega^3 D_{E1}(\Delta-\omega) e^{-2\pi\eta(\Delta-\omega)}$ over $\omega \in (0, \Delta)$ using $e^{-2\pi\eta(\Delta-\omega)} \simeq e^{-2\pi\eta(\Delta)}\exp(-\frac{2\pi Z\alpha}{(2\Delta)^{3/2}}\omega)$ gives
$$\frac{\Gamma_{1\gamma}^{\rm (core)}(\Delta)}{\Gamma_D(\Delta)} \simeq \frac{4\alpha}{3\Gamma_0}\,D_{E1}(0^+)\cdot 6\left(\frac{(2\Delta)^{3/2}}{2\pi Z_{\rm cr}\alpha}\right)^4 \propto \frac{\alpha}{(Z_{\rm cr}\alpha)^4}\,\Delta^6 \xrightarrow{\Delta\to 0^+} 0,$$
with coefficient $0.001337\,\alpha\Delta^6$ for $r_{\rm cut} = 1.0$. Higher multipoles scale as $O(\alpha\Delta^{3L+3})$.

### 2.2 Dominant barrier-exit / escaping-positron emission ($r \sim r_{\rm turn}$ and $r > r_{\rm turn}$)

As $\Delta \to 0^+$, the outer turning point $r_{\rm turn} = Z\alpha/\Delta \to \infty$ separates cleanly from the relativistic core $r \sim 1$. In the outer region, the escaping positron is nonrelativistic ($v_i = \sqrt{2\Delta} \ll 1$), spin-orbit partners $p_{1/2}, p_{3/2}$ merge to their $1:2$ nonrelativistic $l=1$ weights, and the outgoing Gamow $s$-wave and energy-normalized final $p$-wave are
$$u_i(r) = \sqrt{\frac{\Gamma_D(\Delta)}{v_i}}\,H_0^+(\eta_i, k_i r), \qquad u_f(r) = \sqrt{\frac{2}{\pi v_f}}\,F_1(\eta_f, k_f r).$$
The E1 emission spectrum $\frac{d\Gamma_{1\gamma}}{d\omega} = \frac{4\alpha\omega^3}{3}\bigl|\int_0^\infty u_f(r)\,r\,u_i(r)\,dr\bigr|^2$ factors into the exact soft-photon theorem times a dimensionless Coulomb-dipole form factor:
$$\frac{d\Gamma_{1\gamma}}{d\omega} = \Gamma_D(\Delta)\,\frac{2\alpha}{3\pi}\,\frac{v_i^2}{\omega}\,F_C(\eta_i, u), \qquad F_C(\eta_i, u) = \frac{4 u^4}{\sqrt{1 - 2u/\eta_i}}\left|\int_0^\infty F_1(\eta_f, k_f r_0 \rho)\,\rho\,H_0^+(\eta_i, \eta_i\rho)\,d\rho\right|^2,$$
where $r_0 = Z\alpha/v_i^2 = Z\alpha/(2\Delta)$, $\tau_c = Z\alpha/v_i^3 = Z\alpha/(2\Delta)^{3/2}$, $u = \omega\tau_c$, and $\eta_f = \eta_i/\sqrt{1 - 2u/\eta_i}$ (with $\omega/\Delta = 2u/\eta_i$).

**Decomposition of $F_C(\eta_i, u)$ into scattering and Gamow tunneling components.** Because the outgoing Gamow wave is $H_0^+ = G_0 + i F_0$ (with real regular $F_0, F_1$ and real irregular $G_0$), the complex-rotated radial integral $I \equiv \int_0^\infty F_1\,\rho\,H_0^+\,d\rho = \mathrm{Re}\,I + i\,\mathrm{Im}\,I$ splits strictly into two positive additive pieces:
$$F_C(\eta_i, u) = F_{C,\mathrm{scat}}(\eta_i, u) + F_{C,\mathrm{tun}}(\eta_i, u), \qquad F_{C,\mathrm{scat}} \equiv \frac{4u^4}{\sqrt{1-2u/\eta_i}}(\mathrm{Im}\,I)^2, \qquad F_{C,\mathrm{tun}} \equiv \frac{4u^4}{\sqrt{1-2u/\eta_i}}(\mathrm{Re}\,I)^2.$$
- **Closed-form threshold limit of the scattering part $F_{C,\mathrm{scat}}$ ($\langle F_1|\rho|F_0\rangle$).** On the classical radial repulsive-Coulomb escape trajectory $r(\xi) = r_0(\cosh\xi + 1)$, $t(\xi) = \tau_c(\sinh\xi + \xi)$, $\dot{r}(\xi) = v_i\tanh(\xi/2)$, shifting the symmetric full-trajectory contour to $\xi = t + i\pi/2$ ($t \in (-\infty, \infty)$) yields
  $$\frac{1}{2}g_{\rm full}(u) = \frac{1}{2}\int_{-\infty+i\pi/2}^{\infty+i\pi/2} \frac{e^{iu(\sinh\xi+\xi)}}{2\cosh^2(\xi/2)}\,d\xi = -\frac{iu}{2}\int_{-\infty+i\pi/2}^{\infty+i\pi/2} \sinh\xi\,e^{iu(\sinh\xi+\xi)}\,d\xi = e^{-\pi u/2}\frac{u}{2}\int_{-\infty}^{\infty}\cosh t\,e^{-u\cosh t + iut}\,dt = e^{-\pi u/2}\bigl[-u\,K'_{iu}(u)\bigr],$$
  giving
  $$F_{C,\mathrm{scat}}^{\infty}(u) = e^{-\pi u}\,\bigl|u\,K'_{iu}(u)\bigr|^2.$$
  Key verified properties (`compute_pc002342.py`):
  - **Sommerfeld contour identity:** $|g_{\rm full}(u)/2|^2$ agrees with $e^{-\pi u}|u K'_{iu}(u)|^2$ to relative error $\le 4.3\times 10^{-16}$ across $u \in [0.02, 2.00]$.
  - **Soft limit ($u \to 0^+$):** $-uK'_{iu}(u) \to 1$, so $F_{C,\mathrm{scat}}^{\infty}(0) = 1$, reproducing the exact Bloch–Nordsieck / Low soft-photon spectrum.
  - **Hard/adiabatic limit ($u \to \infty$):** $-K'_{iu}(u) \sim \pi e^{-\pi u/2}(2/u)^{2/3}[-\mathrm{Ai}'(0)]$, so
    $$F_{C,\mathrm{scat}}^{\infty}(u) \sim C_{\rm Ai}\,u^{2/3}\,e^{-2\pi u}, \qquad C_{\rm Ai} = \pi^2 2^{4/3}[\mathrm{Ai}'(0)]^2 = 1.66596832,$$
    matching the Gamow-barrier ratio $\Gamma_D(\Delta-\omega)/\Gamma_D(\Delta) \simeq e^{-2\pi u}$. (At $u = 1, 2, 4, 8, 15$, $F_{C,\mathrm{scat}}^{\infty}/(u^{2/3}e^{-2\pi u}) = 2.451, 2.149, 1.965, 1.852, 1.787$, approaching $1.666$.)
  - **Soft-integral constant (scattering part, numerical, integrated from $0$ to $16$):**
    $$\int_{u_{\rm min}}^\infty \frac{F_{C,\mathrm{scat}}^{\infty}(u)}{u}\,du = \ln\!\left(\frac{1}{u_{\rm min}}\right) + c_{\rm brem}^{\rm (scat)} + O(u_{\rm min}), \qquad c_{\rm brem}^{\rm (scat)} = -2.048690,$$
    checked directly at $u_{\rm min} = 10^{-3}$: $4.862237$ vs $\ln(1000) - 2.048690 = 4.859065$ (difference $0.00317 = O(\pi u_{\rm min})$).

- **Non-zero Gamow tunneling/out-of-phase part $F_{C,\mathrm{tun}}$ ($\langle F_1|\rho|G_0\rangle$) and direct quantum check (`check_fc_decomp.py`).** Inside the barrier $r \to 0$, $F_1(\eta_f, k_f r) \propto e^{-\pi\eta_f}(k_f r)^2$ and $G_0(\eta_i, k_i r) \propto e^{+\pi\eta_i}$, so $r F_1 G_0 \sim e^{-\pi u}\eta_f^2 r^3$ is completely regular and independent of $R_{\rm rms}$. Evaluating both components with coupled adaptive `DOP853` ODE quadrature (`dense_output=True`, `rtol=1e-10`, `atol=1e-14..1e-15`; `fc_decomp.json`) — confirmed contour-independent at $(\eta=64, u=1.0)$ across $(\rho_c,\theta) = (3.0,0.35), (4.5,0.55), (6.0,0.40)$ with `sc/inf = 0.83126400, 0.83126394, 0.83126268` and `tu/inf = 0.14510802, 0.14510802, 0.14510822` — and checking small $u$ at $\eta = 32$ ($u = 0.01$: `sc = 0.99575, tu = 0.00472`; $u = 0.02$: `sc = 0.99329, tu = 0.00861`, vanishing linearly as $u \to 0^+$):

| $u$ | $F_{C,\mathrm{scat}}^{\infty}$ | $\frac{F_{C,\mathrm{scat}}}{F_{C,\mathrm{scat}}^{\infty}}$ ($\eta=16,32,64,128$) | Rich. $\to\infty$ | $\frac{F_{C,\mathrm{tun}}}{F_{C,\mathrm{scat}}^{\infty}}$ ($\eta=16,32,64,128$) | Rich. $\to\infty$ | $\frac{F_C}{F_{C,\mathrm{scat}}^{\infty}}$ ($\eta_{\max}$) |
|---:|---:|---|---:|---|---:|---:|
| 0.05 | $8.2315\times 10^{-1}$ | 0.9725, 0.9872, 0.9938, — | 1.0005 (32,64) | 0.0302, 0.0205, 0.0163, — | 0.0121 (32,64) | 1.0101 (64) |
| 0.25 | $3.1103\times 10^{-1}$ | 0.8986, 0.9493, 0.9747, 0.9874 | 1.0000 (64,128) | 0.0971, 0.0809, 0.0729, 0.0690 | 0.0651 (64,128) | 1.0563 (128) |
| 0.50 | $8.0280\times 10^{-2}$ | 0.7745, 0.8832, 0.9406, 0.9701 | 0.9995 (64,128) | 0.1305, 0.1200, 0.1137, 0.1103 | 0.1069 (64,128) | 1.0804 (128) |
| 1.00 | $4.5774\times 10^{-3}$ | —, 0.6846, 0.8313, 0.9128 | 0.9943 (64,128) | —, 0.1341, 0.1451, 0.1500 | 0.1550 (64,128) | 1.0628 (128) |
| 1.50 | $2.3862\times 10^{-4}$ | —, 0.4489, 0.6803, 0.8276 | 0.9750 (64,128)* | —, 0.1044, 0.1406, 0.1607 | 0.1809 (64,128)* | 0.9884 (128) |

  *(At $u=1.50$, Richardson $(32,64)$ gives `sc = 0.9118, tu = 0.1767`, illustrating the expected $O(u/\eta)$ pre-asymptotic approach at larger $u$.)* *(The $\eta_i = 4, 8, 16, 24, 32$ scan of $F_C, F_{C,\mathrm{scat}}, F_{C,\mathrm{tun}}$ is stored in `results_data.json` under `FC_universal.eta_scaling`.)* Thus $F_{C,\mathrm{scat}}$ converges cleanly to $F_{C,\mathrm{scat}}^{\infty}$, while $F_{C,\mathrm{tun}}$ vanishes linearly as $u \to 0^+$ (preserving $F_C^{\infty}(0) = 1$ and the leading $\sqrt{\Delta}$ theorem) and adds only a modest $\Delta c_{\rm brem} \approx +0.0605$ over $u \in [0, 1.5]$ ($+0.0499$ Richardson-only) to $c_{\rm brem}^{\rm (scat)} = -2.048690$. A closed-form analytic expression for $F_{C,\mathrm{tun}}^{\infty}(u)$ is left open (see below).

- **Contour and tolerance convergence of total $F_C(\eta_i, u)$** at $\eta_i = 32, u = 0.5$ ($F_{C,\mathrm{scat}}^{\infty}(0.5) = 0.0802797$):

| $\rho_c$ | $\theta$ | `rtol` | $F_C(32, 0.5)$ | $F_C / F_{C,\mathrm{scat}}^{\infty}$ | $F_{C,\mathrm{scat}} / F_{C,\mathrm{scat}}^{\infty}$ | $F_{C,\mathrm{tun}} / F_{C,\mathrm{scat}}^{\infty}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 3.0 | 0.35 | $10^{-10}$ | 0.0805340622 | 1.003168 | 0.883202 | 0.119966 |
| 4.5 | 0.55 | $10^{-10}$ | 0.0805340624 | 1.003168 | 0.883202 | 0.119966 |
| 6.0 | 0.40 | $10^{-11}$ | 0.0805340614 | 1.003168 | 0.883202 | 0.119966 |
| 6.0 | 0.30 | $10^{-12}$ | 0.0805340613 | 1.003168 | 0.883202 | 0.119966 |

Including the relativistic Larmor factor (which reduces to $\frac{2}{3}v^2 = \frac{4}{3}\Delta + O(\Delta^2)$ as $\Delta \to 0^+$), the leading one-photon RSPC spectrum is
$$\frac{d\Gamma_{1\gamma}}{d\omega} = \Gamma_D(\Delta)\,\frac{\alpha}{\pi\omega}\left[\frac{1}{v}\ln\!\left(\frac{1+v}{1-v}\right) - 2\right]\,F_C(\eta, \omega\tau_c)\bigl[1 + O(\Delta)\bigr].$$
Integrating above any soft cutoff $\omega_{\rm min} \ll \tau_c^{-1}$ gives
$$\frac{\Gamma_{1\gamma}(\Delta; \omega > \omega_{\rm min})}{\Gamma_D(\Delta)} \simeq \frac{4\alpha}{3\pi}\Delta\left[\ln\!\left(\frac{1}{\omega_{\rm min}\tau_c}\right) + c_{\rm brem}\right].$$
For any fixed detector resolution $\omega_{\rm min} > 0$, this vanishes identically once $\Delta < \omega_{\rm min}$. Even if regulated at the lowest dynamical scale $\omega_{\rm min} = \Gamma_D(\Delta)/2 = \frac{\Gamma_0}{2}e^{-2\pi\eta(\Delta)}$, we have $\ln(\frac{1}{\omega_{\rm min}\tau_c}) = 2\pi\eta(\Delta) + O(\ln\Delta) = \frac{\pi\sqrt{2}Z_{\rm cr}\alpha}{\sqrt{\Delta}} + O(\ln\Delta)$, so
$$\frac{\Gamma_{1\gamma}(\Delta; \omega > \Gamma_D/2)}{\Gamma_D(\Delta)} = \frac{4\sqrt{2}}{3}\,\alpha(Z_{\rm cr}\alpha)\,\sqrt{\Delta}\bigl[1 + O(\sqrt{\Delta}\ln\Delta)\bigr] \xrightarrow{\Delta \to 0^+} 0.$$
M1 ($s_{1/2}\to s_{1/2}$) and E2 ($s_{1/2}\to d_{3/2,5/2}$) transitions of the escaping positron are further suppressed by $O(v^2) = O(\Delta)$ relative to E1.

### 2.3 Inclusive sum over unobserved photons (Bloch–Nordsieck / YFS)

For a single escaping positron of asymptotic velocity $v = \sqrt{2\Delta+\Delta^2}/(1+\Delta)$ emerging from a static charge, the standard Bloch–Nordsieck IR radiator coefficient of $\ln(\tau_c^{-1}/\lambda_{\rm IR})$ is
$$B(\Delta) = \frac{\alpha}{\pi}\left[\frac{1}{v}\ln\!\left(\frac{1+v}{1-v}\right) - 2\right] = \frac{4\alpha}{3\pi}\Delta - \frac{2\alpha}{5\pi}\Delta^2 + O(\Delta^3) \xrightarrow{\Delta\to 0^+} 0.$$
Summing real emission of $n = 0, 1, 2, \ldots$ soft photons ($0 \le \omega_i \le \Delta$) together with virtual soft-photon loops (as in the standard Bloch–Nordsieck / Yennie–Frautschi–Suura exponentiation referenced in arXiv:2409.08121v2), the IR-divergent factor $e^{-B(\Delta)\ln(\tau_c^{-1}/\lambda_{\rm IR})}\sum_{n=0}^\infty \frac{1}{n!}[B(\Delta)\ln(\tau_c^{-1}/\lambda_{\rm IR})]^n = 1$ cancels identically, leaving
$$\frac{\Gamma_{\rm incl}^{\rm (phot)}(\Delta)}{\Gamma_{0\gamma}^{\rm (hard)}(\Delta)} = 1 + O(\alpha\Delta) \xrightarrow{\Delta\to 0^+} 1.$$
Thus, **contrary to the infrared-catastrophe conjecture in arXiv:2409.08121v2**, emitted photons do **not** cause a breakdown of perturbation theory near threshold; in fact, both the regulated one-photon rate ($O(\alpha\sqrt{\Delta})$) and the inclusive soft+virtual photon correction ($O(\alpha\Delta)$) **vanish** as $\Delta \to 0^+$.

---

## 3. Why ${\cal R}_{1s}$ Grows as $Z \to Z_{\rm cr}^+$ in arXiv:2409.08121v2

Why then does arXiv:2409.08121v2 (PRD 114, 056006, 2026) find ${\cal R}_{1s} = \frac{1}{\alpha}\frac{\mathrm{Im}\,E_{\rm SE}}{\mathrm{Im}\,E_D} = 65.3, 24.5, 13.6, 7.7, 5.1, 3.9$ at $Z = 175, 180, 185, 190, 195, 200$?

**Exact Gamow Hellmann–Feynman theorem.** Under complex scaling $r \to r e^{i\theta}$, the resonance pole $E(\epsilon)$ of $h_D + \epsilon\,\delta V$ for *any* purely real, Hermitian, short-range operator $\delta V$ (such as the Uehling vacuum-polarization potential $V_{\rm Ue}(r)$, which has no photon-emission channel) satisfies
$$\left.\frac{dE}{d\epsilon}\right|_{\epsilon=0} = \langle \psi_a^c | \delta V | \psi_a \rangle \qquad (\langle \psi_a^c | \psi_a \rangle = 1).$$
Because the real part shifts the detuning by $\Delta(\epsilon) = \Delta_D - \epsilon\,\mathrm{Re}\,\Delta E + O(\epsilon^2)$, the imaginary part is generically **nonzero**:
$$\mathrm{Im}\langle \psi_a^c | \delta V | \psi_a \rangle = -\frac{1}{2}\frac{d\Gamma_D}{d\Delta}\,\mathrm{Re}\,\Delta E + O(\alpha\Gamma_D) = -\frac{\pi Z\alpha}{\sqrt{2}\,\Delta^{3/2}}\,\mathrm{Re}\,\Delta E \cdot \mathrm{Im}\,E_D\bigl[1 + O(\Delta)\bigr].$$
Numerically, at $Z = 175$ ($1s_{1/2}$, Model A), $\frac{\mathrm{Im}(dE)}{\mathrm{Re}(dE)} = -4.288\times 10^{-3}, -4.305\times 10^{-3}, -4.334\times 10^{-3}, -4.375\times 10^{-3}$ for Gaussian perturbations of range $r_0 = R_{\rm rms}, 0.05, 0.10, 0.30$ (matching $-\frac{2\pi Z\alpha}{p^3}\mathrm{Im}\,E_D = -3.968\times 10^{-3}$ to $8\%$–$10\%$; at $Z = 172$ the match improves to $2.4\%$). Thus $\mathrm{Im}\,\Delta E_{\rm SE}$ computed via the complex-scaled self-energy formula Eq. (4) of arXiv:2409.08121v2 **necessarily** contains the virtual level-shift derivative $-\frac{1}{2}\Gamma_D'(\Delta_D)\,\mathrm{Re}\,\Delta E_{\rm SE}$ (which scales as $\alpha\Delta_D^{-3/2}\Gamma_D$ and diverges relative to $\Gamma_D$ as $\Delta_D \to 0^+$), **not** purely the real-photon RSPC width $\Gamma_{1\gamma}/2$.

### Table 2. Quantitative diagnostic against digitized arXiv:2409.08121v2 Fig. 2 & Table I (Model A)

Using direct numerical evaluation of the Gaussian Uehling VP integral ($\rho$-normalization check $1.000000000000$; $V_{\rm Ue}^{\rm Gauss}(1.0)/V_{\rm Ue}^{\rm pt}(1.0) = 1.000521$ at $Z=175$), we first cross-check against Malyshev et al. (arXiv:2209.00463, PRA 106, 012806, 2022) at $Z = 160, 170$ (Fermi nucleus, $\Delta E = \frac{\alpha}{\pi}(Z\alpha)^4 F_{11}$):
- $Z = 160$: $\mathrm{Ue} = -0.01521$, $\mathrm{SE}_{\rm Mal} = +0.01492$, $\mathrm{WK}_{\rm Mal} = +0.00143$, sum $+0.00114$ (arXiv:2409.08121v2 Fig. 2: $+0.00057$).
- $Z = 170$: $\mathrm{Ue} = -0.02584$, $\mathrm{SE}_{\rm Mal} = +0.02136$, $\mathrm{WK}_{\rm Mal} = +0.00277$, sum $-0.00171$ (arXiv:2409.08121v2 Fig. 2: $-0.00213$).

Extracting $\mathrm{Re}(\mathrm{SE}+\mathrm{WK}) \equiv \mathrm{Re}(\mathrm{SE}+\mathrm{VP})_{\rm Fig.2} - \mathrm{Re}(\mathrm{Ue})$ and multiplying by our exact Hellmann–Feynman slope $s \equiv \mathrm{Im}(dE)/\mathrm{Re}(dE)$ gives `pred`:

| $Z$ ($1s_{1/2}$) | $\mathrm{Re}\,E_D$ | $\mathrm{Im}\,E_D$ | $\mathrm{Re}(\mathrm{SE}+\mathrm{WK})$ | `pred` | Zay. $\mathrm{Im}(\mathrm{SE})$ | Zay/`pred` | $\Gamma_{1\gamma}/2$ ($\omega>\Gamma_D/2$) | ${\cal R}_{1s}^{\rm Fig.2}$ | ${\cal R}_{1s}^{\rm Tab.I}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 172 | $-1.1672$ | $7.967\times 10^{-6}$ | $+0.0256$ | $-7.560\times 10^{-6}$ | $-1.074\times 10^{-5}$ | 1.421 | $3.06\times 10^{-8}$ | 184.73 | — |
| 173 | $-1.2346$ | $5.248\times 10^{-5}$ | $+0.0266$ | $-3.033\times 10^{-5}$ | $-5.104\times 10^{-5}$ | 1.683 | $2.28\times 10^{-7}$ | 133.29 | — |
| 174 | $-1.3036$ | $1.758\times 10^{-4}$ | $+0.0275$ | $-6.993\times 10^{-5}$ | $-1.155\times 10^{-4}$ | 1.652 | $8.44\times 10^{-7}$ | 90.01 | — |
| 175 | $-1.3743$ | $4.143\times 10^{-4}$ | $+0.0284$ | $-1.221\times 10^{-4}$ | $-2.001\times 10^{-4}$ | 1.639 | $2.17\times 10^{-6}$ | 66.18 | 65.3 |
| 180 | $-1.7542$ | $3.833\times 10^{-3}$ | $+0.0325$ | $-4.298\times 10^{-4}$ | $-6.877\times 10^{-4}$ | 1.600 | $2.78\times 10^{-5}$ | 24.59 | 24.5 |
| 185 | $-2.1785$ | $1.083\times 10^{-2}$ | $+0.0363$ | $-6.844\times 10^{-4}$ | $-1.075\times 10^{-3}$ | 1.571 | $1.01\times 10^{-4}$ | 13.60 | 13.6 |
| 190 | $-2.6463$ | $2.070\times 10^{-2}$ | $+0.0398$ | $-8.797\times 10^{-4}$ | $-1.159\times 10^{-3}$ | 1.318 | $2.35\times 10^{-4}$ | 7.67 | 7.7 |
| 195 | $-3.1557$ | $3.291\times 10^{-2}$ | $+0.0427$ | $-1.035\times 10^{-3}$ | $-1.236\times 10^{-3}$ | 1.195 | $4.41\times 10^{-4}$ | 5.15 | 5.1 |
| 200 | $-3.7042$ | $4.713\times 10^{-2}$ | $+0.0445$ | $-1.149\times 10^{-3}$ | $-1.336\times 10^{-3}$ | 1.162 | $7.28\times 10^{-4}$ | 3.88 | 3.9 |
| 205 | $-4.2894$ | $6.320\times 10^{-2}$ | $+0.0456$ | $-1.239\times 10^{-3}$ | $-1.449\times 10^{-3}$ | 1.169 | $1.10\times 10^{-3}$ | 3.14 | — |
| 210 | $-4.9086$ | $8.099\times 10^{-2}$ | $+0.0465$ | $-1.325\times 10^{-3}$ | $-1.558\times 10^{-3}$ | 1.176 | $1.57\times 10^{-3}$ | 2.64 | — |
| 215 | $-5.5594$ | $1.004\times 10^{-1}$ | $+0.0465$ | $-1.387\times 10^{-3}$ | $-1.659\times 10^{-3}$ | 1.196 | $2.14\times 10^{-3}$ | 2.26 | — |

And for $2p_{1/2}$ (`spontaneous` curve in arXiv:2409.08121v2 Fig. 2):
| $Z$ ($2p_{1/2}$) | $\mathrm{Re}\,E_D$ | $\mathrm{Im}\,E_D$ | $\mathrm{Re}(\mathrm{SE}+\mathrm{WK})$ | `pred` | Zay. $\mathrm{Im}(\mathrm{SE}_{\rm spont})$ | Zay/`pred` |
|---:|---:|---:|---:|---:|---:|---:|
| 185 | $-1.2436$ | $9.121\times 10^{-5}$ | $+0.0292$ | $-5.754\times 10^{-5}$ | $-1.357\times 10^{-4}$ | 2.359 |
| 190 | $-1.6964$ | $4.966\times 10^{-3}$ | $+0.0320$ | $-6.224\times 10^{-4}$ | $-1.413\times 10^{-3}$ | 2.270 |
| 195 | $-2.1930$ | $1.706\times 10^{-2}$ | $+0.0346$ | $-9.741\times 10^{-4}$ | $-2.235\times 10^{-3}$ | 2.294 |
| 200 | $-2.7326$ | $3.303\times 10^{-2}$ | $+0.0370$ | $-1.136\times 10^{-3}$ | $-2.658\times 10^{-3}$ | 2.340 |
| 205 | $-3.3114$ | $5.114\times 10^{-2}$ | $+0.0380$ | $-1.198\times 10^{-3}$ | $-2.936\times 10^{-3}$ | 2.452 |
| 210 | $-3.9262$ | $7.077\times 10^{-2}$ | $+0.0380$ | $-1.212\times 10^{-3}$ | $-3.178\times 10^{-3}$ | 2.622 |
| 215 | $-4.5739$ | $9.174\times 10^{-2}$ | $+0.0381$ | $-1.237\times 10^{-3}$ | $-3.420\times 10^{-3}$ | 2.764 |

*(Digitization note: the vector-extracted `qed_re_im.pdf` values for `Im(SE)` carry a plotting/quantization uncertainty of roughly $\pm 4\times 10^{-6}$, which is significant at $Z=172$ [ratio $1.42 \pm 0.5$] and negligible for $Z \ge 175$; at $Z=185$ for $2p_{1/2}$, `ZAY_RE_QED_2P[185] = -0.01559` differs by $0.5\%$ from the vector curve value `-0.01567`.)*

Two striking diagnostic facts emerge:
1. Near threshold, our regulated real-photon RSPC half-width $\Gamma_{1\gamma}/2$ is $92\times$ smaller than $|\mathrm{Im}(\mathrm{SE})|$ at $Z=175$ and $351\times$ smaller at $Z=172$, whereas `pred` matches the order of magnitude, negative sign, and entire $1360\times$ ($1s_{1/2}$) and $362\times$ ($2p_{1/2}$) variation — including the slope rollover at $E_R \approx -2.2$ ($Z\approx 185$ for $1s_{1/2}$, $Z\approx 195$ for $2p_{1/2}$).
2. The nearly constant excess ratio Zay/`pred` $\approx 1.63$ ($1s_{1/2}$, $Z=173\text{–}185$) and $\approx 2.32$ ($2p_{1/2}$, $Z=185\text{–}200$) — rather than $1.00$ — is numerically close to the $Z=170$ potential-expansion ratios in Malyshev et al. (arXiv:2209.00463, Tables VI, VII, and VIII: `tab:se_170`, `tab:wk_s`, and `tab:wk_p1`):
   - $1s_{1/2}$: $F_{11}^{(1)}/F_{11}^{\rm tot} = 6.3439/3.8831 = 1.634$, $(F_{11}^{(1)}+F_{11}^{(2)}+F_{11}^{(M)})/(F_{11}^{\rm tot}+F_{11}^{\rm WK}) = 8.3155/4.3859 = 1.896$.
   - $2p_{1/2}$: $F_{22}^{(1)}/F_{22}^{\rm tot} = 48.2165/21.5128 = 2.241$, $(F_{22}^{(1)}+F_{22}^{(2)}+F_{22}^{(M)})/(F_{22}^{\rm tot}+F_{22}^{\rm WK}) = 61.1799/25.1434 = 2.433$.
   Because we did not evaluate the full complex-scaled $\Delta E^{(1)}$ and $\Delta E^{(2+)}$ diagrams, we report this strictly as a quantitative diagnostic pointing to the separation between $\Delta E^{(0)}$ and $\Delta E^{(1)}+\Delta E^{(2+)}$ in the self-energy calculation (not as proof of a specific implementation error).

---

## 4. Radiative Threshold Shift, Screening, and Non-Uniformity of the $\alpha$-Expansion

For Model A ($Z_{\rm cr} = 169.3982$), linearly interpolating arXiv:2409.08121v2 Fig. 2 left panel between $Z=165$ ($-0.000517$) and $Z=170$ ($-0.002129$) gives:
$$\delta E_{\rm rad}(Z_{\rm cr}) \approx -0.001935\,m_e c^2 \approx -0.989\text{ keV}, \qquad \delta Z_{\rm cr} = \frac{\delta E_{\rm rad}}{\beta_1} \approx -0.03120,$$
with our exact Gaussian Uehling shift $\Delta E_{\rm Ue}(Z_{\rm cr}) = -0.025026\,m_e c^2$ largely cancelled by $\mathrm{Re}(\mathrm{SE}+\mathrm{WK}) \approx +0.02309\,m_e c^2$.

Comparing the inclusive pair-creation width against the bare Dirac prediction in the three regimes as $\Delta \to 0^+$:

1. **Fixed nuclear charge $Z$ (bare Dirac detuning $\Delta_D = -1 - E_D(Z)$):**
   $$\frac{\Gamma_{\rm incl}(Z)}{\Gamma_D(Z)} \sim \exp\!\left[-2\pi Z_{\rm cr}\alpha\left(\frac{1}{\sqrt{2(\Delta_D - \delta E_{\rm rad})}} - \frac{1}{\sqrt{2\Delta_D}}\right) + \frac{\pi\sqrt{2}\,\alpha}{\sqrt{\Delta_D - \delta E_{\rm rad}}}\right] = \exp\!\left[\frac{\pi Z_{\rm cr}\alpha(-\delta E_{\rm rad})}{\sqrt{2}\,\Delta_D^{3/2}} + \frac{\pi\sqrt{2}\,\alpha}{\sqrt{\Delta_D}} + \cdots\right].$$
   The $\alpha$-expansion breaks down exponentially at $\Delta_D^* = \bigl(\frac{\pi Z_{\rm cr}\alpha|\delta E_{\rm rad}|}{\sqrt{2}}\bigr)^{2/3} \approx 0.03045\,m_e c^2$ ($15.56\text{ keV}$), and $\Gamma_{\rm incl}/\Gamma_D = +\infty$ for $Z_{\rm cr}^{\rm (full)} < Z < Z_{\rm cr}$.

2. **Matched physical detuning $\Delta = -1 - E_{\rm res}^{\rm (full)} > 0$ in full external-field QED:**
   In the final state of a pair-creation event, a newly created bound $1s_{1/2}$ electron ($r \sim 1$) and an escaping positron ($r \to \infty$) interact via the $O(\alpha)$ one-photon-exchange Coulomb attraction $-\alpha/|\mathbf{r}_1-\mathbf{r}_2|$ (in the vacuum-to-vacuum amplitude $\langle 0|S|0\rangle$, this enters as a two-loop vacuum / $e^-e^+$ Coulomb-ladder final-state interaction diagram, distinct from the single-fermion-line one-loop SE+VP diagram). This applies both to the bare nucleus (doubly vacant $1s_{1/2}$: the first created pair sees asymptotic barrier charge $Z-1$ while $e^-e^-$ repulsion lifts the second-pair threshold above the first, and a spin degeneracy factor of $2$ multiplies the first-pair rate) and to the H-like ion (singly vacant $1s_{1/2}$: the pre-existing $1s_{1/2}$ electron screens the initial potential to $Z_{\rm eff} = Z-1$, and the created $1s_{1/2}$ electron further screens the barrier to $Z-2$, still $\Delta Z_{\rm eff} = -1$). By Gauss's law, across almost the entire barrier $r \in [1, r_{\rm turn}]$ ($r_{\rm turn} = (Z_{\rm eff}-1)\alpha/\Delta \to \infty$), the positron sees one fewer unit of charge than in the initial-state one-particle potential, whereas the threshold energy difference $\Delta = -1 - E_{1s}^{\rm (dressed)}$ is defined at $r \to \infty$ where the $e^-e^+$ interaction vanishes. The barrier WKB integral therefore shifts by $+\frac{2\pi\alpha(1+\Delta)}{\sqrt{2\Delta+\Delta^2}}$, yielding
   $$\frac{\Gamma_{\rm incl}(\Delta)}{\Gamma_D(Z, \Delta)} = \exp\!\left(+\frac{2\pi\alpha(1+\Delta)}{\sqrt{2\Delta+\Delta^2}}\right)\bigl[1 + O(\alpha)\bigr] = \exp\!\left(+\frac{\pi\sqrt{2}\,\alpha}{\sqrt{\Delta}}\right)\bigl[1 + O(\alpha, \alpha\sqrt{\Delta})\bigr].$$
   (The short-range remainder $V_{\rm scr}(r) + \alpha/r \sim e^{-2\sqrt{8Z\alpha r}}$ and the exchange term $\langle 1s, E_+|\alpha/r_{12}|E_+, 1s\rangle$ are exponentially localized at $r \sim 1$ and contribute only a finite $O(\alpha)$ shift to $\ln\Gamma_0$.) Thus the expansion in $\alpha$ is **still non-uniform as $\Delta \to 0^+$ even at matched detuning**, breaking down at
   $$\Delta_{\rm scr}^* = 2\pi^2\alpha^2 \approx 1.0511\times 10^{-3}\,m_e c^2 \approx 0.537\text{ keV}.$$

3. **Matched physical detuning $\Delta$ in the restricted one-particle problem (omitting $e^-(1s)$–$e^+(E_+)$ screening):**
   - Uehling VP ($V_{\rm Ue} \sim r^{-3/2}e^{-2r}$), Wichmann–Kroll VP ($V_{\rm WK} \sim r^{-5}$), anomalous magnetic moment ($\propto \alpha Z\alpha/r^2$), and the Lamb-shift form-factor tail ($\propto \alpha Z\alpha/r^3$) all satisfy $\int_{r_1}^\infty \frac{|\delta V(r)|}{\sqrt{Z\alpha/r}}\,dr < \infty$ as $\Delta \to 0^+$ and thus contribute only a finite, **uniform** $O(\alpha)$ shift to $\ln\Gamma_0$. (Ward identity $Z_1 = Z_2$ forbids any $O(\alpha/r)$ tail in one-particle radiative potentials.)
   - Soft+virtual photon emission gives $1 + O(\alpha\Delta)$, which is **uniform** and vanishes as $\Delta \to 0^+$.
   - Comparing a nucleus of charge $Z = Z_{\rm cr}^{\rm (full)} + \Delta/\beta_1$ against $\Gamma_D(Z_D)$ at $Z_D = Z_{\rm cr} + \Delta/\beta_1$ leaves a tiny residual factor $\exp\!\bigl(-\frac{\pi\sqrt{2}\alpha\,\delta Z_{\rm cr}}{\sqrt{\Delta}}\bigr) = 1 + O(\alpha^2/\sqrt{\Delta})$ from the shift of $Z_{\rm cr}$ in the Gamow exponent, which becomes $O(1)$ only at $\Delta_{\rm res}^* = 2\pi^2(\alpha\,\delta Z_{\rm cr})^2 \approx 1.023\times 10^{-6}\,m_e c^2 \approx 0.523\text{ eV}$ (absent if compared at fixed $Z$ with matched $\Delta$).

### Table 3. Scaling of all ratios across detuning $\Delta$ (Model A)

| $\Delta$ [$m_e c^2$] | $\Delta$ [keV] | $B(\Delta)$ | $\Gamma_{1\gamma}(\omega>\Gamma_D/2)/\Gamma_D$* | $\Gamma_{\rm core}/\Gamma_D$ | Screening $e^{+2\pi\alpha/v}$ | Residual $Z_{\rm cr}$ factor | Fixed-$Z$ shift factor |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.0\times 10^{-6}$ | 0.000511 | $3.10\times 10^{-9}$ | $1.693\times 10^{-5}$ | $9.75\times 10^{-42}$ | $1.203\times 10^{14}$ | 2.7496 | $10^{2330.9}$ |
| $1.0\times 10^{-5}$ | 0.005110 | $3.10\times 10^{-8}$ | $5.312\times 10^{-5}$ | $9.75\times 10^{-36}$ | $2.836\times 10^{4}$ | 1.3769 | $10^{700.1}$ |
| $1.0\times 10^{-4}$ | 0.051100 | $3.10\times 10^{-7}$ | $1.644\times 10^{-4}$ | $9.75\times 10^{-30}$ | 25.5943 | 1.1064 | $3.820\times 10^{185}$ |
| $5.0\times 10^{-4}$ | 0.255499 | $1.55\times 10^{-6}$ | $3.559\times 10^{-4}$ | $1.52\times 10^{-25}$ | 4.2651 | 1.0463 | $1.923\times 10^{58}$ |
| $1.0\times 10^{-3}$ | 0.510999 | $3.10\times 10^{-6}$ | $4.923\times 10^{-4}$ | $9.75\times 10^{-24}$ | 2.7899 | 1.0325 | $2.285\times 10^{31}$ |
| $5.0\times 10^{-3}$ | 2.554995 | $1.55\times 10^{-5}$ | $1.014\times 10^{-3}$ | $1.52\times 10^{-19}$ | 1.5844 | 1.0145 | $1.168\times 10^{5}$ |
| $1.0\times 10^{-2}$ | 5.109990 | $3.09\times 10^{-5}$ | $1.358\times 10^{-3}$ | $9.75\times 10^{-18}$ | 1.3863 | 1.0102 | $1.006\times 10^{2}$ |
| $3.0\times 10^{-2}$ | 15.32997 | $9.21\times 10^{-5}$ | $2.090\times 10^{-3}$ | $7.11\times 10^{-15}$ | 1.2109 | 1.0060 | 2.595 |
| $1.0\times 10^{-1}$ | 51.09990 | $3.01\times 10^{-4}$ | $3.223\times 10^{-3}$ | $9.75\times 10^{-12}$ | 1.1163 | 1.0034 | 1.166 |
| $3.0\times 10^{-1}$ | 153.2997 | $8.54\times 10^{-4}$ | $4.993\times 10^{-3}$ | $7.11\times 10^{-9}$ | 1.0744 | 1.0022 | 1.026 |

*\*Computed with $c_{\rm brem}^{\rm (scat)} = -2.048690$; adding $\Delta c_{\rm brem} \approx +0.0605$ ($+0.0499$ Richardson-only) from $F_{C,\mathrm{tun}}$ shifts this column by $<1\%$ for $\Delta \le 0.01$ (and leaves the leading $\frac{4\sqrt{2}}{3}\alpha(Z_{\rm cr}\alpha)\sqrt{\Delta}$ asymptote unchanged: $1.701\times 10^{-5}$ at $\Delta=10^{-6}$, $5.379\times 10^{-4}$ at $\Delta=10^{-3}$).*

---

## 5. Reproduction and Verification Details

All numerical results and tables are produced on 1 CPU core (RAM $< 200\text{ MB}$) by:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=./.tmp/PC-002342 python3 submission/PC-002342/compute_pc002342.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=./.tmp/PC-002342 python3 submission/PC-002342/check_fc_decomp.py
```
Outputs are saved to `submission/PC-002342/results_data.json` and `submission/PC-002342/fc_decomp.json`.

**Sources opened and cited:**
- V. A. Zaytsev, V. A. Yerokhin, C. H. Keitel, and N. S. Oreshkina, *QED corrections in unstable vacuum*, arXiv:2409.08121v2 [physics.atom-ph], Phys. Rev. D **114**, 056006 (2026) — e-print source (`main_arxiv.tex`, `main_arxiv.bbl`) and vector PDFs (`graph_energies_re_2.pdf`, `qed_re_im.pdf`, `contour_202407.pdf`).
- A. V. Malyshev, D. A. Glazov, V. M. Shabaev, I. I. Tupitsyn, V. A. Yerokhin, and V. A. Zaytsev, *Model-QED operator for superheavy elements*, arXiv:2209.00463 [physics.atom-ph], Phys. Rev. A **106**, 012806 (2022) — e-print tables (`table_SE_170.tex` [Table VI], `table_SE_s.tex` [Table I], `table_WK_s.tex` [Table VII], `table_SE_p1.tex` [Table II], `table_WK_p1.tex` [Table VIII]).

**What remains open:**
1. Exact *ab initio* calculation of the full complex-scaled one-loop self-energy diagrams $\Delta E^{(0)}, \Delta E^{(1)}, \Delta E^{(2+)}$ (and Wichmann–Kroll $\Delta E_{\rm WK}$) to definitively resolve the observed $1.63\times$ ($1s_{1/2}$) and $2.32\times$ ($2p_{1/2}$) excess ratio relative to $\mathrm{Re}(\mathrm{SE}+\mathrm{WK})\cdot \mathrm{Im}(dE)/\mathrm{Re}(dE)$ in arXiv:2409.08121v2 Fig. 2.
2. Closed-form analytic expression for the Gamow under-barrier / out-of-phase dipole component $F_{C,\mathrm{tun}}^{\infty}(u)$ ($\langle F_1|\rho|G_0\rangle$), and exact finite-$\Delta$ relativistic Dirac–Coulomb calculation of $F_C^{\rm rel}(\eta, u)$ and the hard $O(\alpha)$ virtual radiative correction to $\Gamma_0$ (including higher-order $e^- e^+$ screening/correlation beyond $Z \to Z-1$ and the full two-vacancy dynamics when both $1s_{1/2}$ spin states are empty).
3. Extension from the static spherically symmetric Gaussian monopole nucleus to a dynamic two-center heavy-ion collision potential.
