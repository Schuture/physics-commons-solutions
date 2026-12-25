# PC-012677: Probability of Sufficient Inflation from the No-Boundary State Beyond Homogeneous Histories

## Summary & Verdict

**Verdict: `result` (negative answer for the studied class: Bianchi IX minisuperspace on $\overline{B^4}$ and $\mathbb{C}\mathrm{P}^2 \setminus B^4$, plus linear super-horizon inhomogeneous scalar modes on $S^3$).**

Within Einstein gravity coupled to a single slow-roll scalar field on spatial $S^3$ topology ($M_p^{-2} = 8\pi G_N = 1$, $\hbar = 1$), aggregating initially anisotropic Bianchi IX no-boundary histories—both Taub-NUT-dS ($\overline{B^4}$) and Stokes-selected Taub-Bolt-dS ($\mathbb{C}\mathrm{P}^2 \setminus B^4$) in biaxial symmetry, as well as full triaxial Bianchi IX $(\beta_+, \beta_-)$ on $\overline{B^4}$ (plus sampled smooth triaxial $\mathbb{C}\mathrm{P}^2 \setminus B^4$ Bolt slices)—and marginalizing over unresolved linear super-horizon inhomogeneous scalar modes ($\ell \ge 2$) **does not alter the Hartle–Hawking preference for short inflation** near observationally relevant e-fold counts ($\mathcal{N} \approx 60$, CMB-normalized $A_s = 2.1 \times 10^{-9}$).

Specifically, at $\mathcal{N} = 60$ across four CMB-normalized slow-roll potentials ($V_0 e^{c\phi}$ with $\epsilon_V = 2\times 10^{-3}$ and $10^{-4}$, quadratic $\frac{1}{2}m^2\phi^2$, and the broad Higgs-like plateau $V_0(1-\phi^2/v^2)^2$ with $v = 20$):

1. The homogeneous no-boundary slope is $d\ln P_{\rm iso}/d\mathcal{N} \approx -2/A_s \approx -9.5 \times 10^8$ per e-fold.
2. Integrating over the Gaussian anisotropic peak ($\sigma_\beta \sim \sqrt{V_*/(432\pi^2)} \sim 10^{-6}$) multiplies the weight by $V(\phi_*)^{d_{\rm aniso}/2}$ ($d_{\rm aniso}=1$ biaxial, $2$ triaxial), shifting $d\ln P/d\mathcal{N}$ by only $+d_{\rm aniso}\epsilon_V \in [+10^{-4},\, +1.64\times 10^{-2}]$ (fractional change $10^{-13}$ to $10^{-11}$).
3. All non-Gaussian large-anisotropy NUT tails and all Stokes-selected biaxial Bolt histories are exponentially suppressed relative to the isotropic peak ($\ln(Z_{\rm tail}/Z_{\rm peak}) \le -1485$ at $\mathcal{N}=60, \Delta\mathcal{N}=7$, and $-1390$ to $-1.38 \times 10^8$ across the scanned $\Delta\mathcal{N} \in [2.95, 60]$ table). Moreover, nonzero slow-roll ($\epsilon_V > 0$) drives the prolate cigar tail ($b_+ \gg 1$) strictly negative rather than to $0^+$, and transverse triaxial deviations ($b_- \neq 0$) rapidly steepen the suppression on both $\overline{B^4}$ and sampled $\mathbb{C}\mathrm{P}^2 \setminus B^4$ slices.
4. When conditioning on $|\Omega_k| \le 0.003$ and $L_{\min} \ge H_{\rm now}^{-1}$ *without* a quadrupole bound, prolate cigar geometries open a narrow positive-weight sub-threshold band $\Delta\mathcal{N} \in [2.03, 2.9045)$ forbidden to isotropic FLRW (with negative-weight prolate/oblate solutions already allowed for $\Delta\mathcal{N} \in [0.5, 2.0]$), but its weight is suppressed by $\gtrsim e^{1.11 \times 10^{11}}$ relative to the isotropic threshold $\Delta\mathcal{N} = 2.95$. Adding a quadrupole bound $Q_{\rm aniso} \le 10^{-5}$ removes this band entirely.
5. Even on a broad plateau potential ($V_0 = 2.10\times 10^{-9}$, $A_{\min} = 24\pi^2/V_0 = 1.13\times 10^{11}$), the large-anisotropy tail could only rival the isotropic peak at $\Delta\mathcal{N} \sim 10^{2.45\times 10^{10}}$ under the canonical DeWitt measure $d\beta_+\,d\beta_-$, or $\Delta\mathcal{N} \sim A_{\min}/3 \approx 3.76\times 10^{10}$ under an exponential squashing measure $d\alpha = 3 e^{3\beta_+} d\beta_+$ (the same eternal-inflation scale as Maldacena's rare-observer volume factor $e^{3\mathcal{N}}$).
6. Marginalizing linear super-horizon scalar modes ($\ell \ge 2$) on $S^3$ gives $\ln P_{\rm marg} \to 0^-$, and canceling positive background curvature locally via a rare $\ell=2$ zonal fluctuation costs $\Delta\ln|\Psi|^2 \simeq -3/(25 A_s) = -0.12/A_s \approx -5.71\times 10^7$ (which would favor *shorter* inflation, not longer).

Along the way, we obtain four exact/numerical technical results beyond the cited literature:
- **(R1)** Correction of the printed `+27` (should be `-27`) typo in Eq. `(Boltonshellaction)` of Janssen–Halliwell–Hertog (arXiv:1904.11602) for Taub-Bolt-dS, Picard–Lefschetz verification that the convergent contour $\mathrm{Im}(N) = -2$ drops the $f_+$ branch both for $\alpha < \alpha_S(q) \to 5 - 3\sqrt{3}$ and for $\alpha > 5 + 3\sqrt{3}$, and the exact global bound $W_{\rm Bolt}^{\rm PL}(\alpha) \le (8+2\sqrt{3})/3 \approx 3.82137 < 6 = W_{\rm NUT}(0)$.
- **(R2)** Exact regularity series and numerical construction of smooth **triaxial** $\mathbb{C}\mathrm{P}^2 \setminus B^4$ Taub-Bolt-dS instantons with $\beta_-(s) = C s^4 + b_6 s^6 + b_8 s^8 + O(s^{10})$ (indicial roots $k = \pm 4$, $L_1(0) = L_2(0) = L_0$, `cerr ~ 1e-16`), showing that $W_{\rm Bolt}$ decreases monotonically with $|b_-|$ and stays strictly below $W_{\rm NUT}(0)$ across all sampled slices (pure-$\Lambda$ $b_+=0$; slow-roll $c=1/3$ at $b_+ \in \{-0.10, 0, +0.20, +0.50\}$).
- **(R3)** Exact closed-form slow-roll scalar solution on complex Taub-NUT-dS$_4$ for all $\alpha \in (-1,\infty)$, extending Maldacena (arXiv:2403.10510) Sec. 4: $\mathrm{Im}(\phi_{SP}) = -\frac{\pi}{2}(V'_*/V_*)$ is $\alpha$-independent at leading slow-roll order, $\mathrm{Re}(\phi_{SP}) - \phi_* = (V'_*/V_*)\delta(\alpha)$ in elementary functions, and the oblate pole crosses the real Lorentzian axis at $\alpha = -1/4$.
- **(R4)** Resolution of the $\mathrm{Im}(S)=0$ crossing flagged in Bramberger–Farnsworth–Lehners (arXiv:1701.05753) via the Taub-NUT-dS zero at $\beta_+ = -\frac{1}{3}\ln 2$ ($\alpha = -1/2$) and its $D_3$ images, discovery of a slow-roll-induced negative minimum on the prolate cigar tail ($W \sim \frac{6}{V_*}(2 e^{-3b_+} - C\epsilon_V e^{-3b_+/2})$), correction of the $O(\tau^4)$ $\beta_+$ series typo in arXiv:2303.08802 Eq. `(seriesbn)`, and 45-digit `mpmath` verification eliminating $O(b^3)$ cancellation.

---

## 1. Setup, Conventions, and Homogeneous Baseline

We work in units $M_p^{-2} = 8\pi G_N = 1$, $\hbar = 1$. The Lorentzian action is (matching arXiv:2303.08802 Eq. `(LorentzianActionwithScalar)`):
$$S = \int_{\mathcal{M}} d^4x\,\sqrt{-g}\left(\frac{R}{2} - \frac{1}{2}(\nabla\phi)^2 - V(\phi)\right) + \int_{\partial\mathcal{M}} d^3y\,\sqrt{h}\,K,$$
and the Euclidean action is $I_E = -i S$, so semiclassically $\Psi \sim \sum e^{-I_E} = \sum e^{i S}$ and $|\Psi|^2 \sim e^{-2\,\mathrm{Re}(I_E)} = e^{2\,\mathrm{Re}(i S)}$. We define the dimensionless weighting function
$$W := \frac{\mathrm{Re}(i S)}{2\pi^2} = -\frac{\mathrm{Re}(I_E)}{2\pi^2}, \qquad |\Psi|^2 \propto \exp\!\left(4\pi^2 W\right).$$
For pure de Sitter with $V = \Lambda = 3 H^2$, $W_{\rm dS} = 6/V = 2/H^2$, giving $|\Psi|^2 \propto \exp(24\pi^2/V)$.

The triaxial Bianchi IX metric in Misner variables is
$$ds_{IX}^2 = -N^2 dt^2 + \frac{a(t)^2}{4}\left(e^{\beta_+ + \sqrt{3}\beta_-}\sigma_1^2 + e^{\beta_+ - \sqrt{3}\beta_-}\sigma_2^2 + e^{-2\beta_+}\sigma_3^2\right),$$
with left-invariant 1-forms $\sigma_1 = \sin\psi\,d\theta - \cos\psi\sin\theta\,d\varphi$, $\sigma_2 = \cos\psi\,d\theta + \sin\psi\sin\theta\,d\varphi$, $\sigma_3 = d\psi + \cos\theta\,d\varphi$ ($\psi\in[0,4\pi)$, $\theta\in[0,\pi]$, $\varphi\in[0,2\pi)$), and $\int_{S^3}\frac{1}{8}\sigma_1\wedge\sigma_2\wedge\sigma_3 = 2\pi^2$. In biaxial symmetry ($\beta_- = 0$), the variables $(p,q)$ of arXiv:1804.01102, arXiv:1904.11602, and arXiv:2303.08802 relate to $(a,\beta_+)$ by
$$p = a^2 e^{\beta_+}, \qquad q = a^2 e^{-2\beta_+}, \qquad \alpha \equiv \frac{p}{q} - 1 = e^{3\beta_+} - 1 \in (-1, \infty).$$

Using $R^{(3)} = -\frac{2}{a^2}U(\beta_+,\beta_-)$, the minisuperspace Euclidean action ($\tau = i t$, $N = i$, primes $= d/d\tau$) is
$$I_E = 2\pi^2 \int d\tau \left[-3 a a'^2 + a^3\left(\frac{1}{2}\phi'^2 + \frac{3}{4}\beta_+'^2 + \frac{3}{4}\beta_-'^2 + V(\phi)\right) + a\,U(\beta_+,\beta_-)\right],$$
where
$$U(\beta_+,\beta_-) = -2\left(e^{2\beta_+} + e^{-\beta_+-\sqrt{3}\beta_-} + e^{-\beta_++\sqrt{3}\beta_-}\right) + \left(e^{-4\beta_+} + e^{2\beta_+-2\sqrt{3}\beta_-} + e^{2\beta_++2\sqrt{3}\beta_-}\right).$$
The Hamiltonian constraint and equations of motion are
$$3 a'^2 = a^2\left(\frac{1}{2}\phi'^2 + \frac{3}{4}\beta_+'^2 + \frac{3}{4}\beta_-'^2\right) - \left(a^2 V + U\right),$$
$$a'' = -\frac{a}{3}\left(\phi'^2 + \frac{3}{2}\beta_+'^2 + \frac{3}{2}\beta_-'^2 + V\right), \quad \phi'' + 3\frac{a'}{a}\phi' - V_{,\phi} = 0, \quad \beta_\pm'' + 3\frac{a'}{a}\beta_\pm' - \frac{2}{3 a^2} U_{,\beta_\pm} = 0.$$
On shell, the Euclidean action simplifies to $I_E^{\rm on\text{-}shell} = 4\pi^2\int d\tau\,[a^3 V(\phi) + a\,U(\beta_+,\beta_-)]$, so $W = -2\,\mathrm{Re}(I_E^{\rm on\text{-}shell}/4\pi^2)$.

**Small correction to arXiv:2303.08802 Eq. `(seriesbn)`.** Expanding $U(\beta_+,\beta_-) = -3 + 6(\beta_+^2+\beta_-^2) - 10(\beta_+^3 - 3\beta_+\beta_-^2) + O(\beta^4)$ and solving the $\beta_\pm$ equations around the smooth $\overline{B^4}$ South Pole ($a(0)=0, a'(0)=1, \beta_\pm(0)=\beta_\pm'(0)=0, \phi'(0)=0$) gives
$$\beta_+(\tau) = \frac{1}{2}P\tau^2 + \frac{7 V_0 P - 45(P^2 - M^2)}{144}\tau^4 + O(\tau^6), \qquad \beta_-(\tau) = \frac{1}{2}M\tau^2 + \frac{7 V_0 M + 90 P M}{144}\tau^4 + O(\tau^6),$$
where $P \equiv \beta_{SP+}''$, $M \equiv \beta_{SP-}''$, and $V_0 \equiv V(\phi_{SP})$. (In arXiv:2303.08802 Eq. `(seriesbn)`, the printed coefficient $-45 P M$ in $\beta_+$ should be $-45 P^2$, verified symbolically in `reproduce_summary.py` and numerically via Hamiltonian constraint residual $\sim 10^{-15}$.)

**Homogeneous FLRW baseline.** For $ds^2 = -dt^2 + a^2 d\Omega_3^2$ with slow-roll potential $V(\phi)$, matching to the flat slow-roll trajectory $a_f(\phi)$ gives $\phi_*(a_r,\phi_r)$ defined by $a_f(\phi_*)H(\phi_*) = 1$ with $a_f(\phi_r) = a_r$, $\mathcal{N} = \ln(a_r H_*) \simeq -\int_{\phi_*}^{\phi_r} (V/V')\,d\phi$, and (arXiv:2403.10510 Eqs. `(ProbC)`, `(Shife)`):
$$\ln |\Psi_{\rm iso}|^2 = \frac{24\pi^2}{V(\phi_*)} + O(1), \qquad \frac{d\ln|\Psi_{\rm iso}|^2}{d\mathcal{N}} = -\frac{24\pi^2}{V_*}\frac{V_*'^2}{V_*^2} = -\frac{2}{A_s(\phi_*)} \approx -9.5\times 10^8.$$
Under the pretty good measurement (PGM) POVM of arXiv:2612.00161 Sec. 3.2 (with York-time clock $K = 3H$), the same weighting $|\Psi_0|^2 \propto \exp(24\pi^2/V(\phi_*))$ is recovered under the assumptions stated there.

---

## 2. Exact Pure-$\Lambda$ Biaxial Bianchi IX: Taub-NUT-dS, Taub-Bolt-dS, and Stokes Selection

In biaxial Bianchi IX with $\Lambda = V = \text{const}$ (rescaled to $\Lambda = 1$ below; restore $\Lambda$ by $W \to W/\Lambda$), the exact lapse-dependent actions from arXiv:2303.08802 Eqs. `(actionNUT)` and `(actionBolt)` are (verified symbolically against arXiv:1904.11602 Eq. `(S0bolt)` to $3.6\times 10^{-15}$):
$$\frac{S_{\rm NUT}(N)}{2\pi^2} = -\frac{pq}{N} + iq + N\left(4 - \frac{p}{3}\right) - \frac{i}{3}N^2,$$
$$\frac{S_{\rm Bolt}(N)}{2\pi^2} = \frac{p(N^4 - 18 N^2 q - 36 i N q + 9 q^2)}{12 N^2(N + 3i)} - \frac{N^3 + 3i N^2 + (p-12)pN}{3p}.$$

### 2.1 Exact large-volume asymptotic weights (correcting arXiv:1904.11602)

Setting $p = (1+\alpha)q$ and taking $q \to \infty$ with $N = \sqrt{3q} + w$ (defining $\alpha_\pm \equiv 5 \pm 3\sqrt{3}$, so $\alpha_- \approx -0.196152$, $\alpha_+ \approx 10.196152$):
- **Taub-NUT-dS ($\overline{B^4}$):** $N_s = \sqrt{3q} - \frac{3i}{1+\alpha} + O(q^{-1/2})$, giving
  $$W_{\rm NUT}(\alpha) = \frac{6(1+2\alpha)}{(1+\alpha)^2} = 6\left(2 e^{-3\beta_+} - e^{-6\beta_+}\right).$$
  This achieves its unique global maximum $W_{\rm NUT}(0) = 6$, vanishes at $\alpha = -1/2$ ($\beta_+ = -\frac{1}{3}\ln 2 \approx -0.231049$), diverges to $-\infty$ as $-6/(1+\alpha)^2$ when $\alpha \to -1^+$, and decays as $12/\alpha \to 0^+$ when $\alpha \to +\infty$.
- **Taub-Bolt-dS ($\mathbb{C}\mathrm{P}^2 \setminus B^4$):** Writing $u = w + i$, the $O(q^0)$ saddle equation is $(1+\alpha)^2 u^2 = -\alpha^2 + 10\alpha + 2$, and substituting into the $O(q^0)$ action gives
  $$S_0(\alpha, u) = \frac{i(2\alpha^2 - 32\alpha - 34) + 2 u(-\alpha^2 + 10\alpha + 2)}{9(1+\alpha)}.$$
  Hence the exact asymptotic weight $W_{\rm Bolt}(\alpha) = -\mathrm{Im}\,S_0$ on the two branches $f_\pm$ ($\mathrm{Im}(N) = -1 \pm \sqrt{\alpha^2 - 10\alpha - 2}/(1+\alpha)$ outside $[\alpha_-,\alpha_+]$) is:
  $$W_{\rm Bolt}(\alpha; f_\pm) = \begin{cases} \dfrac{34 - 2\alpha}{9}, & \alpha \in [\alpha_-, \alpha_+], \\[8pt] \dfrac{34 - 2\alpha}{9} \pm \dfrac{2(\alpha^2 - 10\alpha - 2)^{3/2}}{9(1+\alpha)^2}, & \alpha \in (-1,\alpha_-) \cup (\alpha_+,\infty). \end{cases}$$
  This corrects a printed sign typo in Eq. `(Boltonshellaction)` of arXiv:1904.11602, which printed $9(1+\alpha)\,\mathrm{Im}\,S_0 = +27 + f_\pm[9(1+4\alpha) + (1+\alpha)^2 f_\pm(3+f_\pm)]$. Verbatim SymPy expansion of `S0bolt` with $N_\pm = \sqrt{3q} + i f_\pm = \sqrt{3p/(1+\alpha)} + i f_\pm$ (i.e. $u = i(f_\pm+1)$) confirms that the term $9(1+4\alpha)$ is **correct**, while the constant term is **`-27`** rather than **`+27`** (diff $= -54$ vs. printed, shifting $W(\alpha=0, f=-1)$ by $54/9 = 6$ from $-20/9$ to $+34/9$; verified in `reproduce_summary.py`), while reproducing arXiv:1904.11602's own plot and exact transition points:
  - Maximum on $[\alpha_-,\alpha_+]$ at $\alpha = \alpha_-$: $W_{\rm Bolt}(\alpha_-) = (8+2\sqrt{3})/3 \approx 3.8213672$.
  - Crossing $W_{\rm Bolt} = W_{\rm NUT}$ at $\alpha = 2$ (both $= 10/3$) and $W_{\rm Bolt}(f_-) = W_{\rm NUT}$ at $\alpha = 2(3+\sqrt{10}) \approx 12.324555$ (both $\approx 0.866756$).
  - Asymptotics: as $\alpha \to -1^+$, $W_{\rm Bolt}(f_\pm) \sim \pm 6/(1+\alpha)^2$; as $\alpha \to +\infty$, $W_{\rm Bolt}(f_+) \sim +15/\alpha$ and $W_{\rm Bolt}(f_-) \sim -\frac{4}{9}\alpha$.

### 2.2 Picard–Lefschetz thimble selection and global bound

For convergence of $\int dN\,e^{i S_{\rm Bolt}(N)}$ as $\mathrm{Re}(N) \to \pm\infty$, note $i S_{\rm Bolt}/(2\pi^2) \sim -i N^3/(3p) + N^2/p$, so along $N = R + i y$, $\mathrm{Re}(i S_{\rm Bolt}) \sim R^2(y+1)/p$; convergence requires $y < -1$. Taking the defining contour $\mathcal{C} = \{R + iy : y = -2\}$ (running between the poles $N = -i$-threshold and $N = -3i$, matching arXiv:2303.08802 Fig. `\ref{fig:bb9Bolt}`), we solve the exact degree-7 saddle equation and trace both steepest-ascent branches $\mathcal{K}_s$ of $h = \mathrm{Re}(i S_{\rm Bolt})$ (`b9_pure_lambda.py`):

- For **$\alpha \in (-1, \alpha_S(q))$**, the divergent $f_+$ saddle has **0 crossings** with $\mathcal{C}$ and is dropped by the Stokes transition; only $f_-$ contributes (1 crossing). The Stokes curve $\alpha_S(q)$ where $\mathrm{Re}\,S_{\rm Bolt}(f_+) = \mathrm{Re}\,S_{\rm Bolt}(f_-)$ reproduces arXiv:2303.08802's $p \approx 7.8$ at $q=12$ and converges to $\alpha_-$ as $q \to \infty$:
  - $q = 12$: $\alpha_S = -0.3499$ ($p = 7.801$);
  - $q = 30$: $\alpha_S = -0.2721$;
  - $q = 100$: $\alpha_S = -0.2230$;
  - $q = 300$: $\alpha_S = -0.2067$;
  - $q = 1000$: $\alpha_S = -0.2000$ (cf. $\alpha_- = -0.19615$).
- For **$\alpha > \alpha_+ = 5 + 3\sqrt{3}$** (tested at $\alpha = 12, 20, 50$ for $q = 12, 50, 200, 1000$), $\mathcal{C}$ **also** drops $f_+$ (0 crossings) and keeps only $f_-$ (1 crossing).
- **Global bound:** Across all $\alpha \in (-1,\infty)$, the Stokes-selected Bolt weight satisfies
  $$W_{\rm Bolt}^{\rm PL}(\alpha) \le \frac{8+2\sqrt{3}}{3} \approx 3.8213672 < 6 = W_{\rm NUT}(0),$$
  and goes to $-\infty$ at both $\alpha \to -1^+$ and $\alpha \to +\infty$. (Even if $f_+$ were retained for $\alpha > \alpha_+$, $W_{\rm Bolt}(\alpha; f_+) \le (8-2\sqrt{3})/3 \approx 1.512 < 6$ everywhere.) Note: we restrict to the single defining contour $\mathrm{Im}(N) = -2$; alternative contours that retain $f_+$ for $\alpha < \alpha_-$ yield non-normalizable growth $\sim e^{+24\pi^2/(V(1+\alpha)^2)}$ as $\alpha\to -1^+$.

### 2.3 Smooth triaxial $\mathbb{C}\mathrm{P}^2 \setminus B^4$ Taub-Bolt-dS instantons

For $\mathbb{C}\mathrm{P}^2 \setminus B^4$ with proper Euclidean time $s$ ($ds_E^2 = ds^2 + \frac{1}{4}[L_1^2\sigma_1^2 + L_2^2\sigma_2^2 + r^2\sigma_3^2]$, $L_1 = L e^{+\sqrt{3}\beta_-/2}$, $L_2 = L e^{-\sqrt{3}\beta_-/2}$, $r(s) = s + O(s^3)$, $L(0) = L_0 \neq 0$), the exact 3-curvature potential is
$$-\frac{1}{2}L^2 r R^{(3)} = 4\frac{L^2}{r}\sinh^2(\sqrt{3}\beta_-) - 4r\cosh(\sqrt{3}\beta_-) + \frac{r^3}{L^2}$$
(verified symbolically in `reproduce_summary.py`; the $L^2/r$ prefactor is crucial). Expanding $\sinh^2(\sqrt{3}\beta_-) = 3\beta_-^2 + O(\beta_-^4)$, the linearized $\beta_-$ equation near $s = 0$ is
$$s^2\beta_-'' + s\beta_-' - 16\beta_- = O(s^2\beta_-),$$
whose indicial equation $\frac{3}{2}(k^2 - 16) = 0$ has roots $k = \pm 4$. Setting the regular mode $\beta_-(s) = C s^4 + b_6 s^6 + b_8 s^8 + O(s^{10})$ with $L_1(0) = L_2(0) = L_0$ yields a **$C^\infty$-smooth** triaxial metric at the $S^2$ bolt: because $\sigma_1^2 - \sigma_2^2$ carries phases $e^{\pm 2i\psi} = e^{\pm 4i(\psi/2)}$ and the local polar coordinate transverse to the bolt is $z = s e^{i\psi/2}$, the leading triaxial deformation is proportional to $z^4, \bar{z}^4 \sim s^4 e^{\pm 2i\psi}$, which is smooth! (Moreover, the Bolt boundary term $-L_0^2/2$ in $I_E/(4\pi^2)$ is unaffected because $\beta_-(s) = O(s^4)$ and $\beta_-'(s) = O(s^3)$.)

Exact Taylor expansion of the full coupled Euler–Lagrange equations for $V = V_0 e^{c\phi}$ (derived in `derive_tri_bolt.py`, checked in `reproduce_summary.py`) gives:
$$L_2 = \frac{4 - L_0^2 V_0}{4 L_0}, \quad r_3 = -\frac{2}{3 L_0^2}, \quad \phi_2 = \frac{V_0'}{4}, \quad b_6 = C\,\frac{3 L_0^2 V_0 + 2}{15 L_0^2},$$
$$L_4 = -\frac{3 L_0^4 V_0'^2 - 16 L_0^2 V_0 + 88}{192 L_0^3}, \quad \phi_4 = \frac{V_0'(6 L_0^2 V_0 + 3 c L_0^2 V_0' - 16)}{192 L_0^2},$$
$$r_5 = \frac{6 L_0^4 V_0^2 - 3 L_0^4 V_0'^2 - 96 L_0^2 V_0 + 424}{480 L_0^4}, \quad b_8 = C\,\frac{2 L_0^4 V_0^2 + L_0^4 V_0'^2 - 6 L_0^2 V_0 + 36}{60 L_0^4}.$$

Using `b9_triaxial_bolt.py` (`DOP853`, `rtol=1e-12`, `atol=1e-14`, `s0=1e-3`, achieving Hamiltonian constraint residual `cerr = 1.2e-16` to `2.3e-15`), we construct smooth triaxial Bolt saddles for pure $\Lambda$ ($c=0, V=1$) and slow-roll $c=1/3$ at $b=100$ ($\chi=-0.5$ for $c=1/3$):

| Slice | $b_- = 0.00$ | $b_- = 0.10$ | $b_- = 0.20$ | $b_- = 0.30$ | $b_- = 0.40$ | $b_- = 0.50$ | $W_{\rm NUT}(0,0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pure $\Lambda$, $b_+=0$ | $+3.77778$ | $+3.11491$ | $+0.72911$ | $-4.67439$ | $-15.59086$ | $-36.37404$ | $+6.00000$ |
| $c=1/3$, $b_+=-0.10$ | $+2.21251$ | $+2.15416$ | $+1.87419$ | $+0.47626$ | $-3.63239$ | — | $+4.04119$ |
| $c=1/3$, $b_+=0$ | $+2.46198$ | $+1.90273$ | $-0.15298$ | $-4.94717$ | $-14.89879$ | $-34.30494$ | $+4.04119$ |
| $c=1/3$, $b_+=+0.20$ | $+2.34205$ | $+0.63647$ | $-5.18920$ | $-17.47950$ | $-40.92439$ | — | $+4.04119$ |
| $c=1/3$, $b_+=+0.50$ | $+1.88442$ | $-3.50858$ | $-21.57328$ | $-58.49083$ | $-126.42116$ | — | $+4.04119$ |

Convergence and contour invariance at $(c=1/3, b_+=0, b_-=0.20)$: `s0 = 1e-2, 1e-3, 1e-4` along `E_L` give $W_{\rm Bolt} = -0.1529760102, -0.1529760112, -0.1529760191$, and a deformed contour `E_L_bend` gives $-0.1529760136$ ($|\Delta W| = 2.40\times 10^{-9}$, `cerr = 1.6e-19`). Across every sampled slice, turning on $b_- \neq 0$ (even in $\beta_-$ by symmetry) monotonically lowers $W_{\rm Bolt}$ below its biaxial value and strictly below $W_{\rm NUT}(0,0)$, with transverse curvature sharpening rapidly along the prolate direction ($\approx -5.8, -56, -171, -539$ at $b_+ = -0.10, 0, +0.20, +0.50$, closely paralleling the $\overline{B^4}$ cigar ridge). A global scan over all $(b_+, b_-)$ and a full triaxial Bolt Picard–Lefschetz thimble classification remain open (Sec. 7).

---

## 3. Exact Analytic Slow-Roll Scalar Solution on Complex Taub-NUT-dS$_4$

Extending Maldacena (arXiv:2403.10510, Sec. 4) from global dS$_4$ to complex Taub-NUT-dS$_4$ with $H_*^2 = V_*/3 = 1$, set
$$\Delta(\rho) = (\rho - L)^2\left[1 - (\rho + 3L)(\rho - L)\right], \qquad p(\rho) = 4(\rho^2 - L^2), \qquad q(\rho) = \frac{16 L^2 \Delta(\rho)}{\rho^2 - L^2},$$
with $L = i l$, $l = \frac{1}{2\sqrt{1+\alpha}}$, and $\lim_{\rho\to\infty} p/q = 1+\alpha$. Writing $\phi = \phi_* + \frac{V'_*}{H_*^2}\tilde\varphi(\rho) = \phi_* + 3\frac{V'_*}{V_*}\tilde\varphi(\rho)$, the factor $\Delta(\rho)$ cancels from $\sqrt{g} = \text{const}\cdot L(\rho^2 - L^2)$, giving an exact first integral regular at the NUT $\rho = L$:
$$\frac{d(3\tilde\varphi)}{d\rho} = \frac{3\int_L^\rho (\tilde\rho^2 - L^2)\,d\tilde\rho}{\Delta(\rho)} = \frac{\rho + 2L}{\kappa^2 - (\rho + L)^2}, \qquad \kappa^2 \equiv 1 + 4L^2 = \frac{\alpha}{1+\alpha}.$$
At $\alpha = 0$ ($L = i/2$, $\rho = \frac{1}{2}\sinh\tau$), this equals $\frac{d}{d\tau}\left[\frac{1+i\sinh\tau}{\cosh^2\tau} - \log(1-i\sinh\tau)\right]$ identically (verified symbolically: diff $= 0$).

Integrating from $\rho = L$ to real late time $\rho = r_L \gg 1$ along a contour passing strictly above the poles $\rho_\pm = -L \pm \kappa$, and matching to $\ln(a H_*) = \ln(2 r_L) - \frac{1}{6}\ln(1+\alpha)$ with real boundary value $\phi(r_L) = \phi_r = \phi_* - \frac{V'_*}{V_*}\ln(a_r H_*)$, we obtain the **exact leading slow-roll formula** for all $\alpha \in (-1,\infty)$:
$$\phi_{SP}(\alpha) - \phi_*(a_r, \phi_r) = \frac{V'_*}{V_*}\left[\delta(\alpha) - \frac{i\pi}{2}\right] + O(\epsilon_V^{3/2}),$$
where
$$\delta(\alpha) = -\ln 2 + \frac{1}{6}\ln(1+\alpha) + \begin{cases} \dfrac{\arctan\sqrt{\alpha}}{2\sqrt{\alpha}}, & \alpha > 0, \\[6pt] \dfrac{1}{2}, & \alpha = 0, \\[6pt] \dfrac{\operatorname{arctanh}\sqrt{-\alpha}}{2\sqrt{-\alpha}}, & \alpha \in (-1,0). \end{cases}$$
Two immediate consequences follow:
1. **Exact $\alpha$-independence of $\mathrm{Im}(\phi_{SP})$:** Both $\mathrm{arg}(2L \pm \kappa)$ sum to $\pi$ for $\alpha > 0$ (with real $\frac{l}{\kappa}\ln|2il+\kappa|/|2il-\kappa| = 0$), and equal $\pi/2$ each for $\alpha \in (-1,0)$ (since $\sqrt{|\alpha|/(1+\alpha)} < 2l$ always), giving $\mathrm{Im}(\phi_{SP}) = -\frac{\pi}{2}(V'_*/V_*)$ identically for all $\alpha \in (-1,\infty)$. (For the exponential potential $V = V_0 e^{c\phi}$, the exact complex scaling symmetry $\phi \to \phi + i\theta$, $g_{\mu\nu} \to e^{-ic\theta}g_{\mu\nu}$ extends this $\beta_\pm$-independence of $\mathrm{Im}(\phi_{SP})$ to all orders in $\beta_\pm$!)
2. **Origin of the complex-time singularity crossing in arXiv:1701.05753:** For $\alpha \in (-1,0)$, the pole $\rho_+ = i\left(\sqrt{|\alpha|/(1+\alpha)} - \frac{1}{2\sqrt{1+\alpha}}\right)$ crosses the real Lorentzian axis into the upper half-plane at $\alpha = -1/4$ (while staying strictly below $L = il$), obstructing the standard Euclidean-then-Lorentzian Hawking contour and requiring the Lorentzian–Euclidean–Lorentzian contour.

Direct upper-half-plane contour quadrature agrees with $\delta(\alpha)$ to $\le 6.6\times 10^{-6}$ (pure $r_L^{-2}$ tail at $r_L = 10^4$) across $\alpha \in [-0.95, 50]$ (`b9_biaxial_slowroll.py`, `reproduce_summary.py`).

---

## 4. Nonlinear Biaxial and Triaxial Bianchi IX Slow-Roll Solutions

We solved the full nonlinear complex Einstein–scalar ODEs by shooting (both `scipy` DOP853 and `mpmath` `dps=45` with holomorphic $4\times 4$ complex Newton to eliminate $O(b^3)$ cancellation in $\mathrm{Re}(I_E)$).

### 4.1 Benchmarks and $\mathrm{Im}(S) = 0$ resolution

- **arXiv:1701.05753 isotropic benchmark** ($V = e^{\phi/3}$, $b=100$, $\chi=-0.5$, $b_+=b_-=0$): we obtain $\mathrm{Im}(S) = -79.76984467$ ($W = 4.04118754$, $\phi_{SP} = 0.826069 - 0.554398i$), matching arXiv:1701.05753's reported $-79.769844$ to all 8 reported digits.
- **Note on arXiv:1701.05753 Fig. 1 printed parameters** ($b=10^4, \chi=-2, b_+=1, b_-=1$): evaluating our ODEs in `mpmath` `dps=45` at the exact caption tuple (`phi_SP = 0.942081 - 0.554398i`, `bp'' = -0.926417 + 0.173177i`, `bm'' = -0.00373004 + 0.000697265i`, `tau_f = 2.32705 + 17.9932i`) yields $a = 13335.17 - 24.59i$, $\phi = -1.9542 - 0.00018i$, $\beta_+ = -0.0404 - 0.3363i$, $\beta_- = -0.0583 - 1.0047i$ (`cerr = 7.85e-12`), both along `L_E_L` and `L_E_L_dip`, although $\mathrm{Im}(\beta_\pm'')/\mathrm{Re}(\beta_\pm'') = -0.186932 = \tan(-\frac{1}{3}\cdot 0.554398)$ matches our exact exponential-potential phase relation to 6 digits. Thus our solver is validated against the 8-digit action benchmark and exact symmetry, while the Fig. 1 printed parameter tuple reflects an apparent typo or different sheet/convention in the original caption.
- **Resolution of the $\mathrm{Im}(S) = 0$ crossing:** For $V = e^{c\phi}$ at $b=100, \chi=-0.5$, the biaxial oblate zero crossing of $W$ occurs at $b_+ \approx -0.230$ for $c = 0.10$ ($W = -0.095$ at $b_+ = -0.231$, $g_{\rm NUT} = 0$ at $b_+ = -\frac{1}{3}\ln 2 = -0.231049$) and shifts to $b_+ \approx -0.21$ for $c = 1/3$ ($W = +0.495$ at $-0.20$, $-1.233$ at $-0.231$). This is directly the sign change of $W_{\rm NUT}(\alpha) \propto 1 + 2\alpha$ at $\alpha = -1/2$ and its $D_3$ images.

### 4.2 Exact $O(2)$ quadratic and $D_3$ cubic expansion (`mpmath` `dps = 45`)

Expanding $W(b_+, b_-)/W(0,0) = 1 + c_2(\epsilon_V)\,r^2 + c_3(\epsilon_V)\,r^3\cos(3\theta) + O(r^4)$ ($b_+ = r\cos\theta, b_- = r\sin\theta$) at $b=100, \chi=-0.5$:

| Model | $W(0,0)$ | $c_2(0^\circ/180^\circ)$ | $c_2(30^\circ)$ | $c_2(90^\circ)$ | $c_3(0^\circ/180^\circ)$ | $c_3(60^\circ)$ | Pure-$\Lambda$ |
|---|---:|---:|---:|---:|---:|---:|---|
| $c = 1/3$, $r=0.01$ | $4.0411875$ | $-11.261646$ | $-11.261645$ | $-11.261645$ | $+35.8794$ | $+35.8794$ | $c_2=-9,\; c_3=+27$ |
| $c = 1/3$, $r=0.02$ | $4.0411875$ | $-11.281382$ | — | — | $+35.9056$ | — | $c_2=-9,\; c_3=+27$ |
| $c = 0.10$, $r=0.02$ | $6.0129485$ | $-9.165618$ | $-9.165616$ | $-9.165616$ | $+27.5234$ | — | $c_2=-9,\; c_3=+27$ |

Exact $O(2)$ rotational invariance and $D_3$ $\cos(3\theta)$ symmetry hold to 6+ significant digits. Slow-roll corrections make the isotropic peak strictly *narrower* ($c_2 < -9$), with $(c_2+9)/c^2 \approx -16.6$ ($c=0.1$) and $-20.4$ ($c=1/3$).

### 4.3 Large prolate cigar tail, 2D triaxial ridge sharpening, and plateau check

- **Slow-roll negative minimum on the prolate cigar tail ($b_+ \gg 1$):** For $V = e^{c\phi}$, $b=100, \chi=-0.5$ (`precision_and_bolt_results.json`):
  - $c = 0.10$: $W = +0.5503$ ($b_+=1.0$), $+0.0419$ ($1.8$), $+0.00112$ ($2.6$), $-0.000612$ ($3.0$), $-0.000658$ ($3.5$).
  - $c = 1/3$: $W = +0.1074$ ($b_+=1.0$), $-0.0545$ ($1.4$), $-0.0626$ ($1.8$), $-0.0434$ ($2.2$), $-0.0261$ ($2.6$), $-0.0148$ ($3.0$), $-0.00705$ ($3.5$).
  Unlike pure $\Lambda$ ($W \to 0^+$), nonzero $\epsilon_V$ yields $W - g(b_+)W_0 \propto -\epsilon_V e^{-3b_+/2}$ (ratio between $b_+=2.2, 2.6, 3.0$ is $1.85\approx e^{1.5\times 0.4}$ for $c=1/3$ and $1.81\approx e^{0.6}$ for $c=0.10$; amplitude ratio at $b_+=3.5$ scaled by $V_*$ is $10.95 \approx (1/3)^2/(0.1)^2 = 11.11$). Thus $W$ crosses zero at $b_+^* \simeq \frac{2}{3}\ln(2/(C\epsilon_V))$ ($\approx 1.2$ for $c=1/3$, $\approx 2.8$ for $c=0.1$) and relaxes to $0^-$, exponentially suppressing the large-$b_+$ tail even before applying observational cuts.
- **2D triaxial suppression & cigar-valley narrowing:** At $c=1/3, b=100, \chi=-0.5$, moving away from the three biaxial cigar rays drives $W$ steeply negative: at $\theta = 30^\circ$ and $90^\circ$, $W = +1.778$ ($r=0.20$), $-29.176$ / $-29.170$ ($r=0.50$). Along the transverse slice across the cigar ridge at $b_+ = 0.50$, $W$ drops from $+1.24278$ ($b_-=0$) to $+1.19093$ ($0.01$), $-0.07491$ ($0.05$), and $-4.13982$ ($0.10$)—a transverse curvature $\frac{1}{2}\partial_{b_-}^2 W \approx -519$, already $11.4\times$ steeper than at $b_+=0$ ($-45.5$). (The slight difference between $W(0.5,0) = 1.242779$ in `summary_checks.json` and $1.242806$ in `precision_and_bolt_results.json` is $2.7\times 10^{-5}$, within the float64 $O(b^3\cdot\mathrm{res})$ floor at $b=100$.) The exact $D_3$ symmetry test between $(0.5, 0)$ and $(-0.25, \sqrt{3}/4)$ agrees to $\Delta W = 1.6\times 10^{-4}$ (at the float64 $O(b^3\cdot\text{res})$ floor for $b=100$; in `mpmath` `dps=45` at $r=0.01$, $O(2)$ and $D_3$ agree to $10^{-6}$ relative) in `reproduce_summary.py`.
- **Higgs-like plateau ($V = (1-\phi^2/20^2)^2$):** At $\chi=2.0, b=1000$ (`mpmath` `dps=45`), $W_{\rm iso} = 6.1054351$ (cf. $6/V(\phi_{SP}^R) = 6.107407$, `cerr = 6.1e-13`). At all sampled anisotropic points $(\beta_+,\beta_-) \in \{(0.1,0),(0.3,0),(0.6,0),(-0.2,0),(0.2,0.2)\}$ across $\chi \in \{0.5, 2, 5\}$ and $b \in \{10, 100, 1000\}$, $W$ drops monotonically below $W_{\rm iso}$ (e.g. $\chi=5, b=1000$: $6.703 \to 6.251, 4.334, 2.021, 2.147, -3.858$).
- **Exact $\mathrm{Im}(\phi_{SP})$ constancy verified:** Across $b_+ \in [-0.45, +1.80]$ ($\alpha \in [-0.74, +220]$) at $b=100, \chi=-0.5$, $\mathrm{Im}(\phi_{SP}) = -0.15787$ ($c=0.10$) and $-0.55440$ ($c=1/3$) to all 5 displayed digits. For $c=0.05, 0.10, 1/3$ across $b=50, 500, 5000$, the numerical shift $\mathrm{Re}(\phi_{SP}(b_+) - \phi_{SP}(0))$ matches our analytic $\frac{V'_*}{V_*}(\delta(\alpha)-\delta(0))$ to $< 1\%$ at $c=0.05, 0.10$ and $\sim 6\%$ ($O(c^2)$) at $c=1/3$.
- **Biaxial Taub-Bolt-dS with slow-roll $V = e^{c\phi}$ ($b=100, \chi=-0.5$):** On the Stokes-selected branch, $W_{\rm Bolt}$ stays strictly below $W_{\rm NUT}(0)$ everywhere: for $c=1/3$, $W_{\rm Bolt} = 2.462$ ($b_+=0$, vs $W_{\rm NUT}=4.041$), $2.416$ ($0.1$), $2.235$ ($0.3$), $1.884$ ($0.5$), $0.776$ ($0.8$), $2.469$ ($-0.05$), $2.213$ ($-0.10$), $-0.517$ ($-0.20$), $-8.264$ ($-0.30$); continuing the $f_-$ branch at $b_+=-0.20$ down to $c=0.10$ gives $W_{\rm Bolt}^{f_-} = +0.498$ ($W V_{SP} = +0.495$, matching the pure-$\Lambda$ $f_-$ branch, vs $+7.251$ on the Stokes-excluded $f_+$ branch). At $c=0.10, b_+=0$, $W_{\rm Bolt} = 3.7755$ (vs $34/(9 V_{SP}) = 3.8005$, $\phi_{SP} = -0.0600 - 0.1359i$).

---

## 5. Conditional Probability $P(\mathcal{N} \mid \mathcal{O}_{\rm obs})$ and Inhomogeneous Modes

Let $\Delta\mathcal{N} \equiv \mathcal{N} - \mathcal{N}_0$ so that today $a_{\rm now} H_{\rm now} = e^{\Delta\mathcal{N}}$ (with $|\Omega_k| = 0.003$ at the isotropic threshold $\Delta\mathcal{N}_{\rm iso} = \frac{1}{2}\ln(1/0.003) = 2.9045$, mapped to $\mathcal{N} = 60$). The exact orthonormal 3-Ricci eigenvalues on Bianchi IX with $L_1 L_2 L_3 = e^{3\Delta\mathcal{N}}$ are $R_i = 2 a_{\rm now}^{-2}[x_i^2 - (x_j - x_k)^2]$ ($x_1 = e^{\beta_++\sqrt{3}\beta_-}$, $x_2 = e^{\beta_+-\sqrt{3}\beta_-}$, $x_3 = e^{-2\beta_+}$), defining three observational constraints:
- Spatial curvature: $|\Omega_k| = |U(\beta_+,\beta_-)| e^{-2\Delta\mathcal{N}}/3 \le \Omega_{k,\max} = 0.003$.
- Anisotropic curvature / quadrupole proxy: $Q_{\rm aniso} = \|R_{ij}^{\rm TF}\|/H_{\rm now}^2 \le Q_{\max} = 10^{-5}$.
- No-compact-circle bound: $L_{\min} = \min(L_1,L_2,L_3) \ge c_{\rm top} H_{\rm now}^{-1}$ ($c_{\rm top} = 1$), which cuts out an equilateral triangle in $(\beta_+,\beta_-)$ of area $3\sqrt{3}(\Delta\mathcal{N} - \ln c_{\rm top})^2$.

We evaluate `b9_conditional_prob.py` in log-sum-exp arithmetic under three conditionings—**(A)** curvature + quadrupole + topology, **(B)** curvature + topology, **(C)** curvature only—and two measures—**(M1)** canonical DeWitt measure $d\beta_+\,d\beta_-$ (since $G_{\beta_+\beta_+} = G_{\beta_-\beta_-} = 3\pi^2 a^3$) and **(M2)** exponential squashing measure $d\alpha = 3 e^{3\beta_+} d\beta_+$—combining the isotropic Gaussian peak, the full non-Gaussian NUT tail (evaluated with the leading-order positive `W_nut_biaxial` and $V_{\rm eff} = V_* \exp(2\epsilon_V[\delta(\alpha)-\delta(0)])$, which serves as a **conservative upper bound** relative to Sec. 4.3's negative nonlinear slow-roll prolate tail), and the Stokes-selected biaxial Bolt contribution:

### 5.1 Slopes at $\mathcal{N} = 60$ (CMB-normalized $A_s = 2.1\times 10^{-9}$)

| Model | $V_{60}$ | $A_0 = 24\pi^2/V_{60}$ | $d\ln P_{\rm iso}/d\mathcal{N}$ | $\Delta$ slope (biax M1) | $\Delta$ slope (triax gauss) | Frac. change | $\ln(Z_{\rm tail}/Z_{\rm peak})$ ($\mathcal{N}=60, \Delta\mathcal{N}=7$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `exp_eps2e-3` | $9.950\times 10^{-10}$ | $2.381\times 10^{11}$ | $-9.5048\times 10^8$ | $+2.000\times 10^{-3}$ | $+4.000\times 10^{-3}$ | $+2.10\times 10^{-12}$ | $-6151.23$ |
| `exp_eps1e-4` | $4.974\times 10^{-11}$ | $4.762\times 10^{12}$ | $-9.5229\times 10^8$ | $+1.000\times 10^{-4}$ | $+2.000\times 10^{-4}$ | $+1.05\times 10^{-13}$ | $-123132.19$ |
| `quadratic` | $4.114\times 10^{-9}$ | $5.758\times 10^{10}$ | $-9.3690\times 10^8$ | $+8.197\times 10^{-3}$ | $+1.639\times 10^{-2}$ | $+8.75\times 10^{-12}$ | $-1484.96$ |
| `higgs_plateau` ($v=20$) | $1.611\times 10^{-9}$ | $1.470\times 10^{11}$ | $-9.3561\times 10^8$ | $+3.191\times 10^{-3}$ | $+6.382\times 10^{-3}$ | $+3.41\times 10^{-12}$ | $-3797.92$ |

(For comparison, galaxy/volume weighting $e^{3\mathcal{N}}$ adds only $+3.0$ per e-fold, still $\sim 3\times 10^{-9}$ of $2/A_s$. The table column reports `slopes_at_N60[m]["tail_over_peak_ln_dN7"]` at fixed $\mathcal{N}=60.0$, matching `summary_checks.json`; along the shifted curve $\mathcal{N} = 60 + (\Delta\mathcal{N} - 2.9045) = 64.10$ in `models[m]`, the slightly higher $V_*$ gives $-6051.20, -123031.37, -1390.47, -3703.95$. In all cases $\ln(Z_{\rm tail}/Z_{\rm peak})$ is sensitive to the discrete grid spacing $\Delta\beta_+ \sim 5\times 10^{-4}$ near the $20\sigma_{\beta_+}$ peak cutoff, since the innermost retained grid point dominates; the genuinely non-Gaussian tail $|\beta_+| \ge 0.05$ is suppressed by $\lesssim e^{-10^9}$.)

### 5.2 Sub-threshold anisotropic leakage ($\Delta\mathcal{N} < 2.9045$)

Under **(B)** ($|\Omega_k|\le 0.003$, $L_{\min}\ge 1$, no quadrupole cut), `B_allowed = True` already holds for $\Delta\mathcal{N} \in [0.5, 2.0]$ with negative `max W_NUT` (severely suppressed), while for $\Delta\mathcal{N} \in [2.03, 2.9045)$ prolate cigar geometries with $b_+ \ge \ln(4/0.009) - 2\Delta\mathcal{N} = 6.10 - 2\Delta\mathcal{N}$ open a **positive-weight** sub-threshold band forbidden to isotropic FLRW. For `exp_eps2e-3` (`subthreshold_leakage` in `conditional_prob_results.json`):
- $\Delta\mathcal{N} = 2.00$: $\max W_{\rm NUT} = -37.15$, $\ln(Z/Z_{\rm ref}) = -1.72\times 10^{12}$.
- $\Delta\mathcal{N} = 2.10$: $\max W_{\rm NUT} = +0.0405$, $\ln(Z/Z_{\rm ref}) = -2.36\times 10^{11}$.
- $\Delta\mathcal{N} = 2.50$: $\max W_{\rm NUT} = +0.4506$, $\ln(Z/Z_{\rm ref}) = -2.20\times 10^{11}$.
- $\Delta\mathcal{N} = 2.80$: $\max W_{\rm NUT} = +2.8886$, $\ln(Z/Z_{\rm ref}) = -1.108\times 10^{11}$ (suppressed by $e^{1.108\times 10^{11}}$ vs $\Delta\mathcal{N} = 2.95$, reduced slightly from $1.23\times 10^{11}$ because $V(\phi_*(59.90)) < V_{60}$).
Under **(A)** (adding $Q_{\rm aniso}\le 10^{-5}$), the entire sub-threshold band disappears (allowed only once $\Delta\mathcal{N} \ge 2.9045$ and $Q_{\rm aniso}$ allows the peak).

### 5.3 Exact turnaround threshold on a broad plateau potential

On the CMB-normalized Higgs plateau ($v=20$), $V(\phi_*) \le V_0 = 2.0995\times 10^{-9}$, so $A_{\min} = 24\pi^2/V_0 = 1.1282\times 10^{11}$.
- Under **M1** ($d\beta_+\,d\beta_-$), the topology-allowed area grows only as $3\sqrt{3}(\Delta\mathcal{N})^2$, requiring $\Delta\mathcal{N} \sim \exp(A_{\min}/2) \sim 10^{2.45\times 10^{10}}$ for the tail to match the isotropic peak.
- Under **M2** ($d\alpha = 3 e^{3\beta_+} d\beta_+$) or external volume weighting $e^{3\mathcal{N}}$, the tail reaches $e^{3\Delta\mathcal{N}}$, requiring $\Delta\mathcal{N} \sim A_{\min}/3 \approx 3.76\times 10^{10}$—far inside the eternal-inflation regime (where the semiclassical saddle approximation itself breaks down, as in arXiv:2303.08802 Sec. 4.2 and arXiv:2403.10510 Sec. 6.5).
- For the slow-roll exponential potential, our numerical finding $W < 0$ for large $b_+ > b_+^*(\epsilon_V)$ makes the prolate tail decay even faster.

### 5.4 Linear inhomogeneous super-horizon scalar modes on $S^3$ ($\ell \ge 2$)

Using the Gaussian no-boundary wavefunction of arXiv:2403.10510 Eqs. `(Sfc)`, `(SolLt)` normalized to $\langle \zeta_{\ell n_1 n_2}^2\rangle = \frac{2\pi^2 A_s}{\ell(\ell+1)(\ell+2)}$ (degeneracy $(\ell+1)^2$):
1. Marginalizing over $|\delta Q_\ell| \le Q_{\max}$ for super-horizon modes $2 \le \ell \le \lfloor 0.1 e^{\Delta\mathcal{N}}\rfloor$ gives $\ln P_{\rm marg} = \sum_\ell (\ell+1)^2 \ln\mathrm{erf}(\zeta_{\ell,\max}/\sigma_\ell) \to 0^-$ (with $\zeta_{2,\max}/\sigma_2 \gg 1$ already at $\Delta\mathcal{N}=7$).
2. For $g_{ij} = a^2 e^{2\zeta}\gamma_{ij}$ on unit $S^3$, $R^{(3)} = a^{-2} e^{-2\zeta}(6 - 4\nabla^2\zeta - 2|\nabla\zeta|^2)$, so at linear order $\delta R^{(3)}/R^{(3)}_0 = (\frac{2}{3}\ell(\ell+2) - 2)\zeta$ (vanishing identically for the $\ell=1$ conformal Killing mode; equal to $10/3$ at $\ell=2$). Canceling $R^{(3)}_0 = 6/a^2$ at $\chi=0$ with a single zonal harmonic ($Y_{\ell,0,0}(0) = (\ell+1)/(\sqrt{2}\pi)$) requires $\zeta_\ell = \frac{3\sqrt{2}\pi}{2(\ell(\ell+2)-3)(\ell+1)}$, with Gaussian penalty $-\frac{9\ell(\ell+2)}{8(\ell+1)(\ell(\ell+2)-3)^2 A_s}$. At $\ell=2$, $\zeta_2 = \frac{\sqrt{2}\pi}{10}$, $\zeta_2 Y_{2,0,0}(0) = \frac{3}{10}$ (mildly nonlinear), and the exact penalty is $-\frac{3}{25 A_s} = -\frac{0.12}{A_s} \approx -5.714\times 10^7$ (verified symbolically in `reproduce_summary.py`; smaller than diluting by $\sim 1$ e-fold, $-2/A_s \approx -9.5\times 10^8$, and working only to allow *shorter* inflation, $\Delta\mathcal{N} < 2.90$, never longer).

---

## 6. Convergence and Verification Tables

### 6.1 `mpmath` (`dps = 45`) RK4 convergence — ISO benchmark ($V = e^{\phi/3}, b=100, \chi=-0.5$)

| Steps/unit (`spu`) | $\tau_0$ | $\mathrm{Im}(S)$ | Constraint residual `cerr` |
|---:|---:|---:|---:|
| 15 | $10^{-2}$ | $-79.7679350791973114$ | $2.7\times 10^{-9}$ |
| 30 | $10^{-3}$ | $-79.7697467068642494$ | $1.7\times 10^{-10}$ |
| 60 | $10^{-4}$ | $-79.769838612013781$ | $1.1\times 10^{-11}$ |
| 120 | $10^{-5}$ | $-79.7698443134131387$ | $6.9\times 10^{-13}$ |
| 240 | $10^{-6}$ | $-79.7698446653088622$ | $4.3\times 10^{-14}$ |

(Exact $O(h^4)$ factor-of-16 reduction at each doubling; Richardson limit $-79.7698446888$ matches arXiv:1701.05753's $-79.769844$. Contour invariance `E_L` vs `L_E_L` at `spu=100`: $|\Delta\mathrm{Im}(S)| = 5.75\times 10^{-6}$, `res = 1.1e-24`.)

### 6.2 Pure-$\Lambda$ Taub-Bolt-dS asymptotic convergence ($\alpha = -0.95$)

| $q$ | $W_{\rm Bolt}(f_-)$ | Error vs exact $-2161.0229$ | $W_{\rm Bolt}(f_+)$ | Error vs exact $+2169.0006$ |
|---:|---:|---:|---:|---:|
| $10^5$ | $-1978.2693$ | $+182.7536$ | $+1986.2461$ | $-182.7546$ |
| $10^6$ | $-2140.5188$ | $+20.5040$ | $+2148.4965$ | $-20.5041$ |
| $10^7$ | $-2158.9465$ | $+2.0764$ | $+2166.9242$ | $-2.0764$ |
| $10^8$ | $-2160.8150$ | $+0.2079$ | $+2168.7927$ | $-0.2079$ |

Exact $O(q^{-1})$ convergence to the closed-form formula of Sec. 2.1.

### 6.3 Exact Taub-NUT-dS analytic slow-roll shift vs contour quadrature ($r_L = 10^4$)

At $\alpha \in [-0.95, 50]$, `b9_biaxial_slowroll.py` reproduces $\delta(\alpha)$ to $\le 6.6\times 10^{-6}$ (pure $O(r_L^{-2})$ cutoff error) and $-\mathrm{Im}(3\tilde\varphi) = -1.570791 \approx -\pi/2$ uniformly.

---

## 7. Scope, Limitations, and What Remains Open

**Proven / computed within scope:**
- Biaxial Bianchi IX ($\overline{B^4}$ NUT and Stokes-selected $\mathbb{C}\mathrm{P}^2\setminus B^4$ Bolt) with $\Lambda = \text{const}$ and slow-roll $V(\phi)$ ($V_0 e^{c\phi}$, $\frac{1}{2}m^2\phi^2$, $V_0(1-\phi^2/20^2)^2$);
- Full triaxial Bianchi IX on $\overline{B^4}$ for $V_0 e^{c\phi}$ ($c=0.05, 0.10, 1/3$) and $V_0(1-\phi^2/20^2)^2$ ($v=20$), plus sampled smooth triaxial $\mathbb{C}\mathrm{P}^2\setminus B^4$ Bolt slices with $\beta_-(s) = C s^4 + O(s^6)$ at $b=100$ (pure $\Lambda$ at $b_+=0$; $c=1/3$ at $b_+ \in \{-0.10, 0, +0.20, +0.50\}$);
- Linear Gaussian super-horizon inhomogeneous scalar modes on $S^3$.

**Not settled here (remaining open):**
1. **Fully nonlinear inhomogeneous histories** beyond minisuperspace and linear perturbation theory (e.g., large-amplitude pre-inflationary inhomogeneities, primordial black-hole nucleations, domain walls, Coleman–de Luccia bubbles).
2. **Additional four-manifold topologies** filling $S^3$ beyond $\overline{B^4}$ and $\mathbb{C}\mathrm{P}^2\setminus B^4$ (e.g., $S^2\times S^2 \setminus B^4$, higher-homology fillings, or changing the spatial topology itself—note $T^3$ in arXiv:2605.05317 qualitatively changes the distribution).
3. **Global triaxial Taub-Bolt-dS scan and full triaxial Picard–Lefschetz thimble analysis:** we performed exact thimble classification only for the 1D biaxial pure-$\Lambda$ lapse integral, and constructed triaxial $\mathbb{C}\mathrm{P}^2 \setminus B^4$ Bolts only on sampled slices at $b=100$ (without a global scan over all $(b_+, b_-)$ or a multi-variable triaxial thimble classification; we checked complex-time contour invariance and local branches).
4. **Alternative integration measures / eternal-inflation regulation / KSW allowability:** non-canonical UV/landscape measures or non-perturbative quantum-gravity effects at $V \sim M_p^4$, or enforcing the KSW criterion (note slow-roll Taub-NUT-dS saddles inherit the $O(\epsilon_V)$ imaginary late-time metric terms of arXiv:2403.10510).
5. **Direct numerical shooting at $\mathcal{N} = 60$:** direct ODE shooting reaches $b \le 5000$ ($\mathcal{N} \approx 8.4$), bridged to $\mathcal{N} = 60$ by the exact analytic slow-roll formula of Sec. 3 and scaling symmetry $g_{\mu\nu} = V_0^{-1}\bar g_{\mu\nu}$.

---

## 8. Reproduction Commands

All scripts in `submission/PC-012677/` are self-contained and run on **1 CPU thread**:

```bash
cd submission/PC-012677
# Fast end-to-end check (~95s): SymPy identities, cigar-valley bp=0.5 & D_3,
# scalar shift quadrature, mpmath ISO benchmark, q=12 Stokes point, P(N) slopes
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=../../.tmp/PC-012677 python3 reproduce_summary.py

# Full individual data generators:
python3 b9_pure_lambda.py          # ~94s   -> pure_lambda_results.json
python3 b9_biaxial_slowroll.py     # ~203s  -> biaxial_slowroll_results.json
python3 b9_conditional_prob.py     # ~11s   -> conditional_prob_results.json
python3 b9_triaxial_bolt.py        # ~89s   -> triaxial_bolt_results.json
python3 b9_precision_and_bolt.py   # ~1134s -> precision_and_bolt_results.json
python3 b9_extra_checks.py         # ~254s  -> extra_checks_results.json
python3 b9_triaxial_slowroll.py    # (optional float64 2D scan; ~37m; superseded at high b by mpmath in b9_precision_and_bolt.py)
```

Data files included: `summary_checks.json`, `pure_lambda_results.json`, `biaxial_slowroll_results.json`, `triaxial_slowroll_results.json`, `precision_and_bolt_results.json`, `triaxial_bolt_results.json`, `extra_checks_results.json`, `conditional_prob_results.json`.

---

## 9. Opened Sources

Only papers directly downloaded/opened and read (or explicitly flagged as abstract/metadata-only) are cited:
1. J.-L. Lehners, *Review of the No-Boundary Wave Function*, arXiv:2303.08802v3 (Phys. Rep. 1022, 1–82, 2023) — full TeX read for Secs. 3.2–3.3, 3.6–3.7, 4.2, and 6.
2. J. Maldacena, *Comments on the no boundary wavefunction and slow roll inflation*, arXiv:2403.10510v2 (2024) — full TeX read for Secs. 1–4, 6, and Apps. A–C.
3. V. Godet, *Inflation and topology from the no-boundary state*, arXiv:2605.05317v2 (2026) — full TeX read ($T^3$ topology, distinct from $S^3$).
4. B. Freivogel, A. Fumagalli, and M. Pierratos, *A Pretty Good Measurement in Quantum Cosmology*, arXiv:2612.00161 (2026) — Sec. 1 and Sec. 3.2 read.
5. S. F. Bramberger, S. Farnsworth, and J.-L. Lehners, *The Wavefunction of Anisotropic Inflationary Universes With No-Boundary Conditions*, arXiv:1701.05753 (Phys. Rev. D 95, 083513, 2017) — TeX read for metric convention, Results, and Discussion.
6. J. Diaz Dorronsoro, J. J. Halliwell, J. B. Hartle, T. Hertog, O. Janssen, and Y. Vreys, *Damped perturbations in the no-boundary state*, arXiv:1804.01102 (Phys. Rev. Lett. 121, 081302, 2018) — abstract and structure checked.
7. O. Janssen, J. J. Halliwell, and T. Hertog, *The no-boundary proposal in biaxial Bianchi IX minisuperspace*, arXiv:1904.11602 (Phys. Rev. D 99, 123531, 2019) — TeX read for Secs. 4–7 and App. A1 (Eqs. `Splus`, `fpm`, `Boltonshellaction`).
8. D. D'Alelio and G. Montani, *Quantum Bianchi IX Anisotropies as Inflationary Relics in the Primordial Spectrum*, arXiv:2610.28436 (2026) — abstract checked only (Born–Oppenheimer WKB relics in curvature power spectrum, not NBWF $P(\mathcal{N})$).
9. T. Hertog, O. Janssen, and J. Karlsson, *The Kontsevich-Segal Criterion in the No-Boundary State Constrains Inflation*, arXiv:2305.15440 (Phys. Rev. Lett. 131, 191501, 2023) — arXiv abstract page read.
10. T. Hertog, O. Janssen, and J. Karlsson, *The Kontsevich-Segal Criterion in the No-Boundary State Constrains Anisotropy*, arXiv:2408.02652 (2024) — arXiv abstract page read (KSW excludes a wide range of squashed $S^3$ and $S^1\times S^2$ configurations, including all negative-$R^{(3)}$ squashed $S^3$ boundaries).
11. V. Ivo, Y.-Z. Li, and J. Maldacena, *The no boundary density matrix*, arXiv:2409.14218 (2024) — arXiv abstract page read.
12. S. W. Hawking and J. C. Luttrell, *The Isotropy of the Universe*, Phys. Lett. B 143, 83 (1984), `doi:10.1016/0370-2693(84)90809-8` — citation verified from `2303.08802` bibliography (full paper not opened).
13. I. G. Moss and W. A. Wright, *Wave function of the inflationary universe*, Phys. Rev. D 29, 1067–1075 (1984), `doi:10.1103/PhysRevD.29.1067` — citation metadata verified via Crossref (full paper not opened).
14. W. A. Wright and I. G. Moss, *The Anisotropy of the Universe*, Phys. Lett. B 154, 115–119 (1985), `doi:10.1016/0370-2693(85)90569-6` — citation verified from `2303.08802` bibliography (full paper not opened).
