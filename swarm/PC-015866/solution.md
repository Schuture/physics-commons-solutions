# PC-015866: Subdiffusive Spreading in 3D Disordered Nonlinear Lattices and Validity Domain of $\alpha = 1/(1+d\sigma)$

**Verdict:** `partial` (Part (ii) resolved analytically and numerically across $d=1,2,3$, $\sigma$, $W$, $L$, and packet-radius cutoffs; Part (i) rules out $2/5$ and pushes $\alpha_{\mathrm{eff}}(t)$ clearly below strong chaos $1/4$ in deeply localized 3D weak chaos, but does not yet separate pure $1/7$ from $2/11$ or the log-enhanced weak-chaos prediction $t^{1/7}(\ln t)^{4/7}$ within $t_{\mathrm{DKG}} \le 10^7$.)

---

## 1. Models, Mapping, and Prior Literature

Consider the $d$-dimensional generalized disordered discrete nonlinear Schrödinger (gDNLS) lattice with hopping $J=1$ and uniform random on-site energies $\epsilon_{\mathbf{r}} \in [-W/2, W/2]$:
$$i\dot{\psi}_{\mathbf{r}} = \epsilon_{\mathbf{r}}\psi_{\mathbf{r}} + \beta |\psi_{\mathbf{r}}|^\sigma \psi_{\mathbf{r}} - \sum_{\mathbf{n}\in\mathcal{N}(\mathbf{r})} \psi_{\mathbf{n}},$$
and its generalized disordered Klein–Gordon (gKG) analog (implemented in [dkg_sim.c](file://dkg_sim.c))
$$H_K = \sum_{\mathbf{r}} \left[\frac{p_{\mathbf{r}}^2}{2} + \frac{\tilde{\epsilon}_{\mathbf{r}}}{2}q_{\mathbf{r}}^2 + \frac{|q_{\mathbf{r}}|^{\sigma+2}}{\sigma+2} + \frac{1}{4W}\sum_{\mathbf{n}\in\mathcal{N}(\mathbf{r})}(q_{\mathbf{n}}-q_{\mathbf{r}})^2\right],$$
with $\tilde{\epsilon}_{\mathbf{r}} \in [1/2, 3/2]$ uniformly and fixed boundary conditions. Linearizing gives the Anderson eigenvalue problem with bandwidth $\Delta_D = W + 4d$ ($\Delta_D = W + 12$ in 3D) and normal modes (NMs) $A_{\nu,\mathbf{r}}$ with eigenfrequencies $\lambda_\nu$ (in gKG, squared frequencies $\omega_\nu^2 = 1 + (\lambda_\nu + 2d)/W$ over $\Delta_K = 1 + 4d/W$, since writing $\tilde{\epsilon}_{\mathbf{r}} = 1 + \epsilon_{\mathbf{r}}/W$ gives $\omega_\nu^2 q_{\mathbf{r}} = (1 + 2d/W) q_{\mathbf{r}} + \frac{1}{W}(\epsilon_{\mathbf{r}} q_{\mathbf{r}} - \sum_{\mathbf{n}\in\mathcal{N}(\mathbf{r})} q_{\mathbf{n}})$). For $\sigma=2$ (quartic KG / cubic Kerr DNLS), rotating-wave / slow-modulation mapping (`arXiv:1203.3053`, Eq. `eq:map`) relates parameters by
$$\beta S \approx 3 W H_K,$$
where $S = \sum_{\mathbf{r}} |\psi_{\mathbf{r}}|^2$ is the conserved DNLS norm. All gKG hopping rates scale as $J_K = 1/(2W)$, so the natural hopping time is $t_{\mathrm{hop}} = t_{\mathrm{DKG}}/(2W)$.

The normalized energy (or norm) density is $z_{\mathbf{r}} = h_{\mathbf{r}}/H_K$ (with half of each bond energy assigned to each endpoint; [dkg_sim.c](file://dkg_sim.c) includes the exact outer-boundary bond term $\frac{1}{4W}(q_0^2+q_1^2)$ on all $2d$ faces). We track the centered second moment $m_2(t) = \sum_{\mathbf{r}} |\mathbf{r}-\bar{\mathbf{r}}|^2 z_{\mathbf{r}}$, participation number $P(t) = (\sum_{\mathbf{r}} z_{\mathbf{r}}^2)^{-1}$, compactness $\zeta(t) = P/m_2^{d/2}$, fourth moment $m_4(t)$, kurtosis $\kappa_4 = m_4/m_2^2$, center-site fraction $h_0(t)$, relative energy drift $\Delta E/E_0$, and outer-wall density $\max_{\text{edge}} z_{\mathbf{r}}$.

Candidate 3D $\sigma=2$ spreading exponents in $m_2(t) \sim t^\alpha$:
- **Weak chaos (Flach–Krimer–Skokos, `arXiv:0805.4693`, `1001.2673`):** $\alpha = 1/(1+d\sigma) = 1/7 \approx 0.1429$.
- **Strong chaos (`arXiv:1001.2673`):** $\alpha = 2/(2+d\sigma) = 1/4 = 0.2500$.
- **García-Mata & Shepelyansky (`arXiv:0805.0539`):** $\Delta n \propto t^{d/(3d+2)}$; assuming compact spreading $\Delta n \propto m_2^{d/2}$, $m_2 \propto t^{2/(3d+2)} = t^{2/11} \approx 0.1818$ in 3D.
- **Continuum / kicked-rotor prediction:** $\alpha = 2/5 = 0.4000$ (quoted in the problem statement).

Prior papers directly opened and checked during triage:
- `arXiv:0805.4693` (Flach, Krimer, Skokos, PRL 102, 024101, 2009): defines pair ratio $R_{\nu,\mu_0}$ and argues $\mathcal{W}(x\to 0)\to \mathrm{const}>0$ in 1D.
- `arXiv:1001.2673` (Flach, Chem. Phys. 375, 548, 2010): $d$-dimensional weak $1/(1+d\sigma)$ and strong $2/(2+d\sigma)$ scaling, $\sigma_c=2$, $D_c = 1/(1-\sigma/2)$.
- `arXiv:1001.5171` (Skokos & Flach, PRE 82, 016208, 2010; abstract checked): 1D DKG tunable $\sigma$, confirms weak-chaos law for $\sigma\ge 2$.
- `arXiv:1005.4820` (Krimer & Flach, PRE 82, 046221, 2010): 1D resonance statistics and overlap integral scaling ($\langle I\rangle \sim W^{3.4}$ vs $-W^4\ln W$ for weak $W$).
- `arXiv:1203.3053` (Laptyeva, Bodyfelt, Flach, EPL 98, 60002, 2012): 2D gKG tunable $\sigma$, $\beta S \approx 3WH_K$, $\alpha \simeq 0.234$ at $t=10^6$ relaxing to $0.2055$ at $t=10^8$ ($t_{\mathrm{hop}} = 5\times 10^6$ at $W=10$).
- `arXiv:1908.07594` (Many Manda, Senyange, Skokos, PRE 101, 032206, 2020): 2D DKG/DDNLS confirming weak $1/5$ and strong $1/3$ using `ABA864` / `s11ABC6`; leaves 3D for future work.
- `arXiv:1208.0689` (Blanes, Casas, Farrés, Laskar, Makazaga, Murua, Appl. Numer. Math. 68, 58, 2013): `ABA864` Table 3 coefficients.
- Abstracts checked: `arXiv:0805.0539` (García-Mata & Shepelyansky, PRE 79, 026205, 2009) and `arXiv:1401.1038` (Cherroret et al., PRL 112, 170603, 2014).

Web/arXiv searches through December 2026 found no prior confirmation of 3D weak-chaos $\alpha=1/7$ above $W_c\approx 16.54$ and no closed-form $(d,\sigma,W,n)$ classification of $\mathcal{W}(x\to 0)$ for the pair ratio $R_{\nu,\mu_0}$.

---

## 2. Part (ii): Small-$x$ Asymptotics of $\mathcal{W}(x)$ and When $\mathcal{W}(x\to 0)\to 0$

Let
$$I^{(\sigma)}_{\mu,\nu} = \sum_{\mathbf{r}} A_{\mu,\mathbf{r}} |A_{\nu,\mathbf{r}}|^\sigma A_{\nu,\mathbf{r}}, \qquad R_{\nu,\mu} = \frac{|\lambda_\nu - \lambda_\mu|}{|I^{(\sigma)}_{\mu,\nu}|}, \qquad x = R_{\nu,\mu_0} = \min_{\mu\neq \nu} R_{\nu,\mu},$$
with probability density $\mathcal{W}(x)$ over all eigenstates $\nu$ and disorder realizations (with $\sigma=2$ giving $I_{\mu,\nu,\nu,\nu}$).

### 2.1 Rigorous Theorems

**Theorem 1 (Linear limit).** For $\sigma = 0$, $I^{(0)}_{\mu,\nu} = \sum_{\mathbf{r}} A_{\mu,\mathbf{r}} A_{\nu,\mathbf{r}} = \delta_{\mu\nu} = 0$ for all $\mu\neq \nu$. Hence $R_{\nu,\mu_0} = +\infty$ a.s. and $\mathcal{W}(x) \equiv 0$ identically for all $d, W, L$.

**Theorem 2 (Exact two-site hybridization and $\sigma=2\equiv\sigma=4$ identity).** For the two-site Anderson dimer $H_2 = \begin{pmatrix}\epsilon_1 & -t \\ -t & \epsilon_2\end{pmatrix}$ with $t>0$, $\delta = \epsilon_1 - \epsilon_2$, $\cot(2\theta) = \delta/(2t)$ ($\theta \in (0,\pi/4]$ for $\delta\ge 0$), eigenstates $(\cos\theta, \sin\theta)$ and $(-\sin\theta, \cos\theta)$ satisfy (for any $\sigma > 0$):
$$|\lambda_+ - \lambda_-| = \frac{2t}{\sin(2\theta)}, \qquad |I^{(\sigma)}_{+,-}| = \frac{1}{2}\sin(2\theta)\,|\cos^\sigma\theta - \sin^\sigma\theta|,$$
so
$$R_{+,-}(\theta; t, \sigma) = \frac{4t}{\sin^2(2\theta)\,|\cos^\sigma\theta - \sin^\sigma\theta|} \equiv t\,\hat{R}_\sigma(u), \qquad u = \frac{\delta}{2t}.$$
*Consequences:*
1. **Strict positive lower bound:** $\min_{u\ge 0} \hat{R}_\sigma(u) = \kappa_\sigma > 0$, hence $R_{+,-} \ge \kappa_\sigma t$ strictly. For $\sigma=2$ and $\sigma=4$, $\cos^4\theta - \sin^4\theta = (\cos^2\theta - \sin^2\theta)(\cos^2\theta + \sin^2\theta) = \cos^2\theta - \sin^2\theta$, so **$\hat{R}_4(u) \equiv \hat{R}_2(u)$ identically**, with exact minimum
   $$\kappa_2 = \kappa_4 = \min_{c\in(0,1)} \frac{4}{c(1-c^2)} = 6\sqrt{3} \approx 10.39230 \quad (\text{at } c = \cos(2\theta) = 1/\sqrt{3}).$$
2. **Exact small-$x$ dimer CDF (single-mode self-overlap $q = \mathrm{IPR}_{\sigma/2+1} = \sum_{\mathbf{r}} |A_{\mathbf{r}}|^{\sigma+2}$):** When two localized modes with site amplitudes $\phi_1, \phi_2$ hybridize via weak effective tunneling $t \ll |\delta| \ll W$ and $\delta$ has smooth density $f_\delta(0) = 1/W$ near $0$, $I^{(\sigma)}_{+,-}$ acquires the factor $q$ (strictly exact for single-site modes, leading-order factor for tightly localized modes where the dominant hybridization site carries amplitude $|A_{\mathbf{r}_0}|^{\sigma+2}$ summed over sites giving $q = \langle \mathrm{IPR}_{\sigma/2+1}\rangle$), giving $R_{+,-} \approx \frac{t}{q}\hat{R}_\sigma\!\left(\frac{\delta}{2t}\right)$ and
   $$P(R_{+,-} \le x) = \int \mathbf{1}\!\left(\frac{t}{q}\hat{R}_\sigma(u)\le x\right) f_\delta(2tu)\, 2t\,du \sim \frac{4t}{W} \int_{\hat{R}_\sigma(u)\le qx/t} du.$$
   Changing variables $\delta = 2t\cot(2\theta)$ gives $|d\delta| = \frac{4t}{\sin^2(2\theta)}\,d\theta$, and the condition $R_{+,-} \le x$ becomes $\sin^2(2\theta)(\cos^\sigma\theta - \sin^\sigma\theta) \ge \frac{4t}{qx}$:
   - Integrating $P(R_r \le x)$ over a uniform renewal density in $Y_r = \ln(t_r / (qx))$ (where $dr = \mu^{-1} dY_r$ and $t_r = qx e^{y}$ with $y < 0$ so $4 e^{y} \in (0, 4/\kappa_\sigma)$) yields the **exact renewal integral** by Fubini's theorem:
     $$\int_{-\infty}^{\ln(1/\kappa_\sigma)} dy \int_{\sin^2(2\theta)(\cos^\sigma\theta-\sin^\sigma\theta)\ge 4 e^y} \frac{4 e^y\, d\theta}{\sin^2(2\theta)} = \int_0^{\pi/4} (\cos^\sigma\theta - \sin^\sigma\theta)\,d\theta \equiv K_\sigma.$$
     Retaining the prefactor $q$ from $t_r = qx e^y$, the density $f_\delta(0)=1/W$, and the factor $2$ from both chain directions ($\pm r$) gives, upon differentiating with respect to $x$,
     $$\mathcal{W}_1(x) = \frac{d}{dx}\sum_{r} P(R_r \le x) \sim \frac{4 K_\sigma}{W}\,\langle\mu(\epsilon_0)^{-1}\rangle\,\langle\mathrm{IPR}_{\sigma/2+1}\rangle.$$
   - Exact values of $K_\sigma$: $K_1 = \sqrt{2}-1 \approx 0.414214$, $K_2 = K_4 = 1/2$, $K_3 \approx 0.511845$, $K_6 = 11/24 \approx 0.458333$, $K_{10} = 61/160 = 0.38125$.
   - Exact limits: $K_\sigma = G\sigma + O(\sigma^2) \to 0$ as $\sigma\to 0^+$ (since $\frac{d}{d\sigma}(\cos^\sigma\theta - \sin^\sigma\theta)|_0 = \ln\cot\theta$ and $\int_0^{\pi/4}\ln\cot\theta\,d\theta = G \approx 0.915966$, Catalan's constant), and $K_\sigma \sim \sqrt{\pi/(2\sigma)} \to 0$ as $\sigma\to\infty$ (since $\cos^\sigma\theta \approx e^{-\sigma\theta^2/2}$).
   - *Note on factor of $q$:* Setting $t_r = qx e^y$ multiplies $\int_0^{\pi/4} (\cos^\sigma\theta - \sin^\sigma\theta)\,d\theta$ by $q$ directly: $\frac{d}{dx}\!\left[\frac{2}{W}\cdot qx \cdot 2K_\sigma\right] = \frac{4K_\sigma q}{W}$, with the exact factor of 2 from the two independent chain directions ($\pm r$ from site $\mathbf{r}_0$, while each mode pair is counted once per $\nu$ — giving $2\times (2/W) = 4/W$; verified below to $0.2\text{–}0.9\sigma$ with zero free parameters).
   - *Note on $P(R_{+,-}\le x)$ scaling for fixed $t$:* For fixed $t \ll qx$, the inequality $\sin^2(2\theta)\cos^\sigma\theta \ge 4t/(qx)$ gives $\theta_{\min} \sim \sqrt{t/(qx)}$, so $P(R_{+,-}\le x) \sim \frac{4t}{W}\cdot\frac{1}{2\theta_{\min}} \sim \frac{2\sqrt{x t q}}{W}$ (since $|d\delta| = \frac{4t}{\sin^2(2\theta)}d\theta \sim \frac{t}{\theta^2}d\theta$, integrating to $t/\theta_{\min} \sim \sqrt{xtq}$), confirming $\frac{d}{dx}\int_{-\infty}^\infty \mu^{-1} P(R_r\le x)\,dy$ recovers the exact Fubini constant $\frac{4K_\sigma}{W}\langle\mu^{-1}\rangle q$.

**Theorem 3 (1D finite-chain hard gap vs $d\ge 2$ $2\times 2$ plaquette soft vanishing).**
- **(a) 1D finite chain, fixed BC (any finite $L\ge 2$, $W>0$, $\sigma>0$):** The Hamiltonian $H$ is a real symmetric irreducible tridiagonal matrix with off-diagonal entries $-1\neq 0$. By Sturm sequence / Cauchy interlacing, every eigenvalue $\lambda_\mu$ is strictly simple for every $\boldsymbol{\epsilon} \in [-W/2, W/2]^L$. Since $\min_{\mu\neq\nu}|\lambda_\mu - \lambda_\nu|$ is continuous and strictly positive on the compact hypercube $[-W/2, W/2]^L$, it attains a strictly positive minimum $\Delta_{\min}(L,W) > 0$. By Hölder's inequality and $\|A_\mu\|_2 = \|A_\nu\|_2 = 1$, $|I^{(\sigma)}_{\mu,\nu}| \le \|A_\mu\|_2 \|A_\nu\|_{2(\sigma+1)}^{\sigma+1} \le 1$. Therefore $R_{\nu,\mu_0} \ge \Delta_{\min}(L,W) > 0$ identically, so **$\mathcal{W}(x) \equiv 0$ on $[0, \Delta_{\min}(L,W))$** (exact hard gap).
- **(b) $d\ge 2$ finite lattice containing a $2\times 2$ plaquette (fixed or periodic BC, $W>0$, $\sigma>0$):** Unlike 1D chains, a $2\times 2$ plaquette with on-site energies $\epsilon_1,\epsilon_4$ (opposite corners) and $\epsilon_2,\epsilon_3$ (other opposite corners) admits a **codimension-2 degeneracy manifold**. Changing coordinates to $a=(\epsilon_1+\epsilon_4)/2$, $x_1=\epsilon_1-\epsilon_4$, $s=(\epsilon_2-\epsilon_3)/2$, $d=(\epsilon_2+\epsilon_3)/2 - a$ (Jacobian $|J|=2$) and rotating to symmetric/antisymmetric bases $|u_\pm\rangle = (|1\rangle\pm|4\rangle)/\sqrt{2}$, $|v_\pm\rangle = (|2\rangle\pm|3\rangle)/\sqrt{2}$ yields (setting $a=0$ by shift invariance):
  $$H_{2\times 2} = \begin{pmatrix} 0 & x_1/2 & -2 & 0 \\ x_1/2 & 0 & 0 & 0 \\ -2 & 0 & d & s \\ 0 & 0 & s & d \end{pmatrix}.$$
  On $\{x_1 = 0, d = 0\}$, the antisymmetric state $|u_-\rangle$ and $|w_0\rangle = (s|u_+\rangle + 2|v_-\rangle)/\sqrt{s^2+4}$ are exactly degenerate at energy $0$. Perturbing in $(x_1, d)$ yields a $2\times 2$ effective block with
  $$t_{\mathrm{eff}} = \frac{s x_1}{2\sqrt{s^2+4}}, \qquad \delta_{\mathrm{eff}} = \frac{4d}{s^2+4}.$$
  At fixed $s = O(1)$, both $t_{\mathrm{eff}}$ and $\delta_{\mathrm{eff}}$ vanish linearly in $(x_1, d)$ while $I^{(\sigma)}_{+,-}(\theta, s)$ stays $O(1)$, giving area $\propto x^2$ in $(x_1, d)$ and hence $\mathcal{W}(x) \propto x$. Crucially, the Jacobian $\frac{\partial(x_1,d)}{\partial(t_{\mathrm{eff}},\delta_{\mathrm{eff}})} = \frac{(s^2+4)^{3/2}}{2|s|}$ diverges as $1/|s|$ as $s\to 0$, cut off at $|s_{\min}| \sim x/W$ where $|x_1| \sim W$ (equivalently on the swapped branch $x_1\leftrightarrow 2s$, where $s=0, d=0$ also lies on the degeneracy manifold!). Integrating over $s$ yields the **soft vanishing law with no hard gap**:
  $$\mathcal{W}_{2\times 2}(x) \sim c(W,\sigma)\, x \ln(W/x) \xrightarrow{x\to 0^+} 0.$$
  (This mechanism embeds into any finite $d\ge 2$ lattice with $L\ge 2$ by making all other sites off-resonant within $[-W/2, W/2]$, so finite $d\ge 2$ lattices have no hard gap; however, $\mathcal{W}(x)\to 0$ as $x\to 0^+$ for fixed finite $L$.)

### 2.2 Asymptotic Theory (Thermodynamic Limit $L\to\infty$, Packet Density $n\to 0$)

For $d=1$ and $W > 2e$ (leading-order forward-scattering locator expansion), $\ln|t_r| = -\sum_{k=1}^{r-1} \ln|\epsilon_0 - \epsilon_k|$ is a random walk with positive drift
$$\mu(\epsilon_0) = \frac{1}{W}\left[\left(\frac{W}{2}+\epsilon_0\right)\ln\left(\frac{W}{2}+\epsilon_0\right) + \left(\frac{W}{2}-\epsilon_0\right)\ln\left(\frac{W}{2}-\epsilon_0\right) - W\right] > 0.$$
By Blackwell's renewal theorem, the renewal points $Y_r = \ln(t_r/(qx))$ achieve uniform density $\mu(\epsilon_0)^{-1}$ as $x\to 0^+$, yielding the **zero-free-parameter 1D plateau** (with log-periodic $r$-shell oscillations of period $\ln W$ at large $W$):
$$\mathcal{W}_{d=1}(x\to 0^+) \longrightarrow C_1(W,\sigma) = \frac{4 K_\sigma}{W}\,\langle \mu(\epsilon_0)^{-1}\rangle\,\langle \mathrm{IPR}_{\sigma/2+1}\rangle > 0.$$
*Correction to naive $1/W^2$ expectation:* In 1D at large $W$, $\langle\mu^{-1}\rangle \sim 1/\ln W$ and $\langle\mathrm{IPR}\rangle \to 1$, so $C_1(W,\sigma) \sim \frac{4K_\sigma}{W\ln W}$ (not $1/W^2$; the weak-$W$ $W^{3.4}$ / $-W^4\ln W$ scaling of `arXiv:1005.4820` pertains to quadruplet/triplet overlap integrals $\langle I\rangle$ within one localization volume, not the pair density $C_1(W,\sigma)$).

In general dimension $d$ in the Anderson-localized phase ($W > W_c(d)$), distant pairs at shell radius $r_*(x) \approx \xi \ln(W/(\kappa_\sigma q x))$ have shell multiplicity $\propto r_*(x)^{d-1} \propto (\ln(1/x))^{d-1}$ (asymptotic/heuristic in $d\ge 2$, since multi-path tunneling gives angle- and energy-dependent $\xi(\hat{\mathbf{n}}, E)$). Thus, in the thermodynamic limit $L\to\infty$ ($n\to 0$):
$$\mathcal{W}_d(x) \sim C_d(W,\sigma)\,\bigl(\ln(1/x)\bigr)^{d-1} \quad (x\to 0^+).$$
- $d=1$: finite positive plateau $C_1(W,\sigma)$.
- $d=2$: **logarithmic divergence** $\mathcal{W}(x)\sim C_2(W,\sigma)\ln(1/x) \to +\infty$.
- $d=3$: **double-log divergence** $\mathcal{W}(x)\sim C_3(W,\sigma)(\ln(1/x))^2 \to +\infty$.

**Implication for weak-chaos spreading exponent (heuristic):** If distant pairs dominate the resonance probability $\mathcal{P}(\beta n^{\sigma/2}) = \int_0^{\beta n^{\sigma/2}} \mathcal{W}(x)\,dx \sim C_d \beta n^{\sigma/2} (\ln(1/n))^{d-1}$, then $d m_2 / dt \propto \mathcal{P}^2 \implies m_2(t) \sim t^{1/(1+d\sigma)} (\ln t)^{2(d-1)/(1+d\sigma)}$. In 3D Kerr ($d=3, \sigma=2$), this predicts
$$m_2(t) \sim t^{1/7}\,(\ln t)^{4/7}, \qquad \alpha_{\mathrm{eff}}(t) = \frac{1}{7} + \frac{4}{7\ln t} \approx \begin{cases} 0.184 & (t=10^6), \\ 0.182 & (t=2\times 10^6), \\ 0.180 & (t=5\times 10^6), \\ 0.178 & (t=10^7). \end{cases}$$
Remarkably, at $t\in [10^6, 10^7]$, $t^{1/7}(\ln t)^{4/7}$ has an effective slope virtually identical to García-Mata & Shepelyansky's $2/11 = 0.1818$!

### 2.3 Complete Classification Table: When Does $\mathcal{W}(x\to 0)\to 0$?

| Regime ($d$, $\sigma$, $W$, density $n$) | Behavior of $\mathcal{W}(x)$ as $x\to 0^+$ | Status |
|---|---|---|
| $\sigma = 0$ (linear), any $d, W, n$ | $\mathcal{W}(x)\equiv 0$ identically | Rigorous (Thm 1) |
| Finite 1D chain, fixed BC, any $W>0, \sigma>0$ | $\mathcal{W}(x)\equiv 0$ for $x < \Delta_{\min}(L,W)$ (hard gap) | Rigorous (Thm 3a) + ED |
| Finite $d\ge 2$ lattice ($L\ge 2$), any $W>0, \sigma>0$ | $\mathcal{W}(x)\sim c\,x\ln(W/x)\to 0$ (soft, no hard gap) | Analytical (Thm 3b) + IS/ED |
| $L\to\infty$ ($n\to 0$), fixed $\sigma>0$, $W > W_c(d)$ | $C_1>0$ ($d=1$); $C_d(\ln(1/x))^{d-1}\to\infty$ ($d\ge 2$) | Analytic ($d=1$) + ED ($d=1,2,3$) |
| Extreme $\sigma\to 0^+$ or $\sigma\to\infty$ (fixed $W$) | $C_d\to 0$ ($\propto G\sigma$ as $\sigma\to 0^+$; $\propto \sigma^{-1/2}\langle\mathrm{IPR}_{\sigma/2+1}\rangle$ as $\sigma\to\infty$) | Rigorous $K_\sigma$ + ED |
| $W\to\infty$ (fixed $\sigma>0$) | $C_d\to 0$ ($\sim K_\sigma/(W(\ln W)^d)$) | Analytic ($d=1$) + ED |
| $d=1$, $W\to 0^+$ (scaling $C_1\sim K_\sigma W^{-1}\xi^{1-\sigma/2}\sim K_\sigma W^{\sigma-3}$) | Diverges for $\sigma<3$, **vanishes for $\sigma>3$** | Heuristic + ED turnover |
| $d=2$, $W\to 0^+$ (scaling $\sim K_\sigma W^{-1}\xi^{2-\sigma}$) | Critical $\sigma = 2$ (vanishes for $\sigma>2$) | Heuristic scaling |
| $d=3$, $W\to W_c^+$ (multifractal $\xi^{3 - D_{\sigma/2+1}\sigma/2}/W_c$) | Diverges for $\sigma=2$ ($D_2\approx 1.3$); vanishes for $\sigma > 6/D_{\sigma/2+1}$ | Heuristic scaling |
| Clean limit $W=0$ | Plane-wave selection rules give $R_{\nu,\mu}=O(L)\to\infty$ | Standard |
| Finite packet radius $r_{\mathrm{cut}}=L_p$ (fixed $n>0$) | Pair $\mathcal{W}\to 0$ below $x_{\min}(L_p)\sim \kappa_\sigma e^{-L_p/\xi}$; **local triplets stay flat $>0$** | ED ($d=3, W=25$) |

### 2.4 Numerical Verification of Part (ii)

All data below are generated verbatim by [part2_resonance_ed.py](file://part2_resonance_ed.py) $\to$ [part2_summary.json](file://part2_summary.json) (281.7 s) and [part2_plaquette_is.py](file://part2_plaquette_is.py) $\to$ [plaquette_is.json](file://plaquette_is.json) (19 s).

**Exact 2-site constants:** $K_{0.05}=0.043404$, $K_{0.5}=0.290466$, $K_1=0.414214$, $K_2=K_4=0.500000$, $K_3=0.511845$, $K_6=0.458333$, $K_{10}=0.381250$, $K_{50}=0.176361$; $\kappa_2 = \kappa_4 = 10.39230 = 6\sqrt{3}$.

**1D Blackwell renewal + $\mathrm{IPR}_{\sigma/2+1}$ law (pooled $x\in[10^{-3}, 10^{-1})$, $L=150$, 400 realizations):**

| $\sigma$ | $K_\sigma$ | $W=40$ ($\langle\mu^{-1}\rangle=0.4600$): obs / pred (ratio) | $W=20$ ($\langle\mu^{-1}\rangle=0.6782$): obs / pred (ratio) |
|---:|---:|---|---|
| 0.5 | 0.2905 | $1.13\pm0.14\times 10^{-2}$ / $1.26\times 10^{-2}$ (`0.895`) | $4.23\pm0.27\times 10^{-2}$ / $3.52\times 10^{-2}$ (`1.199`) |
| 1.0 | 0.4142 | $1.63\pm0.17\times 10^{-2}$ / $1.72\times 10^{-2}$ (`0.948`) | $5.35\pm0.30\times 10^{-2}$ / $4.62\times 10^{-2}$ (`1.159`) |
| 2.0 | 0.5000 | $1.92\pm0.18\times 10^{-2}$ / $1.95\times 10^{-2}$ (`0.982`) | $5.57\pm0.31\times 10^{-2}$ / $4.92\times 10^{-2}$ (`1.132`) |
| 4.0 | 0.5000 | $1.75\pm0.17\times 10^{-2}$ / $1.79\times 10^{-2}$ (`0.976`) | $4.68\pm0.28\times 10^{-2}$ / $4.14\times 10^{-2}$ (`1.131`) |
| 6.0 | 0.4583 | $1.48\pm0.16\times 10^{-2}$ / $1.55\times 10^{-2}$ (`0.959`) | $4.04\pm0.26\times 10^{-2}$ / $3.34\times 10^{-2}$ (`1.209`) |
| 10.0 | 0.3813 | $0.99\pm0.13\times 10^{-2}$ / $1.17\times 10^{-2}$ (`0.850`) | $2.81\pm0.22\times 10^{-2}$ / $2.29\times 10^{-2}$ (`1.228`) |

The ~15% uniform upward offset at $W=20$ reflects subleading multi-step locator corrections beyond the single-path product; at $W=40$ the zero-free-parameter formula agrees within $0.2\text{–}1.2\sigma$ across all $\sigma$. In `1d_W40_sigma`, the $r=2$ and $r=3$ shell cutoffs sit at $\kappa_2/W = 0.260$ and $\kappa_2/W^2 = 6.50\times 10^{-3}$; the observed dip in $[3\times 10^{-3}, 10^{-2})$ (`0.00952`, 4 counts) vs $[10^{-2}, 3\times 10^{-2})$ (`0.02167`, 26 counts) is consistent with that shell edge within counting noise (large statistics average across shells).

**2D ($W=30, L=24, 30$ real.) and 3D ($W=50, L=10, 20$ real.) $\sigma$-law ratios vs $K_\sigma \langle\mathrm{IPR}_{\sigma/2+1}\rangle$ (normalized to $\sigma=2$):**
- 2D $\sigma=0.5, 1, 2, 4, 6, 10$: observed `0.946, 1.060, 1.000, 0.752, 0.554, 0.381` vs predicted `0.824, 1.019, 1.000, 0.755, 0.565, 0.348`.
- 3D $\sigma=0.5, 1, 2, 4, 6, 10$: observed `0.946, 1.068, 1.000, 0.764, 0.589, 0.371` vs predicted `0.837, 1.027, 1.000, 0.751, 0.561, 0.345`.
(Notice $\sigma=4/\sigma=2$ confirms $K_4=K_2$ and the exact $\mathrm{IPR}_3/\mathrm{IPR}_2$ factor to $<1.5\%$ in all three dimensions: 1D $W=20$: `0.840` vs `0.841`; 2D $W=30$: `0.752` vs `0.755`; 3D $W=50$: `0.764` vs `0.751`.)

**$L$-convergence and $(\ln(1/x))^{d-1}$ divergence ($d=1,2,3$, $\sigma=2$):**
- **1D $W=10$:** Flat plateau across 3 decades: $L=80$ gives `0.179(1), 0.125(2), 0.107(6), 0.088(14), 0.118(66), 0.093(149), 0.107(601)`; $L=160$ gives `0.179(1), 0.188(3), 0.125(7), 0.094(15), 0.125(70), 0.116(186), 0.107(599)` across $[3\times 10^{-5}, 10^{-1})$.
- **2D $W=30, L=32$** ($L=12,18,24,32$ converged for $x\gtrsim 10^{-3}$): $\mathcal{W}(x)$ rises `0.307±0.016, 0.430±0.036, 0.436±0.062, 0.488±0.122, 0.610±0.231, 1.526±0.682` across $x_{\mathrm{geom}} = 5.48\times 10^{-2} \to 1.73\times 10^{-4}$; $\mathcal{W}/\ln(W/(\kappa_2 x))$ stays flat at `0.077, 0.084, 0.070, 0.066, 0.071` (`0.157±0.070` at 5 counts).
- **3D $W=60, L=14$** ($L=6,8,10,12,14$ converging cleanly; $\langle\mathrm{PN}\rangle=1.88$): $\mathcal{W}(x)$ climbs `0.605±0.023, 0.841±0.051, 1.293±0.106, 1.336±0.201, 1.649±0.378, 2.126±0.803` (`0.868` at 1 count in $[3\times 10^{-5}, 10^{-4})$) across $x_{\mathrm{geom}} = 5.48\times 10^{-2} \to 1.73\times 10^{-4}$; $\mathcal{W}/(\ln(W/(\kappa_2 x)))^2$ stays flat at `0.0279, 0.0249, 0.0267, 0.0203, 0.0192, 0.0196`.

**Hard gap vs $2\times 2$ plaquette soft vanishing ($W=4, \sigma=2$):**
- 1D $L=3$ fixed BC ($150{,}000$ modes): `min_x = 2.6047`, zero counts below $1.0$.
- $2\times 2$ plaquette direct ED ($8{,}000{,}000$ modes): `min_x = 3.1924e-3`, 12 counts in $[3\times 10^{-3}, 10^{-2})$, 41 in $[10^{-2}, 3\times 10^{-2})$.
- Unbiased importance sampling of the $2\times 2$ plaquette degeneracy manifold (`part2_plaquette_is.py`, corrected $|J|=2$, $4\times 10^5$ samples/bin covering the full $(|x_1|,|s|)\in[10^{-9},W]\times[10^{-9},W/2]$):

| Bin $[x_{\mathrm{lo}}, x_{\mathrm{hi}}]$ | Count | $\mathcal{W}(x)$ | $\mathcal{W}(x)/x$ | $\mathcal{W}(x)/(x\ln(W/x))$ |
|---|---:|---:|---:|---:|
| $[10^{-2}, 3\times 10^{-2}]$ | 217 | $(3.10\pm 0.77)\times 10^{-4}$ | `1.79e-2` | `3.29e-3` |
| $[3\times 10^{-3}, 9\times 10^{-3}]$ | 229 | $(1.07\pm 0.26)\times 10^{-4}$ | `2.06e-2` | `3.09e-3` |
| $[10^{-3}, 3\times 10^{-3}]$ | 217 | $(4.57\pm 1.60)\times 10^{-5}$ | `2.64e-2` | `3.40e-3` |
| $[3\times 10^{-4}, 9\times 10^{-4}]$ | 210 | $(1.41\pm 0.48)\times 10^{-5}$ | `2.70e-2` | `3.02e-3` |
| $[10^{-4}, 3\times 10^{-4}]$ | 226 | $(5.18\pm 1.28)\times 10^{-6}$ | `2.99e-2` | `2.98e-3` |
| $[3\times 10^{-5}, 9\times 10^{-5}]$ | 219 | $(1.62\pm 0.54)\times 10^{-6}$ | `3.11e-2` | `2.76e-3` |
| $[10^{-5}, 3\times 10^{-5}]$ | 221 | $(7.61\pm 3.30)\times 10^{-7}$ | `4.39e-2` | `3.56e-3` |

On $[10^{-2}, 3\times 10^{-2})$, the corrected IS density $(3.10\pm 0.77)\times 10^{-4}$ matches direct 8M-mode ED $(2.56\pm 0.40)\times 10^{-4}$ within $0.6\sigma$. $\mathcal{W}(x)/x$ increases monotonically by $2.45\times$ over 3 decades while $\mathcal{W}(x)/(x\ln(W/x))$ stays constant in $[2.76, 3.56]\times 10^{-3}$.

**1D weak-$W$ turnover ($\sigma=2$ vs $\sigma=6, 10$, pooled $[10^{-3}, 10^{-1})$):**
`W40_L120`: $\sigma=2: 0.0210$, $\sigma=6: 0.0175$, $\sigma=10: 0.0122$.
`W15_L120`: `0.0651, 0.0387, 0.0225`.
`W10_L120`: `0.1103, 0.0528, 0.0250`.
`W4_L400`:  `0.2357, 0.0455, 0.0118`.
`W2_L500` ($\langle\mathrm{PN}\rangle=16.8$): `0.3758, 0.0040 (3 cnt), 0.0000 (0 cnt)`.
Note $W\cdot C_1(W,2) = 0.752, 0.943, 1.103, 0.976, 0.842$ for $W=2,4,10,15,40$ (consistent with $W^{-1}$), while $\sigma=6$ drops by $0.089\times$ from $W=4$ to $W=2$ (predicted $(1/2)^{6-3} = 0.125$).

**3D $W=25$ packet-radius cutoff & local pair vs local triplet ($L=8$, $K=10$ top overlapping partners, $10{,}000$ modes):**
- `pair_loc` (`min_x = 3.23e-3`): `0.00(0), 0.00(0), 0.143(10), 0.355(71), 0.646(452), 0.679(1358), 0.388(2713)` across $[3\times 10^{-4}, 1.0)$.
- `triplet_loc` (`min_x = 1.54e-4`): `0.714(5), 0.850(17), 0.643(45), 0.690(138), 0.646(452), 0.519(1037), 0.318(2225)` across the same bins!
- Packet-radius cutoff `r_cut` ($L=10, 16$ real.): restricting pairs to $r\le 2, 3, 4, 5, 6, \infty$ yields `0.0(0)` in $[3\times 10^{-4}, 10^{-3})$ for all cutoffs and progressively builds up the $[10^{-3}, 3\times 10^{-3})$ bin from `0.0625(2)` ($r\le 2,3,4,5$) to `0.125(4)` ($r\le 6$) to `0.250(8)` (unrestricted), confirming that distant pairs generate the thermodynamic small-$x$ density while local triplets remain flat positive down to $x=3\times 10^{-4}$.

---

## 3. Part (i): Long-Time 3D Disordered DKG (and DDNLS Cross-Check)

### 3.1 Verification of 3D Linear Anderson Localization

Shift-invert sparse ED (`eigsh`, $k=40$ around band center $E=0$, where states are most extended; [check_3d_loc.py](file://check_3d_loc.py) $\to$ [loc_3d_summary.json](file://loc_3d_summary.json); reference GOE $\langle r\rangle=0.5307$, Poisson $\langle r\rangle=0.3863$, $W_c\approx 16.54$):

| $W$ | $L=10$: $\langle\mathrm{PN}\rangle$ / $\mathrm{PN}/N$ / $\langle r\rangle$ | $L=14$: $\langle\mathrm{PN}\rangle$ / $\mathrm{PN}/N$ / $\langle m_2\rangle$ / $d=\Delta_D/\langle\mathrm{PN}\rangle$ / $\langle r\rangle$ |
|---:|---|---|
| 12 | 84.91 / 0.0849 / 0.500 | 180.30 / 0.0657 / 41.41 / 0.13 / 0.510 |
| 16 | 36.92 / 0.0369 / 0.487 | 61.37 / 0.0224 / 32.76 / 0.46 / 0.528 |
| 18 | 25.16 / 0.0252 / 0.514 | 40.47 / 0.0148 / 28.08 / 0.74 / 0.512 ($L=18$: 55.15 / 0.0095 / 0.493) |
| 20 | 18.21 / 0.0182 / 0.420 | 19.86 / 0.0072 / 20.30 / 1.61 / 0.448 ($L=18$: 27.87 / 0.0048 / 0.450) |
| 22 | 13.43 / 0.0134 / 0.461 | 13.45 / 0.0049 / 16.07 / 2.53 / 0.473 |
| 25 | 7.87 / 0.0079 / 0.454 | 9.44 / 0.0034 / 10.75 / 3.92 / 0.454 |
| **30** | 4.44 / 0.0044 / 0.368 | **5.31 / 0.0019 / 4.90 / 7.91 / 0.416** |
| **35** | 3.17 / 0.0032 / 0.412 | **4.16 / 0.0015 / 3.58 / 11.30 / 0.408** |
| **40** | 2.76 / 0.0028 / 0.378 | **3.23 / 0.0012 / 2.34 / 16.11 / 0.382** |

All production runs sit at $W = 30, 35, 40 \gg W_c \approx 16.54$, with Poisson-like level spacing ratios $\langle r\rangle \approx 0.38\text{–}0.42$ and tiny localized modes ($\langle m_2\rangle = 2.3\text{–}4.9$, $\mathrm{PN}/N \le 0.0019$). Single-site linear DKG controls to $t=10^6$ ($n=2$ each) confirm localization:
- `lin_W30`: $m_2(10^6)=7.37$, $h_0=0.321$, $\alpha[3.2\times 10^5, 10^6] = -0.070\pm 0.127$.
- `lin_W35`: $m_2(10^6)=2.17$, $h_0=0.388$, $\alpha[10^5, 10^6] = 0.116\pm 0.045$.
- `lin_W25`: $m_2(10^6)=22.68$, $h_0=0.055$, $\alpha[10^5, 10^6] = 0.062\pm 0.013$.

**Weak-chaos regime verification:** With $\beta_{\mathrm{eff}} \approx 3 W h$ and late-time dilution $P \sim 160\text{–}500$, the effective nonlinearity per mode at late times is $\beta_{\mathrm{eff}} / P$:
- $W=30, h=0.30$: $\beta_{\mathrm{eff}} = 27 < \Delta_D = 42$; late-time $\beta_{\mathrm{eff}}/P \approx 0.066 \ll d = 7.91$.
- $W=35, h=0.35$: $\beta_{\mathrm{eff}} = 36.8 < \Delta_D = 47$; late-time $\beta_{\mathrm{eff}}/P \approx 0.076 \ll d = 11.30$.
- $W=40, h=0.30$: $\beta_{\mathrm{eff}} = 36 < \Delta_D = 52$; late-time $\beta_{\mathrm{eff}}/P \approx 0.15\text{–}0.22 \ll d = 16.11$.
(At $t=0$, single-site excitation sets $\tilde{\epsilon}_{\mathrm{center}}=1.0$ and $p_{\mathrm{center}}(0)=\sqrt{2h}$, $q=0$, matching standard DKG convention; `W30_h150` verifies the self-trapping threshold above which $m_2$ stays frozen at $0.12$ with $h_0=0.958$.)

### 3.2 Integrators, Validation, and Convergence

- **DKG simulator ([dkg_sim.c](file://dkg_sim.c)):** Harmonic-plus-perturbation symplectic splitting with expanding active box (`thr = 10^-20`, verified to match fixed-box runs to 10+ digits), implementing `SABA2C` (merged 2-kick SABA2 with Lie corrector `C={{B,A},B}` at output times) and `ABA864` (7-stage `(8,6,4)` from `arXiv:1208.0689`). Compiled with `gcc -O3 -march=native` (no `-ffast-math`).
- **DDNLS simulator ([ddnls_sim.c](file://ddnls_sim.c)):** Exact-norm-conserving 4th-order Yoshida dimer-bond splitting (`Y4`). Note: an earlier Chebyshev/SABA2-in-real-space DDNLS prototype suffered $W\Delta t$ frequency aliasing at $W=30, \Delta t=0.4\text{–}0.8$ (causing secular $dH$ drift up to $0.98$) and was **discarded**; only `Y4` (`dt=0.05`, $\max|\Delta H/H_0| = 2.2\times 10^{-4}$, $\max|\Delta S/S_0| = 3.2\times 10^{-10}$) is reported here.
- **2D DKG validation** (`d2_W10_h005`, $n=2$, $t=10^6$, `max_dE=3.3e-4`): $m_2(10^3)=29.67 \to m_2(10^6)=131.08$, endpoint secant $\log_{10}(131.08/29.67)/3 = 0.215$ (OLS $[10^3,10^6] = 0.157$, $[10^5,10^6] = 0.278\pm 0.062$; consistent with `1908.07594`'s `0.20` with $n=2$ variance).
- **3D DDNLS `Y4` cross-check** (`ddnls_W30_b3_y4`, $L=27, W=30, \beta=3.0, n=2, t=10^4$): $m_2(10^4)=26.93$ (`21.35, 33.98`), $\max|\Delta H/H_0|=2.2\times 10^{-4}$, $\max|\Delta S/S_0|=3.2\times 10^{-10}$, $\alpha[10^3,10^4]=0.360$ (matching the 3D DKG early transient `0.34–0.45`).

**Same-realization `dt` and integrator convergence ($W=30, h=0.30, L=37, \mathrm{seed}=10000$):**

| Integrator / $\Delta t$ | $\max|\Delta E/E_0|$ | $m_2(10^2)$ | $m_2(10^3)$ | $m_2(10^4)$ | $m_2(10^5)$ | $m_2(10^6)$ | `edge_max(1e6)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `SABA2C`, `0.25` | `3.88e-4` | 1.395 | 5.668 | 10.65 | 23.07 | 36.52 | `4.17e-5` |
| `SABA2C`, `0.40` | `1.06e-3` | 1.400 | 5.691 | 10.46 | 20.18 | 35.82 | `2.67e-5` |
| `SABA2C`, `0.50` | `1.80e-3` | 1.405 | 5.710 | 11.72 | 23.17 | 36.30 | `3.80e-5` |
| `ABA864`, `0.70` | **`8.19e-6`** | 1.401 | 5.660 | 11.67 | 21.30 | 38.09 | `2.56e-4` |

Trajectories agree to $<0.9\%$ through $t=10^3$ (before Lyapunov divergence) and agree statistically through $t=10^6$ despite a $220\times$ variation in energy error. (Note: `SABA2C` exhibits $O(\Delta t^2)$ energy-error scaling here because $O(\varepsilon^2 \Delta t^2)$ dominates the Lie corrector's $O(\varepsilon \Delta t^4)$ term; it remains symplectic and is fully cross-checked against `ABA864`.) Two-realization `ABA864` (`max_dE=8.19e-6`) matches `SABA2C` ($m_2(10^6) = 38.00$ vs $38.39$), and `ABA864` extended to $t=2\times 10^6$ (`L=39`, `n=1`) gives $m_2(2\times 10^6)=46.74$, $\alpha[10^6,2\times 10^6]=0.2455$.

**Realization-count and box-size convergence ($W=30, h=0.30, t=10^6$):**
- $n=4$: $m_2(10^6)=37.68$, $\alpha[3.16\times 10^5,10^6]=0.2610\pm 0.0141$.
- $n=8$: $m_2(10^6)=38.39$, $\alpha[3.16\times 10^5,10^6]=0.2559\pm 0.0099$.
- $n=11$: $m_2(10^6)=38.71$, $\alpha[3.16\times 10^5,10^6]=0.2379\pm 0.0162$ (95% bootstrap CI $[0.206, 0.264]$).
- Larger box $L=49$ ($n=1$, `edge_max(1e6)=1.43e-5`, note different PRNG site mapping because `dkg_sim.c` draws $\tilde{\epsilon}$ across $L^3$): $m_2(10^6)=48.07$, $\alpha[3.16\times 10^5,10^6]=0.2079$ (confirms negligible boundary effects at $L=37\text{–}41$ where `edge_max` $\le 1.9\times 10^{-3}$, typically $2\text{–}6\times 10^{-5}$).

### 3.3 Main 3D Spreading Results ([part1_summary.json](file://part1_summary.json))

| Ensemble ($L$, scheme, $\Delta t$) | $n$ | $t_{\mathrm{end}}$ | $m_2(t_{\mathrm{end}})$ | $\max\frac{\Delta E}{E_0}$ | `edge_end` | Late window $\alpha_{\mathrm{eff}}\pm\mathrm{SE}$ | $z$ vs `1/7, 2/11, 1/4, 2/5` |
|---|---:|---:|---:|---:|---:|---|---|
| **`W30_h030` (`L=37, saba2c 0.4`)** | 11 | `1.00e6` | 38.71 | `1.06e-3` | `1.86e-3` | `[3.2e5,1e6]`: **`0.2379±0.0162`** (CI `[0.206,0.264]`) | `+5.9, +3.5, -0.7, -10.0` |
| **`W30_h030_4e6` (`L=41, saba2c 0.4`)** | 4 | `4.00e6` | 54.63 | `1.06e-3` | `4.80e-5` | `[1e6,4e6]`: **`0.2581±0.0241`** (`[2e6,4e6]`: `0.2476±0.0326`) | `+4.8, +3.2, +0.3, -5.9` |
| **`W30_h030_aba` (`L=39, aba864 0.7`)** | 1 | `2.00e6` | 46.74 | `8.19e-6` | `9.46e-5` | `[1e6,2e6]`: `0.2455` | — |
| `W30_h015` (`L=37, saba2c 0.4`) | 4 | `1.00e6` | 34.32 | `5.31e-4` | `3.21e-4` | `[3.2e5,1e6]`: `0.2533±0.0460` | `+2.4, +1.6, +0.1, -3.2` |
| `W35_h040` (`L=33, saba2c 0.4`) | 4 | `1.00e6` | 22.68 | `1.41e-3` | `1.14e-4` | `[3.2e5,1e6]`: `0.2437±0.0155` | `+6.5, +4.0, -0.4, -10.1` |
| **`W35_h035` no-jump (`L=35, saba2c 0.5`)** | 2 | `8.00e6` | 49.62 | `2.07e-3` | `2.22e-4` | `[1e6,8e6]`: **`0.2105±0.0215`** (`[2e6,8e6]`: **`0.1949±0.0233`**) | `+3.2, +1.3, -1.8, -8.8` |
| `W35_h035` all (incl. `r1` escape)* | 3 | `8.00e6` | 48.50 | `2.07e-3` | `3.10e-4` | `[1e6,8e6]`: `0.2672±0.0580` (`[2e6,8e6]`: `0.2338±0.0412`) | `+2.1, +1.5, +0.3, -2.3` |
| **`W40_h030_all` (`L=31, saba2c 0.5`)** | 3 | `4.47e6` | 24.02 | `1.64e-3` | `3.31e-5` | `[1e6,4.47e6]`: **`0.2172±0.0064`** (`[1e6,4e6]`: `0.2129±0.0120`) | **`+11.6, +5.5, -5.1, -28.5`** |
| **`W40_h030_r0` (`L=31, saba2c 0.5`)** | 1 | `1.00e7` | 33.25 | `1.64e-3` | `6.31e-5` | `[1e6,1e7]`: **`0.1947`** (`[3e6,1e7]`: **`0.1455`**) | — |
| **`W30_sig4` ($\sigma=4, h=0.40, L=35$)** | 1 | `3.15e6`† | 20.68 | `9.24e-4` | `5.31e-5` | `[1e6,3.15e6]`: **`0.1226`** (`[3e5,1e6]`: `0.1341`) | (cf. `1/13=0.077`, `1/7=0.143`) |
| `W30_L3h025` strong (`L=39..45`) | 4 / 1 | `1e6` / `3e6` | 91.2 / 110.0 | `1.65e-3` | `1.23e-4` | `[3.2e5,1e6]`: `0.2742±0.0065`; `[1e6,3e6]`: `0.2644` | `+20.1, +14.1, +3.7, -19.2` |
| `W30_h150` ST (`L=37, aba864 0.4`) | 2 | `1.00e6` | 0.12 | `9.29e-6` | `3.28e-6` | `[3.2e5,1e6]`: `-0.089±0.156` ($h_0=0.958$) | self-trapped |

\* *Transparent outlier accounting for `W35_h035_8e6_r1`:* Realization `r1` remained transiently self-trapped (`h0 > 0.74, m2 < 2.7`) until $t = 6.29\times 10^5$, then spontaneously detrapped by $t = 7.37\times 10^5$ (`h0 = 0.0019, m2 = 14.77`). Measuring post-escape time $t - t_{\mathrm{esc}}$ gives slope `0.276, 0.270, 0.263` on $[1.2\times 10^6, 8\times 10^6]$ for $t_{\mathrm{esc}} = (6.0, 6.5, 7.0)\times 10^5$, matching the earlier spreading stage of `r0, r2`.
† Stopped cleanly at `06:50 EST` with flushed valid rows through `t = 3.148e6`.

**Per-realization late-window slopes (no hidden outliers):**
- `W40_h030_all` on $[10^6, 4.47\times 10^6]$: `[0.2173, 0.2061, 0.2283]` — **all three realizations strictly below `0.250`** (for `n=3, df=2`, the formal Student-$t$ 95% CI is `[0.190, 0.245]`, still strictly below `1/4` and far below `2/5`). On $[10^6, 4\times 10^6]$: `[0.2243, 0.1888, 0.2256]`.
- `W35_h035_no_jump` on $[10^6, 8\times 10^6]$: `[0.2320, 0.1891]`; on $[2\times 10^6, 8\times 10^6]$: `[0.2181, 0.1716]`.
- `W30_h030_4e6` on $[10^6, 4\times 10^6]$: `[0.3225, 0.2060, 0.2478, 0.2562]`.
- `W30_h030_all_1e6` ($n=11$) on $[3.16\times 10^5, 10^6]$: range `[0.1012, 0.2918]`.

**Sliding-window monotonic deceleration (key signature of subdiffusive crossover):**
- `W30_h030_4e6` ($n=4$): `0.414` ($10^2\text{–}10^3$) $\to$ `0.448` ($10^3\text{–}10^4$) $\to$ `0.374` ($10^4\text{–}10^5$) $\to$ `0.278` ($10^5\text{–}3.2\times 10^5$) $\to$ `0.267` ($10^6\text{–}2\times 10^6$) $\to$ `0.248` ($2\times 10^6\text{–}4\times 10^6$).
- `W35_h035_no_jump` ($n=2$): `0.530` $\to$ `0.475` $\to$ `0.279` $\to$ `0.336` $\to$ `0.280` $\to$ `0.266` $\to$ `0.211` ($10^6\text{–}8\times 10^6$) $\to$ `0.195` ($2\times 10^6\text{–}8\times 10^6$).
- `W40_h030_r0` ($n=1$): `0.438` ($10^3\text{–}10^4$) $\to$ `0.337` $\to$ `0.375` $\to$ `0.228` ($3.2\times 10^5\text{–}10^6$) $\to$ `0.216` ($10^6\text{–}2\times 10^6$) $\to$ `0.195` ($10^6\text{–}10^7$) $\to$ `0.146` ($3\times 10^6\text{–}10^7$).

**Log-correction vs pure power-law RMS residuals ($\mathrm{rms}[\ln m_2]$):**
- `W40_h030_all` $[10^6, 4.47\times 10^6]$: free `0.0117`, strong `1/4`: `0.0192`, `t^{1/7}(\ln t)^{4/7}`: `0.0201`, `2/11`: `0.0202`, pure `1/7`: `0.0364`.
- `W40_h030_r0` $[10^6, 10^7]$: free `0.0196`, `2/11`: `0.0215`, `t^{1/7}(\ln t)^{4/7}`: `0.0215`, pure `1/7`: `0.0411`, strong `1/4`: `0.0432`. On $[3\times 10^6, 10^7]$: free `0.0094`, pure `1/7`: `0.0094`, `t^{1/7}(\ln t)^{4/7}`: `0.0157`, `2/11`: `0.0164`, strong `1/4`: `0.0397` ($n=1$, suggestive only).
- `W35_h035_no_jump` $[2\times 10^6, 8\times 10^6]$: free `0.0107`, `2/11`: `0.0120`, `t^{1/7}(\ln t)^{4/7}`: `0.0121`, pure `1/7`: `0.0239`, strong `1/4`: `0.0250`.

**Wave-packet shapes & note on $P(t)$:** Weak-chaos `W30_h030` ($t=10^6, n=11$) retains an exponential-like radial tail ($\xi_{\mathrm{exp}}=1.83$, $\mathrm{rms}_{\ln}=0.143$ vs Gaussian `0.512`, $\kappa_4=2.20$, $\zeta=1.01$), gradually flattening by $4\times 10^6\text{–}8\times 10^6$ (`W35_h035_no_jump`: $\kappa_4=1.95$, $\mathrm{rms}_{\ln,\mathrm{exp}}=0.245$, $\mathrm{rms}_{\ln,\mathrm{gau}}=0.301$). In contrast, strong-chaos `W30_L3h025` ($t=10^6, n=4$) has a Gaussian-like bulk ($\sigma_{\mathrm{gau}}=5.66$, $\mathrm{rms}_{\ln}=0.083$ vs exponential `0.376`, $\kappa_4=1.71$). Note: in `W30_L3h025_3e6_r0`, a single site at $r=1$ retains $\sim 8\%$ of the total energy (shell average `6.00e-3` over 18 sites), pinning $P=155.2$ even though $m_2=109.97$ and $\kappa_4=1.82$; hence $m_2(t)$ is far more robust than $P(t)$ or $\zeta(t)$ in 3D.

### 3.4 Honest Time-Scale Comparison with 2D (`arXiv:1203.3053`)

In 2D DKG at $W=10$ (`arXiv:1203.3053`), reaching $\alpha = 0.2055$ (within `+0.0055` of `1/5`) required $t_{\mathrm{DKG}} = 10^8$, i.e. $t_{\mathrm{hop}} = t_{\mathrm{DKG}}/(2W) = 5\times 10^6$ hopping times; at $t_{\mathrm{DKG}} = 10^6$ ($t_{\mathrm{hop}} = 5\times 10^4$), 2D was still at $\alpha \simeq 0.234$ (`+0.034` above `1/5`). Our longest 3D run `W40_h030_r0` ($t_{\mathrm{DKG}} = 10^7$ at $W=40$) reaches $t_{\mathrm{hop}} = 1.25\times 10^5$ — equivalent to 2D at $t_{\mathrm{DKG}} \approx 2.5\times 10^6$! This explains both why $\alpha_{\mathrm{eff}}(t)$ is still decelerating past $1/4$ and why $t_{\mathrm{DKG}} \gtrsim 10^8\text{–}10^9$ (with $n\ge 8$ realizations and $L\ge 45$) is needed to cleanly distinguish pure $1/7$, $2/11$, and $t^{1/7}(\ln t)^{4/7}$.

---

## 4. Exact Reproduction Commands

All scripts and compact summaries live in `submission/PC-015866/`:

```bash
# Part (ii): exact diagonalization, 2-site constants, L-convergence, r_cut, local pair vs triplet (~282 s, 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-015866/part2_resonance_ed.py --out submission/PC-015866/part2_summary.json

# Part (ii): unbiased 2x2 plaquette importance sampling (~19 s, 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-015866/part2_plaquette_is.py --out submission/PC-015866/plaquette_is.json

# Part (i): 3D linear Anderson localization verification (~67 s, 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-015866/check_3d_loc.py --out submission/PC-015866/loc_3d_summary.json

# Part (i): compile symplectic C simulators (no -ffast-math)
gcc -O3 -march=native submission/PC-015866/dkg_sim.c -lm -o ./.tmp/PC-015866/dkg_sim
gcc -O3 -march=native submission/PC-015866/ddnls_sim.c -lm -o ./.tmp/PC-015866/ddnls_sim

# Example production run invocations (seeds: W30_h030 10000+997*r; W35_h035 14000+997*r; W40_h030 40000+997*r)
OMP_NUM_THREADS=1 ./.tmp/PC-015866/dkg_sim 3 31 40 1 0.30 0.5 1e7 40000 saba2c ./.tmp/PC-015866/b2/W40_h030_1e7_r0.dat 0 0 2.0 100 1 1e-20 1 1
OMP_NUM_THREADS=1 ./.tmp/PC-015866/dkg_sim 3 39 30 1 0.30 0.7 2e6 10000 aba864 ./.tmp/PC-015866/b2/W30_h030_aba_2e6_r0.dat 0 0 2.0 100 1 1e-20 1 1
OMP_NUM_THREADS=1 ./.tmp/PC-015866/dkg_sim 3 35 30 1 0.40 0.4 5e6 50000 saba2c ./.tmp/PC-015866/b2/W30_sig4_5e6_r0.dat 0 0 4.0 100 1 1e-20 1 1
OMP_NUM_THREADS=1 ./.tmp/PC-015866/ddnls_sim 3 27 30 3.0 1 1.0 0.05 1e4 70001 ./.tmp/PC-015866/b2b/ddnls_W30_b3_y4_r0.dat 0 2.0 50 1 4

# Aggregate all batch time series (raw .dat files remain in ./.tmp/PC-015866/{b1,b2,b2b}/)
python3 submission/PC-015866/analyze_part1.py --base ./.tmp/PC-015866 --out submission/PC-015866/part1_summary.json --allow-incomplete
```
