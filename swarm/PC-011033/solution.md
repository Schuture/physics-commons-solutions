# Exact Born–Huang Equations with Electronic Continuum Channels for One-Electron Diatomic Coulomb Molecules

**PC-011033 · Partial result.** We treat a nonrelativistic molecule with two nuclei of charges $Z_1,Z_2>0$ and masses $m_1,m_2>0$ and one electron, in units $\hbar=e=m_e=1$. Examples include $\mathrm H_2^+$, $\mathrm D_2^+$, $\mathrm{HD}^+$ and $\mathrm{HeH}^{2+}$. After removing the total center of mass we use the bound labels and the energy and multiplicity of the electronic continuum. The full stationary equation is transported on the image of $H^2$. Section 5 gives the first derivatives, and §6 specifies how to evaluate the second-order terms.

In **Theorem 4(3)** the radial test space $\mathcal D_0^J$ has finitely many bound and continuum angular labels per input, with smooth radial dependence supported away from coalescence and continuum energies in a compact subset of $(0,\infty)$. Section 6.1 proves Hilbert space density and inclusion in the radial operator domain. The equations retain the full output space. The global bounds, asymptotic questions and larger molecules outside this result are listed in §8.

---

## 1. Relation to previous results

[Jecko, §5, (5.2)–(5.3)](https://arxiv.org/abs/1303.5833) describes the spectral superposition at each nuclear configuration and the direct integral over configurations. [Skibsted, §1.1 and §10](https://arxiv.org/abs/2111.13077) gives long-range channel wave matrices and Parseval identities away from thresholds and discusses static nuclei. [Skibsted and Wang](https://doi.org/10.1007/978-981-97-2624-0) treat two-cluster thresholds. Such fixed-geometry results leave the action of the nuclear derivatives on the amplitudes to be determined.

Here there is a single electronic ionization threshold after subtracting the nuclear repulsion. We use the weighted resolvent estimate in [Skibsted, Condition 1.1 and Theorem 1.2](https://arxiv.org/abs/1106.4654), with its assumptions checked in §3. We specify the angular frames because smoothness in the nuclear direction depends on how the continuum multiplicity is represented. The energy-limited first-order estimate extending to zero in §5 is separate from the positive-energy test spaces for the second derivatives in §6.

---

## 2. Removing the center of mass and treating coalescence

Let nuclei $1, 2$ have positions $z_1, z_2 \in \mathbb{R}^3$, masses $m_1, m_2 > 0$, charges $Z_1, Z_2 > 0$, and let the electron have position $z_3 \in \mathbb{R}^3$, mass $1$, charge $-1$. Set
$$m := m_1 + m_2, \quad M := m + 1, \quad \mu := \frac{m_1 m_2}{m}, \quad \mu_e := \frac{m}{m+1}, \quad \alpha_1 := \frac{m_2}{m}, \quad \alpha_2 := \frac{m_1}{m},$$
$$Z := Z_1 + Z_2, \quad a_1 := \frac{Z_2}{Z}, \quad a_2 := \frac{Z_1}{Z}, \quad \gamma_{\mathrm{cc}} := \frac{Z_2 \alpha_2 - Z_1 \alpha_1}{Z} = \frac{Z_2 m_1 - Z_1 m_2}{Z m}.$$
(For homonuclear $\mathrm{H}_2^+$, $Z_1 = Z_2 = 1$, $m_1 = m_2 = m_p$, so $\alpha_1 = \alpha_2 = a_1 = a_2 = \frac{1}{2}$, $\gamma_{\mathrm{cc}} = 0$, $\mu = m_p/2$, and $\mu_e = 2m_p/(2m_p+1)$.)

Define the linear coordinate transformation $\mathcal{C} : (z_1, z_2, z_3) \mapsto (R, x, y)$ by
$$R := \frac{m_1 z_1 + m_2 z_2 + z_3}{M}, \qquad x := z_2 - z_1, \qquad y := z_3 - \frac{m_1 z_1 + m_2 z_2}{m}.$$
Direct calculation (verified symbolically in `verify_algebra.py`) gives $\det D\mathcal{C} = 1$, $z_3 - z_1 = y + \alpha_1 x$, $z_3 - z_2 = y - \alpha_2 x$, and the decoupled kinetic energy in
$$\mathcal{U} H_{\mathrm{mol}} \mathcal{U}^{-1} = -\frac{1}{2M}\Delta_R + H, \qquad H = -\frac{1}{2\mu}\Delta_x + Q(x) \quad \text{on } \mathcal{H} := L^2(\mathbb{R}^3_x \times \mathbb{R}^3_y),$$
where $(\mathcal{U} f)(R, x, y) = f(\mathcal{C}^{-1}(R, x, y))$ is unitary, and for each $x \in \mathbb{R}^3 \setminus \{0\}$,
$$Q(x) = \widetilde{Q}(x) + \frac{Z_1 Z_2}{|x|}, \qquad \widetilde{Q}(x) = -\frac{1}{2\mu_e}\Delta_y - \frac{Z_1}{|y + \alpha_1 x|} - \frac{Z_2}{|y - \alpha_2 x|}.$$
In these Jacobi coordinates the one-electron recoil enters through $\mu_e=m/(m+1)$.

### 2.1. Shifting to the center of nuclear charge

Define the unitary shear $(T_{\mathrm{cc}} \Psi)(x, w) := \Psi(x, w + \gamma_{\mathrm{cc}} x)$ on $L^2(\mathbb{R}^6_{x,w})$ (for homonuclear $\mathrm{H}_2^+$, $T_{\mathrm{cc}} = I$). Since $T_{\mathrm{cc}}$ is an invertible linear diffeomorphism of $\mathbb{R}^6$, it preserves $H^1(\mathbb{R}^6)$ and $H^2(\mathbb{R}^6)$, satisfies $T_{\mathrm{cc}} \nabla_y T_{\mathrm{cc}}^* = \nabla_w$ and $T_{\mathrm{cc}}(-i\nabla_x) T_{\mathrm{cc}}^* = -i\nabla_x + i\gamma_{\mathrm{cc}}\nabla_w$, and transforms $H$ into
$$H_{\mathrm{cc}} := T_{\mathrm{cc}} H T_{\mathrm{cc}}^* = \frac{1}{2\mu}\big(-i\nabla_x + i\gamma_{\mathrm{cc}}\nabla_w\big)^2 + \widetilde{Q}_{\mathrm{cc}}(x) + \frac{Z_1 Z_2}{|x|},$$
where
$$
\begin{aligned}
 \widetilde Q_{\mathrm{cc}}(x)&=Q_0+W_{\mathrm{sr}}(x;w),\qquad
 Q_0=-\frac{1}{2\mu_e}\Delta_w-\frac Z{|w|},\\
 W_{\mathrm{sr}}(x;w)&=-\frac{Z_1}{|w+a_1x|}-\frac{Z_2}{|w-a_2x|}+\frac Z{|w|}.
\end{aligned}
$$
Denote the full potential of $\widetilde Q_{\mathrm{cc}}$ by $\widetilde V_{\mathrm{cc}}$ and set $Q_{\mathrm{cc}}=\widetilde Q_{\mathrm{cc}}+Z_1Z_2/|x|$. Because $a_1 + a_2 = 1$ and $Z_1 a_1 = Z_2 a_2 = Z_1 Z_2 / Z$, Taylor's theorem applied to $g(t) = |w + tx|^{-1}$ cancels both the $O(|w|^{-1})$ monopole and the $O(|w|^{-2})$ dipole terms for $|w| \ge 2|x|$. In fact
$$W_{\mathrm{sr}}(x; w) = -Z_1 \int_0^{a_1} (a_1 - t) g''(t)\,dt - Z_2 \int_0^{-a_2} (-a_2 - t) g''(t)\,dt.$$
Since $|w + tx| \ge \frac{1}{2}|w|$ for $|t| \le 1$ and $|w| \ge 2|x|$, we have $|g''(t)| \le 4|x|^2 |w+tx|^{-3} \le 32|x|^2 |w|^{-3}$, hence
$$
\begin{aligned}
 |W_{\mathrm{sr}}(x;w)|&\le \frac{16 Z_1 Z_2}Z |x|^2 |w|^{-3},\\
 |\partial_x^\alpha W_{\mathrm{sr}}(x;w)|&\le C_\alpha |x|^{2-|\alpha|}|w|^{-3}
   \quad (|w|\ge2|x|,\ |\alpha|\le2).
\end{aligned}
$$
For the first derivative use $\partial_{x_j}W_{\mathrm{sr}}=\tfrac{Z_1 Z_2}Z[h_j(a_1)-h_j(-a_2)]$ with $h_j(t)=(w_j+tx_j)|w+tx|^{-3}$, so $|h_j'(t)|\le C|x||w|^{-3}$. Each second derivative is already $O(|w|^{-3})$.

### 2.2. Self-adjointness and exact form-domain equivalence across $x = 0$

Hardy's inequality $\||w-c|^{-1}\phi\|_2\le 2\|\nabla_w\phi\|_2$ holds uniformly in $c\in\mathbb R^3$. Apply it fiberwise and also in $x$ for the nuclear repulsion. The potential terms are infinitesimally operator bounded relative to the positive elliptic kinetic energy by interpolation. Kato–Rellich gives self-adjointness of $H_{\mathrm{cc}}$ on $H^2(\mathbb R^6_{x,w})$, with form domain $H^1$ and a lower bound. Each electronic Hamiltonian $Q_{\mathrm{cc}}(x)$ or $\widetilde Q_{\mathrm{cc}}(x)$ for $x\ne0$ has operator domain $H^2_w$ and form domain $H^1_w$.

In the electronic fiber,
$$
 \langle \phi,\widetilde Q_{\mathrm{cc}}(x)\phi\rangle
 \ge \frac{(\|\nabla_w\phi\|-2\mu_e Z\|\phi\|)^2}{2\mu_e}-2\mu_e Z^2\|\phi\|^2
$$
by $\|\widetilde V_{\mathrm{cc}}\phi\|\le 2Z\|\nabla_w\phi\|$. Thus with $M_*=2\mu_e Z^2+1$ the shifted operator is at least one. Completing the square for the form and using the same relative bound for the graph norm gives
$$
 \|\phi\|_{H^1_w}^2\asymp\langle\phi,(\widetilde Q_{\mathrm{cc}}(x)+M_*)\phi\rangle,
 \qquad \|\phi\|_{H^2_w}\asymp\|(\widetilde Q_{\mathrm{cc}}(x)+M_*)\phi\| .
$$
The constants depend only on $(\mu_e,Z)$.

**Proposition 1 (Nuclear coalescence).** The space $\mathcal C_0=C_c^\infty((\mathbb R^3_x\setminus\{0\})\times\mathbb R^3_w)$ is a form core for $H_{\mathrm{cc}}$. Its closure in the operator graph norm is a proper subspace of $D(H_{\mathrm{cc}})$. For $\Psi\in H^1(\mathbb R^6)$ the identity
$$
 \mathfrak h_{\mathrm{cc}}[v,\Psi]=E\langle v,\Psi\rangle,\qquad v\in\mathcal C_0,
$$
is equivalent to $\Psi\in H^2$ and $H_{\mathrm{cc}}\Psi=E\Psi$. For $\Psi\in H^1_{\mathrm{loc}}$ the same tests characterize distributional solutions in physical coordinates, which then belong to $H^2_{\mathrm{loc}}$.

*Proof.* Choose a smooth cutoff $\eta_\delta(x)=\eta(x/\delta)$ equal to zero for $|x|\le\delta$ and to one for $|x|\ge2\delta$. For $u\in C_c^\infty(\mathbb R^6)$, $\|(\nabla\eta_\delta)u\|_2^2=O(\delta^{-2}\delta^3)=O(\delta)$, and all remaining terms in $(1-\eta_\delta)u$ and its first derivatives tend to zero in $L^2$ by dominated convergence. This proves the form-core assertion by smooth approximation. For the graph norm, equivalent to $H^2$, the trace $\Psi\mapsto\Psi(0,\cdot)$ is continuous into $L^2_w$ by the vector-valued Sobolev embedding in $x$. It vanishes on $\mathcal C_0$ but takes the value $\chi_2$ on $\chi_1(x)\chi_2(w)$ with smooth compactly supported factors, $\chi_1(0)=1$, $\chi_2\ne0$.

Density and the representation theorem for closed forms give the global equivalence. Locally the same cutoff argument extends the identity to all compactly supported smooth tests. Hardy applied after localization gives $V\Psi\in L^2_{\mathrm{loc}}$ for the full Coulomb potential $V$. The kinetic operator in §2.1, including the shear, is strictly elliptic with constant coefficients and sends $\Psi$ to $(E-V)\Psi$. Interior elliptic regularity gives the assertion, and the converse follows by integration by parts. $\square$

---

## 3. Fixed-nuclei spectral decomposition

Fix $x = r\hat{e}_3$ with $r = |x| > 0$. Shift to the midpoint of the foci $\tilde{y} := w - \frac{Z_1 - Z_2}{2Z} r\hat{e}_3$ (so $\tilde{y} = w$ when $Z_1 = Z_2$, and $w=y$ when $\gamma_{\mathrm{cc}}=0$), placing nucleus $1$ at $-\frac{r}{2}\hat{e}_3$ and nucleus $2$ at $+\frac{r}{2}\hat{e}_3$. Use prolate spheroidal coordinates $(\xi, \eta, \phi) \in (1,\infty) \times (-1,1) \times [0, 2\pi)$ given by
$$\tilde{y}_1 = \frac{r}{2}\sqrt{(\xi^2-1)(1-\eta^2)}\cos\phi, \quad \tilde{y}_2 = \frac{r}{2}\sqrt{(\xi^2-1)(1-\eta^2)}\sin\phi, \quad \tilde{y}_3 = \frac{r}{2}\xi\eta,$$
$$r_1 = \frac{r}{2}(\xi + \eta), \qquad r_2 = \frac{r}{2}(\xi - \eta), \qquad d^3\tilde{y} = \frac{r^3}{8}(\xi^2 - \eta^2)\,d\xi\,d\eta\,d\phi.$$
From here on $m$ denotes the axial quantum number. Since $\widetilde{Q}_{\mathrm{cc}}(r\hat{e}_3)$ commutes with $L_z = -i\partial_\phi$, we decompose $L^2(\mathbb{R}^3_{\tilde{y}}) = \bigoplus_{m\in\mathbb{Z}} L^2_m(r) \otimes \mathbb{C}\frac{e^{im\phi}}{\sqrt{2\pi}}$, where $L^2_m(r) := L^2\big((1,\infty)\times(-1,1),\, \frac{r^3}{8}(\xi^2-\eta^2)\,d\xi\,d\eta\big)$. Setting
$$a := \mu_e r Z > 0, \qquad b := \mu_e r (Z_2 - Z_1) \in \mathbb{R}, \qquad c^2(\varepsilon) := \frac{\mu_e r^2 \varepsilon}{2},$$
the equation $(\widetilde{Q}_m(r) - \varepsilon)\psi = 0$ separates after multiplying by $\frac{\mu_e r^2}{2}(\xi^2 - \eta^2)$ into $(\mathcal{R}_\xi(\varepsilon) + \mathcal{L}_\eta(\varepsilon))\psi = 0$, where
$$\mathcal{L}_\eta(r,\varepsilon) := -\partial_\eta\big((1-\eta^2)\partial_\eta\big) + \frac{m^2}{1-\eta^2} + c^2(\varepsilon)\eta^2 - b\eta \quad \text{on } (-1,1),$$
$$\mathcal{R}_\xi(r,\varepsilon) := -\partial_\xi\big((\xi^2-1)\partial_\xi\big) + \frac{m^2}{\xi^2-1} - c^2(\varepsilon)\xi^2 - a\xi \quad \text{on } (1,\infty).$$

### Theorem 1 (Spectrum and bound-state labels)

For every $r>0$ and $m\in\mathbb Z$ the following hold.

1. $\widetilde Q_m(r)$ has essential spectrum $[0,\infty)$, purely absolutely continuous there, and only discrete spectrum below zero.

2. The regular angular problem for $\mathcal L_\eta(r,\varepsilon)$ has simple eigenvalues $\Lambda_{m,n_\eta}$ in increasing order, with real normalized eigenfunctions $H_{m,n_\eta}$ indexed from $n_\eta=0$ by the number of interior zeros. They depend real analytically on $(r,\varepsilon)\in(0,\infty)\times\mathbb R$ with consistent signs.

3. For each pair $(n_\xi,n_\eta)\in\mathbb Z_{\ge0}^2$ there is a unique $\widetilde\lambda_{m,n_\xi,n_\eta}(r)\in[-2\mu_e Z^2,0)$ at which the $n_\xi$-th eigenvalue of $\mathcal R_\xi+\Lambda_{m,n_\eta}$ in $L^2(d\xi)$ vanishes. These energies and the corresponding normalized regular products $\psi_{m,\nu}=\Xi_{m,\nu}H_{m,n_\eta}$, $\nu=(n_\xi,n_\eta)$, are real analytic in $r$ through crossings in **fixed scaled coordinates**. The products form an orthonormal basis of $P_{b,m}(r)L^2_m(r)$, where $P_{b,m}=\mathbf1_{(-\infty,0)}(\widetilde Q_m)$. We omit the common normalized azimuthal factor in a fixed $m$ sector. Section 5.3 gives regularity at fixed physical electronic position.

4. Let $R_x(z)=(\widetilde Q_{\mathrm{cc}}(x)-z)^{-1}$. For finite $\Lambda>0$ and $s>3/4$,
   $$
   \sup_{0\le\lambda\le\Lambda,\ \delta>0}
   \|\langle w\rangle^{-s}R_x(\lambda+i\delta)\langle w\rangle^{-s}\|<\infty .
   $$
   The weighted resolvents have norm limits from each half-plane down to zero. On compact intervals strictly inside $(0,\infty)$ the bound also holds for $s>1/2$.

*Proof of parts 4 and 1.* Write $2\mu_e\widetilde Q_{\mathrm{cc}}(x)=-\Delta+V_1+V_2$ with
$$
 V_1=-2\mu_e Z\langle w\rangle^{-1},\qquad
 V_2=2\mu_e\left[W_{\mathrm{sr}}(x;w)+Z(\langle w\rangle^{-1}-|w|^{-1})\right].
$$
In [Skibsted, Condition 1.1](https://arxiv.org/abs/1106.4654) the decay exponent here is one and $s_0=3/4$. The derivative bounds for $V_1$ follow by differentiation and
$-|w|^{-2} w\cdot\nabla(|w|^2 V_1)=-V_1(|w|^2+2)/(|w|^2+1)\ge -V_1$.
Also $V_2\in L^2_{\rm loc}$ and $V_2=O(|w|^{-3})$ by §2.1. Thus Theorem 1.2 there applies with sector angle $3\pi/4$ and radius $2\mu_e\sqrt{\Lambda^2+1}$ for $z=2\mu_e(\lambda+i\delta)$, $0<\delta\le1$. Its Hölder estimate gives the boundary limits. In the estimate (1.3) the factors $(|z|+\langle w\rangle^{-1})^{1/4}$ are bounded below on a positive energy interval. For $\delta>1$ use the ordinary resolvent bound. The same argument works for $Q_0$.

The potential is relatively compact with respect to the free kinetic operator by local $L^2$ approximation, $H^2\hookrightarrow L^\infty$ in three dimensions, local compactness and decay at infinity. The free essential spectrum is $[0,\infty)$ also in each $m$ sector, as seen from outgoing radial waves multiplied by a spherical harmonic $Y_{|m|m}$ and smooth cutoffs on expanding annuli. The weighted bound excludes an atom at any $\lambda\ge0$, since an atom would contribute its mass divided by $\delta$ to the imaginary part of the resolvent pairing. Stone's formula gives absolutely continuous measures on positive compact intervals for a dense set of weighted vectors, proving part 1.

*Proof of part 2.* In a fixed $m$ sector the angular operator is the spherical Laplacian with sign reversed plus the bounded perturbation $c^2\eta^2-b\eta$. Use its Friedrichs realization. At $\eta=\pm1$ the regular solution carries the factor $(1-\eta^2)^{|m|/2}$. The other branch fails square integrability when $|m|\ge1$, and for $m=0$ its logarithm has infinite form energy. The regular endpoint conditions give simplicity, and Sturm oscillation gives the labels. Compact resolvent and analytic perturbation theory give analytic dependence, fixing the sign of the leading regular coefficient at one endpoint.

*Proof of part 3.* For $\varepsilon<0$ the radial Friedrichs forms have a common domain with finite
$$
 \int_1^\infty\left[(\xi^2-1)|X'|^2+
 \left(\frac{m^2}{\xi^2-1}+1+\xi^2\right)|X|^2\right]d\xi .
$$
They are locally analytic with equivalent shifted form norms because $-c^2>0$. The $\xi^2$ weight controls the tail. Near $\xi=1$ the substitution $\xi=\cosh t$ gives a form equivalent to the $H^1$ norm on a disk in angular mode $m$ (the radial measure is $\sinh t\,dt$). This proves compactness of the embedding into $L^2(d\xi)$. Regularity at $1$ excludes the logarithm for $m=0$. The simple eigenvalues and normalized eigenvectors are locally analytic, the latter also in the form norm by resolvent projection on the common form domain.

Put $H=H_{m,n_\eta}$, $\theta=\int_{-1}^1\eta^2|H|^2d\eta<1$, and let $X$ be a unit $L^2(d\xi)$ eigenvector of $\mathcal R_\xi+\Lambda_{m,n_\eta}$ for eigenvalue $\mu_{n_\xi}$. Hellmann–Feynman gives
$$
 \partial_\varepsilon\mu_{n_\xi}
 =-\frac{\mu_e r^2}{2}\int_1^\infty(\xi^2-\theta)|X|^2d\xi<0 .
$$
For $\varepsilon<-2\mu_e Z^2$, the separated form is positive by the **electronic** lower bound in §2.2. In fact
$$
 \langle X,(\mathcal R_\xi+\Lambda_{m,n_\eta})X\rangle
 =\frac{4\mu_e}{r}\langle XH,(\widetilde Q_m-\varepsilon)XH\rangle_{L^2_m}
 \ge \tfrac{\mu_e r^2}2(-2\mu_e Z^2-\varepsilon)(1-\theta) .
$$
For the other sign, use disjoint normalized trials $X_B(\xi)=B^{-1/2}\chi(\xi/B)$, $\chi\in C_c^\infty(1,2)$. At $\varepsilon=0$ the positive derivative term is $O(1)$, the angular terms are bounded and $-a\xi\le-aB$. Choose $n_\xi+1$ disjoint large intervals. Their span stays negative for all sufficiently small $|\varepsilon|$ by continuity on that fixed finite-dimensional space. Min–max and strict monotonicity now give exactly one root, analytic by the implicit function theorem.

The regular products solve the electronic equation also at the coordinate singularities. After the regular factors and azimuthal dependence combine to give a polynomial in the transverse coordinates, the remaining factors are smooth in the distances to the foci. Their second derivatives in physical space are at worst inverse distance locally. Equivalently the eigenvalue equation holds by the separated form with vanishing endpoint flux. The normalization in $L^2_m(r)$ and the dilation $w=ru$ preserve analytic dependence since the form norm controls $\xi X$ and the scaled coordinates are fixed. At a crossing in the same $m$ sector the angular eigenvalues must be distinct by radial simplicity. Both $\int H_1 H_2\,d\eta$ and $\int X_1 X_2\,d\xi$ vanish, the latter by orthogonality for the common radial operator with eigenvalues $-\Lambda_1,-\Lambda_2$. This gives orthogonality also with the weight $\xi^2-\eta^2$. Conversely expanding a negative-energy eigenfunction in the angular basis at that energy gives regular radial eigenfunctions by projection of the equation. The physical $H^1$ condition gives the regular endpoint, and the physical norm controls the radial $\xi^2$ moment at infinity. This gives all bound channels. $\square$

### Theorem 2 (Two Parseval representations of the electronic continuum)

*Fix $r > 0$ and $x = r\hat{e}_3$. Set $k(\varepsilon) := \sqrt{2\mu_e\varepsilon}$, $c(\varepsilon) := \frac{r}{2}k(\varepsilon)$, $\gamma(\varepsilon) := -\frac{\mu_e Z}{k(\varepsilon)} = -\frac{a}{2c(\varepsilon)}$.*

**(a) Prolate spheroidal standing-wave basis.** *For each $m \in \mathbb{Z}$, $\ell \in \mathbb{Z}_{\ge |m|}$, and $\varepsilon > 0$, let $\Xi_{m,\ell}(r,\varepsilon;\xi)$ be the unique real regular solution of $(\mathcal{R}_\xi(r,\varepsilon) + \Lambda_{m,\ell-|m|}(r,\varepsilon))\Xi = 0$ at $\xi = 1$ with positive leading Frobenius coefficient and normalized to the asymptotic form*
$$\Xi_{m,\ell}(r,\varepsilon;\xi) = \frac{C(r,\varepsilon)}{\xi}\sin\!\Big(c\xi - \gamma\ln(2c\xi) - \frac{\ell\pi}{2} + \sigma_{m,\ell}(r,\varepsilon)\Big) + O(\xi^{-2}) \qquad (\xi \to \infty),$$
*where $C(r,\varepsilon) := \frac{2}{r}\sqrt{\frac{2\mu_e}{\pi k(\varepsilon)}} = \sqrt{\frac{4\mu_e}{\pi r c(\varepsilon)}}$ and $\sigma_{m,\ell}(r,\varepsilon) \in \mathbb{R}$ is the total two-center Coulomb phase shift (defined modulo $2\pi$ with the specified sign). Put $\delta_{m,\ell}(r,\varepsilon) := \sigma_{m,\ell}(r,\varepsilon) - \frac{\ell\pi}{2}$ and $\psi_{m,\ell}(r,\varepsilon;\xi,\eta) := \Xi_{m,\ell}(r,\varepsilon;\xi) H_{m,\ell-|m|}(r,\varepsilon;\eta)$.*
1. *For every $f \in L^2_m(r)$, setting $(U_{c,m}^{\mathrm{sph}}(r) f)(\varepsilon, \ell) := \langle \psi_{m,\ell}(r,\varepsilon), f\rangle_{L^2_m(r)}$ (defined first on $C_c^\infty((1,\infty)\times(-1,1))$ and extended by continuity) yields a **unitary** operator*
   $$U_{c,m}^{\mathrm{sph}}(r) : P_{c,m}(r) L^2_m(r) \xrightarrow{\;\sim\;} \mathcal{K}_{c,m} := L^2\big((0,\infty), d\varepsilon;\, \ell^2(\{\ell \ge |m|\})\big),$$
   *diagonalizing $P_{c,m}(r)\widetilde{Q}_m(r)$ as multiplication by $\varepsilon$, where $P_{c,m}(r) := \mathbf{1}_{[0,\infty)}(\widetilde{Q}_m(r))$.*
2. With incoming and outgoing directions measured **from the midpoint**, the angular basis $H_{m,\ell-|m|}(r,\varepsilon;\cos\theta)e^{im\phi}/\sqrt{2\pi}$ diagonalizes the profile map with eigenvalues $e^{2i\delta_{m,\ell}}$. Part (b) gives the conversion to the charge-center convention, required when $Z_1\ne Z_2$.

*Proof of (a).* Fix $I=[\varepsilon_1,\varepsilon_2]\Subset(0,\infty)$, $z=\varepsilon+i\delta$ with $\varepsilon\in I$, and $f\in C_c^\infty((1,R)\times(-1,1))$. Use $H_\ell=H_{m,\ell-|m|}$ and $\Lambda_\ell=\Lambda_{m,\ell-|m|}$ in this proof.

**Step 1. Angular projection.** For $\delta>0$ let $u(z)=(\widetilde Q_m(r)-z)^{-1} f$. Theorem 1(4) gives a limit $u(\varepsilon+i0)$ in $L^2_{-1}$, in particular in $L^2$ on each compact interior $\xi$ interval with all $\eta\in(-1,1)$. For each fixed $\ell$, simplicity gives an analytic continuation of $H_\ell(z),\Lambda_\ell(z)$ near the given real energy, with $\int H_\ell(z)^2d\eta=1$. Define
$$
 u_\ell(z;\xi)=\int_{-1}^1 H_\ell(z;\eta)u(z;\xi,\eta)\,d\eta,\qquad
 g_\ell(z;\xi)=\frac{\mu_e r^2}{2}\int_{-1}^1 H_\ell(z;\eta)(\xi^2-\eta^2)f(\xi,\eta)\,d\eta .
$$
Use the bilinear angular pairing for the complex symmetric differential expression. Integration by parts gives $(\mathcal R_\xi(z)+\Lambda_\ell(z))u_\ell=g_\ell$. The regular endpoint condition follows from the finite local form energy (in particular it excludes $\ln(\xi-1)$ for $m=0$). At infinity $\sqrt{\xi^2-1}\,u_\ell\in L^2(d\xi)$ since $\xi^2-1\le\xi^2-\eta^2$. We take the boundary limit for each fixed label before using the real orthonormal basis.

**Step 2. Radial Green function.** For a homogeneous solution $X$, $v=\sqrt{\xi^2-1}\,X$ satisfies
$$
 v''+\left(c^2+\frac a\xi-\frac{\ell(\ell+1)}{\xi^2}+q_\ell\right)v=0,\qquad
 q_\ell=\frac{c^2-\Lambda_\ell+a/\xi}{\xi^2-1}
       +\frac{1-m^2}{(\xi^2-1)^2}+\frac{\ell(\ell+1)}{\xi^2}.
$$
Use $c=c(z)$ with $\operatorname{Re}c>0$, $\gamma=-a/(2c)$ and $\theta(z;\xi)=c\xi-\gamma\ln(2c\xi)$. For $q_\ell=0$ the solutions
$$
 v_\pm(\xi)=e^{\pi\gamma/2}W_{\mp i\gamma,\ell+1/2}(\mp 2ic\xi)
   =e^{\pm i\theta(z;\xi)}(1+O(\xi^{-1}))
$$
use the principal branches ([DLMF §13.14](https://dlmf.nist.gov/13.14) and [§13.19](https://dlmf.nist.gov/13.19)). Their Wronskian $v_+'v_--v_-'v_+$ equals $2ic$. The outgoing solution of the full equation satisfies
$$
 v(\xi)=v_+(\xi)+\frac1{2ic}\int_\xi^\infty
 [v_+(\xi)v_-(t)-v_-(\xi)v_+(t)]q_\ell(t)v(t)\,dt .
$$
For large $t$,
$\partial_t\operatorname{Im}\theta(z;t)=\operatorname{Im}c\,(1-a/(2|c|^2t))\ge0$
uniformly for small $\delta\ge0$. Thus after removing $e^{i\theta}$ the oscillatory factor $e^{2i(\theta(z;t)-\theta(z;\xi))}$ has modulus at most one for $t\ge\xi$ sufficiently large. The kernel is bounded by $C_\ell t^{-2}$ there. A convergent Volterra series, and differentiation with respect to its lower spatial argument, give continuous boundary data and relative corrections $O(\xi^{-1})$ to the leading waves and their first derivatives. Ordinary ODE propagation gives continuity on compact subintervals of $(1,\infty)$. For $\delta>0$ this is the square-integrable solution at infinity up to normalization.

At real energy the two conjugate waves are independent. Normalize the real regular solution $\phi_\ell=\Xi_{m,\ell}$ as in (a) and set $\chi_\ell^+=e^{i\delta_{m,\ell}}v/\sqrt{\xi^2-1}$. Their asymptotics give
$$
 \operatorname{Im}\chi_\ell^+=\phi_\ell/C,\qquad
 -(\xi^2-1)(\phi_\ell\chi_\ell^{+\prime}-\phi_\ell'\chi_\ell^+)=c C.
$$
The first identity holds everywhere because the difference has zero coefficients in both waves. The regular solution with fixed leading Frobenius coefficient is continuous in $z$. The nonzero Wronskian therefore gives convergence of the radial Green kernel on compact interior rectangles to
$$
 G_\ell^+(\xi,\xi')=\frac{\phi_\ell(\xi_<)\chi_\ell^+(\xi_>)}{c C},\qquad
 \frac1\pi\operatorname{Im}G_\ell^+(\xi,\xi')=\frac{\phi_\ell(\xi)\phi_\ell(\xi')}{\pi c C^2}.
$$

**Step 3. Spectral density.** At the real boundary value Step 1 yields $u_\ell(\varepsilon+i0)=G_\ell^+ g_\ell(\varepsilon)$ on the $\xi$ support of $f$. Expand the pairing there using the orthonormal angular basis at $\varepsilon$,
$$
 \langle f,u(\varepsilon+i0)\rangle_{L^2_m}
 =\frac r{4\mu_e}\sum_\ell\langle g_\ell(\varepsilon),u_\ell(\varepsilon+i0)\rangle_{L^2(d\xi)} .
$$
This sum is absolutely convergent by Cauchy–Schwarz on that compact interval and angular Parseval for both factors. No interchange of an infinite complex-energy mode expansion with the boundary limit is needed. The kernel is symmetric, and
$\frac{r}{4\mu_e}(\pi c C^2)^{-1}(\frac{\mu_e r^2}{2})^2=(\frac{r^3}{8})^2$.
Consequently
$$
 \frac1\pi\operatorname{Im}\langle f,u(\varepsilon+i0)\rangle_{L^2_m}
  =\sum_{\ell\ge |m|}|\langle\psi_{m,\ell}(r,\varepsilon),f\rangle_{L^2_m}|^2 .
$$
Stone's formula on $I$ and exhaustion of positive energies give the isometry on the continuous subspace, extended by zero on the bound subspace. Theorem 1 excludes any atom at zero.

**Step 4. Range.** The interval identity of Step 3 and polarization give $U^*\mathbf1_I U=\mathbf1_I(\widetilde Q_m)$ for $U=U_{c,m}^{\mathrm{sph}}$. Taking the norm squared of $\mathbf1_I Uf-U\mathbf1_I(\widetilde Q_m)f$ shows it vanishes. The closed range therefore reduces every energy multiplier, so its projection is fiberwise. To see that every fiber direction is obtained a.e., use the bound
  $$
  \|(Uf)(\varepsilon)\|_{\ell^2}^2
  \le C_I\|\langle w\rangle f\|^2,
  $$
  from Step 3 and Theorem 1(4), first on test functions. A countable dense family in this weighted space gives one full-measure set where the bounded evaluation maps have image in the range fibers. At such an energy take $f(\xi,\eta)=\alpha(\xi)H_{m,\ell-|m|}(r,\varepsilon;\eta)/(\xi^2-\eta^2)$ with $\alpha\in C_c^\infty(1,\infty)$. Compactly supported approximation in the weighted space justifies the coefficient formula. Angular orthogonality gives only the $\ell$ component, which is nonzero for a suitable $\alpha$ since $\Xi_{m,\ell}$ is nontrivial. The fibers thus contain every basis vector. Exhausting $(0,\infty)$ proves surjectivity. $\square$

**(b) Rotation-covariant wave-matrix basis.** Let
$$
 R^C_{\varepsilon,\ell}(\rho)=\sqrt{\frac{2\mu_e}{\pi k}}\,\frac{F_\ell(\gamma,k\rho)}{\rho},
 \qquad \delta^C_\ell=\arg\Gamma(\ell+1+i\gamma)-\ell\pi/2
$$
be the radial wave and phase for the united-atom operator $Q_0$. Define the fixed transforms $F_0^{\mathrm{in}},F_0^{\mathrm{out}}$ from $P_c(Q_0)L^2_w$ onto $\mathcal K_c=L^2((0,\infty),d\varepsilon;L^2(\mathbb S^2))$ by
$$
\begin{aligned}
 F_0^{\mathrm{in}}(\varepsilon)^*Y_{\ell m}&=-i e^{+i\delta^C_\ell}R^C_{\varepsilon,\ell}(|w|)Y_{\ell m}(\hat w),\\
 F_0^{\mathrm{out}}(\varepsilon)^*Y_{\ell m}&=-i e^{-i\delta^C_\ell}R^C_{\varepsilon,\ell}(|w|)Y_{\ell m}(\hat w).
\end{aligned}
$$
Thus $F_0^{\mathrm{in}*}=F_0^{\mathrm{out}*}S_0$ with $S_0(\varepsilon)Y_{\ell m}=e^{2i\delta_\ell^C}Y_{\ell m}$.

1. At $x\ne0$ the wave operators
   $$
   \Omega^\pm(x)=\operatorname*{s-lim}_{t\to\pm\infty}
       e^{it\widetilde Q_{\mathrm{cc}}(x)}e^{-itQ_0}P_c(Q_0)
   $$
   exist, map $P_c(Q_0)L^2_w$ unitarily onto $P_c(\widetilde Q_{\mathrm{cc}}(x))L^2_w$ and intertwine the two electronic operators. For every $R\in SO(3)$ they obey $\Omega^\pm(Rx)=D(R)\Omega^\pm(x)D(R)^{-1}$.

2. The unitary continuum transforms $U_c^-(x)=F_0^{\mathrm{in}}\Omega^-(x)^*$ and $U_c^+(x)=F_0^{\mathrm{out}}\Omega^+(x)^*$ are single-valued and covariant. Write $\Gamma_x^\pm(\varepsilon)f=(U_c^\pm(x)f)(\varepsilon)$ for their wave matrices on weighted data. $S_x=U_c^+(x)U_c^-(x)^*$ is a decomposable unitary with $\Gamma_x^-=S_x^*\Gamma_x^+$ almost everywhere. All fixed-energy identities below can be used in this a.e. sense. We use the convention
   $$
   \sqrt{\frac{\mu_e}{2\pi k}}\,\rho^{-1}
   \big[e^{-i\theta}g(\hat w)-e^{i\theta}(S_x(\varepsilon)g)(\hat w)\big],
   \qquad \rho=|w|,\quad \theta=k\rho-\gamma\ln(2k\rho)
   $$
   for the leading waves of $\Gamma_x^-(\varepsilon)^*g$, first on finite separated modes and then for energy packets as below.

3. **Change of frame at $x=r\hat e_3$.** Set $d=(Z_1-Z_2)r/(2Z)$ and $Y^{r,\varepsilon}_{m\ell}(\omega)=H_{m,\ell-|m|}(r,\varepsilon;\omega_3)e^{im\phi}/\sqrt{2\pi}$. Then
   $$
   U_{c,m}^\pm=M_m^\pm U_{c,m}^{\mathrm{sph}},\qquad
   M_m^\pm e_\ell=i e^{\pm i\delta_{m,\ell}}e^{\mp ikd\omega_3}Y^{r,\varepsilon}_{m\ell},
   \qquad S_{x,m}=M_m^+(M_m^-)^* .
   $$
   Both $M_m^\pm$ act at fixed energy. The opposite translation phases occur because the prolate coordinates use the midpoint and the Coulomb reference uses the center of charge. For each finite set of labels the columns are $C^2$ in $r$ with values in $H^2(\mathbb S^2)$, with bounds on compact positive $r$ and energy intervals.

*Proof of (b).* The radial normalization for $Q_0$ follows by the same Green function and Stone argument as in (a) on each spherical harmonic. For the reduced radial equation in $d\rho$ the sine amplitude is $\sqrt{2\mu_e/(\pi k)}$ by the Wronskian with the outgoing solution, with phases as in [DLMF §33.2](https://dlmf.nist.gov/33.2), [§33.10](https://dlmf.nist.gov/33.10) and [§33.11](https://dlmf.nist.gov/33.11).

**Comparison of packets.** Work first on an energy interval $I\Subset(0,\infty)$ and a finite set of separated modes. At infinity
$$
 \tfrac r2\xi=\rho-d\hat w_3+O(\rho^{-1}),\qquad
 \eta=\hat w_3+O(\rho^{-1}).
$$
The corresponding angular directions differ by $O(\rho^{-1})$ on the sphere. Resolving the sine of (a) into exponentials thus gives the incoming and outgoing profiles $M^-h$ and $M^+h$ of a standing-wave packet $h$ (the outgoing profile has a minus sign in the convention above). The error per mode is $O(\rho^{-2})$, uniform on $I$, by the Jost estimates and smooth angular functions. This exterior error defines a Hilbert–Schmidt map from $L^2(I)$ to $L^2_w$ for each mode. Applied to $e^{-it\varepsilon}h$ it tends to zero in norm by weak convergence. So does the interior contribution by local compactness of the energy projection (§2.2 and Rellich compactness). The same reasoning applies to the spherical Coulomb waves.

On $\rho>R$ sufficiently large the leading packet operators, after removing $1/\rho$, are
$$
 P_{\pm,t}a=\int_I e^{-it\varepsilon\pm i\theta}
 \sqrt{\frac{\mu_e}{2\pi k}}\,a(\varepsilon,\omega)\,d\varepsilon .
$$
They are uniformly bounded from $L^2(I\times\mathbb S^2)$ to $L^2(d\rho\,d\omega)$. Insert a smooth positive-energy cutoff equal to one on $I$ and use $PP^*$ in $k$. The phase difference is $k(\rho-\rho')-\gamma(k)\ln(\rho/\rho')$ up to sign. Since $|\ln(\rho/\rho')|\le |\rho-\rho'|/R$, two integrations by parts give a kernel bounded by $C(1+|\rho-\rho'|)^{-2}$. Also $P_{+,t}\to0$ strongly as $t\to-\infty$ and $P_{-,t}\to0$ as $t\to+\infty$. For smooth compactly supported energy data the nonstationary phase derivative in $k$ has magnitude $\gtrsim \rho+|t|$ in these limits, so integration by parts gives the assertion, then density suffices.

Consequently the packet comparisons extend by isometry and the uniform bounds to arbitrary $L^2$ data on $I$. For $t\to-\infty$, the evolutions of $U_c^{\mathrm{sph}*}h$ under $\widetilde Q_{\mathrm{cc}}(x)$ and $F_0^{\mathrm{in}*}M^- h$ under $Q_0$ differ by $o(1)$ in $L^2_w$, since their incoming profiles agree. For $t\to+\infty$ use $F_0^{\mathrm{out}*}M^+ h$ instead. The column formulas are unitary since the angular functions are orthonormal and complete and the multipliers have modulus one. Exhausting positive energies gives the two wave operators onto $P_c(\widetilde Q_{\mathrm{cc}}(x))L^2_w$, intertwining and the change of frame. Rotation covariance follows from the defining limits and rotation invariance of $Q_0$.

**Regularity of a finite set of columns.** In the $m$ sector on the sphere the angular operator is $-\Delta_{\mathbb S^2}+c^2\omega_3^2-b\omega_3$. Simplicity and bounded smooth perturbation on the common $H^2$ domain give the stated $r$ regularity of its normalized eigenfunctions with locally consistent real signs. For the radial phase, use $p=r/2$, $s=p\xi$ and $u(s)=\sqrt{s^2-p^2}\,\Xi(s/p)$. The coefficient of $u$ in $u''+V u=0$ is
$$
 V=k^2+\frac{2\mu_e Z}{s}
   +\frac{c^2-\Lambda_{m,\ell-|m|}+ap/s}{s^2-p^2}
   +\frac{(1-m^2)p^2}{(s^2-p^2)^2}.
$$
At fixed $s$ the first two terms are independent of $r$. Relative to the Coulomb equation of degree $\ell$, the remainder and its first two $r$ derivatives are $O(s^{-2})$ uniformly on the compact parameter sets. The real-energy Coulomb fundamental solutions and their first $s$ derivatives are uniformly bounded for large $s$. Thus the tail Volterra operator of (a) and its two $r$ derivatives have norm $O(1/s_0)$ on bounded functions on $[s_0,\infty)$. Taking $s_0$ large and differentiating the convergent inverse gives $C^2$ Jost data at $s_0$ (also for the first $s$ derivative). The regular solution there has $C^2$ data by its Frobenius series with fixed leading coefficient at $\xi=1$ and ordinary ODE dependence. Its real sine and cosine coefficients, obtained by Wronskians, never vanish simultaneously by uniqueness. Their length has a positive minimum on a compact parameter set by continuity. Dividing by this length gives $C^2$ phase factors, independently of any branch cut in the angle. Together with the smooth translation factor this proves the column assertion used in §6.1. $\square$

---

## 4. Angular frames and the radial reduction

Let $x=r\omega_x$ and $(D(R)\phi)(w)=\phi(R^{-1}w)$ for $R\in SO(3)$. For $R\hat e_3=\omega_x$,
$\widetilde Q_{\mathrm{cc}}(x)=D(R)\widetilde Q_{\mathrm{cc}}(r\hat e_3)D(R)^{-1}$.
With $D_S(R)$ the same rotation on the sphere of continuum directions, Theorem 2(b) gives
$$
 U_c^\pm(r\omega_x)D(R)=D_S(R) U_c^\pm(r\hat e_3).
$$
This is the covariance used in §6.1. The two occurrences of a sphere, the direction of the nuclear axis and the continuum multiplicity, have different roles.

### 4.1. Bound-state patches

For spherical angles $(\theta_x,\phi_x)$ use the rotations
$$
 \mathcal R_\pm=R_z(\phi_x)R_y(\theta_x)R_z(\mp\phi_x)
 \quad\text{on}\quad O_\pm=\mathbb S^2\setminus\{\mp\hat e_3\}.
$$
They are smooth on their patches, take $\hat e_3$ to $\omega_x$ and satisfy $\mathcal R_+^{-1}\mathcal R_-=R_z(2\phi_x)$. For the local bound vectors $\psi^\pm_{m,\nu}(x)=D(\mathcal R_\pm)\psi_{m,\nu}(r)$ and their coefficients,
$$
 \psi^-_{m,\nu}=e^{-2im\phi_x}\psi^+_{m,\nu},\qquad
 \Phi^-_{b,m,\nu}=e^{2im\phi_x}\Phi^+_{b,m,\nu}.
$$
Here the signs refer to patches, independently of the choice of wave operator. The coefficient transition has winding $2m$. For $m\ne0$ it cannot be removed by smooth phases on the two patches, since each such phase extends over a hemisphere and has zero boundary winding. We denote the corresponding line bundle by $\mathcal L_m$.

For the $-i\nabla_x$ convention the diagonal connection is
$$
 A_{m,\nu}^\pm=\langle\psi_{m,\nu}^\pm,-i\nabla_x\psi_{m,\nu}^\pm\rangle_w
 =\frac{m(\pm1-\cos\theta_x)}{r\sin\theta_x}\hat e_\phi ,
 \qquad \nabla_x\times A_{m,\nu}=m x/|x|^3 .
$$
Indeed the axial components of $\mathcal R_\pm^{-1}\partial_{\phi_x}\mathcal R_\pm$ and $\mathcal R_\pm^{-1}\partial_{\theta_x}\mathcal R_\pm$ are $\cos\theta_x\mp1$ and zero. The transverse angular momenta change $m$ and have zero expectation in that mode. The normalized real axial radial factors have zero radial diagonal coupling.

### 4.2. Wigner map and angular operator

Write $q=w$ or $y$, $q'=R^{-1}q$. Use the Wigner matrix convention $D^J_{Mm}(R_z(\alpha))=\delta_{Mm}e^{-im\alpha}$. With the radial rescaling $u=r f$ from $r^2dr$ to $dr$, the inverse Wigner map is
$$
 (\mathcal W^{-1}u)(r\omega_x,q)=\frac1r\sum_{J,M_J}\sqrt{\frac{2J+1}{4\pi}}
 \sum_{m=-J}^J\overline{D^J_{M_J,m}(R)}\, u^{J,M_J}_m(r;q').
$$
Here $J=0,1,\ldots$, $|M_J|\le J$, and $u_m$ includes the axial factor $e^{im\phi'}/\sqrt{2\pi}$, so $L_{q',3}u_m=mu_m$. The change $R\mapsto R R_z(\alpha)$ leaves each product invariant. To check unitarity, lift a function to $r\Psi(rR\hat e_3,Rq')$ on $SO(3)$. Its squared norm with normalized Haar measure and $dr\,dq'$ is $1/(4\pi)$ times the physical squared norm. Under right axial rotations the lifted function at $R R_z(\alpha),q'$ is the function at $R,R_z(\alpha)q'$. Wigner orthogonality and completeness on $SO(3)$ now give the displayed expansion with precisely the indicated axial modes. Simultaneous rotations act by left translation, so the rotationally invariant molecular operator reduces in each $(J,M_J)$ sector.

After the body-frame electronic transform $U(r)=\bigoplus_{m=-J}^J U_m(r)$ the sector amplitude space is
$$
 \mathcal H_{\mathrm{amp}}^J=\bigoplus_{m=-J}^J
 L^2((0,\infty),dr;\mathcal K_{b,m}\oplus\mathcal K_{c,m}),\qquad
 \mathcal K_{b,m}=\ell^2(\mathbb Z_{\ge0}^2),\quad
 \mathcal K_{c,m}=L^2((0,\infty),d\varepsilon;\ell^2(\{\ell\ge|m|\})) .
$$
In $w'$ the bound part of $U_m$ is projection onto the basis of Theorem 1. The continuum part can use $U_{c,m}^{\mathrm{sph}}$ or $U_{c,m}^-$ with spherical harmonic coefficients in the multiplicity space. The change to $y'$ is given in Theorem 4(3). These choices use the same sequence spaces with different bases.

For the angular operator put $L'_{q,\pm}=L_{q',1}\pm i L_{q',2}$, $C_\pm(J,m)=\sqrt{J(J+1)-m(m\pm1)}$. On an input of axial number $m$ the diagonal and neighboring outputs of $\mathcal W\mathbf L_x^2\mathcal W^{-1}$ are
$$
 \begin{array}{ll}
 m       & \big(J(J+1)-2m^2+\mathbf L_{q'}^2\big)u_m,\\
 m\pm1   & -C_\pm(J,m)L'_{q,\pm}u_m .
 \end{array}
$$
Terms with zero ladder coefficient are omitted. Indeed $\mathbf L_x^2=\mathbf J^2+\mathbf L_q^2-2\mathbf L_q\cdot\mathbf J$ for $\mathbf J=\mathbf L_x+\mathbf L_q$. The body components of $\mathbf J$ act as $X_a=-i\frac{d}{dt}|_{t=0}$ along $R\mapsto R R_a(t)$ at fixed $q'$. On $\overline{D^J_{M_J,m}}$, $X_3$ gives $m$ and $X_1\mp iX_2$ shifts $m$ to $m\pm1$ with coefficient $C_\pm(J,m)$. In $2\mathbf L_q\cdot\mathbf J$ these shifts multiply $L'_{q,\pm}$, while $2L_{q',3}X_3$ gives $2m^2$. This calculation on finite physical spherical harmonics extends whenever the displayed terms converge in $L^2$, by truncation in the electronic spherical degree. Section 6.1 justifies this for the radial test space.

**Behavior at the origin.** For a smooth compactly supported product $\Psi(x,q)=\chi(x)\varphi(q)$ with $\chi(0)\ne0$ and $\mathbf L_q^2\varphi\ne0$, the term $r^{-2}\mathbf L_q^2\Psi$ fails to be in $L^2$ because $\int_0^1 r^{-2}\,dr=\infty$. For radial $\chi$ the combined nuclear angular operator even vanishes. The full domain comes from the original Hamiltonian. We split the rotational and Coriolis terms on the annuli in Theorem 4(3).

---

## 5. Nuclear derivatives of the electronic transform

The electronic inner product is conjugate linear in the first argument. We write $U^{-*}=(U^-)^*$ and use the same convention for other frame superscripts. We work on a smooth bound-state patch, using $U^\pm=U_b\oplus U_c^\pm$ and $\mathcal K=\mathcal K_b\oplus\mathcal K_c$. For $s=1/2,1$ write
$$
 \mathcal K^s=\mathcal K_b\oplus\mathcal K_c^s,\qquad
 \mathcal K_c^s=L^2((0,\infty),(1+\varepsilon)^{2s}d\varepsilon;L^2(\mathbb S^2)).
$$
Use $\mathcal K_{c,I}=\mathbf1_I\mathcal K_c$, $\mathcal K_{c,\le\Lambda}=\mathcal K_{c,[0,\Lambda]}$ and $\mathcal K_c^{\mathrm{loc}}=\bigcup_{I\Subset(0,\infty)}\mathcal K_{c,I}$ for compact positive intervals $I$. A bound on each $I$ may depend on both endpoints. These energy spaces by themselves impose no angular derivative condition.

### 5.1. Freezing the singularities

Choose $f\in C_c^\infty(B_{1/3}(0))$, equal to one on $B_{1/6}(0)$ and valued in $[0,1]$. For $x_0\ne0$ put
$$
 v_j(w)=\left[-a_1 f\!\left(\frac{w+a_1x_0}{|x_0|}\right)+
 a_2 f\!\left(\frac{w-a_2x_0}{|x_0|}\right)\right]\hat e_j,\qquad
 G_j=v_j\cdot\nabla_w+\tfrac12\operatorname{div}_w v_j .
$$
The two supports are disjoint. For $x$ sufficiently close to $x_0$,
$\theta_x(w)=w+\sum_j (x-x_0)_jv_j(w)$
is a diffeomorphism (the perturbation has Lipschitz constant below one). It translates neighborhoods of the nuclei to their new positions and is the identity for $|w|\ge 2|x_0|$. Write
$$
 W_x u=|\det D\theta_x|^{1/2}u\circ\theta_x,\quad
 A=\widetilde Q_{\mathrm{cc}}(x_0),\quad
 A(x)=W_x\widetilde Q_{\mathrm{cc}}(x)W_x^*,\quad V(x)=A(x)-A.
$$
Here $W_x$ is unitary on $L^2$, $W_{x_0}=1$ and $\partial_{x_j}W_x^*|_{x_0}=-G_j$ strongly from $H^1$ to $L^2$.

Use the weighted spaces $Y=L^2_1=\langle w\rangle^{-1}L^2$ and $X=H^2_{-1}=\langle w\rangle H^2$. The difference $V(x)$ is locally $C^2$ as a map into $\mathcal L(X,Y)$, with $V(x_0)=0$. Indeed the kinetic coefficients change only on a compact set, the singular potentials are fixed near the nuclei, the remaining local coefficients are smooth, and the potential difference and its first two derivatives at infinity are $O(\langle w\rangle^{-3})$ by §2.1. These statements follow by substitution into the differential expression with the common domain $H^2$. In particular,
$$
 B_j=\partial_{x_j}A(x)|_{x_0}=[G_j,A]+V'_j,\qquad
 V'_j=\partial_{x_j}W_{\mathrm{sr}}(x_0;w).
$$
This identity holds in distributions. The inverse-square singularities cancel in $B_j$, which is symmetric on $H^2$ and bounded $X\to Y$. The two terms on the right can be paired separately as forms.

### Theorem 3 (Regularity and the four coupling blocks)

1. $U^\pm(x)$ maps $H^1_w$ and $H^2_w$ isomorphically to $\mathcal K^{1/2}$ and $\mathcal K^1$ respectively, with constants independent of $x\ne0$.

2. For $g\in C_c^\infty((0,\infty))$, $x\mapsto W_x\Omega^\pm(x)g(Q_0)$ is locally norm-$C^2$ into $\mathcal L(L^2_w,H^2_w)$ near $x_0$. Consequently $\Omega^\pm(x)g(Q_0)$ is strongly $C^2$ into $L^2_w$, $C^1$ into $H^1_w$ and continuous into $H^2_w$ on every input. The incoming derivative at $x_0$ is
   $$
   \partial_j\Omega^-(x_0)g(Q_0)=
   \left(-G_j-i\int_{-\infty}^0 e^{iuA}B_j e^{-iuA}\,du\right)\Omega^-(x_0)g(Q_0).
   $$
   Use $+i\int_0^\infty$ for the outgoing derivative. The integrals are strong on the indicated bands, equivalently given by the Abel limits below.

3. Each fixed bound column in a smooth patch has the same $C^2(L^2)\cap C^1(H^1)\cap C^0(H^2)$ regularity. On finite bound data and $\mathcal K_c^{\mathrm{loc}}$ the connection is
   $$
   \mathcal A_j^\pm=\mathcal A_j^{\mathrm{int},\pm}+\mathcal A_j^{0,\pm},
   \qquad
   \mathcal A_j^{\mathrm{int},\pm}=-i U^\pm(\partial_j U^{\pm *}),\qquad
   \mathcal A_j^{0,\pm}=U^\pm i\gamma_{\mathrm{cc}}\partial_{w_j} U^{\pm *}.
   $$
   The recoil term is bounded $\mathcal K^{1/2}\to\mathcal K$ uniformly by part 1. The formulas and bounds in §§5.3–5.5 specify the four intrinsic blocks. In particular the continuum–continuum block in the wave-matrix frame extends from each $\mathcal K_{c,\le\Lambda}$ into $\mathcal K_c$ for $\Lambda<\infty$, with constants locally uniform for $x\ne0$. This extension concerns a first derivative only.

### 5.2. Proof of Theorem 3(1)–(2)

Part 1 follows from §2.2 and Parseval. We prove part 2 using a single reference spectral representation, so that parameter derivatives will act only on $V(x)$ and a bounded inverse.

**Weighted estimates.** Let $R(z)=(A-z)^{-1}$. By Theorem 1(4) and [Skibsted, Theorem 1.2](https://arxiv.org/abs/1106.4654), $R(z)$ has norm-continuous boundary values $Y\to L^2_{-1}$ from each half-plane for $0\le\operatorname{Re} z\le\Lambda$, $|\operatorname{Im} z|\le1$. The same holds into $X$. In fact for bounded $z$ we have
$$
 \|u\|_X\le C\big(\|(A-z)u\|_{L^2_{-1}}+\|u\|_{L^2_{-1}}\big).
$$
To see this, set $v=\langle w\rangle^{-1}u$. Its equation has additional first-order terms with bounded smooth coefficients from the weight. For $v\in L^2$ these terms and the Coulomb potential times $v$ are in $H^{-1}$ by integration by parts and the dual Hardy inequality. Thus $v\in H^1$ by the Fourier estimate for $1-\Delta$. The terms are now in $L^2$ by Hardy, giving $v\in H^2$ with the displayed bound. Apply it also to differences of resolvents. Since $V(x)$ is small $X\to Y$ one has, for $x$ near $x_0$,
$$
 (A(x)-z)^{-1}=R(z)(1+V(x)R(z))^{-1}:Y\to X
$$
by a uniformly convergent Neumann series, first for nonreal $z$, then by limits. Undoing $W_x$ (bounded with its inverse on these weighted spaces) gives local uniformity for the physical operator, including at the lower endpoint.

Put $\mathfrak h=L^2(\mathbb S^2)$ and $\Gamma=\Gamma_{x_0}^-$ for now. For a.e. $0<\lambda\le\Lambda$,
$$
 \|\Gamma(\lambda)f\|_{\mathfrak h}^2
   =\pi^{-1}\operatorname{Im}\langle f,R(\lambda+i0)f\rangle,\qquad
 \|\Gamma(\lambda)^*\|_{\mathcal L(\mathfrak h,X)}\le C_\Lambda .
$$
The first equality follows from Stone's formula and Theorem 2 on a countable dense set in $Y$, then by continuity. The adjoint initially takes values in $L^2_{-1}$, solves $(A-\lambda)u=0$ distributionally by intertwining, and hence satisfies the weighted estimate. The same argument applies to $\Gamma^+$ and locally uniformly to nearby geometries. These estimates are essential bounds in energy and do not assign a separate channel at $\lambda=0$.

**Superposition of resolvents.** Fix $I\Subset\operatorname{int} I'\subset I'\Subset(0,\infty)$, with $\operatorname{supp}g\subset I$. For $b\in L^2(I;Y)$ define
$$
 T_\eta b=\int_I R(\lambda+i\eta)b(\lambda)\,d\lambda\qquad (0<\eta\le1).
$$
These operators are uniformly bounded into $H^2_w$ and have a strong limit $T_0$. On the spectral complement of $I'$ this follows from the gap, since $(s+M_*)/(s-\lambda-i\eta)$ is uniformly bounded there for $M_*=2\mu_e Z^2+1$ and $s\in\sigma(A)\setminus I'$. On $I'$ the transform of $T_\eta b$ at $s$ is
$$
 \Gamma(s)\int_I\frac{b(\lambda)}{s-\lambda-i\eta}\,d\lambda .
$$
Extend $b$ by zero. The convolution with $(t-i\eta)^{-1}$ is uniformly bounded on $L^2(\mathbb R;Y)$ and tends strongly to the principal value plus $i\pi$ times the identity. This follows by Fourier transformation, since the multipliers are bounded by $2\pi$ and converge pointwise a.e. The bound on $\Gamma(s)$ gives $L^2$ convergence on $I'$, which implies $H^2_w$ convergence there by part 1.

**Differentiation.** Write $F=\Omega^-(x_0)g(Q_0)$, $f=Fh$, $u_\lambda=\Gamma(\lambda)^*(U_c^-(x_0)f)(\lambda)$. Then $h\mapsto u_\bullet$ is bounded into $L^2(I;X)$ and $e^{-itA}f=\int_I e^{-it\lambda}u_\lambda\,d\lambda$ in $X$. The strong limit of $e^{itA(x)}e^{-itA}f$ as $t\to-\infty$ is $W_x\Omega^-(x)g(Q_0)h$ by Theorem 2 and the wave operator chain rule. Indeed $(W_x^*-1)\mathbf1_I(A)$ is compact by local compactness and $e^{-itA}f\rightharpoonup0$. Duhamel's identity and the Abel average give
$$
\begin{aligned}
 \eta\int_{-\infty}^0 e^{\eta t}e^{itA(x)}e^{-itA}f\,dt
 &= f-i\int_{-\infty}^0 e^{\eta t}e^{itA(x)}V(x)e^{-itA}f\,dt\\
 &= f-T_\eta\left[(1+V(x)R(\lambda+i\eta))^{-1}V(x)u_\lambda\right].
\end{aligned}
$$
The exchanges at $\eta>0$ follow from the exponential damping and $V(x)u_\bullet\in L^1(I;Y)$. The bracket converges in $L^2(I;Y)$ using the uniform boundary values. Therefore
$$
 W_x\Omega^-(x)g(Q_0)h
 = f-T_0\left[(1+V(x)R(\lambda+i0))^{-1}V(x)u_\lambda\right].
$$
The bracket depends $C^2$ in operator norm on $x$ as a map of $h$ into $L^2(I;Y)$, by the uniform inverse bound and §5.1. This proves the norm assertion without differentiating a limit of time integrals. At $x_0$ the derivative of the bracket is just $B_j u_\lambda$. The strong improper integral version follows too. On $I'$ replacing Abel damping by integration over $[-T,0]$ gives Fourier projections onto increasing intervals and the same strong limit. Off $I'$ the extra endpoint term is a unitary times the Fourier integral of $\mathbf1_{\mathbb R\setminus I'}(A)R(\lambda)B_j u_\lambda$ with the resolvent restricted to that complement. It tends to zero by the vector-valued Riemann–Lebesgue lemma. The outgoing case uses positive times and $R(\lambda-i0)$. Finally, differentiating the inverse diffeomorphism loses at most one electronic derivative per derivative in $x$, by the chain rule first on smooth functions and then by density in $H^2$. This gives exactly the strong regularity of part 2.

### 5.3. Proof of Theorem 3(3) for bound inputs and outputs

**Bound regularity.** In the axial geometry put $v_r(u)=r^{3/2}\psi_{m,\nu}(r;ru)$ using the physical charge-center electronic coordinate. Theorem 1(3) gives analytic $L^2$ dependence in these fixed scaled coordinates. Write $T=-\Delta_u/(2\mu_e)$, $V_*=\widetilde V_{\mathrm{cc}}(\hat e_3;u)$ and $e_r=r^2\widetilde\lambda_{m,\nu}(r)<0$. The equation is $(T+rV_*)v_r=e_r v_r$. Applying $(T+rV_*+C)^{-1}$ to $(e_r+C)v_r$ with $C$ sufficiently large on a compact radial interval gives analytic $H^2$ dependence by the common domain and the resolvent identity. The same holds in $\langle u\rangle^{-2}H^2$. Indeed $V_*$ maps $\langle u\rangle^{-j}H^2$ into $\langle u\rangle^{-j-1}L^2$ for $j=0,1$ by Hardy and its decay. The free resolvent $(T-e_r)^{-1}$ maps the latter into $\langle u\rangle^{-j-1}H^2$ locally analytically, by differentiating the Fourier multiplier up to twice in momentum, since $e_r$ stays strictly negative. Apply $v_r=-(T-e_r)^{-1}rV_*v_r$ twice. Undoing the dilation and applying $D(\mathcal R_\pm)$ now permits two nuclear derivatives into $L^2$ and one into $H^1$. Each derivative costs at most one spatial derivative and one power of $\langle u\rangle$. Smooth compactly supported approximation in the weighted norm justifies the chain rule.

**Bound–bound.** Suppress the angular label in $\nu$ in three dimensions. In a local frame
$$
 (\mathcal A^{\mathrm{int},-}_{bb,j})_{\nu\nu'}
 =\langle\psi_\nu,-i\partial_j\psi_{\nu'}\rangle
 =\frac{i\langle\psi_\nu,V'_j\psi_{\nu'}\rangle}
 {\widetilde\lambda_\nu-\widetilde\lambda_{\nu'}}
 \quad (\widetilde\lambda_\nu\ne\widetilde\lambda_{\nu'}).
$$
Use the first expression at degeneracy. The quotient follows by differentiating the eigenvalue equation in forms, as $|w-c|^{-2}$ is controlled in pairings by Hardy on each factor. In particular translation of the potential can be differentiated on fixed $H^1$ test pairs by smooth approximation using this uniform bound. In the axial frame the real radial choice gives zero diagonal for $-i\partial_r$ and analytic radial matrix elements $a^{(1)}_{m;\nu\nu'}=\langle\psi_{m,\nu},-i\partial_r\psi_{m,\nu'}\rangle$ at fixed $w'$ by the dilation argument. Each column and row is square summable by Parseval and differentiated orthogonality.

**Continuum–bound and bound–continuum.** The column and its adjoint row are
$$
\begin{aligned}
 d^-_{\nu,j}(x;\varepsilon)
  &=(U_c^-(-i\partial_j\psi_\nu))(\varepsilon)
  =\frac{i\,\Gamma_x^-(\varepsilon)V'_j\psi_\nu}{\varepsilon-\widetilde\lambda_\nu}
   \in\mathcal K_c^{1/2}\quad\text{as a function of energy},\\
 (\mathcal A^{\mathrm{int},-}_{bc,j}\Phi_c)_\nu
  &=\langle d^-_{\nu,j},\Phi_c\rangle_{\mathcal K_c}.
\end{aligned}
$$
Here and below $V'_j$ in a wave matrix denotes the form pairing. To obtain the quotient test the differentiated bound equation against inverse continuum packets on a positive band and use §5.2 there. Membership follows from part 1 and bound regularity. The row formula follows by differentiating orthogonality and is absolutely convergent by Cauchy–Schwarz for every $\Phi_c\in\mathcal K_c$. For all bound outputs together, $\mathcal A^{\mathrm{int},-}_{bc,j}$ is bounded on each $\mathcal K_{c,I}$ by part 2. Section 5.4 treats the unbounded energy tail.

At $r\hat e_3$, with the standing-wave transform, the corresponding radial column is
$$
 d_{m,\nu}(r;\varepsilon,\ell)=
 \frac{i\langle\psi_{m,\ell}(r,\varepsilon),(\partial_r\widetilde V_{\mathrm{cc}})\psi_{m,\nu}(r)\rangle}
      {\varepsilon-\widetilde\lambda_{m,\nu}(r)}.
$$
Here $\partial_r$ holds $w'$ fixed throughout. By Parseval the intrinsic radial diagonal Born–Oppenheimer correction (DBOC), before the factor $1/(2\mu)$, satisfies
$$
 \|\partial_r\psi_{m,\nu}\|^2
 =\sum_{\nu'} |a^{(1)}_{m;\nu'\nu}|^2+
   \sum_{\ell\ge |m|}\int_0^\infty |d_{m,\nu}(r;\varepsilon,\ell)|^2\,d\varepsilon .
$$

### 5.4. Continuum–continuum action and bounds

At $x=x_0$ write
$$
 K_j^\pm(s,\lambda)=\Gamma_x^\pm(s)V'_j\Gamma_x^\pm(\lambda)^*.
$$
With the energy variables $(s,\lambda)$ denoting output and input, respectively, the incoming action is
$$
 (\mathcal A^{\mathrm{int},-}_{cc,j}\Phi_c)(s)=
 -\pi K_j^-(s,s)\Phi_c(s)
 +i\,\mathrm{p.v.}\!\int_0^\infty\frac{K_j^-(s,\lambda)\Phi_c(\lambda)}{s-\lambda}\,d\lambda .
$$
Equivalently the kernel is $i K_j^-/(s-\lambda-i0)$. For the outgoing frame use $i K_j^+/(s-\lambda+i0)$ with diagonal $+\pi K_j^+$. The principal value is an $L^2$ limit.

To verify the formula, multiply the derivative of §5.2 on the left by $-iU^-$, initially for input in $\mathcal K_{c,I}$. This gives the transformed $iG_j$ and the kernel $i\widehat B_j(s,\lambda)/(s-\lambda-i0)$, with the hat denoting spectral matrix elements. In those elements
$$
 \widehat B_j(s,\lambda)=(\lambda-s)\widehat G_j(s,\lambda)+K_j^-(s,\lambda)
$$
by §5.1 and integration by parts on the compact support of $G_j$. The generalized solutions are locally $H^2$ by §5.2. The term in $\widehat G_j$ cancels $iG_j$ because $(s-\lambda)/(s-\lambda-i0)=1$. For instance on finite bands the residual factor $i\eta/(s-\lambda-i\eta)$ tends to zero a.e., is bounded by one and multiplies a bounded kernel, so convergence follows by dominated convergence. The outgoing calculation uses the opposite half-plane.

**Finite input energies, including the threshold.** Factor
$$
 C_j(s)=|V'_j|^{1/2}\Gamma_x^-(s)^*,\qquad
 K_j^-(s,\lambda)=C_j(s)^*\operatorname{sgn}(V'_j)C_j(\lambda).
$$
Here $|V'_j|^{1/2}:X\to L^2$ is bounded by local Hardy at the nuclei and the $O(\langle w\rangle^{-3/2})$ decay outside. Section 5.2 bounds $C_j(s)$ uniformly a.e. on $[0,4\Lambda]$, locally uniformly in $x$. On this output band the principal value is therefore the ordinary Hilbert transform of a zero-extended $L^2_w$-valued function between bounded multiplication operators. This proves the bound for input $[0,\Lambda]$, including the diagonal term, on that output band. The same proof applies in the outgoing frame.

For higher outputs return to the expression before cancellation. The $G_j$ term maps $H^1_w\to L^2_w$ and part 1 controls it. Let $P_D=\mathbf1_D(A)$ and $C_0=\|B_j(A+M_*)^{-1}\|$. For spectral sets $D,F$ with $\inf D>\sup F$ and $F$ bounded, the off-diagonal kernel $\widehat B_j(s,\lambda)/(s-\lambda)$ is represented by
$$
 \int_0^\infty P_D e^{-tA} B_j e^{tA}P_F\,dt,\qquad
 \left\|\int_0^\infty\cdots\,dt\right\|
 \le C_0\frac{\sup F+M_*}{\inf D-\sup F}.
$$
This follows by the scalar Laplace integral and the spectral theorem, or directly by the separated resolvent integral in §5.2. With $D=(4\Lambda,\infty)$ and $F=[0,\Lambda]$ the bound is $C_0(\Lambda+M_*)/(3\Lambda)$. Density of positive compact bands now gives the asserted $\mathcal K_{c,\le\Lambda}\to\mathcal K_c$ extension, with no uniform assertion as $\Lambda\to\infty$.

The same argument for dyadic $P_k=P_{[2^k,2^{k+1})}$ gives
$$
 \|P_k(\mathcal A^{\mathrm{int},-}_{cc,j}-U_c^-iG_j U_c^{-*})P_{k'}\|
 \le 4(1+M_*)C_0\,2^{-|k-k'|},
 \qquad k,k'\ge0,\quad |k-k'|\ge2 ,
$$
identifying the projections with their spectral images. Use adjoints for the reverse ordering. For $D=[1,\infty)$ and $F=\sigma(A)\cap(-\infty,0)$, the bound is at most $M_* C_0$. By adjunction this controls the high-energy input to the bound subspace, and $P_b iG_j$ is bounded by adjunction from $G_jP_b$. Hence $\mathcal A^{\mathrm{int},-}_{bc,j}\mathbf1_{[1,\infty)}$ and its adjoint are bounded without an energy weight. This does not bound the simultaneous Rydberg and low-continuum limit.

**Diagonal scattering term.** On compact positive bands differentiate $S_x=U_c^+ U_c^{-*}$ in matrix elements, using part 2 on the two inverse transforms. Suppressing $j$ and the intrinsic label gives
$$
 \partial_j S_x=i(S_x\mathcal A^-_{cc}-\mathcal A^+_{cc}S_x).
$$
Since $K^+(s,\lambda)=S_x(s)K^-(s,\lambda)S_x(\lambda)^*$, the two principal values cancel, also for symmetric truncations. Thus in the sense of multiplication operators on these bands
$$
 -\pi K_j^-(s,s)=-\tfrac i2 S_x(s)^*\partial_j S_x(s),\qquad
 +\pi K_j^+(s,s)=+\tfrac i2(\partial_j S_x(s))S_x(s)^*.
$$

### 5.5. The radial connection in the standing-wave frame

Let $M=1_b\oplus M_m^-$ at $x=r\hat e_3$. On finite labels and positive compact bands the radial change of frame is
$$
 \mathcal A_r^{\mathrm{sph}}=M^*\mathcal A_r^-M-iM^*\partial_r M .
$$
Both terms act on the specified inputs by Theorem 2(b) and part 2. This formula includes unequal charges. Use the intrinsic connection for fixed $w'$ or add the recoil term for fixed $y'$ as in Theorem 4(3).

For $Z_1=Z_2$ at fixed $w'=\tilde y'$, put $H_\ell=H_{m,\ell-|m|}$, $\delta_\ell=\delta_{m,\ell}$ and
$$
 K^{\mathrm{sph}}_{\ell\ell'}(s,\lambda)
 =\langle\psi_{m,\ell}(r,s),(\partial_r\widetilde V_{\mathrm{cc}})\psi_{m,\ell'}(r,\lambda)\rangle .
$$
If the nuclear masses differ, the Jacobi equation at fixed $y'$ also includes the recoil term of Theorem 4(3). The **intrinsic** continuum block at fixed $w'$ is
$$
\begin{aligned}
 (\mathcal A^{\mathrm{sph}}_{r,cc}\Phi)_\ell(s)
 ={}&-i\sum_{\ell'\ne\ell}\cos(\delta_\ell-\delta_{\ell'})
   \langle H_\ell,\partial_r H_{\ell'}\rangle\Phi_{\ell'}(s)\\
 &+i\sum_{\ell'}\mathrm{p.v.}\!\int_0^\infty
       \frac{K^{\mathrm{sph}}_{\ell\ell'}(s,\lambda)}{s-\lambda}\Phi_{\ell'}(\lambda)\,d\lambda .
\end{aligned}
$$
Indeed $M_m^- e_\ell=i e^{-i\delta_\ell}Y^{r,s}_{m\ell}$ and the term $-iM^*\partial_r M$ adds $-\partial_r\delta_\ell$ on the diagonal and $-i e^{i(\delta_\ell-\delta_{\ell'})}\langle H_\ell,\partial_r H_{\ell'}\rangle$ off it. Combine these with $-\pi K^{\mathrm{sph}}(s,s)$ using
$$
 K^{\mathrm{sph}}_{\ell\ell}(s,s)=-\pi^{-1}\partial_r\sigma_{m,\ell},\qquad
 K^{\mathrm{sph}}_{\ell\ell'}(s,s)=\pi^{-1}\sin(\delta_\ell-\delta_{\ell'})
     \langle H_\ell,\partial_r H_{\ell'}\rangle\quad(\ell\ne\ell').
$$
These last two identities also hold for unequal charges **when the potential derivative is taken at fixed midpoint coordinate**. To see this, differentiate the equation for $\psi_{\ell'}$ at fixed energy, and apply Green's identity with $\psi_\ell$ on the ball of midpoint radius $P$. The potential matrix element on this ball equals
$$
 \frac{1}{2\mu_e}\int_{|\tilde y|=P}
 \big[\bar\psi_\ell\partial_P\partial_r\psi_{\ell'}
       -(\partial_P\bar\psi_\ell)\partial_r\psi_{\ell'}\big]dS .
$$
The singularities give no surface terms. Locally the regular separated factors after removing $(\xi^2-1)^{|m|/2}(1-\eta^2)^{|m|/2}e^{im\phi}$ are smooth in the two distances, and the removed factor is a coordinate polynomial times an $r$-dependent constant. Thus first derivatives are bounded and mixed second derivatives are at worst inverse distance. At infinity the midpoint derivative of the potential is $O(P^{-2})$ or better, so the integral converges absolutely. Inserting the sine asymptotics with amplitude $\sqrt{2\mu_e/(\pi k)}/P$ gives the two identities as $P\to\infty$. The differentiated remainder is $O(P^{-2})$ for the derivatives used here by the fixed-$s=p\xi$ Volterra estimates in Theorem 2(b) and the radial ODE, since $p\xi=P+O(P^{-1})$ in midpoint coordinates. For unequal charges the translation in Theorem 2(b) must be retained when returning to the charge-center frame. $\square$

---

## 6. The coupled stationary equations

Write $\Psi_{\mathrm{cc}}=T_{\mathrm{cc}}\Psi$, $\Phi=U^-\Psi_{\mathrm{cc}}$. In a bound-state patch and for almost every $x$ the amplitudes are
$$
 \Phi_{b,\nu}(x)=\langle\psi_\nu(x),\Psi_{\mathrm{cc}}(x)\rangle_w,\qquad
 \Phi_c(x,\varepsilon)=\big(U_c^-(x)\Psi_{\mathrm{cc}}(x)\big)(\varepsilon)\in L^2(\mathbb S^2).
$$
The inverse reads
$$
 \Psi_{\mathrm{cc}}(x)=\sum_\nu\psi_\nu(x)\Phi_{b,\nu}(x)
   +\int_0^\infty \Gamma_x^-(\varepsilon)^*\Phi_c(x,\varepsilon)\,d\varepsilon
$$
in the spectral $L^2$ sense (limits of finite sums and packets). Theorem 3 gives measurability by approximation on this dense class. We write $L^2_x(\mathcal K)$ for the amplitude space, with the bound components understood as sections as in §4.1. The value of a fiber at $x=0$ is immaterial. With $V_{nn}=Z_1Z_2/|x|$,
$$
 (\widehat Q_b\Phi_b)_\nu=(\widetilde\lambda_\nu+V_{nn})\Phi_{b,\nu},
 \qquad (\widehat Q_c\Phi_c)(\varepsilon)=(\varepsilon+V_{nn})\Phi_c(\varepsilon).
$$
Set $\widehat Q=\widehat Q_b\oplus\widehat Q_c$, $\Pi=-i\nabla_x+i\gamma_{\mathrm{cc}}\nabla_w$ and $\mathcal D_x^-=U^-\Pi U^{-*}$. To define a transported derivative, take the distributional derivative of the reconstructed wavefunction and require the result to be in $L^2$ before applying $U^-$. Use the same convention for $(\mathcal D_x^-)^2=U^-\Pi^2 U^{-*}$.

### Theorem 4 (Born–Huang equations and their domains)

1. **Full operator.** $H\Psi=E\Psi$ in $D(H)$ is unitarily equivalent to
   $$
   \widehat H^-\Phi=E\Phi,\qquad
   \widehat H^-=\tfrac1{2\mu}(\mathcal D_x^-)^2+\widehat Q,\qquad
   D(\widehat H^-)=U^-H^2(\mathbb R^6_{x,w}).
   $$
   Equivalently $\Phi\in L^2_x(\mathcal K^1)$ and $(\mathcal D_x^-)^2\Phi\in L^2_x(\mathcal K)$. The form domain $U^- H^1$ is characterized by $\Phi\in L^2_x(\mathcal K^{1/2})$ and $\mathcal D_x^-\Phi\in L^2_x(\mathcal K)^3$. Indeed Theorem 3(1) supplies the electronic Sobolev norms and in Fourier variables $|p_x|^2\le 2|p_x-\gamma_{\mathrm{cc}}p_w|^2+2\gamma_{\mathrm{cc}}^2|p_w|^2$. Hardy in $x$ controls $V_{nn}$.

2. **Three-dimensional block equations.** Let $\mathcal D_0$ consist of finitely many smooth compactly supported bound sections and $\Phi_c\in C_c^\infty(\mathbb R^3\setminus\{0\};\mathcal K_{c,I})$ for some $I\Subset(0,\infty)$, all supported away from $x=0$. This space is dense in $L^2_x(\mathcal K)$ and lies in $D(\widehat H^-)$. With
   $$
   D_{\alpha\beta}=\delta_{\alpha\beta}(-i\nabla_x)+\mathcal A^-_{\alpha\beta},
   \qquad \alpha,\beta\in\{b,c\},
   $$
   the stationary equation on these inputs takes the form
   $$
   \begin{aligned}
   (T_{bb}/(2\mu)+\widehat Q_b)\Phi_b+T_{bc}\Phi_c/(2\mu)&=E\Phi_b,\\
   T_{cb}\Phi_b/(2\mu)+(T_{cc}/(2\mu)+\widehat Q_c)\Phi_c&=E\Phi_c,\\
   T_{\alpha\beta}&=D_{\alpha b}\!\cdot D_{b\beta}+D_{\alpha c}\!\cdot D_{c\beta}.
   \end{aligned}
   $$
   Each $T_{\alpha\beta}$ denotes a **grouped** second derivative, with the precise action and the pairing of its summands in §6.2. For example $T_{bc}=D_{bb}\cdot\mathcal A_{bc}^-+\mathcal A_{bc}^-\cdot D_{cc}$. The output equation for the continuum is in $L^2$, hence holds for a.e. $\varepsilon$ with values in $L^2_x(L^2(\mathbb S^2))$. Parts 2 and 3 specify the action on test vectors. A solution on the full domain in part 1 need not belong to either test space.

3. **Radial equations in a fixed $(J,M_J)$ sector.** Use the Jacobi electronic coordinate $q=y$, which equals $w$ when $\gamma_{\mathrm{cc}}=0$. Write $U(r)=\bigoplus_{|m|\le J}U_m(r)$ for the electronic transform in the body frame of §4.2. For $\gamma_{\mathrm{cc}}\ne0$ use the translated transform $U_m^y(r)=U_m^w(r)T_r$, where $(T_r f)(w')=f(w'+\gamma_{\mathrm{cc}}r\hat e_3)$. Take either the incoming frame (index $\ell$ in the fixed spherical harmonics $Y_{\ell m}$) or the standing-wave frame (index $\ell$ of Theorem 2(a)). In each case write $\mathcal W_{J,M_J}^{-1}$ for the corresponding summand of the inverse Wigner map with $q=y$. The operator domain in this frame is
   $$
   D(\widehat H^J)=\{\Phi^J\in\mathcal H_{\mathrm{amp}}^J:\,
   \mathcal W_{J,M_J}^{-1} U^*\Phi^J\in H^2(\mathbb R^6_{x,y})\}.
   $$
   The test domain below uses the labels of the chosen frame. The two finite-label restrictions need not select the same vectors.

   **Definition of $\mathcal D_0^J$.** Choose finite sets $F_m\subset\mathbb Z_{\ge0}^2$, an integer $L\ge J$ and an interval $I=[\varepsilon_1,\varepsilon_2]$ with $0<\varepsilon_1<\varepsilon_2<\infty$. Define $\mathcal D_0^J$ as the union over these choices of
   $$
   \bigoplus_{m=-J}^J C_c^\infty\!\left((0,\infty)_r\,;\,
       \mathbb C^{F_m}\oplus
       L^2\!\left(I,d\varepsilon\,;\,\mathbb C^{\{ |m|,\ldots,L\}}\right)\right).
   $$
   Extend by zero in the omitted labels and energies. For each vector the cutoffs are common to its entire support in $r$ and $\varepsilon$. The cutoff $L$ may grow along an approximating sequence. The cutoff restricts only the test input. The Hamiltonian still acts into the full sector.

   Then $\mathcal D_0^J$ is dense in $\mathcal H_{\mathrm{amp}}^J$ and $\mathcal D_0^J\subset D(\widehat H^J)$, where $\widehat H^J$ is the unitary image of $H$ restricted to this sector. Section 6.1 proves both statements. On this test domain the action in the stationary equation is
   $$
   \left[\frac{1}{2\mu}(-i\partial_r+\mathcal A_r)^2+
   \frac{J(J+1)-2m^2+\mathcal M_{\mathrm{rot}}-\mathcal M_{\mathrm{cor}}^J}{2\mu r^2}
   +\widehat Q(r)-E\right]\Phi^J=0.
   $$
   Here $m$ in the diagonal part acts by multiplication. The angular terms are $\mathcal M_{\mathrm{rot}}=U\mathbf L_{q'}^2 U^*$ and $\mathcal M_{\mathrm{cor}}^J=U(C_+(J,m)L'_{q,+}+C_-(J,m)L'_{q,-})U^*$ with $m$ the input index in each ladder coefficient. The radial connection $\mathcal A_r=-iU(\partial_r U^*)$ at fixed $q'$ is block diagonal in $m$. In the incoming frame it is the axial component of Theorem 3(3), including $U^w i\gamma_{\mathrm{cc}}\partial_{w'_3} U^{w*}$ from $T_r$. For the standing-wave frame use the change of basis in Theorem 2(b), differentiating the basis as well. The square means $U(-\partial_r^2)U^*$ on radially rescaled functions in $L^2(dr)$. For $\gamma_{\mathrm{cc}}\ne0$ the angular expression uses $\mathbf L_{y'}$. In particular
   $$
   T_r\mathbf L_{y'} T_r^*=(w'+\gamma_{\mathrm{cc}}r\hat e_3)\times(-i\nabla_{w'}).
   $$
   This and the radial recoil account for the shear in §2.1.

4. **Weak equation through coalescence.** A vector in the form domain of part 1 solves the full operator equation if and only if for all $\widetilde\Phi\in U^-(\mathcal C_0)$,
   $$
   \tfrac1{2\mu}\langle\mathcal D_x^-\widetilde\Phi,\mathcal D_x^-\Phi\rangle+
   \widehat{\mathfrak q}[\widetilde\Phi,\Phi]
   =E\langle\widetilde\Phi,\Phi\rangle ,
   $$
   where $\widehat{\mathfrak q}$ is the form pairing with the two diagonal multipliers $\widehat Q_b,\widehat Q_c$. This follows from Proposition 1 by unitarity. The local version of Proposition 1 is a statement in physical coordinates. For a local amplitude version one needs electronic square integrability and electronic form regularity locally in $x$. Mere $H^2_{\mathrm{loc}}$ in all six coordinates does not supply these conditions.

### 6.1. Proof of Theorem 4(3) on the radial test domain

**Density.** The union is a vector space since two sets of cutoffs admit a common enlargement. In the $dr$ norm of §4.2 take $F_m=\{0,\ldots,n\}^2$, $L=J+n$ and $I=[1/n,n]$ for $n\ge2$. The discarded norm tends to zero by square summability and dominated convergence. In the remaining spaces, finite sums of smooth compactly supported radial functions times fixed fiber vectors are dense by tensor product density. These approximants belong to $\mathcal D_0^J$. This is Hilbert space density. No form or operator core assertion is made for this domain.

**Inclusion.** Reconstruct first in $w$ on an annulus $0<a\le r\le b<\infty$ containing the radial support. On a smooth rotation patch choose $R\hat e_3=\omega_x$, write $D_{\!S}(R)g(\omega)=g(R^{-1}\omega)$, and put
$$
b_m(x)=\frac{1}{r}\sqrt{\frac{2J+1}{4\pi}}\,\overline{D^J_{M_J,m}(R)}.
$$
By §4.2 and covariance in Theorem 2(b), the laboratory incoming amplitude of a continuum component is
$$
 b_m(x)\,\Phi^J_{c,m,\ell}(r,\varepsilon)\,
 D_{\!S}(R)B_{m\ell}(r,\varepsilon),\qquad
 B_{m\ell}=Y_{\ell m}\quad\text{or}\quad M_m^-(r,\varepsilon)e_\ell
$$
for incoming or standing-wave data, respectively. Under $R\mapsto R R_z(\alpha)$ the two angular factors acquire opposite phases $e^{im\alpha}$ and $e^{-im\alpha}$. Thus this lift is independent of the section, including at the poles. In the incoming case the rotations stay in a finite spherical harmonic space. In the standing-wave case Theorem 2(b) bounds $B_{m\ell}$ and its first two $r$ derivatives in $H^2(\mathbb S^2)$ on $[a,b]\times I$. Each rotation derivative applies a smooth first-order tangential vector field, so all mixed derivatives of total order at most two are bounded in $L^2(\mathbb S^2)$. This step uses the angular profiles because the prolate index generally does not diagonalize $\mathbf L_{w'}^2$.

More explicitly, for the displayed lifted summand $a_{m\ell}$ on a compact subpatch, the chain rule gives
$$
 \|\partial_x^\alpha a_{m\ell}(x)\|_{L^2(I;L^2(\mathbb S^2))}
 \le C\sum_{j=0}^{|\alpha|}\|\partial_r^j\Phi^J_{c,m,\ell}(r,\cdot)\|_{L^2(I)},
 \qquad |\alpha|\le2 .
$$
The constant may depend on $L$ and on the annulus. The finite sum is $C_c^2$ in $x$ by the product rule and dominated convergence on a finite patch cover. No energy derivative of the amplitudes is required. Choose $g\in C_c^\infty((0,\infty))$ equal to one on $I$. On this band $U_c^-(x)^*=\Omega^-(x)g(Q_0)F_0^{\mathrm{in}*}$. Applying it gives a continuum reconstruction in
$$
 C_c^2(x;L^2_w)\ \cap\ C_c^1(x;H^1_w)\ \cap\ C_c^0(x;H^2_w)
$$
by Theorem 3(2) and the product rule (the strong derivatives are locally uniformly bounded). The finitely many bound terms $b_m\Phi^J_{b,m,\nu}D(R)\psi_{m,\nu}(r)$ have the same regularity by Theorem 3(3) on the patches of §4.1. The three spaces control the $xx$, $xw$ and $ww$ derivatives, respectively. Integrating the bounds on the annulus gives
$$
 \|\Psi_{\mathrm{cc}}\|_{H^2(\mathbb R^6_{x,w})}
 \le C\sum_{j=0}^2\|\partial_r^j\Phi^J\|_{\mathcal H_{\mathrm{amp}}^J}
$$
for the fixed supports and labels. The inverse shear to $y$ preserves $H^2$ and intertwines simultaneous rotations because $R(y-\gamma_{\mathrm{cc}}x)=Ry-\gamma_{\mathrm{cc}}Rx$. In body coordinates it replaces $w'$ by $y'-\gamma_{\mathrm{cc}}r\hat e_3$, exactly the action of $T_r^*$. Thus $T_{\mathrm{cc}}^*\Psi_{\mathrm{cc}}=\mathcal W_{J,M_J}^{-1}U^*\Phi^J$ lies in $H^2$ in the specified sector. This gives $\mathcal D_0^J\subset D(\widehat H^J)$.

**Action.** On the annulus $\mathbf L_x^2\Psi\in L^2$ by $H^2$ regularity. In the coupled spherical harmonic expansion with nuclear and electronic degrees $l_x,l_q$, the triangle rule gives $l_q\le l_x+J$. Thus $l_q(l_q+1)\le 2l_x(l_x+1)+2J(J+1)$, which after squaring and summing controls $\mathbf L_q^2\Psi$ in $L^2$ and hence also the body-frame ladder terms. Multiplication by $r^{-2}$ is bounded on the support. The rescaling $u=r f$ turns the radial Laplacian into $\partial_r^2$ at fixed body electronic coordinate. In particular $U^*\Phi^J$ has two $L^2$ radial derivatives, since the rotations in $\mathcal W$ are independent of $r$ and the support avoids $r=0$. Applying §4.2 now gives the stated action, with the radial square kept together. $\square$

**Why the angular cutoff matters.** For $J=m=0$ take nonzero smooth compactly supported $\chi(r),h(\varepsilon)$ away from zero and incoming coefficients $\chi h/\ell$ for $\ell\ge1$. Choose $I$ containing the support of $h$. After removing the common radial and energy factors, the squared norm through $L$ is $\sum_{\ell=1}^L\ell^{-2}$, whereas the angular form is
$$
 \sum_{\ell=1}^L\frac{\ell(\ell+1)}{\ell^2}
 = L+\sum_{\ell=1}^L\frac1\ell\ \longrightarrow\ \infty.
$$
Indeed $D_{\!S}(R)Y_{\ell 0}$ has degree $\ell$ in $\omega_x$ by the addition theorem. Including the other factors multiplies the angular form by $\|\chi/r\|_{L^2(dr)}^2\|h\|_{L^2(d\varepsilon)}^2>0$ in the nuclear gradient norm. If the reconstruction were in $H^1$, its laboratory amplitude on $I$ would belong to $H_x^1$. To see this, Theorem 3(2) bounds the first derivative of $U_c^-(x)^*\mathbf1_I$ locally uniformly on unit vectors. Integration along short line segments and adjunction give a local operator-norm Lipschitz bound for $\mathbf1_I U_c^-(x)$. The difference quotient product rule then gives the stated $H_x^1$ implication, contradicting the divergence.

For the standing-wave frame, expand the zonal profile at each $(r,\varepsilon)$ into ordinary $Y_{j0}$. The same addition theorem equates finiteness of the angular form to membership of that profile in $H^1(\mathbb S^2)$. The spheroidal angular operator differs from the spherical one by bounded multiplication, with eigenvalues $\ell(\ell+1)+O(1)$ on the band. Its form domain is the same angular $H^1$, preserved by the smooth translation phase in $M_0^-$, and the channel phases do not change coefficient moduli. Thus the $1/\ell$ sequence fails the angular form test in this frame as well wherever $\chi h\ne0$.

### 6.2. Three-dimensional test domain and block interpretation

For $\Phi\in\mathcal D_0$, each of $\Psi_b=U_b^*\Phi_b$ and $\Psi_c=U_c^{-*}\Phi_c$ belongs to
$C_c^2(x;L^2_w)\cap C_c^1(x;H^1_w)\cap C_c^0(x;H^2_w)$
by Theorem 3 on the compact support. Thus both are in $H^2(\mathbb R^6)$ and $\mathcal D_0\subset D(\widehat H^-)$. Density follows by truncating labels and energies, partitioning into patches and using smooth compactly supported approximation in $x$. Here the laboratory continuum amplitude already depends smoothly on the direction of $x$ at fixed laboratory channel. In part 3, §6.1 obtains that smoothness from the angular restriction.

With $U_c=U_c^-$ and $U_b$ as above, each $D_{\alpha\beta}\Phi_\beta=U_\alpha\Pi\Psi_\beta$ lies in $L^2_x(\mathcal K_\alpha)^3$ by the product rule, including the recoil. The strong action of the grouped block is
$$
 T_{\alpha\beta}\Phi_\beta=U_\alpha\Pi^2\Psi_\beta\in L^2_x(\mathcal K_\alpha).
$$
For each test component $f_\alpha$ from $\mathcal D_0$, define the two individual terms by the pairings in
$$
 \langle f_\alpha,T_{\alpha\beta}\Phi_\beta\rangle
 =\sum_{\rho\in\{b,c\}}\langle D_{\rho\alpha} f_\alpha,D_{\rho\beta}\Phi_\beta\rangle_{L^2_x(\mathcal K_\rho)^3}.
$$
This follows by integration by parts for $\Pi$ and insertion of the electronic Parseval identity. In particular every displayed summand is absolutely convergent as a pairing. This also gives the action of the $2\times2$ system entirely in terms of the first-order formulas when tested on this domain. The strong block values are uniquely determined by these pairings since the tests are dense in $L^2$.

For an individual bound output the rows of §5.3 act by Cauchy–Schwarz on the corresponding first-order vectors. For $\mathcal A_{cb}^-\cdot\mathcal A_{bc}^-\Phi_c$ one can test on every positive compact energy interval or on $[1,\infty)$ by the adjoint bounds of §5.4 (the recoil to or from bound states is also bounded by part 1 of Theorem 3 and adjunction). A first derivative need not preserve the input cutoffs. We make no assertion here that derivatives of the individual connection blocks or all products such as $(\mathcal A_{cc}^-)^2\Phi_c$ separately belong to the full output $L^2$. The form core used in part 4 is $U^-(\mathcal C_0)$.

---

## 7. Checks and reproduction

From the directory containing this file, run

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_algebra.py
python3 verify_h2plus_born_huang.py
```

The calculations used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, SymPy 1.14.0 and mpmath 1.3.0. The first script prints the algebraic checks. The second regenerates `h2plus_data.json` alongside the script. Rounding of the last digits can depend on the numerical libraries.

### 7.1. Angular domain check

For the $J=m=0$ example of §6.1, `verify_algebra.py` integrates the truncated angular profile directly. With $u=\omega_x\cdot\omega$ let
$$
 F_L(u)=\sum_{\ell=1}^L\frac{\sqrt{2\ell+1}}{\ell}P_\ell(u),\qquad
 B F=-\partial_u((1-u^2)\partial_u F).
$$
The measure is $du/2$ after the normalized angular integrations. SymPy polynomial integration gives

| $L$ | Squared norm of $F_L$ | Angular form $\langle F_L,BF_L\rangle$ | Squared norm of $BF_L$ |
| ---: | ---: | ---: | ---: |
| 1 | $1$ | $2$ | $4$ |
| 2 | $5/4$ | $7/2$ | $13$ |
| 4 | $205/144$ | $73/12$ | $54$ |
| 8 | $1077749/705600$ | $3001/280$ | $284$ |

These are checks of the angular factor of the **lifted incoming data**. The divergence and the implication for the reconstructed wavefunction are shown in §6.1. The same script checks the Coriolis matrix of §4.2 against the Clebsch–Gordan change of basis for $J,l_q\in\{0,1,2,3\}$, the coordinate transformation, dipole cancellation and rotation charts symbolically. A finite-difference check covers the midpoint potential derivative and dilation generator.

### 7.2. Electronic calculations

The following tables use $R=r=2.0$ a.u. unless a scan in $R$ is specified, and the clamped electronic mass $\mu_e=1$. They check fixed-geometry identities and truncations. They do not test operator domains. The tabulated energies exclude $Z_1Z_2/R$. The derivative calculations hold the midpoint electronic coordinate fixed. In the associated Legendre basis the code represents $\eta$ by a truncated tridiagonal matrix and $\eta^2$ by its square. The first table varies the angular basis size $N_{\rm ang}$ and the radial Chebyshev parameters $M_{\rm rad},T_{\rm rad}$ for $t=\operatorname{arcosh}\xi\in[0,T_{\rm rad}]$.

#### Table 1. Bound-state convergence ($\mathrm{H}_2^+$ and $\mathrm{HeH}^{2+}$, $R = 2.0$ a.u., $\mu_e = 1$)

| $(N_{\mathrm{ang}}, M_{\mathrm{rad}}, T_{\mathrm{rad}})$ | $\mathrm{H}_2^+\,1s\sigma_g$ | $\mathrm{H}_2^+\,2p\sigma_u$ | $\mathrm{H}_2^+\,2s\sigma_g$ | $\mathrm{H}_2^+\,3d\sigma_g$ | $\mathrm{H}_2^+\,2p\pi_u$ | $\mathrm{HeH}^{2+}\,1\sigma$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $(12, 24, 5.0)$ | $-1.102634219143$ | $-0.667534390757$ | $-0.360864876382$ | $-0.235777628857$ | $-0.428771819807$ | $-2.512192941173$ |
| $(16, 36, 5.5)$ | $-1.102634214492$ | $-0.667534392202$ | $-0.360864875339$ | $-0.235777628826$ | $-0.428771819896$ | $-2.512193016592$ |
| $(24, 48, 6.0)$ | $-1.102634214495$ | $-0.667534392202$ | $-0.360864875339$ | $-0.235777628826$ | $-0.428771819896$ | $-2.512193016590$ |
| $(32, 64, 6.5)$ | $-1.102634214495$ | $-0.667534392202$ | $-0.360864875339$ | $-0.235777628826$ | $-0.428771819896$ | $-2.512193016590$ |

The computed crossing of $2s\sigma_g$ and $3d\sigma_g$, both $m=0$ and even, occurs near $R_*=4.0535163656$ a.u., $\varepsilon_*=-0.2871233338$ a.u. Their labels in the code's order $(m,n_\eta,n_\xi)$ are $(0,0,1)$ and $(0,2,0)$. The computed separation constants are $-0.874290$ and $+4.826512$ and the overlap is $5.601\times10^{-14}$. At $R=2.0$ the ground-state norm squared is $1.000000000000$ and $\langle\psi_{1s\sigma_g},\partial_R\psi_{1s\sigma_g}\rangle=2.194\times10^{-10}$.

#### Table 2. Continuum phase-shift convergence ($\mathrm{H}_2^+$, $R = 2.0$, $\varepsilon = 0.5$, $m = 0$)

| $\xi_{\max}$ | $\sigma_{0,0}$ | $\sigma_{0,2}$ |
| :---: | :---: | :---: |
| $30$ | $-1.241343695378$ | $4.594457880883$ |
| $50$ | $-1.241343695501$ | $4.594457881231$ |
| $80$ | $-1.241343695505$ | $4.594457881232$ |
| $120$ | $-1.241343695509$ | $4.594457881229$ |

For $\ell=0$ at $\xi_{\max}=50$, matching only to the point-Coulomb $F_0,G_0$ from mpmath shifts the result. The difference (two-center minus point-Coulomb matching, modulo $\pi$) is $+7.089\times10^{-3}$. The leading correction $(c^2-\Lambda_{0,0})/(2c\xi_{\max})$ is about $6.8\times10^{-3}$.

#### Table 3. Hellmann–Feynman and Wigner–Smith comparisons ($\mathrm{H}_2^+$, $R = 2.0$)

| Identity | Direct | Formula (HF / WS) | Absolute difference |
| :--- | :---: | :---: | :---: |
| Bound–bound $\langle 2s\sigma_g,\partial_R 1s\sigma_g\rangle$ | $-0.1578556288$ | $-0.1578559834$ | $3.55 \times 10^{-7}$ |
| Bound–bound $\langle 3d\sigma_g,\partial_R 1s\sigma_g\rangle$ | $+0.0711542397$ | $+0.0711541499$ | $8.97 \times 10^{-8}$ |
| Bound–cont. $\langle \varepsilon=0.5, \ell=0,\partial_R 1s\sigma_g\rangle$ | $-0.1300387791$ | $-0.1300388807$ | $1.02 \times 10^{-7}$ |
| Bound–cont. $\langle \varepsilon=0.5, \ell=2,\partial_R 1s\sigma_g\rangle$ | $+0.1275593390$ | $+0.1275592387$ | $1.00 \times 10^{-7}$ |
| CC diag. $\varepsilon = 0.05$, $\langle\psi_{0,0},(\partial_R\widetilde{V})\psi_{0,0}\rangle$ vs $-\sigma'_{0,0}/\pi$ | $+0.16509425$ | $+0.16509391$ | $3.36 \times 10^{-7}$ |
| CC diag. $\varepsilon = 0.25$ | $+0.16437776$ | $+0.16437941$ | $1.65 \times 10^{-6}$ |
| CC diag. $\varepsilon = 0.50$ | $+0.16257801$ | $+0.16258027$ | $2.26 \times 10^{-6}$ |
| CC diag. $\varepsilon = 1.50$ | $+0.15053205$ | $+0.15053676$ | $4.72 \times 10^{-6}$ |
| CC diag. $\varepsilon = 4.00$ | $+0.11761047$ | $+0.11760774$ | $2.73 \times 10^{-6}$ |
| CC off-diag. $\varepsilon = 0.05$, $\langle\psi_{0,0},(\partial_R\widetilde{V})\psi_{0,2}\rangle$ vs $\frac{\sin(\delta_0-\delta_2)}{\pi}\langle H_0,\partial_R H_2\rangle$ | $-0.00151107$ | $-0.00150107$ | $1.00 \times 10^{-5}$ |
| CC off-diag. $\varepsilon = 0.25$ | $-0.00529286$ | $-0.00527039$ | $2.25 \times 10^{-5}$ |
| CC off-diag. $\varepsilon = 0.50$ | $-0.00640049$ | $-0.00638078$ | $1.97 \times 10^{-5}$ |
| CC off-diag. $\varepsilon = 1.50$ | $+0.00352688$ | $+0.00354318$ | $1.63 \times 10^{-5}$ |
| CC off-diag. $\varepsilon = 4.00$ | $+0.02536557$ | $+0.02535912$ | $6.45 \times 10^{-6}$ |

For $\mathrm{HeH}^{2+}$ with $Z_1=2$, $Z_2=1$, $R=2.0$ and $\varepsilon=0.5$, the corresponding midpoint calculation has $-\sigma'_{0,0}/\pi=+0.18744362$. At $\xi_{\max}=60,120,240$ the absolute differences are $1.10\times10^{-3},5.56\times10^{-4},1.99\times10^{-4}$ respectively. These differences combine finite radial extent, integration and differentiation error.

For $\mathrm H_2^+$ the real overlaps $\langle\psi_{0,0}(R,\varepsilon),\partial_R\psi_{1s\sigma_g}\rangle$ (before multiplying by $-i$) are $-0.17605583,-0.18715080,-0.19058605,-0.19182974,-0.19218179$ at $\varepsilon=0.1,0.03,0.01,0.003,0.001$ respectively. The squared magnitude at $0.001$ is $0.03693$. For the bound level $(n_\eta,n_\xi)=(0,10)$ at $-0.0155108$, the corresponding squared overlap divided by $4/(n^*)^3$ is $0.03807$, with $n^*=\sqrt{2/|\varepsilon|}=11.355$. This is a finite comparison. It does not establish threshold continuity or an estimate uniform over Rydberg labels.

#### Table 4. Radial DBOC Parseval sum rule for $\mathrm{H}_2^+$ $1s\sigma_g$ at $R = 2.0$ a.u.

The direct calculation gives $\|\partial_R\psi_{1s\sigma_g}\|^2 = \mathbf{0.1030497674}$ (radial DBOC $= 0.0515248837/\mu$).

| Component | Contribution | Fraction of direct |
| :--- | :---: | :---: |
| Bound $n_\eta \in \{0,2,4\}$, $n_\xi \le 6$ | $0.04424578$ | $42.94\%$ |
| Bound $n_\eta \in \{0,2,4\}$, $n_\xi \le 8$ | $0.04490660$ | $43.58\%$ |
| Bound $n_\eta \in \{0,2,4\}$, $n_\xi \le 10$ | $0.04526833$ | $43.93\%$ |
| Rydberg tail estimate ($n_\xi \ge 11$) | $0.00085660$ | $0.83\%$ |
| Continuum $\ell = 0$, $\varepsilon \in [0, 160]$ | $0.02907489$ | $28.21\%$ |
| Continuum $\ell = 2$, $\varepsilon \in [0, 160]$ | $0.02446349$ | $23.74\%$ |
| Continuum $\ell = 4$, $\varepsilon \in [0, 160]$ | $0.00267580$ | $2.60\%$ |
| Continuum $\ell = 6$, $\varepsilon \in [0, 160]$ | $0.00046458$ | $0.45\%$ |
| Continuum $\ell = 8$, $\varepsilon \in [0, 160]$ | $0.00013592$ | $0.13\%$ |
| **Sum (bound $n_\xi\le 10$ + cont. $\ell\le 8$, $\varepsilon\le 160$)** | **$0.10208301$** | **$99.06\%$** |
| **Sum + Rydberg tail estimate** | **$0.10293961$** | **$99.89\%$** |
| **Residual (direct $-$ sum $-$ Rydberg tail)** | **$+1.102 \times 10^{-4}$** | **$0.11\%$** |

The retained continuum contribution $0.05681468$ accounts for $55.13\%$ of the direct value. The energy integral uses six Gauss nodes per panel on the mesh in `verify_h2plus_born_huang.py`. The Rydberg tail is a separate extrapolation. For each retained $n_\eta$ use the last computed level to set $C=|d|^2(n^*)^3$ for the bound overlap and add $C/[2(n^*+1/2)^2]$. The residual also includes omitted angular and energy channels and numerical errors. It is not a certified error bound.

---

## 8. Limits of the result

1. The continuum bound of §5.4 is for finite input energy. We have no global near-diagonal estimate as $\varepsilon\to\infty$ giving $\mathcal A_{cc}^{\mathrm{int},\pm}:\mathcal K_c^{1/2}\to\mathcal K_c$. The off-diagonal dyadic estimate leaves neighboring energy bands untreated at that scale.
2. Uniform control of the bound–bound and bound–continuum blocks over all Rydberg labels as $\widetilde\lambda_\nu\uparrow0$ and $\varepsilon\downarrow0$ remains outside the argument. In particular we do not conclude that all split second-order products are separately in the full amplitude space, or that $\mathcal D_0$ or $\mathcal D_0^J$ is a form or operator core.
3. The derivative-coupling estimates are local in $x\ne0$. The behavior as $r\downarrow0$ and $r\to\infty$ remains to be analyzed. Proposition 1 concerns the full physical form through coalescence.
4. The construction here uses one electron and two nuclei. It does not supply nuclear derivatives and their domains for general polyatomic or multi-electron Coulomb systems, with their possible multiple cluster thresholds and embedded eigenvalues.
