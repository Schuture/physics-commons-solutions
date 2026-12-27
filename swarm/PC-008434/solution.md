# PC-008434 — With unbounded band count, pulses of distinct durations can give identical harmonics across classes

## 1. Scope and main answer

**Partial result.** For every finite set of nonzero analytic pulses with pairwise distinct durations, and every finite harmonic cutoff, **each pair of the four classes contains two models with exactly the same measured complex harmonic currents** if the band count is unrestricted. The pair may depend on the measurement list. This rules out separation by those protocols. It leaves open the general question for protocols that include different drives of equal duration.

We consider clean noninteracting Bloch crystals and rigid-pairing Bogoliubov–de Gennes (BdG) models. T denotes a trivial insulator, TI a gapped topological insulator (winding, Chern or $\mathbb Z_2$), SM a protected semimetal (Weyl, Dirac or nodal line), and TSC a gapped topological superconductor with Majorana boundary modes. The examples respect fixed positive bulk-gap or node-separation thresholds. In BdG examples we quote the full negative-to-positive gap unless a single quasiparticle energy is specified. Calculations use prescribed, spatially uniform vector potentials and the bulk current per cell unless boundaries or spatial envelopes are specified. For the optical conductivities in Section 7 we use current density. A bulk counterexample suffices for a proposed separator required to work also in the absence of a surface contribution.

1. **Theorem 1, finite pulses (Section 3).** The vector potentials $\mathbf A_k$ vanish at both endpoints of $[0,T_k]$, with $\mathbf E_k=-\dot{\mathbf A}_k$ real analytic on that interval and not identically zero. The $T_k$ are distinct. For any fixed $\omega_k>0$ and finite $n_{\max}$, the construction matches every complex component of the current Fourier coefficients at $n\omega_k$, $1\le n\le n_{\max}$. This includes intensities, phases where defined, and polarization information. The argument adds finitely many trivial intracell dimers, with no a priori bound on their number. The numerical examples use roughly $10^9$ to $10^{11}$ copies per dimer species. The exact result follows from a spanning and contraction argument. It suffices to exhibit representatives of each broad class.
2. **Two-band comparison (Section 4).** A smooth two-band insulator of Chern number zero and gap at least 2 is fitted to a QWZ Chern insulator with $|C|=1$ and gap 2. For one elliptical drive, the joint relative residual for complex $x,y$ harmonics 1–6 is about $10^{-10}$ at 320 time steps and $128^2$ or $160^2$ momenta. The listed parameters give about $0.65\%$ with finer time sampling. This is a numerical fit.
3. **Theorem 2, one prescribed linear polarization (Section 5).** A smooth four-band $\mathbb Z_2$ insulator and a trivial four-band insulator have identical bulk vector currents for every $x$-polarized waveform. The two-band spin-up blocks have different Chern numbers and agree in the longitudinal component alone. In the SSH chain, exchanging the hoppings gives the same bulk current for every uniform waveform with the stated positions and unit cell.
4. **Boundary comparison (Section 6).** For one Rashba wire parameter set, a topologically trivial superconductor with an Andreev bound state can give a subgap emission contrast comparable to or larger than that of a Majorana wire. The comparator in this calculation is a trivial **superconductor**, outside the T class of insulators. The comparison tests particular signatures.
5. **Weak-field CW fundamentals (Section 7).** These are ideal linear-response limits, distinct from a finite strong-field pulse experiment.
   * **Theorem 3** recovers the charge Chern number of a **charge-conserving 2D insulator** by rounding $(h/e^2)\operatorname{Re}\sigma_{xy}(\omega_1)$ under the gap, band, velocity and frequency bounds in Section 7.1. It compares T with a Chern TI. A weakly paired Chern insulator can give the same rounded value (Section 7.3).
   * **Theorem 4, restricted.** In clean zero-temperature bulk response, at a common $0<\hbar\omega_1<\Delta_0$, the sum of longitudinal absorptions over a fixed set of orthogonal axes separates T, TI or rigid-pairing TSC from **a restricted SM family**. Each SM must have an unblocked regular patch of positive surface measure at transition energy $\hbar\omega_1$ with interband velocity strength bounded away from zero there. Node separation and an energy span alone do not imply this condition (Section 7.2).

---

## 2. Pairwise summary

“No” means a pair agrees for the stated measurements. “Open” indicates the scope left unresolved here. The CW column describes particular weak-field tests at $T=0$, $\eta=0^+$, in the bulk with periodic boundary conditions (PBC). The separate hypotheses of Sections 7.1 and 7.2 apply only to their respective tests.

| Class pair | Finite pulses of distinct durations, unbounded bands | All $A_x(t)$, bulk | Weak-field CW $n=1$ tests | Strong-field $n\ge2$, bounded bands, velocities and hopping range |
|---|---|---|---|---|
| **T, 1D winding** | No (SSH) | No (Theorem 2c) | Same SSH bulk response | No for the bulk SSH pair |
| **T, 2D Chern TI** | No (Theorem 1) | No for $j_x$ alone (Theorem 2b). Transverse response can differ. | **Yes** by Hall rounding under Theorem 3 | Open |
| **T, 2D $\mathbb Z_2$ TI** | No (Theorem 1) | No for both components (Theorem 2a) | Hall response vanishes for both TR-invariant examples | Open |
| **T, SM** | No (Theorem 1) | Open | **Yes under Theorem 4** for an optically active SM patch, by $S(\omega_1)$. Otherwise open. | Open |
| **T, TSC** | No (Theorem 1) | Open | Regular longitudinal subgap absorption vanishes for both. Other tests open. | Open |
| **TI, SM** | No (Theorem 1) | Open | **Yes under Theorem 4** for an optically active SM patch, by $S(\omega_1)$. Otherwise open. | Open |
| **TI, TSC** | No (Theorem 1) | Open | **Open.** Hall rounding can coincide even for a Chern TI and a chiral TSC (Section 7.3). | Open |
| **SM, TSC** | No (Theorem 1) | Open | **Yes under Theorem 4** for an optically active SM patch and rigid-pairing TSC, by $S(\omega_1)$. Otherwise open. | Open |

Here $S(\omega_1)=\sum_{i=1}^d\operatorname{Re}\sigma_{ii}^{\rm reg}(\omega_1)$. For fixed dimension $d$, the three SM entries require the patch at the **same preselected frequency** for every allowed semimetal. All $d$ axes are chosen before the sample is known. With only a node-separation or energy-span bound this test can give zero on both sides. No conclusion about other CW data, including superfluid weight, follows from that failure.

---

## 3. Theorem 1. Finite-pulse indistinguishability

### 3.1 An auxiliary flat-band insulator

Use $e=\hbar=1$ and lattice spacing 1. For spatial dimension $d\in\{1,2,3\}$ put orbitals at $\mathbf 0$ and $\boldsymbol\delta$ in every cell, with $0<|\boldsymbol\delta|<1/2$. There is no intercell hopping. The onsite splitting is $2\Delta\ge\Delta_0>0$ and the real hopping is $\lambda$. Start with one electron per dimer in the lower state. In the length gauge
$$H_L=\Delta\sigma_z+\lambda\sigma_x+\mathbf E(t)\cdot\hat{\mathbf X},\qquad
\hat{\mathbf X}=\boldsymbol\delta(I-\sigma_z)/2,\qquad\mathbf E=-\dot{\mathbf A}.$$
With $\psi_V=e^{-i\mathbf A(t)\cdot\hat{\mathbf X}}\psi_L$ the velocity-gauge matrix and its derivative are
$$H_V(t)=\Delta\sigma_z+\lambda(e^{i\boldsymbol\delta\cdot\mathbf A}\sigma_+
+e^{-i\boldsymbol\delta\cdot\mathbf A}\sigma_-),\qquad
\hat{\mathbf v}=\partial_{\mathbf A}H_V
=i\lambda\boldsymbol\delta(e^{i\boldsymbol\delta\cdot\mathbf A}\sigma_+
-e^{-i\boldsymbol\delta\cdot\mathbf A}\sigma_-).$$
Call the crystal $H_T(\boldsymbol\delta,\Delta;\lambda)$. Sections 3–5 use the expectation of $+\partial_{\mathbf A}H_V$ as the signed signal $\mathbf j$. The electron charge current is its negative. A common sign leaves equality of the two records unchanged. Define
$$\mathbf J_n(D_k)=\frac{1}{T_k}\int_0^{T_k}e^{in\omega_k t}\mathbf j_k(t)\,dt,\qquad
\mathbf y(H)=(\operatorname{Re}\mathbf J_n(D_k),\operatorname{Im}\mathbf J_n(D_k))_{k,n}
\in\mathbb R^N,\qquad N=2dK n_{\max}.$$
These records add under decoupled direct sums, using the same cell and prescribed field. Each pulse starts in the field-free ground state. We compare the complex current harmonics defined here. This includes any emitted-field data obtained by a known common factor at each frequency. A different window or a measurement of an independent endpoint term would require its own analysis.

The energies are $\pm\sqrt{\Delta^2+\lambda^2}$. Turning $\lambda$ down to zero preserves the gap, reaching an atomic insulator. Cutting between cells leaves its current per cell unchanged. For spinful time reversal take two identical spin copies. This doubles the response. For a superconductor, add the auxiliary normal orbitals with zero pairing, i.e. as particle and conjugate hole blocks in Nambu notation. They deform to atomic levels without breaking particle-hole symmetry. With the usual factor $1/2$ the two blocks give the normal current once. Indeed the occupied hole states are conjugates of the empty electron states, with the opposite sign for their vertex, and the full dimer velocity has trace zero.

**Small hopping.** The gapped initial projector and finite-time propagator are analytic in $\lambda$ near zero. Conjugation by $\sigma_z$ changes $\lambda$ to $-\lambda$, so the response is even. Since the current vanishes at zero hopping,
$$\mathbf y(H_T)=\lambda^2\mathbf g(\boldsymbol\delta,\Delta)
 +\lambda^4\tilde{\mathbf h}(\boldsymbol\delta,\Delta;\lambda^2)$$
with analytic remainder in $\lambda^2$. In the interaction picture for $\Delta\sigma_z$ the upper amplitude is
$$c_e(t)=-\frac{\lambda}{2\Delta}-i\lambda\int_0^t e^{i\phi(s)}\,ds
+O(\lambda^3),\qquad
\phi(t)=\boldsymbol\delta\cdot\mathbf A(t)+2\Delta t.$$
The first term comes from the ground state at $\mathbf A(0)=0$. Integration by parts with $\dot\phi=2\Delta-\boldsymbol\delta\cdot\mathbf E$ cancels that boundary term. The remaining instantaneous term proportional to $e^{i\phi(t)}$ gives zero in the velocity expectation. This yields
$$\mathbf j_\lambda(t)=-\frac{\lambda^2\boldsymbol\delta}{\Delta}
\operatorname{Re}\!\left[e^{-i\phi(t)}
\int_0^t(\boldsymbol\delta\cdot\mathbf E(s))e^{i\phi(s)}\,ds\right]+O(\lambda^4).$$
Write $\mathbf g_k(t)$ for the coefficient of $\lambda^2$ for drive $D_k$. Its Fourier record is $\mathbf g$.

### 3.2 Proof of full row rank and exact matching

**Lemma 1 (Spanning property of $\mathbf{g}$).** Let $D_1, \dots, D_K$ be finite-duration pulses with real-analytic, not identically zero electric fields $\mathbf{E}_k(t)$ on $[0, T_k]$, $\mathbf{A}_k(0)=\mathbf{A}_k(T_k)=\mathbf{0}$, frequencies $\omega_k > 0$, and strictly distinct durations $T_1 > T_2 > \dots > T_K > 0$. Fix any $0 < r < 1/2$, any $W > \Delta_0 > 0$, and any $n_{\max} \ge 1$. Then
$$\operatorname{span}_{\mathbb{R}}\!\left\{\mathbf{g}(\boldsymbol{\delta}, \Delta) : \boldsymbol{\delta} \in B_r(\mathbf{0}),\; \Delta \in [\Delta_0/2, W/2]\right\} = \mathbb{R}^N.$$

*Proof.* Suppose $\mathbf{c} \in \mathbb{R}^N$ satisfies $\mathbf{c}\cdot\mathbf{g}(\boldsymbol{\delta}, \Delta) = 0$ for all $\boldsymbol{\delta} \in B_r(\mathbf{0})$ and $\Delta \in [\Delta_0/2, W/2]$. Writing $\mathbf{c}_{k,n} = \mathbf c^{\rm Re}_{k,n}+i\mathbf c^{\rm Im}_{k,n}\in\mathbb C^d$ for the real and imaginary coefficient vectors paired with $\mathbf{J}_n(D_k)$, setting $\mathbf{c}_{k,-n} := \mathbf{c}_{k,n}^*$, and defining the real-valued trigonometric polynomial $\mathbf{p}_k(t) := T_k^{-1}\sum_{0<|n|\le n_{\max}} \mathbf{c}_{k,-n} e^{in\omega_k t}$, we have $\mathbf{c}\cdot\mathbf{g} = \frac{1}{2}\sum_k \int_0^{T_k} \mathbf{p}_k(t)\cdot \mathbf{g}_k(t)\,dt$. Multiplying by $-4\Delta$, changing variables to $\tau = t - s \in [0, t]$, and applying Fubini's theorem gives
$$F(\boldsymbol{\delta}, \Delta) := \int_0^{T_1} \left[h(\boldsymbol{\delta}, \tau) e^{-2i\Delta\tau} + h^*(\boldsymbol{\delta}, \tau) e^{2i\Delta\tau}\right] d\tau = 0 \qquad \forall \Delta \in [\Delta_0/2, W/2],$$
where
$$h(\boldsymbol{\delta}, \tau) := \sum_{k:\,T_k \ge \tau} \int_\tau^{T_k} (\boldsymbol{\delta}\cdot\mathbf{p}_k(t))(\boldsymbol{\delta}\cdot\mathbf{E}_k(t-\tau))\, e^{-i\boldsymbol{\delta}\cdot(\mathbf{A}_k(t)-\mathbf{A}_k(t-\tau))}\, dt.$$
For fixed $\boldsymbol{\delta}$, $F(\boldsymbol{\delta}, \Delta)$ is an entire function of $\Delta \in \mathbb{C}$ (compact integration domain), so by the identity theorem $F(\boldsymbol{\delta}, \Delta) = 0$ for all $\Delta \in \mathbb{R}$. Extending $h$ to $(-T_1, T_1)$ by $h(\boldsymbol{\delta}, -\tau) = h^*(\boldsymbol{\delta}, \tau)$ and $0$ outside, injectivity of the $L^1$ Fourier transform and continuity in $\tau$ force $h(\boldsymbol{\delta}, \tau) \equiv 0$ for all $\tau \in [0, T_1]$ and all $\boldsymbol{\delta} \in B_r(\mathbf{0})$.

Set $T_{K+1}=0$. For $\tau \in (T_2, T_1)$, only $k=1$ remains. Setting $\boldsymbol{\delta} = \lambda\boldsymbol{\delta}_0$ ($\boldsymbol{\delta}_0 \in \mathbb{R}^d$), dividing by $\lambda^2$, and letting $\lambda \to 0$ eliminates the exponential factor and gives
$$\int_\tau^{T_1} (\boldsymbol{\delta}_0\cdot\mathbf{p}_1(t))(\boldsymbol{\delta}_0\cdot\mathbf{E}_1(t-\tau))\,dt = 0 \qquad \forall \tau \in (T_2, T_1).$$
Substituting $s = T_1 - \tau \in (0, T_1 - T_2)$ and $u = T_1 - t \in [0, s]$ yields the convolution identity $\int_0^s f(u)g(s-u)\,du = 0$, where $f(u) = \boldsymbol{\delta}_0\cdot\mathbf{p}_1(T_1-u)$ and $g(v) = \boldsymbol{\delta}_0\cdot\mathbf{E}_1(v)$ are both real-analytic. If $f \not\equiv 0$ and $g \not\equiv 0$ with leading Taylor terms $(f_\ell/\ell!)u^\ell$ and $(g_m/m!)v^m$ at $0$, the leading term of the integral is $\frac{f_\ell g_m}{(\ell+m+1)!} s^{\ell+m+1} \neq 0$, a contradiction. Choose $d$ linearly independent vectors $\boldsymbol{\delta}_0^{(1)}, \dots, \boldsymbol{\delta}_0^{(d)}$ with $\boldsymbol{\delta}_0^{(j)}\cdot\mathbf{E}_1 \not\equiv 0$ (pick $\mathbf{e}_*$ with $\mathbf{e}_*\cdot\mathbf{E}_1\not\equiv 0$ and add $\epsilon\mathbf{e}_*$ to a standard basis where needed). Then $\mathbf{p}_1(t) \equiv \mathbf{0}$, so by linear independence of $\{e^{in\omega_1 t}\}_{0<|n|\le n_{\max}}$ on $[0, T_1]$, $\mathbf{c}_{1,n} = \mathbf{0}$ for all $n$. Repeating on $(T_3, T_2), \dots, (0, T_K)$ gives $\mathbf{c} = \mathbf{0}$. $\square$

**Theorem 1.** Under Lemma 1, suppose the two seed models $H_X,H_Y$ have well-defined finite records in a common dimension and their class and gap or node constraints are preserved by adding the trivial dimers above. There are $N$ dimer species, a finite integer $M$ and positive hoppings $\lambda_r^{(1)},\lambda_r^{(2)}$ such that
$$H_1=H_X\oplus\bigoplus_{r=1}^N H_T(\boldsymbol\delta_r,\Delta_r;\lambda_r^{(1)})^{\oplus M},\qquad
H_2=H_Y\oplus\bigoplus_{r=1}^N H_T(\boldsymbol\delta_r,\Delta_r;\lambda_r^{(2)})^{\oplus M}$$
satisfy $\mathbf y(H_1)=\mathbf y(H_2)$ exactly. The dimers can have all splittings in $(\Delta_0,W)$ for any $W>\Delta_0$.

*Proof.* Select $N$ independent columns $\mathbf g_r$ by Lemma 1 and write $G=[\mathbf g_1,\ldots,\mathbf g_N]$. By continuity choose the $\Delta_r$ in the interior of the allowed interval. Set $\mathbf b=\mathbf y(H_X)-\mathbf y(H_Y)$ and choose $\mathbf c^{(1)}$ componentwise large enough that both it and $\mathbf c^{(2)}=\mathbf c^{(1)}+G^{-1}\mathbf b$ are strictly positive. Use
$$\lambda_r^{(1)}=\sqrt{c_r^{(1)}/M},\qquad
\lambda_r^{(2)}=\sqrt{(c_r^{(2)}+\eta_r)/M}.$$
Restrict $\boldsymbol\eta$ to a fixed closed ball of radius $\rho>0$ around zero small enough for positivity. By additivity and the expansion in Section 3.1,
$$\Phi_M(\boldsymbol\eta)=\mathbf y(H_2)-\mathbf y(H_1)
=G\boldsymbol\eta+\frac1M\mathbf R_M(\boldsymbol\eta).$$
Indeed the contribution of $M$ copies with squared hopping $c/M$ is $c\mathbf g_r+(c^2/M)\tilde{\mathbf h}_r(c/M)$. On this compact set $c$ stays bounded. Analyticity gives bounds $\|\mathbf R_M(0)\|\le C_0$, $\sup\|D\mathbf R_M\|\le C_1$ independent of large $M$. Therefore for $\Psi_M(\boldsymbol\eta)=\boldsymbol\eta-G^{-1}\Phi_M(\boldsymbol\eta)$,
$$\|\Psi_M(0)\|\le \frac{\|G^{-1}\|C_0}{M}\le\rho/2,\qquad
\sup\|D\Psi_M\|\le \frac{\|G^{-1}\|C_1}{M}\le1/2$$
once $M$ is sufficiently large. Then $\Psi_M$ maps the ball into itself and is a contraction. Its fixed point makes $\Phi_M=0$. The dimer splittings tend to the interior values $2\Delta_r$ uniformly on the ball, so the same construction meets the dimer gap bounds. $\square$

**Application to all six broad pairs.** Here are compatible seeds at Fermi energy zero. They may be viewed in the same 3D lattice by taking independent identical layers or chains in unused directions.

- T can be a pair of occupied and empty atomic levels.
- TI can be the QWZ model of Section 4, with nonzero Chern number on every $k_z$ slice of a stack. The spinful $\mathbb Z_2$ example in two dimensions uses doubled auxiliary dimers on both sides, which multiplies $G$ by 2.
- SM can be $H_W$ of Section 7.2. Its two simple Weyl points are separated by $\pi$ in lattice units. At zero chemical potential the nodes have measure zero in the current integral. The added bands are separated from zero and leave both nodes unchanged.
- TSC can be a [Kitaev chain](https://arxiv.org/abs/cond-mat/0010440) $-2t\cos k_x\,\tau_z+2t\sin k_x\,\tau_y$ with $t>0$. It has energies $\pm2t$, opposite mass signs at 0 and $\pi$, and one unpaired Majorana per end for an open chain. A periodic array of independent chains retains these end modes on the corresponding termination. The mixed-dimensional examples allow such translation-invariant stacks.

Rescale the gapped seed energies so that occupied states lie below $-\Delta_0/2$ and empty states above $\Delta_0/2$. The added levels then preserve the required gap even across different blocks. A fixed physical node separation can be accommodated by choosing lattice spacing before expressing the drives in lattice units. The construction never takes a gap or node separation to zero. It uses the permitted variation of symmetry and surface contributions. It makes no assertion about a separately imposed point group, a prescribed gapless surface signal, or compulsory hybridization of all bands. The pairs need only represent the four broad classes. In particular a Weyl example suffices for SM.

### 3.3 Numerical illustration

`theorem1_exact_multidrive.py` uses three pulses with a $\sin^2(\omega t/6)$ envelope and three cycles. In the order stored, the carrier components are $(1.8\sin(0.40t),0)$, $(0,1.6\sin(0.55t))$ and $(1.6\sin(0.35t),\cos(0.35t))$. The durations $15\pi,\ 120\pi/11,\ 120\pi/7$ are distinct and can be sorted for Lemma 1. The record has 60 real entries, the complex $x,y$ components for harmonics 1–5 under all three drives. For the Weyl crystal this illustration uses in-plane currents. The analytic argument includes all components.

**Check of the leading coefficient.** For $\boldsymbol\delta=(0.31,-0.17)$, $\Delta=1.2$, the relative discrepancy between $\mathbf y(\lambda)/\lambda^2$ and the quadrature for $\mathbf g$ drops from $0.01387$ at $\lambda=0.1$ to $0.00294$ at $\lambda=0.001$ on the base grid of $(960,960,1080)$ steps. At $\lambda=10^{-4}$ the full-vector errors on that grid, twice and four times as fine, are $2.937\times10^{-3}$, $7.347\times10^{-4}$ and $1.837\times10^{-4}$. This checks the approximation at a fixed small hopping.

**Basis and fit.** Pivoted QR on normalized candidate columns selects 60 dimers with $\Delta_r$ in $[1.0045,2.4244]$ and $|\boldsymbol\delta_r|$ in $[0.1501,0.4877]$. The fit uses columns computed by propagation at $\lambda=10^{-4}$ and division by $\lambda^2$. This discrete approximation to $G$ has extremal singular values $1.232\times10^{-9}$ and $1.321\times10^{-2}$ (condition number $1.072\times10^7$). Normalizing columns gives $4.809\times10^{-6}$ and $5.398$ (condition number $1.123\times10^6$).

The following are numerical residuals relative to $\|\mathbf b\|_2$ after ten iterations with fixed approximate Jacobian. In rows involving T the non-atomic seed is first and T second for $\mathbf b$, $\lambda_1$ and $\lambda_2$. In the other rows the order is as printed. $M$ counts individual dimers of **each** species per side, paired into identical spin copies in the $\mathbb Z_2$ row. The initial hopping target is $0.01$ or less. The largest final hopping is about $0.01000044$.

| Pair $(X, Y)$ | $M$ | $\lambda_1$ range | $\lambda_2$ range | $\lVert\mathbf{b}\rVert_2$ | Relative residual | $\lVert I-G^{-1}J\rVert_2$ |
|---|---:|---|---|---:|---:|---:|
| `T` vs `Chern=1 (QWZ)` | `289,102,614,665` | `[1.65e-3, 1.00e-2]` | `[1.62e-3, 9.61e-3]` | `5.696e-2` | `1.199e-7` | `0.05117` |
| `T` vs `Z₂=1 (QWZ)` | `16,017,557,196` | `[1.31e-3, 7.96e-3]` | `[1.22e-3, 1.00e-2]` | `2.122e-2` | `7.399e-9` | `0.03229` |
| `T` vs `Weyl 3D (δk₀=π)` | `123,731,371,048` | `[1.65e-3, 1.00e-2]` | `[1.62e-3, 9.63e-3]` | `2.281e-2` | `1.103e-7` | `0.05117` |
| `T` vs `Kitaev 1D TSC (Q=-1, gap=4.0)` | `3,865,566,409` | `[1.65e-3, 1.00e-2]` | `[1.30e-3, 8.91e-3]` | `1.236e-1` | `6.597e-10` | `0.05694` |
| `Chern=1` vs `Weyl 3D` | `165,371,278,170` | `[1.65e-3, 1.00e-2]` | `[1.63e-3, 9.60e-3]` | `3.899e-2` | `1.002e-7` | `0.05118` |
| `Chern=1` vs `Kitaev 1D TSC` | `288,382,691,854` | `[1.65e-3, 1.00e-2]` | `[1.62e-3, 9.66e-3]` | `1.497e-1` | `3.377e-8` | `0.05117` |
| `Weyl 3D` vs `Kitaev 1D TSC` | `123,011,517,022` | `[1.65e-3, 1.00e-2]` | `[1.62e-3, 9.73e-3]` | `1.252e-1` | `2.861e-8` | `0.05097` |

The last column uses a centered finite-difference Jacobian $J$ at the final iterate only. These values give no uniform contraction certificate on a ball. Section 3.2 proves existence for sufficiently large $M$ independently of any discrete fit. `theorem1_data.json` contains the selected dimers, seed records and both coefficient vectors for each pair. Recover each hopping as $\sqrt{c_r/M}$. The large multiplicities make residuals sensitive to cancellation.

---

## 4. Two-band numerical fit of a trivial insulator to a Chern insulator

For a comparison without direct sums take the Qi–Wu–Zhang (QWZ) model
$$H_{\rm QWZ}(\mathbf k)=\sin k_x\,\sigma_x+\sin k_y\,\sigma_y+
(m-\cos k_x-\cos k_y)\,\sigma_z.$$
Use $m=1$. The band splitting is in $[2,6]$ and $|C|=1$ (see Section 7.1 for the sign). Compare this with a smooth two-band Bloch Hamiltonian $H_{\rm triv}=\mathbf d\cdot\boldsymbol\sigma$ where
$$\mathbf d=(1+\rho^2)(\sin u\cos v,\ \sin u\sin v,\ \cos u).$$
The real functions $\rho,u,v$ are globally periodic trigonometric polynomials. Each uses a constant and eight sine–cosine pairs, giving 51 real parameters. Multiplying all three functions by the same $s$ from 1 to 0 deforms the Hamiltonian to $\sigma_z$. Its gap is $2(1+s^2\rho^2)\ge 2$ along the entire path, so $C=0$ for every fit.

**Numerical construction.** Case 2 (`ellip_n1to6`) uses
$$\mathbf A(t)=(1.2\sin(\omega t),0.6\cos(\omega t))\sin^2(\omega t/8),\qquad \omega=0.6.$$
The four cycles are divided into 320 time steps. The six harmonics in both directions give 24 real observations for the 51 fit parameters.

The Fukui–Hatsugai–Suzuki (FHS) plaquette sums on $96^2$ points are $+1$ for QWZ and $-7.51\times10^{-17}$ for the fit. The fitted band splitting ranges from $2.000000$ to $3.2711$ on this mesh.

Levenberg–Marquardt fitting at $24^2$ momenta gives relative residual $1.615\times10^{-15}$. Further iterations at $48^2$ and $96^2$ give $3.827\times10^{-14}$ and $1.740\times10^{-15}$. The finite-difference Jacobian at $96^2$ has numerical full row rank, with $\sigma_{\min}=3.321\times10^{-3}$, $\sigma_{\max}=0.2530$ and condition number $76.18$. Testing the resulting parameters at $128^2$ and $160^2$ gives $1.012\times10^{-10}$ on both grids. With another elliptical drive ($\omega=0.45$, amplitudes 1.4 and 0.7, four cycles, 360 steps, $48^2$ momenta) the mismatch rises to $0.3787$.

The phase differences in the following table are $\arg(J_{n,i}^{\rm triv}/J_{n,i}^{\rm QWZ})$. The comparison uses the original fit at $96^2$ momenta and 320 steps. Here $I_n=|J_{n,x}|^2+|J_{n,y}|^2$, and the ellipticity is $\tan[\tfrac12\arcsin(2\operatorname{Im}(J_{n,x}^*J_{n,y})/I_n)]$.

| $n$ | $I_{\mathrm{QWZ}}$ | $I_{\mathrm{triv}}$ | $\lVert\mathbf{J}_n^{\mathrm{QWZ}}-\mathbf{J}_n^{\mathrm{triv}}\rVert_2$ | $\Delta\phi_x$ (rad) | $\Delta\phi_y$ (rad) | $\varepsilon_{\mathrm{QWZ}}$ | $\varepsilon_{\mathrm{triv}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `1.630034e-03` | `1.630034e-03` | `2.409e-17` | `-5.60e-16` | `+4.37e-16` | `-0.58914` | `-0.58914` |
| 2 | `5.109150e-07` | `5.109150e-07` | `2.325e-17` | `+1.34e-14` | `+1.00e-14` | `-0.61189` | `-0.61189` |
| 3 | `7.543973e-06` | `7.543973e-06` | `1.222e-17` | `-4.09e-15` | `-4.31e-15` | `-0.55398` | `-0.55398` |
| 4 | `9.777084e-06` | `9.777084e-06` | `2.784e-17` | `-1.06e-15` | `-3.79e-15` | `-0.63465` | `-0.63465` |
| 5 | `2.581468e-06` | `2.581468e-06` | `4.546e-17` | `-8.89e-15` | `+1.80e-14` | `-0.61186` | `-0.61186` |
| 6 | `4.599527e-07` | `4.599527e-07` | `2.979e-17` | `+1.28e-14` | `+4.40e-14` | `+0.18163` | `+0.18163` |

**Time-step check.** The following relative errors use the 24 real components of the six complex vector harmonics, with the Euclidean norm of the QWZ vector in the denominator. The component column takes the maximum of $|J_{n,i}^{\rm triv}-J_{n,i}^{\rm QWZ}|/|J_{n,i}^{\rm QWZ}|$ over the 12 complex components. The fit parameters above are held fixed. The original discrete Fourier transform (DFT) samples $[0,T)$ at $n_t$ equally spaced times. In a finite pulse the final current can differ from its initial value. With four cycles in the window the trapezoidal rule adds $(j_i(T)-j_i(0))/(2n_t)$ to each DFT harmonic. Both columns use the same propagation at a given step size.

| $n_k$ per axis | $n_t$ | Joint error, DFT | Max component error, DFT | Joint error, trapezoid |
|---:|---:|---:|---:|---:|
| 128 | 320 | $1.012\times10^{-10}$ | $1.090\times10^{-8}$ | 0.002261 |
| 128 | 640 | 0.004552 | 0.05853 | 0.005305 |
| 128 | 1,280 | 0.005850 | 0.07683 | 0.006219 |
| 128 | 2,560 | 0.006265 | 0.08356 | 0.006450 |
| 128 | 5,120 | 0.006415 | 0.08635 | 0.006508 |
| 160 | 5,120 | 0.006415 | 0.08635 | 0.006508 |

Thus the very small residual at 320 steps describes the fitted grid. At 5,120 steps the joint mismatch is about $0.65\%$ and individual complex components can differ by nearly $9\%$.

**Separate refit.** Starting from the stored coefficients, use the pseudoinverse of the $48^2$, 320-step finite-difference Jacobian for corrections to the **1,280-step** DFT residual at $96^2$. The maximum coefficient change is $0.004771$. The refitted joint error is $3.17\times10^{-11}$, or $1.13\times10^{-10}$ on $128^2$ momenta at the same time step. Holding the refit fixed and doubling the steps gives $4.44\times10^{-4}$ at $128^2$. These are finite-grid fits with an analytic gap and topology guarantee for the models. They do not establish exact current equality in continuous time. See `twoband_refinement.py` and `twoband_refinement_data.json`.

For a linear $x$ drive, Case 1 (`lin_x_n1to6`), the same fitting method left a relative residual of $0.245$ at $48^2$. For this polarization Theorem 2(b) gives a two-band pair with equal longitudinal current.

---

## 5. Theorem 2. Exact bulk identities for one linear polarization

### 5.1 A four-band $\mathbb Z_2$ pair and its two-band Chern blocks

**Construction.** Let $\epsilon=\pi/6$, $a=\pi-\epsilon$. Choose an odd smooth $g$ on $[-\pi,\pi]$ with $g'$ positive on $(-a,a)$ and zero outside, normalized to $g(a)=\pi$. For example take $g'$ proportional to $\exp[-1/(1-(q/a)^2)]$ on $|q|<a$. The functions $\sin g,\cos g$ are smooth and periodic and the pair is constant $(0,-1)$ on $|q|\ge a$. Define
$$H_1(x,q)=\sin x\,\sigma_x+\sin g(q)\,\sigma_y+
(1-\cos x-\cos g(q))\,\sigma_z.$$
This replaces $k_y$ in the QWZ model by a degree-one circle map. Thus $C(H_1)=1$ in the plaquette convention of Section 4. The squared band energy is $1+2(1-\cos x)(1-\cos g(q))$, with minimum 1.

To define the fold, take $s(k)=1$ on $[\epsilon/2,\pi-\epsilon/2]$. Use a smooth increasing step from 0 to 1 on $[0,\epsilon/2]$ with all derivatives flat at both ends and mean $1/2$. For instance, with $u=2k/\epsilon$ use $e^{-1/u}/(e^{-1/u}+e^{-1/(1-u)})$ and extend by continuity. Reflect the step on $[\pi-\epsilon/2,\pi]$. Put
$$\phi(k)=-\pi+\epsilon/2+2\int_0^{|k|}s(t)\,dt,\qquad
H_2(x,k)=H_1(x,\phi(k)).$$
The map $\phi$ is smooth, even and periodic. It runs through $[-a,a]$ twice with slopes $+2$ and $-2$. The remaining intervals of total length $2\epsilon$ map into the flat region. Therefore every function $F$ constant on $|q|\ge a$ has
$$\int_{-\pi}^{\pi}F(\phi(k))\,dk=\int_{-\pi}^{\pi}F(q)\,dq.$$
This restricted identity is all that is needed. The two sweeps cancel in the degree, so $C(H_2)=0$ with unchanged minimum gap 2.

**Part (a).** Form $H_{\rm TI}=H_1(\mathbf k)\oplus H_1^*(-\mathbf k)$ and $H_{\rm T}=H_2(\mathbf k)\oplus H_2^*(-\mathbf k)$. Both have $\mathcal T=is_y\mathcal K$ with $\mathcal T^2=-1$. The first has inversion $I_2\otimes\sigma_z$ (called `C2_TI` in the data). The occupied Kramers-pair parities at $(0,0),(\pi,0),(0,\pi),(\pi,\pi)$ are $(+1,-1,-1,-1)$, giving $\nu=1$ by the [Fu–Kane parity criterion](https://arxiv.org/abs/cond-mat/0611341). For the second, deform $\phi$ to $\pi$ by $(1-u)\phi+u\pi$, $0\le u\le1$, then scale $\sin x,\cos x$ to zero together. The latter leg has mass at least 1. Using the time-reversed partner at each step gives a gapped homotopy to $2\sigma_z\oplus 2\sigma_z$ and $\nu=0$.

For any uniform drive $\mathbf A(t)=(A_x(t),0)$, $k_y$ is a conserved parameter. For the spin-up longitudinal current let $F(q)$ be the $k_x$-integrated signal of $H_1$ at fixed time and $k_y=q$. Both the initial occupied state and its evolution are determined by $H_1(k_x+A_x(t),q)$, so $F$ is constant on the flat region. The integral identity gives the same longitudinal current in $H_2$.

The two lower spin blocks obey
$$H_1^*(-x,-y)=\sigma_z H_1(x,-y)\sigma_z,\qquad
H_2^*(-x,-y)=\sigma_z H_2(x,y)\sigma_z.$$
Both relations hold with $x$ replaced by $x+A_x(t)$. The lower blocks thus give the same integrated longitudinal currents as the upper ones. For $H_1$ the reflection reverses $v_y$ and the two spins cancel. For $H_2$ the Hamiltonian is even in $y$ and $v_y$ odd, so each spin gives zero transverse current separately. Hence the full vector currents agree for every such waveform.

**Part (b).** The upper two-band blocks alone therefore have identical longitudinal current at this polarization despite $C=1$ versus $C=0$. The transverse current can differ, as the bichromatic example below shows.

**Numerical checks** (`cinfty_folding_exact.py` and `cinfty_folding_data.json`). A direct matrix check of all four spin blocks, including the even argument of the folded time-reversed block, gives maximum entry error $1.77\times10^{-15}$ over 64 sampled momenta. Centered differences of these matrices agree with the propagated velocity operators to $6.84\times10^{-9}$. The computed Chern numbers are 1 and $-2.15\times10^{-17}$. The minimum gaps of both models and along the sampled trivial homotopy are 2.

For the asymmetric bichromatic drive $A_x=[1.4\sin(\omega t)+0.5\cos(2\omega t+0.37)]\sin^2(\omega t/8)$, $\omega=0.6$, use four cycles, $N_{k_x}=24$ and $n_t=480$. The maximum relative longitudinal discrepancy decreases from $4.103\times10^{-2}$ to $7.180\times10^{-3}$, $7.734\times10^{-5}$ and $4.007\times10^{-13}$ at $N_{k_y}=64,128,256,512$. At 512, the peak spin-up transverse signals are $0.2220$ and $1.94\times10^{-16}$. Doubling $n_t$ changes the TI longitudinal trace by a relative $4.40\times10^{-3}$, while the relative discrepancy between the two models stays at $4.01\times10^{-13}$.

The relative vector difference is the maximum absolute component difference over the trace divided by the maximum absolute TI component. The harmonic difference is the largest absolute complex component difference over orders 1–6.

| Drive | $N_{k_y}$ | Relative vector difference | Max harmonic difference | $\max\lvert j_{y,\rm TI}\rvert$ | $\max\lvert j_{y,\rm T}\rvert$ |
|---|---:|---:|---:|---:|---:|
| `mono_x` ($\omega=0.5$) | 512 | `4.501e-13` | `6.623e-15` | `4.16e-17` | `1.30e-16` |
| `bichrom_x` ($\omega=0.6$) | 512 | `4.007e-13` | `1.367e-14` | `6.94e-17` | `3.89e-16` |
| `chirp_x` ($\omega=0.55$) | 512 | `1.651e-10` | `1.381e-13` | `5.55e-17` | `1.25e-16` |
| `mono_y` (control) | 256 | `2.952` | `7.813e-2` | `0.2710` | `1.0017` |
| `circ_xy` (control) | 256 | `4.154` | `5.818e-2` | `0.1549` | `0.7554` |

### 5.2 Part (c). The SSH chain at fixed positions and unit cell

Take $x_A=0$, $x_B=1/2$ with hoppings $(u,v)=(1.5,0.5)$. In the unit-cell gauge the winding of $u+v e^{-ik}$ is 0, becoming $-1$ on swapping $u,v$. The gap is $2|u-v|=2$. In the atomic-position gauge the upper off-diagonal element is
$$z(k)=u e^{ik/2}+v e^{-ik/2}.$$
Swapping hoppings conjugates $z$ for every $k$. The Hamiltonians and their velocity operators at $k+A(t)$ are therefore related by the same constant unitary $\sigma_x$. The ground-state projectors and driven states transform in the same way, giving identical bulk current for every uniform drive. The winding comparison depends on the stated cell and termination. The atomic-position gauge itself is periodic only up to a basis transformation.

On an asymmetric bichromatic drive the maximum absolute bulk discrepancy is $3.75\times10^{-16}$ (relative $4.47\times10^{-15}$). With open ends, the per-cell current discrepancies are $0.0265,0.0132,0.0102$ for $L=20,40,80$. The bulk identity does not extend to those finite wires.

---

## 6. Open Rashba wire with a Majorana mode or a trivial Andreev bound state

This comparison concerns a particular spectral diagnostic in superconductors. The control is a **topologically trivial superconductor**. It is outside the insulator class T in the problem. The T–TSC entry in Section 2 uses the independent construction in Section 3.

[Baldelli et al.](https://arxiv.org/pdf/2202.03547) studied subgap emission, the contrast $\log(P_{\rm half})/\log(P_{\rm gap})$ in Eq. (4), edge and bulk focusing in Fig. 3 and edge gates in Fig. 4. They identified trivial Andreev bound states (ABS) in regions of failed proximity as an open comparison. The following is a numerical test with one set of bulk parameters. It uses **band averages** in place of the two pointwise powers in Eq. (4).

In the Nambu basis $(c_\uparrow,c_\downarrow,c_\downarrow^\dagger,-c_\uparrow^\dagger)^T$, the electron onsite block is $(-\mu+V_j)I+(B/2)s_z$ and the forward hopping is $(-tI+i\alpha s_y)e^{iA_j}$. Use $H_h=-s_y H_{\rm el}^T s_y$ and real onsite singlet pairing. The check at $A=0.37$ with a nonuniform test potential gives maximum entry error zero for Hermiticity and $(\tau_y s_y)H^*(\tau_y s_y)=-H$. The parameters are $t=1,\ \mu=-2,\ \alpha=0.75,\ \Delta=0.75$. The class-D sign is the product of the signs of $(-\mu-2t\cos k)^2+\Delta^2-(B/2)^2$ at $k=0,\pi$, with the first gap closing at $B_c=1.5$.

- At $B=2.4$ the wire has $\mathcal Q=-1$ and a Majorana zero mode (MZM) at each end in the long-wire limit. The lowest positive energy is $1.31\times10^{-6}$ at $N=40$ and $2.64\times10^{-9}$ at $N=60$.
- At $B=0.6$ the clean trivial superconductor has $\mathcal Q=+1$ and lowest positive energy $0.461$ at $N=40$ and $0.455$ at $N=60$.
- For the ABS case use the same trivial bulk, turn pairing off on the outer six sites at each end and tune a local potential separately at each length. Both values round to $-0.379859$. This gives $E_0=1.35\times10^{-6}$ at $N=40$ and about $3\times10^{-14}$ at $N=60$. The latter is sensitive to eigensolver roundoff.

**Bulk gap check.** For $b=B/2$, $\xi=2(1-\cos k)$ and $u=2\alpha\sin k$ the smaller squared quasiparticle energy is
$$E_-^2=\xi^2+u^2+b^2+\Delta^2-2\sqrt{\xi^2u^2+b^2(\xi^2+\Delta^2)}.$$
At $k=0$ this is $(b-\Delta)^2$. To check it is a minimum, squaring the inequality $E_-^2\ge (b-\Delta)^2$ after isolating the radical reduces it to
$$(\xi^2-u^2)^2+4b(\Delta-b)\xi^2+4b\Delta u^2\ge0.$$
For $b=0.3$ all terms are nonnegative. For $b=1.2$, put $z=-\cos k$. The left side is
$$(1+z)(2.5225+8.1975z+60.9375z^2+39.0625z^3)
\ge(1+z)(2.5225+8.1975z+21.875z^2)\ge0,$$
since $z\ge-1$ and the quadratic has negative discriminant. Thus the full bulk gap $G=2|b-\Delta|$ equals 0.9 in both cases. Local end modifications leave that bulk value unchanged.

**Drive and observable.** For $N=40$ use $A(t)=1.2\sin(\omega t)\sin^2(\omega t/10)-10^{-5}t$ with $\omega=0.02$ for five cycles. The small bias tilt and the spatially focused pulses belong to this separate test. The bond phases are $A_j(t)=f_j A(t)$ with $f_j=1$ or a Gaussian of width 5 centered at the left edge or the middle, normalized to $\sum f_j^2=N-1$. The reported signal is the corresponding weighted current $-\partial H/\partial A$ per site summed over all $2N$ initially occupied modes with the BdG factor $1/2$. Crank–Nicolson propagation uses the indicated nominal step adjusted to end at the pulse duration. Sample spacing is about 1. The final occupied-state norm errors are below $1.8\times10^{-12}$ in the primary data.

Both FFTs in $P=|\mathrm{FT}(j)|^2/\max|\mathrm{FT}(-\dot A)|^2$ use a Hann window. Average $P$ over $[0.50,0.90]G$ and $[1.05,2.50]G$ for $P_{\rm sub}$ and $P_{\rm above}$ respectively. Report $R=\log_{10}(P_{\rm sub}/P_{\rm above})$ and $C_{\rm band}=\log(P_{\rm sub})/\log(P_{\rm above})$. With both powers below 1, a larger ratio can correspond to a smaller $C_{\rm band}$.

**Primary data** (`tsc_converged_N40.json`). The two energies are the lowest positive levels. Power and contrast entries separated by a slash follow the order of the time steps.

| Configuration | `dt` | $E_0$ | $E_1$ | $P_{\mathrm{sub}}$ | $P_{\mathrm{above}}$ | $\log_{10}(P_{\mathrm{sub}}/P_{\mathrm{above}})$ | $C_{\rm band}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `TSC_MZM_unif` | 0.25 / 0.125 | `1.31e-6` | `0.465` | `5.81e-4` / `7.71e-4` | `1.67e-4` / `2.04e-4` | `+0.54` / **`+0.58`** | `0.857` / `0.844` |
| `Triv_ABS_unif` | 0.25 / 0.125 | `1.35e-6` | `3.15e-5` | `1.87e-3` / `2.08e-3` | `3.70e-4` / `4.34e-4` | `+0.70` / **`+0.68`** | `0.795` / `0.797` |
| `Triv_clean_unif` | 0.25 / 0.125 | `0.461` | `0.491` | `1.03e-3` / `8.88e-4` | `2.85e-4` / `2.83e-4` | `+0.56` / **`+0.50`** | `0.843` / `0.860` |
| `TSC_MZM_edge` | 0.25 / 0.125 | `1.31e-6` | `0.465` | `3.33e-3` / `3.38e-3` | `1.67e-4` / `1.43e-4` | `+1.30` / **`+1.38`** | `0.656` / `0.642` |
| `TSC_MZM_bulk` | 0.25 | `1.31e-6` | `0.465` | `1.85e-3` | `7.13e-5` | **`+1.41`** | `0.659` |
| `Triv_ABS_edge` | 0.25 / 0.125 | `1.35e-6` | `3.15e-5` | `1.24e-3` / `1.18e-3` | `2.12e-5` / `2.06e-5` | `+1.77` / **`+1.76`** | `0.622` / `0.625` |
| `Triv_clean_edge` | 0.25 / 0.125 | `0.461` | `0.491` | `2.30e-3` / `2.37e-3` | `3.65e-4` / `3.81e-4` | `+0.80` / **`+0.79`** | `0.768` / `0.768` |
| `Triv_ABS_bulk` | 0.25 | `1.35e-6` | `3.15e-5` | `1.04e-3` | `2.55e-4` | **`+0.61`** | `0.830` |
| `Triv_clean_bulk` | 0.25 | `0.461` | `0.491` | `1.18e-3` | `3.71e-4` | **`+0.50`** | `0.854` |
| `TSC_MZM_Vedge0.5_edge` | 0.25 | `4.22e-6` | `0.465` | `2.32e-3` | `8.88e-5` | **`+1.42`** | `0.650` |
| `Triv_ABS_Vedge0.5_edge` | 0.25 | `9.23e-2` | `9.23e-2` | `7.22e-4` | `3.34e-6` | **`+2.33`** | `0.574` |

**Interpretation.** With uniform drive, the fine-step $R$ values for the MZM, trivial ABS and clean trivial wires are $0.58,0.68,0.50$. For the six uniform and edge-focused cases listed at both time steps, the largest observed change in $R$ on halving the propagation step is 0.0761 decade (the edge-focused MZM). This step-size comparison gives no certified absolute error bound.

**Sampling check.** `wire_sampling_check.py` replays all 17 entries in the table with a site-ordered banded Crank–Nicolson solve. Each replay uses the saved end potential, propagation step and Fourier window. It checks the Hamiltonian and the current vertex against the dense constructors and recovers $R$ at the original sampling rate within $3\times10^{-13}$. At fixed propagation step it then records the current every step, retaining the same FFT duration and hence the same frequency bins. The largest change in $R$ is $0.00118$ (gated edge-focused ABS at step 0.25, from 2.33450 to 2.33332). This checks the effect of sampling separately from the propagation step. See `wire_sampling_data.json`.

At the common step 0.25, the trivial ABS has $R=1.77$ under edge focusing and $0.61$ in the bulk. The MZM values are $1.30$ and $1.41$ despite larger absolute subgap power at the edge. Even the clean trivial wire gives $0.80$ versus $0.50$. A gate of 0.5 on the outer three sites at both ends moves $E_0$ of the trivial ABS to $0.0923$, still below $G/2$, while the MZM stays near zero. The gated ABS retains substantial subgap contrast ($R=2.33$). The presence of a large band contrast or its persistence under this gate is therefore insufficient evidence for a Majorana mode in these examples. The actual spectra and energy shifts differ.

The auxiliary $N=60,\omega=0.01$ uniform MZM run changes from $R=0.40$ to $0.62$ between steps 1 and 0.5 (`tsc_mzm_vs_abs_data.json`). Its sample spacing is about 2. The highest resolved angular frequency is then about $\pi/2$, so its upper window stops near 1.57 instead of $2.5G=2.25$. This diagnostic uses only the available bins and is susceptible to aliasing. The change of drive frequency and sampling relative to the primary data precludes an isolated length comparison. No continuum or large-system extrapolation is made from those runs.

---

## 7. Weak-field fundamental diagnostics under explicit restrictions

These tests require an ideal continuous-wave (CW) linear-response limit. They use the fundamental, $n=1$. In particular, the linear coefficient involves a limit of drive amplitudes, and the spectral support argument below uses an indefinitely long measurement. Neither is obtained by simply adding the first harmonic of each pulse to the finite record in Section 3. All checks in this section are in `positive_theorems_check.py` and `positive_theorems_data.json`.

### 7.1 Theorem 3 (T versus a 2D Chern TI)

Consider smooth **charge-conserving, insulating** 2D Bloch Hamiltonians at $T=0$ with PBC and zero broadening. Let $D_{cv}=E_c-E_v$ denote the energy to excite an occupied electron to an empty band at the same momentum. Use the physical Bloch velocities $v_i$ in the optical coupling, equal to $\hbar^{-1}\partial_{k_i}h$ for the momentum-shift models here. Assume $\Delta_0\le D_{cv}\le W$, at most $d_v$ occupied and $d_c$ empty bands, $\|v_i\|\le V$ in both directions and cell area at least $A_0>0$. Choose one frequency $0<\hbar\omega_1<\Delta_0/\sqrt{2}$ with
$$B=\frac{4\pi\,d_v d_c}{A_0}
\left(\frac{\hbar V}{\Delta_0}\right)^2
\frac{(\hbar\omega_1)^2}{\Delta_0^2-(\hbar\omega_1)^2}<\frac12.$$
Then rounding $(h/e^2)\operatorname{Re}\sigma_{xy}(\omega_1)$ to the nearest integer gives the signed Chern number in the chosen transverse convention. In particular this separates $C=0$ from $C\ne0$ among these insulators.

**Proof.** Choose the transverse sign so that
$$\Omega_{vc}=-2\hbar^2\operatorname{Im}\big[(v_x)_{vc}(v_y)_{cv}\big]/D_{cv}^2,\qquad
C=\frac{1}{2\pi}\int_{\rm BZ}d^2k\,\sum_{vc}\Omega_{vc}.$$
Combining the two opposite-frequency denominators in the subgap Hall part of the Kubo formula gives
$$\frac{h}{e^2}\operatorname{Re}\sigma_{xy}(\omega_1)
=\frac{1}{2\pi}\int_{\rm BZ}d^2 k\,
\sum_{vc}\Omega_{vc}\frac{D_{cv}^2}{D_{cv}^2-(\hbar\omega_1)^2}.$$
At degeneracies within either subspace the sums of the matrix-element products between fixed energy multiplets are traces and hence basis independent. The symmetric dissipative part vanishes below the gap. Subtract $C$, use $|\Omega_{vc}|\le 2(\hbar V/\Delta_0)^2$ and $\mathrm{area}({\rm BZ})=(2\pi)^2/A_{\rm cell}$, and bound the absolute error by $B$. The strict inequality gives the rounding result. $\square$

For a two-band model $h=\mathbf d\cdot\boldsymbol\sigma$ the curvature here is $+\hat{\mathbf d}\cdot(\partial_x\hat{\mathbf d}\times\partial_y\hat{\mathbf d})/2$. The plaquette orientation used in Sections 4–5 reports the opposite sign. For QWZ at $m=1$, the only preimage of the south pole of $\hat{\mathbf d}$ is $(0,0)$. The local derivatives of $(\hat d_x,\hat d_y)$ there form the identity matrix, and the outward normal is $-\mathbf e_z$. The degree is therefore $-1$ in this convention and the plaquette sum returns $+1$. The zero versus nonzero test is independent of this choice.

**Numerical checks.** The table uses $\omega_1=0.02$ on a $96^2$ mesh with $e=\hbar=A_0=1$ and $d_v=d_c=1$.

| Model | $C$ | $\Delta_0$ | $V$ | Hall sum ($e^2/h$) | Absolute error | $B$ |
|---|---:|---:|---:|---:|---:|---:|
| QWZ $m=3$ | 0 | 2 | 1 | $+0.000004$ | $3.86\times10^{-6}$ | $3.14\times10^{-4}$ |
| QWZ $m=1$ | $-1$ | 2 | 1 | $-1.000094$ | $9.38\times10^{-5}$ | $3.14\times10^{-4}$ |
| QWZ $m=1$, $k_x\mapsto 2k_x$ | $-2$ | 2 | 2 | $-2.000188$ | $1.88\times10^{-4}$ | $1.26\times10^{-3}$ |
| Double-Weyl slice $m=1$ | $+2$ | 1.29 | $\sqrt{2}$ | $+2.000256$ | $2.56\times10^{-4}$ | $3.63\times10^{-3}$ |

The bounds use analytic inputs. In QWZ at $m=1$, $|\mathbf d|^2=1+2(1-\cos x)(1-\cos y)$, and at $m=3$ the mass is at least 1. For the last row take $\mathbf d=(\cos x-\cos y,\sin x\sin y,1-\cos x-\cos y)$. Differentiation gives $V\le\sqrt{2}$. With $t=\cos x+\cos y$,
$$|\mathbf d|^2=(1-\cos x\cos y)^2+(1-t)^2
\ge f(t)=(1-t^2/4)^2+(1-t)^2.$$
Since $f''\ge1$, $f(t)\ge f(4/3)-f'(4/3)^2/2=304/729$. Thus $D_{cv}\ge 2\sqrt{304/729}>1.29$.

**Examples outside the rounding bound.**

1. A smooth $C=0$ two-band model can round to 1 without the velocity constraint. In two disjoint disks of radius 0.9 put polar textures $\hat{\mathbf d}=(\sin f\cos(l\theta),\sin f\sin(l\theta),\cos f)$ with $l=-32,+32$, respectively. Take $f$ decreasing smoothly from $\pi$ to 0 and flat to every order at both endpoints. The exterior points north. Each disk contributes $-l$ by integrating $l f^\prime\sin f/2$ over the normalized radius. Set the respective splittings to $D_a=1,D_b=\sqrt{3.88}$ inside the disks, interpolating smoothly outside in $[1,2]$. At $\omega_1=0.2$ the Hall sum is
$$32\left(\frac{D_a^2}{D_a^2-\omega_1^2}-\frac{D_b^2}{D_b^2-\omega_1^2}\right)=1.$$
The sampled radial check gives $0.99999999976$ and velocities reaching about 74.
2. The separate many-band illustration uses isolated equilateral triangles with zero intercell hopping, hence $C=0$. For one occupied orbital per triangle, unit radius, flux $0.7$, hopping magnitudes 1 and 2, and frequencies $(0.15,0.35)$, the two columns of Hall sums form a matrix with determinant $-5.88\times10^{-7}$. The two weights solving for the target $(1,1)$ are approximately $9024.33$ and $-37093.62$. Negative weights are implemented by reversing flux. Both position matrix elements scale with the triangle radius, so for a weight $w$ one can take an integer $M>4|w|$ and radius $\sqrt{|w|/M}<1/2$. The code checks this rescaling with integer counts. This example concerns just these two frequencies and the indicated target values. It imposes no uniform band-count bound.

### 7.2 Theorem 4 (restricted to semimetals with an optically active transition surface)

Use $e=\hbar=1$ and fix **one common** frequency $0<\omega_1<\Delta_0$ before choosing the sample. Consider the regular, spatially uniform bulk conductivity in the thermodynamic, zero-temperature, weak-field CW limit, with PBC and $\eta\to0^+$. There are no surfaces, disorder, interactions or collective modes. On the gapped side $\Delta_0$ bounds **occupied-to-empty transition energies** from below. For a TSC this means rigid-pairing BdG linear response, with a lower bound on the negative-to-positive quasiparticle energy differences. For example, a quasiparticle gap $g$ about zero on both sides gives a bound $2g$. The condensate delta function at zero frequency is outside the test.

On the semimetal side take $E_F=E_{\rm node}$. Assume the regular optical response exists at $\omega_1$. Require the following additional property for **each** allowed semimetal. Some pair of smooth band branches $v,c$ has a compact patch $P$ of positive $(d-1)$-dimensional measure on
$$D_{cv}(\mathbf k)=E_c(\mathbf k)-E_v(\mathbf k)=\omega_1$$
on which
$$E_v<E_F<E_c,\qquad 0<|\nabla_{\mathbf k}D_{cv}|\le L<\infty,\qquad
\sum_{i=1}^d |\langle c|v_i|v\rangle|^2\ge b^2>0.$$
Here $v_i$ is the physical optical velocity, with $v_i=\partial_{k_i}H$ in the two-band examples below. The bound is on the **interband** part. For smooth constant-rank multiplets one can sum the squares over both multiplets, which is independent of the choice of bases. The bands, patch, $L$ and $b$ may depend on the sample. One regular point with strict occupation inequalities and nonzero continuous interband strength suffices, by taking a small closed patch around it.

**Conclusion.** Measure the longitudinal in-phase responses for a fixed orthonormal set of $d$ linear polarizations. Their sum $S(\omega_1)=\sum_i\operatorname{Re}\sigma_{ii}^{\rm reg}(\omega_1)$ is positive for this restricted SM family and zero for each of the specified gapped bulks (T, TI, TSC). One prescribed axis suffices if the lower bound holds for that axis alone. This is an ideal fundamental-frequency test. It gives no common noise margin without uniform control of the patch and bounds.

**Proof.** The positive-frequency interband part of the spectral Kubo formula for a normal crystal is
$$\operatorname{Re}\sigma_{ii}^{\rm reg}(\omega_1)=
\frac{\pi}{\omega_1}\sum_{E_v<E_c}\int_{\rm BZ}\frac{d^d k}{(2\pi)^d}
(f_v-f_c)|\langle c|v_i|v\rangle|^2\delta(D_{cv}-\omega_1).$$
This follows by taking the absorptive part of the retarded denominator, using $-\operatorname{Im}(x+i0^+)^{-1}=\pi\delta(x)$ and replacing $D_{cv}$ in the prefactor by $\omega_1$ on its support (see [Barati and Abedinpour, Eq. (6)](https://arxiv.org/pdf/1705.02243)). Each term is nonnegative. On $P$, $f_v-f_c=1$. Restricting to that term and applying the coarea formula gives
$$S(\omega_1)\ \ge\ \frac{\pi}{\omega_1(2\pi)^d}
\int_P\frac{\sum_i|\langle c|v_i|v\rangle|^2}{|\nabla_{\mathbf k}D_{cv}|}\,dS
\ \ge\ \frac{\pi b^2\,\mathrm{area}(P)}{\omega_1(2\pi)^d L}>0.$$
On the gapped side no occupied-to-empty term has support. The same support argument applies to the BdG spectral sum with the physical charge vertex and Nambu factor $1/2$. At $T=0$ there are no thermally excited quasiparticles. Possible zero-frequency terms do not contribute at $\omega_1>0$. This proves the stated separation. $\square$

#### Why node separation and an energy span do not suffice

Here is an explicit smooth two-band Weyl crystal with $E_F=0$. On the cubic Brillouin torus write $(x,y,z)=(k_x,k_y,k_z)$ and set
$$q=(2-\cos x-\cos y-\cos z)/5,\qquad a=0.03,\qquad s=0.08,$$
$$\chi(q)=\begin{cases}\exp[-q^2/(s^2-q^2)],&|q|<s,\\0,& |q|\ge s,\end{cases}
\qquad H=\mathbf d\cdot\boldsymbol\sigma,\qquad
\mathbf d=(a\chi(q)\sin x,\ a\chi(q)\sin y,\ q).$$
Take the two orbitals at the same intracell position, with the optical coupling given by the shift of crystal momentum. The cutoff is flat at its endpoints. A node requires $q=0$, where $\chi=1$, and $\sin x=\sin y=0$. Only $(0,0,\pm\pi/2)$ work. The Jacobian determinants there are $\pm a^2/5$, giving two simple Weyl nodes of opposite chirality separated by $\pi$. The transition energy $D=2|\mathbf d|$ reaches 2 at $(\pi,\pi,\pi)$. Wherever the transverse components can be nonzero,
$$D\le 2\sqrt{s^2+2a^2}\simeq 0.181108<0.2.$$
Thus the entire $D=0.25$ surface is $q=\pm 1/8$. It is nonempty (take $x=y=0$, $\cos z=\mp5/8$) and regular (the critical values of $q$ are $-1/5,1/5,3/5,1$). In a neighborhood of the surface both $H$ and every $\partial_{k_i}H$ are proportional to $\sigma_z$. All interband velocities vanish there, so **every longitudinal absorption is exactly zero** at this frequency. This matches the subgap absorption of a gapped insulator, despite the large span. The example uses a smooth Bloch Hamiltonian with no finite hopping-range constraint. It concerns this absorption test alone.

The narrower example $0.02H_W$ below has the same node separation and maximum transition energy $0.20$. Indeed, $|\mathbf p|^2$ for $H_W$ is maximized at $\cos z=-1$, where it becomes $11-6(\cos x+\cos y)+2\cos x\cos y\le25$. It fails the surface hypothesis in a different way, because $D=0.25$ is empty.

#### Checks at $\omega_1=0.25$

For comparison use $H_W=\mathbf p\cdot\boldsymbol\sigma$ with $\mathbf p=(\sin x,\sin y,2-\cos x-\cos y-\cos z)$. At $x=y=0$, $\cos z=\pm1/8$, $D=0.25$ is regular and $|\langle c|v_x|v\rangle|^2=1$. This supplies the required patch by continuity.

* **Unbroadened lattice integral.** Set $\mathbf p=r\mathbf u$ with $r=\omega_1/2$ and $\mathbf u$ a unit vector. On this small sphere both $\cos x$ and $\cos y$ must be positive (a negative branch would give $p_z>r$). Write $c_j=\sqrt{1-p_j^2}$ for $j=x,y$ and $c_z=2-c_x-c_y-p_z$. Since $|c_z|<1$ there are two sheets in $k_z$, each with Jacobian $c_x c_y\sqrt{1-c_z^2}$. Their factor of two cancels the radial delta function's $1/2$. Hence
$$\operatorname{Re}\sigma_{xx}=
\frac{\pi r^2}{\omega_1(2\pi)^3}\int_{S^2}
\frac{1-(c_x u_x+p_x u_z)^2}{c_x c_y\sqrt{1-c_z^2}}\,d\Omega.$$
For an analytic check, the strip $|u_x|\le1/2$ has solid angle $2\pi$. There the numerator is at least $1-[(1+r)/2]^2$ and the Jacobian at most 1. This alone gives $\operatorname{Re}\sigma_{xx}\ge r^2(1-[(1+r)/2]^2)/(4\pi\omega_1)>0.00339$.
Gauss–Legendre orders $4,8,16,32$ in $u_z$ with twice as many equally spaced azimuths give $0.006704789085$, $0.006704789324$, $0.006704789324$, $0.006704789324$. The two-cone value $\omega_1/(12\pi)=0.006631456$ keeps only the leading small-frequency term (set $c_x=c_y=1,c_z=p_x=0$ in the integrand).
* **Dark surface.** In `dark_weyl_check` the maximum squared interband velocity on each axis is zero at 3,340 sampled resonant points. A control at $x=y=0$, $q=0.02$ gives $|\langle c|v_x|v\rangle|^2=7.88\times10^{-4}$. The exact zero on the entire resonant surface follows from the support argument above.
* **Finite broadening.** The original shifted $128^3$ grid with Gaussian widths $0.05,0.03,0.02$ gives $0.007001,0.006953,0.006847$ for $H_W$. These finite-grid values mix broadening and quadrature errors. For $0.02H_W$ the corresponding $64^3$ values are $1.20\times10^{-3},2.42\times10^{-4},2.35\times10^{-5}$. Replacing 2 by 4 in $H_W$ gives a trivial insulator with exact minimum gap 2. Both latter models have zero absorption at $0.25$ in the clean limit by lack of resonant transitions.

### 7.3 Why Theorem 3 does not separate TI from TSC

The Hall rounding argument assumes charge conservation. As [Qi, Hughes and Zhang, Eq. (4) and Figs. 2–3](https://arxiv.org/pdf/1003.5448) explain, a weakly paired Chern insulator can have two co-propagating Majorana edge modes for one original chiral complex edge mode. Its BdG Chern number counts the net number of chiral Majorana modes. One cannot substitute this mode count for the charge Hall response.

Take the Section 4 QWZ matrix $h$ at $m=1$, chemical potential zero and real onsite singlet pairing $p$. In the rigid-pairing model use
$$\mathcal H_p(\mathbf k,\mathbf A)=
\begin{pmatrix}
h(\mathbf k+\mathbf A)&ip\sigma_y\\
-ip\sigma_y&-h^T(-\mathbf k+\mathbf A)
\end{pmatrix}.$$
At $p=0$ this is the doubled description of the charge-conserving insulator. The occupied electron and hole blocks each contribute $C$ to the BdG Chern number. Indeed, the hole block conjugates the unoccupied band of Chern number $-C$ and reverses both momenta. The pairing perturbation has norm $|p|$ and the normal bands satisfy $|E|\ge 1$, so for $|p|<1$ the bulk remains gapped, with transition energies at least $2(1-|p|)$. The BdG invariant stays $2C$ and the paired phase supports chiral Majorana boundary modes.

At fixed subgap $\omega_1$ the bulk charge response is continuous at $p=0$. The occupied and empty spectral subspaces stay separated and the inter-subspace Kubo denominators stay uniformly away from zero for small $p$. Summing over whole subspaces removes any dependence on the eigenbasis at degeneracy. At $p=0$ the two Nambu copies with factor $1/2$ reproduce the normal response. Thus a strict rounding margin at $p=0$ persists for sufficiently small nonzero pairing.

**Numerical check.** In Section 7.1's sign convention, let $V_i=\partial_{A_i}\mathcal H_p|_{\mathbf A=0}$ and $D_{cv}=E_c-E_v$ for $E_v<0<E_c$. The subgap Hall sum in units $e^2/h$ with unit cell area 1 is
$$\frac{2\pi}{2}\left\langle\sum_{v,c}
\frac{-2\,\operatorname{Im}\big[(V_x)_{vc}(V_y)_{cv}\big]}{D_{cv}^2-\omega_1^2}
\right\rangle_{\rm BZ}.$$
The hole block of $V_i$ is $-(\partial_i h)^T(-\mathbf k)$, with the opposite sign to the hole block of $\partial_{k_i}\mathcal H_p$. Using the momentum derivative for the Chern number instead requires $\omega=0$ and no Nambu factor. The table uses $\omega_1=0.02$.

| Pairing $p$ | Lower bound on $D_{cv}$ | $32^2$ Hall sum | $64^2$ Hall sum | $96^2$ Hall sum | Rounded |
|---:|---:|---:|---:|---:|---:|
| 0 | 2.0 | $-1.000093761$ | $-1.000093761$ | $-1.000093761$ | $-1$ |
| 0.05 | 1.9 | $-0.997752657$ | $-0.997752656$ | $-0.997752656$ | $-1$ |

**Check of the rounding margin without momentum discretization.** Write $h=\mathbf d\cdot\boldsymbol\sigma$, $\Gamma=(\sigma_x,\tau_z\sigma_y,\tau_z\sigma_z)$ and $R=\tau_x\sigma_x$ in Nambu and spin space. The $\Gamma_i$ obey the Pauli algebra and commute with $R$. Direct multiplication gives
$$\mathcal H_p(\mathbf k,0)=\mathbf d\cdot\Gamma+pR\Gamma_3,\qquad
V_i=\tau_z(\partial_i\mathbf d)\cdot\Gamma.$$
In sector $R=s=\pm1$ set $\mathbf d_s=\mathbf d+s p\,\mathbf e_z$, $E_s=|\mathbf d_s|$ and $\mathbf n_s=\mathbf d_s/E_s$. The vertex flips $s$ since $\tau_z$ anticommutes with $R$. In each sector the occupied and empty projectors have the Pauli forms $(1\mp\mathbf n_s\cdot\Gamma)/2$. With $\mathbf a=\partial_x\mathbf d$ and $\mathbf b=\partial_y\mathbf d$, the numerator for an occupied $s$ to empty $-s$ transition is
$$-2\operatorname{Im}\operatorname{tr}\left[
\frac{1-\mathbf n_s\cdot\boldsymbol\sigma}{2}(\mathbf a\cdot\boldsymbol\sigma)
\frac{1+\mathbf n_{-s}\cdot\boldsymbol\sigma}{2}(\mathbf b\cdot\boldsymbol\sigma)\right]
=(\mathbf n_s+\mathbf n_{-s})\cdot(\mathbf a\times\mathbf b).$$
Both sectors contribute equally. After the factor $1/2$ the Hall sum is $2\pi$ times the zone mean of this numerator divided by $(E_++E_-)^2-\omega_1^2$.

Put $u=|p|$, $E=|\mathbf d|\ge1$, $D_*=4-\omega_1^2$. The derivative of a normalized vector along the mass shift has norm at most $1/(1-u)$, so each $\mathbf n_s$ moves by at most $u/(1-u)$. Also $|\mathbf a\times\mathbf b|\le1$ and
$$4E^2\le(E_++E_-)^2\le2(E_+^2+E_-^2)=4(E^2+u^2).$$
The lower inequality is the triangle inequality for $\mathbf d_++\mathbf d_-$. The numerator at zero pairing is bounded by 2. Consequently the change in the dimensionless Hall sum is at most
$$2\pi\left[\frac{2u}{(1-u)D_*}+\frac{8u^2}{D_*^2}\right].$$
At $u=0.05$ and $\omega_1=0.02$ this is below $0.17322$. Adding the normal-state bound $\pi\omega_1^2/D_*$ gives a distance below $0.174$ from $-1$, strictly inside the rounding interval. The script also compares the sector trace directly with the four-band matrix sum. For an arithmetic check of the rounding margin, replacing $\pi$ in both error bounds by $22/7$ still gives a sum below $0.174$.

The $p=0$ and $p=0.05$ models thus give a Chern TI and a chiral TSC in the same rounding interval. The computed unrounded numbers differ. This example refutes the proposed use of **rounding** as a class discriminator. It leaves separation by other weak-field data open.

---

## 8. Relation to the open question

The platform asks for separation **across systems**, including variation in dispersion, matrix elements, symmetry and surface contributions. A diagnostic within one family may work well even if another family supplies a counterexample. [Riaz et al.](https://iopscience.iop.org/article/10.1088/1361-648X/aea1b4) review this distinction, and [Neufeld et al.](https://arxiv.org/abs/2303.17300) test specific proposed HHG signatures in microscopic calculations. Examples of more targeted observables include channel-resolved intensities in [Lorenzo et al.](https://arxiv.org/abs/2508.15631), double circular dichroism in [Sufyan and Neufeld](https://arxiv.org/abs/2604.21121) and optical probes of node charge in [González et al.](https://arxiv.org/abs/2612.36038). Section 7.1 gives the explicit double-Weyl slice used here.

The Majorana comparison is motivated by the boundary sensitivity in [Pattanayak, Pujari and Dixit](https://arxiv.org/abs/2101.09882) and the Andreev-state question in [Baldelli et al.](https://arxiv.org/abs/2202.03547). The weak-field arguments use the spectral Kubo formula as in [Barati and Abedinpour](https://arxiv.org/pdf/1705.02243) and the weak-pairing topology in [Qi, Hughes and Zhang](https://arxiv.org/pdf/1003.5448). The finite-frequency paired-lattice numbers in Section 7.3 are calculated here.

Theorem 1 addresses the finite measurement list itself. For the stated pulses, equality of the entire list of complex components also defeats any postprocessing of that list. Theorem 2 supplies examples with a fixed small band count for a restricted drive geometry. These results leave room for the model-dependent diagnostics in the platform record.

---

## 9. Reproduction

Run the scripts from this folder. The Section 7 checks require Python and NumPy only. For the other computations use SciPy as well, and Numba for Section 4. The single-thread settings below apply to all commands.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 positive_theorems_check.py
python3 verify_results.py
```

The first Python command regenerates `positive_theorems_data.json`. Section 7.1 uses `theorem_A` and the two `counterexample_A` entries. Section 7.2 uses `theorem_B_and_narrow_weyl`, including the two surface calculations. Section 7.3 uses `weakly_paired_QWZ`. The strict inequalities and counterexamples are justified analytically in Section 7.

The second Python command reads the supplied JSON files without changing them. It checks the dark-surface inequalities and the margin for Hall rounding with rational bounds, integrates the active shell using another polar axis and diagonalization, and rechecks the BdG invariant and the charge vertices on a shifted mesh. It also propagates the dimer parameters using Bloch-vector rotations against the stored seed records. The largest relative residual in this independent replay was $1.73\times10^{-7}$, illustrating the cancellation in Section 3.3. The remaining tests check entries in the folding, two-band and wire tables.

For the remaining sections, each script writes its corresponding JSON file in the working directory. The time refinement reads the supplied two-band fit. The sampling check reads the supplied 40-site data. Each can be run directly without regenerating its input.

| Section | Command | Output |
|---|---|---|
| 3 | `python3 theorem1_exact_multidrive.py` | `theorem1_data.json` |
| 4 | `python3 twoband_exact_match.py` | `twoband_exact_match_data.json` |
| 4 | `python3 twoband_refinement.py` | `twoband_refinement_data.json` |
| 5 | `python3 cinfty_folding_exact.py` | `cinfty_folding_data.json` |
| 6 | `python3 run_tsc_converged_N40.py` | `tsc_converged_N40.json` |
| 6 | `python3 wire_sampling_check.py` | `wire_sampling_data.json` |
| 6 | `python3 tsc_mzm_vs_abs.py` | `tsc_mzm_vs_abs_data.json` |

Floating-point fits, QR pivots, near-zero eigenvalues and last-place residuals can vary with numerical libraries. The data files include parameters and grid information to distinguish a change of fit from a change of resolution.

---

## 10. Limitations and open questions

- **Pulse protocols.** The separation of supports in Lemma 1 uses different durations. It does not treat a list containing different amplitudes or polarizations at the same duration. The constructed pairs depend on the list. They need not agree under arbitrary new drives.
- **Materials.** Theorem 1 allows decoupled trivial bands in unbounded number. For fixed simultaneous bounds on band count, hopping range and velocities, the general strong-field problem using only $n\ge2$ remains open beyond the special cases above. The smooth folding in Section 5 does not impose finite hopping range.
- **Numerics.** The two-band fit is grid-dependent. The open-wire results compare particular contrasts for one parameter set. Neither establishes identical continuum spectra.
- **Linear response.** Theorems 3 and 4 use zero-temperature clean bulk response at the fundamental. Hall rounding is restricted to charge-conserving 2D insulators. The absorption test requires the extra optical hypothesis at a common frequency. Its lower bound depends on the sample. No general TI–TSC weak-field separator or test of superfluid weight is provided.
