# PC-008434: harmonic yields from finitely many distinct-duration pulses do not separate topological classes when band count is unbounded


## 1. Exact Statement and Main Answer

We consider clean electronic crystals described by non-interacting Bloch or Bogoliubov–de Gennes (BdG) Hamiltonians in the four classes posed in PC-008434, at a fixed minimum distance from any phase transition (direct bulk gap $\Delta_{\min} \ge \Delta_0 > 0$ for gapped classes; minimum momentum-space node separation or nodal-line extent $\ge \delta k_0 > 0$ for semimetals):

- **T**: trivial gapped insulators (zero winding $W$, Chern $C$, and $\mathbb{Z}_2$ invariant $\nu$),
- **TI**: gapped topological insulators (nonzero 1D winding $W$, 2D Chern $C$, or 2D/3D $\mathbb{Z}_2$ invariant $\nu$),
- **SM**: gapless topological semimetals (protected Weyl points, Dirac points, or nodal lines),
- **TSC**: gapped topological superconductors with Majorana boundary modes (BdG).

**Short answer: no, for any finite set of pulses with pairwise different durations, if the number of bands is not bounded.** Under these assumptions no finite list of harmonics $n \le n_{\max}$ separates any pair among `{T, TI, SM, TSC}`, even when intensity, phase and polarization are all recorded (all complex components $\mathbf{J}_n(D_k) \in \mathbb{C}^d$ for $n = 1, \dots, n_{\max}$ and $k = 1, \dots, K$). Two cases are not covered: scans of field strength or polarization at one fixed pulse duration, and materials with a bounded number of bands. The constructions add very many trivial bands ($10^9$ to $10^{11}$ copies in the numerical examples).

The results are:

1. **Theorem 1 (finite-drive indistinguishability, all 6 pairs):** For any $\Delta_0 > 0$, any $\delta k_0 > 0$, any fixed finite set of real-analytic finite-duration strong-field drives $\mathcal{D} = \{D_1, \dots, D_K\}$ with distinct durations $T_1 > T_2 > \dots > T_K > 0$ ($\mathbf{A}_k(0)=\mathbf{A}_k(T_k)=\mathbf{0}$, $\mathbf{E}_k = -\dot{\mathbf{A}}_k \not\equiv \mathbf{0}$), and any finite harmonic cutoff $n_{\max}$, there exist clean gapped/node-separated pairs $(H_1, H_2) \in X \times Y$ for **every** pair $(X, Y)$ among `{T, TI (1D W, 2D C, 2D Z₂), SM (Weyl, Dirac, nodal-line), TSC (1D Kitaev/Rashba)}` whose complex harmonic vectors $\mathbf{J}_n(D_k) \in \mathbb{C}^d$ agree **identically** for all $1 \le k \le K$ and $1 \le n \le n_{\max}$ (even enforcing a fixed upper bandwidth cap $W > \Delta_0$, strictly intracell hopping/dipole $|\boldsymbol{\delta}| < a/2$, equal band count and filling, exact PBC/OBC equivalence of the auxiliary trivial blocks, and optional weak symmetry-preserving inter-block coupling). The number of added trivial bands is finite but not bounded in advance. Numerically illustrated for 7 representative pairs on $N = 60$ real observables (3 drives × 5 harmonics × complex $(J_{n,x}, J_{n,y})$) with numerically evaluated contraction norms $\|I - G^{-1}J\|_2 \le 0.05694$ and residuals $6.60\times 10^{-10}$ to $1.20\times 10^{-7}$ after 10 Newton steps (`theorem1_exact_multidrive.py`).
2. **Entry-Point Construction (2-band trivial $C=0$ vs. 2-band Chern $C=1$, no direct sums):** Using an unconstrained spherical parameterization $R(\mathbf{k}) = 1 + \rho(\mathbf{k})^2 \ge 1$ (analytically guaranteeing gap $\ge 2.0$ everywhere) and $\hat{\mathbf{d}}(\mathbf{k}) = (\sin u \cos v, \sin u \sin v, \cos u)$ with globally periodic $u, v: T^2 \to \mathbb{R}$ (analytically guaranteeing $C = 0$), we construct a smooth 2-band trivial insulator (`gap ∈ [2.000000, 3.2711]`) whose harmonics $n = 1, \dots, 6$ (complex $J_{n,x}$ and $J_{n,y}$) numerically match those of QWZ ($C=1$, $m=1.0$, `gap ∈ [2.0, 6.0]`) under one fixed strong elliptical drive (`ε=0.5, ω=0.6, A_{x0}=1.2`). The agreement is to $10^{-10}$ relative on the time grid used (320 steps, `nk = 128` and `160`). With a converged time step the listed parameters agree to 0.6% overall (single components differ by up to 8%), and a small parameter change restores the match (`twoband_exact_match.py`, Section 4).
3. **Theorem 2 (equal currents for all drives of one linear polarization, by $C^\infty$ folding, and SSH):**
   - **(a) `(T, 2D Z₂ TI)`:** We construct an explicit $C^\infty$ periodic, time-reversal-symmetric ($\mathcal{T}^2=-1$), 4-band 2D $\mathbb{Z}_2$ TI ($H_{\mathrm{TI}}$, $C_2$-symmetric, Fu–Kane $\nu = 1$, gap $= 2.0$) and a $C^\infty$ periodic, $\mathcal{T}$-symmetric, 4-band trivial insulator ($H_{\mathrm{T}}$, explicit $\mathcal{T}$-preserving homotopy to atomic limit keeping gap $\ge 2.0$, $\nu = 0$) whose **full 2-component current $\mathbf{j}(t) = (j_x(t), j_y(t))$ agrees identically** ($j_y(t) \equiv 0$ for both) for **every** $x$-polarized classical drive $A_x(t)$ (arbitrary intensity, frequency, waveform, chirp, or pulse shape, all $n \ge 1$, all $t$). Verified to relative error $3.87 \times 10^{-13}$ (bichromatic $x$-drive), $4.34 \times 10^{-13}$ (monochromatic $x$-drive), $1.65 \times 10^{-10}$ (chirped $x$-drive), and $|j_y| \le 1.21 \times 10^{-16}$, while $y$-polarized (`2.95`) and circular (`4.15`) drives separate them (`cinfty_folding_exact.py`).
   - **(b) `(T, 2D Chern C=1)`:** The spin-up blocks $(H_1, H_2)$ are 2-band $C^\infty$ models with $C = 1$ vs. $C = 0$ and identical gap $= 2.0$ whose **longitudinal** current $j_x(t)$ agrees identically for **every** $x$-polarized drive $A_x(t)$, while transverse currents differ ($|j_{1,y}| = 0.222$ vs. $|j_{2,y}| \le 5.95\times 10^{-16}$), so this pair is separated only by the transverse current.
   - **(c) `(T, 1D winding W)`:** The 1D SSH chain with fixed atomic positions $x_A = 0, x_B = 1/2$ and swapped hoppings $(u,v) \leftrightarrow (v,u)$ ($W = 0$ vs. $W = -1$, gap $= 2|u-v| = 2.0$) satisfies $H_B(k+A(t)) = \sigma_x H_A(k+A(t))\sigma_x$ and yields **identical bulk current $j_B(t) \equiv j_A(t)$ for all classical drives $A(t)$** (verified to relative error $4.47\times 10^{-15}$), with OBC finite-size edge differences decreasing with $L$.
4. **Numerical comparison for `(T, TSC)` (1D Lutchyn–Oreg Rashba+SC wire, MZM vs. trivial ABS):** Motivated by the open caveat in Baldelli et al. (`arXiv:2202.03547`, Summary & outlook), we simulate, for one parameter set, the exact particle-hole-symmetric 1D Rashba nanowire + proximity $s$-wave SC BdG Hamiltonian (fixing exact PHS $\mathcal{P} H_{\mathrm{BdG}}(t)\mathcal{P}^{-1} = -H_{\mathrm{BdG}}(t)$ to error `0.00`). Comparing TSC+MZM ($\mathcal{Q} = -1$, $E_0 = 1.31\times 10^{-6}$ at $N=40$, $2.64\times 10^{-9}$ at $N=60$), clean trivial SC ($\mathcal{Q} = +1$, $E_0 = 0.461$), and trivial SC hosting failed-proximity normal-segment Andreev bound states (ABS, $\mathcal{Q} = +1$, **exact matched bulk gap $0.9000$**, $E_{\mathrm{ABS}} = 1.35\times 10^{-6}$ at $N=40$, $3.02\times 10^{-14}$ at $N=60$), the trivial ABS gives sub-gap contrast comparable to or larger than the MZM for the signatures of Baldelli Eq. (4) (`C_eq4_band`), Fig. 3 (edge-focused vs. bulk-focused contrast), and Fig. 4 (sub-gap emission persisting under edge-gate perturbation $V_{\mathrm{edge}} = 0.5$ even after $E_{\mathrm{ABS}}$ splits to $0.0923$). The contrast values are accurate to about 0.1 decade, and under uniform drive the clean trivial wire scores about as high as the MZM wire, so this metric has little discriminating power here (`tsc_mzm_vs_abs.py`, `tsc_converged_N40.json`).
5. **Theorems 3 and 4 (separation under explicit restrictions, plus counterexamples when a restriction is dropped):**
   - **Theorem 3 (`T` vs. `2D Chern TI`):** Under clean 2D PBC bulk, $T=0$, $\eta=0^+$, uniform bounds $\Delta_0 \le \Delta_{cv}(\mathbf{k}) \le W$, band counts $d_v, d_c$, velocity $\|v_j\| \le V$, and weak-field ($E_0\to 0$) fundamental ($n=1$) transverse response $\operatorname{Re}\sigma_{xy}(\omega_1)$ at a single frequency $0 < \omega_1 < \Delta_0$ below an explicit Kubo bound, rounding $(h/e^2)\operatorname{Re}\sigma_{xy}(\omega_1)$ recovers $C$ exactly. Removing the velocity bound $V$ (keeping gap $\in [\Delta_0, 2\Delta_0]$) breaks this (shown by a smooth 2-band $C=0$ skyrmion–antiskyrmion Berry dipole hitting $\operatorname{Re}\sigma_{xy}(0.2) = 1.000000000\,e^2/h$, and 3-site flux-threaded triangular molecules hitting $(1,1)$ at $(\omega_1,\omega_2)=(0.15,0.35)$ via an invertible Cauchy matrix to residual $2.18\times 10^{-14}$).
   - **Theorem 4 (`SM` vs. gapped `{T, TI, TSC}`):** Under clean bulk PBC (no gapless surfaces), $T=0$, $\eta=0^+$, undoped SM ($E_F = E_{\mathrm{node}}$), and a uniform lower bound on the SM node energy width $W_{\mathrm{SM}} \ge W_0 > 0$, a single weak-field ($E_0\to 0$, $T\to\infty$) fundamental ($n=1$) absorption measurement $\operatorname{Re}\sigma_{ii}(\omega_1)$ at $0 < \omega_1 < \min(\Delta_0, W_0)$ gives $0$ for all gapped bulk classes and $>0$ (for some axis $i$) for every undoped SM. No lower bound on the absorption is given, so this is not a noise-tolerant test. Removing $W_0$ yields a trivial narrow-band Weyl SM counterexample ($H_W^{\mathrm{narrow}} = 0.02 H_W$, node separation $\delta k_0 = \pi$, bandwidth $0.20 < \omega_1 = 0.25$) whose absorption vanishes exponentially as $\eta \to 0^+$ (`positive_theorems_check.py`).

---

## 2. Pairwise Summary

| Class pair | Finite pulse set, pairwise distinct durations, unbounded band count | All linear $A_x(t)$ drives simultaneously | Weak-field CW $n=1$ ($\omega_1>0$, PBC, $T=0$, $\eta=0^+$, bounded $V, d, W_0$, undoped) | Strong-field $n\ge 2$ only, bounded $V, d$ |
|---|---|---|---|---|
| **(T, 1D winding $W$)** | **No** (Thm. 1) | **No** for SSH, bulk $j_B\equiv j_A$ (Thm. 2c) | **No** (SSH bulk $\sigma_{xx}$ identical) | Open  |
| **(T, 2D Chern $C$)** | **No** (Thm. 1; 2-band single drive: Sec. 4) | **No** for $j_x$ alone (Thm. 2b); $j_y$ differs via $\sigma_{xy}(0)$ | **YES** via $\operatorname{Re}\sigma_{xy}(\omega_1)$ (Thm. 3) | Open |
| **(T, 2D $\mathbb{Z}_2$ TI)** | **No** (Thm. 1) | **No** for **both** $(j_x, j_y)$ (Thm. 2a) | **No** ($\sigma_{xy}=0$ for both) | Open |
| **(T, SM)** | **No** (Thm. 1) | Open (no-go fails for $\operatorname{Re}\sigma_{xx}$ as $\omega\to 0$ at $W_{\mathrm{SM}}\ge W_0$) | **YES** via $\operatorname{Re}\sigma_{ii}(\omega_1)$ (Thm. 4) | Open |
| **(T, TSC)** | **No** (Thm. 1) | Open (bulk BdG coupling differs from normal) | Not by $\operatorname{Re}\sigma_{ii}$ (both gapped in PBC). The superfluid weight in the $n=1$ response can distinguish superconductors from insulators; it is not treated here | Open |
| **(TI, SM)** | **No** (Thm. 1) | Open | **YES** via $\operatorname{Re}\sigma_{ii}(\omega_1)$ (Thm. 4; PBC only!) | Open |
| **(TI, TSC)** | **No** (Thm. 1) | Open | **YES** only for Chern TI vs. TSC via $\operatorname{Re}\sigma_{xy}(\omega_1)$ (Thm. 3); for $W$/$\mathbb{Z}_2$ not by $\operatorname{Re}\sigma$, superfluid weight not treated here | Open |
| **(SM, TSC)** | **No** (Thm. 1) | Open | **YES** via $\operatorname{Re}\sigma_{ii}(\omega_1)$ (Thm. 4; PBC only!) | Open |

*(Note: Throughout, "Yes" for weak-field CW $n=1$ requires **all** listed restrictions simultaneously — in particular PBC bulk excluding gapless TI/TSC surfaces, $T=0$, $\eta=0^+$, undoped $E_F = E_{\mathrm{node}}$ for SM, and uniform bounds $V, d, W_0$. Notice also that for Chern $+C$ vs. $-C$, $H^*(\mathbf{-k})$ gives opposite $j_y$ and identical $j_x$ for linear drives.)*

---

## 3. Theorem 1: Finite-Drive Indistinguishability

### 3.1 Building Block: Flat-Band Intracell Polar Heterodimers

Fix lattice dimension $d \in \{1, 2, 3\}$ (unit cell size $a = 1$) and consider a periodic crystal of decoupled two-site intracell polar heterodimers with sublattice positions $\mathbf{x}_A = \mathbf{0}$ and $\mathbf{x}_B = \boldsymbol{\delta}$ ($0 < |\boldsymbol{\delta}| < 1/2$), onsite energy splitting $2\Delta$ ($\Delta \ge \Delta_0/2$), and intracell hopping $\lambda > 0$:
$$H_T(\boldsymbol{\delta}, \Delta; \lambda) = \sum_{\mathbf{r}} \left[\Delta(n_{\mathbf{r},A} - n_{\mathbf{r},B}) + \lambda(c_{\mathbf{r},A}^\dagger c_{\mathbf{r},B} + \text{h.c.})\right].$$
In the standard electron convention ($q=-e$, $e=\hbar=1$, $\mathbf{E} = -\dot{\mathbf{A}}$, length-gauge Hamiltonian $H_L(t) = \Delta\sigma_z + \lambda\sigma_x + \mathbf{E}(t)\cdot\hat{\mathbf{X}}$ with $\hat{\mathbf{X}} = \boldsymbol{\delta}(I-\sigma_z)/2$), the gauge transformation $U(t) = e^{i\mathbf{A}(t)\cdot\hat{\mathbf{X}}}$ maps the dynamics to the velocity-gauge $2\times 2$ Hamiltonian
$$H_V(t) = \Delta\sigma_z + \lambda\left(e^{i\boldsymbol{\delta}\cdot\mathbf{A}(t)}\sigma_+ + e^{-i\boldsymbol{\delta}\cdot\mathbf{A}(t)}\sigma_-\right),$$
with velocity operator $\hat{\mathbf{v}}(t) = +\partial_{\mathbf{A}} H_V(t) = \lambda\boldsymbol{\delta}\left(ie^{i\boldsymbol{\delta}\cdot\mathbf{A}(t)}\sigma_+ - ie^{-i\boldsymbol{\delta}\cdot\mathbf{A}(t)}\sigma_-\right)$ (in units $e=\hbar=1$, the physical charge current is $\mathbf{j}(t) = -\langle\hat{\mathbf{v}}(t)\rangle$; throughout Secs. 3–5 we match $\mathbf{v} = +\partial_{\mathbf{A}} H_V$ consistently across every model, so matching $\mathbf{v}$ identically matches $\mathbf{j}$).

**Properties:**
1. **Strictly trivial and flat-band:** Eigenenergies are $\pm\sqrt{\Delta^2 + \lambda^2}$, giving constant direct gap $2\sqrt{\Delta^2 + \lambda^2} > 2\Delta \ge \Delta_0$ for all $\lambda \in \mathbb{R}$. Continuously taking $\lambda \to 0$ connects $H_T$ to the atomic limit $\Delta\sigma_z$ without closing the gap.
2. **Symmetry compatibility:** $H_T^*(-\mathbf{k}) = H_T(\mathbf{k})$ (in canonical gauge $e^{i\boldsymbol{\delta}\cdot\mathbf{k}}$), so $H_T \otimes I_2$ satisfies spinful time reversal $\mathcal{T} = is_y\mathcal{K}$ ($\mathcal{T}^2=-1$). In Nambu form $H_{T,\mathrm{BdG}}(\mathbf{k}) = H_T(\mathbf{k}) \oplus (-H_T^T(-\mathbf{k}))$, it satisfies exact particle-hole symmetry $\mathcal{P}$ with trivial class-D invariant $\mathcal{Q} = +1$ and identical physical current (including the BdG factor $1/2$).
3. **Exact PBC = OBC equivalence:** No inter-cell bonds are cut under OBC, so the current per unit cell is identical for PBC and every finite system size $L$.
4. **Even real-analyticity and exact $O(\lambda^2)$ formula:** Conjugation by $\sigma_z$ maps $\lambda \mapsto -\lambda$, so the response vector $\mathbf{y}(H_T(\boldsymbol{\delta}, \Delta; \lambda))$ is an even real-analytic function of $\lambda$:
   $$\mathbf{y}(H_T(\boldsymbol{\delta}, \Delta; \lambda)) = \lambda^2 \mathbf{g}(\boldsymbol{\delta}, \Delta) + \lambda^4 \tilde{\mathbf{h}}(\boldsymbol{\delta}, \Delta; \lambda^2).$$
   Starting from the exact ground state of $H_V(0) = \Delta\sigma_z + \lambda\sigma_x$ (where $c_e(0) = -\lambda/(2\Delta) + O(\lambda^3)$) with $\mathbf{A}(0)=\mathbf{0}$, first-order interaction-picture perturbation theory yields
   $$c_e(t) = -\frac{\lambda}{2\Delta} - i\lambda \int_0^t ds\, e^{i\phi(s)}, \qquad \phi(t) := \boldsymbol{\delta}\cdot\mathbf{A}(t) + 2\Delta t.$$
   Integrating by parts using $\dot{\phi} = 2\Delta - \boldsymbol{\delta}\cdot\mathbf{E}$ cancels the initial boundary term, giving
   $$\mathbf{j}_{\lambda}(t) = -\frac{\lambda^2 \boldsymbol{\delta}}{\Delta} \operatorname{Re}\!\left[e^{-i\phi(t)} \int_0^t ds\, (\boldsymbol{\delta}\cdot\mathbf{E}(s))\, e^{i\phi(s)}\right] + O(\lambda^4).$$
   Taking $\mathbf{J}_n(D_k) = \frac{1}{T_k}\int_0^{T_k} e^{in\omega_k t}\mathbf{j}(t)\,dt$ gives the exact coefficient $\mathbf{g}(\boldsymbol{\delta}, \Delta) \in \mathbb{R}^N$ ($N = 2 d K n_{\max}$).

### 3.2 Proof of Full Row Rank and Exact Matching

**Lemma 1 (Spanning Property of $\mathbf{g}$).** Let $D_1, \dots, D_K$ be finite-duration pulses with real-analytic, not identically zero electric fields $\mathbf{E}_k(t)$ on $[0, T_k]$, $\mathbf{A}_k(0)=\mathbf{A}_k(T_k)=\mathbf{0}$, frequencies $\omega_k > 0$, and strictly distinct durations $T_1 > T_2 > \dots > T_K > 0$. Fix any $0 < r < 1/2$, any $W > \Delta_0 > 0$, and any $n_{\max} \ge 1$. Then
$$\operatorname{span}_{\mathbb{R}}\!\left\{\mathbf{g}(\boldsymbol{\delta}, \Delta) : \boldsymbol{\delta} \in B_r(\mathbf{0}),\; \Delta \in [\Delta_0/2, W/2]\right\} = \mathbb{R}^N.$$

*Proof.* Suppose $\mathbf{c} \in \mathbb{R}^N$ satisfies $\mathbf{c}\cdot\mathbf{g}(\boldsymbol{\delta}, \Delta) = 0$ for all $\boldsymbol{\delta} \in B_r(\mathbf{0})$ and $\Delta \in [\Delta_0/2, W/2]$. Writing $\mathbf{c}_{k,n} \in \mathbb{C}^d$ for the components paired with $\mathbf{J}_n(D_k)$, setting $\mathbf{c}_{k,-n} := \mathbf{c}_{k,n}^*$, and defining the real-valued trigonometric polynomial $\mathbf{p}_k(t) := T_k^{-1}\sum_{0<|n|\le n_{\max}} \mathbf{c}_{k,-n} e^{in\omega_k t}$, we have $\mathbf{c}\cdot\mathbf{g} = \frac{1}{2}\sum_k \int_0^{T_k} \mathbf{p}_k(t)\cdot \mathbf{g}_k(t)\,dt$. Multiplying by $\Delta$, changing variables to $\tau = t - s \in [0, t]$, and applying Fubini's theorem gives
$$F(\boldsymbol{\delta}, \Delta) := \int_0^{T_1} \left[h(\boldsymbol{\delta}, \tau) e^{-2i\Delta\tau} + h^*(\boldsymbol{\delta}, \tau) e^{2i\Delta\tau}\right] d\tau = 0 \qquad \forall \Delta \in [\Delta_0/2, W/2],$$
where
$$h(\boldsymbol{\delta}, \tau) := \sum_{k:\,T_k \ge \tau} \int_\tau^{T_k} (\boldsymbol{\delta}\cdot\mathbf{p}_k(t))(\boldsymbol{\delta}\cdot\mathbf{E}_k(t-\tau))\, e^{-i\boldsymbol{\delta}\cdot(\mathbf{A}_k(t)-\mathbf{A}_k(t-\tau))}\, dt.$$
For fixed $\boldsymbol{\delta}$, $F(\boldsymbol{\delta}, \Delta)$ is an entire function of $\Delta \in \mathbb{C}$ (compact integration domain), so by the identity theorem $F(\boldsymbol{\delta}, \Delta) = 0$ for all $\Delta \in \mathbb{R}$. Extending $h$ to $(-T_1, T_1)$ by $h(\boldsymbol{\delta}, -\tau) = h^*(\boldsymbol{\delta}, \tau)$ and $0$ outside, injectivity of the $L^1$ Fourier transform and continuity in $\tau$ force $h(\boldsymbol{\delta}, \tau) \equiv 0$ for all $\tau \in [0, T_1]$ and all $\boldsymbol{\delta} \in B_r(\mathbf{0})$.

For $\tau \in (T_2, T_1)$, only $k=1$ remains. Setting $\boldsymbol{\delta} = \lambda\boldsymbol{\delta}_0$ ($\boldsymbol{\delta}_0 \in \mathbb{R}^d$), dividing by $\lambda^2$, and letting $\lambda \to 0$ eliminates the exponential factor and gives
$$\int_\tau^{T_1} (\boldsymbol{\delta}_0\cdot\mathbf{p}_1(t))(\boldsymbol{\delta}_0\cdot\mathbf{E}_1(t-\tau))\,dt = 0 \qquad \forall \tau \in (T_2, T_1).$$
Substituting $s = T_1 - \tau \in (0, T_1 - T_2)$ and $u = T_1 - t \in [0, s]$ yields the convolution identity $\int_0^s f(u)g(s-u)\,du = 0$, where $f(u) = \boldsymbol{\delta}_0\cdot\mathbf{p}_1(T_1-u)$ and $g(v) = \boldsymbol{\delta}_0\cdot\mathbf{E}_1(v)$ are both real-analytic. If $f \not\equiv 0$ and $g \not\equiv 0$ with leading Taylor terms $(f_\ell/\ell!)u^\ell$ and $(g_m/m!)v^m$ at $0$, the leading term of the integral is $\frac{f_\ell g_m}{(\ell+m+1)!} s^{\ell+m+1} \neq 0$, a contradiction. Choose $d$ linearly independent vectors $\boldsymbol{\delta}_0^{(1)}, \dots, \boldsymbol{\delta}_0^{(d)}$ with $\boldsymbol{\delta}_0^{(j)}\cdot\mathbf{E}_1 \not\equiv 0$ (pick $\mathbf{e}_*$ with $\mathbf{e}_*\cdot\mathbf{E}_1\not\equiv 0$ and add $\epsilon\mathbf{e}_*$ to a standard basis where needed). Then $\mathbf{p}_1(t) \equiv \mathbf{0}$, so by linear independence of $\{e^{in\omega_1 t}\}_{0<|n|\le n_{\max}}$ on $[0, T_1]$, $\mathbf{c}_{1,n} = \mathbf{0}$ for all $n$. Repeating on $(T_3, T_2), \dots, (0, T_K)$ gives $\mathbf{c} = \mathbf{0}$. $\square$

**Theorem 1.** Under the hypotheses of Lemma 1, let $H_X \in X$ and $H_Y \in Y$ be any two clean systems (same dimension $d$, embedding 1D/2D models with uncoupled flat spectator directions; for `T` vs. `TSC`, write `T` in Nambu form). Then there exist $N$ intracell heterodimers $\{(\boldsymbol{\delta}_r, \Delta_r)\}_{r=1}^N$ with $|\boldsymbol{\delta}_r| < 1/2$ and $\Delta_r \in [\Delta_0/2, W/2]$, a finite integer $M \in \mathbb{N}$, and strictly positive couplings $\lambda_{r}^{(1)}, \lambda_{r}^{(2)} > 0$ such that
$$H_1 := H_X \oplus \bigoplus_{r=1}^N H_T(\boldsymbol{\delta}_r, \Delta_r; \lambda_r^{(1)})^{\oplus M} \in X, \qquad H_2 := H_Y \oplus \bigoplus_{r=1}^N H_T(\boldsymbol{\delta}_r, \Delta_r; \lambda_r^{(2)})^{\oplus M} \in Y$$
satisfy $\mathbf{y}(H_1) = \mathbf{y}(H_2)$ **exactly** (identical intensity, phase, and polarization of every harmonic $1 \le n \le n_{\max}$ for every drive $D_1, \dots, D_K$).

*Proof.* By Lemma 1, select $N$ pairs $(\boldsymbol{\delta}_r, \Delta_r)$ such that $G := [\mathbf{g}(\boldsymbol{\delta}_1, \Delta_1), \dots, \mathbf{g}(\boldsymbol{\delta}_N, \Delta_N)] \in \mathbb{R}^{N\times N}$ is invertible. Set $\mathbf{b} := \mathbf{y}(H_X) - \mathbf{y}(H_Y)$, pick $\mathbf{c}^{(1)} \in (0, \infty)^N$ large enough that $\mathbf{c}^{(2)} := \mathbf{c}^{(1)} + G^{-1}\mathbf{b} \in (0, \infty)^N$, and let $\lambda_r^{(j)} = \sqrt{c_r^{(j)} / M}$. By additivity of currents for decoupled direct sums and the even analytic expansion above,
$$\Phi_M(\boldsymbol{\eta}) := \mathbf{y}(H_2(\mathbf{c}^{(2)} + \boldsymbol{\eta})) - \mathbf{y}(H_1(\mathbf{c}^{(1)})) = G\boldsymbol{\eta} + \frac{1}{M}\mathbf{R}_M(\boldsymbol{\eta}),$$
where $\|\mathbf{R}_M(\mathbf{0})\| \le C_0$ and $\|D\mathbf{R}_M(\boldsymbol{\eta})\| \le C_1$ uniformly on a fixed closed ball $\overline{B_\rho(\mathbf{0})}$ with $c_r^{(2)} + \eta_r > 0$. Setting $\Psi_M(\boldsymbol{\eta}) := \boldsymbol{\eta} - G^{-1}\Phi_M(\boldsymbol{\eta})$, for all sufficiently large $M$ we have $\|D\Psi_M(\boldsymbol{\eta})\| \le \frac{C_1 \|G^{-1}\|}{M} \le \frac{1}{2}$ on $\overline{B_\rho(\mathbf{0})}$ and $\|\Psi_M(\mathbf{0})\| \le \frac{C_0\|G^{-1}\|}{M} \le \frac{\rho}{2}$. By the Banach contraction mapping theorem, there is a unique $\boldsymbol{\eta}^* \in \overline{B_\rho(\mathbf{0})}$ with $\Phi_M(\boldsymbol{\eta}^*) = \mathbf{0}$. Class membership is preserved because every $H_T$ block is trivial (zero $W, C, \nu$, class-D $\mathcal{Q}=+1$) and gapped above $\Delta_0$. $\square$

*Remarks:* (i) Equal band count and filling are achieved by padding the smaller system with flat gapped trivial bands $\pm\Delta_0$ (zero velocity, zero current). (ii) Adding a tiny class-symmetry-preserving inter-block hybridization $\epsilon V$ shifts $\mathbf{y}$ smoothly by $O(\epsilon)$ and preserves the gap (and Weyl stability), so for small $\epsilon$ the same contraction argument re-solves for $\boldsymbol{\eta}^*(\epsilon)$ on irreducibly coupled Hamiltonians. For symmetry-protected Dirac or nodal-line semimetals whose nodes require a protecting point group $\mathcal{G}$, the auxiliary trivial dimers are symmetrized over their $\mathcal{G}$-orbit (giving a $\mathcal{G}$-invariant trivial block whose derivatives span the $\mathcal{G}$-invariant observable subspace shared by $H_X$ and $H_Y$, keeping exact symmetry protection under $\epsilon V$). (iii) Spinful $\mathcal{T}$-symmetry ($\mathcal{T}^2=-1$) is preserved by replacing $H_T$ with $H_T \otimes I_2$.

### 3.3 Numerical Illustration (`theorem1_exact_multidrive.py`, `theorem1_data.json`)

Using 3 distinct strong-field pulses — $D_1$ (`lin_x`, $\omega=0.40, n_c=3, A_{x0}=1.8, T_1=15\pi$), $D_2$ (`lin_y`, $\omega=0.55, n_c=3, A_{y0}=1.6, T_2=120\pi/11$), and $D_3$ (`ellip`, $\omega=0.35, n_c=3, A_{x0}=1.6, A_{y0}=1.0, \phi_y=\pi/2, T_3=120\pi/7$) — and harmonics $n=1,\dots,5$ with full complex $(J_{n,x}, J_{n,y})$ ($N = 60$ real observables):

- **Analytic formula check** ($\boldsymbol{\delta}=(0.31, -0.17), \Delta=1.2$): relative error of $\mathbf{y}(\lambda)/\lambda^2$ vs. $\mathbf{g}$ drops from `0.01387` ($\lambda=0.1$) to `0.00389` ($0.03$), `0.00304` ($0.01$), `0.00295` ($0.003$), `0.00294` ($0.001$), hitting the $O(\Delta t^2)$ trapezoidal discretization floor of the $n_t=960\text{–}1080$ grid (independent `expm` fine vs. coarse check: `4.44e-4`; analytic vs. fine `expm`: `1.32e-3`; the difference scales as $O(\Delta t^2)$: `1.21e-3 → 3.32e-4 → 1.10e-4` for `nt = 1080 → 2160 → 4320`).
- **60-dimer library** ($\Delta_r \in [1.0046, 2.4243]$, minimum gap $2.0091 > 2.0$, $|\boldsymbol{\delta}_r| \in [0.1502, 0.4877] < 0.5$): raw $60\times 60$ Jacobian $G$ has $\sigma_{\min} = 1.232\times 10^{-9}$, $\sigma_{\max} = 1.321\times 10^{-2}$ ($\kappa = 1.072\times 10^7$); column-scaled $G$ has $\sigma_{\min} = 4.809\times 10^{-6}$, $\sigma_{\max} = 5.398$ ($\kappa = 1.123\times 10^6$) — strictly full rank 60.
- **Nonlinear matching for 7 representative pairs** (10 Newton iterations, $\lambda_{\max}^2 \le 10^{-4}$):

| Pair $(X, Y)$ | $M$ | $\lambda_1$ range | $\lambda_2$ range | $\|\mathbf{b}\|_2$ | Relative residual | $\|I - G^{-1}J\|_2$ |
|---|---:|---|---|---:|---:|---:|
| `T` vs `Chern=1 (QWZ)` | `289,102,614,665` | `[1.65e-3, 1.00e-2]` | `[1.62e-3, 9.61e-3]` | `5.696e-2` | `1.199e-7` | `0.05117` |
| `T` vs `Z₂=1 (QWZ)` | `16,017,557,196` | `[1.31e-3, 7.96e-3]` | `[1.22e-3, 1.00e-2]` | `2.122e-2` | `7.399e-9` | `0.03229` |
| `T` vs `Weyl 3D (δk₀=π)` | `123,731,371,048` | `[1.65e-3, 1.00e-2]` | `[1.62e-3, 9.63e-3]` | `2.281e-2` | `1.103e-7` | `0.05117` |
| `T` vs `Kitaev 1D TSC (Q=-1, gap=4.0)` | `3,865,566,409` | `[1.65e-3, 1.00e-2]` | `[1.30e-3, 8.91e-3]` | `1.236e-1` | `6.597e-10` | `0.05694` |
| `Chern=1` vs `Weyl 3D` | `165,371,278,170` | `[1.65e-3, 1.00e-2]` | `[1.63e-3, 9.60e-3]` | `3.900e-2` | `1.002e-7` | `0.05118` |
| `Chern=1` vs `Kitaev 1D TSC` | `288,382,691,854` | `[1.65e-3, 1.00e-2]` | `[1.62e-3, 9.66e-3]` | `1.497e-1` | `3.377e-8` | `0.05117` |
| `Weyl 3D` vs `Kitaev 1D TSC` | `123,011,517,022` | `[1.65e-3, 1.00e-2]` | `[1.62e-3, 9.73e-3]` | `1.252e-1` | `2.861e-8` | `0.05097` |

Every pair satisfies $\|I - G^{-1}J\|_2 \le 0.05694$ numerically, consistent with an exact solution nearby; the exact statement rests on the proof in Section 3.2. *(The convention $v = +\partial_{\mathbf{A}} H_V$ is used across all models, including `kitaev_1d_y`, whose gap at $\mu=0, t=1, \Delta=1$ is $4.0$. With the coupling cap $\lambda_{\max}^2 \le 10^{-4}$ the multiplicities are $M \sim 10^{9}\text{–}10^{11}$, so Theorem 1 says nothing about materials with a bounded number of bands. Section 4 treats 2-band models at one fixed drive without direct sums.)*

---

## 4. Entry Point: 2-Band Trivial ($C=0$) vs. 2-Band Chern ($C=1$) (`twoband_exact_match.py`)

To address the entry point without direct sums ($d = 2$ vs. $d = 2$, same band count, no stacking), we compare the standard QWZ Chern insulator
$$H_{\mathrm{QWZ}}(\mathbf{k}) = \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + (1 - \cos k_x - \cos k_y)\,\sigma_z \qquad (C = \pm 1,\; \Delta \in [2.0, 6.0])$$
against a smooth $C^\infty$ periodic 2-band Bloch Hamiltonian $H_{\mathrm{triv}}(\mathbf{k}) = \mathbf{d}(\mathbf{k})\cdot\boldsymbol{\sigma}$ parameterized by
$$R(\mathbf{k}) = 1 + \rho(\mathbf{k})^2 \ge 1, \qquad \hat{\mathbf{d}}(\mathbf{k}) = (\sin u \cos v, \sin u \sin v, \cos u),$$
where $\rho, u, v$ are finite trigonometric polynomials (`n_pairs = 8`, 51 real parameters). Because $(u, v): T^2 \to \mathbb{R}^2$ is globally single-valued and periodic, $\hat{\mathbf{d}}$ factors through the contractible plane $\mathbb{R}^2$, guaranteeing $C = 0$ identically (explicit homotopy $(s\rho, su, sv)$ as $s: 1\to 0$ keeps $\Delta = 2R(\mathbf{k}) \ge 2.0$ everywhere).

**Numerical construction, Case 2 (`ellip_n1to6`: $\omega = 0.6, n_c = 4, n_t = 320, A_{x0} = 1.2, A_{y0} = 0.6$, harmonics $n=1\dots 6$, $M=24$ real observables, $P=51$ parameters):**
- `C_qwz = +1.000000` (FHS convention; `gap ∈ [2.0, 6.0]`) vs. `C_triv = -7.51e-17` (`gap ∈ [2.000000, 3.2711]` on `96×96`).
- Levenberg–Marquardt, all at `nt = 320`: `rel_nk24 = 1.615e-15`, then polished at `nk=48` (`3.827e-14`) and at `nk=96` (`1.740e-15`), giving `rel_nk128 = 1.012e-10` and `rel_nk160 = 1.012e-10`. The Jacobian at `nk=96` has full row rank: $\sigma_{\min} = 3.321\times 10^{-3}$, $\sigma_{\max} = 0.2530$, $\kappa = 76.18$. At a different drive ($\omega=0.45$, elliptical) `rel_diff = 0.3787`, so the match is specific to the drive.
- **Time step.** The `nt = 320` grid was not refined in this script. With a converged time step the listed parameters leave a 0.6% relative residual (single components up to 8%). Separate re-solves at finer time steps, not included in this folder, restored the match to $10^{-8}$ or better with parameter changes of at most about 0.02 ($C=0$ and gap $\ge 2$ hold by construction for any parameters). The table below is for `nt = 320`.

| $n$ | $I_{\mathrm{QWZ}}$ | $I_{\mathrm{triv}}$ | $\|\mathbf{J}_n^{\mathrm{QWZ}}-\mathbf{J}_n^{\mathrm{triv}}\|_2$ | $\Delta\phi_x$ (rad) | $\Delta\phi_y$ (rad) | $\varepsilon_{\mathrm{QWZ}}$ | $\varepsilon_{\mathrm{triv}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `1.630034e-03` | `1.630034e-03` | `2.409e-17` | `-5.60e-16` | `+4.37e-16` | `-0.58914` | `-0.58914` |
| 2 | `5.109150e-07` | `5.109150e-07` | `2.325e-17` | `+1.34e-14` | `+1.00e-14` | `-0.61189` | `-0.61189` |
| 3 | `7.543973e-06` | `7.543973e-06` | `1.222e-17` | `-4.09e-15` | `-4.31e-15` | `-0.55398` | `-0.55398` |
| 4 | `9.777084e-06` | `9.777084e-06` | `2.784e-17` | `-1.06e-15` | `-3.79e-15` | `-0.63465` | `-0.63465` |
| 5 | `2.581468e-06` | `2.581468e-06` | `4.546e-17` | `-8.89e-15` | `+1.80e-14` | `-0.61186` | `-0.61186` |
| 6 | `4.599527e-07` | `4.599527e-07` | `2.979e-17` | `+1.28e-14` | `+4.40e-14` | `+0.18163` | `+0.18163` |

*(For a fixed linear $x$-drive the same fit, Case 1 `lin_x_n1to6`, did not converge: `rel_nk48 = 0.245`. For that polarization Theorem 2(b) gives a 2-band $C=0$ vs. $C=1$ pair with equal longitudinal current.)*

---

## 5. Theorem 2: Exact All-Drives Iso-HHG via $C^\infty$ Measure-Preserving Folding and SSH (`cinfty_folding_exact.py`)

### 5.1 2D $\mathbb{Z}_2$ TI ($\nu=1$) vs. Trivial ($\nu=0$): Equal Vector Current for All $x$-Polarized Drives

Fix $\epsilon = \pi/6$. Let $g: [-\pi, \pi] \to [-\pi, \pi]$ be an odd $C^\infty$ function with $g'(q) \ge 0$ supported strictly on $(-\pi+\epsilon, \pi-\epsilon)$ and normalized so $g(\pm(\pi-\epsilon)) = \pm\pi$ (so $\sin g(q) \equiv 0$, $\cos g(q) \equiv -1$ identically on $|q - \pi| \le \epsilon$). Define the 2-band $C^\infty$ periodic Hamiltonian
$$H_1(k_x, k_y) = \sin k_x\,\sigma_x + \sin g(k_y)\,\sigma_y + \big(1 - \cos k_x - \cos g(k_y)\big)\sigma_z.$$
It has Chern number $C(H_1) = 1$, minimum gap $2.0$, $C_2$ symmetry $\sigma_z H_1(k_x, k_y)\sigma_z = H_1(-k_x, -k_y)$, and $H_1^*(k_x, -k_y) = H_1(k_x, k_y)$, hence $H_1^*(-k_x, -k_y) = \sigma_z H_1(k_x, -k_y)\sigma_z$.

Now let $\phi: [-\pi, \pi] \to [-\pi, \pi]$ be the even $C^\infty$ periodic degree-0 map constructed from $\phi'(k) = 2s(k)$ on $[0, \pi]$, where $s \in C^\infty([0,\pi])$ equals $1$ on $[\epsilon/2, \pi-\epsilon/2]$ and smoothly transitions from $0$ to $1$ on $[0, \epsilon/2]$ and from $1$ to $0$ on $[\pi-\epsilon/2, \pi]$ (with $\phi(0) = -\pi+\epsilon/2$, $\phi(\pi) = \pi-\epsilon/2$, extended evenly to $[-\pi, 0]$). Note:
1. On $[\epsilon/2, \pi-\epsilon/2]$, $\phi'(k) = +2$ and $\phi$ sweeps $[-\pi+\epsilon, \pi-\epsilon]$; on $[-\pi+\epsilon/2, -\epsilon/2]$, $\phi'(k) = -2$ and $\phi$ sweeps back across $[-\pi+\epsilon, \pi-\epsilon]$; on the remaining intervals of total length $2\epsilon$, $\phi(k)$ stays strictly inside the flat region $|q-\pi|\le\epsilon$ where $H_1(k_x, q) \equiv H_\pi(k_x)$.
2. Hence $\phi$ pushes Lebesgue measure on $S^1$ forward to **exact** Lebesgue measure on the non-flat region and preserves the exact measure $2\epsilon$ of the flat region.
3. Define $H_2(k_x, k_y) := H_1(k_x, \phi(k_y))$. Since $\deg(\phi) = 0$, $C(H_2) = \deg(\phi)\cdot C(H_1) = 0$, with identical gap $2.0$ and identical bandwidth.

Now form the two 4-band spinful time-reversal-invariant ($\mathcal{T} = is_y\mathcal{K}$, $\mathcal{T}^2 = -1$) class-AII insulators:
$$H_{\mathrm{TI}}(k_x, k_y) := H_1(k_x, k_y) \oplus H_1^*(-k_x, -k_y) \quad (\nu = 1),$$
$$H_{\mathrm{T}}(k_x, k_y) := H_2(k_x, k_y) \oplus H_2^*(-k_x, -k_y) \quad (\nu = 0).$$
- **Topology:** $H_{\mathrm{TI}}$ satisfies exact $\mathcal{T}$, $C_2 = I_2\otimes\sigma_z$, and $M_y = s_x\otimes\sigma_z$; its occupied Kramers-pair $C_2$ parities at $(0,0), (\pi,0), (0,\pi), (\pi,\pi)$ are $(+1, -1, -1, -1)$, giving Fu–Kane $\nu = 1$. Meanwhile, $H_{\mathrm{T}}$ satisfies exact $\mathcal{T}$ and $M_y = I_4$, and is explicitly $\mathcal{T}$-homotopic to the atomic limit $2\sigma_z \oplus 2\sigma_z$ via $\phi_s(k) = (1-s)\phi(k) + s\pi$ ($s\in[0,1]$, minimum gap $2.0$) followed by scaling $\sin k_x$ and $\cos k_x$ to $0$ (minimum gap $2.0$), proving $\nu = 0$.
- **Exact vector current identity for ALL $x$-polarized drives $\mathbf{A}(t) = (A_x(t), 0)$:**
  - Under $(A_x(t), 0)$, $k_y$ is a conserved parameter. The spin-up longitudinal current of $H_2$ is $j_{2\uparrow,x}(t) = \int_{-\pi}^\pi \frac{dk_y}{2\pi} J_{1,x}(t; \phi(k_y)) = \int_{-\pi}^\pi \frac{dq}{2\pi} J_{1,x}(t; q) = j_{1\uparrow,x}(t)$ by measure preservation. Likewise $j_{2\downarrow,x}(t) = j_{1\downarrow,x}(t)$, so $j_{\mathrm{T},x}(t) \equiv j_{\mathrm{TI},x}(t)$.
  - For $H_2$, $v_{2,y}(k_x, k_y) = \phi'(k_y) v_{1,y}(k_x, \phi(k_y))$ vanishes in the flat region and receives opposite weights $+2/2$ and $-2/2$ on the two sweeps over $(-\pi+\epsilon, \pi-\epsilon)$, giving $j_{2\uparrow,y}(t) \equiv 0$ and $j_{2\downarrow,y}(t) \equiv 0$, so $j_{\mathrm{T},y}(t) \equiv 0$.
  - For $H_{\mathrm{TI}}$, using $H_1^*(-k_x, -k_y) = \sigma_z H_1(k_x, -k_y)\sigma_z$, we get $v_{1\downarrow,y}(k_x, k_y) = -\sigma_z v_{1\uparrow,y}(k_x, -k_y)\sigma_z$, so $j_{1\downarrow,y}(t) = -j_{1\uparrow,y}(t)$, and hence $j_{\mathrm{TI},y}(t) \equiv 0 = j_{\mathrm{T},y}(t)$.
  - **Corollary (Chern vs. trivial):** Taking only the 2-band spin-up blocks $(H_1, H_2)$ ($C=1$ vs. $C=0$), $j_{2,x}(t) \equiv j_{1,x}(t)$ identically for all $x$-polarized drives $A_x(t)$, while $j_{1,y}(t) \neq 0$ and $j_{2,y}(t) \equiv 0$.

**Numerical verification (`cinfty_folding_data.json`):**
- Topology & symmetries: `Chern(H1) = 1.00000000`, `Chern(H2) = -2.15e-17`, `gap(H1) = gap(H2) = 2.00000000`, symmetry errors `T_TI = 0.0`, `T_T = 0.0`, `C2_TI = 6.66e-16`, `My_TI = 0.0`, `My_T = 1.54e-15`, `spin_down_rel_TI = 0.0`, Fu–Kane TRIM parities `[+1, -1, -1, -1]` ($\nu=1$), homotopy min gaps `2.00000000` (leg 1) and `2.0` (leg 2).
- Spectral $N_{k_y}$ convergence on asymmetric bichromatic $x$-drive ($A_x = [1.4\sin(\omega t) + 0.5\cos(2\omega t + 0.37)]\sin^2(\omega t/8)$, $\omega=0.6, n_c=4, n_{k_x}=24, n_t=480$): `rel_diff_jx` drops from `4.103e-2` ($N_{k_y}=64$) → `7.180e-3` ($128$) → `7.734e-5` ($256$) → **`3.871e-13`** ($512$), while $|j_{y,\mathrm{TI}}| = 6.94\times 10^{-17}$, $|j_{y,\mathrm{T}}| = 1.21\times 10^{-16}$, $|j_{y,\uparrow}^{C=1}| = 0.2220$, $|j_{y,\uparrow}^{C=0}| = 1.94\times 10^{-16}$. Time-step refinement ($n_t=480 \to 960$): `dt_conv_jx = 4.40e-3`, `rel_diff_jx_Z2_hi = 3.892e-13`.
- All 5 drives:

| Drive | $N_{k_y}$ | `rel_diff_vec` | `max_harm_diff` ($n=1\dots 6$) | $\max|j_{y,\mathrm{TI}}|$ | $\max|j_{y,\mathrm{T}}|$ |
|---|---:|---:|---:|---:|---:|
| `mono_x` ($\omega=0.5$) | 512 | `4.341e-13` | `7.045e-15` | `4.16e-17` | `1.00e-16` |
| `bichrom_x` ($\omega=0.6$) | 512 | `3.871e-13` | `1.383e-14` | `6.94e-17` | `1.21e-16` |
| `chirp_x` ($\omega=0.55$) | 512 | `1.650e-10` | `1.381e-13` | `5.55e-17` | `1.02e-16` |
| `mono_y` (control) | 256 | **`2.952`** | `7.813e-2` | `0.2710` | `1.0017` |
| `circ_xy` (control) | 256 | **`4.154`** | `5.818e-2` | `0.1549` | `0.7554` |

### 5.2 1D SSH (`W=0` vs. `W=-1`): Bulk Identity for All Classical Drives

For the 1D SSH chain with fixed atomic positions $x_A = 0, x_B = 1/2$ and hoppings $(u,v) = (1.5, 0.5)$ (gap $2.0$), swapping $(u,v) \leftrightarrow (v,u)$ switches the unit-cell-gauge winding number from $W_A = 0$ (`-5.30e-17`) to $W_B = -1.0$, while in the periodic atomic-position gauge $H_B(k+A(t)) = \sigma_x H_A(k+A(t))\sigma_x$ and $v_B(k+A(t)) = \sigma_x v_A(k+A(t))\sigma_x$ with constant unitary $\sigma_x$. Hence $j_B(t) \equiv j_A(t)$ identically for **every** classical drive $A(t)$ in the bulk (numerically verified to `bulk_max_diff = 3.75e-16`, `bulk_rel_diff = 4.47e-15` under an asymmetric bichromatic drive). Under OBC, the edge-state difference per unit cell drops from `0.0265` ($L=20$) to `0.0132` ($L=40$) and `0.0102` ($L=80$). *(Physically, this reflects the obstructed atomic limit: bulk SSH winding depends on unit-cell choice relative to inversion centers, while a finite termination distinguishes the two only at $O(1/L)$.)*

---

## 6. `(T, TSC)`: 1D Lutchyn–Oreg Rashba+SC MZM vs. Trivial Andreev Bound State (`tsc_mzm_vs_abs.py`)

Baldelli et al. (`arXiv:2202.03547`, *ACS Omega* 7, 47424–47430, 2022) proposed detecting Majorana zero modes (MZMs) via: (i) sub-gap HHG emission between half-bandgap and bandgap and the contrast parameter Eq. (4) $C = \log(P_{\mathrm{half}})/\log(P_{\mathrm{gap}})$, (ii) edge-focused vs. bulk-focused spatial envelopes (Fig. 3), and (iii) stability under a local gate voltage on the outer 3 sites (Fig. 4). In their Summary & outlook, they left trivial sub-gap Andreev bound states (ABS) from failed-proximity normal-metal ends untested. Pattanayak, Pujari and Dixit (`arXiv:2101.09882`) found for the Kitaev chain that open boundaries give distinct harmonic profiles in the two phases while periodic boundaries give similar ones. What follows is numerical and for one parameter set.

We implement the 1D Lutchyn–Oreg lattice BdG Hamiltonian in the compressed Nambu basis $\Psi = (c_\uparrow, c_\downarrow, c_\downarrow^\dagger, -c_\uparrow^\dagger)^T$ with **exact** particle-hole conjugation in the hole block ($H_h = -\sigma_y H_{\mathrm{el}}^T \sigma_y$, fixing the sign/conjugation omission in Eq. (1) of `2202.03547`):
- Hermiticity error: `0.00e+00`; exact PHS error $\|\mathcal{P} H_{\mathrm{BdG}}^*(t)\mathcal{P}^\dagger + H_{\mathrm{BdG}}(t)\|_\infty$: `0.00e+00` (with $\mathcal{P} = \tau_y s_y$).
- Exact band-bottom parameters: $t = 1.0, \mu = -2.0, \alpha = 0.75, \Delta_{\mathrm{bulk}} = 0.75$. Critical field is $B_c = 2\sqrt{\Delta^2 + (2t - |\mu|)^2} = 1.50$.
- **TSC + MZM:** $B = 2.4$ (bulk gap `0.9000`, class-D Pfaffian invariant $\mathcal{Q} = -1$, MZM energy $E_0 = 1.31\times 10^{-6}$ at $N=40$, $2.64\times 10^{-9}$ at $N=60$).
- **Trivial SC (clean):** $B = 0.6$ (bulk gap `0.9000`, $\mathcal{Q} = +1$, $E_0 = 0.461$ at $N=40$, $0.455$ at $N=60$).
- **Trivial SC + failed-proximity ABS:** Same trivial bulk ($B = 0.6$, bulk gap `0.9000`, $\mathcal{Q} = +1$), with $\Delta(j) = 0$ on the outer $L_N = 6$ sites at each end and local potential $V_N = -0.379859$ tuned so a trivial ABS sits at $E_{\mathrm{ABS}} = 1.35\times 10^{-6}$ ($N=40$) and $3.02\times 10^{-14}$ ($N=60$).
- Drive: Baldelli Eq. (2), $A(t) = A_0 \sin(\omega t)\sin^2(\frac{\omega t}{2n_c}) - \varepsilon_c t$ with $A_0 = 1.2, n_c = 5, \varepsilon_c = 10^{-5}$. The primary dataset uses $N=40, \omega=0.02$ ($\Delta_{\mathrm{gap}}/\omega = 45$), Crank–Nicolson propagation of all $2N$ occupied BdG modes (norm drift $\le 1.8\times 10^{-12}$), and Hann-windowed normalized spectrum $P(\omega) = |\mathrm{FT}(j)|^2 / \max|\mathrm{FT}(E_{\mathrm{drive}})|^2$.

Note on Baldelli Eq. (4): for normalized spectra $P \ll 1$, both $\log P_{\mathrm{half}}$ and $\log P_{\mathrm{gap}}$ are negative, so raw $C_{\mathrm{raw}} = \log P_{\mathrm{half}}/\log P_{\mathrm{gap}}$ sits near $1$ when $P_{\mathrm{half}} \approx P_{\mathrm{gap}}$ and drops *below* $1$ when $P_{\mathrm{half}} > P_{\mathrm{gap}}$; we therefore report **both** $C_{\mathrm{eq4,band}} = \log(P_{\mathrm{sub}})/\log(P_{\mathrm{above}})$ (with $P_{\mathrm{sub}}$ averaged over $[0.50, 0.90]\Delta_{\mathrm{gap}}$ and $P_{\mathrm{above}}$ over $[1.05, 2.50]\Delta_{\mathrm{gap}}$) **and** the unambiguous log ratio $\log_{10}(P_{\mathrm{sub}}/P_{\mathrm{above}})$.

**Primary results (`N=40, omega=0.02, bulk gap=0.9000`, `tsc_converged_N40.json`):**

| Configuration | `dt` | $E_0$ | $E_1$ | $P_{\mathrm{sub}}$ | $P_{\mathrm{above}}$ | $\log_{10}(P_{\mathrm{sub}}/P_{\mathrm{above}})$ | $C_{\mathrm{eq4,band}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `TSC_MZM_unif` | 0.25 / 0.125 | `1.31e-6` | `0.465` | `5.81e-4` / `7.71e-4` | `1.67e-4` / `2.04e-4` | `+0.54` / **`+0.58`** | `0.857` / `0.844` |
| `Triv_ABS_unif` | 0.25 / 0.125 | `1.35e-6` | `3.15e-5` | `1.87e-3` / `2.08e-3` | `3.70e-4` / `4.34e-4` | `+0.70` / **`+0.68`** | `0.795` / `0.797` |
| `Triv_clean_unif` | 0.25 / 0.125 | `0.461` | `0.491` | `1.03e-3` / `8.88e-4` | `2.85e-4` / `2.83e-4` | `+0.56` / **`+0.50`** | `0.843` / `0.860` |
| `TSC_MZM_edge` (Fig. 3) | 0.25 / 0.125 | `1.31e-6` | `0.465` | `3.33e-3` / `3.38e-3` | `1.67e-4` / `1.43e-4` | `+1.30` / **`+1.38`** | `0.656` / `0.642` |
| `TSC_MZM_bulk` (Fig. 3) | 0.25 | `1.31e-6` | `0.465` | `1.85e-3` | `7.13e-5` | **`+1.41`** | `0.659` |
| `Triv_ABS_edge` (Fig. 3) | 0.25 / 0.125 | `1.35e-6` | `3.15e-5` | `1.24e-3` / `1.18e-3` | `2.12e-5` / `2.06e-5` | `+1.77` / **`+1.76`** | `0.622` / `0.625` |
| `Triv_clean_edge` (Fig. 3) | 0.25 / 0.125 | `0.461` | `0.491` | `2.30e-3` / `2.37e-3` | `3.65e-4` / `3.81e-4` | `+0.80` / **`+0.79`** | `0.768` / `0.768` |
| `Triv_ABS_bulk` (Fig. 3) | 0.25 | `1.35e-6` | `3.15e-5` | `1.04e-3` | `2.55e-4` | **`+0.61`** | `0.830` |
| `Triv_clean_bulk` (Fig. 3) | 0.25 | `0.461` | `0.491` | `1.18e-3` | `3.71e-4` | **`+0.50`** | `0.854` |
| `TSC_MZM_Vedge0.5_edge` (Fig. 4) | 0.25 | `4.22e-6` | `0.465` | `2.32e-3` | `8.88e-5` | **`+1.42`** | `0.650` |
| `Triv_ABS_Vedge0.5_edge` (Fig. 4) | 0.25 | `9.23e-2` | `9.23e-2` | `7.22e-4` | `3.34e-6` | **`+2.33`** | `0.574` |

**Findings.** Halving `dt` from 0.25 to 0.125 changes $\log_{10}(P_{\mathrm{sub}}/P_{\mathrm{above}})$ by `0.01–0.08`; the values themselves are reproducible only to about 0.1 decade between implementations. Under uniform drive the clean trivial wire (`+0.50` to `+0.56`) scores as high as the MZM wire (`+0.54` to `+0.58`) within this accuracy, so the metric has little discriminating power here.
1. **Eq. (4) does not distinguish MZM from trivial ABS here:** Under uniform drive, `Triv_ABS` (`+0.68`, $C_{\mathrm{eq4,band}}=0.797$) is as large as `TSC_MZM` (`+0.58`, $0.844$).
2. **Edge-focused vs. bulk-focused contrast (Fig. 3) does not distinguish them here:** `Triv_ABS_edge` produces `+1.76` ($C_{\mathrm{eq4,band}}=0.625$) vs. `Triv_ABS_bulk` `+0.61` (a `+1.15`-decade edge enhancement), larger than `TSC_MZM_edge` (`+1.38`, $0.642$). For `TSC_MZM` at `N=40, ω=0.02, dt=0.25`, `TSC_MZM_bulk` has a slightly higher ratio (`+1.41`) than `TSC_MZM_edge` (`+1.30`), although the absolute sub-gap power is `1.80×` larger at the edge. An auxiliary `N=60, omega=0.01` data set at `dt=1.0` (`tsc_mzm_vs_abs_data.json`) is under-resolved in time (`dt=0.5` shifts `TSC_MZM_unif` from `+0.40` to `+0.62`) and is not used for conclusions.
3. **Edge-gate perturbation (Fig. 4) splits $E_{\mathrm{ABS}}$ but does not remove sub-gap HHG here:** Applying $V_{\mathrm{edge}} = 0.5$ on the outer 3 sites keeps the MZM pinned ($E_0 = 4.22\times 10^{-6}$) and splits the trivial ABS to $E_{\mathrm{ABS}} = 0.0923$ (still inside the $0.45$ half-gap), leaving edge-focused sub-gap contrast enhanced (`+2.33`, `C=0.574`) rather than suppressed.
4. **Even clean trivial SC shows boundary enhancement at `gap/omega=45`:** `Triv_clean_edge` reaches `+0.79` vs. `+0.50` in bulk, so finite-pulse sub-gap contrast alone is sensitive to boundary-induced low-energy emission as well as sub-gap states.

---

## 7. Separation Under Explicit Restrictions, and Counterexamples Without Them (`positive_theorems_check.py`)

### 7.1 Theorem 3 (`T` vs. `2D Chern TI` via Weak-Field $n=1$ $\operatorname{Re}\sigma_{xy}(\omega_1)$)

Assume: (i) clean 2D bulk (PBC, no edge states), $T = 0$, zero broadening $\eta = 0^+$; (ii) uniform gap bounds $\Delta_0 \le \Delta_{cv}(\mathbf{k}) \le W$, fixed band-count upper bounds $d_v, d_c$, and velocity bound $\|v_j(\mathbf{k})\| \le V$; (iii) access to the weak-field linear limit ($E_0 \to 0$) fundamental ($n=1$) in-phase transverse conductivity $\operatorname{Re}\sigma_{xy}(\omega_1)$ at a single frequency $0 < \omega_1 < \Delta_0/\sqrt{2}$ satisfying
$$\frac{4\pi\, d_v d_c (\hbar V / \Delta_0)^2}{A_{\mathrm{cell}}} \frac{(\hbar\omega_1)^2}{\Delta_0^2 - (\hbar\omega_1)^2} < \frac{1}{2}.$$
*(Proof: for 2-band systems, $\operatorname{Re}\sigma_{xy}(\omega) = \frac{e^2}{h} C + \frac{e^2}{\hbar}\int_{\mathrm{BZ}} \frac{d^2 k}{(2\pi)^2} \Omega_v(\mathbf{k})\frac{(\hbar\omega)^2}{\Delta(\mathbf{k})^2 - (\hbar\omega)^2}$; generalizing to $d_v$ occupied and $d_c$ unoccupied bands via $r_{vc}^j = i\hbar v_{vc}^j/\Delta_{cv}$ gives $|\Omega_{vc}| = 2|\operatorname{Im}(r_{vc}^x r_{cv}^y)| \le 2(\hbar V/\Delta_0)^2$, and using $e^2/\hbar = 2\pi e^2/h$ and $A_{\mathrm{BZ}}/(2\pi)^2 = 1/A_{\mathrm{cell}}$ yields the factor $2\pi \times 2 = 4\pi$ and the stated error bound $< \frac{1}{2}\frac{e^2}{h}$. Rounding $\frac{h}{e^2}\operatorname{Re}\sigma_{xy}(\omega_1)$ recovers $C$ identically.)*

*(Note: In the units $e=\hbar=A_{\mathrm{cell}}=1$, $d_v=d_c=1$, the explicit bound simplifies to $4\pi (V/\Delta_0)^2 \omega_1^2/(\Delta_0^2 - \omega_1^2)$. Note the opposite Chern sign convention between FHS plaquettes in Secs. 4–5 and Kubo $\Omega_v = +\frac{1}{2}\hat{\mathbf{d}}\cdot(\partial_x\hat{\mathbf{d}}\times\partial_y\hat{\mathbf{d}})$ here — QWZ at $m=1$ has $|C|=1$, reported as $+1$ in FHS and $-1$ in Kubo; Theorem 3 is sign-invariant and recovers the exact integer $C$ in either convention.)*

**Numerical verification (`omega_1 = 0.02`, `nk = 96`):**
- `QWZ (m=3, C=0)`: `Re sigma_xy = +0.000004`, err `3.86e-6 <= bound 3.14e-4` (True).
- `QWZ (m=1, C=-1)`: `Re sigma_xy = -1.000094`, err `9.38e-5 <= bound 3.14e-4` (True).
- `ExtendedHaldane (C=-2)`: `Re sigma_xy = -2.000188`, err `1.88e-4 <= bound 1.26e-3` (True).
- `MultiWeyl H_2 slice (m=1, C=+2, from arXiv:2612.36038)`: `Re sigma_xy = +2.000256`, err `2.56e-4 <= bound 3.58e-3` (True).

**Counterexamples when $V$ is unbounded (gap fixed in $[\Delta_0, 2\Delta_0]$):**
1. **Smooth 2-band $C=0$ skyrmion–antiskyrmion Berry dipole:** Put winding $+M$ ($M=32$) in a disk of gap $\Delta_a = 1.0$ and $-M$ in a disjoint disk of gap $\Delta_b = 1.96977156 \in (1, 2]$, with $\hat{\mathbf{d}}=(0,0,1)$ outside and smooth gap interpolation in $[1, 2]$. Total Chern number is $C = 32 - 32 = 0$, yet $\operatorname{Re}\sigma_{xy}(\omega_1=0.2) = M\big[\frac{\Delta_a^2}{\Delta_a^2-\omega_1^2} - \frac{\Delta_b^2}{\Delta_b^2-\omega_1^2}\big] = 0.99999999976\,e^2/h$ (at $V_{\max} \ge 74.07$).
2. **Isolated TR-broken 3-site flux-threaded molecules (Cauchy matrix):** Zero inter-cell hopping ($C=0$ strictly), gaps $\ge 2.52 > 2.0$. Because $\sum_m \Omega_{0m} = 0$, $\operatorname{Re}\sigma_{xy}(\omega) = 2\pi\sum_m \Omega_{0m}\frac{\omega^2}{\Delta_m^2-\omega^2}$ is a Cauchy kernel in $(\omega_j^2, \Delta_m^2)$ — invertible for any finite set of distinct positive frequencies $\omega_1,\dots,\omega_K > 0$. For $(\omega_1, \omega_2) = (0.15, 0.35)$ and $(t_1, t_2) = (1, 2)$ ($\Phi = 0.7$), $\det S = -5.88\times 10^{-7} \neq 0$, matching $(1.0, 1.0)$ to residual `2.18e-14` (and continuously tuning flux $\Phi$ adjusts the coefficients to exact integer multiplicities).

### 7.2 Theorem 4 (`SM` vs. Gapped `{T, TI, TSC}` via Weak-Field $n=1$ $\operatorname{Re}\sigma_{ii}(\omega_1)$)

Assume: (i) clean bulk (PBC, no gapless surfaces), $T=0$, $\eta=0^+$; (ii) undoped SM ($E_F = E_{\mathrm{node}}$) with a uniform lower bound on node energy span $W_{\mathrm{SM}} \ge W_0 > 0$; (iii) weak-field CW limit ($E_0\to 0$, $T\to\infty$) at a single fixed frequency $0 < \omega_1 < \min(\Delta_0, W_0)$. Then $\operatorname{Re}\sigma_{ii}(\omega_1) = 0$ identically for all gapped bulk classes (`T, TI, TSC`), and $\operatorname{Re}\sigma_{ii}(\omega_1) > 0$ for at least one axis $i$ for every undoped SM. The theorem gives no lower bound on the absorption, so it is a statement about ideal measurements and not a noise-tolerant test.

**Numerical verification (`omega_1 = 0.25`, Gaussian broadening $\eta = 0.05, 0.03, 0.02$):**
- `Weyl_SM (m0=2, scale=1, δk0=π, nk=128)`: `0.00700 -> 0.00695 -> 0.00685`, converging to the analytic 2-node continuum value $\omega_1/(12\pi) = 0.00663$.
- `Trivial (m0=4, scale=1, gap=2.01, nk=64)`: `6.45e-273 -> 0.0 -> 0.0`.
- **Counterexample without $W_0$ (`Narrow_Weyl_SM`, $H_W^{\mathrm{narrow}} = 0.02 H_W$):** Keeps exact node separation $\delta k_0 = \pi$ while shrinking total bandwidth to $0.20 < \omega_1 = 0.25$; absorption decreases with $\eta$: `1.20e-3 -> 2.42e-4 -> 2.35e-5 -> 0`.

---

## 8. Related Work

- Riaz, Deng, Xiang, Zu (2026), *J. Phys.: Condens. Matter*, `https://iopscience.iop.org/article/10.1088/1361-648X/aea1b4`: review; Sec. 5 states *"Whether HHG can uniquely identify all known topological classes remains an open question."*
- Neufeld et al., *Are there universal signatures of topological phases in high harmonic generation? Probably not*, Phys. Rev. X 13, 031011 (2023), `https://arxiv.org/abs/2303.17300`: counterexamples to proposed signatures in BiH and Na$_3$Bi, without a general exclusion.
- Pattanayak, Pujari, Dixit, *Role of Majorana Fermions in high-harmonic generation from Kitaev chain*, Sci. Rep. (2022), `https://arxiv.org/abs/2101.09882`: similar harmonic profiles in both phases with periodic boundaries, distinct ones with open boundaries.
- Baldelli, Bhattacharya, González-Cuadra, Lewenstein, Graß, *Detecting Majorana Zero Modes via Strong Field Dynamics*, ACS Omega 7, 47424 (2022), `https://arxiv.org/abs/2202.03547`: leaves trivial sub-gap ABS untested.
- Lorenzo et al., *High Harmonic Spectroscopy from Lower-Order to Higher-Order Topological Insulators*, `https://arxiv.org/abs/2508.15631`: notes regimes where HHG observables cannot be directly linked to topology.
- Sufyan, Neufeld, *Double circular dichroism high harmonic spectroscopy: An ultrafast probe for topological photocurrents*, `https://arxiv.org/abs/2604.21121`: Haldane nanoflakes, sign of the Chern number.
- González et al. (2026), `https://arxiv.org/abs/2612.36038`: multi-Weyl model whose $|C|=2$ slice is reused in Section 7.1.

What is added here: a proof for every pair of classes with distinct-duration pulses and unbounded band count, equal vector currents of a $\mathbb{Z}_2$ and a trivial insulator for all $x$-polarized waveforms, and a numerical two-band trivial/Chern match at one drive.

---

## 9. Reproduction Commands

Run from this folder (single-threaded):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 theorem1_exact_multidrive.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 twoband_exact_match.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 cinfty_folding_exact.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 tsc_mzm_vs_abs.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_tsc_converged_N40.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 positive_theorems_check.py
```

Outputs: `theorem1_data.json`, `twoband_exact_match_data.json`, `cinfty_folding_data.json`, `tsc_mzm_vs_abs_data.json`, `tsc_converged_N40.json`, and `positive_theorems_data.json`.

---

## 10. Limitations and Open Questions

- **Band count.** Theorem 1 needs an unbounded number of added trivial bands ($10^9$ to $10^{11}$ copies in the examples). Nothing is shown for materials with a bounded number of bands beyond the single-drive two-band example.
- **Pulse durations.** The proof requires pairwise distinct durations; pulses of equal duration with different amplitude or polarization are not covered.
- **Numerics.** The two-band match is on a 320-step time grid (Section 4). The Majorana comparison is one parameter set and accurate to about 0.1 decade.
- **Theorems 3 and 4** need ideal conditions ($T=0$, $\eta=0^+$, clean bulk, weak field), and Theorem 4 gives no lower bound on the signal. Counterexample 2 in Section 7.1 uses flux tuning to reach integer molecule counts.
- **Still open:** Whether a fixed finite set of **purely strong-field $n \ge 2$** harmonics separates any class pair when **band count $d$, hopping range, and velocity $\|v_j\| \le V$ are all simultaneously uniformly bounded**; the equal-duration case of Theorem 1; and whether exact all-drives vector-current iso-HHG pairs exist beyond linear polarization, e.g., for all elliptical/circular drives simultaneously in 2D $\mathbb{Z}_2$ vs. trivial or bulk TSC vs. trivial.
