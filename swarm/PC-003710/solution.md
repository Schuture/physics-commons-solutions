# PC-003710: Gauge-Covariant Complex Langevin Kernels for Cold Finite-Density Lattice QCD

**Verdict:** `partial` (explicit construction, exact $\mathrm{SL}(3,\mathbb{C})$ gauge-covariance proofs, exact symbolic and numerical verification, and controlled 4D $N_f=4$ staggered QCD benchmarks below the thermal crossover are completed; continuum/thermodynamic-limit extrapolation, elimination of intermittent $\det M \approx 0$ singular-drift pole hits, tight error bars on slow collective plaquette modes, and a practical sufficiency test excluding unwanted integration cycles in 4D gauge theory remain open).

---

## Executive Summary

We construct two explicit families of **nonconstant, entire-holomorphic, gauge-covariant** complex Langevin (CL) kernels on $\mathrm{SL}(3,\mathbb{C})^{4V}$ for 4D $\mathrm{SU}(3)$ lattice QCD with dynamical quarks and real quark chemical potential $\mu$:

1. **Class I (scalar polynomial kernel):** $H_{x\mu}[U] = h_{x\mu}[U]\,\mathbf{1}_8$, built from local 6-staple Wilson loops $W_{x\mu}$, their inverses $\widetilde W_{x\mu}$, and (for $\mu=0$) local Polyakov loops $\mathcal P_x, \mathcal P_x^{-1}$. Unlike $\mathrm{SU}(2)$, $\mathrm{Tr}(W_{x\mu})\neq\mathrm{Tr}(\widetilde W_{x\mu})$ in $\mathrm{SU}(3)$ and $\mathrm{SL}(3,\mathbb{C})$, enabling an $\mathrm{SU}(3)$-specific charge-conjugation-odd (C-odd) holomorphic invariant $i(\delta W_{x\mu}-\delta\widetilde W_{x\mu})$ that is strictly real on $\mathrm{SU}(3)$ and zero-free for $|c_1|<1/\sqrt{3}$.
2. **Class II (non-scalar adjoint-covariant color-matrix kernel):** $H_{x\mu}^{ab}[U] = h_{x\mu}[U]\delta^{ab} + \alpha_d d^{abc} Q_{x\mu}^c + \alpha_f i f^{abc} Q_{x\mu}^c + \beta_d d^{abc} P_{x\mu}^c$, using the traceless parts of $Q_{x\mu}=\frac{1}{2i}(W_{x\mu}-\widetilde W_{x\mu})$ and $P_{x\mu}=W_{x\mu}+\widetilde W_{x\mu}$. Both the symmetric structure tensor $d^{abc}$ and the traceless part of $U+U^{-1}$ vanish identically in $\mathrm{SL}(2,\mathbb{C})$ and are nonvanishing in $\mathrm{SL}(3,\mathbb{C})$.

We give the exact holomorphic gauge transformation law $H_{x\mu}[g\cdot U] = \mathrm{Ad}(g_x) H_{x\mu}[U] \mathrm{Ad}(g_x)^T$, prove that the symmetric diffusion tensor $K = H H^T$, its Itô divergence $D_b K^{ab}$, the kernelled drift $K_{\rm eff}$, and the modified Fokker–Planck generator $\tilde L_K$ are **exact $\mathrm{SL}(3,\mathbb{C})$-covariant** using only holomorphic orthogonality $\mathrm{Ad}(g)^T \mathrm{Ad}(g)=\mathbf{1}_8$ (without $g^\dagger$), and prove exact vanishing of $d^{abc}$ and $P|_{\rm tl}$ in $\mathrm{SL}(2,\mathbb{C})$. Both constructions avoid the branch cuts of $\sqrt{\Gamma}$ by specifying $H$ directly as a holomorphic polynomial in $(U,U^{-1})$.

All algebraic identities pass **6/6 exact SymPy checks** ([verify_kernel_algebra.py](file://verify_kernel_algebra.py)) and **37/37 C++ self-tests** ([su3_kcl.cpp](file://su3_kcl.cpp), plus 1 `[INFO]` cooling line), including finite-difference verification of $K_{\rm raw}$, $\mathrm{div}\,K$, and $\tilde L_K \mathcal O$ to $4.2\times 10^{-10}\text{–}9.9\times 10^{-8}$.

We benchmark these kernels in **4D $\mathrm{SU}(3)$ lattice QCD with $N_f=4$ unimproved staggered fermions ($m_q a = 0.1$, $\beta = 4.8$)** in the confined, chirally broken regime below the thermal crossover ($4^4$: $P=0.4028\pm0.0023$, $\langle|\mathcal P|\rangle=0.0359$, $\bar\psi\psi=1.2528\pm0.0108$ at $\mu=0$; plus a colder $4^3\times 6$ exact HMC/RW reference at $\mu=0.30$ reaching $P_{\rm RW}=0.3857\pm0.0011$, $\langle|\mathcal P|\rangle=0.0231$, $\bar\psi\psi_{\rm RW}=1.3137\pm0.0111$, $\langle\cos\theta\rangle_{\rm PQ}=0.7734\pm0.0478$), using exact dense-LU phase-quenched HMC and exact phase reweighting as controlled references.

**Key empirical findings (including honest negative controls):**
- At $\mu=0.30$ ($\langle\cos\theta\rangle_{\rm PQ}=0.550\pm0.080$ binned, $0.563$ full $n=90$), two-seed pooled runs (`cool=10`, RK2, $\varepsilon=2\times10^{-3}$) show that **all four** tested evolutions (`none`, `sc_codd`, `sc_poly`, `adj`) agree with exact reweighting ($P=0.4082\pm0.0017$, $\bar\psi\psi=1.2032\pm0.0083$, $n_q=0.0092\pm0.0041$) within $\sim 0.2\text{–}1.6\sigma$ and reproduce the Silver-Blaze suppression relative to phase-quenched HMC ($n_q^{\rm PQ}=0.0270\pm0.0026$).
- **Crucial methodological finding (slow collective mode):** Single-chain blocked standard errors dramatically underestimate uncertainty on the plaquette and $\tilde L_K P$ because of a slow collective mode ($\tau_{\rm int}(P)$ up to $13.7$ measurements $=137$ steps); e.g., `sc_poly` flipped from $P=0.3877, \tilde L_K P=+0.0251$ (seed 1) to $P=0.4160, \tilde L_K P=-0.0246$ (seed 2), demonstrating why single-chain naive $z$-scores can yield spurious $4\text{–}9\sigma$ alarms.
- **Singular-drift boundary terms invisible to $\mathcal N_U$:** Without gauge cooling (`cool=0`) at $\mu=0.45$ ($\varepsilon=2\times10^{-3}$), unkernelled CL suffers rare $\det M\approx 0$ pole hits reaching $N_{\rm kern}=141.3$ (seed 1) and **$N_{\rm kern}=562.3$** (seed 2), driving the drift-cut boundary diagnostic $\mathrm{Re}\langle \tilde L_K \bar\psi\psi\rangle_{N_{\rm kern}<Y}$ from $+7.70$ to **$-19834.5$** (and $\tilde L_K n_q$ to $+11460.6$) while keeping $\mathcal N_U < 0.017$ (completely invisible to $\mathcal N_U$-based boundary cuts). Kernelled runs at $\varepsilon=2\times10^{-3}$ showed no spikes $>50$ in single/two-seed samples (`sc_poly` reduced mean $\mathcal N_U$ by $\approx 39\text{–}43\%$). **However, our matched-temporal-step control** (`none`, `cool=0`, $\varepsilon=10^{-3}$, matching `sc_poly`'s effective temporal diffusion $K_0\varepsilon\approx 0.51\times 2\times 10^{-3}$) gave $\mathcal N_U=0.00156\pm0.00033$ and 0 spikes $>50$ (max bin $35.5$). Thus, the observed $\mathcal N_U$ reduction from `sc_poly` at fixed $\varepsilon=2\times10^{-3}$ is **quantitatively consistent with temporal step-size rescaling**, not proven asymptotic tail-exponent improvement.
- At $\mu=0.60$ (`cool=10`, deep cold-dense regime with chiral restoration $\bar\psi\psi\approx 0.38\text{–}0.44$ and finite density $n_q\approx 0.74\text{–}0.78$), `none` and `sc_poly` still encounter occasional pole hits ($N_{\rm kern}=141.3$ and $70.8$), while `adj` had no hit $>50$ (max bin $44.7$) in its $n=80$ run; no exact reweighting reference is available at $\mu=0.60$.
- On $2^3\times 4$ ($\beta=4.8, m_q=0.1, \mu=0$), EM shows clear $\mathcal O(\varepsilon)$ drift bias (e.g., `adj` EM $\varepsilon=8\times10^{-3}$ gives $\tilde L_K P=+0.0919\pm0.0115$, $+8.0\sigma$) that our modified RK2 stepper sharply suppresses via exact $\mathcal O(\varepsilon^2)$ drift-bias cancellation (`adj` RK2 $\varepsilon=8\times10^{-3}$ gives $\tilde L_K P=+0.0062\pm0.0158$, $+0.39\sigma$), though as verified by independent analysis (Section 2.4) the stepper is formally weak $\mathcal O(\varepsilon^2)$ only for constant/`phase` or 1D scalar kernels and retains a formal $\mathcal O(\varepsilon)$ multi-noise remainder (small prefactor) for multi-dimensional field-dependent kernels. A real scalar kernel scan across the exact $\mathrm{SU}(3)$ zero-diffusion threshold $c=1/3$ shows bias/artificial $\tilde L_K P$ collapse at $c=0.50$ ($\bar\psi\psi=0.2673\pm0.0074$ vs HMC $0.2921\pm0.0064$, while $\tilde L_K P=-0.0008\pm0.0038$).

---

## 1. Problem Setup and Comparison to Opened Literature

We work on a 4D hypercubic lattice $\Lambda$ of volume $V = N_s^3 N_t$ with periodic spatial boundary conditions, antiperiodic temporal fermion boundary conditions, and complexified gauge links $U_{x,\mu} \in \mathrm{SL}(3,\mathbb{C})$.

### 1.1 Holomorphic Action and Observables

The holomorphic Wilson gauge action (with inverse $U^{-1}$, never $U^\dagger$) is
$$S_g[U] = -\frac{\beta}{6}\sum_{x}\sum_{\mu<\nu}\left[\mathrm{Tr}(U_{x,\mu\nu}) + \mathrm{Tr}(U_{x,\mu\nu}^{-1})\right],$$
where $U_{x,\mu\nu} = U_{x,\mu} U_{x+\hat\mu,\nu} U_{x+\hat\nu,\mu}^{-1} U_{x,\nu}^{-1}$. The unimproved staggered fermion matrix ($N_f=4$, no rooting) is
$$M_{x,y}[U] = m_q \delta_{x,y}\mathbf{1}_3 + \frac{1}{2}\sum_{\mu=0}^{3}\left[\eta_{x,\mu} e^{+\mu\delta_{\mu,0}} U_{x,\mu}\delta_{y,x+\hat\mu} - \eta_{x-\hat\mu,\mu} e^{-\mu\delta_{\mu,0}} U_{x-\hat\mu,\mu}^{-1}\delta_{y,x-\hat\mu}\right],$$
with staggered phases $\eta_{x,\mu}$ incorporating the antiperiodic boundary condition on the temporal link at $x_0 = N_t-1$. The full holomorphic effective action is $S[U] = S_g[U] - \ln\det M[U]$. Observables evaluated holomorphically are the average plaquette $P = \frac{1}{6V}\sum_{x,\mu<\nu}\frac{1}{3}\mathrm{Tr}(U_{x,\mu\nu})$, inverse plaquette $P^{-1}$, Polyakov loop $\mathcal P = \frac{1}{N_s^3}\sum_{\mathbf x}\frac{1}{3}\mathrm{Tr}\left(\prod_{t=0}^{N_t-1} U_{(\mathbf x,t),0}\right)$, chiral condensate $\bar\psi\psi = \frac{1}{V}\mathrm{Tr}(M^{-1})$, and quark number density $n_q = \frac{1}{V}\mathrm{Tr}(M^{-1}\partial_\mu M)$.

### 1.2 Relation to Prior Work (Opened Sources Only)

| Reference | System / Regime | Kernel Form | Gauge Covariance & Gap vs PC-003710 |
| :--- | :--- | :--- | :--- |
| Mandl, Seiler, & Sexty (2025), `arXiv:2512.14153v1` (LATTICE2025) | Heavy-dense QCD ($\kappa=0.12, 8^3\times 4, \beta=6.0, \mu=0.8$) and 1D $\frac{\lambda}{4}z^4$ toy model | Link-independent constant $8\times 8$ matrix $H_{Xa,Yb}=\delta_{XY}H_{ab}$ trained by ML to minimize $\mathcal N_U$ | **Explicitly breaks gauge covariance**; authors warn of conflict with gauge cooling. Heavy-dense only (no light dynamical quarks, no cold QCD). Sec. 4 Eq. (15) polynomial bound is intractable in 4D. |
| Mandl, Sexty, & Unterhuber (2026), PRD 114, L091501 (`arXiv:2604.19649v2`) | Physical-point staggered QCD, continuum-extrapolated | **No kernel** ($\mathcal N_U < 0.1$ filter) | Strictly above crossover ($T\ge 260\text{ MeV}$); explicitly notes lower $T$ hits prohibitive CG cost and drift poles. |
| Aarts & Sexty (2026), `arXiv:2604.24290v2` | Review of lattice field theories with sign problem | Reviews kernels (Sec. 5.1) and integration cycles / Salcedo–Seiler theorem (Sec. 5.2) | Confirms kernels have mostly been studied in real-time and toy models, not cold dynamical finite-density $\mathrm{SU}(3)$ QCD. |
| Boguslavski, Hotzy, & Müller (2026), `arXiv:2610.37800v1` | (3+1)D **pure $\mathrm{SU}(2)$** real-time Yang–Mills ($g=0.5$) | Local traced-plaquette scalar kernel (Eq. 46–47), generalized drift criterion (Eq. 25–26), 2nd-order stochastic RK (App. A) | No $\mathrm{SU}(3)$, no C-odd / $d^{abc}$ / Polyakov invariants, no dynamical quarks, no finite $\mu_B$, no cold confined QCD. |
| **This work** | 4D $\mathrm{SU}(3)$, $N_f=4$ staggered quarks, confined $\beta=4.8, m_q=0.1, \mu\in[0,0.60]$ ($4^4$, $4^3\times 6$ $\mu=0$, $2^3\times 4$) | **Class I** entire scalar polynomial (C-odd + Polyakov) & **Class II** non-scalar adjoint-covariant $d^{abc}/f^{abc}$ color-matrix kernel | Exact $\mathrm{SL}(3,\mathbb{C})$ covariance proved analytically, verified symbolically (6/6) and numerically (37/37); benchmarked against exact HMC/RW with $\mathcal N_U$, $N_{\rm kern}$, `BOUNDARY_DK`, and $\tilde L_K\mathcal O$. Partial (no continuum limit or cycle-sufficiency proof). |

---

## 2. Exact Analytic Construction and $\mathrm{SL}(3,\mathbb{C})$ Covariance Proof

### 2.1 Conventions and Holomorphic Adjoint Representation

Let $t^a = \lambda_a/2$ ($a=1,\dots,8$) be the Gell-Mann generators satisfying $\mathrm{Tr}(t^a t^b) = \frac{1}{2}\delta^{ab}$, $[t^a,t^b]=i f^{abc} t^c$, and $\{t^a,t^b\}=\frac{1}{3}\delta^{ab}\mathbf{1}_3 + d^{abc}t^c$. Define the holomorphic left Lie derivative at link $X=(x,\mu)$:
$$D_{Xa} f[U] \equiv \left.\frac{\partial}{\partial \alpha} f\!\left(U'\right)\right|_{\alpha=0}, \qquad U'_{X} = e^{i\alpha t^a} U_X, \quad U'_Y = U_Y \ (Y\neq X).$$
For a local complexified gauge transformation $g_x \in \mathrm{SL}(3,\mathbb{C})$, links transform as $U^g_{x,\mu} = g_x U_{x,\mu} g_{x+\hat\mu}^{-1}$. Define the holomorphic adjoint matrix
$$\mathrm{Ad}_{ab}(g) \equiv 2\,\mathrm{Tr}(t^a g t^b g^{-1}).$$
Notice that $\mathrm{Ad}$ uses $g^{-1}$, **never** $g^\dagger$. Let $R(g) \equiv \mathrm{Ad}(g)^T$, i.e., $R_{ba}(g) = \mathrm{Ad}_{ab}(g)$ (this is the convention used in `su3_kcl.cpp`, which is an anti-homomorphism $R(g_1 g_2)=R(g_2)R(g_1)$ whereas $\mathrm{Ad}(g_1 g_2)=\mathrm{Ad}(g_1)\mathrm{Ad}(g_2)$).

**Lemma 1 (Holomorphic orthogonality).** *For all $g\in\mathrm{SL}(3,\mathbb{C})$, $\mathrm{Ad}(g)^T \mathrm{Ad}(g) = \mathrm{Ad}(g)\mathrm{Ad}(g)^T = \mathbf{1}_8$, i.e., $\mathrm{Ad}(g)\in\mathrm{SO}(8,\mathbb{C})$, whereas in general $\mathrm{Ad}(g)^\dagger \mathrm{Ad}(g) \neq \mathbf{1}_8$.*

*Proof.* Since $g t^b g^{-1}$ is traceless, completeness of $\{t^a\}$ gives $g t^b g^{-1} = \sum_a \mathrm{Ad}_{ab}(g) t^a$. Taking the bilinear Killing trace $\mathrm{Tr}(\cdot\,\cdot)$ (invariant under conjugation by $g\in\mathrm{SL}(3,\mathbb{C})$):
$$\frac{1}{2}\delta^{bc} = \mathrm{Tr}(t^b t^c) = \mathrm{Tr}(g t^b g^{-1}\,g t^c g^{-1}) = \sum_{a,e} \mathrm{Ad}_{ab}(g)\mathrm{Ad}_{ec}(g)\mathrm{Tr}(t^a t^e) = \frac{1}{2}\sum_a \mathrm{Ad}_{ab}(g)\mathrm{Ad}_{ac}(g).$$
Thus $\mathrm{Ad}(g)^T \mathrm{Ad}(g) = \mathbf{1}_8$. Continuity from $g=\mathbf{1}_3$ on connected $\mathrm{SL}(3,\mathbb{C})$ gives $\det\mathrm{Ad}(g)=1$. Because $g^\dagger\neq g^{-1}$ for non-unitary $g$, $\mathrm{Ad}(g)^\dagger \mathrm{Ad}(g)\neq \mathbf{1}_8$. $\square$

**Lemma 2 (Derivative transformation law).** *For any holomorphic function $f[U]$ and $g_x\in\mathrm{SL}(3,\mathbb{C})$,*
$$D_{x\mu a}\!\left(f[U^g]\right) = \sum_c \mathrm{Ad}_{ca}(g_x)\,(D_{x\mu c} f)[U^g] = \sum_c \left(\mathrm{Ad}(g_x)^T\right)_{ac} (D_{x\mu c} f)[U^g].$$
Equivalently, setting $(D^g_{x\mu a} f)[U^g] \equiv \left.\partial_\alpha f((e^{i\alpha t^a}U_{x\mu})^g)\right|_0$ (differentiating on the left of $U^g_{x\mu}$ directly), one has
$$g_x (e^{i\alpha t^a} U_{x\mu}) g_{x+\hat\mu}^{-1} = e^{i\alpha g_x t^a g_x^{-1}} U^g_{x\mu} = e^{i\alpha \sum_c \mathrm{Ad}_{ca}(g_x) t^c} U^g_{x\mu},$$
so $D_{x\mu a}(f[U^g]) = \sum_c \mathrm{Ad}_{ca}(g_x) (D_{x\mu c} f)[U^g]$, and inverting via Lemma 1 gives
$$(D_{x\mu b} f)[U^g] = \sum_e \mathrm{Ad}_{be}(g_x)\, D_{x\mu e}(f[U^g]).$$
In particular, a gauge-invariant action $S[U^g]=S[U]$ has covariant drift $(-D_{x\mu b} S)[U^g] = \sum_e \mathrm{Ad}_{be}(g_x) (-D_{x\mu e} S)[U]$ (i.e., $K_{\rm raw}[U^g] = R^T(g_x) K_{\rm raw}[U]$ in code notation).

### 2.2 Explicit Holomorphic Kernels: Class I and Class II

For each link $(x,\mu)$, define the sum of the 6 staples $\Sigma_{x,\mu}$ and inverse staples $\widetilde\Sigma_{x,\mu} = \sum_{s=1}^6 S_{x,\mu;s}^{-1}$, so that
$$W_{x,\mu} = U_{x,\mu}\Sigma_{x,\mu}, \qquad \widetilde W_{x,\mu} = \widetilde\Sigma_{x,\mu} U_{x,\mu}^{-1}.$$
Both transform **homogeneously at site $x$** under $\mathrm{SL}(3,\mathbb{C})$:
$$W_{x,\mu}[U^g] = g_x W_{x,\mu}[U] g_x^{-1}, \qquad \widetilde W_{x,\mu}[U^g] = g_x \widetilde W_{x,\mu}[U] g_x^{-1}.$$
Likewise, for temporal links ($\mu=0$), the Polyakov loop starting at $x$ and its inverse satisfy $\mathcal P_x[U^g] = g_x \mathcal P_x[U] g_x^{-1}$ and $\mathcal P_x^{-1}[U^g] = g_x \mathcal P_x^{-1}[U] g_x^{-1}$. Note that $W_{x,\mu}$ depends linearly on $U_{x,\mu}$ and $\widetilde W_{x,\mu}$ linearly on $U_{x,\mu}^{-1}$, giving exact derivatives $D_{x\mu b} W_{x\mu} = i t^b W_{x\mu}$, $D_{x\mu b} \widetilde W_{x\mu} = -i \widetilde W_{x\mu} t^b$, $D_{x0b}\mathcal P_x = i t^b \mathcal P_x$, and $D_{x0b}\mathcal P_x^{-1} = -i \mathcal P_x^{-1} t^b$.

We parameterize the block-diagonal local kernel factor $H_{X a, Y b}[U] = \delta_{XY} H_{X}^{ab}[U]$ directly (eliminating any square-root branch cut $\sqrt{\Gamma}$) and form the **exact symmetric** diffusion tensor
$$K_{X}^{ab}[U] = \sum_{e=1}^8 H_X^{ae}[U] H_X^{be}[U] = \left(H_X H_X^T\right)^{ab}.$$
Using $\delta W = \frac{1}{18}\mathrm{Tr}(W_{x\mu})-1$, $\delta\widetilde W = \frac{1}{18}\mathrm{Tr}(\widetilde W_{x\mu})-1$, $\delta\mathcal P = \frac{1}{3}\mathrm{Tr}(\mathcal P_x)-1$, and $\delta\mathcal P^{-1} = \frac{1}{3}\mathrm{Tr}(\mathcal P_x^{-1})-1$:

- **Class I (entire holomorphic scalar polynomial):**
  $$H_{x\mu}^{ab}[U] = h_{x\mu}[U]\,\delta^{ab}, \qquad h_{x\mu}[U] = e^{i\phi_\mu} + c_1 \delta W_{x\mu} + c_2 \delta\widetilde W_{x\mu} + \delta_{\mu,0}\left(c_3 \delta\mathcal P_x + c_4 \delta\mathcal P_x^{-1}\right),$$
  with exact $K_{x\mu}^{ab} = h_{x\mu}^2 \delta^{ab}$ and exact Itô divergence $(\mathrm{div}\,K)_{x\mu}^a = 2 h_{x\mu} D_{x\mu a} h_{x\mu}$.
  - `sc_codd`: $\phi_0=\phi_s=0$, $c_1=+0.25i$, $c_2=-0.25i$, $c_3=c_4=0$.
  - `sc_poly`: $\phi_0=\phi_s=0$, $c_1=+0.20i$, $c_2=-0.20i$, $c_3=c_4=0.15$.

- **Class II (entire holomorphic non-scalar adjoint-covariant color-matrix kernel):**
  Define the adjoint components of the traceless matrices $Q_{x\mu} = \frac{1}{2i}(W_{x\mu}-\widetilde W_{x\mu})$ and $P_{x\mu} = W_{x\mu}+\widetilde W_{x\mu}$ via $Q^c = 2\mathrm{Tr}(t^c Q_{x\mu})$ and $P^c = 2\mathrm{Tr}(t^c P_{x\mu})$ (which automatically drop the trace). Then
  $$H_{x\mu}^{ab}[U] = h_{x\mu}[U]\,\delta^{ab} + \alpha_d \sum_c d^{abc} Q_{x\mu}^c + \alpha_f i \sum_c f^{abc} Q_{x\mu}^c + \beta_d \sum_c d^{abc} P_{x\mu}^c.$$
  The exact Itô divergence is computed analytically via the product rule:
  $$\sum_{b} D_{x\mu b} K_{x\mu}^{ab} = \sum_{b,e}\left[(D_{x\mu b} H_{x\mu}^{ae}) H_{x\mu}^{be} + H_{x\mu}^{ae} (D_{x\mu b} H_{x\mu}^{be})\right],$$
  using $D_b Q^c = \mathrm{Tr}(t^c(t^b W + \widetilde W t^b))$ and $D_b P^c = 2i\,\mathrm{Tr}(t^c(t^b W - \widetilde W t^b))$.
  - Production stable `adj`: $\phi_0=\phi_s=0$, $c_1=+0.15i$, $c_2=-0.15i$, $c_3=c_4=0$, $\alpha_d=-0.03$, $\alpha_f=0$, $\beta_d=+0.02$.

- **Diagnostic meromorphic kernel (`ferm_reg`, not used in main tables):** $h_{x\mu}^{\rm eff} = h_{x\mu} / (1 + c_f \frac{1}{3}\mathrm{Tr}(M^{-1}_{x,x}))$, included for screening only.

### 2.3 Exact Transformation Law, Itô Divergence, Generator Covariance, and $\mathrm{SL}(2,\mathbb{C})$ Reduction

**Theorem 1 (Exact $\mathrm{SL}(3,\mathbb{C})$ gauge covariance).** *For both Class I and Class II kernels and every $g_x\in\mathrm{SL}(3,\mathbb{C})$:*
1. $H_{x\mu}[U^g] = \mathrm{Ad}(g_x)\,H_{x\mu}[U]\,\mathrm{Ad}(g_x)^T$ (equivalently $R^T(g_x) H_{x\mu}[U] R(g_x)$),
2. $K_{x\mu}[U^g] = \mathrm{Ad}(g_x)\,K_{x\mu}[U]\,\mathrm{Ad}(g_x)^T$ and $K_{x\mu}^T = K_{x\mu}$,
3. $(\mathrm{div}\,K)_{x\mu}^a[U^g] = \sum_c \mathrm{Ad}_{ac}(g_x)\,(\mathrm{div}\,K)_{x\mu}^c[U]$,
4. $K_{\rm eff}[U^g] = \mathrm{Ad}(g_x)\,K_{\rm eff}[U]$, where $K_{{\rm eff},Xa} = -\sum_b K_X^{ab} D_{Xb} S + \sum_b D_{Xb} K_X^{ab}$,
5. The kernelled Langevin/Fokker–Planck operator
   $$\tilde L_K = \sum_{X,a,b}\left[-K_X^{ab}(D_{Xb} S) + (D_{Xb} K_X^{ab})\right] D_{Xa} + \sum_{X,a,b} K_X^{ab} D_{Xb} D_{Xa} = \sum_{X,a,b} (D_{Xb} - D_{Xb} S) K_X^{ab} D_{Xa}$$
   satisfies $(\tilde L_K \mathcal O)[U^g] = (\tilde L_K \mathcal O)[U]$ for every gauge-invariant holomorphic observable $\mathcal O$, and $\tilde L_K^T e^{-S} = 0$ formally.

*Proof sketch.* (1) The traces $\delta W, \delta\widetilde W, \delta\mathcal P, \delta\mathcal P^{-1}$ are $\mathrm{SL}(3,\mathbb{C})$-invariant, so $h_{x\mu}\mathbf{1}_8 = \mathrm{Ad}(g_x)(h_{x\mu}\mathbf{1}_8)\mathrm{Ad}(g_x)^T$ by Lemma 1. For Class II, $f^{abc}$ and $d^{abc}$ are $\mathrm{SL}(3,\mathbb{C})$-invariant tensors because they are holomorphic traces of commutators/anticommutators of $t^a$ and $\mathrm{Ad}(g)t^b = g t^b g^{-1}$ preserves matrix multiplication and traces; thus $\sum_c d^{abc} Q^c$ and $\sum_c f^{abc} Q^c$ transform as $\mathrm{Ad}(g_x)(\cdot)\mathrm{Ad}(g_x)^T$. (2) $K[U^g] = \mathrm{Ad} H \mathrm{Ad}^T \mathrm{Ad} H^T \mathrm{Ad}^T = \mathrm{Ad} H H^T \mathrm{Ad}^T$ by Lemma 1. (3) Applying Lemma 2 to (2) at fixed $g_x$ gives
$$\sum_b (D_{Xb} K_X^{ab})[U^g] = \sum_{b,e,c,d} \mathrm{Ad}_{be}(g_x)\,\mathrm{Ad}_{ac}(g_x)\,\mathrm{Ad}_{bd}(g_x)\,D_{Xe} K_X^{cd}[U] = \sum_{c,d} \mathrm{Ad}_{ac}(g_x)\,\delta_{ed}\,D_{Xe} K_X^{cd}[U] = \sum_c \mathrm{Ad}_{ac}(g_x)\,(\mathrm{div}\,K)_X^c[U],$$
using $(\mathrm{Ad}^T\mathrm{Ad})_{ed}=\delta_{ed}$ holomorphically. (4) Combines (2), (3), and Lemma 2. (5) Since $D_{Xa}$ transforms contragrediently via $\mathrm{Ad}(g_x)$ (inverse = transpose by Lemma 1), every index contraction in $\tilde L_K$ is strictly $\mathrm{SL}(3,\mathbb{C})$-invariant. By contrast, a link-independent non-scalar constant $H$ (cf. `arXiv:2512.14153`) satisfies $\mathrm{Ad}(g_x)H\mathrm{Ad}(g_x)^T \neq H$, breaking (1)–(5). $\square$

**Exact $\mathrm{SL}(2,\mathbb{C})$ reduction (genuinely $\mathrm{SU}(3)$-specific terms).** In $\mathrm{SL}(2,\mathbb{C})$, $d^{abc} \equiv 0$ identically and, by Cayley–Hamilton ($U+U^{-1}=\mathrm{Tr}(U)\mathbf{1}_2$ for all $U\in\mathrm{SL}(2,\mathbb{C})$), the traceless part of $U+U^{-1}$ vanishes identically. Both are nonzero in $\mathrm{SL}(3,\mathbb{C})$ (verified symbolically in `verify_kernel_algebra.py`). Likewise, $\mathrm{Tr}(W)-\mathrm{Tr}(\widetilde W) = 0$ identically in $\mathrm{SU}(2)$ (and for single plaquettes in $\mathrm{SL}(2,\mathbb{C})$), so the C-odd scalar invariant $i(\delta W - \delta\widetilde W)$ is also specific to $N_c \ge 3$.

**Exact zero-free ranges on $\mathrm{SU}(3)^{4V}$.** For any $U\in\mathrm{SU}(3)$, $\mathrm{Tr}(U)$ lies inside the 3-hypocycloid (deltoid) with vertices $3, 3e^{\pm 2\pi i/3}$, giving $\mathrm{Re}(\mathrm{Tr}\,U/3) \in [-1/2, 1]$ and $\mathrm{Im}(\mathrm{Tr}\,U/3) \in [-\sqrt{3}/2, +\sqrt{3}/2]$. Since $W_{x\mu}$ is a sum of 6 $\mathrm{SU}(3)$ matrices and $\widetilde W_{x\mu} = W_{x\mu}^\dagger$ on $\mathrm{SU}(3)$, we obtain exact bounds on $\mathrm{SU}(3)^{4V}$:
- `sc_codd` ($c_1=+0.25i, c_2=-0.25i$): $h_{x\mu} = 1 - 0.5\,\mathrm{Im}(\mathrm{Tr}\,W_{x\mu}/18) \in [1-\sqrt{3}/4,\,1+\sqrt{3}/4] = [0.5670,\,1.4330]$ (strictly real and zero-free).
- `sc_poly` ($c_1=+0.20i, c_2=-0.20i, c_3=c_4=0.15$): for $\mu=0$, $h_{x0} = 1 - 0.4\,\mathrm{Im}(\mathrm{Tr}\,W_{x0}/18) + 0.3(\mathrm{Re}(\mathrm{Tr}\,\mathcal P_x/3)-1) \in [0.2036,\,1.3464]$ (strictly real and zero-free; spatial links lie in $[0.6536, 1.3464]$).
- Real symmetric family ($c_1=c_2=c\in\mathbb R$, $c_3=c_4=0$): $h_{x\mu} = 1 + 2c(\mathrm{Re}(\mathrm{Tr}\,W_{x\mu}/18)-1)$, which hits $h_{x\mu}=0$ on $\mathrm{SU}(3)$ at $\mathrm{Re}(\mathrm{Tr}\,W_{x\mu}/18) = 1 - 1/(2c) \ge -1/2 \iff c \ge 1/3$ (`c=0.15`: $h_{\min}=0.55$; `c=0.25`: $0.25$; `c=0.35`: $-0.05$; `c=0.40`: $-0.20$; `c=0.50`: $-0.50$).

**Gauge-cooling compatibility caveat.** Symmetric $\mathrm{SL}(3,\mathbb{C})$ gauge cooling applies local transformations $g_x\in\mathrm{SL}(3,\mathbb{C})$ to reduce the unitarity norm $\mathcal N_U = \frac{1}{4V}\sum_{x,\mu}\|U_{x,\mu}U_{x,\mu}^\dagger - \mathbf{1}_3\|_F^2$. Because $\tilde L_K$ is strictly $\mathrm{SL}(3,\mathbb{C})$-covariant, gauge cooling commutes with the holomorphic drift and observable evaluations (verified to $\le 6.7\times 10^{-16}$). **Caveat:** because $\mathrm{Ad}(g_x)^\dagger \mathrm{Ad}(g_x) \neq \mathbf{1}_8$ for non-unitary $g_x$, gauge cooling still modifies the *real* Fokker–Planck distribution $P(U)$ on $\mathrm{SL}(3,\mathbb{C})^{4V}$ (just as in unkernelled CL), which is acceptable only when boundary terms vanish.

### 2.4 Time Integrators: EM and Modified Stochastic RK2 (Exact Weak-Order Scope)

We integrate the kernelled SDE on $\mathrm{SL}(3,\mathbb{C})$ via left matrix exponential updates $U_X(t+\varepsilon) = \exp(i t^a \alpha_{Xa}) U_X(t)$, projecting numerically only to machine precision ($\max|\det U - 1| \le 9\times 10^{-16}$). Alongside Euler–Maruyama ($\alpha = \varepsilon K_{\rm eff} + \sqrt{2\varepsilon} H\eta$, $\mathcal O(\varepsilon)$ weak error), we implement a two-stage stochastic Runge–Kutta (RK2) stepper adapted from `arXiv:2610.37800` App. A (Eq. 59–62) to matrix kernels $H[U]$:
- Trial states: $v$ via $\alpha_v = \varepsilon K_{\rm eff}[U] + \sqrt{2\varepsilon} H[U] z$ ($z\sim\mathcal N(0,1)$); $v^\pm$ via $\alpha_\pm = \varepsilon K_{\rm eff}[U] \pm \sqrt{2\varepsilon} H[U] s$ ($s_b\in\{\pm 1\}$ Rademacher for Class II `adj`; see caveat below for Class I scalar).
- Final step: $\alpha = \frac{\varepsilon}{2}(K_{\rm eff}[U] + K_{\rm eff}[v]) + \frac{\sqrt{2\varepsilon}}{4}(H[v^+]+H[v^-]+2H[U])z + \frac{\sqrt{2\varepsilon}}{4}(H[v^+]-H[v^-])\,s\odot(z^2-1)$ (where $\odot$ acts on the noise index $b$ summed against $H^{ab}$).

Because polynomial kernels (Classes I and II) do not depend on $M^{-1}$, the $v^\pm$ stages require **zero** fermion matrix inversions (`eval_kernel_all`), giving a $2\times$ speedup over naive 4-inversion RK2 with **zero approximation**.

**Exact weak-order caveats (identified by independent verification; `su3_kcl.cpp` left unmodified to preserve exact reproducibility of archived runs):**
1. **Exact weak $\mathcal O(\varepsilon^2)$ (local $\mathcal O(\varepsilon^3)$)** holds for **constant/`phase` kernels** (all `none`/`phase` runs) and **1D scalar kernels** (`arXiv:2610.37800` Eq. 59–62).
2. **Implementation bug in multi-D scalar branch (`su3_kcl.cpp:1243,1248,1252,1306–1308`):** Setting `all_scalar = (kp.type != KernelType::ADJOINT)` fixes $s_b = +1$ (instead of Rademacher $\pm 1$) for Class I scalar kernels, which leaves an $\mathcal O(\varepsilon^2)$ local error in $\mathbb E[\Delta x_0^2]$ and $\mathbb E[\Delta x_0^3]$ (local orders dropping to $\sim 2.06\text{–}2.33$, hence global weak $\mathcal O(\varepsilon)$) for multi-dimensional field-dependent scalar kernels. Fixing `rad` to Rademacher $\pm 1$ restores $\mathbb E[\Delta x_0^2]$ and $\mathbb E[\Delta x_0\Delta x_1]$ to local $\mathcal O(\varepsilon^3)$.
3. **Structural multi-noise remainder (both multi-D scalar with Rademacher $\pm 1$ and Class II `adj`):** Omitting the off-diagonal iterated Itô integrals $I_{(d,b)}$ ($d\neq b$) leaves an $\mathcal O(\varepsilon^2)$ local error in mixed third/fourth moments (e.g., $\mathbb E[\Delta x_0^2\Delta x_1]$ and $\mathbb E[\Delta x_0^2\Delta x_1^2]$, local orders $\sim 2.02\text{–}2.23$), so the stepper is formally global weak $\mathcal O(\varepsilon)$ for multi-D field-dependent $H[U]$. However, the trapezoidal drift step $\frac{\varepsilon}{2}(K_{\rm eff}[U]+K_{\rm eff}[v])$ *is* exact weak $\mathcal O(\varepsilon^2)$, which accounts for the sharp empirical suppression of EM's dominant drift bias in Section 5.2.
4. **Lie-group single-exponential curvature term:** On $\mathrm{SU}(3)$ with $t^a=\lambda_a/2$ ($C_A=3$), the single-exponential update $\exp(i t^a \alpha_a)$ introduces an exact $+(C_A/12)\varepsilon^2\Delta = +(\varepsilon^2/4)\Delta$ term, shifting the effective diffusion by $1+\varepsilon/4$ ($\approx 0.2\%$ at $\varepsilon=8\times 10^{-3}$, negligible relative to $\sim 1\%$ statistical errors on $2^3\times 4$).

---

## 3. Exact Algebraic and Code Verification

1. **Symbolic verification (`verify_kernel_algebra.py`, 6/6 PASS, exact SymPy):**
   - Complex Cartan $g(z,w)=\mathrm{diag}(e^z, e^{w-z}, e^{-w})\in\mathrm{SL}(3,\mathbb{C})$: $\mathrm{Ad}(g)^T\mathrm{Ad}(g)=\mathbf{1}_8$.
   - Complex unipotent $g_1(z,w), g_2(z,w)\in\mathrm{SL}(3,\mathbb{C})$: $\mathrm{Ad}^T\mathrm{Ad}=\mathbf{1}_8$, $\mathrm{Ad}(g_1 g_2)=\mathrm{Ad}(g_1)\mathrm{Ad}(g_2)$, and $\mathrm{Ad}^\dagger\mathrm{Ad}\neq\mathbf{1}_8$ at $z=\frac12+i, w=-\frac13+2i$.
   - Exact Class II covariance $H[gQg^{-1}]=\mathrm{Ad}(g)H[Q]\mathrm{Ad}(g)^T$, $K[gQg^{-1}]=\mathrm{Ad}(g)K[Q]\mathrm{Ad}(g)^T$, and $K=K^T$ using exact Gaussian-rational $g\in\mathrm{SL}(3,\mathbb{C})$ and generic symbolic $Q$.
   - Link-independent non-scalar $H=\mathrm{diag}(1,2,1,1,1,1,1,1)$ breaks $\mathrm{SL}(3,\mathbb{C})$ covariance.
   - Exact Itô divergence covariance identity from $(\mathrm{Ad}^T\mathrm{Ad})_{ed}=\delta_{ed}$ and 1-variable Fokker–Planck identities $\tilde L_K^T e^{-S}=0$ and $\tilde L_K\mathcal O$.
   - Exact $\mathrm{SL}(2,\mathbb{C})$ reduction: $d^{abc}=0$ and $(U+U^{-1})|_{\rm tl}=0$ identically, while both are nonzero in $\mathrm{SL}(3,\mathbb{C})$.

2. **C++ self-test suite (`su3_kcl --mode selftest`, 37/37 `[PASS]` + 1 `[INFO]`):**
   - Gell-Mann identities ($\le 2.4\times10^{-16}$), $\det(\exp X)=1$ ($2.2\times10^{-16}$), $R^TR=\mathbf{1}_8$ ($4.9\times10^{-16}$), anti-homomorphism $R(g_1g_2)=R(g_2)R(g_1)$ ($8.0\times10^{-16}$).
   - $\mu=0$ $\mathrm{SU}(3)$ reality: $\mathrm{Im}\ln\det M$ ($2.9\times10^{-15}$), $\mathrm{Im}\,\bar\psi\psi$ ($4.3\times10^{-17}$), $\mathrm{Re}\,n_q$ ($2.2\times10^{-16}$).
   - Exact $\mathrm{SL}(3,\mathbb{C})$ invariance of $S_g, \ln\det M, P, \mathcal P, \bar\psi\psi, n_q$ ($2.2\times10^{-19}$–$1.0\times10^{-14}$), covariance of $H, K, \mathrm{div}\,K, K_{\rm raw}, K_{\rm eff}$ ($1.8\times10^{-15}$–$1.8\times10^{-14}$), and invariance of $\tilde L_K\{P, P^{-1}, \mathcal P, \bar\psi\psi, n_q, P^2\}$ ($5.3\times10^{-16}$–$5.0\times10^{-14}$).
   - Central finite-difference vs analytic checks: $K_{\rm raw}$ ($9.9\times10^{-8}$), $\mathrm{div}\,K$ for adjoint kernel ($4.2\times10^{-10}$), and $\tilde L_K\{P, \mathcal P, \bar\psi\psi, n_q\}$ ($4.9\times10^{-8}$–$9.3\times10^{-8}$).
   - Symmetric gauge cooling: reduces $\mathcal N_U$ from $1.452\to 1.030$ while preserving $P, \bar\psi\psi, n_q$ ($\le 2.7\times10^{-16}$) and $\det U=1$ ($6.7\times10^{-16}$).

3. **$4^4$ $\mu=0$ CL controls (`cool=0`, RK2, $\varepsilon=2\times10^{-3}$, full $n=80$ log summaries, `w2_mu000_*.log`):**
   On $\mathrm{SU}(3)$, $\max\mathcal N_U = 0$ identically and all three evolutions agree with each other to $\le 0.003$ in $P$ (note: `analyze_runs.py:jackknife_mean_se` with default `nb=12` drops the trailing 8 rows when $n=80$, using $n=72$; we quote full-$n=80$ log summaries consistently across Sections 3.3, 4.2, and 4.4):
   - `none`: $P=0.4101\pm0.0012$, $\bar\psi\psi=1.2297\pm0.0050$, $\tilde L_K P=-0.0232\pm0.0084$.
   - `sc_poly`: $P=0.4087\pm0.0016$, $\bar\psi\psi=1.2199\pm0.0048$, $\tilde L_K P=+0.0090\pm0.0114$.
   - `adj`: $P=0.4069\pm0.0016$, $\bar\psi\psi=1.2385\pm0.0059$, $\tilde L_K P=-0.0311\pm0.0111$.
   (Mild $+0.004\text{–}0.007$ offset above HMC $P=0.4028\pm0.0023$ is consistent with the slow collective plaquette mode identified below.)

---

## 4. 4D Confined Finite-Density QCD Benchmarks ($N_f=4$ Staggered, $m_q a=0.1$)

### 4.1 Exact Phase-Quenched HMC and Exact Phase Reweighting References

All dense matrix inversions use LAPACK `zgetrf_`/`zgetri_` (exact $\det M$ and $M^{-1}$). Errors in the table below are from `analyze_runs.py` (blocked jackknife with Madras–Sokal $\tau_{\rm int}$ for PQ, and 12-block jackknife for RW); note the $n=75$ binning sensitivity at $\mu=0.45$ where the sign problem is severe.

| Lattice | $\beta$ | $\mu a$ | $n_{\rm meas}$ | Acc (traj / meas) | $\langle\cos\theta\rangle_{\rm PQ}$ | PQ $P$ | RW $P$ | PQ / RW $\bar\psi\psi$ | PQ / RW $n_q$ | $\langle|\mathcal P|\rangle$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $4^4$ | 4.8 | 0.00 | 60 | — / 0.950 | $1.000$ | $0.4028\pm0.0023$ | $0.4028\pm0.0023$ | $1.2528\pm0.0108$ | $0$ | $0.0359$ |
| $4^4$ | 5.4 (hot) | 0.00 | 60 | 0.975 / 0.933 | $1.000$ | $0.5018\pm0.0046$ | $0.5018\pm0.0046$ | $0.8810\pm0.0337$ | $0$ | $0.0371$ |
| $4^3\times 6$ | 4.8 | 0.00* | 18 | 0.982 / — | $1.000$ | $0.3470\pm0.0070$* | $0.3470\pm0.0070$* | $1.4346\pm0.0163$* | $0$ | $0.0494$ |
| $4^3\times 6$ | 4.8 | 0.30 | 23 | 0.983 / — | $0.773\pm0.048$ | $0.3858\pm0.0010$ | $0.3857\pm0.0011$ | $1.3110\pm0.0094$ / $1.3137\pm0.0111$ | $0.0017\pm0.0024$ / $-0.0104\pm0.0048$ | $0.0231$ |
| $4^4$ | 4.8 | 0.30 | 90 | — / 0.956 | $0.550\pm0.080$ | $0.4084\pm0.0014$ | $0.4082\pm0.0017$ | $1.2059\pm0.0087$ / $1.2032\pm0.0083$ | $0.0270\pm0.0026$ / $0.0092\pm0.0041$ | $0.0520$ |
| $4^4$ | 4.8 | 0.45 | 75 | — / 0.787 | $0.089\pm0.065$ | $0.3934\pm0.0015$ | $0.3972\pm0.0086$ | $0.8892\pm0.0154$ / $0.9105\pm0.1105$ | $0.2708\pm0.0073$ / $0.1235\pm0.2507$ | $0.0590$ |
| $2^3\times 4$ | 4.8 | 0.00 | 2000 | 0.976 / — | $1.000$ | $0.5077\pm0.0025$ | $0.5077\pm0.0025$ | $0.2921\pm0.0064$ | $0$ | $0.1431$ |
| $2^3\times 4$ | 4.8 | 0.35 | — | — | — | $0.5155\pm0.0035$ | $0.5157\pm0.0035$ | — | — | — |

*Notes:* (i) At $4^4, \beta=4.8$, $\langle|\mathcal P|\rangle\approx 0.036$ and $\bar\psi\psi\approx 1.25$ confirm the confined, chirally broken phase below crossover. \*On $4^3\times 6$ at $\mu=0$, `hmc_4x6_b48_mu0.csv` (`n=18`) was still thermalizing upward from hot start ($P$ drifted $0.311\to 0.369$); the subsequent `hmc_4x6_b48_mu030.csv` run (`+15` extra therm trajectories, `n=23`) plateaued flat (every 4th row: $0.385, 0.378, 0.385, 0.387, 0.387, 0.387$; last 6 rows: $0.387, 0.385, 0.385, 0.387, 0.394, 0.389$), confirming tighter confinement ($\langle|\mathcal P|\rangle=0.0231$, $\bar\psi\psi_{\rm RW}=1.3137\pm0.0111$, Silver-Blaze-suppressed $n_q$) and a milder sign problem ($\langle\cos\theta\rangle_{\rm PQ}=0.7734\pm0.0478$; C++ log summary gives $0.7758\pm0.0478$, $P_{\rm RW}=0.3854\pm0.0014$, $\bar\psi\psi_{\rm RW}=1.3324\pm0.0117$). (ii) At $4^4, \mu=0.30$, exact RW removes the artificial phase-quenched Silver-Blaze density bias ($n_q^{\rm PQ}=0.0270\to n_q^{\rm RW}=0.0092$). (iii) At $\mu=0.45$, $\langle\cos\theta\rangle_{\rm PQ}$ drops to $0.089\pm0.065$ (full $n=75$ mean $0.0997$); with 20-block jackknife (`use=60`, $\langle\cos\theta\rangle=0.1298$) RW yields $P=0.3967\pm0.0041$, $\bar\psi\psi=0.8847\pm0.0774$, $n_q=0.2028\pm0.1127$ (same large uncertainty from near-zero denominator). (iv) `data/hmc_4x4_b54_mu0.csv` is an excluded cold-start artifact (`acc=0.0`, omitted `--hot`); `hmc_4x4_b54_mu0_hot.csv` replaces it.

### 4.2 $4^4$, $\beta=4.8$, $\mu=0.30$: Two-Seed Pooled Runs and Slow-Mode Self-Correction

Parameters: RK2, $\varepsilon=2\times10^{-3}$, `cool=10`, `therm=200`, measured every 10 steps (`n=120` seed 1 [`w1_mu030_*`], `n=100` seed 2 [`w5_mu030_*_s2`]). Values below are exact unweighted two-seed means $\pm$ half-spread $\frac12|s_1-s_2|$ computed directly from the archived CSVs (`max_NU` lists both seeds).

| Kernel | $\langle\mathcal N_U\rangle$ (s1, s2 $\to$ avg) | $\max\mathcal N_U$ (s1, s2) | $P$ (s1 / s2 $\to$ avg $\pm$ half-spread) | $\bar\psi\psi$ (avg $\pm$ half-spread) | $n_q$ (avg $\pm$ half-spread) | $\mathrm{Re}\langle\tilde L_K P\rangle$ (s1 / s2 $\to$ avg) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `none` | 0.00783, 0.00503 $\to$ `0.00643±0.00140` | 0.0279, 0.0118 | 0.4020 / 0.4050 $\to$ `0.40352±0.00151` | `1.24242±0.00414` | `0.00987±0.00247` | $+0.0264$ / $-0.0133$ $\to$ `+0.00657±0.01985` |
| `sc_codd` | 0.00700, 0.00490 $\to$ `0.00595±0.00105` | 0.0212, 0.0119 | 0.3956 / 0.4111 $\to$ `0.40334±0.00771` | `1.25806±0.01919` | `0.01043±0.00330` | $+0.0116$ / $-0.0168$ $\to$ `-0.00257±0.01418` |
| `sc_poly` | 0.00426, 0.00305 $\to$ `0.00366±0.00061` | 0.0113, 0.0081 | 0.3877 / 0.4160 $\to$ `0.40183±0.01413` | `1.24171±0.03615` | `0.01606±0.00126` | $+0.0251$ / $-0.0246$ $\to$ `+0.00027±0.02486` |
| `adj` | 0.00794, 0.00373 $\to$ `0.00583±0.00211` | 0.0217, 0.0093 | 0.4044 / 0.4039 $\to$ `0.40415±0.00021` | `1.22559±0.01031` | `0.01684±0.00885` | $+0.0260$ / $-0.0097$ $\to$ `+0.00816±0.01783` |
| **Exact RW** | — | — | `0.4082±0.0017` | `1.2032±0.0083` | `0.0092±0.0041` | $0$ (exact) |
| PQ HMC | — | — | `0.4084±0.0014` | `1.2059±0.0087` | `0.0270±0.0026` | — |

**Step-size check (`w2_mu030_none_eps5e4.log`, full $n=80$):** Decreasing $\varepsilon$ by $4\times$ to $5\times10^{-4}$ (`none`, `cool=10`, $n=80$) gave $\mathcal N_U = 0.00040\pm0.00005$ (exact CSV mean $0.00039$), $P=0.4007\pm0.0014$, $\bar\psi\psi=1.2699\pm0.0073$, $n_q=0.0091\pm0.0050$, $\tilde L_K P = +0.0197\pm0.0132$, consistent with $\varepsilon=2\times10^{-3}$ within the slow-mode spread.

**Self-correction highlight:** In seed 1 alone, `sc_poly` had $P=0.3877\pm0.0018$ (`tau=13.7`), which looked like a dramatic discrepancy relative to RW ($0.4082\pm0.0017$). Adding seed 2 flipped $P$ to $0.4160\pm0.0008$ and $\mathrm{Re}\langle\tilde L_K P\rangle$ from $+0.0251$ to $-0.0246$, bringing the two-seed average to $0.4018\pm0.0141$ and $\tilde L_K P = +0.0003\pm0.0249$. The naive single-chain SE ($\sim 0.001\text{–}0.002$) underestimates the true collective-mode error by **$\sim 8\text{–}10\times$** (so `adj`'s coincidentally tiny half-spread $0.00021$ should likewise be read as $\sim 0.008\text{–}0.014$). Across all four kernels, two-seed averages reproduce $P$, $\bar\psi\psi$, and Silver-Blaze-suppressed $n_q$ cleanly; we note `sc_poly` lowered $\langle\mathcal N_U\rangle$ by $43\%$ relative to `none`, consistent with temporal step-size rescaling (Section 4.3).

### 4.3 $4^4$, $\beta=4.8$, $\mu=0.45$: Cooling, Uncooled Singular-Drift Pole Hits, and Matched-Step Control

Here the drift magnitude norm is $N_{\rm kern} = \max_{x,\mu}\sum_{a=1}^8(|\mathrm{Re}\,K_{{\rm eff},x\mu a}|+|\mathrm{Im}\,K_{{\rm eff},x\mu a}|)$ (likewise $N_{\rm raw}$ for $K_{\rm raw}$). Boundary diagnostics record the truncated average $\frac{1}{n}\sum_{t: Y_t < Y_{\rm cut}} \mathrm{Re}(\tilde L_K \mathcal O)_t$ as a function of cutoff $Y_{\rm cut}$ in either $\mathcal N_U$ (`BOUNDARY_NU`) or $N_{\rm kern}$ (`BOUNDARY_DK`).

**With cooling (`cool=10`, $\varepsilon=10^{-3}$, $n=60$, `cl_4x4_b48_mu045_*.csv`):**
- `none`: $\mathcal N_U=0.00308\pm0.00023$, $P=0.4085\pm0.0017$, $\bar\psi\psi=0.9175\pm0.0251$, $n_q=0.2236\pm0.0150$, $\tilde L_K P=-0.0325\pm0.0108$.
- `sc_codd`: $\mathcal N_U=0.00335\pm0.00025$, $P=0.3980\pm0.0018$, $\bar\psi\psi=0.8822\pm0.0318$, $n_q=0.2514\pm0.0161$, $\tilde L_K P=-0.0033\pm0.0086$.
- `sc_poly`: $\mathcal N_U=0.00227\pm0.00017$, $P=0.4041\pm0.0013$, $\bar\psi\psi=0.8659\pm0.0180$, $n_q=0.2628\pm0.0130$, $\tilde L_K P=+0.0355\pm0.0085$.

**Without cooling (`cool=0`, RK2, `steps=600`, $n=60$, `w3_mu045_*.log`):**

| Run ($\varepsilon$) | $\langle\mathcal N_U\rangle$ ($\max\mathcal N_U$) | `HIST_NKERN` spikes $>50$ (max bin) | `BOUNDARY_DK` $\mathrm{Re}\langle\tilde L_K\bar\psi\psi\rangle$ as $Y_{\rm cut}\uparrow$ | Full $\tilde L_K\bar\psi\psi$ (Re + $i$ Im) | Full $\tilde L_K n_q$ (Re) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `none` s1 ($2\times10^{-3}$) | 0.00475 (0.0127) | **3** (`70.8, 112.2, 141.3`) | $+9.83$ ($50$) $\to -36.87$ ($100$) $\to -56.62$ ($250$) | $-56.6\pm51.7 + i(-254.7\pm145.9)$ | $+35.3\pm41.3$ |
| `none` s2 ($2\times10^{-3}$) | 0.00767 (0.0166) | **2** (`70.8, 562.3`!) | $+7.70$ ($50$) $\to -0.10$ ($100,250$) $\to \mathbf{-19834.5}$ ($1000$) | $\mathbf{-19834.5\pm19834.1} + i(-7043.0\pm7008.9)$ | $\mathbf{+11460.6\pm11463.5}$ |
| `sc_codd` s1 ($2\times10^{-3}$) | 0.00530 (0.0144) | 0 (`35.5`) | $+3.89$ ($20$) $\to +2.27$ ($50$) | $+2.27\pm5.13 + i(+4.03\pm2.56)$ | $-0.91\pm2.95$ |
| `sc_poly` s1 ($2\times10^{-3}$) | 0.00301 (0.0075) | 0 (`28.2`) | $+7.48$ ($20$) $\to +11.74$ ($50$) | $+11.74\pm6.72 + i(+3.59\pm6.88)$ | $-6.00\pm3.61$ |
| `sc_poly` s2 ($2\times10^{-3}$) | 0.00279 (0.0071) | 0 (`44.7`) | $+13.26$ ($20$) $\to -14.25$ ($50$) | $-14.25\pm42.46 + i(-15.92\pm8.92)$ | $-3.69\pm15.31$ |
| `adj` s1 ($2\times10^{-3}$) | 0.00440 (0.0108) | 0 (`35.5`) | $+1.58$ ($20$) $\to +20.51$ ($50$) | $+20.51\pm8.00$ | $-9.61\pm3.91$ |
| **`none` ctrl ($1\times10^{-3}$)** | **0.00156 (0.0037)** | **0 (`35.5`)** | $+6.96$ ($20$) $\to +3.77$ ($50$) | $+3.77\pm5.30 + i(-7.72\pm6.62)$ | $-1.40\pm3.48$ |

**Two critical takeaways:**
1. **`BOUNDARY_NU` is blind to fermion-determinant poles:** In `none` s2, $\mathcal N_U$ never exceeds $0.0166$, so `BOUNDARY_NU` reads `f=1.000` already at $\mathcal N_U < 0.02$ — yet a single near-zero eigenvalue of $M$ spikes $N_{\rm kern}$ to the $562.3$ bin and blows $\tilde L_K\bar\psi\psi$ to $-19834.5$ and $\tilde L_K n_q$ to $+11460.6$! Only drift-magnitude-resolved boundary cuts (`BOUNDARY_DK`) expose the heavy-tail singular-drift hazard.
2. **Honest matched-step control:** Because `sc_poly` lowers the temporal diffusion coefficient to $K_0 = h_0^2 \approx 0.51$ near $\langle P\rangle\approx 0.40$, its effective temporal step at $\varepsilon=2\times10^{-3}$ is $K_0\varepsilon \approx 1.0\times10^{-3}$. Running unkernelled `none` at $\varepsilon=1.0\times10^{-3}$ yields $\mathcal N_U=0.00156$ (even *lower* than `sc_poly`'s $0.00290$) and 0 spikes $>50$ (`max 35.5`). Thus, the empirical suppression of $\mathcal N_U$ and rare pole hits by `sc_poly` at fixed $\varepsilon=2\times10^{-3}$ is **consistent with temporal step-size rescaling**; proving a genuine tail-exponent improvement requires far higher statistics beyond $N_{\rm kern}\sim 10^2\text{–}10^3$.

### 4.4 $4^4$, $\beta=4.8$, $\mu=0.60$: Deep Cold-Dense Regime (`cool=10`, $\varepsilon=2\times10^{-3}$, full $n=80$ log summaries)

At $\mu=0.60$ (no exact RW reference is available), all three evolutions clearly display chiral restoration ($\bar\psi\psi$ drops from $1.25$ at $\mu=0$ to $0.39\text{–}0.44$) and high quark density ($n_q\approx 0.74\text{–}0.78$). All entries below use the full $n=80$ sample from `w5_mu060_*.log` (note: `analyze_runs.py:jackknife_mean_se` with `nb=12` drops the last 8 rows, slightly shifting e.g. `none` $P=0.3907, \bar\psi\psi=0.3834, n_q=0.7803$):

| Kernel | $\langle\mathcal N_U\rangle$ ($\max$) | Spikes $>50$ (max bin) | $P$ | $\bar\psi\psi$ | $n_q$ | `BOUNDARY_DK` $\tilde L_K\bar\psi\psi$ | Full $\tilde L_K P$ / $\tilde L_K\mathcal P$ / $\tilde L_K n_q$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `none` | 0.00903 (0.0151) | **2** (`89.1, 141.3`) | `0.3895±0.0016` | `0.3917±0.0170` | `0.7770±0.0213` | $+2.00$ ($50$) $\to +3.67$ ($100$) $\to -5.90$ ($250$) | $+0.0230\pm0.0077$ / $-0.1279\pm0.0280$ ($-4.58\sigma$) / $+50.6\pm56.2$ |
| `sc_poly` | 0.00614 (0.0105) | **1** (`70.8`) | `0.3944±0.0013` | `0.4401±0.0342` | `0.7727±0.0179` | $+1.21$ ($50$) $\to -84.35$ ($100$) | $+0.0184\pm0.0071$ / $+0.0039\pm0.0192$ / $+39.3\pm40.1$ |
| `adj` | 0.00733 (0.0122) | **0** (`44.7`) | `0.3958±0.0013` | `0.4034±0.0182` | `0.7397±0.0123` | $+0.67$ ($20$) $\to +1.24$ ($50$) | $+0.0044\pm0.0098$ / $+0.0628\pm0.0301$ ($+2.09\sigma$) / $+0.015\pm1.73$ |

Even with `cool=10` and `sc_poly`, $\det M \approx 0$ poles are **not** eliminated at $\mu=0.60$ (`70.8` spike pulls `BOUNDARY_DK(pbp)` to $-84.35$). Note also the significant Polyakov-loop identity violation in `none` ($\mathrm{Re}\langle\tilde L_K\mathcal P\rangle=-0.1279\pm0.0280$, $-4.58\sigma$) and marginal excursion in `adj` ($+0.0628\pm0.0301$, $+2.09\sigma$; slow Polyakov modes should be checked with multiple seeds). In this single $n=80$ run, Class II `adj` stayed below $N_{\rm kern}=45$ with small $\tilde L_K P, \tilde L_K\bar\psi\psi, \tilde L_K n_q$, but higher-statistics multi-seed runs are required before claiming `adj` suppresses rare pole excursions asymptotically.

---

## 5. $2^3\times 4$ Kernel Screening, EM vs RK2 Order, and Zero-Diffusion Barrier

### 5.1 18-Run Stability Screening ($\beta=4.8, m_q=0.1, \mu=0.35$, RK2 $\varepsilon=10^{-3}$, `cool=10`, $n=300$, RW $P=0.5157\pm0.0035$)

Key outcomes from the screening sweep (verbatim stdout archived in `submission/PC-003710/data/screen_2x4_mu035.log`, copied from the session log `task-136.log`):
- **Unstable / destabilizing:** `adj` $\alpha_f=+0.1$ blew up early (`n=11, fail=1, max_NU=40.9`); `adj` $\alpha_d=+0.1$ (`n=292, fail=1, max_NU=37.8, P=0.457`) and `adj` $\beta_d=+0.1$ (`n=292, fail=1, max_NU=10.6, P=0.468`) destabilized; `scalar` $c_1=c_2=-0.5$ (`cool=0`) blew up (`n=170, fail=1, max_NU=47.9`).
- **Sign-dependent stability:** `adj` $\alpha_d=-0.1$ stayed stable (`fail=0, max_NU=0.105, P=0.502`), motivating our small negative $\alpha_d=-0.03$ and positive $\beta_d=+0.02$ in the $4^4$ `adj` kernel.
- **Constant phase rotation degrades $\mathcal N_U$:** `phase` $+0.10, -0.10, -0.20$ inflated $\langle\mathcal N_U\rangle$ to $0.0347, 0.0506, 0.1618$ (vs `none` $0.0049$).
- **Stable local kernels:** `scalar` $c_1=c_2=+0.3$ (`NU=0.00207, P=0.5077`), C-odd $c_1=+0.3i, c_2=-0.3i$ (`NU=0.00409, P=0.5207`), Polyakov $c_3=c_4=+0.2$ (`NU=0.00204, P=0.5193`), and `ferm_reg` $+0.2$ (`NU=0.00444, P=0.5193`). Uncooled `none` remained stable (`NU=0.472, max_NU=2.63`).

### 5.2 Weak Convergence: EM ($\mathcal O(\varepsilon)$) vs Modified RK2 ($\mu=0$, `cool=0`, $\tau_{\rm prod}=16.0$, `w4_2x4_conv_barrier.log`)

Exact $2^3\times 4$ HMC reference ($n=2000$): $P = 0.50774\pm0.00246$, $\bar\psi\psi = 0.29214\pm0.00645$.

| Kernel / Stepper | $\varepsilon=8\times10^{-3}$ ($P$ / $\tilde L_K P$) | $\varepsilon=4\times10^{-3}$ ($P$ / $\tilde L_K P$) | $\varepsilon=2\times10^{-3}$ ($P$ / $\tilde L_K P$) | $\varepsilon=1\times10^{-3}$ ($P$ / $\tilde L_K P$) |
| :--- | :---: | :---: | :---: | :---: |
| `none` EM | `0.4792±0.0047` / `+0.0925±0.0134` | `0.4909±0.0054` / `+0.0617±0.0239` | `0.4939±0.0037` / `+0.0373±0.0139` | `0.4950±0.0052` / `+0.0110±0.0122` |
| `none` RK2 | `0.4910±0.0055` / `+0.0330±0.0164` | `0.4990±0.0059` / `+0.0247±0.0245` | `0.4946±0.0039` / `+0.0326±0.0151` | `0.4999±0.0054` / `+0.0101±0.0153` |
| `sc_poly` EM | `0.4897±0.0049` / `+0.0801±0.0151` | `0.4959±0.0078` / `+0.0376±0.0171` | `0.5103±0.0048` / `+0.0111±0.0142` | `0.5132±0.0043` / `+0.0113±0.0151` |
| `sc_poly` RK2 | `0.4962±0.0049` / `+0.0368±0.0144` | `0.4910±0.0068` / `+0.0156±0.0171` | `0.5147±0.0050` / `-0.0033±0.0158` | `0.5138±0.0043` / `+0.0160±0.0119` |
| `adj` EM | `0.4574±0.0060` / `+0.0919±0.0115` | `0.5019±0.0053` / `+0.0461±0.0174` | `0.5063±0.0047` / `+0.0364±0.0123` | `0.5069±0.0044` / `+0.0221±0.0152` |
| `adj` RK2 | `0.5056±0.0039` / `+0.0062±0.0158` | `0.5051±0.0043` / `-0.0145±0.0165` | `0.5257±0.0028` / `-0.0217±0.0154`* | `0.5088±0.0044` / `-0.0186±0.0125` |

All three kernels show clear $\mathcal O(\varepsilon)$ weak discretization bias in EM (reaching $+8.0\sigma$ in `adj` EM at $\varepsilon=8\times10^{-3}$, where $\bar\psi\psi=0.4558\pm0.0305$), sharply suppressed by RK2 (`adj` RK2 at $\varepsilon=8\times10^{-3}$: $P=0.5056\pm0.0039, \bar\psi\psi=0.2960\pm0.0064$). As detailed in Section 2.4, exact global weak $\mathcal O(\varepsilon^2)$ holds for constant/`phase` and 1D scalar kernels; for multi-D field-dependent kernels (`sc_poly`, `adj`), the trapezoidal drift step cancels the dominant $\mathcal O(\varepsilon)$ drift bias while a smaller multi-noise $\mathcal O(\varepsilon)$ remainder persists (plus `rad=+1` in the scalar branch at `su3_kcl.cpp:1243,1248,1252,1306–1308` and a $+(C_A/12)\varepsilon^2\Delta$ single-exponential curvature term). \*Note honestly: `adj` RK2 at $\varepsilon=2\times10^{-3}$ fluctuated high to $P=0.5257\pm0.0028$ ($\bar\psi\psi=0.2596\pm0.0043$), while $\varepsilon=8,4,1\times10^{-3}$ all sit at $0.505\text{–}0.509$, consistent with the slow collective plaquette mode on a finite $\tau=16$ trajectory.

### 5.3 Real-Kernel Zero-Diffusion Barrier ($c_1=c_2=c$, $\mu=0$, RK2 $\varepsilon=2\times10^{-3}$, $\tau_{\rm prod}=16.0$)

| $c$ | Zero $h_0=0$ reachable on $\mathrm{SU}(3)$? ($h_{\min}$) | $P$ (HMC $0.5077\pm0.0025$) | $\bar\psi\psi$ (HMC $0.2921\pm0.0064$) | $\mathrm{Re}\langle\tilde L_K P\rangle$ |
| :---: | :---: | :---: | :---: | :---: |
| `0.00` | No ($+1.00$) | `0.5042±0.0041` | `0.2899±0.0069` | `+0.0292±0.0162` |
| `0.15` | No ($+0.55$) | `0.4948±0.0044` | `0.3185±0.0087` | `+0.0246±0.0131` |
| `0.25` | No ($+0.25$) | `0.5054±0.0058` | `0.2855±0.0100` | `+0.0171±0.0108` |
| `0.35` | Yes ($-0.05$) | `0.5103±0.0033` | `0.2725±0.0045` | `+0.0049±0.0096` |
| `0.40` | Yes ($-0.20$) | `0.5117±0.0035` | `0.2842±0.0098` | `-0.0003±0.0074` |
| `0.50` | Yes ($-0.50$) | `0.5166±0.0040` | `0.2673±0.0074` | `-0.0008±0.0038` |

Above the exact $\mathrm{SU}(3)$ threshold $c = 1/3$, the hypersurface $h_{x\mu}[U]=0$ creates a vanishing-diffusion barrier ($K=h_0^2\to 0$). While $c=0.40$ remained within $\sim 0.7\text{–}0.9\sigma$ at $\tau_{\rm prod}=16$ (refining a shorter preliminary fluctuation), $c=0.50$ shows a simultaneous $+1.9\sigma$ shift in $P$ and $-2.5\sigma$ shift in $\bar\psi\psi$ **even as $\tilde L_K P$ collapses artificially to $-0.0008\pm0.0038$** because $\tilde L_K$ is weighted by $K=h_0^2$! This demonstrates why zero-free bounds on $\mathrm{SU}(3)$ (and checking the unkernelled identity $\tilde L_1\mathcal O$ alongside $\tilde L_K\mathcal O$) are essential.

---

## 6. Scope, Limitations, Weakest Step, and Reproduction

### 6.1 Explicit Scope and Why Verdict is `partial` (Not `result`)

- **What IS settled here:** Explicit, entire-holomorphic, nonconstant, $\mathrm{SU}(3)$-specific Class I (scalar C-odd + Polyakov) and Class II (non-scalar adjoint $d^{abc}/f^{abc}$) kernels on $\mathrm{SL}(3,\mathbb{C})^{4V}$; exact transformation law, Itô divergence covariance, and $\tilde L_K$ gauge-invariance proofs (verified 6/6 symbolically and 37/37 in C++); zero-free $\mathrm{SU}(3)$ parameter bounds; a modified matrix-kernel RK2 stepper with fast kernel-only $v^\pm$ stages (exact weak $\mathcal O(\varepsilon^2)$ for constant/`phase` and 1D scalar kernels; exact drift-bias cancellation with formal $\mathcal O(\varepsilon)$ multi-noise remainder documented in Section 2.4); and controlled $4^4$ confined $N_f=4$ staggered QCD benchmarks showing agreement with exact reweighting at $\mu=0.30$ plus quantitative diagnostics of pole hits, slow modes, matched-step rescaling, and the zero-diffusion barrier.
- **What remains open (`still_open`):**
  1. **No continuum or thermodynamic-limit extrapolation:** All finite-$\mu$ dynamical CL runs are on a single coarse lattice ($4^4$, $N_f=4$ unimproved staggered, $\beta=4.8$, $m_q a=0.1$; $4^3\times 6$ has exact HMC/RW references only, with CL not yet run on $4^3\times 6$ and `hmc_4x6_b48_mu0` still thermalizing). No rooted $N_f=2+1$ or physical-mass study was performed.
  2. **Singular-drift poles not eliminated:** Intermittent $\det M\approx 0$ pole hits persist at $\mu=0.45$ (`cool=0`) and $\mu=0.60$ (`cool=10`), and `sc_poly`'s empirical $\mathcal N_U$ reduction at $\mu=0.45$ is consistent with temporal step-size rescaling.
  3. **Slow collective mode & finite statistics:** Only 2 seeds ($n=120+100$) were accumulated per kernel at $\mu=0.30$, 1–2 seeds ($n=60$) at $\mu=0.45$, and 1 seed ($n=80$) at $\mu=0.60$; the slow plaquette autocorrelation leaves $\sim 2\text{–}4\%$ uncertainty on $P$ and $\bar\psi\psi$ across seeds.
  4. **No practical sufficiency test against unwanted integration cycles:** Checking $\langle\tilde L_K\mathcal O\rangle=0$ on finitely many observables and drift-cut boundary terms is only necessary, not sufficient, to exclude wrong convergence to unwanted Schwinger–Dyson solutions (cf. Salcedo–Seiler / `arXiv:2512.14153` Sec. 4).
  5. **Gauge cooling breaks real Fokker–Planck invariance:** $\mathrm{Ad}^\dagger\mathrm{Ad}\neq\mathbf{1}_8$ for non-unitary $g_x$, so cooling compatibility relies on vanishing boundary terms.

### 6.2 Weakest Step

The weakest step is the **statistical and asymptotic evidence for dynamical kernel improvement** at finite $\mu$ below the crossover: because of the slow collective mode ($\tau_{\rm int}(P)\sim 10$ measurements), limited multi-seed trajectory lengths ($n=60\text{–}120$ per seed), and the matched-step control (`none` $\varepsilon=10^{-3}$ matching `sc_poly` $\varepsilon=2\times10^{-3}$), the numerics demonstrate **stability, covariance, and compatibility with exact reweighting at $\mu=0.30$**, rather than proving that these specific polynomial kernels eliminate $\det M\approx 0$ boundary terms or beat simple step-size reduction asymptotically.

### 6.3 Files and Exact Reproduction Command

- [verify_kernel_algebra.py](file://verify_kernel_algebra.py) — exact SymPy proofs (6/6 checks).
- [su3_kcl.cpp](file://su3_kcl.cpp) — standalone C++17/LAPACK implementation of Wilson+staggered $\mathrm{SL}(3,\mathbb{C})$ CL (EM/RK2, 5 kernel modes, gauge cooling, exact PQ HMC, exact RW, `BOUNDARY_NU`/`BOUNDARY_DK`/`HIST_NKERN`/`L_K`/`L_1`, 37/37 self-test).
- [analyze_runs.py](file://analyze_runs.py) — Madras–Sokal $\tau_{\rm int}$ and blocked jackknife analyzer.
- [build_and_reproduce.sh](file://build_and_reproduce.sh) — one-command rebuild, algebraic check, self-test, and data analysis.
- `submission/PC-003710/data/` — 59 archived CSV/log files (`hmc_4x4_*`, `hmc_4x6_b48_mu0.*`, `hmc_4x6_b48_mu030.*`, `cl_4x4_b48_mu045_*`, `w1_*`, `w2_*`, `w3_*`, `w4_2x4_conv_barrier.log`, `w5_*`, plus verbatim screening stdout `screen_2x4_mu035.log` copied from `task-136.log`). Note: `hmc_4x4_b54_mu0.csv` is an excluded `acc=0.0` cold-start artifact replaced by `hmc_4x4_b54_mu0_hot.*`, and `hmc_4x6_b48_mu0.*` was still thermalizing from hot start (replaced as equilibrium reference by `hmc_4x6_b48_mu030.*`).

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  bash submission/PC-003710/build_and_reproduce.sh
```
Pass `--full` to also rerun a sample $4^4$ confined HMC + `sc_poly` CL trajectory from scratch.
