# Obstructions to a Relativistic Flash Model with a Mass-Linear Nonrelativistic Rate (PC-005375)

## Summary of Results

PC-005375 asks for a flash dynamics for quantum fields on Minkowski spacetime with

- **(i)** statistical Poincaré invariance and foliation independence,
- **(ii)** no superluminal signalling,
- **(iii)** nonnegative, normalized probabilities for every finite flash/no-flash history on a nontrivial class of non-vacuum states, and no flashes from the vacuum,
- **(iv)** a nonrelativistic one-flash intensity proportional to the expected smeared mass density, as in [Piccione and Bassi, GPSL, Eq. (4)](https://arxiv.org/pdf/2502.04996#page=3),
  $\mu_F^{(1)}(t,\mathbf x)=(\gamma/m_0)\langle\hat\mu_{r_C}(\mathbf x)\rangle_t$ with $\gamma/m_0>0$.

**Partial result.** We identify assumptions under which a nonzero mass-linear flash rate is impossible. Theorem A concerns cutoff variants of Collapse Points Quantum Mechanics (CPQM) with Dynamical Vacuum Subtraction (DVS) and **compactly supported causal smearing**. The fixed cutoff selects a frame and already gives up the boost symmetry in (i). Every nonzero Lorentz-invariant profile in [Piccione, Eqs. (14)–(15)](https://arxiv.org/pdf/2610.10980#page=4), including Eq. (98), lies outside the theorem. The existence of non-vacuum states with nonzero flash probabilities satisfying all of Piccione's history inequalities for those profiles remains open here. We neither construct a model satisfying (i)–(iv) nor establish their general incompatibility.

1. **Theorem A (compactly supported DVS-CPQM variants).** Assume a mass gap, Reeh–Schlieder, local evolution with a uniform compact causal cutoff and a nonzero isolated collapse point (CP) effect with the continuity in hypothesis 3. For almost every Poisson sprinkling, every unit-trace trace-class initial operator satisfying restricted positivity gives probability zero to every finite history containing a flash. This includes non-positive operators and matter–CP correlations. The conclusion fixes the flash law without identifying the initial operator with the vacuum. Such a law cannot give the nonzero rate in (iv) on states with nonzero smeared mass. Corollary A1 requires a local product of effects. A2 tests exchangeable limits. A3 separates a full-past spectral integral and a conditional second-order calculation from Theorem A. A4 tests a single-mode construction.
2. **Theorem B1.** For a normal invariant vacuum under a product representation with standard matter, positive flash effects commuting with a spacelike matter algebra and silent on that vacuum give no flashes on any matter state paired with the same auxiliary state.
3. **Theorem B2.** For the free massive scalar, suppose local sources spacelike to the flash region can produce the stated coherent states in a weak-collapse limit, and the leading positive operator is independent of those sources. Microscopic parameter independence and vacuum silence force this operator to vanish.
4. **Theorem C.** Even without positivity of the operator, locality, translation covariance and the stated factorization of two-region probabilities in the vacuum force a self-adjoint flash operator to vanish under the spectrum and Reeh–Schlieder assumptions.
5. **Proposition D.** We test a square root of the smeared energy density, coherent and incoherent linear-scalar schemes, and a positive-frequency density. Theorem A applies to the proposals in (a) and (b) only for compactly supported causal implementations satisfying all its hypotheses. A leading rate calculation alone cannot establish positivity of finite histories.
6. **Proposition E.** We test nonlinear vacuum damping under remote steering in a two-qubit example.

The earlier [submission #7445](https://github.com/OpenRSI-Foundation/physics-commons/issues/7445) studies an absorptive transport field with spacelike or zero one-particle translation momenta and a ballistic slow-velocity limit. The spectrum condition below excludes that matter representation. The results here do not decide that construction.

---

## Conventions and Setup

We use $\hbar=c=1$ and signature $(+,-,-,-)$. The matter Hilbert space $\mathcal H_S$ carries a strongly continuous unitary representation $U_S(\Lambda,a)$ of the proper orthochronous Poincaré group. We assume a unique invariant vacuum $|\Omega_S\rangle$ up to phase. The translation generators $P^\mu=(H,\mathbf P)$ have joint spectrum in $\overline{V_+}=\{p:p^0\ge|\mathbf p|\}$, with $U_S(a)=e^{iP\cdot a}$.

The local von Neumann algebras $\mathcal A(\mathcal O)$ are isotonic, commute at spacelike separation and obey $U_S(a)\mathcal A(\mathcal O)U_S(a)^\dagger=\mathcal A(\mathcal O+a)$. We assume the Reeh–Schlieder property, $\overline{\mathcal A(\mathcal O)|\Omega_S\rangle}=\mathcal H_S$ for each nonempty open region $\mathcal O$. We use a bounded open neighborhood when referring to the algebra of a bounded closed set.

In expressions for states, $\Omega_S := |\Omega_S\rangle\langle\Omega_S|$ is the vacuum projector. In vector expressions such as $A\Omega_S$ and $\|A\Omega_S\|$ we suppress the ket signs. The spectrum and Reeh–Schlieder assumptions are extra structure beyond (i)–(iv). Where we use microscopic parameter independence, we require that changing a local external source cannot change the marginal flash law in a spacelike region.

---

## Lemma 1 (Uniform exponential cluster bound)

Suppose $H=P^0$ has spectral gap $m>0$ above the vacuum, so $\operatorname{spec}(H|_{\Omega_S^\perp})\subset[m,\infty)$. Let $A,B$ be bounded operators satisfying $[A,e^{-iHt}Be^{iHt}]=0$ for $|t|<R$ with $R>0$. Write $\langle A\rangle=\langle\Omega_S|A|\Omega_S\rangle$ and $K=\|A^\dagger\Omega_S\|\|B\Omega_S\|+\|B^\dagger\Omega_S\|\|A\Omega_S\|$. Then

$$
|\langle AB\rangle-\langle A\rangle\langle B\rangle|
\le \left(\frac12+\frac{1}{\pi mR}\right)e^{-mR/2}K.
$$

### Proof

Write $E_H$ for the spectral measure of $H$. With the vacuum removed, the two ordered expectations are

$$
\begin{aligned}
f(t)&=\langle A e^{-iHt} B e^{iHt}\rangle-\langle A\rangle\langle B\rangle
=\int_m^\infty e^{-i\omega t}\,d\mu_1(\omega),\\
g(t)&=\langle e^{-iHt}B e^{iHt}A\rangle-\langle B\rangle\langle A\rangle
=\int_m^\infty e^{i\omega t}\,d\mu_2(\omega),
\end{aligned}
$$

where $\mu_1(\Delta)=\langle A^\dagger\Omega_S|E_H(\Delta)|B\Omega_S\rangle$ and $\mu_2(\Delta)=\langle B^\dagger\Omega_S|E_H(\Delta)|A\Omega_S\rangle$ on $[m,\infty)$. For any finite partition of this half-line, set $E_j=E_H(\Delta_j)$. Cauchy–Schwarz and orthogonality give

$$
\begin{aligned}
\sum_j|\mu_1(\Delta_j)|
&\le\left(\sum_j\|E_j A^\dagger\Omega_S\|^2\right)^{1/2}
\left(\sum_j\|E_j B\Omega_S\|^2\right)^{1/2}\\
&\le\|A^\dagger\Omega_S\|\|B\Omega_S\|.
\end{aligned}
$$

Interchanging $A,B$ gives the corresponding bound for $\mu_2$. Thus $\|\mu_1\|_{\rm TV}+\|\mu_2\|_{\rm TV}\le K$ and $|g(t)-f(t)|\le K$. By the commutation hypothesis $g(t)=f(t)$ on $(-R,R)$.

Fix any $\sigma > 0$ and define

$$
I := \lim_{\epsilon \to 0^+} \frac{1}{2\pi i} \int_{|t|\ge \epsilon} \frac{e^{-\sigma^2 t^2/2}}{t}\bigl(g(t) - f(t)\bigr)\,dt.
$$

Because $g(t) - f(t) = 0$ on $(-R, R)$, the integral is absolutely convergent and equals the integral over $|t| \ge R$. Using $1/t \le t/R^2$ for $t \ge R$ gives

$$
|I| \le \frac{K}{\pi} \int_R^\infty \frac{e^{-\sigma^2 t^2/2}}{t}\,dt \le \frac{K}{\pi \sigma^2 R^2}\int_R^\infty \sigma^2 t e^{-\sigma^2 t^2/2}\,dt = \frac{K}{\pi \sigma^2 R^2} e^{-\sigma^2 R^2/2}.
$$

On the other hand, for each $\epsilon > 0$ and $\omega \in \mathbb{R}$,

$$
S_{\sigma,\epsilon}(\omega) := \frac{1}{2\pi i}\int_{|t|\ge \epsilon} \frac{e^{-\sigma^2 t^2/2}}{t} e^{i\omega t}\,dt = \frac{1}{\pi}\int_\epsilon^\infty \frac{\sin(\omega t)}{t} e^{-\sigma^2 t^2/2}\,dt.
$$

The integrals are uniformly bounded. For $\omega\ne0$, set $u=|\omega|t$. Before the factor $1/\pi$, the part on $u\le1$ has magnitude at most one since $|\sin u|\le u$. For $u\ge b=\max(1,|\omega|\epsilon)$, integration by parts against the decreasing weight $w(u)=e^{-\sigma^2u^2/(2\omega^2)}/u$ bounds the rest by $w(b)+\int_b^\infty|w'(u)|\,du=2w(b)\le2$. At $\omega=0$ the integral vanishes.

Moreover, $S_\sigma(\omega) := \lim_{\epsilon\to 0^+} S_{\sigma,\epsilon}(\omega) = \frac{1}{2}\operatorname{erf}\!\bigl(\omega/(\sqrt{2}\sigma)\bigr)$, as checked by $S_\sigma(0)=0$ and $S_\sigma'(\omega) = \frac{1}{\pi}\int_0^\infty \cos(\omega t)e^{-\sigma^2 t^2/2}\,dt = \frac{1}{\sqrt{2\pi}\sigma}e^{-\omega^2/(2\sigma^2)}$. Since $S_\sigma$ is odd, Fubini's theorem and dominated convergence give

$$
I = \int_m^\infty S_\sigma(\omega)\,d\mu_2(\omega) - \int_m^\infty S_\sigma(-\omega)\,d\mu_1(\omega) = \int_m^\infty \frac{1}{2}\operatorname{erf}\!\left(\frac{\omega}{\sqrt{2}\sigma}\right) d(\mu_1+\mu_2)(\omega).
$$

Writing $\operatorname{erf}(x) = 1 - \operatorname{erfc}(x)$ and using $\frac{1}{2}(\mu_1([m,\infty)) + \mu_2([m,\infty))) = \frac{1}{2}(f(0)+g(0)) = f(0)$ yields

$$
|f(0)| \le |I| + \frac{1}{2}\int_m^\infty \operatorname{erfc}\!\left(\frac{\omega}{\sqrt{2}\sigma}\right) d(|\mu_1|+|\mu_2|)(\omega).
$$

For $x > 0$, substituting $u = x + v$ gives $\operatorname{erfc}(x) = \frac{2}{\sqrt{\pi}}e^{-x^2}\int_0^\infty e^{-2xv-v^2}\,dv \le e^{-x^2}$. Therefore $|f(0)| \le \frac{K}{2}e^{-m^2/(2\sigma^2)} + \frac{K}{\pi\sigma^2 R^2}e^{-\sigma^2 R^2/2}$. Setting $\sigma = \sqrt{m/R}$ gives the claimed bound. $\square$

The script `verify_flash_obstructions.py` checks the integral estimates by quadrature and compares the bound with an upper bound on connected Weyl correlations in the free massive scalar theory.

---

## Lemma 2 (Uniqueness by reflection in four timelike directions)

Let $P^\mu = (P^0, \mathbf{P})$ be commuting self-adjoint operators on a Hilbert space $\mathcal{H}$ with joint spectrum in $\overline{V_+}$. If $\psi \in \mathcal{H}$ satisfies $G(a) := \langle\psi|e^{iP\cdot a}|\psi\rangle = 0$ for all $a$ in a nonempty open set $U \subset \mathbb{R}^{1,3}$, then $\psi = 0$. We also use uniqueness for $G_u(a)=\int_{\mathbb R^3}\phi(\mathbf k)e^{-ik\cdot a}\,d^3\mathbf k$ with $k=(\omega_{\mathbf k},\mathbf k)\in V_+$ and $\phi\in L^1(\mathbb R^3)$. Vanishing on an open $U$ implies $G_u\equiv0$.

### Proof

Fix $\eta = \frac{1}{2}$ and define the four future-directed timelike vectors $e_0 = (1,0,0,0)$, $e_1 = (1,\eta,0,0)$, $e_2 = (1,0,\eta,0)$, $e_3 = (1,0,0,\eta)$, which form a basis of $\mathbb{R}^{1,3}$. For $p\in\overline{V_+}$ we have $p\cdot e_0=p^0\ge0$ and $p\cdot e_j=p^0-\eta\mathbf p_j\ge(1-\eta)p^0\ge0$ for $j=1,2,3$. Hence, for any fixed $a \in \mathbb{R}^{1,3}$, the function $h_{a,j}(w) := G(a + w e_j)$ (resp. $G_u(a - w e_j)$) is bounded, holomorphic on the open upper half-plane $\mathbb{C}_+ = \{\operatorname{Im} w > 0\}$, and continuous on $\overline{\mathbb{C}_+}$ by dominated convergence.

Suppose $G$ vanishes on an open set $V \subset \mathbb{R}^{1,3}$. For any $a \in V$, $h_{a,j}(t) = 0$ on a nonempty open interval $(-\delta, \delta) \subset \mathbb{R}$. Extend $h_{a,j}$ to $\mathbb{C}_+ \cup (-\delta,\delta) \cup \mathbb{C}_-$ by setting $h_{a,j}(w) := \overline{h_{a,j}(\bar{w})}$ for $\operatorname{Im} w < 0$. Because $h_{a,j}$ is continuous and vanishes (in particular is real) on $(-\delta, \delta)$, Morera's theorem implies this extension is holomorphic on the connected open set $\mathbb{C}_+ \cup (-\delta,\delta) \cup \mathbb{C}_-$. Since it vanishes on $(-\delta,\delta)$, the identity theorem gives $h_{a,j} \equiv 0$, so $G(a + t e_j) = 0$ for all $t \in \mathbb{R}$. Thus $G$ vanishes on the open set $V + \mathbb{R}e_j$.

Applying this inductively starting from $U_0 = U$ for $j = 0, 1, 2, 3$ yields that $G$ vanishes on $U + \operatorname{span}_{\mathbb{R}}\{e_0, e_1, e_2, e_3\} = \mathbb{R}^{1,3}$. For $G(a) = \langle\psi|e^{iP\cdot a}|\psi\rangle$, evaluating at $a = 0$ gives $\|\psi\|^2 = 0$, so $\psi = 0$. (For $G_u$ with $e^{-ik\cdot a}$, apply the same argument to $h_{a,j}(w) = G_u(a - w e_j)$, which is bounded and holomorphic on $\mathbb{C}_+$, giving $G_u \equiv 0$ on $\mathbb{R}^{1,3}$.) $\square$

---

## Theorem A (Zero flashes for DVS-CPQM with compactly supported causal smearing)

We study a **cutoff variant** using Piccione's [DVS map (19)](https://arxiv.org/pdf/2610.10980#page=5) and [history condition (38)](https://arxiv.org/pdf/2610.10980#page=7). Take $\Sigma_0=\{t=0\}$, a homogeneous Poisson sprinkling of CPs of density $\mu_C>0$ to its future, and the reference state $\Omega=\Omega_S\otimes\Omega_{\rm CP}$ with every CP qubit in $|0\rangle$. The standard evolution $\mathcal U$ is conjugation by the corresponding unitary. The DVS map is

$$
\tilde{\mathcal{U}}_{\Sigma_0}^{\Sigma} A
=\mathcal{U}_{\Sigma_0}^{\Sigma} A+
\operatorname{Tr}(A)\bigl(\Omega-\mathcal{U}_{\Sigma_0}^{\Sigma}\Omega\bigr).
$$

We make three assumptions.

1. The matter QFT satisfies the setup above, including Reeh–Schlieder, with the **mass gap $m>0$** of Lemma 1.
2. In a fixed frame the **causal profile has compact support**

   $$
   \operatorname{supp}g\subset D_{\tau_0}:=J^-(0)\cap\{z^0\ge -\tau_0\},\qquad 0<\tau_0<\infty.
   $$

   The same bound holds at every CP. We assume well-defined, spatially translation-covariant, local Tomonaga–Schwinger evolution, for instance from

   $$
   \hat{\mathcal H}(y)=\sqrt{\Upsilon}\sum_n g(y-x_n)\hat Q_I(y)\otimes\hat X_n.
   $$

   For a bounded deformation sweeping out $\mathcal O$, its unitary acts in $\mathcal A(\mathcal O)\otimes\mathcal B(\mathcal H_{\mathrm{CP}(\mathcal R(\mathcal O))})$, where

   $$
   \mathcal R(\mathcal O)=\{x:\ y-x\in D_{\tau_0}\text{ for some }y\in\overline{\mathcal O}\}.
   $$

   Only interactions in the swept region contribute. Evolution composes, with commuting factors for spacelike separated deformations with disjoint qubit sets. Finite histories can be evaluated on any Cauchy surface to the future of their CPs, including compact deformations of $\Sigma_0$. Indeed, subsequent evolution no longer touches those qubits. We allow other local Hermitian couplings subject to these same support and evolution assumptions.
3. For a CP isolated from other interactions in $\mathcal O(t,\mathbf x)=J^-(t,\mathbf x)\cap\{y^0\ge0\}$, write $\hat K_1(t,\mathbf x)=\langle1|\hat U_{\mathcal O(t,\mathbf x)}|0\rangle$ and $\hat E_1=\hat K_1^\dagger\hat K_1$. For some $t_*>0$ the isolated effect $\hat E_1(t_*,\mathbf0)$ is nonzero and $t\mapsto\hat K_1(t,\mathbf0)|\Omega_S\rangle$ is norm continuous at $t_*$. Nonzero formal coupling alone would not suffice.

**Scope of hypothesis 2 and property (i).** [Equations (14)–(15) of arXiv:2610.10980](https://arxiv.org/pdf/2610.10980#page=4) require a real Lorentz-invariant function $g(z)$ of the displacement $z=y-x_n$, zero outside the past cone and equal to $f(\sqrt{z^2})$ for $z\in J^-(0)$. If $f(s)\ne0$ for any $s>0$, then for every rapidity $\eta$

$$
z_\eta=(-s\cosh\eta,\,s\sinh\eta,\,0,\,0),\qquad z_\eta^2=s^2,\qquad g(z_\eta)=f(s)\ne0.
$$

This is a boost orbit on an unbounded past hyperboloid. Its time coordinate tends to $-\infty$, contradicting $z^0\ge-\tau_0$ for any finite $\tau_0$. Even compact support in **proper time** $s$ leaves this orbit intact. If $f(0)\ne0$, Eq. (15) gives the same nonzero value along the past null ray $(-u,u,0,0)$ for every $u>0$. Equivalently, in the almost-everywhere convention the essential support is boost invariant because boosts preserve four-volume. A compact invariant support in the cone could contain only the origin, which gives zero ordinary smearing. Contact distributions at the origin are outside the function class.

For a concrete check of [Eq. (98)](https://arxiv.org/pdf/2610.10980#page=16), take $r_C=s=1$ and $\eta=\log 4$. In the $(z^0,z^1)$ plane the two points $(-1,0)$ and $(-17/8,15/8)$ have $z^2=1$ and hence $g=73e^{-1/4}/(512\pi)\simeq0.035345116$ at both. A cutoff $z^0\ge-2$ keeps only the first. The function `check_profile_support` in `verify_flash_obstructions.py` evaluates this example using rational boost coordinates.

Thus hypothesis 2 excludes **every nonzero Lorentz-invariant profile** of Eqs. (14)–(15), in particular [Eq. (98)](https://arxiv.org/pdf/2610.10980#page=16). Imposing a fixed compact cutoff on the nonzero interaction already sacrifices boost invariance in (i), even if the local evolution remains foliation independent. This concerns the interaction law before applying the zero-flash conclusion below. Theorem A therefore does **not** establish incompatibility of (i)–(iv) or settle the invariant model.

Starting at $\Sigma_0$ truncates the past of a *given* CP. The isolation step needs a bound in the other direction. For a fixed interaction point $y$ after $\Sigma_0$, possible CP labels $x=y-z_\eta$ extend arbitrarily far into its future. For Eq. (98), $f(s)$ is nonzero on an interval $I$ about $r_C$. The allowed labels already have infinite four-volume there. In coordinates $x-y=(s\cosh\eta,s\sinh\eta\,\mathbf n)$ with $\mathbf n$ a unit spatial direction, the volume is

$$
4\pi\int_I s^3\,ds\int_0^\infty\sinh^2\eta\,d\eta=\infty.
$$

Thus the finite isolation buffer in Step 2 cannot be inferred from the initial surface or from decay as $s\to\infty$. Taking larger and larger coordinate cutoffs does not fix the gap in the argument. The proof below needs restricted positivity at each cutoff to which it is applied. Nonnegativity in the limit alone does not give this, since a negative history weight could approach zero from below. No conclusion about the summed interaction in the invariant model follows from the support calculation.

**Conclusion.** Take the incomplete tensor product $\mathcal H_{\rm CP}^{\Omega}$ with the finite-excitation qubit configurations as an orthonormal basis. For **almost every** sprinkling, let $\tilde\sigma_{\Sigma_0}$ be **any** trace-class operator on $\mathcal H_S\otimes\mathcal H_{\rm CP}^{\Omega}$ of trace one. Positivity, Hermiticity and a product form are not assumed. For each finite CP set $S_N$ to the future of $\Sigma_0$, $\Pi_{\mathbf F_{S_N}}$ selects ones on the flashing subset $\mathbf F_{S_N}$ and zeros on the rest of $S_N$, acting as the identity elsewhere. Suppose for this sprinkling that [restricted positivity, Eq. (38)](https://arxiv.org/pdf/2610.10980#page=7) holds for all such histories and all $\Sigma\succeq\Sigma_0$ with $S_N\subset J^-(\Sigma)$,

$$
p_{\mathrm{DVS}}(\mathbf F_{S_N}\mid\tilde\sigma_{\Sigma_0})
=\operatorname{Tr}\!\left[\Pi_{\mathbf F_{S_N}}\tilde{\mathcal U}_{\Sigma_0}^{\Sigma}\tilde\sigma_{\Sigma_0}\right]\ge0.
$$

Then

$$
p_{\mathrm{DVS}}(\mathbf F_{S_N}\mid\tilde\sigma_{\Sigma_0})=\delta_{\mathbf F_{S_N},\emptyset}
$$

for every finite $S_N$ and every $\mathbf F_{S_N}$. Normalization follows from trace preservation and the resolution of the identity. This is an exact constraint on probabilities at fixed CP parameters, independent of a perturbative expansion. Positivity only after averaging over sprinklings would be a weaker hypothesis. Even if one relaxes boost invariance, the history requirement in (iii) under these hypotheses leaves no flashes to supply the nonzero rate required by (iv) on states with mass.

### Proof

**Step 1. A uniform vacuum response before subtraction.** The isolated Kraus operator $\hat K_1(t_*,\mathbf0)$ is a nonzero bounded local operator. If it killed $|\Omega_S\rangle$, it would kill all vectors obtained by acting on the vacuum with a local algebra in an open region spacelike to its bounded support. Locality gives this implication, and Reeh–Schlieder makes these vectors dense. Thus

$$
p_0(t_*,\mathbf0):=\|\hat K_1(t_*,\mathbf0)|\Omega_S\rangle\|^2>0.
$$

Continuity and spatial translation covariance give $0<t_0<t_*<t_1$ and $c_*>0$ with $p_0(t,\mathbf x)\ge c_*$ for all $t\in[t_0,t_1]$ and $\mathbf x\in\mathbb R^3$. This is the response **before** DVS. The DVS vacuum itself is fixed and never flashes.

**Step 2. Isolating a receding CP with a finite buffer.** We use smooth compact deformations of $\Sigma_0$. Given $T,r>0$, take a smooth $0\le\chi\le1$ equal to one on the unit ball and zero outside the ball of radius two. For $L>\max(r,2(T+1)\|\nabla\chi\|_\infty)$, set

$$
f(\mathbf y)=(T+1)\chi(\mathbf y/L),\qquad
\mathcal O_f=\{(y^0,\mathbf y):0<y^0<f(\mathbf y)\}.
$$

The graph is a spacelike Cauchy surface since its slope is less than $1/2$ and its height is bounded. The swept region is bounded, with $\overline{\mathcal O_f}\subset[0,T+1]\times\overline B(\mathbf0,2L)$. The graph coincides with $\Sigma_0$ outside this ball. For localization we may always use a bounded open enlargement of the swept region.

Use $T=t_1,\ r=1+t_1$ to obtain $f_1,L_1$. Translate its center to $\mathbf a$ and denote the swept region by $\mathcal O_1(\mathbf a)$. The entire past above $\Sigma_0$ of any CP in $C(\mathbf a)=[t_0,t_1]\times B(\mathbf a,1)$ lies under this graph, since the spatial extent of that past about $\mathbf a$ is at most $1+t_1$. **Hypothesis 2** bounds all CP labels that can interact with the deformation, including labels beyond the final surface. If $g(y-x)\ne0$ then

$$
0\le x^0-y^0\le\tau_0,\qquad |\mathbf x-\mathbf y|\le x^0-y^0.
$$

Consequently $\mathcal R(\mathcal O_1(\mathbf a))$ is contained in the finite buffer

$$
B_{\rm buf}(\mathbf a)=[0,t_1+1+\tau_0]\times
\overline B(\mathbf a,2L_1+\tau_0).
$$

Choose a deterministic sequence of centers escaping to spatial infinity with disjoint buffers. The events of exactly one CP in the core $C$ and no other CP in its buffer are independent, each of probability

$$
\mu_C\,\mathrm{Vol}_4(C)\,\exp[-\mu_C\,\mathrm{Vol}_4(B_{\rm buf})]>0.
$$

By Borel–Cantelli infinitely many succeed almost surely. Fix such a locally finite sprinkling and denote the successful points by $x_{1,k}$ at centers $\mathbf a_k$. This probability-one event was chosen **before** selecting a finite target set or an initial state.

Now take any nonempty finite target set $S_N$ of CPs in that sprinkling. Use $T=\max_{x\in S_N} x^0$ and $r$ large enough to cover their pasts above $\Sigma_0$ to obtain $f_2$ and $\mathcal O_2=\mathcal O_{f_2}$. Only finitely many qubits have labels in the bounded $\mathcal R(\mathcal O_2)$. Discarding finitely many successes ensures that the first regions are spacelike to $\mathcal O_2$, their spatial supports are disjoint from that of $f_2$, and their buffers miss $\mathcal R(\mathcal O_2)$. The graph of

$$
f_2(\mathbf y)+f_1(\mathbf y-\mathbf a_k)
$$

is then another spacelike Cauchy surface $\Sigma_k$ to the future of $S_N$ and $x_{1,k}$. Its swept region consists of the two separated deformations. Local evolution factorizes as

$$
\hat U_{\Sigma_0}^{\Sigma_k}=\hat U_{1,k}\hat U_2=\hat U_2\hat U_{1,k}.
$$

Here $\hat U_2$ is fixed, and $\hat U_{1,k}$ acts on local matter and just the one qubit at $x_{1,k}$. The graph covers its full interaction since $\Sigma_0$. The isolated flash effect on the ready input is therefore $\hat E_1(x_{1,k})$. In fact, extending the evolution beyond the CP's past leaves this effect unchanged since any further unitary commutes with its readout projector and cancels in the effect.

**Step 3. Positivity and clustering.** Define $T=\tilde\sigma_{\Sigma_0}-\Omega$ with $\operatorname{Tr}T=0$, and let

$$
B=\hat U_2^\dagger(\mathbb I-\Pi_{\emptyset_{S_N}})\hat U_2,\qquad
P_k=\hat U_{1,k}^\dagger |1\rangle\langle1|_{x_{1,k}}\hat U_{1,k}.
$$

These commuting effects have norms at most one. On trace-one input the DVS output is $\Omega+\hat U T\hat U^\dagger$. The projection of a nonempty flash event kills the first term. Thus $b=\operatorname{Tr}(BT)$ is the DVS probability of at least one flash in $S_N$, a real nonnegative number. On $\Sigma_k$, the two alternatives of a distant flash accompanied by at least one or by no target flashes have probabilities

$$
\operatorname{Tr}(P_k B T)\ge0,\qquad
\operatorname{Tr}(P_k(\mathbb I-B)T)\ge0.
$$

For either $D=B$ or $D=\mathbb I-B$ we claim

$$
\operatorname{Tr}(P_k D T)=p_0(x_{1,k})\operatorname{Tr}(D T)+o(1). \tag{A}
$$

Fix a bounded open $\mathcal O_0$ and $\epsilon>0$. Approximate the trace-class $T$ in trace norm by a finite sum

$$
T_\epsilon=\sum_j s_j|C_j\Omega_S,\mathbf b_j\rangle\langle D_j\Omega_S,\mathbf b'_j|,
\qquad \|T-T_\epsilon\|_1<\epsilon,
$$

with $C_j,D_j\in\mathcal A(\mathcal O_0)$ and finite-excitation basis configurations $\mathbf b_j,\mathbf b'_j$. This follows by truncating a singular-value expansion and approximating the finitely many vectors by finite linear combinations of such tensors using Reeh–Schlieder. No sign assumption on $T$ is needed.

For all large $k$, qubit $x_{1,k}$ is in $|0\rangle$ in every one of these vectors. Compressing $P_k$ on this qubit gives the local matter effect $E_k=\hat E_1(x_{1,k})$. By spacelike commutation,

$$
\operatorname{Tr}(P_k D T_\epsilon)=\sum_j s_j\langle\Omega_S|E_k X_j|\Omega_S\rangle,\qquad
X_j=D_j^\dagger\langle\mathbf b'_j|D|\mathbf b_j\rangle C_j.
$$

Each $X_j$ is bounded and localized in a fixed bounded region covering $\mathcal O_0\cup\mathcal O_2$. The minimum of $|\mathbf x-\mathbf y|-|x^0-y^0|$ between the receding and fixed localization regions tends to infinity. Taking $R_k$ just below this separation, locality gives the commutation interval of Lemma 1. Since $0\le E_k\le\mathbb I$, that lemma gives

$$
|\langle\Omega_S|E_kX_j|\Omega_S\rangle-p_0(x_{1,k})\langle\Omega_S|X_j|\Omega_S\rangle|
\le \left(1+\frac{2}{\pi m R_k}\right)e^{-mR_k/2}\|X_j\|\longrightarrow0.
$$

The sum of $s_j\langle\Omega_S|X_j|\Omega_S\rangle$ equals $\operatorname{Tr}(D T_\epsilon)$. Restoring $T$ costs at most $2\epsilon$ in the difference in (A), since both $\|P_kD\|$ and $p_0(x_{1,k})\|D\|$ are at most one. Sending $\epsilon$ to zero proves (A).

The two joint probabilities are therefore $p_0(x_{1,k})b+o(1)$ and $-p_0(x_{1,k})b+o(1)$. Since $p_0(x_{1,k})\ge c_*>0$, nonnegativity forces $b=0$. The individual nonempty histories sum to $b$ and are nonnegative, so each has zero probability. The empty history has probability one. Subsequent evolution commutes with the already decoupled target qubit projectors and cancels under the trace, so the calculation gives their common law on any admissible final surface. $\square$

### Corollary A1 (Linear vacuum subtraction with a local product of effects)

On the gapped matter QFT above, suppose the **joint** rule for two bounded regions is

$$
p(\mathbf f_1,\mathbf f_2\mid\tilde\rho)=
\delta_{\mathbf f_1,\emptyset}\delta_{\mathbf f_2,\emptyset}
+\operatorname{Tr}\!\left[M_1^{(k)}(\mathbf f_1)M_2(\mathbf f_2)(\tilde\rho-\Omega_S)\right].
$$

Here $\tilde\rho$ is trace class of trace one. The two normalized positive operator-valued measures (POVMs) are localized in bounded $\mathcal O_1+a_k$ and $\mathcal O_2$, with separation tending to spacelike infinity as in Step 3. For a fixed nonempty event assume $\inf_k\langle\Omega_S|M_1^{(k)}(\mathbf f_1)|\Omega_S\rangle>0$. This follows, for example, for translates of one nonzero local effect by the separating property of the vacuum.

Taking $P_k=M_1^{(k)}(\mathbf f_1)$ and $B=\mathbb I-M_2(\emptyset)$, Step 3 applies directly with no qubits. Nonnegativity for all these joint outcomes forces zero probability for a flash in the second region. This uses the displayed factorization for strictly local effects. The causal support condition $z\in J^-(0)$ alone does not give that factorization for invariant smearing.

### Corollary A2 (A test for exchangeable limits)

Consider also a positive state outside the trace-class setting. Suppose that for every fixed $N$ a limit on mutually distant isolated CPs exists in which the **unsubtracted** vacuum outcomes are independent Bernoulli trials of parameter $p_0\in(0,1)$. Assume the state outcomes have an exchangeable mixture of product laws with the same probability measure $\nu$ on $[0,1]$ for all $N$. These are additional assumptions about the outcomes. The independent case has $\nu=\delta_{p_\infty}$.

Nonnegativity of DVS probabilities passes to this limit. For $1\le k\le N$, subtracting the vacuum probability of a specified pattern of $k$ flashes gives

$$
\int_0^1 x^k(1-x)^{N-k}\,d\tilde\nu(x)\ge0,\qquad
\tilde\nu=\nu-\delta_{p_0}.
$$

For continuous $f\ge0$ with $f(0)=0$, the Bernstein polynomials

$$
B_N(f)(x)=\sum_{k=1}^N f(k/N)\binom Nk x^k(1-x)^{N-k}
$$

converge uniformly to $f$. Indeed, $B_N(f)(x)$ is $\mathbb E[f(K/N)]$ for $K\sim\mathrm{Binomial}(N,x)$. The variance of $K/N$ is at most $1/(4N)$, so for any $\delta>0$ the error is bounded by the modulus of continuity of $f$ at $\delta$ plus $\|f\|_\infty/(2N\delta^2)$. Thus $\int f\,d\tilde\nu\ge0$, and $\tilde\nu$ restricted to $(0,1]$ is nonnegative. Its mass at zero is $\nu(\{0\})\ge0$ and its total mass is zero. Hence $\nu=\delta_{p_0}$. This rules out a different positive mixture **in the tested limit**. A state agreeing with the vacuum at infinity could still differ near a fixed target. A2 alone gives no conclusion about such a target.

- In the product example with $p_0<p_\infty<1$ the difference $p_\infty(1-p_\infty)^{N-1}-p_0(1-p_0)^{N-1}$ for a particular one-flash pattern becomes negative when

  $$
  N>1+\frac{\log(p_\infty/p_0)}{\log((1-p_0)/(1-p_\infty))}.
  $$

  The first such $N$ is $6$ for $(0.1,0.3)$ and $9532$ for $(10^{-4},1.1\times10^{-4})$. For $p_\infty=1$ and $p_0=0.05$ it is $2$ by direct substitution.
- For independent Poisson counts with respective means $\lambda_0$ and $\lambda_0+\delta$ on a given volume, the DVS one-count value is $(\lambda_0+\delta)e^{-(\lambda_0+\delta)}-\lambda_0 e^{-\lambda_0}$. It is negative for $\lambda_0>\delta/(e^\delta-1)$ when $\delta>0$. The threshold is $0.995008$ at $\delta=0.01$. General CPQM flash counts need not be Poisson.

### Proposition A3 (Noncompact smearing and a conditional second-order test)

These two calculations are **separate from Theorem A**. Neither settles restricted positivity for invariant profiles.

**1. The unsubtracted full-past pair integral.** [Piccione, Eq. (98)](https://arxiv.org/pdf/2610.10980#page=16) uses

$$
g(z)=\Theta(-z^0)\Theta(z^2)\frac{u}{512\pi}(96-24u+u^2)e^{-u/4},\qquad u=z^2/r_C^2.
$$

Consider the formal full-past smearing $C_x=\int d^4y\,g(y-x):\!\varphi^2(y)\!:/2$ of the free massive scalar. This uses the late-time replacement in [Eq. (H5)](https://arxiv.org/pdf/2610.10980#page=40) with the entire past included, and the infinite-volume timelike spectral weight $\tilde G_T(s)=|\tilde g_T(s)|^2$. Replacing the box sums in [Eq. (H8)](https://arxiv.org/pdf/2610.10980#page=40) and [Eq. (H12)](https://arxiv.org/pdf/2610.10980#page=41) by integrals with that weight gives the following expression for the squared norm of the vacuum pair amplitude, without asserting convergence from finite initial time.

$$
I=\frac{1}{8(2\pi)^6}\int\frac{d^3\mathbf p\,d^3\mathbf k}{\omega_{\mathbf p}\omega_{\mathbf k}}\,
\tilde G_T((p+k)^2)
=\frac{1}{256\pi^5}\int_{4m^2}^{\infty}ds\,
\sqrt{1-\frac{4m^2}{s}}\,\tilde G_T(s)
\int_{\mathbb R^3}\frac{d^3\mathbf q}{2\sqrt{|\mathbf q|^2+s}}.
$$

Indeed, insert $\delta^{(4)}(q-p-k)$ and integrate the positive-energy pair on shell. In the rest frame of $q$ the radial integral is $4\pi\int p_r^2\,dp_r\,\delta(\sqrt s-2\omega_{p_r})/\omega_{p_r}^2=2\pi\sqrt{1-4m^2/s}$ above threshold. Then $dq^0=ds/(2\sqrt{|\mathbf q|^2+s})$.

For $v=r_C^2s$, [Eqs. (113)–(114)](https://arxiv.org/pdf/2610.10980#page=18) give $\tilde G_T(s)=r_C^8\tilde{\mathcal G}_T(v)$ with

$$
\tilde{\mathcal G}_T(v)\ge \pi^2v^2 e^{-2v}(v^2-6v+6)^2.
$$

This is strictly positive on an interval above any finite threshold. At fixed $s$ the inner integral with $|\mathbf q|\le\Lambda$ equals

$$
\pi\left[\Lambda\sqrt{\Lambda^2+s}-s\,\operatorname{arsinh}(\Lambda/\sqrt s)\right]\sim\pi\Lambda^2.
$$

Thus $I=+\infty$ by nonnegativity. This is a divergence of the unsubtracted integral in this particular limit. It neither computes a finite-initial-time probability nor implies divergence of a vacuum-subtracted observable. As a numerical check, for $mr_C=1$ the script obtains $\int_4^{200}\sqrt{1-4/v}\,\tilde{\mathcal G}_T(v)\,dv\simeq0.48468$.

**2. The second-order coefficient of a local Janossy density.** In a regulated Poissonian Spontaneous Localization (PSL) calculation, let $j^{(1)}_{\mathcal A}(x)$ be the density for one flash at $x$ and no other flashes in $\mathcal A$. Assume that the factorial-moment expansions

$$
\mu_F^{(1)}(x)=\lambda a(x)+\lambda^2 b(x)+o(\lambda^2),\qquad
\mu_F^{(2)}(x,y)=\lambda^2 d(x,y)+o(\lambda^2)
$$

can be inserted through order two into [Eq. (D1)](https://arxiv.org/pdf/2610.10980#page=29), with terms involving three or more flashes contributing $o(\lambda^2)$ at fixed bounded $\mathcal A$. For $T=\tilde\rho-\Omega_S$, [Eqs. (80)–(82)](https://arxiv.org/pdf/2610.10980#page=13) give the leading expressions

$$
a(x)=\operatorname{Tr}(C_x T C_x^\dagger),\qquad
d(x,y)=\operatorname{Tr}(K_{xy}T K_{xy}^\dagger),\qquad
K_{xy}=-\mathcal T[C_x C_y],
$$

where time ordering acts on the individual field insertions inside the regulated integrals. Then

$$
j^{(1)}_{\mathcal A}(x)=\lambda a(x)+\lambda^2\left[b(x)-\int_{\mathcal A}d(x,y)\,d^4y\right]+o(\lambda^2).
$$

Take $\mathcal A=\mathcal A_1(R)\cup\mathcal A_2$ with $x_R\in\mathcal A_1(R)$ translating to spacelike infinity, $\mathcal A_2$ fixed and $\int_{\mathcal A_2}a>0$. **Assume** that $a(x_R), b(x_R)$ and $\int_{\mathcal A_1(R)}d(x_R,y)\,d^4y$ tend to zero. Also assume that $d(x_R,\cdot)\to v_0 a(\cdot)$ in $L^1(\mathcal A_2)$ for a finite positive unsubtracted distant vacuum response $v_0$. This factor is what a product limit of the two unsubtracted joint terms would give if the distant response were the same in the state and the vacuum.

It follows that the coefficient of $\lambda$ vanishes in the separation limit and the coefficient of $\lambda^2$ tends to

$$
-v_0\int_{\mathcal A_2}a(y)\,d^4y<0.
$$

The limit here is taken **on coefficients**. We have not justified these factorization and decay assumptions for the invariant kernel, nor controlled the remainder uniformly as $R\to\infty$. In particular a finite spatial box by itself cannot justify such a separation limit. The sign test in the script illustrates the coefficient for independent counts. It gives no sign theorem for the full Janossy density at fixed coupling.

### Proposition A4 (Single-mode test of a proposed quiet state)

If one assumes a **finite signed** representing measure of total mass one in A2, the same Bernstein argument allows an excess on $(0,1]$ only if it is balanced by negative weight at zero. This motivates testing $\tilde\rho=\Omega+c(\rho_{\rm exc}-\rho_{\rm quiet})$ with a normalized functional $\rho_{\rm quiet}$ assigning zero to all nonempty finite histories before DVS. This ansatz need not describe general non-normal functionals. If the distant response of $\rho_{\rm exc}$ tends to $p_0>0$, such a subtraction with $c>0$ would leave a distant background $cp_0$ for a localized excitation.

For a single oscillator $[q,p]=i\mathbb I$, set $C(t)=q\cos t+p\sin t$. Suppose a fixed normalized linear functional $\omega$ has the small-$\Upsilon$ moment expansions of the flash amplitudes $\sin(\sqrt\Upsilon C(t))$ and is quiet for all sufficiently small $\Upsilon>0$. For single tests,

$$
0=\Upsilon\omega(C(t)^2)-\tfrac13\Upsilon^2\omega(C(t)^4)+O(\Upsilon^3).
$$

Hence $\omega(C(t)^4)=0$ for every $t$. By homogeneity, the quartic vanishes in every real direction. The mixed coefficient gives $\omega((q^2p^2)_W)=0$, with $W$ denoting the average of the six orderings. Moving all $p$'s to the right gives

$$
(q^2p^2)_W=q^2p^2-2iqp-\tfrac12\mathbb I,\qquad qp^2q=q^2p^2-2iqp.
$$

Thus the two-flash expression for sequential tests at $0,\pi/2$ is $\Upsilon^2\omega(qp^2q)+O(\Upsilon^3)=\frac12\Upsilon^2+O(\Upsilon^3)$, contradicting quietness. This uses the same functional for every coupling in the expansion.

### Finite and commuting checks

1. For two sites with diagonal flash probabilities $p_0=0.1$ on $|0\rangle$ and $q=0.5$ on $|1\rangle$, the separable correlated mixture $\frac12|00\rangle\langle00|+\frac12|11\rangle\langle11|$ gives DVS probabilities $(0.120,0.080,0.080,0.720)$ in the order $(11,10,01,00)$. Adding a vacuum site **first** gives $p_{\rm DVS}(1,0,0)=-0.0280$. The finite pair alone lacks the distant tests of Theorem A.
2. In a commuting toy model admitting a quiet state for all histories, the ansatz above gives $p_{\rm DVS}(\mathbf f)=c\,p_{\rm std}(\mathbf f\mid\rho_{\rm exc})+(1-c)\delta_{\mathbf f,\emptyset}$ for $0<c\le1$. This is a normalized nonnegative mixture. Such a toy model need not implement the local QFT or the oscillator algebra.

---

## Theorem B1 (Positive microcausal effects with auxiliary fields)

Let the matter representation have a unique Poincaré-invariant vacuum up to phase and the Reeh–Schlieder property. Let $\mathcal H_{\rm aux}$ carry a unitary representation $U_{\rm aux}$ of $\mathcal P_+^\uparrow$. We impose no spectrum condition on the auxiliary degrees of freedom.

1. Every normal state $\tilde\rho$ invariant under the product representation $U_S\otimes U_{\rm aux}$ factorizes as $\Omega_S\otimes\sigma_{\rm aux}$ for a density operator $\sigma_{\rm aux}$.
2. Let $0\le E(\mathcal A)\le\mathbb I$ be the effect on the initial joint state for at least one flash in a bounded region $\mathcal A$ after $\Sigma_0$. Include any intervening dynamics in this effect. Suppose it commutes with $\mathcal A_S(R)\otimes\mathbb I_{\rm aux}$ for some nonempty open $R$ spacelike to the relevant region $J^-(\mathcal A)\cap J^+(\Sigma_0)$. If $\operatorname{Tr}(E(\mathcal A)\tilde\rho)=0$, then

   $$
   \operatorname{Tr}\!\left[E(\mathcal A)(\rho_S\otimes\sigma_{\rm aux})\right]=0
   $$

   for every matter density operator $\rho_S$.

The commutation condition is a hypothesis on the effect. No implication from (ii) alone to this condition is assumed.

### Proof

**(1)** Let $\rho_S := \operatorname{Tr}_{\mathrm{aux}}(\tilde{\rho}) \in \mathcal{S}(\mathcal{H}_S)$. Then $\rho_S$ is a compact positive trace-1 operator commuting with $U_S(\Lambda, a)$ for all $(\Lambda, a) \in \mathcal{P}_+^\uparrow$. Each eigenspace $V_\lambda$ corresponding to a nonzero eigenvalue $\lambda > 0$ is finite-dimensional and invariant under $U_S(\Lambda, a)$. The commuting self-adjoint translation generators $P^\mu|_{V_\lambda}$ therefore have a finite joint spectrum $S \subset \mathbb{R}^{1,3}$. By Lorentz covariance $U_S(\Lambda)P^\mu U_S(\Lambda)^\dagger = (\Lambda^{-1})^\mu{}_\nu P^\nu$, $S$ is invariant under $\mathrm{SO}^+(1,3)$. Every nonzero vector in $\mathbb{R}^{1,3}$ has an infinite $\mathrm{SO}^+(1,3)$-orbit, so $S = \{0\}$. Hence $P^\mu|_{V_\lambda} = 0$ and every vector in $V_\lambda$ is translation-invariant.

We also need invariance under boosts and rotations. On $V_\lambda$ the finite-dimensional unitary Lorentz representation has skew-Hermitian generators $J_i,K_i$ for rotations and boosts. With $\langle X,Y\rangle=-\operatorname{Tr}(XY)$, invariance of the trace form and the Lorentz brackets give

$$
-\|J_3\|^2=\langle[K_1,K_2],J_3\rangle=\langle K_1,[K_2,J_3]\rangle=\|K_1\|^2.
$$

Both generators vanish, and cyclic permutations give the others. The connected Lorentz group therefore acts trivially. Uniqueness of the Poincaré-invariant vacuum now gives $V_\lambda=\mathbb C|\Omega_S\rangle$ and $\rho_S=\Omega_S$. The projection $(\mathbb I-\Omega_S)\otimes\mathbb I_{\rm aux}$ has zero expectation in $\tilde\rho$. By positivity of $\tilde\rho$, its support is contained in $\mathbb C|\Omega_S\rangle\otimes\mathcal H_{\rm aux}$, proving factorization.

**(2)** Since $E(\mathcal{A}) \ge 0$ and $\operatorname{Tr}[E(\mathcal{A})(|\Omega_S\rangle\langle\Omega_S|\otimes\sigma_{\mathrm{aux}})] = 0$, every $|\chi\rangle \in \mathrm{ran}(\sigma_{\mathrm{aux}}^{1/2})$ satisfies $E(\mathcal{A})^{1/2}(|\Omega_S\rangle\otimes|\chi\rangle) = 0$, hence $E(\mathcal{A})(|\Omega_S\rangle\otimes|\chi\rangle) = 0$. For every $O \in \mathcal{A}_S(R)$, commutation gives $E(\mathcal{A})(O|\Omega_S\rangle\otimes|\chi\rangle) = (O\otimes\mathbb{I}_{\mathrm{aux}})E(\mathcal{A})(|\Omega_S\rangle\otimes|\chi\rangle) = 0$. By Reeh–Schlieder ($\overline{\mathcal{A}_S(R)|\Omega_S\rangle} = \mathcal{H}_S$) and boundedness of $E(\mathcal{A})$, we obtain $E(\mathcal{A})(|\Psi\rangle\otimes|\chi\rangle) = 0$ for all $|\Psi\rangle \in \mathcal{H}_S$ and $|\chi\rangle \in \mathrm{ran}(\sigma_{\mathrm{aux}}^{1/2})$, so $\operatorname{Tr}[E(\mathcal{A})(\rho_S\otimes\sigma_{\mathrm{aux}})] = 0$ for every $\rho_S \in \mathcal{S}(\mathcal{H}_S)$. $\square$

This argument uses no Markov assumption. It applies to the **same** auxiliary state as in the vacuum. It leaves open preparations with different auxiliary support. For comparison, [Myrvold](https://arxiv.org/abs/1709.03219) treats Markovian collapse dynamics with standard degrees of freedom.

---

## Theorem B2 (Positive leading effects under local external sources)

Consider a free real massive scalar field on Fock space $\mathcal F$. Let $\mathcal A$ be a bounded region to the future of $\Sigma_2$. Allow all real sources $v\in C_c^\infty(\mathcal B)$ in a nonempty bounded open $\mathcal B$ before $\Sigma_2$ and spacelike to $\mathcal A$. Suppose the following conditions hold.

1. Given the state on $\Sigma_2$, the effect for a flash in $\mathcal A$ has leading form $\lambda\hat M(\mathcal A)$ as $\lambda\downarrow0$, with the **same** positive self-adjoint $\hat M(\mathcal A)$ for every $v$. We do not assume commutation with the source algebra.
2. Starting in the vacuum, the state tends to the one prepared by $W_v=\mathcal T\exp(-i\int_{\mathcal B}v(x)\hat\varphi(x)\,d^4x)$, with $\rho_{\Sigma_2}[v]=W_v\Omega_S W_v^\dagger+O(\lambda)$ in trace norm. Assume explicitly the expansion

   $$
   p_v(\text{flash in }\mathcal A\mid\Omega_S)
   =\lambda\|\hat M(\mathcal A)^{1/2}W_v|\Omega_S\rangle\|^2+o(\lambda),\qquad W_v|\Omega_S\rangle\in D(\hat M(\mathcal A)^{1/2}).
   $$

   This is a quadratic-form assumption for each fixed $v$. Trace-norm convergence alone would not control an unbounded $\hat M$.
3. Microscopic parameter independence and vacuum silence give $p_v(\text{flash in }\mathcal A\mid\Omega_S)=p_0(\text{flash in }\mathcal A\mid\Omega_S)=0$ for all the above $v$ and sufficiently small $\lambda>0$.

Then $\hat M(\mathcal A)=0$ on $\mathcal F$. The conclusion concerns the leading coefficient.

### Proof

Dividing $p_v(\text{flash in }\mathcal{A}|\Omega_S) = 0$ by $\lambda$ and sending $\lambda \to 0^+$ yields $\|\hat{M}(\mathcal{A})^{1/2} W_v\Omega_S\|^2 = 0$, i.e. $W_v\Omega_S \in \ker(\hat{M}(\mathcal{A})^{1/2})$ for every $v \in C_c^\infty(\mathcal{B}, \mathbb{R})$. Since $[\hat{\varphi}(x), \hat{\varphi}(y)]$ is a c-number, the Magnus expansion terminates at order 2 and $W_v = e^{i\theta_v}\exp(-i\hat{\varphi}(v))$ for a real phase $\theta_v$. Writing $\hat{\varphi}(v) = \hat{a}(h_v) + \hat{a}^\dagger(h_v)$ with $h_v(\mathbf{k}) = (2\pi)^{-3/2}(2\omega_{\mathbf{k}})^{-1/2}\tilde{v}(\omega_{\mathbf{k}}, \mathbf{k})$ ($\tilde{v}(k) = \int v(x)e^{ik\cdot x}\,d^4x$), the BCH formula gives $e^{-i\hat{\varphi}(v)}|\Omega_S\rangle = e^{-\|h_v\|^2/2} e^{-i\hat{a}^\dagger(h_v)}|\Omega_S\rangle$.

For any $v_1,\dots,v_n \in C_c^\infty(\mathcal{B}, \mathbb{R})$, set $v = \sum_{j=1}^n t_j v_j$ ($t_j \in \mathbb{R}$). Then $\Phi(t_1,\dots,t_n) := e^{-i\sum_j t_j \hat{a}^\dagger(h_{v_j})}|\Omega_S\rangle \in \ker(\hat{M}(\mathcal{A})^{1/2})$ for all $t \in \mathbb{R}^n$. Because $\|(\hat{a}^\dagger(h))^k|\Omega_S\rangle\| = \sqrt{k!}\|h\|^k$, $\Phi$ is $C^\infty$ (in fact entire analytic) in Fock-space norm. Because $\hat{M}(\mathcal{A})^{1/2}$ is closed, $\ker(\hat{M}(\mathcal{A})^{1/2})$ is a closed subspace, so all partial derivatives $\partial_{t_1}\cdots\partial_{t_n}\Phi(0) = (-i)^n \hat{a}^\dagger(h_{v_1})\cdots\hat{a}^\dagger(h_{v_n})|\Omega_S\rangle$ lie in $\ker(\hat{M}(\mathcal{A})^{1/2})$.

It remains to show that $S_{\mathcal{B}} := \mathrm{span}_{\mathbb{C}}\{h_v : v \in C_c^\infty(\mathcal{B}, \mathbb{R})\}$ is dense in the one-particle space $\mathcal{H}_1 = L^2(\mathbb{R}^3)$. Let $u \in L^2(\mathbb{R}^3)$ satisfy $\langle h_v | u \rangle = 0$ for all $v \in C_c^\infty(\mathcal{B}, \mathbb{R})$. Fix a ball $x_0+B_{2\delta_*}(0)\subset\mathcal B$. For each $N\ge1$ set $\delta_N=\min\{\delta_*,(4\sqrt{N^2+m^2}+4N)^{-1}\}$ and take a nonzero nonnegative $w_N\in C_c^\infty(B_{\delta_N}(0),\mathbb R)$. For every $a$ in the nonempty open ball $U_N := x_0 + B_{\delta_N}(0)$, the shifted test function $y \mapsto w_N(y-a)$ lies in $C_c^\infty(\mathcal{B}, \mathbb{R})$, so

$$
0 = \langle h_{w_N(\cdot - a)} | u \rangle = \int_{\mathbb{R}^3} \frac{\tilde{w}_N(-k)\,u(\mathbf{k})}{(2\pi)^{3/2}\sqrt{2\omega_{\mathbf{k}}}} e^{-ik\cdot a}\,d^3\mathbf{k} =: G_u(a).
$$

Because $w_N \in C_c^\infty$, $\tilde{w}_N(-k)$ is Schwartz, so $\phi_N(\mathbf{k}) := (2\pi)^{-3/2}(2\omega_{\mathbf{k}})^{-1/2}\tilde{w}_N(-k)u(\mathbf{k}) \in L^1(\mathbb{R}^3)$ by Cauchy–Schwarz. By Lemma 2, $G_u(a) = 0$ for all $a \in \mathbb{R}^{1,3}$. Setting $a^0 = 0$ and applying uniqueness of the $L^1(\mathbb{R}^3)$ Fourier transform gives $\tilde{w}_N(-k)u(\mathbf{k}) = 0$ for a.e. $\mathbf{k} \in \mathbb{R}^3$. For all $|\mathbf{k}| \le N$ and $y \in \mathrm{supp}(w_N)$, $|k\cdot y| \le (\omega_{\mathbf{k}} + |\mathbf{k}|)\delta_N \le \frac{1}{4} < \frac{\pi}{2}$, so $\operatorname{Re}\tilde{w}_N(-k) = \int w_N(y)\cos(k\cdot y)\,d^4y > 0$. Thus $u(\mathbf{k}) = 0$ a.e. on $\{|\mathbf{k}| \le N\}$ for every $N \in \mathbb{N}$, so $u = 0$.

Hence $S_{\mathcal{B}}$ is dense in $\mathcal{H}_1$, so the linear span of $\{\hat{a}^\dagger(h_{v_1})\cdots\hat{a}^\dagger(h_{v_n})|\Omega_S\rangle\}$ is dense in $\mathcal{F}$. Since $\ker(\hat{M}(\mathcal{A})^{1/2})$ is closed, $\hat{M}(\mathcal{A})^{1/2} = 0$, hence $\hat{M}(\mathcal{A}) = 0$. $\square$

For other fields the kernel argument would require a density result for the accessible states in the sector being considered. We make no such assertion for charged fields.

---

## Theorem C (Local self-adjoint flash operators with spacelike factorization)

We now drop operator positivity. Suppose a bounded region $\mathcal A$ has a self-adjoint flash operator $\hat F_{\mathcal A}(1)$, with the vacuum in its domain, affiliated with the local algebra of a bounded region $\mathcal O_{\mathcal A}$. Assume both of the following.

1. *(Translation covariance)* $\hat{F}_{\mathcal{A}+a}(1) = U_S(a)\hat{F}_{\mathcal{A}}(1)U_S(a)^\dagger$ for all $a$ in a nonempty open set $U \subset \mathbb{R}^{1,3}$ with $\mathcal{O}_{\mathcal{A}} + a$ strictly spacelike to $\mathcal{O}_{\mathcal{A}}$.
2. *(Spacelike factorization on vacuum)* For all $a \in U$, the joint two-region flash probability satisfies $p(\text{flash in }\mathcal{A}\text{ and }\mathcal{A}+a\,|\,\Omega_S) = \langle\Omega_S|\hat{F}_{\mathcal{A}}(1)\hat{F}_{\mathcal{A}+a}(1)|\Omega_S\rangle = 0$.

For unbounded operators the product expectation in (2) denotes the form $\langle \hat F_{\mathcal A}(1)\Omega_S\mid \hat F_{\mathcal A+a}(1)\Omega_S\rangle$. The assumed product rule is additional to vacuum silence. Under these conditions $\hat F_{\mathcal A}(1)=0$.

### Proof

Using $U_S(a)^\dagger|\Omega_S\rangle = |\Omega_S\rangle$ and $\hat{F}_{\mathcal{A}}(1)^\dagger = \hat{F}_{\mathcal{A}}(1)$, condition (2) gives

$$
G(a) := \langle\hat{F}_{\mathcal{A}}(1)\Omega_S | U_S(a) | \hat{F}_{\mathcal{A}}(1)\Omega_S\rangle = 0 \qquad \forall\,a \in U.
$$

By the spectrum condition and Lemma 2, $\hat{F}_{\mathcal{A}}(1)\Omega_S = 0$. Let $P_{\mathbb{R}\setminus\{0\}}$ be the spectral projection of $\hat{F}_{\mathcal{A}}(1)$ onto $\mathbb{R}\setminus\{0\}$. Because $\hat{F}_{\mathcal{A}}(1)$ is self-adjoint and affiliated with $\mathcal{A}(\mathcal{O}_{\mathcal{A}})$, $P_{\mathbb{R}\setminus\{0\}}$ is a **bounded** operator in $\mathcal{A}(\mathcal{O}_{\mathcal{A}})$, and $\hat{F}_{\mathcal{A}}(1)\Omega_S = 0$ implies $P_{\mathbb{R}\setminus\{0\}}\Omega_S = 0$. By the Reeh–Schlieder theorem, $P_{\mathbb{R}\setminus\{0\}} = 0$, hence $\hat{F}_{\mathcal{A}}(1) = 0$. $\square$

For example, the vacuum two-point distribution of the Wick square at spacelike separation $r$ in the free massive scalar theory equals $2\Delta_+(0,\mathbf r)^2=m^2 K_1(mr)^2/(8\pi^4r^2)>0$ by Wick's theorem. Smearing with two nonzero nonnegative tests with spacelike separated supports keeps it positive, in conflict with (2) if this product is used for the joint probability.

---

## Proposition D (Explicit Evaluation of Candidate Mass-Linear Couplings)

### (a) Smeared energy density $\hat T_{00}(f)$

Consider the **normal-ordered** $T=:\!\hat T_{00}(f)\!:$ with zero vacuum expectation. If it is a nonzero self-adjoint operator affiliated with a bounded local algebra and the vacuum belongs to its domain, it cannot be positive. Otherwise $T^{1/2}|\Omega_S\rangle=0$, so the spectral projection of $T$ off zero would kill the vacuum and vanish by Reeh–Schlieder. Thus there is no self-adjoint square root for this choice of rate operator.

A separate numerical example uses a **spatial Gaussian** at $t=0$ in the $1+1$ dimensional free scalar field, $f(x)=e^{-x^2/(2w^2)}/(\sqrt{2\pi}w)$, $m=1$, $w=0.5$. We test the energy quadratic form directly since this Gaussian has noncompact support. With $\omega_k=\sqrt{k^2+m^2}$ and $\tilde f(q)=e^{-w^2q^2/2}$, the coefficients of $a^\dagger(k)a^\dagger(l)$ and $a^\dagger(k)a(l)$ are

$$
A(k,l)=\frac{\tilde f(k+l)(m^2-\omega_k\omega_l-kl)}{8\pi\sqrt{\omega_k\omega_l}},\qquad
K(k,l)=\frac{\tilde f(k-l)(m^2+\omega_k\omega_l+kl)}{4\pi\sqrt{\omega_k\omega_l}}.
$$

Project the vacuum pair amplitude onto $|k|,|l|\le P$ to define a particular trial vector

$$
|\eta_P\rangle=\int_{[-P,P]^2} A(k,l)a^\dagger(k)a^\dagger(l)|\Omega_S\rangle\,dk\,dl,\qquad
n_P=\|\eta_P\|=\left(2\int_{[-P,P]^2}|A|^2\right)^{1/2},\qquad
|\chi_P\rangle=|\eta_P\rangle/n_P.
$$

Here $P$ specifies the state and is unrelated to Theorem A's spacetime cutoff. For the real pair wavefunction $\psi=\sqrt2 A/n_P$ on this square,

$$
d_P=\langle\chi_P|T|\chi_P\rangle=2\int_{[-P,P]^3}\psi(k,l)K(k,k')\psi(k',l)\,dk\,dk'\,dl.
$$

On $(|\Omega_S\rangle-\epsilon|\chi_P\rangle)/\sqrt{1+\epsilon^2}$ the expectation and minimizing parameter are

$$
E_P(\epsilon)=\frac{-2n_P\epsilon+d_P\epsilon^2}{1+\epsilon^2},\qquad
\epsilon_*=\frac{2n_P}{d_P+\sqrt{d_P^2+4n_P^2}}.
$$

Since $A$ is nonzero on an open part of the square, $n_P>0$ for $P>0$. Thus $E_P(\epsilon)<0$ for sufficiently small positive $\epsilon$. The script uses Gauss–Legendre quadrature with $N$ nodes per momentum and checks the minimum against the lower eigenvalue of $\left(\begin{smallmatrix}0&n_P\\n_P&d_P\end{smallmatrix}\right)$.

| $P$ | $N$ | $n_P$ | $d_P$ | $\epsilon_*$ | $E_P(\epsilon_*)$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 64 | 0.155724776 | 1.860149304 | 0.083137642 | −0.012946591 |
| 8 | 128 | 0.155724767 | 1.860149331 | 0.083137636 | −0.012946589 |
| 8 | 256 | 0.155724767 | 1.860149331 | 0.083137636 | −0.012946589 |
| 16 | 256 | 0.155729536 | 1.860928600 | 0.083105810 | −0.012942029 |

At $P=8$, $E_8(0.0416)\simeq-0.009720379$ is a trial value. The minimum is only over the stated two-dimensional family. The last row changes the trial vector.

Coupling $\hat Q_I=\hat T_{00}$ directly in CPQM+DVS gives a vacuum-subtracted expectation of the **square** of the smeared coupling at leading order, wherever the expansion exists. Even if the coupling reduces to a smeared mass operator, this prescription gives a second moment in place of the GPSL first moment. Separately, **only for a compactly supported causal smearing satisfying all hypotheses of Theorem A** does its exact zero-flash conclusion apply here. This application requires a well-defined local evolution and a nonzero isolated effect as in hypothesis 3. The spatial Gaussian in this example and every nonzero Lorentz-invariant profile of Eqs. (14)–(15) lie outside that support assumption.

### (b) Linear scalar coupling $\hat{Q}_I(x) = \hat{\varphi}(x)$ in CPQM+DVS

For the real free scalar, the leading DVS rate for a Hermitian linear smearing $C_x=\int g(y-x)\hat\varphi_I(y)\,d^4y$ is proportional to $\langle:C_x^2:\rangle$ where defined, by the vacuum subtraction in [Eq. (100)](https://arxiv.org/pdf/2610.10980#page=16). The low-momentum field decomposition [Eq. (108)](https://arxiv.org/pdf/2610.10980#page=17) is

$$
\hat\varphi_I(t,\mathbf x)\simeq(2m)^{-1/2}
\big[e^{-imt}\hat\psi_I(t,\mathbf x)+e^{imt}\hat\psi_I^\dagger(t,\mathbf x)\big].
$$

1. **A single smeared amplitude.** Suppose the low-momentum field $\hat\psi_I$ varies negligibly over the effective time window of the smearing. Its annihilation part then gives

   $$
   C_x^+\simeq(2m)^{-1/2}e^{-imt}\hat\psi_h(t,\mathbf x),\qquad
   \hat\psi_h(t,\mathbf x)=\int\overline{h(\mathbf x-\mathbf y)}\,\hat\psi_I(t,\mathbf y)\,d^3\mathbf y,
   $$

   with $\overline{h(\mathbf r)}=\int d\tau\,g(\tau,-\mathbf r)e^{-im\tau}$ over that window. The number-conserving part of $:C_x^2:$ is then $\hat\psi_h^\dagger\hat\psi_h/m$. For comparison take $|h|^2$ as the GPSL smearing kernel, normalized to unit integral. After suppressing state-independent factors, the two predictions for a one-particle wavefunction at readout position zero are

   $$
   C=\left|\int\overline{h(-y)}\psi(y)\,dy\right|^2,\qquad
   I=\int |h(-y)|^2|\psi(y)|^2\,dy.
   $$

   In one dimension use the normalized amplitudes $G_s(y)=(\pi s^2)^{-1/4}e^{-y^2/(2s^2)}$, $h=G_{r_C}$ and $\psi_\pm\propto G_{\sigma_w}(y+d/2)\pm G_{\sigma_w}(y-d/2)$. For $d=r_C=1$ and $\sigma_w=0.2$, $(C_+,C_-)=(0.6037,0)$ by quadrature and odd parity, while $(I_+,I_-)=(0.4352,0.4348)$. Even on a single centered Gaussian the ratio

   $$
   C/I=2\sqrt{\pi}\,\sigma_w r_C/\sqrt{r_C^2+\sigma_w^2}
   $$

   depends on the state. At $r_C=1$ and widths $0.05,0.1,0.2$ it is $0.1770,0.3527,0.6952$. For $\sigma_w\ll r_C$ its leading behavior is $2\sqrt\pi\,\sigma_w$ in one dimension and $(4\pi\sigma_w^2)^{3/2}$ for three product dimensions. This is a test of the effective spatial kernel. We have not derived a Gaussian $h$ from the invariant Eq. (98).

2. An **incoherent multi-qubit average** $\int w(x-y)\langle:\!\hat{\varphi}_\epsilon(y)^2\!:\rangle\,d^4y$ can give a mass-linear term at $O(\lambda)$ on $[\rho,\hat N]=0$ states. In the slow-field approximation the two number-changing terms have zero expectation, leaving the number density divided by $m$ when the field is smeared by a normalized spatial test at scale $1/m\ll\epsilon\ll r_C$, the wavepacket varies slowly over $\epsilon$, and time dependence over the averaging window is negligible. The spatial marginal of $w$ must reproduce the GPSL kernel, with species weights $\lambda_j\propto m_j^2$. This calculation does not ensure positivity. For example the single-mode normal-ordered square has $\langle\Psi_{0.1}|:\!\hat q^2\!:|\Psi_{0.1}\rangle=-0.120219$ for $|\Psi_\epsilon\rangle\propto |0\rangle-\epsilon|2\rangle$, and expectation $-0.316060$ in a $q$-squeezed vacuum with $r=0.5$. These examples test a mode before averaging. A general spacetime average may change its number-changing matrix elements.

   Theorem A applies here **only to implementations with compactly supported causal smearing** and the other assumptions of that theorem. The full effective interaction at each CP must fit in $x_n+D_{\tau_0}$, including the support introduced by $w$ and by the individual smearings. For instance, a compactly supported $w$ has a compact spatial marginal, so at fixed cutoff it cannot reproduce an exact Gaussian marginal on all of space. For finitely many qubits per CP, take $|0\rangle$ to be the joint ready vector and replace the one-site flash projection by the complement of the joint no-flash projection. Step 1 then uses a nonzero local transition matrix element to one of the flashing outcomes. With the same continuity and isolation hypotheses, Steps 2–3 give zero flash probability for every unit-trace trace-class operator satisfying restricted positivity. For a local POVM formulation, Corollary A1 requires its own product and uniform vacuum-response assumptions. Neither argument locates the failure at a particular order in $\lambda$, and neither has been shown to apply to the noncompact invariant smearing in arXiv:2610.10980.

### (c) Positive-frequency mass density $\hat{\rho}_+(x) = 2m^2 \hat{\varphi}_+^\dagger(x)\hat{\varphi}_+(x)$

For the free massive real scalar field, $\hat\rho_+$ is a positive scalar density that annihilates the vacuum, understood as a quadratic form smeared with nonnegative tests. Equation (108) gives $m\hat\psi_I^\dagger\hat\psi_I$ at low momentum. Yet

$$
[\hat\varphi_+(x),\hat\varphi_+^\dagger(y)]=\Delta_+(x-y)
=\frac{m}{4\pi^2 r}K_1(mr)>0,\qquad r=\sqrt{-(x-y)^2}>0.
$$

Let $W=\exp(i\alpha\hat\varphi(f))$ with $\alpha\ne0$ and nonzero $f\ge0$ smooth and supported in a bounded open $\mathcal B$ spacelike to $y$. The scalar commutator shifts $\hat\varphi_+(y)$ by $i\alpha\int_{\mathcal B}f(x)\Delta_+(y-x)\,d^4x$ under conjugation by $W$. Hence

$$
\langle\Omega_S|W^\dagger\hat\rho_+(y)W|\Omega_S\rangle
=2m^2\alpha^2\left|\int_{\mathcal B}f(x)\Delta_+(y-x)\,d^4x\right|^2>0.
$$

A fixed rate proportional to this expectation would reveal the spacelike source, in violation of microscopic parameter independence. The sign persists on smearing near $y$ within the spacelike region. At $m=1$ and $r=1.5$, $\Delta_+(0,r)=4.684210\times10^{-3}$. With the regulator $e^{-0.02\omega}$ in momentum space the value is $4.682896\times10^{-3}$. The script compares quadrature to the **regulated** analytic expression with $r\mapsto\sqrt{r^2+0.02^2}$.

---

## Proposition E (Steering test for nonlinear vacuum damping)

Consider $p(\mathbf F\mid\rho)=(1-\alpha(\rho))\delta_{\mathbf F,\emptyset}+\alpha(\rho)p_{\rm std}(\mathbf F\mid\rho)$. In a two-qubit model, a global factor $\alpha=1-\langle00|\rho|00\rangle$ can be switched from zero to one by flipping Alice's vacuum qubit, even if Bob's bare vacuum flash probability $p_0$ is unchanged and positive.

For a local factor $\alpha_B=1-\langle0|\rho_B|0\rangle$, assume the rule is applied separately to each branch of a remote measurement. With $(|00\rangle+|11\rangle)/\sqrt2$, Alice's measurement in the computational basis prepares $|0\rangle$ or $|1\rangle$ at Bob with equal weights. The averaged flash probability is $p_1/2$, with $p_i$ the ordinary flash probability on $|i\rangle$. In the $|\pm\rangle$ basis both branches have $\alpha_B=1/2$ and the average is $(p_0+p_1)/4$ by linearity of the bare law. For $p_0=0.2,\ p_1=0.8$ these are $0.4000$ and $0.2500$. This example tests branch-dependent damping. A rule evaluated on the unconditioned marginal would require a different analysis.

---

## Remaining open cases

The general existence or incompatibility question (i)–(iv) remains open in this analysis. Examples beyond the arguments above include

1. nonlinear probability laws outside the steering example of Proposition E,
2. nonlocal, history-dependent effects whose response operator itself depends on sources spacelike to the flash region, outside the hypotheses of B2,
3. nonstandard matter sectors or vacuum representations that do not meet the corresponding assumptions of B1, B2 or C, and preparations outside B1's fixed auxiliary state,
4. **Lorentz-invariant DVS-CPQM with noncompact smearing**, including [Eqs. (14)–(15)](https://arxiv.org/pdf/2610.10980#page=4) and [Eq. (98)](https://arxiv.org/pdf/2610.10980#page=16) of Piccione. Even for trace-class initial operators we have no all-orders exclusion there. Theorem A uses compact support to isolate distant CPs. A3 does not control the correlated tails or justify an all-orders inference. Even with a compact cutoff, A2 and A4 only test particular extensions beyond trace class.
5. massless fields in Theorem A, whose proof uses the mass gap in Lemma 1.

---

## Reproduction

From the directory containing this file, run the numerical examples and consistency checks with Python 3, NumPy and SciPy.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 verify_flash_obstructions.py
```

A successful run ends with `ALL CHECKS PASSED.` The script checks examples and formulas. The analytical arguments above carry the conditional conclusions.

---

## References

Equation numbers for CPQM refer to [arXiv:2610.10980v1](https://arxiv.org/abs/2610.10980v1).

- N. Piccione, *A Flash-Based Relativistic Collapse Model for Quantum Fields*, [arXiv:2610.10980](https://arxiv.org/abs/2610.10980) (Oct 2026).
- N. Piccione and A. Bassi, *Hybrid Classical-Quantum Newtonian Gravity with stable vacuum*, [arXiv:2502.04996](https://arxiv.org/abs/2502.04996) (Class. Quantum Grav. 42, 225002, 2025).
- N. Piccione, *Gravitational Poissonian Spontaneous Localization Model of Hybrid Quantum-Classical Newtonian Gravity: Energy Increase and Experimental Bounds*, [arXiv:2602.19377](https://arxiv.org/abs/2602.19377) (2026).
- N. Piccione, *Non-Markovian Poissonian Spontaneous Collapse Models*, [arXiv:2607.08955](https://arxiv.org/abs/2607.08955) (July 2026).
- A. Gundhi, L. Diósi, and M. Carlesso, *Towards relativistic generalization of collapse models*, [arXiv:2507.06954](https://arxiv.org/abs/2507.06954) (Phys. Rev. A 114, 012203, 2026).
- W. C. Myrvold, *Relativistically Invariant Markovian Dynamical Collapse Theories Must Employ Nonstandard Degrees of Freedom*, [arXiv:1709.03219](https://arxiv.org/abs/1709.03219) (Phys. Rev. A 96, 062116, 2017).
- C. Jones, G. Gasbarri, and A. Bassi, *Mass-coupled relativistic spontaneous collapse models*, [arXiv:2012.02627](https://arxiv.org/abs/2012.02627) (2021).
- D. J. Bedingham, *Relativistic state reduction dynamics*, [arXiv:1003.2774](https://arxiv.org/abs/1003.2774) (Found. Phys. 41, 686, 2011).
- P. Pearle, *A Relativistic Dynamical Collapse Model*, [arXiv:1412.6723](https://arxiv.org/abs/1412.6723) (Phys. Rev. D 91, 105012, 2015).
- R. Tumulka, *A Relativistic Version of the Ghirardi–Rimini–Weber Model*, [arXiv:quant-ph/0406094](https://arxiv.org/abs/quant-ph/0406094) (J. Stat. Phys. 125, 821, 2006).
- R. Tumulka, *A Relativistic GRW Flash Process With Interaction*, [arXiv:2002.00482](https://arxiv.org/abs/2002.00482) (2020/2021).

For background on the two examples, see [Epstein, Glaser and Jaffe on local energy density](https://link.springer.com/article/10.1007/BF02749799) for D(a) and [Gisin on nonlinear quantum mechanics and signalling](https://doi.org/10.1016/0375-9601%2890%2990786-N) for E. The examples are calculated above.
