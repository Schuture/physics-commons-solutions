# Relational measurement events for persistently interacting quantum fields (PC-010420)

## Summary of results

**Partial result.** A possible event is a finite-resolution reading of the mutual interaction of the two fields in a specified region. We construct such readings for two scalar fields with constant mass mixing. For more general non-derivative interactions the construction is conditional on a representation with strongly continuous local scattering unitaries. It assigns probabilities to a specified finite family of events. It does not select which events occur or postulate a detector for either field.

1. **Variable and probability rule (Theorem 1).** The background Lagrangian contains the coupling everywhere. A real test function $\rho$ supported in $O$ selects the part $I_O=-g\int_O\rho V(\varphi,\psi)\,d\mu$ of the mutual action to be read. Only the *variation* $kI_O$ is compactly supported. In the coupled theory, Fourier transforming its local unitaries with a Gaussian of width set by $\epsilon$ defines an instrument with outcome $q$ in (2)–(4). With the moment hypotheses of Theorem 1(2), its weak measurement mean tends to the expectation of the generator at $k=0$. At zero interaction the reading is pure Gaussian noise of variance $\epsilon^2/2$. Equations (5)–(7) give the joint density and conditional probabilities in any normal initial state, including correlated states.
2. **Causal order (Theorem 1(3)–(5)).** For a finite, causally orderable family, the selective maps for spacelike regions commute. All allowed orders give the same law. Discarding a maximal outcome leaves earlier probabilities unchanged. [Simmons et al., arXiv:2511.21644v3](https://arxiv.org/html/2511.21644v3#A1) already show that the three-term Hammerstein factorisation excludes Sorkin signalling through one intermediate region. Theorem 1(5) uses that argument at fixed $k$, averages it for a discarded outcome, and iterates a support bound backwards through a finite family. The joint statistics of retained subsequent outcomes spacelike to the intervention are unchanged when the other subsequent outcomes are discarded.
3. **Continuum model (Theorem 2).** [Buchholz and Fredenhagen, arXiv:2008.02034v4, §5](https://arxiv.org/pdf/2008.02034v4#page=10) already give Fock implementers for local quadratic perturbations of a single scalar and the Haag-duality localisation argument. Here the background is a pair of Klein–Gordon fields with constant $0<|g|<m_\varphi m_\psi$ on $\mathbb R^{1,d-1}$, $d\ge2$. For the compact matrix perturbation of this coupled system we give a Hilbert–Schmidt estimate uniform on bounded $k$-intervals, establish strong continuity of the implementers with positive vacuum overlap, and use them for readings in double cones. This construction works directly in the coupled Weyl net. It requires no comparison with an uncoupled theory.

Sections 4–5 test the choice of variable. A cross-smeared product can signal when measured by a naive Gaussian instrument, and a smeared interaction density can give a nonzero signalling coefficient in a formal expansion. A second, directional reading uses the smeared forces $-g\psi(f)$ and $-g\varphi(h)$ in the bilinear model and has a closed Gaussian conditional law in the vacuum. Section 6 gives numerical checks of examples. Section 7 specifies the limits of the construction.

---

## 1. Relation to prior literature

**The open setting.** [Dall’Olio and Zapata, *Universe* **11**, 250 (2025), §§3–5](https://doi.org/10.3390/universe11080250) motivate finite resolution and reciprocal action. Their laboratory example uses a compact system–probe interaction and a comparison with an uncoupled theory. Section 5 leaves unconfined interactions open. [Anastopoulos and Savvidou, arXiv:1509.01837](https://arxiv.org/abs/1509.01837) treat multiple detection probabilities using separate apparatuses. [Graham and Rejzner, arXiv:2612.11197v1, §§2–4](https://arxiv.org/pdf/2612.11197v1) develop the system–probe scheme in the dynamical algebra, including a bilinear coupling with compact profile in their (4.3). We use their local scattering calculus with the mutual coupling already in the background. No independent preparation of the fields is required.

**What Theorem 1 uses.** Robin Simmons, Maria Papageorgiou, Marios Christodoulou and Časlav Brukner, [*Factorisation conditions and causality for local measurements in QFT*, arXiv:2511.21644v3, §III.2, Eq. (36)](https://arxiv.org/html/2511.21644v3#S3.SS2) and [Appendix A, Eqs. (81)–(85)](https://arxiv.org/html/2511.21644v3#A1), already show that the three-term factorisation excludes Sorkin signalling through one intermediate region, the key implication in Theorem 1(5). The [v3 PDF](https://arxiv.org/pdf/2511.21644v3#page=18) labels the same passages §III B and (A1)–(A5). Their Hammerstein identity (81) is (1) here. For sender $A$, intermediate region $B$ and receiver $C$ with $A$ spacelike to $C$, they split the intermediate smearing as $f_++f_0+f_-$. The factors involving $f_++f_0$ and $f_0$ commute with the receiver's observable. What survives in the conjugation is supported spacelike to $A$, so the local operation at $A$ drops out in (85). This uses a factorisation *within* $B$, beyond commutation of spacelike operations. Their §IV also develops probe-induced Kraus operators, including a pointer coupled to a linear field.

**What Theorem 1 adds in this setting.** We choose the local response to a modulation of the *mutual coupling* as the variable, specify its Fourier–Gaussian instrument (2)–(4), and give the joint and conditional laws (5)–(7) for these readings. Equation (8) transfers the known cancellation to the non-selective channel. The support estimate accompanying (10) lets us apply it repeatedly, even when the later effect combines several retained records. This is a finite-family extension for these intrinsic instruments. Sequential conditioning and causal composition have precedents, including [Bostelmann, Fewster and Ruep, arXiv:2003.04660, §§V–VII, especially Theorem 5](https://arxiv.org/pdf/2003.04660#page=7) for causally orderable system–probe measurements. [Oeckl, arXiv:2511.06566v2](https://arxiv.org/abs/2511.06566v2) also treats causal Gaussian measurements of spacetime observables. The contribution here concerns their use for reciprocal action in one persistently coupled net.

**What Theorem 2 uses and adds.** Detlev Buchholz and Klaus Fredenhagen, [*Dynamical C\*-algebras and kinetic perturbations*, arXiv:2008.02034v4, §5](https://arxiv.org/pdf/2008.02034v4#page=10), obtain single-field Fock implementability from Wald and Shale and localise implementers by Haag duality. Section 3 below adapts this method to the two-component mass matrix, checks continuity in the real modulation parameter needed in (3), and distinguishes the phase convention for the reading from the problem of choosing phases for an entire dynamical algebra.

---

## 2. Mutual-action instruments in the coupled theory (Theorem 1)

### 2.1 The coupled net

Let $M$ be globally hyperbolic with signature $(+,-,\ldots,-)$ and volume element $d\mu$. Take a real scalar pair $\Phi=(\varphi,\psi)$ with Lagrangian density
$$\mathcal L_g=\left[\tfrac12 g^{\mu\nu}(\partial_\mu\varphi\,\partial_\nu\varphi+\partial_\mu\psi\,\partial_\nu\psi)+V_0(\varphi,\psi)\right]d\mu.$$
The potential includes a mutual term $-g V(\varphi,\psi)$ throughout spacetime, for example $-g\varphi\psi$ in addition to the mass terms. Here $g$ denotes the coefficient of the term being read, and $V$ is fixed. No temporal boundary of the event region switches the background theory to a different dynamics.

We use the local scattering relations of [Buchholz and Fredenhagen, arXiv:1902.06062](https://arxiv.org/abs/1902.06062) in the form of [Graham and Rejzner, §2, (2.9) and relations (i)–(ii)](https://arxiv.org/pdf/2612.11197v1#page=6). In the dynamical $C^*$-algebra $\mathcal A(M,\mathcal L_g)$ the unitary generators for compactly supported admissible real functionals satisfy $S_g(c)=e^{ic}\mathbf 1$ for constants and
$$S_g(F^++G+F^-)=S_g(F^++G)S_g(G)^{-1}S_g(G+F^-). \tag{1}$$
Here $G$ is admissible for $\mathcal L_g$ and $F^\pm$ for $\mathcal L_g+G$, with $\operatorname{supp}F^+\cap J^-_{\mathcal L_g+G}(\operatorname{supp}F^-)=\emptyset$. We require admissibility for the real multiples and smooth splittings used below. Their non-derivative potentials leave the characteristic cones unchanged, so we write $J^\pm$ throughout. For $G=0$, applying (1) in both orders gives commutativity for spacelike supports.

Assume a unital Hilbert-space representation $\pi_g$ of this coupled algebra. For any open $U$ put
$$\mathcal R_g(U)=\{\pi_g(S_g(F)):\operatorname{supp}F\subset U\}''.$$
The continuity assumption on this representation is given next. Section 3 instead uses the concrete Weyl net of the coupled fields and verifies the instrument properties there directly.

### 2.2 What is recorded

Specify a bounded open causally convex $O$ with compact closure, a real profile $\rho\in C_c^\infty(O)$, a mutual term as above, and an outcome width $\epsilon>0$. The profile fixes the spacetime resolution. Define the local functional
$$I_O[\Phi]=I_O(\rho)[\Phi]=-g\int_O\rho(x)V(\varphi(x),\psi(x))\,d\mu(x). \tag{2}$$
The unitaries $U_O(k)=\pi_g(S_g(kI_O))\in\mathcal R_g(O)$ describe a compact variation of the coefficient in the already coupled theory. Assume $k\mapsto U_O(k)$ is strongly continuous for $k\in\mathbb R$. We assume no group law in $k$.

For $\widehat g_\epsilon(k)=(\epsilon^2/\pi)^{1/4}\exp(-\epsilon^2 k^2/2)$, with $\|\widehat g_\epsilon\|_2=1$, define
$$K_O(q)=\int_{\mathbb R}\frac{dk}{\sqrt{2\pi}}\,\widehat g_\epsilon(k)e^{-ikq}U_O(k). \tag{3}$$
An event is a reading $q\in\Delta$ for a Borel set $\Delta\subseteq\mathbb R$. Its Heisenberg instrument acts on $X\in\mathcal B(\mathcal H_g)$ by
$$\mathcal J_O(\Delta)(X)=\int_\Delta K_O(q)^\dagger X K_O(q)\,dq. \tag{4}$$

The record belongs to the pair of fields in $O$ and describes their response to varying the shared interaction strength. For a bilinear term, varying either field in (2) gives the force due to the other field, weighted by $\rho$. Section 5 also gives separate directional readings. The variable $q$ in (3) is conjugate to the modulation strength $k$. Its calibration in the weak measurement limit is a statement about its **mean** under the hypotheses of (9). Large $\epsilon$ makes the measurement less precise. In particular, for $g=0$ at fixed $V$ we have $U_O(k)=\mathbf 1$ and $K_O(q)=(\pi\epsilon^2)^{-1/4}e^{-q^2/(2\epsilon^2)}\mathbf 1$. The outcome then has state-independent variance $\epsilon^2/2$ and no back-action.

The phase of $U_O(k)$ matters for selective statistics. For example, multiplying it by $e^{ick}$ replaces $K_O(q)$ by $K_O(q-c)$. Scalar phases cancel in the non-selective channel (8). We use the given $S_g$ in Theorem 1 and fix positive vacuum overlap in Theorem 2.

### 2.3 Joint and conditional probabilities

For a finite family $(O_i,\rho_i,V_i,\epsilon_i)_{i=1}^n$ draw an arrow $i\to j$ when $i\ne j$ and $\overline O_i\cap J^-(\overline O_j)\ne\emptyset$. Call the family **causally orderable** if this directed graph is acyclic. Its reflexive-transitive closure $\preceq$ is then a partial order. Intersecting closures would give a two-cycle. If two labels are incomparable there is no arrow in either direction, so their closures are strictly spacelike, written $\overline O_i\perp\overline O_j$. Spacelike regions may still be related by a path through other regions.

Take any linear extension $\pi$ of this order, earliest first. For a normal initial state $\omega(X)=\operatorname{Tr}(\varrho X)$, write $\mathcal J_i=\mathcal J_{O_i}$, $K_i=K_{O_i}$ and set
$$P_\omega(\Delta_1,\ldots,\Delta_n)
=\omega\!\left((\mathcal J_{\pi(1)}(\Delta_{\pi(1)})\circ\cdots\circ\mathcal J_{\pi(n)}(\Delta_{\pi(n)}))(\mathbf 1)\right). \tag{5}$$
The density is
$$p_\omega(q_1,\ldots,q_n)=\omega(L_\pi(q)^\dagger L_\pi(q)),\qquad
L_\pi(q)=K_{\pi(n)}(q_{\pi(n)})\cdots K_{\pi(1)}(q_{\pi(1)}). \tag{6}$$
Let $D_A$ denote the event $q_i\in\Delta_i$ for every $i\in A$, with the other outcomes integrated over $\mathbb R$. For disjoint $A,B$ and $P_\omega(D_A)>0$,
$$P_\omega(D_B\mid D_A)=\frac{P_\omega(D_{A\cup B})}{P_\omega(D_A)}. \tag{7}$$
For two successive events the first record gives the normal state
$$\omega_{\Delta_1}(X)=\frac{\omega(\mathcal J_1(\Delta_1)(X))}{\omega(\mathcal J_1(\Delta_1)(\mathbf 1))},\qquad
P_\omega(\Delta_2\mid\Delta_1)=\omega_{\Delta_1}(\mathcal J_2(\Delta_2)(\mathbf 1)).$$
Iterate this update for an observed prefix. Discarding a reading in the middle uses $\mathcal J_i(\mathbb R)$ and can disturb future statistics. Omitting the operation altogether uses the identity channel.

### 2.4 Theorem 1 and proof

**Theorem 1.** Under the assumptions of Sections 2.1–2.3 the following hold.

1. **Instrument and law.** $K_O(q)\in\mathcal R_g(O)$ is norm-continuous in $q$, with $\|K_O(q)\|\le(\pi\epsilon^2)^{-1/4}$. Equation (4) is a normal completely positive instrument with
   $$\mathcal J_O(\mathbb R)(X)=\int_{\mathbb R}|\widehat g_\epsilon(k)|^2 U_O(k)^\dagger X U_O(k)\,dk,\qquad \mathcal J_O(\mathbb R)(\mathbf 1)=\mathbf 1. \tag{8}$$
   Equations (5)–(6) give a Borel probability measure with continuous density.

2. **Calibration when moments exist.** Write $\varrho=\sum_\ell p_\ell|\psi_\ell\rangle\langle\psi_\ell|$ and $v(k)=\bigoplus_\ell\sqrt{p_\ell}\,U_O(k)\psi_\ell$. Suppose $v$ is $C^1$ in Hilbert norm and $\int e^{-\epsilon_0^2 k^2}\|v'(k)\|^2\,dk<\infty$ for some $\epsilon_0>0$. Put $m_1(k)=-i\langle v(k),v'(k)\rangle$ and $m_2(k)=\|v'(k)\|^2$. For $\epsilon\ge\epsilon_0$,
   $$\langle q\rangle_\omega=\int |\widehat g_\epsilon(k)|^2m_1(k)\,dk,\qquad
   \operatorname{Var}_\omega(q)=\frac{\epsilon^2}{2}+\int |\widehat g_\epsilon(k)|^2m_2(k)\,dk-\langle q\rangle_\omega^2. \tag{9}$$
   As $\epsilon\to\infty$ the mean tends to $m_1(0)$ and the variance in excess of $\epsilon^2/2$ tends to $m_2(0)-m_1(0)^2$. These are the first moment and variance in quadratic-form notation for $\mathcal O_O(0)=-iU_O(0)^\dagger\partial_k U_O(0)$ on the indicated vectors. Part 1 requires no differentiability.

3. **Order independence.** Spacelike event instruments commute, including their selective maps. The joint law, (7), and the state after a given set of successive selections of positive joint probability are independent of the compatible linear order of those operations.

4. **Marginals.** Integrating out a maximal event leaves the law of the remaining family unchanged. For $\overline O_1\perp\overline O_2$ a local unital intervention $\mathcal T_1$ fixes $\mathcal J_2(\Delta_2)(\mathbf 1)$. Here a local intervention is a normal unital completely positive map with Kraus operators in $\mathcal R_g(O_1)$.

5. **Sorkin causal transparency.** Put the intervention at position $a$ of a linear extension, with $\pi(a)=1$. Of the subsequent records, retain any subset whose regions are spacelike to $\overline O_1$. Set $\widetilde\Delta_j=\Delta_j$ there and $\widetilde\Delta_j=\mathbb R$ for every other subsequent event. Then
   $$Y=(\mathcal J_{\pi(a+1)}(\widetilde\Delta_{\pi(a+1)})\circ\cdots\circ\mathcal J_{\pi(n)}(\widetilde\Delta_{\pi(n)}))(\mathbf 1)
   \quad\Longrightarrow\quad \mathcal T_1(Y)=Y.$$
   This also gives equality of probabilities after applying any fixed earlier sequence of maps and the initial state. For a single intermediate event in $O$ with $O_1,O,O_2$ in that order, $\overline O_1\perp\overline O_2$, the effect is $Y=\mathcal J_O(\mathbb R)(\mathcal J_2(\Delta_2)(\mathbf 1))$. The result allows $O$ to meet both the future of $O_1$ and the past of $O_2$.

**Proof.** For part 1 integrate (3) on each vector. The integrand has an integrable norm bound, so $\|K_O(q)\|\le\|\widehat g_\epsilon\|_1/\sqrt{2\pi}=(\pi\epsilon^2)^{-1/4}$. Strong closure gives locality. The same bound with an extra factor $|e^{-ikq}-e^{-ikq'}|$ inside the integral gives norm continuity by dominated convergence. By vector-valued Plancherel, the map $D$ given by $(D\psi)(q)=K_O(q)\psi$ is an isometry into $L^2(\mathbb R)\otimes\mathcal H_g$. Thus (4) is $D^*(\mathbf 1_\Delta\otimes X)D$, proving normality, complete positivity and weak countable additivity. Plancherel with $X$ inserted gives (8). Iterating the isometries, or applying Tonelli to (6), gives unit mass and (5). Continuity follows from that of the Kraus operators.

For part 2 the vector $\widehat g_\epsilon v$ and its weak derivative are in $L^2$. Multiplication by $q$ in the outcome representation corresponds to $-i\partial_k$. The cross term in $\|(\widehat g_\epsilon v)'\|^2$ vanishes because $\|v(k)\|=1$ and the window is real. Using $\int\widehat g_\epsilon\widehat g_\epsilon'=0$ and $\int|\widehat g_\epsilon'|^2=\epsilon^2/2$ gives (9). The excess variance is nonnegative by Cauchy–Schwarz. The weights $|\widehat g_\epsilon|^2$ concentrate at zero. On $|k|\ge\delta>0$ their ratio to $e^{-\epsilon_0^2 k^2}$ is bounded by $(\epsilon/\sqrt\pi)e^{-(\epsilon^2-\epsilon_0^2)\delta^2}$, which tends to zero. Continuity near zero and $|m_1|^2\le m_2$ give both limits.

For part 3 the two local von Neumann algebras commute, so all Kraus operators of one commute with those of the other and their adjoints. Thus adjoining spacelike maps in either order gives the same integrand in (4) iterated twice. Any two linear extensions differ by adjacent swaps of incomparable labels. Indeed, move the first label of the desired order to the front of the other order. Each label it passes must be incomparable with it. Repeat on the remainder. The resulting operator identity implies the probability and conditional-state statements.

For part 4 choose an order placing the maximal event last. Its non-selective map acts on $\mathbf 1$ and drops out by (8). Further, if $Y\in\mathcal R_g(O_1)'$ then $\mathcal T_1(Y)=\sum_\alpha L_\alpha^\dagger Y L_\alpha=Y$ by $\sum L_\alpha^\dagger L_\alpha=\mathbf 1$. This applies to the spacelike effect in part 4.

**Part 5, one intermediate region.** We adapt [Simmons et al., arXiv:2511.21644v3, §III.2 and Appendix A, (81)–(85)](https://arxiv.org/html/2511.21644v3#A1). Their $(A,B,C)$ correspond to $(O_1,O,O_2)$ in the three-region case. At fixed $k$ their $(f_+,f_0,f_-)$ play the roles of $(F^+,G,F^-)$ in (1). The cancellation in (10) is the one in their (85). To iterate it we track a compact set $C$ localising the later effect, which can already include several retained records.

Say $Y$ is localised at $C$ if $Y\in\mathcal R_g(U)$ for **every** open $U\supset C$. Suppose $C\cap J(\overline O_1)=\emptyset$, $\overline O\cap J^-(\overline O_1)=\emptyset$, and $\overline O\cap J^+(C)=\emptyset$, where $J=J^+\cup J^-$. We show that $\mathcal J_O(\mathbb R)(Y)$ is localised at some compact $C'\subset C\cup\overline O$ still spacelike to $\overline O_1$. The empty-set case follows from (8) since $\mathcal R_g(\emptyset)=\mathbb C\mathbf 1$.

Choose open neighbourhoods $C\subset V\Subset W$ with $\overline W$ compact, disjoint from $J(\overline O_1)$ and from $J^-(\overline O)$. These excluded sets are closed by global hyperbolicity and compactness. Put $K=\operatorname{supp}\rho$ and
$$C'=C\cup\big(K\cap J^-(\overline W)\big).$$
It is compact. The new points avoid $J^-(\overline O_1)$ by the assumption on $O$ and $J^+(\overline O_1)$ by transitivity and the choice of $W$.

Choose $0\le\psi_1\le1$ smooth, compactly supported in the chronological past $I^-(W)$ and equal to one near $K\cap J^-(\overline V)$. This is possible because $J^-(\overline V)\subset I^-(W)$ by the push-up property. Similarly choose $0\le\psi_2\le1$ compactly supported in $I^-(W)$, equal to one near $\operatorname{supp}\psi_1\cup (K\cap J^-(\operatorname{supp}\psi_1))$. This latter set is compact and lies in $I^-(W)$. Split
$$F^+=k I_O((1-\psi_2)\rho),\quad G=k I_O((\psi_2-\psi_1)\rho),\quad F^-=k I_O(\psi_1\rho).$$
By construction $\operatorname{supp}F^+\cap J^-(\operatorname{supp}F^-)=\emptyset$. Both $F^++G$ and $G$ have support spacelike to $\overline V$, because they vanish near $K\cap J^-(\overline V)$ and $K$ misses $J^+(\overline V)$. Writing $S=\pi_g\circ S_g$, (1) and locality therefore give
$$U_O(k)^\dagger Y U_O(k)=S(G+F^-)^\dagger Y S(G+F^-). \tag{10}$$
The support of $G+F^-$ is in $K\cap I^-(W)\subset C'$. For each open $U'\supset C'$ the right side is in $\mathcal R_g(U')$, since $Y$ is localised at $C$. Weak closure and (8) give the desired support bound after averaging. A selective intermediate map can contain $U_O(k)^\dagger Y U_O(k')$ with $k\ne k'$, where the cancellation need not hold.

**Part 5, extension to a finite family.** Starting at $Y_{n+1}=\mathbf 1$, $C_{n+1}=\emptyset$, work backwards from $r=n$ to $a+1$. Maintain $Y_r=\mathcal J_{\pi(r)}(\widetilde\Delta_{\pi(r)})(Y_{r+1})$ localised at a compact $C_r\subseteq\bigcup_{s\ge r}\overline O_{\pi(s)}$ disjoint from $J(\overline O_1)$.

- For a retained outcome $j=\pi(r)$ take $C_r=C_{r+1}\cup\overline O_j$. This works by (4) and locality of $K_j(q)$.
- For a discarded outcome $j=\pi(r)$, $\overline O_j$ misses $J^-(\overline O_1)$ and $J^+(C_{r+1})$. Otherwise an arrow would run backwards in the chosen order. Apply the support bound with $C=C_{r+1}$ and $O=O_j$ to get $C_r=C'$.

Finally $Y=Y_{a+1}$ belongs to the algebra of an open neighbourhood of $C_{a+1}$ spacelike to $\overline O_1$. Thus $Y\in\mathcal R_g(O_1)'$ and part 4 gives $\mathcal T_1(Y)=Y$. This concerns local unital interventions. Comparing selected records can reveal spacelike correlations. $\square$

---

## 3. Continuum realisation for persistently coupled Klein–Gordon fields (Theorem 2)

### 3.1 Background, local variation and comparison

On $\mathbb R^{1,d-1}$ with $d\ge2$ take two real fields $\Phi=(\varphi,\psi)^T$, positive masses, and a constant $0<|g|<m_\varphi m_\psi$. The Lagrangian is
$$\mathcal L_g=\tfrac12\left((\partial\varphi)^2-m_\varphi^2\varphi^2+(\partial\psi)^2-m_\psi^2\psi^2\right)-g\varphi\psi. \tag{11}$$
Write $n=d-1$ and choose an orthogonal $R$ diagonalising
$$\mathcal M^2=\begin{pmatrix}m_\varphi^2&g\\g&m_\psi^2\end{pmatrix},\qquad
R^T\mathcal M^2 R=\mathcal M_d^2=\operatorname{diag}(M_+^2,M_-^2),\qquad
M_\pm^2=\tfrac12\left(m_\varphi^2+m_\psi^2\pm\sqrt{(m_\varphi^2-m_\psi^2)^2+4g^2}\right)>0.$$
The normal modes $\chi=R^T\Phi$ satisfy $P_g\chi=(\Box+\mathcal M_d^2)\chi=0$. This is a linear, exactly diagonalisable model. The original fields have mixed vacuum two-point distribution $g(W_{M_+}-W_{M_-})/(M_+^2-M_-^2)$, with $W_M$ the scalar vacuum two-point function. The rotation changes field coordinates and leaves the persistent dynamics in place.

Use the vacuum Fock space $(\mathcal H_g,\Omega_g)$ over $\mathcal H_1=L^2(\mathbb R^n,d^np/(2\pi)^n;\mathbb C^2)$. The positive frequency modes are
$$u_{p,a}(t,\mathbf x)=\frac{e^{-i\omega_{p,a} t+i\mathbf p\cdot\mathbf x}}{\sqrt{2\omega_{p,a}}}\,\mathbf e_a,
\qquad \omega_{p,a}=\sqrt{|\mathbf p|^2+M_a^2},\qquad a\in\{+,-\}.$$
Real test pairs and propagators are written in the same basis, rotating both back for $\varphi,\psi$. Put $W_g(f)=e^{i\Phi(f)}$ and $\mathcal R_g(U)=\{W_g(f): f\in C_c^\infty(U,\mathbb R^2)\}''$.

For a bounded double cone $O$ and real $\rho\in C_c^\infty(O)$ take $I_O=-g\int\rho\varphi\psi\,d^dx$. Adding $kI_O$ changes the wave operator to $P_g+kD$ with
$$D(x)=g\rho(x)S_\theta,\qquad S_\theta=R^T\sigma_x R,\qquad \sigma_x=\begin{pmatrix}0&1\\1&0\end{pmatrix}.$$
Write $\Delta_g^{R/A}$ for the retarded/advanced inverses of the background and $\Delta_{g,k}^{R/A}$ for those of the perturbed operator, where the second subscript denotes the variation parameter. The cones are the same for all real $k$. We distinguish the causal propagator $E_g=\Delta_g^R-\Delta_g^A$ from the commutator form
$$[\Phi(f),\Phi(h)]=i\sigma_g(f,h)\mathbf 1,\qquad
\sigma_g(f,h)=-\int f^T E_g h\,d^dx=2\operatorname{Im}\langle\Omega_g,\Phi(f)\Phi(h)\Omega_g\rangle.$$
The minus sign is for $P_g=\partial_t^2-\nabla^2+\mathcal M_d^2$ and the modes just specified. The Møller maps and scattering map relative to the coupled background are
$$r_k=1-\Delta_{g,k}^R kD,\qquad a_k=1-\Delta_{g,k}^A kD,\qquad
\vartheta_k=a_k^{-1}r_k=(1+\Delta_g^A kD)(1-\Delta_{g,k}^R kD). \tag{12}$$
Thus $\vartheta_k^T=(1-kD\Delta_{g,k}^A)(1+kD\Delta_g^R)$ on test pairs, as in [Graham and Rejzner, (4.10)–(4.11), (4.23)](https://arxiv.org/pdf/2612.11197v1#page=20) with a different background. In particular $r_k$ matches the incoming solution before the variation and $a_k$ matches the outgoing solution after it.

**Comparison with the single-field result.** Buchholz and Fredenhagen, [*Dynamical C\*-algebras and kinetic perturbations*, arXiv:2008.02034v4, §5](https://arxiv.org/pdf/2008.02034v4#page=10), already implement compactly supported quadratic perturbations of a scalar field on Fock space. They use Wald's boundedness and Hilbert–Schmidt results and Shale's criterion around (5.2)–(5.5), and localise the implementers by Haag duality in the paragraph after [(5.18)](https://arxiv.org/pdf/2008.02034v4#page=14). Their $T_P$ acts in $S(P)W(f)S(P)^{-1}$. With the order of conjugation in (13), $\vartheta_k^T$ is the matrix analogue of $T_P^{-1}$. For general perturbations of the background they explicitly presume Haag duality for the perturbed Weyl net. In the present model we need duality only for the two free massive normal modes of the coupled background, as explained in Section 3.3.

Here the constant off-diagonal mass belongs to the background, and the additional compact potential $kD$ can mix the normal modes. The model-specific steps are the uniform estimate below, continuity in $k$ in Hilbert–Schmidt norm for the mixing block and in the strong topology for the vacuum-normalised implementer, and application to the instrument (3). [Buchholz and Fredenhagen, Proposition 5.1 and §6](https://arxiv.org/pdf/2008.02034v4#page=15) distinguish implementation up to phase from choosing phases that satisfy causal factorisation. We make no assertion that our vacuum convention solves their simultaneous phase problem. For causality we will use the support of the Weyl adjoint action.

**Theorem 2.** For (11) and every double cone and profile as above, the following hold.

1. Write $\vartheta_k u_{q,b}=\sum_a\int [\alpha_k(p,a;q,b)u_{p,a}+\overline{\beta_k(p,a;q,b)}\,\overline{u_{p,a}}]d^np/(2\pi)^n$. Thus the upper blocks acting on positive and negative frequency coefficients are $(\alpha_k,\beta_k)$. The block $\beta_k$ is Hilbert–Schmidt for every real $k$ and continuous in this norm. The unitary $U_k=U_O^{\mathrm{can}}(k)$ specified by
   $$U_k^\dagger W_g(f) U_k=W_g(\vartheta_k^T f),\qquad
   \langle\Omega_g,U_k\Omega_g\rangle=c_k=\det(1+\beta_k^\dagger\beta_k)^{-1/4}>0 \tag{13}$$
   exists, is unique with this phase, and depends strongly continuously on $k$.
2. $U_k\in\mathcal R_g(O)$. In particular implementers in spacelike separated double cones commute.
3. With $U_O(k)=U_k$, (3)–(7) give instruments and probabilities satisfying Theorem 1 for finite causally orderable families of these double cones, with the moment hypotheses of Theorem 1(2) where applicable. In the coherent state $W_g(\xi)\Omega_g$ for a real test pair $\xi$, the classical mean field is $\Phi_{\rm cl}=E_g\xi$ in the original basis and
   $$\lim_{\epsilon\to\infty}\langle q\rangle_{\omega_\xi}
   =-g\int_O\rho(x)\varphi_{\rm cl}(x)\psi_{\rm cl}(x)\,d^dx.$$
   This calibration gives zero in the coupled vacuum.

### 3.2 Proof of Theorem 2(1)

**Bounded symplectic evolution.** Let $\operatorname{supp}\rho\subset(t_-,t_+)\times B_R$ and $H=(-\nabla^2+\mathcal M_d^2)^{1/2}$. On real Cauchy data $(u,v)$ the squared one-particle norm is
$$\tfrac12\big(\|H^{1/2}u\|_2^2+\|H^{-1/2}v\|_2^2\big).$$
Free evolution is isometric in this norm. The perturbation in the first-order evolution is $k$ times $(u,v)\mapsto(0,-D(t)u)$, of norm at most $\|D(t)\|_\infty/M_-$. In the interaction picture the $j$th time-ordered integral is therefore bounded by $(|k|C)^j/j!$, where $C=\int\|D(t)\|_\infty dt/M_-$. The same estimate applies to inverse evolution in reversed time. The series and its derivative converge in operator norm on compact $k$-intervals and give a bound $C_1 e^{C_1 |k|}$ for the maps and their first derivatives. Symmetry of $D$ conserves
$$\sigma(u,v)=\int_{t=t_0}(u^T\partial_t v-(\partial_t u)^T v)\,d^nx$$
for two solutions of the same equation. Thus the map from incoming to outgoing data is bounded, invertible and symplectic. This argument only uses finite time evolution, even for $k$ making the instantaneous mass matrix indefinite.

**Off-diagonal block.** The resolvent identity gives $\vartheta_k u=u-E_g kD r_k u$ and $\vartheta_k^{-1}u=u+E_g kD a_k u$. With the modes above, $\sigma(u_{p,a},\overline{u_{q,b}})=i(2\pi)^n\delta_{ab}\delta(\mathbf p-\mathbf q)$ and $\sigma(u_{p,a},-E_g f)=-\int u_{p,a}^T f\,d^dx$ by Green's identity. Suppressing mode labels inside integrals, we obtain
$$\overline{\beta_k(p,a;q,b)}
=i\int u_{p,a}^T kD r_k(u_{q,b})\,d^dx
=i\int u_{q,b}^T kD a_k(u_{p,a})\,d^dx. \tag{14}$$
The second formula follows by moving $\vartheta_k$ across $\sigma$ as $\vartheta_k^{-1}$. Equivalently these identities can first be paired with smooth wave packets. The sources in (14) are compactly supported.

Here is a bound including one $k$ derivative for use in the calibration. Set $N=n=d-1$, $\omega_q=\omega_{q,b}$, $\omega_p=\omega_{p,a}$. When $\omega_q\ge\omega_p$, write
$$r_k u_{q,b}=\frac{1}{\sqrt{2\omega_q}}\left(e^{-i\omega_q t+i\mathbf q\cdot\mathbf x}\sum_{j=0}^N\omega_q^{-j}b_j+w\right),\qquad b_0=\mathbf e_b.$$
Put $L_b=\Box+\mathcal M_d^2-M_b^2\mathbf 1+kD$. Acting on the oscillatory factor times an amplitude replaces $P_g+kD$ by $-2i\omega_q(\partial_t+\mathbf v\cdot\nabla)+L_b$, with $\mathbf v=\mathbf q/\omega_q$. Choose
$$2i(\partial_t+\mathbf v\cdot\nabla)b_j=L_b b_{j-1},\qquad 1\le j\le N,$$
with zero data before $t_-$. Each characteristic integral is over a bounded interval on the slab and $|\mathbf v|\le1$. Thus for $j\ge1$ the amplitudes are supported there inside $B_{R+j(t_+-t_-)}$, with every fixed spacetime derivative bounded by $C_j(1+|k|)^j$ uniformly in $\mathbf q$. This follows inductively by differentiating the integrals along straight characteristics. The amplitudes are polynomial in $k$ and the same bounds hold for their first $k$ derivatives.

The remainder has zero past data and solves
$$(P_g+kD)w=F=-\omega_q^{-N}e^{-i\omega_q t+i\mathbf q\cdot\mathbf x}L_b b_N.$$
For $\mathcal E=\tfrac12\int(|\partial_t w|^2+|\nabla w|^2+|w|^2)\,d^nx$, integration by parts gives $\mathcal E'\le C(1+|k|)\mathcal E+\|F(t)\|_2^2/2$. The same estimate holds for $\partial_k w$ with source $\partial_k F-Dw$, as follows also by taking difference quotients. Grönwall on the slab, absorbing fixed powers of $1+|k|$ in the exponential, yields
$$\|w\|_{L^2}+\|\partial_k w\|_{L^2}\le C e^{C|k|}\omega_q^{-N}.$$
The constants here and below may increase but are independent of the momenta and $k$.

In (14), integrate each smooth term $N$ times by parts in time against frequency $\omega_p+\omega_q$. There are no boundary terms because $D$ is smooth and compactly supported. The bounds, also after one $k$ derivative, are
$$\frac{C e^{C|k|}}{\sqrt{\omega_p\omega_q}}(\omega_p+\omega_q)^{-N}
\quad\text{and}\quad
\frac{C e^{C|k|}}{\sqrt{\omega_p\omega_q}}\omega_q^{-N}$$
for the smooth terms and the remainder respectively, the latter by Cauchy–Schwarz. For $\omega_p>\omega_q$ use the advanced formula in (14), integrating characteristics from the future and exchanging $p,q$. Since $\max(\omega_p,\omega_q)\ge\sqrt{\omega_p\omega_q}$, we have
$$|\beta_k(p,a;q,b)|^2+|\partial_k\beta_k(p,a;q,b)|^2
\le C e^{C|k|}\omega_p^{-d}\omega_q^{-d}.$$
Each momentum factor is integrable on $\mathbb R^{d-1}$ since $M_->0$. Continuous parameter dependence in the slab estimates and dominated convergence now give $C^1$ dependence of $\beta_k$ in Hilbert–Schmidt norm, with the norm and that of its derivative bounded by $C e^{C|k|}$.

**Choice of implementer and strong continuity.** Apply Shale's criterion and the positive-vacuum-overlap implementation formula, for example [Dereziński, arXiv:math-ph/0511030, Theorems 23–24](https://arxiv.org/pdf/math-ph/0511030#page=27). They give (13), where the determinant is Fredholm since $\beta_k^\dagger\beta_k$ is trace class. To spell out the convention, $U_k^\dagger a U_k=\alpha_k a+\beta_k a^\dagger$ for the annihilation column. With
$$Y_k=(\alpha_k^\dagger)^{-1},\qquad X_k=\beta_k(\overline{\alpha_k})^{-1},\qquad Z_k=-\beta_k^\dagger Y_k,$$
the normalised coherent-state kernel is
$$\langle\eta|U_k|\zeta\rangle
=c_k\exp\!\left[-\tfrac12\|\eta\|^2-\tfrac12\|\zeta\|^2+
\tfrac12\bar\eta^T X_k\bar\eta+\bar\eta^T Y_k\zeta+\tfrac12\zeta^T Z_k\zeta\right]. \tag{15}$$
For instance, in the unnormalised kernel, $a U_k=U_k(\alpha_k a+\beta_k a^\dagger)$ and its creation-operator counterpart give the logarithmic derivatives $X_k\bar\eta+Y_k\zeta$ and $Y_k^T\bar\eta+Z_k\zeta$. The value at zero fixes the scalar. The symplectic identities imply $\|\alpha_k^{-1}\|\le1$ and symmetry of $X_k,Z_k$. The block estimates give norm continuity of $Y_k$, Hilbert–Schmidt continuity of $X_k,Z_k$ and trace-norm continuity of $\beta_k^\dagger\beta_k$, hence continuity of $c_k$. Thus (15) is continuous. Totality of coherent vectors and unitarity give weak continuity on all vectors, and then strong continuity by expanding $\|(U_{k'}-U_k)\psi\|^2$.

### 3.3 Localisation and causal order

For $f$ supported in the open spacelike complement $O^\perp$, both $\Delta_g^R f$ and $\Delta_{g,k}^A f$ vanish on $\operatorname{supp}D$. Thus $\vartheta_k^T f=f$ and $U_k\in\mathcal R_g(O^\perp)'$. This is the localisation step from [Buchholz and Fredenhagen, §5](https://arxiv.org/pdf/2008.02034v4#page=14).

We give the dimension detail of the double-cone duality used to conclude $\mathcal R_g(O^\perp)'=\mathcal R_g(O)$. See also [Garbarz and Palau, arXiv:2108.01257v2, §5.2](https://arxiv.org/pdf/2108.01257v2#page=24) for the free scalar case in four spacetime dimensions. By Poincaré covariance take the double cone over a ball $B$ centred at the origin at $t=0$. For each massive mode the real one-particle space in Cauchy coordinates has topology $H^{1/2}(\mathbb R^n)\oplus H^{-1/2}(\mathbb R^n)$ by Section 3.2. The local real subspace from $E_g f$ for $f$ supported in $O$ is the closure of smooth data compactly supported in $B$. Likewise $O^\perp$ gives the closure for the open exterior of $\overline B$. Indeed, one inclusion is finite propagation. For the other, take the solution $u$ of such compact data and a smooth time cutoff $\lambda$ rising from zero to one in a sufficiently short interval about zero. Then $f=P_g(\lambda u)$ is supported in the required region and $E_g f=\lambda u-(\lambda-1)u=u$.

The symplectic complement of the exterior data consists exactly of data supported in $\overline B$, by testing each component against exterior test functions. Any such pair can be approximated in the indicated norms by smooth data compactly supported in $B$. First dilate its support inwards by a factor tending to one, then mollify within the resulting margin. Dilations near one and mollification converge strongly in both Sobolev norms, by density of Schwartz functions and uniform boundedness there. This works also for $n=1$. Taking the direct sum of the two mode spaces and applying the Weyl commutant theorem $\mathcal R(K)'=\mathcal R(K^{\perp_\sigma})$ for closed real subspaces ([Araki's duality as stated by Dereziński, Theorem 54(6)](https://arxiv.org/pdf/math-ph/0511030#page=65)) proves the claimed double-cone duality. Hence $U_k$ is local and spacelike implementers commute. This proves part 2.

For part 3 the isometry, order and marginal arguments of Theorem 1 apply directly. To recover the support bound of Theorem 1(5), let $C,V,W,C'$ be as in its proof with $K=\operatorname{supp}\rho$. If $\operatorname{supp}f\subset V$ then $D\Delta_g^R f=0$. Thus
$$\vartheta_k^T f=f-kD\Delta_{g,k}^A f,\qquad
\operatorname{supp}(\vartheta_k^T f)\subset\operatorname{supp} f\cup\big(K\cap J^-(\overline W)\big).$$
For any open $U'\supset C'$ shrink $V$ to $V\cap U'$ in this calculation. Equation (13) maps the Weyl generators from there into $\mathcal R_g(U')$ under $X\mapsto U_k^\dagger X U_k$. Normality extends the inclusion to the generated algebra. Therefore any effect localised at $C$ is carried into $\mathcal R_g(U')$, also after (8). The backward induction in Section 2.4 applies unchanged. This proof uses no identity relating the phases of implementers for different perturbations.

### 3.4 Calibration and the moment hypothesis

Strong continuity alone does not supply the moments. We verify the additional hypothesis of (9) for coherent vectors. Write $T_k$ for (12) on one-particle data and $D_{\rm W}(z)$ for the Weyl displacement with $|z\rangle=D_{\rm W}(z)\Omega_g$. In this convention $U_k D_{\rm W}(z)U_k^\dagger=D_{\rm W}(T_k z)$, equivalently (13) in solution coordinates. Here $T_k z=\alpha_k z+\beta_k\bar z$.

At fixed $k$ let $V_h$ be the implementer with positive vacuum overlap of $T_k^{-1}T_{k+h}$ and denote its upper off-diagonal block by $B_h$ (the block of the one-particle map). The block estimates give $B_0=0$, Hilbert–Schmidt differentiability and $\|\dot B_0\|_{\rm HS}\le C e^{C|k|}$, with a dot denoting $\partial_h$ at zero. The vacuum column of (15) gives, in Fock norm,
$$V_h\Omega_g=\Omega_g+\tfrac h2 a^\dagger\dot B_0 a^\dagger\Omega_g+o(h).$$
Indeed the vacuum coefficient is $1+O(h^2)$, the pair kernel is $h\dot B_0+o(h)$ in Hilbert–Schmidt norm and the $2j$-particle term for a pair kernel $X$ is bounded by $\sqrt{(2j)!}\,\|X\|_{\rm HS}^j/(2^j j!)$. The tail $j\ge2$ is $O(h^2)$ near zero.

There is a phase $\lambda_h$ with $U_{k+h}=\lambda_h U_k V_h$. For $F_h=\langle\Omega_g,U_k V_h\Omega_g\rangle$ we have $F_0=c_k>0$ and $\lambda_h=\overline{F_h}/|F_h|$. The vacuum row of (15) and the preceding pair expansion give
$$|\dot\lambda_0|\le |\dot F_0|/c_k
\le\tfrac12\|Z_k\|_{\rm HS}\|\dot B_0\|_{\rm HS}.$$
In particular the vacuum overlap cancels out of the bound. On $|z\rangle$, use $V_h|z\rangle=D_{\rm W}(T_k^{-1}T_{k+h}z)V_h\Omega_g$. The displacement is strongly continuous, and its vacuum vector is a smooth real function of its label by the coherent-state expansion. Differentiating this product at $h=0$ requires the derivative of the displacement only on the vacuum. All resulting terms depend continuously on $k$ by Section 3.2 and are bounded in norm by $C_z e^{C_z|k|}$. Thus $k\mapsto U_k|z\rangle$ is $C^1$ with square-integrable derivative against every Gaussian weight in (9).

Finally, at $k=0$ we have $\alpha_0=1$, $\beta_0=0$, $c'_0=0$. Projecting $-E_g D u_{q,b}$ on the two frequencies, as in (14), gives
$$\alpha'_0(p,a;q,b)=-i\int\bar u_{p,a}^T D u_{q,b}\,d^dx,\qquad
\beta'_0(p,a;q,b)=-i\int\bar u_{p,a}^T D \bar u_{q,b}\,d^dx.$$
With $X'_0=\beta'_0$, $Y'_0=\alpha'_0$ and $Z'_0=-\beta_0^{\prime\dagger}$, differentiating (15) on the diagonal yields
$$-i\left.\partial_k\langle z|U_k|z\rangle\right|_{0}
=-\tfrac12\int\chi_{\rm cl}^T D\chi_{\rm cl}\,d^dx
=-g\int\rho\varphi_{\rm cl}\psi_{\rm cl}\,d^dx.$$
Here $\chi_{\rm cl}$ is the mode sum with coefficients $z,\bar z$ and $\Phi_{\rm cl}=R\chi_{\rm cl}$. In particular, conjugating the fields by $W_g(\xi)$ with the stated commutator gives $\Phi_{\rm cl}=E_g\xi$. Equation (9) gives the claimed limit. This establishes the calibration for the chosen phase without attributing a sharp spectral value to a single reading. $\square$

---

## 4. Tests of naive exponential readings

For a self-adjoint $A$, replacing $U_O(k)$ in (3) by $e^{ikA}$ gives the Gaussian spectral instrument of $A$. Its non-selective map is
$$\mathcal E_A(X)=\frac{\epsilon}{\sqrt\pi}\int e^{-\epsilon^2 k^2}e^{-ikA}Xe^{ikA}\,dk.$$
Localisation alone does not give the cancellation in (10). The two tests below have different strengths. We write $\Gamma_g(f,h)=\operatorname{Re}\langle\Omega_g,\Phi(f)\Phi(h)\Omega_g\rangle$ for the covariance in this section, with field superscripts for its components, and use the sign of $\sigma_g$ from Section 3.1.

### 4.1 A product of two spacelike smearings

**Proposition 3.1.** Let $O_1,O,O_2$ be in an allowed order with $\overline O_1\perp\overline O_2$. Use real smearings $f_1,f_2$ in $O_1,O_2$ respectively. Inside $O$ choose $f,h$ with mutually spacelike supports, the first in $J^+(O_1)\cap O_2^\perp$ and the second in $J^-(O_2)\cap O_1^\perp$. Suppose
$$\gamma_1=\sigma_g^{\varphi\varphi}(f_1,f)\ne0,\qquad
\gamma_2=\sigma_g^{\psi\psi}(h,f_2)\ne0,\qquad \gamma=\gamma_1\gamma_2.$$
Then $M_g=\frac12\{\varphi(f),\psi(h)\}=\varphi(f)\psi(h)$ is defined by the joint spectral calculus of strongly commuting fields. Set $U_1=e^{is\varphi(f_1)}$, $B_2=e^{it\psi(f_2)}$. For $s,t\ne0$ and every finite $\epsilon>0$,
$$\frac{\omega_g(U_1^\dagger\mathcal E_{M_g}(B_2)U_1)}
{\omega_g(\mathcal E_{M_g}(B_2))}
=\exp\!\left(\frac{-s^2t^2\gamma^2-2ist\gamma B}{4A}\right), \tag{16}$$
where $A=\epsilon^2+\tfrac12 t^2\gamma_2^2 \Gamma_g^{\varphi\varphi}(f,f)>0$ and $B=t^2\gamma_2 \Gamma_g^{\psi\varphi}(f_2,f)$.

*Proof.* The field $\varphi(f)$ commutes strongly with $\psi(h)$ and $\psi(f_2)$. In its spectral representation, the Weyl relations therefore give
$$e^{-ikM_g}B_2e^{ikM_g}=\exp\!\left(it[\psi(f_2)+k\gamma_2\varphi(f)]\right).$$
Conjugation by $U_1$ as in (16) multiplies this by $e^{istk\gamma}$. Taking the vacuum expectation, the common factors cancel and the ratio is that of the two integrals of $e^{-Ak^2-Bk}$ with and without this phase. Completing the square gives (16). Its modulus is strictly below one and the denominator is real and positive. Thus even the bounded observable $\cos(t\psi(f_2))$ distinguishes the intervention. $\square$

### 4.2 A local quadratic density

**Proposition 3.2 (formal second-order test).** Write $I_j=-g\int\rho_j:\!\varphi\psi\!:_{\omega_g}\,d^dx$ for $j=x,y$ and $I=I_x+I_y$. Place the two profiles inside $O$ in $J^+(O_1)\cap O_2^\perp$ and $J^-(O_2)\cap O_1^\perp$, respectively, now allowing $y$ to precede $x$. The naive exponential can have a nonzero signalling term at order $\epsilon^{-2}$. This statement concerns the coefficient of a formal expansion on linear fields. We do not infer an all-strength channel result from it.

*Calculation.* Put $A_1=\varphi(f_1)$, $B_2=\varphi(f_2)$. The second-order term in $\mathcal E_I(B_2)$ is $-[I,[I,B_2]]/(4\epsilon^2)$ by the Gaussian second moment. Since $[I_x,B_2]=[I_y,A_1]=[A_1,B_2]=0$, the coefficient of $\epsilon^{-2}$ in
$\partial_s(e^{-is A_1}\mathcal E_I(B_2)e^{is A_1})|_{s=0}$ is $C/4$, with
$$\begin{aligned}
C&=i[A_1,[I_x,[I_y,B_2]]]\\
 &=-g^2\int d^dx\,d^dy\,\rho_x(x)\rho_y(y)
 \big[E_g(f_1,x)\,\sigma_x E_g(x,y)\sigma_x E_g(y,f_2)\big]_{11}.
\end{aligned}\tag{17}$$
Here $E_g(f_1,x)$ means the matrix kernel integrated against the scalar $f_1$ in its first argument, and similarly for $f_2$. Indeed $[I_j,\Phi(h)]=i\Phi(g\rho_j\sigma_x E_g h)$ in the original field basis. Applying this twice and using $[\Phi(f),\Phi(h)]=-i\int f^T E_g h$ gives the sign in (17).

In $1+1$ dimensions each normal-mode propagator is
$$E_M(t,z)=\tfrac12\operatorname{sgn}(t)\,\theta(t^2-z^2)\,J_0(M\sqrt{t^2-z^2})$$
on and inside the cone, with zero outside. This follows by applying $4\partial_{t-z}\partial_{t+z}+M^2$ to the retarded part, using the [Bessel series](https://dlmf.nist.gov/10.2.E2) and the jump at the cone. $J_0$ has [positive zeros](https://dlmf.nist.gov/10.21), and smearing can also cause cancellations. In particular, with the other three tests fixed, (17) is a real linear functional of $f_1$. For any two linearly independent tests in the allowed open set some nonzero linear combination gives zero. Hence the support conditions alone do not imply $C\ne0$.

For an explicit example take $m_\varphi=1$, $m_\psi=1.3$, $g=0.4$ and centre the four profiles at
$$(x_1,x,y,x_2)=((-1.5,-1.8),(0.9,-0.2),(-0.9,0.2),(1.5,2.0))$$
in $(t,z)$ coordinates. The three kernel factors have strictly timelike arguments. The sender and receiver, the sender and $y$, and $x$ and the receiver are strictly spacelike. In the point limit, for $s=t^2-z^2$ expand the matrix Bessel function as $\sum_{j\ge0}(-s\mathcal M^2/4)^j/(j!)^2$. Each $\|s\mathcal M^2/4\|_\infty<2$ in the maximum row-sum norm. Through $j=14$, the tail for each propagator is bounded by $2^{15}/[2(15!)^2(1-2/16^2)]$. The exact and truncated propagators have norm below $e^2/2<4$, so telescoping the product multiplies this error by at most $3g^2\cdot4^2$. Rational arithmetic in `certify_eq17_point` encloses the point value of $C$ strictly between $-0.000999$ and $-0.000998$. Continuity at the four centres ensures nonzero $C$ for sufficiently narrow smooth unit-integral bumps. Section 6.3 also evaluates finite-width profiles.

---

## 5. Directional mutual-force readings (Proposition 4)

The two equations of motion in (11) give local variables with a direction. For real tests in $O$ they are
$$F_{\psi\to\varphi}(f)=((\Box+m_\varphi^2)\varphi)(f)=-g\psi(f),\qquad
F_{\varphi\to\psi}(h)=((\Box+m_\psi^2)\psi)(h)=-g\varphi(h).$$
Thus each reading can equally be described through the response of one field or the source supplied by the other. Let $X_a=\Phi(\xi_a)$ be a finite list of these variables and $[X_a,X_b]=i\Omega_{ab}\mathbf 1$, with $\Omega_{ab}=\sigma_g(\xi_a,\xi_b)$. The unbounded fields are affiliated with the local algebra. We use their bounded Weyl operators.

Use a basis splitting off $\ker\Omega$ so that $\Omega=\Omega_s\oplus0$ with $\Omega_s$ invertible. Take a real positive definite width matrix $T=\widetilde\Sigma_s\oplus\widetilde\Sigma_{\rm cl}$ with $\widetilde\Sigma_s+i\Omega_s/2\ge0$, as in the Gaussian seed construction. In the chosen coordinates the instrument has the Fourier representation
$$K_O^{\rm MF}(q)=\int\frac{d^m k}{(2\pi)^{m/2}}\,w_T(k)e^{-ik^Tq}e^{ik^TX},
\qquad w_T(k)=\left(\frac{\det T}{\pi^m}\right)^{1/4}e^{-k^T T k/2}.$$
This fixes the labels $q$ in the coordinates of the measured variables. For a commuting block this is the positive Gaussian $(\det(\pi T))^{-1/4}\exp[-(X-q)^TT^{-1}(X-q)/2]$ using that block's $T$. In Darboux coordinates for the $2r$-dimensional nondegenerate block, let $\rho_G$ be the centred Gaussian state of covariance $\widetilde\Sigma_s$ and let $D_s(v)=e^{iv^T X_s}$. Weyl inversion of $\operatorname{Tr}(\rho_G D_s(k))=e^{-k^T\widetilde\Sigma_s k/2}$ gives this block of the Kraus operator as
$$\frac{D_s(-\Omega_s^{-1}q_s)\rho_G D_s(-\Omega_s^{-1}q_s)^\dagger}
{\sqrt{(2\pi)^r\operatorname{Tr}(\rho_G^2)}}.$$
The displacement argument ensures the phase $e^{-ik^Tq_s}$. The two blocks commute with one another. See [Weedbrook et al., §II.C](https://arxiv.org/pdf/1110.3234#page=9) for the Gaussian normal form, with vacuum covariance $I/2$ in our units. The Fourier form directly handles degeneracy and avoids a choice of complementary modes.

**Proposition 4.** The instrument is normalised and local. Write $\alpha_a=\sigma_g(\xi_a,\eta)$. Its non-selective action on a Weyl operator is
$$\mathcal E_O^{\rm MF}(W_g(\eta))=e^{-\alpha^T T^{-1}\alpha/4} W_g(\eta). \tag{18}$$
It therefore preserves each local algebra, even for a time-extended $O$. In particular a local unital intervention spacelike to the receiver cannot change the receiver's marginal through this non-selective map.

For the coupled vacuum with $S_{ab}=\frac12\omega_g(\{X_a,X_b\})$, the outcome is centred Gaussian of covariance
$$C_O=S+\Sigma,\qquad \Sigma=\tfrac12 T+\tfrac18\Omega^T T^{-1}\Omega.$$
Thus $\Sigma_{\rm cl}=\widetilde\Sigma_{\rm cl}/2$ and the symplectic eigenvalues of the other block are $\widetilde\nu_j/2+1/(8\widetilde\nu_j)$, by putting $\widetilde\Sigma_s$ in Williamson form. For two successive one-variable readings of $X_1,X_2$, of widths $\epsilon_1,\epsilon_2$ (each $T_i=\epsilon_i^2$), with $[X_1,X_2]=i\alpha_{12}\mathbf 1$, the joint covariance and conditional law are
$$C_{12}=\begin{pmatrix}
S_{11}+\epsilon_1^2/2&S_{12}\\
S_{12}&S_{22}+\epsilon_2^2/2+\alpha_{12}^2/(2\epsilon_1^2)
\end{pmatrix},\qquad
q_2\mid q_1\sim\mathcal N\!\left(\frac{S_{12}}{v_1}q_1,\ v_2-\frac{S_{12}^2}{v_1}\right),$$
where $v_1,v_2$ are the two diagonal entries. At spacelike separation $\alpha_{12}=0$ and either order gives the same law, even when $S_{12}\ne0$.

*Proof.* Plancherel as in (8) gives normalisation. In (18) the conjugation by $e^{ik^TX}$ multiplies $W_g(\eta)$ by $e^{ik^T\alpha}$. Its average under $|w_T|^2$ gives the stated damping. Normality then extends the algebra inclusion from Weyl generators to the von Neumann algebra. This calculation does not require the component of $X$ in $\ker\Omega$ to commute with $W_g(\eta)$.

For the selective law, Fourier transform (4) in $q$ with phase $e^{it^T q}$ and insert $W_g(\eta)$. Plancherel pairs the two Fourier arguments $u-t/2$ and $u+t/2$. Their windows multiply to $|w_T(u)|^2 e^{-t^T T t/4}$. With $\xi(t)=\sum t_a\xi_a$, the Weyl relations reduce the operator product to
$$e^{iu^T(\alpha+\Omega t/2)} W_g(\eta+\xi(t)).$$
The integral over $u$ contributes $\exp[-(\alpha+\Omega t/2)^T T^{-1}(\alpha+\Omega t/2)/4]$. Setting $\eta=0$ and taking the vacuum expectation gives $C_O$. For successive readings, the later transform on $\mathbf 1$ gives $e^{-\epsilon_2^2 t_2^2/4}e^{it_2 X_2}$. Inserting this into the earlier transform gives the additional factor $e^{-t_2^2\alpha_{12}^2/(4\epsilon_1^2)}$ along with the first window and the vacuum characteristic function of $t_1 X_1+t_2 X_2$. This gives $C_{12}$ and Gaussian conditioning yields the stated law. More generally (18) adds $\alpha^T T^{-1}\alpha/2$ to the variance of a later linear observable. At $g=0$ with fixed test functions and widths, all the force variables vanish, leaving only Gaussian noise. $\square$

---

## 6. Numerical checks

Run the following command from the folder containing [verify_relational_qft.py](verify_relational_qft.py). It uses Python 3, NumPy and SciPy and regenerates [verification_data.json](verification_data.json). The reported values use Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3. Residuals at the level of floating-point roundoff can vary.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 verify_relational_qft.py
```

The checks concern concrete states and parameters. The finite-family argument is in Section 2.4 and the continuum bounds are in Section 3.

### 6.1 Coherent kernels

`test_bargmann_vs_fock` compares (15) and kernel compositions with matrix exponentiation for two modes, truncated to 14 number states per mode. The absolute deviations for a single unitary, a two-operator overlap and a four-operator overlap are $2.11\times10^{-12}$, $1.79\times10^{-8}$ and $3.41\times10^{-7}$ respectively. The kernel product for $U_1^\dagger U_2^\dagger U_2 U_1$ reproduces the coherent overlap to $4.67\times10^{-16}$.

### 6.2 Mass mixing on a symplectic lattice

`run_suite_1b_bogoliubov` uses a periodic spatial lattice with $\Delta t=\Delta x=h$, $m_\varphi=1$, $m_\psi=1.2$, $g=0.35$. The step $\Phi^{n+1}=K^n\Phi^n-\Phi^{n-1}$ has symmetric nearest-neighbour blocks $I_2-h^2(M_j^n+M_{j+1}^n)/4$ with $M_j^n=\mathcal M^2+kg\rho_j^n\sigma_x$. It is symplectic on $(\Phi^n,-\Phi^{n-1})$ and propagates at most one site per step. A varied site affects both adjacent bonds. Accordingly the discrete action used for calibration is
$$I_{\rm lat}=-gh^2\sum_{n,j}\frac{\rho_j^n+\rho_{j+1}^n}{2}\,
\frac{\varphi_j^n\psi_{j+1}^n+\varphi_{j+1}^n\psi_j^n}{2}.$$

At $(N_x,N_t,h)=(24,14,0.25)$ the symplecticity residual at $k=0.8$ is $4.03\times10^{-15}$. The coherent-state means at $\epsilon=2,10$ are $0.08158150,0.08157398$, compared with $I_{\rm lat}=0.08157367$. The vacuum mean at $\epsilon=10$ is $-8.23\times10^{-13}$. At $\epsilon=1.5$ a 19-node Gauss–Hermite Fourier calculation on 641 output points in $[-8,8]$ gives mass $1.00000014$ and minimum density $8.63\times10^{-10}$. At $g=0$, $\epsilon=2$ the numerical mean is zero and the variance residual from $2$ is $-1.07\times10^{-6}$, using a central difference of step $10^{-4}$. The exact zero-coupling law is given in Section 2.2.

**Dependence on the modulation.** For $k=0.8$ we compare $k+\delta$ with $k$ on this same lattice. The vector distances use $\sqrt{2-2\operatorname{Re}\langle v,U_k^\dagger U_{k+\delta}v\rangle}$, which retains the phase information in (15). These are checks on two vectors. Strong continuity in the continuum follows from the estimates in Section 3.2.

| $\delta$ | Hilbert–Schmidt distance of the two $\beta$ blocks | Vacuum distance | Coherent distance |
|---:|---:|---:|---:|
| 0.125 | 0.00790873 | 0.00559388 | 0.01529278 |
| 0.0625 | 0.00395295 | 0.00279591 | 0.00764458 |
| 0.03125 | 0.00197613 | 0.00139769 | 0.00382181 |
| 0.015625 | 0.00098798 | 0.00069878 | 0.00191078 |

**Order tests.** The spacelike scattering matrices have maximum commutator entry $2.22\times10^{-16}$. Swapping the two operations in a sampled four-unitary overlap changes it by $9.77\times10^{-15}$ for spacelike profiles and $4.26\times10^{-4}$ for timelike profiles. These are integrands for the probability rule. A fixed timelike perturbation $U_1(1)$ shifts the second generator mean by $8.14\times10^{-4}$ compared with $U_1(0)$.

For sender $(1,2)$, receiver $(10,16)$ and intermediate perturbations at $(2,10),(9,10)$ of amplitude 3, the indices are (time, site). Across $k=0.2,0.5,1,-0.8$ the maximum symplectic pairing of the sender with the transformed receiver is $2.39\times10^{-15}$ for $U_k^\dagger W U_k$ and $8.74\times10^{-5}$ for the reversed conjugation. The corresponding absolute changes of the real vacuum expectation after averaging with $\epsilon=0.8$ are $7.11\times10^{-31}$ and $4.05\times10^{-9}$ (11 Gauss–Hermite nodes).

**Grid refinement.** Fix length 6 and duration 2, use the midpoint profile $b(t/0.7)b(x/0.7)$ centred in that box, with $b(u)=\exp(1-1/(1-u^2))$ for $|u|<1$ and zero elsewhere. Initial fields are $0.8\cos(2\pi x/6)$ and $0.7\cos(2\pi x/6+0.3)$ with zero centred time difference. The last column compares the coherent generator mean obtained by central differences of (15) at zero (step $10^{-5}$) with the discrete action at the *same* resolution.

| $N_x$ | $N_t$ | $h$ | Squared Hilbert–Schmidt norm of $\beta_{0.5}$ | $I_{\rm lat}$ | Absolute difference |
|---:|---:|---:|---:|---:|---:|
| 18 | 6 | 0.3333 | 0.001592 | −0.025961 | $6.29\times10^{-11}$ |
| 24 | 8 | 0.2500 | 0.001669 | −0.019818 | $1.16\times10^{-11}$ |
| 30 | 10 | 0.2000 | 0.001696 | −0.022217 | $1.88\times10^{-11}$ |
| 36 | 12 | 0.1667 | 0.001685 | −0.021010 | $2.08\times10^{-10}$ |
| 48 | 16 | 0.1250 | 0.001701 | −0.021118 | $2.15\times10^{-10}$ |
| 60 | 20 | 0.1000 | 0.001706 | −0.020859 | $6.68\times10^{-10}$ |

The action varies non-monotonically as the compact profile is resolved. The small same-grid residuals do not bound the discretisation error.

### 6.3 Smeared fields in 1+1 dimensions

`run_suite_1a_continuum` uses $m_\varphi=1$, $m_\psi=1.3$, $g=0.4$. Diagonalising the mass matrix gives $M_-=0.903754$ and $M_+=1.368659$. The spacetime profiles are translates of $b(t/r)b(x/r)/r^2$ with $r=0.12$ and the bump in Section 6.2. The Wightman integral uses a midpoint momentum grid on $[-P_{\max},P_{\max}]$ and 512 midpoint nodes for each one-dimensional bump transform.

At $P_{\max}=100$ the maximum absolute entrywise differences in the **field** Wightman matrix relative to $N_p=2048$ are $1.43\times10^{-2}$, $2.23\times10^{-6}$ and $5.47\times10^{-13}$ at $N_p=256,512,1024$. Holding the spacing $200/2048$ fixed, increasing the cutoff from 100 to 200 and then 400 changes the matrix by $2.80\times10^{-9}$ and $2.27\times10^{-12}$ respectively. These are successive differences, without a bound on the remaining tail.

For the **forces**, multiply this field matrix at $(P_{\max},N_p)=(100,2048)$ by $g^2$. At $O_1,O_2,O_3$ use centres $(-1.5,-1.8),(1.5,2.0),(1.5,-1.8)$. The smallest eigenvalue of $S+i\Omega/2$ for the eight smearings in the script is $0.07819$. The maximum spacelike commutator magnitude between $O_1$ and $O_2$ is $1.17\times10^{-11}$. The mixed timelike force commutator magnitude between $O_1$ and $O_3$ is $0.01543$. With $T=0.25 I$ for the two readings at $O_1$, the factors from (18) for the $-g\psi$ channels at $O_2,O_3$ are $1.000000$ and $0.996340$. The $O_3$ reading variance rises from $0.278413$ to $0.285746$. For two successive scalar readings at $O_1,O_3$ of widths $0.6,0.7$, a 41-node per axis Gauss–Hermite check of the joint density in the first variable and characteristic function in the second agrees with Proposition 4 to $1.11\times10^{-16}$ at $q_1=0.35$, frequency $0.8$.

**Proposition 3.1.** Use sender and receiver centres $(-0.5,-1.6),(-0.5,1.6)$ and intermediate centres $(0.6,-1.4),(-1.6,1.4)$. The full rectangles have minimum spacelike margin $0.12$ and minimum timelike margin $0.42$ for the required pairs, after subtracting $4r$ from the respective centre gaps. Take $O$ to be the union of two mutually spacelike open double cones, each enclosing one intermediate rectangle. Radii just above $2r$ in the norm $|t|+|z|$ preserve these strict separations. The two timelike commutators divided by $i$ are $0.776119$ and $0.601894$. Their direct spacetime Bessel integrals differ from the momentum calculation by at most $2.39\times10^{-11}$. For $\epsilon=0.5$ and $s=t=1$, (16) gives $0.883453+0.001703i$, a relative change of $0.116547$ in the real part. The 61-node Gaussian integral agrees with the formula to $2.22\times10^{-16}$ using the same input covariances.

**Proposition 3.2.** At the centres of Section 4.2 the point limit gives $C=-9.980360\times10^{-4}$ in (17), hence $C/4=-2.495090\times10^{-4}$ multiplying $\epsilon^{-2}$. For smooth profiles of radius $0.12$, here normalised separately to unit integral, tensor Gauss–Legendre quadrature with 12, 20, 32 and 40 nodes per axis gives $10^3 C$ of $-1.01580048,-1.01580570,-1.01580605,-1.01580605$. The smeared coefficient is about $-2.539515\times10^{-4}$. The rational bound in Section 4.2 concerns the point limit only.

### 6.4 A finite circuit with two spins per site

`run_suite_2_nonlinear_circuit` uses five sites with two spins each (dimension 1024), alternating nearest-neighbour gates on an open chain and a fixed initial-state seed of 10420. The on-site fields $\varphi,\psi$ are Pauli $X$ on the two factors. Each gate uses hopping $0.55$ and the on-site potential
$$V=0.45\varphi\psi+0.35(\varphi+0.3 I)^2(\psi-0.2 I)^2.$$
Because $\varphi^2=\psi^2=I$, the shifted product reduces to $(1.09 I+0.6\varphi)(1.04 I-0.4\psi)$. The circuit tests the causal ordering of local operations in discrete time. It provides no continuum construction of a quartic interaction. Causal reachability follows the actual gates, with coordinates (layer, site). Both tests use the sender unitary $e^{-i(0.9\varphi+0.5H_0)}$ with $H_0=Z\otimes I+I\otimes Z$ in terms of Pauli $Z$.

**One intermediate region.** Take sender $(0,0)$, receiver $(2,4)$ and two kicks at $y=(0,4)$ and $x=(5,1)$, with $U(k)=e^{-ikV_x}e^{-ikV_y}$ and $\epsilon=0.7$. Use the receiver effect $B_2=(I+0.5\psi+0.3\varphi\psi)/2$. For the average of $U(k)^\dagger B_2 U(k)$, the change in the receiver's expectation under the sender intervention is $1.11\times10^{-16}$. For the reversed conjugation it is $9.774607\times10^{-6}$. These values use a sum over the local spectral projections, integrating phases of frequency difference $\delta$ by $e^{-\delta^2/(4\epsilon^2)}$. The largest expectation errors of Gauss–Hermite quadrature relative to that sum are $7.05\times10^{-9}$, $3.33\times10^{-16}$ and $6.66\times10^{-16}$ at 9, 17 and 25 nodes. For the naive single exponential of the sum of kicks, the magnitude of the change in the $\epsilon^{-2}$ coefficient is $3.62\times10^{-5}$. The order test for spacelike unitaries on the input vector gives a residual of $7.62\times10^{-16}$. At $\epsilon=1$ the Fourier density on $[-10,10]$ using 65 frequency nodes gives mass $1.00000000$ and minimum $-6.70\times10^{-18}$ within roundoff.

**Two discarded readings and two retained records.** The five-event check uses the product term $v\varphi\psi$ with $v=0.366$ from the reduction above. All widths are $0.5$. The sender is at $(0,4)$, the two intermediate regions are
$$B_1=((0,2),(1,3),(2,3)),\qquad B_2=((1,2),(2,2),(3,2)),$$
and the receivers are $C=(3,0)$ and $D=(3,1)$. The script checks that all inter-region arrows respect this order and that the sender and both receivers are pairwise spacelike. Each intermediate reading uses the same $k$ for its three time-ordered kicks. Since $(\varphi\psi)^2=I$, each conjugation has only the harmonics $e^{2ijvk}$ for $|j|\le3$. Seven Fourier samples suffice to average them with weights determined by the Gaussian moments $e^{-j^2v^2/\epsilon^2}$. At either receiver the spectral values $\pm1$ of $\varphi\psi$ give Gaussian means $\mp v$ for $U(k)=e^{-ikv\varphi\psi}$. Integrating the density over $q>0$ gives the effect $(I-\operatorname{erf}(v/\epsilon)\varphi\psi)/2$.

With both intermediate outcomes discarded, the probabilities of the receiver signs $(++,+-,-+,--)$ are $(0.2553785,0.2634573,0.2466070,0.2345573)$ up to rounding. Thus $P(q_D>0\mid q_C>0)=0.492215$. The largest change of a bin under the sender's intervention is $5.55\times10^{-17}$ and the change in this conditional probability is $1.11\times10^{-16}$. Removing the last two kicks of each triple, which drop out of the later effect by the support argument, gives a maximum bin difference of $7.22\times10^{-16}$. Reversing the two intermediate conjugations raises the sender-induced change to $1.75\times10^{-4}$. Omitting the intermediate operations entirely changes a bin by as much as $0.003275$. Swapping the two receiver effects on the evolved vectors gives a maximum norm difference of $4.14\times10^{-17}$. The comparison with omitted operations shows why (7) integrates over unobserved outcomes of readings actually performed.

---

## 7. Scope and remaining questions

The three requested ingredients are the smeared interaction reading (2)–(4) or the directional forces in Section 5, the probabilities (5)–(7), and the causal-order argument in Sections 2.4 and 3.3. The explicit continuum construction is for a linear mass-mixed pair in its coupled vacuum representation, allowing arbitrary normal input states. The positive-overlap phase fixes a particular instrument. The theory by itself has not selected a unique instrument or specified when such events occur.

For general non-derivative mutual actions, Theorem 1 assumes an admissible dynamical algebra and a representation with the indicated strong continuity. Constructing suitable nonlinear continuum representations, particularly in $d\ge3$, remains outside this result. The argument also leaves open changes to the characteristic cones, gauge-invariant generalisations, overlapping or causally cyclic families, and identifications of records across incompatible perspectives.
