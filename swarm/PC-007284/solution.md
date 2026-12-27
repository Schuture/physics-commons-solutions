# Decoupling criteria and feedback realizability in nonlinear Markovian quantum systems (PC-007284)

## Executive summary

[Yamamoto (2014)](https://arxiv.org/abs/1406.6466) found no-creation results for measurement feedback (MF) and positive coherent feedback (CF) examples in linear systems. For **finite-level plants** the analogy is partial. The result depends on the actuation channel and on which output is tested. In particular, the Type-1 no-creation result for backaction evasion (BAE) by input modulation requires that the **entire feedback record** be unchanged by the specified input whenever the tested output is unchanged. Reading $Y_h$ alone meets that requirement. Creation using an additional responsive measurement remains open.

The table summarizes the results for $2\le d<\infty$. DFS denotes a strict input-output decoherence-free subsystem with logical dimension $r\ge2$. QND denotes a visible quantum nondemolition variable. The homodyne results use the measured quadrature and its conjugate input. The coherent constructions allow joint plant-controller observables. Different goals may use different settings. To test **creation**, first exclude the property in open loop by §2 (or the general displacement test in §3), then apply the corresponding attainability test.

| Feedback and actuation | DFS | QND | BAE |
| --- | --- | --- | --- |
| Strictly causal input modulation, $D_K=0$ (Thm. 2) | No creation for plant observables | No creation of strict QND for plant observables | Type-1 no creation of evasion for feedback from $Y_h$ alone or with auxiliary records unaffected by $W_g$ in the closed loop. Creation using responsive extra records remains open. Type-2 no creation for smooth controllers tested against both $W_1$ and $P_2$. |
| Instantaneous single-port Wiseman-Milburn homodyne feedback, arbitrary $F,H_c$ (Thm. 3) | Iff some $M_H(\theta)$ has a repeated eigenvalue | Iff $L$ is non-scalar | Iff $L$ is non-scalar |
| Same, qubit with $H_c=0$ (Thm. 3) | Iff $L$ is normal | Always for non-normal $L$, including nonzero trace. For non-scalar normal $L$, iff $[H,L_0]=0$. No signal for scalar $L$. | Same as measured QND |
| Type-1 coherent feedback (Thm. 4) | Two controller copies give $r=2$ | A $(d+1)$-level controller gives linear visibility | No creation of plant-visible BAE with one port, finite controller and scalar closed-loop scattering |
| Type-2 coherent feedback (Thm. 5) | Construction for equal couplings | Qubit examples | Examples and a necessary normality test for finite controllers with scalar scattering |

For example, a damped qubit with $L=\sqrt\gamma\,\sigma_-$, $\gamma>0$, and arbitrary Hamiltonian lacks all three properties in open loop. Direct homodyne Hamiltonian feedback creates measured QND and BAE even without constant compensation. It cannot give a strict IO-DFS. With the port held fixed, Type-1 coherent feedback supplies a joint logical qubit or a joint visible QND variable, subject to the BAE obstruction in the table.

These statements concern the input-output definitions below. In particular, invariance of a Schrödinger-picture subspace can allow coupling **into** the subspace from its complement. The corresponding logical observables can still be driven by noise. This distinction explains the difference from the $\lceil d/2\rceil$ subspace bound in [Ticozzi and Viola, Thm. 5](https://arxiv.org/pdf/0705.1372).

---

## 1. Setup, Conventions, and Exact Definitions

Consider a Markovian open quantum system (plant) on a Hilbert space $\mathcal{H}_P$ (primarily finite-dimensional, $\mathcal{H}_P = \mathbb{C}^d$, $2 \le d < \infty$) coupled to $n_w \ge 1$ travelling bosonic input fields $A_1, \dots, A_{n_w}$ with scattering matrix $S = I_{n_w}$, Hamiltonian $H = H^\dagger$, and coupling operators $L_1, \dots, L_{n_w}$ ($\hbar = 1$). The Hudson-Parthasarathy (HP) unitary $U(t)$ satisfies

$$
dU = \Bigl[-\bigl(iH + \tfrac{1}{2}\textstyle\sum_{j=1}^{n_w} L_j^\dagger L_j\bigr)\,dt + \textstyle\sum_{j=1}^{n_w}\bigl(L_j\,dA_j^\dagger - L_j^\dagger\,dA_j\bigr)\Bigr]U, \qquad U(0) = I.
$$

In the Heisenberg picture, any system operator $O(t) = U^\dagger(t)(O \otimes I_{\mathcal{F}})U(t)$ obeys the quantum stochastic differential equation (QSDE)

$$
dO = \mathcal{L}(O)\,dt + \sum_{j=1}^{n_w}\bigl([L_j^\dagger, O]\,dA_j + [O, L_j]\,dA_j^\dagger\bigr), \qquad \mathcal{L}(O) = i[H, O] + \frac{1}{2}\sum_{j=1}^{n_w}\bigl(L_j^\dagger[O, L_j] + [L_j^\dagger, O]L_j\bigr).
$$

(For general unitary scattering $S$ acting on $\mathcal{H}_{\mathrm{sys}} \otimes \mathbb{C}^{n_w}$, the exact QSDE is $dO = \mathcal{L}(O)\,dt + \mathrm{Tr}((S^\dagger O S - O)\,d\Lambda^\top) + [L^\dagger, O] S\,dA + dA^\dagger S^\dagger [O, L]$, and $dA_{\mathrm{out}} = L\,dt + S\,dA$, as in [Dong, Liang and Zhang, Eq. (3)](https://arxiv.org/pdf/2604.24243).)

Define real input and output quadratures $W = (W_1^\top, W_2^\top)^\top$ and $Y = (Y_1^\top, Y_2^\top)^\top$ via

$$
dW_{1,j} = dA_j + dA_j^\dagger, \qquad dW_{2,j} = -i(dA_j - dA_j^\dagger), \qquad dW\,dW^\top = \Omega\,dt, \quad \Omega = \begin{pmatrix} I_{n_w} & i I_{n_w} \\ -i I_{n_w} & I_{n_w} \end{pmatrix}.
$$

Writing $L_j = \frac{1}{2}(L_{1,j} + i L_{2,j})$ with Hermitian $L_{1,j} = L_j + L_j^\dagger$ and $L_{2,j} = -i(L_j - L_j^\dagger)$ (equivalently $L_j = L_{H,j} + i L_{A,j}$ with $L_{H,j} = \frac{1}{2}L_{1,j}$, $L_{A,j} = \frac{1}{2}L_{2,j}$), the QSDE and input-output relation read

$$
dO = \mathcal{L}(O)\,dt + \sum_{j=1}^{n_w}\Bigl(-\tfrac{i}{2}[L_{2,j}, O]\,dW_{1,j} + \tfrac{i}{2}[L_{1,j}, O]\,dW_{2,j}\Bigr),
$$

$$
dY_{1,j} = L_{1,j}\,dt + dW_{1,j}, \qquad dY_{2,j} = L_{2,j}\,dt + dW_{2,j}.
$$

For finite $d$ expand in a basis $X=(\lambda_1,\ldots,\lambda_s)^\top$ of traceless Hermitian matrices with $\mathrm{Tr}(\lambda_a\lambda_b)=2\delta_{ab}$, $s=d^2-1$. This gives the bilinear form of [Gu, Zhang and Petersen, Eq. (11)](https://arxiv.org/pdf/2610.30616), allowing trace parts in the couplings,

$$
dX=(A_0+A X)\,dt+\sum_{\mu=1}^{2n_w}B_\mu X\,dW_\mu,\qquad
dY=(C X+c_0)\,dt+dW .
$$

The matrices are real. In particular $B_{1,j}X=-\tfrac i2[L_{2,j},X]$, $B_{2,j}X=\tfrac i2[L_{1,j},X]$, and $C_{a,j} X$ is the traceless part of $L_{a,j}$. We keep the **full** $L_j$ in the generator. Equivalently, if $L_j=\ell_{0,j}I+N_j$ with $\mathrm{Tr}(N_j)=0$, using $N_j$ in the dissipator requires adding $(\ell_{0,j} N_j^\dagger-\ell_{0,j}^* N_j)/(2i)$ to $H$ for each $j$. The output retains its constant drift $c_0$.

Write $J=\begin{pmatrix}0&I\\-I&0\end{pmatrix}$. For a real unit column $h$, let $L_h=\sum_{a,j}h_{a,j}L_{a,j}$, $C_h=h^\top C$, $Y_h=h^\top Y$. Its conjugate input direction is $-Jh$ (an overall sign has no effect on evasion). For a single port $h=(\cos\theta,\sin\theta)^\top$ we use

$$
M=e^{-i\theta} L=M_H+iM_A,\quad
L_\theta=2M_H,\quad L_{\theta+\pi/2}=2M_A,\quad
dY_\theta=L_\theta(t)\,dt+dW_\theta .
$$

Here $M_H=(M+M^\dagger)/2$, $M_A=(M-M^\dagger)/(2i)$. Angles are understood modulo $\pi$ with corresponding sign changes of readout and feedback. Our Pauli convention is $\sigma_-=(\sigma_x-i\sigma_y)/2=|1\rangle\langle0|$ and $\sigma_+=\sigma_-^\dagger$.

### Tests used in this solution

- **Input decoupling** requires that an observable's entire Heisenberg evolution be independent of the fields. In the autonomous finite-level QSDE this means that the drift orbit lies in the common kernel of the noise coefficients. Vanishing of the instantaneous noise coefficient of a single observable is insufficient if its drift subsequently carries noise.
- The **noise algebra** is $\mathcal A_{\rm noise}=\operatorname{Alg}^*(I,\{\operatorname{ad}_H^k(L_j),\operatorname{ad}_H^k(L_j^\dagger)\}_{1\le j\le n_w,\ k\ge0})$, with $j$ ranging over the ports and $\operatorname{ad}_H(B)=[H,B]$. It suffices to take $0\le k\le d^2-1$ by Cayley-Hamilton.
- A **strict IO-DFS** is a nonzero real subspace of $\mathrm{Herm}_0(d)$ of input-decoupled observables $O$ for which the initial-state perturbation $\rho_0\mapsto\rho_0+\epsilon O$ leaves every output-field correlation unchanged for every field input state. Use small physical perturbations of a full-rank $\rho_0$. We include bounded field tests, equivalently all Weyl characteristic functions, to avoid moment-domain assumptions. In the **linear-output** test, invisibility means $\mathrm{Tr}(O L_j)=0$ for all $j$. Section 2 relates the strict test to the logical Hilbert-space dimension $r$. The real dimension of an observable subspace need not equal $r$.
- A **QND variable** is a nonzero traceless Hermitian input-decoupled $O$ with $[O(t),O(s)]=0$ for all $t,s$, visible in a specified output. Strict visibility means some output correlation for some input state detects the perturbation along $O$. Linear visibility means $\mathrm{Tr}(O L_h)\ne0$ for a signal $L_h$. The full-output test in Proposition 1 allows all ports. The single-port homodyne design in §4 tests the actual measured record.
- For **BAE**, compare the output as an operator process for the same initial data before and after every deterministic displacement $dW\mapsto dW+g f(t)\,dt$ along a unit column $g$. It suffices here to work on finite time intervals with piecewise smooth $f$. Require zero direct feedthrough ($h^\top g=0$ for identity scattering) and no system-mediated response. For several input directions apply this test columnwise. Jointly measured output rows, stacked in a matrix $R$, must obey $RJR^\top=0$. A **nontrivial** output must carry information about the initial plant state. In a coherent loop vary that state with the controller preparation held fixed.
- Write $B_g=\sum_\mu g_\mu B_\mu$. The reachable subspace $\mathcal R_g$ is the real span of the columns of $w B_g$ over all finite words $w$ in $A,B_1,\ldots,B_{2n_w}$, including the empty word. For several input directions sum the subspaces. Thus $C_h\mathcal R_g=0$ means $C_h w B_g=0$ for every word $w$. The space $\mathcal R_g$ is the smallest subspace containing $\mathrm{im}\, B_g$ invariant under the letters. It can be computed by adjoining images under the letters until the rank stops increasing. [Gu, Zhang and Petersen, Thm. 6](https://arxiv.org/pdf/2610.30616) give a sufficient condition using this space. The arguments below treat the stated operator-displacement test.

We compare QSDEs on a common field space. Equal adapted processes have equal HP stochastic coefficients and drift. For these equations the coefficients can also be separated by taking matrix elements between exponential vectors with arbitrary amplitudes on the next time interval. The coefficients of the amplitudes, their conjugates and the constant term then vanish separately. We use right limits for continuous coefficients at the initial time.

---

## 2. Open-loop characterization and comparison with Ticozzi and Viola (2008)

### Proposition 1 (Open-loop IO-DFS and QND)

Write $\mathcal A=\mathcal A_{\rm noise}$. In a unitary block basis the finite-dimensional algebra and its commutant are

$$
\mathcal A=\bigoplus_{k=1}^K I_{r_k}\otimes M_{m_k}(\mathbb C),\qquad
\mathcal A'=\bigoplus_{k=1}^K M_{r_k}(\mathbb C)\otimes I_{m_k},
\qquad \sum_k r_km_k=d .
$$

Let $D=\bigoplus_k\mathrm{Herm}_0(r_k)\otimes I_{m_k}$ and let $Z_0$ consist of the real block scalars $\bigoplus_k z_k I_{r_k m_k}$ with $\sum_k r_k m_k z_k=0$.

1. The traceless input-decoupled observables form $D\oplus Z_0$. The Hamiltonian splits as $H=H_S+H_F$, $H_S\in\mathcal A'$, $H_F\in\mathcal A$.
2. The maximal strict IO-DFS is $D$, of real dimension $\sum_k(r_k^2-1)$. It is nonzero iff $\mathcal A'$ is non-Abelian, equivalently some $r_k\ge2$.
3. The maximal linear-output IO-DFS is $D\oplus(Z_0\cap\{L_j,L_j^\dagger\}_j^\perp)$. For a qubit this equals $D$.
4. A strict QND variable for the full-output test exists iff $Z_0\ne0$, equivalently $K\ge2$. Each element of $Z_0$ is static.
5. For a given Schrödinger noiseless subsystem $(\mathcal H_S\otimes\mathcal H_F)\oplus\mathcal H_R$, $\dim\mathcal H_S=r\ge2$, the full traceless logical algebra extended by zero on the remainder gives a strict IO-DFS iff the subsystem is reducing for the couplings. In that case

   $$
   L_j=(I_r\otimes L_{j,F})\oplus L_{j,R},\qquad
   H=(H_S\otimes I_m+I_r\otimes H_F)\oplus H_R .
   $$

**Proof.** (1) For an input-independent observable $O$, vanishing of the stochastic coefficients forces $[O,L_j]=[O,L_j^\dagger]=0$. The dissipators then vanish and the remaining derivative is the evolution of $i[H,O]$. This derivative must itself be input-independent. Iterating gives commutation of the entire Hamiltonian orbit with the couplings and their adjoints. Equivalently $O$ commutes with $e^{-iHt}L_j e^{iHt}$ and its adjoint for all $t$. Taylor expansion gives $O\in\mathcal A'$. The converse follows by the same orbit calculation.

Conjugation by $e^{iHt}$ preserves $\mathcal A$ by construction and fixes its minimal central projections, since it moves them continuously within a finite set. In each block $i[H,\cdot]$ restricts to an inner derivation of the matrix factor. Taking its implementing Hermitian matrices in $\mathcal A$ gives $H_F$, leaving $H_S=H-H_F\in\mathcal A'$. Thus

$$
U(t)=(e^{-iH_St}\otimes I_{\mathcal F})\,U_F(t),\qquad
U_F(t)\in\mathcal A\otimes\mathcal B(\mathcal F).
$$

(2) Every output-field test has system coefficients in $\mathcal A$ by this factorization. These pair to zero with $D$, block by block. For the converse let $\mathcal S$ be the complex span of system matrices whose expectations give multi-time output correlations with piecewise constant coherent drives. We show $\mathcal S=\mathcal A$. The span is closed because it is finite dimensional.

The empty test gives $I\in\mathcal S$. Prepending a vacuum interval of length $\delta$ and inserting one output increment before a later test with matrix $B\in\mathcal S$ gives, after division by $\delta$ and taking $\delta\downarrow0$,

$$
L_j^\dagger B+B L_j,\qquad i(L_j^\dagger B-B L_j)
$$

for the two quadratures. These follow by the HP product rule. For example the first increment contributes $(L_j+L_j^\dagger)B$ from the signal and $[B,L_j]$ from the noise cross term. Thus $L_j^\dagger B,B L_j\in\mathcal S$. These vacuum moment tests can also be taken by differentiating bounded quadrature characteristic functions on disjoint intervals.

Prepending a free interval with coherent amplitude $\beta$ and differentiating its duration at zero gives

$$
\mathcal L_\beta(B)=\mathcal L(B)+\sum_j\big(\beta_j[L_j^\dagger,B]+\beta_j^*[B,L_j]\big)\in\mathcal S .
$$

Subtract the zero-drive case and vary one amplitude through $1,i$. This gives both commutators and hence left and right multiplication by each $L_j,L_j^\dagger$. Subtracting the dissipators from $\mathcal L$ now gives $[H,\mathcal S]\subseteq\mathcal S$. Whenever $G$ preserves $\mathcal S$ by left and right multiplication, so does $[H,G]$, by $[H,G]B=[H,GB]-G[H,B]$ and the right-hand analogue. Induction gives all generators of $\mathcal A$ and their products, proving equality. A nonzero central component $O_Z$ of $O\in D\oplus Z_0$ is therefore detected, since $\mathrm{Tr}(O O_Z)=\mathrm{Tr}(O_Z^2)>0$.

(3) The trace pairing with any coupling vanishes on $D$. For $d=2$ the only case with $Z_0\ne0$ has two scalar blocks of size one. Some coupling distinguishes them, so its pairing with any nonzero element of $Z_0$ is nonzero. For $d=3$, $H=0$, $L=\mathrm{diag}(1,-1,0)$, the observable $O=\mathrm{diag}(1,1,-2)$ has $\mathrm{Tr}(OL)=0$ but $\mathrm{Tr}(OL^2)=2$. The second moment of $Y_1(t)=2Lt+W_1(t)$ detects it.

(4) Visibility requires a nonzero central component by (2). Conversely $[H,Z_0]=0$ by (1), so any nonzero member of $Z_0$ is static and visible. In fact a finite-level input-decoupled observable commuting with itself at different times is static. Differentiating the self-commutator at zero gives $[O,[H,O]]=0$, and the trace identity below gives $[H,O]=0$.

(5) [Ticozzi and Viola, Cor. 3, Eq. (22)](https://arxiv.org/pdf/0705.1372) allow

$$
L_j=\begin{pmatrix} I_r\otimes L_{j,F}&P_j\\0&L_{j,R}\end{pmatrix}.
$$

For $O=(O_S\otimes I_m)\oplus0$ the upper-right block of $[O,L_j]$ is $(O_S\otimes I_m)P_j$. This vanishes for every traceless Hermitian $O_S$ only if $P_j=0$, since such matrices include an invertible one for $r\ge2$. Then the noiseless-subsystem Hamiltonian condition makes $H$ block diagonal with the stated tensor sum. Conversely these block forms keep the logical observables input-decoupled and traceless on a factor on which every output acts as the identity. $\square$

### Theorem 1 (Single-channel BAE and the measured signal)

For a finite-level plant with one port, $Y_\theta$ is BAE against $W_{\theta+\pi/2}$ iff

$$
[L,L^\dagger]=0,\qquad [H,L_\theta]=0.
$$

Equivalently the signal $L_\theta$ is static. If it is non-scalar, its traceless part is a linearly visible QND observable. A scalar signal gives trivial BAE.

More generally a single row $Y_h$ evades its own conjugate $W_g$, $g=-Jh$, iff

$$
[L_h,H]=[L_h,L_j]=[L_h,L_j^\dagger]=0\qquad\text{for every port }j.
$$

**Proof.** For Hermitian finite matrices $D,E$, cyclicity gives

$$
\|[D,E]\|_F^2=\mathrm{Tr}\big(E[D,[D,E]]\big).
$$

Thus $[D,[D,E]]=0$ implies $[D,E]=0$.

Suppose $Y_h$ is unaffected. Shift the input by $g f(t)\,dt$ with $f(0)=1$ and let $\Delta X$ denote the difference. Then $C_h\Delta X=0$. Since $B_g X=\tfrac i2[L_h,X]$, $C_h B_g=0$. Comparing the stochastic and drift coefficients of $C_h\Delta X$ gives $C_h B_\mu\Delta X=0$ for every $\mu$ and $C_h A\Delta X=0$. The initial drift of $\Delta X$ is $B_g X(0)$. Hence

$$
C_h B_\mu B_g=0,\qquad C_h A B_g=0,
$$

using linear independence of the entries of $X(0)$.

The first identities say $[L_h,[L_h,L_{a,j}]]=0$ for both quadratures of each port. The trace identity therefore implies $[L_h,L_j]=[L_h,L_j^\dagger]=0$. Now the dissipator on $L_h$ vanishes, so the second identity gives $[L_h,[H,L_h]]=0$ and the same trace argument gives $[H,L_h]=0$. For one port commutation of the two rotated signals is equivalent to normality of $L$.

Conversely these commutators give $dL_h=0$, so $dY_h=L_h(0)\,dt+h^\top dW$ and $h^\top g=0$. In particular $C_h A=C_h B_\mu=0$ for all $\mu$ and $C_h\mathcal R_g=0$. $\square$

The own-conjugate assumption matters. An output on one qubit can evade the input of an independent second qubit even when the first has non-normal coupling. Finite dimension also matters. A scalar nonzero commutator of unbounded quadratures can have a zero double commutator.

---

## 3. Model (a1) — strictly causal input-field modulation

Here the controller displaces the input fields by classical signals $u(t)\in\mathbb R^{2n_w}$, giving

$$
dX = \Bigl(A_0 + A X + \sum_{\mu=1}^{2n_w} u_\mu(t) B_\mu X\Bigr)\,dt + \sum_{\mu=1}^{2n_w} B_\mu X\,dW_\mu, \qquad dY = C X\,dt + c_0\,dt + u(t)\,dt + dW.
$$

The classical controller takes a commuting record $y=M Y^{\mathrm{out}}$ ($MJM^\top=0$). A model is $dx_K=f_K(x_K)\,dt+g_K(x_K)\,dy$, $u=h_K(x_K)$ with $x_K(0)$ deterministic and independent of $\rho_0$. We use well-posed, strictly causal loops ($D_K=0$) with unique adapted solutions, the same controller initialization in each comparison and the usual nondemolition relation between the past record and current plant. We assume the projected equations used in (3) are well posed with common auxiliary inputs. The displacement $\int u\,dt$ has finite variation. The signal $u$ itself can be stochastic. For strict full-output invisibility in (1)–(2) we take the controlled HP dilation with predictable Weyl displacements specified in the proof. For the measured history in such a dilation see [Gough, Prop. 6](https://arxiv.org/pdf/1701.06355).

In **Type-1**, the tested output is $Y_h=h^\top Y$ and (3) below restricts what may be used for feedback. In **Type-2**, feedback uses $y=M Y_1^{\mathrm{out}}$ and evaluation is on $z=M_1 Y_2^{\mathrm{out}}$, with shot noise $Q_2=M_1 W_2$ and back-action noise $P_2=M_2 W_2$. Here the subscripts 1 and 2 in Type-2 denote port groups. We take $M_2=M_1J_2$, where $J_2$ is the quadrature commutation matrix $J$ restricted to the second group, and normalize the independent measurement rows to be orthonormal.

In both cases use jointly measurable readouts. In particular, for a tested row $h^\top$ and feedback rows $M$ this requires $MJh=0$. The displayed differential for $Y$ specifies the selected output increments at the plant, including the known displacements. In the language of [Yamamoto, §§IV–V](https://arxiv.org/pdf/1406.6466), the Type-1 test on the **entire** measured vector asks for every row of $y$ to be unaffected at once. Testing one component of a larger record leaves the other rows unconstrained.

### Theorem 2 (Strictly causal input-field modulation under specified record assumptions)

Consider a finite-level plant $(I_{n_w},\{L_j\},H)$ with the strictly causal, well-posed dynamics just specified. In (1)–(2) we test plant observables against the full set of output ports. In (3)–(4) we test evasion at fixed input and output directions.

1. **Type-1 and Type-2 IO-DFS.** A closed-loop strict or linear-output IO-DFS of plant observables is already an open-loop IO-DFS under the corresponding test.
2. **Type-1 and Type-2 strict QND.** A plant observable that is a closed-loop strict QND variable is already an open-loop strict QND variable.
3. **Type-1 BAE with an unaffected feedback record.** Let $h^\top g=0$. Suppose $y=T Y_h$ for a fixed column $T$, or $y=(T Y_h,y_{\rm aux})$ with all auxiliary records unchanged by every $W_g$ displacement in the closed loop. For this class, $Y_h$ is BAE with respect to $W_g$ in closed loop iff $C_h\mathcal R_g=0$ in open loop. In particular, for a single port with the tested homodyne record $Y_\theta$ as the only readout, the condition is $[L,L^\dagger]=[H,L_\theta]=0$. The no-creation implication for evasion needs only that invariance of $Y_h$ entail invariance of **every** record driving $u$. It does not apply to an additional output that can respond to $W_g$ independently of $Y_h$.
4. **Type-2 BAE with smooth controllers.** Use the $C^\infty$ Itô controller above, measuring port group 1 and testing $z=M_1Y_2^{\mathrm{out}}$ against **both** $W_1$ and the conjugates $P_2=M_2W_2$ of the tested rows. There is no creation of BAE. The required open-loop condition is

   $$
   C_{2,M_1}\mathcal R_{1,M}=C_{2,M_1}\mathcal R_{1,\perp}=C_{2,M_1}\mathcal R_{2,M_2}=0,
   $$

   where $C_{2,M_1}$ stacks the tested signal rows. Use the reachable spaces of §1 for the rows of $M$ on group 1, their Euclidean orthogonal complement on that group and the rows of $M_2$ on group 2, respectively. This covers all directions of $W_1$. When this condition holds, a fixed controller preserves BAE iff its modulation in the tested directions is unchanged by those perturbations. The zero modulation is one such choice.

**Proof.**

**(1)–(2) Plant observables.** For $O=v^\top X$ independent of the inputs, vanishing of the stochastic coefficients gives $v^\top B_\mu=0$ for all $\mu$. Thus the entire modulation term on $O$ vanishes too. As in Proposition 1, its derivative, the evolved $i[H,O]$, must itself be input-independent. Iteration gives $O\in\mathcal A_{\rm noise}'$ and exactly the original Hamiltonian orbit. Hence modulation cannot produce a new input-decoupled or self-commuting orbit. Linear invisibility forces $\mathrm{Tr}(O L_j)=0$ already at $0^+$, since the initial displacement is independent of the plant.

For strict invisibility, the initial signal alone would be insufficient. We use the full-field test of §1. The factorization in Proposition 1 persists for the modulated plant, since the controller in the input picture acts through field displacements and has no direct plant Hamiltonian. Its output algebra therefore still has system coefficients in $\mathcal A_{\rm noise}$. In particular an open-loop invisible $O\in D$ cannot become strictly visible. This proves (2).

For the reverse invisibility implication in (1), use the controlled HP implementation of a causal displacement. We spell out the field assumption here. On a finite horizon $T$ take the full output algebra $\mathfrak F_v=U_v(T)^\dagger(I\otimes\mathcal B(\mathcal F_{[0,T]}))U_v(T)$, including the measured history. Here $U_v$ denotes the modulated evolution and $U_0$ the free plant. We assume the predictable Weyl displacements admit strong product approximation by simple controls, including for the relative evolution below. In that product the simple controls approximate the actual feedback signal in the filtration of the actual measured history. This assumption on the dilation is used for the strict full-output statement, separately from the tests on selected homodyne records in (3)–(4).

Let $E_O(B)=\mathrm{Tr}_P((O\otimes I)B)$. Closed-loop invisibility for all field inputs means $E_O(B)=0$ for $B\in\mathfrak F_v$. Then $E_O((I\otimes A)B(I\otimes A'))=0$ for arbitrary field operators $A,A'$. The relative unitary $V=U_v(T)^\dagger U_0(T)$ is a strong limit of unitaries of the form

$$
V_n=\sum_k B_k(I\otimes A_k),\qquad B_k\in\mathfrak F_v .
$$

To see this, write a step of the modulated evolution as the common plant step after a Weyl displacement. In $U_v^\dagger U_0$ the two plant steps cancel, leaving the inverse displacement on the new slice controlled by the **past measured output**. Equivalently, in HP notation the step factors give $(I+dD)^\dagger (I+dG_P)^\dagger(I+dG_P)=(I+dD)^\dagger$, where $dD$ generates the displacement and $dG_P$ the plant. Thus the left multiplier on $V(t)$ is $U_v(t)^\dagger(I+dD)^\dagger U_v(t)$. The fresh field increment commutes with $U_v(t)$, while conjugating the control takes it into the past record algebra, contained in $\mathfrak F_v$ by nondemolition. Approximate this multiplier using simple controls from that fixed history. Each step is then a sum of past record projections times input Weyl operators on the new slice. In the product with later steps on the left, each input Weyl operator moves to the right past all earlier projections by adaptedness. This gives the displayed form, then the assumed limit.

For every $B\in\mathfrak F_v$ it follows that $E_O(V_n^\dagger B V_n)=0$, since $B_k^\dagger B B_l\in\mathfrak F_v$. Passing to matrix elements in the limit gives $E_O(V^\dagger B V)=0$. But $V^\dagger\mathfrak F_v V$ is precisely the open-loop output algebra. Proposition 1 therefore gives $O\in D$. This uses the full output and arbitrary field inputs. In particular, a change in first-moment visibility alone would not decide strict QND or DFS.

**(3) Type-1 BAE.** Take a unit direction $g$ and compare the original and shifted loops driven by the same input, with $dW\mapsto dW+g f(t)\,dt$ and the same initial conditions. Write $\Delta X=X_f-X$, and likewise for outputs and controls. A nonzero $h^\top g$ would already give a response at $0^+$ for $f(0)=1$, since the initial plant and control are the same. For $h^\top g=0$, subtraction gives

$$
\begin{aligned}
d\Delta Y_h &= (C_h\Delta X+h^\top\Delta u)\,dt,\\
d\Delta X &= \left(A\Delta X+\sum_\mu B_\mu\big(u_\mu\Delta X+\Delta u_\mu X_f\big)
                   +f B_g X_f\right)dt
             +\sum_\mu B_\mu\Delta X\,dW_\mu .
\end{aligned}
$$

The order of factors matters. In particular there is no need to commute a control with the plant of the other loop. These are finite differences, so this argument needs no derivative of the controller with respect to a pulse.

*Necessity.* If $Y_h$ is unaffected, the record hypothesis in (3) gives $\Delta y=0$. With the same controller initialization the entire control is then unchanged, $\Delta u=0$. Consequently $C_h\Delta X=0$ for all times by continuity. Fix a continuous drive with $f(0)=1$. Suppose $C_h w\Delta X(t)=0$ for all $t$ for some word $w$. Uniqueness of the HP stochastic coefficients gives $C_h wB_\mu\Delta X=0$ for every $\mu$. These identities remove the terms proportional to $u_\mu$ from the drift. The remaining drift is

$$
C_h w A\Delta X(t)+f(t)C_h wB_g X_f(t)=0.
$$

At $0^+$, $\Delta X(0)=0$ and the components of $X_f(0)=X(0)$ form a basis of traceless Hermitian matrices. Hence $C_h wB_g=0$ as a row identity. The drift now gives $C_h wA\Delta X=0$ for all $t$. Starting from the empty word proves $C_h\mathcal R_g=0$. The same argument applies with $u=0$ in open loop.

*Sufficiency.* Stack a basis of the rows $C_h w$ into a matrix $P$. Then $PA=\widehat A P$, $PB_\mu=\widehat B_\mu P$, and $C_h=\widehat C P$. If $C_h\mathcal R_g=0$, then $PB_g=0$. Thus the equations for $PX$ and $Y_h$ contain no $f$ and involve the plant only through $PX$. In particular, writing $\xi=PX$, the closed variables satisfy

$$
\begin{aligned}
d\xi &=\left(PA_0+\widehat A\xi+\sum_\mu u_\mu\widehat B_\mu\xi\right)dt+
          \sum_\mu\widehat B_\mu\xi\,dW_\mu,\\
dY_h &= (\widehat C\xi+h^\top c_0+h^\top u)\,dt+h^\top dW .
\end{aligned}
$$

For a controller reading $y=T Y_h$, these equations close together with that controller. Uniqueness for this well-posed subsystem gives identical $PX,Y_h,y,u$ for both drives. This proves sufficiency without first assuming that $Y_h$ is unaffected. With additional records known to be unchanged for every drive, those histories are common inputs to the same argument. In particular, if the whole record is independently known to be unaffected, $\Delta u=0$ and the projected difference equation is homogeneous. Taking $u=0$ gives open-loop sufficiency as well.

This is a statement about evasion at the given $h,g$. With $Y_h$ alone feeding the controller, a signal is plant-visible iff $C_h\ne0$. When $C_h=0$ the record and controller equations omit the plant altogether. When $C_h\ne0$ the initial output drift already detects a plant perturbation, since $u(0)$ is fixed. With auxiliary records, an invariant signal from another port could be relayed to a previously blind target. The equivalence in (3) concerns the dependence on $W_g$ alone.

*Why the restriction matters.* Consider two qubits with $H=0$, $L_1=\sigma_z\otimes I$, $L_2=I\otimes\sigma_z$. Test the amplitude $Y_h=Y_{1,1}$ against the phase $W_g=W_{2,2}$ of the second port. Read $Y_h$ and $Y_{2,2}$, with $dz=dY_{2,2}$, $dx=z\,dt$, $x(0)=z(0)=0$. Both $L_j$ are static. A unit phase drive on $[0,1]$ gives $\Delta z=t$ and $\Delta x=t^2/2$ there. Modulating only the first port's phase by $u_{2,1}=x$ gives $\Delta Y_h=0$ despite the changed control. Modulating its amplitude instead by $u_{1,1}=x$ gives $\Delta Y_h=t^3/6$, even though the open-loop response vanishes. Thus a controller with responsive auxiliary records need not preserve existing BAE. Whether it can **create** BAE when the open-loop response is nonzero remains open.

Even $Mg=0$ only removes direct feedthrough. For instance, change the second coupling above to $I\otimes\sigma_-$, read both amplitudes and use $dz=dY_{1,2}$ in the filter. The phase drive of port 2 has zero direct coefficient in that record. But the second amplitude has $C_{1,2}B_{1,2}B_{2,2}X=I\otimes\sigma_y\ne0$, so it responds through the plant. Phase modulation of port 1 still leaves the first amplitude unchanged. The direct and system-mediated examples are checked in §6.1.

**(4) Type-2 BAE.** Here the feedback record can change. The extra structure is that the excluded inputs include the conjugate of each tested quadrature, in a port separate from the controller's measurements. We compare the Itô coefficients of the output drift and their initial responses, keeping the controller terms.

Extend $M$ by zero on port group 2, so $y=MY$. Choose one tested row $h^\top$ supported on group 2 and set $g=-Jh$, its conjugate. Then $Mg=0$ and $B_g X=\tfrac i2[L_h,X]$. In particular $C_h B_g=0$. Write $x=x_K$, $u=h_K(x)$, $b(x)=h^\top h_K(x)$, $C_y=MC$ and $G_b(x)=Db(x)\,g_K(x)$. For orthonormal rows of $M$ put

$$
\mathcal D_K b=Db\,f_K+\tfrac12\sum_a D^2 b[g_{K,a},g_{K,a}] ,
$$

where $g_{K,a}$ are the columns of $g_K$. An invertible rescaling of the record can be absorbed into $g_K$.

Perturb $dW$ by $g f(t)\,dt$ with $f(0)=1$. At $0^+$ the only change in the state dynamics is the extra plant drift $B_g X(0)$, since $Mg=0$. Thus if an expression $r(x)X+q(x)I$ with smooth coefficients agrees as a process before and after the perturbation, then

$$
r(x(0)) B_g X(0)=0,\qquad\text{hence}\qquad r(x(0)) B_g=0.
$$

Indeed, compare the initial Itô drifts. Initial values, diffusion coefficients, quadratic variations and the initial controller drift all agree. This argument does not require equal controls at later times.

If $Y_h$ is unaffected, $T=C_h X+b(x)I$ is unchanged as a process. Its diffusion coefficients $U_\mu$ and drift $V$ are

$$
\begin{aligned}
U_\mu &= C_h B_\mu X+G_b(x) M e_\mu ,\\
V &= C_h A_0+C_h A X+\sum_\mu u_\mu C_h B_\mu X+
       \mathcal D_K b(x)+G_b(x)(C_y X+M c_0+M u).
\end{aligned}
$$

We suppress identity factors. These are the same functions of the respective states in both loops, since the explicit drive terms are killed by $C_h B_g=Mg=0$. The HP coefficient identities imply that each $U_\mu$ and $V$ agrees between the loops. Apply the preceding drift comparison to each $U_\mu$. This gives $C_h B_\mu B_g=0$ for all $\mu$. The double-commutator argument in Theorem 1 now yields $[L_h,L_j]=[L_h,L_j^\dagger]=0$ for every coupling. Thus $C_h B_\mu=0$ for every $\mu$ and $C_y B_g=0$ as well.

Apply the same comparison to $V$. The only surviving row is

$$
\left(C_h A + G_b(x(0))C_y\right)B_g = C_h A B_g=0 .
$$

Theorem 1 gives $[H,L_h]=0$. Consequently $L_h$ is static even in the modulated dynamics. This proves the open-loop condition, row by row. Conversely, the open-loop condition includes evasion of each row's own conjugate, so Theorem 1 again makes each $L_h$ static. Then $dY_h=L_h(0)\,dt+h^\top dW+b(x)\,dt$, and evasion of all the excluded inputs is equivalent to invariance of $b(x)$ under those inputs. In particular, setting the modulation in the tested directions to zero suffices. This is an existence and no-creation test. We do not assume that an arbitrary smooth filter preserves BAE. $\square$

**Scope of the modulation argument.** A controller with direct feedthrough $D_K\ne0$ can change the stochastic coefficients themselves and falls outside Theorem 2. Even in the strictly causal setting, matching only the leading drift would miss constraints. For $L_1=2\sigma_+$, $L_2=\sigma_x$ and $H=\sigma_z$, write $C_{Q2}$ for the amplitude row of port 2 and $B_{Q1},B_{P1}$ for the amplitude and phase noise matrices of port 1. In the Pauli basis the script (§7a) finds

$$
C_{Q2} A B_{P1}=(0,0,8),\qquad C_{Q2} B_{Q1}=(0,0,-4),
\qquad C_{Q2}B_{Q1}B_{P1}=(0,-8,0).
$$

The first two rows sum to zero with weights 1 and 2, but the noise word in the third row survives.

---

## 4. Model (a2) — Wiseman-Milburn direct Markovian feedback

### 4.1 Homodyne detection and a feedback Hamiltonian

Fix one measured port and an ideal detector. In the instantaneous model the plant interaction is followed by the feedback kick generated by $F\,dY_\theta$, with $F=F^\dagger$. A convenient HP dilation uses the series product $(1,-iF,0)\triangleleft (1,M,H)$ in the rotated frame. The feedback pass leaves the measured quadrature invariant. This gives the generator of [Ticozzi and Viola, Eq. (37)](https://arxiv.org/pdf/0705.1372). Including an optional constant Hamiltonian $H_c$ and returning to the original field phase gives

$$
\begin{aligned}
S_{\rm cl}&=1,\qquad L_{\rm cl}=e^{i\theta}(M-iF)=e^{i\theta}(M_H+iK),\\
H_{\rm cl}&=H+H_c+\tfrac12(FM+M^\dagger F)\\
 &=H_0+H_c-\tfrac12\{K,M_H\}+\tfrac i2[M_A,K],\\
K&=M_A-F,\qquad H_0=H+\tfrac12\{M_A,M_H\}.
\end{aligned}
$$

Here $K$ can be any Hermitian matrix. The signal $e^{-i\theta}L_{\rm cl}+e^{i\theta}L_{\rm cl}^\dagger=2M_H$ is fixed at that angle. With several independent homodyne ports the same formulas apply to each measured coupling, unmeasured couplings are unchanged, and the increments $(F_jM_j+M_j^\dagger F_j)/2$ add to $H+H_c$. The single-qubit generator identity, including trace parts, is checked in §1a of the verifier.

### Theorem 3 (Realizability in the ideal instantaneous homodyne model)

For single-port QND and BAE, visibility is tested in the **measured output** $Y_\theta$. For strict DFS we use the full output of the effective HP model. Each existence statement allows a separate choice of angle and feedback. In testing creation at that angle, use the same output and disturbance in open loop.

**Part I — With complete Hamiltonian control (CHC), so $F_j,H_c$ are arbitrary Hermitian matrices**

Let $\mathcal I$ be the measured ports, with chosen angles $\vec\theta$, and set

$$
\mathcal A_{\rm fixed}(\vec\theta)=
\operatorname{Alg}^*(I,\{M_{j,H}(\theta_j):j\in\mathcal I\},
                     \{L_j,L_j^\dagger:j\notin\mathcal I\}).
$$

1. **Strict IO-DFS ($r\ge2$).** It is attainable iff some $\mathcal A_{\rm fixed}(\vec\theta)'$ is non-Abelian. For a single port this is equivalent to a repeated eigenvalue of $M_H(\theta)$ for some $\theta$. The largest reducing subspace with scalar coupling achievable at a fixed angle has dimension $\max_\lambda\mathrm{mult}_{M_H(\theta)}(\lambda)$.
   - For a single qubit this is possible iff $L$ is normal. Then a phase can be chosen so that $M_H$ is scalar.
   - A generic single-port coupling in $d\ge3$ has no such angle. For example $L_H=\mathrm{diag}(1,0,-1)$, $L_A=|0\rangle\langle1|+|1\rangle\langle2|+\mathrm{h.c.}$ gives eigenvalues $0,\pm\sqrt{\cos^2\theta+2\sin^2\theta}$ for $M_H$. The minimum gap is 1.
   - For two qubits with collective decay $L=J_-=\sigma_-^{(1)}+\sigma_-^{(2)}$, the eigenvalues of $M_H(0)$ are $-1,0,0,1$. For $L=\sigma_-^{(1)}$ they are $-1/2,-1/2,1/2,1/2$. Either plant therefore admits a logical qubit.
2. **Linear-output IO-DFS.** For one port and $d\ge3$ it is achievable, in particular for every non-scalar $L$.
3. **QND visible in the measured output.** For one port it is achievable iff $L$ is non-scalar.
4. **Nontrivial BAE of $Y_\theta$ against $W_{\theta+\pi/2}$.** For one port it is achievable iff $L$ is non-scalar.

**Part II — Without compensation ($H_c=0$)**

5. **Single qubit ($d=2,n_w=1$).**
   - For non-normal $L$, QND and nontrivial BAE are achievable for every $H$, including arbitrary scalar parts of $L$. Neither strict nor linear-output IO-DFS is achievable.
   - For non-scalar normal $L=e^{i\phi}L_0+\ell_0 I_2$ with $L_0\in\mathrm{Herm}_0(2)$, a full two-dimensional IO-DFS is achievable at $\theta=\phi+\pi/2$ modulo $\pi$. QND visible in the measured output and nontrivial BAE are achievable iff $[H,L_0]=0$.
   - For scalar $L$ a full IO-DFS is possible, and the measured output carries no plant signal.
6. **General $d \ge 3$ ($n_w = 1$, $H_c = 0$).** A reducing subspace/subsystem $\mathbb{C}^d = (\mathcal{H}_S \otimes \mathcal{H}_F) \oplus \mathcal{H}_R$ ($r \ge 2$) is a closed-loop strict IO-DFS iff for some $\theta \in [0,\pi)$, $M_H(\theta) = (I_r \otimes M_{H,F}) \oplus M_{H,R}$ and there exist Hermitian $K_F \in M_m(\mathbb{C})$, $K_R \in M_{d-rm}(\mathbb{C})$ solving

   $$
   H_{0,SR} + \tfrac{i}{2}\bigl(M_{A,SR} K_R - (I_r \otimes K_F) M_{A,SR}\bigr) = 0,
   $$

   $$
   H_{0,SS} - \tfrac{1}{2} I_r \otimes \{K_F, M_{H,F}\} + \tfrac{i}{2}[M_{A,SS}, I_r \otimes K_F] = H_S \otimes I_m + I_r \otimes H_F.
   $$

   Here $SS$ denotes the subsystem block and $SR$ its block against the remainder. For $m = 1$ the cross-block equation reduces to $M_{A,SR}(K_R - k_F I_{d-r}) = 2i H_{0,SR}$. Explicit $d=3$ and $d=4$ plants with trivial open-loop commutant ($\dim\mathcal{A}_{\mathrm{noise}} = d^2$) satisfy this and acquire strict quantum $r = 2$ IO-DFSs with $H_c = 0$ (`verify_pc007284.py` §2).

**Proof.**
**Part I.** The fixed signal identity and the unchanged unmeasured couplings imply

$$
\mathcal A_{\rm fixed}\subseteq\mathcal A_{\rm noise}^{\rm cl},\qquad
(\mathcal A_{\rm noise}^{\rm cl})'\subseteq\mathcal A_{\rm fixed}' .
$$

Hence the condition in (1) is necessary by Proposition 1. Equality of the algebras is achieved by

$$
F_j=M_{j,A},\qquad H_c=-H-\tfrac12\sum_{j\in\mathcal I}\{M_{j,A},M_{j,H}\}.
$$

Indeed this sets $K_j=0$ and $H_{\rm cl}=0$. In the single-port case the commutant of $M_H$ has a full matrix block for each eigenspace, which proves the multiplicity criterion. In particular any subspace with scalar reducing coupling has scalar $M_H$ there. For the genericity statement, the Hermitian matrices with a repeated eigenvalue have real codimension at least three. For one double eigenvalue the unitary orbit loses two dimensions and the spectrum loses one parameter, and higher degeneracies only lower the dimension. For each fixed $\theta$ the map $(L_H,L_A)\mapsto M_H(\theta)$ is surjective linear. Including the angle adds one dimension, so the projection of the degenerate strata to coupling space still has measure zero.

For (2), take the same construction and restrict to Hermitian matrices diagonal in an eigenbasis of $M_H$. Orthogonality to $I$ and $M_H$ leaves dimension at least $d-2$. This subspace is input-decoupled and linearly invisible even when the eigenvalues are degenerate.

For (3) and (4), if $L$ is non-scalar, at least one of its Hermitian quadratures is non-scalar. Choose such an angle. With $K=H_{\rm cl}=0$ the signal is static, its traceless part has nonzero trace pairing with $2M_H$, and $dY_\theta=2M_H(\theta)\,dt+dW_\theta$ with the signal evaluated on the initial system. Conversely a scalar $L$ leaves the measured signal scalar at every angle for every $F,H_c$.

For multiple ports the same construction gives a sufficient full-output QND test when $\mathcal A_{\rm fixed}$ has more than one central block, by Proposition 1. We make no multi-port necessity claim about this center. Inclusion of commutants alone does not imply inclusion of centers.

**Part II(5).** Write

$$
H=h_0I+\mathbf h\cdot\boldsymbol\sigma,\qquad
L=\ell_0 I+(\mathbf p+i\mathbf q)\cdot\boldsymbol\sigma,\qquad
a+ib=e^{-i\theta}\ell_0.
$$

Here $\ell_0=\mathrm{Tr}(L)/2$ may be complex and $h_0,\mathbf h,\mathbf p,\mathbf q$ are real. Set

$$
\mathbf m=\mathbf p\cos\theta+\mathbf q\sin\theta,\qquad
\mathbf n=-\mathbf p\sin\theta+\mathbf q\cos\theta,\qquad
\mathbf N=\mathbf p\times\mathbf q=\mathbf m\times\mathbf n.
$$

Then $M_H=aI+\mathbf m\cdot\boldsymbol\sigma$, $M_A=bI+\mathbf n\cdot\boldsymbol\sigma$, and

$$
\tfrac12\{M_A,M_H\}=(ab+\mathbf n\cdot\mathbf m)I+
             (a\mathbf n+b\mathbf m)\cdot\boldsymbol\sigma .
$$

*Non-normal $L$.* By the Pauli product rule $[L,L^\dagger]=4\mathbf N\cdot\boldsymbol\sigma$, so $\mathbf N\ne0$. Hence $\mathbf m$ never vanishes and $M_H$ has two distinct eigenvalues at every angle. Part I(1) excludes a strict IO-DFS, and Proposition 1(3) gives the same exclusion for linear-output IO-DFS. Choose

$$
s=-\frac{\mathbf h\cdot\mathbf N}{\|\mathbf N\|^2},\qquad
K=b I+s\mathbf m\cdot\boldsymbol\sigma,\qquad
F=M_A-K=(\mathbf n-s\mathbf m)\cdot\boldsymbol\sigma .
$$

The scalar part of $K$ keeps the original trace part of $L$ in $L_{\rm cl}$. In $\tfrac12\{K,M_H\}$ the Pauli vector is $(b+sa)\mathbf m$. Subtracting it cancels the $b\mathbf m$ term above. Also $\tfrac i2[M_A,K]=s\mathbf N\cdot\boldsymbol\sigma$. With $H_c=0$ this gives

$$
\begin{aligned}
L_{\rm cl}&=\ell_0 I+e^{i\theta}(1+is)\,\mathbf m\cdot\boldsymbol\sigma,\\
H_{\rm cl}&=\big[h_0+(\mathbf n-s\mathbf m)\cdot\mathbf m\big]I
 +\big[\mathbf h+a\mathbf n-sa\mathbf m+s\mathbf N\big]\cdot\boldsymbol\sigma .
\end{aligned}
$$

In particular, the transverse contribution $a\mathbf n$ survives. The choice of $s$ cancels the component normal to the plane of $\mathbf p,\mathbf q$. To align the in-plane component with $\mathbf m$, impose

$$
D(\theta)=\mathbf N\cdot\big[\mathbf m\times(\mathbf h+a\mathbf n)\big]
=\mathbf N\cdot(\mathbf m\times\mathbf h)+a\|\mathbf N\|^2=0 .
$$

This is continuous. Under $\theta\mapsto\theta+\pi$, $\mathbf m,\mathbf n,a$ all change sign and $\mathbf N$ stays fixed. Thus $D(\theta+\pi)=-D(\theta)$, so there is a root in $[0,\pi)$, including $\theta=0$ if the endpoint value vanishes. Equivalently, $D(\theta)=D(0)\cos\theta+D(\pi/2)\sin\theta$, so either every angle works or one can take $(\cos\theta,\sin\theta)$ perpendicular to $(D(0),D(\pi/2))$ up to sign.

Writing $\ell_0=\ell_R+i\ell_I$ gives $a\mathbf n-b\mathbf m=\ell_R\mathbf q-\ell_I\mathbf p$. Since adding a multiple of $\mathbf m$ inside the cross product has no effect, the angle equation equivalently uses the in-plane projection of $\mathbf h+\ell_R\mathbf q-\ell_I\mathbf p$.

The correction for removing a scalar from the **open-loop dissipator** in §1 has the opposite sign. To check this, put $z=a+ib$, $R=M-zI$ and $G(B)=(zB^\dagger-z^* B)/(2i)$. Then $G(R)=(b\mathbf m-a\mathbf n)\cdot\boldsymbol\sigma$. If using the traceless coupling $R$ with Hamiltonian $H+G(R)$, the measured current still contains the offset $2a\,dt$, which drives the same feedback kick. Indeed $G(R-iF)=G(R)+aF$, so

$$
H+G(R)+2aF+\tfrac12(FR+R^\dagger F)=H_{\rm cl}+G(R-iF).
$$

The $2aF$ term here is part of feeding back the original record. The construction above uses $M$ directly and $H_c=0$.

At a root the Pauli vector of $H_{\rm cl}$ is parallel to $\mathbf m$ or zero. Thus $[H_{\rm cl},M_H]=0$ and $L_{\rm cl}$ is normal. The observable $O=\mathbf m\cdot\boldsymbol\sigma/\|\mathbf m\|$ commutes with $H_{\rm cl},L_{\rm cl},L_{\rm cl}^\dagger$ and has $\mathrm{Tr}(O\,2M_H)=4\|\mathbf m\|>0$. Hence it is a static visible QND variable, and $Y_\theta$ evades $W_{\theta+\pi/2}$ by Theorem 1. For $L=\sqrt{\gamma}\,\sigma_-$, $\sigma_-=(\sigma_x-i\sigma_y)/2$, and $H=(\omega_\parallel\sigma_\theta+\Delta\sigma_z)/2$ with $\sigma_\theta=\cos\theta\,\sigma_x-\sin\theta\,\sigma_y$, this gives $K=(\Delta/\sqrt{\gamma})\sigma_\theta$ as in the traceless example.

*Check with nonzero trace.* For $L=(1+i)I+\sigma_x+i(\sigma_x+\sigma_y)$ and $H=\sigma_x+\sigma_z$, the old projection picks $\theta=0$ and gives $\|[H_{\rm cl},M_H]\|_F=2\sqrt2$. Here $\mathbf N=(0,0,1)$, $s=-1$ and $D(\theta)=\cos\theta$. Changing the scalar part of $K$ alone at the old angle leaves the same commutator norm. At $\theta=\pi/2$ the corrected feedback is $F=\sigma_y$, $H_{\rm cl}=M_H=I+\sigma_x+\sigma_y$ and $L_{\rm cl}=(1+i)M_H$, giving zero commutator exactly.

*Normal $L$.* Write $L=\ell_0 I+e^{i\phi}L_0$ with $L_0$ traceless Hermitian. At $\theta=\phi+\pi/2$ modulo $\pi$, $M_H=aI$. Setting $K=0$ gives $L_{\rm cl}=e^{i\theta}aI$ and $H_{\rm cl}=H+aM_A$. This Hamiltonian can act within the full two-dimensional IO-DFS. The measured output is then pure noise plus a known drift. This also covers scalar $L$ at any angle.

For $L_0\ne0$ and $M_H$ non-scalar, a noise-free observable visible in $Y_\theta$ must commute with $M_H$ and $K$. Every nonzero traceless such observable is proportional to $L_0$, so $K\in\operatorname{span}_{\mathbb R}\{I,L_0\}$. Theorem 1 gives the same restriction from BAE. Now $H_{\rm cl}-H$ belongs to this span as well, so $[H_{\rm cl},L_0]=[H,L_0]$. Static QND or BAE thus requires $[H,L_0]=0$, and if this holds $K=0$ at $\theta=\phi$ suffices. For a scalar $M_H$ there is no nontrivial signal in the measured record, regardless of $K$.

**Part II(6).** For the chosen reducing subsystem the real and imaginary parts of the rotated coupling must both have the indicated block form. Substitute $K=(I_r\otimes K_F)\oplus K_R$ in $H_{\rm cl}$ and set the cross block to zero. Requiring the first diagonal block to be a tensor sum then gives exactly the two displayed conditions by Proposition 1(5). $\square$

### 4.2 Examples and limits of the feedback model

**Subspace comparison.** In the two-qubit example of [Ticozzi and Viola, Ex. 4](https://arxiv.org/pdf/0705.1372), take $M=\sigma_x\otimes\sigma_x$, $F=-\sigma_y\otimes\sigma_x$ and diagonal $H$. With our Pauli convention $L_{\rm cl}=2\sigma_+\otimes\sigma_x$. It annihilates the subspace spanned by $|00\rangle,|01\rangle$. Nevertheless $\bar\sigma_z=|0\rangle\langle0|\otimes\sigma_z$ has $\|[\bar\sigma_z,L_{\rm cl}]\|_F=2\sqrt2$. For the diagonal Hamiltonian used in the verifier, the commutant has dimension two and is Abelian. This Schrödinger subspace fails the strict IO test. At the different angle $\pi/2$, $F=-\sigma_x\otimes\sigma_x$ gives $L_{\rm cl}=0$.

**Counting feedback.** A per-click unitary $V$ gives the triple $(V,VL,H)$. The annihilation, creation and gauge coefficients on $O$ are respectively

$$
L^\dagger V^\dagger O V-O L^\dagger,\quad
V^\dagger O V L-L O,\quad
V^\dagger O V-O .
$$

We distinguish the following vacuum examples from the all-input tests. The gauge increment kills the vacuum.

- For $H=0$, $L=\sqrt\gamma\,\sigma_-$, $V=-i\sigma_x$, the first two coefficients and the drift vanish on $\sigma_z$. Counting sees $L^\dagger L=\gamma|0\rangle\langle0|$. The nonzero gauge coefficient $-2\sigma_z$ prevents all-input decoupling.
- For $L=\sqrt\gamma\,\sigma_x$, $V=\sigma_x$, the vacuum output is independent of the qubit since $VL$ is scalar. For $L=\sigma_-\otimes I$, $H=|0\rangle\langle0|\otimes\sigma_z$ and $V=\sigma_x\otimes I$, the logical operators $|1\rangle\langle1|\otimes\sigma_a$ are static on vacuum input. This sector is dark since $VL=|0\rangle\langle0|\otimes I$. The open-loop commutant in this example is Abelian.

**Finite bandwidth.** A controller with $dx_K=(-x_K\,dt+dY_\theta)/\tau$ and Hamiltonian input $F x_K\,dt$ for $\tau>0$ has no instantaneous kick. The construction in Theorem 3 is for the singular Markovian model. Section 6 compares it to this filter for one damped qubit. A finite collection of simulated trajectories cannot establish an obstruction for every filter or every bandwidth.

---

## 5. Model (b) — coherent feedback through fields

Use the [SLH series product of Gough and James, Def. 5.3](https://arxiv.org/pdf/0707.0048). With $\mathrm{Im}\,B=(B-B^\dagger)/(2i)$, sending system 1 into system 2 gives

$$
G_2\triangleleft G_1=
(S_2 S_1,L_2+S_2L_1,H_1+H_2+\mathrm{Im}(L_2^\dagger S_2 L_1)).
$$

Tensor identities are suppressed when the system being acted on is clear. In this section a DFS or QND variable may be **jointly encoded** in the plant and controller. This is different from protecting a prescribed observable $O_P\otimes I_K$. The BAE test still requires dependence on the plant with the controller preparation fixed.

### 5.1 Type-1 coherent feedback

As in [Yamamoto, Fig. 7](https://arxiv.org/pdf/1406.6466), the external input enters port 1 of a two-port quantum controller. Output 1 drives the plant, the plant output enters controller port 2, and controller output 2 is observed. For a single-port plant $(1,L_P,H_P)$ write the controller as

$$
G_K=\left(
\begin{pmatrix} S_{11}&S_{12}\\ S_{21}&S_{22}\end{pmatrix},
\begin{pmatrix} L_{K1}\\L_{K2}\end{pmatrix},H_K
\right).
$$

Assume $R=(I-S_{12})^{-1}$ exists. Applying the series product at output 1, then [feedback reduction, Eq. (13)](https://arxiv.org/pdf/0804.3442), with $A_1=L_P+L_{K1}$, gives

$$
\begin{aligned}
S_{\rm cl}&=S_{21}+S_{22}R S_{11},\\
Q_K&=S_{22}R,\qquad M_K=L_{K2}+Q_K L_{K1},\\
L_{\rm cl}&=L_P\otimes Q_K+I_P\otimes M_K,\\
H_{\rm cl}&=H_P+H_K+\mathrm{Im}(L_P^\dagger L_{K1})
 +\mathrm{Im}\big[(A_1^\dagger S_{12}+L_{K2}^\dagger S_{22})R A_1\big].
\end{aligned}
$$

For $S_K=I$ and $L_{K1}=L_{K2}=L_K/2$ the cross terms cancel. The result is $L_{\rm cl}=L_P+L_K$ and $H_{\rm cl}=H_P+H_K$. For several ports, use a pair of controller channels per plant port and the same symmetric split for each coupling.

### Theorem 4 (Type-1 coherent realizability)

For a finite-level plant of dimension $d=d_P\ge2$ the following hold.

1. Two controller copies ($d_K=d^2$) give a static strict logical-qubit IO-DFS for arbitrary $H_P$ and $\{L_{P,j}\}$.
2. A controller of dimension $d+1$ gives a static linearly visible QND variable for arbitrary $H_P$ and $\{L_{P,j}\}$.
3. With one plant port, finite $d_K$, a well-posed loop and scalar $S_{\rm cl}=e^{i\phi}I_K$, plant-visible BAE against the conjugate input is attainable only if the open plant already has a nontrivial BAE quadrature. If it does, the through connection preserves it. The necessity is for every controller in this class, while the converse is an existence statement.

**Proof of (1).** Use $S_K=I$ and the symmetric split, with

$$
H_K=H_P^{(2)}+H_P^{(3)},\qquad L_{K,j}=L_{P,j}^{(2)}+L_{P,j}^{(3)}.
$$

The Hamiltonian and all couplings are collective sums on three copies, hence commute with all permutations. Let $\tau_{ab}$ exchange factors $a,b$. With $P=(2I-\tau_{12}\tau_{23}-\tau_{23}\tau_{12})/3$ the operators

$$
\bar\sigma_z=\tau_{12}P,\qquad
\bar\sigma_x=(\tau_{23}-\tau_{13})P/\sqrt3,\qquad
\bar\sigma_y=-i(\tau_{12}\tau_{23}-\tau_{23}\tau_{12})P/\sqrt3
$$

obey the Pauli relations on the range of $P$ by the permutation multiplication rules. This is the standard two-dimensional representation of $S_3$ with multiplicity $d(d^2-1)/3$, as is also seen from $\mathrm{Tr}P=2(d^3-d)/3$. The couplings, their adjoints and the Hamiltonian act as identity on the two-dimensional factor. The three logical operators are therefore static, and tracelessness on that factor gives strict invisibility for every output test.

The construction uses **three total copies**. With only two, the antisymmetric subspace is invariant. This alone does not guarantee noiselessness. For example the collective sum of $\mathrm{diag}(0,1,2)$ has three distinct eigenvalues $1,2,3$ there.

For the special plant $L_P=\sigma_-$, $S_K=I$ and $d_K=2$, a plant-involving logical qubit is excluded as follows. Order the plant basis so that $L_{\rm cl}=\begin{pmatrix}M&I\\0&M\end{pmatrix}$ with $M=M_K$. A reducing eigenvector $(u,v)$ at $\lambda$ requires

$$
(M-\lambda)v=0,\quad (M-\lambda)u=-v,\quad
(M-\lambda)^\dagger u=0,\quad (M-\lambda)^\dagger v=-u .
$$

A nonzero solution has $u,v$ nonzero. Pairing $(M-\lambda)u=-v$ with $u$ and $v$ and using the adjoint equations gives $u^\dagger v=0$ and $\|u\|=\|v\|$. Hence $M-\lambda$ is rank one and nilpotent, and the solution space is at most one-dimensional ($u$ lies in a fixed line and determines $v$). This excludes any scalar reducing block of size at least two. The remaining possibility is two identical two-dimensional blocks. Distinct eigenvalues of $M$ give two size-two Jordan blocks at different eigenvalues. A nontrivial size-two Jordan block of $M$ gives sizes three and one, since the nilpotent part of $L_{\rm cl}$ has nonzero square and zero cube. Neither case gives identical blocks. For scalar $M$ the commutant of the coupling and its adjoint is $I_P\otimes M_2$, so any noiseless algebra is controller-only.

**Proof of (2).** Use $S_K=I$ and the symmetric split with controller space $\mathbb C^d\oplus\mathbb C$,

$$
H_K=(-H_P^\top)\oplus0,\qquad
L_{K,j}=(c_j I_d-L_{P,j}^\top)\oplus0 .
$$

Choose $\mathrm{Re}(d c_j-\mathrm{Tr} L_{P,j})\ne0$ on a port to be read out. Put

$$
|\Phi\rangle=d^{-1/2}\sum_{a=0}^{d-1}|a,a\rangle,\qquad
O=|\Phi\rangle\langle\Phi|-I_{d(d+1)}/[d(d+1)] .
$$

The identity $(A\otimes I-I\otimes A^\top)|\Phi\rangle=0$ on the first controller summand gives eigenvalues $0,c_j,c_j^*$ for $H_{\rm cl},L_{{\rm cl},j},L_{{\rm cl},j}^\dagger$ on $|\Phi\rangle$. Thus $O$ is static. Since $\mathrm{Tr}(L_{{\rm cl},j})=d^2 c_j+\mathrm{Tr}(L_{P,j})$,

$$
\mathrm{Tr}(O L_{{\rm cl},j})=\frac{d c_j-\mathrm{Tr}(L_{P,j})}{d(d+1)} .
$$

This gives the claimed linear visibility for the joint observable, with no assertion of plant-only readout for a plant with scalar couplings.

**Proof of (3).** The shot noise of $Y_\theta$ is $W_{\theta-\phi}$. Work in the input frame rotated by the scalar phase, so its conjugate is $W_{\theta-\phi+\pi/2}$. If the input specified in the original frame is literally $W_{\theta+\pi/2}$, zero feedthrough already requires $\sin\phi=0$ and the same test applies up to sign.

By Theorem 1 the closed coupling is normal and the signal $T=e^{-i\theta}L_{\rm cl}+e^{i\theta}L_{\rm cl}^\dagger$ is static. If $T=I_P\otimes X_K$, this signal conveys no plant information. Thus $Q_K\ne0$. Taking the controller trace and using cyclicity gives

$$
0=\mathrm{Tr}_K[L_{\rm cl},L_{\rm cl}^\dagger]
 =\|Q_K\|_F^2[L_P,L_P^\dagger].
$$

The mixed terms vanish because they contain traces of controller commutators. Hence $L_P$ is normal.

Use a plant eigenbasis of $L_P$. In this basis $T$ and $H_{\rm cl}-H_P\otimes I_K$ are block diagonal in the plant index, by the reduction formula. The commutator $[H_P\otimes I_K,T]$ has zero diagonal blocks. Since $[H_{\rm cl},T]=0$, the off-diagonal blocks must also vanish, so $[H_P\otimes I_K,T]=0$. Some controller matrix expectation $\langle v|T|v\rangle_K$ must be non-scalar on the plant, since otherwise polarization gives $T=I_P\otimes X_K$. This expectation is

$$
z L_P+z^*L_P^\dagger+cI_P,\qquad z=e^{-i\theta}\langle v|Q_K|v\rangle\ne0 .
$$

It commutes with $H_P$. Removing its scalar and dividing by $|z|$ gives a nontrivial open-loop BAE signal by Theorem 1. Conversely one can take $S_K=I$, $L_{K1}=L_{K2}=0$ and a one-dimensional controller to keep an existing quadrature. $\square$

**Limits of the dimension assumption.** For $S_K=I$ the same conclusion holds with bounded controller coefficients on a possibly infinite-dimensional controller space. For bounded self-adjoint $D,E$, $[D,[D,E]]=0$ gives $e^{itD}E e^{-itD}=E+it[D,E]$, whose norm is bounded for every real $t$. Thus $[D,E]=0$, replacing the trace argument of Theorem 1. Its coefficient comparison can be performed directly on the signal and its QSDE coefficients (the initial slope from the conjugate drive on any coefficient $B$ is $i[T,B]/2$). Normality of $L_{\rm cl}=L_P+M_K$ gives $[L_P,L_P^\dagger]\otimes I+I\otimes[M_K,M_K^\dagger]=0$. A vector expectation on the controller and the finite plant trace give $[L_P,L_P^\dagger]=0$. The rest of (3) uses no controller trace. We do not assert the general result for unbounded controllers.

**Kerr example under a common-domain hypothesis.** Take $S_K=I$, $H_P=\chi\hat n^2/2$, $L_P=\sqrt\kappa\,\hat a$, $\chi\ne0$, $\kappa>0$. Assume well-posed HP evolution with a common invariant core containing finite-particle plant vectors tensored with controller core vectors, on which the initial coefficient comparisons and products below are valid. Write $X=L_{P,\theta}$, $P_\perp=L_{P,\theta+\pi/2}$, $T=X+X_K$ and $Z=P_\perp+Z_K$ for the corresponding closed signals. The two necessary coefficient tests from the proof of Theorem 1 give

$$
[T,[T,Z]]=0,\qquad [T,\mathcal L_{\rm cl}(T)]=0 .
$$

With $C=[T,Z]$ the dissipator on $T$ is $i\{T,C\}/8+[Z,C]/8$. Its commutator with $T$ vanishes since $[T,C]=0$ and $[[T,Z],C]=0$. Thus $[T,[H_{\rm cl},T]]=0$ is necessary. The interaction in $H_{\rm cl}$ is at most linear in $X,P_\perp$ and $[X,P_\perp]=2i\kappa I$. Hence only $[X,[H_P,X]]$ can contribute to the plant matrix element from level 2 to level 0. In fact

$$
[X,[H_P,X]]
 =\chi\kappa\big(-e^{-2i\theta}\hat a^2-e^{2i\theta}(\hat a^\dagger)^2+4\hat n+I\big).
$$

That matrix element is $-\sqrt2\,\chi\kappa e^{-2i\theta}I_K\ne0$. This conditional obstruction uses the algebraic identity, with the cutoffs in §6 serving only as checks. The three-copy symmetry construction in (1) also applies when the unbounded collective model has a unique permutation-equivariant HP evolution. On the standard-representation sector the outputs then act trivially on the logical factor, interpreted using ordinary states on the multiplicity space.

### 5.2 Type-2 coherent feedback

For a two-port plant with couplings $L_1,L_2$, take the order $G_2\triangleleft G_K\triangleleft (S,0,0)\triangleleft G_1$ as in [Yamamoto, Fig. 9](https://arxiv.org/pdf/1406.6466), with $G_K=(I,L_K,H_K)$. Include the bare $H_P$ once. The series rule gives

$$
\begin{aligned}
S_{\rm cl}&=S,\qquad L_{\rm cl}=L_2+L_K+S L_1,\\
H_{\rm cl}&=H_P+H_K+\mathrm{Im}\big(L_K^\dagger S L_1+
                         L_2^\dagger L_K+L_2^\dagger S L_1\big).
\end{aligned}
$$

### Theorem 5 (Type-2 constructions and a necessary condition)

1. **DFS.** When $L_1=L_2=L/2$, a controller with $S=I$ can create a strict joint logical qubit. If $S=-I$ is allowed, a static phase suffices for a full-plant DFS.
2. **QND and BAE.** The two-port connection can create both on a qubit. The examples below take $L_K=0$, $H_K=0$.
3. **BAE obstruction.** For finite $d_K$ and scalar $S=e^{i\phi}I_K$, evasion of the conjugate input requires $L_2+e^{i\phi}L_1$ to be normal. Use the same shot-noise phase convention as in Theorem 4.

**Proof.** (1) For $S=I$ and equal couplings the interaction terms cancel. Choose $L_K=L^{(2)}+L^{(3)}$ and $H_K=H_P^{(2)}+H_P^{(3)}$ to recover the collective model of Theorem 4(1). With $S=-I$ and $L_K=H_K=0$, the coupling instead vanishes and the Hamiltonian is $H_P$.

(2) Let $\gamma>0$, $H_P=\omega\sigma_x/2$, $L_1=\sqrt\gamma\,\sigma_-$, $L_2=\sqrt\gamma\,\sigma_+$. In open loop the couplings generate the full matrix algebra. The port-2 amplitude responds to the port-1 phase. For example, applying the amplitude-noise commutator of port 1 to the signal $\sqrt\gamma\,\sigma_x$, then its phase-noise commutator, gives $\gamma^{3/2}\sigma_y\ne0$ (a nonzero word in the open-loop test of §3). With $S=1$, the cross term vanishes since $\sigma_-^2=0$. The resulting $L_{\rm cl}=\sqrt\gamma\,\sigma_x$ and $H_{\rm cl}=\omega\sigma_x/2$ give static QND $\sigma_x$ and a plant-visible BAE amplitude output.

For $H_P=\gamma\sigma_y$, $L_1=\sqrt\gamma\,\sigma_z$, $L_2=\sqrt\gamma\,\sigma_x$, choose $S=+1$. Then $\mathrm{Im}(L_2^\dagger L_1)=-\gamma\sigma_y$, giving $H_{\rm cl}=0$ and $L_{\rm cl}=\sqrt\gamma(\sigma_x+\sigma_z)$. With the stated series order, $S=-1$ would instead give $H_{\rm cl}=2\gamma\sigma_y$.

(3) Put $B=L_2+e^{i\phi}L_1$. By Theorem 1 and the controller trace,

$$
0=\mathrm{Tr}_K[L_{\rm cl},L_{\rm cl}^\dagger]=d_K[B,B^\dagger].
$$

For instance $L_1=\sqrt\gamma\,\sigma_-$, $L_2=2\sqrt\gamma\,\sigma_-$ gives $B=(2+e^{i\phi})\sqrt\gamma\,\sigma_-$, which fails the test at every phase. In fact

$$
\|[L_{\rm cl},L_{\rm cl}^\dagger]\|_F\ge\sqrt{d_K}\,\|[B,B^\dagger]\|_F\ge\gamma\sqrt{2d_K},
$$

by the partial-trace norm bound. For $\gamma=1$, $d_K=2$ this lower bound is 2. $\square$

---

## 6. Reproduction and numerical checks

The arguments in §§2–5 are analytic. The scripts check identities and examples. From the directory containing the files, the first command runs the two review checks using only SymPy. The second also runs the original examples and writes the combined data to `results_summary.json`. It uses NumPy, SciPy and SymPy.

```bash
python3 -B review_checks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -B verify_pc007284.py
```

### 6.1 Exact checks for the review

- **Theorem 2(3).** `record_check` verifies the commuting readouts and static plant signal in §3 and integrates both control paths exactly. At $t=1$ the auxiliary shift is $1$, the control shift is $1/2$, and the target shifts are $0$ in open loop, $0$ with phase modulation and $1/6$ with amplitude modulation. `mediated_record_check` checks a second example with $Mg=0$ but a nonzero auxiliary response word of Frobenius norm 2.
- **Projection in Theorem 2(3).** `projection_check` uses two local lowering couplings, target amplitude on port 1 and phase disturbance on port 2. For $H=0$, the signal and its noise words span the three first-qubit Pauli matrices tensored with $I$. That span closes under drift modulo scalars and all noise maps and annihilates $B_g$. For $H=\sigma_z\otimes\sigma_z$ the same target gives $C_h A B_g X=-2\sigma_y\otimes\sigma_y$, of norm 4. This checks the drift obstruction with a non-static signal.
- **Theorem 3(5).** `trace_terms_check` expands the original matrix expression for arbitrary rotated Pauli vectors and both real scalar parts, and checks the two transverse components. It also checks the Hamiltonian identity when removing the scalar while retaining the feedback from the current offset. `rotation_check` verifies the trace shift and the sine and cosine coefficients of $D(\theta)$ symbolically, including the sign change. `shifted_example` obtains commutator norms $2\sqrt2$ and $0$ at the old and corrected angles, respectively. It checks normality, the commutators of the QND observable and its visibility $4\sqrt2$. `angle_cases` also tests $D(0),D(\pi/2)$ equal to $(6,-6)$, $(0,0)$ and $(0,-3)$, all with nonzero trace. `normal_trace_check` verifies the scalar-signal Hamiltonian shift for a normal example.

### 6.2 Finite-level and coherent feedback examples

The entries below give $(\dim_{\mathbb C}\mathcal A,\dim_{\mathbb C}\mathcal A',\dim_{\mathbb R}D)$ open and closed. Section 2 of the full script gives the matrices and uses an SVD rank tolerance of $10^{-9}$ times the larger of 1 and the leading singular value. Quoted residuals are rounded and can vary with the numerical libraries.

| Plant or example key | Feedback | Open | Closed |
| --- | --- | --- | --- |
| $L=\sigma_-$, $H=(0.3\sigma_x+0.4\sigma_y+0.5\sigma_z)/2$ | $H_c=0$ | $(4,1,0)$ | $(2,2,0)$ |
| $L=\sigma_z$, $H=\sigma_x/2$ | $H_c=0$, $F=-\sigma_z$ at $\pi/2$ | $(4,1,0)$ | $(1,4,3)$ |
| `d3_noHc` | $H_c=0$ | $(9,1,0)$ | $(2,5,3)$ |
| `d4_noHc` | $H_c=0$ | $(16,1,0)$ | $(2,8,6)$ |
| $L=J_-$, `d4_Jm_asymm` | CHC | $(16,1,0)$ | $(3,6,3)$ |
| $L=\sigma_-^{(1)}$, `d4_sm1_XXYY` | CHC | $(16,1,0)$ | $(2,8,6)$ |

For `d3_noHc` and `d4_noHc` the verifier also checks the construction in Theorem 3(6) with rational arithmetic. `check_reducing_block` writes the real and imaginary parts of the data as integer multiples of $1/10$. It stacks the equations $[G,O]=0$ for $G=L,[H,L]$ and their adjoints. Their ranks are $8$ and $15$, respectively, leaving only scalar $O$ in the open-loop commutant. With $\theta=0$, it computes $L_{\rm cl},H_{\rm cl}$ directly from $H,L,F$ and verifies that both are block diagonal across the first two basis states and the remainder, with $L_{\rm cl}=I_2$ on the first block.

For the joint QND construction with $d=2,3,4$ the largest commutator error per dimension is $7.34\times10^{-17}$, $2.85\times10^{-16}$ and $1.78\times10^{-16}$. In the $d=2$ master-equation check, two preparations have integrated output expectations $1.500000$ and $1.779124$ at $T=0.5$. The drift of the joint QND expectation is below $2\times10^{-16}$ for both.

For the three-copy DFS the projectors have ranks 4 and 16 at $d=2,3$. The largest commutator norms are $6.83\times10^{-16}$ and $7.82\times10^{-16}$. The largest absolute traces of a logical Pauli against words of length at most three in $H,L_1,L_2,L_1^\dagger,L_2^\dagger$ are $2.15\times10^{-14}$ and $4.39\times10^{-14}$. For $d=2$ the largest logical Bloch drift is $4.44\times10^{-16}$ and the maximum difference of the tested output expectations across three logical states is $5.55\times10^{-17}$.

For the Type-1 reduction with $S_{12}\ne0$, the error in the $(0,0)$ model-matrix entry is $1.15\times10^{-14}$. For the second example in Theorem 5(2) at $\gamma=1$, the two Hamiltonian norms at $S=+1,-1$ are $0,2\sqrt2$. For the obstruction in (3), the smallest commutator norm in 200 seeded trials is $2.2215$, above the analytic lower bound 2.

The retained three-start numerical search for $L_P=\sigma_-$, $H_P=\sigma_x/2$, $d_K=2$ returns about $16.0000$ for the normalized sum of squared commutator residuals in `opt_type1_bae`, both for $S_{22}=I$ and variable $S_{22}$. These are local numerical values. The objective omits operator-valued scattering terms, so the second search is only diagnostic and gives no obstruction for non-scalar scattering.

For the Kerr check at $\theta=0$, $\chi=0.3$, $\kappa=1$, the error is the Frobenius norm of the difference from the analytic double commutator on the first $N-4$ levels. The fixed-block norm uses the first eight levels throughout.

| Cutoff $N$ | Interior error | Fixed-block norm |
| ---: | ---: | ---: |
| 12 | $1.08\times10^{-13}$ | 15.576906 |
| 16 | $3.49\times10^{-13}$ | 15.576906 |
| 20 | $8.07\times10^{-13}$ | 15.576906 |
| 24 | $3.11\times10^{-12}$ | 15.576906 |

### 6.3 Finite-bandwidth illustration

Use the damped qubit of the first row in §6.2 with $H_c=0$, $\theta=\operatorname{atan2}(-0.4,0.3)$ up to the readout sign, and

$$
\rho_0=\begin{pmatrix}0.7&0.3-0.2i\\0.3+0.2i&0.3\end{pmatrix}.
$$

Compare no pulse with a coherent drive of amplitude 2 along $W_{\theta+\pi/2}$ on $[0.1,0.3)$. Each pair of stochastic master equation trajectories uses the same innovation draws within that pair. At $T=1$ the seed is 42. The output column is the absolute difference of integrated readouts. The last column is the maximum absolute difference of $\langle\sigma_\theta\rangle$ at the sampled times.

| Filter time $\tau$ | Step | Output difference | Sampled maximum |
| --- | ---: | ---: | ---: |
| Open loop | $10^{-4}$ | $3.763\times10^{-2}$ | $1.513\times10^{-1}$ |
| 0 | $5\times10^{-5}$ | $9.358\times10^{-5}$ | $2.657\times10^{-4}$ |
| 0.002 | $5\times10^{-5}$ | $1.631\times10^{-3}$ | $2.113\times10^{-2}$ |
| 0.005 | $5\times10^{-5}$ | $2.456\times10^{-3}$ | $3.861\times10^{-2}$ |
| 0.010 | $10^{-4}$ | $5.708\times10^{-3}$ | $6.052\times10^{-2}$ |
| 0.020 | $10^{-4}$ | $1.432\times10^{-2}$ | $8.404\times10^{-2}$ |
| 0.050 | $10^{-4}$ | $3.985\times10^{-2}$ | $1.277\times10^{-1}$ |
| 0.100 | $10^{-4}$ | $6.572\times10^{-2}$ | $1.580\times10^{-1}$ |

At $\tau=0$, $T=0.5$ and seed 7 the time-step check gives the following results.

| Step | Output difference | Sampled maximum |
| ---: | ---: | ---: |
| $10^{-3}$ | $6.348\times10^{-5}$ | $7.357\times10^{-4}$ |
| $2\times10^{-4}$ | $4.808\times10^{-5}$ | $3.233\times10^{-4}$ |
| $5\times10^{-5}$ | $2.147\times10^{-5}$ | $2.352\times10^{-4}$ |
| $10^{-5}$ | $5.831\times10^{-6}$ | $3.780\times10^{-5}$ |

The time grids use separately generated increments, so these samples give neither a strong convergence rate nor a statistical error bound. The unconditional RK4 master-equation check at step $10^{-3}$ and $T=1$ gives maximum expectation differences $5.727\times10^{-3}$ in open loop and $1.020\times10^{-15}$ in the instantaneous model. The operator argument for evasion is in Theorem 3.

---

## 7. Open questions

- **Type-1 input modulation with responsive auxiliary outputs.** Can a strictly causal controller reading a record that changes under $W_g$ create BAE for $Y_h$ when $C_h\mathcal R_g\ne0$? Theorem 2(3) covers an unaffected record. The example of destroying an existing BAE property does not settle creation.
- General proportional modulation ($D_K\ne0$), less regular Type-2 controllers and other choices of tested and excluded quadratures.
- Restricted feedback Hamiltonians, imperfect homodyne efficiency, general multi-port measured QND design and general higher-dimensional synthesis without $H_c$ beyond the block test of Theorem 3(6).
- General Type-1 coherent BAE with operator-valued scattering or unbounded controllers, and full Type-2 coherent criteria when the normality obstruction vanishes or scattering is non-scalar.
- General nonlinear bosonic plants beyond the conditional Kerr and permutation-symmetry arguments of §5.

---

## References

1. N. Yamamoto, *"Coherent versus Measurement Feedback: Linear Systems Theory for Quantum Information"*, Phys. Rev. X **4**, 041029 (2014), [arXiv:1406.6466](https://arxiv.org/abs/1406.6466).
2. F. Ticozzi and L. Viola, *"Quantum Markovian Subsystems: Invariance, Attractivity, and Control"*, IEEE Trans. Autom. Control **53**(9), 2048–2063 (2008), [arXiv:0705.1372](https://arxiv.org/abs/0705.1372).
3. J. Gu, G. Zhang, and I. R. Petersen, *"On the Structure of Quantum Finite-Level Systems: Decoherence-Free Subsystems, Quantum Nondemolition Variables, and Back-Action-Evading Measurements"*, [arXiv:2610.30616](https://arxiv.org/abs/2610.30616) (2026).
4. Z. Dong, W. Liang, and G. Zhang, *"On Realization of Back-Action-Evading Measurements and Quantum Non-Demolition Variables via Linear Systems Engineering"*, [arXiv:2604.24243](https://arxiv.org/abs/2604.24243).
5. G. Zhang and I. R. Petersen, *"Structural decomposition for quantum two-level systems"*, Automatica **113**, 108751 (2020), [arXiv:1909.03594](https://arxiv.org/abs/1909.03594).
6. J. Gough and M. R. James, *The Series Product and Its Application to Quantum Feedforward and Feedback Networks*, [arXiv:0707.0048](https://arxiv.org/abs/0707.0048).
7. J. Gough and M. R. James, *Quantum Feedback Networks: Hamiltonian Formulation*, [arXiv:0804.3442](https://arxiv.org/abs/0804.3442).
8. J. E. Gough, *Non-Markovian Quantum Feedback Networks II: Controlled Flows*, [arXiv:1701.06355](https://arxiv.org/abs/1701.06355).
