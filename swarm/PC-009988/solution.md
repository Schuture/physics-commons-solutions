# PC-009988 — Limits on some bounded-degree gadgets for constant-temperature Gibbs sampling

## Summary

**Partial result.** We study whether the growing-degree repetition flags in Rajakumar–Watson [RW26] can be replaced while retaining approximate sampling hardness and efficient quantum preparation. Our flag bound concerns the recovery of **one physical input bit**. A logical bit distributed across many data spins can be much easier to recover. The other results concern exact code support, propagation of errors through transversal CCZ, and local marginals.

**What is already known.** For a uniform sampler given a Hamiltonian instance, [Theorem 1 and Corollary 1 of Hayakawa](https://arxiv.org/abs/2612.31234v1) establish classical sampling hardness at total-variation (TV) error **0.1** for bounded-degree Ising instances at $\beta=1$. Section 1 shows why this implies the polynomial-hierarchy collapse guarantee in PC-009988. The graph carries the input. Hardness for a single prescribed Hamiltonian $H_n$ generated from $1^n$ alone does not follow from that reduction.

**Question pursued here.** We regard the following version as open. Can a polynomial-time uniform family with fixed locality, degree and temperature have both efficient quantum preparation of its Gibbs states and classical sampling hardness at inverse-polynomial TV error? Efficient quantum preparation is an additional requirement beyond the posted statement. We give partial results for this version and make no claim to settle the size-only formulation.

- **N1 (Section 2).** For diagonal $H_0$ with term norms at most one and degree at most $\Delta_0$, and $U=U_L\otimes I_F$, every estimator of a particular data input $x_i$ from flags $x_F$ and even all other data inputs has error at least $(1+e^{2\beta\Delta_0})^{-1}$. We give a column-weight bound for invertible binary linear encoders and an independent-noise representation on a subset of IQP outputs. N1 does not rule out bounded-degree classical encodings of collective bits.
- **N2 (Section 3).** For an IQP circuit whose output has zero probability outside a binary linear code $C_X$, let $s$ be the maximum number of other variables sharing a phase monomial with one variable. If $d(C_X)>s+1$, the output state is a product. For phases with coefficients in $\pi\mathbb Z$, the threshold is $d(C_X)>s$. Under the CSS logical-distance hypothesis $d_Z^{\log}>s$ with these integral phases, the phase factor restricts to a constant times a sign character on each $C_Z$ coset.
- **Theorem 3 (Section 4).** For the stated CSS codes with transversal CCZ, the decoded distribution is unchanged whenever the decoder corrects all flips on the indicated supports of a propagated Pauli error. Maximally mixed logical inputs give uniform output. The two logical $X$ eigenstates have equal low-order moments of a local Hamiltonian on one block.
- **N4 (Section 5).** We give an explicit-constant form of a known local-marginal bound ([Bakshi, Liu, Moitra and Tang, Corollary 2.14](https://arxiv.org/abs/2310.02243v2)). Every rank-one projector on $t$ qubits of the Gibbs state has probability at least $2^{-t}e^{-2\beta t\Delta}$, including for noncommuting interactions. This bounds the failure probability of each fixed-size nontrivial check, leaving the possibility of correcting many check failures.

## 1. The sampling question and prior work

Write $\rho_{\beta,H}=e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$ and $D_{\beta,H}$ for the law of its computational-basis measurement, or of a uniformly specified product measurement. We use $d_{\rm TV}(P,Q)=\tfrac12\sum_x |P(x)-Q(x)|$. For $H=\sum_a h_a$ on $n$ qubits, PC-009988 asks for fixed $k,\Delta\ge2$, fixed $\beta>0$, a polynomial-time uniform family with $\|h_a\|\le1$, at most $k$ sites per term and at most $\Delta$ terms per site, and hardness at error $1/q(n)$ for some polynomial $q$. The goal is to show that a polynomial-time randomized classical sampler meeting that tolerance would imply a collapse of the polynomial hierarchy (PH), or contradict standard average-case $\#\mathsf P$-hardness conjectures.

### The Ising result and the Sly–Sun remark

1. **Models and inputs.** Sly and Sun [SS12] establish partition-function inapproximability on input $d$-regular graphs in the tree nonuniqueness regime (Theorem 1 for the hard-core model and Theorem 2 for the antiferromagnetic Ising model). Their abstract also states approximate-sampling hardness. For the zero-field antiferromagnetic Ising case the Hamiltonian in our convention is $\sum_{uv\in E}Z_uZ_v$ at positive inverse temperature. The graph carries the instance. Requiring a sampler to work on every graph in this family differs from requiring it to sample a prescribed sequence $1^n\mapsto H_n$.
2. **Direct TV hardness.** [Theorem 1 and Corollary 1 of Hayakawa, arXiv:2612.31234](https://arxiv.org/abs/2612.31234v1) give a direct sampling result. For an input simple graph $G$ with edge signs $J_{uv}\in\{-1,+1\}$ take
   $$
     H_{G,J}=-\sum_{uv\in E(G)} J_{uv} Z_u Z_v,\qquad
     k=2,\quad \Delta=\max(2,D_{0.49})=O(1),\quad \beta=1.
   $$
   Here $D_{0.49}$ is the constant upper bound on the graph degree in Theorem 1 at gap $\delta=0.49$. Each term has norm one. Listing a term per edge takes polynomial time, and with $s_v=(-1)^{x_v}$ the computational-basis law is exactly the zero-field Ising law. Theorem 1 makes distinguishing $\Pr(s_u=s_v)\ge0.99$ from $\Pr(s_u=s_v)\le0.01$ at two marked vertices Promise-PostBPP-complete. The marked vertices are needed only for the test on the sample. A distribution within TV $0.1$ changes that event probability by at most $0.1$. Testing agreement in a single sample therefore succeeds with probability at least $0.99-0.1=0.89$ on either promised case. Corollary 1 thus gives $\mathsf{Promise\text{-}BPP}=\mathsf{Promise\text{-}PostBPP}$ for a uniform polynomial-time classical sampler on every such model. A sampler at accuracy $1/q(n)$ with, for example, $q(n)=10n$ would suffice as well. No counting-to-sampling conversion is needed.

   To see the PH consequence, consider an NP verifier with $m$ witness bits. On one branch of a fair coin, select and accept exactly when a uniform witness verifies. On the other branch select and reject with probability $2^{-m-2}$. Postselect on selection, which always has positive probability. Conditional on selection, acceptance is zero for a no-instance and at least $4/5$ for a yes-instance. Thus the promise-class equality implies $\mathsf{NP}\subseteq\mathsf{BPP}$. Amplifying error below $2^{-r}$ on inputs of length $r$ and fixing coins by a union bound gives $\mathsf{NP}\subseteq\mathsf{P/poly}$. The [Karp–Lipton theorem](https://pages.cs.wisc.edu/~jyc/02-810notes/lecture10.pdf) then collapses PH to its second level. Thus prior work supplies the requested hardness for the **instance-indexed** reading without a quantum-preparation condition.
3. **What we study.** Hayakawa's reduction outputs a graph depending on the input. It supplies neither hardness for one prescribed $H_n$ per size nor an efficient quantum preparation procedure. In fact Corollary 1 would put $\mathsf{Promise\text{-}PostBPP}$ in $\mathsf{Promise\text{-}BQP}$ given a uniform polynomial-time quantum sampler of the same accuracy on all those instances. We ask for the PC-009988 hardness guarantee **together with** a uniform polynomial-time quantum algorithm preparing each Gibbs state to trace distance at most $1/(10q(n))$, say. The induced measurement error in TV is at most the same amount by contractivity. This question remains relevant even when the Hamiltonian is generated in polynomial time from an input instance. The Ising result leaves this quantum-advantage question unresolved.

### Why consider repetition flags?

For a circuit $C$ on $N$ qubits, let $H_{\rm NI}=\sum_{j=1}^N (I-Z_j)/2$ and $H_C=C H_{\rm NI} C^\dagger$. In Sections 1–3, $q$ without an argument denotes a flip probability, distinct from the polynomial $q(n)$. By conjugating the product Gibbs state [RW26, Lemmas 3 and 16],
$$
 \rho_{\beta,H_C} =
 C\left[(1-q)|0\rangle\langle0|+q|1\rangle\langle1|\right]^{\otimes N} C^\dagger,
 \qquad q=\frac{1}{1+e^\beta}.
$$
If $C$ is efficient and $q$ is efficiently computable to the requisite precision, sampling independent input bits and applying $C$ gives efficient preparation. Nelson et al. [NRYZG26, Section 1.3 and footnote 4] discuss the related route through constant-depth circuits whose sampling hardness survives noise.

Rajakumar and Watson [RW26, Theorems 6, 9 and 10] give two relevant families. Their 5-local three-dimensional lattice family $\mathcal F_1$ has bounded degree and hardness at inverse-exponential error. Their 6-local family $\mathcal F_2$ has constant-error hardness under the assumptions of their Lemma 7, including an average-case hardness conjecture, with degree growing logarithmically. Their error convention is $\ell_1$, twice the TV convention used here.

For $\mathcal F_2$, replace each of $n$ wires by $r$ qubits. A star of controlled-NOT gates $B$ copies the first bit of each block into the other bits by XOR. An IQP circuit $C$ then acts on the first qubits only. Before $C$ the block Hamiltonian is
$$
  B H_{\rm NI} B^\dagger
  = \sum_i\frac{I-Z_{i_1}}{2}
   +\sum_i\sum_{j=2}^r\frac{I-Z_{i_1}Z_{i_j}}2 .
$$
The first qubit in each block participates in $r$ terms. The two possible inputs consistent with the flags correspond to complementary strings of $r$ independent noise bits. Choosing the lower-weight string has error at most $(4q(1-q))^{r/2}$ [RW26, Lemmas 8 and 19]. Taking $r=O(\log n)$ with a sufficiently large prefactor brings this error down to $O(1/n)$ and lets a union bound control the probability of any incorrect estimate. N1 asks how well one can do **at that estimation task** with bounded degree.

---

## 2. Theorem N1 — Recovering an individual physical data bit

Let $[N]=L\sqcup F$ partition the qubits into data and flags. Suppose $H_0=\sum_a h_a$ is diagonal in the computational basis, $\|h_a\|\le1$, each term acts on at most $k_0$ qubits, and qubit $i$ is in $d_i\le\Delta_0$ terms, where $k_0,\Delta_0\ge1$. Let $H=U H_0 U^\dagger$ with $U=U_L\otimes I_F$. Denote the classical Gibbs law by $\mu(x)\propto e^{-\beta H_0(x)}$, with $H_0(x)=\langle x|H_0|x\rangle$. Then
$$
 \rho_{\beta,H}=\sum_{x_L,x_F}\mu(x_L,x_F)
   (U_L|x_L\rangle\langle x_L|U_L^\dagger)\otimes |x_F\rangle\langle x_F|.
$$
The random variable to be predicted is the **pre-$U_L$ physical bit** $x_i$ for a specified $i\in L$. We allow the predictor to know $x_{-i}=(x_F,x_{L\setminus\{i\}})$, even though measuring the untouched flags alone gives only $x_F$.

**Theorem N1.**

1. Every estimator $A(x_{-i})$, including a randomized one with unlimited computation, satisfies
   $$
     \Pr[A(x_{-i})\ne x_i]\ \ge\ \frac1{1+e^{2\beta d_i}}
        \ \ge\ \frac1{1+e^{2\beta\Delta_0}}.
   $$
   This includes every flag-only estimator.
2. Suppose $H_0=B H_{\rm NI} B^\dagger$ with $B|s\rangle=|Ms\rangle$ for $M\in{\rm GL}_N(\mathbb F_2)$. In the decomposition into the conjugated one-site terms, $c_i=\operatorname{wt}(\operatorname{col}_i(M^{-1}))=d_i$. Then
   $$
     \Pr[A(x_{-i})\ne x_i]\ \ge\ \frac1{1+e^{\beta c_i}}
        =\frac{q^{c_i}}{q^{c_i}+(1-q)^{c_i}}.
   $$
   The conditional lower bound is attained by the optimal decision at $x_{-i}=0$. To attain error at most $\varepsilon$ on this bit with $0<\varepsilon<1/2$ one needs
   $$
     \Delta_0\ \ge\ c_i\ \ge\ \frac1\beta\ln\!\frac{1-\varepsilon}{\varepsilon}.
   $$
   Thus $\varepsilon=O(1/n)$ on a designated physical bit requires $\Delta_0=\Omega(\beta^{-1}\log n)$ in this decomposition.
3. Suppose $U_L=H_{\rm Had}^{\otimes |L|}D H_{\rm Had}^{\otimes |L|}$ is an IQP circuit with $D$ diagonal and $H_{\rm Had}$ the Hadamard gate. Put $p=(1+e^{2\beta\Delta_0})^{-1}$. For some $I\subseteq L$ with
   $$
     |I|\ \ge\ \left\lceil \frac{|L|}{\Delta_0(k_0-1)+1}\right\rceil,
   $$
   the computational-basis output $(z_L,x_F)$ admits a joint representation
   $$
     z_L=\tilde z_L\oplus(e_I,0_{L\setminus I}),\qquad
     e_I\sim{\rm Bern}(p)^{\otimes |I|},
   $$
   where $e_I$ is independent of $(\tilde z_L,x_F)$.

**Proof.** For part 1, fix $x_{-i}$ and write $x^{(b)}$ for its completion with $x_i=b$. Only terms touching $i$ can change, each by at most two in diagonal expectation. Consequently $|H_0(x^{(0)})-H_0(x^{(1)})|\le2d_i$ and for either $b$,
$$
 \mu(x_i=b\mid x_{-i})=
 \frac1{1+\exp\{\beta[H_0(x^{(b)})-H_0(x^{(1-b)})]\}}
 \ \ge\ \frac1{1+e^{2\beta d_i}}.
$$
A randomized decision has conditional error at least the smaller of the two conditional probabilities. Averaging proves the bound.

For part 2, the $j$-th conjugated term has value $(M^{-1}x)_j\in\{0,1\}$, so flipping $x_i$ changes exactly $c_i$ terms, each by one in absolute value. The energy difference is at most $c_i$. The two completions of $x_{-i}=0$ have energies $0$ and $c_i$, which gives the stated conditional equality. The formula in $q$ follows from $q/(1-q)=e^{-\beta}$. Solving the error inequality for $c_i$ proves the degree requirement.

For part 3, join two data vertices when they share an interaction. A greedy independent set $I$ has the indicated size because the maximum graph degree is at most $\Delta_0(k_0-1)$. Each interaction contains at most one vertex in $I$, so
$$
 H_0(x)=H_{\rm rest}(x_{-I})+\sum_{i\in I} f_i(x_i,x_{-I}).
$$
Conditional on $x_{-I}$ the inputs in $I$ are independent. Their parameters $q_i=\mu(x_i=1\mid x_{-I})$ lie in $[p,1-p]$ by part 1's conditional bound. Draw $x_{-I}$ from its marginal and independently given $x_{-I}$ draw $\tilde x_i\sim{\rm Bern}((q_i-p)/(1-2p))$. Take fresh independent flips $e_I$ of rate $p$. Then $(\tilde x_I\oplus e_I,x_{-I})$ has law $\mu$ since a flip changes the parameter back to $q_i$. Each $X_i$ commutes with $U_L$ because conjugation by the Hadamards turns $X_i$ into a diagonal $Z_i$ at $D$. Measuring the unflipped input after $U_L$ gives $\tilde z_L$, and the flips simply XOR the stated coordinates of the outcome. $\square$

**Comparison with the star.** For the star, $M^{-1}=M$ and $c_1=r$. The error upper bound in Section 1 is $\exp[-r\ln\cosh(\beta/2)]$. It suffices to take $r\ge\ln(1/\varepsilon)/\ln\cosh(\beta/2)$, rounded up to an odd integer if needed. This matches the logarithmic order of the necessary bound for that physical-bit task. The degree in N1 is that of the specified $H_0$, before conjugation by $U$.

**Scope.** The proof compares two strings differing only at $i$. For a collective logical bit $g(x_L)$, these strings may have the **same** logical value. N1 therefore gives no such error floor for decoding $g$ from the flags. In particular, N1 does not rule out bounded-degree classical encodings in general. Part 3 describes a distributional coupling. It gives neither a lower bound on decoded logical error nor a simulation algorithm for the circuit.

**Finite check on an Ising torus.** Set $U=I$ and put $H_0=-\sum_{uv} Z_uZ_v$ on the nearest-neighbor $4\times4$ square torus (32 edges, degree 4) at $\beta=\ln 2$. Label sites by $(a,b)\in\mathbb Z_4^2$. Use as data the seven sites with $a+b$ even other than $(0,0)$, and as flags the remaining nine sites. Both majorities are tie-free and unbiased by global spin-flip symmetry. Let $g=\operatorname{Maj}(x_L)$ and estimate $g$ by $\operatorname{Maj}(x_F)$.

For a string $x$ let $c(x)$ count disagreeing edges. Since $H_0(x)=-32+2c(x)$, integer weights $w(x)=4^{32-c(x)}$ are proportional to the Gibbs weights. Summing all $2^{16}$ strings gives
$$
 \Pr[\operatorname{Maj}(x_F)\ne g]
 =\frac{\sum_x w(x)\mathbf 1[\operatorname{Maj}(x_F)\ne g]}{\sum_x w(x)}
 =\frac{5267571451109378}{39645684046108565506}
 \simeq 0.0001328662 .
$$
N1's lower bound for an individual physical bit is $1/(1+e^{8\beta})=1/257\simeq0.0038910506$. For $i=(0,2)$ the optimal error given **all** other spins is $\sum_{x_{-i}}\min_b w(x^{(b)})/\sum_x w(x)\simeq0.0052827830$. The function `test_torus_majority` in [the verification script](verify_pc009988.py) compares the risks using integers before rounding. In this example the data bits are conditionally independent given the flags because no two data sites are adjacent. The example distinguishes physical and collective targets at one finite size. It makes no assertion about asymptotic decoding rates or sampling hardness.

---

## 3. Theorem N2 — IQP outputs with exact linear-code support

Consider a different strategy, in which the output is constrained to a binary linear code before noise is applied. We ask which phase functions permit such support. Write
$$
 U=H_{\rm Had}^{\otimes N}\operatorname{diag}(g)H_{\rm Had}^{\otimes N},
 \qquad g(x)=e^{i\phi(x)},\qquad
 \phi(x)=\sum_{|S|\le k_D}\theta_S\prod_{j\in S}x_j
$$
with $k_D\ge1$ and $\theta_S\in\mathbb R$. Let $N(i)$ consist of the other variables sharing a nonzero monomial with $i$. Put $s=\max_i|N(i)|$. If each variable occurs in at most $d$ nonzero monomials of size at least two, $s\le d(k_D-1)$. All codes, dot products and check matrices below are binary. The distance $d(C)$ is the least nonzero weight in $C$, with an empty minimum taken as infinity.

**Theorem N2.** Assume that $P_U(z)=|\langle z|U|0^N\rangle|^2$ vanishes outside a linear code $C_X$. Let
$$
 R_i(x)=g(x\oplus e_i)/g(x).
$$
Its Fourier support is contained in the words of $C_X$ supported on $N(i)\cup\{i\}$. If $\theta_S\in\pi\mathbb Z$ for every nonempty $S$, this support is contained in the words of $C_X$ supported on $N(i)$ alone.

**Proof.** The output amplitude at $z$ is
$$
 \widehat g(z)=2^{-N}\sum_x(-1)^{z\cdot x}g(x).
$$
By Fourier inversion, support in $C_X$ is equivalent to invariance under translations by $C_X^\perp$. Indeed, every character indexed by $C_X$ is unchanged by such translations, and invariance forces $\widehat g(z)=(-1)^{z\cdot h}\widehat g(z)$ for every $h\in C_X^\perp$. This same invariance holds for $R_i$. Also,
$$
 R_i(x)=\exp\!\left(i(1-2x_i)
     \sum_{S\ni i}\theta_S\prod_{j\in S\setminus\{i\}}x_j\right).
$$
Thus $R_i$ depends only on $i$ and its neighbors. The prefactor $1-2x_i$ in the exponent has no effect for coefficients in $\pi\mathbb Z$. A Fourier coefficient involving an unused variable vanishes by summing over that variable. Combining these restrictions proves the statement. $\square$

### Corollary 2a. Classical distance

If $d(C_X)>s+1$, or if $\theta_S\in\pi\mathbb Z$ for all $S\ne\emptyset$ and $d(C_X)>s$, then
$$
 g(x)=g(0)\prod_j e^{i\theta_{\{j\}}x_j}.
$$
In particular, $U|0^N\rangle$ is a product state.

**Proof.** In either case N2 leaves only the zero Fourier mode of each $R_i$, so $R_i$ is constant, equal to $R_i(0)=e^{i\theta_{\{i\}}}$. Starting at $0^N$, flip the coordinates in the support of $x$ one by one. Multiplying the ratios gives the formula. The diagonal operator therefore factors up to an overall phase, as do the two Hadamard layers. $\square$

The extra one in the real-phase condition is necessary. For $C_X=\{00,11\}$ and $\phi(x)=(\pi/2)(x_1+x_2)+\pi x_1 x_2$, the phase values are $(1,i,i,1)$. Here $d(C_X)=2=s+1$ and the output is the entangled state $\tfrac{1+i}{2}|00\rangle+\tfrac{1-i}{2}|11\rangle$.

### Corollary 2b. CSS logical distance

Let $C_Z^\perp\subseteq C_X$ define a CSS code. Suppose $\theta_S\in\pi\mathbb Z$ for all $S\ne\emptyset$ and
$$
 d_Z^{\log}:=\min_{w\in C_X\setminus C_Z^\perp}\operatorname{wt}(w)>s.
$$
On each coset $x_0+C_Z$ the phase is a constant times a sign character. In other words, some $c_{x_0}\in\mathbb F_2^N$ satisfies
$$
 g(x_0\oplus u)=g(x_0)(-1)^{c_{x_0}\cdot u}\qquad (u\in C_Z).
$$

**Proof.** By N2 each Fourier index of $R_i$ lies in $C_X$ and has weight at most $s$. By logical distance it lies in $C_Z^\perp$. Hence $R_i(x\oplus u)=R_i(x)$ for $u\in C_Z$. For $v\in C_Z$ follow a path of single-bit flips from $x_0$ to $x_0\oplus v$ and its translate by $u$. The products of ratios coincide, so
$$
 \frac{g(x_0\oplus u\oplus v)}{g(x_0\oplus u)}
   =\frac{g(x_0\oplus v)}{g(x_0)}.
$$
It follows that $u\mapsto g(x_0\oplus u)/g(x_0)$ is a homomorphism into $\{1,-1\}$. Extend the associated binary linear functional from a basis of $C_Z$ to a basis of the full space. This yields $c_{x_0}$. $\square$

### Corollary 2c. Quadratic sign phases

Under the assumptions of Corollary 2b, suppose that up to a constant the phase is $\pi(a\cdot x+f_Q(x))$, where $f_Q(x)=\sum_{i<j}Q_{ij}x_ix_j$ with $Q=Q^T$ and zero diagonal. Let $H_Z$ be a full-row-rank parity-check matrix of $C_Z$ with right inverse $G$. Then
$$
 Q=H_Z^T M H_Z,\qquad M=G^T QG .
$$
One can choose the same character $c_0$ on every coset, and $\operatorname{supp}(P_U)\subseteq c_0+\operatorname{im}(H_Z^T)$. The circuit uses only Hadamard, $Z$ and CZ gates up to phase, so its output is a stabilizer state.

**Proof.** Here $R_i(x)=(-1)^{a_i+Q_{i,*}\cdot x}$. By the proof of Corollary 2b each row of $Q$ is in $C_Z^\perp=\operatorname{rowspan}(H_Z)$. Thus $Q=QGH_Z$. Transposing and using symmetry gives $Q=H_Z^TG^TQ$, and substituting $Q=QGH_Z$ yields $Q=H_Z^TG^T Q G H_Z$. For $u\in C_Z=\ker H_Z$, we have $Qu=0$, so
$$
 f_Q(x\oplus u)=f_Q(x)+f_Q(u)+x^TQu=f_Q(x)+f_Q(u)\pmod2 .
$$
In particular $f_Q$ restricted to $C_Z$ is a linear functional $c_Q\cdot u$. Take $c_0=a\oplus c_Q$. Translating by $u$ in the Fourier sum forces $z\cdot u=c_0\cdot u$ for every $u\in C_Z$ whenever $\widehat g(z)\ne0$, proving the support assertion. $\square$

**Noise on a syndrome bit.** For any encoding $z=c_0\oplus H_Z^Ty$ whose check rows have weight at most $w$, let $\tilde z$ be the result of independent output flips at rate $0<q<1/2$. Write $P_y$ for the channel law at fixed input $y$. Changing only bit $f$ of $y$ changes at most $w$ coordinates of $z$. Each changed coordinate multiplies the likelihood by $q/(1-q)$ or its reciprocal, giving
$$
 R^{-1}\le\frac{P_{y\oplus e_f}(\tilde z)}{P_y(\tilde z)}\le R,
 \qquad R=\left(\frac{1-q}{q}\right)^w .
$$
For the equally likely pair $y,y\oplus e_f$ the optimal error is $\frac12\sum_{\tilde z}\min(P_y(\tilde z),P_{y\oplus e_f}(\tilde z))\ge 1/(1+R)$, because pointwise the smaller likelihood is at least the sum divided by $1+R$. This also lower-bounds minimax error over the pair. The Bayes statement fixes the other input bits and uses equal priors for the two alternatives. It gives no such bound for arbitrary correlated priors.

**Distance control.** In the Steane $[[7,1,3]]$ example of Section 7, $C_X=C_Z$ is the Hamming code with check columns the binary representations of $1,\ldots,7$. Let $a,b$ be the indicators of $\{1,2,3\}$ and $\{1,4,5\}$. The sign $(-1)^{(a\cdot x)(b\cdot x)}$ is invariant under $C_X^\perp$ since $a,b\in C_X$. Here $s=4$ exceeds $d_Z^{\log}=3$. The vectors $a$ and $b$ agree as functionals on $C_Z$ since $a\oplus b\in C_Z^\perp$. Their product in the exponent is affine on each coset, with a character that can vary. Translation by the all-ones word changes the sign at $x=0$ but preserves it at $x=e_2$. This example lies outside the distance hypothesis.

---

## 4. Theorem 3 — Transversal CCZ errors and local moments

Let a CSS code on $m$ physical qubits encode one logical qubit, with $C_Z^\perp\subseteq C_X$ and $C_X^\perp\subseteq C_Z$. We use
$$
 d_Z^{\log}=\min_{w\in C_X\setminus C_Z^\perp}\operatorname{wt}(w),\qquad
 d_X^{\log}=\min_{w\in C_Z\setminus C_X^\perp}\operatorname{wt}(w).
$$
Choose $\ell_Z\in C_X\setminus C_Z^\perp$ and $\ell_X\in C_Z\setminus C_X^\perp$ with $\ell_X\cdot\ell_Z=1$, and write $\ell(c)=\ell_Z\cdot c$ on $C_Z$. The logical $X$ eigenstates are
$$
 |+_L\rangle=|C_Z|^{-1/2}\sum_{c\in C_Z}|c\rangle_Z,\qquad
 |-_L\rangle=Z^{\ell_Z}|+_L\rangle.
$$
Assume that a transversal CCZ on blocks $i,j,k$ has phase $(-1)^{\ell(c_i)\ell(c_j)\ell(c_k)}$ on $|c_i,c_j,c_k\rangle_Z$ for all $c_i,c_j,c_k\in C_Z$. In physical coordinates the gate is the product, over $a=1,\ldots,m$, of CCZ on $(i,a),(j,a),(k,a)$.

Take a 3-uniform hypergraph $([n],E)$ of maximum degree $\Delta_H$ and let $U$ be the product of the transversal gates for its triples. Prepare $|\Psi\rangle=U|+_L\rangle^{\otimes n}$. Measure every qubit in the $X$ basis and decode each block with the same map $\mathrm{Dec}:\mathbb F_2^m\to\{0,1\}$ satisfying $\mathrm{Dec}(b)=\ell_X\cdot b$ on $C_X$. Let $\Pi_r$ denote the projector onto physical $X$-basis outcomes decoded to $r\in\mathbb F_2^n$.

**Theorem 3.**

1. The ideal $X$-basis outcomes belong to $C_X^n$, and the decoded law is
   $$
    P_{\rm ideal}(r)=2^{-2n}
    \left|\sum_{y\in\mathbb F_2^n}(-1)^{\sum_{\{i,j,k\}\in E}y_i y_j y_k+r\cdot y}\right|^2 .
   $$
   For a pre-$U$ Pauli $X^xZ^z$, define
   $$
     S_i=\operatorname{supp}(z_i)\ \cup\
          \bigcup_{\{i,j,k\}\in E}
          \bigl(\operatorname{supp}(x_j)\cup\operatorname{supp}(x_k)\bigr)
   $$
   using all triples incident on $i$. The propagated error $E_{x,z}=U X^x Z^z U^\dagger$ is $X^x U_D$ with $U_D$ diagonal and supported within the sites $(i,a)$ with $a\in S_i$. Suppose that for each block $i$, each $b\in C_X$ and every $f$ supported within $S_i$, $\mathrm{Dec}(b\oplus f)=\mathrm{Dec}(b)$. Then
   $$
    E_{x,z}^\dagger\Pi_r E_{x,z}|\Psi\rangle=\Pi_r|\Psi\rangle
   $$
   for every $r$. The decoded TV change is exactly zero for these errors.
2. With each input block maximally mixed **on the logical qubit**, the output is uniform, $P_{\rm mix}(r)=2^{-n}$. For any operator $O$ on one block, the two logical $X$ eigenstates have equal diagonal expectations if $|\operatorname{supp}(O)|<d_X^{\log}$, and $\langle +_L|O|-_L\rangle=0$ if $|\operatorname{supp}(O)|<d_Z^{\log}$. In particular, for a $k$-local Hamiltonian $H_i$ on that block,
   $$
     \langle +_L|H_i^j|+_L\rangle=\langle -_L|H_i^j|-_L\rangle
       \quad\text{for integers } j\ge0\text{ with }jk<d_X^{\log}.
   $$

**Proof of part 1.** In one block, write $c_i=y_i\ell_X\oplus s_i$ with $y_i=\ell(c_i)$ and $s_i\in C_X^\perp$. Transversality makes the gate phase depend only on $y$. For the amplitude of a physical $X$-basis word $b=(b_1,\ldots,b_n)$ the sum over $s_i$ is
$$
 \sum_{s_i\in C_X^\perp}(-1)^{b_i\cdot s_i}
   = |C_X^\perp|\mathbf 1[b_i\in C_X].
$$
Thus the amplitude vanishes outside $C_X^n$. For $b$ inside $C_X^n$ it is the sum in the ideal-law formula at $r=\mathrm{Dec}(b)$ times $2^{-nm/2}|C_Z|^{-n/2}|C_X^\perp|^n$. There are $|C_Z^\perp|^n$ such words for each $r$, since each logical label fixes one coset of $C_Z^\perp$ in each $C_X$. Using $|C_Z|=2|C_X^\perp|$ and $|C_Z||C_Z^\perp|=2^m$ gives the normalization $2^{-2n}$ after squaring and summing.

For a physical $Z$-basis word $u$, let $F(u)=\sum_{\{i,j,k\}\in E}\sum_a u_{i,a}u_{j,a}u_{k,a}$ over $\mathbb F_2$. Then
$$
 E_{x,z}|u\rangle_Z=(-1)^{z\cdot u+F(u)+F(u\oplus x)}|u\oplus x\rangle_Z .
$$
For one triple and coordinate, suppressing $a$, the terms in $F(u)+F(u\oplus x)$ containing $u_i$ are exactly $u_i(x_j u_k+x_k u_j+x_j x_k)$. They vanish unless a neighboring $X$ mask is nonzero there. The $z\cdot u$ term adds only $\operatorname{supp}(z_i)$. This proves the support inclusion even for simultaneous flips on two or three blocks.

Expand the resulting diagonal $U_D$ in Pauli strings $Z^f$. Each $f_i$ is supported within $S_i$. For $b\in C_X^n$,
$$
 \Pi_r Z^f|b\rangle_X
 =\mathbf 1[\mathrm{Dec}(b)=r]|b\oplus f\rangle_X
 =Z^f\Pi_r|b\rangle_X
$$
by the correction hypothesis. Linearity gives this identity for $U_D$ on the ideal support. Also $X^x$ commutes with $\Pi_r$ because both are diagonal in the $X$ basis. It follows that $\Pi_r E_{x,z}|\Psi\rangle=E_{x,z}\Pi_r|\Psi\rangle$, giving the claim by unitarity.

For a nearest-codeword decoder followed by logical readout, $2|S_i|<d_Z^{\log}$ suffices. Indeed, both the original word and the nearest codeword lie within $|S_i|$ of the received word. Different logical labels would require their distance to be at least $d_Z^{\log}$. Under independent pre-gate Pauli errors across sites, with marginal flip probabilities $q_X,q_Z$, at most $2\Delta_H$ other sites contribute to a given $S_i$ at coordinate $a$, so
$$
 \Pr[a\in S_i]\le 1-(1-q_Z)(1-q_X)^{2\Delta_H}\le q_Z+2\Delta_H q_X .
$$
This is a per-coordinate estimate. The zero-TV statement is conditional on correction, and the estimate alone does not give a decoding threshold.

**Proof of part 2.** A maximally mixed logical input is the uniform mixture of $|+_L\rangle$ and $Z^{\ell_Z}|+_L\rangle$. The latter $Z$ operation commutes with $U$ and adds $\ell_Z$ to the $X$-basis word, toggling its logical label. Thus $P_{\rm mix}(r)=2^{-n}\sum_a P_{\rm ideal}(r\oplus a)=2^{-n}$.

For a Pauli $X^u Z^v$ on one block, a shift by $u$ takes $C_Z$ to a disjoint coset unless $u\in C_Z$. Otherwise the sum of $(-1)^{v\cdot c}$ over $C_Z$ is $|C_Z|$ for $v\in C_Z^\perp$ and zero elsewhere. Inserting the phases for $|-_L\rangle$ gives
$$
 \begin{aligned}
 \langle +_L|X^u Z^v|+_L\rangle-\langle -_L|X^u Z^v|-_L\rangle
 &= (1-(-1)^{\ell_Z\cdot u})\mathbf 1[u\in C_Z]\mathbf 1[v\in C_Z^\perp],\\
 \langle +_L|X^u Z^v|-_L\rangle
 &=\mathbf 1[u\in C_Z]\mathbf 1[v\in\ell_Z+C_Z^\perp].
 \end{aligned}
$$
The first line can be nonzero only for $u\in C_Z\setminus C_X^\perp$, and the second only for $v\in C_X\setminus C_Z^\perp$. Expanding $O$ in the Pauli basis proves the two weight bounds. Each product of $j$ local terms in $H_i^j$ acts on at most $jk$ sites, proving equality of the stated moments. $\square$

The moment identity concerns a Hamiltonian on one block. It supplies no general conclusion about the full Gibbs weights of the two states. In the $[[15,1,3]]$ Reed–Muller check, $C_X^\perp$ is the $[15,4,8]$ simplex code, $C_Z$ adds the all-ones word to its generators, and $C_X$ is the $[15,11,3]$ Hamming code. We may take $\ell_X=\ell_Z=\mathbf 1^{15}$, with $d_Z^{\log}=3$ and $d_X^{\log}=7$.

---

## 5. Theorem N4 — An explicit lower bound on local Gibbs marginals

**Prior form.** [Bakshi, Liu, Moitra and Tang, arXiv:2310.02243, Corollary 2.14, “No small local marginals”](https://arxiv.org/abs/2310.02243v2) give a bound of the form
$$
 \operatorname{Tr}(A^2\rho_\beta)\ \ge
 e^{-c-c'\beta}\max_Q \sigma_Q^2,\qquad A=\sum_Q \sigma_Q Q,
$$
for real bounded-locality nonidentity Pauli sums. The constants depend on the localities and maximum degrees of the two term-overlap graphs. This already gives a size-independent lower bound for a projector on a fixed number of sites.

To see the specialization, let $P_S$ project onto one state on $t$ sites and act as the identity elsewhere. Adjoin a free qubit $b$ and use $A=P_S\otimes Z_b$. Its square is $P_S\otimes I_b$, and the added qubit is maximally mixed. Thus the left side is the original projector probability. The expansion of $A$ has at most $4^t$ terms of locality at most $t+1$. The coefficient of $Z_b$ alone is $2^{-t}$ by the normalized trace of $P_S$, so $\max_Q\sigma_Q^2\ge 4^{-t}$.

For fixed $k,\Delta$, expanding each $h_a$ into at most $4^k$ Pauli strings keeps the overlap degree bounded. Each coefficient has magnitude at most $\|h_a\|\le1$ by the normalized trace formula. Drop scalar terms, which leave the Gibbs state unchanged. A given nonidentity Pauli string can receive contributions from at most $\Delta$ terms since all must meet a site in its support. With $B=\max(1,\Delta)$, using $H/B$ at inverse temperature $B\beta$ therefore meets the unit-coefficient convention. The corollary gives a lower bound $4^{-t}e^{-c-c'B\beta}$ with constants independent of the total number of qubits.

**Theorem N4 (explicit constants for projectors).** Suppose $H=\sum_a h_a$ on $N$ qubits has $\|h_a\|\le1$ and each site belongs to at most $\Delta$ terms. For any $\beta>0$, any subset $S$ of $t$ sites and any unit vector $|\psi\rangle$ on $S$, set $P_S=|\psi\rangle\langle\psi|\otimes I_{\bar S}$. Then
$$
 \operatorname{Tr}(P_S\rho_{\beta,H})\ \ge\ 2^{-t}e^{-2\beta t\Delta}.
$$
Equivalently, the reduced Gibbs state on $S$ has smallest eigenvalue at least this large. No commutation condition on the terms is needed. We give a direct proof to make the constants explicit.

**Proof.** Write $H=I_S\otimes K+V=:H_{\rm out}+V$, where $V$ is the sum of the terms meeting $S$. By the triangle inequality $\|V\|\le t\Delta$. By the eigenvalue min–max principle the ordered eigenvalues satisfy $\lambda_j(H)\ge\lambda_j(H_{\rm out})-t\Delta$. Thus
$$
 Z(H)=\operatorname{Tr} e^{-\beta H}
 \le e^{\beta t\Delta}Z(H_{\rm out})
 =2^t e^{\beta t\Delta}\sum_m e^{-\beta E_m},
$$
where $K|\phi_m\rangle=E_m|\phi_m\rangle$ in an orthonormal eigenbasis. For $|u_m\rangle=|\psi\rangle\otimes|\phi_m\rangle$, scalar Jensen applied to the spectral measure of $H$ in $|u_m\rangle$ gives
$$
 \langle u_m|e^{-\beta H}|u_m\rangle
 \ge e^{-\beta\langle u_m|H|u_m\rangle}
 \ge e^{-\beta t\Delta}e^{-\beta E_m}.
$$
The left side summed over $m$ is $\operatorname{Tr}(P_S e^{-\beta H})$. Dividing by the partition-function upper bound proves the claim. $\square$

For any proper acceptance projector $\Pi$ on $S$, choose a unit vector in its kernel. The rejection operator $I-\Pi$ dominates the corresponding rank-one projector, so a nontrivial stabilizer or parity check fails with probability at least $2^{-t}e^{-2\beta t\Delta}$. This is $\Omega(1)$ for **fixed** $t,\beta,\Delta$. The bound alone gives no logical error floor for a decoder correcting check violations.

For $t=1$ and $H=\Delta Z_i$ written as $\Delta$ unit terms, the higher-energy outcome $|0\rangle$ has probability $(1+e^{2\beta\Delta})^{-1}$. Its ratio to $\tfrac12 e^{-2\beta\Delta}$ tends to two as $\beta\Delta\to\infty$.

---

## 6. Scope of the results

| Construction or test | Assumptions | Conclusion |
|---|---|---|
| Chain with energy $x_1+\sum_{j=2}^r(x_{j-1}\oplus x_j)$ | $r\ge2$, degree at most two | For the **physical root bit** $x_1$, N1(2) gives error at least $(1+e^{2\beta})^{-1}$ since $c_1=2$. |
| Binary tree with a root term and parent–child XOR terms | At most two children per node | The root belongs to at most three terms. N1(2) gives error at least $(1+e^{3\beta})^{-1}$ for **that physical bit**. |
| Diagonal encoding, including expander or nonlinear constructions satisfying N1 | Bounded $\Delta_0$, untouched flags | N1(1) gives error at least $(1+e^{2\beta\Delta_0})^{-1}$ for **one physical input bit**, even with all other inputs revealed. N1(3) gives a coupling for IQP readout. |
| Logical bit stored collectively in the data | For example, the degree-four Ising torus in Section 2 | **Outside N1's recovery bound.** The flag majority predicts the data majority with error approximately $0.0001328662$ in that example. Bounded-degree classical encodings are not ruled out in general. |
| IQP with exact code support | Distance and phase hypotheses of N2 | Corollary 2a gives a product state. Corollary 2b gives a sign character up to phase on each $C_Z$ coset. |
| Quadratic sign phases and syndrome bits | Corollary 2c, bounded row weight, independent output noise | The state is a stabilizer state. The likelihood bound applies to two inputs differing only in one syndrome bit. |
| Transversal CCZ on CSS blocks | Decoder corrects the indicated supports | Theorem 3 gives zero decoded TV change for these errors. Maximally mixed logical inputs give uniform outputs. Local Hamiltonians on one block have equal low-order moments in the two logical $X$ eigenstates. |
| Direct enforcement of a nontrivial local check in a Gibbs state | Fixed $t,\beta,\Delta$ | N4 bounds the failure probability of that individual check. |

**Remaining question.** The Ising sampling result in Section 1 addresses classical hardness with the instance supplied as input. The question pursued here is whether a uniform family of bounded-degree, bounded-locality Hamiltonians at constant temperature can have **both** efficient quantum preparation and classical hardness at inverse-polynomial TV error under the stated complexity assumptions. Our results give neither such a construction nor an impossibility proof. Collective encoding, approximate code support and different preparation circuits remain outside the corresponding arguments. In particular, a hardness argument for noisy $\mathcal F_1$ would have to justify the required error tolerance. We draw no such conclusion from anticoncentration alone.

---

## 7. Reproducible checks

Run [`verify_pc009988.py`](verify_pc009988.py) with Python 3.10 or later and NumPy from the directory containing this file. Use the default Python mode so assertions run.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 verify_pc009988.py
```

These are finite checks. The sampling-hardness implication in Section 1 uses the cited theorem.

### N1 and the torus example

The script enumerates input strings for stars, paths, binary trees and other small encoders. It also compares the joint output of a four-qubit IQP circuit and two flags with the law reconstructed using independent flips.

For the torus, `test_torus_majority` sums integer weights for all 65,536 configurations. It checks the single-bit bound on every pair of completions and computes the two different estimation errors in Section 2. As a cross-check, `torus_by_sublattice` fixes the eight odd sites in all $2^8$ ways. If an even site has $j$ neighbors equal to one, its weights for zero and one are $4^{4-j}$ and $4^j$. Multiplying the seven data factors $4^{4-j}+4^j y$ and reading off powers of $y$ sums the weights by number of data ones. Summing over the extra flag at $(0,0)$ gives the same totals. The two calculations must agree exactly.

### N2 and the distance conditions

For the $[6,3,3]$ code, the script solves the binary linear constraints for invariance under $C_X^\perp$. It checks all 64 invariant polynomials of degree at most two with zero constant term. All 56 nonlinear cases have $s\ge3$. It also checks the Bell example, quadratic sign phases on the Shor code and the Steane example outside the distance hypothesis. The last check uses all 16 words of $C_Z$.

### Theorem 3 and a control outside the correction radius

On the $[[15,1,3]]$ Reed–Muller code, the script checks transversality, decoding on all 2,048 words of $C_X$ and both logical distances. For the 64 Pauli masks on a single transverse triple, it compares the propagated phase calculation with direct matrix conjugation.

Independently, `direct_tv` computes the decoded law by applying the errors **before** the gate. For $c_i\in C_Z$ write $c_i$ using the five generator coefficients of that block. A physical $X$-basis outcome $b_i$ enters the amplitude through the four syndrome bits and its parity, which are its five dot products with the generators. The extra factor $(-1)^{b_i\cdot x_i}$ has unit modulus and is constant throughout that sum. Each five-bit index has $2^{10}$ preimages, all with the same decoded label. A Walsh transform of the $32^3$ input signs $(-1)^{z\cdot c+F(c\oplus x)}$ therefore suffices. Squared unnormalized coefficients divided by $32^6$ give the index probabilities. Integer arithmetic gives zero decoded TV change for all 64 patterns.

For a control, flip coordinates 0 and 1 of the first block with $X$. This induces two CZ gates on blocks 2 and 3. Their expansion in $Z$ strings has 16 terms of squared coefficient $1/16$. The shifted supports are disjoint since the classical code has distance three and distinct shifts differ on one or two sites in some block. The decoder toggles a logical bit exactly when both coordinates of its block flip. Thus logical bits 2 and 3 flip independently with probability $1/4$. The ideal law has probability $9/16$ at $000$ and $1/16$ elsewhere, giving TV distance $(9/16-1/16)(1-(3/4)^2)=7/32=0.21875$, also recovered by `direct_tv`.

### N4 and reduced eigenvalues

The script first checks the higher-energy outcome for $H=\Delta Z_i$. It then diagonalizes two noncommuting rings on $n=4,5$ sites with indices taken modulo $n$,
$$
 H_n=\sum_{i=0}^{n-1}\left(\frac{n-i}{n}Z_i+(-1)^i\frac{i+2}{n+1}X_iY_{i+1}\right).
$$
Counting the fields and edges separately gives $\Delta=3$. For $\beta\in\{0.1,0.5,1,2,3\}$ and every subset of size $t=1,2,3$ it computes the smallest reduced eigenvalue. Over the 195 reduced states the minimum ratio to $2^{-t}e^{-2\beta t\Delta}$ is approximately $1.641176$ at $n=5$, $\beta=0.1$, $S=\{0\}$. The eigenvalue calculations use floating point. The general bound follows from Section 5.

## 8. References

- **[Hay26]** Ryu Hayakawa, [*Postselection in Thermal Correlations: The Sign of Spin Influence in the Ising Model at Fixed Temperature*](https://arxiv.org/abs/2612.31234v1), arXiv:2612.31234v1, Theorem 1 and Corollary 1.
- **[SS12]** Allan Sly and Nike Sun, [*The computational hardness of counting in two-spin models on $d$-regular graphs*](https://arxiv.org/abs/1203.2602v1), FOCS 2012, arXiv:1203.2602v1, Theorems 1 and 2.
- **[KL]** Richard M. Karp and Richard J. Lipton, *Some connections between nonuniform and uniform complexity classes*, STOC 1980, pp. 302–309; and [*The Karp–Lipton theorem*](https://pages.cs.wisc.edu/~jyc/02-810notes/lecture10.pdf), Jin-Yi Cai, CS 810, Lecture 10, Theorem 1.
- **[RW26]** Joel Rajakumar and James D. Watson, [*Gibbs Sampling gives Quantum Advantage at Constant Temperatures with $O(1)$-Local Hamiltonians*](https://arxiv.org/abs/2408.01516v4), Quantum 10, 1981 (2026), arXiv:2408.01516v4, Sections 3 and 6 and Appendix C.
- **[NRYZG26]** Jon Nelson, Joel Rajakumar, Chao Yin, Yifan F. Zhang and Michael J. Gullans, [*A polynomial-time classical sampler for noisy quantum circuits from statistical mechanics*](https://arxiv.org/abs/2610.00548v2), arXiv:2610.00548v2, Section 1.3 and footnote 4.
- **[BLMT]** Ainesh Bakshi, Allen Liu, Ankur Moitra and Ewin Tang, [*Learning quantum Hamiltonians at any temperature in polynomial time*](https://arxiv.org/abs/2310.02243v2), STOC 2024, arXiv:2310.02243v2, Corollary 2.14 (“No small local marginals”).
