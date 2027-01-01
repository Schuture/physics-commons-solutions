# A mode mixing law and the distinction between types of noise

**Status. Proved.** Use [THEORY.md](THEORY.md) throughout. The comparison camera always sees (1) directly, without the extra mode-processing device. This file places an imperfect transformation between that state and the observer in the mode arm. All its input modes and the order of operations are specified. A later section treats detector readout. All losses are charged. No claim about a noisy optical channel is inferred from a particular readout's failure.

## 1. A distribution-free threshold for calibrated random mode errors

On **each** photon apply a random unitary $U$ on the pupil. Only the law is known. The realized $U$ is independent between photons and unrecorded. The receiving apparatus acts *after* this channel. Allow any joint quantum measurement there. Write $n_Q(\mathcal E)$ for the cost, $\mathcal E(R)=\mathbb E U R U^*$. With deterministic calibration absorbed in known unitaries, a useful class of tolerances is
$$
 \mathbb E\|U-I\|_{\rm op}^2\le c,\qquad 0\le c\le 1/64.
$$
This $c$ is a **power** tolerance. It bounds the expected power lost from any input mode to its orthogonal complement. We assume strong measurability. The threshold for a guarantee across this class, with the channel law supplied to the receiver, is
$$
 \boxed{\displaystyle \sup_{\mathcal E}\eta_Q n_Q(\mathcal E)
       \doteq a^{-2m}(F+c).}                                      \tag{S1}
$$
Even a single explicit family of small random two-mode rotations attains the worst scaling. In fact the same conclusion holds for the narrower class with $\|U-I\|^2\le c$ almost surely. The upper bound also holds with the first assumption weakened to $\|\mathbb E(U-I)^*(U-I)\|\le c$ for unitaries, as the proof shows.

In the ideal input model the crossover power is thus $(\Delta/m)^{2\lfloor m/2\rfloor}$ at the precision of $\doteq$. For an amplitude tolerance take the square root. If $c=\exp[-\lambda m\log(m/\Delta)+o(m\log(m/\Delta))]$, $\lambda\ge0$, the coefficient of $m\log(m/\Delta)$ for the mode arm at fixed efficiency is
$$
 \max(1,\,2-\lambda).
$$
A bounded or polynomially decreasing broad leakage floor gives the camera exponent. A fixed **known** unitary has no such effect if its inverse can be applied. This follows by conjugating the POVM and holds for any size of unitary. Thus total crosstalk alone cannot specify the result for a particular device. The next theorem quantifies an intermediate possibility.

### Proof of the uniform upper bound

Write the polar decomposition $\mathbb E U=V A$. The mean is within $\sqrt c$ of $I$ by Cauchy–Schwarz on every vector, hence invertible, and the polar factor $V$ is unitary. Also $A\le I$ and $A^2\ge(1-c)I$ by subtracting the variance around the mean from $I$. In fact $\operatorname{Re}\mathbb E U\ge(1-c/2)I$ by the unitarity identity, so $A\ge(1-c/2)I$. Undo $V$ and put $U'=V^*U$. Then $\mathbb E U'=A$ and $\mathbb E (U'-I)^*(U'-I)=2(I-A)\le c I$. On observables the corrected channel $T(K)=\mathbb E(U')^*K U'$ satisfies
$$
 \|(T-I)(K)\|\le 2c\|K\| .
$$
Expand about $I$, bounding the quadratic term by $c\|K\|$ on matrix elements by Cauchy–Schwarz. Norms here are operator norms. For each observable of THEORY §2 use $K'=T^{-1}(K)$ by the norm-convergent Neumann series. It is Hermitian and $\|K'-K\|\le 3c\|K\|$. Means are unchanged. For any pure input $v$ of norm one, the rms norm of $K'U'v$ is bounded by
$$
 \|Kv\|+(\sqrt c+3c)\|K\|.
$$
Average the square over input mixtures and apply (7) of THEORY and $\|K\|\le e^{Cm}a^{-m}$. The resulting additional variance is at most $e^{Cm} c a^{-2m}/n$ including polynomial conversion, before the efficiency factor. Compact observables remain compact under $T$ since conjugates of a finite-rank operator are norm-measurable compact operators and their norm integral is compact (approximate general compact operators in norm). Thus $K'$ even has a countable spectral measurement. To use a finite measurement one can approximate it in operator norm to any prescribed accuracy, for instance $e^{-m^2}$, by spectral truncation. Such an error stays negligible after the $e^{Cm}$ conversion. No computational complexity bound is claimed for a completely general channel.

## 2. Which modes get populated matters

Choose a real orthonormal polynomial basis $|J\rangle$ of the pupil adapted to total degree $j=|J|$, with $|0\rangle=1$. Use the following **fixed law**, with probabilities independent of the image. Draw $J$ with probabilities $p_J$. For $J\ne0$, rotate the bright mode and $J$ by angle $\theta$, with a relative phase uniform on $\{1,-1,i,-i\}$. Specifically the diagonal entries on that pair are $\cos\theta$ and the off-diagonal entries $\sin\theta\,\omega,-\sin\theta\,\bar\omega$. Use the identity elsewhere. For $J=0$ apply a random phase $e^{\pm i\theta}$ to mode zero with equal probabilities. Write $t=\sin^2\theta\le1/64$, $0\le\theta<\pi/2$. Then $\|U-I\|^2=2(1-\sqrt{1-t})\le 2t$ and a pure bright input leaks power $t p_J$ into each $J\ne0$. No phases, angles or indices are reported. This is a passive random-unitary model.

For $0\le \gamma\le1$ take
$$
 p_J=Z_\gamma^{-1}(j+1)^{-(d+2)} (j+1)^{-2\gamma j},
 \qquad b=m^{-\gamma}.                                           \tag{S2}
$$
Here $Z_\gamma$ normalizes the whole sequence, including index zero. More generally one can use any probabilities within factors $e^{\pm C(j+1)}$ of these, with $p_0$ bounded below. This includes ordinary geometric tails for $\gamma=0$.

**Theorem 2.** For (S2), with the jitter and skies of (1),
$$
 \boxed{\displaystyle \eta_Q n_Q(\mathcal E)\doteq
     a^{-2m}\big[F+t b^{2l}\big].}                               \tag{S3}
$$
Thus at fixed nonzero angle and width, without other noise, the quantum coefficient is $2-\gamma$. Exponentially falling power in mode degree is still broad enough to give coefficient 2. A factorially falling power gives $3/2$, and squared factorial decay gives 1. Taking $\gamma=0$ and $t=c/2$ proves the lower bound of (S1). With $b\ge w$ the additional power changes the scale at $t\simeq F/b^{2l}$ if this is in the physical range, with the log precision of (S3).

### Channel entries

Let $R$ be the input, $S=\mathcal E(R)$, $r=\sqrt{1-t}$. For $I,J\ne0$, $I\ne J$, and for $J\ne0$ respectively,
$$
 \begin{aligned}
 S_{IJ}&=[1-(1-r)(p_I+p_J)] R_{IJ},\\
 S_{0J}&=r[1-(1-r)p_J]R_{0J},\\
 S_{JJ}&=(1-tp_J)R_{JJ}+tp_J R_{00},\\
 S_{00}&=(1-t+tp_0)R_{00}+t\sum_{J\ne0}p_J R_{JJ}.
 \end{aligned}                                                   \tag{S4}
$$
These identities follow by averaging the phase, whose first and second powers have zero mean on the rotated pairs. The diagonal mixing matrix is symmetric. More precisely the channel is a sum of diagonal contractions applied on both sides of $R$, plus positive diagonal terms of total form
$$
 tR_{00}\sum_J p_J |J\rangle\langle J|
       +t\sum_{J\ne0} p_J R_{JJ}|0\rangle\langle0|.
$$
Here the random phase term at zero splits into its mean diagonal contraction $r$ and variance $t$. For the states in (1), $R_{00}$ is bounded below by an absolute constant. Indeed on $|Z|\le1/2$ the real part of the bright amplitude is at least $\cos(3/4)$, an event of probability bounded below in both dimensions.

### Proof of the converse

The $F$ bound follows by data processing from Theorem 1. For the new term we may take $b\ge w$, $t>0$. Put $\Gamma=\sum_J p_J |J\rangle\langle J|$. By (S4), $S_-\ge c_1 t\Gamma$ for a constant $c_1>0$. We show that the contrast of the two states has a triangular half whose small-index side can be factored through $\Gamma^{1/2}$ at Hilbert–Schmidt cost at most $e^{Cm}a^m b^{-l}$.

First consider the contrast $D=R_+-R_-$ **before** the channel. Its kernel is
$$
 (1-\epsilon)\exp(-\sigma^2|y|^2/2)
          \int e^{-i\Delta u\cdot y}\,d\xi(u),\qquad y=t_1-t_2
$$
in pupil arguments $t_1,t_2$. Its absolutely convergent series has no terms of degree below $m$. The sum of absolute monomial coefficients at total degree $N\ge m$ is at most
$$
 C_2^N a^m v_N^{N-m},\qquad v_N=\max(\Delta/N,\sigma/\sqrt N).
                                                                    \tag{S5}
$$
For terms of degrees $s$ from the object and $2h$ from the Gaussian, $s+2h=N$, $s\ge m$, use the bounds $N^s/s!\le e^N$, $N^h/h!\le e^N$ and the exponential-in-degree coefficient costs of the substitutions. Then $(\Delta/N)^s(\sigma/\sqrt N)^{2h}\le a^m v_N^{N-m}$. This proves (S5).

A kernel monomial of total degree $N$ has basis entries only at $i+j\le N$ and each entry is at most one in modulus. For $i\le j$, $p_I^{-1/2}\le C_3^N N^{\gamma\lfloor N/2\rfloor}$. Thus
$$
 \sum_{i\le j}|D_{IJ}|/\sqrt{p_I}
 \le e^{Cm} a^m m^{\gamma l}.                                    \tag{S6}
$$
Here and below the sum is over all indices with the given degree relation. To check convergence explicitly, polynomial multiplicities can be included in $C_4^N$. For $N=m+h$ we have $v_N\le w\sqrt{m/N}$ and
$$
 \frac{N^{\gamma\lfloor N/2\rfloor}}{m^{\gamma l}}v_N^h
 \le (N/m)^{\gamma l} N^{\gamma/2}
       [\,w m^{\gamma/2}(N/m)^{(\gamma-1)/2}\,]^h .
$$
The first factor is at most $e^{h/2}$, the next is at most $2^N$, and $\gamma\le1$. Since $w\le \min(m^{-\gamma},m^{-1/2})$ for large $m$, $w m^{\gamma/2}\le m^{-1/4}$. The geometric series now gives (S6). The bound covers superexponentially small $\Delta$.

On applying (S4), off-diagonal entries do not increase. The new diagonal entries $tp_J D_{00}$ give a weighted **squared** sum bounded by $t^2|D_{00}|^2\sum p_J$. The extra entry at zero is bounded by $t\|D\|_1\le t e^{Cm}a^m$ by (S5), since each monomial is a rank-one kernel of trace norm at most one. Thus the half $H$ of $S_+-S_-$ with $i\le j$ and half weight at equal degrees satisfies $\|\Gamma^{-1/2}H\|_{\rm HS}\le e^{Cm}a^m b^{-l}$. Use $V$ with columns $\sqrt{c_1t}\,\Gamma^{1/2}$ and a square root of the remainder, $Y^*=(c_1t)^{-1/2}\Gamma^{-1/2}H$ on the first block and zero elsewhere. Equations (8)–(9) of THEORY give the converse.

### Proof of the upper bound

Here it is essential to charge the statistical error in subtracting contributions from the bright port. For the monomial observable $K$ of degree $s$ in THEORY §2 let $p=\lfloor s/2\rfloor$, $B_s=e^{Cm}a^{-s}$. Write $K_{IJ}$ in the polynomial pupil basis. Both indices have degree at most $4m$, and
$$
 |K_{IJ}|\le B_s w^{(p-\min(i,j))_+}.                             \tag{S7}
$$
Indeed both vectors in $O$ are orthogonal to orders below $p$. In the inverse-exponential approximation $K_0$ the term of order $r'$ lowers either degree by at most $2r'$ and carries at least $2r'$ powers of $w$. The correction bound there also implies (S7).

Set
$$
 B_*=\left(w^{2l}+\sum_i\epsilon_i b_i^{2l}+t b^{2l}\right)^{1/(2l)}
$$
for $l\ge1$. We may cap it at one in all subsequent estimates, since the uncapped sum is then between one and two for large $m$. Thus $B_*\ge w\ge a$. Up to $e^{Cm}$ factors, for $j\le4m$,
$$
 S_{JJ}\le e^{Cm} B_*^{2\min(j,l)},\qquad
 t p_J\le e^{Cm} B_*^{2\min(j,l)}.                               \tag{S8}
$$
In fact $p_J\le e^{Cm}b^{2j}$ in this range since $j\log(m/(j+1))\le m/e$. For the input diagonal use Taylor orthogonality as in (7) with norm-one $|J\rangle$ through order $\min(j,l)$ and then the corresponding displacement moment bounds. For $0\le u\le l$, $\epsilon_i b_i^{2u}\le(\epsilon_i b_i^{2l})^{u/l}$, and likewise for $t$ (at $u=0$ use 1). This proves (S8) by (S4).

Solve the adjoint of (S4) for the observable $L$ with $\mathcal E^*(L)=K$. Divide the off-diagonal entries by their multipliers, all greater than $1/2$. On the diagonal solve
$$
 L_{JJ}=(K_{JJ}-tp_J L_{00})/(1-tp_J),\quad J\ne0,
 \qquad
 (1-t+tp_0)L_{00}+t\sum_{J\ne0}p_J L_{JJ}=K_{00}.
$$
The coefficient left on $L_{00}$ after substitution is at least $1-t-t^2/(1-t)>1/2$. By (S7) and (S8),
$$
 |L_{00}|\le e^{Cm} B_s B_*^p
$$
since $2\min(j,l)+(p-j)_+\ge p$ for all $j$. The diagonal contributions containing $L_{00}$ on **all** other indices have operator norm at most $2t|L_{00}|$ and can be bounded by this norm in rms, since $\operatorname{tr}S=1$. For the remaining finite matrix $L_0$, use
$$
 \sqrt{\operatorname{tr}S L_0^*L_0}\le
 \sum_J \|L_0 |J\rangle\|\sqrt{S_{JJ}}
 \le e^{Cm} B_s B_*^p .
$$
The first inequality is the triangle inequality for $\|L_0 S^{1/2}\|_{\rm HS}$. The second uses (S7), (S8) and $\min(j,l)+(p-j)_+\ge p$. Since $a^{-s} B_*^p\le a^{-m} B_*^l$, the budget calculation in THEORY §2 proves (S3). The infinite diagonal tail tends to zero and can be truncated to any desired accuracy as in §1. In this proof the calibrated mean subtraction is performed after correcting the input observable. In particular $R_{00}$ is **not** supplied.
