# A counterexample to equivalence in the summary of Theorem 36.1

This note concerns `files/study/report.md:38`. It leaves both sufficient conditions of `proofs.tex:6367–6380` intact. All inner products below are Hermitian. Put
$$
 d_i(b)=\sum_{j\ne i}h_j b_{ij}^2,\quad b_{ij}=|\langle u_i,u_j\rangle|^2,\quad
 s_{ij}=\sum_a|u_{ia}u_{ja}|^2 .
$$
Here $V^*e_i=\sqrt{h_i}u_i$. For either kernel $B=b,s$, the frame identity gives $\sum_j h_j B_{ij}=1$. Jensen, padding by zero, gives
$$
 \sum_i h_i d_i(B)^q\le\sum_{i\ne j} h_i h_j B_{ij}^{q+1}.
$$
The reverse implication, even allowing a different fixed power, fails under the stated ideal flatness promise. Here is a family. It adapts the completion argument of the study’s §14 by using a weak tap on a balanced pair.

## Device

Take integers $D\to\infty$, $D\ge2$. Set
$$
 n=64 D^6,\qquad m=D^3 n,\quad R=D^3,\quad B_0=D^2,\quad
 t=1/D,\quad \nu=n/m=t/B_0 .
$$
Use $R$ disjoint pairs of occupied inputs, with the remaining occupied inputs single. For each pair take the symmetric and antisymmetric combinations. Send a fraction $t$ of the **intensity** of the symmetric mode to a uniform split over $B_0$ designated outputs. The residual symmetric mode, the antisymmetric mode and all remaining modes enter a single common Haar mixing on $M=m-R B_0$ ports. There are enough vacua to implement the tap and split by a unitary. All outputs, including the tap, count in the **ideal** law. There is no physical loss in this construction.

Each designated row has weight $\nu$. Within each bundle distinct rows have $b_{ij}=1$ and $s_{ij}=1/2$. Different bundles are orthogonal and have disjoint input supports. For any fixed $l\ge 2$, designated pairs alone therefore contribute
$$
 R t^2(1-1/B_0)=D(1-D^{-2})
$$
to the global sum for $b^l$, and $2^{-l}$ times this to the sum for $s^l$. Both exceed every constant times $\log(m+1)$ eventually.

## Row test

Write the occupied submatrix on the other ports as $W C$, with $W$ Haar on $M$ dimensions. Then
$C^*C=I-t\sum_g u_g u_g^*$ where the $u_g$ are the symmetric pair directions. All $n$ squared singular values lie in $[1/2,1]$. With probability tending to one, every such row has weight at least $c n/M$ and every off-diagonal $b_{ij}$ involving at least one such row is at most $C_1\log(m)/n$. The same bound holds for $s_{ij}$ on these pairs.

Here are details of the estimates. For one Haar row, its squared projection onto the range of $C$ has the distribution of the sum of the first $n$ exponentials of mean one divided by the sum of all $M$ such independent exponentials, by normalizing a complex Gaussian. With probability $1-O(e^{-c n})$ the numerator is at least $n/2$ and the denominator at most $2M$, by applying Markov to exponentials of each sum with parameters $-1$ and $1/2$. For a uniform direction in complex dimension $d$, the squared overlap with a fixed unit direction exceeds $x$ with probability $(1-x)^{d-1}$ for $0<x<1$, by the same exponential representation. Apply this with the tested vector $Cu_i$, of norm at most one, for designated $i$. For two other ports condition on the row of $W$ giving $u_i$. The row giving $u_j$ is uniform in its orthogonal complement of dimension $M-1$. Project $Cu_i$ there and use the same bound. Taking $x=16\log(m)/M$ and dividing by $h_j$ proves the assertion by a union bound. Testing the $n$ standard input directions in the same way bounds the largest squared coordinate of every normalized nondesignated row, hence also $s_{ij}$.

Write $a=C_1\log(m)/n$. For both kernels we now have $d_i\le a$ on the remaining rows and $d_i\le t+a$ on the designated ones. Thus
$$
 \sum_i h_i d_i^2\le n a^2 + R t(t+a)^2=O(1).
$$
This is test (a) with $q=2$.

## Flatness including the complementary outputs

For a pair, its symmetric count is zero or two with equal probability. The designated total therefore has probabilities
$$
 (P_0,P_1,P_2)=(1-t+t^2/2,\ t(1-t),\ t^2/2).
$$
Given the total, the split is multinomial uniform. For the product geometric law $G$ of mean $\nu$ on the bundle, direct enumeration of the totals 0, 1, 2 gives
$$
 \sum_y P(y)^2/G(y)=(1+\nu)^{B_0}
 \left[P_0^2+P_1^2(1+\nu)/t+P_2^2(1+\nu)^2(2-1/B_0)/t^2\right].
$$
For example the sum of squared conditional masses at total two is $(2B_0-1)/B_0^3$. The bracket equals $1-t+t^2/2+O(t^4)$ since $\nu=t^3$. The prefactor is at most $e^t$. The ratio is at most $1+O(t^3)$. The independent bundles therefore have bounded joint second moment, as $R t^3=1$.

Given the designated counts of total $j$, the remaining input to $W$ is a pure product on disjoint groups with $N=n-j\in[n-2R,n]$ photons. Its nonsingle factors have at most two photons each. Thus $\sum_g l_g^2\le4R\le N^2/[2(M+2N)]$, using $N\ge n/2$, $M+2N\le2m$. Lemma 14.2 (`proofs.tex:2419–2459`) gives mean conditional collision statistic at most $N+1$. For clarity, the lemma averages the diagonal projection over passive unitaries in the symmetric power. At grade $k$ the ratio of diagonal rank to full rank is $1/(D_k'+D_{k-1}')$. Lowering to the $k$-particle reduced state bounds each contribution by
$\binom Nk\operatorname{tr}(\rho_k^2)\prod_{j=k}^{N-1}(M+j)/(M+k+j)$.
The purity factor including the binomial is at most $\exp(4R\min(k,N-k)/N)$ by sampling without replacement, and the product is at most $\exp(-k(N-k)/(M+2N))$. Thus every contribution is at most one.

Under the remaining product geometric law the total mass $q_N$ at $N$ is at least $c/(m+n+1)$ uniformly. Indeed its integer mean is $M\nu=n-Rt$, where the binomial mode bound of `proofs.tex:770–775` applies with $m,n$ replaced by $M,M\nu$. The ratio $q_{a+1}/q_a=(M+a)\nu/[(a+1)(1+\nu)]$ has log of magnitude $O((1+|a-M\nu|)/n)$ on this interval. Summing costs $O(R^2/n)=O(1)$. Conditioned on the total the reference is uniform. Summing over the designated counts and using linearity for the **same** Haar unitary shows
$$
 \mathbb E_W D_n\sum_s p_W(s)^2\le\mathbb E_W\sum_s p_W(s)^2/G_\nu(s)=O((n+1)(m+n+1)).
$$
The first inequality uses the uniform slice of the full geometric law. Markov gives a positive probability of simultaneous flatness and the row estimates. Choose one such completion per size. The tap and split are polynomial-bit evaluable by elementary rotations. As at `proofs.tex:2502`, round only the Haar block to an exact rational unitary within $2^{-10(m+n)^2}$ by the Cayley construction. All nondesignated row weights are bounded below by an inverse polynomial, so their normalized rows change by an exponentially small amount. The named rows are unchanged, and the scaled collision statistic changes by at most $4D_n n 2^{-10(m+n)^2}<1$. This gives polynomial-length descriptions without a need to find the good completion efficiently. The hypotheses in the report are per supplied device.

Thus “equivalently” should read “a stronger sufficient condition is”. The proof of Theorem 36.1 uses precisely the valid direction.

## Verification of the Haar estimate used here

I include the derivation so the counterexample can be checked without taking the study's completion lemma on trust. This is a finite-dimensional check of the argument at `proofs.tex:2429–2459`. Let $d_j=\binom{M+j-1}j$, $d_{-1}=0$, and use the space of operators on the $j$-particle symmetric power with the Hilbert–Schmidt norm. Raising and lowering are $\mathcal R(X)=\sum_a a_a^\dagger X a_a$ and $\mathcal D(X)=\sum_a a_a X a_a^\dagger$, using bosonic annihilators $a_a$. They are adjoints. Using $a_i a_j^\dagger=\delta_{ij}+a_j^\dagger a_i$ on both sides gives $\mathcal D\mathcal R-\mathcal R\mathcal D=(M+2j)I$. Thus $\mathcal R$ is injective. Successively decompose into the kernel of $\mathcal D$ and the image of $\mathcal R$. For $X\in\ker\mathcal D$ at level $k$,
$$
 \mathcal D\mathcal R^s X=s(M+2k+s-1)\mathcal R^{s-1}X.
$$
Consequently the subspaces $\mathcal R^{N-k}\ker\mathcal D|_k$ are mutually orthogonal, of ranks $d_k^2-d_{k-1}^2$. Write $\Pi_k$ for their projections. Occupation-diagonal projection commutes across the two maps, since raising or lowering both indices in the same mode preserves equality or inequality. On diagonals the identical argument gives ranks $d_k-d_{k-1}$.

The Haar average of the rotated diagonal projection commutes with passive conjugation. The space of such commuting superoperators has dimension at most $N+1$. Indeed the function
$$
 (x,y)\longmapsto \langle y^{\otimes N},\mathcal T(|x^{\otimes N}\rangle\langle x^{\otimes N}|)y^{\otimes N}\rangle
$$
on unit vectors determines $\mathcal T$, by homogeneity and independence of monomials in complex coordinates and their conjugates. Rotate $x$ to the first coordinate and $y$ to the span of the first two. Averaging away the relative phase leaves just a polynomial of degree at most $N$ in $|\langle x,y\rangle|^2$. The $N+1$ independent $\Pi_k$ already commute with these rotations. Taking traces against them therefore gives the Haar average as $\sum_k\Pi_k/(d_k+d_{k-1})$.

Apply this to the input density $\rho$ in the Hilbert–Schmidt quadratic form and multiply by $d_N$. The trace-one $k$-particle reduction is $\rho_k=(k!/N!)\mathcal D^{N-k}\rho$, by summing over the removed particles. On $\Pi_k$ the squared singular value of this lowering before normalization is $(N-k)!\prod_{j=k}^{N-1}(M+k+j)$. Other grades give orthogonal images or zero by the recursion. Bounding the denominator $d_k+d_{k-1}$ below by $d_k$ yields precisely
$$
 d_N\,\mathbb E_W\sum_y p_W(y)^2
 \ \le\ \sum_{k=0}^N\binom Nk\operatorname{tr}(\rho_k^2)
       \prod_{j=k}^{N-1}\frac{M+j}{M+k+j}.
$$
For these particular inputs, the numbers retained in disjoint groups have the uniform subset law because lowering acts as a sum of group lowerings and the full particle numbers in the groups are fixed. Distinct retained group numbers give orthogonal sectors. Squaring their probabilities and bounding conditional purity by one gives $\binom Nk\operatorname{tr}\rho_k^2\le\mathbb E\prod_g\binom{l_g}{J_g}$ where $J_g$ are retained counts in nonsingle groups. Take the smaller of the sample and its complement, of size $u=\min(k,N-k)$. There are at most $2R$ particles in size-two groups. Their binomial product is bounded by $2^H$ for $H$ the number sampled among those particles. Expanding $2^H$ by subsets of sample positions gives expectation at most $\sum_{i=0}^u \binom ui(2R/N)^i\le\exp(2Ru/N)$, since successive draws without replacement can only lower the chance of another hit given all hits. This is stronger than the $4R$ bound used above. The product over $j$ costs at most $\exp(-k(N-k)/(M+2N))$, completing the verification.
