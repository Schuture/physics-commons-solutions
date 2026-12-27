# Two smooth crystals, with gap and occupation certificates

**Computer-assisted (certified).** The tests here concern the continuum operator. The separate staggered differences used for transport play no role. The mathematical reductions and error bounds are proved below. The finite inequalities are checked by rerunning the programs with assertions enabled. There are no external matrix files, band tables or eigenvector data to trust.

## 1. Exact inputs and outputs

Lengths are in conventional cubic cells as in [Theorem L](../proof/localization.md). With $(x,y,z)=2\pi r$ define
$$
 L=2(\cos(x+y-z)+\cos(x-y+z)+\cos(-x+y+z)-\cos(x+y+z)),\qquad
 u=\tfrac{181}{1024}L,
$$
$$
 P_{n,j,c}(u)=1+(c-1)\sum_{i=j}^n {n\choose i}
 \left(\tfrac{1+u}2\right)^i\left(\tfrac{1-u}2\right)^{n-i}.
$$
Use $\sigma=P_{n,j,c}(u)$. Shifting all three angles by $\pi$ gives the translated version $P_{n,j,c}(-u)$ used with inclusions. The following **closed** intervals are free of spectrum in the full Bloch union, in $f=a_{\rm cell}/\lambda_0$. The endpoints are integers times $2^{-18}$.

| $n,j,c$ | lower endpoint integer | upper endpoint integer | reciprocal radius | log |
|:---|---:|---:|---:|:---|
| $48,32,4$ |185336|186384|6.10|[gap4](../data/gap4.log)|
| $32,21,6$ |155976|164627|4.60|[second gap](../data/second_gap.log)|

A separate, smaller-cutoff check on the first profile gives $[185860,186122]\,2^{-18}$, [first gap log](../data/first_gap.log). The log names distinguish runs. Both profiles have the gap after two transverse bands in the primitive cell. Section 7 also certifies that the family with inclusions traverses an interior interval.

Put $X=x-\pi/4$, and likewise $Y,Z$. Direct expansion gives
$$
 L=\sqrt{32}\,(\cos X\cos Y\cos Z-\sin X\sin Y\sin Z).
$$
The parenthesis and each of its partial derivatives have absolute value at most one by two applications of Cauchy–Schwarz. Thus $|u|\le1$, $|\partial_x u|\le1$ and cyclically, and $1\le P\le c$. The binomial tail is increasing in $u$, e.g. by coupling the Bernoulli trials. This is a graded dielectric with no singularities.

## 2. Reduction in wavevector

The face-centered lattice of periods includes all unit translations and the half translations in two of three coordinates. Take its reciprocal
$\mathcal M=\{m\in\mathbb Z^3:m_1\equiv m_2\equiv m_3\bmod 2\}$.
The unshifted profile has the signed permutation symmetries up to translations. Permutations and even numbers of sign reversals in $(X,Y,Z)$ preserve the expression. After an odd number of reversals the two products add. Substituting $\pi/2+X,\pi/2+Y,\pi/2+Z$ into that sum gives the original difference. A translation has no effect on frequencies. Orthogonal transformations preserve the magnetic form, since the determinant factor in a transformed curl has modulus one.

Reduce a phase to a closest representative to zero modulo $\mathcal M$ and sort absolute coordinates. The bisectors for $(2,0,0),(1,1,1)$ put it in
$$
 1\ge k_1\ge k_2\ge k_3\ge0,\qquad \sum k_i\le3/2.
$$
This region suffices even if redundant. Its vertices are
$g=(0,0,0), x_0=(1,0,0), w=(1,1/2,0), u_0=(1,1/4,1/4),
 k_0=(3/4,3/4,0), l=(1/2,1/2,1/2)$.
Cone from $g$ to the two nonincident faces, a triangle and a quadrilateral. Split the latter on $wl$ to get exactly the three tetrahedra in the routine initial. Every nonzero $m\in\mathcal M$ has $|m+k|\ge\sqrt3/2$ there. For all-odd labels use $\sum_i(1-k_i)\ge3/2$ and for nonzero even labels at least one component has magnitude at least one.

At each phase use transverse magnetic Fourier vectors $H_m$ with momentum $q_m=m+k$ and $F_m=q_m\times H_m$. The common factor $i$ in the curl drops from the form. At zero momentum use two zero modes for band counting. The magnetic energy is $\langle F,\sigma^{-1} F\rangle$ with scalar multiplication in position space. This is the compact-form problem of (2) of Theorem L with the stated zero conventions. The restriction to the conventional unit cell folds the primitive family four times by splitting the integer labels into the four cosets of $\mathcal M$.

## 3. Removing the infinite tail

Use $\Pi$ for the projection on labels with $|m+(5,2,1)/8|\le R$, where $R$ is the tabulated radius. Every such label is in the enumerated cube. The distance of any wedge point from $(5,2,1)/8$ is at most $\sqrt{30}/8$ by checking vertices and convexity. Thus on $\Pi^\perp$ all $|q_m|>K=R-3/4$. Write $w_+$ for the claimed upper gap endpoint and
$$
 \tau=w_+^2/K^2,\qquad \alpha=\tau/(1-c\tau).
$$
The code checks $0<\alpha\le1$, hence $c\tau<1$. Let $B=\Pi\sigma\Pi$, $S=\Pi\sigma^2\Pi$, as operators on the low scalar space, tensored with the $3$ by $3$ identity for vectors. Define
$$
 M=B+\alpha(S-B^2).
$$
The full quadratic form at threshold $w_+^2$ is bounded below by
$$
 \langle F,A F\rangle-w_+^2\|\Pi H\|^2,\qquad A=\sigma^{-1}-\tau\Pi^\perp>0.
$$
Minimizing over **unrestricted** high $F$ with $\Pi F$ fixed gives $\langle\Pi F,(\Pi A^{-1}\Pi)^{-1}\Pi F\rangle$ for the first term. Indeed the minimizer $A^{-1}\Pi(\Pi A^{-1}\Pi)^{-1}\Pi F$ has the prescribed low part and is $A$-orthogonal to all variations. The geometric series for $A^{-1}$, or multiplication of the two sides by $A$, gives
$$
 \Pi A^{-1}\Pi=B+\tau\Pi\sigma\Pi^\perp
   (I-\tau\Pi^\perp\sigma\Pi^\perp)^{-1}\Pi^\perp\sigma\Pi
 \ \le\ M .
$$
So any certified $0\le G_-\le M^{-1}$ yields a lower threshold test on the retained labels. A purely high nonzero transverse field has strictly positive form at this threshold, directly from $A>0$. Consequently projection is injective on any nonpositive trial space and preserves nonpositivity for this lower test. For the converse **upper** trial use only low labels and $G_+\ge\Pi\sigma^{-1}\Pi$.

For either scalar matrix $G$ use on the full $3N$-dimensional retained space
$$
 K_G(k)_{ij}=G_{ij}\big((q_i\cdot q_j)I-q_j q_i^T\big)
    +1_{i=j,\ m_i\ne0}\, q_i q_i^T. \tag{C1}
$$
The last term keeps the longitudinal directions at nonzero labels above the tests, and vanishes on transverse fields. At label zero it leaves one extra null vector, including at $k=0$ with the two-zero convention. This decomposition is orthogonal because the curl of a longitudinal vector vanishes. Thus to enclose a gap from $w_-$ to $w_+$ it suffices to prove, counting multiplicity,
* at most **three** eigenvalues of $K_{G_-}$ are $\le w_+^2$,
* at least **three** eigenvalues of $K_{G_+}$ are $<w_-^2$.

One may equally apply the lower injectivity argument to the physical trial space and append the extra null direction afterwards. The tests are strict at the indicated endpoints.

## 4. Exact coefficients and enclosures

Here [material.py](material.py) uses Python integers and fractions. The only guesses made using floating point are candidates for a polynomial and an inverse.

1. The polynomial for $P$ is obtained by expansion over denominator $2^n$. A degree-112 Chebyshev proposal $Q$ for $1/P$ is rounded in the Chebyshev basis to denominator $D=2^{46}$, then converted exactly to monomials. We certify $|PQ-1|\le T=2^{-18}$ on $[-1,1]$ using Bernstein subdivision. Specifically, substitute $u=2t-1$. For monomial coefficients $a_i$ to degree $n'$ the new Bernstein coefficients are $\sum_{i\le j} a_i {j\choose i}/{n'\choose i}$. This identity follows by multiplying $t^i$ by $(t+1-t)^{n'-i}$. These give a convex hull bound. Repeated adjacent pair averages give the left and reversed right endpoint lists for the halves by the binomial theorem. Scaled integer arithmetic in uniform_bound implements precisely these operations. As $P\ge1$ this implies $|Q-1/P|\le T$.

2. To obtain coefficients of $L^s$, take sorted absolute labels $a,b,c'$ of the same parity as $s$ with $c'\le s$. Set
$$
 d_{s,r}(m)=[z^{(s-m)/2}](1+z)^{s-r}(1-z)^r .
$$
Direct expansion in $X,Y,Z$ gives
$$
 \widehat{L^s}(a,b,c')=
 2^{-s/2} e^{-i\pi(a+b+c')/4}
 \sum_{r=0}^s {s\choose r}(-i)^r d_{s,r}(a)d_{s,r}(b)d_{s,r}(c').
$$
Otherwise it is zero. For the recurrence in trig, multiply the derivative of the generating polynomial by $1-z^2$ to obtain $(s-2r-sz)$ times the polynomial. The table of eighth roots uses an additional factor $1/\sqrt2$ for odd $s$, giving total denominator $2^{\lceil s/2\rceil}$. Inversion symmetry makes the result real, and integrality follows also from the original Laurent polynomial. Both are asserted. A negative component multiplies its $d$ by $(-1)^r$ by polynomial reversal. Thus an odd number of sign flips conjugates the sum before applying its phase. This gives the sign in signed_label since the absolute-label result is real. After substituting $181L/1024$ we round each coefficient once to denominator $D$.

3. The rounded compressions $\widetilde B,\widetilde S,\widetilde Q$ have norm errors at most $e=N/(2D)$ relative to the respective exact compressions of $P,P^2,Q$ by the absolute row sums and symmetry. Use $G_+=\widetilde Q+(T+2^{-22})I$. In particular $\|G_+\|\le1+2T+2^{-21}$. Form $\widetilde M$ from the first two and set $\Delta=e(1+\alpha(1+2c+e))$, bounding $\|\widetilde M-M\|$ by expansion. Check a symmetric rounded proposed inverse $X$ by computing
$$
 \|I-\widetilde M X\|_{\rm b}+\Delta\|X\|_{\rm b}<2^{-22}
$$
in integers over common denominators. The subscript denotes the larger of absolute row and column sums, an upper bound on the Euclidean operator norm by weighted Cauchy–Schwarz. Since $I\le M\le(c+c^2)I$, $\|X-M^{-1}\|<2^{-22}$. Use $G_-=X-2^{-22}I$ so $0<G_-\le M^{-1}\le I$. The dyadic matrices used from here on are exactly representable in binary64.

## 5. Passing from finitely many tests to every phase

[certify.py](certify.py) bisects along longest edges until both tests have separately covered the three tetrahedra. A successful run exhausts both children of each split or verifies a whole leaf. The test vectors need only work on one leaf. At any fixed $G\ge0$, (C1) is a sum of squared norms of affine linear maps in quadratic-form evaluations. Thus $K_G$ is matrix convex. In addition for $G_-\le I$ the pure quadratic part at a displacement $v$ is $\le |v|^2 I$, since $|v\times H|^2+|v\cdot H|^2=|v|^2 |H|^2$. For a convex combination with weights $p_i$ of four vertices $k_i$,
$$
 0\le\sum p_i K_{G_-}(k_i)-K_{G_-}(\textstyle\sum p_i k_i)
 \le\sum_{i<j}p_i p_j |k_i-k_j|^2 I
 \le h I,\quad h=\tfrac38\,\operatorname{diam}^2.
$$
Here $\sum p_i^2\ge1/4$. The code proposes a real matrix $V$ with three columns. It tests with **the same** $V$ at all four vertices, demanding
$$
 K_{G_-}(k_i)+VV^T>(w_+^2+h)I
 \quad\hbox{or, for the other cover,}\quad
 V^T K_{G_+}(k_i)V < w_-^2 V^T V.
$$
The first gives strict positivity above the threshold on the orthogonal complement of the columns at **every** point of the leaf. The second, with full rank, supplies a three-dimensional strict trial there. Real symmetric form bounds extend to complex vectors by considering real and imaginary parts. This proves the tests in Section 3.

## 6. Floating-point audit of the vertex tests

Only [positive.cpp](positive.cpp) needs a roundoff argument for these strict tests. There is no call to a numerical linear algebra library in the validating function prove. Generation of proposals, including diagonalization in the driver, is untrusted. We use ordinary IEEE binary64 arithmetic, round-to-nearest, correctly rounded square root, no reassociation or contraction, and the compiler flags in the driver. As usual this certificate assumes correct execution, including arbitrary-precision integer operations. Here are details with slack.

* All accepted tetrahedron vertices are dyadic with denominator dividing $2^{20}$, checked in bisect. Starting from quarters, midpoint construction through that test is exact, as are squared distances, selection of a maximum, $h$ and $w_\pm^2$ and their required sums, including the test margin $\mu=2^{-15}$. Indeed $h$ has denominator dividing $2^{43}$, and the inputs of the tests are bounded by two. Momentum components have magnitude at most 12. Their products, the three-term dot and differences in (C1) before multiplying by $G_{ij}$ are exact, with denominator dividing $2^{40}$ and magnitude at most 576.
* A length-$s$ sequential sum of products has absolute error at most $2^{-40}\sum|a_i b_i|+2^{-900}$ for $s\le2048$ in the bounds used here. Expand the product of rounding factors along each term, using $(1+2^{-53})^{2049}-1<2^{-40}$ and absolute underflow errors below $2^{-1000}$ per operation. Invalid or nonfinite columns cannot pass the squared-norm tests. The computed bound $1.5$ for the proposed column squared norms implies true norms below 2, and sums of squares are nonnegative throughout. In the upper test the computed $V^TV$ and its three-entry diagonal dominance checks therefore have error below $2^{-30}$ per entry or row bound. In particular $V^TV\ge I/2$, by $2|xy|\le |x|^2+|y|^2$ in the quadratic form.
* Let $A_0$ denote the exact matrix built with the threshold **including** the extra margin, using the represented floats for $V$. Its norm is below 450. Indeed $\max|q|^2\le432$, $\|G\|\le 1+2T+2^{-21}$, the longitudinal and curl terms act on orthogonal parts and $\|VV^T\|<6$. Each entry built in the code has absolute error $<2^{-38}$. The product with $G_{ij}$ has magnitude $\le1152$, the optional divergence term $\le144$, the row dot of $V$ has absolute product sum $\le12$, and the remaining scalar additions each have magnitude below 1400. Directly bounding the three products and two additions of the short dot by $5\cdot 2^{-53}\cdot 13$ and the other individual roundings by $1400\cdot2^{-53}$ each suffices. The matrix error in operator norm is at most $2^{-27}$, even using the symmetrized-by-copying upper triangle for a symmetric test.
* In the upper test the code accumulates the upper triangle of $-V^T A V$ with $A$ the built array. Its exact-input entries with $A_0$ have magnitude below 1800. The error relative to $-V^TA_0V$ is below $2^{-20}$ in operator norm. In detail the perturbation of $A$ costs at most $6\cdot2^{-27}$ in norm. A row times column dot in $AV$ has absolute product sum at most $451\cdot2$ by Cauchy–Schwarz, giving error below $10^{-9}$ per entry. Multiplication by a column of $V$ costs at most $2\sqrt{2048}\,10^{-9}$ from these errors and the new summation costs less than $2\cdot10^{-9}$ per entry. Multiply the entry bound by three for the symmetric matrix.
* Here is an independent backward bound for the right-looking Cholesky loop positive. Regard its input upper triangle as a symmetric matrix $B_0$ and its final upper triangle as $U$. Every input entry has magnitude below 1801, and on acceptance each exact squared column norm of $U$ is below 901 by the checked sums. Thus $\sum_k |U_{ki} U_{kj}|\le901$. In the computation of any entry the successive updates before the final pivot operation have magnitude below 3000 throughout. This follows inductively by the preceding absolute product sum, since at most 2048 multiply/subtract updates contribute less than $2048\cdot 2^{-40}$ error. Each update costs less than $2^{-40}$ by the product bound 901 and the intermediate bound 3000. For a diagonal pivot the rounded square root squared differs from the input by less than $2^{-40}$ since the input lies in $(2^{-50},1024)$. For an off-diagonal pivot the rounded quotient times the represented positive divisor differs from the input by less than $2^{-40}$ as well, using the 3000 bound and divisor below 33. Adding the errors entrywise yields
$$
 \|B_0-U^T U\|\le d'(d'+2)2^{-40}<2^{-17},\qquad d'\le2048 .
$$
The bounds also rule out intermediate overflow on an accepting computation. With IEEE exceptional values a nonfinite updated upper entry would propagate to a failed pivot or failed final column check. In the projection calculation the directly given finite input bounds suffice.

The lower test has subtracted $\mu I$ in addition to the desired threshold, so $2^{-17}+2^{-27}<\mu$ suffices. The projected upper test has subtracted $\mu V^TV\ge2^{-16}I$ from the desired positive matrix, so $2^{-17}+2^{-20}<2^{-16}$ suffices. Both conclusions in Section 5 follow strictly.

## 7. Certifying spectral occupation with local dielectric additions

Use $P_{32,21,6}(-u)$, denoted by $\sigma$ in this section. In the conventional cell $[-1/2,1/2]^3$ define
$$
 r_*^2=(r_1/0.32)^2+(r_2/0.28)^2+(r_3/0.24)^2,\qquad
 t=\max(0,\min(1,(1-r_*)/0.35)),\qquad
 \psi=t^3(10-15t+6t^2).
$$
These decimals are exact. Extend periodically for the constant-amplitude test. The envelope is nondecreasing in $t$ by differentiation. We prove that at $k=(1/2,1/2,1/2)$ on the **conventional cube**, the ninth frequency of $\sigma+8\psi$ is below $3/5$. See [occupied.py](occupied.py) and [its output](../data/occupied.log). The proposed nine vectors can vary between machines. Only the signs of exact pivots matter.

Use $J_s=64$ subdivisions per direction, $A_s=2^{16}$, $Z_s=2^{28}$. Minorize the reciprocal drop
$$
 D_{\rm drop}=\frac{8\psi}{\sigma(\sigma+8\psi)}
$$
by a constant $w_i/A_s$ on each little cube centered at $i/(2J_s)$ with odd integer coordinates $i_j$. Compute $r_*^2$ at the farthest corner, skip cubes reaching radius one, and round the square root up by using $1+\lfloor A_s r_*\rfloor$ in units of $1/A_s$. This decreases $\psi$. Bound $-u$ above by its center value rounded outwards (four cosine errors of at most $1/Z_s$) plus $3(22/7)/J_s$ by the derivative bounds. Clamp the binomial probability at one after rounding up to $1/4096$, and round $\sigma$ up in units of $1/A_s$. These choices with final downward rounding for the drop prove the minorization.

For clarity, the table of cosines at $\pi z/J_s$ uses reduction to $|z|\le J_s$. The sinc table uses $\sin x/x$ with its continuous extension. The rational $q_\pi$ in the code is below $\pi$ and within $10^{-20}$ by the checked alternating arctangent sums. The identity used is $\pi=16\arctan(1/5)-4\arctan(1/239)$, obtained by doubling the tangent twice to $120/119$, then subtracting the second angle to get tangent one in the first quadrant. Taylor polynomials through the $x^{46}$ terms have truncation error at most $(22/7)^{48}/48!$ for both functions, using Taylor to odd order for cosine and integrating cosine over scaled arguments for sinc. Both are 1-Lipschitz. Rounding to $1/Z_s$ therefore has total error below $1/Z_s$ including argument and series errors.

Inversion symmetry is checked. At difference $v$ the step coefficient is the sum of $w_i\cos(\pi i\cdot v/J_s)/(A_s J_s^3)$ times $\prod_j\operatorname{sinc}(\pi v_j/J_s)$. Four trigonometric errors cost less than $8/Z_s$ as each exact factor has magnitude at most one. The integer sum before division is bounded absolutely by $J_s^3 A_s Z_s=2^{62}$. All indices are small in the listed trials. Subtract these rounded step coefficients from the rounded reciprocal proposal, including the translation sign $(-1)^{\sum v_j}$. The diagonal padding $T+\lceil8ND/Z_s\rceil/D+N/D$ covers the uniform polynomial error, row-summed trig errors and both roundings at denominator $D$. Thus the returned integer matrix $G$ divided by $D$ majorizes the compression of $(\sigma+8\psi)^{-1}$.

Finally use integer $p=2m+(1,1,1)$ and rounded integer auxiliary trial columns $L'$. Compute exactly $H=p\times L'$, $R'=p\times H$ and $M'=H^TH$, $E'=\sum_j R_j'^T G R'_j$ with label and vector indices contracted. The proposed eigensolver is outside the proof. Exact rational Schur elimination checks that $36D M'-25 E'>0$. This gives independent transverse trials with frequency strictly below $3/5$, since $p$ is twice the physical momentum. At zero amplitude, folding Section 1 gives exactly eight frequencies below the gap at this phase, with the ninth above. Continuity in a common amplitude in $[0,8]$ follows from relative form comparison. Thus every $f\in[0.606,0.618]$ occurs in a constant-amplitude Bloch problem. For random occupation with positive probability and full conditional support this supplies the large-box trials in the [application](../proof/examples.md).

Some of the scalar error inequalities in Section 6 can also be checked with the vertex routine of [arithmetic.py](arithmetic.py). See the [arithmetic output](../data/arithmetic.log) and [the separate one-defect test](single.md).
