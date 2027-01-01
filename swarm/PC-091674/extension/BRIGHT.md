# Brightness and displacement in the same experiment

**Theorem 22. Proved.** A change in brightness shifts the point at which more photons in one coherence interval cease to help. The photon scale setting that boundary is the reciprocal dark-mode population. We prove this for both pupils with displacement in the mutual coherence. The lower bound on the bright side uses a classical Gaussian-field comparison in a finite subspace, with the discarded field controlled in the actual optical experiment. For the direct upper bound on the disk we use third as well as second factorial moments within a temporal cell.

## 1. Interaction law

Use [THERMAL](THERMAL.md), with the same target and either dimension. Each independent cell has a Gaussian field with normalized spatial covariance $R_\mu$ given by the incoherent source distribution of
$$
               X=\Delta U+Z,\qquad U\sim\mu .
$$
The independent $Z$ is zero, uniform on a ball of radius $r$, or of density proportional to $r^{-d}\exp[-(|z|/r)^p]$, fixed $1\le p<\infty$, $0<r\le1$. Allow fixed equivalent norms in the exponential family and require $\mathbb E |Z|^2\le1/8$. Use $R_Z=r m^{1/p}$, with power infinity for uniform and radius zero for no shift. The displacement is in the **covariance**, as with an extended thermal emitter of that brightness profile. A rigid random translation of the whole realized cell is outside this statement.

Write $B$ for detected brightness on whichever arm is considered, $n$ for its mean incident budget, $\eta$ for its efficiency, and use $\mathbb B$ for the unit pupil. Let
$$
 R=\max(\Delta,R_Z),\quad w=R/m,\quad F=w^{2l},\quad
 a=\Delta/m,\quad L_0=\log(1/a),\quad L=mL_0,\quad l=\lfloor m/2\rfloor .
$$
For any fixed $C_0$ assume $\log(1+B)\le C_0 L$. Then uniformly
$$
 \boxed{\displaystyle
 \begin{split}
   \log(\eta n_Q)&=2L+\log\big(F+B F^2\big)+o(L),\\
   \log(\eta n_D)&=2L+\log\big(1/(1+B)+F+B F^2\big)+o(L).
 \end{split}}                                                      \tag{B1}
$$
Use the respective $B$ on each line. If $\log(1+B)/L\to\alpha$ and $-\log F/L\to\beta$, $0\le\beta\le1$, the coefficients for optical detection and the coincidence-resolving camera are
$$
   2-\beta+(\alpha-\beta)_+,\qquad
   2-\beta+|\alpha-\beta| .                                       \tag{B2}
$$
The log gap is $(\beta-\alpha)_+$. For fixed width and fixed positive displacement scale with finite $p$, $\beta=1-1/p$. Gaussian spread sets the brightness crossover at log coefficient $1/2$, a uniform bounded spread at 1. With Laplace spread the leading dark-mode gain is absent even at low brightness and the high-brightness cost grows with the cell itself. A prescribed number of incident photons distributed across many cells can be much more informative than the same number in a few bright cells. No mechanism for changing the temporal coherence is assumed.

The independent photon log bounds and A13 already give the result for bounded $B$. In the proof below all asymptotic constants can depend on fixed $C_0$ and the law class, including $p$. The proof for the disk uses several polynomial cutoffs. We give their order of selection explicitly to allow the estimates to be checked even when $\Delta$ is superexponentially small.

## 2. Lower bound on the bright side

A13 §§2–3 give the two lower terms $F$ for both receivers and $1/(1+B)$ for the camera, up to $e^{o(L)}$ at the stated brightness. We show
$$
                       N\ge e^{-o(L)}(R/\Delta)^{2m}              \tag{B3}
$$
for the number of cells even with arbitrary joint measurement. Multiplying by $B$ gives the $BF^2$ term in (B1), since the parity discrepancy costs at most $e^{2L_0}$. The one-cell condition proves (B3) if $R=\Delta$.

Let $R>\Delta$, $\delta=\Delta/R$, and take the hard alternatives of A1, with covariances $R_\pm$. Fix an arbitrarily large constant $C_1>C_0+10$. We prove the decomposition
$$
  R_+-R_-=H+E,\qquad
    -\lambda R_-\le H\le\lambda R_-,\quad
    \lambda=e^{o(L)}\delta^m,\qquad \|E\|_1\le e^{-C_1 L} .        \tag{B4}
$$
The notation for $\lambda$ allows an upper bound of this size. Both $H,E$ are self-adjoint.

### A displaced box for the two sides of the contrast

For the exponential laws keep centers $z=Z$ only for $|Z|\le A r L^{1/p}$, with large fixed $A$. The omitted probability is at most $e^{-2C_1 L}$ by integrating the density, absorbing norm constants. Denote the retained subprobability by $\pi$. The negative input law dominates
$$
  e^{-o(L)}\int {\rm Unif}(z+[-\kappa R,\kappa R]^d)\,d\pi(z)      \tag{B5}
$$
for a small fixed $\kappa>0$. Indeed for $|h|\le C R$ at a retained center, the ratio between the original density at $z$ and at $z+h$ is at most
$$
          \exp\{C_A m L_0^{1-1/p}+C_A m\}=e^{o(L)}
$$
by the power increment bound $(t+s)^p-t^p\le C_p(s t^{p-1}+s^p)$. Apply it also with the extra source shift $\Delta U$ and average over box and source. This proves the density domination. For a uniform ball of radius $R$ the negative law dominates a centered box of size $\kappa R$ with constant mass by A8. Use this fixed box for every center and keep all centers.

For each retained center use the columns (11) in A1 for the box of (B5), translated by the box center. For a uniform ball the box center is zero. The displacement $z+\Delta U$ lies within distance $C R$ of the box center. On these columns (12) for the conditional contrast has coefficients bounded by
$$
                e^{C(i+j+1)}\delta^m,\qquad i=|I|,\quad j=|J|.
$$
Indeed overall degree less than $m$ cancels. The displacement of the conditional center from the box center divided by the box half width is bounded, and every surviving term contains at least $m$ object powers. Each column has norm at most $(CR)^i/i!$ as in (11). Retain only $i,j\le K=\lceil A' L/\log L_0\rceil$. The trace-norm tail is bounded by $e^{Cm}(C' R/K)^K$, at most $e^{-2C_1 L}$ for large $A'$ since $R\le m$. All retained coefficient matrices have operator norm at most $e^{O(K)}\delta^m=e^{o(L)}\delta^m$. Sandwich by the box columns and average. By (B5) this gives (B4), including the omitted centers in $E$.

### Passing to Gaussian fields at a finite cost

Let $\mathcal P$ be the pupil projection onto polynomials through degree $D=\lceil C_2 L\rceil$. Then
$$
             \operatorname{tr}((I-\mathcal P) R_\pm)\le e^{-C_1 L}
$$
for sufficiently large fixed $C_2$. On the retained part used above the positions are at most $C_A L$. Orthogonal projection error is bounded by the Taylor remainder of the wave, at most $(e C_A L/D)^D$. Use the omitted probability for the rest. Coupling a field to its projection as in A13 §2 therefore changes the optical experiment by at most $\sqrt{NB e^{-C_1 L}}$ in trace distance. It suffices to consider $N\le e^{2L}$ in (B3).

If $\lambda>1/2$, (B3) already follows from $N\ge1$ with the allowed slack. Otherwise compare the projected negative covariance $V=\mathcal P R_-\mathcal P$ to $V+\mathcal P H\mathcal P$. They are positive on the same support, and their relative eigenvalues lie in $[1-\lambda,1+\lambda]$ by (B4). Disclosing the Gaussian field can only increase distinguishability. In one cell the relative entropy of the second Gaussian against the first is at most $C\operatorname{rank}(\mathcal P)\lambda^2$, by integrating their Gaussian densities after whitening, using $x-1-\log x\le C(x-1)^2$ in this interval. The rank is $O((1+L)^d)=e^{o(L)}$. The projected positive covariance differs from the comparison one by $\mathcal P E\mathcal P$. To compare the actual optical states, add the positive and negative parts of this difference to the appropriate sides to obtain the same enlarged covariance, and use independent Gaussian additions as in A13 §2. The total trace-distance cost is at most $2\sqrt{NB e^{-C_1 L}}$. Thus $N$ must satisfy (B3) by Pinsker's inequality, the triangle inequality and testing. This proves both lower bounds.

## 3. Upper bounds away from a small normalized radius

The single-cell variance argument in A13 applied to A8 gives upper bounds, after efficiency correction,
$$
          e^{Cm} a^{-2m}(1+B) F,\qquad e^{Cm}a^{-2m}(1+B)
$$
for the two arms. Integer allocation is included. When $B\le1$ these suffice. Write $s=\log(1/w)$. Fix $0<\varepsilon<1/20$. If $s<\varepsilon L_0$, then $F\ge e^{-\varepsilon L}$, so these bounds lose at most $e^{2\varepsilon L+Cm}$ relative to (B1). Henceforth take $B\ge1$ and
$$
 s\ge\varepsilon L_0,\quad
 S=m+L_0,\quad T=R w^{-\varepsilon},\quad
 t=T/m=w^{1-\varepsilon},\quad \delta_*=\Delta/T=a/t .
$$
Here $S=o(L)$, $T/m\to0$, $\delta_*\le w^\varepsilon$, and
$$
        \log(T/R)\ge\varepsilon^2 L_0,\qquad
        \log(1/t)\ge\varepsilon L_0/2 .
$$
We may spend $e^{C_\varepsilon S}$ in count factors, even repeatedly a fixed number of times. For a fixed large constant $A$ let
$$
              h(A)=\lceil A S/L_0\rceil .
$$
It is $o(m)$ uniformly, and $h(A)L_0=O_A(S)$. In particular powers such as $t^{-h(A)}$ cost only $e^{O_A(S)}$. All statements with such fixed cutoffs are for sufficiently large $m$ after choosing the constants.


## 4. A normalized-moment comparison

Here and below absolute constants in $e^{Cm}$ may depend on $\varepsilon$ and on fixed moment orders. The displacement satisfies $(\mathbb E |Z|^i)^{1/i}\le C_K R_Z$ for $1\le i\le Km$ for each fixed $K$, by radial integration. We allow coordinates with origin moved by at most $\Delta$, so the pre-displacement position $x$ is bounded by $2\Delta$. This option will be useful for the disk. The displacement itself stays centered.

Compare two candidate image laws. Let $\xi_0$ be the signed difference on $x$ and $\xi$ the difference on $X=x+Z$. In the slit camera proof only, include a twist $e^{-2ix}$ in $\xi_0$ and $e^{-2iX}$ in $\xi$. In that case the convolution uses the measure $e^{-2iZ}dP_Z$ with mass at least $1-2\mathbb E Z^2\ge3/4$ by symmetry. Otherwise use the original shift probability. Write
$$
   q_\nu=\int (x/T)^\nu\,d\xi_0,\qquad
   u_\nu=\int (X/T)^\nu\,d\xi .
$$
For any fixed, sufficiently large $K_*$ choose $A$ large and set
$$
   M=m+h(A),\quad J=m+2h(A),\qquad
   U=\max\left\{\delta_*^m e^{-K_* S},\ \max_{|\nu|\le M}|q_\nu|\right\}.
$$
We will use the following bounds.
$$
 \begin{split}
      \max_{|\nu|\le K m}|u_\nu|&\le e^{C_K m}U
                               &&\text{for each fixed }K,\\
     \max_{|\nu|\le J}|u_\nu|&\ge e^{-C_3m} U
                      &&\text{if }U>\delta_*^m e^{-K_*S}.
 \end{split}                                                       \tag{B6}
$$
For the first estimate, $q_\nu$ above $M$ up to $Km$ are bounded by $(2\delta_*)^{|\nu|}$. The largest such bound is at $M+1$ for large $m$, hence is smaller than $U$ by $\log(1/\delta_*)\ge\varepsilon^2 L_0$ and the choice of $A$. Then use the binomial expansion and the moment bound for the shift. In particular $A$ need not depend on the later $K$.

For the second, use exponential generating series in which a moment $v_\nu$ has coefficient $v_\nu m^{|\nu|}/\nu!$. For degrees through $2m$ the scaling factors and their reciprocals cost $e^{Cm}$. In this convention the $u$ series is the product of the $q$ series and the series of normalized shift moments. The product of the first series truncated through $M$ and the second through $h(A)$ has no terms above $J$. Its norm is at least $e^{-Cm}U$ under the condition in (B6) by (M3) and the mass bound. The error from truncating the first input through $M$ is bounded in coefficient sum by $e^{Cm}\delta_*^{M+1}$. The error from truncating the shift series through $h(A)$ is at most $e^{Cm}U w^{\varepsilon h(A)}$. These follow by considering only the relevant coefficients through $J$, using $m^{|\nu|}/\nu!\le e^{dm}$, $J\le2m$ and the moment bound at $2m$. Both errors are smaller than half the joint lower bound in total for large enough $A$. All $e^{Cm}$ constants here are independent of $A,K_*$ under $J\le2m$. This proves (B6).

If $U=\delta_*^m e^{-K_*S}$ the target differences are negligible after polynomial conversion. Indeed ordinary moments of $x/\Delta$ through $m$ then differ by at most $e^{-K_*S}$. For the twist first multiply the signed law by the series of $e^{2ix}$ through $h(A)$. Each recovered moment of order $j\le m$ has difference bounded by
$$
      \delta_*^{-j} U\sum_{h\le h(A)}(2T)^h/h!
                            \le e^{2T-K_* S}.
$$
The omitted tail on $|x|\le2\Delta$, also after multiplying by $(x/\Delta)^j$, is at most $e^{Cm}(4\Delta)^{h(A)+1}/(h(A)+1)!$. It can be made smaller than $e^{-K_* S}$ by choosing $A$ large. Use $\log(h(A)/(4e\Delta))\ge L_0/2$ eventually. Returning to the original coordinate and to the targets costs $e^{Cm}$ by A1. Choose $K_*$ large enough once for this conversion.

## 5. Statistical accuracy and the optical and slit upper bounds

All the data comparisons below need accuracy $\delta_*^m e^{-C_* S}$ with a sufficiently large **fixed** $C_*$, chosen at the end. The following detected budgets suffice for any such fixed choice and fixed cutoffs:
$$
 \begin{split}
 B N_Q &\le e^{C' S}\delta_*^{-2m}(B+t^{-m}),\\
 B N_D &\le e^{C' S}\delta_*^{-2m}(B+t^{-m}+t^{-2m}/B).
 \end{split}                                                       \tag{B7}
$$
These are within $e^{2\varepsilon L+O_\varepsilon(S)}$ of the desired bounds, since $\delta_*^{-2m}=a^{-2m}t^{2m}$ and $t=w^{1-\varepsilon}$. Parity costs at most $e^{2L_0}$.

### Optical arm

Estimate all ordinary normalized moments of $X/T$ through degree $J$ by the unblurred balanced Hermitian dyads of A1 §2, with $T$ in place of $\Delta$ for the scalar divisions and a polynomial block of degree $K m$ for a sufficiently large fixed integer $K$. The pupil Gram solve there works at this degree with $e^{C_Km}$ constants. For degree $i\le J$, matrix norm is bounded by $e^{C_Km} t^{-i}$. The mean on the wave agrees through degree $K m$ at zero with the desired power in $X$. The error after averaging is at most $e^{C_Km}t^{-i} w^{K m}$ by the real projector Taylor remainder and the moment bound. Choose $K$ with $K\varepsilon>20$ to make this smaller than $a^{10m}$ eventually.

The two unit vectors or bounded factors in the dyad have rms amplitude at most $e^{C_Km} w^{\lfloor i/2\rfloor}$ by polynomial orthogonality and the same moment bound as in (7) of A1. Thus (R2) in A13 gives variance per cell at most
$$
 e^{C_K m} t^{-2i}
       \big(w^{2\lfloor i/2\rfloor}/B +w^{4\lfloor i/2\rfloor}\big)
                   \le e^{C S}(1+t^{-m}/B).
$$
Here $w\le t$, the order surplus is $2h(A)$, and inverse single powers of $w$ cost at most $1/a$. Split the cells among polynomially many settings. Therefore (B7) gives the stated accuracy in root mean square, even for maximum error over the list. By (B6), fitting an image law to these moments suffices.

### Slit camera

Repeat the band-edge extraction (R12) of A13 with actual positions $X$, replacing powers $u^j$ by $(X/T)^j$, the multiplier $i\Delta$ by $iT$, and the twist by $e^{-2iX}$. Thus $M_j=\int (X/T)^j e^{-2iX}\,dP(X)$ for $P$ the law of $X$. One has $|M_j|\le C^j$ through $2m$ and $\operatorname{Re}M_0\ge 1-2\mathbb E X^2\ge5/8$ in the original centered coordinates. Use a truncation of degree $K m+1$ with $K\varepsilon>20$. In (R8) the weight bound becomes $e^{C_Km} t^{-j}$, and the fourth norm error is $\le a^{10m}$ eventually. For example expand the two plane waves separately or differentiate their product along the edge parameter. At order $h$ the fourth norm of the derivative is at most $(C_K R)^h$ up to a fixed factor, by the Gaussian product moment and position moments through $2h$. Use the real Taylor remainder with factorial division. Thus the same interpolation estimate holds even with unbounded displacements, without interchanging an infinite series with a heavy tail.

Use the single orders 0, 1 and the balanced products through $J$. Equation (R10) with $t$ in place of $a$ proves the camera line of (B7). The comparison recursion after (R12) still costs $e^{Cm}$ since each difference term $e_{j-p}$ now has an extra factor at most $C^p$. Increase the geometric induction base by that factor. We obtain the twisted moments through $J$ at the required accuracy, and (B6) proves attainment in one dimension.

### Disk camera data available at the same precision

For the disk use the lens extraction (R13)–(R14) of A13 with the same higher $K m$ cutoff, positions $X$ and powers scaled by $T$. Define the real kernel
$$
            K(x,y)=\int_{\mathbb B} e^{i(x-y)\cdot u}\,d\lambda(u)
$$
on physical positions, with $\lambda$ normalized pupil volume. From now on $K(x,y)$ denotes this kernel. Let $P$ be the position distribution. For a polynomial $p(x)$ in $x/T$ define the quadratic field observation with kernel
$$
                 L_p(x,y)=K(x,y)\,(p(x)+p(y))/2 .                \tag{B8}
$$
Call the corresponding random variable $A_p$, as in (R14). Its expectation is $\int p\,dP$. We can estimate expectations of products of **one, two or three** such variables, for monomials of individual degrees $\le m/2+h(A')$ and total degree $\le m+h(A')$ with any fixed $A'$. These estimates have maximum root mean squared error $\le\delta_*^m e^{-C_* S}$ at the camera budget (B7).

Here are details. The lens polynomial separation is geometric, independent of $P$. Apply the position moment argument just used for the slit to each plane-wave factor on the two caps and the whole disk, with $|s|\le2$. For the whole-disk **coefficient** errors, one can take the Taylor expansion in the $s$-independent argument in the remaining factors after extracting a coefficient. More explicitly a factor $e^{i s\theta\cdot X}$ supplies $(i\theta\cdot X)^j/j!$ and the other plane waves have a real line remainder at order $Km+1-j$. Its fourth norm including the prefactor is at most $e^{C_Km}w^{Km+1}$ by the binomial estimate on the two factorials and the moment bound. After the extraction factors this and the cap errors are $\le a^{10m}$ for the stated $K$. The fourth and higher fixed norms of each $A_p$ for monomials are at most $e^{Cm}$ by Gaussian products and the moment bounds. Use the same direction interpolation as A13 §7 to obtain weights of sup norm $\le e^{Cm}t^{-j}$ for each mixed monomial of degree $j$. The approximation argument also works in any fixed $L^p$ used for a product below by increasing the Gaussian moment constant.

For products use ordered **distinct** clicks in the same cell as in (R9), dividing by the corresponding power of $B$. Conditional means are the products of the integrated weights. For variance expand against their conjugates as in (R10). With no shared click the conditional covariance term is zero. With one shared click use two sup norms on those weights for a cost at most $e^{CS}t^{-m}/B$. All unshared integrals use their bounded fixed moments, jointly by Hölder with the field norm. With two or three shared clicks use the total degree constraint and $B\ge1$ to bound by $e^{CS} t^{-2m}/B^2$. Together with the conditional mean fluctuations this proves the asserted accuracy. The statements extend by linearity to any fixed list of monomials after translation of the position origin by $\le\Delta$, at a factor $e^{Cm}$ since $\Delta\le T$.

Use the countable probability fit of A13 on the measured expectations. In all these applications continuity in the pre-displacement source law follows by integrating continuous functions of finitely many positions against independent draws of $Z$, with integrable polynomial bounds. For a precise risk convention, the comparison proof needs a sufficiently small fixed error tolerance of the form $\delta_*^m e^{-C_*S}$ on the data. Take the root mean square error smaller by $e^{-C''S}$ and fit to within that smaller accuracy. The probability of violating the comparison tolerance can be made at most $e^{-C''' S}$ for arbitrarily large fixed $C'''$ by Markov's inequality. Since fitted and true target norms are at most $e^{Cm}$ by A1, this costs negligible risk. The choices change only $C'$ in (B7). This also justifies the preceding references to fitting.


## 6. Disk comparison. The role of a third click

We prove that the data in §5 determine the moments needed by (B6). The very small displacement case will be handled separately in §10. Suppose
$$
                    R_Z>\Delta a^{12}.                            \tag{B9}
$$
For two fitted competitors let $P_1,P_2$ be the laws of the physical positions, $\bar P=(P_1+P_2)/2$, $\xi=P_1-P_2$. There is a choice of origin within distance $\Delta$ of zero such that $\bar P$ dominates
$$
             e^{-C S}\,{\rm Unif}([-\kappa R_Z,\kappa R_Z]^2).
                                                                    \tag{B10}
$$
Indeed the displacement law dominates such a box of twice that side length at the origin with mass at least $e^{-Cm}$. Cover the object ball by at most $C(1+\Delta/R_Z)^2$ balls of small radius relative to $R_Z$, centered in the object ball. One has probability at least the reciprocal under the average pre-displacement law. Translate to this center and use (B9). We use this origin only for the comparison between the two fitted laws. The data at the original origin allow all the ensuing polynomial operations in either coordinate.

A second-order covariance as in (R15) involves high moments weighted by $\int K(x,y)^2dP(y)$. That weight can be small, and direct use of a reciprocal on an unbounded support needs care. We instead synthesize a weight by a third detection. The needed linear map is
$$
 c_f(x)=\iint K(x,y)K(x,z)K(y,z) f(y)\,d\bar P(y)d\bar P(z).       \tag{B11}
$$
The polynomial $f$ will be of degree $o(m)$. The proof has three steps.

1. A finite polynomial system on pupil variables can make the effective multiplier in (B11) reproduce evaluation at zero through many orders. We control its condition even at zeros of the disk Fourier transform.
2. A polynomial in the **physical** variable $y/T$ realizes this system using the actual $\bar P$ with a controlled approximation error.
3. The third cumulant of three measured quadratic field variables contains the desired weighted high moment. Every other difference term puts at most a little over half the degree on the changed variable, so the single statistics already bound it.

The polynomial $f$ depends on the two candidate laws only in a deterministic stability proof. No adaptive exposure or knowledge of the true law is needed to measure its monomial constituents.

### A useful bound on analytic test errors

Fix any required constant $D>0$ and any fixed upper order $m+o(m)$ for $\alpha$. We record two consequences of (B6) in the coordinates of (B10). All physical frequencies below have Euclidean norm $\le 4$. For any fixed $C_4$,
$$
 \left|\int (x/T)^\alpha e^{i q\cdot x}\,d\xi(x)\right|
                   \le e^{C_5 S} U,\qquad |\alpha|\le C_4 m.     \tag{B12}
$$
The same bound holds for integrals of the exponential against any complex frequency measure of total variation one. Truncating this exponential at degree $h(A_1)$ in $x$ can make the error at most $e^{-D S}U$ by taking $A_1$ large enough. The claims hold for each fixed $C_4$, with the constant in (B12) independent of $D$.

To verify, first truncate at degree $K_1m$ with a sufficiently large fixed $K_1$ depending on $\varepsilon,C_4$. The absolute real Taylor remainder against $P_1+P_2$ times the monomial is at most $e^{C_{K_1,C_4}m} w^{K_1m}$ by the high moment bounds. Take $K_1\varepsilon>10$ to make this at most $a^{5m}$ eventually, which is smaller than any fixed $e^{-D S}U$ since $U\ge\delta_*^m e^{-K_* S}$ and $\delta_*\ge a$. For the remaining polynomial use the first line of (B6) and absolute coefficient sum $\le e^{C T}$ in $x/T$. The sum after $h(A_1)$ is bounded by $\sum_{j>h(A_1)}(CT)^j/j!$. Since $T=m t$ and
$$
     \log\frac{h(A_1)}{e C T}\ge\log(1/t)-\log L_0-O(1)
                                    \ge \varepsilon L_0/3
$$
eventually, this proves both assertions.

Thus for any prescribed $D$, if the two laws have very close single statistics through $m/2+h(A')$ with $A'$ large enough, then
$$
     \left|\int (x/T)^\alpha e^{i q\cdot x}\,d\xi(x)\right|
                           \le e^{-D S} U                          \tag{B13}
$$
for all $|\alpha|\le m/2+h(A_2)$ with $A_2$ any previously fixed constant. Indeed the polynomial part uses just these single moments enlarged by $h(A_1)$. Bound each difference by $e^{Cm}\delta_*^m e^{-C_* S}$ from the measurements and coordinate translation and use $U\ge\delta_*^m e^{-K_* S}$. Choose $A',C_*$ sufficiently large. This is the only requirement on extra single moments in (B13).

## 7. A polynomial inequality for the circular pupil

For independent $a_1,a_2,a_3$ uniform in the unit disk write $k=a_1+a_2$ and $l'=a_1+a_3$. Define a Hermitian form on polynomials of degree $\le H\le m$ by
$$
  \mathcal T(P,Q)=
       \mathbb E\,\overline{P(k)}Q(l')\widehat{\bar P}(k-l'),\qquad
       \widehat{\bar P}(s)=\int e^{-i s\cdot z}\,d\bar P(z).
$$
The polynomial $P$ in the form is distinct from the position law. We show that with coefficient Euclidean norm,
$$
          \mathcal T(P,P)\ge e^{-C S}\|P\|_{\rm coeff,2}^2.        \tag{B14}
$$
The constant is independent of $H$ throughout the indicated range. The form is the mean squared modulus of
$$
             \int_{\mathbb B} P(a+b)e^{i b\cdot z}\,d\lambda(b)
$$
with $a$ uniform on the pupil and $z\sim\bar P$. Its value at $z=0$ alone would involve an ill-conditioned inverse of a disk average.

### Disk average and its two first moments together

Define polynomials in $a$ by
$$
      P_0(a)=\int P(a+b)d\lambda(b),\qquad
      P_i(a)=\int b_i P(a+b)d\lambda(b),\quad i=1,2 .
$$
We prove
$$
        \|P\|_{\rm coeff,2}
                    \le e^{C(H+1)}\sum_{i=0}^2\|P_i\|_{\rm coeff,2}. \tag{B15}
$$
Here is an explicit entire-function identity giving the inverse. Write
$$
          D(z)=\int e^{zb_1}d\lambda(b)
               =\sum_{j\ge0}\frac{z^{2j}}{4^j j!(j+1)!}.
$$
The disk moments follow by slicing as in (L8) of A12. Hence $D''+3D'/z=D$. Let $A$ be even with coefficients at $1,z^2,z^4$ respectively $1,-1/4,0$, continuing recursively by
$$
          A''-3A'/z-A=\tfrac14(2z^2D-4zD'),\qquad
                    B_1=-A'+z^2D'/4 .
$$
At degree zero and two the equation holds by those first coefficients. At $z^{2j}$ for $j\ge2$ the new coefficient of $A$ at degree $2j+2$ has multiplier $(2j+2)(2j-2)$. Both $A$ and $B_1$ have coefficients bounded by $C^{h+1}/h!$ at degree $h$. Indeed the right side has such a bound by the series for $D$, and multiplying the recursion by $(2j+2)!$ costs only a bounded factor on the preceding coefficient times $(2j)!$ and on the scaled right side. Differentiation and fixed polynomial factors preserve this bound up to the base constant. Substituting the two differential equations gives
$$
                            A D+B_1 D'=1 .                        \tag{B16}
$$
In detail $A'+B_1=z^2D'/4$ and $A+B_1'-3B_1/z=-z^2 D/4$, so the derivative of the left side is zero, and its value at zero is one.

In two formal variables $v$ let $z^2=v_1^2+v_2^2$. The symbols of the three averaging operators are $D(z)$ and $v_i D'(z)/z$ by rotation symmetry or polynomial coefficient comparison. Thus the identity operator on $P$ equals the first average followed by $A(\sqrt{\nabla^2})$, plus the two first moments followed by $\partial_i (B_1(z)/z)|_{z^2=\nabla^2}$ and summed. Here $\nabla^2=\partial_1^2+\partial_2^2$ and the notation uses only the terminating even power series on a polynomial. At each derivative degree $h\le H$ the coefficient norm of all these operations is at most $C^{h+1} H^h/h!$, using the binomial expansion of the Laplacian. Summing proves (B15).

### From two moments to the form

Normalize $\|P\|_{\rm coeff,2}=1$. By (B15) and the polynomial coefficient bound on the disk, the sum of $L^2$ norms of the $P_i$ on $a\in\mathbb B$ is at least $e^{-C m}$. By (B10) the law of $z$ dominates $e^{-C S}$ times the uniform probability on the box with half width $\rho=\min(\kappa R_Z,1/4)$, also when $R_Z>1$ by paying at most a polynomial factor in $m$. Here $\rho\ge e^{-C S}$ by (B9). Taylor expand the integrand of the form in $z$ through degree $m$. In the variable $z/\rho$ its constant and first coefficients are $P_0$ and $i\rho P_i$. The polynomial coefficient bound on this fixed box therefore gives rms at least $e^{-Cm}\rho$ for the polynomial, integrated also over $a$. The Taylor tail is bounded by $e^{Cm}(C\rho)^{m+1}/(m+1)!$, since $|a+b|\le2$. This is smaller than half that rms for all large $m$, even with arbitrarily small $\rho$. Squaring and paying the mass proves (B14).


## 8. Synthesizing the correcting weight

We now prove that for any fixed $D_*>0$ a polynomial $f$ in $y/T$ of degree at most $h(A_3)$ and coefficient sum at most $e^{C S}$ exists such that
$$
   \left|\int (x/T)^\alpha(c_f(x)-1)\,d\xi(x)\right|
                \le e^{-D_* S} U\qquad (|\alpha|\le J).           \tag{B17}
$$
Here $A_3,C$ may depend on $D_*$ and the previous choices, and $f$ may depend on $\bar P$. All cutoffs in this section are $o(m)$.

### First solve on pupil variables

Replace $\int e^{-i l'\cdot y}f(y)d\bar P(y)$ in (B11) temporarily by an arbitrary function $\Phi(l')$. The resulting $c$ is
$$
         \mathbb E\left[e^{i k\cdot x}
                     \Phi(l')\widehat{\bar P}(k-l')\right] .       \tag{B18}
$$
This follows by using $a_1,a_2,a_3$ in (B11) on the differences $x-y,x-z,z-y$ respectively. Choose $\Phi$ of degree at most $H_1=h(A_1)$ solving
$$
          \mathcal T(P,\Phi)=\overline{P(0)}
                   \quad\text{for all such polynomials }P.
$$
Its coefficient sum and its supremum on $|l'|\le2$ are at most $e^{C_6 S}$ by (B14), with $C_6$ independent of $A_1$ once $H_1\le m$. Therefore (B18) has all the Taylor coefficients of 1 through $H_1$. The truncation estimate after (B12) proves (B17) for (B18) with half the error bound by fixing $A_1$ large enough. No coefficient of $x$ depends on the unknown contrast $\xi$ except through the evaluation in (B17).

### Moving the polynomial to a detector statistic

By (B12) it suffices to approximate $\Phi(l')$ uniformly on $|l'|\le2$ to error $e^{-C_7 S}$ with an arbitrarily prescribed fixed $C_7$. Write $\Phi(l')=\sum_\beta \phi_\beta(l')^\beta$. Set $H_2=h(A_2)$ and define on polynomials $g$ in physical position the linear functional
$$
 \mathcal L(g)=\sum_{|\beta|\le H_1} i^{|\beta|}\phi_\beta
       \int\sum_{|\gamma|\le H_2}\frac{(-y)^\gamma}{\gamma!}
                      \partial^{\beta+\gamma}g(y)\,d\bar P(y).     \tag{B19}
$$
It extrapolates a derivative from the actual position toward zero. On $g(y)=e^{-i l'\cdot y}$ the same formula gives $\Phi(l')$ up to an error bounded by
$$
         e^{C_6 S}\,(C R)^{H_2+1}/(H_2+1)!
$$
by Taylor's theorem on the real phase. This is below $e^{-C_7 S}/3$ for large enough $A_2$, since $\log(h(A_2)/(C R))\ge\varepsilon L_0/2$ eventually. Also use $H_2\le m$ eventually so the moment constant is independent of $A_2$.

The next point is important when $\bar P$ is concentrated on an almost flat set or near a single position. We need control of the norm of the functional for arbitrarily larger polynomial cutoffs. Directly inverting a moment matrix at that larger degree for a list of low derivatives can be too expensive.

For all polynomials of degree at most $m$ and $|\nu|\le H_1+H_2$,
$$
  \|\partial^\nu g\|_{L^2(\bar P)}
        \le e^{Cm}(m/R_Z)^{|\nu|}\|g\|_{L^2(\bar P)} .              \tag{B20}
$$
Indeed condition on the pre-displacement position $x_0$ and expand $g(x_0+R_Z t)$ in $t$. The shift variable divided by $R_Z$ dominates uniform on a fixed small box with weight $e^{-Cm}$. Hence the coefficient norm is at most $e^{Cm}$ times the conditional rms. Derivative coefficients cost at most $(m/R_Z)^{|\nu|}$ in physical variables. Evaluating the resulting polynomials in rms at the actual normalized shift costs at most $e^{Cm}$ from its moments through $2m$. Now average over $x_0$. This proves (B20) without using any regularity of the object density.

Cauchy–Schwarz, (B20) and the position moments bound the norm of (B19) on **every** polynomial subspace through degree $m$ by $e^{C_8 S}$ with $C_8$ independent of any new cutoff. Indeed $m/R_Z\le a^{-13}$ by (B9), $|\beta|+|\gamma|\le H_1+H_2$, and $(C R)^{|\gamma|}/\gamma!\le e^{Cm}$. Take $H_3=h(A_3)\le m$. Finite-dimensional Riesz representation, conjugating the representer to use a bilinear pairing, gives a polynomial $f$ of degree $\le H_3$ such that
$$
           \int f g\,d\bar P=\mathcal L(g)\quad(\deg g\le H_3),
                 \qquad \|f\|_{L^2(\bar P)}\le e^{C_8 S}.
$$
The coefficient sum of $f$ in $y/T$ is at most $e^{C_9 S}$ by (B10), since $\max(1,T/R_Z)^{H_3}\le e^{O_{A_3}(S)}$. This latter constant may depend on $A_3$.

Compare both sides on the exponential by replacing it first by its Taylor polynomial of degree $H_3$. On the integral side the error is at most
$$
       e^{C_8 S}(C R)^{H_3+1}/(H_3+1)!
$$
by the rms Taylor remainder. On the $\mathcal L$ side, differentiating the truncated series loses at most $H_1+H_2$ degrees. Each derivative gives just a frequency factor and a Taylor series shortened by its order. Thus the error is at most
$$
       e^{C_{10} S}\max_{H_3+1-H_1-H_2\le j\le H_3+1}
                                      (C R)^j/j! .
$$
Here $C_{10}$ is independent of $A_3$. In detail use $|l'|\le2$, the coefficient sum of $\Phi$ and Cauchy–Schwarz between $y^\gamma/\gamma!$ and the exponential remainder, with moment orders at most $2m+2$ for large $m$. Choose $A_3$ last so both errors are below $e^{-C_7 S}/3$. The resulting frequency error enters (B18) against a measure of variation at most $e^{-C_7S}$, so by (B12) it supplies the remaining half of the tolerance in (B17). This completes the synthesis.

## 9. What the measured cumulant estimates

For three polynomials $p,q,f$ use the joint third cumulant
$$
    \kappa_P(p,q,f)=\mathbb E[(A_p-\mathbb E A_p)
                              (A_q-\mathbb E A_q)(A_f-\mathbb E A_f)]
$$
under physical position law $P$. There is no complex conjugation. For $x,y,z$ independent with that law,
$$
  \kappa_P(p,q,f)=\frac14\mathbb E
    K(x,y)K(y,z)K(z,x)
      (p(x)+p(y))(q(y)+q(z))(f(z)+f(x)).                           \tag{B21}
$$
To verify it, Gaussian pairing of the three quadratic integrals cancels every permutation containing a fixed point on centering. The two cycles remain and give equal integrals because all three kernels are symmetric. The six-factor pairing follows by expanding in independent complex normals and using $\mathbb E g^a\overline g^b={\bf1}_{a=b}a!$, or by polar integration. Approximation by finite sums of products is justified on the true laws by the bounded plane-wave integral for $K$ and the finite polynomial moments. Each of the three factors of $1/2$ comes from (B8). This proves (B21).

For $|\alpha|\le J$ take $p,q$ monomials in $x/T$ of degrees as equal as possible with product $(x/T)^\alpha$. Use $f$ of (B17). The measured products through order three determine the difference of the two cumulants up to an absolute bound $e^{C S}\delta_*^m e^{-C_* S}$ when the data of two candidates agree to the prescribed accuracy. Indeed the cumulant is a fixed sum of products of expectations, each bounded by $e^{C S}$ using the moment bounds and the coefficient sum of $f$. The required single and product degrees in §5 hold for sufficiently large $A'$. There is no sampling of a new $f$ after fitting.

To compare (B21) use the identity for the signed change of the product measure
$$
  P_1^{\otimes3}-P_2^{\otimes3}
         =\sum_{\rm cyclic}\xi\otimes\bar P\otimes\bar P
                      +\tfrac14\xi^{\otimes3}.
$$
The term in which both $p$ and $q$ are at the changed variable $y$, and only $y$ changes, gives precisely
$$
             \frac12\int(y/T)^\alpha c_f(y)\,d\xi(y).
$$
There are two equal contributions, one for each position of $f$. All remaining terms have at least one changed variable carrying polynomial degree at most $\lceil J/2\rceil+H_3$. This includes the triple change, where one can always take a different variable from the one carrying both high powers. In that variable the kernels are mixtures of exponentials of frequencies of norm at most 2. By (B13) and the bounds on coefficients and moments in the other variables, their total contribution can be made at most $e^{-D_* S} U$. In detail the expanded polynomials and the integrals of absolute powers in the other variables cost at most $e^{C S}$ for a fixed $C$ after $A_3$ is chosen. Apply (B13) with $D>D_*+C+2$, then choose $A',C_*$ accordingly. This order of choices is possible because (B17) used only (B12).

It follows by (B17) that $|u_\alpha|\le C e^{-D_*S} U$ throughout $|\alpha|\le J$, with the measured cumulant term included by increasing $C_*$. Take $D_*>C_3+5$ in (B6) before the construction. This forces $U=\delta_*^m e^{-K_* S}$. The desired target comparison and risk bound now follow by §§4–5. The third measurement is used only to remove a weight. Its sublinear degree adds no leading shot cost.


## 10. Very small displacement

If (B9) fails, then $R=\Delta$ and the clean disk comparison of A13 §§6–7 is stable as follows. Work at the original origin and in the coordinate $Y=X/\Delta=U+Z/\Delta$. Through any fixed multiple of $m$, the shift $Z/\Delta$ has root moments bounded by $C a^{12}$. In particular the event $|Z|/\Delta>m^{-8}$ has probability at most $e^{-c L}$ by Markov's inequality at order $m$. By Cauchy–Schwarz its contribution to integrals of any polynomial of degree at most $2m$ and coefficient sum $e^{Cm}$ in $Y$ is negligible since the $4m$-th root moment of $|Y|$ is at most $1+C a^{12}$. The same holds with additional factors bounded by one.

Obtain comparisons in the $Y$ coordinate by rescaling the statistics of §5. For total degrees through $m+O(h(A'))$, division by $\delta_*^{m+O(h(A'))}$ costs at most $\delta_*^{-m}e^{C S}$. Thus with sufficiently precise input data, (R15) of A13 is available for this displaced law with arbitrary accuracy $e^{-C'm}$ in its ordinary single and second moments of the specified degrees. Its proof is unchanged since it is an identity for the field variables. The approximation of the kernel square through $h(A')$ used after (R15) works **under the integral**. Indeed the integrated error times powers of $Y,Y'$ through order $2m$ costs at most $e^{Cm}(C\Delta)^{h(A')+1}/(h(A')+1)!$ by the real Taylor remainder and the root moment bounds. For the weight $c(Y)$ itself with a prescribed argument, use this estimate with $|Y|\le1+m^{-8}$. Use the orders of A13 with $H_0=h(A')$, enlarging the available fixed constant in the statistical degree budget if necessary. This gives (R16) with arbitrarily small exponential error and the supremum there restricted to the enlarged ball.

For (R17) on this enlarged ball, in the integral defining $c(zY)$ restrict first to $|Y'|\le1+m^{-8}$. On $|z|\le(2/5)/\Delta$ the real part of the integrated exponential is bounded below by $e^{-0.81}\cos(1.31)$ for large $m$, by the same argument as in A13. The omitted probability contributes at most $e^{0.81}e^{-cL}$ in modulus, since $Y'$ is real. Thus the reciprocal polynomial approximation works here too. Its coefficient sum and approximation errors are as in (R17).

The target polynomials have polynomial supremum on $|Y|\le1+m^{-8}$. In detail, expand along a diameter in Chebyshev polynomials and use $|T_j(1+t)|\le e^{C j\sqrt t}$ for small $t\ge0$, by the cosine or hyperbolic cosine formula. The enlarged supremum is at most $C m$ times the original one, which is $O(m^3)$ in two dimensions by the segment proof of A13. For the **vector** we use the following sharper estimates. On a diameter the increase of the polynomial between radius 1 and $1+m^{-8}$ is at most $C m^3 m^{-8}$ times the original supremum by summing derivatives of the individual Chebyshev terms, bounded on this range by $C j^2$ from the hyperbolic sine formula. The enlarged supremum is therefore at most twice the original one. On the event of a small displacement compare the two values via the intersection of the line with the enlarged ball, or use its uniform multivariate derivative bound as follows. At any interior point of the ball, the radial directional derivative costs at most $C m^3$ times that enlarged supremum by the diameter bound. For points at radius at least $1/2$, every tangential derivative costs at most $C m^2$ times the same supremum, by restriction to the circle and summation of its trigonometric coefficients through order $m$. For smaller radii use a chord of length bounded below in any direction. Thus the full gradient is $O(m^6)$ and the displacement error is $O(m^{-2})$ per coordinate, which vanishes in vector norm after multiplication by $O(m)$. The excluded event is negligible as above.

Consequently the last comparison of A13 §7 applies to the two displaced laws. Use polynomial moments on the full space for $\phi P_\mu$, dropping the rare outside contribution by the stated tail estimate. Divide by the true weights only on the enlarged ball. The fitted expectations of the target polynomials on $Y$ agree with vanishing vector error, and hence so do the target expectations on the actual unblurred $U$. This proves the remaining disk case.

Combining the upper bounds with §2 and letting $\varepsilon$ decrease to zero after the large-$m$ limit proves (B1). The constants in the $o(L)$ may depend on $C_0$, and this proof is not an estimate at fixed finite brightness for a particular bench. The theorem includes arbitrary resolution of arrival patterns within the named temporal modes. The interaction with unresolved temporal modes is treated in [BINNING](BINNING.md) and [ANGULAR](ANGULAR.md). Further issues include noise from other sources at simultaneous large brightness and displacement, and errors held fixed across entire cells.

