# Power accuracy for small stress weight on complex compact sets

**Proved.** There is a stronger interpolation result on the *interior* of the common analytic domain. On every fixed compact subset of $\Omega^2$ from §8 of [NOTES.md](NOTES.md), with any fixed number of derivatives, the full single-correlator crossing error can be made $O(p^{1+\delta})$ for some $\delta>0$ as $p=\kappa_T^2\downarrow0$. The changes other than the stress term need only affect **spin two**, at $O(|\log p|)$ successive entries of the high Wick tower. The choice of data and $\delta$ may depend on the compact set, cutoff, derivative order and $s$. This improves the compact-set estimate of [INTERPOLATION.md](INTERPOLATION.md), where the strip bound up to the endpoints remains useful separately.

Take $1/2<s<1$ for the single correlator. The same proof works for the mixed Wick examples of §8 for $1\le s<3$, including the Ward ratios for a finite list of external scalar powers. Take the tower
\[
                  D_j=2s+2+2j,\qquad j\ge j_0
\]
starting above any prescribed fixed cutoff (choose $j_0$ sufficiently large). One may preserve all other weights and dimensions except the insertion of stress. The changed dimensions have shifts of magnitude at most $\sqrt p$ and the weights have relative changes at most $\sqrt p$. For compact sets of Euclidean configurations or of real independent $0<z,w<1$, **no shifts at all** are needed. Moreover any prescribed finite list of continuous linear tests as in §8 can simultaneously be met exactly. In this last assertion, for the version without shifts require those tests to be bounded in terms of the indicated real or Euclidean configurations and finitely many jets.

This is about crossing error, even if infinitely many derivatives in aggregate are probed by a norm on a compact set. It does not give full crossing for a nonzero stress weight. As shown in LIMIT, at fixed $p>0$ changing spin two alone cannot suffice.

## 1. Counting possible poles

**Proved.** Work with the normalized spin-two response $F(D)$ of §8, divided by $4^D$. This can be a vector of analytic functions in the two cross ratios, including the crossing difference or the individual channel terms. For a norm use the maximum of their absolute values on the prescribed compact set, including the desired finite jets. The equal-leg recurrence has coefficients $f_n$ at even levels as in §8. Individually their denominators suggest $O(a^2)$ possible roots down through level $O(a)$. A linear bound will be important.

At even $n\ge2$ the only possible new poles are among
\[
              D=\frac{3-n}{2},\quad 4-n,\quad -1-n .             \tag{P1}
\]
They are at most simple. I give the argument to justify continuation even far to the left. Use both Casimir equations of [Hogervorst, Osborn and Rychkov, arXiv:1305.1321](https://arxiv.org/pdf/1305.1321), (2.3)–(2.7), for the same block with equal dimensions in each pair. After extracting the leading power $r^D$, these are coefficientwise rational identities in $D$ by the quadratic recurrence. Indeed they hold on a real open interval of physical blocks. For example, taking the lowest two-particle spin-two Wick primary as the single-particle dimension varies gives such an interval. The overall block normalization cancels. The quartic equation preserves the filtration by radial powers. In (2.6) with $2\varepsilon=1$, the two multipliers have opposite degrees in the simultaneous scaling of $z,w$, and each $D_z$ or $D_w$ of (2.7) only maintains or increases degree. These statements can first be used away from $z=w$ with a generic fixed ratio. The change to radial arguments starts with a homogeneous linear change in each of the two variables.

On the leading term $r^{D'}P_j(\eta)$ the degree-preserving parts of the two operators have eigenvalues
\[
       \tfrac12[D'(D'-3)+j(j+1)],\qquad
             j(j+1)(D'-1)(D'-2).
\]
This follows as well by taking the leading term in those equations for general even spin $j$, using the two-particle Wick block of spin $j$ for an open interval of $D'$, and then polynomial continuation in $D'$.

Suppose a pole at $D=\lambda$ increases its maximum order so far at level $n$ (order zero before any occurrence). Multiply by the new power of $D-\lambda$ and take the limit in all terms up to this level. Only level $n$ survives, so at least one even $j$ has the two eigenvalues at $(\lambda+n,j)$ equal to those at $(\lambda,2)$. Equality of the two eigenvalues is equality of the unordered pair of squares
\[
                    \{(D'-3/2)^2,(j+1/2)^2\}.
\]
Indeed they determine the sum and product of the squares. For $n>0$ this gives exactly the alternatives (P1) as necessary conditions. At a single level the order can increase by at most one from division by the linear quadratic-Casimir divisor. The lists in (P1) for even $n$ have no repetitions even across different levels. This proves the claim. Only necessity is used, so extra canceled roots in (P1) are harmless.

## 2. A bound uniform in the shift of the half-plane

**Proved.** For each sufficiently large integer $a$ choose $A\in(a,a+1)$ as below. Put
\[
 \Pi_A(D)=
 \prod_{\lambda>-A\text{ in (P1)}}\frac{D-\lambda}{D+2A+\lambda}.
\]
Each factor has modulus at most one for $\Re D\ge-A$ and modulus one on the boundary. The product is finite. Moreover
\[
             1\le\Pi_A(3)^{-1}\le\exp(C A) .                    \tag{P2}
\]
There are $O(A)$ factors separated in $\lambda$ by at least $1/2$. Ordered by decreasing $\lambda$, the $i$th denominator $3-\lambda$ in the inverse product is at least $i/2$. Every numerator is $O(A)$. Thus the product is bounded by $(C A)^n/n!\le\exp(C A)$ with $n$ its length.

We can arrange on this half-plane that $\Pi_A F$ is holomorphic and
\[
 \|\Pi_A(D) F(D)\|\le
        \exp(C_K A)(1+|D|)^c \exp(\tau|\Im D|),
             \qquad \tau<\pi.                                   \tag{P3}
\]
Here $K$ denotes fixed compact-set and test information. The constants $C_K,c,\tau$ are independent of $A$. In the cases without shifts, one can take $\tau<\pi/2$. To prove this, consider first the line $\Re D=-A$. Let $\lambda_{n,j}$ be the *quadratic* roots from §1 of INTERPOLATION,
\[
       \lambda_{n,j}=\tfrac32-\tfrac n2+\frac{6-j(j+1)}{2n}.
\]
Write $d_n(A)=\min(1,\min_{0\le j\le n+2}|\lambda_{n,j}+A|)$. We may choose $A$ not at a root or a pole of the preceding expressions, with
\[
       \sum_{2\le n\le 8(a+4),\, n\ {\rm even}}-\log d_n(A)
              \le C a.                                         \tag{P4}
\]
Indeed integrate over $(a,a+1)$. Only roots with $|\lambda_{n,j}+a|\le2$ matter. There are $O(a)$ such pairs. For a fixed $j$ the expression is at least $1/2$ decreasing per unit $n$ when $j\le2$. When $j\ge3$, put $v=j(j+1)-6$. The near-root condition gives
\[
           |n+v/n-(2a+3)|\le4 .
\]
Here is a direct count that includes the possible turning point. Write $M=2a+3$. Necessarily $n\le M+6$. For a fixed $n$ with $M-n\ge8$ we have $j(j+1)$ in the interval $n(M-n\pm 4)+6$. Its length is $8n$ and the spacing at its lower end is at least a constant times $\sqrt{n(M-n)}$. Thus the count is $O(1+\sqrt{n/(M-n)})$. Summing over $n$ gives $O(a)$ by comparison with the integral of $x^{-1/2}$. The bounded number of remaining levels near $M$ contribute $O(\sqrt a)$ each. The integral for an individual root of $\max(0,-\log|\lambda_{n,j}+A|)$ is at most two. This proves (P4).

On this line $|D-\lambda_{n,j}|$ is at least both $d_n(A)$ and $|\Im D|$. The norm estimate for the raising term in §8 shows that the successive factors bounding the partial sum of the $L^2$ norms through level $n\le8(a+4)$ are at most
\[
         1+\frac{5(|D|+n)}{n\min_j |D-\lambda_{n,j}|}
                \le \frac{C a}{n d_n(A)}.
\]
The product is at most $\exp(C' a)$ by (P4) and the factorial bound, using steps of two. At higher levels the divisor has absolute value $\ge c' n(n+|D|)$, from its real and imaginary parts as in §8. The remaining product costs only a fixed polynomial in $1+n$. This proves $\|\Pi_A f_n\|_2\le \exp(C''a)(1+n)^{c''}$ on the boundary. Each of these finite-dimensional vector functions is rational with no poles in the closed half-plane by (P1), and bounded at infinity by the recurrence for fixed $n$. The maximum principle after mapping to the disk, applied to all unit linear forms, gives the same estimate in the entire half-plane.

The estimate on $P_j(\cosh t)$ used in proving (7) in §8 now gives (P3). In the factor $\exp(D L)$ there, negative real parts cost at most $\exp(C_K A)$ on any fixed compact. The sum over level $n$ is majorized by a polynomial in $1+n$ times $R_0^n$ with $R_0<1$ uniformly there. Both channels are treated on a slightly enlarged compact using the same branches. The supremum of $|\Im L|$ on these enlarged sets can be taken less than $\pi$, and less than $\pi/2$ when the original $L$ is real in each channel. This also handles derivatives by Cauchy's inequalities. These estimates justify local normal convergence and holomorphy in (P3).

## 3. Exponential interpolation on the fixed compact

**Proved.** Let $q=2$, or $q=1$ if $\tau<\pi/2$, so that
\[
                           \alpha=2\tau/\pi<q .
\]
There are real coefficients $c_j,d_j$ with $\max(|c_j|+|d_j|)\le\exp(C_1 N)$, $d_j=0$ if $q=1$, such that
\[
       \left\|F(3)-\sum_{j=j_0}^{j_0+N-1}
                (c_j F(D_j)+d_j F'(D_j))\right\|
                    \le \exp(-c_2 N)                            \tag{P5}
\]
for all sufficiently large $N$. The derivative is in dimension. Here $c_2>0$.

Choose $a=\lfloor\eta N\rfloor$ with $0<\eta<1/4$ fixed and small, to be specified, and use $A$ from (P4). In $z=D+A$ work in the right half of $|z|<R=8N$. Put $x=3+A,\ u_j=D_j+A$. All these numbers are in $(0,R/2)$ for large $N$. With the logarithm real on the positive real axis set
\[
    H(z)=\exp\{\alpha z(\log(z/R)-1)\},\qquad
    b_j(z)=\frac{z-u_j}{z+u_j}\frac{R^2+z u_j}{R^2-z u_j},
        \qquad B(z)=\prod_j b_j(z)^q .
\]
These are auxiliary variables independent of the cross ratios. On the diameter and the outer semicircle $|B|=1$, by taking moduli in the two factors. Also $|H(z)|\le\exp(-\tau|\Im z|)$ in the half-disk, using
\[
  |\Im z|(\pi/2-|\arg z|)\le\Re z.
\]
Thus $Q(z)=H(z)\Pi_A(z-A)$ satisfies $\|Q(z)F(z-A)\|\le \exp(C_K A)(1+2R)^c$ on the boundary by (P3).

Integrate
\[
               \frac{Q(z)F(z-A)}{(z-x)B(z)}
\]
over this boundary, with the $1/(2\pi i)$ factor. Near zero one may indent the diameter with a vanishing semicircle since $z\log z\to0$ and all other factors are regular. The pole at $x$ has residue $Q(x)F(3)/B(x)$. Those at the $u_j$ give linear combinations of $F(D_j)$ and, if $q=2$, $F'(D_j)$. Their coefficients are real by reflection. After multiplying the integral by $B(x)/Q(x)$ and moving the latter residues to the other side we get the difference in (P5) with norm bounded by
\[
          C(R/x)\exp(C_K A)(1+2R)^c |B(x)/Q(x)|.                 \tag{P6}
\]

The bound gains an exponential factor even for $\tau$ very close to $\pi$. In fact
\[
 \begin{split}
  \log |B(x)| &\le -q x\sum_j\frac{2}{u_j}+
                                  Cq x\sum_j \frac{u_j}{R^2}\\
               &\le -q x\log(N/x)+C' x ,\\
  -\log |H(x)|&=\alpha x\big(\log(N/x)+\log 8+1\big).
 \end{split}
\]
The first inequality follows from $\log((1-t)/(1+t))\le-2t$ for $0<t<1$ and $\log((1+t)/(1-t))\le 3t$ for $0<t<1/4$. The reciprocal sum is bounded below by the integral over $N$ unit intervals since $u_j=A+2s+2+2j$. The constants here may depend on $j_0$ but are independent of $\eta$ in the stated range. By (P2), the logarithm of (P6) is at most
\[
                -(q-\alpha)x\log(N/x)+C''_K x+O(\log N).
\]
Fix $\eta$ small enough that $(q-\alpha)\log(1/\eta)>C''_K+2$. Since $x/N\to\eta$, this proves the error claim.

For the size of individual coefficients, use the circle of radius $1/4$ about $u_j$ in the residue formula. There $|z-x|$ is bounded below by a positive constant for $j_0\ge1$. Also $|Q|\le1$ and $|B|^{-1}\le\exp(C N)$. For the latter, $|z-u_k|\ge |j-k|$ for $k\ne j$, $|z+u_k|\le C N$, and each second factor of $b_k$ has modulus bounded below by a positive constant. Use the factorial bound on $\prod_{k\ne j}|j-k|$ from INTERPOLATION §2. The single factor with $k=j$ costs at most a polynomial in $N$. The two desired coefficients follow by taking $1$ and $z-u_j$ in place of $F(z-A)$ on this circle, since the remainder of order two contributes no residue. The prefactor $|B(x)/Q(x)|$ is already exponentially small. This proves (P5).

## 4. Returning to positive weights

**Proved.** Let $w_j>0$ denote the squared Wick couplings after multiplication by $4^{D_j}$. Both $w_j$ and $1/w_j$ are at most exponential in $N$ for the indices in (P5). The lower estimate follows from the same Gram argument as (J5) in [JETS.md](JETS.md) or INTERPOLATION §3. For $s\ge3/2$ the same comparison still works on replacing $s-1/2$ by one in that polynomial estimate. The upper estimate follows by comparing $w_j r_*^{D_j}$ to the aligned Wick sum. On complex disks of fixed small radius about these dimensions the norms of $F$ and its first two derivatives are at most exponential as well, by §8 and Cauchy's estimates. Fix $j_0$ sufficiently large that the disks lie strictly within $\Re D>3$.

With $t=4^3p$, add $tF(3)$ and use
\[
            w'_j=w_j-tc_j,\qquad D'_j=D_j-td_j/w_j .
\]
For $N=\lfloor c_3\log(1/p)\rfloor$ with $c_3>0$ sufficiently small, the changes of dimension and relative changes of normalized weight are $O(p^{3/4})$, and this holds for the original couplings squared as well, since they have the additional relative factor $4^{D_j-D'_j}$. In particular they satisfy the stated $\sqrt p$ bounds and preserve positivity and the fixed cutoff. The residual has norm bounded by
\[
             t e^{-c_2 N}+t^2 e^{C_4 N}
\]
by Taylor expansion about each $D_j$ and (P5), with $C_4$ independent of $N,p$. Reducing $c_3$ once more gives $O(p^{1+\delta})$ with some $\delta>0$.

For the exact finite-test assertion choose a finite set of reserved Wick indices above the cutoff whose $F(D_j),F'(D_j)$ span the tested response space, as proved in §8 of the notes, “Stronger versions with the same tower”. In the real or Euclidean case it suffices to span the response at all real dimensions above the cutoff and at stress with the values alone. Indeed applying the proof of (6) to the tail gives vanishing on the entire real half-line if a form vanishes on the tower. Choose $j_0$ above the reserved indices, and include the compact sets controlling the finite tests in the norm of (P5). The tested residual belongs to this fixed span and is $O(p^{1+\delta})$. The finite local inverse in §8 thus corrects it exactly by changes of order $O(p^{1+\delta})$ in the reserved entries. With no dimension shifts use just a linear right inverse. These corrections have the same bound in the original compact norm, as the reserved block functions are fixed and regular in their dimensions. This completes the proof.

**Numerical diagnostics.** In `search/power.py` the joint Casimir condition is checked at the quadratic roots through level 200. The script also tests the count near the shifted line, half-disk damping and boundary norms, first and second residues, and finite block examples. See `output/power.txt`. The finite block examples test the formulas with a fixed small shift. They have no role in proving the large-$N$ estimate.

