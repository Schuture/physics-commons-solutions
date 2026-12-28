# The exact nonlinear field on a true click string

**Proved analytically, using the random matrix result in [stability.md](stability.md).** At **every fixed** $\beta>1$, with probability tending to one under the true joint law, the field equation of [recenter.md](recenter.md) has a solution with the predicted empirical law and zero source. Its real Jacobian has a bounded inverse. The solution is locally unique on a ball of radius a fixed multiple of $\sqrt m$. It can be found to accuracy $2^{-m^B}$ for any fixed $B$ in polynomial time. We give a version with failure smaller than any inverse polynomial for any fixed positive tolerance on the limiting empirical law. There is still a conditional likelihood to compute after solving this equation. The probability guarantee here is for true masks.

## 1. Scaled coordinates

Write $w=\sqrt d A$ where $A$ is the field of recenter.md. Use its fixed parameters $q,z$, and take
\[
 \begin{split}
    \gamma&=1-q,\qquad c=1-z,\qquad\tau=c\gamma,\qquad d=(1+\rho)^{-1},\\
    R_i&=(d/\gamma)e^{-|w_i|^2/\gamma},\\
    M_i(w)&=0\quad\text{at vacuum},\qquad
    M_i(w)=w_i/(1-R_i)\quad\text{at click},\\
    B(w)&=M(w)-c w,\quad L=\frac{C-\gamma I}{zC+\tau I},
                \qquad H=U L U^\dagger,\qquad
    F(w)=w-H B(w),\quad J=I-HD,\quad D=B'(w).                    \tag{1}
 \end{split}
\]
Here $C$ is the real covariance of Section 2 in [iteration.md](iteration.md), i.e. $d/(1\mp\tanh r)$ at active real and imaginary coordinates, and $d$ otherwise. Use real-linear derivatives, Euclidean real adjoints, and $\|v\|_m=\|v\|/\sqrt m$. The measured string is implicit. All scalar constants are fixed in (1), including during differentiation. $B$ has bounded first and second derivatives at each site, uniformly over amplitudes, and $D$ is real symmetric. The equation $F(w)=0$ is equivalent to $b=0$ in (3) of recenter.md. In fact multiplying (1) by the filter denominator in output coordinates gives $\mathcal C(w-M)+\gamma M$, where $\mathcal C=UCU^\dagger=d(I-\mathcal K)^{-1}$. The next multiplication by $(I-\mathcal K)/\gamma$ gives the negative of the scaled source. All these maps have uniformly bounded norms and inverses.

We call a field typical if its empirical law together with the bit is close to the law of a circular normal $w$ of variance $q$ followed by a vacuum with probability $R=(d/\gamma)e^{-|w|^2/\gamma}$ and otherwise a click. Use weak convergence and convergence of the second moment. For a metric one can use bounded Lipschitz distance plus the absolute second moment difference. Statements about sufficiently small fixed tolerances follow also by contradiction along sequences of errors tending to zero. All continuous tests with at most quadratic growth on either bit then have the correct limiting means by uniform integrability.

We use (8) of iteration.md in the form
\[
       \left\langle\frac C{zC+\tau}\right\rangle=1,\quad
       \left\langle\frac1{zC+\tau}\right\rangle=\gamma^{-1},
       \quad\langle L\rangle=0,\qquad 1-zL=\gamma/(zC+\tau).
\]
Here brackets use the **limiting** real trace weights $a_j=\alpha/2,\alpha/2,1-\alpha$ on the three sectors $j=+,-,0$, all positive. Write $l_j$ for the three distinct values of $L$. In the target empirical law,
\[
 \mathbb E|w|^2=q,\qquad \mathbb E\bar w B=zq,\qquad
   \mathbb E|B|^2=b_0=z^2 q+\gamma z=z(z+\tau).                  \tag{2}
\]
Indeed $B=z w+(M-w)$, the latter summand has zero conditional mean given $w$ and squared mean norm $\gamma z$ by the definition of $z$.

Let $d_2$ be the limiting real mean square of $D$ at typical fields and $l_2=\langle L^2\rangle$. Then
\[
          \langle D\rangle\to0,\qquad
          d_2=z(1-z)+\gamma\,dJ_q/dq,\qquad l_2 d_2<1,            \tag{3}
\]
where $J_q=\phi'(-\log(1-q))$. For the first two identities the derivatives of $M$ in complex and conjugate variables are $n_i/u$ and one of modulus $|b_i|/u$ in (7) of recenter.md, with zero at vacuum. Use the means there and (9) there, so $d_2=(C_+-x)/u^2-c^2$. For strictness differentiate the input identity for $Q$ as in Section 2 of [efficient.md](efficient.md) to get
$Q'(z)=\gamma l_2/(1-z(1-z)l_2)$ with positive denominator. Apply the strict slope comparison of [optimal.md](optimal.md).

## 2. Conditioning on the two vectors

Here fix a typical field and string and take an independent Haar network subject to an approximate match $\|F(w)\|_m\le\sigma$ for small $\sigma$. The following bounds are uniform over the near matches. More precisely, reveal first
\[
                    Y=U^\dagger B,\qquad w'=U L Y
\]
by disintegration. The remaining map from the complex complement of $Y,LY$ to that of $B,w'$ is Haar by invariance. The input lists $Y_+,Y_-$ are the real and imaginary parts of the active coordinates of $Y$, and $Y_0$ is its inactive part. As the two tolerances of typicality and matching go to zero, uniformly in these revealed data,
\[
             \|Y_j\|_m^2\to a_j z(zC_j+\tau),\qquad
                     m^{-1}Y_+^tY_-\to0.                        \tag{4}
\]
Indeed the three squared lengths solve a Vandermonde system by $\|B\|_m^2$, $\operatorname{Re} B^\dagger w'/m$, $\|w'\|_m^2$. The proposed values satisfy the system with limits (2), since
$\langle (zC+\tau)L\rangle=q$ and
$z\langle(zC+\tau)L^2\rangle=q$ by the identities of Section 1. The imaginary overlap gives the last assertion since $l_+\ne l_-$. In particular the Gram matrices are nonsingular at the limiting scales.

Enlarge the matched input space to the three complex modes spanned by $Y_+,Y_-$ in the active coordinates and $Y_0$ in the inactive ones. This space reduces $L$. For the third output image, conditional on the two vectors, use a uniform unit vector in their complex complement. Let $P$ be projection onto these three output modes, and $Q_0=I-P$. Now $H=H_1\oplus H_0$ in the decomposition, with $H_0$ given by a fresh Haar rotation of the remaining paired diagonal. In this section we show that for some $C_0$ and every fixed $\epsilon>0$, there is $\delta>0$ such that with conditional probability $1-e^{-\Omega(m)}$,
\[
   \|J^{-1}\|\le C_0,\qquad
     \max_{|E|\le\delta m}\|P_E J^{-1}H P_E\|\le\epsilon.         \tag{5}
\]
Here $E$ ranges over subsets of sites, $P_E$ projects to those complex coordinates. The empirical and match tolerances must be sufficiently small depending on the requested constants. All exponents of failure are uniform with those fixed tolerances. We first verify the finite-dimensional condition for (5).

Use an orthonormal complex basis of the first two modes obtained by orthogonalizing vectors close in norm to
\[
                   e_1=\frac{w}{\sqrt{mq}},\qquad
                   e_2=\frac{B-zw}{\sqrt{m\gamma z}}.
\]
Specifically use $w'$ in place of $w$ for these operations. Denote by $P_2$ their complex projection. In $PDP$ the entries involving the third mode are arbitrarily small outside exponentially small probability by sphere concentration and the zero limiting real trace of $D$. This includes its restriction to the real plane of that mode. Both diagonal means use trace, and the off-diagonal expectation is zero by symmetry and the complex structure. Thus it suffices to check invertibility of
\[
               I-(P_2 H P_2)(P_2 D P_2)                           \tag{6}
\]
on the first two modes at the limiting data. The third column of $I-H_1PDP$ in the block form tends to the corresponding column of identity. All approximations here mean within any fixed small constant for sufficiently small tolerances, with exponentially small exceptions for the random third image.

## 3. The radial and phase determinants

The real directions $e_1,e_2$ and $i e_1,i e_2$ separate into two blocks in (6) in the limit. For $D$ this follows coordinatewise since the coefficients multiplying $w_i$ are real and $D$ acts along and perpendicular to it. For $H$ it follows in input coordinates from (4). Write $g=\sqrt{\gamma z/q}$, $u_1=(1,0)^t$, $v_1=(g,-z)^t$. Let $L'$ interchange the $+,-$ eigenvalues of $L$, leaving the third fixed. On the radial and phase blocks, respectively, the limiting compressions of $H$ are
\[
         H_s=(a_s/z)u_1 u_1^t-(l_s/z)v_1v_1^t,\qquad
     l_s=\langle L L_s\rangle,\quad
     a_s=g^2\left\langle\frac{L L_s}{1-zL}\right\rangle,\quad
                     L_r=L,\ L_t=L'.                            \tag{7}
\]
To check, evaluate the matrix entries on $LY/\sqrt{mq}$ and $(1-zL)Y/\sqrt{m\gamma z}$ using (4). The lower diagonal entry is $-z l_s$, the off-diagonal is $g l_s$ and the first entry uses $\langle L^2 L_s/(1-zL)\rangle$. Multiplication by $i$ interchanges the two active factors. We have $a_r=1$ by (4) and the norm in (2), and $a_t<1$ since $l/(1-zl)$ is strictly increasing in $l$ and the two equally weighted active values differ.

Write $T=|w|^2/\gamma$, exponential of mean $\ell=q/\gamma$. Set $j_i=0$ at vacuum and $j_i=(1-R)^{-1}$ at a click, and $h_i=j_i-1$. Introduce
\[
        C_1=\mathbb E\frac{TR}{(1-R)^2},\qquad
        C_2=\mathbb E\frac{T^2R}{(1-R)^2},\qquad
        K_i=\mathbb E T^2\left(\frac R{1-R}\right)^i,\quad i=1,2,3 .
\]
The phase block $D_t$ is multiplication by $h_i+z$ compressed in the two directions. Using $\mathbb E[h_i\mid T]=0$, $\mathbb E[T h_i^2]=z$ and $\mathbb E[T h_i^3]=C_1-2z$, we get
\[
          D_t=\begin{pmatrix}z&g\\g&v\end{pmatrix},
               \qquad zv=z^2+C_1-2z .
\]
The radial derivative differs by subtracting $2TR/(1-R)^2$ at clicks. Hence $D_r=D_t-R_0$ with
\[
     (R_0)_{11}=2\gamma K_1/q,\quad
     (R_0)_{12}=2\sqrt{\gamma/(qz)}K_2,\quad
     (R_0)_{22}=2K_3/z .
\]
Products with the basis coordinates show these formulas directly. Put $a_0=g^2-zv$. Since $u_1^tD_t v_1=0$ and $v_1^tD_t v_1=-za_0$, the two determinants in (6) are
\[
 \begin{split}
       \det(I-H_tD_t)&=(1-a_t)(1-l_t a_0),\\
       \det(I-H_rD_r)&=\frac{(R_0)_{11}}z
            [1-l_2\{a_0+2(K_3-K_2^2/K_1)\}].                    \tag{8}
 \end{split}
\]
In the second line $l_r=l_2$. For example, the Schur complement of the $(1,1)$ entry of $R_0$ after the basis change to $u_1,v_1$ is $z^2[(R_0)_{22}-(R_0)_{12}^2/(R_0)_{11}]$.

Both determinants are strictly positive. Indeed (9) and the integration by parts preceding it in recenter.md give
\[
      d_2-a_0=2C_1-C_2/q=2(K_2+K_3),\qquad
      d_2-(K_2+K_3)=z(1-z)+K_1/(2\ell q)>0 .                    \tag{9}
\]
For the second use $K_1=\ell(2z-C_2)$ by integrating the derivative of $T^2R/(1-R)$, and for the first use $\ell\, dJ/d\ell=z+q C_1-C_2$. Thus $|a_0|<d_2$, $|l_t|\le l_2$ by Cauchy–Schwarz, and the brace in the radial determinant is below $d_2$. Apply (3) and $K_1>0$. In particular the limiting gap on these finitely many coordinates holds at every fixed parameter considered here.


## 4. Completing the conditional inverse proof

On $Q_0$ apply stability.md to $H_0$ and $D_{00}=Q_0 D Q_0$, restricted to this space, using (3) and the compression observation at the end of its Section 4. At small fixed tolerances, one can subtract the small trace errors from both operators, apply the centered bounds with slack and perturb back in norm. Let $R_*=(I-H_0D_{00})^{-1}H_0$. It has bounded norm and arbitrarily small compression on every space
\[
                   Q_0\operatorname{ran} P_E+
                          \operatorname{ran}(Q_0 D P),\qquad
                                   |E|\le\delta m .
\]
Indeed the same nets as in stability.md apply to these spaces of real dimension at most $2|E|+6$, conditionally deterministic before the last rotation. Take $\delta$ sufficiently small, depending on the required accuracy. The Schur complement in $J$ on $P$ is
\[
           S_*= I_P-H_1(PDP+PDQ_0 R_* Q_0 DP) .
\]
The correction has arbitrarily small norm by the compression estimate. Sections 2–3 and the bounded block norms give the first bound of (5).

The block inverse identity gives
\[
       J^{-1}H=Q_0 R_* Q_0+
       (P+Q_0R_*Q_0DP)\,S_*^{-1}H_1\,(P+PDQ_0R_*Q_0),
\]
where the middle map acts on $P$. For the mixed terms use the same compression estimate. We need also $\|P_E P\|$ arbitrarily small. For the first two columns this follows from empirical second moment convergence of $w$, $|B_i|\le C|w_i|$ and proximity of $w'$ to $w$. Bound the squared masses on $E$ by a tail plus a fixed truncation times $\delta$. For the third use sphere concentration with a union over $E$, since the expected squared projection is at most $|E|/(m-2)$. This proves (5).

We record a robustness property of (5). Fix a bound $K_0$ on $\|D\|,\|H\|$ and a small desired sparse compression error $\epsilon_0$. If (5) holds with sufficiently small $\epsilon$ and some $\delta>0$, then throughout some fixed neighborhood in $\|\cdot\|_m$ of the field, Hamming fraction of the bits and operator norm of the unitary, the inverse stays bounded by a fixed $C_1'$ and the sparse compression bound holds at $\epsilon_0$ up to size $\delta m/2$. The same holds for the average derivative along any segment in this neighborhood at fixed string and circuit. In detail, small norm changes in $H,D$ use the resolvent identity. The rest of the change in $D$ is supported on a site set $E_0$ of size at most $\delta m/2$ and has norm at most $2K_0$. Indeed at unchanged bits the derivative is Lipschitz in the local field, so discard coordinates with a large change. For a segment use the union of the two endpoint sets, making the neighborhood smaller if needed. With $R=J^{-1}H$, $E'$ the remaining derivative change, the inverse equation takes the form $u=J^{-1} f+R E'u$. Solve for $P_{E_0}u$ first, using $2K_0\|P_{E_0}R P_{E_0}\|<1/2$. This bounds the new inverse. The correction to the compression on any $E$ of size at most $\delta m/2$ is bounded by a constant times the square of the sparse error, using $E\cup E_0$. In particular one can repeat this any fixed number of times by starting with sufficient slack.

## 5. The volume cost of the matching condition

The field on real data is not independent of $U$. We now transfer (5) to an actual fitted field. Write
\[
      \mathcal I=K(z)-z K'(z)+\phi(-\log\gamma),\qquad
                    K(z)-z K'(z)=\log\gamma-
                                      \langle\log(zC+\tau)\rangle .
                                                                    \tag{10}
\]
The first expression is the true information per mode from entropy.md. For the second identity vary $z$ along the input equation with $\gamma=1-Q(z)$, using $K'(z)=-\log\gamma$. Both sides have derivative $z\gamma'/\gamma$ by Section 1 and vanish at zero.

Consider the reference experiment drawing independent bits with vacuum probability $d$, independent Haar network, and Lebesgue measure on the complex vector $w$. Restrict to typical fields within tolerance $e>0$ and $\|F\|_m\le\sigma$. For any fixed small $\omega>0$, for all sufficiently small fixed $e,\sigma$ the resulting mass is bounded by
\[
              (\pi\,\mathrm e\,\sigma^2)^m
                            \exp[m(-\mathcal I+\omega)] .         \tag{11}
\]
Here $\mathrm e$ denotes Euler's number. If requiring also failure of (5) with its fixed constants, multiply by $e^{-c_4 m}$ for some $c_4>0$ independent of sufficiently small $e,\sigma,\omega$. This uses the proof conditional on $Y,w'$ above.

First the bits and typical field volume cost at most
\[
        (\pi\,\mathrm e\,q)^m
         \exp[m(-\phi(-\log\gamma)+o_e(1))] .
\]
Compare to independent scalar sites of the target law. The normalized log ratio is continuous under the required moment convergence since the log vacuum probability is quadratic in the amplitude and the log click probability bounded. The mean scalar label log ratio against the independent bits is $\phi(-\log\gamma)$ by (1) of entropy.md.

For fixed field and bits the input $Y$ is uniform on the complex sphere of radius $\|B\|$. Its three squared length fractions have a Dirichlet law with parameters $k/2,k/2,m-k$, by real Gaussian normalization. The constraints (4) therefore cost at most
\[
        \exp\left[m\left(\left\langle\log
                    \frac{z C+\tau}{z+\tau}\right\rangle
                          +o_{e,\sigma}(1)+o_m(1)\right)\right].
\]
Use the maximum of the Dirichlet density in this neighborhood and Stirling, since the limiting fractions are interior. We can omit the active cross constraint for this upper bound. Given $Y$, the component of $w'=U L Y$ along $B$ is fixed. Its complex-orthogonal component is a uniform sphere vector of squared radius divided by $m$ approaching
\[
                    r_0=q-(zq)^2/b_0=q\gamma/(z+\tau)>0 .
\]
This assertion about the radius uses the necessary near-match conditions on $Y$, including its imaginary overlap. A ball of radius $\sigma\sqrt m$ about any fixed point captures at most
\[
              \exp[m(\log(\sigma^2/r_0)+
                                o_{e,\sigma}(1)+o_m(1))]
\]
of that sphere for small fixed tolerances. Project off the complex line through the center, using any line at zero. The squared projected fraction has law $\operatorname{Beta}(m-2,1)$. Multiply the three bounds and use (10). This proves (11), where errors denoted by $o_{e,\sigma}(1)$ tend to zero when both tolerances do.

## 6. From volume to true masks

By entropy.md under the true experiment the log likelihood against the independent bit reference is at most $m(\mathcal I+\omega)$ with probability tending to one. The original network marginal is Haar. Thus the uniform trace statements of stability.md hold on this experiment for the derivatives at **all** typical fields up to any sufficiently small fixed trace tolerance. More precisely one can require all fixed word errors to vanish along a sequence of sets of circuits of probability tending to one, by finite nets there and diagonal selection. When typicality errors tend to zero the full word limits hold along subsequences. By Section 5 of that file for each small $\omega>0$ we can use a constant $K_1'$ and the following local construction on such circuits, for sufficiently small field tolerance. At any typical field $w_0$ there is an invertible real map $G$ with
\[
           \|G\|,\|G^{-1}\|\le K_1',\qquad
           |\det_{\mathbb R}G|\ge e^{-\omega m},\qquad
                                \|J(w_0)G\|\le1.                  \tag{12}
\]
For the fixed tolerance assertion use a slightly smaller determinant allowance in (6) of stability.md, compactness of the word limits and the common regularization cutoff there.

We claim that with true probability tending to one **every** sufficiently typical field with sufficiently small $\|F(w_0)\|_m$ has a bounded inverse and small sparse compression as in (5), with weakened constants. Here the sparse tolerance can be prescribed arbitrarily small. First take the stronger version of (5) needed for the desired conclusion after one application of robustness. Fix its exponential failure rate $c_4$ in (11). Choose $\omega$ sufficiently small compared with $c_4$.

Suppose some such $w_0$ fails the weakened bounds. Form the ellipsoid
\[
          w=w_0+G v,\qquad
                      \|v\|_m\le(1-\omega)\sigma .
\]
Take $\sigma$ small fixed after the constants in (11)–(12), and require $\|F(w_0)\|_m\le\omega\sigma/4$. The ellipsoid is within the robustness radius, so the **stronger** (5) fails throughout by applying robustness from $w$ back to $w_0$. It lies within the typicality tolerance used in (11) by first choosing that tolerance small, then the ellipsoid radius sufficiently small, then requiring the initial tolerance smaller still. On at least half its volume $\|F(w)\|_m\le\sigma$. Indeed the linear part has norm at most $(1-\omega)\sigma$ by (12). For uniform $v$ the mean squared norm in $\|\cdot\|_m$ of the Taylor remainder is at most $C(K_1')^4\sigma^4$, using the sitewise bounded second derivative and the fourth moment of a projection of the uniform ball. Markov gives the claim for small enough $\sigma$. By the real ball volume and Stirling, this half has Lebesgue volume at least
\[
                       (\pi\,\mathrm e\,\sigma^2)^m e^{-5\omega m}
\]
for large size and small $\omega$. Division into (11) with failure of (5) shows that the independent circuit and bit probability of such an existence event on the trace-good circuits is at most $\exp[m(-\mathcal I+6\omega-c_4)]$. Intersect with the log likelihood upper event and transfer to the true law. Taking $7\omega<c_4$ proves the claim. All existence events here may be restricted to compact field balls by typicality, and open or closed inequalities may be taken with fixed slack, or one can use universally measurable projections.

This argument pays exactly the leading information rate. A cover by Euclidean balls without (12) could incur a fixed extra exponential factor even at arbitrarily small radii.


## 7. Finding a root and amplifying success

Take the constants in Section 6 with a sparse tolerance small enough for a second use of robustness. Use Section 2 of recenter.md to get a sufficiently typical start with sufficiently small residual. This can use **fixed** $f<1$ and **fixed** iteration depth $j$ in efficient.md, since for arbitrarily small fixed tolerances we can make the limsup failure probability as small as desired by taking $f$ near one and then $j$ large. Use, for example, total failure below $1/100$ at large sizes, requiring slack by a factor four in the tolerances. These fixed choices are existence statements. The constants from (5) through (12), including the new neighborhood radius, can be fixed first. In that neighborhood every $J$ has inverse norm at most a constant $C_5$, also for averaged derivatives along segments.

For clarity, the following argument gives a polynomial-time root solver even starting at a residual of order a small constant times $\sqrt m$. Write $K_2$ for a common Euclidean Lipschitz bound on $J$, available from the sitewise second derivative. Take a damped Newton step $-\theta J^{-1}F$ with $\theta=m^{-1}$ for large sizes. The next residual in Euclidean norm is bounded by
\[
           (1-\theta)\|F\|+
                      (K_2/2)\theta^2 C_5^2\|F\|^2
                  \le (1-\theta/2)\|F\|.
\]
Total path length is at most $2C_5$ times the initial residual norm, so starting sufficiently close keeps every step inside the neighborhood, with slack. The Cauchy limit is a root. Integration of the derivative on the segment between any two points in the ball shows that their distance is at most $C_5$ times the distance of their residuals. Hence the root is unique there and we can obtain a fixed radius about the root as well by taking the starting residual still smaller. The root's empirical law differs arbitrarily little from the target by the distance bound. Taking success probability tending to one and empirical tolerance tending to zero by a diagonal sequence gives the existence assertion in the introduction with uniform local inverse constants.

For polynomial bit precision run $O(m(m^B+\log m))$ steps with sufficient constant slack, or use a larger integer polynomial. The filter scalars are computable to polynomially many bits by the series of entropy.md at an isolated interior solution and the strict slope of optimal.md. More explicitly, a small fixed isolating interval with signs and derivative margin permits bisection with absolute function error smaller than target distance times the margin, accepting an approximate zero within that accuracy. The series has geometric convergence locally and the input functions use a simple root as in those files. Use spectral gap cutoffs for initialization, and bounded norm and inverse cutoffs with slack along the iteration. On bounded vectors in $\|\cdot\|_m$ the exponentials require only polynomial cost by Taylor, and all reciprocal denominators in (1) have constant bounds. Matrix inversion with bounded inverse, and each step, have magnitudes and Lipschitz constants at most polynomial on the good branch. Thus even a product of polynomially many such bounds needs only polynomially many guard bits. Round to absolute errors below $2^{-2m^B}$ after propagation, increasing the exponents for $B$ small if necessary. The cutoffs may be taken with intervals of fixed slack about all successful bounds. On failed cutoffs return a fallback. This gives a worst-case polynomial algorithm for each fixed accuracy exponent.

Here are the details giving success beyond $1-o(1)$, useful because a sampler may call such an algorithm many times. The constants and initial specification $f,j$ can remain fixed for any fixed desired empirical tolerance.

### A concentration observation

If an event $\mathcal A$ in the true experiment has probability at least $0.95$ for large sizes, then for every fixed $\epsilon>0$, except with probability smaller than every inverse polynomial there is some $(U',S')\in\mathcal A$ with
\[
                \|U-U'\|_{\rm F}\le\epsilon,\qquad
                         |S\mathbin{\triangle}S'|\le\epsilon m .  \tag{13}
\]
Indeed a set of circuits of Haar probability at least $0.8$ has conditional good mass at least $1/2$. The distance to this set in Frobenius norm is Lipschitz and vanishes there. Hence except on exponentially small Haar mass it is below any fixed positive tolerance by Haar concentration. The TV distance between the physical laws at two circuits is bounded by a constant times Frobenius distance, by the phase-adjusted state derivative estimate of Section 2 of entropy.md integrated along the shortest unitary path. Thus at a nearby circuit $U$ the same set of strings as at one such $U'$ has mass at least $1/4$ if the circuit tolerance is small enough.

For fixed $U$, distance $d_0$ in Hamming norm to this set of strings changes by at most one on an edge and vanishes on mass at least $1/4$. Apply (2) of [mixing.md](mixing.md) to $d_0^l$ with $x_t=d_0(t)^l$. Its variance is at least $\mathbb E d_0^{2l}/4$ by Cauchy–Schwarz on the nonzero set, and at most $C_l m(1+\mathbb E d_0^{2l-2})$ by the edge differences. Induction gives $\mathbb E d_0^{2l}=O_l(m^l)$ for each fixed positive integer $l$. Markov with arbitrary $l$ proves (13).

### Stability of the start

For the fixed $f,j$ the spectral initialization at the **new** data has a fixed gap and its top eigenvalue is in an arbitrarily small fixed neighborhood of the limiting value, except on probability smaller than every inverse polynomial. We detail the rates used here.

* In Section 3 of [forecast.md](forecast.md) both bounds for the top value with fixed slack have exponentially small exceptions under the plane tilt. The upper bound uses a fixed small multiple of $m$ in the ratio estimate. For the lower bound, the capped trace concentration at a fixed test point in Section 2 there has exponent of order $m^2$ before any at-most-exponential tilt, and the inverse coefficient ratio has a fixed negative exponential rate. Restrict all relevant count ratios to small fixed neighborhoods.
* For the second value in Section 1 of [prediction.md](prediction.md) the same exponential conclusion holds. The two beta weights of the tilted sphere have exponential tails at fixed slack by their densities or the gamma representation. The two positive-definiteness estimates and the bounded-dimensional compressed inverse after clipping use Haar concentration for bounded Lipschitz functions with fixed slack, hence exponential tails. The deterministic bounds on the scalars there need only hold eventually. For the comparison with a uniform direction the same concentration applies, and the uniform sphere's squared sector norms concentrate exponentially. The final Schur comparison uses a fixed negative margin from the unweighted edge test, with the threshold strictly between the two limiting singular values. Thus every random deviation required there can use a fixed tolerance and exponential tails.
* These estimates hold uniformly upon taking sufficiently small count windows, by continuity or subsequences with ratios tending to their limits and the same fixed margins. Transfer from the tilt to the physical split as in the end of Section 2 of forecast.md. The split cost in log divided by $m$ tends to zero with the relative window size, and the count deviations beyond small fixed windows have exponentially small probability. Internal rotations do not affect either singular value.

For the original event $\mathcal A$ in (13) require also the same spectral estimates, and uniform small norm on sufficiently small site sets for the finitely many fields of the initial specification. In detail, for any fixed small $\epsilon_1>0$ we can require that for every set of at most $\epsilon_2 m$ sites these vectors restricted to the set have $\|\cdot\|_m$ norm below $\epsilon_1$, by taking $\epsilon_2$ sufficiently small. This follows from the empirical second moment convergence in Section 2 of recenter.md for the data-only initialization and each fixed refinement, including unread coordinates. It also holds for the top unit eigenvector times $\sqrt m$ and its image by the unweighted real pair map after applying $W^{1/2}$. Indeed by Section 1 of efficient.md the latter is the initial field times a bounded diagonal and bounded scalar. Its full norm before normalization is bounded below on the spectral event by the positive top eigenvalue. Applying $W^{1/2}$ and dividing by that eigenvalue gives the eigenvector. We may include all these conditions in $\mathcal A$ while retaining probability above $0.95$.

Now join new and original data by (13). The top unit eigenvector at the original data has arbitrarily small Euclidean residual for the new weighted pair matrix at the old eigenvalue. In the difference of the two weighted matrices applied to this vector, changes of $W^{1/2}$ occur only on the changed sites and use exactly the two preceding small-mass bounds. The matrix change from $U$ is small in operator norm. At the new data, by the separate spectral event, all eigenvalues except the first are a fixed distance below the old top value. The spectral theorem gives closeness up to sign of the top vectors. The initialization formula then gives $\|\cdot\|_m$ closeness of the fields since the normalizing norm is bounded below. Propagate this through the fixed $j$ steps by Lipschitz bounds and the small site masses of the original iterates at changed labels. Thus the new start can be made as close as needed to the old start up to sign, choosing the original small-mass and spectral tolerances first and then the tolerances in (13). Typicality and residual error persist with the allowed slack, including at changed labels by the small masses. Inverse bounds persist by Section 4. The Newton proof therefore works at the new data outside exceptions smaller than every inverse polynomial. The global sign has no effect since $F$ is odd.

This proves the high-probability algorithm for each fixed empirical tolerance. The fixed constants and depth may depend on this tolerance. The argument does not establish global uniqueness of the solution up to sign. The zero field, for instance, always solves the equation.

