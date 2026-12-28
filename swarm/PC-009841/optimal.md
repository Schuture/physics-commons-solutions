# The exact next-click law and a unique scalar branch

**Proved analytically.** We characterize the limiting optimal prediction given the network and any fixed fraction of a true mask. This also proves uniqueness and stability of the scalar maximum throughout the two-measurement triangle of [entropy.md](entropy.md). This is an information-theoretic result. Its computation requires a conditional direction, discussed below.

Use $\rho=\alpha\sinh^2 r$, $d=1/(1+\rho)$, $p=1-d$ and the functions of (1)–(3) in entropy.md. Let $f\in(0,1)$ be the limiting read fraction. Define $z_*$ as follows.
* When $f\beta\le1$, use $z_*=0$.
* When $f\beta>1$, use the **unique positive** solution $z=f\phi'(K'(z))$.

Put $Q=1-e^{-K'(z_*)}\in[0,p)$. Under the true joint experiment let $B$ be the $b$ unread modes, and take $v$ a unit leading eigenvector of the conditional one-body density matrix on $B$ (the matrix with entry $\langle a_j^\dagger a_i\rangle$ in position $ij$, given the network and the read bits). At a predetermined unread site $i$ the no-click probability satisfies
\[
  \Pr(X_i=0\mid U,\text{read bits})
       =\frac{d}{1-Q}\exp\left[-\frac{Q b|v_i|^2}{1-Q}\right]+o_{L^2}(1). \tag{1}
\]
The normalized top eigenvalue (divide by $b$) tends to $Q/d$ and the second to zero in $L^1$. For $Q>0$ a unique leading direction exists with probability tending to one, modulo phase. Ties may be resolved by any measurable rule. For $Q=0$ the right side is independent of this choice. The limiting reduction in mean-square error over guessing the thermal probability is
\[
                        \frac{d^2 Q^2}{1-Q^2}.                   \tag{2}
\]
The mean improvement in log loss is $\mathcal I'(f)=\phi(K'(z_*))$. Computing the direction in (1) by an exact quantum conditional expectation could take exponential time. Even a polynomial predictor with $o(1)$ risk gap per site would require a further argument for whole-mask TV.

## 1. Scalar uniqueness

For $0<t<\rho$ write
\[
 u=\log(1+t),\quad a=d(1+t),\quad q=\frac{t}{1+t},\quad
 h=\frac{t}{\rho-t},\quad J(t)=\phi'(u),\quad K'(z(t))=u .
\]
The convexity and analyticity in the interior of $K$ and its distinct endpoint derivatives in entropy.md imply $K'$ is strictly increasing. We prove the following slopes, where primes on $z,J$ in this section denote $t$ derivatives:
\[
\begin{array}{ll}
 t z'/z > t J'/J &\text{if } z\le J,\\
 t z'/(1-z)> t J'/(1-J)&\text{if } z\ge J.
\end{array}                                                       \tag{3}
\]
All functions here are scalar. The first step is a series inequality
\[
             J< h/(1+h),\qquad
              t J'/J < 1-q+h-(1+h)J .                           \tag{4}
\]
For the first, use (12) in entropy.md with a unit exponential $X$. Then
\[
        J=\mathbb E\frac{tXa}{e^{tX}-a}
           <\mathbb E\frac{tXa}{1-a+tX}
           \le\frac{ta}{1-a+t}=\frac t\rho
\]
by concavity. For the second write $S_j=\sum_{n\ge0}a^n(1+nq)^{-j}$. Thus $J=q(1-q)a S_2$, $h=qa/(1-a)$. Differentiation, with $tq'=q(1-q)$ and $ta'=qa$, shows that the required strict inequality is equivalent to positivity of
\[
      (1+h)S_2-S_1+2(1-q)(S_2-S_3)-(1+h)(1-q)qa S_2^2 .
\]
Expand in $a$ holding $q$ fixed. The constant term vanishes. For $n\ge1$ write $x=nq$, $A_i=(1+iq)^{-2}$ and $M_i=q\sum_{j<i,\,j\ge0} A_j$. The coefficient is
\[
     \frac{x(1-2q-x)}{(1+x)^3}
        +q\sum_{i+j=n-1} A_i[1-(1-q)(A_j+M_j)] .                \tag{5}
\]
By bounding the integral of $(1+y)^{-2}$ over $[0,jq]$ by its left and right sums we have
\[
    \frac{jq}{1+jq}\le M_j\le\frac{jq}{1+jq}+q(1-A_j).
\]
Thus the bracket is at least $q^2+(1-q)(q+jq)A_j$. Symmetry of the convolution gives a lower bound for (5) of
\[
 W=\frac{x(1-2q-x)}{(1+x)^3}+\frac{q^2x}{1+x}
          +\frac{(1-q)(x+q)}{2}
          \left[\frac{2x}{(1+x)(2+x-q)^2}+\frac{8x}{(2+x-q)^4}\right].
\]
Indeed on writing $l=1+iq$, $r=1+jq$ we have $l+r=2+x-q$, and $1/(l^2r^2)=(l^{-2}+r^{-2}+2/(lr))/(l+r)^2$. Now use $M_n\ge x/(1+x)$ and $lr\le(l+r)^2/4$.

Here is an explicit check of $W>0$. Substitute $q=X/(1+X)$, $x=q+Y$, and multiply $W/x$ by $(1+X)^5(1+x)^3(2+x-q)^4$. Its coefficients with rows $Y^0,\ldots,Y^6$ and columns $X^0,\ldots,X^5$ are
\[
 \begin{pmatrix}
 16&48&72&112&112&32\\
 24&84&188&336&320&112\\
 16&74&210&400&408&160\\
 9&38&113&260&296&120\\
 3&6&31&105&127&50\\
 0&-1&6&26&30&11\\
 0&0&1&3&3&1
 \end{pmatrix}.
\]
Use $3Y^4+X^2Y^6\ge 2\sqrt3 XY^5$. This proves (4) by absolute convergence of the series.

To compare the slopes put $w=z/(1-z)$, $c=h+q$ and
\[
 D=h(1+h)w^2+2hcw+2c^2 .
\]
Substituting $x/(1+x)=q/(c+hw)$ for the photon density variable in (2) of entropy.md gives
\[
               \alpha^{-1}-1=\frac{c(c-w)(hw+c)}{qw(1+h)(hw+2c)} .
                                                                    \tag{6}
\]
Consequently $0<w\le c$, and the right side has $w$ derivative $-c^2 D/[q w^2(1+h)(hw+2c)^2]$. This gives smoothness of $w(t)$. Differentiate (6), using $th'=h(1+h)$ and $tq'=q(1-q)$. The resulting identity is
\[
 \frac{t z'}z=1-q+h-(1+h)z
  +\frac zD\left[
      h(1+h)(h-w)+q\{h^2(w^2+2w+3)+h(w^2+1)\}
                       +2q^2 h(w+2)+2q^3\right].                 \tag{7}
\]
For $z\le J$ we have $w<h$ by (4), proving the first line of (3).

For the second, keep $h,q$ fixed and call $S(w)$ the right side of (7) times $w$, i.e. the formula for $t z'/(1-z)$. It is increasing on $0\le w\le c$. For a direct verification, in $[(1+w)D]^2 S'(w)$ substitute $w=cY/(1+Y)$ and multiply by $(1+Y)^4/c^4$. In order of ascending powers of $Y$ the coefficients are
\[
\begin{split}
 &4(h+1-q),\quad 4(3h^2+(7-2q)h+4(1-q)),\\
 &2(3h+4)(2h^2+(5-q)h+3(1-q)),\\
 &4(h+1)(h+2)^2(h+1-q),\quad 2(h+1)^3(h+2)(1-q).
\end{split}
\]
All are positive. This also verifies $z'>0$ by $S(0)=0$. When $z\ge J$, apply this monotonicity down to $w=J/(1-J)$, where the algebraic right side of (7) exceeds $tJ'/J$ by (4) and $w<h$. This proves (3).

For any $f,g\ge0$, $f+g\le1$, the derivative of the objective (13) of entropy.md with respect to $u=K'(z)$ is
\[
                         g+f J(t)-z(t).
\]
At any interior zero its derivative with respect to $t$ is strictly negative by (3), since $f\le z/J$ and $f\le(1-z)/(1-J)$. Thus there is at most one interior zero. For $0<g<1$ the derivative in $u$ starts positive and ends negative as $J(\rho)<1$ by the integral formula. This gives a unique maximizer. The cases $g=1$ or $f=g=0$ follow directly. If $g=0$ we have $z/J\to1/\beta$ at zero by entropy.md. On the open set $z/J<1$ this ratio is strictly increasing by (3), so any such component must start at zero. At $z/J=1$ the derivative is also strictly positive. Hence for $0<f\le 1$ a positive root occurs exactly at $f\beta>1$, and the maximizing branch is as stated above. The unique maximizer is continuous in the parameters by compactness. Taking upper and lower differences in (13) of entropy.md at the new and old optimizer gives the envelope derivatives $\phi(K'(z_*)), K'(z_*)$ in the two coordinates, with one-sided versions on the boundary. This proves in particular the exact zero set of $\mathcal I$ without any use of the sampling results.


## 2. A single macroscopic direction at zero heterodyne fraction

We now return to the original experiment with only clicks. Use $\mathcal H=(U,\text{read bits})$, $b=|B|$. We can apply the secant and conditional-expectation argument of Section 3, (8) of entropy.md at $(f,0)$ along the **click** coordinate, by differentiability just proved. Thus writing $P_i=\Pr(X_i=0\mid\mathcal H)$ we have
\[
               b^{-1}\sum_{i\in B} D_{\rm b}(P_i\|d)
                      \longrightarrow \mathcal I'(f)\quad\text{in }L^1. \tag{8}
\]
For two distinct unread sites the expected conditional mutual information of their bits tends to zero, by the difference of consecutive mean increments as in that proof. Thus the conditional covariance of their vacuum indicators tends to zero in mean square by Pinsker. These steps use $d_m=1/(1+(k/m)\sinh^2 r)$ at finite size and we can change it to $d$ at cost $o(1)$ in binary divergences.

Let $\nu$ be the conditional law, given $\mathcal H$, of the scaled heterodyne vector $w$ on **all** of $B$, in the convention of entropy.md. This is an auxiliary probability law on the unmeasured system, and we use no simultaneous measurement of incompatible observables. Its normalized squared radius $\|w\|^2/b$ tends to one in every fixed $L^k$ under joint sampling, just as in (9) of entropy.md. The matrix
\[
                  \Sigma=\mathbb E_\nu ww^\dagger/b
\]
is $d_m/b$ times the sum of identity and the conditional one-body density. Denote its eigenvalues by $\lambda_1\ge\lambda_2\ge\cdots$. In particular $\lambda_1\le p+o_{L^1}(1)$ by the radius bound and $\Sigma\succeq (d_m/b)I$.

We first show that evaluations of $ww^\dagger/b$ in finitely many arbitrary history-dependent directions concentrate around their conditional means. This step is needed because global sign symmetry keeps $\mathbb E_\nu w=0$ even in the presence of a macroscopic direction. Fix $T>0$, let $A_i(w)=(1+T)\exp(-T|w_i|^2/d_m)$, and take two different sites $i,j$ in $B$. Then
\[
  0\le\mathbb E_\nu A_i-P_i\le(1+T)^{-1},
 \qquad
  0\le\mathbb E_\nu A_i A_j-\Pr(X_i=X_j=0\mid\mathcal H)\le(1+T)^{-1}.
\]
Indeed these radial tests give diagonal observables with weights $(1+T)^{-n}$ at occupation $n$, by the gamma integral on the coherent states. This identity applies to arbitrary reduced density matrices, including off-diagonal coherences which vanish in the integral. It follows that
\[
           \limsup_m \mathbb E\,\operatorname{Cov}_\nu(A_i,A_j)^2
                              \le 9/(1+T)^2 .                    \tag{9}
\]

Normalize $e=w/\|w\|$, with any convention on the null event of a zero vector. For a kernel on two copies of $\nu$ write $\mathcal C K$ for its centering in **both** variables. This subtracts its two one-variable integrals and adds back its grand mean. With $\lambda=T/(T+d)$ and $c=(1+T)/(1+T/d)$ set
\[
                   K_T(w,w')=\frac{c^2}{1-\lambda^2 |e^\dagger e'|^2}.
\]
For fixed $T$ the left expectation in (9) equals
\[
                        \mathbb E\|\mathcal C K_T\|_{L^2(\nu^2)}^2+o(1).
                                                                   \tag{10}
\]
To see this, rotate the entire unread block by an independent Haar unitary. This preserves the joint law and rotates the conditional samples. In the expansion of the squared covariance there are at most four independent samples of $\nu$ at fixed history. On each, $w$ can be replaced by $\sqrt b\, e$ in the rotated tests with $o(1)$ mean error by the radius bound, bounded Lipschitz tests and the second moment of a Haar projection. For any fixed number of such unit vectors the two rows of $\sqrt b$ times the Haar rotation project them asymptotically as independent rows of standard complex normals with the covariance determined by their Gram matrix. This follows from orthonormalizing two independent Gaussian rows, whose Gram divided by $b$ tends to identity, with tight projections before the Gram correction. The comparison is uniform in the unit vectors by compactness of their Gram matrices. The Gaussian row integral of $A_i(w)A_i(w')$ is $K_T(w,w')$ up to the $d_m$ convention which costs $o(1)$. This uses the two-variable complex Gaussian determinant with diagonal covariance one and off-diagonal $e^\dagger e'$. Finally covariance pairs the two row tests by their centered inner product in $L^2(\nu)$. Squaring and integrating the independent rows gives the squared norm of the centered row kernel, proving (10).

In the geometric series for $K_T$ every term is a positive semidefinite kernel since $|e^\dagger e'|^{2l}$ is the Hilbert–Schmidt inner product of the $l$th tensor powers of the rank-one projectors $ee^\dagger,e'e'^\dagger$. This remains true after centering, which subtracts the mean tensor from each feature. The inner product of any two such centered kernels is nonnegative since it is a sum of squares of feature covariances in real orthonormal coordinates. The series converges absolutely for fixed $T$. Retain the $l=1$ term in (10) and use (9). The result is
\[
    \limsup_m\mathbb E\|\operatorname{Cov}_\nu(ee^\dagger)\|_{\rm HS}^2
                              \le\frac{9}{c^4\lambda^4(1+T)^2} .
\]
Here the covariance acts on the real Hilbert space of Hermitian matrices, and its Hilbert–Schmidt norm squared is the mean square of the centered first kernel, by expanding in a real orthonormal basis. Send $T\to\infty$ with $c\to d>0$. Thus for any history-dependent Hermitian test matrix of Hilbert–Schmidt norm at most one, the mean conditional variance of the inner product with $ee^\dagger$ vanishes. Replacing $ee^\dagger$ by $ww^\dagger/b$ preserves the conclusion by the radius bound.

Apply this to the two top eigenvectors of $\Sigma$, testing the two diagonal entries and the real and imaginary off-diagonal entries in these directions. The diagonal entries of $ww^\dagger/b$ are $\lambda_1,\lambda_2$ up to $o_{L^2}(1)$, and the off-diagonal entry is $o_{L^2}(1)$. Its squared modulus is exactly the product of the diagonal entries. Thus $\mathbb E\lambda_2^2\le\mathbb E\lambda_1\lambda_2=o(1)$ by Cauchy–Schwarz. In particular there is at most one macroscopic direction.

## 3. Identifying the strength of the direction

Take a unit leading vector $v$ and write $w=\sqrt b\,\xi v+w_\perp$. Then $|\xi|^2=\lambda_1+o_{L^2}(1)$, $\|w_\perp\|^2/b=1-\lambda_1+o_{L^2}(1)$. For two independent samples given $\mathcal H$, the squared overlap $|w_\perp^\dagger w'_\perp/b|^2$ has conditional mean $\sum_{j\ge2}\lambda_j^2\le\lambda_2\operatorname{tr}\Sigma$, tending to zero in mean. Write $Q_m=\min(p,\lambda_1)$, which differs from $\lambda_1$ by $o_{L^1}(1)$.

Use a Haar rotation $V$ on the unread block as before. In the rotated law we have, for fixed $T$, up to $o_{L^2}(1)$,
\[
 \mathbb E_\nu A_i(V w)=
    \frac{1+T}{1+T(1-Q_m)/d}
    \exp\left(-\frac{T Q_m b|(Vv)_i|^2}{d+T(1-Q_m)}\right).       \tag{11}
\]
Indeed compare projections of $\sqrt b\,v$, $w_\perp$ and $w'_\perp$ on this row by their joint Gaussian limit. The first projection becomes a standard circular normal and the latter two are independent circular normals of variance $1-Q_m$, independent of the first, in the limiting comparison. The shifts of the latter two by $\xi,\xi'$ times the first projection have equal squared magnitude in the limit. The complex phases may be arbitrary. The Gaussian radial integrals therefore both give the right side at the same first projection, so expanding the squared error proves (11) as in the projection lemma in entropy.md. The comparison holds for varying parameters by tightness and the uniform Gram argument.

Now send $T\to\infty$. Since $1-Q_m\ge d$, the right side tends uniformly to the expression in (1) with $Q_m$ in place of $Q$ and $Vv$ in place of $v$. For example use the bound on $x e^{-x}$ for $x\ge0$ to control the change of exponential rate. The vacuum approximation on the left costs at most $1/(1+T)$. This conclusion holds on average over the sites as well as for a fixed site.

Apply (8) after rotation and use uniform continuity of binary divergence on the compact interval of probabilities. Conditional on the history, $Vv$ is uniform on the complex sphere. The empirical distribution of $b|(Vv)_i|^2$ converges weakly in probability to the unit exponential law by representing the sphere point with independent complex normals. This works for the bounded tests in (1) composed with divergence, uniformly in $Q_m\in[0,p]$ by continuity on compact argument sets and the empirical first moment bound. We conclude that
\[
               \phi(-\log(1-Q_m))\longrightarrow
                               \mathcal I'(f)=\phi(K'(z_*)).
\]
The convergence is in probability. Since $\phi$ is strictly increasing, $Q_m\to Q$, also in every finite $L^k$ by boundedness. This proves the claimed eigenvalue limits. For $Q>0$ ties now have probability tending to zero and the rotated leading vector agrees modulo phase with any chosen leading vector at the rotated history with probability tending to one. For $Q=0$ use (11) with $Q_m\to0$ and tightness of $b|(Vv)_i|^2$. Removing the rotation by invariance proves (1) for every fixed unread coordinate. The squared-error improvement is the mean squared difference of this conditional probability from $d$. Its limiting second moment before centering is $d^2/(1-Q^2)$ by the exponential integral, proving (2). The log-loss improvement follows directly from (8) and permutation symmetry.

