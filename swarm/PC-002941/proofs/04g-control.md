# 4G. Making an interval of bounded transfer by moving the scatterers

**Proved.** We now go in the opposite direction. This section gives a deformation lemma. Section 4H applies it to **lossless layers of positive thickness at fixed nonzero contrast**, and to delta scatterers. The construction enforces bounded transfer on a continuum of frequencies simultaneously. The angle of rotation in the resulting coordinates can vary from step to step. This distinction is essential, including for interpreting the word transparency.

We give the entire analytic argument. In particular, one cannot just solve a cohomology equation for the unperturbed angle and use a contraction in the same space of functions of frequency. The inverse costs derivatives, and even tiny changes in the angle per step give large phase errors at arbitrarily long distances.

## G1. Setup and assertion

Use a circle variable $t$ of period $2\pi$, integer cells $j$, and the matrices
$$
  D(t)=\operatorname{diag}(e^{it/2},e^{-it/2}),\qquad
  X(z)=\begin{pmatrix}0&z\\\bar z&0\end{pmatrix}.
$$
Here $t$ denotes **twice** the unperturbed rotation angle. A matrix of the form
$$
         \begin{pmatrix}\alpha&\beta\\\bar\beta&\bar\alpha\end{pmatrix},
           \qquad |\alpha|^2-|\beta|^2=1
$$
will be called a transfer in this section. Fix a smooth periodic function $\rho(t)$ with $\rho(-t)=\overline{\rho(t)}$, nonzero except at most finitely many points. It permits a common vanishing factor in the reflected wave. For normalized coefficients we mean continuous division, including at these points. Write $|f|_s$ for the supremum over cells and $t$ of the absolute values of derivatives through integer order $s$ in $t$. Use a sum for several entries. With a subscript $s,*$ on a matrix norm take the diagonal and the upper entry divided by $\rho$. The lower entry is specified by conjugacy. These conventions work also for antiperiodic matrices. A sequence without $t$ dependence has norm $\|\cdot\|_\infty$.

Suppose $M_j(B,A;t)$ are transfers, indexed by two small bounded real sequences $B,A$, the first a control and the second the input one wants to keep. Several real inputs per cell are allowed. Assume the following.

1. $D(t)^{-1}M_j$ is periodic and $M_j(-t)=\overline{M_j(t)}$. At $B=A=0$, $M_j=D(t)$. On a small ball, $M$ has bounded norms $|\cdot|_{s,*}$ at all fixed orders. It is twice continuously differentiable as a map of the sequences into these norms, with bounded first and second derivatives. We only use finitely many orders. The family commutes with shifts of the sequences. For each cell, $M$ and $\partial_B M[c]$ are continuous in the coordinatewise topology on bounded closed cubes in the indicated ball (also in the direction $c$ on any bounded cube), with all finite $t$ derivatives and the division understood.
2. At zero inputs the following derivative has summable convolution coefficients:
$$
     \frac{(\partial_B M[c])_{j,12}}{\rho(t)e^{-it/2}}
                  =\sum_{l\in\mathbb Z} b_l(t)c_{j+l},\qquad
     b_*(t)=\sum_l e^{ilt}b_l(t)\ne0\quad\text{for every }t . \tag{4G.1}
$$
Assume rapid summability with all fixed numbers of derivatives, as in the applications. In particular $b_*$ is smooth, periodic, with $b_*(-t)=\overline{b_*(t)}$.

Then for every sufficiently small input sequence $A$ there exist a small real sequence $B$ and periodic transfers $Q_j(t)$ close to identity in norm $|\cdot|_{12,*}$, with the same symmetry at $-t$, such that
$$
       Q_{j+1}^{-1} M_j(B,A;t) Q_j
                   \text{ is diagonal for all }t,j.             \tag{4G.2}
$$
The closeness and smallness can be prescribed in advance by reducing the allowed input size. One rule for producing $B,Q$ works for **all** such sequences and is shift-equivariant and coordinatewise continuous on their cube (for $Q_j$ in the indicated norm at each $j$). Thus one may use independent labels in $A$. Each diagonal transfer has both entries of modulus one. All products between arbitrary ends, with inverses, are uniformly bounded.

If data and (4G.1) are only given on a compact interval in $(0,\pi)$ and its negative, with smooth extensions to a neighborhood satisfying these conditions there, one can use $\rho=1$ and get (4G.2) on the interval. A symmetric interval $[-t_0,t_0]$ with $t_0<\pi$ is allowed as well, with $\rho$ as above, for example $\rho=i t^3$ near zero. Here and below the circle is completed as follows. Extend the nonvanishing $b_*$ on slightly enlarged intervals to a smooth nonvanishing function $b_{\rm e}$ with the symmetry on the whole circle. On a positive component away from zero continue the log of the modulus and a smooth argument using cutoffs to zero, then reflect. At zero if included retain the original function across zero. If desired factor out its sign there before continuing a log. Extend a local factor $i t^3$ off the prescribed interval using the same procedure away from zero. With an even smooth cutoff $\chi$ supported where the extension agrees with $b_*$ and equal to one on the desired intervals, replace $M_j$ by
$$
 D(t)\exp\!\left\{\chi(t)\log(D(t)^{-1} M_j)
     +(1-\chi(t))X\big(\rho(t)e^{-it} b_{\rm e}(t) B_j\big)\right\}.
                                                               \tag{4G.3}
$$
Outside the first support omit its term. For matrices near identity the logarithm by series has conjugate entries in the indicated positions, trace zero by determinant one, hence imaginary diagonal. The exponential in (4G.3) gives transfers. Products and these power series preserve the common factor in the upper entry: multiplying two matrices gives upper entry $\alpha_1\beta_2+\beta_1\bar\alpha_2$. The symbol in (4G.1) for (4G.3) is $b_{\rm e}$ throughout. Thus no assertion about the physical transfer outside the chosen intervals is required.

## G2. A linear equation with varying angles

Write $a_j(t)=e^{i(t+\phi_j(t))}$ with real periodic odd $\phi_j$ uniformly small in $|\cdot|_{10}$. First take smooth coefficients and smooth $f_j$, with all fixed-order norms finite and $f_j(-t)=\overline{f_j(t)}$. Consider
$$
          (\mathcal D x)_j=a_j x_j-x_{j+1}=f_j .
$$
Use Fourier series $\sum_n u_n e^{int}$ in $t$ and write $P_+,P_-$ for projections to $n\ge0,n<0$. Define
$$
 X_j^+=\sum_{m\ge j}\left(\prod_{l=j}^m a_l^{-1}\right) f_m,\qquad
 X_j^-=-\sum_{m<j}\left(\prod_{l=m+1}^{j-1}a_l\right) f_m,\qquad
 Z_j=X_j^+-X_j^- .                                             \tag{4G.4}
$$
Empty products equal one. These sums make sense in distributions, as verified below. Both are solutions, so $Z_{j+1}=a_j Z_j$. Form the **one real number per cell**
$$
               (\mathcal P_\phi f)_j=(Z_j)_{-1}                \tag{4G.5}
$$
where the subscript is the Fourier coefficient. The coefficients are real by the symmetry. We claim
$$
 \begin{split}
 \|\mathcal P_\phi f\|_\infty &\le C |f|_3,\qquad
 \|(\mathcal P_\phi-\mathcal P_0)f\|_\infty
                   \le C|\phi|_5 |f|_4,\\
 \mathcal P_\phi f=0&\ \Longrightarrow\
   \mathcal D x=f,\quad x=P_+ X^+ +P_- X^-,\\
 |x|_s &\le C_s\big(|f|_{s+3}+|\phi|_{s+4}|f|_0\big).
 \end{split}                                                  \tag{4G.6}
$$
The last estimate holds for the displayed $x$ even without the zero condition.

Here are the estimates for (4G.4). A term with $L$ phases has Fourier coefficient at $n$ given by an integral with phase
$$
             (\pm L-n)t\ \pm\sum_{l=1}^L\phi_{i_l}(t) .
$$
When $n$ has opposite sign to the phases, or $L>3|n|$, and $L+|n|>0$, its first derivative in modulus is at least $c(L+|n|)$ for $|\phi|_1\le1/4$. For $r\ge1$ the integral in normalized measure is bounded by
$$
        C_r\,(L+|n|)^{-r}
          \big(|f|_r+|\phi|_{r+1}|f|_0\big).                    \tag{4G.7}
$$
Indeed normalize the derivative of phase by $L+|n|$, integrate by parts $r$ times dividing by this derivative, and expand. In each term the differentiated amplitude and the differentiated normalized derivatives together use $r$ derivatives. For a $C^r$ function $u$ the intermediate derivative of order $m$ is bounded by $C_r |u|_0^{1-m/r}|u|_r^{m/r}$. This follows by Taylor expansion at $r$ equally spaced arguments from the given point, inverting the fixed Vandermonde matrix on powers of the spacing $h$, with error $C_r h^{r-m}|u|_r$. Choose $h=(|u|_0/|u|_r)^{1/r}$ and treat zero separately. Apply this also to the normalized derivatives, bounded in zeroth order. Weighted arithmetic-geometric mean yields (4G.7).

For fixed $n$ use the crude $|f|_0$ on the remaining $O(1+|n|)$ terms. This gives the uniform coefficient bound $C(1+|n|)|f|_3$ for (4G.4) and its partial sums, proving distributional convergence and allowing the recurrences. For (4G.5) the difference estimate follows by varying the phases along $v\phi$, $0\le v\le1$. The derivative multiplies the amplitude by a sum of at most $L$ angles times $i$ up to sign. Use (4G.7) with $r=4$ and sum. For the proposed $x$ only the opposite signs, zero modes and the empty product occur. Summing (4G.7) with $r=s+3$, with weight $(1+|n|)^s$, proves its estimate. All these procedures are coordinatewise continuous at fixed cells on sets with the indicated uniform smooth bounds by truncation.

It remains to prove sufficiency of (4G.5). Put $R=\sup_{j,n}|(Z_j)_n|/(1+|n|)$, finite by what was just proved. With $(Z_j)_{-1}=0$, the commutator $[P_+,e^{it}]Z_j$ is zero. Hence
$$
        g_j=[P_+,a_j]Z_j,\qquad |g|_4\le C |\phi|_9 R .
$$
Indeed only pairs of indices $n,m$ on opposite sides of the cut enter the sum. Bound the coefficient of $a_j-e^{it}$ at $n-m$ by $C|\phi|_9(1+|n-m|)^{-9}$ and sum with $(1+|n|)^4(1+|m|)$, using $|n-m|=|n|+|m|$. Now $Z^+_j=P_+ Z_j$ satisfies $Z^+_{j+1}=a_j Z^+_j+g_j$. Iterate forward from the remote past. At any fixed output frequency $n$ the initial term tends to zero: from input frequencies $m\ge0$ with $L$ forward phases the coefficients are bounded by $C R(1+m)(L+m)^{-4}$ once $L>3|n|+3$, by the derivative bound of (4G.7) with frequency $n-m$. Their sum tends to zero. Thus the solution consists just of the forward propagated sources. The same distribution estimate as for (4G.4) bounds each coefficient by $C(1+|n|)|g|_4$. For $P_- Z$ iterate backward from the remote future using inverse phases, with sources $a_j^{-1}g_j$. Negative input frequencies give the same bound in reverse. Consequently $R\le C|\phi|_9 R$, forcing $R=0$ under our smallness assumption. This proves $X^+=X^-$ as distributions, so the smooth $x$ in (4G.6) is a solution. No randomness or periodicity in the index $j$ is used.

## G3. The control and one Newton step

Take current $B,Q$ small about $0,1$ respectively in the norms $\|\cdot\|_\infty$, $|\cdot|_{12,*}$, and take $Q$ smooth at this step. Define
$$
  R_j=Q_{j+1}^{-1} M_j(B,A) Q_j,\quad
  \alpha_j=R_{j,11},\quad
  a_j=\alpha_j/\bar\alpha_j,\quad
  r_j=\frac{R_{j,12}}{\rho\bar\alpha_j},\qquad
  (Hc)_j=\frac{(Q_{j+1}^{-1}\partial_B M_j[c] Q_j)_{12}}
                                      {\rho\bar\alpha_j}.
$$
Here $a_j=e^{i(t+\phi_j)}$ with uniformly small odd $\phi_j$ by the near-identity logarithm of $e^{-it}a_j$. Since $|\alpha|\ge1$ the only vanishing factor to divide out is the prescribed $\rho$. All quantities in the equation below have the symmetry at $-t$.

Set $B'=B+c,\ Q'_j=Q_j\exp X(\rho x_j)$. The linearized equation making the upper right entry vanish is exactly
$$
           \mathcal D x=-r-Hc .                               \tag{4G.8}
$$
Indeed the left and right infinitesimal factors contribute $-\rho x_{j+1}\bar\alpha_j$ and $\alpha_j\rho x_j$ respectively before division. We linearize that entry, using the **old** denominator.

At $B=A=0,\ Q=1$ write $H_0$ for $H$. Then $\mathcal P_0 H_0$ is the real convolution operator with multiplier $b_*$ in (4G.1). In fact
$$
       (\mathcal P_0 f)_j=\sum_m (f_m)_{m-j}.
$$
Insert (4G.1) and apply to $c_j=e^{ij\tau}$ by complexification. Fourier inversion in $t$ gives the multiplier $b_*(\tau)$. All coefficient sums are absolute. The convolution has bounded inverse on real $\ell^\infty$ since $1/b_*$ is smooth and has the symmetry. By (4G.6) and the assumptions in G1,
$$
 \left\|\mathcal P_\phi H-\mathcal P_0 H_0\right\|_{\infty\to\infty}
       \le C\big(\|A\|_\infty+\|B\|_\infty+|Q-1|_{12,*}\big).
$$
Thus take $c=-(\mathcal P_\phi H)^{-1}\mathcal P_\phi r$ by a Neumann series. The solution of (4G.8) is now specified by (4G.6). It is coordinatewise continuous under uniform bounds as in G1–G2: the convolution inverse has summable tails, (4G.5) has uniformly small tails at fixed coefficient, and the Neumann series converges in operator norm uniformly, with each term continuous on bounded cubes. It commutes with index shifts on shifting all current data as well.

For later estimates let $U_s=1+|Q|_{s,*}$ and $e=|r|_{12}$. We have, for $s\ge 12$,
$$
 \begin{split}
     |\phi|_s+|r|_s &\le C_s U_s,\qquad
                 |Hc|_s\le C_s U_s\|c\|_\infty ,\\
 \|c\|_\infty &\le C e,\qquad
 |x|_s\le C_s\big(|r|_{s+4}+U_{s+4} e\big).
 \end{split}                                                  \tag{4G.9}
$$
To see the first line, invert a transfer by conjugating the diagonal and negating the off-diagonal. The normalized upper entry of a product is linear in the two normalized upper entries with diagonal factors. The diagonal includes a product with $|\rho|^2$. All the resulting smooth functions of pointwise entries on a bounded set with bounded zeroth norms obey the indicated estimates: expand by the chain rule and apply the interpolation bound after (4G.7), since total differentiation order is $\le s$. For $H$ take first a unit direction. The second line follows by the uniform inverse and (4G.6) applied to $-r-Hc$. In particular high derivatives do not multiply high derivatives on the right of (4G.9).

## G4. Convergence

Use a sharp Fourier cutoff $\Pi_N$ in $t$ to $|n|\le N$. In (4G.8) solve as above but make the change with $y=\Pi_N x$ in place of $x$. It preserves the symmetry. Denote new quantities by primes. As long as the low norms stay in the prescribed small neighborhood and the increments are small there, one has
$$
 \begin{split}
 e' &\le C\big(|x-y|_{12}+(\|c\|_\infty+|y|_{12})^2\big),\\
 U_{96}' &\le C\big(U_{96}+|y|_{96}\big).
 \end{split}                                                  \tag{4G.10}
$$
The first estimate is Taylor's formula for the upper right entry divided by $\rho$, with (4G.8) cancelling the linear part except for the tail, then division by the new $\bar\alpha$. The normalized entries of $\exp X(\rho y)$ use $\cosh|\rho y|$ and $y\sinh|\rho y|/|\rho y|$, with smooth power series in the squared modulus. Thus all second derivatives used in the order-12 Taylor bound are bounded by the product and chain rules in that norm. The second estimate follows by the same high-order interpolation argument as in (4G.9).

Start with $B=0,\ Q=1$. Choose $N_0$ sufficiently large, take $\|A\|_\infty$ sufficiently small afterwards, and iterate with $N=N_0,N_0^{3/2},N_0^{(3/2)^2},\ldots$. Maintain
$$
                   e\le N^{-16},\qquad U_{96}\le N^{16}.
$$
These hold initially. Interpolation between 12 and 96, applied also to $r$ using (4G.9), gives
$$
 |x|_{12}\le C N^{-16+4\cdot32/84},\qquad
 |x|_{92}\le C N^{16} .
$$
For instance $|r|_{16}\le C |r|_{12}^{1-4/84}|r|_{96}^{4/84}$ by interpolation on its twelfth derivative. Summing Fourier coefficient bounds from the order-92 estimate gives
$$
 |x-y|_{12}\le C N^{-84+5+16},\qquad |y|_{96}\le C N^{5+16}.
$$
The squares in (4G.10) are $O(N^{-32+8\cdot32/84})$. This yields $e'\le N^{-24}$ and $U_{96}'\le N^{24}$ for sufficiently large $N_0$, proving both bounds at the next step. The increments of $B,Q$ in low norms are bounded by $C N^{-16+4\cdot32/84}$, summable with sum as small as required by choosing $N_0$. Thus inductively all neighborhood conditions hold. At each finite step the frequency functions are smooth with uniform bounds at each fixed order, possibly depending on that step. The low-norm limit has $r=0$, proving (4G.2). The uniform convergence and the continuity proved at finite steps give the stated continuity of the rule. This proves G1.

**Numerical.** [check_control.py](../scripts/check_control.py) checks (4G.4)–(4G.10) on a periodic 11-site sample, with varying angles. It includes an artificial transfer family to isolate the analytic part of the argument. See [the output](../data/check_control.txt), including the sign of the obstruction index, decay on the opposite side in Fourier frequency, recovery on exact ranges, a finite control matrix inverse and nonlinear residuals after smoothing. Section 4H gives a physical application.
