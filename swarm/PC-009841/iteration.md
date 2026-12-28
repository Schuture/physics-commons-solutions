# Polynomial iterations attaining the mixed-measurement optimum

**Proved analytically.** With a positive fraction of heterodyne observations there is an efficient estimator attaining the exact asymptotic one-site risk to arbitrary fixed accuracy. This yields a polynomial-time generator for the **entire mask at every parameter** with arbitrarily small relative entropy **per mode**, in the direction from the true law to the generated law. See [blocks.md](blocks.md) for the generator and the distinction from the TV guarantee of [theorem.md](theorem.md).

The method alternates multiplication by the interferometer and its adjoint, with a scalar nonlinearity in the measurement basis and a fixed real-linear filter in the input basis. It is a form of vector approximate message passing. We give a self-contained proof of its scalar recursion including a continuation argument for the ideal threshold measurement. Treating a signed one-mode weight as an ordinary observation channel would give a gap in the proof.

## 1. Estimation problem

Use [entropy.md](entropy.md) and [optimal.md](optimal.md). Heterodyne coordinates $W$ are scaled so the Haar-mean squared modulus per coordinate is one. A fraction tending to $f$ of all modes is measured by threshold, a disjoint fraction tending to $g>0$ by heterodyne and the rest left unread, with $f+g<1$. The sets are predetermined. Write $\mathcal H$ for the resulting history including $U$, $B$ for the $b$ unread sites. Denote by $W_B$ their auxiliary heterodyne vector, and put $v=\mathbb E[W_B\mid\mathcal H]$. This mean is a vector on $B$ with its natural scale, in contrast to the unit vector of optimal.md at $g=0$.

Define
\[
 \begin{split}
 Q(z)&=1-e^{-K'(z)},\qquad
 J_q=\phi'(-\log(1-q)),\\
 z_*&=g+ f J_{Q(z_*)},\qquad Q_*=Q(z_*).
 \end{split}                                                     \tag{1}
\]
We have $0<z_*<1$ by optimal.md, $0<Q_*<p=\rho/(1+\rho)$, and by the projection lemma of entropy.md
\[
  b^{-1}\|v\|^2\to Q_*\text{ in }L^1,\qquad
  P_i=\Pr(X_i=0\mid\mathcal H)=
      \frac{d}{1-Q_*}\exp(-|v_i|^2/(1-Q_*))+o_{L^2}(1),
      \qquad i\in B.                                             \tag{2}
\]
For $f=0$ these statements follow by the same proof along the heterodyne coordinate, which only uses two-sided secants in $g$. The approximation of probabilities upgrades to $L^2$ by boundedness. The change to deterministic $Q_*$ uses $1-Q_*\ge d$ and the bounded derivative in $q$ of $d(1-q)^{-1}\exp(-|x|^2/(1-q))$ on $0\le q\le p$ uniformly in $x$.

**Estimation theorem.** Given fixed $f,g,r,\alpha$ as above and $\epsilon>0$, a fixed finite number of products by $U,U^\dagger$ and componentwise fixed polynomials suffice for an estimator $A$ from $\mathcal H$ with
\[
                 \limsup_m b^{-1}\mathbb E\|A_B-v\|^2<\epsilon. \tag{3}
\]
The polynomials can use two real components and site labels. The bound is averaged over the experiment. The site error has the same expectation at each unread site by symmetry. Plugging $A_i$ into (2) also gives arbitrarily small squared probability error by the uniform Lipschitz bound in the amplitude. Freely chosen coefficients may be taken rational, with the centering constants evaluated as in Section 5. The construction below is effective.

## 2. From a positive auxiliary channel to threshold detection

Under heterodyne alone the full vector $W$ has law $U\xi$ for a Gaussian input $\xi$ independent of $U$. In real coordinates scaled further by $\sqrt2$, the independent components of $\xi$ have variances
\[
        d_m(1+s+\sqrt{s(1+s)}),\quad
        d_m(1+s-\sqrt{s(1+s)})
\]
in that order at a squeezed input, and both $d_m$ otherwise. This follows from [cycles.md](cycles.md), Section 2, using the phase convention there. Use the same ordering of components in the algorithm. Denote the limiting diagonal real covariance by $C$, meaning those entries with $d_m$ replaced by $d=1/(1+\rho)$. Write $\langle l(C)\rangle$ for the mean over eigenvalues with weights $\alpha/2,\alpha/2,1-\alpha$. In particular $\langle C\rangle=1$. Complex vectors always use the unmultiplied coordinates, so standard circular normal has $\mathbb E|G|^2=1$.

Consider a real parameter $\lambda\in[0,1)$. At a threshold site, assign the no-click outcome the factor
\[
          \frac{d_m}{1-\lambda}
                 \exp\left[-\frac{\lambda |W_i|^2}{1-\lambda}\right],
                                                                    \tag{4}
\]
and assign the click its complement. Multiply the factors at the reported sites. The labels conditionally on $W$ are honest independent random labels for $0\le\lambda\le p/2$ at large $m$. At $\lambda=1$ interpret the no-click factor as $\pi d_m$ times the two-dimensional delta at zero, and the click as one minus that. The integrated joint law of the labels and all $W$ at nonthreshold sites is exactly physical by the coherent projector formula at zero and inclusion-exclusion. A polynomial depending also on latent $W$ at threshold sites can be integrated formally by the same rule. We only use physical results of this continuation on observables which do not need those latent coordinates.

Here and below, before evaluating a term involving the same bit repeatedly, reduce to a single factor by the binary nature of the outcome. The following observation permits continuing a moment calculation through the intermediate signed range without estimating the total variation of the full signed measure.

**Polynomial continuation lemma.** Consider any statistic obtained by a fixed finite number of matrix-vector products with $U,U^\dagger$, real-linear diagonal maps, componentwise polynomials in coordinates, labels, and auxiliary independent Gaussian variables, and empirical averages of polynomial products. Include coordinates of $W$ where desired. Allow coefficients of bounded magnitude and bounded polynomial degree in $\lambda$, also permitting deterministic dependence on $m$. If the mean converges on a fixed interval of positive channels to a polynomial in $\lambda$, then at $\lambda=1$ it converges to that polynomial evaluated at one.

**Proof.** Expanding, there are $O(m^L)$ monomials for a fixed $L$, with bounded degree in all entries and involving only boundedly many sites per monomial. Sum out unused bits first. Integrate the independent Gaussian randomness and expand the labels in no-click indicators. At fixed $U$, each term requires a finite-dimensional Gaussian marginal on the involved sites, with covariance $I+E$ in the $\sqrt2$ real convention. By the Haar entry bounds in cycles.md, $\mathbb E\|E\|^j=O_j(m^{-j/2})$ for every fixed $j$, uniformly in the sites. On $\|E\|\le c$ for a sufficiently small fixed $c$, expand its density about $I$ to order $N$. Each coefficient is the standard density times a polynomial in the coordinates and in the entries of $E$. Against (4) with the standard density, a marked site is integrated with mass $d_m$ and circular variance $1-\lambda$. This gives polynomials in $\lambda$ of bounded degree including the value at one. The other sites are standard.

For precision about the remainder, the derivatives up to order $N+1$ along the covariance segment are bounded by $C_N(1+\|W\|^{C_N})e^{-c'\|W\|^2}$ times the corresponding powers of $\|E\|$, by differentiating the inverse and determinant. Integrals against marked factors remain bounded uniformly on $[0,1]$ since the exponential with coefficient $\lambda/(1-\lambda)$ absorbs the prefactor near one. Outside $\|E\|\le c$ use the same Gaussian domination for the original density, with fixed lower and upper covariance bounds from the input and a possibly smaller $c'$. Its expectation there, and that of each retained term there, are smaller than every inverse power by the moment bounds. Entries of $U$ are bounded by one. Take $N>2L+2$. Thus the whole mean is a polynomial of bounded degree plus $o(1)$ uniformly on $[0,1]$. Use interpolation at a fixed sufficient number of distinct points in the positive interval, increasing the degree bound if necessary to include the stated limit. This proves the lemma.

## 3. The scalar recursion for fixed polynomial iterations

Here is the form of the recursion we need. All filter coefficients are real in component coordinates. Use a test-site type $D$ with probabilities $f,g,1-f-g$, a standard circular normal $W$, and observation $O$ equal to a label drawn by (4) with $d$ at a threshold site, $W$ itself at a heterodyne site, and blank at an unread site. At $\lambda=1$ this is a **formal scalar integral** with the delta convention in Section 2. All Gaussian moment expressions for this scalar recursion extend polynomially in $\lambda$ as described below.

Start $A_0=0$. For iterations $t=0,\ldots,T-1$ take a componentwise polynomial $\eta_t(A_t,O,D)$, allowed to use the input and its conjugate. We use rotation-equivariant polynomials with real coefficients, so they commute with complex conjugation as well as a common phase. For example one may use $A_t$ times a real polynomial of $|A_t|^2$ chosen by the bit. Use a real diagonal filter $L_t(C)$ with $\langle L_t(C)\rangle=0$, acting on the two real components at each input site. The vector operations are
\[
  B_t=\eta_t(A_t,O,D)-c_t A_t,\qquad Y_t=U^\dagger B_t,
      \qquad X_t=L_t(C)Y_t,\qquad A_{t+1}=U X_t .                 \tag{5}
\]
Site types and observations on the right are the actual arrays. In this section one can additionally add independent standard circular Gaussian vectors times a fixed $\sigma>0$ to $B_t$ and $X_t$ after their respective definitions and before applying $U^\dagger$ and $U$. This is a proof device removed below.

Choose the scalar constants and compute the limiting moments by the following recursion. At a typical output site use
\[
                         A_t=a_t W+\sqrt{v_t}\,G
\]
with $G$ a fresh standard circular normal independent of $(D,W,O)$ for the single-iteration calculation, starting $a_0=v_0=0$. Set
\[
 \begin{split}
 c_t&=\mathbb E\partial_A\eta_t(A_t,O,D),\\
 B&=\eta_t(A_t,O,D)-c_t A_t+\sigma G',\\
 l_t&=\mathbb E[\bar W B],\qquad u_t=\mathbb E|B|^2-l_t^2,\\
 a_{t+1}&=l_t\langle C L_t(C)\rangle,\\
 v_{t+1}&=\langle(l_t^2 C+u_t)L_t(C)^2\rangle+\sigma^2-a_{t+1}^2 .
 \end{split}                                                       \tag{6}
\]
Here $\partial_A=(\partial_{\operatorname{Re} A}-i\partial_{\operatorname{Im} A})/2$ with observation held fixed, and $G'$ is another independent standard circular normal. The constants are real by conjugation symmetry. Expand Gaussian moments in $v_t$ without square roots when continuing these formulas. Products involving the marked $W$ integrate against circular variance $1-\lambda$ with mass $d$. By induction all constants in (6) are polynomials in $\lambda$ and in $\sigma$, since every update uses only polynomial moments. In particular (5) is run with $c_t$ from these scalar moments, with $\lambda=1$ in the actual experiment.

**Moment assertion.** For every fixed number of iterations the limits of
\[
             b^{-1}\mathbb E\|A_{t,B}\|^2,\qquad
             b^{-1}\mathbb E\operatorname{Re} W_B^\dagger A_{t,B}
\]
are $a_t^2+v_t,\ a_t$ respectively in the actual experiment. The subscript $B$ after a comma restricts to unread sites. We prove the assertion first on the positive interval with $\sigma>0$.


### Conditional Haar argument

Use empirical inner product $x^\dagger y/m$. Condition initially on the entire $\xi,W$, all the labels, and then reveal the vector products in (5) in order. Given $\xi$, the vector $W$ is uniform of radius $\|\xi\|$. The law of $U$ is uniform among unitaries mapping $\xi$ to $W$, also after revealing the labels, since these use only $W$. More generally at each stage, condition on all revealed image pairs, including the last queried vector and its answer. The restriction between orthogonal complements is fresh Haar on these complements. This follows by transitivity and invariance, or by first drawing the image of the normalized residual of the next query uniformly on the available sphere and then using a Haar isometry of the two remaining complements. The same rule holds for an adjoint query by interchanging source and target. The new independent additive noises are revealed only when used.

We describe explicitly the induction giving the empirical limits. Center vectors by removing their limiting projection on the initial vector, i.e. use the residuals
\[
 \begin{array}{ll}
 Y_s-l_s\xi,\quad X_s-a_{s+1}\xi &\text{on input},\\
 B_s-l_s W,\quad A_{s+1}-a_{s+1}W &\text{on output}.
 \end{array}
\]
Exact projection instead changes the limits by zero, since both initial squared norms divided by $m$ tend to one. Just before each forward or adjoint call the already revealed residual Gram matrices on the two sides agree, each splitting into two mutually orthogonal blocks in the limit, corresponding to the two columns of pairs ($Y,B$ and $X,A$). On the input side, the residuals of $Y$ have jointly circular Gaussian empirical limits, independent of input site type and $\xi$. On the output side, the residuals of $A$ have jointly circular Gaussian empirical limits independent of output type, $W,O$. These claims concern all fixed coordinate polynomial averages within each side, including the additive noises on that side in the independent base variables. The Gaussian residuals on a side are also independent of its base noises in this description. Cross-time covariances can be nonzero. The statements require no joint independence between input and output.

For the base step the input empirical limits follow from independent Gaussian coordinates at their prescribed input types. Generate the spherical $W$ by multiplying an independent standard complex Gaussian vector by $\|\xi\|$ divided by that vector's norm. This ratio tends to one. The label probabilities are bounded continuous functions in (4) on the positive interval. Conditional independent labeling therefore gives the output empirical base limits, with observations of the specified types. One can use the same Gaussian generation for each new uniform spherical vector, projecting away the bounded number of previous vectors and normalizing the result.

Suppose the next adjoint product is to be taken. In the output description the empirical projection of $B_t$ on $W$ tends to $l_t$, and its squared residual norm per mode tends to $u_t$. It is orthogonal in the limit to all residuals of $A$ so far. Indeed for any of these scalar Gaussian residuals $Z_s$, complex Gaussian integration by parts gives
\[
       \mathbb E[\bar Z_s\eta_t(A_t,O,D)]
                  =\mathbb E[\bar Z_s Z_t]\,\mathbb E[\partial_A\eta_t],
                 \qquad Z_t=A_t-a_t W .
\]
This follows by integrating the two real components of the independent normals generating the jointly circular residuals. The term $c_t A_t$ cancels it. Consequently only past residuals of $B$ enter its projection after removing $W$. The projection coefficients converge to the finite-dimensional Gram regression coefficients. The residual squared length per mode after the projection is at least $\sigma^2$ in the limit by the independent fresh noise, ensuring invertibility by induction. The conditional Haar rule now yields $Y_t$ on the input side as the sum of $l_t\xi$, the corresponding regression on the past Gaussian residuals of $Y$, and a new independent Gaussian innovation in empirical limit. Its residual is circular with variance $u_t$, with exactly the asserted independence from the input base variables. Orthogonality to the past $X$ residuals is preserved by the isometry.

For the forward product, $Y_t=l_t\xi+Z$ in the limiting input calculation with $Z$ circular and independent of the base, of variance $u_t$. Taking the real-linear diagonal filter and adding the fresh noise gives projection $a_{t+1}$ on $\xi$ and residual variance $v_{t+1}$ in (6). The residual is orthogonal to all residuals of $Y$ so far, since the complex-linear part of the filter averaged over input types is $\langle L_t(C)\rangle=0$ and the conjugate-linear part has zero pairing by circularity. For example on two real axes with multipliers $x,y$ the complex-linear multiplier is $(x+y)/2$ and the conjugate-linear one is $(x-y)/2$. The same projection argument now uses only past $X$ residuals and a fresh innovation of positive limiting variance. The Haar image gives the asserted Gaussian description of the next $A$ residual on the output side. This proves the induction.

For detail on convergence and expectations in this argument, all fixed empirical polynomial moments just used converge within any fixed tolerance with failure $O_L(m^{-L})$ for every fixed $L$. For the base Gaussian arrays use the even-moment expansion of centered averages, in which each surviving index occurs at least twice. Deterministic counts tending to their fractions incur only an $o(1)$ error. The same expansions apply conditionally to label draws given the spherical vector, with moment bounds from the empirical Gaussian moments. Replacing its radial factor by one costs $o(1)$ to any fixed tolerance with the same probability estimate since (4) has a bounded first derivative in the amplitude and the remaining tests are polynomials. To extend an empirical array by an independent Gaussian vector, condition on the array and use the same centered even-moment bound with coefficients given by previous coordinates. Specifically the $2l$th centered moment of a weighted Gaussian polynomial average is at most $C_l m^{-l}$ times one plus the empirical $2l$th moment of its weights, by the repeated-index expansion and Hölder. These empirical moments are bounded on the indicated high-probability events by induction. The projections of a fresh normal on the old finite list therefore have coefficients tending to zero. Removing them and normalizing preserves all these moments in the limit since the normalized Gram has a positive definite limit. All subsequent regressions and polynomial maps are continuous in finitely many such moments at their limits. This proves the estimates at every fixed depth. On the exceptional sets Cauchy–Schwarz suffices for convergence of expectations, since the absolute moments before taking limits are at most polynomial in $m$ by expansion of (5), bounded labels and unitary entries, and Gaussian moments. This proves the moment assertion on the positive interval.

For $\sigma>0$ apply the polynomial continuation lemma to the two moments to get the assertion at $\lambda=1$. Finally, the finite-size expressions for both means at $\lambda=1$ are themselves polynomials of bounded degree in $\sigma$ by (5)–(6), with the data law independent of $\sigma$. Interpolate at a fixed sufficient number of positive values to obtain the same assertion at $\sigma=0$, even if a limiting Gram degenerates at some stage. Thus the actual estimator needs no added noise.

## 4. Design of the filters

We now design the recursion at $\lambda=1$, $\sigma=0$. First use ideal scalar functions, then approximate by polynomials. Suppose the current scalar field has
\[
             A=q W+\sqrt{q(1-q)}\,G,\qquad 0\le q<p.
\]
Before the label, $W$ given $A$ is circular normal of mean $A$ and variance $1-q$. For $q>0$ the joint law of $A$ and a bit obtained by the formal scalar rule is positive. Indeed the probability of vacuum given $A$ is
\[
                     R_q(A)=\frac{d}{1-q}e^{-|A|^2/(1-q)}<1.
\]
The formal conditional first moment of $W$ is
\[
 M(A,O,D)=
 \begin{cases}
 W &\text{heterodyne},\\
 A &\text{unread},\\
 0 &\text{vacuum},\\
 A/(1-R_q(A)) &\text{click}.
 \end{cases}                                                      \tag{7}
\]
These identities are identities of integrals after the marked $W$ is set to zero. No positive conditional law of $W$ at a click is required. Use
\[
              z=g+f J_q,\qquad \tau=(1-z)(1-q).
\]
In (7), $\mathbb E[\bar W M]=\mathbb E|M|^2=q+(1-q)z$ and $\mathbb E[\bar A M]=q$. Indeed the gain in squared norm over $A$ at a bit is
\[
   \mathbb E |A|^2\frac{R_q(A)}{1-R_q(A)}=(1-q)J_q
\]
by (12) of entropy.md with $|A|^2/q$ unit exponential. The gain at a heterodyne site is $1-q$. Gaussian integration by parts in $G$ gives
\[
       \mathbb E\partial_A M=
        \mathbb E[(\bar A-q\bar W) M]/[q(1-q)]=1-z .
\]
It applies separately to the Gaussian and marked integrals. Thus $B=M-(1-z)A$ has projection $l=z$ and residual variance $u=z\tau$ in (6). For the initial $q=0$ take $\eta_0=W$ on heterodyne sites and zero elsewhere, giving the same $l,u$ with $z=g$.

Select $y\in(0,1)$ uniquely from
\[
           \frac{(1-y)(1-Q(y))}{y}=\frac{\tau}{z},
                 \qquad \tau_y=(1-y)(1-Q(y)).
\]
The left side is continuous strictly decreasing from infinity to zero. The key trace identity is
\[
                 \left\langle\frac{C}{y C+\tau_y}\right\rangle=1 . \tag{8}
\]
To verify it put $x=x(y)$ from (2) of entropy.md, so $\tau_y=d(1-y+x)$. Write $S=1-y+x$. Averaging the two squeezed variances in Section 2 gives the left side of (8) as
\[
       \frac{1-\alpha}{y+S}
            +\alpha\,\frac{(1+s)(y+S)}{(1+s)(y^2+2yS)+S^2}.
\]
Equating this to one gives exactly $(1+\alpha/x)(S/(1+x))^2=(1+s)/s$.

Use
\[
       L(C)=\frac{y}{z(1-y)}
                   \left(\frac{C}{y C+\tau_y}-1\right).
\]
It is centered by (8). In the scalar calculation the vector $Y$ has law $z\xi+\sqrt{z\tau}\,G$ in input coordinates. Multiplying by $y/z$ changes it to $y\xi+\sqrt{y\tau_y}\,G$ in law. For $D_C=C/(yC+\tau_y)-1$, the next projection and squared norm are respectively
\[
       \frac y{1-y}\langle C D_C\rangle=Q(y),\qquad
       \frac y{(1-y)^2}\langle(y C+\tau_y)D_C^2\rangle=Q(y).
\]
Both equalities follow by expanding and using $\langle C^2/(y C+\tau_y)\rangle=(1-\tau_y)/y$ from (8). Thus the next output field is again of the stated form with $q$ replaced by $Q(y)$.

Starting with $q=Q(0)=0$, this recursion tends to $Q_*$. In fact if $q=Q(x)$ and $x<z_*$, uniqueness of the scalar root gives $x<z=g+fJ_q\le z_*$. Comparing the two sides defining $y$ at $x$ and $z$ gives $x<y\le z$. The new parameter increases and any limiting value must solve (1). This avoids choosing among possible branches by a stability ansatz.


## 5. Polynomial approximation and risk

For $0<q<p$ the function multiplying $A$ in the click case of (7) is bounded and continuous in $|A|^2$. It can be approximated in squared mean with weight $|A|^2$ under the variance-$q$ complex Gaussian by real polynomials of $|A|^2$. To see density, any $L^2$ function orthogonal to all polynomials against $x e^{-x/q}dx$ has an analytic Laplace transform against that measure on a neighborhood of zero by Cauchy–Schwarz. All its Taylor coefficients vanish and hence so does the function, by continuing to the imaginary axis and Fourier uniqueness. The same approximation works with variance $q(1-q)$ on the marked term, since the Gaussian density ratio to the first one is bounded. Rationals are dense in each fixed degree. In these two mean-square norms, after multiplication by $A$, all moments needed in the one-step update (6) converge. For the derivative moment use integration by parts in $G$ as in Section 4, so only first moments against linear functions are needed. Convergence of first and second moments follows by Cauchy–Schwarz separately for the two positive Gaussian integrals whose difference gives the click term. The other cases are already polynomials.

For a fixed iteration count choose the approximations backwards from the last nonlinearity to the first. At the ideal scalar state, approximating the last function perturbs its output moments arbitrarily little. Once its polynomial is chosen, its scalar update is continuous in the incoming moments by (6). Continuing backwards proves simultaneous approximation of the final moments to any tolerance. All linear filters stay fixed at their ideal values during this argument. Each can in turn be approximated by constants on the input types with weighted mean zero, by subtracting the mean using the limiting weights. The moments are continuous in these constants.

In (3), the cross term involving $v$ can be evaluated against $W_B$ because $A$ depends only on $\mathcal H$. By (2) and the moment assertion, the limiting error is
\[
                       a_T^2+v_T-2 a_T+Q_* .
\]
For the ideal recursion this is $Q_*-q_T$, tending to zero. Choosing the number of iterations first and the polynomial accuracies second proves the theorem. For effectivity, (1) and (8) are computable by monotone inversion or isolating the unique sign-changing zero, using the convergent series in entropy.md away from $q=p$. One may simply enumerate finite polynomial iterations with rational coefficients in $\eta_t$ and rational pre-centering constants in $L_t$, computing (6) at $\lambda=1$. Accept when a rigorous upper bound for the last display is strictly below the target. Dovetail precision refinements to avoid equality issues. Existence with slack was proved above.

For implementation, the freely chosen polynomial and pre-centering coefficients can thus be fixed rationals. Evaluate the remaining centering constants (which can involve the physical parameters) to polynomially many bits. In particular if exact mean zero or a derivative subtraction uses an irrational coefficient, retain increasing precision with $m$. A fixed depth and degree give polynomially many operations with absolute magnitudes and sensitivity bounded by fixed powers of $m$ on inputs bounded by $m$ entrywise. This follows inductively from sums of length at most $m$ and fixed products using the product difference identity. Thus $O(\log m)$ bits after the point, with sufficiently large fixed constant, give $o(1)$ uniform error on all coordinates there. Clipping the initial Gaussian observations to this box costs less than every inverse power in mean squared error by bounded variances and polynomial moment growth. Equivalently one may use $m$ extra bits asymptotically. These precision observations are for fixed target risk and fixed physical parameters.

The theorem uses $g>0$. With $g=0$ the zero initial field stays zero even when (1) admits a positive root, and the conditional amplitude mean is zero by global parity. Recovering the direction in (1) of optimal.md in that setting calls for an initialization or a different argument.

