# A polynomial predictor attaining the optimal next-click risk

**Proved analytically.** The original threshold experiment, without any auxiliary measurements in the algorithm, admits a polynomial-time predictor with arbitrarily small fixed asymptotic excess squared risk. For $0<f<1$ take the predetermined read fraction tending to $f$. With $\mathcal D$ the network and prefix, set $P_i=\Pr(X_i=0\mid\mathcal D)$ at any specified unread site. For every fixed $\epsilon>0$ the estimator below satisfies
\[
                      \limsup_m \mathbb E(\widehat P_i-P_i)^2<\epsilon .
                                                                    \tag{1}
\]
For $f\beta>1$ it uses $O(\log m)$ exact matrix-vector products with the network and its adjoint. This order is necessary even for any strictly positive limiting advantage, by [forecast.md](forecast.md). The limiting optimum squared risk for the bit itself is
\[
                  p d -\frac{d^2 Q_*^2}{1-Q_*^2},
       \qquad Q_*=Q(z_*),\qquad z_*= f J_{Q(z_*)},                \tag{2}
\]
with $Q(z)=1-e^{-K'(z)}$, $J_q=\phi'(-\log(1-q))$ and the maximizing root of [optimal.md](optimal.md). For $f\beta\le1$ use the constant $d$ for the no-click probability. In that case $Q_*=0$. Below suppose $f\beta>1$.

This solves the fixed-accuracy single-bit estimation problem. We do not have the summable error bounds that would follow from, for example, an arbitrarily small constant times $1/m$ in (1), uniformly over the sequential steps.

## 1. Algorithm

Use the notation and filter conventions of [iteration.md](iteration.md), including the diagonal real covariance $C$ on input coordinates with the limiting scale $d=1/(1+\rho)$. Let $P_c,P_0,P_b$ be coordinate projections onto clicks, vacuum outcomes and unread sites. For the algorithm use
\[
 w=\frac{\rho(2+\rho)}{(1+\rho)^2},\qquad W=P_c+wP_b,\qquad
 \lambda=\sqrt{s/(1+s)} .
\]
Here $W$ denotes a weight matrix, and the auxiliary heterodyne vector of iteration.md will be called $Z$. Write $H$ for the real-linear map sending a complex vector $v$ to $RR^t\bar v$, where $R$ contains the active columns of $U$. Let $v$ be a unit vector for the **largest positive** eigenvalue of the real self-adjoint map $W^{1/2} H W^{1/2}$. This is the top Takagi direction. It will be used only up to sign.

Let $q_L$ solve
\[
                 q_L=Q(f q_L/(\rho+q_L)),\qquad 0<q_L<p .
                                                                    \tag{3}
\]
Use the diagonal multipliers
\[
 M_L=P_b+\frac{1+\rho}{\rho+q_L}P_c,\qquad
 R_L=d(I-M_L)+(1-q_L)M_L .
\]
$R_L$ is positive with a bounded inverse. Initialize $A$ as $R_L^{-1}H W^{1/2}v$ rescaled to norm $\sqrt{m q_L}$, and $q=q_L$. Ties or vanishing denominators on exceptional inputs can use any convention, such as the constant prediction.

Perform a fixed number of refinements. At each one use
\[
  z=f J_q,\quad \tau=(1-z)(1-q),\qquad
       (1-y)(1-Q(y))/y=\tau/z,\quad \tau_y=(1-y)(1-Q(y)).
\]
Define a vector $\mathcal M$ by $\mathcal M_i=A_i$ on unread sites, zero on vacuum outcomes, and
\[
            \mathcal M_i=
               \frac{A_i}{1-[d/(1-q)]\exp(-|A_i|^2/(1-q))}
\]
on clicks. Update
\[
  A\leftarrow U L(C) U^\dagger[\mathcal M-(1-z)A],\qquad
  L(C)=\frac{y}{z(1-y)}\left(\frac{C}{y C+\tau_y}-I\right),
              \qquad q\leftarrow Q(y).                           \tag{4}
\]
Return $\widehat P_i=d(1-Q_*)^{-1}\exp(-|A_i|^2/(1-Q_*))$. All field transformations are odd under global sign change.

## 2. Linear warm-up in an auxiliary experiment

Analyze the experiment with fraction $f$ of bits, fraction $g>0$ of heterodyne measurements, $g<1-f$, and the other sites unread. In the proof use $Z$ for all scaled heterodyne coordinates, with the signed integration rule of iteration.md only at the threshold sites. To prepare an initial direction, run (5)–(6) of that file with a different nonlinearity. At scalar state $A=q Z+\sqrt{q(1-q)}G$, take
\[
       \eta=M A+\mathbf1_{\rm het} Z,\qquad
       M=
       \begin{cases}
           1 &\text{unread},\\
           (1+\rho)/(\rho+q) &\text{click},\\
           0 &\text{vacuum outcome or heterodyne}.
       \end{cases}
\]
This includes the starting state $A=0$. Use
\[
              z=g+f q/(\rho+q),\qquad c=\mathbb E M=1-z.
\]
The bit part is the best linear estimate allowing the slope to depend on the bit. Indeed at a click the formal conditional moments are $\mathbb E[\bar Z A\mid\mathrm{click}]=q/p$ and $\mathbb E[|A|^2\mid\mathrm{click}]=q(1+q/\rho)$. At a vacuum outcome the marked amplitude is zero. Consequently
\[
  \mathbb E|\eta|^2=\mathbb E\bar Z\eta=q+(1-q)z,\quad
  \mathbb E\bar A\eta=q,\quad
  \mathbb E[\bar Z(\eta-cA)]=z,\quad
  \mathbb E|\eta-cA|^2-z^2=z(1-z)(1-q).
\]
With this $z$ use the filter and scalar rule in (4), again putting $\tau=(1-z)(1-q)$. The calculation in Section 4 of iteration.md shows that the next field has the same scalar form with $q'=Q(y)$. We need two facts about this linear iteration.

**Unique stable fixed point.** The equation $z=g+f q/(\rho+q)$ with $q=Q(z)$ has exactly one positive solution for all such $g$, and also for $g=0$ at the assumed $f\beta>1$. It has strict slope inequality
\[
                         f\frac{\rho}{(\rho+q)^2}Q'(z)<1 .         \tag{5}
\]
To see this, repeat the slope proof of Section 1 of optimal.md with $J(t)$ replaced by $j=q/(\rho+q)$ for $q=t/(1+t)$. The two required inequalities (4) there follow immediately. With $h=t/(\rho-t)$ one has $j<t/\rho$ and
\[
        1-q+h-(1+h)j-t j'/j
                            =\frac{h\rho-q^2}{\rho+q}>0 .
\]
Equations (6)–(7) of that proof are unchanged, so the crossing and strict derivative arguments apply, with the same slope ratio $1/\beta$ at the origin. The positive solutions are continuous as $g\downarrow0$ since the $g=0$ crossing is strict. Write $q_L(g)$ for the solution in $q$, with $q_L(0)=q_L$. From zero the linear scalar iteration for each $g>0$ increases to $q_L(g)$ by the bracketing of $y$ between the old input parameter and $z$ as in iteration.md.

**Convergence of consecutive fields.** Let $A_t$ be the vectors in this auxiliary iteration. For each fixed $g>0$,
\[
        \lim_{t\to\infty}\limsup_m
                      m^{-1}\mathbb E\|A_{t+1}-A_t\|^2=0.         \tag{6}
\]
Here we give the two-time calculation. For any fixed $t,s$ the limiting scalar output fields have the form $A_t=q_t Z+G_t$ with jointly circular Gaussian residuals independent of the base site variables in the moment calculation. This claim is for each of the **polynomial moments** involved. The residual correlations are computed by the isometry in Section 3 of iteration.md. In particular with $B_t=(M_t-c_t)A_t+\mathbf1_{\rm het}Z$ and $R_{ts}$ the limiting mean of $A_s^\dagger A_t/m$, we have
\[
 R_{t+1,s+1}=\langle L_t L_s\rangle\,\mathbb E[\bar B_s B_t]
       + z_t z_s \langle(C-I)L_t L_s\rangle .                    \tag{7}
\]
For detail, on the positive auxiliary interval use output scalar projections $l_t$ as in (6) of iteration.md in place of $z_t$. The input residuals of $Y_t$ have covariance $\mathbb E\bar B_s B_t-l_t l_s$ by the Haar matching, and the paired input coordinates have covariance $C$ in the real convention. Multiplying the real components by the filters gives (7), with the additional diagonal noise terms when the proof device $\sigma>0$ is present. All these recursions for fixed cross moments are polynomial in the auxiliary channel parameter and $\sigma$, by induction using the joint Gaussian moments and real correlations (conjugation symmetry). The same continuation and interpolation prove (7) at the ideal channel with $\sigma=0$. The same reasoning applies to a fixed number of joint empirical polynomial moments with their products. In particular empirical squared norms of $A_t$ divided by $m$ concentrate at $q_t$ for fixed $t$ by their second moments. The one-field site moments on each type are the scalar moments above.

Since the residuals are independent of the base variables in the scalar calculation, $\mathbb E[\bar B_{t-1} B_t]$ is affine in $R_{t,t-1}$ with coefficient $\mathbb E[(M_t-c_t)(M_{t-1}-c_{t-1})]$. The intercept is continuous in the scalar parameters by polynomial integration. At the common limiting parameters the recursion for adjacent correlations has fixed point $q_L(g)$ since taking identical fields gives the one-time calculation. Its limiting multiplier is
\[
       \langle L^2\rangle\operatorname{Var}(M)
        =\langle L^2\rangle
           \left[z(1-z)+(1-q)\frac{f\rho}{(\rho+q)^2}\right]<1 .
\]
The equality follows from the two nonzero slopes of $M$. To check the strict inequality, differentiate (8) of iteration.md at $y=z$ using $\tau_y=(1-y)(1-Q(y))$. Since $C/(z C+\tau)=I+(1-z)L$ and $(z C+\tau)^{-1}=(I-zL)/(1-q)$ at the fixed point,
\[
          Q'(z)=\frac{(1-q)\langle L^2\rangle}
                                {1-z(1-z)\langle L^2\rangle}.
\]
The denominator is positive by the mean of $C/(z C+\tau)^2$. Now use (5). The affine recursion thus converges to its limiting fixed point by geometric contraction from all sufficiently late times. This proves (6).


## 3. Removing auxiliary data from the initial field

In this and the next section take limits in order $m\to\infty$, then warm-up depth $t\to\infty$, then $g\downarrow0$. Errors stated to vanish in this order can equivalently be read with successive limsups for their probabilities of exceeding any fixed tolerance. We use the norm $\|x\|_m=\|x\|/\sqrt m$.

The marginal law of the prefix and $U$ in the auxiliary experiment is the **true** law, since the heterodyne modes are disjoint. Form $W,P_b$ from the prefix alone as in the algorithm, counting the heterodyne modes as unread. Put $q=q_L$, $z=f q/(\rho+q)$, $\gamma=1-q$ in this section. Let $\mathcal C=U C U^\dagger$ as a real-linear operator. Then
\[
 \left\| A_t-(\mathcal C-\gamma I)(z\mathcal C+(1-z)\gamma I)^{-1}
                         (M_L-(1-z)I) A_t\right\|_m\to0 .        \tag{8}
\]
Indeed substitute $A_{t+1}=U L_t U^\dagger B_t$ and use (6). All scalar parameters tend to their displayed limiting values, so the filter tends in operator norm to the one in (8). On the heterodyne sites replacing the corresponding update by the unread one costs a quantity bounded by a constant times $\|Z_{\rm het}\|_m+\|(A_t)_{\rm het}\|_m$. The limiting mean squares at fixed $g,t$ are $g$ and $g q_t$, respectively, by the scalar moments. Similarly $\|A_t\|_m^2$ tends to $q_L$ in the indicated limits.

The following algebra explains why the spectral initialization depends only on the prefix. Multiply (8) by $z\mathcal C+(1-z)\gamma I$, which is bounded in norm. The operator on $A_t$ becomes
\[
                   \mathcal C(I-M_L)+\gamma M_L .
\]
Now $\mathcal C=d(I+T)$ with $T=s RR^\dagger+\sqrt{s(1+s)}\,H$. By direct evaluation on the three output types,
\[
               d(I-M_L) R_L^{-1}= I-W/w .
\]
On the three real input sectors conjugated by $U$, $(I+T)^{-1}T=\lambda H$. All inverses are bounded. Factoring $R_L$ on the right and $I+T$ on the left, (8) gives
\[
                    (I-(\lambda/w)H W) R_L A_t=o(1)
                               \quad\text{in }\|\cdot\|_m .       \tag{9}
\]
The factorization does not require inverting $W$ on vacuum sites.

By [prediction.md](prediction.md), Section 1 and its transfer to the true split, $W^{1/2} H W^{1/2}$ has one isolated top positive eigenvalue tending to $w/\lambda$. Indeed this is $\sqrt{\mathfrak b(\rho)}$ in forecast.md by the saddle $z(\rho)=(1+\rho)/(2+\rho)$ of fraction.md. The rest of the real spectrum is separated below by a fixed gap with probability tending to one. Multiply (9) by $W^{1/2}$. The projection of $W^{1/2}R_L A_t$ off the real line of $v$ is $o(1)$ in $\|\cdot\|_m$ by this gap. Substitution back in (9) shows $A_t$ is within $o(1)$ of the real line of $R_L^{-1} H W^{1/2}v$ in the same norm. Its norm fixes the normalization. Hence
\[
                      \min_{\pm}\|A_t\pm A_{\rm init}\|_m\to0   \tag{10}
\]
in the three limits, with $A_{\rm init}$ precisely the data-only initialization of Section 1. The sign may depend on all the auxiliary data. This is harmless in radial predictions.

## 4. Nonlinear refinements

In the auxiliary calculation first perform $t$ linear steps and then $j$ steps of the ideal iteration of Section 4 of iteration.md, with $z=g+fJ_q$. Write $q_{t,j}(g)$ for its ending scalar squared norm. For fixed $t\ge1,j,g>0$ the actual ideal field $A_{t,j}$ obeys
\[
 \lim_m \frac{\mathbb E\|(A_{t,j})_{B'}-\mathbb E[Z_{B'}\mid\mathcal H]\|^2}{|B'|}
                         = Q_*(g)-q_{t,j}(g) .                   \tag{11}
\]
Here $B'$ is the truly unread set in the auxiliary experiment, $\mathcal H$ includes the heterodyne observations, and $Q_*(g)$ is (1) of iteration.md. We detail passage from polynomials to the exact ideal functions, since high powers in an approximation do not have a dimension-independent Lipschitz constant.

For any fixed polynomial trajectory of iteration.md, the limiting site moments of the field and the labels are given by (6) there with scalar Gaussian $aZ+\sqrt v G$; the same holds jointly with the heterodyne observations on their own sites. This follows by applying the same Haar argument and continuation to each empirical monomial, or to a uniform site within a type. In a sufficiently small neighborhood of the ideal scalar states at these finitely many positive steps we have $v>0$ and $a^2/(a^2+v)<p$. Therefore the formal one-site laws of field and bit are positive. The vacuum submeasure is $d$ times a circular Gaussian of variance $v$, dominated by the full Gaussian of variance $a^2+v$ by the density bound at zero. Their moments determine their laws by Gaussian tails. Thus there is weak convergence at a uniform site, and expectations of continuous tests of polynomial growth converge by the higher moments. This includes squared differences of a fixed polynomial update and the ideal function evaluated **on that same polynomial trajectory**.

For any desired accuracy choose polynomial approximations backwards, as in Section 5 of iteration.md, keeping also the limiting mean squared differences in the last sentence arbitrarily small at each step. This is possible since those differences are continuous in the incoming scalar parameters by the separate Gaussian integrals. The derivative subtraction constants approach their ideal values by the integration-by-parts argument there. The actual ideal updates are uniformly Lipschitz in the coordinate for these finitely many steps, because $q<p$ keeps the denominator away from zero and $x e^{-x}$ is bounded for $x\ge0$. The filters are bounded linear maps in real norm. Propagating differences forwards, the limsup of the mean squared $\|\cdot\|_m$ distance of the two trajectories can therefore be made arbitrarily small. With (2) of iteration.md and its cross moment formula on $B'$ this proves (11). The argument also gives the limiting scalar second moments restricted to the heterodyne group for the ideal iterates.

For the nonlinear scalar recursion the linear estimate has no larger gain than the nonlinear one, so $q/(\rho+q)\le J_q$. This follows at once by weighted least squares on the positive joint law of the field and the label in (7) of iteration.md, or Cauchy–Schwarz on the click part. Thus at $g=0$, starting at $q_L>0$, the nonlinear iteration increases to $Q_*$ by the same bracketing argument and uniqueness of the positive root. The mixed starting value tends to $q_L$ and the mixed maximizing value tends to $Q_*$ by optimal.md. For each fixed $j$, the scalar parameters along the $j$ steps converge by continuity to those of (4). The limiting ideal gap on the right side of (11) thus tends to zero as $j\to\infty$ **after** the previous three limits.

For fixed $j$, (10) propagates through these nonlinear updates in the three limits. Use the same sign at each step since (4) is odd. The coefficient changes are $o(1)$ times bounded-in-probability norms, by continuity and the uniform denominator bound in a compact subinterval of $q<p$. The terms due to changing heterodyne sites into unread sites vanish as in Section 3 by their limiting second moments. Consequently the amplitude magnitudes of the mixed field at step $j$ and the data-only $j$-step field differ by $o(1)$ in $\|\cdot\|_m$ in probability in these limits.

Now apply (2) of iteration.md to the true mixed conditional vacuum probabilities on $B'$. The radial prediction map is bounded and uniformly Lipschitz in the magnitude and in $Q_*$ on $[0,p]$ for the variance parameter. Thus by (11) the mean squared errors of the data-only forecasts on $B'$ against the **mixed** conditional probabilities tend to zero as $j\to\infty$ after the three limits. For each $g$ and $m$, projecting the conditional probabilities down to $\mathcal D$ gives exactly $P_i$ for $i\in B'$ by the law of total expectation. The data-only forecasts are already $\mathcal D$-measurable, so the errors can only decrease. Finally by exchangeability of the unread sites and equivariance of the predictor up to sign, the expected error for any such site equals the mean site error. Exceptional spectral events can be treated with a common fallback, or discarded since probabilities are bounded. The data-only risk at fixed $j$ has no dependence on $g$ or $t$, so the conclusion is
\[
                \lim_{j\to\infty}\limsup_m\mathbb E(\widehat P_i-P_i)^2=0 .
\]
One can select $j$ by a strict bound on a constant times $[Q_*-q_j]$ where $q_j$ is the scalar output of (4) started at $q_L$. Indeed the errors preceding (11) or due to (10) vanish for each fixed $j$ in the indicated limits, and the remaining root-mean-square bound is the Lipschitz constant of the radial map times $\sqrt{Q_*-q_j}$. A bound on that constant is $2/\sqrt d$.

## 5. Evaluation cost

The only operation requiring more than a fixed number of matrix-vector products is computing the initial top direction. One product with $H$ uses $U^\dagger$, active-coordinate conjugation and $U$. Use the power method on $I+W^{1/2} H W^{1/2}$ in the underlying real vector space, starting from an independent standard real Gaussian vector. Its spectrum is in $[0,2]$, with top gap bounded below in probability by a positive constant as above. The initial absolute overlap fraction on the top line exceeds $m^{-2}$ with probability tending to one by the one-dimensional normal density and concentration of the norm. Thus $O(\log m)$ steps with large enough constant produce $o(1)$ unit-vector error up to sign. The gap lower bound may be any strict fraction of the separation of the limiting edges. The initialization before normalizing has norm bounded below on the good event by $\|R_L\|^{-1}$ times the top eigenvalue. Its scaled error in $\|\cdot\|_m$ therefore tends to zero, and the fixed Lipschitz refinements preserve this. This proof for a randomized initialization gives the fixed-site bound by symmetry, or one can require $o(m^{-1/2})$ initial unit-vector error by increasing the power constant.

All fixed scalar choices use isolated roots and ordinary one-dimensional integrals or convergent series. For a polynomial implementation a fixed accuracy with slack suffices in (4), using the Lipschitz bounds and symmetry, or compute the scalar coefficients to inverse polynomial error. The positive roots have strict slope inequalities, and the series (12) of entropy.md has ratio bounded below one locally away from $q=p$. In the power iteration one may keep unnormalized products until the end. Norms and error amplification are bounded by fixed powers of $m$ in $O(\log m)$ products, and the norm before normalization is at least an inverse polynomial on the good event. Thus polynomially many bits suffice, using for example the finite normal and exponential evaluations in [blocks.md](blocks.md). This proves (1) also in the specified circuit input model.

