# The joint preparation and transfer problem

**Status.** Proved for (34). This is an independent extension of the edge result, with a new singularity away from zero preparation bias. The off-diagonal physical application requires the corresponding two-field Euler hypothesis in [memory.md](memory.md).

## 1. The change of branch

Fix \(c,d\) and \(\eta>0\). Use left density \(d\), right density \(d e^\eta\), transfer tilt \(\beta\) and the reference log-odds difference \(\delta=\ell_R-\ell_L\). At \(\beta=\eta\), let \(a^*\) be the paired solution of (20) at this common field. Put
\[
 m_*(k)=N(\ell_L+a_+^*)\ (k>0)
\]
with even extension, as in (35). Define \(H_*,M_*,b_*,\alpha_*\) by (23) and (5) **at this even filling**: the charge at zero, slope of the velocity numerator at zero, ratio of the crossing response to that slope and quadratic hole coefficient, respectively. In particular use \(\alpha_*=\lim_{k\to0} m_*(k)(1-m_*(k))/k^2\). Write
\[
 A=a^*(0)=\delta(0)/2>0,\qquad
 L_*=\frac{\alpha_* H_* M_* b_*^4}{12\pi}>0,\qquad z=\beta-\eta.
\]
With the analytic central prescription \(F_c\) of §3 of [memory.md](memory.md), one has
\[
 \boxed{\quad
 {\cal G}(\beta|\eta)-F_c(\beta|\eta)=
 L_*\left[(1-e^{-A})[z]_+^5-(e^A-1)[-z]_+^5\right]+O(|z|^6).
 \quad}                                                               \tag{B1}
\]
The two branches are one-sided analytic. The **fifth derivative jumps** by \(120 L_* (2-e^A-e^{-A})<0\) (right minus left) in the transfer direction. There is no such singularity along the interval line \(g(\lambda)={\cal G}(\lambda|\lambda)\). At small positive \(\eta\), \(L_*(e^A-1)\sim{\cal C}\eta/6\), consistent with the joint law (39).

We derive this statement by solving the full edge optimization by a scalar cutoff. In fact, for positive \(\beta\) the following prescription works at every real \(\eta\), and the other sign of \(\beta\) follows by reflection, \((\beta,\eta,d)\mapsto(-\beta,-\eta,d e^\eta)\). The unbiased transfer \(\beta=0\) has generator zero.

## 2. Scalar extremum for the edge

For \(k>0\) use \(a_+=a(k),\ a_-=a(-k),\ s=a_++a_-\). Abbreviate \(P=\Phi_L,\ Q=\Phi_R\) in this file. Three possible pressure vectors, from (35), are
\[
 C=(P(a_+),-Q(-a_-)),\qquad
 D=(Q(-a_-)-Q(-s),-Q(-a_-)),\qquad
 E=(P(a_+),P(s)-P(a_+)).
\]
For a signed cutoff \(q\) choose \(D\) on \(0<k<q\) if \(q>0\), or \(E\) on \(0<k<-q\) if \(q<0\), and \(C\) elsewhere. Write this vector as \(b^q(a)\). Solve
\[
 a=\beta+K b^q(a),\qquad J(q)=\langle v b^q(a)\rangle .
\]
The answer is
\[
 {\cal G}(\beta|\eta)=
 \begin{cases}
 \displaystyle\min_{q\ge0} J(q),&0<\beta<\eta,\\
 J(0)=g(\eta),&0<\beta=\eta,\\
 \displaystyle\max_{q\le0} J(q),&\beta>0,\ \beta>\eta .
 \end{cases}                                                         \tag{B2}
\]
In all cases \(J(0)=F_c\). For the minimum the optimizing cutoff is unique. For both strict inequalities in (B2) the optimizer has strictly the indicated sign. At equality all pressure prescriptions agree.

**The fixed-point equations.** For \(0<\beta\le\eta\) the update preserves
\(a_\pm\ge\beta,\ s\le\delta\).
For \(\beta>0,\ \beta\ge\eta\) it preserves
\(a_\pm\ge\beta,\ \delta\le s\le\delta_\beta\),
where \(\delta_\beta\) is the homogeneous shift (4) for density \(d e^\beta\). These sets contain \(a_\pm=\delta_\beta/2\). Indeed all three vectors have nonnegative components. Their sums are
\[
 P(a_+)-Q(-a_-),\qquad -Q(-s),\qquad P(s).
\]
Each sum at \(s=\delta\) equals \(P(\delta)\), using \(Q(x)=P(\delta+x)-P(\delta)\). If \(s\le\delta\) all sums are at most \(P(\delta)\). If \(s\ge\delta\) all sums are at least \(P(\delta)\) and at most \(P(s)\). To check the two comparisons involving the central row write it as \(P(\delta)+P(a_+)-P(\delta-a_-)\) and use convexity for its upper bound by \(P(s)\) when \(s\ge\delta\). Equation (4) gives the invariant restrictions.

The row \(C\) has diagonal Jacobian, with entries \(u=N(\ell_L+a_+),\ w=N(\ell_R-a_-)\). The other two Jacobians are
\[
 P_D=\begin{pmatrix} y&y-w\\0&w\end{pmatrix},\quad y=N(\ell_R-s)\le w,\qquad
 P_E=\begin{pmatrix}u&0\\ t-u&t\end{pmatrix},\quad t=N(\ell_L+s)\ge u .
\]
For \(q\ge0\) their branchwise absolute row sums, and for \(q\le0\) their absolute column sums, are bounded by a common decaying envelope \(\nu=N(\ell_L+C_0)\) with finite \(C_0\). Thus the update contracts with factor \(\|K\nu\|_\infty\) in the sup norm of the larger component for \(q\ge0\), and in the sup norm of the sum of absolute values for \(q\le0\). In the latter case the two-component convolution column sums are \(K^+\). This proves existence and uniqueness in the indicated sets and uniform estimates for all choices of cutoff. Dependence on \(q\) is continuous, including infinite endpoints, by the same strip-source estimate as (D1). The fixed branch equations are locally analytic by the argument of §2 in [cutoff.md](cutoff.md), separately in the two half-ranges of \(q\), with analytic extension to the adjacent endpoints at \(q=0\).

**Ordering of the pressures.** Write \(D-C=(d_-,0)\) and \(E-C=(0,d_+)\). By translating the logarithmic increments,
\[
 \begin{aligned}
 d_-&=P(\delta-s+a_+)-P(\delta-s)-P(a_+),\\
 d_+&=P(s)-P(s-a_-)-P(\delta)+P(\delta-a_-).
 \end{aligned}                                                        \tag{B3}
\]
For \(s<\delta\) we have \(d_->0,\ d_+<0\); for \(s>\delta\) the signs are reversed, by strict convexity for \(k>0\). If \(\beta\ne\eta\), the invariant equations ensure \(|s-\delta|\ge2|\beta-\eta|\). For \(y_+\ge y_-\), table (35) therefore takes the **minimum** of the three linear forms on the first line of (B2), and their **maximum** on the last. A common field for both particles is essential to these inequalities.

## 3. Attainment and selection

For a given \(a\) solve the displacement equation of (34) with the logistic trial
\(f_y=N(\operatorname{logit} f^0+a_+ I_{y_+}+a_- I_{y_-})\),
with the paired component understood. Denote the vector of signed integrals by \(Q_y\) to distinguish it from the scalar cutoff \(q\). Then
\[
 y=v+K Q_y,\qquad Q_y=P_i^* y
\]
on each of the three order regions, using the transpose of the corresponding Jacobian above. Indeed this is the gradient of the pressure in the two \(a\)'s at fixed displacements. The formulas join continuously on the separating lines.

For \(\beta<\eta\) the cone \(y_+\ge y_-,\ y_++y_-\le0\) is invariant. On opposite signs use \(u\le w\) to get \(Q_{y,+}+Q_{y,-}\le0\), and for both negative the assertion follows from signed lengths. The difference is nonnegative by ordering and the shared occupation. Convolution preserves both bounds by \(K^\pm\). This update contracts on bounded corrections to \(v\) in the sup norm of the sum of absolute components, using the column bounds of the transposes of the \(C,D\) Jacobians and the piecewise linear continuity. For \(\beta>\eta\) use \(y_+\ge y_-,\ y_++y_-\ge0\), \(u\ge w\) and the row bounds of the transposes for \(C,E\), giving contraction in the usual sup norm. In both cases \(y=v+O(1)\) uniformly in the cutoff since the envelope has a finite first moment. The sign of the sum is strict at finite rapidities because on the tails the two displacements have opposite signs with strict filling inequality. In particular \(y(0)\) has that sign.

The displacement is a dressed velocity numerator with a genuine filling, obtained by averaging \(f_y\) on each signed segment. Hence it has exactly one simple zero by [global-sign.md](global-sign.md), positive in the first case and negative in the second. The zero depends continuously on \(q\), by contraction and continuous dependence on \(a\), and lies in a bounded range. The map sending a cutoff to this zero therefore has a fixed point on the indicated half-axis.

For any \(0<\beta<\eta\) and any \(q\ge0\) the entropy identity (12), the pressure minimum and cancellation with \(y=v+K Q_y\) bound the objective above by \(J(q)\). At a fixed point just constructed, the trial has exactly the prescribed branch and attains this value. If another cutoff also gave this minimum, testing the same trial against it would give strict inequality from (B3) on the interval between the cutoffs. This proves uniqueness and the first line of (B2).

For \(\beta>0,\ \beta>\eta\) use the pressure maximum. Every finite-cost trial has some actual signed cutoff by the same averaging and monotonicity as in [unpaired.md](unpaired.md), since (37) with fixed parameter or the pressure inequality bounds the tail of the average by a decaying filling plus the cost divided by the segment length. Solve at that cutoff to bound its objective by the corresponding \(J\). For any chosen cutoff of either sign, the logistic trial above gives objective at least \(J\) by the pressure maximum. The continuous \(J\) attains its maximum on the compactified line. At any maximizer the trial must agree in actual order with the prescribed one by strictness in (B3). Its zero is finite and negative. Thus the last line of (B2) holds. At equality all pressure rows agree and the odd solution in §1 of [memory.md](memory.md) applies.

## 4. Regularity and the singular coefficient

Let \(P_q\) be the branchwise Jacobian of \(b^q\) at the solution, and solve the linear equation
\[
 Y_q=v+K P_q^*Y_q .
\]
Its solution is analytic in the cutoff on each side as above. It agrees with the trial displacement if the branch pattern is consistent. The inverse bounds now also follow directly from the transposed row or column estimates in §3 for the formal branches, whether consistent or not. Differentiating \(J\) by the moving-endpoint argument of (D2) gives
\[
 J'(q)=\frac{Y_q(q)}{2\pi}
 \begin{cases}
 d_-(q),&q>0,\\
 -d_+(-q),&q<0 .
 \end{cases}                                                          \tag{B4}
\]
In particular at an optimizing cutoff \(Y_q(q)=0\).

The minimizing branch is analytic throughout \(0<\beta<\eta\). For the simple-root check let \(q>0\) be its consistent cutoff and \(Z_q=(1-KP_q)^{-1}K(\cdot,q)\). Then
\[
 \frac{d}{dq}Y_q(q)=\partial_kY_q(k)|_{k=q}
    +\frac{d_-(q)}{2\pi}
       \left\langle Y_q\cdot D_a^2 b^q(a)[Z_q,Z_q]\right\rangle_+>0 .   \tag{B5}
\]
The inner product here sums the two pair entries. In fact \(\partial_q a=Z_q d_-(q)/(2\pi)\). The explicit branch-boundary derivative in the linear equation for \(Y_q\) vanishes at the consistent zero, since the branch difference is only in the positive pressure component. Differentiating the Jacobian via \(a\) and transposing the inverse then gives (B5). At consistency, \(Y_q\cdot b^q\) at fixed displacement is the integrated Bernoulli pressure, convex in the two fields. Thus the Hessian term is nonnegative. The first term is strictly positive since \(Y_q\) is a true dressed numerator at this point. The implicit function theorem and uniqueness give the assertion, using compactness and continuous dependence to keep the optimizing root on the local branch.

For \(\beta\to\eta\) from either side all optimizing \(q\)'s approach zero. Indeed the charge solution at equality is independent of \(q\), and the two trial contractions tend to the same odd displacement at that solution, uniformly in \(q\) by their uniform bounds. At \(q=0,\beta=\eta\) we have \(Y_0=w_{m_*}\) and
\[
 \frac{d}{dq}Y_q(q)\big|_{q=0}=M_*,\qquad
 \partial_\beta Y_0(0)=M_* b_* .
\]
The first follows either from the endpoint variation just used or from \(d_\pm=0\) and \(Y_0(0)=0\). For the second, \(C\) is the fixed-sign path at fixed reservoirs with signs \(S\) and final filling \(m_*\). The charge derivative is \(h_{m_*}\), so differentiation of the numerator gives \(R_{m_*}[m_*(1-m_*)h_{m_*}|w_{m_*}|]\) at zero. Thus both one-sided branches have a unique analytic root
\(q=-b_*z+O(z^2)\)
near equality. This also gives one-sided analytic extensions of (B2) there.

Uniformly on the interval between 0 and that root, at a running signed cutoff \(q'\) and \(k=|q'|\), the expansions are
\[
 \begin{split}
 Y_{q'}(q')&=M_*(q'+b_* z)+O(z^2),\\
 s-\delta&=2H_* z+O(z^2),\\
 d_-(k)&=-2 H_* z\,\alpha_*(e^A-1) k^2+O(z^2 k^2),\\
 d_+(k)&= 2 H_* z\,\alpha_*(1-e^{-A}) k^2+O(z^2 k^2).
 \end{split}
\]
Here \(s=\delta\) identically at equality for all cutoffs and \(\partial_\beta a=h_{m_*}\) at zero cutoff and equality. To verify the pressure terms, linearize (B3) in \(s-\delta\), at fixed \(a_+\) for the first and \(a_-\) for the second. Their coefficients at equality are \(n_L-m_*\) and \(n_R-m_*\), respectively. The three quadratic hole coefficients are \(\alpha_* e^A,\alpha_*,\alpha_* e^{-A}\) in reservoir, central, reservoir order. Their errors are \(O(k^3)\) and higher logistic derivatives preserve the \(k^2\) factor. Integrate (B4) between zero and the root. The common magnitude integral is
\(\int_0^{b_*|z|} k^2 (b_*|z|-k)\,dk=b_*^4 |z|^4/12\).
This proves (B1) including the remainder and the jump as an ordinary one-sided derivative.

Finally, differentiating at \(\beta=0\) for fixed finite \(\eta>0\) gives a positive excess over the BFT variance in (36). The proof there uses small \(\eta\) only for its last asymptotic evaluation. For every fixed finite \(\eta>0\) the zero is simple and positive, the envelopes are still strict contractions, and the overlap term in (36) is positive. By (G1) the comparison with \(F_{\rm B}(\beta|\eta)\) has the opposite sign at \(\beta=\eta\). Continuity in (B2) therefore forces an intermediate zero of this discrepancy at every positive preparation bias.
