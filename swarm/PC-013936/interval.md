# Contraction of the paired interval problem

**Status.** Proved for the paired Euler variational principle specified below. This proof uses the one-time final number. It works at finite \(X/T\) before taking any slope. Notation follows [thermodynamics.md](thermodynamics.md).

## 1. The input from quench hydrodynamics

Use the Laplace principle of [Horváth & Bertini, (59)–(60)](https://arxiv.org/pdf/2609.09139) with a real field. After the deterministic constraints are imposed it is
\[
 {\cal F}(X,T;\lambda)=
 \sup_{\text{even initial fillings}}\left\{
 \lambda\int_0^X dx\,\langle \rho(x,T)\rangle
 -\int_{\mathbb R} dx\,I[m(x,0)]\right\}.                               \tag{7}
\]
The pairing holds locally at \(t=0\), with unrestricted evolution afterward. The input is a physical hypothesis for the quantum quench. The supremum and its value will be derived directly, avoiding functional differentiation at a moving jump.

Use the GHD potential with reference point \((0,0)\), as in [Hübner & Doyon, supplemental (23)–(28)](https://arxiv.org/pdf/2406.18322) and their [complete potential formulation, Theorem 8](https://arxiv.org/pdf/2411.04922). In our notation a rapidity-dependent coordinate \(Y_k(x,t)\) satisfies
\[
 \begin{split}
 H_k(y)&=\int_0^y f_k(u)\,du,\qquad
 Y(x,t)=x-vt+K H(Y(x,t)),\\
 m(k,x,t)&=f_k(Y_k(x,t)),\qquad
 \rho(k,x,t)=\partial_x H_k(Y_k(x,t)).
 \end{split}                                                           \tag{8}
\]
Function evaluation inside the convolution is componentwise. To check (8), \(\partial_xY=h_m\), \(\partial_tY=-w_m\) by dressing. Then \(\partial_t H(Y)=-m w_m\) is minus the particle flux, giving the conservation law. Conversely the potential \(H(Y)\) is obtained by integrating density and negative flux. Substitution into \(Y=x-vt+KH(Y)\) makes the Jacobian of \((Y_k,H_k)\) in \((x,t)\) zero. Since \(\partial_xY_k\ge1\), \(H_k\) depends only on \(Y_k\), as fixed on the initial line.

For clarity, for measurable \(0\le f_k\le m_{\max}(k)\le1\) with a decaying integrable envelope with bounded \((1+|k|)m_{\max}\), the contraction estimate in [thermodynamics.md](thermodynamics.md) gives (8) in bounded corrections to \(x-vt\). Differences in space are obtained by dressing the spatial increment by the secant slopes of \(H\), hence are bounded above and below by positive constants times the increment. Time differences are bounded by \(C(1+|k|)|\Delta t|\). The Lipschitz chain rule gives the derivative statements almost everywhere, since the spatial change of variable is bi-Lipschitz and each primitive is absolutely continuous. The inverse argument uses the same chain rule in \((Y_k,t)\), at fixed \(k\). This proves the integral formulation needed here even with jumps. It suffices to take regular profiles of this class with finite cost and finite first moment of the envelope. We also give the upper bound for **all** finite-cost \(f\) in the relaxed height problem below. The saturating construction has an \(O(k^{-4})\) envelope.

At \(t=0\), \(Y_k=Y_{-k}\) by evenness. Thus both signs have **one and the same** function \(f_k=f_{-k}\) of the straight coordinate. Conversely any such \(f\) in the regular class gives an even physical initial filling by (8). Changing variables separately for each \(k\) cancels \(h_m\) in (6). There is no independent sampling step for the two signs. Put \(A=Y(0,T), B=Y(X,T)\). Equations (7)–(8) become
\[
 \begin{split}
 A&=-vT+K H(A),\quad B=X-vT+K H(B),\\
 {\cal F}&=\sup_f\left\{
 \lambda\langle H(B)-H(A)\rangle-
 \left\langle\int_{\mathbb R}du\,{\cal D}(f_k(u)\Vert n(k))\right\rangle_+
 \right\}.
 \end{split}                                                           \tag{9}
\]
There is no subtraction inside the observable in (9).

## 2. Which boundaries can cross?

For \(k>0\) use \(+\) and \(-\) subscripts for evaluation at \(k\) and \(-k\). The four endpoints obey
\[
 A_+\le A_-,\qquad B_+\le B_-,\qquad A_\pm<B_\pm\qquad(X>0,\ T\ge0).
 \tag{10}
\]
For example \(A_--A_+=4kT+K^-[H(A_-)-H(A_+)]\) on the half-line, with the *same* primitive for both terms. The secant slope is in \([0,1]\), and \(K^-\) is positive. Likewise \(B-A=X+K[H(B)-H(A)]\). Iteration proves (10) in the regular class. The ordering compares partners, and puts no constraint on whether either trajectory crosses its initial position or a chosen cut.

Here are details of a larger admissible class for (9). For any \(f\) of finite cost let \(e(k)=\int du\,{\cal D}(f_k(u)\Vert n(k))\), even and integrable. The Bernoulli inequality \(f\le {\cal D}(f\Vert n)+\Phi_k(1)\) gives
\[
 |H_k(y)|\le \Phi_k(1)|y|+e(k).
\]
Since \(0\le\Phi_k(1)\le1\) decays as \(k^{-4}\), for each \(x,t\) the map in (8) preserves the order interval \(x-vt\pm C\) for \(C\) large enough. Iterate from its lower endpoint and apply dominated convergence. Any two solutions with bounded corrections have a difference continuous and vanishing at infinity, by convolution with \(K\) of integrable inputs. It equals \(K\) applied to itself times a secant filling. A positive maximum of its absolute value would be strictly decreased since the kernel has full support, mass one and the difference vanishes at infinity. This also covers all solutions with \(H(Y)\) integrable. A negative minimum in either comparison giving (10) is impossible by the same argument, using the row mass less than one for \(K^-\) at each finite \(k>0\). At \(k=0\) the odd difference is zero. This proves the ordering in the relaxation. No bound on the size of a rare profile has been inserted to separate the two ends.

## 3. Two affine pressures

Let \(J\) reflect \(k\). Choose a bounded real function \(a(k)\), to be determined. For each positive \(k\) define a single source on the straight line
\[
 \psi_k(u)=\sum_{\sigma=\pm}\left[
 a_\sigma {\bf1}_{u>A_\sigma}-a_{-\sigma}{\bf1}_{u>B_\sigma}\right].
 \tag{11}
\]
It vanishes outside the four ends. Exactly,
\[
 \left\langle\int f_k\psi_k\,du\right\rangle_+
   =\langle (Ja)H(B)-aH(A)\rangle.
\]
The pressure identity is
\[
 f\psi-{\cal D}(f\Vert n)=\Phi_k(\psi)-{\cal D}(f\Vert N(\ell+\psi)).
 \tag{12}
\]
For a pair put \(s=a_++a_-\), \(r=a_+-a_-\) and abbreviate \(\Phi_k\) by \(\Phi\). For two possible orderings define
\[
 b_+=\Phi(a_+),\qquad
 b_-^{\,0}=\Phi(s)-\Phi(a_+),\qquad
 b_-^{\,1}=\Phi(a_+)-\Phi(r).                                           \tag{13}
\]
If \(A_-\le B_+\), the three successive values of (11) between the extreme ends are \(a_+,s,a_+\). If \(A_->B_+\), they are \(a_+,r,a_+\). Their integrated pressure equals, respectively for \(i=0,1\),
\[
 -b_+ A_+-b_-^{\,i}A_-+b_-^{\,i} B_++b_+ B_- .
 \tag{14}
\]
The second affine form minus the first is \(\Delta(A_--B_+)\) with
\[
 \Delta=\Phi(s)+\Phi(r)-2\Phi(a_+)\ge0
\]
by convexity. Thus the integrated pressure is exactly the **maximum** of these forms, for any signs of \(a_\pm\).

## 4. An exact finite-ratio formula for fixed real field

For any measurable choice \(i(k)\in\{0,1\}\) on \(k>0\), use the vector \(b=b^i(a)\) in (13) and solve
\[
 a=\lambda+K b,\qquad
 V_i=X\langle b\rangle+2T\langle v b\rangle .
 \tag{15}
\]
For every fixed real \(\lambda\), independently of \(X,T\),
\[
 \boxed{\displaystyle {\cal F}(X,T;\lambda)=\sup_i V_i .}              \tag{16}
\]
Each choice has a unique bounded real solution. In fact it suffices to maximize over the single parameter \(q\) in \(i(k)={\bf1}_{k>q}\), as proved in [cutoff.md](cutoff.md).

**Existence for all real fields.** Put \(s=a_++a_-\), \(r=a_+-a_-\) as in (13). The update \(a\mapsto\lambda+K b^i(a)\) sends
\[
 s\mapsto 2\lambda+K^+[\Phi(s)-i\Delta],\qquad
 r\mapsto K^-[\Phi(r)-(1-i)\Delta].
\]
All brackets here are pointwise, using \(i=i(k)\) and \(\Phi=\Phi_k\). Thus \(r\le0\) is preserved. For \(\lambda\ge0\) take the invariant constraints
\[
 \lambda\le a_+\le a_-,\qquad s\le\delta .
\]
They hold initially at \(a_\pm=\lambda\), since (4) and (3) give \(\delta\ge2\lambda\). The two coefficients \(b_\pm\) are nonnegative, and the \(s\) bound follows by monotonicity from (4). For \(\lambda<0\) take
\[
 \lambda h\le a_+\le a_-\le\lambda .
\]
Then \(s,r,a_+\le0\), so all secants in (13) give \(n a_\pm\le b_\pm\le0\), implying invariance by dressing.

**Uniqueness and convergence.** Here is a uniform estimate for arbitrary fixed choices, which will also be useful for the cutoff. Work in the sup norm for the two components. The derivative of (13) has the form
\[
 P=\begin{pmatrix}u&0\\ b&d_1\end{pmatrix},\qquad
 u=\Phi'(a_+),\quad
 (b,d_1)=
 \begin{cases}
 (z-u,z),&i=0,\quad z=\Phi'(s),\\
 (u-y,y),&i=1,\quad y=\Phi'(r).
 \end{cases}
\]
On any bounded set the diagonal entries are bounded by a common decaying envelope \(\nu=N(\ell+C)\le1\), and \(|b|=|u-d_1|\). Apply the entrywise absolute matrix to a pair \(0\le x_+\le x_-\). It preserves this ordering. The sum of the outputs is bounded by \(\max(u,d_1)(x_++x_-)\) in either case \(u\ge d_1\) or \(u<d_1\). This bound and ordering still hold with \(\nu\) and an average of absolute matrices along a segment. Convolution preserves the ordering by positivity of \(K^-\), and the sup norm of the sum is multiplied by at most \(\theta=\|K\nu\|_\infty<1\) for the combined step. Starting from the pair \((1,1)\) to dominate absolute values, any product of \(j\) such steps, including signed secants, thus has norm at most \(2\theta^j\).

Iterating the update from \(a_\pm=\lambda\) inside the invariant set converges geometrically by this estimate on successive differences. The limit solves (15), and the same estimate comparing two bounded solutions gives uniqueness. The estimates are uniform on compact real field intervals by (3)–(4) and the invariant set. In particular \(a=O(|\lambda|)\), \(b=O(|\lambda|n)\). At each real field \((1-KP)^{-1}\) is uniformly bounded by the series. Consequently the solution for fixed \(i\) is real analytic in \(\lambda\), by the analytic implicit function theorem applied to the bounded shifts in (13). The size of a local complex neighborhood can be uniform in \(i\), since the inverse and the first two derivatives on a small complex neighborhood are uniformly bounded. Equivalently iterate the equation preconditioned by the inverse at the base point, so that the linearization of this iteration is zero there.

**Proof of the upper bound.** For any profile in (9), choose the actual ordering at each \(k\) and solve (15). Combining (11)–(14), the objective equals
\[
 \begin{split}
 &\langle(\lambda-Ja)H(B)-(\lambda-a)H(A)\rangle
  +\langle (Jb)B-b A\rangle\\
 &\hspace{22mm}-\left\langle\int {\cal D}(f_k\Vert N(\ell+\psi_k))\,du\right\rangle_+ .
 \end{split}
\]
Insert (9) and use \(JK=KJ,\ K^*=K\) and (15). All primitive-dependent terms cancel. The result is \(V_i\) minus the last cost, giving the bound.

**Proof of the lower bound.** Fix any choice \(i\) and its solution (15). Solve (9) for the endpoints with \(f_k=N(\ell+\psi_k)\) using (11) and even extension. For existence, map trial endpoints to the two right sides of (9), rebuilding \(f\) for each trial pair. Work with continuous bounded corrections to \((-vT,X-vT)\). The trial \(f\) has a common envelope \(\nu=N(\ell+4\|a\|_\infty)\). For a ball of radius \(D\) the corrections to the output are bounded by
\(\|K[\nu(X+|v|T)]\|_\infty+D\|K\nu\|_\infty\), hence the ball is invariant for large \(D\). Convolution against this common integrable majorant gives compactness as above. For continuity, if the sup distance between two trial pairs is \(r_0\), changing an integration limit in \(H\) changes the integral by at most \((n+C|\lambda|\chi)r_0\). The change of the integrand due to all four moving steps has \(L^1(du)\) norm at most \(C|\lambda|\chi r_0\), since the step heights are \(O(|\lambda|)\). Schauder again gives a fixed point. For small fields this map even contracts, since after \(K\) the Lipschitz constant is at most \(\|Kn\|_\infty+C'|\lambda|<1\). Trial points need no ordering.

The resulting profile is admissible, with finite cost since the lengths are \(O(1+|k|)\) for fixed \(X,T\), and a logistic shift of size \(O(|\lambda|)\) costs at most \(C\lambda^2\chi\) per unit length. The last cost in the upper bound is zero. Its actual integrated pressure is at least the chosen affine form by (14), so the objective is at least \(V_i\). This proves (16). In particular assuming the putative ordering actually occurs was unnecessary.

This method implements the optimization through moving jumps, with the logarithmic pressures on either side. Evaluating a differentiated constraint at an arbitrarily chosen trace of a jumping filling would lose (12).

## 5. Separating the ends and the first finite-length error

The choice \(i=0\) everywhere can be used at finite \(X/T\) as a lower bound, even though arbitrarily fast particles exist. Write \(a^0,b^0,V_0\) for its solution. For general \(i\) compare \(b^i(a^i)\) with \(b^0(a^0)\). Write \(u=b^i-b^0\), and form the matrix of secant derivatives \(P\) by averaging the Jacobian of the **order zero** expression (13) on the straight segment from \(a^0\) to \(a^i\), pair by pair. Then
\[
 u=P K u-\binom{0}{i(k)\Delta(a^i)},\qquad
 V_i-V_0=-\left\langle i(k)\Delta(a^i)\,D_i(-k)\right\rangle_+,
 \qquad D_i=(1-KP^*)^{-1}(X+2T v).
 \tag{17}
\]
Here \(P^*\) is the transpose in the two components. For the inverse, use sum and difference components, where \(K\) acts diagonally by \(K^+,K^-\) and the inner product has equal weights. The matrix \(P\) in these components is
\[
 \begin{pmatrix}z&0\\ u_1-z&u_1\end{pmatrix},
\]
with \(z,u_1\) the segment averages of \(\Phi'(s),\Phi'(a_+)\) respectively. Indeed the order zero vector has sum \(\Phi(s)\) and difference \(2\Phi(a_+)-\Phi(s)\). Thus \(KP^*\) is upper triangular with strict contractions on its diagonal by the envelope bound. In particular \((1-KP^*)^{-1}1\) is even and at least one, for all fields under consideration. Transposition follows by pairing the first equation with \(D_i\), with absolute convergence since \(u=O(n)\) and \(D_i=O(1+|k|)\).

Uniformly over choices,
\[
 \begin{split}
 D_i(-k)&=X H_i(-k)+2T W_i(-k),\\
 H_i&=(1-K^+ z)^{-1}1\ge1,\qquad W_i=v+O(1),\\
 H_i(k)&=1+O(|k|^{-2}),\qquad W_i(k)=2k+O(|k|^{-2})\quad (|k|\to\infty).
 \end{split}
\]
Indeed \(H_i,W_i\) are obtained by applying the inverse in (17) to \(1,v\) respectively. Their corrections to the bare inputs are convolutions of \(O(n(1+|k|))\). Split the integral at \(|q|=|k|/2\) to get the stated tails. Likewise
\[
 a^i(k)=\lambda+O(|\lambda|k^{-2}),\qquad
 \Delta(a^i)=O(\lambda^2\chi),\qquad
 \Delta(a^i)=(dc)^2(e^\lambda-1)^2 k^{-4}+O(\lambda^2 k^{-6}).
\]
For the last estimate use the second difference in (13), with
\(\Phi''(a)=n(1-n)e^a/(1-n+n e^a)^2\).
Therefore a positive gain in (17) requires \(k\gtrsim X/T\) as \(X/T\to\infty\), and
\[
 0\le{\cal F}-V_0=O(\lambda^2 T^3/X^2).
 \tag{18}
\]
More precisely the leading term is
\[
 {\cal F}-V_0=
 \frac{16}{3\pi}(dc)^2(e^\lambda-1)^2\frac{T^3}{X^2}
 +O\!\left(\lambda^2 T(T/X)^4\right).
 \tag{19}
\]
To verify this, for the upper bound discard negative contributions in (17) and use \(|[a]_+-[b]_+|\le|a-b|\) on \(k\gtrsim X/T\). For the lower bound take \(i={\bf1}_{4Tk>X}\). Both bounds then have the same main integral
\[
 (dc)^2(e^\lambda-1)^2\int_{X/(4T)}^\infty
                    \frac{4Tk-X}{k^4}\,\frac{dk}{2\pi}.
\]
The error is bounded by a constant times
\(\lambda^2\int_{k\gtrsim X/T}[(X+T)k^{-6}+(X+Tk)k^{-6}]\,dk\), as claimed. Constants can depend on \(c,d\) and the compact field interval. At \(T=0\), \(D_i=XH_i>0\) and \(V_0\) is exact. Hence the slope in the specified order for (7) is \(\langle v b^0\rangle\). No assumption of independent ends or of a vanishing tail at a fixed cutoff enters. The estimate concerns the Euler value. Its differentiated form is proved in [cutoff.md](cutoff.md). Microscopic uniformity is a separate question.

## 6. The slope in two equivalent forms

The sum \(a^0+Ja^0\) obeys \(s=2\lambda+K\Phi(s)\) by (13), so it equals \(\delta\) in (4) by uniqueness. Thus
\[
 V_0=X d(e^\lambda-1)+2Tg,\qquad
 g=\langle v b\rangle,\quad a=\lambda+K b,\quad
 b(k)=S(k)\log[1-n_S(k)+n_S(k)e^{S(k)a(k)}],
 \tag{20}
\]
where \(S(k)=\operatorname{sgn} k\), \(n_S=n_L\) for \(k>0\), \(n_S=n_R\) for \(k<0\). Indeed \(b_-=\Phi(\delta)-\Phi(a_+)=-\log[1-n_R+n_R e^{-a_-}]\). Both choices of sign in (20) were derived from the order of two preimages. In particular \(n_S\) need not be the zero-ray hydrodynamic state of a partitioning protocol.

An equivalent positive half-line equation is obtained with
\[
 \ell_m=\tfrac12(\ell_L+\ell_R),\qquad
 \Pi=\tfrac12(p(\ell_L)+p(\ell_R)),\qquad
 Z=\Pi-p(\ell_L+a_+).
\]
Then \(b_+-b_-=-2Z\), \(a_\pm=\delta/2\mp K^- Z\), so
\[
 \boxed{\quad Z=\Pi-p(\ell_m-K^-Z),\qquad
             g=-2\langle v Z\rangle_+ .\quad}                            \tag{21}
\]
An expression that also works by continuity at zero is
\[
 Z=-\log\!\left(\sqrt{(1-n_L)(1-n_R)}+
                 \sqrt{n_L n_R}\ e^{-K^-Z}\right).
\]
The inhomogeneous term \(\Pi-p(\ell_m)\) is nonnegative by convexity and \(O(\lambda^2\chi)\). Iteration from zero is monotone with contraction factor bounded by
\[
 \sup_{k>0} N(\ell_m(k))\,\frac2\pi\arctan(k/c)<1.
\]
Here the second factor is the row mass of \(K^-\), and the product tends to zero at both ends of the half-line. Thus \(Z=O(\lambda^2 n)\) by the equation, and \(g<0\) for every nonzero real field. The function is real analytic at each finite \(\lambda\): (4) has invertible linearization \(1-Kn_R\), and the linearized map on the right of (21) is a strict contraction. Apply the analytic implicit function theorem to bounded shifts, using \(\Phi\) to remove the common singularity. Integration preserves analyticity since in a small complex neighborhood of each such \(\lambda\) the equation bounds \(Z\) by a constant times \(n\). Two checks are
\[
 g(d,\lambda)=g(de^\lambda,-\lambda)\quad (c\ \text{fixed}),\qquad
 g''(0)=-2\langle w\chi h^2\rangle_+.
\]
The first follows by interchanging \(L,R\). For the second the Jensen difference starts with \(\lambda^2\chi h^2/2\) by (4), then transpose the linearized equation with \(K^-\).

In the scattering-free case with fixed even filling the same algebra gives \(a=\lambda\) and
\(g=\langle v[2\Phi(\lambda)-\Phi(2\lambda)]\rangle_+\), the independent-pair result obtained by counting intervals of overlap directly. This check presupposes a finite first moment. Sending \(c\) to infinity in the condensate tail without checking that moment would be unsafe.

## 7. Cross-check at the other end of the time window

**Proved for (7), optional.** The supremum (16) is convex and nonincreasing in \(T\) at fixed \(X\). Indeed \(b_+-b_-=\Phi(r)-(1-i)\Delta\le0\) for each choice. A useful independent upper bound is the exact rewriting of the objective in (9) as
\[
 Xd(e^\lambda-1)-\frac12
 \left\langle\int {\cal D}(f_k(u)\Vert n^{AB}_k(u))\,du\right\rangle ,
\]
where \(n^{AB}=n_R\) on \(A_k<u<B_k\) and \(n_L\) elsewhere. To check it, the change of cost on each interval comes from \(-\delta f+\Phi(\delta)\). Use \(B-A=X+K[H(B)-H(A)]\) and (4). This representation displays the frustration of fitting two translated target intervals with the same pair field.

At \(i=1\) everywhere, \(r=K^-\Phi(r)\) forces \(r=0\), and \(a_+=a_-=a_\infty\) solves \(a_\infty=\lambda+K\Phi(a_\infty)\). It is the homogeneous log-odds increment for \(d\mapsto d e^{\lambda/2}\), giving \(V_1=2Xd(e^{\lambda/2}-1)\), the stationary pressure. In fact, with \(H_\infty\) the value of \(h\) at zero in that gas,
\[
 {\cal F}-V_1=
 \frac{\alpha(1-e^{-a_\infty(0)})^2 H_\infty^4}{192\pi M^3}
 \frac{X^4}{T^3}+O_{c,d,\lambda}\big(X(X/T)^4\big)
       \qquad (X/T\downarrow0).                                        \tag{L}
\]

For a proof compare with \(i=1\) in (17). Use the averaged Jacobian of the order one expression along the segment from \(a_\infty\) to \(a^i\). In sum and difference components this is
\[
 P=\begin{pmatrix}u_1&u_1-y\\0&y\end{pmatrix},\qquad
 u_1=\overline{\Phi'(a_+)},\qquad y=\overline{\Phi'(r)} .
\]
Now \(V_i-V_1=\langle E_i D_i(-k)\rangle_+\) with \(E_i=(1-i)\Delta(a^i)\), and
\[
 D_i(-k)=X B_i(k)-2T W_y(k),\qquad
 \begin{split}
 h_u&=(1-K^+u_1)^{-1}1,\qquad W_y=(1-K^-y)^{-1}v,\\
 B_i&=h_u-(1-K^-y)^{-1}K^-[(u_1-y)h_u].
 \end{split}
\]
Here \(B_i\) is uniformly bounded and \(W_y\ge2k\), so positive gain is confined to \(k\le C\epsilon\), \(\epsilon=X/T\). On this range \(E_i=O(k^2)\), giving positive gain at most \(C'X\epsilon^3\). For choices with \(V_i\ge V_1\), enlarge \(C\) so that for \(k>C\epsilon\) one has \(D_i(-k)\le-2Tk\). It follows that \(\langle E_i\rangle_+=O(\epsilon^3)\). Thus \(a^i-a_\infty=O(\epsilon^3)\) by applying the uniformly bounded triangular inverse of \(1-KP\) to the convolution of the source \((0,E_i)\) in the original pair components.

For these choices on \(k\le C\epsilon\),
\(B_i=H_\infty+O(\epsilon)\), \(W_y=Mk+O(\epsilon^3)\), and
\(\Delta(a^i)=\alpha k^2(1-e^{-a_\infty(0)})^2+O(\epsilon^4)\).
These follow by the smooth dressing bounds, the vanishing of \(K^-\) at zero, and expansion of \(\Phi(a)=a+\log[1+(1-n)(e^{-a}-1)]\). Integrating this leading second difference times \([XH_\infty-2TMk]_+\) gives (L) as an upper bound to the displayed error. Take \(1-i={\bf1}_{2TMk<XH_\infty}\) to obtain the lower bound: it has \(\langle E_i\rangle_+=O(\epsilon^3)\) directly and obeys the same estimates.
