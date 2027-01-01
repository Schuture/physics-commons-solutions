# Propagation from the measured input, including radiation

**Status. Proof.** This result has different hypotheses from the limit for a random reflectionless wave. It treats *deterministic* solutions of the focusing NLS, with no ansatz about their norming constants, no bound on pole separation, and no assumption of zero reflection. There is an application to independently perturbed transmitters in §7. It gives a vanishing **relative** noise condition with **no rate** tied to the propagation length. The conclusion concerns Euler-scale observables. The [same-waveform stability theorem](propagation.md) controls a much more stringent error and has stronger hypotheses.

The idea is to use any initial cut, not only the launch point of a proposed characteristic. Transfer from there to an observation point is an analytic matrix of determinant one. On each part of the spectral plane where one input channel sets its exponential growth, subharmonicity requires a lower bound on a corresponding downstream population. Varying the input cut gives two complementary lower bounds which exhaust the conserved data. A second use of subharmonicity and the intensity budget rules out exponential projection loss in the scalar detector.

## 1. A deterministic input theorem

Use \(i q_t+q_{xx}+2|q|^2q=0,\ z=\xi+i\eta,\ v=-4\xi,\ X=x/L,\ T=t/L\) with \(L\to\infty\). The target belongs to §1 of [proof.md](proof.md), with compact spectral support \(S\Subset\mathbb H\), bounded areal density and strict subcriticality. The theorem here does not require \(LM\) integral. Use the target cumulatives \(F_0(U)\), \(m\), \(F(X,T)\), characterized by
\[
 \Phi_U=G F_0(U),\quad V=Gm,\qquad
 P=G F(X,T),\qquad F(X,T,z)=F_0(U_*(z),z),
 \qquad \eta(X-U_*-vT)+\Phi_{U_*}(z)-P(z)=0.                    \tag{R1}
\]
The notation \(\Phi_{U_*}(z)\) means evaluating the potential for a **constant** cut \(U\) at \(U=U_*(z)\). The integration variable inside the potential does not change this cut. Existence, uniqueness and continuity of these potentials follow from §2 of [proof.md](proof.md) or the paper. In particular the function
\[
 B_U(z)=\eta(X-U-vT)+\Phi_U(z)
\]
decreases continuously from \(+\infty\) to \(-\infty\) in \(U\). On \(S\) its slope is at most \(-c\eta\). Strict decrease also holds on every compact of \(\mathbb H\), by the positivity of \(h_{0X}\) there.

At any time use the two scattering columns
\[
 {\cal D}(x,t,z)=(l(x,t,z),r(x,t,z)).
\]
Here \(l\) is the column decaying at the left multiplied by the inverse of its first free exponential at the observation point, and \(r\) the analogous right column. Precisely, with \(R=\left(\begin{smallmatrix}0&q\\-\bar q&0\end{smallmatrix}\right)\),
\[
 l_x=\begin{pmatrix}0&q\\-\bar q&2iz\end{pmatrix}l,\quad l(-\infty)=e_1,
 \qquad
 r_x=\begin{pmatrix}-2iz&q\\-\bar q&0\end{pmatrix}r,\quad r(+\infty)=e_2 .
\]
The columns have norm at most one upstairs. Their determinant \(a_\infty\) is the ordinary full-line transmission. The entries \(l_1,r_2\) are the ordinary transmissions of the left and right pieces. Both *norms* are measured by applying the ZS initial value solver on the two pieces, one forward and the other backward. The values at real frequencies are unnecessary.

**Input hypotheses.** Let \(q^{(L)}\) be solutions with square-integrable data. Suppose that
\[
 \begin{split}
 L^{-1}\int_{\mathbb R}|q^{(L)}(x,0)|^2\,dx &\longrightarrow 4\int_{\mathbb H}\eta m\,dA,\\
 -L^{-1}\log|a_\infty| &\longrightarrow V,\\
 -L^{-1}\log\|l(LU,0)\| &\longrightarrow \Phi_U,\qquad
 -L^{-1}\log\|r(LU,0)\|\longrightarrow V-\Phi_U
 \quad (U\in\mathbb Q).
 \end{split}                                                          \tag{R2}
\]
Convergence of functions of the probe means local \(L^1\) in area on the open upper half-plane. It is enough to have the two lower bounds on the last line in the sense of vanishing local \(L^1\) negative part of the differences. Indeed the sum is at most \(-L^{-1}\log|a_\infty|\) by the determinant. The exact split also means that the normalized columns can be almost parallel, but the resulting loss is subextensive in this integral sense.

**Theorem.** For any bounded sequences \(X,T\) with limiting values denoted again by \(X,T\), at the corresponding events \((LX,LT)\) we have
\[
 \begin{split}
 -L^{-1}\log\|l\|,\ -L^{-1}\log|l_1|&\longrightarrow P,\\
 -L^{-1}\log\|r\|,\ -L^{-1}\log|r_2|&\longrightarrow V-P,\\
 L^{-1}\int_{-\infty}^{LX}|q^{(L)}(x,LT)|^2\,dx
                  &\longrightarrow 4\int_{\mathbb H}\eta F(X,T)\,dA .
 \end{split}                                                          \tag{R3}
\]
For \(A<B\) with distinct limits (and the same observation time), the ordinary transmission \(a_{AB}\) of the wave cut to \([LA,LB]\) obeys
\[
 -L^{-1}\log|a_{AB}|\longrightarrow G[F(B,T)-F(A,T)].                 \tag{R4}
\]
All the log limits also hold in \(L^1\) on fixed circles inside the open half-plane. Thus the usual cut eigenvalues, divided as a counting measure by \(L\), converge vaguely to \([F(B,T)-F(A,T)]\,dA\). This includes hard bins with null-area boundaries on compact probe regions. The local DOS is recovered by then decreasing the macroscopic cell size. Uniformity on compact sets of parameters with \(B-A\) bounded below follows by taking subsequences. A corresponding in-probability result holds for random launches with (R2) in probability, since a countable family of input conditions suffices.

## 2. Scattering facts and the log budget

Here and through §6 we can first use smooth rapidly decreasing data. Section 8 details passage to \(L^2\). Column contractivity follows from the two differential equations in their respective integration directions. Differentiating the determinant shows its spatial constancy. The full Lax frame is
\[
 {\cal J}={\cal D}\exp[-i(zx+2z^2t)\sigma_3].
\]
Its spatial and temporal generators on the left are
\[
 {\cal U}=-iz\sigma_3+R,\qquad
 {\cal V}=2z{\cal U}+i\sigma_3(R_x-R^2).
\]
The compatibility relation \({\cal U}_t-{\cal V}_x+[{\cal U},{\cal V}]=0\) follows by substitution. To check the time equation, the difference \({\cal J}_t-{\cal V}{\cal J}\) solves the spatial equation, and after the free factors are removed each column vanishes at the respective normalizing end. This follows also by differentiating the spatial Volterra equations there, since \(q_t\) decays. Contractivity forces zero. The generators are traceless, so \(a_\infty=\det{\cal D}\) is conserved. The propagator between **any** two events along a finite space-time path is an entire matrix in \(z\), by the convergent ordered series for the two polynomial generators. In particular the formula using \({\cal J}\) at the ends gives an analytic matrix even through apparent zeros of the determinant. The proof uses this analyticity, with no size bound on the derivatives of the wave as \(L\) varies.

For any left, right, finite or whole piece with mass \(E=\int|q|^2\) and ordinary scalar transmission \(a\), we will use
\[
          \int_{\mathbb R}-\log|a(u+i y)|\,du\le {\pi\over2} E
             \qquad (y>0).                                           \tag{R5}
\]
Indeed \(-\log|a|\) is nonnegative superharmonic and \(-2Y\log|a(iY)|\to E\) by the ordered pair expansion in the proof of (E4) in [edges.md](edges.md). For clarity the first pair contributes \(-\int_0^\infty e^{-2Yh}\int\bar q(x)q(x+h)dx\,dh=-E/(2Y)+o(1/Y)\) by translation continuity, and each pair costs at most \(E/(2Y)\) in absolute integrals by Young's inequality, after dropping ordering between different pairs. Compare with the Poisson integral of the nonnegative boundary values on the line of height \(y\) at \(iY,\ Y>y\). This lower bound follows from the disk mean inequality and Fatou after conformal mapping. Multiply by \(Y\) and apply Fatou as \(Y\to\infty\), giving (R5). It also bounds the corresponding negative logs of the two column norms. On the other hand
\[
        \int_{\mathbb R} G(u+i y,w)\,du=2\pi\min(y,\Im w)              \tag{R6}
\]
by integrating the log ratio, for instance by differentiation in the vertical distances. Hence any height above \(S\) uses the entire available bound in (R5) for \(V\) in (R2). This will prevent the loss of the signal at scalar projection.

## 3. Two local analytic observations

For a nonzero analytic scalar, column or matrix \(H\), \(\log\|H\|\) with the Euclidean or operator norm is subharmonic, by taking a maximizing scalar contraction at the center. We record the compactness and locality details used below.

**(a) Compactness.** For nonnegative superharmonic functions on \(\mathbb H\), an \(L^1\) bound on each compact gives subsequential convergence in local \(L^1\) to a nonnegative superharmonic function. The same holds on any fixed circles in the interior with the canonical representatives. Indeed the positive measures \(-\Delta u\) have bounded mass on smaller compacts by a smooth cutoff. Localize these measures by a cutoff equal to one on a neighborhood of the compact, take a weak subsequence, and write the functions as the sum of their localized \(-\log|z-w|/(2\pi)\) potentials and harmonic parts. The kernel is continuous in \(w\) into \(L^1\) of area or of any fixed interior circle, by uniform integrability of the log singularity. This gives convergence of the potentials by finite-rank continuous approximation of that kernel on compact sets of \(w\). Harmonic parts have bounded \(L^1\) norms locally, so converge along a subsequence smoothly on smaller compacts. The representations agree also pointwise as superharmonic representatives by limits of small disk means. If a locally bounded-in-\(L^1\) subsequence does not exist, a further subsequence diverges to \(+\infty\) locally uniformly. For the latter alternative, a bounded value at a point bounds the integral on a disk centered there by superharmonicity. A chain of overlapping disks, choosing in each overlap a point of bounded value, propagates such a bound from any compact set to any other. A component identically zero in a sequence of analytic data has negative log \(+\infty\), with the same divergent interpretation.

**(b) Locality on a winning branch.** Suppose \(a,b\) are locally differences of subharmonic functions plus smooth terms, and \(\max(a,b)\) is subharmonic in the distributional sense. At almost every point of \(\{a>b\}\) the absolutely continuous density of \(\Delta a\) is nonnegative. The same is true for \(b\) on its strict region. This requires no regularity of the boundary between the regions.

Here is a proof. Each such function belongs to \(W^{1,3/2}_{\rm loc}\), since the localized log potential of a finite measure has derivative in this space by local integrability of \(1/|z-w|\) to the power \(3/2\). At almost every point the \(L^4\) mean oscillation on disks of radius \(r\) about the **point value** is \(O_z(r)\). Indeed the Sobolev–Poincaré inequality in dimension two applied after rescaling the disk gives this bound about its mean from the bounded local averages of the gradient to power \(3/2\). Telescoping means on dyadic subdisks gives the bound about the Lebesgue value. For \(a(z)-b(z)=\delta>0\), the mean of \((b-a)_+\) on that disk is at most \(\delta^{-3}\) times the mean fourth power of the oscillation of \(a-b\) about its value, hence \(O_z(r^4)\). The disk average of \(a\) minus its value is
\[
                  {r^2\over 8}\,{d\Delta a\over dA}(z)+o_z(r^2)
\]
at almost every point. To see this, the circle average minus the value is \(\int_0^r\Delta a(D(z,s))\,ds/(2\pi s)\) by the circle mean formula for the localized log potentials and harmonic parts. Apply differentiation of measures and integrate over the disk. The submean inequality for the maximum now proves the assertion. A missing branch with value \(-\infty\) is simply omitted.

## 4. Transport of the two columns

Take a subsequence with limits \(p,q_+\) of the two negative column log norms divided by \(L\) at the desired event. These are finite almost everywhere and nonnegative superharmonic by (R5) and §3(a), since the total mass is conserved. Write \(q_+\) for the right potential to distinguish it from the optical field. By the determinant,
\[
                   p+q_+\le V\quad\text{a.e.}                          \tag{R7}
\]
For each rational initial cut \(U\), let \(\mathcal R_U\) be the Lax propagator to our event. With \(\theta=z(X-U)+2z^2T\), the exact identity is
\[
 \mathcal R_U={\cal D}(LX,LT)
     \operatorname{diag}(e^{-iL\theta},e^{iL\theta}){\cal D}(LU,0)^{-1}.
                                                                         \tag{R8}
\]
Here and below the values of \(X,T\) before passing to a limit are those along the chosen sequence. In particular \(\Im\theta=\eta(X-U-vT)\) is harmonic in \(z\).

Apply \(\mathcal R_U\) to the two unit directions of the initial columns. The larger output norm is a lower bound on the matrix norm, and times \(2/\delta_U\) an upper bound, where \(\delta_U\) is the modulus of the determinant of those two unit columns. This follows from the adjugate formula. By (R2), \(-L^{-1}\log\delta_U\to0\) locally in \(L^1\). Consequently the local \(L^1\) limit of \(L^{-1}\log\|\mathcal R_U\|\) is
\[
               \max\{ B_U-p,\ V-B_U-q_+\}.                           \tag{R9}
\]
It is subharmonic by analyticity. No independence or control of the conditioning of the **downstream** columns was used.

Let \(\mu_p=-\Delta p/(2\pi)\) and define \(\mu_{q_+}\) similarly. At almost every \(z\) choose \(U'\) by
\[
                   B_{U'}=(V+p-q_+)/2 .
\]
Whenever \(U<U'\) the first branch wins, so by §3(b) the density of \(\mu_p\) with respect to area is at least \(F_0(U,z)\) there. Whenever \(U>U'\) the second wins, giving density of \(\mu_{q_+}\) at least \(m(z)-F_0(U,z)\). Use the common full measure set for the countably many rational \(U\) and pass to \(U'\) from either side. Thus
\[
       \mu_p\ge F_0(U'(z),z)\,dA,\qquad
       \mu_{q_+}\ge[m(z)-F_0(U'(z),z)]\,dA .                           \tag{R10}
\]
The singular parts are nonnegative by superharmonicity.

A nonnegative superharmonic function dominates the Green potential of its Riesz measure, by positive Green decomposition on an exhaustion as in the proof of (D2) in [delay.md](delay.md). Therefore \(p+q_+\ge Gm=V\), forcing equality in (R7) and both separate potential bounds. We conclude
\[
 p=G[F_0(U'(\cdot),\cdot)],\qquad B_{U'}=p,\qquad q_+=V-p .
\]
This is exactly (R1), with unique solution \(p=P,\ q_+=V-P\). Indeed on \(S\) we have the same positive-Green-energy secant argument as in the kinetic equation, and the first equality determines the extension. The potentials are continuous. This proves the column statements in (R3).

## 5. No exponential loss on the ordinary scalar components

Let \(p_1\) be any subsequential limit of \(-L^{-1}\log|l_1|\) and \(q_2\) one for \(-L^{-1}\log|r_2|\) at the event. These limits exist on further subsequences by (R5), with
\[
         d=p_1-P\ge0,\qquad e=q_2-(V-P)\ge0 .
\]
They are zero almost everywhere above \(S\). In fact Fatou using (R5), conservation of the total mass, and (R2) give for almost every height \(y\)
\[
           \int_\mathbb R(p_1+q_2)(u+i y)\,du\le2\pi\int\eta m\,dA.
\]
The two predicted potentials sum to \(V\), which already attains this bound whenever \(y>\max_S\eta\) by (R6). This also proves the intensity limit in (R3) by the same argument on each side separately. More explicitly, along any subsequence with converging normalized left and right masses, (R5) requires each limiting mass to be at least the corresponding height moment with factor four. Their sum equals that of the lower bounds.

To propagate the vanishing of \(d\) into the patches, apply **the first row** of \(\mathcal R_U\) to the same two unit directions as in §4. Take a limit \(q_1\) for \(-L^{-1}\log|r_1|\) along a further subsequence. This may now be \(+\infty\) locally uniformly. We obtain the subharmonic maximum
\[
                    \max\{B_U-p_1,\ V-B_U-q_1\}.                      \tag{R11}
\]
The exact same squeeze with \(\delta_U\) applies to a row. When \(q_1\to+\infty\), only the first branch survives. Convergence in local \(L^1\) then follows by the uniform integrability of the first branch and an upper bound on the second branch by the initial negative column log and a bounded function. In all cases \(q_1\ge V-P\).

For a point with finite \(q_1\) define \(U_1\) by \(B_{U_1}=(V+p_1-q_1)/2\). Then
\[
       B_{U_1}\le P+d/2=B_{U_*}+d/2 .
\]
By the same strict-branch argument, \(-\Delta p_1/(2\pi)\ge F_0(U_1(z),z)\,dA\). On \(S\) the uniform negative slope bound on \(B_U\) gives
\[
        F_0(U_1,z)\ge F_0(U_*,z)-C d(z).
\]
Indeed only \(U_1<U_*\) needs the bound, and then \(U_*-U_1\le d/(2c\eta)\). Outside \(S\) the density is zero. In the divergent case the first branch always wins, giving the stronger lower bound \(m\,dA\). Thus distributionally
\[
                  (-\Delta+C')d\ge0,\qquad d\ge0 .
\]
This implies \(d=0\) everywhere as a distribution. Convolve with a compact nonnegative smooth mollifier. Each mollification is a smooth nonnegative supersolution on the connected half-plane above the mollification radius and vanishes on a higher open strip. The strong minimum principle gives zero there and we pass to the limit. Applying the same argument to the second row gives \(e=0\). In detail if \(p_2\) is the limiting negative second component log of \(l\), then \(p_2\ge P\), the switch is at \(B_{U_2}=(V+p_2-q_2)/2\ge P-e/2\), and \(m-F_0(U_2,z)\ge m-F_0(U_*,z)-Ce\). The case \(p_2=+\infty\) keeps only the second branch. This proves (R3).

## 6. Ordinary local spectrum at the output

Write \({\cal D}_A,{\cal D}_B\) for the normalized scattering frames at the two cuts at the same time. By (R8) in space and removal of the vacuum factor,
\[
    a_{AB}={ l_1(B) r_2(A)-
              e^{2izL(B-A)} r_1(B) l_2(A)\over a_\infty}.             \tag{R12}
\]
The finite identity holds away from the zeros of the denominator, enough for log integrals. Along a further subsequence all the area log limits just proved hold pointwise almost everywhere. The first term including the division has log divided by \(L\) tending to \(-P_B+P_A\). For the second term use the two column norm bounds. Its upper limit is at most \(-2\eta(B-A)+P_B-P_A\). The first is strictly larger by positivity of \(h_X\) in the kinetic solution. This gives (R4) a.e. on the subsequence. Compactness by (R5) and §3(a) proves the stated convergence, including on fixed circles. Since the possible limit was unique, this is convergence for the full sequence. Apply the distributional Laplacian and positivity of the zero counts to conclude. The normalized **operator norm** of transfer has the same leading log, by using both entire column norms in the upper bound for the matrix norm and the 11 entry for the lower bound.

## 7. Errors at launch without a prescribed power of length

**Corollary.** Start with a draw from the independent launch of [proof.md](proof.md). Restrict the waveform to a record \([-CL,CL]\) with fixed \(C\) strictly beyond the spatial support of the target on either side. Outside this record launch zero. Inside allow *arbitrary* errors \(E_L\) chosen after seeing the whole field, subject to
\[
           \|E_L\|_2\le \epsilon_L\sqrt L,\qquad \epsilon_L\downarrow0.
                                                                         \tag{R13}
\]
On top of that add independent complex errors as in (N2) of [noise.md](noise.md) on this record, with finite second moment of the fixed bin variable and a uniform disk component. The pulse may be constant hold, or a fixed nonnegative smooth bump inside the bin bounded by 1 and of positive integral. Write \(\epsilon=\epsilon_L\) enlarged by a fixed factor if necessary. Bin width \(h\) in physical \(x\) units and field amplitude \(\delta\) can satisfy
\[
          \epsilon^k\le h\le h_0,\qquad
          \epsilon^k\le\delta\le\epsilon\qquad(k\ge1\ \text{fixed}),        \tag{R14}
\]
where \(h_0>0\) is sufficiently small but fixed. In particular a fixed width and \(\delta=\epsilon\) work. Alternatively take *any* deterministic or random errors satisfying (R13), **without** the independent component, provided the full-record scalar eigenvalues divided as a counting measure by \(L\) have vague limit \(m\,dA\) on a neighborhood of \(S\). Then (R3)–(R4) hold in probability for the actual NLS evolution of the corrupted record. For the second option it suffices that the measured full spectrum dominates \(m\,dA\) in the limiting lower-bound sense against nonnegative smooth tests there.

The random-error option requires no measurement hypothesis. It covers e.g. relative RMS errors tending to zero logarithmically at the source, followed by an independent dither at their squared amplitude. It also covers a random uncontrolled source error if (R13) holds with high probability, provided the added component is independent. No growth rate of \(L\) relative to \(1/\epsilon\) is required. The theorem predicts the leading density and intensity of the actual output in the original spatial and spectral coordinates. It does not reconstruct the precise individual transmitted wave, give subleading fluctuation universality, or make a fixed nonzero noise floor harmless as \(L\) grows.

**Proof.** The ideal mass condition on the record follows from [proof.md](proof.md) at launch, since both ends are beyond the target. By Cauchy–Schwarz, (R13) and the expectation bound \(O(\delta^2 L)\) on the additional squared field norm, the perturbed mass has the same normalized limit. With the independent component, take one compact probe box inside \(\mathbb H\) containing \(S\) in its interior, and \(h_0\) small enough for (N3) on that box. The deterministic error satisfies the required \(L^1\) bound by (R13) up to a fixed factor, absorbed in the error parameter or in the constants in (N3). For clarity, such a factor does not affect (N3), since it multiplies the first term of (N9) and the error term in (N6) by a constant and does not change the powers used there. Thus by (N3) and the ideal limit the scalar full-record spectral requirement holds. This is the only place where the independent source errors are needed.

For either option take any subsequential area limit \(V'\) of the negative full log divided by \(L\). Such limits exist along further subsequences by (R5). The spectral requirement gives \(-\Delta V'\ge2\pi m\) distributionally on the box interior or the chosen neighborhood and hence on the whole half-plane by positivity. Thus \(V'\ge V\) by Green decomposition. The difference is nonnegative superharmonic. It vanishes a.e. at heights above the support by Fatou and (R5)–(R6) as in §5. It must vanish everywhere. This gives the second line of (R2) on **all** compacts, even for the fixed choice of \(h_0\).

For an interior rational \(U\) divide the segment \([-CL,LU]\) into blocks as in (N1). The negative log of the left column norm is **at least** the sum of the negative log operator norms of the normalized transfers on these blocks, by submultiplicativity. With probability tending to one the combined perturbation has vanishing relative \(L^1\) norm there. Use (N1), taking any deterministic upper bound on that relative error tending to zero with probability tending to one, and the unperturbed scalar cut limit. After division by \(L\) the sum converges locally in area to \(\Phi_U\). From the right use \([LU,CL]\) and propagate the second column backward. The complementary vacuum normalization times the inverse propagator has the very same operator norm as the forward normalized transfer, since the unnormalized determinant is one. The lower bound tends to \(V-\Phi_U\). At a boundary of the record one column is free. Farther outside the other only contracts as one moves away. These bounds and the conserved determinant give the last line of (R2) on every prescribed compact. They apply simultaneously in the subsequence argument on a countable exhaustion. The theorem proves the corollary.

**An implementable finite-record consequence.** Sample the ideal field on a uniform mesh tending to zero at any rate, and use a constant hold on the bins inside the record. The error has \(L^2\) norm at most the mesh width times \(\|q_x\|_{L^2([-CL,CL])}\), by the fundamental theorem of calculus. In this ensemble the latter norm is \(O_{\Pr}(\sqrt L)\) by the uniform derivative moment bound of [local-law.md](local-law.md), §6. Quantization with absolute step tending to zero and peak clipping at a level tending to infinity also costs \(o_{\Pr}(\sqrt L)\), by the same uniform fourth moment and integration or summation over the samples. Add independent bin dither as above. For example take mesh, quantization step and dither scale \(1/\log(2+L)\), clip at \(\log(2+L)\), and take \(\epsilon=(\log(2+L))^{-1/2}\), \(k=2\). The preceding estimates give (R13) with probability tending to one. This uses \(O(L\log L)\) samples with \(O(\log\log L)\) bits for the undithered codes, plus an independent analog component. The choice of logarithm is only illustrative. The model here is one finite energy record on the line, with the commanded waveform including any transitions counted in (R13) before the final dither. The finite simulations with periodic guards and Fourier filtering use their own explicit models.

## 8. Square-integrable solutions

Here are details to avoid a regularity requirement on the simulated concept of a launch. The following arguments concern the line. For smooth rapidly decreasing data the one-dimensional cubic equation has a global solution smooth and rapidly decreasing on every bounded time interval. For general \(L^2\) data use the continuous extension in \(C_t L^2_x\) on each such interval. We recall a proof of the facts needed here.

On an interval of duration \(d\) the free group \(S(t)=e^{it\partial_x^2}\) has \(L^{4/3}_x\to L^4_x\) bound \(C|t|^{-1/4}\) by interpolation of its explicit kernel and unitarity. Hence the full or time-ordered convolution with \(S(t-s)\) has \(L^{4/3}_{t,x}\to L^4_{t,x}\) bound \(Cd^{1/4}\) by Young's inequality, using the time kernel in \(L^2([-d,d])\). Duality, squaring the dual \(L^2_x\) norm and using the full convolution, gives the free \(L^2_x\to L^4_{t,x}\) bound \(Cd^{1/8}\) and the time-ordered convolution bound \(Cd^{1/8}\) into \(C_tL^2_x\), by restriction to each initial subinterval and density. The cubic Duhamel map contracts on an \(L^4\) ball of radius \(2Cd^{1/8}\|q(0)\|_2\) when \(d^{1/2}\|q(0)\|_2^2\) is sufficiently small, by Hölder. This gives uniqueness, continuity and the same local span for bounded \(L^2\) data. Mass conservation for smooth data follows by integration of the equation. Approximation then gives it for all data and continuation for any finite time.

For persistence of smooth decay one can use the same estimates on \(x^a\partial_x^b q\). Derivatives of the cubic give two undifferentiated factors times the highest unknown and lower products in \(L^{4/3}_{t,x}\). Place the weight on the highest differentiated factor. For fixed \(a+b\), commutation with the free generator gives lower total orders and terms with smaller \(a\), controlled in \(L^1_tL^2_x\) by induction (this source space follows by Minkowski from the free estimates). Absorb the linear term on short intervals by the same smallness, subdividing for each finite collection if needed. These estimates follow first for smooth iterates of the local Duhamel map, since the free group preserves rapidly decreasing functions by Fourier transformation. Induction gives uniform bounds on the iterates for any fixed number of seminorms, and passage to the limit gives the stated spatial bounds. The equation gives the time derivatives. This justifies the Lax argument and the mass calculation for smooth data on finite intervals.

For each fixed \(L\), the column equations at \(\eta>0\) pass continuously to \(L^2\) data. For example, start \(l=e_1\) far to the left and propagate forward. On a tail of \(L^2\) norm \(b\) the correction to \(l_1\) from the constant 1 is bounded by \(\sum_{j\ge1}(b^2/(2\eta))^j\) for \(b\) small, by ordered pairs. The last unpaired factor for \(l_2\) costs at most \(b/(2\sqrt\eta)\) times the corresponding sum starting at \(j=0\), by Cauchy–Schwarz on the exponential. Subsequent propagation is contractive. The same argument holds from the right. For a finite intervening interval use ordinary \(L^1\) continuity of the transfer. This gives locally uniform convergence of the two columns in the spectral half-plane, including along smooth approximation of the data. They are analytic there and neither entire column can vanish at a spectral point, by the tail bounds and finite-interval invertibility. The determinant is conserved by smooth approximation at any two fixed times. Scalar coefficients have the large-\(Y\) limit used in (R5) by the same ordered expansion and are never identically zero. Thus (R5), compactness, and the determinant identity for spatial transfers hold.

One need not define time transfer by differentiating a rough wave. For the finite number of observations in any proposed sequence violating a conclusion, approximate each initial field by a smooth rapidly decreasing one, separately for its \(L\). For that \(L\), the relevant times are finite. The solution, masses and analytic data converge as just shown. The scalar negative logs converge locally in area, also on the fixed circles, by §3(a), (R5) and uniform analytic convergence away from the isolated zeros. Choose accuracy \(1/L\) for the normalized quantities on the first \(\lfloor L\rfloor\) input cuts of an enumeration, a growing compact exhaustion, and at the observations in question. This preserves the hypotheses and the putative failure. The smooth proof excludes it. This completes the extension.


## 9. Equivalent input condition using ordinary cut spectra alone

**Theorem.** For the class in §1, (R2) is equivalent to the total mass condition on its first line and the following condition on ordinary scalar **zeros**, with no norm or full-line measurement. At launch, for every fixed rational \(A<B\), require
\[
      {1\over L}\sum_{a_{AB}(w)=0,\ \Im w>0}\delta_w
                \ \longrightarrow\ [F_0(B)-F_0(A)]\,dA                \tag{R15}
\]
vaguely in the upper half-plane. In fact, at the input a limiting **lower bound** against nonnegative smooth tests on a neighborhood of \(S\) suffices. In the other direction (R4) at \(T=0\) implies (R15). Thus in this regime a measured pattern and the intensity budget already force its later kinetic evolution. The incoming waveform can even have time-dependent phases across its support on the microscopic scale. There is no assumption of stochastic local equilibrium.

**Proof.** By (E4) of [edges.md](edges.md), spectral testing from below with \(4\eta\) times a compact cutoff equal to one near \(S\) gives the lower bound for the mass on each interval in units of \(L\), namely \(4\int\eta[F_0(B)-F_0(A)]\,dA\). Extend to a finite rational partition of a larger interval containing all target positions and the given interval. The total mass limit exhausts the sum of these lower bounds. Thus every such mass converges and the mass outside any rational interval strictly enclosing the target is \(o(L)\). By (R5) every negative normalized scalar cut log has subsequential limits. They dominate \(G[F_0(B)-F_0(A)]\) by the spectral lower bound and superharmonicity, with **superharmonic difference**, as in §7. The mass limit, (R5) and (R6) force equality. Hence all the cut scalar logs converge to their predicted potentials.

First truncate the actual input to \([La,Lb]\) for fixed rational \(a,b\) beyond the support on either side. We prove the last line of (R2) for this truncation. Along any subsequence pass to a further one with simultaneous a.e. convergence of the scalar logs for all rational cuts in the interval, and of
\[
              p_U^{(L)}=-L^{-1}\log\|l(LU,0)\|
\]
at each rational \(U\) to \(p_U\) by (R5). In this paragraph \(l\) is propagated from \(e_1\) at \(La\), so \(l_1(LU,0)=a_{aU}\). In particular \(p_U\le\Phi_U\) and \(p_a=\Phi_a=0\). Fix a probe \(z\) with all these convergences. The functions \(p_U^{(L)}\) are nondecreasing and \(2\eta\)-Lipschitz in \(U\), by the determinant and contractivity of the normalized transfer, or the column equation. Moreover \(0\le\Phi_B-\Phi_A\le\eta(B-A)\).

Suppose \(d_B=\Phi_B-p_B>0\) at a rational \(B\). Choose any rational \(A<B\) with \(\Phi_B-\Phi_A<d_B\). Write \(T_{AB}=e^{izL(B-A)}\Phi_{\rm ZS}(LB,LA)\) for the normalized transfer in space, with 11 entry \(a_{AB}\). The adjugate identity gives
\[
 e^{2izL(B-A)}l_2(LA,0)=
           a_{AB}\,l_2(LB,0)-(T_{AB})_{21}l_1(LB,0).                 \tag{R16}
\]
The limiting negative log divided by \(L\) of \(l_2(LB,0)\) is \(p_B\), by \(d_B>0\). That of the first term on the right is \(p_B+\Phi_B-\Phi_A<\Phi_B\). The second term has lower limit at least \(\Phi_B\) since \(T_{AB}\) is contractive. Consequently
\[
 p_A+2\eta(B-A)\le p_B+\Phi_B-\Phi_A,
 \qquad d_A\ge d_B+2[\eta(B-A)-(\Phi_B-\Phi_A)]\ge d_B .
\]
Take a rational partition from \(a\) to \(B\) of mesh strictly less than \(d_B/\eta\). The argument applies successively backward all the way to \(a\), contradicting \(d_a=0\). This proves \(p_U=\Phi_U\). Apply the same proof from the right with the components interchanged. In the backward direction the normalized transfer is \(\operatorname{adj}T_{AB}\), with 22 entry \(a_{AB}\), determinant \(e^{2izL(B-A)}\) and norm at most one. The argument proves the required right column limit. All of this is for the truncated launch, using only scalar data. Its global determinant is \(a_{ab}\).

Finally remove the truncation. Fix rational \(a_0<b_0\) strictly enclosing the target and choose \(a<a_0,\ b>b_0\) rational, with both extra lengths greater than \(b_0-a_0\). Use a subsequence with the a.e. limits above and with a.e. limits of zero for the negative normalized logs of both true and truncated left columns at \(a_0\) and both right columns at \(b_0\). The zero limits for the true columns follow from the \(o(L)\) tail mass by (R5), since the field farther to the left of \(a_0\), or farther to the right of \(b_0\), has just that mass.

At \(a_0\) the determinant of the two left columns has modulus at most \(e^{-2\eta L(a_0-a)}\), by transfer from \(a\), where each starting column has norm at most one. Project the true column orthogonally onto the truncated one. The error in this representation is bounded by
\[
                \exp[-2\eta L(a_0-a)+o(L)]
\]
by dividing the determinant modulus by the norm of the truncated column. The proportionality factor has modulus \(\exp(o(L))\), since both norms have this order. The same representation holds to the right with this same absolute error bound by contractivity. On the right-hand side of the record do the analogous construction in the opposite direction. For probes under consideration
\[
             V(z)\le\eta(b_0-a_0)
\]
by subcriticality integrated in space. Thus the errors decay faster than the truncated determinant and either column on \([a_0,b_0]\). Taking the determinant there and taking column norms proves (R2) for the true data on the interior, first a.e. along subsequences and then in local \(L^1\) by (R5) and §3(a). Outside, either take a larger inner record containing the prescribed cut or use the vanishing tail and the preceding comparison. This proves the equivalence.

### A direct macroscopic consequence for the launch rule

The ordinary scalar launch conditions of (R15) follow from the main proof at \(T=0\), and the total mass follows from the full-line trace identity and the law of large numbers. The transfer argument therefore gives an alternate route from that preparation to its downstream observation. Its hypothesis purposely tests cuts at **every fixed macroscopic length**. A collection of isolated single-cell tests at one resolution would not by itself verify (R15). Conversely the countability of rational intervals is sufficient. The theorem gives a precise sense in which actual cut spectra are state variables for Euler-scale transport. It addresses the measurement question even for sequences prepared by a different method.


## 10. When spectra alone also determine the intensity budget

**Proved refinement.** One can dispense even with the intensity value as an input if the launch fields have suitable regularity on average. For example assume support on \([-CL,CL]\) and
\[
      \int_{\mathbb R} (|q|^2+|q_x|^2+|q|^4)(x,0)\,dx=O(L).            \tag{R17}
\]
It suffices for the fields to be piecewise \(H^1\) with this bound on unit tiles of the line, meaning the sum of the integrals over all tiles has this bound, with derivatives taken inside the tiles. Suppose (R15) holds stably in the sense of [admissibility.md](admissibility.md), §1, on every rational macroscopic cut. In fact only the spectrum under that section's two small endpoint probes is needed. Then (R2) follows. Alternatively, without any stability hypothesis it suffices to observe (R15) for the **norm measure** \(\mu\) of [delay.md](delay.md) in place of the scalar zeros. This provides a deterministic input test by local spectroscopy with no knowledge of individual poles and no prescribed value of the intensity. Equations (R3)–(R4) concern the ordinary subsequent fields, with the probes removed.

**Step 1.** For a fixed rational macroscopic interval \(I=[LA,LB]\), write \(W_I=-\log\|T_I\|\) with vacuum normalization as in (D1) of [delay.md](delay.md). Then under either hypothesis,
\[
                     W_I/L\longrightarrow G[F_0(B)-F_0(A)]             \tag{R18}
\]
locally in area. Indeed for the scalar-probe hypothesis the small-end argument there in [admissibility.md](admissibility.md) gives, at each fixed probe except with probability tending to zero, \(|a_{\rm pert}|\ge \delta^{5/2}\|T_{\rm middle}\|\), \(-\log\delta=o(L)\). The perturbed scalar is at most \(\|T_{\rm middle}\|\), and the log norms before and after trimming the ends differ by \(o(1)\) by (D3). Thus \(W_I/L\) and the perturbed negative scalar log divided by \(L\) differ by \(o(1)\) in measure on each compact in probability by Fubini. Both families are precompact locally in \(L^1\) by §3(a), (R5) and (R17). This gives the same subsequential limiting Laplacian, with the convergence in probability justified by further subsequences. Hence the norm-measure hypothesis holds.

For this latter hypothesis every subsequential limit of \(W_I/L\) is nonnegative superharmonic with prescribed Riesz measure \([F_0(B)-F_0(A)]dA\). Its nonnegative harmonic remainder after subtracting the potential is bounded above by \((B-A)\eta\), since \(W_I\le |I|\eta\). By odd reflection and harmonic interior estimates the remainder must equal \(c\eta\). Since \(W_I\le-\log|a_I|\), (R5), (R17) and Fatou give a finite horizontal integral at almost every height. Thus \(c=0\), proving (R18).

**Step 2.** The norm instrument has the exact height identity (D2). Thus the limiting normalized total mass is bounded **below** by \(4\int\eta m\,dA\) by testing near the support. To bound it above, use a rational interval \(I\) enclosing the entire launch with padding on both sides. By submultiplicativity
\[
                        W_I(z)\ge\sum_j W_{[j,j+1]}(z)                 \tag{R19}
\]
where the sum is over unit tiles in \(I\). Both partial end tiles have zero field for large \(L\). Call a unit tile good if its \(H^1\) norm is at most \(B\). The number of bad tiles is \(O(L/B^2)\), and the mass on them is \(O(L/B)\) by Cauchy–Schwarz and (R17).

Uniformly on the good tiles and for \(|z-iY|\le1\),
\[
      2Y W_{[j,j+1]}(z)=\int_j^{j+1}|q|^2\,dx+o_B(1)
                            \quad(Y\to\infty).                        \tag{R20}
\]
This is the ordered expansion in (D4) of the delay proof. The good fields translated to \([0,1]\) and extended by zero form a precompact set in \(L^2\), by the uniform bound and \(1/2\)-Hölder modulus on \([0,1]\). Thus translations are uniformly continuous in \(L^2\) on that set, giving the leading pair term uniformly. The endpoint integrals are \(O_B(1/Y)\) by the uniform supremum, and higher terms are uniform by the pair estimate in §2. Bounded variation of the probe from \(iY\) changes neither leading coefficient nor the norm comparison.

Multiply (R19) by \(2Y/L\) and average on the unit disk about \(iY\). For fixed \(Y>1\), (R18) gives convergence of the left side to the corresponding average of \(2Y Gm\). Let \(Y\to\infty\), using \(Y G(z,w)\to 2\Im w\) uniformly on these probe disks and \(w\in S\), and then \(B\to\infty\). Equations (R19)–(R20) and nonnegativity on the discarded tiles give \(\limsup L^{-1}\int|q|^2\le4\int\eta m\,dA\). This proves the budget.

**Step 3.** With sufficiently long fixed macroscopic vacuum padding on both sides, the same comparison used after (C2) in [coherent.md](coherent.md) gives the full-line scalar log in (R2) from (R18). For detail the padded normalized norm is between \(|a_\infty|\) and \(|a_\infty|+3 e^{-2\eta d L}\), where \(d L\) is a lower bound on each length of padding. Take \(2\eta d>Gm\) on the desired compact. Use convergence in measure and compactness by (R5). For left and right columns a norm of a particular unit input cannot exceed the operator norm on the corresponding cut. Thus (R18) gives both lower bounds in the last line of (R2). This proves the refinement.

