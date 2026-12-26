# A log-free upper bound in the plane

**Proved.** With the definitions in the question,
\[
                  W_2(\delta)\le 2^{78}\delta^{4/3}
                         \qquad(0<\delta\le 1/2).                \tag{L1}
\]
The proof retains the two signs in [Part II](planar.md), and all interactions within each sign. To compare two almost opposite directions, I extend the two dispersions from small intervals to the whole transverse momentum line. The extensions are linear plus periodic. They keep distinct velocities even far outside the original intervals. This permits an integrated estimate for the comparison dynamics and avoids summing a fixed loss at every scale.

All results in §§1–8 are **proved**. The letter \(e\) denotes contrast, not the base of the exponential.

## 1. The strip and the desired time-integral bound

Use §§1–2 of Part II with these changes.

* Take \(e=\delta\) and \(t=2^{68}e^{4/3}\). If \(t\ge e\), (1) of [Part I](NOTES.md) suffices, so assume \(t<e\) and hence \(e<2^{-204}\).
* Use the single strip \(D=[-b,b]\) with \(b\) uniform in \([1/4,1/3]\). Write \(P\) for its indicator. Use \(d(p)=\sqrt{1-p^2}\), \(G(p)=(2d(p))^{-1/2}\), \(B=PG V G P\). In (P2) use one interval, so \(B^d=B,\ B^o=0\). Thus \(L\) is the direct sum of the two one-sign operators, the perturbation to \(\widetilde L\) is purely off diagonal and \(H_\sigma=\sigma L_\sigma=z-\sigma d-\sigma e B\).

We keep the notation for the full trace \(\mathcal T\) and the transverse trace \(\tau\) in Part II. We prove the following for all \(T>0\), allowing auxiliary random translations independent of \(b\):
\[
 Y(T)=\int_0^T \exp(is H_+) B\exp(-is H_-)\,ds=Y_2+Y_1,\qquad
 \begin{cases}
 \mathbb E\|Y_2\|_2^2\le 2^{70}T^{3/2},\\
 \mathbb E\|Y_1\|_1\le 2^{76}eT^{3/2}.
 \end{cases}                                                     \tag{L2}
\]
The indices on the right denote the norms of (P4), using \(\tau\). For the other sign order take adjoints. When \(T\le1\), use the whole integral as \(Y_2\), with squared norm at most \(T^2\), since \(B\) is a contraction and \(|D|\le1\).

## 2. Transverse extensions

For \(T\ge1\) first split the entries of \(B\) by \(|2p+u|\), \(p\) the input and \(p'=p+u\) the output. Use the function \(\psi\) of §3 of the main proof, or any smooth cutoff on the nonnegative line, one through 1, zero from 2 on, \(0\le\psi\le1,\ |\psi'|\le4\). Use the bottom cutoff \(\psi(|2p+u|\sqrt T)\), and the successive differences
\[
 m_\phi(p',p)=\psi(|p+p'|/\phi)-\psi(2|p+p'|/\phi),\qquad
 \phi=2^j T^{-1/2},\ j=1,2,\ldots
\]
through the first \(\phi\ge1\). For every \(q=(u,v)\) the bottom has \(p\)-support of length at most \(2/\sqrt T\). Its entire time integral contributes at most \(2T^{3/2}\) in squared \(2\)-norm. Fix a nonbottom band. Thus \(0<\phi\le2\) and the support requires \(\phi/2\le|p+p'|\le2\phi\). Symbols multiplied by these cutoffs remain bounded operators by the Fourier inversion argument of §3 of the main proof.

Let \(h=2^{-24}\phi\), with centers \(\alpha=jh+\theta\) for a uniform shift \(\theta\in[0,h]\). Use the finite list \(|\alpha|\le .4\), and
\[
 \chi_\alpha(p)=\begin{cases}\cos(\pi(p-\alpha)/(2h)),& |p-\alpha|\le h,\\
                         0,&\text{otherwise}.\end{cases}
\]
Then \(J y=(\chi_\alpha P y)_\alpha\) is an isometry from the strip to a direct sum of copies of the full transverse line, by \(\sum_\alpha\chi_\alpha^2=1\) on \(D\). At most two cutoffs are nonzero at any point and \(|\chi_\alpha'|\le2/h\) almost everywhere. We use the same isometry on both signs.

Write \(\beta(w)\) for the even cutoff equal to one on \(|w|\le2\), zero on \(|w|\ge3\), and \(1-10x^3+15x^4-6x^5\) for \(x=|w|-2\in[0,1]\). On \([-4,4]\) put
\[
 k_\alpha(w)=\beta(w)
       \frac{d(\alpha+hw)-d(\alpha)-hw d'(\alpha)}{h^2},
\]
and extend \(k_\alpha\) periodically with period 8. Define on the whole transverse line
\[
 \begin{split}
 d_\alpha(p)&=d(\alpha)+d'(\alpha)(p-\alpha)
                      +h^2 k_\alpha((p-\alpha)/h),\\
 H^0_{\sigma,\alpha}&=z-\sigma d_\alpha(p),\qquad
 H_{\sigma,\alpha}=H^0_{\sigma,\alpha}-\sigma e G(\alpha)^2 V .
 \end{split}                                                     \tag{L3}
\]
The extensions have exactly the original dispersion on \(|p-\alpha|\le2h\). In particular \(J\) intertwines the free groups. In contrast, the perturbed extended generator uses the constant amplitude \(G(\alpha)^2\). All these operators are real diagonal multipliers plus bounded self-adjoint operators on the momentum fibres.

We record the following bounds:
\[
 \|k_\alpha'\|_\infty\le 32,\quad \|k_\alpha''\|_\infty\le128,\quad
 \|\partial_\alpha k_\alpha'\|_\infty\le128,\qquad
 \sum_n n^2|\widehat k_\alpha(n)|\le 2^{14}.                     \tag{L4}
\]
Indeed \(|d''|\le2,\ |d'''|\le4\) on \([-.42,.42]\). The uncut Taylor remainder after division by \(h^2\) on \(|w|\le3\) has size at most 9, first \(w\)-derivative at most 6 and second derivative at most 2. Differentiating in \(\alpha\) gives the corresponding bounds 18 and 12 for the first two quantities. The first three derivatives of \(\beta\) are bounded a.e. by \(2,6,60\), respectively. Thus the third weak derivative of \(k_\alpha\) has norm at most 2048 in normalized \(L^2\), with no jump in the second derivative. Apply Parseval and Cauchy–Schwarz with \(\sum_{n\ne0}n^{-2}\le4\) and frequencies \(2\pi n/8\).

**Trace convention on extensions.** The free conjugates of the constant-amplitude potential are periodic in the input momentum \(p\) with period \(8h\), since the affine part of the dispersion cancels under a common shift. The same is true for the unitaries with the free groups removed. We may use \(\tau_{\rm per}\) integrating the zero-label diagonal over any interval of length \(8h\) in \(p\). It is tracial by the same change of variable as in Part II, using periodicity after shifting, even if the reciprocal lattice has dense transverse projection. We add these traces over \(\alpha\) and take expectation in \(\theta\), denoting the resulting finite trace by \(\tau_{\rm sum}\). Its mass is at most 8. For operators between different copies we also use the full transverse trace, without period normalization, integrating in \(p\in\mathbb R\) and summing the copy indices. All square sums used with this trace will be finite. The cyclic identity for squares follows by nonnegative summation as for (P4). In particular the usual product bound for the trace norm of two square-integrable factors follows by Cauchy–Schwarz with the polar factor. For detail, for \(X,Y\) with finite square sums and \(XY=U|XY|\), the trace of \(U^*XY\) has absolutely summable diagonal by Cauchy–Schwarz on the entries of \(X^*U,Y\). This proves the bound also for the infinite transverse space. We always indicate explicitly when using \(\tau_{\rm sum}\).

## 3. Time integrals of the free conjugates

Here and in §4 fix one sign \(\sigma\). Let \(B_I\) denote the time integral on an interval \(I\) of the free conjugate of the potential. This means \(B\) conjugated by \(\exp(is(z-\sigma d))\) on \(D\), or \(G(\alpha)^2 V\) by \(\exp(isH^0_{\sigma,\alpha})\) on a whole-line extension. In the first case use the expected strip trace and in the second use \(\tau_{\rm sum}\). We claim in either case, with these traces included in the norms, that
\[
             \|[B_I,B_K]\|_1\le 2^{40} S^{3/2}                  \tag{L5}
\]
for \(I,K\) inside an interval of length \(S\ge1\). By free conjugation suppose this interval is \([0,S]\). As in (P10) it suffices first to use trigonometric polynomials, by convergence in square sum under bounded Fejér approximation.

For each transfer \(q=(u,v)\), let \(Q_0=1/S\), and group \(|u|\le Q_0\), then \(Q/2<|u|\le Q\) for \(Q=2^j/S\) ending at the first \(Q\ge1\). Treat larger \(|u|\) separately. Use masses \(\nu_Q=(\sum_{\rm group}|V_q|^2)^{1/2}\). Write \(X_Q\) for the group of an integrated potential. On the extensions its entry equals
\[
 G(\alpha)^2 V_q \int_I\exp(is\Delta)\,ds,\quad
 \Delta=v-\sigma(d_\alpha(p+u)-d_\alpha(p)).
\]
For the expected sum trace use
\(\mathbb E_\theta\sum_\alpha\int_{\alpha-4h}^{\alpha+4h} dp
 =\int_{-.4}^{.4} d\alpha\int_{-4}^4 dw\)
in the sense of integration with \(p=\alpha+hw\). At fixed \(w\), the derivative of \(\Delta\) in \(\alpha\) has absolute value at least \(|u|/2\) for \(u\ne0\), since its linear part has derivative of magnitude \(|u d''(\alpha)|\) and (L4) bounds the correction by \(128h|u|\). Thus, using \(\min(S,2/|\Delta|)\) for the time integral,
\[
 \|X_Q\|_2\le 2^6\sqrt{S/Q}\,\nu_Q,\qquad
 \|\partial_p X_Q\|_2\le 2^{14}SQ\sqrt{S/Q}\,\nu_Q .              \tag{L6}
\]
The derivative acts on the entry at fixed label. Indeed \(|\partial_p\Delta|\le128|u|\) by (L4), and the integral with an extra \(s\) is bounded by \(\min(S^2, 2S/|\Delta|)\) by integration by parts. For \(Q=Q_0\) the length bound alone suffices. For the strip the first estimate holds directly by the real-variable proof of (P11), and the second holds for the differentiated formula on the larger disk, without differentiating the edges. For either case the total square sum of the transfers above the last group is at most \(2^{12} S\), by the same slope bound. Their commutators with all other groups together cost at most \(2^{12}S^{3/2}\) in trace norm, since the entire integrated potential has \(2\)-norm at most \(\sqrt8 S\) (or use its entry bound). This includes the commutator of the two high parts.

For the extensions we next bound the commutator on groups \(Q,R\) by
\[
 2^{30} \frac{S}{\sqrt{QR}} \min(1,SQR)\,\nu_Q\nu_R.             \tag{L7}
\]
One bound follows from (P4), (L6). For the other, write the entry difference as in Part II §4.2:
\([a(p+u')-a(p)]b(p)-[b(p+u)-b(p)]a(p)\).
For clarity the entry \(a\) has transfer \(u\) in the first group, \(b\) has transfer \(u'\) in the second. Expand in \(x\in[-2,2]\), periodically with period 4, the function
\[
 \gamma(x)\big(a(y)-a(y-Rx)\big),\qquad
 \gamma(x)=\min(1,2-|x|).
\]
Assemble the \(n\)-th coefficients entrywise into \(A_n(y)\). Then
\[
 \sum_n\|A_n\|_2\le32 R\|\partial_p X_Q\|_2.
\]
Indeed the difference has \(2\)-norm at most \(2R\|\partial_p X_Q\|_2\) by translation in the period. The derivative of the displayed function has \(2\)-norm at most \(3R\|\partial_p X_Q\|_2\). Use Parseval in \(x\) on both and Cauchy–Schwarz with \(\sum_n(1+n^2)^{-1}\le5\). The series converges to the continuous entry formula, e.g. by absolute convergence for each scalar entry from the same estimate. Evaluate at \(y=p+u'\), \(x=u'/R\). The first product difference is a sum of ordinary operator products of \(A_n\) with the \(R\)-group multiplied entrywise by \(\exp(i\pi n u'/(2R))\), leaving its \(2\)-norm unchanged. Apply (P4), then repeat with the reversed order. This proves (L7). The argument uses translation in the whole period and hence incurs no cost from differentiating a sharp projection.

For the actual strip, the proof of (P12) yields (L7) for the full commutator on the larger disk compressed to \(D\). More explicitly, for \(SQR<1/128\) its bound is \(25600 (S/\sqrt{QR}) SQR\,\nu_Q\nu_R\), and otherwise use \(200 S/\sqrt{QR}\) and enlarge the constant. The difference from the commutator of the compressed operators has, at the intermediate momentum, distance at most \(\min(Q,R)\) from a random endpoint of \(D\). As in Part II §4.3 the expected trace norm is thus at most
\(2^{20} S\sqrt{\min(Q,R)/\max(Q,R)}\,\nu_Q\nu_R\), using density 12 for each endpoint.

To sum (L7) divide by \(S^{3/2}\). The remaining numerical kernel in the dyadic indices \(i,j\), before the prefactor and masses, is \(2^{-|i+j-\log_2 S|/2}\). Its row and column sums are at most 8, as are those of the boundary kernel \(2^{-|i-j|/2}\). Thus \(2\nu_Q\nu_R\le\nu_Q^2+\nu_R^2\) gives (L5) without a logarithm.

## 4. Intertwining the two evolutions

Use the interaction representation of Part II §5, writing \(U_I\) for the exact strip unitary with free group removed and \(\mathcal U_I\) for the corresponding direct sum of extension unitaries. For either one the comparison with the exponential \(Z_I=\exp(i\sigma e B_I)\) gives
\[
             \|U_I-Z_I\|_2^2\le 2^{44}e^2 S^{3/2},
                          \qquad |I|=S>0,                        \tag{L8}
\]
with the relevant averaged trace, and likewise on the extensions. To verify this, apply the first recursion in Part II §5 with (L5). The split costs \(2^{39}e^2 S^{3/2}\) in trace norm and the sum down to unit length is bounded by the geometric factor \(\sum_{j\ge0}2^{-j/2}<4\). Short intervals cost at most \(8e^2 S^2\) directly. The squared norm costs at most twice the trace norm by unitarity.

We claim that in the actual rectangular transverse norm (all copies, integrating over the strip on the input),
\[
 \big(\mathbb E\|\mathcal U_I J-J U_I\|_2^2\big)^{1/2}
      \le 2^{28} e\big(S^{3/4}+\sqrt{S/\phi}+\phi S\big).
                                                                    \tag{L9}
\]
Indeed (L8) bounds the two errors when we replace the unitaries by their corresponding exponentials. On the left of \(J\), each cutoff in the input selects only a subinterval of a full period, so the sum is bounded by the per-period estimate. On the right use the isometry. For the two exponentials the required norm is bounded by \(e\|\mathcal B_I J-J B_I\|_2\), where \(\mathcal B_I\) is the direct sum of the extended free integrals, by differentiating the product of exponentials on the two sides of \(J\). The free intertwining allows a common shift of the time interval to zero. We check that
\[
 \mathbb E\|\mathcal B_I J-J B_I\|_2^2
          \le 2^{22}(S/h+h^2 S^2).
\]
For \(S\le1\) use the total integrated entry bounds. For \(S\ge1\) the transfers \(|u|>h\) on either side cost in squared norm at most \(2^{14}S/h\) each by integrating the same slope estimates as in (L6) directly, without grouping. For \(|u|\le h\), every nonzero input-output pair in a summand has \(|p-\alpha|,|p'-\alpha|\le2h\). Thus the kinetic time factors are identical. If both points are in \(D\), the amplitude difference, apart from \(V_q\), is
\[
 G(\alpha)^2\chi_\alpha(p)
       -\chi_\alpha(p')G(p')G(p).
\]
Its squared sum in \(\alpha\) is at most \(256(h^2+u^2/h^2)\), by the bounded derivatives of \(G\), the supports and Lipschitz bounds of the windows. Use the trivial time bound for the first term and the integrated squared bound \(8S/|u|\) in \(p\) for the second, by the monotonicity of the free detuning. When \(u=0\) the second term vanishes. For output outside \(D\) the crossing probability is at most \(24|u|\), sufficient with the same integrated bound. This proves the claim and hence (L9). The term \(h^2 S^2\) permits use of the constant \(G(\alpha)^2\) even for extremely slow modes.

## 5. An integrated estimate for the extended signals

Define a matrix \(X\) from the minus copies to the plus copies, on the full transverse lines, by
\[
 X_{\alpha\lambda,q}(p)=
  \chi_\alpha(p')\chi_\lambda(p)\,
  m_\phi(p',p)G(p')G(p)V_q,\qquad p'=p+u .
\]
There is no strip indicator in this formula. The factors \(G\) are used only where the windows are supported. It gives a bounded operator by the cutoff argument in §2. The compression \(J^* X J\) is exactly the current band of \(B\). In full transverse square norm we have
\[
 \|X\|_2^2\le 2\phi,\qquad
 \|X\|_2^2+h^2\|\partial_p X\|_2^2\le2^{16}\phi .                  \tag{L10}
\]
Indeed the \(p\)-length for a fixed \(q\) is at most \(2\phi\), the squared windows sum to at most one on each side, and at most four pairs are nonzero at each point. Differentiate the entry formula with \(q\) fixed. The derivative of the band cutoff in \(p\) costs at most \(24/\phi\), the window derivatives at most \(2/h\) and \(|G'|\le1\) on the supports.

Let \(\mathcal H_\sigma\) be the direct sum of \(H_{\sigma,\alpha}\). We show
\[
 \left\|\int_0^S \exp(is\mathcal H_+) X\exp(-is\mathcal H_-)\,ds\right\|_2^2
       \le 2^{48}\min(S^2\phi,S/\phi).                            \tag{L11}
\]
The first bound follows from (L10). For the other, take one copy pair. By the kernel calculation (P7) the integral is the integral of \(\exp(is\mathcal D)\) applied to the kernel. In this case the kernel generator is
\[
 \mathcal D= c p+K_q+V_{\rm op}+E_q(p),\qquad
 c=-d'(\alpha)-d'(\lambda),                                      \tag{L12}
\]
where \(K_q\) is real and independent of \(p\) (including the affine terms in \(u,v\)), \(V_{\rm op}\) is the bounded sum of the two potential multiplications in (P7), and \(E_q\) is the sum of the two periodic corrections with a minus sign. The potentials are constant multiples of \(V\) on the full line. Hence the left multiplication is convolution on the transfer labels, and the right multiplication combines label translation with translation in \(p\). In particular both commute with common translations of the kernel variable \(p\). Boundedness on the square-sum space follows from the ideal inequality, initially on finite-label kernels of bounded \(p\)-support and then by density. The group identity used in (P7) also holds here in the full transverse square-sum space since free conjugation is multiplication by phases, and each term in the bounded-perturbation expansion converges in square norm with the exponential-series estimate of (P7). For example one can test the operator expansion first between coordinate labels and against functions on bounded \(p\)-sets, where square-norm convergence implies convergence of these tests. This identifies the two expansions without requiring finite total transverse trace.

On a nonzero pair \(|\alpha+\lambda|\ge\phi/2-2h\), so \(|c|\ge\phi/4\) by the oddness and slope of \(-d'\). Use the unitary Fourier transform in \(p\) with dual variable \(x\). The bounded multiplier
\[
 M=-\operatorname{sgn}(c)\arctan(hx),\qquad F_h=(1+h^2x^2)^{-1}
\]
satisfies the form inequality
\[
                   i[\mathcal D,M]\ge(\phi h/8) F_h .           \tag{L13}
\]
Here \(p=i\partial_x\), so the linear term gives \(|c|h F_h\), while \(K_q,V_{\rm op}\) commute with \(M\). For the remaining terms a Fourier coefficient of index \(n\) in the periodic variable shifts \(hx\) by \(2\pi n/8\), up to sign, and may have a phase depending on \(q\). For real \(a,b\),
\[
 \sqrt{1+a^2}\sqrt{1+b^2}|\arctan a-\arctan b|\le\pi(1+(a-b)^2).
\]
If \(ab\ge-1\) the angle is at most \(\pi/2\) and one can bound it by \(\pi/2\) times its absolute sine. Otherwise \(a,b\) have opposite signs with \(|ab|>1\), and \(\sqrt{(1+a^2)(1+b^2)}\le1+(a-b)^2\). It follows by the triangle inequality and (L4), ignoring the commuting zero coefficient, that
\[
 \|F_h^{-1/2}[E,M] F_h^{-1/2}\|\le2^{18} h^2.
\]
This notation means the bounded extension of the weighted form, obtained by summing the norm bounds for individual shifts. Since \(h=2^{-24}\phi\), (L13) follows. The commutator also makes sense on the full domain because finite-label smooth compactly supported functions in \(p\) are a core for the diagonal \(cp+K_q\) by truncation and smoothing. On these the multiplier with bounded derivative preserves the domain and the computed commutator is bounded. Approximation in graph norm and the bounded perturbations in (L12) give the assertion on \(D(\mathcal D)\).

Differentiate \(\langle\exp(-is\mathcal D)Z,M\exp(-is\mathcal D)Z\rangle\) first for domain vectors, then use density. By (L13) and \(\|M\|\le\pi/2\),
\[
 \int_0^S\|F_h^{1/2}\exp(-is\mathcal D)Z\|_2^2\,ds
              \le (8\pi/(\phi h))\|Z\|_2^2 .
\]
Pairing the time integral with an arbitrary \(Z\), Cauchy–Schwarz now bounds the squared norm in (L11) by
\[
 (8\pi S/(\phi h))\big(\|X\|_2^2+h^2\|\partial_p X\|_2^2\big),
\]
where Parseval is used and the copy pairs have been summed in squares. This proves (L11).

## 6. Summing the comparisons

In this section write \(Y_I\) for the interaction-representation integral of the band \(J^*XJ\) on the original strip and \(\mathcal Y_I\) for the corresponding integral of \(X\) on the extensions. Precisely, use (S14) in the main proof with the given free generators and the respective interaction unitaries. For intervals starting at zero these are the time integrals with the full generators. For other intervals both are conjugated at the initial time by their free groups. Thus (L11) also applies to \(\mathcal Y_I\).

For a split into consecutive halves \(I_1,I_2\) we have \(Y_I=Y_{I_1}+U_{+,I_1}^* Y_{I_2} U_{-,I_1}\) and the analogous identity with calligraphic letters. Therefore the mean trace norm of \(Y_I-J^*\mathcal Y_I J\) costs at most the sum of both child errors plus
\[
 \mathbb E\left[
   \sum_{\sigma=\pm1}\|\mathcal U_{\sigma,I_1}J-J U_{\sigma,I_1}\|_2
                  \|\mathcal Y_{I_2}\|_2\right]
 \le 2^{54} e
       \big(S^{3/4}+\sqrt{S/\phi}+\phi S\big)
              \min(S\sqrt\phi,\sqrt{S/\phi}),                    \tag{L14}
\]
where \(S=|I|\). This follows by changing the two end factors successively and applying (P4), (L9), (L11). One may iterate down to arbitrarily short intervals. For each fixed \(\phi\), the end errors tend to zero in total. Indeed the free integrands agree under compression at each time by exact intertwining. On intervals of length \(s\le1\) the interaction unitaries differ from identity by at most \(es\), so the error in square norm is at most \(4es^2\|X\|_2\), and compression to the strip gives the trace norm bound by (P4) since its trace is at most one.

We include the power summation. At length \(S=T 2^{-k}\) there are \(T/S\) intervals. For \(S\le\phi^{-2}\), after multiplying the expression in (L14) apart from \(2^{54}e\) by \(T/S\), it is bounded by
\[
 T(\sqrt\phi S^{3/4}+\sqrt S+\phi^{3/2}S).
\]
The sum over these lengths is at most \(16 T(1/\phi+1/\sqrt\phi)\). For larger \(S\) the bound is
\[
 T(S^{1/4}/\sqrt\phi+1/\phi+\sqrt{\phi S}).
\]
The corresponding sum is at most
\(T(8T^{1/4}/\sqrt\phi+(1+\log_2(T\phi^2))/\phi+4\sqrt{\phi T})\).
Sum in \(\phi=2^j/\sqrt T\) up to 2. Using \(\sum_{j\ge1}2^{-j/2}<3,\ \sum_{j\ge1}(1+2j)2^{-j}=5\), and \(\sum_\phi\sqrt\phi<5\), the total is below \(512 T^{3/2}\). Thus all the trace errors go into \(Y_1\) of (L2). The compressed extended integrals go into \(Y_2\), along with the bottom band. The triangle inequality in mean square and (L11) cost at most
\[
 \sqrt2\,T^{3/4}+2^{24}\sum_\phi\sqrt{T/\phi}\le2^{27}T^{3/4}
\]
in root mean square. This proves (L2), with room in both constants.

## 7. Counting and transferring to the plane

Use the dyadic windows of Part II §7 with \(D_t=|L|+t\). For an opposite-sign pair of window widths \(a,b\) take \(A'=\max(a,b)\) and \(T=1/(4A')\). The inverse-short-average argument of Part II §6, now on the two sides with \(H_+,H_-\), gives a splitting of the corresponding block of the weighted perturbation \(K\). Using (P6) and the two bounds in (L2), the squared \(\mathcal T,2\) cost and the \(\mathcal T,1\) cost in expectation are at most
\[
 \frac{4e^2}{ab}\cdot4\cdot 2\min(a,b)\cdot 2^{70} T^{-1/2}
      \le 2^{76} e^2/\sqrt{A'},\qquad
 \frac{2e}{\sqrt{ab}}\cdot 2\cdot 2\sqrt{ab}\cdot2^{76}e\sqrt T
      \le 2^{79} e^2/\sqrt{A'} .
\]
The norm of the high tail is at most \(2e/\sqrt t\le1/32\). The sum of \(1/\sqrt{A'}\) over ordered windows for one choice of signs is at most \(32/\sqrt t\), since \(\sum_{j\ge0}(2j+1)2^{-j/2}<32\). Square costs add over orthogonal blocks. Summing over both sign orders, then using the two singular cutoffs \(1/32\) as for (P16), gives expected integrated singular count above \(1/8\) at most
\[
                     2^{96} e^2/\sqrt t\le t/32 .
\]
The last inequality follows from \(t^{3/2}=2^{102}e^2\). Now (P17) gives (P3), since \(|D|\ge1/2\).

Apply §§8–9 of Part II. The endpoints here have density 12, at most 16 as required in (P20), and \(D\) is centered, so the term \(+r\) in the crossing probability may be dropped. All other bounds there use \(t\le e\), \(t^{3/2}\ge2^{13} e^2\) and the same strip geometry. Hence \(g\le2^8 t\) and \(w\le2^{10}t\), proving (L1).

## 8. Scope of the conclusion

The estimate concerns every gap in the original scalar problem. It uses no hypothesis on the Fourier distribution of the potential and has no hidden dependence on cell geometry. Together with Part II this gives the minimum of its logarithmic estimate with a smaller prefactor and the log-free one.

**Numerical.** The additional script check_planar_sharp.py and its text output test the extension, the center and momentum derivatives, Fourier-coefficient bounds and product exchange, positive commutator, a free integrated estimate, the rectangular splitting of the time integrals, and the geometric sums. The numerical tests in NOTES.md, the main proof and Part II cover the common steps. The use of elementary Fourier calculus in one more variable is the same as in Part I.

**Heuristic / limitation.** This reaches the proposed planar exponent from above. A construction attaining the same exponent would be needed to identify the order of the supremum.
