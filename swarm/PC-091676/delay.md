# Counting through the real-frequency response

**Status: proof.** A second receiver avoids the extensive shallow-root error of [edges.md](edges.md). It needs no support estimate or empirical height cutoff. The total count is a *real-frequency integral*. There is also a positive spectral measure for this receiver, with exact Green and intensity constraints at every finite length. Its response to arbitrary changes on two end segments has a deterministic bound. The measured ordinary cut eigenvalues in [proof.md](proof.md) remain a separate result.

The use of a log growth exponent and its Laplacian has a precedent in the non-Hermitian Thouless formula, including for random focusing Zakharov–Shabat systems in [Kazakopoulos and Moustakas](https://arxiv.org/pdf/0706.3129), (7) and Appendix A. We use the largest singular value on a **finite cell**, derive the exact total and intensity sum rules below, and quantify its agreement with the prescribed inhomogeneous DOS including its sampling fluctuations.

## 1. A finite instrument

Let \(q\) be any complex square-integrable field on a bounded interval of positive length \(\ell\). Use only this interval, translating it to \([0,\ell]\). Let \(\Phi(x,z)\) be the Zakharov–Shabat fundamental matrix from (8)–(13) of the main proof, starting at identity, i.e.
\[
       \Phi_x=(-iz\sigma_3+R_q)\Phi,\qquad
       T(z)=e^{iz\ell}\Phi(\ell,z).
\]
For real \(u\), both matrices are unitary. For a unitary matrix function \(V(u)\), write \(Q_V=-i V^\dagger\partial_u V\), a Hermitian matrix. The same formula outside of the real line, if needed, uses inverse in place of adjoint. Define
\[
 \begin{split}
        W(z)&=-\log\|T(z)\|_{\rm op},&
        \mu&=-\frac1{2\pi}\Delta W\quad\text{in }\mathbb H,\\
        d(u)&=\lambda_{\min}(Q_T(u))
             =\ell-\|\partial_u\Phi(\ell,u)e_1\|, &
        \mathcal N&=\frac1{2\pi}\int_{\mathbb R}d(u)\,du .
 \end{split}                                                            \tag{D1}
\]
The delay matrix refers to differentiation in the real *scattering parameter*, not an optical group delay at the laser carrier. The count need not be an integer. The finite identities are
\[
 \boxed{\quad
    \mu\ge0,\qquad G\mu=W\le\ell\Im z,\qquad
    \mu(\mathbb H)=\mathcal N<\infty,\qquad
    4\int\eta\,d\mu=\int_0^\ell |q|^2 dx .
       \quad}                                                           \tag{D2}
\]
For example, smooth test sums are obtained directly by integrating \(-W\Delta\psi/(2\pi)\) and circular tests by differencing means of \(-W\). The same data allow all the entries needed for (D1) without global eigenvalues.

**End changes.** If the field is changed arbitrarily on the two end pieces of combined length \(r\), preserving the interior, then
\[
                  |W_{\rm new}(z)-W(z)|\le2r\Im z .                     \tag{D3}
\]
This is a deterministic tolerance for sharp cuts, apodization or lost data, including when the replaced fields are very large. For example the change of a smooth test sum is bounded by \(r\int \eta|\Delta\psi|\,dA/\pi\). It is not a uniform claim for arbitrary errors throughout the cell or for its total unweighted count.

### Proof of the identities

Contractivity of \(T\) upstairs and determinant \(e^{2iz\ell}\) give \(0\le W\le\eta\ell\). Also \(W\) is continuous superharmonic, since the log norm is subharmonic by the submean inequality on a maximizing pair of unit vectors. In multiplying \(T\) by an end propagator of length \(a\) on either side the norm can decrease by a factor at most \(e^{2\eta a}\), using the least singular value. Both versions of \(W\) differ from that of the common interior by an amount between 0 and \(2\eta r\), proving (D3).

At \(z=iY\) with \(Y\to\infty\),
\[
                2Y W(iY)\longrightarrow \int_0^\ell |q|^2 dx.          \tag{D4}
\]
For detail use the ordered expansion about the normalized free transfer \(\operatorname{diag}(1,e^{-2Yx})\). The 11 entry is \(1-\|q\|_2^2/(2Y)+o(1/Y)\) by the argument for (E4) in [edges.md](edges.md). The off-diagonal entries are \(o(Y^{-1/2})\). In each contributing path there is one end factor bounded by \(\int |q(x)| e^{-2Yx}\,dx\) or the reflected one. Both are \(o(Y^{-1/2})\) by Cauchy–Schwarz first near the end on an arbitrarily short interval then away from it. Each remaining pair costs at most \(\|q\|_2^2/(2Y)\) after dropping the ordering between pairs, by the one-sided convolution bound. The 22 entry has the free exponential or two end factors and such pairs, so is \(o(1/Y)\). Squeeze the operator norm between the absolute first entry and the Frobenius norm. This proves (D4).

The positive Riesz measure \(\mu\) gives \(G\mu\le W\), with harmonic remainder. One direct derivation is Green decomposition on disks after mapping the half-plane to the unit disk. On a concentric exhaustion the positive Green potentials increase to the claimed one, and the nonnegative harmonic remainders decrease to a harmonic function, using Harnack on smaller disks. For continuous superharmonic \(W\) the bounded-disk formula follows by interior smoothing or by distributional uniqueness with the harmonic boundary extension. The remainder lies between 0 and \(\ell\Im z\). Extend it oddly across the line by harmonic reflection. The resulting entire harmonic function of at most linear growth is affine by the interior derivative estimates. Hence upstairs it is \(c\eta\), and (D4) forces \(c=0\).

By Fatou in \(Y G\mu(iY)\) and (D4) the height moment is finite. To obtain equality in (D2), average \(Y G(iY,z)\) over \(Y\in[R,2R]\) before letting \(R\to\infty\). At fixed \(z\) this tends to \(2\eta\). The averages are bounded by \(C\eta\) uniformly, since the kernel is maximized at \(\Re z=0\). For \(\eta<R/2\) or \(\eta>4R\) use the elementary log ratio bound at that point. For the remaining heights scale by \(R\), using boundedness of \(\int_1^2|\log|x-a||\,dx\) for \(a\in[1/2,4]\). Dominated convergence and (D4) prove the height identity.

For the total mass, differentiation of the spatial equation at real \(u\) gives
\[
 Q_T=\ell I-\int_0^\ell\Phi(x,u)^\dagger\sigma_3\Phi(x,u)\,dx .
\]
The integral is traceless Hermitian, so its square is a scalar multiple of identity. Its norm therefore equals the norm of its first column, which is \(\|\partial_u\Phi(\ell,u)e_1\|\). In particular \(0\le d(u)\le\ell\). Expanding \(T(u+i y)=T(u)(I-y Q_T(u)+O(y^2))\) yields \(W(u+i y)/y\to d(u)\). The Green representation and Fatou give
\(d(u)\ge\int 2\Im z/|u-z|^2\,d\mu(z)\).
The integral in \(u\) of the right hand side is \(2\pi\mu(\mathbb H)\). Conversely Fatou in \(u\), followed by \(\int_{\mathbb R} G(u+i y,z)\,du=2\pi\min(y,\Im z)\), gives the reverse bound on the integral of \(d\). The last kernel identity follows by differentiating the elementary integral of the log ratio with respect to the two positive distance parameters. This proves equality even as extended nonnegative numbers. In fact
\[
     d(u)\le (Q_T)_{11}=2\int_0^\ell|\Phi_{21}(x,u)|^2 dx .
\]
At each \(x\), \(|\Phi_{21}|^2=1-|a_{0,x}|^2\le -2\log|a_{0,x}|\) by unitarity. Integrate (E4) for the truncated field and then in \(x\) to get
\(\mathcal N\le\int_0^\ell\int_0^x |q|^2\,ds\,dx\le\ell\|q\|_2^2\).
This proves (D2) and, almost everywhere, the exact Poisson projection
\[
              d(u)=\int\frac{2\Im z}{|u-z|^2}\,d\mu(z).                \tag{D5}
\]

## 2. A positive additive comparator inside a finite soliton field

For the exact full-line reflectionless solution (8), at one time and two positions \(A_x<B_x\), write \(D_A,D_B\) for its two dressing matrices and \(\ell=B_x-A_x\). These labels denote physical endpoints. Define
\[
 d_0(u)=(Q_{D_B}-Q_{D_A})_{11},\qquad
    r(u)=e^{2iu\ell}(Q_{D_B})_{12}-(Q_{D_A})_{12}.
\]
Then exactly
\[
 \begin{split}
    d_0(u)&=2\int_{A_x}^{B_x}|D_{21}(x,u)|^2 dx,\\
    d(u)&=\ell-\sqrt{(\ell-d_0(u))^2+|r(u)|^2}\ \le d_0(u).
 \end{split}                                                            \tag{D6}
\]
Indeed \(T=D_B \operatorname{diag}(1,e^{2iu\ell})D_A^{-1}\), so \(Q_T\) is unitarily conjugate to
\[
   \operatorname{diag}(0,2\ell)+
     \operatorname{diag}(1,e^{-2iu\ell})Q_{D_B}
       \operatorname{diag}(1,e^{2iu\ell})-Q_{D_A}.
\]
This gives the second identity by the trace. For the first use the initial input direction \(D_A e_1\) in the integral formula for \(Q_T\) above. At every \(x\) it propagates to \(D(x,u)e_1\) up to a scalar phase. The integrand is \(1-(D^\dagger\sigma_3 D)_{11}=2|D_{21}|^2\). The comparator
\[
        \mathcal N_0=\frac1{2\pi}\int d_0(u)\,du
\]
is therefore nonnegative and exactly additive on intervals. Its full-line integral in position counts the \(N\) poles exactly, by the two limiting diagonal dressing matrices and \(-i\bar\beta_j\partial_u\beta_j=2\eta_j/|u-z_j|^2\). It uses the global solution in the proof. The actual \(\mathcal N\) uses only local data. For arbitrary fields, \(\mathcal N\) is superadditive by the product rule for \(Q\) and the variational principle for its smaller eigenvalue.

## 3. No extensive error from the ends

Use the original smooth strictly subcritical class of the main proof, and **any** growing cell length with bounded Euler coordinates. Let \(\delta_i\) denote the change in the maximizing first-channel indicator between the two cuts at the same time as in (P4) of [readout.md](readout.md). Then
\[
 \begin{split}
      \int\psi\,d\mu &=\sum_i\delta_i\psi(z_i)+O_{\Pr}(1),\\
      \mathcal N&=\sum_i\delta_i+O_{\Pr}(1),\qquad
      \mu(\mathbb H\setminus O)=O_{\Pr}(1)
 \end{split}                                                            \tag{D7}
\]
for every smooth compact or two-circle test, and every fixed open neighborhood \(O\) of the spectral support \(S\). Thus the count has the same leading and second sampling fluctuations as a compact test equal to 1 on the support, with the corresponding scale hypotheses. This includes convergence of \(\mu/\ell\) against bounded continuous tests on the closed half-plane to the prescribed cell-average measure, in probability in the sense of differences. Fixed-width tapers or errors on the ends change the smooth compact and circle sums by \(O(1)\) by (D3). Even \(o(\ell)\) end length preserves the leading limit for those tests.

To prove the first line of (D7), the normalized full transfer is
\[
       T=E_B\operatorname{diag}(B_\delta,e^{2iz\ell}/B_\delta)E_A^{-1},
       \qquad B_\delta=\prod_i\beta_i^{\delta_i} ,
\]
in the notation of the edge proof. At interior probes with gap (P5), the log norm of its diagonal part equals \(-G_{\rm inc}=\log|B_\delta|\). Its difference from the actual log norm is bounded in absolute value by \(\log\|E_A\|+\log\|E_B\|\), since their determinants are 1. By (P1) these have bounded mean at each fixed probe. Integrate and use Markov. On the exceptional set in (P5) use \(0\le W\le\ell\eta\) and the \(O_{\Pr}(\ell)\) integrated \(L^2\) bound on \(G_{\rm inc}\) there, from (P3) and the log kernel bound. This gives a tight \(L^1\) difference in area and angle. The test assertions follow by taking Laplacians or Jensen means.

On the line,
\[
 d_0=\vartheta'(u)+(Q_{E_B}-Q_{E_A})_{11},\qquad
 \vartheta'(u)=\sum_i\delta_i\,\frac{2\eta_i}{|u-z_i|^2}.
\]
Indeed \(D=E\operatorname{diag}(B_+,B_-)\), so the diagonal entries of its delay matrix receive the derivatives of those phases. Each \(Q_E\) is bounded in norm by \(O_{\Pr}(1)/(1+u^2)\) uniformly on the line, by tight analytic convergence of the individual normalized edge matrices there and at infinity as proved in [local-law.md](local-law.md), §§5–6 and [edges.md](edges.md), §3. For moving cuts use subsequences of their bounded parameters. Independence of the two ends is unnecessary here. Integrating (D6) gives \(\mathcal N\le\sum_i\delta_i+O_{\Pr}(1)\). Choose a smooth compact test between 0 and 1, supported inside \(O\) and equal to 1 near \(S\). The first line and positivity give both the matching lower bound and the tight omitted count. This proves (D7).

## 4. A finer comparison at fixed macroscopic endpoints

Let the two ends be fixed distinct macroscopic positions, with \(\Gamma\) and the independent limiting normalized edge matrices \(E_A,E_B\) of [edges.md](edges.md). In this next formula only, the matrices on the right are these limits. Then
\[
     \ell(\mathcal N_0-\mathcal N)
       \ \Longrightarrow\
        \frac1{4\pi}\int_{\mathbb R}
              \frac{|(Q_{E_A})_{12}|^2+|(Q_{E_B})_{12}|^2}{\Gamma(u)}\,du .
                                                                         \tag{D8}
\]
In particular to within \(O_{\Pr}(1/\ell)\) the field-only real count recovers a positive additive number in the actual finite field.

For proof, \(1-\vartheta'/\ell\to\Gamma\) uniformly on the line by (E6), extending to infinity by the bounded support and \(N=O(\ell)\). The continuous gap has positive infimum since \(\Gamma\to1\). By the delay bounds above, \((\ell-d_0)/\ell\) has the same limit. On the event that it is bounded below by a fixed positive constant, rationalize (D6). Thus
\[
 \ell(d_0-d)=
      \frac{|r|^2}{\sqrt{(1-d_0/\ell)^2+|r/\ell|^2}+1-d_0/\ell}.
\]
One can replace the denominator by \(2\Gamma\) with \(o_{\Pr}(1)\) integrated error, since \(|r|\le O_{\Pr}(1)/(1+u^2)\) by the normalized matrix representation. The two terms of \(r\), up to unit phases, are the off-diagonal entries of the two normalized delay matrices. Their relative phase, omitting the sign of subtraction, is \(e^{2iu\ell}B_\delta^{-2}\). Its phase derivative is \(2(\ell-\vartheta')\), bounded below by \(c\ell\) with probability tending to one. On each fixed real compact the second derivative of the phase is \(O(\ell)\), and the first derivatives of the two amplitudes are tight by analytic convergence. Integration by parts removes the cross term on that compact, and the same integrable tail bound controls the rest. Joint convergence of the matrices and their derivatives now proves (D8).

The connection to ordinary scattering is quantitative. On interior spectral tests (D7) agrees with §2 of the edge proof up to tight errors. For a total count the smaller eigenvalue in (D1) removes a sensitivity that can survive division by the entire cell length for the scalar zeros. The statistic in (D1) is a distinct physical measurement and makes no assertion about the disappearance of those actual zeros.


## 5. Two independently checkable finite examples

**Computer-assisted proof.** Use exactly the binary inputs of the two shallow-root stress tests in [edges.md](edges.md), profile A at launch on \([-L/2,L/2]\). These cases were chosen for their shallow-root signal. Counts in the three disks of radius \(49/200\) about \(-1/2+i,i,1/2+i\) refer to the ordinary *cut* eigenvalues. The shallow counts are separate lower bounds on the population outside the disks, from a specified rectangle in the edge proof.

| poles | disk counts | shallow | \(\mathcal N\) from (D1) | \(\mathcal N_0\) from (D6) |
|---:|---:|---:|---:|---:|
| 128 | 14, 14, 5 | 29 | [34.41927, 34.42998] | [34.42997, 34.42998] |
| 512 | 61, 39, 34 | 118 | [135.26917, 135.27072] | [135.27071, 135.27072] |

Here is the verification in [delaycheck.py](code/delaycheck.py). It uses all-pole complex ball arithmetic at the two ends, including the disk proof in [finite-pairs.md](finite-pairs.md). The matrices have the form \(D=M/s\) with \(s(u)=\prod_j(u-\bar z_j)\). Put \(P=\det M=\prod_j(u-z_j)(u-\bar z_j)\) and \(D_* = 2N\). Use
\[
              Q_D=-i(\operatorname{adj}M) M'/P+i(s'/s)I .
\]
The last term cancels in \(d_0\). Each numerator for \(d_0\), \(A=(Q_{D_A})_{12}\), \(B=(Q_{D_B})_{12}\) over \(P\) has degree at most \(D_*-2\), because the common leading matrix \(u^N I\) cancels at degree \(2N-1\). This justifies truncation. The denominator is real and strictly positive for real \(u\), and \(d_0\) is real.

Use the two charts \(-1\le y\le1\) with \(u=y\) and \(u=1/y\). The second chart uses the absolute Jacobian \(1/y^2\). For each rational function times the Jacobian, reverse the numerator to degree \(D_*-2\) and denominator to degree \(D_*\) on the second chart, giving regular values at \(y=0\). Split each chart into 16 equal intervals \(y=c+rt,\ -1\le t\le1\). To bound a ratio of polynomials \(p/q\) on the latter domain, use
\[
          {\cal B}_d p(w)=(1+w)^d p((w-1)/(w+1)).
\]
The code uses two reversals and affine substitutions for this transform. Check strict positivity of every real coefficient of \({\cal B}_d q\), including degree \(d\). A bound for \(|p/q|\) is the maximum ratio of absolute numerator coefficient to denominator coefficient, since \(w\) ranges over \([0,\infty]\). For an upper bound on a real ratio the numerator coefficients can be taken with their signs.

For the integrand of \(\mathcal N_0\) before division by \(2\pi\), choose a degree-nine polynomial \(a(t)\) by approximate Taylor division at zero. The coefficient test with \(d=D_*+9\) bounds \(|p-aq|/q\) by \(\epsilon\). Thus the contribution before division lies in \(2r\sum_{j\ {\rm even}}a_j/(j+1)\ \pm 2r\epsilon\). No accuracy of the trial coefficients is assumed. Also use the coefficient test directly at degree \(D_*\) to bound \(d_0\) times the chart Jacobian from above, and \((|A|+|B|)\) times that Jacobian by \(b\). To return to \(d_0\), multiply the first bound by \(m=1\) or \(m=(|c|+r)^2\) on the two charts, using \(d_0\ge0\). This gives a lower bound \(g>0\) on \(\ell-d_0\) on that interval. The verified lower bounds are at least 65 and 275 for the two cases. From (D6),
\[
  0\le d_0-d\le \frac{(|A|+|B|)^2}{2g}.
\]
Its interval integral including the chart Jacobian is at most \(rm b^2/g\). Summing and dividing by \(2\pi\) encloses the loss without sampling any oscillatory phase. The script checks the saved integer endpoints with denominator \(10^5\).

**Numerical check using only the complex field.** [delay.cpp](code/delay.cpp) differentiates the fourth-order split transfer on the real line. It propagates a unit first input and its derivative, including the free steps at both ends, then uses (D1), dividing by the computed column norm to reduce roundoff drift. The vacuum test and the constant-field test (\(q=0.9,\ell=24\), direct matrix exponential differentiated by a symmetric five-point formula) are in [delay.py](code/delay.py). The maximum discrepancy on 2,049 equally spaced frequencies in \([-12,12]\) in the constant test was 0.00678, 0.000433, 0.0000272 and 0.00000171 or less at 40, 80, 160 and 320 spatial steps per unit.

Use a trapezoid rule on \([-U,U]\) with step \(1/64\), adding \(\int |q|^2 dx/U\) to the integral before the \(2\pi\) division. This is the leading symmetric tail by (11) and \(Q_D=iD_1/u^2+O(u^{-3})\) in (D6). For each fixed cut, \(d_0\) is rational with a Laurent expansion at infinity, \(A,B=O(u^{-2})\), and \(\ell-d_0\to\ell\). The term of order \(u^{-4}\) in \(d_0-d\) is a constant plus a fixed-frequency oscillation, times \(u^{-4}\). The oscillatory tail is \(O(U^{-4})\) by integration by parts. Thus the leading residual of the symmetric correction is a constant times \(U^{-3}\), with remainder \(O(U^{-4})\). Use \((8 I_{12}-I_6)/7\) for corrected estimates \(I_U\) and compare \((8 I_8-I_4)/7\). This expansion motivates a refinement test, without claiming uniformity over fields.

| poles | \(40N\) steps | \(80N\) | \(160N\) | \(320N\) | \(160N\) and frequency step \(1/512\) |
|---:|---:|---:|---:|---:|---:|
| 128 | 34.35503 | 34.42034 | 34.42452 | 34.42479 | 34.42452 |
| 512 | 134.99240 | 135.25219 | 135.26883 | 135.26988 | 135.26884 |

Both finest spatial estimates lie inside the independently certified intervals. The coarsest grid is inadequate for this integral. Grid, cutoff and unitarity details are in [delay_refine.json](results/delay_refine.json).


**Numerical ensemble.** Use the same profile A launch cuts as the full ensemble of the edge test, including both selected cases. Integrate the delay with \(160N\) steps in space and frequency step \(1/64\) as above. The predicted density is \(0.2574348151\). In fact the whole normalized delay curve predicted by (D5),(D7) is \(d_{\rm th}(u)=\sum_j 2\Im z_{c,j}\bar\rho_j/|u-z_{c,j}|^2\) for our three launch disks. Here \(\bar\rho_j\) are the unit-cell populations and \(z_{c,j}\) their centers, by harmonicity of the integrand and radial symmetry. Equivalently use the decomposition preceding (D8) to pass to the normalized delay on fixed compact real intervals, avoiding the kernel singularity at the real line. At fixed macroscopic ends, \(d_0/\ell\) converges to the Poisson projection by the signed-label law and (D6) changes it by \(o_{\Pr}(1)\).

| poles | draws | mean count per length ± SE | curve RMS discrepancy | RMS curve SE | RMS count minus band sum |
|---:|---:|---:|---:|---:|---:|
|128|64|0.25611 ± 0.00234|0.00103|0.00131|0.520|
|512|32|0.25753 ± 0.00184|0.00098|0.00101|0.497|
|2048|8|0.25739 ± 0.00144|0.00041|0.00078|0.501|

The curve discrepancy uses the sample-mean \(d/\ell\) on the frequency grid and \(d_{\rm th}\). The last column uses individual *integrated* counts compared to the three Jensen sums with 128 angles. The largest change of the real count on halving frequency resolution was 0.000103 or less, and on changing the tail extrapolation from (6,12) to (4,8) it was less than 0.00105. These are resolution diagnostics. They do not give certified errors for the ensemble. See [delay_summary.json](results/delay_summary.json).

