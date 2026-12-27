# A necessary period area for gaps of optimal order

**Proved.** To open a gap of order \(\delta^{4/3}\), either polarization requires cell area at least of order \(\delta^{-2}\) in squared midgap wavelengths. We prove this uniformly in lattice shape. We use the tilted strips of [directional.md](directional.md) and a time filter related to the supplied `wg2-upper/index_2d.md` §3. The new part is to retain the slowly varying harmonics in affine approximations, remove them by exact scalar phases, and bound how far those phases move the transverse momentum. The result here concerns gaps above a width threshold. The seed's (Ls1), a smaller power with logarithms, concerns **any** planar scalar gap. A scalar result with the same area exponent as (A1) is claimed in the supplied `wg3-lower2d/complexity.md` by a different limiting argument. We give an independent proof for both polarizations, with explicit constants. We assume no index estimates.

## 1. Result and coordinates (proved)

**Theorem A.** Let \(w\) be the relative width of a gap for TE, TM or their union. Put
\[
 \epsilon=\frac{\delta}{2+\delta},\quad a=1+\frac{\delta}{2},\quad
 0<\lambda_*\le1,\quad k=\frac{2^{1000}}{\lambda_*},\quad K=k^{64}.
\]
Suppose \(w\ge\lambda_*\epsilon^{4/3}\), and \(0<\epsilon\le k^{-100000}\).
Then for **any** period lattice, with cell area \(A_{\rm phys}\) before normalization,
\[
       \frac{A_{\rm phys}\lambda_{\rm mid}}{(2\pi)^2}
                           \ \ge\ \frac{K^{-50}}{a}\,\epsilon^{-2}.
                                                                    \tag{A1}
\]
In the normalization of [NOTES.md](NOTES.md) §2 with \(\lambda_0=\lambda_{\rm mid}\), write \(\mathcal A=a A_{\rm phys}\lambda_{\rm mid}/(2\pi)^2\). Thus the reciprocal lattice \(\Gamma\) in those coordinates has covolume \(1/\mathcal A\).

**Open.** The sufficient area in [Theorem W](warped.md) is \(O(\delta^{-(8-4\beta)/3})\), \(\beta=10^{-400}\). A power gap from (A1) remains. The latter assumes (A3).

Suppose, to the contrary, that \(\mathcal A<K^{-50}\epsilon^{-2}\).
Use coordinates \(q=(u,v)\) in which a shortest nonzero vector is \((0,\rho)\). It is primitive and can be completed to a basis by the Euclidean algorithm on its integer coordinates in any initial basis. Subtracting a nearest integer multiple of it from the other generator, and choosing signs, gives
\[
  \Gamma=\mathbb Z(0,\rho)+\mathbb Z(\Delta,\theta),\quad
  \Delta\rho=1/\mathcal A,\quad |\theta|\le\rho/2,\quad
  \Delta\ge\sqrt{3}\,\rho/2,\quad \Delta\ge .9/\sqrt{\mathcal A}.
                                                                    \tag{A2}
\]
The penultimate bound follows by minimality of \(\rho\).

Use the notation and proof of Theorem D in directional.md with just \(p_i=.2,\ r=.01\), in these coordinates. In particular \(b\) is uniform on \([.01,.02]\), the sign strips are \(|p-\sigma p_i|\le b\) and \(H_\sigma=z-\sigma d-\sigma\epsilon P_\sigma G V G P_\sigma\), with \(d=\sqrt{1-p^2},\ G=(2d)^{-1/2}\). We write \(K_{\rm strip}\) for the weighted interaction called \(K\) there. By (D5),
\[
   n=\mathbb E_b\mathcal T\big({\bf1}_{(1/8,\infty)}(|K_{\rm strip}|)\big)
                 \ge .01 t,\qquad t=2^{-14}\lambda_*\epsilon^{4/3}.
                                                                    \tag{A3}
\]
We will show \(n<.01t\). The tilted intervals are important. Backscattering now requires a nonzero transverse transfer. This permits a count uniform even for very thin cells.

## 2. Which contributions can have the required count? (proved)

We use the transverse norms \(\|\cdot\|_1,\|\cdot\|_2\) of [strip.md](strip.md) §1. Use the spectral windows of directional.md §6 with widths \(a',c'\) starting at \(t\) and doubling through the first width at least 1. Put \(M=\max(a',c')\), \(T=1/(4M)\), \(\ell=\log_2(2/\epsilon)\). In these estimates, **cost** means an upper bound on the contribution to \(n\), as follows. Use the same split of the weighted block into a part measured by its expected squared full 2-norm and one measured by its expected full 1-norm. Sum these two bounds and multiply by \(2^{10}\), allowing both singular cutoffs at \(1/32\), as in the proof of (U4). Parts within the same block measured in 1-norm can always be added. There will be only one part measured in squared 2-norm per block. The omitted remainder past the spectral list has norm at most \(2\epsilon/\sqrt t\le1/32\).

For \(M\ge k^{16}t\), use (D11) and the cost calculation of directional.md §6 with \(m_i,a_i\le1\). The total cost is at most
\[
   2^{154}\frac{\epsilon^2}{\sqrt t}(1+\log_2 k)k^{-8}
                      +2^{200}\epsilon^{3/2}\ell^3 .              \tag{A4}
\]
Indeed \(\sum 1/\sqrt M\) over these ordered windows with both signs costs at most \(2^{14}(1+\log_2 k)k^{-8}/\sqrt t\) by summing \(2(2j+1)2^{-j/2}\) from \(j=\lceil16\log_2 k\rceil\). The second term covers \(T<1/\epsilon\) as in (D6).

For \(M<k^{16}t\), \(T\ge1/\epsilon\) and there are at most \(2(1+16\log_2 k)^2\) blocks. Put
\[
         F=K\epsilon^{2/3},\qquad h=\sqrt K\,\epsilon^{2/3},
                       \qquad S=F^{-2}.                          \tag{A5}
\]
In \(B_{+-}=P_+GVGP_-\) use the first angular cutoff \(X\) given by
\[
             X_q(p)=(B_{+-})_q(p)\psi(|p+p'|/F),\qquad p'=p+u,
\]
with \(\psi\) from strip.md §3. For each transfer the length is at most \(2F\), so \(\|X\|_2\le\sqrt{2F}\). This matrix is bounded by the Fourier series argument there.

For the remaining angles use the differences of cutoffs at \(\phi=2^j F,\ j\ge1\), through the first \(\phi\ge4r\). Use (D13)–(D16) on each band with all transfers and \(\nu_i=1\). Indeed those estimates for a nonbottom band use just the cutoff and slope bounds there, \(2\le R_0=\phi\sqrt T,\ \phi\le8r\). In this application \(R_0\ge k^{56}\) and we use the respective window sizes in (D13) for these bands only. The sum of the corresponding bounds in directional.md §5.3 is at most
\[
                2^{36}T^{3/4} k^{-14},\qquad
                2^{106}\epsilon T^{3/2} k^{-14}
\]
for the root mean squared 2-norm and mean 1-norm of the two time-integral parts, respectively, by \(\sum_{j\ge0}2^{-j/4}<8\). By the block calculation of directional.md §6 this costs at most
\[
                     2^{150}\epsilon^2 k^{-14}/\sqrt M            \tag{A6}
\]
per block. Adjoint blocks have identical estimates.

For \(X\) we need only a trace-norm estimate. Put
\[
  Z=\int_{\mathbb R}\chi(s)e^{isS H_+} X e^{-isS H_-}\,ds,\qquad
  \chi(s)=\frac{\sin(8s)}{\pi s}\left(\frac{\sin s}{s}\right)^5 .
                                                                    \tag{A7}
\]
In particular \(|\chi(s)|\le3\min(1,|s|^{-6})\), and \(\int|\chi(s)|(1+|s|^2)\,ds\le32\). The function \(\int\chi(s)e^{isx}\,ds\) is the convolution of \({\bf1}_{[-8,8]}\) with five copies of \({\bf1}_{[-1,1]}/2\). This follows for example by inserting a factor \(e^{-\eta^2s^2/2}\), writing the sines divided by \(s\) as interval integrals and evaluating the Gaussian. The Gaussian of mass one and standard deviation \(\eta\) convolved with the continuous result tends to it as \(\eta\downarrow0\). Thus the function is between zero and one, equals one on \([-3,3]\), and vanishes beyond \([-13,13]\).

On the two spectral windows the block of \(Z\) agrees exactly with that of \(X\), by testing on the eigenvectors on the two sides since \(2MS\le2\). Also \(Z\) is independent of the common base axial coordinate. Consequently (U2) and the weight bound \(2\epsilon/\sqrt{a'c'}\) give cost at most \(2^{12}\epsilon\mathbb E_b\|Z\|_1\). We prove in §§3–6 that
\[
                    \mathbb E_b\|Z\|_1 \le 2^{90}K^{-1}\sqrt F .
                                                                    \tag{A8}
\]
This gives at most \(2^{102}K^{-1/2}\epsilon^{4/3}\) per block. Combining this bound and (A6) times the number of small blocks with (A4) contradicts (A3). For example \(\epsilon^2/\sqrt t=2^7\lambda_*^{-1/2}\epsilon^{4/3}\), \((1+16\log_2 k)^2\le k\), and \(\ell^3\epsilon^{1/6}\le k^{-100}\) throughout the stated range by taking logarithms. Each of the two terms of (A4) and each of the two summed small-block bounds is then less than \(2^{-12}t\).


## 3. Short-time comparison with affine dispersions (proved)

Use the translated cosine windows in strip.md §3 with width \(h\) from (A5) and centers \(\alpha=jh+\theta_0\) where \(\theta_0\) is uniform on \([0,h]\) independently of \(b\). Keep the centers \(|\alpha-\sigma p_i|\le .02+h\) for sign \(\sigma\). To avoid confusion with (A7), write the windows as
\[
           w_\alpha(p)={\bf1}_{|p-\alpha|\le h}
                         \cos\big(\pi(p-\alpha)/(2h)\big).
\]
This gives isometries \(J_\sigma=(w_\alpha P_\sigma)_\alpha\) from the actual strips into direct sums of full transverse lines. Let \(V_{\le h}\) denote the Fourier projection of \(V\) to \(|u|\le h\). It is a bounded real cell multiplication. In lattice coordinates given by (A2), it keeps just finitely many harmonics \(m\) of the first coordinate dual to \((\Delta,\theta)\), with bounded measurable coefficient functions of the other dual coordinate. We do not need a uniform operator bound on this projection.

Use on each full copy
\[
    H_{\sigma,\alpha}=z-\sigma\big[d(\alpha)+d'(\alpha)(p-\alpha)\big]
                                  -\sigma\epsilon G(\alpha)^2 V_{\le h}
\]
and let \(\mathcal H_\sigma\) be their direct sum. All assertions about the transverse trace and axial phases in strip.md §1 apply to these operators. Use \(\mathbb E\) for both random choices. For real \(l\), \(L'=|l|\), we claim
\[
 \begin{split}
 &\left(\mathbb E\|e^{-il\mathcal H_\sigma}J_\sigma
                  -J_\sigma e^{-ilH_\sigma}\|_2^2\right)^{1/2}\\
 &\qquad\le 2^{40}\left[
    h^2 L'+\epsilon\left((L')^{3/4}+\sqrt{L'/h}+hL'
                                            +h^{3/2}(L')^{3/2}\right)\right].
 \end{split}                                                       \tag{A9}
\]

For the free evolutions the error in intertwining costs at most \(2h^2 L'\) by Taylor on each window and \(\|J_\sigma\|_2\le1\). After removing the free factors, the evolution on the actual strip differs from the exponential of its integrated free conjugates by at most \(2^{36}\epsilon (L')^{3/4}\) in root mean squared 2-norm. This is (U12) with the change of intervals in directional.md §5.1, using \(r=.01,\ \log_2(2+L')\le4\sqrt{L'}\) for \(L'\ge1\) and the direct short-time bound for \(L'\le1\). Negative times use the inverse evolution on \([l,0]\), with an oriented integral from 0 to \(l\). On each affine extension all free conjugates of the potential commute, being translates of a multiplication on the torus. Thus the analogous exponential is exact, for instance by the convergent integral expansion with commuting factors integrated over successive time simplices.

As in the proof of (U13), the remaining cost is bounded by \(\epsilon\) times the root mean squared 2-norm of \(\mathcal B_I J_\sigma-J_\sigma B_I\) for the oriented time interval \(I=[0,l]\). These are the integrated free conjugates of \(G(\alpha)^2 V_{\le h}\) in the direct sum and \(B_{\sigma\sigma}\) on the actual strip, respectively. Write \(I_l(y)=\int_0^l e^{isy}\,ds\). The free detunings in the two expressions are
\[
             y_0=v-\sigma d'(\alpha)u,\qquad
             y_1=v-\sigma(d(p+u)-d(p)).
\]
Each entry has the time factor \(I_l\) at its detuning.

For \(|u|>h\), only the strip term occurs. Each transfer, apart from \(|V_q|^2\), costs in squared norm at most \(8L'/h\) by integrating \(\min(L',2/|y_1|)^2\) over \(p\), using \(|\partial_p y_1|\ge |u|\) on the strip overlap. For \(|u|\le h\) we can use \(y_1\) on the extended term as an intermediate comparison since both window points are then within \(2h\) of the center. With this common detuning the squared bound is at most \(2^{20}(L'/h+h^2(L')^2)\) after summing the transfers. Indeed on inside-to-inside terms the squared amplitude discrepancy summed over centers, before \(|V_q|^2\), is at most \(256(h^2+u^2/h^2)\) as in (U14). Apply the length bound to the first term and \(8L'/|u|\) to the second, which is absent if \(u=0\). For exits use probability at most \(200|u|\) and the same detuning integral over \(|p|\le.3\).

To change the phase on the extended term put \(p=\alpha+hw,\ |w|\le1\). We have \(|y_0-y_1|\le4h|u|\), and, at fixed \(w\) and \(u\ne0\), every convex interpolation \(y_\tau\) of the two detunings is monotone in \(\alpha\) with slope of absolute value at least \(|u|\), by \(-d''\ge1\). Also \(|I_l'(y)|\le L'\min(L',2/|y|)\) by integration by parts. Applying Cauchy–Schwarz in \(\tau\in[0,1]\), then integrating first in \(\alpha\) gives
\[
    \int_{|\alpha-\sigma p_i|\le .02+h}
                    |I_l(y_0)-I_l(y_1)|^2\,d\alpha
         \le (4h|u|)^2 (L')^2\,8L'/|u|
         \le 128 h^3(L')^3.
\]
For \(u=0\) the phases agree. By (U8) with \(-1\le w\le1\), this bounds the translated-grid average of the sum over centers integrated in the input \(p\), at cost of a factor two. The amplitude and strip cutoff have modulus at most one before the coefficient \(V_q\). Now \(\sum_q|V_q|^2\le1\) proves (A9).

At \(l=sS\) this gives \(2^{44}K^{-1}(1+|s|^2)\), by (A5). In particular we can replace \(Z\) by
\[
       J_+^*\int\chi(s)e^{isS\mathcal H_+}
                 J_+ X J_-^* e^{-isS\mathcal H_-}\,ds\, J_-
                                                                    \tag{A10}
\]
with error at most \(2^{55}K^{-1}\sqrt F\) in mean 1-norm. Indeed insert \(J_\sigma^*J_\sigma=1\), change the two evolutions one at a time, and use (U1) with (A9) and \(\|X\|_2\le\sqrt{2F}\). In (A10) and below the matrices being filtered are bounded and have finite square sum on the transverse lines. The strong integrals and square-norm triangle bounds follow by the entry formula of strip.md §1. For trace-norm bounds on the compressed differences one can integrate the trace dual pairing there on the finite-trace strips.


## 4. Removing slowly varying harmonics (proved)

For each sign, outside a null set of centers the numbers
\[
                       b_\alpha(q)=v-\sigma d'(\alpha)u
\]
are nonzero for all \(q\ne0\). Each such \(q\) excludes at most one center. The grid shift therefore avoids all these equalities almost surely. On the physical torus of the scaled problem, with spatial variables \(x,y\) dual to \(p,z\), define
\[
    \Phi_{\sigma,\alpha}=
       \sum_{\substack{q\ne0\\|u|\le h}}\frac{V_q}{i b_\alpha(q)}
                    e^{i(ux+vy)},\qquad
    U_{\sigma,\alpha}=\exp\big(i\sigma\epsilon G(\alpha)^2\Phi_{\sigma,\alpha}\big).
\]
The primitive is real by conjugacy. The series converges absolutely and uniformly, as does its \(x\)-derivative. Indeed there are finitely many \(u=m\Delta\), and on each line the sequence of nonzero reciprocal denominators is square summable since \(v=m\theta+n\rho\). Also in weak derivatives,
\[
  \partial_y\Phi_{\sigma,\alpha}-\sigma d'(\alpha)\partial_x\Phi_{\sigma,\alpha}
                                                    =V_{\le h}-V_0 .
\]
In particular the two derivatives are bounded for each fixed good denominator list. Their chain rule for \(U_{\sigma,\alpha}\) follows by the positive-kernel smoothing of NOTES.md §2, with uniform convergence of the primitive and \(L^2\) convergence of the derivatives.

Write \(\mu=\epsilon V_0\). The affine operator is conjugate to the constant-coefficient one
\[
 \begin{split}
     H^m_{\sigma,\alpha}
      &= z-\sigma\big[d(\alpha)+d'(\alpha)(p-\alpha)+\mu G(\alpha)^2\big],\\
     H_{\sigma,\alpha}&=U_{\sigma,\alpha}
                            H^m_{\sigma,\alpha} U_{\sigma,\alpha}^* .
 \end{split}                                                       \tag{A11}
\]
For a finite Fourier polynomial on any fiber apply the weak product rule to \(H_{\sigma,\alpha}U_{\sigma,\alpha}\) and obtain \(U_{\sigma,\alpha} H^m_{\sigma,\alpha}\). Here the derivatives of the phase put the product in the affine domain. Closure using the finite-label core of the diagonal gives inclusion of one self-adjoint operator in the other, hence equality by adjoints. This proves (A11) also when the primitive is large. Dependence on \(\alpha\) is measurable by the series. Null sets can be ignored in the averaged assertions.

Write \(U_\sigma,\mathcal H^m_\sigma\) for direct sums, and define
\[
   P_\sigma^h=\bigoplus_\alpha{\bf1}_{|p-\alpha|\le2h},\qquad
   J'_\sigma=U_\sigma^*J_\sigma,\qquad J''_\sigma=P_\sigma^h J'_\sigma .
\]
We have
\[
   \mathbb E\|J'_\sigma-J''_\sigma\|_2^2
       \le 2^{14}\left(\mathcal A h F^2+\frac{\epsilon^2}{hF^2}\right)
       \le 2^{16}K^{-5/2}.                                       \tag{A12}
\]
To see this, call a center exceptional if \(|b_\alpha(q)|\le F^2\) for some \(0<|u|\le h\). We deliberately omit \(u=0\), even for very small \(|v|\). Such harmonics can give large phases without moving transverse momentum.

If \(\Delta>h\) there are no exceptional centers. Otherwise \(\Delta\ge.9 K^{25}\epsilon>F^2\) by (A2) and our contrary assumption. The relevant vertical frequencies thus satisfy \(|v|\le2|u|\), since \(|d'(\alpha)|<1\). For each \(u=m\Delta\ne0\) there are at most \(1+4|u|/\rho\le6|u|/\rho\) of these. Each excludes length at most \(2F^2/|u|\) by monotonicity and \(-d''\ge1\). Summing the lengths over \(0<|m|\le h/\Delta\) gives at most \(24\mathcal A hF^2\). Such centers cost at most one per column before the window factor by unitarity. Thus their total contribution in (A12) is at most twice the length bound by (U8) for \(|w|\le1\).

On all other centers an input with \(|p-\alpha|\le h\) can leave \(|p-\alpha|\le2h\) only by a transfer with horizontal component of modulus \(>h\) in \(U_{\sigma,\alpha}^*\). The squared column sum for such transfers is at most
\[
    h^{-2}\|\partial_x U_{\sigma,\alpha}\|_{L^2}^2
         \le \frac{\epsilon^2}{h^2}
            \sum_{0<|u|\le h}
                    \frac{u^2 |V_q|^2}{|b_\alpha(q)|^2},
\]
with normalized cell area measure. Integrating \(u^2/|b_\alpha(q)|^2\) over the centers with \(|b_\alpha(q)|>F^2\) gives at most \(2|u|/F^2\). Apply (U8) and Parseval again. This proves (A12), since \(h F^2=K^{5/2}\epsilon^2\).

By (A11), (A10) equals the compression by \(J'_+,J'_-\) of the time filter with generators \(\mathcal H^m_\sigma\) applied to \(J'_+ X(J'_-)^*\). Keep the outer compressions and change the **inner** matrix to \(J''_+ X(J''_-)^*\). This costs at most \(2^{16}\sqrt F K^{-5/4}\) in mean 1-norm by (A12), (U1) and \(\int|\chi|\le 8\).


## 5. Output of the spectral filter (proved)

Let \(Y\) be the result of the filter, before outer compression, after the last change. This acts from minus copies to plus copies. The filter is now entrywise multiplication by a number in \([0,1]\), with free detuning computed using the affine diagonals in (A11). Thus
\[
                        \|Y\|_2^2\le 2F
\]
by (U1). A nonzero pair with centers \(\alpha,\beta\), output and input respectively, requires
\[
                      |\alpha+\beta|\le 2F+2h .
\]
Indeed the inner matrix before conjugation by phases and truncation was \(J_+ X J_-^*\). Its nonzero pairs satisfy this condition by the two windows and the cutoff on \(X\). Neither phases nor truncation mix copies. After the changes, any nonzero entry from \((p,z)\) to \((p',z+v)\) with \(p'=p+u\) has
\[
    |p'-\alpha|,\ |p-\beta|\le2h,\qquad
    .25\le u\le .55,\qquad |p+p'|\le 8F.
\]
Here the range of \(u\) uses \(|\alpha-.2|,|\beta+.2|\le .02+h\).

Put
\[
    d_m(x)=d(x)+\mu/(2d(x)),\qquad g(u)=2d_m(u/2).
\]
The filter also requires
\[
 \big|v-d(\alpha)-d'(\alpha)(p'-\alpha)-\mu G(\alpha)^2
               -d(\beta)-d'(\beta)(p-\beta)-\mu G(\beta)^2\big|\le13 F^2.
\]
Consequently \(|v-g(u)|\le128 F^2\). Indeed each affine expression differs from \(d_m\) at its argument by at most \(4h^2+2\epsilon h\), using \(|d''|\le2,\ |(G^2)'|\le1\) on the range. Since \(d_m\) is even with \(|d_m''|\le2\) there, the sum at \(p',p\) differs from \(g(u)\) by at most \(2((p+p')/2)^2\). Use \(\epsilon\le h\le F\).

We enlarge the thickness for a useful count. Put
\[
   D=K^{16} F^2=K^{18}\epsilon^{4/3},\qquad
   \mathcal N=\#\{q\in\Gamma:\ .25\le u\le.55,\ |v-g(u)|\le D\}.
\]
The output is supported at \(|p'-u/2|\le4F\) for one of these \(\mathcal N\) transfers. At any \(p'\) at most five output copies have \(|p'-\alpha|\le2h\), so the corresponding transverse projection has trace at most \(40F\mathcal N\). Using (U1) to factor this projection on the left gives
\[
                         \|Y\|_1 \le \sqrt{80}\, F\sqrt{\mathcal N}.        \tag{A13}
\]

## 6. Counting the reciprocal points (proved)

For our arc, in fact for \(0<D<.01\) and \(|\mu|\le .01\), one has
\[
             \mathcal N\le 2^{32}\big(\mathcal A D+D^{-1/2}\big).           \tag{A14}
\]
Here is an elementary proof. If \(\Delta>.55\) the arc is empty of transfers. Otherwise the integers \(m\) with \(m\Delta\) in the interval form a consecutive set of length \(J\le1/\Delta\). If \(D\ge\rho/8\), count at most \(1+2D/\rho\) vertical points for each such \(m\), giving at most \(10\mathcal A D\).

For \(D<\rho/8\) the count is that of
\[
  \left\|\frac{g(m\Delta)-m\theta}{\rho}\right\|_{\mathbb R/\mathbb Z}
                         \le D/\rho ,
\]
where \(\|\cdot\|_{\mathbb R/\mathbb Z}\) denotes distance to an integer. Use \(P=\lfloor\rho/(4D)\rfloor\ge2\). The squared modulus of \(P^{-1}\sum_{n=0}^{P-1} e^{2\pi i n x}\) is at least \(4/\pi^2\) on \(\|x\|_{\mathbb R/\mathbb Z}\le D/\rho\) by the sine quotient. Its Fourier coefficients are at most \(1/P\), vanishing at frequencies of modulus at least \(P\). For \(1\le j<P\) consider
\[
           f(x)=j(g(x\Delta)-x\theta)/\rho,\qquad
           \Lambda=j\Delta^2/\rho .
\]
On the interval in use \(f''\) has constant sign and \(\Lambda/4\le|f''|\le2\Lambda\) by differentiating \(g\). We have
\[
       \left|\sum_m e^{2\pi i f(m)}\right|
                  \le 10^3\big(J\sqrt\Lambda+1/\sqrt\Lambda\big).            \tag{A15}
\]
For \(\Lambda\ge.01\) or \(J\le1\) this follows directly. Otherwise the consecutive increments \(y_m=f(m+1)-f(m)\) are monotone with successive steps of size between \(\Lambda/4\) and \(2\Lambda\), and total range at most \(2\Lambda J\). Drop all increments within \(\sqrt\Lambda\) of an integer. They number at most \((3+2\Lambda J)(1+8/\sqrt\Lambda)\). The rest split into at most \(3+2\Lambda J\) consecutive runs, each in one interval between the deleted neighborhoods. Within one run write
\[
  e^{2\pi i f(m)}
        =\big(e^{2\pi i f(m+1)}-e^{2\pi i f(m)}\big)
                        (e^{2\pi i y_m}-1)^{-1}.
\]
The last factor is \(-1/2-(i/2)\cot(\pi y_m)\), with supremum plus total variation at most \(4/\sqrt\Lambda\) on this monotone run. Telescoping gives at most \(8/\sqrt\Lambda\) for the sum. Include the skipped terms and the last \(m\) to get (A15).

Using the squared sum as majorant after multiplication by \(\pi^2/4\), we get
\[
  \mathcal N\le 2^{16}\left(
       \frac{1}{\Delta P}+\sqrt{P/\rho}+\frac{\sqrt{\rho/P}}{\Delta}
                           \right).
\]
Here we used \(\sum_{j<P}\sqrt j\le P^{3/2}\) and \(\sum_{j=1}^{P-1}j^{-1/2}\le2\sqrt P\). Since \(\rho/(8D)\le P\le\rho/(4D)\), the three terms are bounded by \(8\mathcal A D,\ D^{-1/2}\) and \(3\sqrt D/\Delta\). By (A2) the last one is \(\le4(1+\mathcal A D)\), proving (A14).

For (A13) we have \(\mathcal A D<K^{-32}\epsilon^{-2/3}\), \(D^{-1/2}=K^{-9}\epsilon^{-2/3}\). Thus \(F\sqrt{\mathcal N}\le 2^{17}K^{-7/2}\epsilon^{1/3}\). Compressing by contractions does not increase the trace norm. By (A13), the error after (A12), and the error in (A10), we obtain (A8). This completes the contradiction and proves (A1).

## 7. Tests

**Numerical.** [area.py](scripts/area.py) tests the estimates on skew lattices, the increment sums and majorant, the exceptional sets and integrated derivative bounds, the phase identity in both signs, the affine time comparison, two quadratures for the spectral filter, and its support and trace estimates. See [the output](output/area.txt). An earlier short-range quadrature missed the tolerance near the edge of the passband. Increasing the range and checking against a second quadrature removed the discrepancy. The proof uses the exact Fourier convolution. The inputs shared with the earlier strip bounds are tested in strip.md §8 and directional.md §7.
