# A phase shift and sharper clipping

**Summary [proved].** For every \(0<\delta\le1/2\) I obtain \(W_3(\delta)\ge .0003\,\delta^2/\log\log(2/\delta)\). The new part is for \(\log(2/\delta)\ge580\). Shifting every linear phase by \(\pi\) gives the partner potential in a first-order factorization of the one-dimensional equation. This controls both halves of an oscillating system and supplies a simple formula for the phase gradient of the ground-state logarithmic derivative. We estimate its short Fourier integrals, bound the phase derivative of the potential over a period, and clip the potential as in CLIP.md. A first-order equation also simplifies the comparison of spectra. The clipped potential is smooth.

## 1. Choices [proved]

Take \(d=\log(2/\delta)\). In §§1–9 suppose \(d\ge580\). Use
\[
 n=\left\lceil 2000\log d /\delta^2\right\rceil,\qquad P=3200 n,\quad
 L=\log n,\qquad 1160\le 2d\le L\le 2.02d,\qquad L^{82}\le\sqrt n.       \tag{B1}
\]
Indeed \(\log(2001\log d/4)\le .02d\) and \(82\log L\le L/2\) at the lower limits with the inequalities preserved by differentiation.

Construct the orbit using [NOTES.md](NOTES.md) §§2–3 through (8) and [ACTION.md](ACTION.md) §§1–3. Use nominal gaps \(((i-.872)/n,i/n)\), \(1\le i\le n\). Equations (J6)–(J7) ensure period \(P\) and adjusted gaps \((a_i,b_i)\) with
\[
         |na_i-(i-.872)|,\ |nb_i-i|\le.001.
\]
Indeed \(\pi/3200+\pi^2/(4\cdot 3200^2 n)<.001\).
Use throughout
\[
 m_i=(a_i+b_i)/2,\quad k_i=\sqrt{m_i},\quad g_i=b_i-a_i,\qquad
 q=\sum_i 2(m_i-\mu_i),\quad B=\tfrac12\sum_i\mu_i'/\mu_i,\quad q=B'+B^2 .
\]
The roots \(\mu_i\) are functions of the linear phase \(\alpha+x\omega\). Primes are spatial derivatives. We choose \(\alpha\) uniformly on the torus of side \(2\pi\). This gives stationarity. In particular \(\mathbb E B=0\) by its formula as a derivative of a periodic logarithm. With
\[
 S_*=[0,\infty)\setminus\bigcup_i(a_i,b_i),
\]
the spectrum of \(H_q=-\partial^2+q\) on the line is contained in \(S_*\) by (4). We will find a phase and a smooth real periodic change \(\Delta\), writing \(Q=q+\Delta\), such that
\[
 \|Q\|_\infty\le .333\delta,\quad
 E\in\sigma(H_Q),\ E\le 2\ \Longrightarrow              \operatorname{dist}(E,S_*)\le.001/n.                     \tag{B2}
\]
Spatial norms use Lebesgue measure without normalization. Vector norms are Euclidean. Fourier series coefficients use the factor \(1/P\).

## 2. The partner [proved]

Temporarily take arbitrary distinct ordered positive gap edges. Retain \(F=\prod(z-\mu_i),\ R=zR_*(z)=z\prod(z-a_i)(z-b_i)\) from (6). Define two polynomials
\[
             D=(F_x-2BF)/2,\qquad G=F+D_x/z.
\]
Indeed \(D(0)=0\). Then \(G\) is monic of degree \(n\) and
\[
 F_x=2BF+2D,\qquad D_x=z(G-F),\qquad G_x=-2BG-2D,\qquad
                   FG=R_*+D^2/z.                                     \tag{B3}
\]
For the last identity substitute \(q=B'+B^2\) into (6). Differentiate this identity to obtain the equation for \(G_x\) by cancellation of \(F\).

**Half-turn formula.** The polynomial \(G\) equals \(F\) evaluated with initial phase \(\alpha+\pi\mathbf 1\). Here \(\mathbf 1\) has every component 1. In particular the new potential is \(2B^2-q\), either by the next-to-leading coefficient in \(G\), or by its ground logarithmic derivative \(-B\) from (B3) at zero.

To prove the formula first suppose all \(\mu_i\) are interior. At \(a_i,b_i\) the value of \(G\) has the sign of \(F\) or is zero, by (B3). Thus \(G\) has a root \(\nu_i\) in each closed gap. This remains true by continuity for all phases. These roots are distinct and smooth. With \(w_i,s_i=(-1)^{n-i}\) as in NOTES.md (using \(w_i\) for the positive product there), form the angles
\[
 \cos\beta_i=2(\nu_i-m_i)/g_i,\qquad
 \sin\beta_i=-2D(\nu_i)/(s_i g_i w_i(\nu_i)).
\]
The sum of squares is one by (B3). At an interior root differentiation of \(G(\nu_i,x)=0\) gives
\[
   \nu_i'=2D(\nu_i)/\prod_{j\ne i}(\nu_i-\nu_j),\qquad
   \beta_i'=2w_i(\nu_i)/\prod_{j\ne i}|\nu_i-\nu_j| .
\]
The angular equation extends everywhere by continuity. In fact the interior condition is dense in phase for each \(i\). All functions defining the sine are real analytic in the original angles by (3), (B3) and simple roots. At all original angles zero, \(F=\prod(z-b_i), D=0, G=\prod(z-a_i)\). Since
\[
                  D=-\tfrac12 z\sum_j(\mu_j'/\mu_j)\prod_{l\ne j}(z-\mu_l),
\]
varying the original angle \(i\) has nonzero first derivative on \(D(\nu_i)\) there by (3). This proves density.

Consequently going to the \(\beta\) angles and straightening them by the same Abel map defines a smooth torus map commuting with translation by \(x\omega\) for all \(x\). When \(l\cdot\omega\ne0\) for every \(0\ne l\in\mathbb Z^n\), subtracting the original phase gives a constant map. Indeed each circle coordinate of the difference, viewed as a complex unit, has every nonconstant Fourier coefficient zero by invariance. Such edge choices are dense by local invertibility in (J3) and (J2), since countably many hyperplanes have zero volume. The maps depend continuously on the endpoints, by the explicit formulas and the invertible differential of the Abel map in NOTES.md. So the difference is constant for every system. At the original zero phase, \(\beta_i=\pi\) for all \(i\), whose Abel image is \(\pi\mathbf 1\) by reflection of each cosine integral. This proves the formula, including the commensurate case required here.

### 2.1 Interpolation and gradients

Return to the grid of §1. Define
\[
  h_i(z)=\prod_{l\ne i}(z-m_l),\qquad H_{ij}=L_j(h_i),\qquad
  (f_i,j_i,d_i)=\frac n{h_i(m_i)}\left(F(m_i),G(m_i),D(m_i)/k_i\right),
\]
using the signed integral functional in (J1). The following identities and bound will be used:
\[
 \partial_{\alpha_j} q=\frac1n\sum_i H_{ij} f_i',\qquad
 \partial_{\alpha_j} B=\frac1{2n}\sum_i H_{ij}(f_i-j_i),\qquad
                \|\operatorname{diag}(k_i) H\|\le L^{1.75}.             \tag{B4}
\]
The first identity is the polynomial interpolation of (C6) in [CLIP.md](CLIP.md) §3. Its proof uses only the ordered edges. In detail, with \(v,T_0\) of NOTES.md §3, \(\nabla_\alpha q\cdot T_0^{-1}v(z)\) equals \(F_x(z)\) since they agree at all \(\mu_i\) by (3). Apply \(L_j\) and interpolate at \(m_i\). By (B3),
\[
       (\partial+2B)(f_i-j_i)/2=f_i',\qquad
                     d_i'=k_i(j_i-f_i).
\]
This proves the second identity up to a solution of \((\partial+2B)w=0\), necessarily a constant times \(1/\prod\mu_i\). The two sides have spatial mean zero by periodicity of \(d_i\) and the logarithm defining \(B\), so that constant vanishes.

For \(t\in[a_j,b_j]\) and \(l\ne j\), with \(a=|l-j|\),
\[
 \frac{g_l}{2|t-m_l|}\le\frac{.437}{a-.439}\le\frac{.781}a .
\]
Thus \(|h_j(t)|/w_j(t)\le4.2/\sqrt t\), by multiplying \((1-.781^2/a^2)^{-1}\) over distances, counting both sides. Keep the term at 1, then use \(-\log(1-x)\le x/(1-x)\), giving at most
\((1-.781^2)^{-1}\exp(.781^2(\pi^2/6-1)/(1-.781^2/4))<4.2\).
For \(i\ne j\) multiply the bound for \(h_j\) by \(|t-m_j|/|t-m_i|\le.781/|i-j|\). Integration and \(t\ge .127 j/n, k_i\le\sqrt{i/n}\) give
\[
 k_i|H_{ij}|\le30\sqrt{i/j}/(1+|i-j|).
\]
For \(i\le2j\) both row and column sums are at most \(90(1+L)\), sufficient by Cauchy-Schwarz. On \(i>2j\) use \(60/\sqrt{ij}\) and sum squares. This yields \(150(1+L)<L^{1.75}\).

Finally write
\[
 U_i=f_i+j_i,\qquad Z_i=(f_i-j_i+2\mathrm i d_i)e^{2\mathrm i k_i x}.
\]
By (B3),
\[
 \begin{split}
 U_i'&=2B\operatorname{Re}(e^{-2\mathrm i k_i x}Z_i),\qquad
 Z_i'=2B e^{2\mathrm i k_i x}U_i,\\
 f_i-j_i&=\operatorname{Re}(e^{-2\mathrm i k_i x}Z_i),\qquad
 f_i'/k_i=\operatorname{Im}(e^{-2\mathrm i k_i x}Z_i)+2B f_i/k_i .
 \end{split}                                                          \tag{B5}
\]

## 3. Starting probability estimate [proved]

Except on an event of probability at most \(n^{-500}\), the following hold everywhere on the period:
\[
 \begin{split}
 &\|q\|_\infty\le L/\sqrt n,\qquad \|B\|_\infty\le L^{4.1}/\sqrt n,\\
 &|f_i|,|j_i|\le L^{2.15},\qquad
 |U_i|+|Z_i|\le L^{2.45}=:S_0 .
 \end{split}                                                          \tag{B6}
\]
Here and below the two entries on the left of a single inequality each satisfy that bound.

At a fixed \(x\), apply the conditional comparison in CLIP.md §2.1 on any consecutive index set \(J\). In energy units multiplied by \(n\), these are arbitrary subintervals of the grid of enclosing length .874. The reference law (E2) of [ENERGY.md](ENERGY.md) gives the tail
\[
 \Pr\left(\left|\sum_{i\in J} n(\mu_i-m_i)\right|>s\right)
            \le 2\exp(-2s^2/(.66|J|))
\]
by (E6) since \(-4\log\cos(.874\pi/2)/\pi^2<.66\). The proof there uses only the enclosing grid for this bound and applies to any such subcollection, using one period integral per interval in (E5). For the true conditional law the normalized density ratio is at most \(\exp(6(1+L))\). Indeed the factor \(\prod_{i\in J}\mu_i^{-1/2}\) costs at most \((8n)^{1/2}\) by disjointness. For a crossing pair at distance \(a\), the log oscillation of
\[
      |t-\mu_j|/\sqrt{(t-a_j)(t-b_j)},\qquad t\in[a_i,b_i],\ i\in J,\ j\notin J ,
\]
is at most \(-\tfrac12\log(1-.874^2/a^2)\le1/a^2\). To see this bound the absolute log derivative by half the difference of the endpoint reciprocals. Integrate, enlarging both intervals to the enclosing ones. There are at most \(2a\) crossing pairs at distance \(a\).

Take \(s=14\sqrt{L|J|}\) and union over \(J\) and a mesh of spacing at most \(n^{-10}\) on the period circle, with at most \(n^{12}\) points. Do this also for the partner roots, which have the same distribution by §2. The failure probability is below \(n^{-550}\). The product bound of (7) in NOTES.md with enclosing length .874 uses factors at distance \(a\) bounded by \(\sqrt{a/(a-.874)}\) in either direction, hence products bounded by \(8n\) by telescoping after distance one. Thus \(|\mu_i'|\le 10\) by (3), also for the partners. Passing from the mesh to all points gives for both sets of roots
\[
                 \left|\sum_{i\in J} n(\mu_i-m_i)\right|\le15\sqrt{L|J|}. \tag{B7}
\]
In particular \(|q|\le30\sqrt{L/n}\le L/\sqrt n\).

Here are the product estimates needed from (B7). For \(t\in[a_i,b_i]\) set \(D_0=\lceil3600 L\rceil\). For \(a=|l-i|\ge D_0\), the logarithm of
\[
        |t-\mu_l|/\sqrt{(t-a_l)(t-b_l)}
\]
differs from \(-(\mu_l-m_l)/(t-m_l)\) by at most \(4/a^2\), by expansion using \(n|t-m_l|\ge a-.439\). This also bounds the error with \(|t-m_l|\) in the denominator of the ratio. Sum the linear part by parts on either side. For distance \(a\), the coefficient \(1/(n|t-m_l|)\) is at most \(1.0001/a\) and decreases. The partial sum of \(n(\mu_l-m_l)\) from \(D_0\) has magnitude at most \(15\sqrt{La}\). Transferring differences back to the majorant \(\sqrt a\) costs in total on that side at most
\[
 15\sqrt L\cdot1.0001
 \left(D_0^{-1/2}+\sum_{a>D_0}(\sqrt a-\sqrt{a-1})/a\right)
               \le 15\sqrt L\cdot 2.1/\sqrt{D_0}.
\]
Use \((\sqrt a-\sqrt{a-1})/a\le1/(2(a-1)^{3/2})\). Including both sides and errors, the far log sum has magnitude at most 1.06.

For the nearer factors use \(\sqrt{a/(a-.874)}\) in either direction. For \(a\ge2\), concavity gives \(1-.874/a\ge(1-1/a)^{.874}\). The whole product, excluding \(i\), and its inverse are at most
\[
             8D_0^{.874} e^{1.06}\le L^{2.4}.
\]
For the ratio \(|m_i-\mu_l|/|m_i-m_l|\) the nearer factors have the better upper bound \(1+.44/a\) since \(n|m_i-m_l|\ge a-.002\). Thus \(|f_i|\le.437\exp(.88(1+\log D_0)+1.06)\le L^{2.15}\), and likewise \(|j_i|\). By (B3),
\[
 d_i^2=f_i j_i-n^2 R_*(m_i)/h_i(m_i)^2\le L^{4.3}+.437^2
\]
since the other quadratic factors at \(m_i\) are at most the corresponding squared distances from the midpoints. Hence \(|U_i|+|Z_i|\le7 L^{2.15}\le S_0\).

Finally use the independent fair sine signs conditional on the cosines at a mesh point, which follow from (8) of NOTES.md. The signed summands of \(B\) have magnitude at most \(1.3L^{2.4}/\sqrt{ni}\), since by (3) they cost at most \(g_i L^{2.4}/(2\sqrt{\mu_i})\) whenever (B7) holds for those cosines. The squared bounds sum to at most \(2L^{5.8}/n\). As in CLIP.md §2.2 using \(\cosh s\le e^{s^2/2}\), the conditional chance of exceeding \(L^{4.1}/(2\sqrt n)\) in absolute value is at most \(2\exp(-L^{2.4}/16)\). Only the original roots at that point are conditioned upon. Since \(L^{1.4}/16>600\), union over the mesh and use \(|B'|\le n^7\) from \(B'=q-B^2, |B|\le n^3\) to get (B6).

## 4. A comparison along Gaussian paths [proved]

We record a probability estimate used three times. Suppose there are at most \(n^{50}\) smooth real or complex tests \(X_j\) on the uniform torus, with magnitudes and gradient lengths at most \(n^{20}\). The gradient length for a complex scalar is the Euclidean length of the complex partial derivatives. Suppose on an event of probability at least \(1-n^{-b}\), \(200\le b\le500\), every gradient length is bounded by \(G(\alpha)\ge0\).

Except for a set of starting phases of probability at most \(n^{-b+90}\), a second independent phase can, with conditional probability at least \(1-n^{-40}\), be joined to the first by a path \(\alpha_t\) with
\[
 \sup_{t,j}|X_j(\alpha_t)-X_j(\alpha_0)|
           \le300\sqrt L\,\sup_t G(\alpha_t)+n^{-12}.                  \tag{B8}
\]
We only use bounded continuous majorants on the right. In particular, if \(G\) is constant then outside the same exceptional set of starting phases
\[
          |X_j-\mathbb E X_j|\le300\sqrt L\,G+n^{-10}                    \tag{B9}
\]
for all tests, by integrating the other endpoint and using the crude magnitude bound on failed pairs.

To prove (B8), use the Gaussian path of (C15) in CLIP.md. For independent standard Gaussian vectors \(g,h\), take \(z_t=g\cos t+h\sin t\), \(0\le t\le\pi/2\), and \(\alpha_t=2\pi\Phi(z_t)\) coordinatewise, with \(\Phi\) the standard normal distribution function. At each \(t\) the velocity of \(z_t\) is independent standard Gaussian. The derivative of the coordinate map has norm at most \(\sqrt{2\pi}\). Hence conditional on the point, the chance that the speed of some test exceeds \(160\sqrt L\) times its gradient length is at most
\[
                   4n^{50}e^{-160^2 L/(8\pi)}< n^{-900}.
\]
Here apply the ordinary Gaussian tail from completing the square to both real and imaginary parts. Call these times bad, also including times outside the gradient event. The integral of the maximum speed over bad times has expectation at most \(n^{22-b}\). For a failure of the gradient event use independence of the Gaussian velocity, whose expected length is at most \(\sqrt n\). For a failure of the speed estimate, any velocity \(Z\) with \(\|Z\|\le n\) gives expected contribution at most \(\sqrt{2\pi} n^{21} n^{-900}\) at fixed time. For \(\|Z\|>n\) use Cauchy-Schwarz with the maximum speed second moment bounded by \(2\pi n^{41}\) and \(\Pr(\|Z\|>n)\le 2n e^{-n/2}\), by a union over coordinates. This proves the stated expectation bound. Markov's inequality at \(n^{-12}\) and then at conditional probability \(n^{-40}\) suffices for (B8), integrating the good-time bound over length \(\pi/2\). The Gaussian representation has a unique inverse almost surely, so this conditioning may be on the first phase.

## 5. Short Fourier integrals [proved]

Put
\[
 A=\max\left\{L^{4.1},\ \sup_{k,I}|X(k,I)|\right\},\qquad
 X(k,I)=\sqrt{nk/h}\int_I B(x)e^{2\mathrm i kx}\,dx ,
\]
where \(0<k\le2,\ 1/k\le h=|I|\le nk/L^{18}\) and all real starting points are allowed. We claim, except with probability at most \(n^{-400}\),
\[
                 \text{(B6) holds and}\qquad A\le L^{6.5}.                \tag{B10}
\]
For estimates before closing this inequality work on (B6), without the upper bound on \(A\).

On every interval of length \(h\le 4nk/L^{18}\), including \(h<1/k\),
\[
           \left|\int_I B e^{2\mathrm i k x}\right|
                         \le2A\sqrt{h/(nk)}.                            \tag{B11}
\]
Indeed for \(h<1/k\) use the supremum in (B6). For the rest subdivide into at most four equal pieces, applying that bound or the definition.

Here is the integration estimate we need. Use \(1\le N\le2n\), \(h_0\le P\), \(K\ge1\). If \(R\) is a matrix (possibly real-linear) of norm at most \(n\), with interval integrals bounded by \(K\sqrt{h/N}\) at lengths \(h\le h_0\), and \(z\) has supremum \(S\) and increments bounded by \(H\sqrt{h/N}\) there, then
\[
             \left|\int_I Rz\right|\le KS\sqrt{h/N}+10 L K H h/N
                           \qquad (h=|I|\le h_0).                      \tag{B12}
\]
As for (C11), replace \(z\) by its left endpoint value, then bisect repeatedly and update on every right half. The cost on a parent of length \(a\) is at most \(KH a/(2N)\). Use \(\lceil12L\rceil\) bisections. The final error is at most \(nhH\sqrt{h 2^{-\lceil12L\rceil}/N}\le Hh/N\) by (B1), proving (B12). This also holds for the norm over a period of integrals from \(x\) to \(x+h\), with \(S,H\) now bounding the \(L^2(dx)\) norm of translates and their increments, respectively. Each matrix integral bound is uniform in \(x\), hence the same cost holds for each update by the multiplication inequality in \(L^2\). For the final error integrate norms of translated increments.

Apply (B12) to (B5) with \(z=(U_i,Z_i), N=n k_i, h_0=4N/L^{18}, K=4 A\), using (B11). Its matrix has norm at most \(2|B|\), and the integral bound follows by integrating its real and imaginary entries, or directly using the norm of the off-diagonal blocks. The increment seminorm is finite by (B5)–(B6). First restrict lengths to \(h\le\min(h_0,N/(20LK)^2)\). Dividing by \(\sqrt{h/N}\) and taking the supremum absorbs half the increment seminorm, giving the bound \(2KS_0\) on it. For larger lengths up to \(h_0\), if any, use the trivial increment \(2S_0\). Thus
\[
 |Z_i(x+h)-Z_i(x)|\le160 L A S_0\sqrt{h/(n k_i)}
                               \qquad(h\le4nk_i/L^{18}).               \tag{B13}
\]
When (B10) holds we can use \(8 A S_0\) in place of \(160 L A S_0\), since \(80 L^{-1.5}<1/2\) in the absorption on the entire interval.

### 5.1 Estimates of the gradients

We show for tests defining \(A\), on (B6),
\[
          \|\nabla_\alpha X\|\le4L^{4.7}+10^4 L^{5.7-9} A.              \tag{B14}
\]
By (B4) the multiplier for the Euclidean norm over \(i\) of the integrals of \((f_i-j_i)e^{2\mathrm i kx}/k_i\) is at most
\[
                  \frac{L^{1.75}}2 \sqrt{\frac{k}{nh}} .
\]
Consider each of the two exponentials in the real part in (B5), to be averaged. For \(k_i\notin[k/2,2k]\), both detunings \(a_i^*=|k\pm k_i|\) are at least \(k/2\). Integration by parts, using \(|Z_i'|\le2\|B\|_\infty S_0\), bounds the respective integral by
\[
           \frac{S_0}{k_i k}\left(2+2L^{4.1}h/\sqrt n\right).
\]
Since \(\sum k_i^{-2}\le4nL\), their contribution after the multiplier is at most
\[
     L^{4.7}\left(2/\sqrt{kh}+2L^{4.1}\sqrt{h/(nk)}\right)
                  \le L^{4.7}(2+2L^{4.1-9}).
\]

For \(k_i\in[k/2,2k]\) put \(u_i=\min(h,1/a_i^*)\) allowing infinite reciprocal. The integral for either sign, now **before** division by \(k_i\), is bounded by
\[
       S_0\left(\pi u_i+160\sqrt{2\pi}\,L A h\sqrt{u_i/(nk)}\right).
\]
Use the supremum if \(h\le\pi/a_i^*\). Otherwise subtract the initial amplitude on each full period of length \(\pi/a_i^*\), applying (B13), and use the supremum for the final piece. The spacing of the \(k_i\) in this range is at least \(.2/(nk)\) by rationalizing their differences. Consequently, as in CLIP.md §4.2,
\[
                   \sum u_i^2\le100nkh,\qquad \sum u_i\le100nkL .
\]
Indeed in order of increasing detuning use \(h\) for the first, and at rank \(j\ge2\) use \(\min(h,10nk/(j-1))\), summing squares by integral comparison. Divide by \(k_i\ge k/2\) and include the multiplier. This contributes at most
\[
               L^{4.2}\big(10\pi+10^4 L^{1.5-9} A\big).
\]
Together the bounds imply (B14).

### 5.2 Closing the estimate

Use a net in the test parameters of mesh \(n^{-12}\), choosing one admissible point per nonempty box. Starting points need only range over \([0,P]\), since absolute values are periodic. There are at most \(n^{50}\) tests. The net error for the supremum is below 1. Indeed \(h\ge1/2, k\ge n^{-1/2}\), the normalization is at most \(2\sqrt n\), and the three parameter derivatives inside each box are bounded by \(n^9\), using \(|B|\le n^3\) and \(|x|\le2P\). The tests and their phase gradients are bounded by \(n^{20}\) everywhere. In (B4) even the deterministic bounds \(|f_i|,|j_i|\le8n\) suffice, by the product estimate of §3 before (B7).

Apply (B8) with \(b=500\) and the right side of (B14) as \(G\). On a successful path let \(Y_*\) denote the maximum test displacement in (B8). We have \(\sup_t A(\alpha_t)\le A(\alpha_0)+1+Y_*\). Since
\[
 300\sqrt L\cdot4L^{4.7}\le.13 L^{6.5},\qquad
 300\sqrt L\cdot 10^4 L^{5.7-9}\le.01,
\]
it follows that \(Y_*\le.15L^{6.5}+.011 A(\alpha_0)\). The mean of each test is zero. As in (B9), integrate the second endpoint, taking the crude bound on rejected pairs. Thus, off a set of probability at most \(n^{-410}\),
\[
             A\le L^{4.1}+1+.15 L^{6.5}+.011 A+n^{-10}.
\]
This proves (B10) after including the original exceptional event.

## 6. Two estimates for the phase derivative [proved]

Write \(\mathcal D_I\) for the operator norm \(\ell^2_n\to L^2(I)\) of \(D_\alpha q\) on an interval \(I\). On (B10),
\[
        \mathcal D_I\le
          \begin{cases}
          L^{4.6}/\sqrt n&(|I|\le L^{61}),\\
          L^{15}/\sqrt n&(|I|\le P).
          \end{cases}                                                  \tag{B15}
\]
The real operator may be complexified without changing its norm. By (B4)–(B5) estimate the synthesis operator with columns
\(\operatorname{Im}(e^{-2\mathrm i k_i x}Z_i)+2B f_i/k_i\), then multiply the bound by \(L^{1.75}/n\). The second term costs in synthesis norm, by summing squares, at most
\[
                      4 L^{4.1+2.15+.5}\sqrt{|I|}.
\]
After multiplication this is below .1 of either applicable right side by (B1).

For any band \(u\le k_i<2u\), on intervals of length at most \(T=nu\), the synthesis norm for \(e^{-2\mathrm i k_i x}\) is at most \(14\sqrt T\). Indeed the frequencies have spacing at least \(.4/T\). Majorize the interval by a translate of \(2(1-|x|/T)_+\). Its Fourier transform has absolute value bounded by \(\min(2T,8/(T\xi^2))\), by elementary integration. The weighted Gram matrix has absolute row sum at most \(T(2+16(\pi^2/6)/.4^2)<14^2 T\). Likewise for **all** indices and \(T=n\), spacing at least \(.9/T\) gives norm at most \(10\sqrt n\).

For \(|I|\le L^{61}\) use this last inequality for the initial amplitudes. Write the remaining amplitude at each point as an integral of \(Z_i'\) from the left end. Apply the same inequality on the part to the right of each integration point and integrate the norm. This gives, for the modulated columns,
\[
            10\sqrt n\, S_0(1+2L^{4.1+61}/\sqrt n)\le10.5\sqrt n\, S_0.
\]
The same holds after conjugation, sufficient for taking the imaginary part. Multiplying by \(L^{1.75}/n\) proves the short-interval estimate.

For the full estimate use dyadic bands \(u\le k_i<2u\) with \(1/(3\sqrt n)\le u\le 1\), at most \(2L\) bands, for instance starting at \(u=1/(3\sqrt n)\) and doubling. In a band first work on an interval of length \(l\le T/L^{18}\). Approximate the amplitudes by successive left-endpoint step functions as in (B12). At step \(a\ge1\), on each of \(2^a\) subintervals the change has size at most
\[
                       8 A S_0\sqrt{l/(2^a T)}
\]
by the sharper (B13). Apply the band estimate on each subinterval and add squares. Thus each step costs at most \(14\sqrt T S_0\cdot8 L^{6.5-9}\) in operator norm. Use \(\lceil12L\rceil\) steps. The final error costs less than 1 by the bound \(2\|B\|_\infty S_0 l 2^{-\lceil12L\rceil}\sqrt{nl}\), using (B5). The interval norm including the initial amplitudes is therefore at most \(20\sqrt T S_0\). This applies to the conjugate term as well.

Cover the period by at most \(3201 L^{18}/u\) intervals with disjoint interiors, and sum squared norms. Combining the bands by Cauchy-Schwarz now costs in synthesis norm at most
\[
                    20\sqrt{3201}\,L^9\sqrt n\,S_0\sqrt{2L}.
\]
After multiplication by \(L^{1.75}/n\) this is below half the desired bound. Periodicity allows any subinterval of length at most \(P\), proving (B15).

## 7. Clipping [proved]

Use
\[
 M=L^{15},\qquad M_*=L^{61},\qquad S=\sqrt{\log L/n},\qquad b_0=13.85 .
\]
We need the one-point tail estimate
\[
                  \Pr(|q|>b_0 S)\le L^{-144}.                           \tag{B16}
\]
For instance (M1) and (M7) in [MOMENTUM.md](MOMENTUM.md) give mean at most \(L/n\) and variance proxy at most \(.66/n\). Indeed \(r=.872, C=3200\), giving \(U<.654\), \(\kappa<.5\) there, and the additional terms of \(n V\) in (M7) are at most \((L^2+L)/n\). Apply the exponential estimate in each direction at deviation \(13.84 S\), giving \(2 L^{-13.84^2/1.32}<L^{-144}\). Alternatively use the proof of (C18a) of CLIP.md with \(v=.66\) and the enclosing width .874 here. From (P10) of [POLE.md](POLE.md) at \(s=\pm 2 b_0 S/v\) the prefactor for the two tails is at most \(2\sqrt{3(1+200\sqrt{\log L})}\le L\), and \(b_0^2/1.32>145\).

Take a smooth nondecreasing \(\theta\) zero up to 0 and one from 1, with \(0\le\theta'\le2\), by translating the mollified ramp of CLIP.md §6. Define
\[
 Y=\int_0^{q}\theta(10(|t|/S-b_0)-1)\,dt,\qquad
 D_c=\theta(10(|q|/S-b_0))^2,\qquad
 D_I=|I|^{-1}\int_I D_c .
\]
Then \(|q-Y|\le14.05 S,\ |Y|\le D_c|q|\), and the squared derivative of the scalar cutoff giving \(Y\) is at most \(D_c\). By (B16), \(\mathbb E D_c\le L^{-144}\).

We can choose a phase satisfying (B10) and
\[
 \begin{split}
 &\sqrt{D_I}\le L^{-1.2}\quad (|I|=M),\qquad
  \sqrt{D_I}\le L^{-24.2}\quad(|I|=M_*),\qquad
  \sqrt{D_{[0,P]}}\le L^{-64},\\
 &|\widehat Y_l|\le L^{-47}/n \qquad (l\ne0).
 \end{split}                                                          \tag{B17}
\]
Here is the probability argument. Each test \(\sqrt{D_I+n^{-40}}\) has gradient bounded by
\[
       (20/S)\mathcal D_I/\sqrt{|I|}\le8\sqrt{n/|I|}\,\mathcal D_I
\]
using Cauchy-Schwarz as for (C18), and mean bounded by \(L^{-72}+n^{-20}\). On (B10) substitute (B15). Apply (B9) with \(b=400\), using separate families for the three lengths. For the first two take a mesh in starting point of spacing at most \(n^{-12}\), changing an average by at most \(2 n^{-12}\), hence its square root by at most \(2 n^{-6}\). Including mean and errors, the resulting bounds are at most
\[
     L^{-72}+3n^{-6}+500\sqrt L\cdot8
        \begin{cases}
        L^{4.6-7.5},& M,\\
        L^{4.6-30.5},& M_*,\\
        L^{15}/\sqrt{3200n},&P,
        \end{cases}
\]
which give the first line of (B17) by (B1). In the last case note in particular \(\sqrt n\ge L^{82}\). This succeeds together with (B10) except with probability at most \(n^{-300}\).

For each nonzero \(l\) the mean of \(\widehat Y_l\) is zero by stationarity. By (B15) and the first line of (B17), the gradient is bounded by
\[
      \mathcal D_{[0,P]}\sqrt{D_{[0,P]}/P}
                              \le L^{15-64}/(\sqrt{3200}\, n).
\]
Apply (B9) with \(b=300\) to \(0<|l|\le n^{10}\). All these tests and those of the previous paragraph have deterministic gradient and magnitude bounds below \(n^{20}\), directly by (B4)–(B5), \(|B|\le n^3\) and the deterministic product bound of §3. For larger indices use integration by parts and \(|Y'|\le|q'|\le20 n\) by §3. Thus a choice as claimed exists.

### 7.1 Preserving the low Fourier modes

Take the kernel of CLIP.md §6.1,
\[
 K(x)=\frac{M}{\pi x^2}(\cos(x/M)-\cos(2x/M)),\qquad
             \Delta=K*Y-Y,\qquad Q=q+\Delta.
\]
Convolution uses the periodic function on the real line. The Fourier multiplier equals 1 up to absolute frequency \(1/M\) and decreases linearly to zero at \(2/M\), by the triangle formula there. We have \(\|K\|_1\le3\) and \(|K(x)|\le4 M^{-1}(1+|x|/M)^{-2}\) as there. In particular
\[
 \begin{split}
 &\|K*Y\|_\infty\le100 L^{1-2.4}/\sqrt n\le.01 S,\qquad
      \|Q\|_\infty\le14.06S\le .333\delta,\\
 &\|\Delta\|_\infty\le4L/\sqrt n,\qquad
       \sup_{|I|=M_*}\left(\frac{1}{M_*}\int_I|\Delta|^2\right)^{1/2}
                                           \le L^{-23}/\sqrt n,\\
 &\sup_l|\widehat\Delta_l|\le L^{-47}/n,\qquad
      \widehat\Delta_l=0\quad (|2\pi l/P|\le1/M).
 \end{split}                                                           \tag{B18}
\]
In the first line sum over intervals of length \(M\) on either side of zero, using \(|Y|\le D_c L/\sqrt n\). The numerical contrast uses \(14.06\sqrt{\log(2.02 d)/(2000\log d)}<.333\). In the next line apply (B17) at \(M_*\) to \(Y\), then integrate translated norms with the multiplier kernel, using \(4L^{1-24.2}\le L^{-23}\). The last line follows directly from (B17).

We also have a periodic primitive \(A_0\) of \(\Delta\) with
\[
                  \|A_0\|_\infty\le10M L/\sqrt n.                       \tag{B19}
\]
Use the odd kernel given for \(x>0\) by \(-\int_x^\infty K(t)\,dt\). Its distributional derivative is \(K\) minus a unit point mass, by evenness and total integral one. The kernel is bounded in absolute value by \(\min(3,2M^2/x^2)\), integrating the cosines by parts for the second estimate. Its integral of absolute value is at most \(10M\), giving (B19) by convolution with \(Y\).

## 8. Spectral comparison at low energies [proved]

Suppose the spectral part of (B2) fails. As in (C22), choose \(E\in\sigma(H_Q)\), \(E\le2\), at distance greater than \(.001/n\) from \(S_*\). Take \(u,v\in H^2(\mathbb R)\) with
\[
 \|u\|_2=1,\quad \|(H_Q-E)u\|_2\le.0001/n,\qquad
 v=(H_q-E)^{-1}u/n,\quad \|v\|_2\le1000.
\]
Moving \(H_q-E\) to \(v\) yields
\[
                          |\langle v,\Delta u\rangle|\ge .9/n.          \tag{B20}
\]
Write \(w=u\) or \(v\), \(V=q+\Delta\) or \(q\), respectively, \(r=(H_V-E)w\), and \(k=\sqrt{\max(0,E)}\). We have \(\|w\|_2\le1000\), \(\|r\|_2\le1/n\). Also
\[
        V=C'+B^2,\qquad C=B+A_0\ \text{or}\ B,\qquad
                  \|C\|_\infty,\|B\|_\infty\le R_0=L^{17}/\sqrt n
\]
by (B6) and (B19).

Assume \(E\le1/(100M^2)\). We first locate the two free frequency windows in a mean-square sense. Let \(|\partial|\) denote the Fourier multiplier \(|\xi|\). Then
\[
 \|w'\|_2\le1000k+4000R_0,\qquad
                    \|(|\partial|-k)w\|_2\le20000 R_0.                  \tag{B21}
\]
Indeed completing the square gives
\[
 \|w'-Cw\|_2^2= E\|w\|_2^2+\operatorname{Re}\langle w,r\rangle+
                         \int(C^2-B^2)|w|^2.
\]
This proves the first estimate and suffices also for the second if \(k<R_0\). Otherwise use the free equation
\[
      (-\partial^2-k^2)w=r-(Cw)'+Cw'-B^2w
\]
and divide in Fourier variables by \(|\xi|+k\). The bound for the second norm is at most
\[
           1/(kn)+1000R_0+(R_0/k)(1000k+4000R_0)+1000R_0^2/k,
\]
as required.

Project \(w\) onto positive and negative frequencies and demodulate the pieces by \(\pm k\) to give \(z_+,z_-\). Their squared norms sum to \(\|w\|_2^2\) and their squared derivative norms sum to \(\|(|\partial|-k)w\|_2^2\). On each interval of length \(M_*\) use
\[
            \sup_I |z|^2\le 2M_*^{-1}\int_I|z|^2+2M_*\int_I|z'|^2,
\]
integrating from a point of at most average squared size. Multiply by the integral of \(|\Delta|^2\) there, use (B18) and sum over a partition of the line. Since \(20000 M_* R_0\le1\) by (B1), we obtain
\[
    \|\Delta w\|_2\le 2L^{-23}\sqrt{1000^2+1}/\sqrt n
                                         \le L^{-21.7}/\sqrt n.         \tag{B22}
\]

Let \(w_b\) be the projection onto \(|\xi|>1/(4M)\). There \(1/|\xi^2-E|\le20 M^2\) and \(|\xi|/|\xi^2-E|\le5 M\). Use
\[
          (-\partial^2-E)w=r-(V-q)w-(Bw)'+Bw'-B^2w .
\]
Thus, now using the sharper bound \(b_*=L^{4.1}/\sqrt n\) for \(B\),
\[
 \begin{split}
 \|w_b\|_2&\le 5000M b_*+20M^2\left(1/n+L^{-21.7}/\sqrt n
                        +b_*(1000k+4000R_0)+1000b_*^2\right)\\
           &\le L^{20.8}/\sqrt n .
 \end{split}                                                          \tag{B23}
\]
Indeed \(k\le1/(10M)\), and the sum is below \(30000 M b_*\) by (B1).

The pairing of \(u-u_b\) with \(v-v_b\) through \(\Delta\) vanishes by (B18) and Fourier supports, using absolute convergence of the smooth Fourier series. Therefore
\[
 |\langle v,\Delta u\rangle|\le
 \|v_b\|_2\|\Delta u\|_2+\|u_b\|_2\|\Delta v\|_2+
                    \|v_b\|_2\|u_b\|_2\|\Delta\|_\infty<.1/n
\]
by (B18), (B22), (B23) and (B1). This contradicts (B20).

## 9. Spectral comparison at higher energies [proved]

Assume \(1/(100M^2)\le E\le2\), so \(1/(10M)\le k\le\sqrt 2\). The idea is to use \(B\) for the equation with \(q\) and treat the product with \(\Delta\) by a translated Fourier estimate.

### 9.1 One interval

First take any \(w\in H^2(\mathbb R)\) supported on a closed interval of length \(P\). Use its periodic extension from there and take spatial norms over a period. This extension has two weak derivatives locally in \(L^2\), since both the function and first derivative vanish at the endpoints. Put
\[
     r=(H_V-E)w,\qquad V=q\ \text{or}\ Q,\qquad
     a=\|w\|_2+\|w'\|_2/k+n\|r\|_2,\quad s=\sum_l|\widehat w_l|,
                         \qquad N=nk .
\]
The sum is finite by Cauchy-Schwarz with the derivative. We prove
\[
                           s\le L^{11}a/\sqrt N.                       \tag{B24}
\]

For \(\sigma=\pm1\) define
\[
 z_\sigma=e^{\sigma\mathrm i kx}(w+\sigma\mathrm i (w'-Bw)/k).
\]
Differentiating with \(q=B'+B^2\) gives
\[
 z_\sigma'=B e^{2\sigma\mathrm i kx}z_{-\sigma}
                +\frac{\sigma\mathrm i}k e^{\sigma\mathrm i kx}((V-q)w-r).
                                                                         \tag{B25}
\]
The norm over a period of \(z=(z_+,z_-)\) is at most \(2a\), using (B6), (B1) and the lower bound on \(k\). Its translates have equal norm. Write
\[
                 H=\sup_{0<h\le P}
                   \frac{\|z(\cdot+h)-z\|_2}{\sqrt{h/N}},
\]
finite by integration of the derivative.

For lengths \(h\le N/L^{18}\), (B12) for translated integrals applies to the matrix in (B25) with \(K=2L^{6.5}\) by (B11), (B10). Its contribution to the normalized increment is at most
\[
             4L^{6.5}a+20 L^{-1.5}H .
\]
The integral of the residual term has norm at most \(2h a/(kn)=2a h/N\).

We detail the term with \(V-q=\Delta\). Put \(\eta_l=2\pi l/P\). Each coefficient of \(\Delta w\) is bounded by \(L^{-47}s/n\) by (B18). Integrating \(e^{\sigma\mathrm i k t}\Delta(t)w(t)\) from \(x\) to \(x+h\) multiplies these coefficients, in the shifted frequency family \(\eta_l+\sigma k\), by
\[
         M_l(h)=\int_0^h e^{\mathrm i(\eta_l+\sigma k)u}\,du,\qquad
                              \sum_l |M_l(h)|^2=Ph .
\]
The sum identity is Parseval applied to the modulated indicator of \([0,h]\) in one period. These shifted frequencies are mutually orthogonal on every interval of length \(P\). Thus the norm of this integral is bounded by \(P\sqrt h L^{-47}s/n\). Combining signs and dividing by \(k\sqrt{h/N}\) gives at most \(2P L^{-47}s/\sqrt N\).

For \(h>N/L^{18}\) use \(2\|z\|_2\) for the increment. Absorbing the term with \(20 L^{-1.5}\) now gives
\[
                     H\le 5L^9 a+3P L^{-47}s/\sqrt N.                \tag{B26}
\]

For completeness, take the shifted Fourier coefficients \(c_{l,\sigma}\) of \(z_\sigma\), so that \(\widehat w_l=(c_{l,+}+c_{l,-})/2\). In a shell
\[
             b\le|l+\sigma kP/(2\pi)|<2b,\qquad b=1,2,4,\ldots ,
\]
translation by \(h=P/(4b)\) gives a difference multiplier of magnitude at least \(\sqrt2\). By Parseval, the sum of squared coefficient magnitudes in the shell is at most \(H^2/(8 b N)\). At most \(4b\) terms occur, so their absolute sum is at most \(H/\sqrt N\). Treat the at most two central coefficients of shifted index magnitude less than one by \(2a/\sqrt P\) each. At most \(10L\) shells per sign cover \(|l|\le n^5\). For the remaining tail of \(\widehat w\) use Cauchy-Schwarz and \(\|w'\|_2\le k a\), giving at most \(2\sqrt P a n^{-5/2}\) as in (C25). Thus
\[
                         s\le 100L(a+H)/\sqrt N.
\]
Substitute into (B26). The coefficient of \(H\) is at most \(300\cdot3200\cdot10 L^{1-47+15}<.01\), hence \(H\le 6L^9 a\) and (B24) follows since \(700<L\).

### 9.2 Return to the line

For \(w=u,v\) in (B20), \(\|w'\|_2/k\le2000\) by the completed square of §8 and (B1), since \(k\ge 1/(10M)\). Use the explicit cutoffs \(\gamma_j\) of CLIP.md §8.3 with \(\sum_j\gamma_j^2=1\), each supported on an interval of length \(P\), with derivative bounds \(10/P,100/P^2\) through second order and at most two overlapping away from endpoints. Writing \(w_j=\gamma_j w\), we have \(\sum_j a(w_j)^2\le10^{10}\). Indeed the three terms of \(a\) have square-sum norms at most
\[
 1000,\qquad 2000+10\sqrt2\cdot1000/(kP),\qquad
 1+20\sqrt2\cdot2000kn/P+100\sqrt2\cdot1000n/P^2 ,
\]
by the product rule. Applying (B24) on each common supporting interval, expanding in absolutely convergent Fourier series and using (B18) yields
\[
  |\langle v,\Delta u\rangle|
       \le P\frac{L^{-47}}n\frac{L^{22}}{N}
                      \sum_j a(v_j)a(u_j) <.1/n .
\]
Here \(P/N=3200/k\le32000 L^{15}\). This contradicts (B20), proving (B2) for the entire range.

## 10. Gap, cells and uniform constant [proved]

Every point of \(\sigma(H_Q)\) below or equal to 2 is within \(.002/n\) of the original allowed set with bands \([i/n,(i+.128)/n]\), \(0\le i<n\), and \([1,\infty)\), by the endpoint error in §1 and (B2). The bottom is in particular at least \(-.002/n\). Every sum of three points of the original allowed set is at least 1 or at most \(1-.616/n\), by adding band indices. Consequently every sum of three spectral points for \(Q\) has distance at least \(.302/n\) from
\[
                          \Lambda=1-.308/n .
\]
This includes any sum using a point above 2. Use the cubic medium
\[
               \rho(x)=1-\frac{Q(x_1)+Q(x_2)+Q(x_3)}{\Lambda},
                    \qquad V(x)=(\rho(x)-1)/\delta .
\]
By (B18), \(|\rho-1|\le .999\delta/\Lambda\le\delta\). As in NOTES.md §6 we have a gap containing the interval about \(\Lambda\) of radius \(.302/(n(1+\delta))\), with positive lower endpoint and bounded upper endpoint. Its relative width is at least
\[
                .603/n\ge .0003\,\delta^2/\log d
\]
since \(n\le2001\log d/\delta^2\) and \(\delta\le2e^{-580}\). The cubic cell of side \(P=3200 n\) has side between \(P/8\) and \(P/4\) actual midpoint wavelengths by the same argument.

For \(8\le d<580\), [RAMP.md](RAMP.md) gives \(.029\delta^2/(d+20)\) with \(n=\lceil20.25(d+20)/\delta^2\rceil\) and \(P=12\cdot10^6 n\). For \(\log4\le d<8\), [MOMENTUM.md](MOMENTUM.md) gives \(.0027\delta^2/d\) with \(n=\lceil145 d/\delta^2\rceil\) and \(P=300 n\). Both give the same cell bounds in terms of their \(P\). The minimum of \((\log d)/(d+c)\) on a compact interval above 1, \(c\ge0\), occurs at an endpoint since its derivative has the sign of \(1+c/d-\log d\). The four endpoint constants here are
\[
 .029\log(8)/28,\quad .029\log(580)/600,\quad
 .0027\log(\log4)/\log4,\quad .0027\log(8)/8,
\]
all above .0003. This proves the stated uniform assertion.

## 11. Tests and limitations

**Numerical.** Run scripts/partner.py, scripts/partner_bounds.py and scripts/partner_stability.py from submission. The corresponding .out files give the results. These supplement the tests frame.py, clip.py and clip_stability.py for CLIP.md.

- Through 29 gaps, the half-turn test checks the polynomial identities, signs at the moving roots, shift in the potential, derivative and interpolation formulas. The error in the potential identity was below \(4\cdot10^{-14}\). The spatial derivative test used a centered difference.
- Through 13 gaps, the gradient of \(B\) agreed with finite differences within \(7\cdot10^{-11}\). The second script also tests summation by parts, path comparisons with discarded velocities, Gram and short Fourier estimates and large-log constants.
- For 4 and 8 gaps on small periodic examples, the last script checks the primitive kernel, completed square, free window and high-frequency projection bounds, envelope identity, translated multiplication rule, and shell estimate. It uses Fourier truncation, an energy shift and cutoffs on much smaller scales than (B1). Its measurements do not certify spectral gaps.

**Dependencies [proved as used].** The earlier inputs are identified in the proof. The dyadic integration and phase-gradient identities used from CLIP.md have been included with their changes. The explicit cutoffs in its §8.3 and the kernel of §6.1 are unchanged. No additional published theorem beyond the basic spectral facts identified in NOTES.md is needed.

**Limitations [proved checks and heuristic assessment].** In (B8) merely estimating the probability of a bad event at each time would leave open how far the test travels there. The integral of the speed on the bad set is controlled separately. Similarly the moment at a single point in (B16) does not on its own imply uniform smallness of the change in nonconstant Fourier coefficients. The proof uses (B15) and a second probability estimate to do this. The demand for a tail smaller than an inverse power of \(L\) remains the reason for a double logarithm. These estimates give no constant multiple of \(\delta^2\).
