# LV. An angular heat estimate and the tower of sector minima

**Proved, independently of I–XI and A–G.** Let \(\delta_n(j)=e_n(j)-E_0(n)\) as in XLVI, the energy excess of the lowest state at magnetization \(j\). Along any sequence of either spin parity with \(S\to\infty,\ n\ge4\) even and \((\log n)^2/S\to0\), for each fixed integer \(j\ge1\),
\[
                 n\delta_n(j)\longrightarrow 2j(j+1).
                                                                \tag{LV.1}
\]
In particular \(n\gamma_n\to4\), including at fixed circumference. The times in the proof are of order \(n\). This result covers polynomial circumferences without any scale comparison. Only the **lowest** spin-\(j\) multiplet at each fixed \(j\) is considered here. We use the singlet, triplet and reflection arguments of XII.2, XIII.1, XXVIII.2 and XXXVI.1, plus stability of adjacent pencils from XLV.1.

**Proved consequence, using LIV as well.** For **every** sequence of integers \(S\to\infty,\ n\ge4\) even with \(n/A_S\to0\), we have
\[
             \frac{n\gamma_n(S)}{4\pi S}\log\frac{A_S}{n}
                            \longrightarrow1 .                \tag{LV.2}
\]
Indeed any sequence has a subsequence with \(\log n/\log S\) bounded or tending to infinity. In the first case \(\log(A_S/n)\sim\pi S\), so (LV.1) applies. In the second use (LIV.1). Apply this to any putative subsequence violating the limit.

## LV.1 Concentration of low eigenstates

Set \(s_x=(-1)^x,\ H'=H_n-E_0,\ J=\sum_x\mathbf S_x\) and
\[
  \mathbf N=\frac1{nS}\sum_x s_x\mathbf S_x,\qquad X=N^z .
\]
For any unit eigenvector \(\psi\) of \(H'\) with eigenvalue \(\delta\), consider the coherent measurement of I.1, i.e. the probability
\[
  d\mu_\psi(q)=|\mathcal W\psi(q)|^2\prod_x d\omega(q_x),
  \qquad \mathcal W\psi(q)=(2S+1)^{n/2}
       \langle\otimes_x h_x(q_x)^{\otimes 2S},\psi\rangle .
\]
Thus the actual spin directions used in the bras are \(s_x q_x\). The map \(\mathcal W\) is an isometry, with any measurable common spinor conventions. We claim
\[
 n\delta\le C_0\quad\Longrightarrow\quad
             \max_x |q_x-q_0|\to0
                    \quad\text{in }\mu_\psi\text{ probability}.       \tag{LV.3}
\]
All convergence in this section until (LV.2) is in the regime of (LV.1).

First derive an exponential moment bound for the corresponding spin components. For a real field \(f\) with \(\|f\|_\infty\le1\) put \(Y=\sum s_x f_x S_x^z,\ L(f)=\log\|e^Y\psi\|\), and use the normalized tilted state in the following expectations. Its energy lies between
\[
 \tfrac12\sum_x\langle S_x^z+S_{x+1}^z\rangle^2
 \quad\text{and}\quad
 \delta+S(S+1)\sum_x[\cosh(f_x+f_{x+1})-1].
\]
For the first bound optimize the field inequality of XIII.1 at these expectations. For the second use that the tilted state is an eigenvector of \(e^Y H'e^{-Y}\) and take the Hermitian part as in (XXXVIII.4). With \(d\) the forward spatial difference and \(\nabla L=(s_x\langle S_x^z\rangle)_x\), we get
\[
                       \|d\nabla L\|_2\le\sqrt{2\delta}+C S\|f\|_2
                                                               \tag{LV.4}
\]
for \(S\ge1\).

Integrate (LV.4) from \(f(0)=a({\bf e}_x-{\bf e}_y)\), \(|a|\le1/2\), along \(f(t)=e^{-t|d|}f(0)\), \(|d|=\sqrt{d^*d}\). The infinity norm stays below one by the Euclidean norm bound. We have \(|dL(f(t))/dt|\le\|d\nabla L\|_2\|f(t)\|_2\), since \(|d|\) is self-adjoint with the same action on norms as \(d\). On centered Fourier frequencies \(k\ne0\) the initial coefficients have modulus \(\le2|a|/\sqrt n\) in the orthonormal normalization, and the eigenvalues of \(|d|\) are \(2|\sin(\pi k/n)|\ge4|k|/n\). Consequently
\[
 \int_0^\infty\|f(t)\|_2^2dt\le C a^2\log n,\qquad
 \int_0^\infty\|f(t)\|_2dt\le C |a|\sqrt n .
\]
For the latter bound sum the geometric series in \(|k|\) before taking the square root, using \(C a^2/(1+t)\) up to \(n\) and \(C a^2 e^{-8t/n}/n\) thereafter. Thus
\[
 L(f(0))\le C|a|\sqrt{n\delta}+C S a^2\log n .
\]
Testing both signs of \(a\) of magnitude \(c\epsilon/\log n\) for small fixed \(c\) bounds the probability of \(|s_x S^z_x-s_y S^z_y|>\epsilon S\) in the joint \(z\) measurement by \(C_{C_0}\exp(-c'\epsilon^2 S/\log n)\) for \(0<\epsilon<1\).

In the coherent measurement, the distribution of the \(z\)-coordinates is obtained by first measuring the \(S^z\)'s. Indeed the azimuthal integrals kill all unequal powers at each site. Given the eigenvalues \(m_x\), the independent coordinates \((1+s_x q_x^z)/2\) have densities proportional to \(u^{S+m_x}(1-u)^{S-m_x}\) on \([0,1]\), by the binomial spinor formula. This is the law of the \((S+m_x+1)\)-st ordered point out of \(2S+1\) independent uniforms, by counting the points to its left and right. Hence the probabilities that \(|s_x q_x^z-m_x/S|>\epsilon\) are bounded by \(C e^{-c S\epsilon^2}\) for fixed \(\epsilon>0\) and large \(S\). Indeed at each of the two thresholds the binomial count deviates by at least \(c S\epsilon\) from its mean if the event occurs on that side. The centered log moment generating function of one Bernoulli is bounded by \(v^2/8\), by integrating its second derivative, a variance \(\le1/4\). Optimize the exponential bound for the sum. Thresholds outside \([0,1]\) give empty tails. Rotate axes and apply the same estimates to the three coordinates, since the rotated vector has the same energy. A union bound proves (LV.3) by \(\log n=o(S/\log n)\).

We shall also use, for each **fixed** continuous function \(f\) on \([-1,1]\) and any unit direction \(u\),
\[
 \|\mathcal W f(\mathbf N\cdot u)\psi -
                  f(q_0\cdot u)\mathcal W\psi\|_2=o(1)
                                \qquad(n\delta\le C_0).          \tag{LV.5}
\]
First use the average \(n^{-1}\sum_x q_x\) in place of \(q_0\). The squared norm is exactly the expected squared difference in the joint sampling rule just given, since all three terms in the norm expansion are azimuthally integrated with the same \(m_x\). It tends to zero by uniform continuity and the binomial bound. Use (LV.3) to finish. The bounds are uniform in \(u\). For the ground vector \(\Omega\), \(q_0\) is uniform by rotation invariance. In particular \(X\) has limiting ground distribution \(dr/2\) on \([-1,1]\).

## LV.2 Sector upper bounds

Use the polynomials
\[
 P_j(\cos\theta)=\langle j,0|e^{-i\theta J_y}|j,0\rangle,
 \qquad
 P_j(r)=\frac1{2^j j!}\frac{d^j}{dr^j}(r^2-1)^j .
\]
Here \(|j,0\rangle\) is the unit weight-zero vector in one spin-\(j\) representation. The formulas agree by the symmetric power of \(2j\) spinors, giving \(\sum_{h=0}^j {j\choose h}^2 ((r-1)/2)^h((r+1)/2)^{j-h}\) in both. We list the elementary identities used below. The degree is \(j\), \(P_j(1)=1,\ P_j(-r)=(-1)^jP_j(r)\). Integrating the derivative formula by parts \(j\) times gives orthogonality to all lower degrees. Its squared norm for \(dr/2\) is \(1/(2j+1)\) by averaging the squared matrix element over rotations as in LIV.1. Indeed rotation around the original or final axis changes no weight-zero entry, and the rotated axis is uniform. This norm can equally be obtained by the same integrations by parts and the leading coefficient. The differential operator \(-\partial_r((1-r^2)\partial_r)\) is symmetric by integration by parts and preserves degree, with leading multiplier \(j(j+1)\), so \(P_j\) is its eigenfunction. Hence \(P'_j(1)=j(j+1)/2\). For \(j>0,\ |r|<1\), \(|P_j(r)|<1\), since in the rotated spin state the component at weight \(j\) is a nonzero multiple of \((1-r^2)^{j/2}\).

For each real polynomial \(f\), the exact energy identity for \(f(X)\Omega\) is the expectation of the double commutator \([f(X),[H_n,f(X)]]/2\). In the product \(S^z\) basis a transfer on a bond changes \(X\) by \(\pm2/(nS)\). In the double commutator each matrix element of \(H_n\) is multiplied by minus the squared difference of the two \(f\)-values. Expanding this squared difference at the row value gives
\[
 \begin{split}
 n\langle f(X)\Omega,H'f(X)\Omega\rangle
 &=-\frac1{n S^2}\sum_x
   \langle f'(X)^2\Omega,
      (S_x^+ S_{x+1}^-+S_x^-S_{x+1}^+)\Omega\rangle+o(1)\\
 &\longrightarrow 2\int_{-1}^1(1-r^2)f'(r)^2\,dr/2 .
 \end{split}                                                  \tag{LV.6}
\]
The remainder in each squared difference is \(O_f((nS)^{-3})\), giving \(O_f(1/(nS))\) after summing and scaling, since each transfer is a weighted partial permutation of norm \(O(S^2)\). For the limit use \(\mathbf S_x\cdot\mathbf S_{x+1}=-S^2\) up to \(o(S^2)\) in norm on \(\Omega\). In fact the bond shifted by \(S(S+1)\) is positive of norm \(O(S^2)\) and expectation at most \(S\), by translation and the Néel trial. The \(z\) products divided by \(S^2\) differ from \(-X^2\) by \(o(1)\) on \(\Omega\) uniformly in the site by LV.1's component tail bound. Now use the limiting ground distribution and \(S^+ S^-+S^-S^+=2(\mathbf S\cdot\mathbf S'-S^z S'^z)\) with the two sites understood.

Under rotation the orbit overlap of a weight-zero vector \(v=f(X)\Omega\) has expansion \(\sum_l\|\Pi_l v\|^2 P_l(\cos\theta)\), where \(\Pi_l\) projects onto total spin \(l\). For \(f=P_j\), (LV.5) gives its limit \(P_j(\cos\theta)/(2j+1)\). To verify the integral, let \(u,u'\) be the two axes with angle \(\theta\). The integral over uniform \(q\) of \(P_j(q\cdot u)P_j(q\cdot u')\) is the matrix element between the corresponding axial unit vectors in spin \(j\) of the mean of the axial rank-one projections. The mean is \(1/(2j+1)\) times identity by rotation invariance and trace. By integrating against \(P_j\) we get \(\|\Pi_j P_j(X)\Omega\|^2\to1/(2j+1)\). Thus (LV.6) and the sector minimum give
\[
                  \limsup n\delta_n(j)\le2j(j+1).             \tag{LV.7}
\]
In particular the entire lowest spin-\(j\) multiplet from XLV.1 satisfies (LV.3).


## LV.3 Why the lowest multiplet has full limiting angular weight

For the lowest spin-\(j\) multiplet write \(\psi_m,\ -j\le m\le j\), for its normalized weight vectors, with consistent ladder phases. We show
\[
   |\langle\psi_0,e^{hX}\Omega\rangle|^2\ \longrightarrow\
             (2j+1)\left(\int_{-1}^1 P_j(r)e^{hr}\,dr/2\right)^2
                   \quad (h\text{ fixed real}).                \tag{LV.8}
\]
The use of the *lowest* multiplet here is important. An almost optimal variational energy alone would not exclude a lower multiplet of small weight.

Write the vector of ratios
\[
        R(q)_m=\mathcal W\psi_m(q)/\mathcal W\Omega(q)
\]
where defined. It is independent of spinor phases. Under common rotation it transforms by a fixed unitary representation of spin \(j\), using the conjugate matrices in the weight basis by the bra convention. At the aligned argument \(q_x=e_z\) it has only the \(m=0\) component, denoted \(A\). In fact \(A\ne0\), as follows below. At common direction \(u\) its norm is \(|A|\) and its middle component is \(A P_j(u\cdot e_z)\) by rotation. The denominator is nonzero there by the positive Néel entry and singlet invariance.

In the following argument use the unit signed-positive vector at magnetization \(-l\) for each \(0\le l\le j\), choosing the lowest weight phases as needed, and let \(F_l\) denote its down-strand polynomial. Thus \(F_0\) represents the ground vector. On coherent arguments a ratio of two such amplitudes is the ratio of their polynomials, evaluated at the down-to-up **bra** ratio with an additional minus on even sites, the same on all strands of a site. At \(q_x=e_y\) all these variables are \(i\). The factors \(F_l(i{\bf1})\) are nonzero by homogeneity and positivity. In particular the extreme component \(R(q)_{-j}\) is nonzero there, proving \(A\ne0\).

By (XLV.2) the ratios \(F_l/F_{l-1}\) map the product of upper half-planes to the upper half-plane. At \(i{\bf1}\) each has value \(i r_l,\ r_l>0\). If the values of the variables are \(z_i\), write \(\kappa=\max_i |(z_i-i)/(z_i+i)|<1\). For each such ratio \(D\),
\[
               \left|\frac{D-i r_l}{D+i r_l}\right|\le\kappa .
\]
Indeed in the disk coordinates use the complex line with direction given by these coordinates divided by their maximum modulus. The resulting holomorphic disk map vanishes at zero. Divide it by the disk variable and apply the maximum principle on circles tending to the boundary. This proves the bound, including the case of a constant map. On a fixed sufficiently small cap about \(e_y\), all disk coordinates stay in a fixed smaller disk. The ratio \(D/r_l\) there is bounded and Lipschitz in the maximum coordinate distance with absolute constants. For the Lipschitz assertion restrict to the complex line through the two arrays with maximum direction norm one. At every point of the segment a disk of fixed radius stays inside another fixed smaller polydisk, so the derivative is bounded by the one-variable Cauchy estimate. The bra coordinates on the cap are smooth with bounded derivatives. Multiplying the \(j\) estimates and using \(\prod_l r_l=|R(e_y,\ldots,e_y)_{-j}|\le |A|\) gives
\[
 |R(q)_{-j}-R(u,\ldots,u)_{-j}|
                      \le C_j |A|\max_x|q_x-u|
\]
on this cap. In particular the bound is independent of the dimension of the polydisk.

For \(u=e_z\) fix \(2j+1\) proper rotations sending \(u\) strictly inside that cap and whose weight-\(-j\) rows in the rotating representation are linearly independent. Such rows span because a vector annihilated by the rows on a nonempty open set is annihilated under every rotation. The entries are real analytic by the symmetric tensor formula, and the rotation group is connected. The orbit of the weight line spans by irreducibility. Choose a basis from these rows. For arbitrary \(u\) precede them all by one rotation sending \(u\) to \(e_z\), preserving the condition number. Each of the rotated configurations with \(\max_x|q_x-u|\le c_j\) is now in the cap. Recovering the vector from the extreme components proves
\[
              \|R(q)-R(u,\ldots,u)\|
                        \le C_j |A|\max_x |q_x-u|.             \tag{LV.9}
\]
The denominator on this set is nonzero by stability on the rotated cap.

Take \(u=q_0\). The left squared norm of \(R(q)\) integrated against \(\mu_\Omega\) on the good set \(\max|q_x-q_0|\le c_j\) tends to \(2j+1\) by (LV.3) for every \(\psi_m\). By (LV.9) divided by \(|A|\), the same integral divided by \(|A|^2\) tends to one, by (LV.3) for \(\Omega\) and bounded convergence in probability. Thus \(|A|^2\to2j+1\). In the middle component this yields
\[
         \|\mathcal W\psi_0-A P_j(q_0^z)\mathcal W\Omega\|_2\to0 ,
\]
using (LV.3) also for the complement. The uniform single-site law of the singlet and (LV.5) prove (LV.8).

## LV.4 Angular curvature from spatial reflection

For \(h>0,\ \tau>0\) define the following function of \(\theta\), continued to complex values,
\[
    v=e^{hX}\Omega,\qquad
    K(\theta)=\langle v,e^{-\tau n H'} e^{-i\theta J_y}v\rangle.
\]
It obeys the exact finite-size bounds
\[
   K(\theta)>0,\qquad |K(\theta+i a)|\le e^{a^2/(8\tau)}K(\theta)
                         \qquad(\theta,a\in\mathbb R).         \tag{LV.10}
\]
For each reflection through opposite bonds, the coefficient matrices of the two ends \(v,e^{-i\theta J_y}v\) are positive definite up to the **same phase** in the mirror coordinates of XXXVI.1. Indeed the ground vector has this property. Each staggered exponential then acts by a positive invertible congruence, since the two halves have opposite staggering and time reversal reverses spin. The common rotation acts by unitary congruence. The untwisted evolution sends positive matrices to positive matrices and is invertible as a map, proving strict positivity of their pairing.

To check the bound, maximize the **absolute value** of this matrix element with real fields \(\beta_i\) multiplying \(S_i^y+S_{i+1}^y\) in the heat, including the cost \(\sum\beta_i^2/2\) in \(H'\) as in XIII.1. Use the two ends at the real angle \(\theta\). The maximum exists by quadratic growth. At a nonzero field use the ordered-integral expansion across the cut of XXVIII.2, with component \(y\) in place of \(z\). Decompose the two positive end matrices in sums of \(w w^\dagger\), allowing **different** decompositions for the two ends. The norm square of the array of left matrix elements, over these two indices and the lists and times of cut interactions, is exactly the matrix element between the original two ends for the left data copied onto both sides. Indeed summing over the end indices reconstitutes both positive matrices, and the phases cancel. The analogous formula holds on the right. The uniform scalar shift can be divided equally. Thus Cauchy–Schwarz bounds the absolute value by the geometric mean of the two reflected values, with the two cut fields removed and internal fields reflected with reversed sign. A maximizer with fewest nonzero fields must be zero as in XIII.1. Since \(J_y\) commutes with \(H'\), taking all \(\beta_i=a/(2\tau n)\) gives exactly (LV.10).

As \(v\) has weight zero, the function \(K\) is a finite linear combination of \(P_l(\cos\theta)\) with nonnegative coefficients. In a neighborhood of the real line where it does not vanish, expand its log at \(\theta\) in (LV.10). The bound on the real part at \(\theta+i a\) gives
\[
                   (\log K)''(\theta)\ge-1/(4\tau).          \tag{LV.11}
\]
This is the source of the sharp constant. The derivative is zero at \(0,\pi\). On \([0,\pi/2]\), both \(K(x)e^{x^2/(8\tau)}\) and \(K(\pi-x)e^{x^2/(8\tau)}\) are therefore nondecreasing in \(x\).

For \(j\ge1\), put
\[
  b_j(x)=\min_{x\le r\le\pi/2}(1-|P_j(\cos r)|),\qquad
  D_j(\tau)=
 \frac{\int_0^{\pi/2} b_j(x)e^{-x^2/(8\tau)}\sin x\,dx}
      {\int_0^{\pi/2} e^{-x^2/(8\tau)}\sin x\,dx}.
\]
On either hemisphere \(1-P_j(\cos\theta)\ge b_j(x)\) at distance \(x\) from the nearer pole. Apply the covariance inequality for two nondecreasing real functions (integrate the product of their differences at two independent points) with the density in the denominator. The two monotone functions are \(b_j\) and the indicated rescaled \(K\) on that hemisphere. Adding the resulting two estimates gives
\[
 \frac{\int_0^\pi K(\theta)P_j(\cos\theta)\sin\theta\,d\theta}
      {\int_0^\pi K(\theta)\sin\theta\,d\theta}
         \le1-D_j(\tau),\qquad
               \lim_{\tau\downarrow0}D_j(\tau)/\tau=2j(j+1). \tag{LV.12}
\]
In fact \(b_j(x)=j(j+1)x^2/4+O_j(x^4)\) near zero by strictness away from there and the derivative formula at 1. Substitute \(x=\sqrt{8\tau}\,v\) and use Gaussian integration, with \(b_j(x)\le C_j x^2\). This step uses the two angular dimensions through the factor \(\sin\theta\).

## LV.5 Applying the curvature bound to the spectrum

Set \(W_l=\|\Pi_l e^{-\tau n H'/2}v\|^2\). Then \(K(\theta)=\sum_l W_l P_l(\cos\theta)\). Orthogonality makes the ratio in (LV.12) equal to \(W_j/((2j+1)W_0)\). We have
\[
   W_j\ge e^{-\tau n\delta_n(j)}|\langle\psi_0,v\rangle|^2,\qquad
   W_0\le\|\Pi_0 v\|^2\longrightarrow
                         \left(\int_{-1}^1 e^{hr}\,dr/2\right)^2 ,
\]
where the limit concerns the upper bound. Indeed the singlet projection is the average over rotations, and (LV.5) computes the mean overlap of the two rotated exponentials using uniform \(q_0\), with a uniform error at fixed \(h\). The projected norm is positive by the ground component.

Take a subsequence on which \(n\delta_n(j)\) tends to a finite \(\lambda\), possible by (LV.7). For each fixed \(h,\tau>0\) the last bounds and (LV.8) give
\[
          e^{-\tau\lambda}
           \left(\frac{\int_{-1}^1 P_j(r)e^{hr}\,dr}
                       {\int_{-1}^1 e^{hr}\,dr}\right)^2
                   \le1-D_j(\tau).
\]
Let \(h\to\infty\) first. The normalized weight concentrates at 1. Then let \(\tau\downarrow0\) and apply (LV.12). This gives \(\lambda\ge2j(j+1)\). The two bounds agree for every subsequence, proving (LV.1).

**Numerical.** `diagnostics/angular_heat.py` tests the two energy bounds for exponential tilts, the Fourier estimates, disk contractions of adjacent sector ratios, variational overlaps, rotation into imaginary angles, log curvature, hemisphere comparisons and their limiting Gaussian coefficients. An initial test subtracted the ground energy twice in the variational inequality. The script uses the sector eigenvalues of the already shifted matrix there. These tests are independent of the calculation of classical observables in LIV.

