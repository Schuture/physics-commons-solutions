# How little spectrum can remain in a planar interval?

**Proved / refuted.** The uniform spectral-count lower bound used to deduce the power \(4/3\) cannot hold at any strictly higher power in dimension two. More precisely, for every \(q>4/3\) there are smooth real periodic \(V\), \(\|V\|_\infty\le1\), and parameters \(\delta\to0,\ t\to0\) with \(t\ge\delta^q\), for which
\[
        \mathcal T\,{\bf1}_{[-t,t]}(-\Delta-1+\delta V)=o(t).     \tag{N1}
\]
Here \(\mathcal T\) is the unnormalized trace of [NOTES.md](NOTES.md) §2. The free answer is \(2\pi t\). The same claim holds for the **actual weighted problem** with mass \(1-\delta V\), interval \([1-t,1+t]\), after a constant change in \(t\). In fact for the examples here, taking \(4/3<q<3/2\), a much narrower interval in the middle **must** meet the spectrum, by the [winding obstruction](winding.md). This result concerns the strength of a method. It gives no lower bound for a complete gap of order \(\delta^{4/3}\).

All statements in §§1–11 are **proved**. The tests and the limitations are in §12. This argument uses the operator preliminaries and the winding result to distinguish (N1) from a full gap.

## 1. Idea and scales

Use many angular sectors of half-width about \(\gamma\). In each sector use a slow grating transverse to the central ray to put almost all transverse energies into very narrow bands. The slow potential has frequencies in an interval bounded away from zero after division by \(\gamma\). In a second step add many very weak axial gratings, one per selected group of bands. The difficulty is that *every* grating acts on all the sectors. To second order the other slow gratings give a smooth displacement of the band energies. We calculate that displacement before choosing the axial frequencies. Randomization makes the rest of the second-order terms sufficiently small in operator norm. The parts of a sector near its center and its edges may fail to be trapped. We count their possible contribution along with the few other exceptional bands.

Fix \(0<\eta<1/100\), eventually tending to zero. First let an integer \(m\) tend to infinity with \(\eta\) fixed. Set
\[
   k=\lceil\ln m\rceil,\quad B=k^4,\quad M=mB,\quad N=M^A,
              \qquad A>\max(200,1/(q-4/3))
\]
with integer \(A\). We write \(X\lesssim_* Y\) for \(X\le C(\ln M)^C Y\), where \(C\) can depend on \(\eta,A\) and any fixed probability exponent under consideration. All polynomial sizes below are in \(M\), with exponents allowed to depend on \(A\). An event of high probability in a fixed construction can be arranged to have failure at most \(M^{-D_0}\) for any fixed \(D_0\) by increasing logarithmic factors, or taking \(m\) larger. The limits denoted by small \(o\) will always be uniform over the sectors. No uniformity in \(\eta\) is needed for the limit in \(m\), except that the coefficient of \(\eta\) in the final count is absolute.

Take \(i=0,\ldots,N-1\), \(\theta_i=\pi i/N\). Let \(b_i\) be \((\cos\theta_i,\sin\theta_i)\) rounded to mesh \(M^{-10A}\), \(c_i\) its counterclockwise right-angle rotation **after rounding**, and \(n_i=b_i/|b_i|\). Take \(\gamma\) to be \(\pi/(2N)\) rounded to the same mesh. Use the \(2N\) half-open sectors of directions of half-width \(\pi/(2N)\) centered at the unrounded directions and their negatives. Near direction \(\sigma n_i,\ \sigma=\pm1\), use coordinates
\[
     p=\sigma b_i +\gamma c_i y +\gamma^2 n_i z,\qquad
     D(p)=(|p|^2-1)/\gamma^2,\quad D_i^\sigma(y,z)=y^2+2\sigma z .
\]
On \(|y|\le20,\ |z|\le100\) we have \(|D-D_i^\sigma|\le M^{-100}\) for large \(m\). In the corresponding sector with \(|D|\le1\), \(|y|\le1+o(1),\ |z|\le 3\). These follow by expanding the square, or resolving along and perpendicular to the rounded direction.

With a scale \(h\) to be chosen in
\[
             M^{-1.02}\le h\le M^{-1.01},\qquad
             \alpha=M^{-.14},
\]
we use the real potential
\[
 \begin{split}
 \delta V(x)&=\gamma^2 (S(x)+F(x)),\\
 S(x)&=\sum_i W_i(\gamma c_i\cdot x),\\
 F(x)&=2h\sum_{i,l}\epsilon_{il}
                \cos((2-\gamma^2 E_{il}) b_i\cdot x).           \tag{N2}
 \end{split}
\]
Each \(W_i\) has period \(2\pi M\), frequencies \(u\in M^{-1}\mathbb Z\), \(\eta\le |u|\le 2-\eta\). The \(E_{il}\) are multiples of \(M^{-100}\) in \([0,(1-\eta)^2]\), at most \(C M\) per sector, with separation at least \((\ln M)^4 h\) for fixed \(i\). Given the transverse potentials they will be deterministic. The \(\epsilon_{il}\) are independent fair signs, independent of that choice. These data use a common reciprocal lattice \(\Gamma=M^{-40A}\mathbb Z^2\), containing also \(b_i\). Thus the direct cell has side \(2\pi M^{40A}\), or \(M^{40A}\) wavelengths at energy 1.

### Some conventions

We always work with Fourier shifts, with a transfer \(q'\) carrying a column at \(p\) to \(p+q'\). Different transfer labels may be counted separately even if their vectors coincide. We shall choose the random potentials so that
\[
          \|S\|_\infty+\|F\|_\infty\lesssim_* \sqrt{N/M}.        \tag{N3}
\]
Use \(\delta=C(\ln M)^C\gamma^2\sqrt{N/M}\) with a sufficiently large fixed constant. The scaled operator is \(D+S+F\). We will estimate its count in \([-h/100,h/100]\). The resulting scale \(t=\gamma^2 h/100\), or any fixed constant times it, exceeds \(\delta^q\) eventually, since
\[
            (3A/2+1/2)q>2A+1.02 .
\]

## 2. The transverse potentials

The following construction is made independently for each \(i\), using the same distribution. On each of \(m\) blocks of length \(2\pi B\) use the local coordinate \(s\in[0,2\pi B]\) and the function
\[
 \frac{\sin^{2k}(s/(2B))}{\sqrt M}
       \sum_{a:\ 2\eta\le a/B\le 2-2\eta}
       (\varepsilon_{a,1}\cos(a s/B)+\varepsilon_{a,2}\sin(a s/B)).
                                                                  \tag{N4}
\]
Here \(a\) is integral and all signs are independent, also across blocks. Repeat the period \(2\pi M\). Keep just the Fourier frequencies specified after (N2), giving \(W_i\). The discarded part has sup norm smaller than every power \(M^{-1}\), uniformly in the signs. Indeed the envelope has zero of order \(2k\) at the endpoints. Its \(k\)-th derivative has sup norm at most \((k/B)^k\), by the finite exponential expansion whose absolute coefficients sum to one. At frequency \(u\) the two exponential terms of a harmonic cost at most \((k/(B|u\mp a/B|))^k\) in normalized integral, by parts. For discarded frequencies the denominators before multiplication by \(B\) exceed \(c_\eta(1+|u|)\). Summing over the mesh and harmonics proves the claim. Thus \(\|W_i\|_\infty\lesssim_* M^{-1/2}\).

Let \(C_i\) in this section denote the linear map from all the signs in one period to the retained Fourier coefficients \(w_{i,u}\). Then
\[
 \|C_i\|_{\ell^2\to\ell^2}\le\sqrt B/M,\qquad
 v_u=\mathbb E|w_{i,u}|^2=v_{-u}\le B/M^2 .                     \tag{N5}
\]
This follows by contraction under multiplication by the envelope on a block, orthogonality there, and normalized Parseval over the period. In
\(\mathbb E w_{i,u}w_{i,u'}\)
the result is zero unless \(u+u'\in B^{-1}\mathbb Z\), by the sum over block origins. It is smaller than every inverse power of \(M\) if \(u,u'\) have the same sign. In fact the cosine and sine covariances cancel terms using twice the same signed harmonic, and of the remaining two oscillations at least one has detuning at least \(\eta\) in modulus. Apply the preceding integration by parts estimate. In particular \(v_u\) is deterministic and independent of \(i\).

With high probability all \(|w_{i,u}|\lesssim_* M^{-1}\). For any real sign sum with coefficients \(a_j\), the series bound \(\cosh x\le e^{x^2/2}\) and exponential Markov inequality give the two-tail estimate \(2\exp(-s^2/(2\sum a_j^2))\) at \(s>0\). Use (N5) on the real and imaginary parts and a union bound. For (N3), at a fixed \(x\) the variance of \(S\) is at most \(C(\ln M)^C N/M\), first for the unmasked blocks by (N4), with a negligible change under masking. Conditionally the bound for \(F\) is \(4C h^2 MN\). The tail estimates on a polynomially fine mesh give (N3) with high probability, since the period is polynomial and a deterministic polynomial bound for the derivatives follows by summing absolute coefficients times frequencies. For instance a mesh of size \(M^{-80A}\) suffices on the cell. No relations between the periods of different directions are needed for these probability arguments.

## 3. Narrow transverse bands

Write \(Y_i=-\partial_s^2+W_i(s)\) on the period with any Floquet phase, i.e. values and first derivatives at the right endpoint equal those at the left times the same unit complex number. We use also the direct integral of these operators, or their Fourier matrices with momenta in a translate of \(M^{-1}\mathbb Z\). The equivalence is by the interval Fourier series after multiplication by a phase linear in \(s\). We show that with high probability, simultaneously in \(i\), every eigenvalue of \(Y_i\) in
\[
             [(2\eta)^2,(1-2\eta)^2]
\]
for any such phase is within \(M^{-90}\) of a **periodic** eigenvalue. The proof is included to specify the probabilistic input in the construction.

### 3.1. A contraction over one block

Use first the potential before masking. At energy \(p_0^2,\ 2\eta\le p_0\le1-2\eta\), take the state \((f,f'/p_0)\). All transfer matrices have determinant one by differentiation of the determinant, and reversing an interval gives the inverse. For a real determinant-one matrix the norm of its inverse equals its norm by the two singular values. The free matrix is the rotation through \(-p_0 s\), denoted \(R(s)\). For the transfer from the start of one block remove the free evolution on the left. The resulting generator is
\[
 \frac{W(s)}{p_0} J v(s)v(s)^t,\quad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 v(s)=(\cos p_0s,\sin p_0s)^t
\]
with \(W\) here the unmasked block. This follows by conjugating the lower-left entry of the perturbation by the rotation. The integral of the generator norm is \(\lesssim_* M^{-1/2}\). Iterating the integral equation gives the transfer in this frame as identity plus the integral with error \(\lesssim_* M^{-1}\), by the exponential series.

Take \(a\) nearest to \(2p_0 B\), which lies in the list in (N4) for large \(m\). Hold all signs fixed except its cosine and sine signs. Of the four possibilities take as base both signs negative. The two matrices obtained by changing just one sign, multiplied on the left by the inverse of the base transfer, have the form
\[
        I+J X_l+O_*(M^{-1}),\quad
 X_l=\frac{2}{p_0\sqrt M}\int_0^{2\pi B}\!
   \sin^{2k}(s/(2B))\,\chi_l(a s/B)\, v(s)v(s)^t\,ds,              \tag{N6}
\]
where \(\chi_1=\cos,\chi_2=\sin\), and \(O_*\) allows the same logarithms. The symmetric matrices \(X_l\) in this formula have negligible traces, and the matrix of the two rows
\(((X_{l,11}-X_{l,22})/2,X_{l,12})\) has least singular value at least
\(c_\eta B/\sqrt{kM}\).
Indeed the two relevant oscillations from the entries are at \(2p_0\pm a/B\). The sum frequency and the trace frequency give negligible terms by parts. At their difference the complex integral of the envelope has modulus at least \(c B/\sqrt k\). Remove its phase at \(s=\pi B\). The real integrand is then nonnegative everywhere, and on \(|s-\pi B|\le B/\sqrt k\) the cosine is at least \(1/2\) and the envelope at least \(1/2\), using \(\cos x\ge1-x^2/2\). The two rows from this difference are, up to the common factor \(1/(2p_0\sqrt M)\), the real and imaginary parts of that integral and their right-angle rotation, by the sine and cosine product identities.

We include the short representation argument. For \(A\in{\rm SL}(2,\mathbb R)\) act by \(\pi(A)f(v')=f(A^{-1}v')\) on functions homogeneous by \(f(t v')=|t|^{-1}f(v')\), \(t\ne0\), with normalized circle \(L^2\) norm. The action is unitary since the angular derivative of \(Au/|Au|\) on the unit circle is \(1/|Au|^2\). Thus for a unit \(f\) its probability measure \(d\mu=|f(u)|^2d\theta/(2\pi)\) is pushed forward by this angular map. The change in the expectation of any test of modulus at most one is bounded by \(2\|\pi(A)f-f\|\) by Cauchy–Schwarz.

For a relative matrix (N6), the angular change at \(u=(\cos\theta,\sin\theta)\) is \(u^t X_l u+O_*(M^{-1})\), by scalar product with \(Ju\) and Taylor expansion at the identity. Test the probability with primitives of \(\cos 2\theta,\sin 2\theta\), both bounded by one. The four changes thus form, up to \(O_*(M^{-1})\) entry errors and transpose, the product of the row matrix above with
\[
             \int v_2 v_2^t\,d\mu,\qquad v_2=(\cos2\theta,\sin2\theta)^t.
\]
The latter matrix has trace one. At least one change therefore has size \(\ge c_\eta B/\sqrt{kM}\). Hence of the four unit vectors from the four sign choices applied in the representation to \(f\), two have distance at least this order. The squared norm of their mean is one minus the sum of squared pairwise distances divided by 16, summing over unordered pairs. Averaging also in the other signs, the norm of the mean representation of the full block transfer is at most \(1-c_\eta B^2/(kM)\).

### 3.2. From random products to a uniform assertion

Independence and matrix multiplication give norm at most \(\exp(-c_\eta B/k)\) for the mean representation of the full period transfer. The coefficient at the unit function \(f(v')=1/|v'|\) is at least \(1/\|A\|\) for each transfer \(A\), by the circle integral of \(1/|A^{-1}u|\). Thus the probability of total transfer norm \(<2M^{1000}\) is at most \(2M^{1000}\exp(-c_\eta B/k)\). Since \(B/k=k^3\), the union bound applies to every direction and a mesh of \(p_0\)'s of spacing \(M^{-10000}\) including the endpoints.

At any \(p_0\) for the **masked** potential some subinterval now has transfer norm at least \(M^{1000}\). Otherwise compare the whole transfer with the unmasked one at the nearest mesh point. The generator difference is bounded by \(C_\eta M^{-10000}\) plus a smaller than polynomial error. In the frame of the masked evolution this costs at most an extra \(M^{2000}\), by the assumed bound on prefixes and inverses. Iteration of the integral equation over length \(2\pi M\) gives a change relative to the identity bounded by \(\exp(O_\eta(M^{-7999}))-1\). This contradicts the mesh bound.

Some prefix therefore has norm at least \(M^{500}\), by writing a subinterval transfer as a quotient. If the given energy is a Floquet eigenvalue, the total matrix \(A\) has a unit-modulus eigenvalue, so \(|\operatorname{tr} A|\le 2\). If \(\|A\|\ge M^{200}\), take a unit initial state with mismatch at the endpoint at most \(4/(\|A\|-1)\), by the product of the singular values of \(A-I\) and \(\det(A-I)=2-\operatorname{tr} A\). Otherwise choose a unit state realizing the large prefix. The mismatch is at most \(1+M^{200}\), whereas the solution attains state norm \(M^{500}\) or larger.

In either case the \(L^2\) norm of the solution is bounded below by a constant times the state norm at the specified point, initially or at the large prefix. Indeed on a one-sided interval of small fixed length within the period, Taylor's integral formula gives a linear function with coefficients \(f,f'\) there plus an error at most \(C_\eta s^2\) times the state norm at that point, by boundedness of the equation and the exponential series bound for transfer. The square integral of the linear function over length \(a\le1\) is at least \(c a^3(|f|^2+|f'|^2)\) by the two-by-two Gram matrix. Choose \(a\) sufficiently small. For a periodic trial correct the two endpoint discrepancies by a cubic on the last unit interval vanishing with its derivative at the left. Its \(H^2\) norm there is bounded by \(C_\eta\) times the mismatch, by the explicit cubic interpolation or inversion of the endpoint data matrix. This gives a normalized periodic residual smaller than \(M^{-90}\), proving the assertion by spectral calculus.

## 4. Fixing the displacements and the axial frequencies

First we specify the deterministic displacement. Write \(s_{ij}=\sin(\theta_j-\theta_i)/\gamma,\ a_{ij}=\cos(\theta_j-\theta_i)\). Use the function
\[
       f_i(y^2)=-\sum_{j\ne i}\sum_u
           \frac{v_u}{u^2+2u(y a_{ij}-\sigma s_{ij})}
                            \qquad (|y|\le 1+\eta/10).            \tag{N7}
\]
Here and throughout a sum over \(u\) uses the transverse frequency list in (N2). This function is even in \(y\) and independent of \(\sigma\). Indeed \(v_u=v_{-u}\), and the relative angles modulo \(\pi\) occur in opposite pairs, with a possible right angle when \(N\) is even. Replacing both sine and cosine by their negatives is immaterial by the sum over \(u\). Moreover for \(d_{ij}=\min(|i-j|,N-|i-j|)\ge1\),
\[
              |s_{ij}|\ge 2-o(1),\qquad |s_{ij}|\ge d_{ij}.
\]
These follow from the spacing and the sine chord inequality. Thus the denominator in (N7) has modulus at least \(c_\eta d_{ij}\), since \(|u|\le2-\eta\). The same holds for complex \(y\) in the indicated disk. By the power series at zero only the even powers occur, defining an analytic function of \(y^2\) there. Its sup is \(\lesssim_*1/M\) by (N5) and the harmonic sum. We extend it to a smooth real function \(f_i\) on the whole real line by multiplying in the variable \(y^2\) by a smooth cutoff supported strictly inside the analytic disk in that variable and equal to one on \([0,(1+\eta/20)^2]\). All fixed-order derivative bounds are \(\lesssim_*1/M\) by the power series coefficient bound on circles inside the disk (integrate against the corresponding Fourier character). The notation (N7) before cutoff includes the larger disk only for this argument. Set \(G_i(\lambda)=\lambda+f_i(\lambda)\). Its real derivative differs from one by \(o(1)\).

### 4.1. Local counts and grouping

Use as labels in sector \(i\) the values \(G_i(\lambda)\) for all periodic eigenvalues of \(Y_i\), counted with multiplicity, with
\[
                         (2\eta)^2\le\lambda\le(1-2\eta)^2.
\]
There are at most \(C M\) by comparison with the free Fourier diagonal, with absolute \(C\) for sufficiently large \(m\). In every interval of length \(1/M\) there are at most \(C_\eta(\ln M)^C\) with high probability. Here and below the finite-interval operators have compact resolvent by the Fourier diagonal plus bounded perturbation. Eigenvalue comparisons follow by restricting to the subspace below a threshold in one operator and intersecting with the complementary spectral subspace of the other.

To see the local bound use the event on the maximum coefficient after (N5). An interval in \(G_i(\lambda)\) of length \(1/M\) corresponds to one in \(\lambda\) of length at most \(2/M\). At its center \(a\) use the weight \(D_0=|y^2-a|+2/M,\ y\in M^{-1}\mathbb Z\). The squared ordinary Hilbert–Schmidt norm of \(D_0^{-1/2}W_i D_0^{-1/2}\) is bounded by
\[
           \max_u |w_{i,u}|^2 \left(\sum_y (|y^2-a|+2/M)^{-1}\right)^2
                         \lesssim_* 1 .
\]
The sum is \(O_\eta(M\ln M)\) by summing away from the two roots, whose absolute values are bounded below, and the quadratic tail. Thus cutting this weighted interaction at \(1/16\) costs at most a power of the logarithm in rank. For an upper count, take the low spectral space for the perturbed problem, and impose orthogonality to the free window \(|y^2-a|<8/M\) and also that \(D_0^{1/2}x\) avoid those large right singular spaces. On a remaining unit vector,
\[
 \|D_0^{1/2}x\|
   \le 2\sqrt{2/M}+(1/16)\|D_0^{1/2}x\|,
 \qquad
 \|D_0^{1/2}x\|\ge\sqrt{10/M},
\]
a contradiction. This is the graph estimate behind (P17) with the free weight, using \(\|D_0^{-1/2}(Y_i-a)x\|\le\sqrt{2/M}\). The free window has \(O_\eta(1)\) labels. This proves the claimed bound, also for intervals meeting just an endpoint of the label range by centering in that range and allowing fixed changes of the window constants, or by using the full interval's midpoint.

We now choose **one common scale** \(h\) and centers \(E_{il}\) with the separation following (N2). All but \(o(MN)\) of the labels will be within \(o(h)\) of a chosen center in their own sector. This will allow arbitrarily close multiple levels. Here are the details.

Take \(L\) a power of two in \([(\ln M)^6,2(\ln M)^6]\). Use a nested partition of the line into intervals of successively smaller lengths \(Lh,h/L,h/L^3,\ldots\), each with \(L^2\) children. Start at \(h=M^{-1.01}\) and keep the steps with parent length \(Lh\) for \(h\ge M^{-1.02}\), decreasing \(h\) by the factor \(L^2\) each step. Use the same origin across the steps, uniform on an interval of length the largest parent length. In each parent and sector select the most populous child. If the child has positive count, mark one of its labels. The total number of unselected labels, meaning those outside selected children, summed over the steps is \(O_\eta(MN\log\log M)\). In fact if the child counts are \(n_j\) with sum \(n>0\), then
\[
             n-\max n_j \le
              \big(n\ln n-\sum_j n_j\ln n_j\big)/\ln 2 ,
\]
since every nonmaximal child has at most \(n/2\) labels (omit one maximal child). The sums telescope with \(0\ln0=0\). Each initial count is at most a power of the logarithm by the preceding bound. There are at least \(c\ln M/\log\log M\) steps for large \(m\).

In addition omit any mark within \(2(\ln M)^4 h\) of a parent boundary, losing all the covered labels of that child. The expected lost count per level is \(O(MN(\ln M)^4/L)\), since each such label is itself within \(3(\ln M)^4 h\) of a boundary. Thus some origin and step lose only \(o(MN)\) labels altogether at that step, including the labels outside selected children. Use the surviving marks rounded to mesh \(M^{-100}\) as centers. They meet the required interval and separation, and the covered labels are within \(h/L+M^{-100}\) of them. All choices can be made based only on the transverse signs. For example the sign sample space is finite, and one can choose separately on it. We can make the lists empty on failure of the estimates used to select them.

### 4.2. Which transverse states can be exceptional?

For \(Y_i\) in any Floquet phase call an eigenvalue \(\lambda\) **matched** if
\[
                 \min_l |G_i(\lambda)-E_{il}|\le 3h/L .
\]
The number of unmatched eigenvalues of \(Y_i\) with \(\lambda\le1+\eta\), summed over sectors, is at most
\[
                 C\eta MN+o(MN),                                \tag{N8}
\]
even with separately chosen phases. Here \(C\) is absolute. To see this, the ranges below \((3\eta)^2\) and from \((1-3\eta)^2\) to \(1+\eta\) have this bound by comparison with the free operator and \(\|W_i\|_\infty=o(1)\). In the remaining range, §3 puts each phase eigenvalue within \(M^{-90}\) of a periodic eigenvalue from the list. Consider the union of intervals of radius \(2M^{-90}\) about such periodic eigenvalues in **unmodified** energy. Every component has length \(O(M^{-89})\). If it includes even one covered label in the sense of §4.1, it yields only matched eigenvalues. For the other components the number of phase eigenvalues per component is at most the periodic count plus two. Indeed the Dirichlet form domain is codimension one in each phase form domain, by endpoint evaluation and the value boundary condition on \(H^1\). This boundary condition follows by integration by parts in the kinetic form or by the phase-adjusted Fourier series. Endpoint evaluation on \(H^1\) follows by the one-dimensional integral formula, and arbitrary endpoint data satisfying the phase condition can be realized by linear interpolation. The form counts on a half-line thus differ between two phases by at most one by the subspace intersection argument, including either endpoint convention. Subtract twice to bound an interval. The components under consideration number at most the number of uncovered labels, and the periodic counts there involve only those labels, proving (N8).

We will also use that for any interval of length \(a\le 1\), the number of centers in that interval in a given sector is
\[
                           \lesssim_* 1+M a .                    \tag{N9}
\]
This follows by covering it after the rounding error by intervals of length \(1/M\).

## 5. A matrix estimate and uniform probability conventions

We give details of the matrix probability estimates used below. Matrices may be rectangular, with both sizes and numbers of matrices polynomial in \(M\). For independent fair signs \(\epsilon_j\) and fixed \(A_j\), with high probability
\[
       \left\|\sum_j\epsilon_j A_j\right\|\lesssim_*
          \max\left(\left\|\sum_j A_j^* A_j\right\|^{1/2},
                     \left\|\sum_j A_j A_j^*\right\|^{1/2}\right).
                                                                  \tag{N10}
\]
Here and below \(\|\cdot\|\) denotes the operator norm. To prove it put the matrices and their adjoints in opposite off-diagonal blocks, obtaining Hermitian \(B_j\), and denote the displayed maximum by \(v\). For independent real standard Gaussian variables \(g_j\) let \(Z=\sum_j g_j B_j\). Integration by parts with their density gives
\[
 \mathbb E\operatorname{tr}Z^{2r}
   =\sum_{a=0}^{2r-2}\mathbb E\sum_j
           \operatorname{tr}(B_j Z^a B_j Z^{2r-2-a})
   \le (2r-1)v^2\mathbb E\operatorname{tr}|Z|^{2r-2}.
\]
For the inequality diagonalize \(Z\) and use the weighted arithmetic-geometric mean on \(|\lambda_l|^a|\lambda_{l'}|^{2r-2-a}\) with exponents \(2r-2\) on each, with the case \(r=1\) immediate. The squared matrix entries are symmetric in \(l,l'\), and \(\sum B_j^2\le v^2 I\). Conditional on the Gaussian signs the mean of \(Z\) is \(\sqrt{2/\pi}\sum\epsilon_j B_j\). By convexity of the operator norm to power \(2r\) and \(\|Z\|^{2r}\le\operatorname{tr}Z^{2r}\), iteration bounds the \(2r\)-norm in probability of the desired operator norm by \(C\sqrt r\,v\) times the matrix size to power \(1/(2r)\). Take \(r=\lceil\ln M\rceil\) and use Markov's inequality, allowing the constant to depend on \(D_0\).

For fixed matrices \(B_{ab}\), consider the centered quadratic expression
\[
              \sum_{a,b}(\epsilon_a\epsilon_b-{\bf1}_{a=b}) B_{ab}.
\]
Its norm is \(\lesssim_*\) the largest of the following four norms with high probability:
\[
 \begin{split}
 &\left\|\sum_{a,b} B_{ab} B_{ab}^*\right\|^{1/2},
 \quad \left\|\sum_{a,b} B_{ab}^* B_{ab}\right\|^{1/2},
 \quad \|[B_{ab}]_{a,b}\|,\quad \|[B_{ab}]_{b,a}\| .             \tag{N11}
 \end{split}
\]
The last two are the norms of the block matrices with the indicated row and column labels, without transposing individual blocks. For the proof put indices independently in one of two groups with equal probabilities. Restrict to \(a\) in the first, \(b\) in the second. Four times the conditional mean over this split gives the full centered expression. By convexity the \(2r\)-norm is thus bounded by four times the largest \(2r\)-norm for any fixed split. For this split apply the moment proof of (N10) first in the \(a\)-signs. The two resulting random norms are the norms of a row and of a column of \(\sum_b\epsilon_b B_{ab}\) indexed by \(a\). Use the same moment estimate in \(b\) on each of these rectangular matrices. Their row and column variance norms are exactly (N11) with the restrictions. Restrictions can only decrease the norms, by compression of the block matrices and nonnegative summation for the first two. Taking \(2r\)-norms and using Markov as before proves the claim.

Each of the four quantities (N11) is an ordinary operator norm of the array with the two additional indices \(a,b\) attached to the output, to the input, or one to each. Thus a linear change in either index costs at most its \(\ell^2\) operator norm, by tensoring the change or its transpose with identities. The two expressions in (N10) have the same property for one index. This explains why (N5) suffices despite correlations between Fourier coefficients.

In applying these probability estimates we take polynomially many variants together by a union bound. Here are details for the full-space fibres, with momenta \(p=\varkappa+n,\ n\in\Gamma\) and \(\varkappa\) in a reciprocal cell. In the estimates involving signs and compact momentum sets we have at most polynomially many labels since the mesh is \(M^{-40A}\). Standardizing momenta to a fine net in \(\varkappa\) is legitimate even with sharp cuts. Indeed disk and annulus tests on the labels prescribe a polynomial number of circles in the two coordinates of \(\varkappa\), including translated tests after one or two transfers. Include all allowed rounded fast transfers when needed before their choice. Additional sector, rectangular and local quadratic tests give lines and parabolas. In using the estimates below one can use physical circles for all radial tests within the local boxes, and outside those boxes no random estimates on an unbounded domain are required. For circles and lines, cutting each at intersections subdivides it into at most a linear number of arcs or segments, with coincident curves taken once. The number of open regions is polynomial as well, since inserting a curve subdivided into such pieces can add at most one region per piece. Equivalently one can split the first coordinate at intersection coordinates, vertical tangencies and vertical lines and order the remaining graphs in each strip. This last argument works also with the specified parabolas, by solving the quadratic equations or using separate coordinates in a single chart. Thus the number of zero-one patterns is polynomial, including equality sets. Take a net separately in each pattern, by one point of the pattern per occupied square of a sufficiently fine polynomial mesh. On a fixed pattern the remaining scalar functions and matrix entries are Lipschitz with polynomial bounds. In particular a reciprocal with denominator bounded away from zero at two points is controlled just by the difference at those points, and the lower bounds on all denominators are fixed or inverse polynomial. All dimensions and numbers of summands involved here are fixed powers of \(M\). One can therefore take the net fine enough to make the final operator error \(O(M^{-100})\) by entry sums, still with polynomial cardinality. This argument only uses fixed support and transfer tests, or such tests fixed after conditioning on the transverse data. It also applies to a direct family of local \(y,z\) momenta using the corresponding transformed reciprocal mesh.

## 6. Geometric facts about transfers

Let \(P\) be the physical Fourier projection onto \(|D|\le\alpha\), and \(P_i^\sigma\) the further restriction to the sector at \(\sigma n_i\). Use \(P_i=\sum_\sigma P_i^\sigma\) in this part. We list some bounds used with the matrix estimates. The constants in them may depend on \(\eta\).

* A slow transfer \(s=\gamma u c_j\) satisfies
\[
              D(p+s)-D(p)=2u p\cdot c_j/\gamma+u^2|c_j|^2 .
\]
For \(p\) in sector \(i\) with \(|D|\le 1\), \(|p\cdot c_j|/\gamma\ge 1-o(1)\) for \(j\ne i\), by the half-angle spacing. Thus for \(|D|\le c\), \(j\ne i\), and a sufficiently small fixed \(c=c_\eta>0\), the output has \(|D(p+s)|>c\), even with lower bound \(c_\eta' d_{ij}\) for another positive constant. For \(j=i\) and both energies within \(c\), write the transfer in sector coordinates as \(y\mapsto y+u\). The condition \(|u(2y+u)|\le 2c+O(M^{-100})\) forces both \(|y|,|y+u|\le1-\eta/4\), by the support restriction. Thus the sign and sector are unchanged. These arguments apply to either direction of a transfer.
* For a fast transfer \(\pm(2-\gamma^2 E_{jl})b_j\) to connect two points with \(|D|\le c\), the input must be near the pole opposite the transfer and the output near the other pole. Indeed if their energies are in that range, the squared length of the sum of the two momenta is
\[
  2|p|^2+2|p'|^2-|p'-p|^2
                \le 4\gamma^2(c+(1-\eta)^2+o(1)).
\]
Their common tangential coordinate relative to \(b_j\) is therefore of modulus \(\le1-\eta/2\) in the scaled units. Hence they are in the two sectors of \(j\), with opposite signs. From minus to plus the shift is \(z\mapsto z-|b_j|E_{jl}\). The reverse shift has the opposite sign. The conclusions about a transfer of orientation \(j\), with the same strict interior margins, hold also for a pair of points in chart \(j\) with bounded coordinates satisfying the indicated low-energy conditions. This local use concerns only shifts of the chart’s own orientation. Here a single chart allows both signs and both sides of an angular edge.
* For a momentum \(p\) of length in \([1/2,2]\), if \(|D(p)|,|D(p+q')|\le 2d,\ d\ge1\), the possible orientations of a slow transfer \(q'\) number at most \(C_\eta d\). Indeed \(|p\cdot c_j|\le C_\eta\gamma d\), and a circle band of this form is the union of at most two angular neighborhoods of size \(C_\eta\gamma d\), or use the entire list when the right side is large. For fast transfers the number is at most \(C_\eta\sqrt d\), by the bound \(|2p+q'|\le C\gamma\sqrt d\) from the same parallelogram identity. For \(|p|\notin[1/2,2]\) the statements hold as well, since then \(d\gtrsim\gamma^{-2}\). For either transfer, count \(O(M)\) frequency labels per possible orientation. Also, for arbitrary \(a\in\mathbb R^2\) and fixed \(j\),
\[
       \#\{u:\ |D(a+\gamma u c_j)|\le\alpha\}
                              \le C(1+M\sqrt\alpha).             \tag{N12}
\]
Complete the square in \(u\). Its leading coefficient is \(|c_j|^2=1+o(1)\) and a sublevel set \(|x^2-b|\le 2\alpha\) consists of at most two intervals of total length at most \(4\sqrt\alpha\).

All these statements hold for sufficiently large \(m\) with \(c\) fixed suitably small, for example \(c=\eta^2/1000\). In particular they hold with \(\alpha\) in place of \(c\) once \(\alpha<c\).

## 7. Operator estimates on the shell

Define
\[
                D_*=\max(|D|,1),\qquad R={\bf1}_{|D|>c}/D
\]
where the latter multiplier is taken to be zero on the remaining set. We claim the following estimates, with high probability:
\[
 \begin{aligned}
 \|D_*^{-1/2} S D_*^{-1/2}\|&\lesssim_* M^{-1/2},\\
 \|D_*^{-1/2} F D_*^{-1/2}\|&\lesssim_* h\sqrt M ,                \end{aligned}\tag{N13}
\]
\[
 \begin{aligned}
 \|P S R S P-\mathbb E(P S R S P)\|&\lesssim_* M^{-1}\alpha^{1/4},\\
 \|P F R S P\|&\lesssim_* h\alpha^{1/4} .                       \end{aligned}\tag{N14}
\]
The expectation in (N14) is over the transverse signs only. We will use the last two bounds **also for each local problem**, in which only one \(i\) occurs, on compact boxes as explained below. The two steps of a path may be correlated.

### 7.1. The linear bounds

Write \(T_a\) for a shift with its transfer label \(a\). In applications to (N13) ignore the scalar Fourier coefficient first. Each weighted shift has squared row and column sums described by diagonal matrices. For any fixed endpoint, group the labels by
\(\max(1,|D(p)|,|D(p')|)\in[d,2d)\)
with \(d\) a dyadic power starting at one. The product of the two squared weights is \(\le1/d\). By §6 there are at most \(C_\eta M d\) labels per group for either type of transfer. On the ball \(|p|\le 10\) this gives a sum \(\lesssim_* M\), with only \(O(\ln M)\) groups. Apply (N10), using (N5) for slow coefficients, and the coefficient map of norm \(\sqrt2 h\) for the two signs of each fast frequency, conditionally on all transverse data for the latter. This proves (N13) with both ends in the ball. Terms with at least one end outside it are bounded directly by \(C\gamma\) times the respective sup norm, by the outer weight, using (N3) and its separate proof with \(\|F\|_\infty\lesssim_* h\sqrt{NM}\). Here and in (N14) our probability estimates need no norm of an infinite random matrix without a truncation or a direct tail bound.

### 7.2. The slow quadratic estimate

Split \(R=\sum_d R_d\) by \(|D|\in[d,2d)\), \(d=c\,2^k,\ k\ge0\), with the cut at \(c\) understood as in \(R\). Only \(O_\eta(\ln M)\) groups can occur between endpoints in \(P\), since the transfers are bounded. Constants involving \(c\) may be absorbed in \(\lesssim_*\). We use \(d\) in estimates also when \(c\le d<1\), paying such a constant. For the array
\[
                         B_{ab}=P T_a R_d T_b P
\]
of two slow shifts we bound the four norms of (N11).

For a fixed output in \(P\), at most \(C_\eta M d\) first choices \(a\) can lead backwards into the \(d\)-group. From such an intermediate point at most \(C_\eta d\) orientations are available for \(b\). For each there are \(O(M\sqrt\alpha)\) choices by (N12). The same holds starting at an input. Each individual product is a single weighted translation of norm at most \(1/d\). Consequently the first two norms in (N11) are \(\lesssim_* M\alpha^{1/4}\), by summing squared entries in the diagonal products. For the third norm fix an output and \(a\). The row sum is at most \(C_\eta M\sqrt\alpha\) by counting the choices of \(b\) as above. The column sum has the same bound. For the fourth norm fix the output and **\(b\)**. There are still only \(C_\eta d\) possibilities for the orientation of \(a\) by the intermediate constraint. Its frequency must put the output minus both shifts in \(P\), so the same (N12) applies, now starting with the output minus the fixed shift \(b\). This bounds the row sum, and the column follows by reversal. A matrix with absolute row and column sums at most \(K\) has norm at most \(K\) by Cauchy–Schwarz with the entries' moduli as weights. Thus these last two norms are \(\lesssim_* M\sqrt\alpha\). The coefficient change (N5) in both indices costs \(\lesssim_*M^{-2}\). Now (N11) and summation in \(d\) give the first estimate in (N14). This procedure centers the entire quadratic expression, including the terms with repeated sign variables.

### 7.3. A fast and a slow shift

For a specified fast shift \(T_a\), independent of its coefficient, first estimate
\[
          X_a=P T_a R_d S P,\qquad
          \|X_a\|\lesssim_*\alpha^{1/4}/\sqrt{M d}.               \tag{N15}
\]
Indeed for each fixed input at most \(C_\eta d\) slow orientations can make the intermediate momentum, and by (N12) at most \(O(M\sqrt\alpha)\) frequencies each can lead to an allowed output after the specified fast shift. For each fixed output the intermediate momentum is fixed, and the same bound holds by counting backwards. With \(1/d\) for the intermediate multiplier, (N10) and (N5) prove (N15). Take this estimate simultaneously for all possible rounded fast shifts, a polynomial list, **before choosing their centers**.

Condition on the transverse signs. For the fast-sign application of (N10) the first variance bound follows from
\[
   \left\|\sum_a X_a X_a^*\right\|
     \lesssim_* M\sqrt d \,\alpha^{1/2}/(M d)
     \lesssim_* \alpha^{1/2}.
\]
Here every row is eligible for at most \(C_\eta M\sqrt d\) fast shifts by §6, and \(X_a X_a^*\) is bounded by \(\|X_a\|^2\) times its possible output projection.

For the other variance, at a fixed intermediate momentum \(p\) in group \(d\), count the fast shifts carrying it into \(P\). There are at most \(C_\eta\sqrt d\) possible orientations. If any slow shift connects \(p\) to \(P\) then \(|p|=1+O(\gamma)\), so we need only such \(p\). For fixed fast orientation and sign the condition \(|D(p+q')|\le\alpha\) restricts the center \(E\) to an interval of length \(O(\alpha)\). In fact at a contributing point the shift goes from a point of modulus \(1+O(\gamma)\) to one of modulus \(1+O(\gamma^2)\) and its length is \(2+O(\gamma^2)\). Hence the final direction is within \(O(\sqrt\gamma)\) of the signed shift direction, and differentiation in \(E\) gives absolute derivative at least one there and throughout the allowed center range by the explicit quadratic. By (N9), at most \(C(\ln M)^C M\alpha\) centers contribute. The diagonal operator \(\sum T_a^* P T_a\) on these intermediate points is thus bounded by \(C(\ln M)^C M\alpha\sqrt d\). Also \(\|R_d S P\|\lesssim_*1/\sqrt{Md}\) by (N13). Therefore
\[
        \left\|\sum_a X_a^* X_a\right\|
                         \lesssim_* \alpha/\sqrt d .
\]
Applying (N10) with the fast coefficients and summing in \(d\) proves the last bound in (N14). This argument allows the fast frequencies to depend on all the slow signs. No independence of their locations was assumed.

### 7.4. Local uses of these estimates

We describe exactly which variants are needed. In coordinates \((y,z,\sigma)\) use the slow shifts \(y\mapsto y+u\) of \(W_i\), and the fast flips from minus to plus \(z\mapsto z-|b_i|E_{il}\) and their reverses. In a compact box use \(|D(p)|\le\alpha\) and \(R\) in these coordinates, with no requirement of sector membership. Estimates (N14) hold, also after restrictions of the two endpoints. The proof of §7.2 is unchanged because a slow shift in \(y\) has the same leading quadratic coefficient, and we have only one orientation. In §7.3 likewise there is just one orientation for either transfer, and the center derivative on the compact chart for a flip is \(2+o(1)\) in modulus. One may split the two signs into their individual strips when applying the estimates. We need the local (N14) only with initial data in the specified sector and \(|D|\le\alpha\). All points reachable in two local shifts from those data have \(|y|\le 6,\ |z|\le 6\), in particular lie inside the boxes of §1. All linear estimates needed on the local models follow also by the unweighted bounds \(\|W_i\|_\infty\lesssim_*1/\sqrt M\), \(\|F_i\|\lesssim_*h\sqrt M\) where \(F_i\) is the sum of the indicated flips including the coefficients. For the latter use the scalar sign bound on the trigonometric polynomial of \(i\) alone on the axial coordinate, with mesh and derivative as for (N3), or factor out its carrier and take the norm of its off-diagonal multiplication.

We now fix outcomes satisfying these estimates as well as §§2–4. Such choices exist by the probability bounds over polynomially many labels, charts and net points. In particular the conditional bounds for fast signs hold for every already acceptable list of transverse data.

## 8. Comparison by elimination of the high energies

For each sector pair the comparison operator on the two entire \((y,z)\) planes is
\[
    \mathcal H_i=2\sigma z+G_i(Y_i)+F_i,\qquad
                      Y_i=y^2+W_i                               \tag{N16}
\]
in Fourier notation. The slow operator acts identically on both signs. The fast flips \(F_i\) are those of §7.4. These operators are diagonal plus bounded self-adjoint perturbations on the domain of \(D_i^\sigma\), using the bounded \(f_i(Y_i)\). They have the usual fibre interpretation. Each copy is identified by \(p=\sigma b_i+\gamma c_i y+\gamma^2 n_i z\) with the original Fourier plane. All shifts in that plane, including a paired axial flip, are reciprocal vectors. In particular one may work on one original Bloch fibre at a time, taking additional sign copies.

In the local models we may first replace \(f_i(Y_i)\) by the diagonal \(f_i(y^2)\) at norm cost \(\lesssim_* M^{-3/2}\). Indeed for two self-adjoint operators differing by a bounded \(W_i\) the corresponding exponential groups differ in norm by at most \(|s|\|W_i\|\) at time \(s\), by integrating the product derivative on the common domain. Fourier inversion for the compactly supported smooth function and three integrations by parts give \(\int |s\widehat f_i(s)|\,ds\lesssim_*1/M\). We call the operator with the diagonal correction \(\mathcal H_i'\).

Write \(Q_i\) for the local projection \(|D(p)|\le\alpha\) on the compact boxes \(|y|\le20,\ |z|\le100\), and \(|D_i^\sigma|\le\alpha\) outside. This choice ensures exact equality of all nearby sharp cuts in the physical and local calculations. In the local space use the free diagonal \(\widehat D_i=D(p)\) in the boxes and \(D_i^\sigma\) elsewhere. It differs from \(D_i^\sigma\) by at most \(M^{-100}\). Denote by \(\widehat{\mathcal H}_i\) the resulting operator from \(\mathcal H_i'\). Let
\[
 U:\operatorname{ran}P\longrightarrow\bigoplus_i\operatorname{ran}Q_i
\]
be the isometry sending data from each physical sector to its own copy. It is just relabeling, with the sign of the sector, and uses no folding or dropping of Fourier indices.

### 8.1. The elimination estimates

We use the following elementary calculation for both the physical and the local operators. Write the diagonal as \(D'\), the perturbation as \(W\), the projection onto \(|D'|\le\alpha\) as \(P'\), \(Q'=1-P'\), and \(B'=\max(1,|D'|)\). In both cases we have
\[
                  \|(B')^{-1/2}W(B')^{-1/2}\|\le\epsilon,
                   \qquad \epsilon\lesssim_* M^{-1/2}.
\]
This follows from (N13) or the local sup estimates. We also use \(\epsilon/\alpha=o(1)\). The inverse \(R'\) of \(Q'(D'+W)Q'\) on its range exists, has norm at most \(2/\alpha\), and satisfies
\[
        \|R' Q' W P'\|\le 2\epsilon/\alpha .
\]
Indeed conjugate by \(|D'|^{-1/2}\) on the high part. The free term then has inverse its sign, and the remaining norm is at most \(\epsilon/\alpha\). The low-to-high factor with just the high weight is bounded by \(\epsilon/\sqrt\alpha\). These formulas give an inverse in the diagonal domain. For example the weighted formula first yields a solution against all finitely supported tests. The equation then places its diagonal product in \(\ell^2\) since \(W\) is bounded.

The exact operator after elimination is
\[
           \mathscr S=P'(D'+W)P'-P' W Q' R' Q' W P'.
\]
If \(x\) is unit with \(\|(D'+W)x\|\le h/100\), then \(x_0=P'x\) satisfies
\[
       \|x-x_0\|=o(1),\qquad
                  \|\mathscr S x_0\|\le (1+o(1))h/100 .          \tag{N17}
\]
In fact the high part is \(-R'Q' W P'x+R'Q'(D'+W)x\). Substitution gives the other bound using the adjoint of \(R'Q' W P'\). Conversely for \(x_0\) in the low part, the lift \(x_0-R'Q' W x_0\) differs by \(o(1)\|x_0\|\) and its residual is exactly \(\mathscr S x_0\) on the low part and zero otherwise. Finally
\[
 \left\|\mathscr S-
 \left(P'(D'+W)P'-P'W\frac{{\bf1}_{|D'|>\alpha}}{D'}WP'\right)
              \right\|\le 2\epsilon^3/\alpha^2=o(h).              \tag{N18}
\]
Use the first difference from the free inverse in the weighted geometric series and the two factors \(\epsilon/\sqrt\alpha\). Here \(M^{-3/2}\alpha^{-2}=M^{-1.22}\). The local diagonal correction in \(W\) does not occur in the quadratic term, since it cannot connect the low and high parts.

### 8.2. Matching the two calculations

Let \(\mathscr S\) use \(D+S+F\), and \(\mathscr S_i\) use \(\widehat{\mathcal H}_i\). We prove
\[
                \left\|(\bigoplus_i\mathscr S_i)U
                           -U\mathscr S\right\|=o(h).             \tag{N19}
\]
First consider the free and linear terms of (N18) other than the diagonal displacement, and the quadratic terms with intermediate \(\alpha<|D'|\le c\). By §6 every such path starting at a point of \(P_i\) keeps its sector pair and uses only its own slow or fast frequencies. The sign changes in the fast steps are precisely the selected local flips. Conversely in the local model all endpoints of such steps between low energies, starting in the sector, remain in the corresponding physical sector of their sign. In one or two steps all coordinate comparisons are inside the boxes. These contributions thus match exactly under the isometry, with zero local output elsewhere.

For the higher intermediate part \(|D'|>c\), the two-fast term costs \(\lesssim_* M h^2=o(h)\) by (N13), writing \(R=D_*^{-1/2} (D_* R)D_*^{-1/2}\), and likewise locally by §7.4. The two mixed terms cost \(o(h)\) by (N14), also for the reverse order by taking adjoints. For the two-slow terms we may replace both calculations by their expectations with errors \(\lesssim_* M^{-1}\alpha^{1/4}=o(h)\) by (N14). These are operator bounds on the whole physical problem and separately on each local one. The latter combine by a direct sum, without summing the errors over sectors.

In the expectation only transfers of the same orientation \(j\) can contribute. By (N5) and its covariance statements we can drop same-sign frequencies at negligible cost, even summing over all the polynomially many terms. For the others, the net shift is \(\gamma c_j(u+u')\) with \(|u+u'|\le 2-\eta\), and either \(u+u'=0\) or \(|u+u'|\ge1/B\). If the net shift is nonzero and the input belongs to the sector pair \(i\), for both endpoints to be within \(\alpha\) we must have
\[
       \left|2p\cdot c_j/\gamma+(u+u')|c_j|^2\right|\le 2\alpha B.
\]
For \(j\ne i\) this is impossible by the angular distance and \(2\alpha B=o(1)\). For \(j=i\) it puts both endpoints in the same sector of the same sign strictly inside the edges, as in §6. This holds as well on the local model. Thus all \(j=i\) terms, including net shift zero, agree exactly up to the dropped negligible terms. The intermediate cuts in the expectation agree even if an intermediate momentum left the sector, since the cut uses only the energy.

It remains to include the terms of zero net shift for \(j\ne i\) from the physical model. With the minus sign of (N18) their value on \(P_i^\sigma\) is
\[
                       -\sum_{j\ne i}\sum_u\frac{v_u}{D(p+\gamma u c_j)} .
\]
The high-cut condition is automatic by §6. Inserting the coordinates of \(p\) changes the denominators in (N7) by \(O(\alpha+\gamma)\), since \(|D(p)|\le\alpha\), \(|z|\le3\) and rounding errors divided by \(\gamma\) are \(O(\gamma)\). Both denominators are bounded below in modulus by \(c'_\eta d_{ij}\). Thus the total error is \(\lesssim_* \alpha/M=o(h)\), by (N5), and the indicated value equals \(f_i(y^2)\) up to that error. This is exactly the diagonal correction from the local model. It proves (N19).

For later use, every unit \(x\) in the fibre spectral subspace of \(D+S+F\) on \([-h/100,h/100]\) therefore gives a vector \(v\) in the direct sum of local spaces, by the linear operations of projecting, applying \(U\) and lifting, with
\[
         \|v-UPx\|=o(1),\qquad \|v\|=1+o(1),\qquad
                  \|(\bigoplus_i\mathcal H_i)v\|\le h/50 .       \tag{N20}
\]
Here the lift uses \(\widehat{\mathcal H}_i\), then we restore (N16) with the two norm errors preceding (N17). This uses only the uniform operator estimates, so all errors in (N20) are independent of the unit vector.

## 9. The remaining axial matrices

Diagonalize \(Y_i\) on each Floquet fibre. This is allowed on an original two-dimensional fibre as follows. In a copy with center \(\sigma b_i\), the slow shifts are multiples of \(\gamma c_i/M\), and the fast shifts after removing the centers are multiples of \(\gamma^2 M^{-100} b_i\). These two vectors generate an orthogonal sublattice of \(\Gamma\) of finite index. Splitting into cosets and using the common centers, which themselves belong to \(\Gamma\), gives rectangular arrays, with \(y\) in a translate of \(M^{-1}\mathbb Z\) and \(z\) in a translate of \(|b_i|M^{-100}\mathbb Z\). The signs can use the same translates. Every axial flip preserves \(y\), so it acts identically on the two copies of each transverse eigenbasis. One can use any orthonormal basis in a multiple eigenvalue. To verify the stated domain for the free diagonal sum with the transverse operator under this diagonalization, take finite sets of axial indices and then exhaust them, using the direct sum of transverse operators at each \(z\) and bounded perturbation from \(y^2+2\sigma z\).

For a given eigenvalue \(\lambda\) write \(b'=G_i(\lambda)\). The remaining operator is
\[
        H_{\rm ax}=D_{\rm ax}+F_i,\qquad
           D_{\rm ax}(z,\sigma)=2\sigma z+b'.
\]
The only nonzero entries of \(F_i\) are the paired shifts between signs with amplitudes \(h\epsilon_{il}\) and shift parameters \(a_l=|b_i|E_{il}\). They are separated by at least \(\tfrac12 h(\ln M)^4\). If minus at \(z\) is paired with plus at \(z-a_l\), the two free entries sum to \(2(b'-a_l)\).

We give two bounds for all these matrices for sufficiently large \(m\).
\[
 \begin{array}{ll}
     \|H_{\rm ax}v'\|\ge (h/10)\|v'\|,
                 &\lambda\ \text{matched},\\[2pt]
     \|H_{\rm ax}v'\|\ge 50h\|v'\|,
                 & v'=0\ \text{on }|D_{\rm ax}|\le100h .
 \end{array}                                                       \tag{N21}
\]
Use \(D_h=|D_{\rm ax}|+h\). For the weighted interaction \(D_h^{-1/2} F_i D_h^{-1/2}\), the absolute row sum with positive test weights \(D_h^{-1/2}\), divided by the weight on that row, is the sum over adjacent columns of \(h/D_h\) there. The column estimate is the same with indices exchanged. For any row or column the sum excluding the term closest to zero free energy on the other side is \(O(\ln M/(\ln M)^4)=o(1)\), by the separation and the harmonic sum with \(O(M)\) terms. If the other side is restricted to \(|D_{\rm ax}|>100h\), the whole sum is \(\le 1/101+o(1)\). In using rectangular blocks, bounds \(a,b\) for the weighted row and column sums give norm at most \(\sqrt{ab}\) by Cauchy–Schwarz applied after inserting the positive weight of the column and its reciprocal in each row and using the column bound after summation. In particular the interaction between high indices has weighted norm \(<1/50\). The second line follows by taking the high compression and comparing with the free weighted modulus \(\ge100/101\).

If matched, select the center \(l_0\) with \(|b'-a_{l_0}|=o(h)\). Retain its full paired shift separately. The weighted norm of all other shifts is \(<1/30\) for large \(m\). Indeed between high indices use the preceding bound. From any low index \(|D_{\rm ax}|\le100h\) the sum over the other shifts is \(o(1)\) by the same separation, since the selected shift gives a free entry within \(101h\) and is closest. The reverse sum is bounded by \(1+o(1)\). This gives the norm claim by adding the three remaining blocks.

In the selected pairs the free diagonal plus the selected shift has eigenvalues
\[
                    c'\pm\sqrt{d^2+h^2},\qquad
             c'=b'-a_{l_0},\quad d=(D_1-D_2)/2 ,
\]
where \(D_1,D_2\) are the paired free values. The inverse sandwiched by the two \(D_h^{1/2}\)'s has norm at most three, since the larger weight squared is at most \(|d|+|c'|+h\). After adding the other weighted terms the weighted modulus is therefore at least \(1/3-1/30\). Undoing the weights using \(D_h\ge h\) gives the first line. These estimates first hold on finite inputs and pass to the diagonal domain by truncation.

## 10. Counting and choice of a sequence

In each local sector impose the linear constraint on \(v\) from (N20) that its projection be zero onto
\[
       \{\lambda\le1+\eta,\quad \lambda\ \text{unmatched},\quad
                         |2\sigma z+G_i(\lambda)|\le100h\}.       \tag{N22}
\]
This prescription is measurable without a basis choice by spectral calculus. The other transverse energies \(\lambda>1+\eta\) have \(o(1)\) norm in \(v\). To see this, in \(UPx\) the transverse variable satisfies \(y^2\le1+\eta/2\) for sufficiently large \(m\). The operator from this free projection into the spectral space of \(Y_i\) above \(1+\eta\) has norm at most \(2\|W_i\|_\infty/\eta\). For a direct proof, for the two projections \(P_{\rm lo},P_{\rm hi}\) integrate the derivative of
\[
 P_{\rm hi}\exp(-s(Y_i-1-\eta))\exp(s(y^2-1-\eta))P_{\rm lo}
\]
from zero to infinity. The two differentiated terms insert \(-W_i\) between the exponentials. The norms of the compressed exponentials are at most 1 and \(\exp(-s\eta/2)\), and domain vectors or finite free cutoffs justify differentiation. This proves the bound. Apply (N20) to pass to \(v\). By (N21), (N22) would now imply a residual at least \((1-o(1))h/10\) for \(v\), contradicting (N20). Thus on every fibre the dimension of the physical window is at most the sum of the dimensions of the constraints (N22). This is just injectivity of the map to the constrained components, and needs no upper count for a local operator at unbounded transverse energies.

The integrated dimensions in (N22) can be calculated by unfolding the index-zero diagonal over the whole momentum plane as in NOTES.md §2. In the chosen coordinates \(dp=\gamma^3|b_i|\,dy\,dz\). For a fixed \(y\), the spectral measure of the index-zero transverse vector is independent of \(z\). Each allowed eigenvalue supplies an axial interval of length \(100h\). The integral in \(y\) of the transverse diagonal equals the integral over a transverse mesh interval of length \(1/M\) of the fibre count, by the same unfolding in one dimension. By (N8), including both signs, the total integrated dimension is at most
\[
           C\gamma^3 h\,(\eta N+o(N))
                        \le (C'\eta+o(1))\,\gamma^2 h             \tag{N23}
\]
with absolute constants. The same calculation can be done using the rectangular cosets of §9. This proves the claimed upper bound for the count at fixed \(\eta\).

For comparison with the weighted problem put \(M_0=1-\delta V\). Unit vectors of the weighted spectral subspace at \([1-t',1+t']\), in the representation \(M_0^{-1/2}(-\Delta)M_0^{-1/2}\), give vectors \(y'=M_0^{-1/2}x\) with residual for \(-\Delta-1+\delta V\) at most \(\sqrt{1+\delta}\, t'\) and norm at least \(1/\sqrt{1+\delta}\), as in (1). Projection to \([-t,t]\) of the additive operator on those images is injective for \(t'=t/2\), since otherwise the residual is at least \(t\|y'\|\). These are fibre estimates, so the count upper bound applies also in the weighted problem. All fibres have bounded spectral windows of finite dimension by the diagonal domain and bounded invertible mass, or its form-domain Fourier compactness.

Now take \(\eta\downarrow0\) and choose \(m\) sufficiently large at each step to make the small \(o(1)\) in (N23) at most \(\eta\), with \(\delta\) tending to zero and \(\delta^q\le t/2\). This proves (N1) for a sequence. This conclusion directly refutes a positive uniform count lower estimate proportional to width, required for **all widths at least** \(\delta^q\). The next section gives the stronger consequence at the specified width itself.

## 11. The power and the distinction from a gap

For fixed \(q>4/3\) we can prescribe \(t'=\delta_{\rm new}^{q}\) exactly in the weighted statement, by increasing the allowed contrast to \(\delta_{\rm new}=(t/2)^{1/q}\) and decreasing \(V\) by the ratio \(\delta/\delta_{\rm new}\). These changes leave both operators unchanged, and \(\delta_{\rm new}\to0\). The additive count there is also \(o(t')\). This refutes a universal count lower bound by a positive constant times the window width at that power. The argument works just as well for any fixed positive prefactor on \(\delta_{\rm new}^q\), since the powers in §1 have strict slack.

Even without adjusting the contrast allowance, one can select a much shorter subinterval of the interval in (N1) with the same small relative count, by averaging translates or by partition into disjoint equal intervals with harmless changes of their lengths. This last observation alone would not fix the center.

For the actual location of spectrum, suppose \(4/3<q<3/2\). In the additive operator at the stated center, the nonzero transfers are of length at most \(3\gamma\) or at least \(2-3\gamma^2\). We have \(\gamma\le\sqrt\delta\) for all sufficiently large \(m\), by the choice of \(A\). Apply the proof of (V1) in [winding.md](winding.md) directly to the distance to the spectrum at this center (if it is zero, nothing is required). That proof up to the last use of \(w\le4g\) gives distance \(O(\delta^{3/2})=o(\delta^q)\). A unit approximate eigenvector there, multiplied by \(M_0^{1/2}\), gives distance at most that bound divided by \(1-\delta\) from 1 in the weighted spectrum. Thus the examples do not have a gap containing the small interval in question. A very low integrated count is compatible here with a genuine spectral point inside.

## 12. Checks, scope and sources

**Numerical.** The finite tests and their recorded outputs are in the scripts and output directories.

* check_density_slow.py tests the transverse envelope and the covariances, response of the two selected block harmonics, the probability-measure tests, estimates at large transfer, the graph count and entropy. A preliminary test of the Fourier coefficient map with bound \(1/M\) failed. The block normalization in (N5) gives \(\sqrt B/M\), and this larger bound passed.
* check_density_matrix.py tests the sign moments and Gaussian derivative estimate, quadratic decoupling, rearrangements of matrix indices, angular and radial restrictions, the diagonal shift and the variance arguments.
* check_density_join.py tests the two elimination maps and their errors, the phase comparison, the small axial matrices, the transverse cutoff, Jacobian and separation of powers.

These computations cover small instances of the individual mechanisms. They do not simulate the exceptionally large global period in the proof.

**Heuristic / limitations.** The count estimate leaves two types of possible channels, those near angular edges and centers, and those near discarded transverse labels. Simply ignoring the leftover channels when claiming a gap would be invalid. The winding result explains why the leftover spectrum is consequential in this example. A direct sum of operator norms over the sectors in the global perturbation would also be too large, and treating the fast centers as independent of the slow potentials would undermine the concentration argument. We used the uniform shifted test (N15) to avoid that independence requirement. This example concerns dimension two only.

**Sources.** The operator background is the one in [NOTES.md](NOTES.md). The use of a circle representation is motivated by the supplied attempt B §3.5, as in [mirrors.md](mirrors.md). The response, concentration and counting estimates used here have been derived in this file. No theorem about random localization, inverse spectra or random matrix norms is assumed.
