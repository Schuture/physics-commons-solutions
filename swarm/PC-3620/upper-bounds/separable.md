# A transport integral for a Hermitian pencil and a square bound for separable media

**Proved.** In either scalar dimension of the problem, if \(V\) is a sum of functions of two orthogonal groups of coordinates, then **every gap has relative width at most \(195\delta^2\)** for \(0<\delta\le1/2\). One group may be two-dimensional and need not itself be separable. There is no restriction on slow frequencies or the lattice. An auxiliary result for an ordinary additive Schrödinger potential in dimensions 1 through 3 controls the measure of energies farther than \(t\) from its spectrum at order \(\|W\|_\infty^2/t\) on a fixed positive interval. The proof uses the evolution of a finite Hermitian matrix, including a complex-parameter estimate of a minor. It is independent of the angular decompositions in the other proofs.

All assertions in §§1–4 are **proved**. We use the normalization, spectrum and Fourier conventions of [Part I](NOTES.md).

## 1. A finite-matrix inequality

Let \(V_0=\operatorname{diag}(v_1,\ldots,v_m)\) with real entries and let \(A\) be any Hermitian matrix. Set \(U(x)=\exp(-iS(A+2xV_0))\), \(S>0\). We first show
\[
    \int_{\mathbb R}\sum_{i,j}|v_i-v_j|\,|U(x)_{ij}|^2\,dx
                     \le \pi S\sum_{i\ne j}|A_{ij}|^2 .          \tag{A1}
\]
The size and the separation of the diagonal velocities play no role in the constant.

Reorder with \(v_i\) nonincreasing and take a cut \(v_k>v_{k+1}\), with \(J=\{1,\ldots,k\}\). Write \(A_J\) for a principal submatrix, and similarly for other matrices. In the closed upper half-plane consider the entire function
\[
   f(z)=\exp\!\left(iS\operatorname{tr}(A_J+2z(V_0)_J)\right)
                 \det U(z)_J .
\]
We claim \(|f(z)|\le1\) there. On the \(k\)-th exterior power the induced generator \(d\Gamma(G)\) for any \(G\) acts by applying \(G\) to one factor of a wedge at a time and summing the results. Differentiating the wedge of the evolved vectors verifies the evolution formula with this generator. In the orthonormal basis of ordered index sets the matrix element of the induced evolution at the vector \(e_J\) is \(\det U(z)_J\), by multilinearity and alternation. Thus \(f(z)\) is the same element after subtracting the scalar \(\operatorname{tr}(A_J+2z(V_0)_J)\) from the induced generator. Its imaginary part as a generator is \(2\operatorname{Im}z\) times a diagonal matrix with all entries nonpositive, since the top \(k\) velocities have largest sum. The derivative of the squared norm in time is twice the expectation of this imaginary part, giving the contraction claim.

Moreover
\[
          \lim_{y\to\infty} -2y\log|f(iy)|
              = S\sum_{i\in J,j\notin J}\frac{|A_{ij}|^2}{v_i-v_j}.
                                                                    \tag{A2}
\]
To prove it, in the decomposition into \(e_J\) and its complement, the shifted generator at \(iy\) is
\[
    \begin{pmatrix}0&b^*\\ b&C-2iyD\end{pmatrix},\qquad
      C=C^*,\quad D\ge(v_k-v_{k+1}) I .
\]
Here \(D\) is the diagonal loss of velocity sum. The coordinates of \(b\) are zero except for replacements of a single \(i\in J\) by \(j\notin J\), where they are \(\pm A_{ji}\) and the loss is \(v_i-v_j\). Denote the first component at time \(s\) of the evolution from \(e_J\) by \(a_y(s)\). The equation for the other components gives
\[
   a'_y(s)=-\int_0^s b^*\exp((-2yD-iC)u)b\,a_y(s-u)\,du.
\]
The exponential is bounded by \(\exp(-2y(v_k-v_{k+1})u)\), again by differentiating squared norms. Thus \(a_y\to1\) uniformly on \([0,S]\), since \(|a_y|\le1\) and \(a_y(0)=1\). Changing variables \(u'=yu\) and using the same integrable bound gives \(y a'_y(s)\to-b^*D^{-1}b/2\) for every \(s>0\), with uniform bound on this interval. Integrate to \(S\) and use \(\log|1+u|=\operatorname{Re}u+O(|u|^2)\) at zero to get (A2).

The half-plane estimate used next is
\[
     \int_{\mathbb R}\frac{y}{\pi(x^2+y^2)}(-\log|f(x)|)\,dx
                 \le-\log |f(iy)|.
\]
Here are details. Map the disk to the upper half-plane by \(z=iy(1+w)/(1-w)\). For the composed function \(g\), the function \(\tfrac12\log((|g|^2+\epsilon)/(1+\epsilon))\) has nonnegative Laplacian, namely \(2\epsilon |g'|^2/(|g|^2+\epsilon)^2\). Its circular mean is at least its value at zero, by integrating the Laplacian over disks to obtain nonnegative radial derivative of the mean. Let the radius increase to one by bounded convergence for fixed \(\epsilon>0\). Except at \(w=1\) the boundary values follow by continuity. Uniform circle measure becomes the displayed weight by the change of variable \(x=-y\cot(\arg w/2)\). Negate and let \(\epsilon\) decrease to zero by monotone convergence.

Multiply by \(2\pi y\) and let \(y\to\infty\), using monotonicity on the left and (A2). On the real axis the singular values \(s_l\) of \(U(x)_J\) are at most one, and
\[
   \sum_{i\in J,j\notin J}|U(x)_{ji}|^2
      =\sum_l(1-s_l^2)\le -2\log|f(x)|.
\]
The reverse sum is equal to this one by unitarity. Take \(J=\{i:v_i>\mu\}\), integrate the bound for both sums over \(\mu\), and use the length \(v_i-v_j\) that separates each strictly ordered pair. This cancels the denominator of (A2) and proves (A1), including repeated velocities.

## 2. Energies far from the spectrum

Consider \(H_W=-\Delta+W\) in dimension \(d\in\{1,2,3\}\), with real periodic \(W\), \(\|W\|_\infty\le \epsilon\). Here the potential is **independent of the energy**. Write \(b_d\) for the volume of the unit ball. Let \(0<a<K\), let \(I\) be a bounded positive energy interval and assume
\[
              c_0=(K-a)^2-\sup I-\epsilon>0.
\]
For \(k\) in a reciprocal cell use the finite set of labels with \(|k+n|\le K\). Keep this set fixed while varying \(x\in[-a,a]\). Compress the fibre with momenta \(k+n+x{\bf e}_1\) to this set. Its matrix is
\[
          A(x)=A(0)+2xV_0+x^2 I_m,\qquad v_n=(k+n)_1 .
\]
Use \(\lambda_j(x),u_j(x)\) for its eigenvalues and any orthonormal eigenbasis. Sums over spectral subspaces mean basis-independent matrix square sums.

If \(E\in I\) and \(\operatorname{dist}(E,\sigma(H_W))>t+\epsilon^2/c_0\) for \(t>0\), then \(A(x)\) has distance at least \(t\) from \(E\), for almost every \(k\) and all \(x\in[-a,a]\). Indeed the compression of the full operator minus \(E\) to the complementary labels has lower bound \(c_0\). The argument of (S3), or just adding the vector that cancels the complementary output, gives the desired estimate with error \(\epsilon^2/c_0\). The full-space lower bound holds on almost every fibre for each fixed shift, by applying it to all finite rational vectors on arbitrary measurable subsets, then using their graph density in the diagonal domain. Take a countable dense family of shifts and use continuity of the finite matrix. The same assertion can be used for all the indicated \(E\) by a countable dense selection and continuity, or by integration in \(E\).

In this range of \(E\) let \(P(x)\) project onto \(\lambda_j(x)<E\) and let \(N=\operatorname{tr}P\). At every such \(k\) define
\[
   \mathcal S(k,x,E)=
       \sum_{\lambda_j<E<\lambda_l}
       \frac{|\langle u_l,V_0 u_j\rangle|^2}{\lambda_l-\lambda_j} .
\]
We have
\[
   \partial_x^2\operatorname{tr}((A(x)-E)P(x))=2N-8\mathcal S(k,x,E).
                                                                    \tag{A3}
\]
In fact the finite spectral projection is smooth by integrating the matrix resolvent round the separated lower spectrum, as follows by diagonalization. Its derivative is off diagonal in the two spectral subspaces by differentiating \(P^2=P\), and the \(lj\) entry across the gap is \(\langle u_l,A'u_j\rangle/(\lambda_j-\lambda_l)\) by differentiating \(AP=PA\). Thus the first derivative is \(\operatorname{tr}(A'P)\), and another differentiation gives (A3).

The following two estimates bound the dimension term and the boundary term. The integrals in \(k\) are on the reciprocal cell.
\[
 \begin{split}
     \int N\,dk&\ge b_d(E-\epsilon)_+^{d/2},\\
     \left|\int\operatorname{tr}((V_0+x)P(x))\,dk\right|
        &\le b_d\,D_d(E,\epsilon).
 \end{split}                                                       \tag{A4}
\]
For the first use the subspace of free diagonal energies less than \(E-\epsilon\), where the perturbed quadratic form is strictly below \(E\). Its momenta are retained by the choice of \(K,a\). Integrate its dimension by unfolding. For the second, the corresponding free projection below \(E\) gives zero after unfolding, by oddness on the ball. At each momentum \(\xi=k+n+x{\bf e}_1\), the difference of the two diagonal projection entries is at most \(\min(1,\epsilon^2/(|\xi|^2-E)^2)\) in absolute value. Indeed the standard basis vector there has residual at most \(\epsilon\) for \(A(x)\) at its free energy, so this follows by expanding in the eigenbasis. Thus one may take
\[
     D_d(E,\epsilon)=\frac1{b_d}
      \int_{|\xi|\le K+a}|\xi_1|\min(1,\epsilon^2/(|\xi|^2-E)^2)\,d\xi .
\]
For \(d=1,2\) one can bound this respectively by
\[
       2\epsilon,\qquad (8\sqrt E+(32/3)\sqrt\epsilon)\epsilon/\pi. \tag{A5}
\]
Indeed in the coordinate \(y=|\xi|^2\) the densities of \(|\xi_1|d\xi\) are 1 and \(2\sqrt y\). Extend the integral of the minimum in \(y-E\) to the line, where it has integral \(4\epsilon\). Its integral with factor \(\sqrt{|y-E|}\) is \((16/3)\epsilon^{3/2}\). Use \(\sqrt y\le\sqrt E+\sqrt{|y-E|}\).

Integrating (A3) now gives
\[
 \int_{-a}^a\!\int\mathcal S(k,x,E)\,dk\,dx
    \ \ge b_d\,c(E),\qquad
 c(E)=\tfrac14\left(2a(E-\epsilon)_+^{d/2}-2D_d(E,\epsilon)\right).
                                                                  \tag{A6}
\]
We can always use the positive part of \(c(E)\).

## 3. An integrated bound independent of period

Set \(G=\{E\in I:\operatorname{dist}(E,\sigma(H_W))>t+\epsilon^2/c_0\}\). We claim
\[
                    \int_G c(E)_+\,dE
                     \le \frac{\pi K^{d+1}}{2t}\epsilon^2 .        \tag{A7}
\]
Indeed at any \(k,x\) the two eigenvalues straddling \(E\in G\) have distance at least \(2t\). The length in \(G\) for a given ordered pair is at most the eigenvalue distance. Therefore integrating the left side of (A6) in \(E\in G\) costs at most
\[
   \frac12\int_{-a}^a\!\int
     \sum_{|\lambda_l-\lambda_j|\ge 2t} |\langle u_l,V_0 u_j\rangle|^2
              \,dk\,dx .
\]
To bound the sum, use the Hilbert–Schmidt square of the commutator \([V_0,\exp(-iS A(x))]\). In the eigenbasis the summands are the same matrix squares with factors \(2(1-\cos(S(\lambda_l-\lambda_j)))\). Averaging \(S\) uniformly in \([0,1/t]\) gives a factor at least one on the indicated pairs, since \(|\sin u/u|\le1/2\) for \(|u|\ge2\).

In the original momentum basis the commutator square has the integrand of (A1) with \(|v_i-v_j|^2\) in place of \(|v_i-v_j|\), since the scalar phase from \(x^2\) drops out. The extra factor costs at most \(2K\). The sum of squares of the off-diagonal entries of \(A(0)\) is at most \(m\epsilon^2\) by the potential norm. Thus after integration in \(x,k\) the bound is \(2K\pi S b_d K^d\epsilon^2\), since \(\int m\,dk=b_d K^d\). Averaging in \(S\) and dividing by \(2b_d\) proves (A7).

For example if \(\epsilon\le1/2048\), in all three dimensions we have
\[
 \left|\{E\in[1/4,3/2]:
         \operatorname{dist}(E,\sigma(H_W))>t+2\epsilon^2\}\right|
                 \le1300\,\epsilon^2/t .                          \tag{A8}
\]
Use \(K=2,\ a=1/2\). In (A4) bound \(|\xi_1|\le K+a\), and on \(\big||\xi|^2-E\big|\le1/8\) use \((d/2)y^{d/2-1}\le2\). For the rest use the original integration region \(|\xi-x{\bf e}_1|\le K\) in the proof of (A4), of volume \(b_d K^d\). Thus one can use \(D_d\le(K+a)(8\epsilon+64K^d\epsilon^2)\) in (A6), giving \(c\ge.02\) on the whole interval. Then (A7) and \(1/c_0\le2\) give (A8).

## 4. Separable media in the question

Suppose that in some orthogonal coordinates in either \(d=2\) or 3, \(V=V_1(x')+V_2(x'')\) almost everywhere, with the two groups of positive dimensions. Each summand can be taken bounded, by fixing an admissible value of the other variable by Fubini. To obtain a full-rank period lattice on each subspace, observe that for every original lattice vector, translation by its projection changes the corresponding summand by a constant almost everywhere, by separation of variables. This constant vanishes by iterating and using boundedness. The projections span the subspace, so select a basis of periods. The same is true in the normalized coordinates of (1).

Center the two functions at the midpoints of their essential ranges. The half-ranges sum to at most one since the variables are independent. After moving the sum of the midpoints to the energy side, the operator \(H\) in (1) is
\[
         H_{W_1}\otimes I+I\otimes H_{W_2} - E_*,
     \qquad |E_*-1|\le e,\quad
        \|W_i\|_\infty\le\epsilon_i,\qquad \epsilon_1+\epsilon_2\le e .
\]
Here \(e=\delta\). The spectrum of the sum contains all sums of spectral points of the factors. Indeed by spectral calculus at each such point there are unit vectors in the operator domain with residual tending to zero. Their tensor products lie in the full Laplacian domain by the Fourier formula, and the two residuals add by the triangle inequality.

Assume \(e\le1/96\). Label a one-dimensional factor by 2, so factor 1 has dimension 1 or 2. Use \(I=[.15,.85],\ a=.45,\ K=1.45\) and
\[
       t_i=88 e\,\epsilon_i,\qquad
       G_i=\{E\in I:\operatorname{dist}(E,\sigma(H_{W_i}))
                            >t_i+8\epsilon_i^2\}.
\]
A zero \(\epsilon_i\) gives an empty \(G_i\). Otherwise use (A7). We have \(1/c_0<8\). Divide the \(i\)-th estimate by \(K^{d_i+1}\), where \(d_i\) is its dimension. The sum of the resulting bounds is at most \(\pi/176\).

For \(E\in[.17,.83]\), the complementary energy \(E'=E_*-E\) belongs to \(I\). Both weights \(c_1(E)/K^{d_1+1}\) and \(c_2(E')/K^2\) are bounded below by
\[
 \frac{.225}{K^3}
   \begin{cases}
       E-.08,& E\le.70,\\
       .48,& E>.70.
   \end{cases}                                                    \tag{A9}
\]
For dimension two, (A5) gives \(D_2\le 2.75\epsilon_1\), hence \(c_1(E)/.225\ge E-(1+5.5/.9)/96>E-.08\). In dimension one \(K c_1(E)/.225\ge K(\sqrt{E-1/96}-4/(.9\cdot96))\ge E-.08\) by \(\sqrt{E-1/96}\ge E-1/96\). For the complementary factor, \(K c_2(E')/.225\ge K(\sqrt{1-E-2/96}-4/(.9\cdot96))\). At \(E=.70,.83\) this exceeds .62 and .48 respectively, proving (A9) by monotonicity. Here \(c_i\) denotes (A6) for factor \(i\), and \(D_d\) is indexed by dimension.

The integral of (A9) is at least
\[
         \frac{.225}{K^3}\big(.53(.435-.08)+.13\cdot.48\big)
              >\frac{\pi}{176}.
\]
Thus for some \(E\) neither \(E\in G_1\) nor \(E'\in G_2\) holds, since the two integrated bounds together are smaller. Using the sum of spectra gives
\[
           g\le t_1+t_2+8(\epsilon_1^2+\epsilon_2^2)\le96e^2 .
\]
Equation (1) gives \(w\le195e^2\). For \(1/96\le e\le1/2\), \(w/e^2\le 2/(e(1-e))\le195\) from (1) directly. This proves the stated separable bound.

## 5. Checks and provenance

**Numerical.** See check_transport_sum.py and the stored output. I tested the minor and exterior-coordinate identities for Hermitian matrices including repeated velocities, the half-plane contraction, the leading term at imaginary infinity, integrated transport over finite ranges, the pressure derivative, the diagonal mismatch and the two sets of constants. The integral tests use finite quadratures only.

**Heuristic / limitations.** Energy averaging in (A7) controls the total length of exceptional energies. Without a separable sum it gives no pointwise square estimate. Also (A7) is for an additive Schrödinger operator. For the relative width theorem in §4 I used it at the fixed normalized midgap energy of the original weighted problem, varying the energies of the two additive factors.

**Sources.** The pressure identity was suggested by the sum-rule calculation in the supplied attempt C, §5.2. Here it is proved on a fixed finite label set, including the boundary correction after integration. All minor, exterior-power and half-plane estimates are proved above. The only operator prerequisites are the ones opened and cited in Part I.
