# Scalar wave corrections for sparse or smooth Fourier series

**Theorem 34 (proved).** Use the scalar problem of [NOTES.md](NOTES.md), \(d=3\) or \(2,\ 0<\delta\le1/2\). Fix \(0<p<1\), and set
\[
    A_p=\Big(\sum_{q\ne0}|v_q|^p\Big)^{1/p},\quad
    b=\delta A_p,\quad \tau=p/(1-p),\qquad
    C_p=\exp\left(\frac{2^{-\tau}}{1-2^{-\tau}}\right).
\]
Assume \(0<b<\infty\). The constant case has no gap. In three dimensions if \(b\le1\) and \(128 b\log(e/b)\le1\), then
\[
        w\le 3\cdot10^4 (1024 C_p)^{1/\tau}
                        \big[b\log(e/b)\big]^{1+1/p}.              \tag{Y1}
\]
In two dimensions if \(b\le1/256\), then
\[
             w\le2000 (64 C_p)^{1/\tau} b^{1+1/(3p)}.             \tag{Y2}
\]
For \(d=2,\ p=1\) the bound \(2000 b^{4/3}\) holds in the same range. Outside the smallness ranges one may always use \(w\le4\delta\). There is no restriction on the frequencies. For instance (Y1) gives power three up to logarithms for uniformly bounded \(A_{1/2}\). Below we also give stretched exponential estimates for arbitrary linear deformations of a scalar profile with exponentially or stretched exponentially decaying Fourier coefficients, and sharper rates in Theorem 2's finite-mode case.

**Idea.** Label products by formal integer sums of frequencies. Give each label a multiplicative cost, and avoid the small denominators only for labels of low cost. For all others, clip the inverse at the same threshold and solve a nonlinear equation for the entire differentiated phase by contraction. The missing linear terms are small on average in direction, and products on the missing labels are small by their cost. All assertions through §4 are **proved**.

## 1. Formal labels and an estimate

Let \(\mathcal M\) be the group of finitely supported integer vectors on a finite or countable index set, and let \(m\mapsto q_m\) be an additive map into the reciprocal lattice. We permit different labels for the same momentum. Suppose
\[
            V-v_0=\sum_{m\in\mathcal M} f_m e^{i q_m\cdot x},
       \qquad f_m=0\text{ if }q_m=0,\qquad \sum_m |f_m|<\infty .
\]
Take \(W_m\ge1\) with \(W_{i+j}\le W_i W_j\), and define \(\|g\|_W=\sum_m W_m |g_m|\) for scalar or vector coefficients. Use Euclidean length for each vector. Then \(\|g\cdot h\|_W\le\|g\|_W\|h\|_W\), where the product sums the bilinear dots of coefficients over ordered label pairs adding to each output label.

Set
\[
 \gamma=\begin{cases}1&d=3,\\1/2&d=2,\end{cases}
 \quad L(J)=\begin{cases}1+\log J&d=3,\\2\sqrt J&d=2.\end{cases}
\]
Choose \(J\ge1,\ R>0\), and numbers \(1\le J_m\le J\) on the nonzero coefficients. Require
\[
 \begin{split}
   \#\{m:W_m<R,\ q_m\ne0\} &\le J^\gamma/8,\qquad
             \sum_{f_m\ne0,\ J_m<J}J_m^{-\gamma}\le1/8,\\
   C&=\sum_m W_m |f_m| L(J_m)<\infty,\qquad
                           \delta J C\le1/64 .
 \end{split}                                                        \tag{Y3}
\]
An upper bound for \(C\) may always replace it if the same smallness holds. Then, writing \(A_R=\sum_{W_m\ge R}|f_m|\),
\[
               w\le8\left(8\delta J^{-\gamma} A_R+
                                \frac{(16\delta C)^2}{R}\right).    \tag{Y4}
\]

Put \(r=\sqrt{1+\delta v_0}\), \(k=rn\), where \(n\) is uniform on the unit sphere or circle. For \(q\ne0\) write \(d_q=|q|+2k\cdot\widehat q\), where the hat denotes unit direction. For \(u\ge1\) the estimates of §§3–4 of NOTES.md give
\[
  \Pr(|d_q|^{-1}>u)\le u^{-\gamma},\qquad
             \mathbb E\min(J_m,|d_q|^{-1})\le L(J_m).
\]
The second follows by integrating the first and using probability at most one below 1. Take \(n\) with all the following properties.

* For every label with \(W_m<R,\ q_m\ne0\), we have \(|d_{q_m}|^{-1}\le J\). For each nonzero coefficient with \(J_m<J\) it is at most \(J_m\).
* \(\sum_m W_m |f_m|\min(J_m,|d_{q_m}|^{-1})\le 8C\).
* The sum of \(|f_m|\) on \(W_m\ge R,\ |d_{q_m}|^{-1}>J\) is at most \(8J^{-\gamma}A_R\).

Indeed the two exclusions in the first item each cost at most \(1/8\) by (Y3), and the last two conditions each fail with probability at most \(1/8\) by their expectations. Terms with zero coefficients are omitted in the last two tests. These arguments apply to countable sums by monotone convergence.

## 2. The clipped equation and the real wave vector

Call the labels with \(q_m\ne0,\ |d_{q_m}|^{-1}>J\) deleted, and let \(P_{\rm del}\) select them. Define the real-linear map \(T\) on scalar coefficients by
\[
 (T a)_m=\begin{cases}
       0 &m\text{ deleted},\\
       n\operatorname{Re}a_m/(2r)&q_m=0,\\
       \widehat q_m\,a_m/d_{q_m}&\text{otherwise}.
       \end{cases}
\]
Its norm on the weighted space is at most \(J\), and \(\|Tf\|_W\le8C\). Thus
\[
                            g=T(\delta f-g\cdot g)                   \tag{Y5}
\]
has a solution of norm at most \(16\delta C\). Indeed the right side maps that closed ball to itself since \(8\delta C+J(16\delta C)^2\le12\delta C\), and its Lipschitz constant there is at most \(32J\delta C\le1/2\). Iterate from zero and sum the geometric bounds on differences, using completeness of weighted absolute sums.

Let \(a=\delta f-g\cdot g\). On interpreting the coefficients as physical functions we have \(g=\beta+D F\) with \(\beta\) the real sum on \(q_m=0\), and \(D=-i\nabla\). Indeed the other coefficients are parallel to \(q_m\), and the scalar primitive on the undeleted ones has coefficients \(a_m/(|q_m|d_{q_m})\). This gives a twice continuously differentiable periodic function. For a fixed lattice the lengths \(|q_m|\ne0\) have a positive minimum, and at high frequencies \(|q_m|/|d_{q_m}|\le 1+2rJ\). All the series through second derivatives converge absolutely. None of these regularity checks requires estimates uniform in lattice spacing.

Now take \(u=\exp(i(k+\beta)\cdot x+F(x))\). As in §4 of NOTES.md,
\[
      (D^2-1-\delta V)u/u
          =(2k+D)\cdot g-a=-P_{\rm del}a+i c_0
\]
in physical variables for some real \(c_0\). Any imaginary constants, including those from nontrivial labels mapped to zero, are taken together here. Integration against \(|u|^2\) gives \(|c_0|\le\|P_{\rm del}a\|_\infty\) by reality of the quadratic form, since the wave vector is real. The latter supremum is bounded by
\[
    \delta\sum_{\rm deleted}|f_m|+
        R^{-1}\|g\cdot g\|_W\le 8\delta J^{-\gamma}A_R+(16\delta C)^2/R .
\]
Use (4) of NOTES.md, with \(2/(1-\delta)\le4\), to obtain (Y4).

## 3. A power-summable sequence

For \(p<1\), finiteness of \(A_p\) implies absolute summability (normalize by \(A_p\) so each modulus is at most 1). Index the occupied pairs by \(j\), choose one \(q_j\) per pair and use \(q_m=\sum_j m_j q_j\). The coefficient \(f\) has just the two given coefficients at the positive and negative unit labels per index. Put
\[
       w_j=2(A_p/|v_{q_j}|)^{1-p},\qquad W_m=\prod_j w_j^{|m_j|}.
\]
These weights are submultiplicative. We have \(\|f\|_W=2A_p\) since the definition of \(A_p\) counts both signs. Also
\[
 \sum_m W_m^{-\tau}=\prod_j\frac{1+w_j^{-\tau}}{1-w_j^{-\tau}}
                  \le C_p .
\]
Indeed \(\sum_j w_j^{-\tau}=2^{-\tau-1}\), each summand is at most \(2^{-\tau}\), and the log of a factor with argument \(x=w_j^{-\tau}\) is at most \(2x/(1-x)\) by integration. Finite subsets exhaust the product and the sum. Thus (Y3)'s count holds with
\[
                  R=(J^\gamma/(8 C_p))^{1/\tau}.
\]
Take every \(J_m=J\), so \(C=2A_p L(J)\) and \(A_R\le 2 A_p/R\). Equation (Y4) gives
\[
               w\le(8/R)\big[16bJ^{-\gamma}+(32b L(J))^2\big]      \tag{Y6}
\]
provided \(2b J L(J)\le1/64\).

In 3D take \(Y_b=\log(e/b)\), \(J=1/(128b Y_b)\). Then \(J\ge1,\ L(J)\le Y_b\), proving the smallness and giving (Y1) since \(2+1/\tau=1+1/p\). In 2D take \(J=(1/(256b))^{2/3}\). Here \(2b J L(J)=1/64\), \(J^{-1/2}\le 7b^{1/3}\) and \(4096 b^2 J\le102 b^{4/3}\). This proves (Y2). For the endpoint \(p=1\) in 2D take ordinary unweighted sums and \(R=1\), so no labels have weight below \(R\). Use the same \(J\) and \(C\le2A_1 L(J)\) in (Y4).

## 4. Profiles on a finite-dimensional torus

Suppose the labels have \(m\in\mathbb Z^k\) with \(k\ge1\), and that for \(0<\nu\le1,\ a>0\)
\[
                  \sum_m |f_m|\exp(a|m|_\infty^\nu)\le K.
\]
Here the subscript on \(|m|_\infty\) means the maximum of the coordinate moduli. These labels can be ordinary Fourier indices on a reference torus, even when the physical cell is subjected to an arbitrary invertible linear change of variables. Define
\[
 \begin{split}
   U_n&=(16\cdot3^k(1+n)^{k+2})^{1/\gamma},\\
   C_*&=K\,\sup_{n\ge1} L(U_n)e^{-a n^\nu/2},\qquad J=(64\delta C_*)^{-1},\\
   T_0&=(J^\gamma/8)^{1/k}/3 .
 \end{split}
\]
For \(0<64\delta C_*\le1\),
\[
       w\le 100\delta C_*\exp(-a T_0^\nu/2).                        \tag{Y7}
\]
The supremum defining the finite constant can be taken over integers. To prove this take \(W_m=\exp(a|m|_\infty^\nu/2)\), \(R=\exp(a T_0^\nu/2)\). Submultiplicativity follows from the triangle inequality and subadditivity of \(x^\nu\). The number of nonzero labels with \(|m|_\infty<T_0\) is at most \((3T_0)^k\) for \(T_0\ge1\) and zero otherwise. Use \(J_m=\min(J,U_{|m|_\infty})\) for nonzero coefficients. The second count in (Y3) now costs at most
\[
                   \sum_{n\ge1}\frac{(3n)^k}{16\cdot 3^k(1+n)^{k+2}}
                      \le 1/16 .
\]
Also \(C\le C_*\), and \(A_R\le C_*/R\) since \(L(J_m)\ge1\). Substitution in (Y4) proves (Y7). At fixed \(k,\nu,a,K\) the exponential thus uses a power \(\delta^{-\gamma\nu/k}\) with no logarithmic loss. In particular for a uniformly bounded smooth norm of this exponential type, no choice of shape or lattice stretching can attain any fixed power of the contrast.

**Proved, finite-mode improvement.** For at most \(N\ge1\) pairs take \(k=N\) with the unit labels of §3, \(W_m=\exp(|m|_\infty)\),
\[
 C_*=e\sqrt{2N}\,L((16N)^{1/\gamma}),\quad
 J=(64\delta C_*)^{-1},\quad T_0=(J^\gamma/8)^{1/N}/3.
\]
If \(T_0>1\), then
\[
                       w\le 2048(\delta C_*)^2 e^{-T_0}.            \tag{Y8}
\]
Indeed take \(R=e^{T_0}\) and \(J_m=\min(J,(16N)^{1/\gamma})\). The two counts in (Y3) hold as above, with the second bounded by \(2N/(16N)\), and \(C\le C_*\) by Parseval. All input labels have \(W_m<R\), so \(A_R=0\). This proves (Y8). Its power in the exponential is \(1/N\) in 3D and \(1/(2N)\) in 2D, improving those of (2).

## 5. Checks and limits

**Numerical.** [weighted_phase.py](scripts/weighted_phase.py) tests the angular tails, weighted product and contraction, clipping, deleted terms, and the counting and power estimates. It uses a finite box in label space, also bounding as errors all quadratic terms outside the box. The tests include a nearly singular map and one with seven labels mapped to zero. For more visible residuals they protect extra small labels by searching for a suitable direction. The largest measured residual to bound ratio before adding back the imaginary constant was below .252. The weighted product-count ratio reached 1 to printed precision. See the [output](output/weighted_phase.txt) and also order_test.py for the use of zero labels.

**Limit.** The estimates are uniform only under the indicated power-sum or weighted hypotheses. A bound on the mean square alone gives neither. The scalar identity in (Y5) uses a gradient of a single exponential and does not cover the Maxwell polarization terms.
