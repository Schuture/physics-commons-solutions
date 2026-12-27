# 3. Infinite products, twisted circles and a reflectionless test

**Proved.** This file supplies the one-dimensional spectral arguments, including the support step of Kotani theory. This avoids having to apply a discrete Schrödinger theorem to a Sturm–Liouville weight or to atoms. The first subsection also applies to the cocycles in higher dimensions.

## 3.1 Growth rate

For a continuous cell matrix on a compact product of independent identically distributed labels, with determinant one and bounded norm and inverse, put
$$
 \gamma=\lim_{n\to\infty}\frac1n\mathbb E\log\|M_{n-1}\cdots M_0\|
        =\inf_{n\ge1}\frac1n\mathbb E\log\|M_{n-1}\cdots M_0\|.
 \tag{3.1}
$$
Use the Euclidean operator norm. Existence and the infimum formula follow by subadditivity, dividing a long word into fixed-length blocks and a remainder. For completeness this is also the almost sure limit. Write $f_n$ for the normalized log norm, bounded between zero and $C$. Its liminf is shift invariant by bounded endpoint ratios, hence a constant $\alpha$ almost surely. For $\delta>0$ the closed event $f_j\ge\alpha+\delta$ for all $j\le m$ has probability tending to zero with $m$. Its upper frequency is at most its probability almost surely. Indeed majorize its indicator by continuous functions decreasing to it. For continuous functions the time average converges to the integral by uniform finite-coordinate approximation and the ordinary strong law in residue classes with disjoint input blocks. The bounded independent case of that law follows by the fourth-moment bound $O(n^2)$ for centered partial sums and summation of tail probabilities. Outside the closed event greedily use a block of length $j\le m$ with $f_j<\alpha+\delta$, and on the event use one cell. Subadditivity bounds the limsup by $\alpha+\delta$ plus $C$ times the upper frequency, as the last $m$ sites cost $O(m/n)$. Send $m$ to infinity and $\delta$ to zero. Bounded convergence proves the assertion. This reasoning only uses continuous matrix sampling, even if the underlying positions predict one another. Uniformly bounded endpoint changes of basis have no effect.

For a physical one-channel real unimodular transfer $T$ in equal-lead coordinates in which the waves are $(1,\pm i)$, solving the two matching equations gives
$$
 \mathcal T=\frac{4}{\|T\|_F^2+2}.
 \tag{3.2}
$$
Indeed the inverse transmission amplitude up to phase is a diagonal entry in the traveling basis, with squared modulus $((T_{11}+T_{22})^2+(T_{12}-T_{21})^2)/4$. Thus $\mathcal T\le1$. With bounded cell endpoint changes the almost sure power rate is $2\gamma$. A random cut through a cell costs just such a change.

## 3.2 Complex energy

Write the physical equation from (2.1) as
$$
 -u''+Q u=z w u,\qquad
 (Q,w)=(W\rho,1)\ \text{or}\ (0,1+\lambda I).
 \tag{3.3}
$$
The weight is bounded above and below by positive constants. We work first at cell boundaries in $(u,u')$ coordinates. Use $z=E+i\eta$, $\eta>0$. On compact energy ranges all one-cell transfers, their inverses and energy derivatives are bounded. This follows by using the interval transfer with entries $\cos(d\sqrt z),\sin(d\sqrt z)/\sqrt z,-\sqrt z\sin(d\sqrt z),\cos(d\sqrt z)$, changing $z$ inside a slab or inserting the point jump. The matrices are entire. Uniformly for data $v$ at a boundary,
$$
 c\|v\|^2\le\int_{\rm cell} w|u|^2\le C\|v\|^2,\qquad
 (\operatorname{Im}\bar u u')'=-\eta w|u|^2 .
 \tag{3.4}
$$
The lower bound follows already on a fixed positive host subinterval by uniqueness and compactness. The flux has no jump.

The forward projective map sends the closed lower slope half-plane (including infinity) strictly inside that half-plane by (3.4). Backward maps do this for the upper half-plane. In a disk coordinate each image is contained in a disk of radius $\rho<1$ about zero uniformly on compact subsets of the upper energy half-plane. Such a holomorphic map contracts the disk length element $|dz|/(1-|z|^2)$ with Lipschitz upper bound $\rho$. Divide the map by $\rho$, apply the Schwarz lemma after taking source and target points to zero by disk automorphisms, and rescale. Thus from the infinite past and future there are unique limiting rays, analytic in $z$ and continuous in the labels. Denote their slopes by $-m_-$ and $m_+$ respectively. Both $m$'s take values in the upper half-plane. Propagate to $x$ inside a cell taking one-sided values at atoms. On compact subsets of the upper energy half-plane the angles between these two lines are bounded away from zero, also inside a cell by bounded condition numbers. Their fluxes in modulus are comparable to the squared norm and $|u|^2$. The past ray grows exponentially forward and the future ray decays by (3.4). Thus $\gamma(z)$ is the expectation of the one-cell log stretch of the past ray. Equivalently take the log change of any nonzero coordinate comparable in modulus to the norm on this stationary ray. The boundary log factors telescope. These facts follow by decomposing the product along the separated rays, with bounded condition numbers for each fixed $\eta>0$.

Use $\langle f\rangle=\mathbb E\int_0^1 f(x)\,dx$ and $a_\pm=\operatorname{Im}m_\pm$. Then
$$
 \frac{\gamma(z)}{\eta}=\frac14\left\langle w\left(\frac1{a_+}+\frac1{a_-}\right)\right\rangle,
 \qquad
 \partial_\eta\gamma(z)=\left\langle w\,\operatorname{Im}\frac{-1}{m_++m_-}\right\rangle .
 \tag{3.5}
$$
For the first formula use the log derivative of the two flux magnitudes and average. The two rates are opposite by determinant one. To see the second identity approximate the labels by periodically repeating a word of $n$ independent labels, **recomputing** (1.2) on the period. The laws converge on finite coordinates and all continuous observations on the compact label space. In a periodic sample let $\Lambda$ be the growing multiplier of period transfer $P_n$. The log norm rate is $n^{-1}\log|\Lambda|$, also the cell average of the log stretch on the growing ray. Taking expectations gives convergence to $\gamma(z)$ locally uniformly off the real line. The rate is harmonic there (use complex conjugation below the axis), as is the limit. For the logarithmic derivative differentiate the growing solution $u_-$ in $z$, using a locally analytic normalization. With $[f,g]=fg'-f'g$, one has
$$
 [u_+,\partial_z u_-]'=-w u_+u_- .
$$
The integral over a period gives $(\Lambda'/\Lambda)[u_+,u_-]=-\int_0^n w u_+u_-$. The derivative brackets have no jump because the physical jump is independent of $z$. Dividing by the Wronskian gives the second equality in (3.5) for periodic cell averages. Harmonic convergence gives convergence of derivatives by the interior mean-value formula. The right sides converge as well by continuity of the rays and bounded convergence in the cell integrals, since only finitely many interfaces move.

## 3.3 A measure controlling the boundary limit

On the periodically generated word of length $n$ impose twist $i$ on both $u,u'$ across the ends. Write $\nu_n$ for the expected sum of unit atoms at these eigenvalues divided by $n$. They are simple. Indeed the real monodromy with eigenvalue $i$ has distinct eigenvalues $i,-i$ and the physical problem is self-adjoint in $L^2(w\,dx)$. More explicitly the energy form has derivative term $\int|u'|^2$ and point term $\int |u|^2dQ$, on $H^1$ functions with $u(n)=iu(0)$. Endpoint variation gives exactly the derivative twist and integration by parts gives the stated jumps. The bound per unit cell
$$
 |u(x)|^2\le \delta\int_{\rm cell}|u'|^2+C_\delta\int_{\rm cell}|u|^2
 \tag{3.6}
$$
follows by starting at a point of at most average squared modulus and integrating the derivative of $|u|^2$. Thus the form plus a fixed positive multiple of the weighted norm is equivalent to the $H^1$ norm. The compact embedding on a finite interval gives discrete eigenvalues, bounded below uniformly in $n$, and
$$
 \nu_n((-\infty,R])\le C(1+\sqrt{R_+}).
 \tag{3.7}
$$
For (3.7) the span below $R$ has $\|u'\|^2\le C(1+R_+)\|u\|^2$. Projecting onto the ordinary twisted Fourier modes up to this squared frequency gives an injection. These form arguments use only the compact self-adjoint spectral theorem applied to the shifted inverse. The counting principle used below is that the number below a level equals the maximum dimension of a subspace with Rayleigh quotient below it, by expansion in that eigenbasis. Restricting the form domain by $l$ linear conditions changes counts by at most $l$ by intersection.

For a subsequential vague limit $\nu$ of $\nu_n$, at every real $E$,
$$
 \partial_\eta\gamma(E+i\eta)=\int
       \frac{\eta}{(x-E)^2+\eta^2}\,d\nu(x),\qquad
 \gamma(E+i\eta)-\gamma(E)
   =\tfrac12\int \log\left(1+\frac{\eta^2}{(x-E)^2}\right)d\nu(x).
 \tag{3.8}
$$
Such limits exist by (3.7), for example by a diagonal selection of distribution functions. Here is a proof that also fixes boundary values.

For one period the characteristic determinant is $\det(P_n-iI)=-i\operatorname{tr}P_n$. At nonreal $z$ its logarithmic derivative is minus the trace of the twisted resolvent. To check the identity let $T(x,y)$ be the transfer from $y$ to $x$, $e_1,e_2$ the coordinate vectors. Then $P_n'=-\int T(n,x)e_2 e_1^T T(x,0)w(x)\,dx$. In the derivative of the log determinant the integrand after removing $-w$ is
$$
 e_1^T T(x,0)(P_n-iI)^{-1}T(n,x)e_2 .
$$
This is the diagonal of the Green kernel against $w\,dx$ by variation of constants, since the additional triangular term is $-\mathbf1_{y<x} e_1^T T(x,y)e_2$, zero on the diagonal. This kernel is continuous even through the jumps in derivatives. Its trace equals the integral of its diagonal, as seen by compressing to step functions on successively finer meshes, using continuity for the integrals and absolute summability of inverse spectral distances from (3.7) for each sample. Thus the $\eta$ derivative of normalized expected log modulus is the Poisson integral of $\nu_n$ in the first formula of (3.8). The log moduli converge locally uniformly upstairs to $\gamma(z)$, since $\operatorname{tr}P_n=\Lambda+\Lambda^{-1}$ and $|\Lambda|$ grows uniformly exponentially there. Passing to the limit, (3.7) controls the tails. This proves the derivative formula.

Its right side is nonnegative. To identify the limit from above, $\gamma$ defined by (3.1) on the entire plane is upper semicontinuous as an infimum of continuous functions and has the sub-mean inequality on circles. Indeed the log norms of the analytic products have that inequality by testing a scalar matrix element maximal at the center, then use bounded convergence after normalization. For any fixed $\eta>0$ the mean on a sufficiently small circle about $E$ is at most $\sup_{|s-E|\le r}\gamma(s+i\eta)$ by monotonicity and conjugation, ignoring two points. Sending radius $r$ to zero gives $\gamma(E)\le\gamma(E+i\eta)$, hence equality in the limit by upper semicontinuity. Integrate the derivative with nonnegative integrands to finish (3.8).

## 3.4 Reflectionless property on the support

Let $Z=\{E:\gamma(E)=0\}$ for fixed physical parameters. Use $s_\pm=(m_\pm-i)/(m_\pm+i)$. For **every** label sequence in the support, at the section $0$,
$$
 s_+(E)=\overline{s_-(E)}\quad\text{on }Z
 \tag{3.9}
$$
as bounded boundary functions up to Lebesgue null sets. In particular on open intervals where the slopes have continuous upper limits this is the usual reflectionless condition $m_+=-\overline{m_-}$ wherever the slopes are finite.

Here are details of the boundary and support argument. The nonnegative difference of the sides on the left of (3.5) is the average with weight $w$ of
$$
 T=\frac{(a_++a_-)|m_++\overline{m_-}|^2}
          {4a_+a_-|m_++m_-|^2}\ \ge\ 0.
 \tag{3.10}
$$
Also $|s_+-\overline{s_-}|^2\le16T$. In fact the squared difference equals $4|m_++\overline{m_-}|^2/(|m_++i|^2|m_-+i|^2)$. Use $|m_++m_-|\le |m_++i|+|m_-+i|$, $a_\pm/|m_\pm+i|^2\le1/4$ and $a_+a_-/(a_++a_-)\le\min a_\pm$.

On bounded parts of $Z$ the difference $\gamma(E+i\eta)/\eta-\partial_\eta\gamma(E+i\eta)$ tends to zero in Lebesgue measure. Indeed in (3.8) the two convolution kernels involved are the Poisson kernel there and its average over heights from zero to $\eta$, both approximate identities of mass $\pi$. For a locally integrable density their difference tends to zero locally in $L^1$ by continuous approximation. For a singular measure on a compact interval, restrict to a compact null set carrying all but arbitrarily small mass. Off any fixed small neighborhood the contribution of the restricted measure tends uniformly to zero, while the error has small $L^1$ norm. Distant tails in both cases are controlled by (3.7). This proves the assertion by the decomposition of a finite measure into density and singular parts. By boundedness of the Schur functions, (3.10) then gives convergence of the difference of the two Schur functions to zero in mean square over energy in bounded parts of $Z$, labels and $x$ in the first $1/4$ of a host cell.

For each bounded holomorphic function $s$ in the upper half-plane with $|s|\le1$, integrals of $s(E+i\eta)$ against $L^1$ tests have limits uniform in this class in the following sense. For a smooth compact test $\phi$ their $\eta$ derivative is bounded by $\|\phi'\|_1$ by integration by parts. Approximate a general test in $L^1$. The limits define bounded boundary functions by duality. At positive height our integrated functions are continuous in labels and $x$ on the given host subinterval. So are the limits by the uniform estimate. For a test supported on $Z$ the resulting difference vanishes almost surely and for almost every such $x$, by the preceding mean-square convergence, first for bounded compactly supported measurable tests then by approximation. By continuity and full support it vanishes for every sequence and also at $x=0$. This proves (3.9) by testing, without simultaneous pointwise boundary assertions over uncountably many sequences.

**Numerical.** [check_1d.py](../scripts/check_1d.py) compares (3.5) against Floquet multipliers and their derivatives, and checks the sign of (3.10). The proof uses neither a random-phase closure nor an assertion that the future positions are independent of the past.
