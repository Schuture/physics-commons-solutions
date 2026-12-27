# 7E. Coupling, rotation and the uniform gap

**Proved.** We finish (7D.1). In the adapted coordinates of Section 7D, use a real unit vector $z$ in the complex representation and a Lagrangian plane with the unitary frame variable $W$ of Section 7C. The steps have the exact form
$$
        \mathcal R\exp(\epsilon D_j+\epsilon^2 G_j),\qquad
        D_j z=L_j z+B_j\bar z ,
$$
with $L_j$ skew-Hermitian, $B_j=B_j^{\rm ref}$ complex symmetric. All coefficients are uniformly bounded, exponentially local in the past through the current independent bit, and $D_j$ has conditional mean zero. The angles of $\mathcal R$ in these coordinates are $\theta_i=\theta_0+O(k|\lambda|)$ with $\theta_0=k\tau/3$.

## E1. Averaging

Take the conditional experiments of Section 7C.2 with $N=\lceil T/\epsilon^2\rceil$. Use $\langle\cdot\rangle_N$ for block averages there. The two rules needed now have the following form.

1. Products of current coefficients can be replaced by their stationary expectation against any fixed Lipschitz function of $z,W$ at cost $o(1)$ as $\lambda\to0$. Use $l=\lceil\epsilon^{-1/2}\rceil$ and replace the incoming variables by the **rotated** values from $l$ steps earlier. The rotations are isometries and the errors are $O(l\epsilon)$ by iteration. Truncation of the adapted coefficients and independence then apply as before.
2. A monomial of nonzero common phase weight $m=\pm2$ or $\pm4$ has average $o(1)$. The common phase action sends $z$ to $e^{it}z$ and $W$ to $e^{-2it} W$. The actual rotation multiplies a monomial by a phase within $O(k|\lambda|)$ of $e^{im\theta_0}$. Now $|1-e^{im\theta_0}|\ge c k$ since $0<\theta_0\le\pi/3$ and $\tau$ stays bounded below. The true one-step conditional mean after removing the rotation differs from the incoming value by $O(\epsilon^2)$, by the martingale difference property. Telescoping gives the required bound $O(|\lambda|+\epsilon^2/k+1/(Nk))=o(1)$. The same bound holds with extra factors polynomial in $r=|z_1|^2$, invariant under every diagonal rotation.

Both errors are uniform for all $T\ge1$. In all averages retaining a quadratic expression in current coefficients below, $\mathbb E_0$ means expectation of these coefficients in the stationary law with the vector argument held fixed. In formulas inside $\mathbb E_0$ write $B,L$ for the one-step coefficients, omitting indices.

The log volume and log vector stretches of (7C.4) now obey
$$
 \begin{split}
 \frac{\mathbb E L_N}{N\epsilon^2}
     &=\tfrac12\mathbb E_0\|B\|_F^2+o(1),\\
 \frac{\mathbb E X_N}{N\epsilon^2}
     &=\left\langle\mathbb E_0\left(
        \|B\bar z\|^2-\tfrac12 |z^* B\bar z|^2\right)
          \right\rangle_N+o(1).
 \end{split}                                                     \tag{7E.1}
$$
Here the symbol $L_N$ for accumulated log volume is distinct from a one-step skew coefficient. To verify, the first-order terms have zero conditional mean and contributions linear in $G_j$ vanish in the second-order average by rule 2 as in Section 7C.3. For volume expand the real part of the log determinant of the frame change. The quadratic coefficient after dropping terms involving $W$ is
$\frac12\operatorname{Re}\operatorname{tr}(L^2+B\bar B-L^2)$,
giving the result by symmetry of $B$. For the vector use the quadratic term of the log stretch
$$
  \tfrac12\|D_j z\|^2+\tfrac12\operatorname{Re}(z^*D_j^2 z)
                 -(\operatorname{Re} z^*D_j z)^2 .
$$
Terms with nonzero weights drop out. The $L^2$ and $\|Lz\|^2$ terms cancel, $z^*B\bar B z=\|B\bar z\|^2$, and the last term contributes $-\tfrac12|z^* B\bar z|^2$. This proves (7E.1). In the one-channel case the volume formula suffices and the remainder of the proof follows from Section 7C.5 using (7D.5)–(7D.6).

## E2. A nontrapping argument for two channels

For $d=3$ choose any complex unit $v$ orthogonal to $z$. The difference of the leading averages in (7E.1) is the average of
$$
          D(z)=\tfrac12\mathbb E_0 |v^* B\bar v|^2 .              \tag{7E.2}
$$
To see this, write $B$ in the unitary frame $(z,v)$ by unitary congruence and expand its squared Frobenius norm. We show the average of (7E.2) is bounded below by a positive constant for **some fixed** $T$ and all small enough $|\lambda|$.

Suppose otherwise. We can find a sequence with $T\to\infty$, $\lambda\to0$ and conditional experiments with averages tending to zero. Pass to convergent subsequences of the compact frequency and incidence parameters, limiting bases, and stationary second moments of $L,B$. Also pass to a limiting probability on the unit sphere for the vector averaged over the block and the fresh random inputs. Existence of this subsequence follows from compactness, for instance by diagonalizing integrals of a countable dense set of continuous tests. The nonnegative functions (7E.2) converge uniformly by convergence of the moments. The limit probability is supported at zeros of the limiting $D$. In the rest of this argument the limiting coefficient distribution can be taken along a weakly convergent subsequence in the bounded matrix ball, and satisfies (7D.6).

There are at most two possible **complex lines** for $z$ at such zeros. Indeed $v^* B\bar v$ must vanish for every $B$ in the support by continuity. Choose one nonzero symmetric $B$ in the support using (7D.6). This gives a nonzero homogeneous quadratic in the two components of $\bar v$, with at most two projective roots, and $z$ is the orthogonal line. At any such common zero,
$$
       \mathbb E_0 |v^* B\bar z|^2
           =\mathbb E_0\|B\bar v\|^2\ge c_*                   \tag{7E.3}
$$
by symmetry and (7D.6). This is a transverse change of the line even where the volume advantage (7E.2) vanishes.

Here are details showing that the block law cannot be supported there. Put $r=|z_1|^2$. Let $g$ be a real polynomial with $g'=0,\ g''=2$ at the finitely many **interior** values of $r$ of those lines, and $g'(0)=1,\ g'(1)=-1$. For instance interpolate $g'$ and its derivative at the interior points and the indicated two endpoint values, then integrate. Polynomial interpolation with these multiplicities is invertible at degree one less than the number of constraints since a kernel polynomial would have that many roots with multiplicity. The function $g(r)$ is unchanged by $\mathcal R$. Its conditional first-order change vanishes. Divide the block-averaged change by $\epsilon^2$ and expand to second order. The average tends to zero since the total telescopes and $T\to\infty$. However the limiting second-order change is strictly positive, as we verify next.

For the perturbation before rotation let
$$
        z'=\frac{\exp(\epsilon D_j+\epsilon^2 G_j)z}
                 {\|\exp(\epsilon D_j+\epsilon^2 G_j)z\|}.
$$
Write $r'=r+\epsilon u+\epsilon^2 w+O(\epsilon^3)$ by taking its first squared coordinate modulus. The coefficients are bounded polynomials on the sphere in entries of $z,\bar z$ and the matrix coefficients. The second-order coefficient of $g$ is $g'(r)w+g''(r)u^2/2$. At an interior zero line only $u^2$ matters. At an endpoint the differential of $r$ on the sphere vanishes, $u=0$, and with the chosen sign $g'(r)w$ is the squared component of $D_j z$ on the orthogonal line. Thus all terms involving $G_j$ give zero there and at the interior zeros. Formally one can pass to a subsequence of their bounded stationary means. Rule 1 applies to all these terms and rule 2 permits replacement by the average over a uniform common phase of $z$: the first variation is quadratic after normalization with factors of $r$, and in the second variation the only nonzero phase weights are $\pm2,\pm4$. This also follows directly from expanding numerator and denominator of $r'$.

In the interior one has
$$
         u=2\operatorname{Re}
              \left(\bar z_1 v_1\,v^*(Lz+B\bar z)\right).
$$
Indeed normalization removes the parallel real change and the remaining parallel imaginary change does not affect $r$. In averaging the square under $z\mapsto e^{it}z$ hold $v$ fixed. The $L$ contribution is constant in $t$ and the $B$ contribution has factor $e^{-2it}$. Thus the phase-averaged expected square is at least $2 r(1-r)\mathbb E_0 |v^*B\bar z|^2>0$. At the endpoints the phase-averaged squared orthogonal component is at least $\mathbb E_0|v^*B\bar z|^2>0$ as well. These bounds use (7E.3). Hence the limiting average against the proposed supporting lines is strictly positive, a contradiction. This proves the uniform positive block difference.

Section 7C.5 now applies with $\epsilon$ in place of $k$: both log increments are centered linear terms of size $O(\epsilon)$ plus $O(\epsilon^2)$, the block gap is uniform, and the volume computation works with either number of channels. The formula for the sum uses (7D.5) and (7E.1). All lead scales are bounded for the fixed cone. This gives (7D.1).

**Numerical.** [The uniform-band tests](../data/check_uniform_stack.txt) include a zero of the instantaneous gap at a pole and one in the interior. The averaged quadratic weight changes are positive in both tests.
