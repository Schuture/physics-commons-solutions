# 2. Cancellation in one cell and the term left over

**Proved.** Use the one-dimensional law in [Section 1](01-process.md) and unit cells before the origin shift. For $b>0$ let $\rho_b$ have density $1/b$ on $[-b/2,b/2]$, and put $\rho_0=\delta_0$. Write $\rho$ for the decoration by $\rho_b$. We treat
$$
 -u'' + W\rho u=E u,\qquad E=k^2,\qquad
 \begin{cases}
 b=0,\quad W\text{ real and independent of }E &\text{(points)},\\
 0<b\le a,\quad W=-b\lambda E,\quad \lambda>-1 &\text{(slabs)} .
 \end{cases}
 \tag{2.1}
$$
In the second case this is the normal-incidence nonmagnetic dielectric equation with permittivity $1+\lambda I$, where $I=b\rho$ is the union indicator. In the first case $u$ is continuous and $u'$ jumps by $Wu$. The Lyapunov exponent $\gamma$ is for amplitude per physical length. The usual lossless equal-lead power exponent is $2\gamma$ for $E>0$.

## 2.1 Expansion at the mean medium

For now $p=\sqrt{E-2W}$ is real with $0<2p\le1$. Put $q=2p$, $r=e^{iq}$, $\epsilon=W^2/p$. Translate the decorated measure in cell $j$ to $[0,1]$ and subtract $2\,dx$, giving $V_j$ of zero mass. Write $F_j(x)=\int_{[0,x]}dV_j$. Let
$$
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
 R(t)=\exp(tJ),\quad N=\begin{pmatrix}0&0\\1&0\end{pmatrix},\quad
 C=\begin{pmatrix}1&1\\i&-i\end{pmatrix}.
$$
In $(u,u'/p)$ coordinates a cell transfer has the expansion, holding $p$ fixed,
$$
 M_j=R(p)(1+W X_j+W^2 Y_j+O(|W|^3/p)),\quad
 X_j=\int G\,dV_j,\qquad
 Y_j=\int_{x>y}G(x)G(y)\,dV_j(x)dV_j(y)
 \tag{2.2}
$$
with $G(x)=R(-px)NR(px)/p$. This follows by variation of constants, using $N^2=0$ at a point jump. In a product of $n$ factors each adjacent pair yields a factor $\sin(p(x-y))$ from $N R(p(x-y))N$, so the norm in the ordered integral is at most $1/p$. The total variation is at most four. In particular the error bound is uniform for small $W$ even as $p$ tends to zero. It holds with one derivative in the two cell parameters and in the sense of the locality estimates of Section 1. Indeed split the ordered integrals at each interface and parameterize the subintervals affinely. The integration simplex on each piece is fixed, differentiating one sine costs at most $2p$ per unit shift, and differentiating lengths or endpoint rotations gives at most another polynomial times exponential in $n$ (constants may depend on fixed $b$). For points one can split at the jumps with at most one ordered occurrence per atom. These bounds suffice by taking $|W|$ small.

Below subscript entries of matrices in (2.2) and the normal form are in the traveling basis $C$ unless specified. Thus $R(p)$ is diagonal with entries $e^{\pm ip}$. The diagonal of $X_j$ vanishes. Its upper right entry and the corresponding entry of $pY_j$ are
$$
 x_j=\frac{2e^{-ip}}{iq}\{f e^{-iqc_j}\cos(qA_j)-s\},\qquad
 B_j(p)=(pY_j)_{12}=\frac i2\int_0^1 e^{-iqx}F_j(x)^2\,dx ,
 \tag{2.3}
$$
where $f=\operatorname{sinc}(qb/2)$, $s=\operatorname{sinc}(q/2)$ and $\operatorname{sinc}(t)=\sin(t)/t$. Indeed $(C^{-1}G(x)C)_{11}=1/(iq)$ and the upper right entry is $e^{-iqx}/(iq)$. In $Y_{12}$ the numerator is $e^{-iqy}-e^{-iqx}=iq\int_y^x e^{-iqt}dt$. The integral of the remaining two measures is $-F_j(t)^2$ almost everywhere. This cumulative-square identity includes the contribution of the uniform subtraction.

## 2.2 A bounded change of variables

There is a stationary real traceless $U_j$ purely off diagonal in the traveling basis with upper entry $u_j^*$ (the star is a name here) satisfying
$$
 u_{j+1}^*=r(u_j^*+x_j).
 \tag{2.4}
$$
The lower entry is its conjugate. Explicitly multiply the constant $2e^{-ip}(f-s)/(iq)$ in $x_j$ by $r/(1-r)$. Add, for each $n\ge2$, the multiplier
$$
 -2 e^{-ip}fr(-i)^{n-1}
 \frac{q^{n-1}-\chi(t)t^{n-1}}{e^{it}-e^{iq}}
 \tag{2.5}
$$
applied to $m_n(c,A)/n!$. This follows by inserting (1.2) in (1.6). The divided difference is smooth on the circle, using $\chi(q)=1$. Its derivatives of any fixed order admit uniform polynomial times exponential bounds in $n$ up to the endpoints $0\le q\le1$, as seen from the integral of the derivative of $\chi(t)t^{n-1}$ along the short arc. The constant also extends smoothly to $q=0$. Thus $U$ is bounded and rapidly local. There is no division by a random spectral density.

In real coordinates conjugate by $\exp(W U_j)$ at boundary $j$, giving
$$
 M'_j=e^{-W U_{j+1}} M_j e^{W U_j}
   =R(p)\{1+\epsilon L_j+O(\epsilon |W|)\},\qquad
 L_j=p\{Y_j+[X_j,U_j]/2-X_j^2/2\}.
 \tag{2.6}
$$
Indeed $R(-p)U_{j+1}R(p)=X_j+U_j$. The determinant is one, so $L_j$ is traceless. In traveling coordinates it has the form
$$
 C^{-1}L_j C=\begin{pmatrix}i g_j&B_j(p)\\\overline{B_j(p)}&-i g_j\end{pmatrix},
 \quad g_j=p\operatorname{Im}\{(Y_j)_{11}+x_j\overline{u_j^*}\}.
 \tag{2.7}
$$
In particular no product of two first-order off-diagonal matrices contributes to $B$. At $p=0$, by integrating the piecewise linear (for points, piecewise affine with jumps) primitive,
$$
 2B_j(0)/i=D_j
   =\int_0^1 F_j^2\,dx
   =\frac{1-b+b^2}{3}-2A_j+4A_j^2+4c_j^2.
 \tag{2.8}
$$
For example the square of one unit ramp centered at $l$ integrates to $1-l-b/6$, and the product of the two ramps integrates to $1-l_{\rm right}$. The term linear in separation will be important.

## 2.3 Uniform derivative bounds

A dot means that all $A_j$ increase at speed one and $c$ is recomputed. The following estimates also hold in any periodic environment made from (1.2).
$$
 |\dot g_j+1|<0.50,\qquad
 \sum_l\left|\partial_{A_l}B_j(p)+i e^{-ip}\mathbf1_{j=l}\right|<0.18 .
 \tag{2.9}
$$
Partial derivatives in this display include the center correction. We supply the bounds in detail because it is the use of the *same* sign for the diagonal derivative in all realizations that will allow a real-frequency limit.

First the Wiener norm of the divided difference in (2.5), omitting the prefactor, is at most $P_m=(m+2)^2 3^{m+1}$, $m=n-1\ge1$. Put $f_m=\chi(t)t^m$. On an arc $v=t-q$, $|v|\le\pi$, factor out $v/(e^{iv}-1)$ and integrate $f_m'$ along the arc. This factor has modulus at most $\pi/2$, derivative at most $\pi^2/8$ since $|e^{iv}-1-ive^{iv}|\le v^2/2$. The derivative of the integral costs $\|f_m''\|_\infty/2$. By (1.3) the Wiener norm is at most
$$
 \sqrt{5}\big(2.1\|f_m'\|_\infty+0.8\|f_m''\|_\infty\big)\le P_m .
$$
For the last step divide the derivatives by $3^m$, bound them by $1.4+m/3$ and $4.4+0.94m+m(m-1)/9$, and compare the coefficients in $m-1$.

Put $S(T)=\sum_{n\ge2}T_{n-1}h^n/n!$ and $S'(T)$ its $h$ derivative with $h=5a/2$. Let $H=0.32$ bound the derivative row sums of $c$. From (2.3)–(2.5),
$$
\begin{array}{ll}
 |x_j|\le 1/12+a+2S(1)<0.095,&
 |\dot x_j|\le 2H+2(1+H)S'(1)<0.72,\\
 |u_j^*|\le 0.09+2S(P)<0.15,&
 |\dot u_j^*|\le 2(1+H)S'(P)<5.8 .
\end{array}
 \tag{2.10}
$$
Here $1$ denotes the constant sequence. The constant terms use $|f-s|\le q^2/24$ and $|1-e^{iq}|\ge q(1-q^2/24)$. The coefficient checks are in [bounds.py](../scripts/bounds.py) with [output](../data/bounds.txt).

Write $l_\pm=1/2+c_j\pm A_j$. The independent derivative of $\int e^{-iqx}F_j(x)^2dx$ with respect to $l_\pm$ is the average of $-2 e^{-iqx}F_j(x)$ over the corresponding inclusion. At a jump use the midpoint of the limits for $F_j$. With $e^{-ip}$ in place of the phase these give $e^{-ip}(1+4c_j-4A_j)$ on the left and $e^{-ip}(-1+4c_j+4A_j)$ on the right. The error of either average is at most $6a(1+6a)$ from $|x-1/2|\le3a$. Thus the derivative row error for $B_j$ in (2.9) is at most
$$
 8a+6a(1+6a)+H(2a+6a(1+6a))<0.18 .
$$

Finally $p\operatorname{Im}(Y_j)_{11}=-(4p)^{-1}\int_{x>y}\sin(q(x-y))dV_j(x)dV_j(y)$. Its derivative in one inclusion position is $-1/2$ times the average over that inclusion of $\int\operatorname{sgn}(x-y)\cos(q(x-y))dV_j(y)$. The self term is zero by antisymmetry. The other inclusion gives the corresponding sign up to $(5a)^2/2$. The uniform background contributes at most $4|x-1/2|\le12a$ by symmetry and the Lipschitz bound on the integral. Taking right minus left and the center correction, and adding the derivative of the commutator term from (2.10), bounds $|\dot g_j+1|$ by
$$
 (1+H)(12a+25a^2/2)+\tfrac12(0.72\cdot0.15+0.095\cdot5.8)
 <0.50.
$$
These derivatives involve the parameters of a separated pair. They do not assert monotonicity under the displacement of a single point.

## 2.4 A positive density with no four-point closure

Use the centered spectral density convention
$$
 {\cal S}_Z(t)=\sum_{l\in\mathbb Z} e^{ilt}
       \mathbb E[\overline{(Z_0-\mathbb E Z_0)}(Z_{-l}-\mathbb E Z_0)] .
 \tag{2.11}
$$
For the ensemble of Section 1 the series for $Z=B(p)$ is rapidly convergent with its frequency derivatives, uniformly for $0\le p\le1/2$. We have
$$
 {\cal S}_{B(p)}(t)\ \ge\ (1-0.18)^2\,a^2/12 \qquad \text{for every }t.
 \tag{2.12}
$$
Project $B_j$ onto the closed linear span of all centered input labels. The coefficients for $j=0$ are $\mathbb E[B_0(A_l-\mathbb E A_l)]/\operatorname{var}(A_l)$. They differ from $-i e^{-ip}\mathbf1_{l=0}$ by a sequence of $\ell^1$ norm at most $0.18$. Indeed for a uniform variable $x$ on $[a,2a]$,
$$
 \operatorname{cov}(f(x),x)=
 \mathbb E\left[\frac{(x-a)(2a-x)}2 f'(x)\right].
$$
For the required sum one can use uniform *coordinatewise* derivative majorants. In the proof of (2.9) take the local error times $\mathbf1_{l=0}$ plus the center derivative bound times the common convolution majorant of Section 1. Then apply the identity conditionally in each coordinate, using that the weight has mean $\operatorname{var}(A_l)$. The projection therefore has density at least (2.12). Its residual is orthogonal to all translates of the projection, and has nonnegative density by taking the limit of expected squared finite Fourier sums divided by length. This proves (2.12) for the exact law, even though the lower bound uses only one projection.

**Numerical.** The [small-sample output](../data/check_1d.txt) checks these bounds and (2.3) by computing the physical, conjugated matrices, including a frequency exactly resonant with the period. The nonzero spectral density in (2.12) is a property of an effective reflection amplitude. The passage to the Lyapunov exponent is a separate step.
