# A local drift law and a certified example

**Result.** In the sheared equilibrium in [Landreman, §3 and (3.27)](https://arxiv.org/pdf/2609.26742v3) set $\lambda=1$ and let $k=\sqrt{2\psi}$ be its radial coordinate. For **every**
$$
0<k\le 1/50,\qquad
\frac1{1000}\le h-f_0\le\frac1{500},\qquad
f_0=\frac{1}{2\sqrt{1+\sqrt2}},
$$
there are two families of ordinary bounces, indexed by $\eta=\pm1$, with
$$
\frac1{10}<\eta\,\frac{e}{\mu}\langle D_k\rangle<\frac12 .
\tag{A1}
$$
Here $D_k=D_\psi/k$ is the first-order velocity of $k$ in the units of that equilibrium. The bound is **computer-assisted** using interval arithmetic. The nonconstant transform, near-axis law and all analytic reductions below are **proved**. They do not use either of the recent geometric rigidity theorems. The equilibrium is due to Landreman. We supply the drift prediction and its verification.

## 1. A local law for deep bounces

For this local result only, suppose the label $s$ extends smoothly to zero on the magnetic axis and its Hessian $H$ at a point $P$ on the axis is positive definite on the normal plane. Write $\rho=\sqrt{2s}$ and let $b=B/f$ and $\boldsymbol\kappa=(b\cdot\nabla)b$ at $P$. Suppose the restriction of $f$ to the axis has a strict minimum there of order $d$. This order is finite and even by §8 of the main proof. For a normal vector $w$ with $w^T H w=1$ start on the ray $P+\mathbb R_+ w$ at label $\rho^2/2$. Take $h=f(P)+A\rho$ with fixed $A>df_P(w)$. For all sufficiently small positive $\rho$ the point belongs to an ordinary bounce and
$$
\frac{e}{\mu}\langle D_\rho\rangle
 = (Hw)\cdot(b\times\boldsymbol\kappa)+O(\rho^{1/d}).
\tag{A2}
$$
Thus a curved axis at the minimum gives both signs by taking $w$ along $\pm b\times\boldsymbol\kappa$ with $A>0$. The connection of curvature zeros at strength extrema to omnigenity is familiar from [Plunk, Landreman & Helander, Eq. (7.3) and following discussion](https://arxiv.org/pdf/1909.08919v1). Equation (A2) gives a signed drift for the actual bounces, even at a higher-order minimum.

**Proof.** The ray point $P_\rho=P+\rho w+O(\rho^2)$ is smooth in $\rho$ down to zero by inverting $t\sqrt{2s(P+tw)/t^2}$ at $t=0$. Opposite rays at the same label have equal pressure. Differentiating at zero shows the normal derivatives of the pressure vanish. Its tangential derivative vanishes by force balance. The tension identity $(B\cdot\nabla)B=\nabla(\mathcal P+f^2/2)$ and the minimum now give $\nabla f(P)=f(P)\boldsymbol\kappa$.

Use the smooth local flow $T_u$ of $B/f^2$, including on the axis. Taylor expansion at $\rho=0$ and then in $u=\rho^{1/d}t$ gives, in $C^1$ on every bounded $t$-interval,
$$
\frac{f(T_{\rho^{1/d}t}P_\rho)-h}{\rho}
=c t^d+df_P(w)-A+O(\rho^{1/d}),\qquad c>0 .
$$
Indeed the on-axis remainder before division is $O(u^{d+1})$ with derivative $O(u^d)$, and the first $\rho$ derivative varies smoothly with $u$. The limiting polynomial has two simple zeros with strict negativity between them. This gives an ordinary bounce containing $u=0$ with $|u|=O(\rho^{1/d})$ throughout.

The scalar $g=(\nabla s\times B)\cdot\nabla f/f^2$ vanishes on the axis since $ds=0$ there. Consequently
$$
 \rho^{-1}g(T_u P_\rho)=dg_P(w)+O(|u|+\rho)
 =(Hw)\cdot(b\times\boldsymbol\kappa)+O(\rho^{1/d})
$$
uniformly over the bounce. Now $2h/f-1=1+O(\rho)$. Apply (3) of the main proof, divide by $\rho$ and average with the positive time measure. This proves (A2).

## 2. The sheared equilibrium and its winding

We spell out the data for reproducibility, using $X,Y$ in this appendix from now on for Landreman's two disk coordinates. In the sheared family take $\epsilon=2$, $S=1$, $k_b=1/10$ and $\lambda=1$. Put
$$
\begin{gathered}
\omega=x+iy,\quad K^2=\bar\omega^2+2,\quad q=\omega K-1,\quad U_z=e^{-iz},\\
F=B_x+iB_y=\frac{iU_z\cos q}{2K},\qquad
B_z=X=-\Re(U_z\sin q),\qquad Y=-\sin z,\\
\psi=\tfrac12(X^2+Y^2),\qquad \mathcal P=1-\psi .
\end{gathered}
$$
The branch and domain are specified below. To verify equilibrium, note $K_\omega=0$, $K_{\bar\omega}=\bar\omega/K$, with $\partial_\omega=(\partial_x-i\partial_y)/2$. We have $F_\omega=-iU_z\sin q/2$, $F_z=-iF$ (subscripts on $F$ denote derivatives). Thus $2\Re F_\omega+\partial_z X=0$ and $F_\omega-iX=\overline{F_\omega}$. With $D=B\cdot\nabla=F\partial_\omega+\bar F\partial_{\bar\omega}+X\partial_z$,
$$
DF=\partial_{\bar\omega}|F|^2,\qquad
DX=\tfrac12\Im(U_z^2\sin^2 q+U_z^2\cos^2 q)=-\sin z\cos z .
$$
To check the vertical derivative, the term
$$
\bar F\partial_{\bar\omega}(U_z\sin q)=-\frac{i|\omega|^2|\cos q|^2}{2|K|^2}
$$
is purely imaginary. The other two terms give the displayed expression for $DX$ after taking the negative real part. It follows that $DB=\nabla((|F|^2-\sin^2 z)/2)$, hence $(\operatorname{curl}B)\times B=-\nabla\psi$.

In the disk $X^2+Y^2=k^2<1/100$ and angle $\zeta$ use the following map, specialized from [Landreman (3.9)–(3.19)](https://arxiv.org/pdf/2609.26742v3).
$$
\begin{aligned}
\nu&=\sin 2\zeta, & C&=\sqrt{1-Y^2}, & T&=\sqrt{\cosh^2\nu-k^2},\\
\xi&=\arctan(Y\tanh\nu/C)
 -\arcsin\!\left(\frac{X}{\sqrt{\cosh^2\nu-Y^2}}\right),
&\sigma&=1+\xi, & H&=2\sqrt{\sigma^2+1},\\
a^2&=H/2-1, & b^2&=H/2+1,& G&=H/2+\cos2\zeta .
\end{aligned}
$$
Take positive $a,b$ and $\mathbf r=(a\cos\zeta,b\sin\zeta,-\arcsin Y)$. Then $K=b\cos\zeta-ia\sin\zeta$ has the required square, $|K|^2=G$ and $q=\xi+i\nu$. Indeed $ab=\sigma$ since $\sigma>0$ by the small disk bound. The equation
$$
X=-\sin\xi\cosh\nu\, C+\cos\xi\sinh\nu\,Y
$$
gives the stated inverse for $\xi$ and has derivative $-T$ in $\xi$ on this branch. The horizontal ellipses at fixed $\sigma$ have both semiaxes strictly increasing, so $x,y$ recover $\sigma,\zeta$, and $z$ recovers $Y$. In horizontal coordinates $\sigma,\zeta$ the metric is diagonal with entries $G/H^2,G$. The horizontal Jacobian is $G/H$ by differentiation. Thus the full map from $X,Y,\zeta$ has Jacobian $-G/(HTC)$ and is an embedding. This proves all the nesting, regularity and shrinking conditions for $s=\psi$. We have
$$
 f^2=\frac{\cos^2\xi+\sinh^2\nu}{4G}+X^2,\qquad
 D\zeta=\frac{T}{2G}>0 .
$$
The latter follows from $\nabla\zeta=(-a\sin\zeta,b\cos\zeta,0)/G$ and $\Im(FK)=T/2$. Hence the field is nowhere zero. The core is the ellipse at $X=Y=0$, a closed field line by invariance. A rotation group preserving the field preserves the pressure gradient by force balance and thus its zero set, this noncircular ellipse, which is impossible.

For $k>0$ write $X=-k\cos\chi$, $Y=k\sin\chi$. Then $D\chi=C$ by $DY=-XC$ and continuity. The Jacobian in $\psi,\chi,\zeta$ is $J=G/(HTC)$. Here is an exact check that irrational transform is dense. By [Landreman, Appendix C, (C 10)–(C 14)](https://arxiv.org/pdf/2609.26742v3), with $\mathbb E$ denoting the uniform angular mean and $w(\sigma)=1/H(\sigma)$,
$$
\iota=\frac{\mathbb E_\zeta T^{-1}}
 {\mathbb E_\chi[w(1+\arcsin(k\cos\chi/C))/C]} .
$$
Indeed $J(D\zeta\,d\chi-D\chi\,d\zeta)$ is closed by solenoidality and vanishes on the field. Its periods give the ratio by integration along a lifted line, since subtracting the constant period form leaves an exact differential with bounded primitive. Evaluate the $\chi$ period at $\zeta=0$. In the $\zeta$ period the term containing $\nu'/(HT)$ integrates to zero as a derivative of a function of $\nu$ at fixed $k,\chi$.

These averages are analytic in $k$ on $|k|<1/10$ by compactness and real analyticity of the integrands. Write $M_j=\mathbb E_\zeta\operatorname{sech}^j\nu$. Evenness and Taylor expansion give
$$
\iota=\frac{M_1}{w(1)}
 \left[1+\left(\frac{M_3}{2M_1}-\frac5{16}\right)k^2+O(k^4)\right].
$$
The denominator's relative coefficient is $(1+w''(1)/w(1))/4=5/16$ by averaging $\sin^2\chi,\cos^2\chi$. Jensen's inequality gives $M_3/M_1\ge M_1^2$. For $|v|\le1$ we have $\cosh v\le 1+v^2/2+v^4/20$ by bounding the series tail from degree four by a geometric series of ratio $1/30$. Multiplication by $1-v^2/2+v^4/8$ gives an upper bound of one. Therefore $M_1\ge 1-1/4+3/64=51/64$, whose square exceeds $5/8$. The transform is nonconstant and analytic, hence has irrational values on a dense set.

On the core write $a_0=\sqrt{\sqrt2-1}$, $b_0=\sqrt{\sqrt2+1}$. There $f=\cosh\nu/(2\sqrt G)$ has a quadratic minimum at $P=(a_0,0,0)$ since $G$ has a strict quadratic maximum at $\zeta=0$ and $\nu=0$ there. The field points along $e_y$ at $P$ and the curvature vector is $-a_0 e_x/b_0^2$. The Hessian of $\psi$ is positive definite on the normal plane by the disk chart, and $\psi(P+z e_z)=\sin^2 z/2$. Thus on the rays $\eta e_z$, $\eta=\pm1$, for $h=f_0+A k$ with any fixed $A>0$, (A2) gives
$$
 \frac e\mu\langle D_k\rangle_\eta
 =\eta(\sqrt2-1)^{3/2}+O(\sqrt k).
$$
The finite bound (A1) uses a fixed interval of energy ratios and has its own proof.

## 3. Finite interval certificate

Choose either $\eta=\pm1$ and the entire set of lines starting at $\zeta=0$ with
$$
\alpha=\chi+\eta\pi/2,\qquad |\alpha(0)|\le 1/100 .
$$
Use the ranges of $k,h$ above (A1). For $|\zeta|\le 2/25$ consider the strip
$$
 \min(0,6\zeta)-1/100\le\alpha\le\max(0,6\zeta)+1/100 .
$$
The [interval script](replay/sheared.py) proves the following inequalities throughout the indicated sets, using two formulas for each enclosure. A prime on $f$ here means differentiation along the field with respect to $\zeta$.
$$
\begin{aligned}
0<\frac{D\chi}{D\zeta}<5,\qquad
 \frac1{10}<\eta\,\frac{e}{\mu}D_k<\frac12
 &\quad\text{throughout the strip},\\
 f-f_0<1/2000 &\quad (|\zeta|\le 1/50),\\
 \operatorname{sgn}(\zeta) f'>1/50 &\quad (1/50\le |\zeta|\le 2/25),\\
 f-f_0>1/250 &\quad (|\zeta|=2/25).
\end{aligned}
$$
Since $\alpha'=D\chi/D\zeta$, integration up to a possible first exit keeps each line inside this strip. The upper speed bound is strictly below $6$ in either direction of travel, and the speed is positive. This reasoning also covers starts on the edges by the strict inward inequalities there. Thus the entire central part is below $h$, both ends are above $h$, and the two connecting parts cross $h$ exactly once each with nonzero derivative. These are ordinary bounces. Averaging the pointwise bounds with positive elapsed time proves (A1) without estimating a singular quadrature. The corresponding drift in $\psi$ has bounds multiplied by $k$.

**Coverage and arithmetic.** The script uses Arb real and complex ball arithmetic with 160-bit precision. For $i=0,\ldots,9$ use $i/500\le k\le(i+1)/500$. For $j=-32,\ldots,31$ use $j/400\le\zeta\le(j+1)/400$. Over each such interval of $\zeta$ take the hull of the displayed strip in $\alpha$ and split it into five equal closed intervals. The full energy interval is used in each box. Both choices of $\eta$ give $2\cdot10\cdot64\cdot5=6400$ boxes. All outer endpoints are included. The interval containing $k=0$ is legitimate because $X/k=u=-\eta\sin\alpha$, $Y/k=v=-\eta\cos\alpha$ are substituted before evaluation. The physical statement concerns $k>0$.

**First evaluation.** In the surface coordinates set $\beta_j=B\cdot\partial_j\mathbf r$. The two functions enclosed by the script in addition to the rate and strength are
$$
 f'=f_\zeta+\frac{2GC}{T}f_\chi,\qquad
 \frac e\mu D_k=\left(\frac{2h}{f}-1\right)
 \frac{(\beta_\chi/k) f_\zeta-\beta_\zeta(f_\chi/k)}{J f^2} .
$$
Here $\nabla\psi=\mathbf r_\chi\times\mathbf r_\zeta/J$ gives the second identity by (3). The metric above gives, with $L=G(C\sigma_\chi+(T/2G)\sigma_\zeta)/H^2$,
$$
 \beta_\chi/k=L\sigma_\chi/k+uX/C,\qquad \beta_\zeta=L\sigma_\zeta+T/2.
$$
Indeed $z_\chi=X/C$ and $z_\zeta=0$. The code differentiates the displayed $f^2$ and the implicit equation for $X$, using $X_\chi=Y$, $Y_\chi=-X$. Every $\chi$ derivative divided by $k$ is computed with $k$ already cancelled.

**Second evaluation.** In Cartesian coordinates the code differentiates $F$ and $X$ directly using $dK=\bar\omega\,d\bar\omega/K$, $dq=K\,d\omega+\omega\,dK$. It evaluates
$$
\nabla k=u\nabla X-v C e_z,\qquad
f'=\frac{B\cdot\nabla f}{B\cdot\nabla\zeta},\qquad
\frac e\mu D_k=\left(\frac{2h}{f}-1\right)
\frac{(\nabla k\times B)\cdot\nabla f}{f^2} .
$$
Both calculations use the same input map to the disk. Each must prove all four inequalities separately, and the code also checks pairwise overlap. The [recorded output](replay/sheared.txt) includes the box counts. The bounds apply to the zeroth-order bounce mean of the first-order drift. They imply no statement about a finite-orbit-width loss time.
