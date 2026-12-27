# PC-012678. Which EAdS data does a no-boundary history fix?

## Executive summary

**Partial result for the homogeneous problem.** The final real radius $b$ and scalar $\chi$ alone leave the position of a finite EAdS cut undetermined. This is a freedom in representing a saddle. It does not imply a change in the wave function or multiple predictions by a given dual theory.

1. **Finite cut (Theorem 1).** A deformation of the split on one regular analytic continuation preserves the full action. The induced data $(b_h,\chi_h)$ can vary even with the potential, saddle, contour class and counterterm functional held fixed. Pure de Sitter gives an exact example for the radius. A regular scalar perturbation illustrates the effect on $\chi_h$. An extra rule identifying a particular radial surface with the field theory cutoff can remove this freedom.

2. **Minus EAdS leg and plus asymptotic ray (Theorem 2 and §3.2).** For the quadratic example $m^2/H^2=20/9$, $|\phi_0|=0.8$, $Hy_f=6$, the minus ray $x_r-\pi/(2H)$ connects smoothly via $\Gamma_-$ to the regular South Pole, whereas the plus ray $x_r+\pi/(2H)$ is **not** shown to be a regular Euclidean AdS filling: following it down to $y=0$ reaches $|a|\approx1.25$ rather than a regular origin, $\Gamma_+$ terminates at a crunch branch point near $H\tau\approx2.85+0.31i$, and reaching the plus asymptotics from the South Pole requires the **upper homotopy class** passing above interior branch points near $H\tau\approx2.29+1.23i$ and $2.85+0.31i$ (a connector above $Hy\approx1.24$). On this common continuation, the plus ray is an asymptotic ray of the continuation rather than a second EAdS leg. The regulated ray actions $I_a+I_{\rm ct}$ at $Hy_h=6$ are $-8.996-32.705i$ (minus leg) and $-10.412-41.204i$ (plus ray). **The difference is a finite-cutoff effect.** It decays as $e^{-Hy_h/3}$. In the same scheme on the same sheet both approach $-2.34050-38.09314i$. The leading boundary metrics agree. **Only the rescaled scalar sources remain distinct**, with phases $e^{\pm i\pi\lambda_-/2}$ relative to the same dS coefficient.

3. **A specified asymptotic leg (Theorem 3).** For a fixed saddle with the indicated non-resonant expansion, approaching $x_r-\pi/(2H)$ with a vanishing offset gives the same leading source for every such split. In $2<m^2/H^2<9/4$, **Hertog and Hartle already derived** the phase $e^{-i\pi\lambda_-/2}$ and its independence of the interior [in §V.3 (PDF §V.C), Eq. (5.14) and the following discussion](https://arxiv.org/pdf/1111.6090#page=21). The special cases $5/4$ and $9/4$ lie outside their interval. The former qualifies their remark about lower masses. The latter is a separate double-root calculation.

The scope is tree-level, four-dimensional Einstein gravity with a scalar and round $S^3$ slices. The question concerns the intermediate geometry and field on a contour. Matching them to an **independently specified finite QFT cutoff**, selecting the saddles in the path integral, more general boundary geometries and loop corrections remain open.

## 1. Setup and conventions

The holographic proposal discussed by [Lehners, §5.2](https://arxiv.org/html/2303.08802v3#S5.SS2) uses $Z_{\rm QFT}(b_h,\chi_h,\zeta)^{-1}$ times a phase determined by the final fields. We ask what the bulk saddle equations and a fixed subtraction prescription supply to this construction. A rule specifying where to read the sources is logically separate from a rule specifying which local terms to subtract **at** a cut. If a prescription already specifies the surface, comparing different surfaces would vary that prescription.

Set $8\pi G=1$. We use the complex Euclidean time $\tau=x+iy$, $ds^2=d\tau^2+a^2 d\Omega_3^2$ and $\Psi\sim e^{-I/\hbar}$. With $V=3H^2+m^2\phi^2/2+\cdots$, the equations and action including the metric boundary term are
$$
\begin{aligned}
 \dot a^2-1 &= \frac{a^2}{3}\left(\tfrac12\dot\phi^2-V\right),&
 \ddot a &= -\tfrac{a}{3}(\dot\phi^2+V),\\
 \ddot\phi+3\frac{\dot a}{a}\dot\phi &= V'(\phi),&
 I[C]&=4\pi^2\int_C F\,d\tau,\qquad F=a^3V-3a .
\end{aligned}
$$
Dots denote $d/d\tau$. The regular South Pole (SP) has $(a,\dot a,\phi,\dot\phi)=(0,1,\phi_0,0)$ at $\tau=0$. The endpoint is $\tau_f=x_r+iy_f$ with $(a,\phi)=(b,\chi)$ real, $b>0$. Write $I_{\rm total}=I_a+I_h+I_d$ for the integral to the cut, then to the dS line, then along it to the endpoint. The regulated **ray** (or leg) action is $R=I_a+I_{\rm ct}$, in the sign convention of the continued no-boundary action. On the usual minus EAdS leg in pure gravity, this convention gives the opposite sign to the regulated positive-signature EAdS action.

We set $H=1$ below. Thus $y$ in the equations is $Hy$ in dimensional variables, $b$ denotes $Hb$, $m^2$ denotes $m^2/H^2$ and actions acquire an overall $H^{-2}$ on restoring units. Put
$$
 u=e^{i\tau},\qquad w=e^{-ix_r}u=e^{-y+i\theta},\qquad \theta=x-x_r,\qquad
 \lambda=\lambda_-=\tfrac32(1-q),\quad \mu=\lambda_+=3-\lambda,\quad
 q=\sqrt{1-4m^2/9},\quad d=\mu-\lambda=3q .
$$
Powers of $w$ use the continuous logarithm $-y+i\theta$. For the non-resonant light scalars considered here, assume a common asymptotic expansion, uniform on the angular sector being used,
$$
 a=\frac{c_r}{w}(1+o(1)),\qquad
 \phi=\alpha_r w^\lambda+\cdots+\beta_r w^\mu+\cdots,\qquad c_r\ne0.
$$
Thus $c_r=c e^{-ix_r}$, $\alpha_r=\alpha e^{i\lambda x_r}$ and $\beta_r=\beta e^{i\mu x_r}$ for coefficients in $u$. The two rays have $\theta=\pm\pi/2$. For a real negative induced metric define $b_h>0$ by $a^2=-b_h^2$ and set $\chi_h=\phi$. When the metric is complex, $b_h=|a|$ in the tables is only a magnitude. We also report the phase or impose $\operatorname{Re}a=0$ explicitly. Define $\tilde\chi_h=|a|^\lambda\phi$ and $\tilde\alpha_{\rm dS}=|c_r|^\lambda\alpha_r$.

**Reality convention.** Asymptotic dS metric reality with positive scale factor means $c_r>0$. Tuning reality at one *finite* $y_f$ need not give that convention. We keep the original $x_r$ for numerical comparisons. Moving the reference and both rays by $\arg c_r$ makes the leading dS scale factor positive and rotates both limiting scalar sources by $e^{i\lambda\arg c_r}$. No change of saddle is involved.

For the quadratic model with $2<m^2<9/4$ the fixed minimal counterterm used here is
$$
 I_{\rm ct}=-2\pi^2 i\,G,\qquad
 G=2a^3-3a+\frac{\lambda}{2}a^3\phi^2 .
$$
We evaluate the same analytic polynomial in $a$ on both rays. Replacing $a$ by $|a|$ inside this formula would change the continuation. We use its gravity part in pure dS. At smaller masses or with logarithms more subtractions can be required.

## 2. Analytic results

### Theorem 1. A finite cut is extra data

Fix a regular saddle and a contour to $(b,\chi)$. Allow the split to move in a region where the deformed portions of the contours are homotopic with fixed endpoints and $a,\phi,V(\phi)$ are single-valued and holomorphic. The total action is constant under such a move. Even on a locus with real negative induced metric, the induced radius and, for a nontrivial scalar, the field can vary.

**Proof.** Locally $4\pi^2 F\,d\tau$ has a holomorphic primitive. At a moving junction the derivative of the incoming integral is $4\pi^2 F$ and that of the outgoing integral is its negative. The same argument applies at the second junction. Cauchy's theorem gives equality along the stated homotopy, with unchanged parts of the contour canceling. It puts no stationarity condition on the junction itself. The following examples check that different junctions really do give different data. [A rational counterexample](CERTIFICATE.md) can be checked without solving any ODE.

**Exact gravitational example.** Take $a=\sin\tau$, $\phi=0$, $\tau_f=\pi/2+iy_f$, $b=\cosh y_f$. A primitive vanishing at the SP is $4\pi^2(\cos^3\tau-1)$. Cut at $iy_h$, join horizontally to $\pi/2+iy_h$, then go to $\tau_f$. This gives
$$
\begin{aligned}
 I_a&=4\pi^2(\cosh^3 y_h-1),\\
 I_h&=4\pi^2(-\cosh^3 y_h+i\sinh^3 y_h),\\
 I_d&=4\pi^2 i(\sinh^3 y_f-\sinh^3 y_h).
\end{aligned}
$$
Thus $I_{\rm total}=4\pi^2(-1+i\sinh^3 y_f)$, whereas $b_h=\sinh y_h$ is strictly increasing. Two different large $y_h<y_f$ suffice, with a forward final segment in each case. Even requiring the same leading large-$b$ scale leaves choices such as $y_h=y_f$ and $y_h=y_f-b^{-2}$ for large $b$. Equal height gives $b_h=\sqrt{b^2-1}$, while equal radii require $y_h=\operatorname{arsinh} b>y_f$ and a returning segment. These are different conventions. The finite remainder in this sign convention is
$$
 R-\operatorname{Re}I_{\rm total} =
 4\pi^2[(1+b_h^2)^{3/2}-b_h^3-\tfrac32 b_h]
 =\frac{3\pi^2}{2b_h}-\frac{\pi^2}{4b_h^3}+O(b_h^{-5}).
$$
These contour integrals also follow from [Hertog and Hartle, Eqs. (4.6a–c)](https://arxiv.org/pdf/1111.6090#page=14). Their cancellation is compatible with many different intermediate radii.

**Scalar example.** In the $m^2=2$ test-field limit, the unique SP-regular solution of $\ddot\phi+3\cot\tau\,\dot\phi-2\phi=0$ with value $\phi_0$ is $2\phi_0/(1+\cos\tau)$. Eliminating $\phi_0$ using the same final $\chi$ gives
$$
 \chi_h(b_h;b,\chi)=
 \chi\,\frac{1-i\sqrt{b^2-1}}{1+\sqrt{1+b_h^2}} .
$$
For $\chi\ne0$ the right side varies with $b_h$. Once a split and the branch are supplied, it is an explicit map.

The example persists for small fields with backreaction in $V=3+\phi^2$. For fixed $b>1$, at $\phi_0=0$ the complex Jacobian of $(a(\tau_f),\phi(\tau_f))$ with respect to $(\tau_f,\phi_0)$ is diagonal with entries $-i\sinh y_f$ and $2/(1-i\sinh y_f)$, both nonzero.

To justify analytic dependence at the SP, put $g=a/\tau$ and $p=\dot\phi/\tau$. Integrating the equations from zero gives
$$
 \begin{aligned}
 p(\tau) &= g(\tau)^{-3}\int_0^1 s^3 g(s\tau)^3 V'(\phi(s\tau))\,ds,\\
 \phi(\tau) &= \phi_0+\tau^2\int_0^1 s\,p(s\tau)\,ds,\\
 g(\tau) &= 1-\frac{\tau^2}{3}\int_0^1 (1-s)s\,g(s\tau)
     \left[(s\tau)^2p(s\tau)^2+V(\phi(s\tau))\right]ds .
 \end{aligned}
$$
On a small closed ball of bounded holomorphic pairs $(g,\phi)$ around $(1,0)$, the first line defines a uniformly Lipschitz function of the pair in the sup norm, since $g$ is bounded away from zero. Substitution in the next two lines gives a self-map with Lipschitz constant $O(r^2)$ on a disk of radius $r$, for sufficiently small $r,|\phi_0|$. Iteration converges uniformly and preserves holomorphic dependence on $\phi_0$. The constraint is preserved by the two evolution equations and holds at the SP. Away from the SP, ordinary analytic ODE dependence applies on the compact contours here, which avoid other zeros of $\sin\tau$.

The implicit function theorem therefore continues the saddle to real, sufficiently small $\chi$ at fixed $b$. By parity, the metric changes at order $\chi^2$ and the first correction to the linear field is of order $\chi^3$. At each of two fixed heights, $\partial_x\operatorname{Re}a(iy_h)=\cosh y_h$ at zero field, so $\operatorname{Re}a=0$ continues to nearby cuts with $\operatorname{Im}a>0$. The distinct radii and the different linear coefficients of $\chi_h$ persist for sufficiently small nonzero $\chi$.

This argument only needs an interval of cuts. Within one leg, prescribing $b_h$ and insisting on $a=+i b_h$ locally fixes the complex endpoint wherever $\dot a\ne0$. Neither a global branch count nor a proof of degeneracy at fixed external cutoff is needed.

### Theorem 2. Two asymptotic rays on one continuation

Assume that both rays $x_a^\pm=x_r\pm\pi/2$ lie in a common regular asymptotic sector of the same analytic continuation, sharing the same SP primitive on that sector (as obtained by deforming the asymptotic portion of a single path from the SP within a fixed homotopy class). For $w_\pm=e^{-y_h}e^{\pm i\pi/2}$,
$$
 a_\pm\sim\mp i c_r e^{y_h},\qquad
 e^{-2y_h}a_\pm^2\longrightarrow-c_r^2,\qquad
 \tilde\alpha_h^\pm=\lim_{y_h\to\infty}\tilde\chi_h^\pm
 =e^{\pm i\pi\lambda/2}\tilde\alpha_{\rm dS}.
$$
These formulas follow by direct substitution. The two leading metrics coincide and have negative signature in the asymptotically real frame. For $m^2=20/9$, $\lambda=4/3$, the phases differ by a factor $e^{4\pi i/3}$, giving distinct sources if $\alpha_r\ne0$. They need not be conjugate for a saddle tuned at a finite endpoint.

**Asymptotic ray versus regular EAdS filling.** This statement concerns the common asymptotic sector of one continuation and does **not** imply that the plus ray $x_a^+$ closes off at a regular origin to form a second admissible Euclidean AdS filling. In pure dS ($\phi_0=0$), $a=\sin\tau$ is entire and both $x=0$ and $x=\pi$ cap off regularly at $\tau=0,\pi$. Once a nonzero massive scalar is present, regularity at the South Pole $\tau=0$ generically obstructs regularity at the antipodal pole: already in the linear test-field limit, $\phi(\tau)=\phi_0\,{}_2F_1(\lambda,3-\lambda;2;\sin^2(\tau/2))$ diverges as $(\tau-\pi)^{-2}$ at $\tau=\pi$ by [DLMF 15.4.23](https://dlmf.nist.gov/15.4.E23) (explicitly $2\phi_0/(1+\cos\tau)=4\phi_0/(\tau-\pi)^2+\phi_0/3+\cdots$ at $m^2=2$, and generally $\sim\phi_0[\Gamma(\lambda)\Gamma(3-\lambda)\cos^2(\tau/2)]^{-1}$ for $m^2>0$, checked symbolically in `fg_symbolic_proof.py`). With backreaction in the $20/9$ shot of §3.2, the minus ray connects via $\Gamma_-$ to the regular South Pole, whereas the plus ray is reached only in the **upper homotopy class** passing above interior crunch branch points near $\tau\approx2.29+1.23i$ and $2.85+0.31i$, reaches $|a|\approx1.25$ at $y=0$, and ends at the latter branch point along $\Gamma_+$. Accordingly, we treat $x_a^+$ there as an asymptotic ray of the continuation rather than a second regular EAdS leg.

**The regulated actions have a common limit in the quadratic $20/9$ example.** For the derivation abbreviate $(c_r,\alpha_r,\beta_r)$ by $(C,A,B)$ and set $z=w^{1/3}$. For $f=aw/C$ and $D=w\partial_w$, the scalar equation is
$(D-\lambda)(D-\mu)\phi=-3(Df/f)D\phi$.
The first correction to $f=1$ is of order $w^2$, so the first forced scalar term is of order $w^{\lambda+2}$. In fact the constraint reads
$$
 2f Df-(Df)^2=\frac{w^2}{C^2}-\frac{f^2}{6}
          \left[(D\phi)^2+m^2\phi^2\right].
$$
At weight $n>0$ the left side is linear in the new coefficient $f_n$ with multiplier $2n$. The coefficients of the scalar term *subtracted* on the right at weights $2\lambda,3,2\mu$ are respectively $\lambda A^2/2$, $2m^2AB/3$, $\mu B^2/2$. This gives
$$
\begin{aligned}
 a&=\frac{C}{w}\left(1+\frac{w^2}{4C^2}-\frac{A^2}{8}w^{8/3}
       -\frac{20}{81}AB w^3-\frac{B^2}{8}w^{10/3}+O(w^4)\right),\\
 \phi&=A w^{4/3}+B w^{5/3}+O(w^{10/3}).
\end{aligned}
$$
The only candidate constant in $F$ cancels,
$$
 [F]_0=C^3\left(9\left[-\tfrac{20}{81}AB\right]+\tfrac{20}{9}AB\right)=0.
$$
The constant in the counterterm **is present** and is the same on both rays,
$$
 [G]_0=C^3(6[-\tfrac{20}{81}AB]+\tfrac43 AB)=-\tfrac4{27}C^3 AB,
 \qquad [I_{\rm ct}]_0=\tfrac{8\pi^2 i}{27} C^3 AB .
$$
For a horizontal connector, $d\tau=dw/(iw)$. A nonzero $[F]_0$ would generate a logarithm whose change depends on angle. Here there is no such logarithm, so the horizontal integral has zero finite part after removing its power divergences. For $k\ne0$, a term $F_k w^k$ gives $-4\pi^2 i F_k w^k/k$ in the primitive. The three negative powers cancel against $I_{\rm ct}$ as shown by the coefficients

| $k$ | $F_k$ | $G_k$ |
|---:|---:|---:|
| $-3$ | $3C^3$ | $2C^3$ |
| $-1$ | $-3C/4$ | $-3C/2$ |
| $-1/3$ | $-C^3 A^2/72$ | $-C^3 A^2/12$ |
| $1/3$ | $-C^3 B^2/72$ | $-C^3 B^2/12$ |

In the last row the two contributions **add**. Thus
$$
 R(w)=R_\infty+\frac{i\pi^2}{3}C^3 B^2 w^{1/3}+O(w),\qquad
 R_+-R_-=-\frac{\pi^2}{3}C^3 B^2\,e^{-y_h/3}+O(e^{-y_h}).
$$
Here $e^{i\pi/6}-e^{-i\pi/6}=i$. The integration constant is common because we used a single primitive on the common asymptotic sector. The equality of the finite counterterm parts alone would not identify constants on unrelated branches. The rate in dimensional time is $e^{-Hy_h/3}$ for $B\ne0$. It describes the difference of the **regulated ray** actions. The full contour actions agree already at finite cutoff within the same homotopy class. For the fixed saddle of §3.1, the values $-8.996-32.705i$ and $-10.412-41.204i$ at $y_h=6$ approach the same $R_\infty\simeq-2.34050-38.09314i$ (§3.2). Thus, of the leading metric, rescaled scalar and regulated action, **only the rescaled scalar sources remain distinct** as $y_h\to\infty$.

**Real-metric cuts.** The same limiting comparison applies if the rays are adjusted within the common asymptotic sector to impose $a=\mp i b_h$ exactly at a common large $b_h$. In the regular $20/9$ expansion put $U(z)=z^3a$, $\eta=b_h^{-1/3}$, $z=\eta Z$. The cut equations are
$$
 U(\eta Z)=\mp i Z^3 .
$$
At $\eta=0$ choose $Z_\pm=C^{1/3} e^{\pm i\pi/6}$ on the specified sector. The derivative with respect to $Z$ is nonzero. Since $U=C+O(z^6)$, the nearby solutions have $Z=Z_\pm+O(\eta^6)$. Both induce the same exact boundary three-metric at large $b_h$. Their angles in $w$ tend to $\arg C\pm\pi/2$, with the same relative scalar phase as before. This is a local asymptotic comparison; it does not establish that the plus locus $\Gamma_+$ provides a regular interior filling (in the $20/9$ shot it does not, §3.2), and a dual prescription may also restrict the allowed orientations.

### Theorem 3. What is fixed on one ray

**Leading source.** Suppose $0<m^2<9/4$ and the fixed saddle has the non-resonant expansion of §1 in a regular sector. Use cuts with $\theta=-\pi/2+\delta x(y_h)$ and $\delta x=o(1)$ in that sector. Since $|a|^\lambda=|c_r|^\lambda e^{\lambda y_h}(1+o(1))$ and $\phi=e^{-\lambda y_h}e^{i\lambda\theta}(\alpha_r+o(1))$,
$$
 \lim_{y_h\to\infty}|a|^\lambda\phi
   =e^{-i\pi\lambda/2}\tilde\alpha_{\rm dS}.
$$
Deformations of the connector preserving the analytic continuation do not enter the limit. A fixed angular shift $\delta x$ instead multiplies the source by $e^{i\lambda\delta x}$ and the leading metric by $e^{-2i\delta x}$. Hence metric reality selects the direction only locally, or modulo $\pi$. The two directions in Theorem 2 are an example of that distinction.

**Attribution and range.** [Hertog and Hartle, arXiv:1111.6090, §V.A, p. 18](https://arxiv.org/pdf/1111.6090#page=18) restrict the asymptotic analysis to $2<m^2<9/4$ in $H=1$ units and remark that smaller positive masses should be similar. Their [§V.3 (V.C in the PDF), Eq. (5.14), pp. 21–22](https://arxiv.org/pdf/1111.6090#page=21) gives the minus-leg phase and explains why it is independent of the interior dynamics and regularity conditions. The *factor* is local. The coefficient of a particular regular saddle can still depend on its interior. The argument above records the assumptions behind this limit and its stability under offsets tending to zero. For a quadratic potential throughout their interval, $2\lambda>2$ and $2\mu>3$. The only weight-three contribution to $f$ is $-m^2\alpha_r\beta_r/9$, by the constraint in Theorem 2. Thus $[F]_0=c_r^3(-m^2\alpha_r\beta_r+m^2\alpha_r\beta_r)=0$, in agreement with their [§VI and Appendix A, Eqs. (A9)–(A11)](https://arxiv.org/pdf/1111.6090#page=33).

**Finite-cutoff corrections.** In the quadratic case $2<m^2<9/4$, $\lambda>1$ and $0<d<1$. For the straight minus ray the two scalar modes give
$$
 \tilde\chi_h^-=|c_r|^\lambda
    \big(\alpha_r e^{-i\pi\lambda/2}
       +\beta_r e^{-i\pi\mu/2}e^{-d y_h}\big)+O(e^{-2y_h}).
$$
Both terms have the same power of $|c_r|$ when the variable is height. For comparisons across a family of endpoints we assume uniform remainders, bounded coefficients and $|c_r|$ bounded away from zero. At equal heights $y_h=y_f$, subtracting the phase-rotated endpoint field then gives
$$
 \tilde\chi_h^- - e^{-i\pi\lambda/2} b^\lambda\chi =
 |c_r|^\lambda \beta_r e^{-i\pi\lambda/2}
     (e^{-i\pi d/2}-1)e^{-d y_f}+O(e^{-2y_f}).
$$
For equal radii on the nearby real-metric locus the same leading correction applies when the required shifts are $O(e^{-2y_f})$ or smaller. This uses $|a|\sim |c_r|e^y$ and the phase adjustment below. The coefficient $\beta_r$ is fixed by the continuation from the interior. The formula quantifies a departure from phase rotation alone and allows a unique map once a saddle and a cut have been selected. For smaller masses or other interactions additional local terms can enter before the fast mode.

In the asymptotically real frame, the leading metric corrections for this quadratic potential follow from $a w/c_r=1+w^2/(4c_r^2)-\alpha_r^2w^{2\lambda}/8-m^2\alpha_r\beta_r w^3/9+\cdots$. Since $w_-^3=i e^{-3y_h}$,
$$
 \frac{\operatorname{Re}a_-}{\operatorname{Im}a_-}
  =\tfrac18\operatorname{Im}(\alpha_r^2 e^{-i\pi\lambda})e^{-2\lambda y_h}
    +\tfrac{m^2}{9}\operatorname{Re}(\alpha_r\beta_r)e^{-3y_h}
    +o(e^{-3y_h}).
$$
The straight ray can therefore have a complex three-metric at finite height. For $m^2=2$ with even potential the same displayed terms apply, with the first zero for real $\alpha_r$. The locus $\Gamma_-=\{\operatorname{Re}a=0,\ \operatorname{Im}a>0\}$ is obtained by a horizontal displacement to leading order $-\operatorname{Re}a/\operatorname{Im}a$, since $\dot a\sim-i a$. In a finite-endpoint frame one must include the phase of $c_r$ as well.

The finite-endpoint reality condition $\operatorname{Im}\phi(\tau_f)=0$ gives
$\operatorname{Im}\alpha_r=-e^{-d y_f}\operatorname{Im}\beta_r+O(e^{-2y_f})$
under the same expansion. The distinction can already be seen on rigid dS. With $v=\sin^2(\tau/2)$ the regular linear solution is $\phi_0\,{}_2F_1(\lambda,\mu;2;v)$. For $0<d<1$ the [hypergeometric connection formula, DLMF 15.8.2](https://dlmf.nist.gov/15.8.E2) gives coefficients proportional to
$$
 \frac{\Gamma(\mu-\lambda)}{\Gamma(\mu)\Gamma(2-\lambda)}
        4^\lambda e^{i\pi\lambda/2},\qquad
 \frac{\Gamma(\lambda-\mu)}{\Gamma(\lambda)\Gamma(2-\mu)}
        4^\mu e^{i\pi\mu/2},
$$
since $v\sim i e^y/4$ on the dS line. Thus the two phases differ by $\pi d/2$ modulo $\pi$. Reality of the leading coefficient need not make the subleading coefficient real.

#### Lower masses and the double root

The following checks concern the constant in the **bare horizontal integrand**. A finite term after subtracting power divergences in the coordinate $w$ need not be a scheme-independent shift of a physical probability.

Write $L=\log w$, $a=c_r f/w$, $D=w\partial_w$, with $D(w^k p(L))=w^k(kp+p')$. The equations used in `fg_symbolic_proof.py` are
$$
\begin{aligned}
 -[(D-1)f]^2-\frac{w^2}{c_r^2}+\frac{f^2}{3}
    \left(\frac{(D\phi)^2}{2}+V\right)&=0,\\
 f\left(D^2\phi+V'(\phi)\right)+3[(D-1)f]D\phi&=0 .
\end{aligned}
$$
Solve successively in fractional powers of $w$, allowing polynomials in $L$ at a resonance. The acceleration equation supplies a check. In the next table $C=c_r$, $A=\alpha_r$ and the potential is quadratic except where indicated. The logarithmic columns give the coefficients of $w^\mu L$ in $\phi$ and $w^3 L$ in $f$.

| $m^2$ and interaction | $\lambda,\mu$ | scalar log | metric log | $[F]_0$ |
|---|---|---|---|---|
| $20/9$ | $4/3,5/3$ | $0$ | $0$ | $0$ |
| $2$ | $1,2$ | $0$ | $0$ | $0$ |
| $2$ with $+\phi^3/3$ | $1,2$ | $-A^2$ | $2A^3/9$ | $0$ |
| $27/16$ | $3/4,9/4$ | $9A^3/32$ | $-27A^4/512$ | $0$ |
| $5/4$ | $1/2,5/2$ | $-3A(9A^4 C^2+32)/(256 C^2)$ | $5A^2(9A^4 C^2+32)/(3072 C^2)$ | $A^2 C/8$ |

**At $m^2=5/4$**, the power counting $n\lambda+2\ell=3$ permits resonant terms. Their presence depends on the equations and couplings. For $V=3+5\phi^2/8$ the logarithms must be retained. The $A^6$ terms cancel in $F$ and the curvature term survives. Integrating from $\theta=-\pi/2$ to $0$ gives
$$
 I_h^{\rm fin}=2\pi^3 [F]_0=\frac{\pi^3}{4} A^2 C,\qquad
 \frac{d}{dy_h}(I_a-I_a^{\rm pow})=4\pi^2 i [F]_0+o(1) .
$$
Here $I_a^{\rm pow}$ denotes the power divergences specified in §3.3. For complex $A,C$ the real part of $I_h^{\rm fin}$ involves $\operatorname{Re}(A^2C)$. This is a correction to the suggested extension to smaller positive masses. The vanishing horizontal finite part does hold in the non-resonant example **inside** Hertog and Hartle's interval. The subleading logarithms here do not spoil the leading $w^{1/2}$ source.

**At $m^2=9/4$**, the upper endpoint is excluded from that interval. This is the Breitenlohner–Freedman (BF) bound for the sign-reversed EAdS mass. Here $\phi=w^{3/2}(A L+B)+o(w^{3/2})$, with $B$ defined in this logarithmic frame. The order-$w^3$ term of $f$ has coefficient $-(A L+B)^2/8-A^2/36$, giving $[F]_0=-A^2 C^3/4$. The minus ray yields
$$
 |a|^{3/2}\phi=|C|^{3/2}e^{-3i\pi/4}
       \left[A(-y_h-i\pi/2)+B\right]+o(1).
$$
For $A\ne0$ this simple rescaling grows linearly. A logarithmic source requires its own convention. This is a separate endpoint calculation.

For $m^2>9/4$, put $\nu=\sqrt{m^2-9/4}$. The modes $w^{3/2\pm i\nu}$ acquire the factors $e^{-3i\pi/4}e^{\pm\pi\nu/2}$ on the minus ray. The remaining $e^{\mp i\nu y_h}$ factors give a periodic leading expression for $|a|^{3/2}\phi$. It has no constant limit when a mode is nonzero, as sequences separated by whole periods retain different values for different starting phases. This concerns only that simple rescaling.

## 3. Numerical results and checks

### 3.1 Fixed endpoint and movable cuts

**Pure dS.** With $y_f=4$ the final radius is $27.30823$ and $\operatorname{Re}I_{\rm total}=-4\pi^2$. The following evaluations use the exact formulas of Theorem 1 (`exact_models.py`, `data_exact_models.json`).

| Choice | $y_h$ | $b_h$ | $R-\operatorname{Re}I_{\rm total}$ |
|---|---:|---:|---:|
| Earlier cut | 1 | 1.1752 | 11.3839 |
| Earlier cut | 2 | 3.6269 | 4.0316 |
| Equal height | 4 | 27.2899 | 0.5424 |
| Equal radius | 4.0007 | 27.3082 | 0.5420 |
| Continued beyond $y_f$ | 6 | 201.7132 | 0.0734 |

**Quadratic saddle (Model 3a).** We use $V=3+10\phi^2/9$, $|\phi_0|=0.8$, $y_f=6$. Shooting for real $a,\phi$ at the endpoint gives
$$
 \arg\phi_0=-2.172753677490919,\qquad x_r=1.635585169684344,\qquad
 b=196.48016415,\qquad \chi=0.003132242804 .
$$
This fixes one solution for §3.2. Varying $y_h$ does not retune the endpoint. The reference coefficients are $c_r\simeq0.487023080+2.314\times10^{-9}i$, $\alpha_r\simeq10.664763+1.140569i$ and $\beta_r\simeq-9.809353-8.427719i$. The phase $\arg c_r\simeq4.75\times10^{-9}$ illustrates why exact finite-endpoint reality and asymptotic reality must be distinguished.

For the minus side, `complex_ode_study.py` compares the straight cuts with cuts on $\Gamma_-$ (`data_ode_models.json`, `vertical_splits` and `real_eads_splits`).

| Cut | $y_h$ | $b_h$ | $\operatorname{Re}a/\operatorname{Im}a$ | $\tilde\chi_h$ |
|---|---:|---:|---:|---:|
| Straight | 2 | 3.5514 | $1.03\times10^{-2}$ | $-0.79875-1.40408i$ |
| Straight | 4 | 26.5838 | $1.25\times10^{-4}$ | $-1.23214-2.52614i$ |
| Straight | 6 | 196.4780 | $8.64\times10^{-7}$ | $-1.44275-3.12472i$ |
| $\Gamma_-$, equal height | 6 | 196.4780 | $<10^{-20}$ in magnitude | $-1.44275-3.12472i$ |
| $\Gamma_-$, equal radius | 6.000011 | 196.4802 | $<10^{-20}$ in magnitude | $-1.44275-3.12472i$ |

For equal height on $\Gamma_-$ the horizontal correction is $-8.6355\times10^{-7}$. For equal radius the change in $\tilde\chi_h$ from the straight height-six cut is $-4.23\times10^{-6}-7.18\times10^{-7}i$. The difference from $e^{-2\pi i/3} b^{4/3}\chi$ is much larger, $0.34614-0.02627i$. The leading $\beta_r$ term of Theorem 3 gives $0.34616-0.02622i$. The normalization at fixed height is $|c_r|^{4/3}$ for **both** modes. The factor $|c_r|^{5/3}$ would instead accompany $b_h^{-1/3}$ when expanding in the radius.

As a check with the **same real induced metric** on both sides, solve $a=\mp i b$ by complex Newton steps starting at the two height-six cuts. At $b_h=b=196.48016415$ this gives
$$
 \begin{aligned}
 y_h^-&=6.0000109803,&\tilde\chi_h^-&=-1.442751-3.124719i,\\
 y_h^+&=6.0000108867,&\tilde\chi_h^+&=-1.762691+3.444653i .
 \end{aligned}
$$
Both cuts entail a short returning segment (`data_two_legs.json`, `cut_at_b_h_equal_b`). The plus cut lies on the upper-homotopy asymptotic ray rather than an established regular EAdS filling (§3.2), and a dual prescription may also restrict the allowed orientations.

### 3.2 Regulated actions and homotopy class of the plus ray

Let $Y=Hy_h$ and $\Delta R=R_+-R_-$. Values with $Y>6$ extend the **same** shot into its asymptotic sector. They test a limit of the regulated ray action, with the plus ray reached from the South Pole via the reference point $x_r+6i$ (upper homotopy class; see below). To keep the original endpoint, the dS portion of such a contour must return to $Hy_f=6$. None of these rows substitutes a different final cosmology.

| $Y$ | $R_-$ | $R_+$ | $\lvert\Delta R\rvert$ | $e^{Y/3}\lvert\Delta R\rvert$ | $\lvert\tilde\chi_h^+-\tilde\chi_h^-\rvert$ |
|---:|---:|---:|---:|---:|---:|
| 6 | $-8.995755-32.704531i$ | $-10.411902-41.203791i$ | 8.61643 | 63.66729 | 6.57716 |
| 12 | $-3.249315-37.365813i$ | $-3.425074-38.516691i$ | 1.16422 | 63.56436 | 7.04382 |
| 18 | $-2.463523-37.994709i$ | $-2.487260-38.150464i$ | 0.157553 | 63.56137 | 7.10826 |
| 21 | $-2.385760-38.056931i$ | $-2.394492-38.114230i$ | 0.0579604 | 63.56132 | 7.11465 |
| 24 | $-2.357153-38.079821i$ | $-2.360365-38.100900i$ | 0.0213224 | 63.56132 | 7.11700 |
| 36 | $-2.340809-38.092899i$ | $-2.340868-38.093285i$ | 0.000390534 | 63.56132 | 7.11835 |
| 48 | $-2.340509-38.093138i$ | $-2.340511-38.093145i$ | $7.153\times10^{-6}$ | 63.56132 | 7.11837 |

The measured $\log(\lvert\Delta R(21)\rvert/\lvert\Delta R(24)\rvert)/3$ is $0.33333337$. Theorem 2 predicts $e^{Y/3}\Delta R\to-9.57580-62.83586i$, of modulus $63.56131525$. The two limiting actions and the limiting scalar data in `data_two_legs.json` are
$$
 R_\infty^\pm\simeq -2.34050387-38.09314263i,\qquad
 \tilde\alpha_h^-\simeq-1.66475819-3.75752518i,\qquad
 \tilde\alpha_h^+\simeq-2.42173317+3.32048548i .
$$
The scalar separation tends to $7.11837$. Both unscaled fields decay to zero. The common regulated ray limit need not equal the *real part* of the action at the finite endpoint.

**Homotopy class and interior behavior of the plus ray.** `plus_ray_homotopy.py` (`data_plus_ray_homotopy.json`) maps the interior continuation between the minus ray $x_a^-\simeq0.06479$, the reference line $x_r\simeq1.63559$ and the plus ray $x_a^+\simeq3.20638$ in 42-digit Taylor arithmetic cross-checked against DOP853. The two rays have qualitatively different interior behavior:

- *Minus side (regular EAdS filling).* Following the straight minus ray $x_a^-$ down from $y=6$ to $y=0$ agrees with integrating from the SP along $[0,x_a^-]$ to $1.7\times10^{-27}$ in $a$, $7.7\times10^{-26}$ in $\phi$, and $4.7\times10^{-24}$ absolute ($1.6\times10^{-32}$ relative to $|I(y=6)|$) in $I$; interior grid scans over $[x_a^-,x_r]\times[0,6]$ and $[0,x_a^-]\times[0.05,6]$ find no singularities. Tracing the real-negative-metric locus $\Gamma_-=\{\operatorname{Re}a=0,\ \operatorname{Im}a>0\}$ downward from $y=6$ connects smoothly to the regular South Pole $\tau=0$ ($a\to0$, $\dot a\to1$, $\phi\to\phi_0$, $\dot\phi\to0$, with $x(y)\sim\frac{\operatorname{Im}V(\phi_0)}{18}y^3\simeq0.03688y^3$).
- *Plus ray downward continuation (not a regular origin).* Following the straight plus ray $x_a^+$ down from $y=6$ on the upper continuation reaches $y=0$ with
$$
 a(x_a^+ + 0i)\simeq -0.48201 - 1.15257i,\qquad |a(x_a^+ + 0i)|\simeq 1.24930,\qquad \phi(x_a^+ + 0i)\simeq 0.34670 - 0.16514i,
$$
with constraint residual $6.5\times10^{-30}$ (DOP853 agrees to $5.7\times10^{-12}$), rather than a regular origin $a=0$. Continuing to $y<0$ bounces back to exponential growth ($|a|\simeq1.089$ at $y=0.25$, $|a|\simeq9.201$ at $y=-2$). Tracing the real-negative-metric locus $\Gamma_+=\{\operatorname{Re}a=0,\ \operatorname{Im}a<0\}$ downward from $y=6$ curves left into the interior and terminates directly at the crunch branch point $\tau_2$ below (reaching $|a|\simeq1.92\times10^{-4}$ within $10^{-11}$ of $\tau_2$, with $|\dot a|\simeq4.75\times10^7$ and $\operatorname{Re}\phi\simeq-21.48$; 42-digit mpmath polish near $\tau_2$ agrees with DOP853 to $4.7\times10^{-12}$ and matches the local cube-root incoming ray $\tau-\tau_2\sim i b_h^3/(3a^2\dot a|_{\tau_2})$ to $<2\times10^{-10}$ at $b_h\simeq0.005$), not at a regular cap.
- *Interior branch points and required homotopy class.* In the strip $x_r<\operatorname{Re}\tau<x_a^+$ on the upper continuation sheet, there are two kinetic-dominated crunch branch points where $a\sim c_j(\tau-\tau_j)^{1/3}$ and $\phi\sim\mp\sqrt{2/3}\log(\tau-\tau_j)$ ($a\dot\phi/\dot a\to\mp\sqrt6$ to $>12$ digits, with nontrivial loop monodromy):
$$
 \tau_1\simeq 2.28590520 + 1.23451335\,i,\qquad \tau_2\simeq 2.85109205 + 0.30898670\,i,
$$
plus a further crunch branch point beyond $x_a^+$ near $\tau_3\simeq3.65632647+0.16401017\,i$. Reaching the plus asymptotic continuation of Theorem 2 from the SP therefore requires a connector in the **upper homotopy class** passing above $\tau_1$ and $\tau_2$ — in particular, above $Hy\approx1.24$ (since $\operatorname{Im}\tau_1\simeq1.23451$). Horizontal connectors at $Hy_c=1.3,2.0,6.0$ and the diagonal route $0\to x_a^++4i\to x_a^++6i$ (which crosses $x=2.286$ at $y\simeq2.85>1.24$) all agree at $x_a^++6i$ to $<3\times10^{-29}$ in $a,\phi,I$ (and $<2\times10^{-23}$ in $R$), and a DOP853 bracket directly pins the sheet jump between $Hy_c=1.234$ (lower sheet, agreeing to $4.2\times10^{-12}$) and $Hy_c=1.235$ (upper sheet, agreeing to $8.2\times10^{-13}$). The upper box $[x_r,x_a^+]\times[1.25,6]$ has closed-loop residual $<1.5\times10^{-29}$ in mpmath and no interior singularities on an $18\times32$ DOP853 grid ($\min|a|\simeq0.672$).
- *Other homotopy classes.* Going from the SP along the real axis $0\to x_a^+$ and then vertically up (or using horizontal connectors at $0\le Hy_c\le1.20$, passing below $\tau_1$) gives a **different continuation** at $x_a^++6i$: $a\simeq-69.5700+59.1912i$ ($|a|\simeq91.3432$, $\arg a\simeq+0.7756\pi$) and $\phi\simeq0.05315-0.34392i$. Continuing upward to $y=12$ on this lower sheet gives $\arg a\simeq+0.7743\pi\ne\pm\pi/2$, so $x=x_a^+$ is not even asymptotically negative-signature $S^3$ there. Passing above $\tau_1$ and below $\tau_2$ yields a third distinct continuation at $x_a^++6i$ ($a\simeq1.1094+1.1924i$, $\phi\simeq1.6396+6.0933i$).

Accordingly, for this shot $x_a^+$ is an **asymptotic ray of the upper analytic continuation**, not an established second regular EAdS leg.

**Stable evaluation.** At $Y=24$, $\lvert I_a\rvert$ is about $8.48\times10^{31}$. Direct double-precision subtraction would lose the entire finite part. `two_leg_check.py` starts with a 48-digit Taylor integration from the SP through the real endpoint and then across to each ray at $Y=6$. Beyond there it integrates a regular system on each ray and on the reference line. The initial actions are evaluated separately with no common limit imposed.

In $H=1$ units let $h=a_y/a$, $v=\phi_y$, $s=h-1$. The constraint is $h^2=1-a^{-2}+(v^2+m^2\phi^2)/6$. Differentiating $R=I_a+I_{\rm ct}$ and using it gives
$$
 R_y=2\pi^2 i a^3\left[-\tfrac12(v+\lambda\phi)^2
       +3s(s+a^{-2}-\lambda\phi^2/2)\right].
$$
For $z=w^{1/3}$ take $U=z^3 a$, $P=z^{-4}\phi$, $Q=dP/dz$ and define
$$
 D_1=-\lambda P-zQ/3,\quad
 T=-U^{-2}+z^2(D_1^2+m^2P^2)/6,\quad
 S=T/(1+\sqrt{1+z^6 T}) .
$$
Then $v=z^4D_1$, $s=z^6 S$, using the branch $h\to1$. The equations with primes denoting $d/dz$ become
$$
 U'=-3z^5 S U,\quad P'=Q,\quad Q'=-27z^4 S D_1,\quad
 R'=i\pi^2 U^3\left[Q^2/3-18z^2 S(S+U^{-2}-\lambda z^2 P^2/2)\right].
$$
These right-hand sides are regular at $z=0$ for $U(0)\ne0$. [The outer-region bound](CERTIFICATE.md) gives a sufficient condition on the height-six data for a common continuation on $|z|<0.14$. The shot satisfies those inequalities numerically. This argument only concerns the asymptotic part after one fixed SP path. In particular $Q(0)=\beta_r$ and $R'(0)=i\pi^2 c_r^3\beta_r^2/3$, independently recovering the first correction. Integration in the real variable $t=e^{-Y/3}$ with $z=t e^{i\theta/3}$ reaches $t=0$ without fitting an intercept.

**Error checks.** The maximum change in $R$ on reducing the DOP853 step cap from $e^{-2}/16$ to $e^{-2}/32$ was below $3\times10^{-13}$. Both terminal values agreed with the separately continued reference ray to within $10^{-12}$. A direct order-36, 48-digit Taylor continuation in $\tau$, adding the signed counterterm of §1 at $Y=9,12,18,24$, differed by less than $2\times10^{-11}$. As a further check using only those direct results, set $r=e^{-2}$. The two estimates
$$
 \frac{R_\pm(24)-r R_\pm(18)}{1-r}
$$
are $-2.34050380-38.09314263i$ (plus) and $-2.34050394-38.09314263i$ (minus). The differences from the compact calculation are below $7.2\times10^{-8}$. These comparisons measure numerical consistency. They do not bound every source of error.

### 3.3 Resonant subtraction and the BF endpoint

**Model 3b, $m^2=5/4$.** Here $|\phi_0|=0.6$ and $y_f=6$. Write $F=\sum_{k=1}^3 D_k w^{-k}+D_0+o(1)$ with
$$
 D_3=3C^3,\qquad D_2=-A^2 C^3/2,\qquad
 D_1=3C(5A^4 C^2-64)/256,\qquad D_0=A^2 C/8 .
$$
For the horizontal path from $w_-=-i e^{-y_h}$ to $w_r=e^{-y_h}$, subtract
$$
 I_h^{\rm pow}=4\pi^2\sum_{k=1}^3 D_k\frac{i}{k}(1-i^k)e^{k y_h}.
$$
For $I_a$ replace $(1-i^k)$ by $i^k$. These signs follow by evaluating the primitive $i w^{-k}/k$ at the endpoints. All coefficients remain complex until **after** subtraction. With $A\simeq1.0202680072+1.01513\times10^{-5}i$ and $C\simeq0.50153016775+1.43044\times10^{-9}i$, the predicted horizontal constant is $2\pi^3D_0\simeq4.0468324656+0.0000805404i$.

| $y_h$ | $\operatorname{Re}(I_h-I_h^{\rm pow})$ | $\operatorname{Im}(I_h-I_h^{\rm pow})$ | Absolute complex error from $2\pi^3D_0$ |
|---:|---:|---:|---:|
| 6 | 4.01089162 | 0.03675768 | $5.14\times10^{-2}$ |
| 8 | 4.04218499 | 0.00471713 | $6.56\times10^{-3}$ |
| 12 | 4.04675562 | 0.00015650 | $1.08\times10^{-4}$ |
| 16 | 4.04683121 | 0.00008178 | $1.76\times10^{-6}$ |
| 20 | 4.04683245 | 0.00008056 | $2.84\times10^{-8}$ |

The order-36, 56-digit calculation in `complex_ode_study.py` uses the first corrections to $a w$ and $\phi/\sqrt w$ at reference height 48 and repeats the subtraction using height 44. The change in the horizontal remainder is below $2\times10^{-11}$ over this grid. Specifically, writing $u_* = e^{-y_{\rm ref}}$ and $p_*=\phi/\sqrt{u_*}$ on the reference line, the estimates are
$$
 \widehat C=\frac{a u_*}{1-p_*^2 u_*/8},\qquad
 \widehat A=p_*+\frac{3}{16}p_*^3 u_* .
$$
They follow from $f=1-A^2 w/8+O(w^2)$ and $\phi/\sqrt{w}=A-3A^3 w/16+O(w^2\log w)$. The leading error of the $C$ extraction scales as $e^{-2y_{\rm ref}}$ and is amplified by $e^{3y_h}$. The earlier extraction at $y_{\rm ref}=12$ gave a misleading near match at $y_h=6$. This table replaces that estimate. The unit increment of $\operatorname{Im}(I_a-I_a^{\rm pow})$ over $[19,20]$ is 2.576293564, compared with $4\pi^2\operatorname{Re}D_0=2.576293563$.

**Check without the subtraction coefficients.** Let $E$ shift the height forward by one. Applying $\prod_{k=1}^3(E-e^k)/(1-e^k)$ to the raw horizontal integrals annihilates the three divergent exponentials and preserves constants. Applied to the unit differences of $I_a$, it extracts the slope up to decaying terms. This gives 4.04683177 for the real horizontal constant using heights 17–20 and 2.57629358 for the imaginary slope using heights 16–20 (`patch_checks.py`, `data_patch_checks.json`). To recompute the power subtraction and the two-ray comparison from saved data, run `python3 verify_results.py`.

**Model 3c, $m^2=9/4$.** At the same $|\phi_0|$ and $y_f$ the minus-leg rescaled field is $-2.70512-4.89015i$ at $y_h=6$ and $-4.61421-8.54510i$ at 10. The late slope is approximately $-0.4773-0.9137i$. This illustrates the double-root formula of Theorem 3 with nonzero log coefficient. The special mass affects the choice of asymptotic source variable.

### 3.4 Integration accuracy and related examples

**Shooting and paths.** The main ODE calculation (`complex_ode_study.py` and `complex_ode_models.py`) starts at the regular SP using the series with $a=\tau-V(\phi_0)\tau^3/18+\cdots$ and $\phi=\phi_0+m^2\phi_0\tau^2/8+\cdots$. It shoots using SciPy DOP853, then refines the phase and $x_r$ by Newton steps with mpmath Taylor integration. For Model 3a the two endpoint imaginary fractions are below $10^{-25}$ after refinement. The double-precision and refined endpoint values differ relatively by about $5.2\times10^{-15}$ in $a$, $1.1\times10^{-14}$ in $\phi$ and $1.4\times10^{-14}$ in the bare action. This last relative test alone would be insufficient for a regulated action.

The table compares Taylor runs to the order-40 reference at the minus-ray cut $y_h=6$ using 50-digit arithmetic. Both order and local tolerance change. The constraint residual is the absolute discrepancy of the first equation in §1 divided by $\lvert a\rvert^2$.

| Order | Tolerance | Relative $a$ error | Relative $\phi$ error | Relative $I_a$ error | Absolute $R$ error | Constraint residual |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | $10^{-18}$ | $3.08\times10^{-21}$ | $9.67\times10^{-20}$ | $1.28\times10^{-19}$ | $3.89\times10^{-11}$ | $1.40\times10^{-24}$ |
| 24 | $10^{-26}$ | $5.01\times10^{-30}$ | $8.78\times10^{-27}$ | $1.20\times10^{-28}$ | $3.87\times10^{-20}$ | $6.74\times10^{-32}$ |
| 32 | $10^{-36}$ | $6.09\times10^{-41}$ | $1.48\times10^{-36}$ | $1.58\times10^{-39}$ | $4.20\times10^{-31}$ | $1.62\times10^{-41}$ |
| 40 | $10^{-44}$ | reference | reference | reference | reference | $2.42\times10^{-49}$ |

The path via the minus cut at height 4 and the direct diagonal give relative differences in $I_{\rm total}$ of $3.16\times10^{-30}$ and $3.09\times10^{-30}$ from the contour via $x_r$ on the real axis. At the plus cut at height 6, the two routes tested in `complex_ode_study.py` (the diagonal $0\to x_a^++4i\to x_a^++6i$ and the contour via $x_r+6i$) give relative differences $2.72\times10^{-29}$ in $a$ and $2.21\times10^{-28}$ in $I_a$, and absolute difference $4.38\times10^{-20}$ in $R$. Both routes lie in the upper homotopy class passing above the interior branch points $\tau_1,\tau_2$ identified in §3.2, whereas going from the SP along the real axis to $x_a^+$ and then up passes below them and yields a different continuation. These checks do not decide whether the gravitational integration cycle admits both orientations.

**Varying the final height separately.** To check the finite-endpoint reality condition of Theorem 3, `patch_checks.py` repeats the shooting at $|\phi_0|=0.8$ for $y_f=6,8,10,12,14$. The resulting $\operatorname{Im}\alpha_r$ are $1.140569,0.560455,0.280918,0.142416,0.072640$. Each agrees with $-e^{-y_f/3}\operatorname{Im}\beta_r$ within $1.2\times10^{-6}$. These are **different saddles**. The convergence test in §3.2 keeps $y_f=6$ fixed.

**Other regimes.** The following comparisons delimit the scope of the phase argument.

- For $m^2=3$, $|\phi_0|=0.5$, $y_f=6$ (Model 3d), the minus-ray magnitudes $|a|^{3/2}|\phi|$ at integer heights 3–9 are $0.721,0.099,0.607,0.874,0.527,0.197,0.775$. This illustrates the oscillatory modes of Theorem 3.
- For $V=\phi^2/2$, $|\phi_0|=4$, $y_f=3.2$ (Model 4), the finite cuts on $\Gamma_-$ at $y_h=1,2,3.2$ have $x_a-x_r=-1.070,-1.351,-1.992$ and $b_h=1.451,6.262,27.686$. This bending is consistent with the approximate inflationary AdS contour in [Hertog and van der Woerd, §3](https://arxiv.org/pdf/1509.03291#page=11). There is no positive constant term in this potential to provide the $H$ of §1 at its minimum. These finite data do not test a fixed-$H$ UV limit.
- For $V=-e^{-\sqrt8\phi}$ (Model 5), the flat contracting scaling solution used near a crunch has $a\propto(-t)^{1/4}$, $\phi=\log(-t)/\sqrt2+\mathrm{const}$, $t<0$. In Lorentzian time $H_L=1/(4t)$ and $\epsilon_H=-\dot H_L/H_L^2=4$. This follows by inserting the ansatz with $Vt^2=-1/16$ into the flat Friedmann and scalar equations. The curvature scale varies on this solution. This is only a scaling check, without a numerical claim about a regular ekpyrotic saddle.

## 4. Relation to the platform question and prior work

[Lehners, §5.2](https://arxiv.org/html/2303.08802v3#S5.SS2) asks whether separation of the EAdS and dS parts is unique, and how to obtain the intermediate data from the final fields. [Hertog and Hartle, §§IV–V](https://arxiv.org/pdf/1111.6090#page=14) already exhibit contour freedom and the pure-gravity cancellation. They also discuss a possible physical choice of the horizontal surface in footnote 14. Their asymptotic relation in **§V.3 (PDF §V.C), Eq. (5.14)** supplies the interior-independent scalar phase for $2<m^2/H^2<9/4$. The finite-cut analysis here distinguishes a choice of surface from that phase relation. Our $5/4$ result qualifies their remark about lighter positive masses. Our $9/4$ calculation concerns the excluded endpoint. Neither changes their vanishing horizontal constant within the stated interval.

### The restricted ABJM family

The partial result listed on the platform, [Hertog, Pauwels and Venken, Eqs. (2.18), (3.2)–(3.3)](https://arxiv.org/pdf/2411.18396#page=13), matches a restricted source family and computes a measure. It gives **two solutions** parametrized by $c$ and $1/c$ with the same leading scalar profile and opposite actions. Here $c$ is their model parameter, unrelated to the scale factor coefficient of §1. For $c>0$, $L_{\rm AdS}=1$ and a fixed sign of the leading scalar, their conventions give
$$
 \varphi_B=\frac{4\sqrt{6c}}{1+c},\qquad
 I_{\rm SUSY}^{\rm reg}(c)=4\pi^2\frac{1-c}{1+c}.
$$
At $c=1/4,4$ these yield $\varphi_B=3.91918$ and actions $+23.68705,-23.68705$. At equal radial coordinate $\rho_h=4$, $\operatorname{Im}(2a_E\varphi)$ is 3.83288 and 4.00514, respectively, with the normalization of this example. Equality of a leading profile does not imply a pair of identical real finite endpoints. This branch comparison provides no action difference between the two asymptotic rays of Theorem 2.

For clarity about the continuation in `exact_models.py`, set $v=e^{-\rho}$ and $D_c(v)=(1+v)^2+c(1-v)^2$. We take
$$
 \varphi_c(v)=\sqrt6\,\operatorname{atanh}\!\left(\frac{4i\sqrt c\,v}{D_c(v)}\right).
$$
Near $v=0$, $D_c(-v)=cD_{1/c}(v)$, so the analytic continuation by $\rho\mapsto\rho+i\pi$ gives $\varphi_c(-v)=-\varphi_{1/c}(v)$ and $a_{E,c}(-v)=-a_{E,1/c}(v)$. Taking a fresh square root at the endpoint can reverse the scalar sign. The metric-component pole at $\rho_B=2i\arctan(c^{-1/2})$ lies on the imaginary axis. A shift at large **positive** $\operatorname{Re}\rho$ avoids it. The actions quoted above compare solutions each initialized at its own regular origin. The supporting files also check the proper-coordinate identity $9c_3=2\bar\alpha\bar\beta$ for $2a_E e^{-\rho_{\rm proper}}=1+\cdots+c_3 e^{-3\rho_{\rm proper}}+\cdots$ and $\varphi=i(\bar\alpha e^{-\rho_{\rm proper}}+\bar\beta e^{-2\rho_{\rm proper}}+\cdots)$.

### What follows for a fixed dual theory

With the model and subtraction functional fixed, the field equations constrain the saddle, and the total action is insensitive to the allowed junction moves. A separate specification of the radial scale, field variables and admissible orientation can determine which representative data a field theory uses. We have not equated different finite-radius partition functions at one prescribed $\zeta$. The distinction is essential to interpreting the negative answer about the cut and the conditional positive answer about a leading source. [Reproduction commands and data files](README.md) accompany the solution.
