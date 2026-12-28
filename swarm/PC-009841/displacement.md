# Conditional two-color trace at a small tilt

**Proved analytically.** This is the coefficient estimate (12) of [residual.md](residual.md), with its notation. We give details because a quadratic exponent error of order $m\eta |z|^2$ would change the answer. Two cancellations below reduce the errors to smaller order.

Use $r=n/h\to1+\rho>1$ locally. Write $a_j=h|y_j|^2$ and $P_i=h^{-1}\sum_j a_j^i$. The deterministic estimates start on
\[
        \max a_j\le C\log m,\qquad
        P_2=2+O(\eta^2\log^{12}m),\qquad P_3=6+O(\eta),
                         \qquad P_j=O(1)\quad(4\le j\le 10).    \tag{1}
\]
They will be restricted further by a likelihood slope condition. Throughout, constants may be chosen uniformly on compact neighborhoods of the limiting ratios. In particular $l_0\asymp m\eta$, $H\asymp m/\eta$, $B=h-1$, and $R=\lfloor m^{0.11}\sqrt H\rfloor=o(l_0)$ as in residual.md.

We first check typicality. Write $L_\ell=L_{n,\ell}(y)$ as in (5) of [layers.md](layers.md). Use its canonical comparison at density $r-1$ in place of $\rho$, choosing $r'$ there to give the tilted mean of the bulk total exactly $n-\ell$. This is possible for $\ell=l_0+O(R)$ because the required tilted mean per mode differs from $r$ by a negative quantity of order $\eta$. Thus $r-1-r'\asymp\eta$. The comparison costs only a polynomial factor. To see this, the prescribed total before the common tilt conditional on all clicks is at its mean and has inverse polynomial mass by Stirling. After the common tilt, the bulk mass at its mean is inverse polynomial. The auxiliary leading count has mean $\ell$ and is a sum of one geometric and $h-1$ independent mixtures of zero and a geometric, with nonzero-component probabilities of order $\eta$ and conditional geometric means bounded above and away from zero. Force the number of geometric components to the nearest integer to its mean and then their sum including the extra geometric to $\ell$. Both masses are inverse polynomial by Stirling, as $h\eta\to\infty$. Section 3 of layers.md now gives $L_\ell\le m^C L_{\rm can}$.

Under the canonical law $y$ is the direction of independent unit-variance samples as in Section 4 there. The squared moduli have uniform exponential tails. Their fixed moments of order $j$ are $j!+O_j(\eta^2)$. Indeed before rescaling to unit variance the law is the difference of two exponential densities of means $q'$ and $q'(1-q')$, with weights $1/p'$ and $-(1-p')/p'$, where $p'=(r-1)/r$ and $q'=(r-1-r')/r$. Rescale by the mean $q'(1+q'/(r-1))$ and the linear term cancels. To bound the errors at sample size $h$, truncate at $C\log m$ and use the bounded-sum exponential inequality on the powers through ten, then divide by the appropriate power of the sample mean. The errors are $O(m^{-1/2}\log^{12}m)$ with arbitrarily high polynomial probability by increasing $C$. We use the logarithmic slack in (1) since $m\eta^4$ can be only bounded at the lower endpoint. This proves typicality under $L_\ell$, hence under the mixture $L_y$ by (3) of residual.md.

## 1. A generating function for a fixed leading direction

Let $P$ mean the all-click projector without a total constraint on one color, acting on $h$ modes. In this file $P_i$ are power sums, distinguished by subscripts. In $c=1$ or $2$ colors use the unnormalized coherent ket $|x\rangle=e^{a^\dagger x}|0\rangle$ in the leading mode and the formal bra $\langle z'|$ with independent variables, so the overlap is $z'x$. Use $D(t)=\operatorname{diag}(t_i)$ and, for two colors,
\[
      S=\begin{pmatrix}1&u\\v&1\end{pmatrix},\qquad C=D(t)S.
\]
In one color take $S=1$. Define
\[
 F(t,S,x,z')=\operatorname{tr} P^{\otimes c}
        \left( |D(t)x\rangle\langle z'|\otimes
                                  \Gamma_{\rm bulk}(C)\right).  \tag{2}
\]
The bulk is $y^\perp$. We may arrange $y_j\ge0$ by output phases. All $t_i$ will have moduli tending to $t_*=1-1/r$ in the sense $|t_i|-t_*=o(1)$, unless using a small fixed neighborhood of this point to justify analyticity.

For a color vector $w$ put $D_w=e^{a^\dagger w-\bar w a}$ at one spatial mode. When integrating against $d^{2c}w/\pi^c$ we have
\[
 F=e^{z'S^{-1}x}\int
    e^{-|w|^2/2-z'w+\bar w S^{-1}x}
       \prod_{j=1}^h g(C,y_jw)\ \frac{d^{2c}w}{\pi^c},\quad
 g(C,w)=\operatorname{tr} P_{\rm site}\Gamma(C)D_w.               \tag{3}
\]
Here $P_{\rm site}$ requires a click in each color. To check the identity write the operator inside (2) as $\Gamma(C)$ on all sites times $|S^{-1}x\rangle\langle z'|\otimes I$. The latter leading operator equals the integral of $D_w$ with the displayed exponential including the outside factor. Testing on two coherent vectors proves this by the elementary complex Gaussian integral, using $D_w=e^{-|w|^2/2}e^{a^\dagger w}e^{-\bar w a}$. Changing modes now gives (3). In one color
\[
            g(t,w)= e^{-|w|^2/2}
                       \big[a e^{-(a-1)|w|^2}-1\big],
              \qquad a=(1-t)^{-1}.                              \tag{4}
\]
This follows by the geometric trace and the exponential series. In any fixed number of colors the site function is analytic for $\|C\|<1$ and $w,\bar w$ treated as independent near zero. For example insert or omit vacuum on any subset by inclusion-exclusion. In a coherent trace integral the resulting series sums to Gaussian integrals with quadratic part strictly decaying on each compact subball of $\|C\|<1$, and entire dependence on the two linear sources. Equivalently use the kernel of $\Gamma(C)$ on coherent vectors, $e^{z' Cx}$, setting omitted coordinates to zero on the traced states. In particular all fixed derivatives used below are locally bounded. The function is invariant under common phase of the displacement.

We record the bounds used in the saddle argument. They apply for $|x|+|z'|=O(\sqrt{h\eta})$.
* If $C=t_* U$ with $U$ unitary then $|g(C,w)|\le [t_* /(1-t_*)]^c$ for real integration variables. This follows by tracing the product of the two unitaries $\Gamma(U)D_w$ against the positive $P_{\rm site}\Gamma(t_* I)$. At $w=0$ the inequality is strict unless $U=I$. In fact equality forces scalar action on all positive occupations. For two colors first apply it to $(1,1)$, so $U$ is diagonal or a phased exchange. The exchange fails on $(1,2)$ and the diagonal case forces both phases one by comparing $(1,1),(1,2),(2,1)$. The one-color proof is identical using counts one and two. On norm subballs the bound changes by $O(\|\delta C\|)$ uniformly in real $w$, since the sum of the operator derivative norms times sector dimensions converges geometrically.
* For $C$ near $t_* I$ one can therefore use an analytic saddle near zero in $W=w/\sqrt h,\ \widetilde W=\bar w/\sqrt h$. More precisely, for $|u|+|v|$ and the distances of $t_i$ from $t_*$ at most $(\log m)^{-4}$, the log of (2) equals $h$ times the critical value of the exponent of (3) divided by $h$ (including the outside term), plus the log Gaussian prefactor and $o(1)$. The prefactor is smooth, bounded and bounded away from zero. This holds for complex parameters and all phases of the sources. Its one-color limit at $t=t_*$ is $1/(1+r)$. We detail the estimates to specify the derivatives and error.
* If $C$ is an $o(1)$ perturbation of $t_* U$ far from the identity angle, the integral is exponentially negligible relative to the unperturbed value $[t_* /(1-t_*)]^{ch}$ up to factors $e^{O(h\eta)}$, in the uses below where $U$ includes the coefficient phases. We give the quantitative version next.

Here are details including the intermediate angles. On $|W|\le c_0/\sqrt{\log m}$ the exponent divided by $h$ has an analytic logarithm of each site factor, using (1) and small $c_0$. The sums of fixed derivatives through order ten are bounded there after division by $h$, by the empirical moments. At zero sources and $C=t_*I$ the quadratic part is $-(1+r)\widetilde W W$ by (4). At other nearby $C$ it stays uniformly negative in real part on the original contour, with no linear term in the site logs. The critical point for the two independent variables exists uniquely near zero by the implicit equation and has size $O(\sqrt\eta)$, also for sources of any fixed constant times this size after dividing by $\sqrt h$. Shift the real integration cube of radius $c_1/\sqrt{\log m}$ in the real and imaginary components of $W$ to pass through it in the complexification. Boundary errors are exponentially small relative to the saddle, by the negative quadratic bound, since the shift is $O(\sqrt\eta)$. On the shifted cube the real part drops at least quadratically by Taylor's formula and the same uniform second derivative bound. Integrating within $\log m/\sqrt h$ of the critical point gives the nonsingular Gaussian prefactor times $1+o(1)$ with Taylor remainder $O(\log^3 m/\sqrt h)$, and the rest is negligible. At zero sources (4) gives the asserted one-color prefactor by Gaussian integration. Outside the original cube the unitary bound above, the factor $e^{-|w|^2/2}$ and the source cost $O(\sqrt{h\eta}|w|+h\eta)$ give a relative bound $e^{-c h/\log m}$ when the parameters differ from $t_*I$ by $O((\log m)^{-4})$. All estimates are uniform, so analytic differentiation on smaller disks by Cauchy is valid.

For the far angles that occur in (3) the reference unitary is $U=\operatorname{diag}(e^{i\phi_i})O_\omega$ or just the diagonal phase. Here use (2) also with $S=O_\omega+o(1)$ where necessary, with inverse uniformly bounded. In our applications $\|C-t_* U\|=O(\eta+R/m)$ and $t_i$ have the positive saddle moduli. At $w=0$ the loss in the one-site absolute bound is at least $c\min(1,\operatorname{dist}(U,I)^2)$. Near the identity expand $U=e^{iG}$ and use the variance of the number-preserving generator $a^\dagger G a$ under the strictly positive thermal weights on the all-positive occupations. It is positive definite in Hermitian $G$ since zero variance forces scalar action there, which forces all entries of $G$ zero by the same number states. The third moment bound is uniform for unit generators by the geometric tail. Compactness gives the rest. If $|W|\ge c_2(\log m)^{-5}$ the bare Gaussian tail dominates all source and perturbation costs on the original integral. Below that radius the average log loss for angles of distance at least $c_3(\log m)^{-4}$ persists, since the variation in each site from $w=0$ is $O(a_j |W|^2)$ by phase invariance. Use the additive bound on each modulus, then the arithmetic-geometric mean to multiply, so no issue arises at zeros. Consequently the regions farther than a constant times $(\log m)^{-4}$ from the aligned phases and rotations are negligible by $e^{-c h/(\log m)^{10}}$ up to costs $e^{O(h\eta+R)}$. These radii can use arbitrary fixed constant multipliers throughout. Close to rotation by $\pi$ take out the common sign. It acts trivially on the fixed bulk number $2N$. For rotations close to zero we will factor out the two diagonal entries explicitly.


## 2. A flat likelihood over the relevant count fluctuations

In one color set $s=xz'/h$ and let $f(t,s)$ denote the critical value per site just computed. By phase symmetry only the product matters. Put
\[
   B_t(R')=\log(a e^{-(a-1)R'}-1),\qquad
   D(R')=1-h^{-1}\sum_j a_j B_t'(a_j R').
\]
The critical product $R'=\widetilde W W$ solves
\[
   R'=-s/D(R')^2,\qquad
       W=x/(\sqrt h D),\qquad \widetilde W=-z'/(\sqrt h D).
\]
Differentiating the critical value gives
\[
       f_s=1-1/D,\qquad f_{\log t}=h^{-1}\sum_j
                                       \partial_{\log t}B_t(a_j R').
                                                                    \tag{5}
\]
At $s=0$, $f=\log(t/(1-t))$, $f_s=a/(a+1)$. These formulas have uniformly bounded derivatives of the fixed low orders below for $|s|\le C\eta$ by (1) and the implicit equation, with $\partial_{\log t}=t\partial_t$. They also follow directly by solving for $R'$ near zero, since $D(0)=1+a$.

For an integer top count $\ell\asymp l_0$ put $b=\ell/h$. The positive coefficient saddle $t,s$ solves
\[
                         f_{\log t}=r,\qquad s f_s=b.             \tag{6}
\]
It exists near $t_*,0$, smoothly in $b$ by the two nonzero diagonal derivatives at $b=0$. Thus $t=t_*+O(b)$, $s\sim b(r+1)/r$. Let $V_f$ denote the Hessian of $f$ in the two log variables, with diagonal entries $r(r-1)+O(b)$ and $b+O(b^2)$ and mixed entry $O(b)$. Write $U_\ell$ for the unnormalized trace of $P$ against a top number state and identity at bulk number $n-\ell$. The coefficient of $t^n(xz')^\ell$ in (2) times $\ell!$ yields
\[
      U_\ell=(1+o(1))\, \frac{\ell!\, e^{h f(t,s)}}
                  {t^n(hs)^\ell 2\pi h\sqrt{\det V_f}\,(1+r)}.
                                                                    \tag{7}
\]
For this coefficient integrate $t$ and $s$ over their phases $\phi,\chi$. The aligned peak has a Gaussian limit in variables $\sqrt h\,\phi,\sqrt{\ell}\,\chi$. Indeed on $|\phi|\le C(\log m)^{-4}$,
\[
   \operatorname{Re}[f(t e^{i\phi},s e^{i\chi})-f(t,s)]
                      \le-c(\phi^2+b\chi^2),\quad |\chi|\le\pi .
\]
For the $\phi$ term use $f(t,0)$ and the $O(b)$ change to its second derivative. For $\chi$ use the positive linear coefficient of $s$ in $f$, with $O(b^2\chi^2)$ error in the real part at $\phi=0$ by Taylor in the phase and complex conjugation. The mixed error is $O(b|\phi\chi|)$ and is absorbed for small $b$. All third derivatives involving the second log variable are $O(b)$, giving the local Gaussian expansion after (6). The other phases were bounded after (4). This proves (7), uniformly on ranges $\ell\asymp l_0$ with fixed comparability constants.

We need to replace many of the $L_\ell$ by a common value. Exactly,
\[
                         L_\ell=\frac{D_n(h) U_\ell}
                                           {E_n D_{n-\ell}(B)}.
\]
From (7) and Stirling, on $|\ell-l_0|\le 4R$ its log is
\[
                     c_m+h I(b)+o(1),\qquad
 I(b)=f(t,s)-r\log t+b\log(b/s)-b-D(1,r-b),                    \tag{8}
\]
where in this formula $D(1,x)=(1+x)\log(1+x)-x\log x$. The constant $c_m$ is common to the range. Indeed $\ell!$ contributes a prefactor proportional to $\sqrt\ell$ canceling the $\sqrt b$ factor in $\sqrt{\det V_f}$ up to a common factor and $1+o(1)$. The shifted dimension $D_{n-\ell}(h-1)$ has a smooth positive Stirling prefactor times $h^{-1/2}$ uniformly near $r-b=r$. The relative variations of these prefactors tend to zero.

The slope has especially small derivative. In (5),
\[
 \begin{split}
 D&=1+a+aP_2 R'+\tfrac12 a(a+1)P_3 R'^2+O(R'^3),\\
 r&=a-a(a-1)(R'+P_2 R'^2/2)+O(R'^3),\qquad b=-R'D(D-1).
 \end{split}
\]
Expand $B_t$ at zero using its first three derivatives $-a,-a,-a(a+1)$. The remainders have first derivatives in $b$ of order $O(b^2)$ by (1) and smoothness. In particular
\[
 r-b=a+2aR'+\tfrac32 a(a+1)P_2 R'^2+O(R'^3).
\]
Thus $D-1$ and $r-b$ agree through second order at $P_2=2,P_3=6$. Since
\[
      I'(b)=\log\left[\frac{D-1}{D}\frac{1+r-b}{r-b}\right],
      \qquad |I''(b)|\le C(\eta^2\log^{12}m)
                                                                    \tag{9}
\]
on the range in (8), the log likelihood is nearly affine. The bound follows by subtracting the expansions before differentiating, using $|P_3-6|=O(\eta)$.

To control the slope under the true direction law, couple $y$ to its latent top number $\ell_*$ in the exact mixture. With probability tending to one $|\ell_*-l_0|\le\sqrt H\log m$. Conditional on that number, the ratios $L_{\ell_*\pm j}/L_{\ell_*}$ with $j=\lfloor m^{0.65}\rfloor$ are at most $m^2$ with probability tending to one by Markov and normalization. The two Taylor inequalities in (8)–(9) give
\[
            |I'(\ell_*/h)|\le C(\log m)/j+
                              C(j/h)\eta^2\log^{12}m
                                    =o(1/\sqrt H).
\]
Its product with $\sqrt H\log m$ still tends to zero. We restrict $y$ to the set where such an $\ell_*$ exists as well as (1), which preserves probability tending to one. For $\ell$ the nearest integer to $l_0$ write $L^0=L_\ell$. Uniformly on this set (8)–(9) give
\[
 \begin{split}
 L_{\ell'}/L^0&=1+o(1)  && (|\ell'-l_0|\le 2\sqrt H\log m),\\
 L_{\ell'}/L^0&\le C\exp\big(o(1)(\ell'-l_0)^2/H\big)
                                    && (|\ell'-l_0|\le 4R).
 \end{split}                                                       \tag{10}
\]
Here $\eta^2\log^{12}m\,H/h=o(1)$. Also $L_y/L^0\to1$ uniformly after deleting a further set of vanishing $L_y$-probability. Indeed the integral of the outlying part of the mixture at $|\ell'-l_0|>\sqrt H\log m$ is superpolynomially small by (3) of residual.md. Markov applied to its ratio to $L_y$ proves the assertion using (10). We can therefore use $L_y$ in place of $L^0$.


## 3. Linear and quadratic responses in the bulk

Use two copies of the scalar saddle with respective top occupations $\ell_i$ satisfying $|\ell_i-l_0|\le 3R$. Use phases $\phi_i,\chi_i$ for $t_i,s_i$ as in (7) and set
\[
         x_i=\sqrt{h s_i} e^{i\chi_i/2} w_i,\quad
         z'_i=\sqrt{h s_i} e^{i\chi_i/2}/w_i,\qquad w_2=1,\quad
                          e^{-1}\le |w_1|\le e.
\]
Here $s_i$ is positive. In this section $t_i$ inside the traces includes its phase. Use $|\phi_i|\le C(\log m)^{-4}$ and $|\chi_i|\le\pi$. Let $\xi=|u|+|v|\le C(\log m)^{-20}$ and $E=|\phi_1|+|\phi_2|+|\chi_1|+|\chi_2|$. The needed expansion at these arguments is
\[
 \begin{split}
  \log(F(t,S,x,z')/F(t,I,x,z'))={}&Uu+Vv+
                \frac{(n-\ell_1)(n-\ell_2)}{B}uv\\
   &+O\big(m(\eta^2\log^C m+E)\xi^2+m\log^{12}m\,\xi^3\big),\\
     |U|+|V|&\le C m\eta^3,\\
     U&=(1+o(1))A/w_1,\qquad V=(1+o(1))A w_1\qquad(E=o(1)).
 \end{split}                                                       \tag{11}
\]
All first and second derivatives here are of a fixed nonzero branch near $S=I$ by (3) and the saddle bounds. The cubic remainder follows by Cauchy on $|u|+|v|\le c(\log m)^{-4}$, where the analytic logarithm has size $O(m)$ by the same bounds. Only the $z$ part of the final small rotation needs a sharp remainder. The term containing $\log^{12}m$ will be harmless on that scale.

Here is a calculation of the derivatives. For a scalar copy of the operator inside (2), denoted by $X_0$, take the normalized trace against $P$ of
\[
              e^{a^\dagger \delta} X_0 e^{\delta' a}
\]
with sources on $y^\perp$. Write $g^+,g^-$ for the two gradients of its log at zero and $G^{++},G^{+-},G^{--}$ for its Hessian blocks. These are analytic moments, so pairings are bilinear in an orthonormal real basis of the complement. In (3)–(4) insertion of the sources replaces the term $B_t(a_j\widetilde W W)$ in the exponent by
\[
       B_t\left((\sqrt{a_j} W+\delta_j/t)
                             (\sqrt{a_j}\widetilde W-\delta'_j)\right).
                                                                    \tag{12}
\]
To see this, commute the creation source past the full thermal operator, which divides its parameter by $t$. The bulk sources commute with the leading-mode displacement, and evaluating the site trace in normal order gives (12). The vacuum term is still one.

At the critical point write $R'=\widetilde W W$. The leading gradients are
\[
 \begin{split}
    t g^+ &=-a R'\sqrt h\,\widetilde W\,u_\perp
                          +O_{\|\cdot\|}(\sqrt h\,\eta^{5/2}
                                                  +\log^C m),\\
      g^- &= a R'\sqrt h\,W\,u_\perp
                          +O_{\|\cdot\|}(\sqrt h\,\eta^{5/2}
                                                  +\log^C m),
 \end{split}                                                       \tag{13}
\]
where $u_\perp$ is the projection of $(a_j y_j)_j$ off $y$, so its squared norm is $P_3-P_2^2=2+o(1)$. In fact the constant term of $B_t'$ gives a vector proportional to $y$ and the linear term gives (13). The remainder follows by (1). The use of the critical point in (13) costs $O(\log^C m)$ or less in norm.

We specify the Hessian bounds more precisely. For the scalar-copy trace
\[
       \|G^{++}\|_{\rm op}+\|G^{--}\|_{\rm op}
              +\|tG^{+-}-a I_B\|_{\rm op}\le C\eta\log^C m.     \tag{14}
\]
Indeed differentiating (12) twice gives compressions of diagonal matrices. Each diagonal differs from its value at $W=\widetilde W=0$ by $O(\eta\log m)$ in the central portion of the integral. The additional Hessian terms are covariances of the first derivatives on the saddle contour. After projection off $y$ their derivatives in the **unscaled** integration variables have norm $O(\eta\log^C m)$ since the linear-in-displacement term is projected out identically. Thus on the radius $\log m$ portion in the unscaled variables the gradients differ from their saddle values by $O(\eta\log^C m)$ in norm. The absolute integral there divided by the modulus of the full integral is bounded by a constant by the nonsingular Gaussian estimates. Subtract the constant gradients in the covariances to obtain (14) and the error assertion in (13). The rest has smaller than any inverse polynomial error, including after the derivatives. To check the latter directly, on the local contour derivatives cost only polynomial factors, and on the original distant contour differentiate at most two site factors before applying the uniform trace bound to the rest. Thermal traces with up to two ladder operators and a displacement have at most polynomial growth in the real displacement by commuting through it and summing geometric tails. These estimates also bound all fixed matrix entries with enough slack to take operator norms.

There is an important trace constraint beyond (14). At fixed $x,z'$ differentiation in $t$ and $x$ gives
\[
        t\left(\operatorname{tr}G^{+-}+g^+\cdot g^-\right)
                     =(\partial_{\log t}-\partial_{\log x})\log F.
\]
Indeed summing $t a_i^\dagger X_0 a_i$ over bulk modes inserts the bulk number. The right side equals $n-\ell_i+O(m(|\phi_i|+|\chi_i|)+\log^C m)$ by (5)–(6), uniform bounded derivatives of the critical value and Cauchy for the bounded prefactor on slightly smaller disks. Thus in (14) one can write $tG^{+-}$ as its trace average times the identity plus a traceless matrix of norm $O(\eta\log^C m)$. Its trace average equals $(n-\ell_i)/B+O(E+\eta^3+m^{-1}\log^C m)$ by (13).

To differentiate with respect to $u$ use
\[
       \partial_u X=t_1\sum_{j=1}^B a_{j,1}^\dagger X a_{j,2}
\]
for the full two-color operator in (2). This follows from the coherent kernel of $\Gamma(C)$, and $v$ interchanges colors. Thus $U=t_1 g^+_1\cdot g^-_2$ and $V=t_2 g^+_2\cdot g^-_1$. In (13) the leading norm is of order $\sqrt h\,\eta^{3/2}\to\infty$ faster than logarithms. For $E=o(1)$ the critical values in the two copies satisfy $R'\sim-(l_0/h)/(r(1+r))$. Multiplying (13) gives $U\sim -2h r^2 R'^3/w_1=A/w_1$ and its reversed counterpart. The bounds persist at all phases in the stated domain. The mixed second derivative of the log is the trace pairing of $t_1G^{+-}_1,t_2G^{+-}_2$ plus terms bounded by $C m\eta^3$ from a Hessian paired with two gradients. The product of the four gradients cancels on taking the log. The trace constraint and the traceless parts in (14) give its value in (11) with error $O(m(\eta^2\log^C m+E))$. The same-side second derivatives use the $++$ and $--$ blocks, so they have just the error bound. This proves (11).


## 4. Extracting the coefficients and integrating the rotation

Return to $T$ in Section 4 of residual.md and write $z=(z_1,z_2)$ for its real tilt. Use $|z|\le C_* R/m$. The trace at fixed $\omega$ is a double sum over $|k|,|k'|\le R$, $k,k'\equiv l\bmod2$, of matrix elements with the weights in (4) there. Put
\[
       K=(k+k')/2,\quad j=k-k',\quad
               \ell_1=l-K,\quad \ell_2=l+K .
\]
The top ket counts are $\ell_1-j/2,\ell_2+j/2$ and the bra counts have $-j$ in place of $j$. Both $K$ and $j/2$ are integers, with $K\equiv l+j/2\bmod2$.

We need only $|\omega|\le(\log m)^{-20}$ and the equal contribution near $\pi$. On the exterior use (2) with $S=T$ and $t_i$ of moduli $t_*$, $|x_i|=|z'_i|=\sqrt{l_0}$. Extract both $t_i^n$ and the prescribed top powers, multiplying by the square roots of all four top count factorials and dividing by $E_n^2$. The exponential loss argument after (4) applies directly to the unitary with rows phased from $O_\omega$. More precisely replace the angular threshold $(\log m)^{-4}$ in that far-angle argument by $(\log m)^{-20}$ and the radial threshold $(\log m)^{-5}$ by $(\log m)^{-21}$. The matrix perturbation $O(R/m)$ is smaller than all inverse log powers. The bound after normalization is $e^{-c m/(\log m)^{42}+O(m\eta+\log m)}$ by Stirling, using $t_*^{-n}[t_* /(1-t_*)]^h/E_n=m^{O(1)}$. It is negligible even relative to the small prefactor in (12) of residual.md since $D_N(B)/D_n(h)\ge e^{-O(m\eta+\log m)}$ and we can impose $L_y\ge m^{-1}$. In the near-$\pi$ term change $T$ to $-T$ by the even bulk number.

Near zero extract
\[
  T_{11}^{N+k}T_{22}^{N-k},\qquad
             u=T_{12}/T_{11},\qquad v=T_{21}/T_{22}.
\]
This leaves precisely (2), with the powers of the two diagonal entries accounted for on the ket bulk color counts. For $|\phi_i|>C(\log m)^{-4}$ in this coefficient integral the far-phase bound after (4) applies. Here $S$ differs from $O_\omega$ by $O(|z|+\omega^2)$, so the absolute bound loss of order $(\log m)^{-10}$ in the exponent per site dominates this perturbation. The removed diagonal factors have log of modulus at most $O(m(|z|+\omega^2))$, also negligible against that loss. Below we calculate with only the aligned phases.

Use the scalar saddle radii for $\ell_i$ and the parameterization of (11). Integration in $\chi_i$ is for the midpoint powers $\ell_i$. Extract $[w_1^{-j}]$ by a circle integral, leaving $\chi_i$ with integer powers. Indeed each monomial has equal total degree in $x$ and $z'$ by total-number conservation, so the single difference determines both differences of exponents. Integration on one period in each $\chi_i$ is valid since $j$ is even. The factorial normalization relative to $U_{\ell_1}U_{\ell_2}$ in (7) is
\[
                \prod_{i=1}^2
                \frac{\sqrt{(\ell_i+j/2)!(\ell_i-j/2)!}}{\ell_i!}
                         =\exp(O(j^2/l_0)).
\]
The weights (4) of residual.md in the double sum multiply to $(1+o(1))2/(\pi l_0)$, uniformly. Thus apart from the diagonal factors, the top weights and the analytic perturbation in (11), the normalizing factor is
\[
 \begin{split}
 \frac{U_{\ell_1}U_{\ell_2}}{E_n^2}
    &= \frac{D_N(B)^2}{D_n(h)^2}
              L_{\ell_1} L_{\ell_2} e^{-K^2/H_N+o(1)}.             \tag{15}
 \end{split}
\]
This uses the same factorial expansion as after (11) of residual.md.

We detail the error control for using (11) in these integrals. Set $D_*=|z|+|\omega|$. Then $\xi=O(D_*)$. The scalar phase integrals normalized by their saddle values are bounded by constants times Gaussian densities in $\sqrt h\,\phi_i,\sqrt{\ell_i}\,\chi_i$ by (7). When bounding absolute values absorb $C m E D_*^2$ from (11) into half the quadratic phase loss at cost $O(m D_*^4/\eta)$ in the exponent. The part of this cost involving $\omega$ need only be used when $D_*=O(\eta)$, since for $|\omega|\gg\eta$ we can instead use an improved phase bound. We give that bound explicitly. The Hessian-trace error $O(E)$ in (11) can be taken to be
\[
               O\Big(\sum_i (|\phi_i|+\eta|\chi_i|)\Big),
\]
because the right side of the scalar trace constraint there varies with $\chi_i$ by $O(m\eta|\chi_i|)$ by (5) and $s_i=O(\eta)$. All other phase-dependent errors are already bounded by $O(m\eta^2\log^C m)$ in the Hessians. With this sharpened estimate the absorption costs only $O(m D_*^4)$ for all $D_*$. For the linear terms use $C m\eta^3 D_*$. Cauchy with $|w_1|=e^{-\operatorname{sign}(j)}$ extracts a bound $e^{-|j|}$, which absorbs the factorial cost leaving $e^{-|j|/2}$ since $R=o(l_0)$.

For the remaining exponents use
\[
 \begin{split}
  \log(T_{11}^{N+k}T_{22}^{N-k})
      &= k z_1+N(z_2^2/4-\omega^2)
                                  +O(R D_*^2+m D_*^3),\\
       u&= z_2/2-\omega+O(D_*^2),\qquad
       v= z_2/2+\omega+O(D_*^2).
 \end{split}
\]
These follow by expanding the matrix exponential, using $O_\omega$ with upper right entry $-\sin\omega$. Thus (11) adds $(N^2-K^2)(z_2^2/4-\omega^2)/B$ to the scalar exponent, up to the indicated errors. Replacing $k z_1$ by $K z_1$ costs $o(1)|j|$. Complete the square in $K$. Including (15), the principal quadratic terms now give exactly
\[
       \frac{H_N |z|^2}{4}
               -\frac{(K-H_N z_1/2)^2}{H_N}-H_N\omega^2.        \tag{16}
\]
For clarity the sum of the absolute errors in this computation, apart from the linear response and the factor involving $j$, is bounded up to constants by
\[
       o(1)+(R+m\eta^2\log^C m)D_*^2+
                            m\log^{12}m\,D_*^3 +m D_*^4.
\]
This is at most $o(1)(1+m\eta |z|^2+m\omega^2)$ because $R\log^{12}m=o(m\eta)$, $|z|\le C_* R/m$ and $|\omega|\le(\log m)^{-20}$. The same bound covers $K^2 D_*^2/B$. The log cost of replacing the two likelihoods in (15) by $L_y^2$ is bounded above by
\[
            O(1)+o(1)\big((N-d)^2+K^2\big)/H
\]
by (10). The $K$ term is absorbed into (16) up to $o(1)m^2|z|^2/H$. Finally $m\eta^3 |z|=O(m|z|/\sqrt H)$ and $m\eta^3|\omega|=o(1)(1+m\omega^2)$. Summing $e^{-c|j|}$, bounding the Gaussian sum over $K$ by $O(\sqrt{H_N})$ and integrating over $\omega$ with cost $O(1/\sqrt{H_N})$ proves the upper bound in (12) of residual.md.

In the central range of that display take $|j|$ bounded, $|K-H_N z_1/2|=O(\sqrt{H_N})$, $|\omega|=O(1/\sqrt{H_N})$, and bounded rescaled phase variables. The preceding estimates justify removing these bounded cutoffs after taking limits. The error terms in the exponent vanish, including the phase term of (11), and (10) gives $L_{\ell_i}/L_y=1+o(1)$. The linear term in (11) is
\[
                 (A z_2/2)(w_1+w_1^{-1})+o(1),
\]
since $m\eta^3|\omega|=o(1)$. Thus the scalar integrals give (7) with the extra Laurent coefficient $[w_1^{-j}]\exp[(A z_2/2)(w_1+w_1^{-1})]$, up to additive $o(1)$ inside the normalization. For each even $j$, summing the $K$ Gaussian on its prescribed parity gives $(1+o(1))\sqrt{\pi H_N}/2$. The restrictions $|k|,|k'|\le R$ have no effect on this limit since $R/\sqrt H\to\infty$. Averaging the rotation Gaussian with the two peaks gives $(1+o(1))/\sqrt{\pi H_N}$. Summing the even Laurent coefficients gives $\cosh(A z_2)$ by evaluating at $\pm1$. The product of the two Gaussian factors, $1/2$, multiplies the top weights $2/(\pi l_0)$, giving exactly (12) of residual.md. This finishes the estimate.

