# The Airy rings as a finite camera calculation

**Theorem 32. Proved.** This closes the camera width factor in [B12](SECTORS.md) by a finite Gram matrix. It includes pixels, known dark counts, Gaussian pointing jitter and a diffuse optical component at once. There is a simple formula for the top angular feature, and a different one for the full vector at sufficiently small width. All $\preceq,\equiv_p$ in this chapter allow only powers of the degree, uniformly in width as in B12.

Use the disk geometry of B12. Let $h$ be the absolute angular order at degree $m$, $q=(m-h)/2$ and $W=m!\binom m q/\Delta^m$. Use the entire plane, either continuous positions or a complete square pixel grid of pitch $b\le1/4$ in the image coordinate, at any fixed known offset. Use $b=0$ for continuous data. One may include any or all of the following.

* Add an independent centered Gaussian image translation, standard deviation $\sigma\le1/4$ per coordinate, to each signal point. This can also represent localization blur.
* Replace a fraction $\epsilon\le1/4$ of the photons by the image of a uniform disk of radius $w\le1/4$ at the origin, or a point there for $w=0$. This specifies the background at the input of the ideal imaging system after any pointing error.
* Use position readout H or P of [A4](DETECTION.md) with known independent dark marks of probability density $g(y)\asymp (1+|y|)^{-3}$. Write $d=(1-\eta_D)D_0/\eta_D$ in H and $d=D_0/\eta_D$ in P, with $D_0\le1$ per incident unit and $d\le1$. This includes simple independent loss at $D_0=0$.

All response parameters are given. Define
$$
       \rho=\sqrt{\Delta^2+b^2+\sigma^2+\epsilon w^2+d}.
$$
Then for a single normalized real Zernike coordinate the cost is
$$
 \boxed{\displaystyle
              \eta_D n_D\equiv_p W^2/\mathcal I_{m,h}(\rho).}       \tag{Z29}
$$
The dimension of the Gram calculation for $\mathcal I$ is at most $1+\lfloor m/2\rfloor$. For any nonempty subset of a degree take the maximum of (Z29) over the requested coordinates. **For all degrees one through $m$ it is enough to maximize at degree $m$ alone.**

Here are explicit consequences. In all sectors
$$
 \begin{aligned}
     1+4^{-m}/\rho &\preceq \mathcal I_{m,h}(\rho)
                               \preceq 1+1/\rho,\\
    \rho W^2 &\preceq \eta_D n_D
                            \preceq \min(1,4^m\rho) W^2.           \tag{Z30}
 \end{aligned}
$$
For the purely angular feature $h=m$ we always have $\eta_D n_D\equiv_p \rho W^2$. For $h=0,1,2,3$ of the appropriate parity and
$$
                  \rho\le e^{-Cm}/(m!)^2                         \tag{Z31}
$$
with a sufficiently large absolute $C$, we have $\eta_D n_D\equiv_p 4^m \rho W^2$. Thus in (Z31), for the full vector,
$$
          \eta_D n_D\equiv_p 4^m \rho\, [m!(2/\Delta)^m]^2 .
                                                                    \tag{Z32}
$$
The camera penalty for near-radial over purely angular features of the same degree changes from $4^{m+o(m)}$ at fixed width to **$16^{m+o(m)}$** in (Z31). The condition is sufficient. We do not assert its necessity. Equation (Z29) covers intermediate widths without this condition.

**A detector consequence.** The purely angular camera cost changes by a factor $\rho/\Delta$ up to powers of $m$, compared with continuous ideal positions. At superpolynomially small $\Delta$ this can be a large effect. The scales entering together are the pixel pitch, jitter standard deviation, rms background radius times the square root of its fraction (up to constants), and the square root of the effective dark rate. The optical detector term in A4 and B12 is linear in its own effective rate. In particular at sufficiently small widths, a fixed broad imperfection only on the mode arm can leave a very large *camera* advantage even though the leading log exponents agree. For example use a fixed positive $z$ as in B12, a clean continuous camera and (Z31). The full-vector ratio of optical to camera counts in detected units is then $\equiv_p z/(4^m\Delta)$. This is a worst-case comparison for the stipulated broad noise. There is no conflict with data processing for an unrestricted ideal optical receiver.

## 1. The finite matrix

Write $p=j-n,\ n=(j-h)/2$ for degrees $j$ in this sector. Use one real angular function $Y$ of norm one in normalized angle, constant for $h=0$, or $\sqrt2\cos(h\theta)$ or $\sqrt2\sin(h\theta)$ for $h>0$. Consider polynomials
$$
        P(v)=Y(\arg v)\sum_{j=h,h+2,\ldots,m} a_j |v|^j,
        \qquad a_0=0\ \text{if }h=0 .
$$
Take $a_m=\binom m q$. This fixes the coefficient of the top **unnormalized radial** Zernike $Y R_m^h$ to one. Require $m\ge2$. Thus $P(0)=0$.

Define polynomials $G_0=G_1=0,G_2=1/2$ in a formal variable $X$ by
$$
 \begin{aligned}
  G_{n+3}={}&-(2n+6)G_{n+2}-(n+2)(n+3)G_{n+1}\\
           &-X\{G_{n+1}+(n+3/2)G_n\},\qquad n\ge0 .
 \end{aligned}                                                     \tag{Z33}
$$
Set $T_{0,0}=T_{1,1}=0$ and for $j\ge2$ put
$$
 T_{j,h}(x)=(-1)^{(j-h)/2} x^{j-2}
    \sum_{a=0}^n\binom pa\binom na a!\,G_{j-a}(x^{-2}),
 \qquad T(P)=\sum_j a_j T_{j,h}.                                  \tag{Z34}
$$
These are polynomials of parity $j$, by (Z33). Expand $T(P)=\sum_{l=0}^{m-2} t_l L_l$ by polynomial division in the **Lommel polynomials**
$$
 L_{-1}=0,\quad L_0=1,\quad
             L_{l+1}(x)=2(l+2)x L_l(x)-L_{l-1}(x).                \tag{Z35}
$$
Our answer uses only
$$
 \mathcal I_{m,h}(\rho)=
   \min_P\left\{
      \sum_{i,j}\frac{2a_i a_j}{i+j+2}
          +\frac1\rho\sum_{l=0}^{m-2}\frac{t_l^2}{l+2}
              \right\}.                                          \tag{Z36}
$$
This is rational arithmetic for rational $\rho$. Its first term is the squared disk norm $\|P\|_2^2$. In particular the matrix is positive definite. No Bessel zeros need be computed. Comparison at two values of $\rho$ changes the minimum by at most the larger of their ratio and its reciprocal. One can therefore use the maximum of the five scales in $\rho$ without changing the assertion of (Z29).

## 2. The image-plane norm

Use $f(r)=2J_1(r)/r$ from A2, with $f(0)=1$, and write $\kappa(y)=(1+|y|)^{-3}$. The Bessel identity follows from the disk integral, or the ODE in A2 with the value and derivative at zero. The point intensity is $p_{\rm pt}=f^2/(4\pi)$. The Fourier transform uses the phase $e^{-i_{\rm imag}t\cdot y}$, and $H$ is the disk overlap in A2. Let $\mathcal C P$ have transform
$$
           H(t)(-i_{\rm imag})^h P(t/2).
$$
Let $\mathcal C_\sigma$ include the additional multiplier $e^{-\sigma^2 |t|^2/2}$. A bar over a function denotes its average on each pixel, extended as a piecewise constant function of $y$. With no pixels the bar does nothing. All functions representing pixel counts below are densities for this convention.

Write $p_0$ for the undarkened position density under the uniform object on the disk including the stated replacements and translations. Set $p_*=\bar p_0+d\bar g$. Uniformly,
$$
       p_*(y)\asymp f(|y|)^2+\rho^2\kappa(y),\qquad
          \bar p_\mu+d\bar g\le C p_*                              \tag{Z37}
$$
for every object. Here $p_\mu$ is the undarkened position density of the indicated object including the same imperfections. Indeed, by (C2), translation through $s$ changes the amplitude by at most $C |s|(1+|s|)^{3/2}\kappa(y)^{1/2}$. Averaging its squared bound, also over the Gaussian when present, proves both upper estimates. For the uniform-object lower bound before binning, the signal has the lower bound (C5) with $S=\max(\Delta,\sigma)$, and the background another with $S=w$ if $w>0$. The dark term gives $d\kappa$ up to constants. Pixel averaging a centered disk inscribed in a pixel gives another (C5) with $S$ comparable to $b$ about the pixel center. The gradient estimate transfers the result from the center to $y$ in that pixel. This proves (Z37).

Define $\|V\|_*^2=\int |V|^2/p_*$. This norm can act on continuous functions too. The main comparison is
$$
       \|\overline{\mathcal C_\sigma P}\|_*^2
          \equiv_p \|P\|_2^2+\rho^{-1}\sum_l t_l^2/(l+2).          \tag{Z38}
$$
We give details of both terms. Throughout this proof the exponents of polynomial losses are absolute. They do not depend on a threshold selected later.

### The bulk term

We have, including the case of nonzero pixels,
$$
       \|P\|_2\preceq\|\overline{\mathcal C_\sigma P}\|_*.
                                                                    \tag{Z39}
$$
The $L^1$ norm of the binned response is bounded by a constant times its starred norm by Cauchy–Schwarz. Its pixel masses, Fourier summed at the pixel centers, give the transform of $\mathcal C_\sigma P$ multiplied by $\prod_{i=1}^2\operatorname{sinc}(bt_i/2)$ on $|t|\le2$, with $\operatorname{sinc}u=\sin u/u$. To see this without a sampling assumption, replace $y$ in the Fourier phase by its pixel center. The correction to the phase is periodic with period $b$ in each coordinate. Its mean is the displayed product. Its other spatial frequencies are integer lattice multiples of $2\pi/b$, translating the transform outside its support. One can use the two periodic Fejér means and dominated convergence, since discontinuity lines have area zero, the means have modulus at most one, and the response is integrable by the bound below. In arbitrary rotated pixel coordinates the same proof holds. The sinc product and Gaussian multiplier are bounded away from zero in the band.

The overlap $H(2v)$ exceeds $m^{-6}$ for $|v|\le1-m^{-3}$ by the inscribed ball argument (equality in the weaker area bound is harmless). Some such $v$ realizes at least half the maximum of $|P|$ for large $m$, by the univariate derivative inequality (R2) on the diameter through a maximizer. This proves (Z39).

### Localizing the second term

For $V=\mathcal C P$,
$$
 \begin{aligned}
  |V(y)|+|\nabla V(y)| &\le C m^C\|P\|_2\,\kappa(y),\\
  |\overline{\mathcal C_\sigma P}(y)-V(y)|
        &\le C m^C (b+\sigma)\|P\|_2\,\kappa(y).                 \tag{Z40}
 \end{aligned}
$$
These follow from B12's proof of (Z11), using the polynomial itself, with no Taylor error. Its supremum costs at most $C m^C\|P\|_2$ by Zernike expansion. Multiplication by a bounded coordinate in the cutoff band also treats the gradient. Averaging translated gradients gives the second bound. By (Z37) and A2 §3,
$$
                 \int \kappa^2/p_*\le C/\rho .                    \tag{Z41}
$$
In particular the second error in (Z40) has starred norm at most $C m^C\|P\|_2$, which is controlled by (Z39).

Let $r_j$ be the positive zeros of $f$. They are separated above and below by positive constants. Indeed for $g_1(r)=r^{3/2}f(r)$ the phase angle of $g_1'+i_{\rm imag} g_1$ has derivative
$$
    \frac{(g_1')^2+(1-3/(4r^2))g_1^2}{(g_1')^2+g_1^2}
                           \in[1/4,1]\quad(r\ge1)
$$
by the ODE, and the energy is bounded above and below there. In fixed small disjoint neighborhoods of these zeros, $p_*(y)\asymp r_j^{-3}[(|y|-r_j)^2+\rho^2]$. Elsewhere $p_*\gtrsim\kappa$, using also $f\ge\cos1$ out to radius one. Replace $V(r,\theta)$ by $V(r_j,\theta)$ in those neighborhoods and by zero elsewhere. The error has starred norm $\preceq\|P\|_2$ by the gradient in (Z40) and summability of $\sum r_j^{-2}$. Integrating the replacement gives for its squared norm, up to constants,
$$
         \rho^{-1}\sum_{j\ge1} r_j^4
                      \int_0^{2\pi}|V(r_j,\theta)|^2 d\theta .
                                                                    \tag{Z42}
$$
Here $\rho$ is bounded above by an absolute constant. The triangle inequality with (Z39) and (Z40) controls the binned norm by the square root of (Z42) plus a polynomial times the bulk norm, and conversely controls both terms by a polynomial times the binned norm.


### Evaluating the derivative on a ring

Write $z=y_1+i_{\rm imag}y_2$, $X=z\bar z$, $A(X)=f(\sqrt X)$ and $U=A^2$. For a monomial $|v|^j \exp(i_{\rm imag} h\arg v)$, multiplication by the frequency monomial at $v=t/2$ corresponds, apart from $(-i_{\rm imag})^j$, to $\partial_{\bar z}^p\partial_z^n$, where $\partial_z=(\partial_1-i_{\rm imag}\partial_2)/2$. The response also has the common phase $(-i_{\rm imag})^h$. For the opposite angular sign interchange $p,n$. Their combined scalar sign is $(-1)^{h+n}$.

The ODE in A2 gives $XA''+2A'+A/4=0$. Differentiating $U=A^2$ yields
$$
              X^2 U'''+6XU''+(6+X)U'+3U/2=0 .
$$
At a zero $R=r_i$ we have $U=U'=0$, $U''=f'(R)^2/(2R^2)$, and
$$
          U^{(s)}(R^2)=f'(R)^2 (R^2)^{1-s}G_s(R^2).
$$
Indeed successive derivatives of the preceding third-order equation give exactly (Z33). The product rule gives
$$
 \partial_{\bar z}^{p}\partial_z^{n} U(X)=
     \sum_{a=0}^n \binom pa\binom na a!\,
                   z^{p-a}\bar z^{n-a} U^{(j-a)}(X).
$$
Consequently
$$
            V(R,\theta)=\frac{(-1)^h}{4\pi}
                          f'(R)^2 Y(\theta) T(P)(1/R).            \tag{Z43}
$$
Since $|f'(R)|\asymp R^{-3/2}$ by A2, the sum in (Z42) is comparable to $\rho^{-1}\sum_{j\ge1} r_j^{-2}|T(P)(1/r_j)|^2$.

### Discrete orthogonality

The needed formula is classical, see [Koelink and Van Assche, introduction](https://wis.kuleuven.be/analyse/members/walter/lommel.pdf#page=2). Here is an independent proof including the mass normalization. Use the compact self-adjoint tridiagonal operator on the half line $l=0,1,\ldots$ with zero diagonal and off-diagonal entries $1/(2\sqrt{(l+2)(l+3)})$ between $l$ and $l+1$. Compactness follows by truncation in Hilbert–Schmidt norm. The formal eigenvector at $x$ is $\sqrt{l+2}L_l(x)$ by (Z35). The recurrence from the first entry makes it unique up to scale. At $x=0$ the even entries are not square summable. At $x\ne0$ the only square-summable solution at infinity up to scale is
$$
                       \sqrt{l+2}\, J_{l+2}(1/x).
$$
Indeed the series $J_k(r)=\sum_{a\ge0}(-1)^a(r/2)^{k+2a}/(a!(k+a)!)$ gives the recurrence $J_{k-1}+J_{k+1}=(2k/r)J_k$ and factorial decay for fixed $r$. It is nonzero at sufficiently large $k$ by the first term. For two square-summable solutions the determinant on adjacent entries times the corresponding off-diagonal entry is constant by the recurrence and vanishes at infinity. Thus they are proportional. The remaining boundary equation is $J_1(1/x)=0$, with $J_2(1/x)\ne0$ by the same recurrence. This gives exactly $x=\pm1/r_j$.

For $r=1/x$ at such an eigenvalue,
$$
       \sum_{k=2}^\infty k J_k(r)^2=r^2 J_2(r)^2/2 .
$$
To see this, consecutive differences of
$r^2(J_{k-1}^2+J_k^2)/2-(2k-1)r J_{k-1}J_k/2$
are $k J_k^2$ by the recurrence. Thus the squared norm of the formal vector with $L_0=1$ is $1/(2x^2)$. Resolving the identity in its normalized eigenvectors by the compact spectral theorem, then using common parity of the terms of $T(P)$, proves
$$
       4\sum_{j\ge1} r_j^{-2}|T(P)(1/r_j)|^2
                                    =\sum_l \frac{t_l^2}{l+2}.     \tag{Z44}
$$
Together with (Z42) and (Z43) this proves (Z38). The discrete norm is also $\preceq\|P\|_2^2$ by (Z40) evaluated just on the rings.

## 3. Statistical equivalence at polynomial precision

The assertion concerns estimates under arbitrary nuisance coordinates. We give the argument transferring (Z38) to counts. For fixed $h$, harmonics refer to the one real angular function $Y$ above. The unknown image enters the transfer at $v=t/2$ through its characteristic function at $2\Delta v$. Remove the common phase $(-i_{\rm imag})^h$ in this sector of (Z7), putting it into $\mathcal C_\sigma$ as before. For $h=0$ subtract the known response of the uniform disk, so the remaining input is a signed measure of mass zero. For $h>0$ the uniform response in this sector is zero already. In the radial zero-order sector omit degree zero on both the input and output. The omitted **output** coefficient is always determined by the zero value of the characteristic contrast at $v=0$. Equivalently use $Z_{j,0}(v)-Z_{j,0}(0)$ for the remaining normalized output polynomials. For this chapter $Z$ denotes the real normalized basis. The disk norm of this expansion through $m$ is between the Euclidean norm of its listed coefficients and $C m^C$ times that norm. Subtracting the values at zero on higher degrees separately is legitimate by absolute convergence below.

For $m$ sufficiently large write $I$ for the listed degrees through $m$, $J$ for the higher degrees of the sector, $D_i=\sqrt{\lambda_i(2\Delta,h)}$, with $D_I,D_J$ the corresponding diagonal matrices. Denote the real phase-adjusted core in (Z7) by $E$. Recall
$$
          D_m^2=1/((m+1)W),\qquad D_{j+2}/D_j\le C\Delta/(j+1).
                                                                    \tag{Z45}
$$
All principal inverses used here are bounded, with $|(E_{II}^{-1})_{mm}|$ bounded below. In particular, for a prescribed list $x$ of output coefficients the finite input
$$
                 v=D_I^{-1}E_{II}^{-1}D_I^{-1}x                  \tag{Z46}
$$
has these coefficients and higher output coefficients
$$
                     D_J E_{JI} E_{II}^{-1}D_I^{-1}x .
$$
The latter tail, treated as a binned response, has starred norm at most
$$
           C m^C \Delta \|x\|_2/\sqrt\rho .
                                                                    \tag{Z47}
$$
Indeed each degree $j>m$ separately costs at most $C j^C/\sqrt\rho$ in that norm by (Z40)–(Z41), also after subtracting a possible value at zero. The coefficient is bounded by $C D_j\|x\|_2/D_m$ and (Z45) sums the series.

In the other direction, for any input list $u$ on $J$ bounded entrywise by $C\sqrt{j+1}$, its lower output can be reproduced by the finite input
$$
     e=D_I^{-1}E_{II}^{-1}E_{IJ}D_J u,\qquad
        \sum_{i\in I} |e_i|\le C m^C\Delta.                      \tag{Z48}
$$
Subtract this image to leave only the response of
$$
              D_J(E_{JJ}-E_{JI}E_{II}^{-1}E_{IJ})D_J u,
$$
with starred norm at most $C m^C \Delta^2 D_m^2/\sqrt\rho$. Both assertions follow as for (Z47), using $\|D_J u\|_2\le C\sqrt{m+1}D_{m+2}$. These computations apply to arbitrary object measures. The angular Fourier and radial polynomial expansion in each variable of the kernel converges absolutely and uniformly by (Z7), (Z8) and the point bounds. Point probability measures satisfy the coefficient bound in (Z48). For the binned estimates one may sum over the other angular orders as well, by the same factorial convergence at each fixed positive $\rho$.

The statistical interpretation of the starred norm uses (Z37). For the two densities of B12 §2 made from a signed input of norm $1+o(1)$ in disk $L^2$, each has an object component at least $1/4$ uniform. Their undarkened binned position laws dominate $\bar p_0/4$. Denote the difference of these position densities by $V$. In P relative entropy is bounded by $C\eta_D n\|V\|_*^2$ by the Poisson inequality. For H the one-gate chi-squared divergence is at most $C\eta_D\|V\|_*^2$. To see the latter when $D_0>0$ write $\eta=\eta_D$ and use A4's likelihood relative to a dark-only gate with count $M$. The integrand of chi-squared relative to that law is
$$
 \frac{\eta}{D_0}
 \frac{(\sum_i V(y_i)/\bar g(y_i))^2}
      {d+\sum_i\bar p_-(y_i)/\bar g(y_i)}
 \ \le\
 \frac{\eta M}{D_0}\sum_i
           \frac{|V(y_i)|^2}{\bar g(y_i)\,[d\bar g(y_i)+\bar p_-(y_i)]}.
$$
Use zero at $M=0$. Conditional on $M$ the marks have density $\bar g$ and $\mathbb E M^2=D_0(1+D_0)$. Simple erasure gives this bound directly when $D_0=0$.

For estimation a linear statistic with density dual norm $(\int |\phi|^2 p_*)^{1/2}$ has variance bounded by its squared norm times $C/(\eta_D n)$, after normalization and subtraction of known terms. For H use the solitary click with the factor $e^{D_0}/\eta_D$ as in A4, for P the full Poisson linear statistic. Scaling away the replacement fraction costs a bounded factor.

### The range of moderate $\rho$

By (Z38)–(Z44) the value (Z36) lies between $c m^{-C}$ and $C m^C/\rho$. For the lower bound use orthogonality of the top polynomial, for the upper use $P=Y R_m^h$ with the value at zero removed when required. For $\rho\ge m^{-B}$ with any fixed $B$, the claimed count thus reduces to $W^2$ up to powers of $m$. To see the lower bound take B12 §2's contrast with (Z11). The binned response including blur still satisfies (Z11) by Gaussian averaging, so its starred norm is $\preceq W^{-1}/\sqrt\rho$ by (Z41). Use the testing argument there with the above divergence bounds. For the upper bound use B12 §3's characteristic observables with the sinc and Gaussian multipliers removed and known backgrounds subtracted. All these modifications cost at most a constant factor by (Z39) and the variance bound just proved. This proves (Z29) in this range.

### Small $\rho$ and the hard pair

Now take $\rho<m^{-B}$ with an absolute sufficiently large $B$, chosen after the fixed polynomial factors in the estimates. Put $\mathcal I=\mathcal I_{m,h}(\rho)$. Use the minimizing polynomial of (Z36) with list $x$. Its last normalized coefficient is $x_m=1/\sqrt{m+1}$ and $\|x\|_2\le\|P\|_2\le\sqrt{\mathcal I}$. Hence $\|x\|_2\preceq1/\sqrt\rho$. In (Z46)
$$
   D_m^2 v_m=(E_{II}^{-1})_{mm} x_m+O(\Delta\|x\|_2),\qquad
         D_m^2\sum_{i<m}|v_i|\le C m^C\Delta\|x\|_2 .             \tag{Z49}
$$
This follows by (Z45) on the other indices, with sums over the list only. Since $\Delta\le\rho$, the errors are $o(m^{-2})$ for our choice of $B$. Normalize by $v_m$ to have last **input** coefficient one. The resulting real density contrast has mass zero and norm $1+o(1)$. By (Z38), (Z47), (Z49) its position response has starred norm $\preceq \sqrt{\mathcal I}/W$. The positive pair of B12 and the divergence calculation just given prove the lower bound in (Z29).


### Small $\rho$ and the estimator

The converse used just one angular sector. To construct an estimator we must also deal with mixing on a pixel grid. In the target sector use the **exact** finite-input response (Z46), including its forced tail (Z47). Add as nuisance all polynomials from every other real angular shape through degree $6m$, with value at zero removed and with the phase of each shape as in (Z38). For this direct sum of polynomials **before** the target tail is added, (Z38) holds with the right sides summed over shapes. Indeed (Z39) applies to the combined complex polynomial on the frequency disk, (Z40) applies with an extra polynomial factor by the number of terms, and (Z42) separates by orthogonality in the angle. This argument needs no rotation invariance of the pixel grid or of the precise dark density. The target tail costs at most $C m^C\Delta\|x\|_2/\sqrt\rho$ by (Z47). This is smaller than half the lower bound on the total norm from (Z39) for large enough $B$. Thus if $V$ denotes the resulting combined binned response, its target polynomial obeys
$$
       \|x\|_2\preceq\|V\|_*,\qquad
       |x_m|\sqrt{\mathcal I}\preceq\|V\|_* .
$$
For the second inequality rescale (Z36). The linear functional taking $V$ to the target input $v_m$ in (Z46) now has norm $\preceq W/\sqrt{\mathcal I}$ by the first part of (Z49), since $\Delta\sqrt{\mathcal I}\preceq\sqrt\rho$. It vanishes on the nuisance subspace. Finite Gram inversion in the starred inner product realizes this functional by integration against a real statistic $\phi$ with $(\int|\phi|^2 p_*)^{1/2}\preceq W/\sqrt{\mathcal I}$. Indeed expand its representing vector in the finite response space and divide by $p_*$. All these vectors are constant on pixels when $b>0$, so the statistic only needs the pixel labels.

For the actual object subtract the known uniform response and replacement and dark terms as above. In the target sector (Z48) contributes at most $C m^C\Delta$ bias through the false low input and at most
$$
           C m^C\frac{W}{\sqrt{\mathcal I}}
                      \frac{\Delta^2 D_m^2}{\sqrt\rho}
$$
through the residual. Both can be made $o(m^{-3})$ by $B$. In the other shapes expand the **output** characteristic function, keeping its coefficients through $6m$ with zero value at the origin, which the nuisance subspace handles exactly. The remainder has starred norm at most
$$
     \frac{C}{\sqrt\rho}\sum_{j>6m} j^C (2\Delta)^j/j! .
$$
For each normalized output coefficient, Taylor expansion over $|v|\le1$ kills the terms below degree $j$ by orthogonality, giving this factorial bound before its polynomial factor. Use (Z40)–(Z41) with $j$ in place of $m$, summing the shapes at that degree and subtracting any required value at zero. The displayed bound times $C m^C W/\sqrt{\mathcal I}$ is $o(m^{-3})$. This proves uniform control of the nuisance bias. The linear-statistic variance bound proves attainment of (Z29), including any polynomial increase necessary to make the variance $O(\tau^2/m^2)$ for every requested coordinate.

The maximum rule for subsets follows by resource splitting and the single-coordinate lower bound. For the full vector the largest $W$ at degree $m$ is $\equiv_p W_*=m!(2/\Delta)^m$ and (Z36) gives a cost at least $\rho W_*^2$ up to powers of $m$. The B12 direct upper construction through degree $m-1$ costs at most $C m^C [(m-1)!(2/\Delta)^{m-1}]^2$ by the same sinc and Gaussian corrections as in the moderate range. This is at most the above scale times a polynomial since $\Delta^2\le\rho$. This completes the statistical proof.

## 4. Explicit evaluation at two angular extremes

### A uniform bound by the leading coefficient

For $p+n=j\ge2$ the coefficient of $x^{j-2}$ in (Z34) equals
$$
       c_{j,h}=\frac{(-1)^{j+n}p!n!}{4}
                               \big[(p+1)(n+1)-2\big].            \tag{Z50}
$$
Here is a useful generating proof, which will also bound the lower coefficients. At $X=R^2$ with $f(R)=0$, write the translated amplitude divided by $R f'(R)$ as
$$
   B(w;X)=\frac{A(X e^w)}{R f'(R)},\qquad
   B''+B'=-\tfrac14 X e^w B,\qquad B(0)=0,\quad B'(0)=1/2 .
                                                                    \tag{Z51}
$$
Primes on $B$ are in $w$. Use $w=\log(1+s)+\log(1+t)$, with branches about zero. Taylor expansion in $s,t$ gives
$$
       (-1)^n p!n!\,[s^p t^n] B(w;X)^2
                 =\sum_{a\ge0} [x^{j-2-2a}]T_{j,h}(x)\, X^a .     \tag{Z52}
$$
Indeed the arguments $z=R(1+t)$ and $\bar z=R(1+s)$ give the derivative formula of (Z43) after multiplying by $R^j$ and dividing by $R^2 f'(R)^2$. The derivatives in (Z51) are polynomials in $X$, so this identity at the infinitely many squared roots is a polynomial identity, with the solution of (Z51) defined by its initial values for all $X$. At $X=0$ the solution is $(1-e^{-w})/2$. Squaring it proves (Z50).

The leading coefficient of $L_l$ is $2^l(l+1)!$ by (Z35). Thus for **every** admissible $P$
$$
     |t_{m-2}|=
         m\big[(m-q+1)(q+1)-2\big]\,2^{-m}.                     \tag{Z53}
$$
Using this and the bulk term proves the lower bound in (Z30). The upper bound was established above.

### Purely angular

Now $h=m$ and the only polynomial has $a_m=1$. For even degree $j=2r\ge2$ the coefficient of $X^{r-1}$ in $G_j$ is $(-1)^{r-1}/2$ by (Z33). For odd $j=2r+1\ge3$ the coefficient of $X^{r-1}$ is $(-1)^r b_r$ with $b_1=3$ and $b_r=b_{r-1}+r+5/4$ for $r\ge2$, by the same recurrence. Therefore at $h=m$ either $|T(P)(0)|\ge1/2$ or $|T(P)'(0)|\ge1/2$. The bounds $|L_l(0)|\le1$ and $|L_l'(0)|\le C(l+1)^2$ follow from (Z35). Cauchy–Schwarz proves $\sum t_l^2/(l+2)\ge c m^{-C}$, giving the claim for this shape in all regimes.

### Near-radial

At $h=0,1,2,3$ the allowed degrees $j\ge2$ run from the first degree of the parity at least two to $m$. Since $c_{j,h}\ne0$, one can force
$$
                   T(P)=t_{m-2} L_{m-2}
$$
by choosing the lower coefficients successively, with $t_{m-2}$ fixed by the top coefficient, choosing $a_1=0$ if applicable. We prove $\|P\|_2\le C^m m!$. This is useful because a naive triangular determinant estimate could give a much larger cost.

In (Z51) write $B=\sum_{a\ge0}B_a X^a$. Along the straight ray from zero to $w$ we have
$$
 B_0(w)=(1-e^{-w})/2,\qquad
 B_a(w)=-\tfrac14\int_0^w(1-e^{-(w-u)})e^u B_{a-1}(u)\,du .
$$
On the region $\Re w\le\log4$, $|\Im w|\le\pi$, this gives
$$
                  |B_a(w)|\le C^{a+1}(1+e^{-\Re w}).
$$
Indeed for $\Re w\le0$ the factor $|1-e^{-(w-u)}|(1+e^{-\Re u})/(1+e^{-\Re w})$ is bounded on the segment and $\int_0^w e^{\Re u}|du|$ is bounded by $|w|\min(1,1/|\Re w|)$, with the natural value at zero. For nonnegative real part use the bounded length. This argument also verifies the power series locally at $X=0$.

Apply the two Cauchy coefficient integrals in (Z52) on $|s|=1-1/(p+2),\ |t|=1-1/(n+2)$. Their inverse radius powers cost a constant. The average of $(1+e^{-\Re w})^2$ is bounded by $C(p+1)(n+1)$ by the mean of $|1+r e^{i_{\rm imag}\theta}|^{-2}$, equal to $1/(1-r^2)$ by the geometric series. Squaring the series and using (Z50) now gives
$$
       |[x^{j-2-2a}]T_{j,h}|\le C^{a+1}|c_{j,h}| .                \tag{Z54}
$$
Here $(p+1)(n+1)\ge3$ for $j\ge2$. Similarly the sum of absolute coefficients of $L_l$ divided by its leading coefficient is uniformly bounded. The monic recurrence is $P_{l+1}=xP_l-P_{l-1}/[4(l+1)(l+2)]$ for $l\ge1$, so the successive maxima increase by at most a product of $1+1/[4(l+1)(l+2)]$.

Put $u_a=|a_{m-2a}c_{m-2a,h}|$ until the last included degree at least two. By (Z54) and the monic bound,
$$
                 u_a\le C u_0+\sum_{b<a} C^{1+a-b}u_b .
$$
It follows that $u_a\le C_1^{a+1} u_0$ by choosing a large enough $C_1$ and summing a geometric series. Since $u_0\le C m^2 m!$ and $|c_{j,h}|\ge1/4$, this proves the claimed norm bound on $P$. Therefore the minimum in (Z36) is at most
$$
                 C^{2m}(m!)^2 + C m^C 4^{-m}/\rho .
$$
Under (Z31) the first term is absorbed by the second. Together with (Z30) this proves the near-radial assertion. Maximizing at degree $m$ and using the central binomial estimate gives (Z32).


## 5. Reproducing the Gram calculation

**Exact arithmetic.** For example, from the run root use

```sh
python3 -B submission/ring_gram.py 20 0 1/1048576
python3 -B submission/ring_gram.py
```

The first command prints $\mathcal I$ and the minimizing monomial coefficients at $m=20,h=0,\rho=2^{-20}$. The second runs the checks. They include the independent second-order amplitude recurrence squared after differentiation, moment orthogonality using division of Bessel series, 142 exact minimizations and 42 instances of the exact discrete minimum from (Z53). The exact value of the Gram problem remains a prediction of counts only up to polynomial factors.

For the moment check one may see the power series identity directly from the Jacobi matrix in §2. Its spectral measure at entry zero has mass $4x^2$ at $x=\pm1/r_j$. The diagonal resolvent of $I-yJ$ there is therefore $8\sum_j r_j^{-2}/(1-y^2/r_j^2)$. For small $y$ the solution to $(I-yJ)v=e_0$ is proportional to $\sqrt{l+2}\,J_{l+2}(y)$ by the same infinity recurrence. The boundary equation gives $v_0=4J_2(y)/(yJ_1(y))$. By the Bessel series this is $-8F'(y^2)/F(y^2)$, $F(z)=2J_1(\sqrt z)/\sqrt z$. This justifies the independent moment recursion in the script without an assumption about a Bessel infinite product.

