# A finite full-plane Airy certificate for two experiments

**Computer-assisted theorem.** In the disk geometry with $\Delta=1/4$ we prove two bounds for the **ideal** direct-imaging camera. It may use any biased or randomized data processing on the full two-dimensional positions, with no pixelation, loss, stops in the image plane, stray light, jitter or detector noise.

1. The incident budget needed for all 14 nonconstant normalized disk coefficients through degree four at total MSE 0.01 is at least **110,498,154,573**. As in D2 this includes an independent Poisson budget of given mean.
2. Take four equiprobable points on the coordinate axes at radius $d=1/4$, and compare with the four points after rotation by $\pi/4$. For the two single-photon camera densities $p_A,p_B$,
$$
       \int_{\mathbb R^2}(\sqrt{p_A}-\sqrt{p_B})^2
                                    <4.788\cdot 10^{-8}.           \tag{A1}
$$
See [SQUARE](SQUARE.md) for the finite-photon implications including preparation errors.

We give all analytic reductions here. [airy_bound.py](airy_bound.py) and [square_bound.py](square_bound.py) are the associated rational certificates. The final information and Hellinger bounds are upper enclosures, without large-radius truncation of the experiment.

## 1. The two obstructions

Write $r$ for focal radius, $\theta$ for angle and $f(r)$ for the real disk amplitude. Use intensity units in which the unshifted point response is
$$
              f(r)^2,\qquad f(r)=\sum_{j\ge0}
                     \frac{(-1)^j r^{2j}}{4^j j!(j+1)!}.
$$
The probability measure then includes the factor $(r/2)dr$ times **uniform probability in angle**. This follows from A2 and disk monomial integration, expanding a plane wave in polar coordinates. In particular the amplitude is $2J_1(r)/r$ with the value at zero supplied by continuity. In these units the intensity is an average of plane waves of frequency at most two, since the pupil differences have length at most two.

### Radial family for reconstruction

Take uniform angles with radial mass and signed coefficients, at normalized radii $1,1/\sqrt2,0$ respectively,
$$
     P=(17/32,5/16,5/32),\qquad
     G=((1+e)/4,-1/2,(1-e)/4),\qquad e=9/2500.
$$
Let $p,g$ be their radial camera responses in the intensity units just defined. The laws $P+vG$ are probabilities for $|v|\le1/B$, $B=8/5$. The radial order-four target $\sqrt5(6|u|^4-6|u|^2+1)$ has squared slope $45/16$ along this family. By the same prior and score argument as D2 the Bayes risk, hence the minimax risk, is at least
$$
 \frac{45/16}{10B^2+n I},\qquad
 I=\left(1+\frac{(\rho/B)^2}{7(1-(\rho/B)^2)}\right)
               \int_0^\infty\frac{g^2}{p}\frac r2\,dr,\qquad
 \rho=\sup |g|/p .
$$
The prior is $(15B/16)(1-B^2v^2)^2$, zero off the indicated interval. Indeed the prior information is $10B^2$, the data information averages the reciprocal of $p+vg$, and averaging the two signs gives the factor $1/(1-v^2 g^2/p^2)$ before integrating the prior. Cauchy–Schwarz after integration by parts yields the bound. Smearing the rings and center within the support gives the same risk obstruction by clipping to the bounded target range, continuity in $L^1$ of translations, and telescoping as in D2. No radial symmetry restriction on the camera observation is imposed. The exact bound in the script gives $\rho<0.0018$ and $I<2.314\cdot10^{-9}$. The unrounded rational value is used for the stated photon bound.

### Angular family for ordering

Write $F_j(r)$ for the Fourier coefficient on $e^{i_{\rm imag}j\theta}$ of $f(|r e^{i_{\rm imag}\theta}-d|)^2$, identifying the plane with complex numbers. These coefficients are real. The square intensities in our units are
$$
       p_\pm=F_0+2\sum_{a\ge1}(\pm1)^a F_{4a}\cos(4a\theta).
$$
The plus sign is the axial square. The following bound is useful whenever $p_\pm\ge p_*>0$ throughout an angular circle,
$$
  \int (\sqrt{p_+}-\sqrt{p_-})^2\,\frac{d\theta}{2\pi}
 \le \frac{\|(p_+-p_-)/2\|_{L^2(d\theta/(2\pi))}^2}{p_*}.        \tag{A2}
$$
The analogous expression $g^2/p$ in the radial experiment has no angular factors.

## 2. The finite core, $0\le r\le R=64$

Square the series for $f$. Its coefficient $c_j$ on $r^{2j}$ is
$$
     c_j=(-1)^j\binom{2j+2}j/(4^j(j+1)!^2)
$$
by binomial convolution. Use terms through $N=240$. For the radial response of $P$ or $G$, substitute for each $r^{2j}$ the polynomial
$$
       \sum_{s=0}^j\binom js^2 r^{2(j-s)}d^{2s}M_s,
$$
where $M_s$ is the corresponding normalized radius moment of degree $2s$. For the angular response $F_h$ with $h=0,4,8$, substitute
$$
       \sum_{s=h}^j\binom js\binom j{s-h}r^{2(j-s)+h}d^{2s-h}.
$$
Both formulas follow by expanding the product of the $j$th powers of a complex difference and its conjugate. Signs in the second formula are positive since $h$ is even.

In either case the error in the order-$t$ radial derivative divided by $t!$ at any radius up to $R$ is bounded by
$$
             \frac{2^t}{t!}
       \frac{[2(R+d)]^{2N+1-t}}{(2N+1-t)!}.
$$
Indeed the unshifted intensity truncation is the Taylor polynomial of the plane-wave average in the two coordinates. At the translated argument radial derivatives take place along a fixed unit direction, so the real-axis exponential remainder applies. Both object weight lists have absolute sum at most one and angular Fourier extraction costs at most one.

Use $H=64$ cells per unit radius. At the cell midpoint $r=x/(2H)$, $x$ odd, use Taylor coefficients $0,\ldots,K-1$ with $K=7$. Add all derivative errors above times $(2H)^{-t}$ and add $H^{-K}/K!$ for the Taylor remainder of the true functions on this cell, by bandwidth two. Bound variation from the approximate midpoint by the absolute sum of all positive Taylor terms at half the cell width. Thus the procedure controls the whole interval.

**Directed arithmetic.** The routines named core first use common integer denominators for the coefficients. For the derivative of order $t$ divided by $t!$ the associated polynomial in $z=(r/R)^2$ has coefficients multiplied by $\binom{2j}t/R^t$ at index $j$, with a final multiplier $(R/r)^t$. Evaluate the polynomial by Horner at the rational midpoint $z$, rounding each coefficient and each multiply down on a grid of step $1/W$, $W=2^{164}$. Since $0\le z\le1$, the total error before the final multiplier is at most $(2N+4)/W$. In radius_value the positive Taylor orders are multiplied by $(R/x)^t$ to include the cell radius and rounded **up** in the absolute bound. All further remainder additions round up as well.

For the radial comparison divide the square of the absolute upper bound for $g$ by the lower bound for $p$. For the angular comparison the omitted harmonics in each intensity after $F_8$ have supremum at most
$$
                      D=10(2d)^{12}/12! .
$$
Expand in displacement through degree 11, whose angular frequencies are at most 11 by the plane-wave representation. After averaging over a square and removing the five harmonics $0,\pm4,\pm8$, only the Taylor error remains, increased by at most six in supremum norm. Thus if $p_0$ is the lower bound for $F_0$ and $g_4,g_8$ upper bounds on the absolute coefficients, use in (A2)
$$
       p_*=p_0-2(g_4+g_8)-D,\qquad
       \|(p_+-p_-)/2\|_2\le (14143/10000) g_4+D.
$$
The code checks positive denominators in every cell. Multiply each bound by the cell mass factor $x/(4H^2)$, rounding up on the grid before summation. No angular sampling is needed.

## 3. All rings outside the core

Use $w=r^{3/2}f$ and $E=w^2+w'^2$. As in A2 of the proof volume,
$$
      w''+(1-3/(4r^2))w=0,\qquad |E'|\le3E/(4r^2).
$$
At $R$ bound $f,f'$ by the amplitude series through degree $2N$ and the real Taylor remainders $R^{2N+1}/(2N+1)!$ and $R^{2N}/(2N)!$ respectively. Then $E\le E(R)/(1-3/(4R))<2.7$ for all $r\ge R$, checked with fractions. Write $(w,w')=\sqrt E(\cos\psi,-\sin\psi)$. The energy is positive by uniqueness of the differential equation away from zero and $f(0)=1$. The phase has
$$
          1-3/(4R^2)\le\psi'=1-(3/(4r^2))\cos^2\psi\le1 .
$$

The following computations express all quantities up to tiny errors as quadratic forms in $f,f'$. Let $\mathcal L=\partial_r^2+r^{-1}\partial_r$, and let $\mathcal D_h$ be the product of successive derivatives $\partial_r-j/r$, $j=0,\ldots,h-1$ in order of application. For the radial intensities use
$$
            \sum_{i=0}^6 M_i\,\frac{(d/2)^{2i}}{i!^2}
                                             \mathcal L^i f^2 .
$$
For each $h=0,4,8,12$ the translation polynomial for $F_h$ uses
$$
       \sum_{2i+h\le12}
           \frac{(d/2)^{2i+h}}{i!(i+h)!}
                                     \mathcal D_h\mathcal L^i f^2 .
$$
Indeed write a directional derivative as half the sum of the two operators $\partial_x\pm i_{\rm imag}\partial_y$ with opposite angle phases. The mixed pair gives $\mathcal L$ on radial inputs. Applying the plus operator on angular harmonic $j$ raises it to $j+1$ with radial action $\partial_r-j/r$. Extract the Fourier coefficient in the displacement direction, with even translation sign. After averaging over the square these are all harmonics through degree 13 since odd degrees cancel.

**Uniform tail of the translation expansion.** Continue the displacement parameter to the complex circle of radius 4. The complex radial argument $\sqrt{r^2-2rz\cos\theta+z^2}$ there stays within 5 of $r$, analytically on the whole closed disk, since $8/r+16/r^2<1$ and the real part of the principal root divided by $r$ is at least $\sqrt{1-8/r-16/r^2}$. Rationalize the difference from $r$. The system for $(f,f')$ has matrix norm at most $1+3/(R-5)$ on the connecting segment by $f''+3f'/r+f=0$. The growth is therefore at most $\exp(5(1+3/59))<300$, e.g. by the exponential series. At the real argument $f^2+f'^2\le2E/r^3$. Cauchy's formula gives a remainder after order 13, for the whole intensity of either square or either radial list, bounded by
$$
          \frac E{r^3}\,D',\qquad D'=\frac{2\cdot300^2}{16^{14}}\frac{16}{15}.
$$

**Quadratic forms.** The routine deriv differentiates $a f^2+b f f'+c f'^2$ for polynomials in $1/r$ and eliminates $f''$ by its equation. After substituting $f=w/r^{3/2}$, $f'=(w'-3w/(2r))/r^{3/2}$, divide by $E/r^3$. Bound each coefficient by its constant term plus or minus the sum of the absolute other terms evaluated at $1/R$. The off-diagonal monomial has absolute value $\le1/2$. For a lower bound on the denominator write
$$
                 p_*\ge\frac E{r^3}(a_*\cos^2\psi+c_*\sin^2\psi).
$$
For the radial list use the two diagonal lower coefficients of $p$ diminished by half the absolute mixed coefficient and $D'$. For the squares take the corresponding values for the zeroth harmonic and subtract also twice the three absolute bounds for harmonics $4,8,12$. For either comparison call $G_*$ the resulting upper bound on the numerator **before squaring**, divided by $E/r^3$. In the radial calculation take the larger absolute diagonal coefficient for $g$ plus half the absolute mixed coefficient and $D'$. In the square calculation take $14143/10000$ times the sum of the absolute quadratic-form bounds for $h=4,12$, plus $D'$, by (A2).

In both cases the remaining integral is at most
$$
 \frac{\sup E}{2}\frac{G_*^2}{\sqrt{a_*c_*}}
       \frac{1/R+\pi/R^2}{1-3/(4R^2)} .
$$
Indeed the integral over a whole period of $1/(a_*\cos^2\psi+c_*\sin^2\psi)$ is $\pi/\sqrt{a_*c_*}$ by a tangent substitution. Each successive phase period starts at radius at least $R+j\pi$. Bound the sum of inverse squares by its first term plus the integral. The scripts check the positive diagonal bounds and use $\pi<22/7$ and rational lower bounds on the square roots.

## 4. Reproduction

Run the two scripts named at the start with Python 3 and assertions enabled. Decimal terminal values are for inspection. The radial integral on the core is below $2.085\cdot10^{-9}$ and its remaining part below $2.295\cdot10^{-10}$. For the square problem the core bound is below $4.552\cdot10^{-8}$ and the outer bound below $2.361\cdot10^{-9}$. The full rational inequalities are used in the dependent decisions, with the square threshold rounded out as in (A1).

