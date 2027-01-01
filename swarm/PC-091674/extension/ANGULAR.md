# Two clicks suffice with a displaced disk and unresolved thermal modes

**Theorem 24. Proved.** In the full displacement model of [BINNING](BINNING.md), the camera law (T3) holds also for the disk. Together with (T2), the detected budgets, to factors $\exp(o(L))$, are
$$
 \boxed{\begin{split}
 \eta n_Q&:\quad MB+a^{-2m}(F+B F^2),\\
 \eta n_D&:\quad MB+a^{-2m}\left\{\frac1{1+B/M}+B F^2+\min(1,MB F^2)\right\}.
 \end{split}}                                                      \tag{U1}
$$
The parameters are those in A14–A15, in particular $\log(1+B)+\log M\le C_0 L$, $F=w^{2\lfloor m/2\rfloor}$. Use the appropriate efficiency and detected brightness on each arm. Clean illumination is already covered by (T1) with no growth restriction. No extra optics on the camera are required. The estimates are quadratic or linear statistics of the recorded positions, with the subtraction across two bins in A15. Unknown high moments of the scene remain unrestricted.

**Idea.** The circular pupil provides a second set of observables besides the disk-average kernel $K(x,y)$ of A14. A high angular harmonic of the overlap of two slightly translated pupils is sensitive to a high power of the **difference** of two complex positions. Its small-translation coefficients can also supply low powers of the distance. An angular derivative reduces the stability question to integration along an arc. The two ends of the arc separate at complex translations. The resulting estimates permit a controlled removal of the weighting in a two-click covariance. This replaces the third click of A14, which can be expensive when temporal labels are lost.

We prove the new stability result first, then give the field statistics, statistical cost and moment argument. All uses of complex translations below are in a polynomial comparison proof. The measured Fourier frequencies are real.

## 1. A radial inversion from nearly coincident disks

Identify the plane with the complex numbers. Use normalized area $d\lambda$ on its unit disk $\mathbb B$. For positive integer $k$, polynomial $W$, and real $s\ge0$ near zero, set
$$
   \mathcal A_{k,W}(s)=
       \int_{\mathbb B\cap(\mathbb B-s)} z^k W(|z|^2)\,d\lambda(z).
$$
Use the Taylor expansion from the right. For any fixed $\rho>0$, if $\deg W=H=o(k)$, then
$$
        \|W\|_{\rm coeff,1}
        \le e^{C_\rho k}\max_{0\le r\le\lfloor\rho k\rfloor}
                           |[s^r]\mathcal A_{k,W}(s)| .              \tag{U2}
$$
Here and in the proof a zero polynomial is covered separately. No implicit bound depending exponentially on $H\log k$ will be needed. In particular $H$ can be any fixed large multiple of $k/\log k$.

### An arc formula

Rotate the translation to $s e^{i\phi}$. The integral becomes $e^{ik\phi}\mathcal A_{k,W}(s)$. At $\phi=0$ a boundary point $e^{iu}-s$ on the moving circle has normal speed $-s\sin u$. Only $|u|\le\arccos(s/2)$ is inside the stationary disk. Differentiating gives the integral over this arc of the integrand times the normal speed and $du/\pi$. Indeed for fixed $0<s<2$ the boundaries cross transversely. A normal strip gives the first variation and the endpoint pieces have area $O_s(\phi^2)$. On substituting $t=e^{iu}-s$ we obtain
$$
 \frac{2\pi i k}{s}\mathcal A_{k,W}(s)=
 \int_{t_-}^{t_+}
       t^k\big(1-(t+s)^{-2}\big)
       W\left(\frac t{t+s}-s t\right)\,dt,\qquad
    t_\pm=-s/2\pm i\sqrt{1-s^2/4}.                                \tag{U3}
$$
The path runs on the right of the pole. The identity extends the function analytically to a fixed small complex disk about zero. To see this, take radial segments $t=t_\pm v$ for $3/4\le v\le1$ and join their inner endpoints near the right semicircle of radius $3/4$ by short segments and that semicircle. Choose the disk small enough that the pole is well separated, the joining paths have $|t|\le0.8$, and the radial segments have $|t|\ge0.7$. For real positive small $s$ this is a valid contour deformation, and the short segments can depend analytically on $s$. With $\|W\|_{\rm coeff,1}=1$ the joining contribution is $O(0.8^k e^{C(H+1)})$. The integral and $\mathcal A$ are bounded by $e^{C(k+H+1)}$ on the disk. These upper bounds hold also with $H$ comparable to $k$.

At either endpoint $t_0=t_\pm$ put $\xi=t_0^2$, $P=1+\xi=-s t_0$. For $t=t_0(1-h)$ one has $t+s=-(1+\xi h)/t_0$. Consequently the outward segment contributes $t_0^{k+1}G(P)$ with
$$
 \begin{split}
  A(h,P)&=\frac{1-\xi+\xi h}{1+\xi h},\qquad
  D(h,P)=1-\frac{\xi}{(1+\xi h)^2},\qquad \xi=P-1,\\
  G(P)&=\int_0^{1/4}(1-h)^k D(h,P)
                              W(1-P h A(h,P))\,dh .
 \end{split}                                                       \tag{U4}
$$
In particular $G$ is bounded by $e^{C(H+1)}$ on a fixed small disk in $P$. The two contributions in (U3) have opposite signs.

### Inverting one endpoint

Write $W(1-u)=\sum_{j=0}^H b_j u^j$. Then
$$
    G(P)=\sum_{j=0}^H b_j P^j d_j(P),\qquad
    d_j(P)=\int_0^{1/4} (1-h)^k h^j A(h,P)^j D(h,P)\,dh .
$$
On a fixed closed disk $|P|\le p_0$ about zero these analytic functions obey, uniformly for $j\le H=o(k)$,
$$
       |d_0(P)|\ge c/k,\qquad
       |d_j(P)|\ge c(j/k)\, |d_{j-1}(P)|\quad(j\ge1).             \tag{U5}
$$
In particular, if $\|W\|_{\rm coeff,1}=1$, then for any fixed $0<p\le p_0$,
$$
                     \sup_{|P|\le p}|G(P)|\ge e^{-o(k)} .          \tag{U6}
$$
Indeed start with $G/d_0$, extract $b_0$ by evaluation at 0, subtract it, divide by $P$ and multiply by $d_0/d_1$. Iterate. By the maximum modulus principle each successive sup norm on the disk grows by at most $2k/(p c j)$. Thus the largest $|b_j|$ is at most $C k (C_p k)^H/H!$ times the supremum, allowing a larger $C_p$ and using $H=o(k)$. Returning to $W$ costs at most $(H+1)2^H$. The logarithm of the product is $o(k)$ by $x\log(1/x)\to0$ as $x\to0$.

We give details of the complex estimate (U5), since triangular inversion with a crude bound can lose the conclusion. Choose $p_0$ small. For bounded $j$, substituting $h=v/k$ gives
$$
 d_j(P)= k^{-j-1}
             \{j! A(0,P)^j D(0,P)+o(1)\}
$$
uniformly by the bound $(1-v/k)^k\le e^{-v}$ and compactness. The two factors at zero are nonvanishing. For $j\to\infty$, $\nu=j/k\to0$, write
$$
  f(z;\nu,P)=\nu^{-1}\log(1-\nu z)+\log z+\log A(\nu z,P).
$$
Near $z=1$ choose the analytic branches continuing from positive real parameters. At $\nu=0$ the first term is $-z$. The first derivative in $z$ has a simple zero at 1 when $\nu=0$. Thus there is a saddle $z_*=1+O(\nu)$, analytic in the parameters for small $\nu$ and $|P|\le p_0$, with $f''(z_*)=-1+O(\nu)$ uniformly. Put $f_*(\nu,P)=f(z_*;\nu,P)$. We claim
$$
 |d_j(P)|\asymp
      \frac{\sqrt j}{k}\left(\frac jk\right)^j
                           \exp(j\,\operatorname{Re} f_*(\nu,P)). \tag{U7}
$$
The constants are absolute for the chosen disk.

For a direct proof deform the segment in $h$ to the ray $h=\nu z_*v$ with $v$ real and positive up to $1/(4\nu)$, then join to $1/4$. All denominators stay away from zero. The join is bounded by $e^{-c k+Cj}$ since $z_*=1+O(\nu)$. This is negligible compared to the proposed scale since $j\log(k/j)=o(k)$. On the ray the integral divided by $\nu^{j+1}z_*$ is
$$
             \int e^{j f(z_*v;\nu,P)} D(\nu z_*v,P)\,dv .
$$
On a fixed neighborhood of 1 the real part of $f-f_*$ is at most $-c(v-1)^2$ by Taylor expansion. On compact subintervals of $v>0$ away from this neighborhood it is bounded above by a negative constant by the limit $1-v+\log v$. At both ends the estimate $\operatorname{Re}(f-f_*)\le -c v+\log v+C$ holds since $\log|1-\nu z_*v|\le-c\nu v$ for $\nu v\le1/4$. Taking the two end regions sufficiently small and sufficiently far out gives exponentially small integrated tails relative to $e^{j\operatorname{Re}f_*}$. In the neighborhood use $y=\sqrt j(v-1)$. The resulting integral times $\sqrt j e^{-j f_*}$ tends uniformly to $\sqrt{2\pi}D(0,P)$ by Taylor expansion on bounded $y$ and the Gaussian bound on the rest. This proves (U7). Finally $f_*$ and its $\nu$ derivative are uniformly bounded. The exponential factors at $j$ and $j-1$ therefore have ratio bounded above and below by positive constants. The remaining ratio in (U7) is comparable to $j/k$. The bounded-$j$ and diverging-$j$ arguments cover all sequences, proving (U5).

### Separating the ends

Suppose the maximum on the right of (U2) is less than $e^{-C_\rho k}$ for normalized $W$. On a sufficiently small disk $|s|\le r_\rho$ we can then make $\mathcal A(s)/s$ smaller than $e^{-2k}$ by a fixed choice of $C_\rho,r_\rho$. Indeed $\mathcal A(0)=0$, and Cauchy's formula with the fixed-disk upper bound after (U3) controls the tail by $e^{C' k}$ times a fixed radius ratio to the power $\lfloor\rho k\rfloor$. Decrease $r_\rho$ before using the assertion. At $s$ in a fixed small open disk around $-i r_\rho/2$, $|t_+|\ge1+c_\rho$, $|t_-|=1/|t_+|$. By (U3)–(U4), the upper bound on $G$ and $H=o(k)$, this forces $|G(P_+)|\le e^{-c'_\rho k}$ there. The map $P_+=-st_+$ has nonzero derivative near zero. Its image contains a fixed disk with center within $p_0/8$ of zero, taking $r_\rho$ small enough.

Apply the three-circle inequality about that center with this small inner disk, outer radius $p_0/2$ and intermediate radius $p_0/4$. The inequality follows by bounding $\log|G|$ on the annulus by the affine function of log radius interpolating the two boundary upper bounds, using subharmonicity. Since the outer bound is $e^{o(k)}$, we obtain $|G|\le e^{-c''_\rho k}$ on $|P|\le p_0/8$. This contradicts (U6). It proves (U2).


## 2. What the time-binned measurements provide

It remains to prove the camera upper bound, since A15 gives the lower bound and the optical result. We may take $B\ge1$. Use the parameters of A14 §§3–4, in particular
$$
   s_0=\log(1/w)\ge\varepsilon L_0,\qquad
   T=R w^{-\varepsilon},\quad t=T/m,\quad
   \delta_*=\Delta/T,\quad S=m+L_0,\quad h(A)=\lceil A S/L_0\rceil .
$$
The restriction on $s_0$ costs at most $e^{O(\varepsilon L)+O(m)}$ in the excluded case by the single estimates of A14–A15. The very small displacement regime complementary to (B9) is already covered by A14 §10 and (T10), since that argument uses only singles and products. Thus assume (B9). Take $0<\rho<1/20$ fixed. We allow $e^{C\rho L+C' S}$ extra cost with $C$ absolute and $C'$ depending on fixed cutoffs and $\varepsilon,\rho$. Both small parameters can ultimately decrease.

As in A14, $x,y$ now denote **physical** positions, also written as complex numbers. Let $\theta=e^{i\phi}$ be a unit vector. The Fourier intensity statistic (R7) in one temporal mode has symmetric quadratic kernel
$$
 \begin{split}
 J(s,\theta;x,y)
 &=\int_{\mathbb B\cap(\mathbb B+s\theta)}
                     e^{-i t'\cdot x+i(t'-s\theta)\cdot y}\,d\lambda(t')\\
 &=e^{-is\theta\cdot x}\!
          \int_{\mathbb B\cap(\mathbb B-s\theta)}
                            e^{-i t'\cdot (x-y)}\,d\lambda(t') .
 \end{split}                                                       \tag{U8}
$$
Here $s$ is the translation length. The substitution $t'\mapsto s\theta-t'$ in the first line proves symmetry. The other single-mode variable will be (B8), of kernel $K(x,y)(q(x)+q(y))/2$, with $q$ a polynomial in $x/T$. By Gaussian pairing and symmetry the covariance, without conjugation, equals
$$
       \iint J(s,\theta;x,y) K(x,y) q(x)\,dP(x)dP(y),              \tag{U9}
$$
where $P$ is the law of $X=\Delta U+Z$. Use the original origin. For a monomial $p(x)$ in $x/T$, $\deg p\le m/2+h(A_0)$, we need the following data up to small errors:
$$
 \begin{split}
 C_{k,p,r}(P)={}&k!(2i/T)^k
         [e^{ik\phi}][s^r]\!
        \iint J(s,\theta;x,y)e^{is\theta\cdot x}
                  K(x,y)p(x)\,dP(x)dP(y),\\
 &m/6\le k\le m/2+h(A_0),\qquad 0\le r\le\lfloor\rho k\rfloor .
 \end{split}                                                       \tag{U10}
$$
We make the finite truncation convention below, so these operations are on polynomials and the explicit lens functions in (R13). Any fixed $A_0$ may be requested. Either complex orientation can be used by reflection. Also use all the ordinary single moments in (B13) through $m/2+h(A')$ with any fixed $A'$. The additional phase in (U10) is generated by taking (U9) with
$$
               q(x)=p(x)(i\theta\cdot x)^v/v!,\quad 0\le v\le r,
$$
and using coefficient $r-v$. These are linear combinations of monomials of degree at most $m/2+h(A_0)+\rho m$, with absolute coefficient sum at most $2^{\deg p}e^{2T}$ in the scaled real coordinates. Translation of the lens does not require measurement of an individual emitter position.

### Finite definition and error control

Fix a sufficiently large integer $K_0$ with $K_0\varepsilon>100$. Keep terms through total phase degree $N_0=K_0m$ in the plane waves of (U8), and in (U10) keep that same total degree after cancellation of the two $s\theta\cdot x$ factors. Leave the kernel $K(x,y)$ exact. In (U9) and the actual measurements one may simply use the degree-$N_0$ truncation of $J$ and sum the additional phase powers through $r$. The extra terms of combined degree beyond $N_0$ are negligible as shown below. Our data comparison uses the version with cancellation first.

For the truncated kernel every angular dependence is a trigonometric polynomial of degree at most $N_0$ before the additional phase. Indeed rotate the lens to the real axis and put all rotations onto the plane-wave variables. The angular Fourier coefficient is obtained exactly by a uniform grid with more than $2(N_0+m)$ angles. The expansion in $s$ has the two parts (R13). Both polynomial factors and hence any requested Taylor coefficient at zero can be extracted with norm $\le e^{C_{K_0}m}$ from real $s$ samples. In detail, extract the arccos factor's polynomial by A13 §6, subtract its values, and recover the other polynomial by interpolation. For the latter one can include another ordinary polynomial grid in a fixed interval of $0<s<2$ away from both endpoints. The square root is bounded below there. Both fixed analytic factors have Taylor coefficients at zero of at most exponential size by Cauchy's formula. Thus all the linear combinations can be applied to bounded camera weights. For $J$ the data use $s$ only in a fixed real interval. No continuation of an empirical function without first applying these finite-dimensional bounds is used.

Here are explicit sizes needed to check shot noise and truncation. Use the $L^p$ norm for any fixed finite $p$ of a quadratic field variable. A total-degree-$n$ term in the lens plane waves at real samples has this norm bounded by
$$
                  (C_{K_0} R)^n/n!
$$
up to a constant for $0\le n\le N_0+m$. This follows by expanding both plane waves, using fixed Gaussian moment bounds on each product, the binomial theorem, and the position moment bounds of A14. Integration over the lens does not increase the estimate. The same bound with $e^{C_{K_0}m}$ in front holds for Taylor coefficients through order $m$ in $s$ by the extraction estimate. The $L^p$ error from omitting the part above $N_0$ on real samples is at most $e^{C_{K_0}m}w^{N_0+1}$. For unbounded displacements, use the real Taylor remainder in a common phase parameter of the two waves, differentiating that many times **before** taking the Gaussian norms. Every derivative term is a product of two linear field integrals with bounded phases and polynomial moments. The factorial division comes from the integral remainder. The estimate also holds in ordinary integrals against position probabilities, with any fixed number of extra powers of degrees at most $2m$ in variables scaled by $T$, at a further $e^{C_{K_0}m}$ by the same moment inequality. For terms of combined degree $n>N_0$ resulting from the additional phase, use the same bound for each of the finitely many degrees through $N_0+m$, applying the binomial estimate also to that phase. If its extra powers increase the polynomial degree of the lens expression, (R13) and interpolation apply with the larger degree for this error bound. Multiplication by $k!(2/T)^k\le e^{Cm}t^{-k}$ is harmless for these tails. Thus the errors incurred in (U10) are at most $a^{10m}$ eventually. In particular no infinite series in physical position at complex arguments is being integrated against a heavy tail.

### Variance when the time index is lost

It is essential to control the field norm after harmonic selection as well as the supremum of a photon weight. Expand $\theta$ in the added phase into harmonics of orders at most $v$. Then from the $J$ side of (U9) only harmonics of absolute order at least $k-r$ are required. In a plane-wave term of degree $n$ the harmonics vanish above $n$. By the preceding bound, since $k-r\ge c m$, the fixed field norms of this first statistic including the scale in (U10) are at most
$$
       e^{C_{K_0}m} t^{-k} w^{k-r}
                       \le e^{C_{K_0}m+\rho L}.                   \tag{U11}
$$
Use $n!\ge(n/e)^n$ for $n\ge c m$ and $t\ge w\ge a$. Its photon weight has supremum at most $e^{C_{K_0}m} t^{-k}$. The second single statistic, with monomial degree $d'\le m/2+h(A_0)+\rho m$, uses A14 §5 with the same increased polynomial cutoff. That proof of single extraction applies through $d'\le m$ by increasing the tail margin as above. It has fixed field norms at most $e^{C_{K_0}m}$ and photon weight bounded by $e^{C_{K_0}m} t^{-d'}$. All coefficient sums and numbers of required products cost at most $e^{C_{K_0}m}$, apart from the explicit degrees and divisors already counted. The approximation errors in single-variable kernels after the weight bounds are still below $a^{10m}$ for the chosen $K_0$, also in their products by Hölder.

For each covariance use A15 §3's two-bin subtraction of distinct-click products. Equations (R10) and (T10) with these bounds give variance at most
$$
              e^{C\rho L+C' S}
                  (1+t^{-m}/B+t^{-2m}/B^2) .                     \tag{U12}
$$
Indeed in the same-mode estimate a term with one coincident click uses two weight norms of total degree $\le m+2h(A_0)+2\rho m$. With two coincident clicks the total is $\le2m+4h(A_0)+2\rho m$. All other factors use bounded fixed moments as in (U11), costing only $e^{O(\rho L)+O(m)}$. The product of the two single variances in the different-mode part obeys the same bound after including their means. Centering in A15 requires no extra power of $M$. For single moments the same bound follows directly from (R10) after division by $M$ for a bin mean. Thus for any fixed $C_*$ the expectations in (U10) and the single moments can be fitted to precision $\delta_*^m e^{-C_* S}$ in the risk convention of A14 §5, at detected budget
$$
      e^{C\rho L+C' S} M\delta_*^{-2m}
                            (B+t^{-m}+t^{-2m}/B).                 \tag{U13}
$$
The data are continuous in the source law by the finite-kernel constructions and moment bounds. For clarity, use a countable dense probability fit and sufficiently smaller root mean squared errors as in A14. All candidate-dependent choices below are deterministic consequences of proximity in this fixed list of measured statistics.


## 3. Recovering high powers of the difference

Use two competitors, with $P_1,P_2,\bar P,\xi,U$ as in A14, no twist. Here $\xi$ is the signed difference of laws, unrelated to the endpoint parameter in (U4). Fix $K_*$, $A$ and $J=m+2h(A)$ of (B6). We use (B12) to control high moments of $\xi$ relative to $U$, even against $K$, and (B13) for its low moments. For any fixed $A_0,D_0>0$ we claim that with sufficiently accurate data,
$$
 \left|\iint p(x) K(x,y)
      \left(\frac{\overline{x-y}}{T}\right)^k
      \left(\frac{|x-y|^2}{T^2}\right)^j\,d\xi(x)d\bar P(y)\right|
                    \le e^{-D_0 S} U                              \tag{U14}
$$
for $0\le j\le h(A_0)$, with $k,p$ as in (U10), and also with the conjugate orientation. Here $p$ can be any real-coordinate or complex-coordinate scaled monomial of the specified degree. Changing coordinates costs at most $e^{Cm}$.

To prove this, rotate $t'=e^{i\phi}z$ in the second line of (U8) after cancellation. With $d=x-y$, $t'\cdot d=(e^{i\phi}z\bar d+e^{-i\phi}\bar z d)/2$. Expanding to degree $N_0$ and taking the specified harmonic gives the following expression for the difference of (U10) between the laws:
$$
  [s^r]\mathcal A_{k,W}(s),\qquad
  W(v)=\sum_{0\le j\le (N_0-k)/2}
                   b_{k,j} M_{k,j} v^j,\qquad
  b_{k,j}=\frac{(-T^2/4)^j k!}{j!(k+j)!},                          \tag{U15}
$$
where $M_{k,j}$ is the integral inside (U14) with the two-variable signed measure replaced by
$$
                 P_1^{\otimes2}-P_2^{\otimes2}
                      =\xi\otimes\bar P+\bar P\otimes\xi .
$$
The angular extraction gives exactly the power $z^k|z|^{2j}$. There is no convolution among different angular orders.

For all the indicated $j$ in (U15), $|M_{k,j}|\le e^{C_{K_0}S}U$ by expanding the polynomials and using (B12) in the changed variable. The kernel $K$ is an average of plane waves. The remaining ordinary position moments are bounded by $e^{C_{K_0}m}$ in the indicated powers of $X/T$. Choose $H=h(A_1)$ with $A_1>A_0$, eventually $H=o(k)$. Uniformly for $j>H$,
$$
                 |b_{k,j}|\le (e T^2/(4k j))^j
                                      \le e^{-c_\varepsilon j L_0}.
$$
Indeed $k\ge m/6$, $H\ge A_1 m/L_0$ and $\log(1/t)\ge\varepsilon L_0/2$. The Taylor coefficients in (U15) of each lens integral at $j>H$ are bounded by $e^{C_{K_0}m}$ by (U3) and Cauchy's estimate on the fixed disk. It follows that for any chosen fixed $D_1$, by taking $A_1$ sufficiently large the contribution above $H$ to every required data difference is below $e^{-D_1 S} U$.

Apply (U2) to the remaining polynomial. The first $\lfloor\rho k\rfloor+1$ Taylor coefficients of its integral are known to the same tolerance up to a constant by the data comparison and $U\ge\delta_*^m e^{-K_*S}$, on choosing $C_*$ large. Thus $|b_{k,j} M_{k,j}|\le e^{C_\rho m-D_1 S}U$ there, with constants independent of $A_1$ for large $m$. For $j\le h(A_0)$ the reciprocals of the factors $b_{k,j}$ cost at most $e^{C_{A_0}S}$ by $T/m=t\ge a$. Choose $D_1$ big enough to leave any required margin. Finally, in the $\bar P\otimes\xi$ term the degree on the second variable is at most $k+2h(A_0)\le m/2+3h(A_0)$. Use (B13) to make that term smaller than the needed tolerance by requesting sufficiently many additional single degrees and sufficient precision. This proves (U14).

## 4. From the difference to an unweighted moment

It suffices to use a correcting polynomial for a **single** $K$ factor. For each fixed $D_2$ there is a polynomial $f$ in $y/T$ of degree at most $h(A_2)$ with coefficient sum and $L^2(\bar P)$ norm bounded by $e^{C_2 S}$ such that
$$
   \left|\int p_0(x)\left\{\int K(x,y)f(y)\,d\bar P(y)-1\right\}
                            d\xi(x)\right|\le e^{-D_2 S} U         \tag{U16}
$$
for every scaled monomial $p_0$ of degree at most $J$, including complex-coordinate ones. Here $A_2,C_2$ are fixed after the preceding geometric parameters, (B6) and $D_2$ have been chosen. They are independent of the later degree cutoffs in (U14).

For detail, first replace the Fourier transform of $f\,d\bar P$ by a polynomial $\Phi(v)$ on the unit disk, representing evaluation at zero against normalized disk area for all degrees through $h(A_3)$. Use the bilinear Riesz representation. Its coefficient sum and supremum cost $e^{Cm}$ by the disk coefficient inequality, uniformly for $h(A_3)\le m$. Then $\int e^{iv\cdot x}\Phi(v)\,d\lambda(v)$ equals 1 in the Taylor coefficients through $h(A_3)$. The truncation bound after (B12) gives (U16) with half the tolerance for this replacement, on taking $A_3$ sufficiently large. For the remaining half approximate $\Phi(v)$ uniformly on $|v|\le1$ by $\int e^{-i v\cdot y} f(y)\,d\bar P(y)$ with error $e^{-C_3 S}$ for sufficiently large fixed $C_3$, and use (B12). This is precisely the polynomial functional construction (B19)–(B20). It works with the original coordinates. In fact (B20) conditions on each source position separately. For the bound on coefficients from (B10), use its box centered at a point $x_0$ with $|x_0|\le\Delta$ and then translate the resulting scaled polynomial by $x_0/T$, at cost $\le e^{Cm}$. All the moment bounds in (B19) use $|x_0|\le R$. This proves (U16) including its norm bounds. Only the part of A14 §8 following (B18) is needed here.

Take a target scaled monomial $p_0$ in $x,\bar x$ of total degree $n\le J$. Through $m/2$ use the singles. Otherwise one of the two powers is at least $l'=\lfloor n/2\rfloor$. Say this is the power of $\bar x$. Write $p_0(x)=q(x)(\bar x/T)^{l'}$ and expand
$$
 (\bar x/T)^{l'}
    =\sum_{i=0}^{l'}\binom{l'}i
         (\overline{x-y}/T)^{l'-i}(\bar y/T)^i .                  \tag{U17}
$$
Use this expansion in the part of (U16) containing $K f$. Truncate after $i=h(A_4)$. The tail can be made smaller than $e^{-D_2 S}U$ with $A_4$ sufficiently large. To check, expand the other powers, use (B12) in $x$, and then bound the $y$ integral by Cauchy–Schwarz with $\|f\|_{L^2(\bar P)}$. Every term has at least $i$ powers of $y/T$, so this gives $e^{C S} U (R/T)^i$ including all polynomial and binomial costs. The constant is independent of $A_4$ and $\log(T/R)\ge\varepsilon^2 L_0$.

The retained terms each use one high power of $\overline{x-y}$ and only a polynomial of degree at most $h(A_4)+h(A_2)$ on $y$ from the explicit $y$ factors and $f$. Write $y=x-(x-y)$ in those low factors. Each resulting monomial in the difference has powers $a_1,a_2$ on $\overline{x-y},x-y$ with
$$
     m/6\le a_1-a_2\le m/2+h(A_0),\qquad a_2\le h(A_0)
$$
for large $m$ and some sufficiently large fixed $A_0$. Indeed $l'\ge m/4-1$ and all changes in the exponents are $o(m)$. The polynomial left on $x$ has degree $\le m/2+h(A_0)$ after increasing this same $A_0$. Use (U14) with $k=a_1-a_2$, $j=a_2$. The sum of absolute coefficients is at most $e^{C S}$ after all the previous choices, so take $D_0$ sufficiently large. If the high power was on $x$, use the conjugate orientation. Consequently every scaled monomial through $J$ has integral against $\xi$ of modulus at most $3 e^{-D_2 S}U$ after absorbing the single errors.

Complex and real monomials through $J$ convert at exponential cost or less. Choose $D_2$ initially to beat this conversion and the second bound in (B6). The conclusion is $U=\delta_*^m e^{-K_*S}$. The target comparison of A14 §4 follows. To summarize the order, fix $\varepsilon,\rho$ and the constants for (B6), choose $D_2$ and the approximation (U16), then $A_4$, then $A_0,D_0$ in (U14), then $D_1,A_1$, and finally the single cutoff and data accuracy. In particular the degree of the correction in (U16) does not depend on the accuracy later required of the radial inverse.

## 5. Count conclusion

Equation (U13) is at most
$$
     e^{C(\rho+\varepsilon)L+C' S}
           \{MB+M a^{-2m}(B F^2+1/B)\}
$$
by $\delta_*^{-2m}=a^{-2m}t^{2m}$, $t=w^{1-\varepsilon}$ and the arithmetic-geometric mean bound on the middle term. Take the cheaper of this and (T9), using the same comparison of positive sums as in A15. Since $S=o(L)$ and $\rho,\varepsilon$ can be taken arbitrarily small after fixing any requested leading accuracy, this proves (U1). The loss of the mode labels really can reduce the gain to that for brightness $B/M$ even when every photon position is available. Under displacement the additional spread of the centered correlations contributes the other bin term. This is an asymptotic stability result, with potentially large conditioning costs at laboratory orders.

