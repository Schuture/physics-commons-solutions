# IAM pole checks for PC-012441

Sections 1–4 concern the **exactly massless one-loop formulas** of §3.1 of [solution.md](solution.md). The local argument holds for every fixed set of finite parameters specified below. The numerical bounds and counts in §§1–3 use the GNP02 central inputs at $F_0=80$ MeV, and `certify_ten_lec_sets` in [massless_certificate.py](massless_certificate.py) also certifies the §1 all-eight-label exclusion disk ($0<|E|\le203.1$ MeV, crossings spanning $203.191\text{–}215.496$ MeV) and every one of the 30 printed poles (pure singlet `1_V`, pure scalar octet `8s_V`, and label II `II_light`, each within $\pm0.05$ MeV) across all ten published LEC sets of §4.2. Section 5 checks the positive-mass counterexample separately. These checks do not bound all poles at positive pseudoscalar masses, even arbitrarily small ones, or the QCD amplitude.

Run `python3 massless_certificate.py` from this folder. The [checker](massless_certificate.py) uses only the Python standard library. It evaluates the formulas with integer interval arithmetic, verifies its tests even with `python3 -O` and writes [massless_certificate.json](massless_certificate.json). Its only pole-location inputs are candidate centers rounded to 0.01 MeV, which it checks by local contour counts. It reads no other code or numerical data.

## 1. A neighborhood for fixed parameters only

Let $M_\pi=M_K=M_\eta=0$, $0<F_0,\mu<\infty$ and $L_1^r,L_2^r,L_3$ be fixed and finite. Use the three scalar rows of the coefficient table in §3.1. The leading matrix is a real orthogonal conjugate of $\operatorname{diag}(\alpha_R)s/(16\pi F_0^2)$, with all $\alpha_R$ nonzero. For $s\ne0$ put $B=T_2^{-1}D$, with $D$ as in §2.1. In the spectral norm, for $\rho=|s|/\mu^2$,

$$
\|B-I\|_2\le
\frac{\mu^2\rho}{16\pi^2F_0^2}
\left[
\max_R\frac{|A_R|+(\alpha_R^2+|b_R|)(|\log\rho|+\pi)}{|\alpha_R|}
+2\pi\max_R|\alpha_R|
\right].
$$

Indeed $T_2^{-1}T_4^{\rm I}$ diagonalizes in the same orthogonal basis. Each principal energy log has absolute value at most $|\log\rho|+\pi$. The cut matrix has norm at most one for each of the eight indicators, on either side of the cuts. On $0<\rho\le1$ we have $|\log\rho|=-\log\rho$, and for each $R$ the derivative of $\rho[|A_R|+(\alpha_R^2+|b_R|)(\pi-\log\rho)]$ is $|A_R|+(\alpha_R^2+|b_R|)(\pi-1-\log\rho)>0$ unconditionally since $\pi>1$. The maximum over $R$ plus $2\pi\rho\max_R|\alpha_R|$ is therefore strictly increasing on $(0,1]$ and goes to zero with $\rho$. Thus, for each set of fixed parameters, a small enough radius makes the norm strictly less than one on the punctured disk in the stated branches, including the one-sided limits. For the massless GNP02 benchmark at $F_0=80$ MeV, [massless_certificate.py](massless_certificate.py) evaluates this spectral-norm bound in integer interval arithmetic, certifies $\|B-I\|_2<1$ at $|E|=206.9$ MeV (hence on the entire punctured disk $0<|E|\le206.9$ MeV for all eight continuation labels simultaneously), and brackets the crossing between $206.917$ and $206.918$ MeV. The convergent Neumann series for $B^{-1}$ then gives $T_2B^{-1}\to0$. This excludes poles there and a pole singularity at the branch point. At $M_0>0$, $T_2$ loses rank at $s=2M_0^2/9$, so the premises fail precisely where the subthreshold example of §3.3 lies.

## 2. Conservative radius for the singlet on V

Take $\mu=770$ MeV and $10^5(L_1^r,L_2^r,L_3)=(56,121,-279)$. In the lower half-plane, let $\theta=\arg s\in(-\pi,0)$. The right-cut logarithm on V has phase $\theta-\pi$. The magnitude of the imaginary part of the bracket in the singlet pole equation is at most $(2\alpha_1^2+b_1)\pi=43\pi/8$. With $A_1$ evaluated at $\mu$, a necessary condition for a root at $0<\rho\le1$ is

$$
1\le g(\rho)=\frac{\mu^2\rho}{16\pi^2 F_0^2(3/2)}
\sqrt{\left(A_1-\frac{25}{8}\log\rho\right)^2+
\left(\frac{43\pi}{8}\right)^2}.
$$

The conjugate limit gives the same bound on the other side. Here $A_1>25/8$, so both $\rho(A_1-(25/8)\log\rho)$ and $\rho(43\pi/8)$ increase on $(0,1]$. The checker verifies $g^2<1$ at $|E|=279.4$ MeV and brackets the crossing of **the bound** between 279.455 and 279.456 MeV. A radius rounded down to 279.4 MeV is safe. This bounds the modulus $|E|$. It does not bound the real part separately.

**Global pole count on V for arbitrary real LECs.** Because the massless Sheet V amplitude diagonalizes into $f_R+q_R=0$ for $R\in\{\mathbf1,\mathbf{8_s},\mathbf{27}\}$, the polar representation $z=re^{-i\theta}$ of §4.2 of [solution.md](solution.md) determines the exact global spectrum on the entire punctured closed lower-right quadrant $\{E=x-iy:x,y\ge0\}\setminus\{0\}$ for every finite $F_0>0$ and all real $L_1^r,L_2^r,L_3$:

* On the positive real axis ($z=+r-i0^+$, $r>0$), $\operatorname{Im}(f_R+q_R)=-\pi\alpha_R r\ne0$. On the negative imaginary axis ($z=-r-i0^+$, $r>0$), $\operatorname{Im}(f_R+q_R)=\pi r(2\alpha_R^2+b_R)/\alpha_R\ne0$ since $2\alpha_R^2+b_R\in\{43/8,19/16,7/8\}$. Thus no Sheet V pole lies on either axis.
* On the interior $\theta\in(0,\pi)$, equating imaginary parts of $(\alpha_R/z)(f_R+q_R)=0$ gives $(\alpha_R/r)\sin\theta=C_R(\theta)=\pi\alpha_R^2+B_R\theta>0$ with $B_R=\alpha_R^2+b_R>0$. For $R=\mathbf{27}$, $\alpha_{27}=-1/2<0$ makes the left-hand side strictly negative, excluding any $\mathbf{27}$-plet pole on Sheet V for all real LECs.
* For $R\in\{\mathbf1,\mathbf{8_s}\}$, $\alpha_R>0$ uniquely fixes $r(\theta)=\alpha_R\sin\theta/C_R(\theta)>0$, and $\Phi_R(\theta)=C_R(\theta)\cot\theta+B_R\log r(\theta)$ is strictly decreasing on $(0,\pi)$ (§4.2) with $\Phi_R(0^+)=+\infty$ and $\Phi_R(\pi^-)=-\infty$. Hence Sheet V has **exactly two poles** in the entire punctured closed lower-right quadrant for any finite real LECs—one pure singlet and one pure scalar octet. Moreover, since $B_R/(\pi\alpha_R^2)<1$ ($25/(18\pi)$ for $\mathbf1$ and $10/(9\pi)$ for $\mathbf{8_s}$), both $\cot\theta-B_R/C_R(\theta)$ and $\cot\theta-B_R/C_R(\theta)-\tan(\theta/2)$ have strictly negative derivatives $-\csc^2\theta+B_R^2/C_R(\theta)^2<0$ and $-\csc^2\theta+B_R^2/C_R(\theta)^2-\frac12\sec^2(\theta/2)<0$ on $(0,\pi)$, so the stationary values give unique global upper bounds $\operatorname{Re}E_1/F_0<3.9020$ ($|E_1|/F_0<4.5283$) and $\operatorname{Re}E_{8_s}/F_0<5.6835$ ($|E_{8_s}|/F_0<6.6533$) over all real $L_1^r,L_2^r,L_3$, all four certified directly in pure integer interval arithmetic (via alternating Taylor enclosures of $\sin$ and $\cos$ on $(0,\pi/2]$) in [massless_certificate.py](massless_certificate.py). (By contrast, Sheet I has high-energy ghost poles well above $4\pi F_0$, outside the bounded box of §3.)

## 3. Counting and isolating the roots

The outer rectangle is $1\le\operatorname{Re}E\le1200$, $-700\le\operatorname{Im}E\le-1$ MeV. On its closure $E=x-iy$ with $x,y>0$. Thus $s=E^2$ lies in the open lower half-plane. The same is true for the small V rectangle in §4.1 and the local boxes below. Define

$$
L=\log[(x^2+y^2)/\mu^2]-2i\arctan(y/x),
\quad z=\frac{E^2}{16\pi^2F_0^2},\quad
f_R=1-\frac{z}{\alpha_R}
\left[A_R-\alpha_R^2(L+i\pi)-b_R L\right],
\quad q_R=-2i\pi\alpha_R z.
$$

Here $L=\log(s/\mu^2)$ and $A_R=A_R(\mu)$. The matrix in the flavor basis is $\operatorname{diag}(f)+O^t\operatorname{diag}(\epsilon)O\operatorname{diag}(q)$. Its determinant is holomorphic throughout these rectangles. At zero or three flips it is $\prod_R f_R$ or $\prod_R (f_R+q_R)$, respectively. With one flipped channel $k$ it is

$$
\prod_R f_R+\sum_R O_{kR}^2 q_R \prod_{j\ne R} f_j .
$$

This follows by expanding the determinant in columns. Terms with two updated columns vanish because they are proportional. For two flips start from $f+q$ and subtract the update for the one unflipped channel. This representation involves only the rational numbers $O_{kR}^2$. No division by a possible zero $f_R$ is used.

The checker subdivides each counterclockwise edge until each determinant image lies in a single open coordinate half-plane, certified by a strictly positive lower bound on either $|\operatorname{Re}\det B|$ or $|\operatorname{Im}\det B|$ over the **whole segment**. Each segment can then be deformed to its chord without crossing zero. The endpoint quadrants are certified as well. The change of quadrant index on the continuous lift is $-1,0$ or $+1$, fixed by the two endpoint quadrants modulo four. Summing these steps on a closed loop and dividing by four yields the winding. All real and imaginary enclosures are recomputed by the code. In the JSON, `min_separation_times_Q` is a positive lower bound on the modulus times the fixed-point scale.

The shared outer subdivision has 234 segments. The argument principle gives counts $(0,1,2,1,2,1,0,1)$ on I–VIII. The near-origin rectangle $[0.1,200]\times[-200,-0.1]$ MeV gives zero on V. To close the thin strips between the outer contour and the coordinate axes (including the one-sided lower-rim limits $\operatorname{Im}E\to0^-$ on the positive real axis and $\operatorname{Re}E\to0^+$ on the negative imaginary axis), [massless_certificate.py](massless_certificate.py) also subdivides $[200,1200]\times[-1,0]$ MeV (84 tiles) and $[0,1]\times[-700,-200]$ MeV (14 tiles) until either $|\operatorname{Re}\det B|>0$ or $|\operatorname{Im}\det B|>0$ holds on every tile for all eight labels. Together with the §1 punctured disk $0<|E|\le206.9$ MeV (which strictly covers $([0,200]\times[-1,0]\cup[0,1]\times[-200,0])\setminus\{0\}$ since $\sqrt{200^2+1^2}<206.9$), this certifies that $(0,1,2,1,2,1,0,1)$ is the exact pole count across the entire punctured lower-right rectangle $([0,1200]\times[-700,0])\setminus\{0\}$ MeV, with no real-axis poles on any label at $M_0=0$. Inside the large rectangle, every pole printed in §4.1 has its own square of half-side $0.005$ MeV centered at the printed energy. The checker verifies enclosure inside the outer box, disjointness within each label and a winding of one on each local boundary. Their sums exhaust the respective outer counts. A simple determinant zero implies a rank-two matrix there, since otherwise every cofactor would vanish and so would the determinant derivative. Because $T_2$ is invertible, a simple pole survives in the matrix amplitude. This argument applies to the specified domain and parameter values only.

**Unique adjacency of V across the merged physical cut.** At $M_\pi=M_K=M_\eta=0$ and real $s=E^2>0$, the principal right-cut logarithm satisfies $\log(-(s\pm i0^+)/\mu^2)=\log(s/\mu^2)\mp i\pi$, while $\log((s\pm i0^+)/\mu^2)=\log(s/\mu^2)$. From §3.1, $\operatorname{Im}T_4^{\rm I}(s\pm i0^+)=\pm T_2(s)^2$, so $T_{\rm I}(s\pm i0^+)^{-1}=\operatorname{Re}[T_{\rm I}(s+i0^+)^{-1}]\mp iI$. On the lower rim $\sigma_k(s-i0^+)=-1$, giving
$$
T_\epsilon(s-i0^+)^{-1}-T_{\rm I}(s+i0^+)^{-1}=2i\operatorname{diag}(1-\epsilon_1,1-\epsilon_2,1-\epsilon_3).
$$
This vanishes if and only if $\epsilon=(1,1,1)$ (sheet V). For every other label, including label II with $\epsilon=(1,0,0)$, the discontinuity in the $(K\bar K,\eta\eta)$ inverse entries mixes into all matrix elements of $T_\epsilon(s-i0^+)$ because $T_{\rm I}$ is diagonal in the SU(3) basis rather than the particle basis. [review_checks.py](review_checks.py) verifies this directly across all eight labels at $E=300,400,500$ MeV.

## 4. Arithmetic audit

An interval stores integer endpoints divided by $Q=2^{88}$. Sums are exact, products use the minimum and maximum of all four endpoint products with directed integer rounding, and reciprocals use the reversed endpoints after excluding zero. Energies are entered as integer keV. The complex rectangles use real interval operations. No floating-point decision enters the counts.

For $\log w$, write $w=2^k v$ with $1\le v<2$ and use $\log v=2\operatorname{atanh}((v-1)/(v+1))$. For $\arctan t$ use reciprocal reduction above one and $\pi/4-\arctan((1-t)/(1+t))$ for $1/2<t\le1$. Machin's identity for $\pi$ and $\log 2=2\operatorname{atanh}(1/3)$ use the same series. Every series argument has magnitude at most $1/2$. After $N=30$ terms of $\sum_{j=0}^{N-1}(\pm1)^j z^{2j+1}/(2j+1)$ the tail is bounded by $|z|^{2N+1}/(1-|z|^2)\le2|z|^{2N+1}$. Monotonicity gives the interval extensions for logarithms and arctangents. A contour segment or endpoint whose required signs cannot be established causes subdivision or failure, never acceptance by a tolerance.

## 5. Positive equal masses and the Adler-region poles

The following is a separate check at $M=M_0>0$. Set $x=s/M^2$, $y=t/M^2=(4-x)v$, $z=u_{\rm Mand}/M^2=(4-x)(1-v)$ for $0\le v\le1$. Write $u=M^2/(16\pi F_0^2)$ for the expansion parameter. At fixed $x$ near $2/9$ the subtracted equal-mass bubbles depend only on their dimensionless arguments. In units $M^4/(32\pi^2 F_0^4)$ the coefficients of $\log(M^2/\mu^2)$ in the invariant amplitudes (B4), (B1) and crossed (B6), respectively, are

$$
\begin{aligned}
p(x,y,z)&=-\frac{4x^2-4yz-4x+9}3-\frac{x^2-yz+2x}6-\frac19,\\
h(x,y,z)&=-\frac{41}9-\frac{81(y^2-xz-4y)+344}{18}-\frac{17}3,\\
c(x,y,z)&=\frac{-16-6x}9-\frac{20(x-3)-25+3[3(y^2+yz+z^2)+8x-9]}6.
\end{aligned}
$$

Here $c$ includes the derivative of the tadpole at equality and omits the isospin factor $\sqrt3$. Put $p_0=3p(x,y,z)+p(y,x,z)+p(z,y,x)$. Applying the partial-wave projection and the singlet row of §2.2 gives

$$
\frac{\pi\,t_{4,1}^{\rm I}}{u^2}=R(x)+Q_1(x)\log(M^2/\mu^2),\qquad
Q_1(x)=\int_0^1\frac{3p_0-h+8c}{8}\,dv
=-\frac{25}{8}x^2+\frac{17}{4}x-\frac{61}{9}.
$$

$R$ is smooth near $x_2=2/9$ for fixed LECs and scale. All three bubble arguments are separated from the cut there, uniformly in $v$. The other two partial waves have the same constant-plus-log structure. The function `log_coefficient` in [adler_certificate.py](adler_certificate.py) verifies this quadratic by exact rational quadrature, giving $Q_1(x_2)=-485/81$.

In the scaled denominator $D/u$, the continuation term has entries proportional to $u\,a_i(x)a_j(x)$ with $a_i=t_{2,i}/u$. Its first row and column vanish at $x_2$. The other two leading eigenvalues are $-1/2$ and $8/9$. Eliminating that invertible block gives a real scalar equation near $x_2$. At $x_2$ its value is $-(u/\pi)[R(x_2)+Q_1(x_2)\log(M^2/\mu^2)]<0$ for sufficiently small $M$, regardless of label. Its derivative tends uniformly to $3/2$ there as $u|\log M^2|\to0$. Hence a real root approaches $x_2$ from above. All $a_i$ are nonzero at the displaced root for sufficiently small $M$, so the external $T_2$ factors preserve the pole. This explains the failure of a uniform exclusion in the equal-mass example.

### Checking the numbers without Gauss–Legendre quadrature

Run `python3 adler_certificate.py`. This uses the same integer interval primitives as §4 and a separate transcription of the equal-mass invariant amplitudes. It takes the rounded energies as proposed centers and checks signs at both ends of each bracket, without importing the numerical solver. [adler_certificate.json](adler_certificate.json) records the intervals.

For $0\le q<4$, expand the subtracted Feynman integral $-\int_0^1\log[1-qw(1-w)]\,dw$ to get

$$
16\pi^2\bar J_{MM}(q M^2)=\sum_{n\ge1}\frac{(n!)^2 q^n}{n(2n+1)!}.
$$

Successive terms have ratio $qn/(4n+6)<q/4$. For $q=x$ or $4-x$ the code bounds the remaining sum by the next term divided by $1-q/4$. The coefficients multiplying each bubble are polynomials of degree at most two in $v$. Interpolation at $0,1/2,1$ is exact for those coefficients. For the crossed argument $(4-x)v$, integrating each term against $v^j$ divides it by $n+j+1$. For $(4-x)(1-v)$ reverse the interpolation nodes. For the direct bubble at $x$, use the moments $1/(j+1)$. Integer square roots enclose the positive subthreshold factor $\sqrt{4/x-1}$. The determinant calculation uses §3's rank-one expansion with diagonal entries $(t_2-t_4)/u$ and shifts $-2\sqrt{4/x-1}\,t_2^2/u$.

For each of the two masses and each label the determinant of $D/u$ is positive on the left endpoint and negative on the right endpoint of a bracket of half-width $10^{-10}$ MeV. Moreover, differentiating the series term-by-term gives $d(16\pi^2\bar J_{MM})/dq=\sum_{n\ge1} n c_n q^{n-1}$ with successive term ratio $q(n+1)/(4n+6)<q/4$ for all $n\ge1$, so first-order dual-number integer intervals enclose $\frac{d}{dx}\det(D/u)$ across each entire bracket and certify $\frac{d}{dx}\det(D/u)<0$ strictly on all 16 brackets ($[-0.6502,-0.6440]$ at $M_0=20$ MeV and $[-0.6654,-0.6649]$ at $M_0=5$ MeV), and moreover certify $\frac{d}{dx}\det(D/u)<0$ across the entire search interval $x\in[0.20,0.36]$ (8 subintervals of width $0.02$: $[-0.7543,-0.3317]$ at $M_0=20$ MeV and $[-0.7308,-0.3194]$ at $M_0=5$ MeV). The brackets lie strictly in $2/9<x<0.36<8/9$, where $T_2$ is invertible and $D/u$ is real-analytic. The endpoint sign change together with a strictly negative derivative across $[0.20,0.36]$ proves that each certified pole is the unique, simple zero of $\det(D/u)$ on the entire $[0.20,0.36]$ interval; as in §3, simplicity implies rank two for $D$ and hence a unique simple pole of $T_\epsilon=T_2D_\epsilon^{-1}T_2$ in every bracket. The quoted residues are separate numerical checks in [review_checks.py](review_checks.py). The brackets quantify numerical precision within the chosen IAM formulas.

## 6. Approaching a nonzero pole on the equal-mass leg

The agreement at nonzero energy has a different justification from the origin estimate. Take a small closed disk about one of the isolated roots in §3, contained in $\operatorname{Re}E>0$, $\operatorname{Im}E<0$. There $\operatorname{Im}s\le -c$ for some $c>0$. On the last leg of path A all masses are $M$ and the three entries of §2.2 of [solution.md](solution.md) suffice. The arguments of the subtracted bubbles are $q=s,(4M^2-s)v,(4M^2-s)(1-v)$, with $0\le v\le1$. Separate the mass log exactly,

$$
16\pi^2\bar J_{MM}(q)=
\log(M^2/\mu^2)-\int_0^1\log[(M^2-q w(1-w))/\mu^2]\,dw .
$$

In the crossed term with factor $v$, the modulus of the quantity inside the logarithm is at least $cvw(1-w)/\mu^2$ by its imaginary part. It has a finite upper bound uniform on the disk for bounded $M$. The absolute value of the principal log is therefore bounded by a constant plus $|\log v|+|\log w|+|\log(1-w)|$. This is integrable. Replace $v$ by $1-v$ for the other crossed term and by one for the direct term. Away from the integration endpoints the convergence of the integrands is uniform on the disk, so the integrated remainders converge uniformly there.

After taking the divided difference in (B6) the coefficients of the explicit mass log in these entries are polynomials in the invariants and $M^2$, apart from a common decay-constant factor. Their terms at $M=0$ cancel as in §3.1 of the solution. The remaining mass-log terms vanish as $O(M^2|\log(M^2/\mu^2)|)$. Both decay-constant prescriptions have a finite positive limit. Consequently $T_2,T_4$ converge uniformly on the disk, $T_2$ stays invertible for sufficiently small $M$, and $\sigma\to-1$ there. The reduced determinants are holomorphic and converge uniformly too.

Choose the disk to contain just the identified simple massless root with no boundary zero. Eventually the difference of the determinants on the boundary is smaller than the minimum modulus of the massless determinant. Rouché's theorem then gives one nearby root, converging to the identified root as the disk shrinks. This is a local endpoint argument for equal masses. Assignment to a physical starting pole over the intervening mass range still uses the numerical tracking checks. The estimate using $c>0$ does not apply to the shrinking Adler region.
