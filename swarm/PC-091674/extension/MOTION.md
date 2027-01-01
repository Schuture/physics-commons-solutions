# Unreported motion beyond the Gaussian model

**Theorem 7. Proved.** The same high moment scale controls a large class of fresh displacements of the *signal* and replacement light from the sky. The two effects have different proofs. Simply subtracting the mean of the moving signal is impossible when the object is unknown. Dividing Taylor series by the characteristic function can also create large coefficients, even for bounded motion. We give a stable construction that allows extra polynomial orders, and an exact converse that does not truncate a small probability tail in trace distance.

## 1. A law in terms of the displacement radius

Use the centered support and two geometries of [THEORY](THEORY.md). Replace $Z$ by an arbitrary independent draw from a common law $P$, and take
$$
 \Delta\le R\le m,\qquad w=R/m,\qquad
 F=w^{2l}+\sum_i\epsilon_i b_i^{2l}.
$$
The following sufficient conditions use constants independent of $m,\Delta$. All may hold with slack by constant factors in the radius, capped at $m$.

1. $\mathbb E|Z|^2\le1/8$. If $R<m$, assume $(\mathbb E|Z|^{12m})^{1/(12m)}\le C R$.
2. For the negative test image of THEORY §3, the law of $\Delta u+Z$ dominates $e^{-Cm}$ times the uniform probability on a centered box of radius $\kappa R$ (radius here means half side length).
3. For the part $|Z|>C_0 R$ only, assume the following coverage. There is a probability measure $P_*$ such that the same negative law dominates
   $$
   e^{-Cm}\int {\rm Unif}\big(z+[-\kappa R,\kappa R]^d\big)\,dP_*(z).
   $$
   Write $dP|_{\{|z|>C_0 R\}}=g\,dP_*$. Require
   $$
   \int_{|z|>C_0 L} g^2\,dP_* \le e^{Cm}(R/L)^{2l},
          \qquad R\le L\le m.                                      \tag{M1}
   $$
   If the tail part is empty, omit condition 3.

Then Theorem 1 holds with this $w$ and $F$. The camera lower bound can use $\Delta$ in place of $\Delta^2$. **Theorems 2, 3, (S1) and the two-port law (D1) also hold** with these substitutions, using polynomial modes through $12m$ for the point-probe construction. For position readout the original camera exponent with bounded effective dark ratio holds. We keep the Gaussian hypothesis in [CASCADE](CASCADE.md). All optical lower bounds allow joint measurements. The generalized upper bound needs only condition 1. Upper and lower comparisons of constants always have the precision $\doteq$ of THEORY.

### Consequences and verification of the assumptions

Suppose $P$ has density proportional to $r^{-d}\exp[-(|z|/r)^p]$, $1\le p<\infty$ fixed, with $0<r\le1$ small enough for the second moment condition. Then
$$
 R=\max(\Delta,r m^{1/p})
$$
works. So does the uniform ball of radius $r$ with $p=\infty$. The norm can be replaced by any fixed equivalent norm, adjusting constants and the small range of $r$. This includes independent Laplace coordinates. The same proof applies with density bounded above and below by fixed positive constant multiples of the specified density. Gaussian motion with the normalization of THEORY fits, using constant factors in $R$. We may include the stationary case $Z=0$.

Indeed the moment bound follows as in THEORY §1 with order $12m$. When $R=\Delta$ the negative object dominates a multiple of uniform on a box, so its convolution supplies condition 3 with $P_*=P$ and the moment bound gives (M1). A fixed positive fraction of displacements have size at most $\Delta/2$, proving condition 2. When $R>\Delta$, the exponential density itself supplies condition 2. In condition 3 take the normalized density proportional to $r^{-d}\exp[-(3/2)(|z|/r)^p]$. For $|h|\le C'R$,
$$
 |z+h|^p\le (3/2)|z|^p+C_p |h|^p,
$$
by scaling or convexity. This gives the required domination after averaging over the centers and the box. The squared-density ratio times $dP_*$ is bounded by $C r^{-d}\exp[-(|z|/r)^p/2]\,dz$. Its moment of order $2l$ is at most $(C R)^{2l}$, proving (M1). For the uniform ball there is no tail. Its convolution with the uniform part of the object has density at least $cR^{-d}$ on a smaller ball by restricting the smaller-radius draw to a fixed inner fraction. This proves condition 2 also when $r$ and $\Delta$ are close.

A fixed broad motion law proportional to $(1+|z|/r)^{-p}$ with $p>d+2$ and sufficiently small fixed $r$ gives $R=m$. Its density loses at most a factor $(1+C m/r)^p$ under shifts of size at most $C m$. This gives both dominations and (M1) with $P_*=P$. No growing-order moment is needed in this case.

With no other noise the power of $m\log(m/\Delta)$ is therefore
$$
 1+\frac{\log^+(r m^{1/p}/\Delta)}{\log(m/\Delta)}+o(1)              \tag{M2}
$$
for the exponential family including the uniform ball. The crossover scale is $r=\Delta m^{-1/p}$ inside the power, with the log qualification of THEORY (4). At fixed width, **equal rms motion**, suitably small, gives coefficients $1,3/2,2$ for a uniform ball, Gaussian and Laplace respectively. The same motion averaged over many photons with its realization known could be undone per photon. This result is about missing information on a fresh displacement.

## 2. Multiplication instead of division

We give a useful finite algebra bound. Use coefficient $\ell^2$ for ordinary multivariate polynomials of bounded total degree. If $P_0$ has degree $\le H$, constant term one, and $V$ has degree $\le J$, then
$$
 \|P_0 V\|_2\ge e^{-C_d(H+J+1)}\|V\|_2.                           \tag{M3}
$$
Here the left side keeps **all** coefficients of the product. To see it in one variable, the geometric mean on the unit circle of $|z-\alpha|$ is $\max(1,|\alpha|)$ by the series of $\log(1-z)$ and radial limiting, or by integrating $\log(2|\sin(t/2)|)$ for $|\alpha|=1$. The boundary value follows by dominated convergence using a constant plus $|\log|t||$ near the zero. Factoring a nonzero polynomial of degree $D$ thus bounds each coefficient by $2^D$ times the geometric mean. In several variables integrate the log of this inequality after extracting a nonzero coefficient polynomial in one variable, then iterate. The log is integrable for every nonzero polynomial, by this induction and the finite upper bound, since the zero set of the coefficient polynomial has measure zero by the same induction. Each coefficient is bounded by $2^{dD}$ times the geometric mean. Geometric means multiply, and the rms is coefficient $\ell^2$ by orthogonality. Apply these facts to $P_0,V$ and their product, using the constant coefficient of $P_0$ and the largest coefficient of $V$. This proves (M3), even counting coefficients by $2^{d(D+1)}$.

Assume $w<1$. Use total degrees throughout. Fix a large constant $B_1$ to control bias, chosen below, and set
$$
 L_0=\log(1/a),\quad J=m+\lfloor B_1m/L_0\rfloor,\quad
 H=\left\lceil\frac{A m}{A+\log(1/w)}\right\rceil,\quad D=J+H.
$$
Here $A\ge 1$ is a large fixed constant chosen just below. For large $m$, $J\le2m$, $D\le3m$. Put $T=t_0/\sqrt w$ with a small **fixed** $0<t_0<1$. Define the polynomial
$$
 P_D(z)=\sum_{|\gamma|\le D} M_\gamma z^\gamma,\qquad
 M_\gamma=T^{|\gamma|}\mathbb E Z^\gamma/\gamma!.
$$
Consider the rectangular map $V\mapsto [P_D V]_{\le D}$ on degrees $\le J$. The coefficient sum in degree $h$ of $P_D$ is at most $(C t_0 m\sqrt w)^h/h!$ by condition 1. If terms above $H$ are dropped, (M3) gives smallest singular value at least $e^{-C_2m}$, with $C_2$ independent of $A,B_1,t_0$. The sum above $H$ can be made at most $e^{-2C_2m}/2$ by fixing $t_0$ small. Indeed for $h>H$ the degree sum is at most
$$
 [C e t_0 (1+s/A)e^{-s/2}]^h,\qquad s=\log(1/w).
$$
Choose $A> 8C_2+12$, then $t_0$ small enough that $-\log(C e t_0)-\log(1+s/A)+s/2\ge 1+(A+s)/4$ for every $s\ge0$. Since $h(A+s)>A m$, summing proves the tail claim. Multiplication by the discarded coefficients costs at most their sum in operator norm, by the triangle inequality for shifts. The rectangular map still has smallest singular value at least $e^{-C_2m}/2$.

For a target $u^\alpha$, $s_0=|\alpha|\le m$, find a real polynomial $q$ of degree at most $D$ such that
$$
 \partial^\gamma\left[\mathbb E q(x+Z)\right]_{x=0}
       ={\bf1}_{\gamma=\alpha}\alpha!\Delta^{-s_0},\qquad
        |\gamma|\le J.                                            \tag{M4}
$$
In coordinates $d_\nu=T^{-|\nu|}\partial^\nu q(0)$, after dividing each row by $T^{|\gamma|}$, this system is exactly the transpose of the rectangular map. Its minimum-norm solution obeys
$$
 \|d\|_2\le e^{Cm}a^{-s_0}T^{-s_0}.
$$
A coefficient $q_\nu=[x^\nu]q$ of degree $i$ thus satisfies
$$
 m^i |q_\nu|\le e^{Cm}a^{-m} w^{(m-i)/2},                         \tag{M5}
$$
since $m^i/\nu!\le e^{dm}$, $a\le w$ and $t_0^{\pm D}\le e^{Cm}$. We will use the stronger form
$$
 m^i|q_\nu|\le e^{C_3m} a^{-m}
            w^{(l-\lfloor i/2\rfloor)_+}.                        \tag{M6}
$$
For $w\ge m^{-2}$ a half power costs at most $m$. For $i>m$ the extra growth in (M5) is bounded because
$$
 (D-m)\log(1/w)\le (B_1+A)m+2\log m.
$$
For $w<m^{-2}$ instead solve the square system through order $J$ with higher $d$ set to zero. Its strictly triangular part has norm at most $\exp(C t_0 m\sqrt w)-1\le C' t_0 m\sqrt w\le1/2$, by a further decrease of $t_0$. The solution vanishes above degree $s_0$, and below it gains an extra factor $C''m\sqrt w$ by the Neumann series, enough for the half power. At degree $s_0$ use $m^{s_0}|q_\alpha|\le a^{-s_0}$ and $m-s_0\ge l-\lfloor s_0/2\rfloor$. This proves (M6).

**Bias bookkeeping.** In (M6) $C_3$ may depend on $B_1$. For the norm without the power we will use the finer bound
$$
 \max_\nu m^i|q_\nu|
 \le e^{C_4m}a^{-m} \exp[(J-m)L_0/2],                            \tag{M7}
$$
with $C_4$ independent of $B_1$. This follows by bounding $H\log(1/w)\le A m+2\log m$ when $w\ge m^{-2}$ and using the triangular solution otherwise. This separation allows arbitrarily small uniform bias after coefficient conversion.

## 3. Synthesis and exact correction

For each $x^\nu$ of degree $i\le D$, use the two balanced dual vectors of THEORY (5), **without** dividing by $\Delta$, in pupil degree $12m$ instead of $2m$. Denote the resulting Hermitian matrix by $O_\nu$. Its Hilbert–Schmidt norm is at most $e^{Cm}m^i$ since the two factorials cost at most $(3m)^i$. Its rows and columns vanish below degree $\lfloor i/2\rfloor$ in the orthogonal polynomial basis. The point response $\phi_\nu(x)=\langle e_x,O_\nu e_x\rangle$ agrees with $x^\nu$ in Taylor coefficients through degree $12m$. Put $K_0=\sum_\nu q_\nu O_\nu$. Its Hilbert–Schmidt norm obeys (M7) with a larger independent constant. Its entries have the bound
$$
 |(K_0)_{IJ'}|\le e^{Cm} a^{-m}
            w^{(l-\min(|I|,|J'|))_+} .                           \tag{M8}
$$
This is precisely the suppression needed in the angular or modal basis.

The initial fit of derivatives can be corrected **exactly**. For each $|\gamma|\le J$ the error in (M4) on using $\phi_{K_0}$ in place of $q$ is bounded by
$$
 e^{Cm}\max_\nu m^{|\nu|}|q_\nu|\cdot w^{12m-J}.                  \tag{M9}
$$
Indeed, for $\partial^\gamma\phi_\nu$ expand on the line from $0$ to $Z$ through order $12m-|\gamma|-1$. The polynomial contribution is exact to that order. The remainder has bound
$$
 \|O_\nu\|_{\rm HS}2^{12m}|Z|^{12m-|\gamma|}/(12m-|\gamma|)!
$$
by differentiating the plane-wave projector under the integral. Use condition 1. This proof only controls the derivative error relative to the large matrix norm. It need not be small absolutely.

Write $M$ for multiplication on kernels by $\mathbb E e^{i Z\cdot(t-s)}$ with the sign appropriate to the observable (conjugating $K$ by the point shift in its mean). Let $\mathcal P$ project both indices through $12m$. Then $\operatorname{Re} M\ge1-2\mathbb E|Z|^2\ge3/4$ pointwise. Compressed multiplication $\mathcal P M$ on that block has inverse norm $\le4/3$ and preserves Hermitian symmetry. Before multiplication, the derivative tests on the projected observable are pairings with kernels $\partial_x^\gamma |e_x\rangle\langle e_x||_{x=0}$, monomials in $-i(t-s)$ in the block. A linear combination of these has norm at least $e^{-Cm}$ times the coefficient norm by the polynomial coefficient bound on two copies of the ball (use an inscribed cube and inspect terms independent of $s$). The tests thus have a right inverse with norm at most $e^{Cm}$, also over the reals on Hermitian kernels. Apply this inverse and then the compressed multiplication inverse to correct the errors in (M9). Call the resulting observable $K$. The correction has Hilbert–Schmidt norm bounded by (M9) with a larger constant. In particular (M8) still holds by (M6) and $12m-J\ge l$. Its norm still satisfies (M7) up to $e^{Cm}$ independent of $B_1$. The jitter-averaged point mean has the prescribed Taylor coefficients exactly through degree $J$.

At $x=\Delta u$, Taylor expansion in $x$ using the projector norm derivative bound now gives mean error at most
$$
 e^{C_5m}a^{-m} e^{(J-m)L_0/2} a^{J+1}
 \le e^{(C_5-B_1/2)m}\,a^{1/2}.
$$
Here $\lfloor B_1 m/L_0\rfloor+1>B_1m/L_0$. Choose $B_1$ once large enough to dominate $C_5$, the conversion to all target polynomials, and any desired fixed exponential safety margin. The bias is uniformly negligible. The constants involving $B_1$ in the variance are fixed afterwards. In the case $w=1$ use the simpler compressed solve (6) of THEORY with the present $M$, since (M8) requires no suppression then.

The proof of (S8) in [SORTING](SORTING.md) now applies with degrees through $12m$ using condition 1. For a component with radius $b'\ge w$ the diagonal root probabilities are bounded by $e^{Cm}(b')^{\min(j,l)}$. Combining with (M8) by the triangle inequality as after (S8) gives rms at most $e^{Cm}a^{-m}(b')^l$. Use $b'=w$ on the signal and $\max(w,b_i)$ on each sky. This proves the Q upper bound by THEORY §2. The modal error and detector upper bounds follow from exactly the same norm and entry estimates in SORTING, now using (M8) in place of (S7), $p=l$, $B_s=e^{Cm}a^{-m}$. For the finite calibration witness (K4), replace its right side by $\mathcal P(M K)$ with the new block size. The new inverse still exists since $2\sqrt{2/64}<3/4$, and the projected mean error beyond the block is at most $e^{Cm}a^{12m+1-m}$ by the norm bound. The two weight sums in (K3) are unchanged. Its bias bound is replaced by the arbitrarily small exponential error just proved, which enters additively after (K6). The interpolation bias (K5) itself has no change.

For the camera, (C1)'s upper proof divides by the motion characteristic function on the unit ball, bounded away from zero by condition 1. For its lower bound even an ideal clean camera can simulate the noisy camera by adding shifts, mixing in sky and applying readout. Use (C1) with zero jitter and account for efficiency before the simulation.

## 4. Converse including the tails

Here is a variant of the box calculation in THEORY §4. For any $R\le L\le m$, suppose part of the contrast uses just the subprobability $|Z|\le C_0 L$. If the negative state dominates a box of radius $\kappa L$ with mass $\pi e^{-Cm}$, this part factors as in (8) with
$$
 z\le e^{Cm}a^{2m}(m/L)^{2l}/\pi .                               \tag{M10}
$$
Put $r=\kappa L$ in (11)–(13). Since now $\Delta+|Z|\le(1+C_0)L$, (13) becomes $C_\kappa^{i+j}(\Delta/L)^m$. With $i\le j$, $j\ge k$ the bound times (11) is
$$
 C_6^j(\Delta/L)^m (L/j)^j .
$$
This is summable with the desired factor $(L/m)^k e^{Cm}$ for **every** $L\le m$. In detail split at $j=2(C_6+1)m$. Below that cutoff bound $(m/j)^j\le2^j$ and $(L/m)^j\le(L/m)^k$. Above it sum $(C_6m/j)^j\le2^{-j}$ after extracting the same factor. Polynomial multiplicities are harmless. This verifies (M10) over the full range including radii of order $m$. Absolute convergence before cancellation holds because the shifts are bounded on this part.

For the remaining contrast, freeze $z$ and apply this calculation **with no motion** through the box of radius $\kappa R$, then translate all columns by $U_z e_x=e_{x+z}$. Condition 3 supplies the corresponding columns in a decomposition of the negative state with auxiliary variable of law $P_*$. Multiply the perturbation columns by $g(z){\bf1}_{|z|>C_0 L}$ and include the constant factors for the signal and box weight. More explicitly, use an integral kernel from $L^2(P_*)$ for each column. Products of column maps are then integrals of their outer products and their squared Hilbert–Schmidt norms integrate by Parseval. Thus the cost of the remaining contrast is at most
$$
 e^{Cm}a^{2m}(m/R)^{2l}\int_{|z|>C_0 L}g^2dP_*
 \le e^{Cm}a^{2m}(m/L)^{2l}.
$$
Using half the dominated weight for each of these two decompositions ensures their sum is dominated by the same negative state. Append a square root of the remainder and zeros to the perturbation. There is **no** tail error in (8). Take $L=R$ and the signal weight, or $L=R_i\ge R$ and the sky weight $\epsilon_i$. This proves all the terms of $F$.

For (S3) only $b=m^{-\gamma}\ge w$ needs consideration. Put $L=mb$. Apply the channel to the tail factorization above. A common random unitary can be included in the auxiliary variable on both sets of columns, preserving their squared norms. For the bounded part before the channel, (S5) holds with
$$
 C_7^N a^m (L/N)^{N-m}\qquad(N\ge m)
$$
as bound, by the power series of the translated kernel, $\Delta\le L$, $|Z|\le C_0 L$ and moment matching in $u$. In the analogue of (S6), put $N=m+h$. The extra factor after dividing by $m^{\gamma l}$ satisfies
$$
 \frac{N^{\gamma\lfloor N/2\rfloor}}{m^{\gamma l}}
       (L/N)^h
 \le (N/m)^{\gamma l} N^{\gamma/2}
      [m^{-\gamma/2}(m/N)^{1-\gamma/2}]^h .
$$
As $(N/m)^{\gamma l}\le e^{h/2}$ and $1-\gamma/2\ge1/2$, the sum even with $C_8^N$ and polynomial multiplicities is bounded by $e^{Cm}$, splitting at a sufficiently large constant times $m$ as above. This proves (S6) for the bounded contrast. Its trace norm is at most $e^{Cm}a^m$ by (D2)'s projector estimate before measurement, since the displacement subprobability is common. The bright-mode population of the full negative state stays bounded below by condition 1 using the event $|Z|\le1/2$. Complete the proof by (S4), again splitting the two available lower bounds on the negative state in half. This proves the converse for Theorem 2, hence also the worst case (S1). The detector lower bounds require only (D2) and the optical result. This finishes Theorem 7.

