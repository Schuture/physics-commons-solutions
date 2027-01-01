# The actual transition in one dimension

**Proved.** This sharpens the leading log law. It identifies the scale at which even a constant-factor guarantee on exposure is lost, gives a finite convex characterization through the whole transition, and evaluates the large-noise side down to every inverse polynomial. It treats the 1D rectangular pupil with no other blur or sky, fixed total tolerance as in THEORY and a calibrated error law.

All notation in [SHARP_TOOLS.md](SHARP_TOOLS.md) is used below. In particular $s_j=(\Delta/4)^j/j!$, $S=(\Delta/2)^m/m!$, $l=\lfloor m/2\rfloor$, $k=\lceil m/2\rceil$ and $A=1/s_k$. Constants in $\asymp$ are independent of $m,\Delta$ and the noise level. The characterization is up to constant factors in the **counts**. There is no allowance for $\exp(O(m))$ in this file.

## 1. The common cost function

Let $\Pi$ project on pupil Legendre degrees $0,\ldots,6m$ and $J$ reflect the pupil. For $z\ge0$ define
$$
 \begin{split}
 T_m(z)=\min_{K=K^*=\Pi K\Pi}\quad&
     \max\{\,r(K),\sqrt z\|K\|_{\rm op}\,\},\qquad
     r(K)=\sup_{|u|\le1}\|K e_{\Delta u}\|,\\
 {\rm subject\ to}\quad&
     J K J=(-1)^mK,\quad
     \operatorname{tr} K D_j=\delta_{jm},\quad 1\le j\le m .
 \end{split}                                                     \tag{S5.1}
$$
$T_m(z)$ here is a cost, distinct from the Chebyshev polynomial of an object coordinate. Recall $D_j$ is the image of the signed density $C_j\,d\nu$ from SHARP_TOOLS, so every entry in this convex program is known. The constant response is free. The constraints are feasible by (L5), with a parity projection by averaging if necessary. $r$ is a norm in this finite space by the invertible leading Fourier matrix in §2 of SHARP_TOOLS, hence the minimum exists.

One can use a finite conic program: replace $r$ by its maximum on a uniform grid of mesh at most $m^{-3}$ to change $T_m$ by a factor $1+O(1/m)$. Indeed $\|K\|\lesssim r(K)/s_{6m}$ by applying the inverse leading Fourier block to $K B$, whose Hilbert–Schmidt norm is at most $r(K)$. Approximate $K e_{\Delta u}$ by its Taylor polynomial of degree $20m$. Its uniform error is at most $C r(K)\Delta^{20m+1}/[(20m+1)!\,s_{6m}]=o(r(K)/m)$. Apply the interval derivative estimate (R2) in [REGISTRATION.md](REGISTRATION.md) to scalar projections of the vector polynomial. Its derivative norm is at most $C m^2 r(K)$, proving the grid assertion. The entries, including the grid inputs, can be evaluated by the exponential series with the Taylor remainder. The supremum form (S5.1) is used in the proof.

### Theorem 5

For each row below, the indicated photon cost obeys
$$
                         \eta n \asymp_\tau T_m(z)^2.             \tag{S5.2}
$$

| Observation | Definition of $z$ | Optimization |
|---|---|---|
| Independent random unitaries, $\mathbb E\|U-I\|_{\rm op}^2\le z\le1/64$ | Mean squared amplitude tolerance | Worst channel, known to the receiver, all joint measurements |
| Replacement $(1-z)\rho_\mu+z B$, $0\le z\le1/4$ | Probability of arbitrary known optical state $B$ | Worst $B$, all joint measurements |
| Poisson exposures P of [DETECTION](DETECTION.md), no optical noise | Dark rate per live port divided by detected flux, $z=d_0/\eta$ | Best one-photon POVMs, any adaptive schedule allowed there |

Here $\eta$ is the independent detector efficiency. In the first two rows the input may be fixed-count with erasures or Poisson with known mean. The first result also holds for the almost-sure tolerance $\|U-I\|^2\le z$. The adversarial laws may depend on $m,\Delta,z$, but **never** on which test image was chosen. A specific, favorable channel can be much easier. The classical dark-count result does not allow a joint quantum memory before the noisy detector.

For all $z\ge0$ we have
$$
 A+\frac{\sqrt z}{\sqrt m S}\ \lesssim\ T_m(z)\
             \lesssim\ A+\frac{\sqrt{mz}}{S} .                   \tag{S5.3}
$$
The transition and its far side have the following explicit forms:
$$
 \begin{aligned}
 T_m(z)^2 &\asymp A^2(1+z/s_l^2)
                 &&(0\le z\le (m/\Delta)^2 s_l^2),\\
 T_m(z)^2 &\asymp_b z/(m S^2)
                 &&(z\ge m^{-b},\ b>0\text{ fixed}).
 \end{aligned}                                                   \tag{S5.4}
$$
Equivalently, up to multiplicative constants in the **noise power**, the first departure from ideal cost occurs at
$$
 \boxed{\displaystyle z_*=\frac{(\Delta/4)^{2l}}{(l!)^2}.}
$$
The count relative to the ideal stays bounded along a sequence **if and only if** $z/s_l^2$ stays bounded, and diverges **if and only if** that quotient diverges. This follows by the first line and monotonicity of (S5.1). This is a stronger criterion than retaining the leading exponent, which only requires $\log^+(z/s_l^2)=o(m\log(m/\Delta))$. [CUTOFF](CUTOFF.md) and [BAND](BAND.md) evaluate (S5.1) between these explicit regions too. The closed bounds (S5.3) alone lose at most $O(\log m)$ in the log counts there.

### Proof of the elementary bounds

For any feasible $K$, $\operatorname{tr}K D_H=1$ on each of the two contrasts (L6), (L9). Apply their estimates. Writing $t$ for the objective value and interpreting the bound by continuity at zero gives
$$
 t\gtrsim A,\quad t\gtrsim\frac{\sqrt z}{\sqrt m S},\quad
 t\gtrsim A\min\{\sqrt z/s_l,\ m/\Delta\}.
$$
The upper bound of (L5) gives $t\lesssim A+\sqrt z/(s_k s_l)$ for a specific feasible observable. These are (S5.3) and the first line of (S5.4).

## 2. Why one functional suffices for the whole vector

First include the leading input moments $1,\ldots,m-1$ using (L5) with $n=m-1$. The weighted sum of the two per-setting costs, with weights 1 and $\sqrt z$ respectively, is at most
$$
 C\{s_{\lceil(m-1)/2\rceil}^{-1}+\sqrt{zm}/S_{m-1}\}\lesssim T_m(z),
$$
since $m S_m/S_{m-1}=\Delta/2$. This includes their contributions to the last Legendre coefficient. The Euclidean bias is $O(\Delta/m)$.

For $z\le s_l^2$ just use (L5) through $m$ instead. For $z>s_l^2$ use an optimizer in (S5.1) to estimate the last $C_m$ coordinate, subtracting the known constant $\operatorname{tr}K\rho_\nu$. Its norm is at most $C/(s_k s_l)\lesssim\sqrt m/S$ by (S5.3). The uniform tail bias in (L10) is therefore $O(\Delta/m+m S_{m+2}/S)=o(1)$. The $C_m$ column of the conversion matrix has bounded length. The expansions used here are uniform in $u$, so the argument applies to arbitrary probability densities.

For the first row of the theorem use polar compensation and the inverse adjoint of SORTING §1 on each observable. Its rms is bounded by $C(r(K)+\sqrt z\|K\|)$, and the same bound holds for a noisy replacement with known mean subtraction after division by the signal fraction. Randomized allocation as in SHARP_TOOLS §3 now suffices, with $\eta$ charged by inverse weighting. A Poisson sum divided by the mean budget has the same raw second moment bound on its variance.

In the detector row a separate dark process at **each** eigenvalue would charge a Hilbert–Schmidt cost. Coarsen the spectral measurement stochastically as follows. For $M=\|K\|>0$, use levels $0,\pm M,\pm M/2,\pm M/4,\ldots$ down to the last nonzero eigenvalue magnitude or the first level just below it. Replace each eigenvalue by one of the neighboring levels of the same sign at random, preserving its mean. Zero stays zero. This is a finite POVM that routes each input eigenmode with a classical split *before* the dark counts. The conditional second moment is at most four times the square of the eigenvalue and the sum of squared levels is at most $8M^2/3$. Subtract known dark means and divide the weighted counts by the detected exposure. The variance times detected exposure is at most $4r(K)^2+(8/3)z M^2$. Zero observables can be omitted. This proves all upper bounds in (S5.2).

## 3. A dual witness and positivity

First take $0\le z\le1$. Denote $T=T_m(z)$. The finite-dimensional norm in (S5.1) is the support function of the convex hull of
$$
 \tfrac12(|v\rangle\langle\Pi e_{\Delta u}|+
          |\Pi e_{\Delta u}\rangle\langle v|),\quad
  \|v\|\le1,\ v=\Pi v,\quad -1\le u\le1 ,
 \quad\text{and}\quad \sqrt z\,\{Z=Z^*:\|Z\|_1\le1\}
$$
on this finite space. The dual unit ball is this hull by separation. On the parity subspace project these generators using $(M+(-1)^m JMJ)/2$. This projection is an average of allowed signed generators (the angle domain is symmetric) and is contractive in trace norm.

There exists a real polynomial $H=C_m+\sum_{1\le j<m}h_j C_j$ of the same parity with
$$
 \Pi D_H\Pi=\sum_i \frac{a_i}{2}\big(|v_i\rangle\langle\Pi e_{\Delta u_i}|+
           |\Pi e_{\Delta u_i}\rangle\langle v_i|\big)+Z,\qquad
 a_i\ge0,\quad \sum_i a_i\le1/T,\quad\|Z\|_1\le\sqrt z/T.         \tag{S5.5}
$$
Indeed, on the subspace annihilating the lower constraints the norm of the linear functional $\operatorname{tr}K D_m$ is $1/T$ by homogeneity. Extend it preserving its norm by finite-dimensional Hahn–Banach. The extension differs by a linear combination of the lower constraints, and parity projection gives exactly this equality of matrices. Compactness of the generating sets in finite dimension gives a finite convex combination. In particular the **full** contrast $D_H$ pairs with any compressed parity-matched observable $O$ at most as $|\operatorname{tr}O D_H|\le(r(O)+\sqrt z\|O\|)/T$.

We need the coefficient sum of this dual vector to be small enough to make actual positive image alternatives. Apply the inverse construction (L4)–(L5) only through $m-2$, on the parity of $m$, to this signed input. There is no mass term, $\int C_j H\,d\nu=h_j$ and the sole higher coordinate is 1 at $m$. Thus by (L5) and its tail estimate
$$
 \sum_{1\le j<m}|h_j|
 \lesssim\frac{\Delta}{m}
       +\frac1T\left(s_{k-1}^{-1}+\frac{\sqrt{zm}}{S_{m-2}}\right)
 \lesssim\frac{\Delta}{m}
$$
using (S5.3) and $mS/S_{m-2}=O(\Delta^2/m)$. This step uses the two-degree separation from the top. Consequently $\|H\|_\infty\le\sqrt2+o(1)$, $\int L_m H\,d\nu\ge1-o(1)$.

Let $P_0$ be the probability on $u_i$ proportional to $a_i$ (arbitrary if all are zero). Set
$$
 \mu_\pm=\tfrac14 P_0+\tfrac34(1\pm H/2)\nu .
$$
They are positive probabilities with target separation $>0.7$ for large $m$. Atoms are allowed in the proof by approximating with densities as in FINITE_CAMERA, also for adaptive one-photon schedules by coupling the Poisson stream and for joint measurements by trace-norm continuity of translations and telescoping.

Replace the projected vectors on the right of (S5.5) by full pupil vectors, writing the first sum as $D_0'$ in this step only. Then
$$
 D_H=D_0'+Z+E_0,\qquad
 \|E_0\|_1\lesssim \Delta^{6m+1}/(6m+1)!=o(T^{-2}).
$$
Indeed the point vector projection error is bounded by that Taylor remainder and only bounded total coefficients multiply it. The last estimate follows from $T\lesssim\sqrt m/S$ for $z\le1$. The first sum has a factorization (8) of THEORY through the common component $\rho(P_0)$ with squared cost $O(T^{-2})$. Use columns $\sqrt{a_i/\sum a}\,e_{\Delta u_i}$ and corresponding columns $\sqrt{a_i\sum a}\,v_i/2$ for $V,Y$. All fixed positive mixture constants, including the factor $3/4$ in the contrast, only change absolute factors in this proof.

### Two useful rules for this factorization

If a state dominates $VV^*$, use that factor by appending the square root of the remainder and zero columns in $Y$. Several factors can be used together by taking a fixed fraction of each and compensating in $Y$. A common quantum channel with Kraus operators $A_j$ transports this representation by adjoining all columns of $A_jV,A_jY$. The squared cost is unchanged since $\sum A_j^*A_j=I$. Only finite mixtures, countable mixtures or direct erasure channels are needed for this lower bound. A remainder $E_0$ of trace norm $o(T^{-2})$ does not change the test at $O(T^2)$ detected copies. Indeed, in (8) put $W=V+Y$. Then $WW^*$ is within trace norm $O(T^{-2})$ of $R_+$ and $\|W-V\|_{\rm HS}=O(1/T)$. Normalizing $W$ changes these bounds by at most constant factors. Telescoping and the purified tensor distance as in (9) give TV at most $C(n/T^2+\sqrt n/T)$ without losses. For erasures condition on the detected count and average using Jensen. The same proof works for a Poisson stream.

## 4. Paying for the trace-norm part

For $Z=0$ use the common-component argument alone. Otherwise write $M=|Z|/\|Z\|_1$ and $\operatorname{sgn}(Z)$ for the Hermitian partial sign. For the replacement row choose $B=M$. Since $zM$ is present, the factor $\sqrt z\, M^{1/2}$ with companion $(\|Z\|_1/(2\sqrt z))\operatorname{sgn}(Z) M^{1/2}$ realizes $Z$ with squared cost at most $1/(4T^2)$. This proves the lower bound against joint measurements for that row.

For the random-unitary row put $P=|0\rangle\langle0|$ for the constant pupil mode, $Q=I-P$, and
$$
 \Gamma=\tfrac12(P+QMQ)+\tfrac12\operatorname{tr}(P M)P .
$$
This has trace one, bright weight at least $1/2$ and $\Gamma\ge M/4$, since $M\le2(PMP+QMQ)$ by Cauchy–Schwarz. Use the phase-randomized two-mode rotations of (S4) in SORTING in an eigenbasis of $\Gamma$ containing the bright mode, with probabilities its eigenvalues and $t=z/2$. No polynomial-basis constraint is imposed in (S5.2). Each realized rotation is in the tolerance almost surely. The negative output dominates $c_1 z\Gamma$ by the positive diagonal contribution after (S4). Also $\mathcal E(\Gamma)\le C\Gamma$ directly from (S4): each nonzero-index eigenvalue increases by at most $t$ times itself and the bright weight was at least $1/2$. Hence $\mathcal E(M)\le C'\Gamma$. Transport the factorization of $Z$ through $zM$ by this channel. A constant rescaling makes its state part dominated by the negative output. Transport the common-component factorization as well. The rules of §3 complete this converse. The adversarial device depends on the specified coefficient problem, but the *same* channel is used on both positive images.

For detector P let $p_-$ denote the probabilities of a POVM before dark counts. A difference from a term $VY^*+YV^*$ with $VV^*\le R_-$ has
$$
 \sum_i (\delta p_i)^2/p_{-,i}\le 4\|Y\|_{\rm HS}^2
$$
by Cauchy–Schwarz on every effect followed by summation. For $Z$ instead use $\sum_i|\delta p_i|\le\|Z\|_1$. Thus the sum of squared differences from those two terms divided by $p_{-,i}+z$ is at most $C/T^2$ (skip the second term at $z=0$). For the residual $E_0$ avoid division by small $z$ by using square-root distances. If $u,v\ge0$ and $u-v=a+b$, then
$$
 (\sqrt u-\sqrt v)^2\le 4a^2/v+2|b|
$$
according as $|u-v|\le 2|a|$ or not, taking the first term as zero for $a=v=0$. Take $u=p_{+,i}+z$, $v=p_{-,i}+z$, $b$ from the residual. Its summed absolute value is $o(T^{-2})$. The affinity of independent Poisson counts is $\exp[-\sum_i(\sqrt{\lambda_i}-\sqrt{\mu_i})^2/2]$ by summing the power series. Thus one exposure of size $N$ has affinity at least $\exp(-C\eta N/T^2)$. For adaptive choices, conditional on a common history, induct backward with the remaining budget to obtain at least $\exp(-C\eta n/T^2)$ for the whole affinity (multiply by the remaining bound and sum the first-step square roots). Random choices can be included in the history. TV is bounded by the square root of one minus squared affinity by Cauchy–Schwarz. This proves the detector converse through $z=1$. At $z>1$, $T_m(z)=\sqrt z\,T_m(1)$ by (S5.1). Use (L9) directly in the same two-point family and bound the squared differences divided by $z$ by $C mS^2/z$. The large-noise upper bound below shows this gives the desired converse. In every row small enough constants times the stated counts yield TV at most $1/2$, completing the testing arguments.

## 5. Large noise and the operator norm

Here we give the second line of (S5.4). The power $1/m$ depends on using the full pupil coherence. A single balanced product has a larger operator norm.

Let $\nu$ be in the difference coordinate $z'=(s-t)/2$ for this paragraph, with $t,s$ the two pupil coordinates. In the formulas below write $x=z'$, $v=(t+s)/2$, $H=1-x^2$. Fix a real even smooth function $\varphi$ of integral one supported in $(-1/4,1/4)$. Fix integers $L>b/2+1$ and $P\ge L+14$, and use the real weight
$$
                       w(x)=x^{8}(1-x^2)^P,\qquad d_w=\deg w .
$$
For $j\ge1$ take the Hermitian operator with kernel, in normalized pupil measure,
$$
 K_j(t,s)=c_P i_{\rm imag}^{-j}\,
     x^{8}H^{P-3/2}\varphi(v/H) T_{j+d_w}(x).                     \tag{S5.6}
$$
The value at $H=0$ is immaterial. The parity of the cosine gives Hermiticity. One has
$$
 \|K_j\|_{\rm HS}\le C_P,\qquad
 \|K_j\|_{\rm op}\le C_P j^{-1/2},\qquad
 \sup_{|u|\le1}\|K_j e_{\Delta u}\|\le C_{L,P} j^{-L}.            \tag{S5.7}
$$
The first bound is immediate. For the last, at fixed $t$ put $s=t+2\cos\theta$ in the integral and use $T_{j+d_w}(\cos\theta)=\cos((j+d_w)\theta)$. On the support $|v|\le H/4\le(1-|x|)/2$, so the substitution can use $0<\theta<\pi$ with zero integrand outside the pupil. The amplitude contains $\sin^{2P-2}\theta\,\cos^8\theta\,\varphi((t+\cos\theta)/\sin^2\theta)$. Derivatives through order $h\le L$ are bounded by $C\sin^{2P-2-2h}\theta$ by the product rule and the support of $\varphi$. The factor $e^{-i\Delta u s}$ has bounded derivatives. Integrate by parts $L$ times with vanishing boundary terms.

Here are details of the operator bound. Split the two exponential phases in the cosine and the two half domains $x>0$, $x<0$. For one resulting operator, its product with its adjoint has kernel an integral in $s$ with phase $(j+d_w)\Phi$, $\Phi=\arccos x-\arccos x'$, $x'=(s-t')/2$, up to sign. On the common half domain the second derivative of $\arccos x$ has constant sign and modulus $|x|(1-x^2)^{-3/2}$. Thus with $h=|t-t'|>0$, $X=\max(|x|,|x'|)$ and $Y=\min(1-x^2,1-x'^2)$,
$$
 |\partial_s\Phi|\ge c h X,\qquad
 |\partial_s^r\Phi|\le C h Y^{-7/2},\quad r=2,3
$$
by integrating the derivative on the connecting segment (the mean of $|x|$ there is at least $X/2$). Derivatives through order 2 of the product amplitude are bounded by $C X^6 Y^{P-3/2-4}$: each differentiation can cost two inverse powers of a vanishing $H$ and one power of $|x|$. Integrate by parts twice using $1/\partial_s\Phi$. The resulting factors are bounded by a constant times
$$
 (j+d_w)^{-2} h^{-2}
    (X^{-2}+X^{-3}Y^{-7/2}+X^{-4}Y^{-7})
$$
times the amplitude derivative bound. The product is bounded for our $P$. Boundary terms vanish by the powers at zero and one and the support in $v$. Taking the trivial bound as well gives an integrable majorant $C\min(1,(jh)^{-2})$ whose row and column integrals are $O(1/j)$. Schur's inequality (or weighted Cauchy–Schwarz) proves the operator bound after a square root and summing the four pieces.

### Exact finite calibration of the means

For a signed mass-zero input, the trace pairing in (S5.6) integrates its characteristic function at $\pm2\Delta x$ against $w(x)T_{j+d_w}(x)$ in arcsine measure, times a fixed factor and row phase. In detail, $d\lambda(t)d\lambda(s)=dx\,dv/2$, the integral of the bump over $v$ is $H$, and the trace uses $e^{-2i_{\rm imag}\Delta x u}$. Choose $c_P$ and if necessary multiply each row by a unit real sign so the leading response is 1 in the following sense. Expand $w(\cos\theta)$ in cosines. Its highest frequency $d_w$ has nonzero coefficient. By multiplication by $\cos((j+d_w)\theta)$ all frequencies are $j,j+2,\ldots,j+2d_w$ with coefficients independent of $j$. In the phased $C$-coordinates at **positive** frequency, after the normalization of the first term the response is
$$
 (I+\sum_{h=1}^{d_w} c_h J_2^h)B,\qquad (J_2 x)_j=x_{j+2},      \tag{S5.8}
$$
with fixed real coefficients $c_h$. Here $B$ is the two-arcsine Fourier matrix of SHARP_TOOLS §5 at $2\Delta$, with row phases chosen to make it real. Equivalently use the negative sign Fourier matrix with phases $i_{\rm imag}^{-j}$ to avoid changing signs, and take $c_P=4\sqrt2/(\pi a_{d_w})$ for highest cosine coefficient $a_{d_w}$. The sign choice does not affect any estimate. Unknown input coordinates are $\int C_j\,d\mu$, $j>0$, with mass contribution from $\nu$ subtracted.

We need a uniform leading inverse in scaled coordinates for any fixed finite coefficients in (S5.8). Put $D=\operatorname{diag}(\sqrt{S_j})$ and $W=D^{-1}J_2D$ on positive indices. Its nonzero entries are $O(\Delta/(j+1))$, so $\|W^h\|\le C^h/h!$ also on every leading section. The factor $I+\sum c_h W^h$ and its inverse are bounded on these sections. Indeed the inverse scalar power series at zero has coefficients at most exponential in degree (use a small circle where the denominator is nonzero), and substitution converges by the factorial bound. For $E'=(I+\sum c_h W^h)E$, the compression to $1,\ldots,m$ differs from the product of compressions by $O_P(1/m)$: only finitely many rows can cross the boundary and each crossing has a factor $O(1/m)$. By the inverse bound in SHARP_TOOLS §2 the scaled leading matrix and inverse are uniformly bounded.

The resulting matrix in physical coordinates is $D E' D$. Therefore the last row of the inverse leading block has entries at most
$$
                       C S^{-1}\sqrt{S_m/S_j}.
$$
For each fixed $L$, summing $\sqrt{S_m/S_j}\,j^{-L}$ gives $O(m^{-L})$ by geometric decay and $m/j\le m-j+1$. Applying this row to the first $m$ operators gives a feasible observable for (S5.1) apart from the projection, with $r(K)\lesssim m^{-L}/S$, $\|K\|\lesssim m^{-1/2}/S$. For $z\ge m^{-b}$ this proves the desired upper bound once compressed.

To compress to $\Pi$, use $\Pi K\Pi$. The norm bound is preserved and $r$ increases by at most $\|K\|\Delta^{6m+1}/(6m+1)!$ by point projection. The constraints change by at most $C\|K\|\Delta^{6m+1}/(6m+1)!$ each. Restore them exactly with the compressed balanced duals from (L5) on $1,\ldots,m$ (subtract the linear combination for the errors in the $C_i$ coordinates). The sum of their costs is at most $C(A+\sqrt{mz}/S)$ by the proof of (L5), which used absolute weights. This correction is negligible relative to $\sqrt{z/m}/S$ by the factorial remainder uniformly, including for $z\ge1$. The matching lower bound is (S5.3). This finishes (S5.4).
