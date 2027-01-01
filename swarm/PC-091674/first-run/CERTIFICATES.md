# Finite photon budgets

**Computer-assisted, exact inequalities.** These examples use the same experiment and loss as [NOTES.md](NOTES.md), including the entire nuisance tail. The scripts use only integers and rational numbers. They provide actual sufficient and necessary counts, separately from the asymptotic comparison scales in (1). They need no unknown constants from those scales.

The sufficient quantum counts in this appendix are for separate settings. [Appendix I §5](PORTS.md) gives smaller sufficient counts with shared outputs and an independent check. The lower bounds here apply to all joint receivers.

For $\Delta=1/4$ and $\tau=1/10$ the results include

| $m$ | Necessary $Q$ | Sufficient $Q$ | Necessary camera | Sufficient camera | Certified $n_D/n_Q$ at least |
|--:|--:|--:|--:|--:|--:|
| 3 | 4,170,828 | 15,126,841 | 19,090,154 | 187,288,049 | 1.26 |
| 4 | 16,684,974 | 123,947,206 | 16,799,157,733 | 159,109,794,208 | 135 |
| 5 | 9,196,220,445 | 32,134,766,251 | 31,720,567,065,894 | 272,087,087,268,725 | 987 |
| 6 | 36,623,804,364 | 265,999,325,881 | 72,687,674,609,152,587 | 641,874,186,931,639,961 | 273,262 |

The last column divides the camera lower bound by the constructive quantum upper bound and rounds down. At $m=4$ the constructive receiver uses three pupil modes and the complement. At $m=6$ it uses four modes and the complement. All counts charge every entering photon. These are ideal-model predictions without background, finite pixels or alignment uncertainty.

### Reproduction

From the submission directory use Python 3.10 or later with assertions enabled. The following commands need no third-party dependencies.

```sh
python3 -B bounds.py 10 1/4 --through
python3 -B bounds.py 10 1/10 --through
python3 -B bounds.py 6 1/4 --full
python3 -B receiver.py 4 1/4 --full
python3 -B camera_factor.py 6 1/4
python3 -B verify.py
```

The first two outputs are stored in [quarter.csv](quarter.csv) and [tenth.csv](tenth.csv). The full option prints the exact certificates, including filter matrices or lower-bound witnesses, in JSON. Rational strings specify numerator and denominator. For very long exact integers, interpreters with a decimal conversion digit limit may need that limit raised for the full JSON display. The stand-alone camera factor script evaluates the comparison scales in (1), whose constants are unspecified. They should not be used as finite exposure guarantees. An entry of zero in a rounded-down ratio column gives no improvement over the trivial $n_D\ge n_Q$.

The final command regenerates the witnesses and checks the tables independently of the optimization. [verify.py](verify.py) uses monomial recurrences and direct integrations for all four bounds, retaining the witness choices and checked upper square roots. It also compares the analytic Gram formula with direct polynomial integrals and the residuals with rational Gram–Schmidt through degree 16 for widths $1/4,1/10,2^{-128}$. These checks supplement the proofs.

The rest of this file proves the finite inequalities implemented by these programs. The default tolerance is $1/10$. If an upper-bound calculation cannot certify bias below a smaller requested tolerance, the program raises an error. The finite certificates refer to the settings shown.

## 1. Quantum construction with exact mode specifications

**Proved algorithm.** Use ordinary $T_j$ and $P_j$ polynomials in this file. Write $h_j=\int T_j^2\,d\nu$ so $h_0=1$ and $h_j=1/2$ for positive $j$. If $j\le l$ of the same parity,
$$
 [T_j]u^l=2^{-l}\binom{l}{(l-j)/2}/h_j,
$$
and the coefficient is zero otherwise. For $P_l$ use the generating function in §1 of the main proof. Its coefficients in the $T$ basis come from summing $4^{-l}\binom{2r}r\binom{2(l-r)}{l-r}$ at index $|l-2r|$ for $r=0,\ldots,l$.

The program **receiver.py** uses the orthogonal pupil vectors $\chi_p=(-i)^pP_p$ with squared norms $1/(2p+1)$. The mode rows in the JSON give
$$
 v_j=\sum_p V_{jp}\chi_p .
$$
With pupil indices $0$ through $k=\lceil m/2\rceil$ (or an explicitly set higher last index), approximate the exponential in the pupil vector by its Taylor polynomial of degree $L$. The polynomial for $\langle\chi_p,\psi_u\rangle$ then starts with $\Delta^p2^p p!\,u^p/(2p+1)!$. To get each next term multiply by $-\Delta^2 u^2/[2(h+1)(2p+3+2h)]$ starting at $h=0$, by the moment formula of NOTES §1. Invert the matrix with rows these truncations in the $T$ basis and columns through the last index. This gives $V$ by taking its first $k+1$ rows. In particular the resulting truncated responses $F_j$ have low coordinates exactly equal to those of $T_j$.

Use the actual optical observables $O_l$ in NOTES §2 with these $v_j$. For each row $j$,
$$
 \|v_j\|^2=\sum_p V_{jp}^2/(2p+1),\qquad
 \|f_j-F_j\|_\infty\le e_j=\overline{\|v_j\|}\,\Delta^{L+1}/(L+1)! .
$$
Here $f_j=\langle v_j,\psi_u\rangle$. This bound follows by the integral Taylor remainder for the complex exponential on the imaginary axis and Cauchy–Schwarz. An overline on a positive norm denotes rational rounding upwards. The function **upper_sqrt** computes an integer square root after dyadic rescaling and checks that the result squared is at least the input. Thus $S_j=\|[T]F_j\|_1+e_j$ bounds the absolute values of both responses. The coefficient norm notation means the sum of absolute values of the indicated series.

For setting $l$, $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$, $\gamma_l=2$ except $\gamma_1=1$. The mean response differs pointwise from $Z_l=\gamma_l F_aF_b$ by at most $E_l=\gamma_l(S_a e_b+S_b e_a)$. Its second moment is at most
$$
 D_l=\begin{cases}
 \gamma_l^2\|v_a\|^2 S_a^2 & a=b,\\
 \frac{\gamma_l^2}{4}(\|v_a\|^2S_b^2+\|v_b\|^2 S_a^2)& a\ne b .
 \end{cases}
$$
Indeed $\|O_l\psi_u\|^2$ has no cross term in the second case by opposite parity. The extra output of order zero is defined deterministically as $Z_0=1$, $E_0=0$.


Read the matrix $W$ from the field P_weights, with rows indexed by $j=1,\ldots,m$ and columns by $l=0,\ldots,m$. It uses the affine reconstruction of NOTES §2 for $P_j$. The optional corrected version solves the truncated products through degree $m$. The certificate is valid for either choice. Read $\pi_l$ from probabilities for $1\le l\le m$. On choosing setting $l$ and obtaining eigenvalue $o$, output
$$
 \sqrt{2j+1}\big[W_{j0}+W_{jl}o/\pi_l\big]\quad(1\le j\le m)
$$
and average over all photons. The probabilities are normalized upper square roots of $D_l\sum_j(2j+1)W_{jl}^2$. Put
$$
 B_j=\left\|[T]\left(P_j-\sum_{l=0}^m W_{jl}Z_l\right)\right\|_1
       +\sum_{l=0}^m|W_{jl}|E_l.
$$
The summed MSE for every object is bounded by
$$
 B^2+V/n,\qquad B^2=\sum_j(2j+1)B_j^2,\qquad
 V=\sum_{l=1}^m D_l\sum_j(2j+1)W_{jl}^2/\pi_l .
$$
This follows by the bias bound and second moments of the random part of the outputs. The program verifies that the returned integer satisfies this inequality with right side at most $\tau^2$.

## 2. A lower bound allowing bias

**Proved algorithm.** Use densities $d\mu_t=(1+tH)d\nu$, with $\int H\,d\nu=0$ and $\|H\|_\infty\le B$. Take $t$ on $[-1/B,1/B]$ with density $w_B(t)=(15B/16)(1-B^2t^2)^2$. Its Fisher integral $\int (w_B')^2/w_B$ is $10B^2$, and by symmetry
$$
 \int\frac{w_B(t)}{1+t x}\,dt\le
 \int\frac{w_B(t)}{1-t^2 B^2}\,dt=\frac54\qquad(|x|\le B).
$$
Write $b=\int a_m H\,d\nu$. If $n I$ bounds the prior-averaged Fisher information of the whole experiment, its minimax risk is at least
$$
 \frac{b^2}{10B^2+n I}. \tag{V1}
$$
Indeed, integrating by parts in the joint law of parameter and data gives expectation $b$ for the product of the error of the last coefficient with the joint score. The boundary term vanishes. The likelihood score has conditional mean zero, so the joint score's second moment is bounded by the sum in the denominator. Apply Cauchy–Schwarz. This proof can first be applied to any finite partition of the estimator's outputs. Outcome probabilities are polynomials in $t$ and are positive on the interior unless identically zero, by domination by the midpoint law up to positive factors for fixed interior $t$. One may clip the estimate to the coefficient's known range without increasing risk and approximate it uniformly by simple functions. This proves (V1) even for continuous or general quantum outcomes. A necessary count is the ceiling of $(b^2/\tau^2-10B^2)/I$, with zero as a trivial lower bound.

### 2.1 A witness against joint measurements

Use $H=T_m$, $B=1$. Let $A:L^2(\nu)\to L^2(\lambda)$ have kernel $e^{-i\Delta xu}$, with $x$ here the pupil coordinate. Let $H$ also denote the multiplication operator. For any real finite-rank skew-adjoint $S$ put $D=H/2+S$,
$$
 V=A(I+tH)^{1/2},\qquad W=A D(I+tH)^{-1/2}.
$$
At an interior $t$, $VV^\dagger=\rho_t$, $WV^\dagger+VW^\dagger=\dot\rho_t$, and $\operatorname{tr}V^\dagger W=0$. For the last identity, cyclicity gives $\operatorname{tr}(A^\dagger A D)$. The term with $H$ vanishes since $\int H\,d\nu=0$ and the point states have unit norm. The term with $S$ vanishes since $A^\dagger A$ has a real symmetric sinc kernel.

For any outcome effect $M$ the squared derivative of its probability is bounded by $4\,\Pr(M)\operatorname{tr}(W^\dagger M W)$ by Cauchy–Schwarz. For $n$ copies replace $V$ by its tensor power and $W$ by the sum of tensors with one $V$ replaced by $W$. Its squared Hilbert–Schmidt norm is $n\|W\|_{\rm HS}^2$ by orthogonality. Summing over outcomes gives a Fisher bound for any joint receiver. Averaging over the prior and using the resolvent bound above on the right of $AD$ yields
$$
 I=5\|AD\|_{\rm HS}^2
$$
as a valid per-photon bound in (V1), as is any upper estimate of this expression.


The routine **quantum_lower** uses the following rational witness. Take the Taylor truncation $A_L$ and write its kernel as $\sum_{i=0}^L c_i(x) T_i(u)$. Its coefficient Gram matrix $G_{ij}=\langle c_i,c_j\rangle_\lambda$ is rational. The Gram for powers $(-ix)^l$ has entries zero for opposite parities and $(-1)^{|l-r|/2}/(1+l+r)$ otherwise. Put
$$
 R_{ij}=\langle T_i,H T_j\rangle_\nu,\qquad F_{ij}=\langle T_i,D T_j\rangle_\nu.
$$
The product formula gives $R_{ij}=h_m(\mathbf 1_{i+j=m}+\mathbf 1_{|i-j|=m})/2$. We require $F+F^\mathsf{T}=R$. For $i,j\le L$ use the field bilinear in the JSON. For $i\le L<j$ set $F_{ij}=0$ and $F_{ji}=R_{ji}$. For both $>L$ use $F_{ij}=R_{ij}/2$. Only indices through $L+m$ contribute to $F-R/2$. This defines a valid finite-rank correction with
$$
 \|S\|_{\rm HS}^2=\sum_{i,j}\frac{|F_{ij}-R_{ij}/2|^2}{h_i h_j},
 \qquad \|A_LD\|_{\rm HS}^2
 =\sum_{j=0}^L\frac{1}{h_j}\sum_{i,a=0}^L F_{ij}G_{ia}F_{aj}.
$$
The second equality follows by applying $A_LD$ to each $T_j/\sqrt{h_j}$. The small skew block is chosen by minimizing the second expression with rational elimination on its normal equations. Only validity of $F+F^\mathsf T=R$ is required for a certificate. The norm used in (V1) is bounded by
$$
 \|AD\|_{\rm HS}
 \le \overline{\|A_LD\|_{\rm HS}}+
 \frac{\Delta^{L+1}}{(L+1)!}\left(\frac12+\overline{\|S\|_{\rm HS}}\right).
$$
This accounts for all pupil modes and all orders of the optical kernel.

## 3. Exact integrals for the camera

For a function $H$ on the frequency interval use $\mathcal P H$ and $g_H$ from NOTES §4. Put
$$
 G(H)=\int_{-1}^1 |g_H|^2,\quad A(H)=\int_{-1}^1 |g_H'|^2,\quad
 F(H)=\int_0^1 |g_H'(z)+g_H'(z-1)|^2\,dz .
$$
These letters are local to this section. For $w_s(x)=x^2/(\sin^2 x+s^2)$, Eq. (14) and Plancherel give
$$
 \begin{aligned}
 \pi\|\mathcal P H\|_2^2&=G(H),\\
 \pi\|\mathcal P H\|_{w_s}^2&=c_0(s)A(H)+c_1(s)F(H),\\
 c_0(s)&=\frac12(1-s/\sqrt{1+s^2}),\qquad
 c_1(s)=\frac{1+2s^2}{4s\sqrt{1+s^2}}-\frac12 .
 \end{aligned} \tag{V2}
$$
The formula also covers $H(0)\ne0$. For monomials $z^i,z^j$ all three forms are orthogonal at opposite parity. For equal parity, with $d=i+j$,
$$
 G_{ij}=\frac{4}{(d+1)(d+2)(d+3)},\quad
 A_{ij}=\frac{4ij}{d(d^2-1)},\quad
 F_{ij}=A_{ij}-2(-1)^j\frac{ij-i-j-1}{(d+1)\binom{d}{i}}
$$
where the last two formulas are for $i,j\ge1$. If either is zero take $A_{ij}=2\mathbf 1_{i=j=0}$ and $F_{ij}=0$. Indeed, write $f_i(z)=z^i(1-z)$ on $[0,1]$. Integrate polynomial products for $G$ and $A$. For $F$ the folded derivative is $f_i'(z)-(-1)^i f_i'(1-z)$. Integrating the cross term uses $\int_0^1 z^p(1-z)^q\,dz=p!q!/(p+q+1)!$. This is implemented in **camera_factor.py** and **metric** in **bounds.py**. To evaluate $r_m^2$ one can eliminate lower monomials of the same parity from $A+\Delta^{-1}F$ and multiply the last pivot by $2^{2m-1}$, the squared leading coefficient of $C_m$. This works because all $b_j$ vanish at zero and span precisely those polynomials with zero constant term.

For truncation degree $L$ define
$$
 H_j(z)=\sum_{l=0}^L [T_j]u^l\,\frac{(2i\Delta z)^l}{l!},\qquad
 p_j^L=\mathcal P H_j .
$$
The program stores real polynomial coefficients after factoring out $i^j$. **metric** includes the corresponding phase when taking inner products. Put $e=(2\Delta)^{L+1}/(L+1)!$. For any probability law, $H_\mu(z)=\int e^{2i\Delta zu}\,d\mu$ has expansion $\sum_{j=0}^L t_j H_j$ with remainder $R$, $t_j=\int T_j\,d\mu$. Then $|R|\le e$ and $|R'|\le (L+1)e$ by the differentiated Taylor expansion. Thus
$$
 \sqrt{G(R)}\le e\sqrt2,\qquad
 \sqrt{c_0 A(R)+c_1 F(R)}\le (L+2)e\sqrt{2c_0+4c_1}. \tag{V3}
$$
These bounds scale by the total variation norm of a signed input. They apply also to nonnegative upper estimates of $c_0,c_1$.


### 3.1 Finite camera lower bound

Use (V1) with $H(u)=\sum_{j=1}^m b_j T_j(u)$, $b_m=1$, $B=\sum|b_j|$. Write $p_H$ for the image of $H\,d\nu$ and $p_0$ for the image of $\nu$. At any position $|p_H/p_0|\le B$. The Fisher information averaged over the prior is bounded per photon by
$$
 I=\frac54\int p_H^2/p_0
$$
by the same resolvent bound. The target slope is $\sqrt{2m+1}\sum_{j\ge1}([T_j]P_m)b_j/2$.

Take $s=2\Delta/3$. We have
$$
 p_0(x)\ge \frac{(1-\Delta^2)(\sin^2 x+s^2)}{\pi (|x|+\Delta)^2}.
$$
Indeed $\mathbb E_\nu\sin^2(x-\Delta u)=(1-2a)\sin^2 x+a$ with $(1-\Delta^2/3)\Delta^2/2\le a=\mathbb E_\nu\sin^2(\Delta u)\le\Delta^2/2$. Use $\sin t/t\ge1-t^2/6$ here. Consequently
$$
 \int p_H^2/p_0\le
 \frac{\pi}{1-\Delta^2}\left(\|p_H\|_{w_s}+(\Delta/s)\|p_H\|_2\right)^2. \tag{V4}
$$
The program **camera_lower** uses (V2) for the polynomial $\sum_{j=1}^m (b_j/2)H_j$, then adds $B$ times the respective errors (V3) to the norms multiplied by $\sqrt\pi$. To bound $c_0$ and $c_1$ upwards it uses the upper $1+s^2/2$ and lower $1+s^2/2-s^4/8$ bounds on $\sqrt{1+s^2}$ respectively, verified by squaring. The rational vector in the field b is selected by minimizing the derivative quadratic form with those coefficients plus $3m G$ on the truncation with $b_m=1$ and matching parity. This choice only affects tightness. Equations (V1)–(V4) certify the reported integer for the particular vector.

### 3.2 Finite camera reconstruction

The program **camera_upper** chooses $t=\Delta/2$, $s=2t/(1-t^2)$, so $s\ge\Delta$ and $\sqrt{1+s^2}=(1+t^2)/(1-t^2)$ is rational. Use (V2) to compute $K_{ij}=\pi\int w_s p_i^L p_j^L$ for $0\le i,j\le L$. For $I=\{1,\ldots,m\}$ invert $K_{II}$. Define $P_{ji}=[T_i]P_j$ and $W=(P_{ji})_{j,i\in I}K_{II}^{-1}$, with $a_j=P_{j0}-(WK_{I0})_j$ in this paragraph only. These are the fields P_weights and P_const. At each observed position $x$ output the vector
$$
 \sqrt{2j+1}\left(a_j+\sum_{i\in I}W_{ji}\pi w_s(x)p_i^L(x)\right),\qquad j\in I .
$$
Average over the $n$ photons. To reconstruct the real filter functions from the stored rows, multiply row $i$ by $i_{\rm imag}^{\,i}$ with $i_{\rm imag}^2=-1$, form $H_i$ in ascending powers of $z$, and use
$$
 p_i^L(x)=\frac1\pi\int_{-1}^1 e^{-2ixz}(1-|z|)H_i(z)\,dz.
$$

Put $D_j=(WK_{II}W^\mathsf T)_{jj}$. The coordinates through $m$ of the expected output are exact on the truncated coefficient model. The remaining bias before multiplication by $\sqrt{2j+1}$ is bounded by
$$
 \sum_{l=m+1}^L |(WK_{Il})_j|+\sqrt{D_j}\,(L+2)e\sqrt{2c_0+4c_1}
$$
by $|t_l|\le1$, Cauchy–Schwarz and (V3). The variance before this multiplication is bounded by $D_j C/n$ with
$$
 C=\max\left\{\frac{64}{25},\frac{2}{(1-2\Delta/3)^2}\right\}.
$$
In fact $\pi w_s p_\mu\le C$. For $|x|\le3/2$ use $|\sin x|\ge (5/8)|x|$ and $p_\mu\le1/\pi$. For larger $|x|$ use $|\sin(x-\Delta u)|^2\le2(\sin^2 x+\Delta^2)$ and $|x-\Delta u|\ge(1-2\Delta/3)|x|$. The count is computed by summing squared biases and variances just as in the quantum construction.

