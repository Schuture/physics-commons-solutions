# Equal exponents can hide a growing advantage

**Proved.** Here both arms see the **same** sky in 1D, with the ideal rectangular pupil, no jitter, and a known replacement probability $\epsilon\in[0,1/4]$. Detection is ideal. The sky is a law of source displacement in diffraction units, before the choice of measurement. This section distinguishes collapse of a leading exponent from a bounded ratio of counts. It also gives a way for the background to become *less* effective at erasing the advantage as it spreads over a much larger field.

Use the notation of [SHARP_TOOLS.md](SHARP_TOOLS.md) including $S=(\Delta/2)^m/m!$, $A=1/s_k(\Delta)$. Suppose for some $b_m>0$, constants $C,c_0>0$ and a fixed $p>1$ the sky density $b$ satisfies for $x\ne0$
$$
 \frac{c_0 b_m}{1+(|x|/m)^p}
    \le b(x)\le C b_m[1+(m/|x|)^p].                             \tag{Y1}
$$
The density itself may vary. Always $b_m\lesssim1/m$ by integration. For example, take **any** $W>0$ and $b(x)\asymp W^{-1}(1+|x|/W)^{-p}$. Then $b_m=W^{-1}(1+m/W)^{-p}$ works with constants independent of $W$. The scale does not probe the sky at the origin.

## Theorem 6

Put
$$
             q=\epsilon m^2 b_m,\qquad \delta^2=\Delta^2+q .
$$
Uniformly as $m$ grows,
$$
 \begin{split}
 A^2+\frac{\epsilon b_m}{S^2}\ \lesssim n_Q
       &\lesssim A^2+\frac{m\epsilon b_m}{S^2},\\
 \frac{\delta\sqrt{1+\delta^2}}{m^2 S^2}\ \lesssim n_D
       &\lesssim \frac{1+q}{m^2 S^2}.                             \tag{Y2}
 \end{split}
$$
For any fixed $B>0$ there is the sharper statement
$$
          n_Q\asymp_B \frac{\epsilon b_m}{S^2}
            \qquad\text{if }q\ge m^{-B}.                         \tag{Y3}
$$
Consequently
$$
 \boxed{\displaystyle
 n_D/n_Q\ \text{stays bounded iff }\liminf q>0,\qquad
 n_D/n_Q\to\infty\ \text{iff }q\to0.}                             \tag{Y4}
$$
In particular the bounded side includes arbitrarily large $q$. The optical model permits the mode observer to implement the camera, so $n_D/n_Q\ge1$. If $q\gtrsim1$, (Y2) already proves boundedness. Along $q\to0$ with $q\ge m^{-4}$, (Y2)–(Y3) imply $n_Q/n_D\lesssim\sqrt q$. Else
$$
 n_Q/n_D\lesssim m^2(S/s_k)^2/\Delta+m\sqrt q=o(1)
$$
by $S/s_k=2^{2k-m}\Delta^{m-k}k!/m!$. The converses in (Y4) follow by subsequences.

**Examples.** For fixed $\Delta$ and $q\le1$ with $q\ge m^{-B}$ the ratio is of order $1/q$. A fixed sky of tail exponent $p$ and fixed nonzero contamination has bounded ratio for $1<p\le2$ and growing ratio for $p>2$, of order $m^{p-2}$ at fixed $\Delta$ in the latter case. **Both leading logs are $2m\log(m/\Delta)$ in all these examples.** For $p=2$ the common scale is $q\asymp\epsilon m^2 W/(m+W)^2$. At fixed positive contamination the ratio stays bounded for $1\lesssim W\lesssim m^2$ and diverges for $W\to0$ or $W/m^2\to\infty$. The second regime spreads the same total background over too wide an angle to keep illuminating the relevant modes. The $W=1,\ p=2$ bounded-ratio example was already present in the supplied calculation. The criterion, the other tails and the variable field scales go beyond that example.

## 1. A regular contrast

We refine (L9) so the kernel has controlled derivatives to any fixed order $h$. Choose an integer $P>h+2$ and $w(x)=x^{2P}(1-x^2)^P$, $D_w=4P$. For $j\ge m>D_w+1$ of parity $m$, set
$$
 W_j(x)=c_P i_{\rm imag}^{\,j}w(x) T_{j-D_w}(x),
$$
where $c_P$ is a fixed real factor making the top coordinate 1 in the phased $b_r(x)=i_{\rm imag}^r(C_r(x)-C_r(0))$ basis of SHARP_TOOLS §5. Take $m$ large enough that $m>2D_w+1$. Each $W_j$ is supported in indices $j-2D_w,j-2D_w+2,\ldots,j$ by cosine multiplication, with uniformly bounded real coefficients independent of $j$. There is no extra constant because $W_j(0)=0$. Through order $a\le h$, $\|W_j^{(a)}\|_\infty\le C_P j^a$. For example with $x=\cos\theta$ use $-\csc\theta\,\partial_\theta$; each differentiation costs at most two inverse sines and at most one factor of $j$, absorbed as stated by the endpoint zeros of $w$.

We claim that a series
$$
                F(x)=W_m(x)+\sum_{j>m} t_j W_j(x)                \tag{Y5}
$$
of this parity, with $\sum_{j>m}\Lambda^{j-m}|t_j|\lesssim\Delta/m$ for some fixed $\Lambda>1$, is an exact Fourier transform on $[-1,1]$ at $2\Delta$ of a signed input $\sum_{j=1}^m v_j C_j\,d\nu$. To prove it use (L8). The leading part $x_I$ of (Y5) has bounded $\ell^1$ norm for an input series of bounded weighted norm. Its forced tail $y$ in (L8) has weighted $\ell^1$ norm $\le C_\Lambda(\Delta/m)\|x_I\|_1$ for any fixed $\Lambda$, by parity and $r_{m+2}/r_m=O(\Delta/m)$. The map from $(t_j)_{j>m}$ to the actual tail of (Y5) is identity plus a finite sum of upper shifts by positive even integers, with constant coefficients. Choose $\Lambda$ sufficiently large that the sum of their weighted norms is below $1/2$. Invert by a Neumann series. Equating actual to forced tails is now an affine fixed point equation with Lipschitz constant $O_\Lambda(\Delta/m)$ in the weighted norm. It has a unique solution there by summing the resulting geometric series. This proves the claim with $v=B_{II}^{-1}x_I$.

Here $x_m=1+O(\Delta/m)$ and the other leading coordinates are bounded. Thus $|v_m|\asymp1/S$ by the last inverse pivot in SHARP_TOOLS §2, since the contributions at earlier indices are relatively $O(\Delta/m)$ by scaling and parity. Likewise $\sum_{j<m}|v_j/v_m|\lesssim\Delta/m$. Use
$$
 H=\sum_{j=1}^m (v_j/v_m) C_j,\qquad \mu_\pm=(1\pm H/2)\nu.
$$
They are positive densities for large $m$ with target separation $1-o(1)$ or larger by the Legendre conversion there. Their unattenuated state contrast has kernel $F((s-t)/2)/v_m$ up to conjugation. Its derivatives through $h$ in $t$ have pointwise modulus $\le C m^a S$ at order $a$. Also the Fourier transform of the camera contrast $g$ at frequency $2x$ is $(1-|x|)F(x)/v_m$ on the band and zero outside. This function has $L^2$ weak derivatives through order $h$ bounded by $C m^a S$, by vanishing at 0 and the endpoints. These extra zeros avoid a loss of powers of $m$ when $p>2$.

## 2. Lower bounds

**Quantum.** One lower bound $n_Q\gtrsim A^2$ follows from (S5.2) at zero noise and data processing. For the other choose $h$ with $2h>p+2$ and take the kernel $D$ of the noisy contrast just constructed. Factor the sky state as $UU^*$ where
$$
 U f(t)=\int e^{-it x}f(x)b(x)\,dx,\qquad f\in L^2(b\,dx).
$$
Then $D=UZ$ with
$$
                     \|Z\|_{\rm HS}^2\lesssim S^2/b_m .
$$
Here are details. Extend each column $D(t,s)$ from $[-1,1]$ to the real line with $L^2$ norm at most $C S$ and $h$-th derivative norm at most $C m^h S$. At $t=1+y$ take a smooth cutoff, equal to one near $y=0$ and zero past $1/h$, times $\sum_{i=1}^h a_i D(1-iy,s)$, where $\sum_i a_i(-i)^j=1$ for $0\le j<h$ (invert the real Vandermonde matrix). Reflect analogously at $-1$. Here $i$ in this sum is an integer. The first $h-1$ derivatives match, so there are no boundary distributions in derivative $h$. For $Z(x,s)$ take the Fourier transform of the extension in $t$ with positive exponential, divided by $2\pi b(x)$. Inversion gives the factorization, and Plancherel with $1/b(x)\lesssim b_m^{-1}(1+|x/m|^{2h})$ gives the norm estimate. The transforms are absolutely integrable by Cauchy–Schwarz.

Use $\sqrt{\epsilon}U$ as part of the negative state factor and $Z^*/(2\sqrt{\epsilon})$ as companion on that block. Since $D$ is Hermitian this is (8) of THEORY. Testing proves the term $\epsilon b_m/S^2$ in (Y2), omitting it at $\epsilon=0$.

**Camera.** The signal under $\mu_-$ dominates a constant times the image of uniform probability. With $y$ the focal coordinate it is at least $c(\sin^2 y+\Delta^2)/(1+y^2)$ by symmetry and bounding $|y-\Delta u|\le|y|+\Delta$. The image of the sky dominates $c b_m/[1+(|y|/m)^p]$ by integrating shifts within distance one of $y$. It follows that
$$
 p_-(y)\gtrsim\frac{\sin^2 y+\Delta^2+q}{m^2[1+(y/m)^{2h}]}.
$$
By Plancherel the integral of $(1+(y/m)^{2h})|g(y)|^2$ is at most $C S^2$. Multiplication of either bandlimited squared norm by $(\sin^2 y+\delta^2)^{-1}$ costs at most $3/(\delta\sqrt{1+\delta^2})$. Indeed use the geometric series of FINITE_CAMERA §2 and the fact that the transforms of both $g$ and $y^h g$ are supported in $[-2,2]$, leaving only shifts by $0,\pm2$ with overlap in measure. Thus the one-copy chi-squared divergence is bounded by $C m^2 S^2/(\delta\sqrt{1+\delta^2})$, including the factor $1-\epsilon$ of signal. Product testing proves the direct lower bound.

## 3. Upper bounds by oscillatory kernels

For the quantum upper in (Y3) use (S5.6) of [SHARP.md](SHARP.md) with $L>B/2+1$ and $P\ge L+14$. For all real $x$ with $|x|\le j/4$ the stronger point bound $\|K_j e_x\|\lesssim_{L,P} j^{-L}$ holds. In the integration by parts there include the displacement in the phase, $\pm (j+d_w)\theta-2x\cos\theta$. Its derivative is bounded below in modulus by $j/2$ and all higher derivatives are $O_P(j)$. Each derivative of the reciprocal first derivative through fixed order is $O_P(1/j)$ by the quotient rule, giving the bound by repeated integration by parts. At $|x|\ge j/4$, $b(x)\lesssim b_m(m/j)^p$ for $1\le j\le m$. Use
$$
 \int_{\mathbb R}\|K_j e_x\|^2\,dx=\pi\|K_j\|_{\rm HS}^2
$$
by Plancherel in the second pupil coordinate. Thus the mixed raw second moment at setting $j$ is at most $C[j^{-2L}+\epsilon b_m(m/j)^p]$.

For a direct observation $Y$ use instead a bounded real statistic proportional to
$$
 i_{\rm imag}^{-j}\int_{-1}^1
   \frac{w(x)T_{j+d_w}(x)}{1-|x|}
   e^{2i_{\rm imag} x Y}\,d\nu(x),                               \tag{Y6}
$$
with $w(x)=x^8(1-x^2)^P$ as in (S5.6). The numerical normalization is chosen so the first term in (S5.8) has coefficient one, here $2\sqrt2/a_{d_w}$ with the notation there. Parity makes the statistic real. Its $L^2(dY)$ norm is bounded by Plancherel, since the multiplier including the arcsine density is uniformly square integrable. For $|Y|\le j/4$ it is bounded by $C/j$ by the same phase argument with one integration by parts (split at $\theta=\pi/2$ for the absolute value). For $|Y|\ge j/4$ the signal image is bounded by $C/j^2$ since the shifts have magnitude at most $1/4$ and the camera has a sinc-squared tail. For the sky image split displacements at $|x|=j/8$. Smaller ones give the same $C/j^2$ bound, and for larger ones bound the sky density by $C b_m(m/j)^p$ and integrate the unit-mass point intensity. Thus the mixed second moment is at most $C[j^{-2}+\epsilon b_m(m/j)^p]$.

The expectation after subtracting the known sky and reference means, and dividing by $1-\epsilon$, is the map (S5.8) for both instruments. In (Y6) pupil autocorrelation cancels $1-|x|$. In either case use the leading inverse of $D E'D$ of SHARP §5 and convert to the Legendre vector, adding constants. For the reconstruction column $z_j$ multiplying the $j$th mean the unscaled inverse entries are $O(1/\sqrt{S_i S_j})$ and the target columns have norm at most $C\sqrt{m-i+1}$. Hence
$$
 \|z_j\|\lesssim S^{-1}\sqrt{S_m/S_j}.
$$
For bias, the unmeasured coordinates of the input are bounded by $\sqrt2$. Their leading aliases equal $D_I^{-1}(E'_{II})^{-1} E'_{IJ} D_J$ applied to them, where $I=1,\ldots,m$, $J$ the tail and $D$ has entries $\sqrt{S_i}$. Thus the total bias after conversion is bounded by $C\sum_{i\le m}\sqrt{m-i+1}\sqrt{S_{m+1}/S_i}=O(\sqrt{\Delta/m})$. In bounding variances deterministic mean subtractions can be done after averaging. Allocate settings by the root second moments as in SHARP_TOOLS (or use all direct statistics on every position and the triangle inequality in $L^2$). Since $m/j\le m-j+1$, all fixed powers of $m/j$ are summable against $\sqrt{S_m/S_j}$. The total costs are bounded above by
$$
 C S^{-2}\begin{cases}
 m^{-2L}+\epsilon b_m&\text{quantum},\\
 m^{-2}+\epsilon b_m&\text{camera}.
 \end{cases}
$$
For $q\ge m^{-B}$ this proves (Y3), and the camera bound holds everywhere.

## 4. Quantum upper bound for arbitrarily small sky terms

Use the balanced functionals in (L2)–(L5). The crucial bound, uniform even if a sky concentrates very near zero, is
$$
 \int|\langle v_i,e_x\rangle|^2 b(x)\,dx
                  \lesssim 1+b_m/s_i^2 \qquad (m/4\le i\le k).
                                                                    \tag{Y7}
$$
On $|x|\le\Delta$ this follows from (L2). On $|x|\ge m/128$ use (Y1), Plancherel and $\|v_i\|\lesssim1/s_i$. On the intervening region, the components of $v_i$ in the pupil Legendre basis of degrees $j<i/2$ have norm in total at most $C(d_i/d_{\lfloor i/2\rfloor})/s_i$ by the scaled inverse. Here $d_i/d_{\lfloor i/2\rfloor}\le(\sqrt\Delta/2)^{i/2}$. Their integral is bounded by $C b_m(m/\Delta)^p$ times the squared norm by Plancherel, which suffices since $i\ge m/4$. For the part of degree at least $i/2$ use Taylor orthogonality. Its response is bounded by $C s_i^{-1}(e|x|/n)^n$ with $n=\lceil i/2\rceil\ge m/8$. Integrate this square against $C b_m(m/|x|)^p$ up to $m/128$. The integral after removing $b_m/s_i^2$ is bounded by $C_p m(e/16)^{2n}$ for large $m$. This proves (Y7).

For setting $j$ of (L3) with $a_j\ge m/4$, the mixed root second moment is consequently at most
$$
 C\{s_{b_j}^{-1}+\sqrt{\epsilon b_m}/(s_{a_j}s_{b_j})\}.
$$
Indeed $O_j e_x$ is a sum of two response-vector products. These two terms have the weights of (L5) with a factor $\sqrt{\epsilon b_m}$ on the operator term.

For $a_j<m/4$ use the trivial root bound $C/(s_{a_j}s_{b_j})$ and an **unscaled** estimate of the same inverse. In the unscaled $T$ coordinates the finite response matrix has entries $[T_i]f_j$ on the positive indices of (L4). Its leading part $T_j+{\bf1}_{j\ge3,\ j\ {\rm odd}}T_1$ has inverse of maximum row sum at most 2 (subtract the first row from every other odd row). The error has row sum less than $0.42$ by the correction bound of (L4) with no scaling: all the $d$ ratios in (L2) are at most one. Thus the inverse row sums are bounded by $2/(1-2\cdot0.42)$. This is the same inverse with its input and output diagonal factors restored. For $a_j<m/4$ one has $j\le k$, hence
$$
 (s_{a_j}s_{b_j})^{-1}\le
 \big(s_{\lfloor k/2\rfloor}s_{\lceil k/2\rceil}\big)^{-1}
 = A/\binom{k}{\lfloor k/2\rfloor}.
$$
The unscaled bound absorbs all such settings into $O(A)$ even after summing over the $m$ target rows and the polynomial conversion. This argument is uniform even if $\Delta$ is superexponentially small.

In total, allocate settings by the two root bounds. The sum of weighted root costs is $O(A+\sqrt{\epsilon b_m}/(s_k s_l))$. The known sky mean can be subtracted after averaging and the signal fraction is bounded below. The bias is unchanged from (L5). Squaring and using $s_k s_l\asymp S/\sqrt m$ proves the uniform quantum upper bound of (Y2). This completes the proof.
