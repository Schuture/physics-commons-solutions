# When a weak diffuse background changes the law

**Proved for a separate experiment.** The ideal model of [NOTES.md](NOTES.md) has no extraneous photons. Here each entering photon independently comes from a **known** background with probability $\epsilon\in[0,1/4]$, without a source label. The background is an incoherent sky with position density $b(x)$ in diffraction units satisfying
$$
 \frac{c}{1+x^2}\le b(x)\le\frac{C}{1+x^2}\qquad(x\in\mathbb R).
$$
For instance take a unit-scale Cauchy density. With $e_x(t)=e^{-ixt}$ and $\lambda(dt)=dt/2$ on the pupil, the identical state for both experiments is
$$
 R_\mu=(1-\epsilon)\rho_\mu+\epsilon B,\qquad
 B=\int |e_x\rangle\langle e_x| b(x)\,dx .
$$
This models optical background before measurement. It does not cover arbitrary detector errors, and the tail condition matters.

Write $S=s_m(2\Delta)$, $k=\lceil m/2\rceil$, $\delta=\min(1/4,\sqrt{\Delta^2+\epsilon})$. At the same fixed tolerance and uniformly over $0<\Delta\le1/4$ as $m\to\infty$,
$$
 \begin{aligned}
 n_{D,\epsilon}&\asymp\frac{1}{r_m(\delta)^2 S^2},\\
 \frac{1}{s_k(\Delta)^2}+\frac{\epsilon}{m^2 S^2}
 &\lesssim n_{Q,\epsilon}\lesssim
 \frac{1}{s_k(\Delta)^2}+\frac{\epsilon}{m S^2}.
 \end{aligned}\tag{B1}
$$
In particular the log quantum cost is the log of the lower scale up to $O(\log m)$ uniformly even for superexponentially small contamination. For **every** fixed $A>0$, if $m^{-A}\le\epsilon\le1/4$ then
$$
 n_{Q,\epsilon}\asymp\frac{\epsilon}{m^2 S^2},\qquad
 n_{D,\epsilon}\asymp\frac{\delta^{2/3}}{m^2 S^2},\qquad
 \frac{n_{D,\epsilon}}{n_{Q,\epsilon}}\asymp\frac{\delta^{2/3}}{\epsilon}.
 \tag{B2}
$$
Constants may depend on $\tau,c,C$ and in (B2) on $A$. Any fixed nonzero contamination of this kind keeps the ratio bounded even as the object shrinks and detail increases. It doubles the leading log quantum cost from $m\log(m/\Delta)$ to $2m\log(m/\Delta)$. If $\epsilon\to0$ the ratio diverges. Thus a calibrated background can remove the growing advantage even when its mean is exactly subtracted.

A related local issue for two identical sources is the suppression of separation information by false excitations studied by [Oh et al.](https://arxiv.org/pdf/2008.11339v3#page=2). The bounds here concern global risk for many degrees, a specified spatial noise spectrum and arbitrary joint measurements. We give the argument because finiteness of the rank or a change in the background tail can alter the reasoning.

## 1. Camera and quantum lower bounds

The background camera density is comparable to $1/(1+x^2)$. For the lower bound convolve over translations of absolute value at most 1 of the point intensity. For the upper bound use the point intensity bound $C/(1+x^2)$ and split the convolution according to which argument has absolute value at least $|x|/2$. Thus $w_\delta(x)=x^2/(\sin^2 x+\delta^2)$ satisfies the two noise comparisons of NOTES §4 for the mixed camera laws. For the upper probability bound use $\epsilon\lesssim\delta^2$ and for the lower at the reference object use $\Delta^2+\epsilon\ge\delta^2$. The lower bound on the central interval is unchanged up to constants. Signed contrasts acquire a factor $1-\epsilon$, bounded below by $3/4$. Use the mixed reference in (19) and divide the centered statistics by $1-\epsilon$. In §§5–7 of NOTES use the same $s_j(2\Delta)$, changing only the norm parameter in (3) from $\Delta$ to $\delta$. The estimates there still hold since $\delta\ge\Delta$, $c_0 m\le r_m(\delta)\le C m/\sqrt\delta$, and both factors that cost $1/\sqrt\Delta$ in (18) and the tail bias now cost only $1/\sqrt\delta$. This proves the first line of (B1). The camera claim in (B2) follows from [FRINGES.md](FRINGES.md) since $\log(1/\delta)=O_A(\log m)$.

One quantum lower bound is the ideal one, since one can always replace photons independently by the background. For the other, assume $\epsilon>0$. Use the quantum pupil for observation, but construct objects by the **camera** inversion (16)–(18) at $2\Delta$. As in NOTES §7 use $v=B_{II}^{-1}x_I$ (here $B_{II}$ denotes the Fourier block there) with $x_I$ the last unit vector. Then $|v_m|\asymp S^{-1}$, $|v_j/v_m|\lesssim d_m/d_j$, immediately by (5) and the pivot estimate. The positive alternatives constructed there have target separation at least $0.9$ for all large $m$. The kernel $D(t,s)$ of their mixed state difference is $(1-\epsilon)$ times the signed object transform evaluated at $(s-t)/2$. Explicitly this transform is
$$
 \frac{1}{v_m}\left[i^m b_m(z)+\sum_{l>m} c_l i^l b_l(z)\right],
 \qquad |c_l|\lesssim d_l/d_m,
$$
where $b_l=C_l-C_l(0)$ as in (3), distinct from the sky density. Consequently
$$
 \iint (|D(t,s)|^2+|\partial_t D(t,s)|^2)\,d\lambda(t)d\lambda(s)
 \lesssim m^2 S^2 . \tag{B3}
$$
Indeed $(s-t)/2$ has density $1-|z|$ on $[-1,1]$, and $|C_l'(z)|\lesssim l/\sqrt{1-z^2}$. Use (6) to sum the tail.

Factor $B=UU^\dagger$ using $Uf=\int e_x f(x)b(x)\,dx$ on $L^2(b\,dx)$. We claim $D=UZ$ with $\|Z\|_{\rm HS}\lesssim m S$. For each $s$, extend $D(\cdot,s)$ to the real line by linear ramps to zero on $[-2,-1]$ and $[1,2]$. Endpoint values are bounded by a constant times the $H^1$ norm on $[-1,1]$, by averaging the fundamental theorem of calculus. This bounds the integrated squared $H^1$ norm of the extension by $C m^2 S^2$. For the kernel $Z(x,s)$ take its Fourier transform in $t$, with positive exponential, divided by $2\pi b(x)$. Fourier inversion gives the claim and Plancherel gives its norm bound since $1/b(x)\lesssim1+x^2$.

Now $R_-=VV^\dagger$ for the block row $V=(\sqrt\epsilon U,\sqrt{1-\epsilon}\,\rho_-^{1/2})$. Set $Y=(Z^\dagger/\sqrt\epsilon,0)$. Then $R_+=V(V+Y)^\dagger$, $\|V\|_{\rm HS}=1$ and $\|V+Y\|_{\rm HS}^2\le1+C m^2 S^2/\epsilon$ since $\operatorname{tr}VY^\dagger=0$. For any measurement on $n$ copies, apply Cauchy–Schwarz to the Hilbert–Schmidt inner product of $M^{1/2}V^{\otimes n}$ and $M^{1/2}(V+Y)^{\otimes n}$ for each effect $M$. Summation over a finite outcome partition gives
$$
 \sum_{\text{cells}}\frac{p_+^2}{p_-}\le (1+C m^2 S^2/\epsilon)^n
$$
with null cells omitted. Applying this even to each binary decision and its complement bounds TV by half the square root of the right side minus 1 inside the root. The testing argument in NOTES proves $n_{Q,\epsilon}\gtrsim\epsilon/(m^2S^2)$.

## 2. Uniform quantum achievability

Use the receiver of NOTES §2 with a new choice of splitting probabilities. Center the results by subtracting the known mean of the background contribution and divide by $1-\epsilon$. Write $d_j=\sqrt{s_j(\Delta)}$ in this section and let $p_j$ be the last index through $k$ of the parity of $j$. The coefficients of the pupil vectors in that receiver satisfy
$$
 |(v_j)_i|\lesssim (d_i d_j)^{-1}\quad(i\le p_j),\qquad
 \|v_j\|\lesssim (d_{p_j}d_j)^{-1}
$$
and vanish past $p_j$, by (5)–(6). For the sky we have
$$
 \langle v_j,Bv_j\rangle\lesssim [k d_{p_j} d_j]^{-2}.
$$
In fact for $|x|\ge k/16$ use the upper bound on $b$ and integrate $|\langle v_j,e_x\rangle|^2$ by Plancherel. On $|x|<k/16$, the part of $v_j$ with $i<k/2$ has norm at most $C e^{-c'k}/(d_{p_j}d_j)$ by (6). For $i\ge k/2$, $|\langle a_i,e_x\rangle|\le |x|^i/i!\le (e/8)^i$ by orthogonality to lower powers and the Taylor remainder. This proves the estimate.

For degree $l=a+b$, $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$, the mixed root second moment before centering and rescaling is therefore bounded by an absolute constant times
$$
 M_l=\frac{1}{d_k d_b}+
 \frac{\sqrt\epsilon}{k\,d_a d_b d_{p_a}d_{p_b}}.
$$
Use (10) for the first term and expand the action of the rank-two observable for the second. Choose probabilities proportional to $\|w_l\|M_l$ in the notation of NOTES §2. With $h=m-k$ we have
$$
 \sum_{l=1}^m\|w_l\| M_l\lesssim
 \frac{1}{s_k(\Delta)}+\frac{\sqrt\epsilon}{k\,s_k(\Delta)s_h(\Delta)}.
$$
For the second term when $m=2k$, use $p_a,p_b\le k$ and the geometric decay of $d_k/d_a,d_k/d_b$. For $m=2k-1$, an odd $l$ has $p_a,p_b$ equal to $k-1,k$ in some order. For an even $l=2a$ with $p_a=k-1$ both $a,p_a\le k-1$. With $p_a=k$ we have $a\le k-2$, so the ratio $s_k s_{k-1}/(d_a^2 d_{p_a}^2)$ equals $s_{k-1}/s_a$. All cases give geometric decay in $m-l$ against the polynomial bound for $\|w_l\|$.

The squared sum bounds variance times $n$ up to a constant. The bias remains $O(\Delta/k)$ since the subtracted contribution is known. As
$$
 s_k(\Delta)s_h(\Delta)=2^{-m}\binom{m}{k} S\asymp S/\sqrt m ,
$$
this proves the upper bound in (B1).

## 3. Matching upper bound at polynomial background fractions

A different receiver avoids the factor $m$ left in (B1). It uses the full pupil kernel. We give the construction in the ideal measurement model. Fix an integer $L>1+A/2$, and an integer $R\ge L+2$. Choose a real even smooth function $a$ of integral 1 supported in $(-1/4,1/4)$. For $j\ge1$ use the spectral measurement of the following Hermitian Hilbert–Schmidt kernel with respect to $\lambda$,
$$
 \begin{aligned}
 z&=(t-s)/2,\qquad v=(t+s)/2,\qquad H=1-z^2,\\
 K_j(t,s)&=\frac{2\sqrt2}{\pi}(-4)^R i^{-j}
  H^{R-3/2}\,a(v/H)\,T_{j+2R}(z).
 \end{aligned}\tag{B4}
$$
Set values at the two corners where $H=0$ to zero. The parity of $T_{j+2R}$ gives Hermiticity and $\|K_j\|_{\rm HS}\le C_R$. Projection on the orthogonal eigenmodes with the eigenvalue as output defines a countable one-photon measurement, including any zero eigenspace.

**Noise.** The second moment at $e_x$ is $\|K_j e_x\|^2$. Uniformly for $|x|\le j/4$ we have $\|K_j e_x\|\le C_R j^{-L}$. For fixed $t$, substitute $s=t-2\cos\theta$ in the kernel integral. Because $|v|\le H/4\le(1-|z|)/2$ on its support, the integrand vanishes when $s$ falls outside $[-1,1]$ and the whole interval $0<\theta<\pi$ can be used. Apart from constants and a phase, the two terms have amplitude and phases
$$
 \sin^{2R-2}\theta\; a((t-\cos\theta)/\sin^2\theta),\qquad
 \pm(j+2R)\theta+2x\cos\theta .
$$
Each phase derivative has magnitude at least $j/2$ and its higher derivatives are bounded by $C_R j$. Through order $L$ the $r$th derivative of the amplitude is bounded by $C_R\sin^{2R-2-2r}\theta$ uniformly in $t$. Indeed where a derivative of the bump can contribute, $|t-\cos\theta|\le\sin^2\theta/4$, and differentiating its argument $h$ times costs at most $C_h\sin^{-2h}\theta$. Integrate by parts $L$ times using the reciprocal phase derivative. Each use gains $C_R/j$ with vanishing boundary terms, proving the bound. For $|x|>j/4$ use $b(x)\lesssim j^{-2}$ and $\int_{\mathbb R}\|K_j e_x\|^2\,dx=\pi\|K_j\|_{\rm HS}^2$ by Plancherel. Thus the mixed second moment is at most
$$
 C_R(j^{-2L}+\epsilon j^{-2}).
 \tag{B5}
$$
The point amplitude of the desired signal lies in the first region because $|\Delta u|\le1/4$. This suppresses the much brighter signal in the variance calculation.

**Calibration.** Write $H_\mu(z)=\int e^{2i\Delta zu}\,d\mu(u)$. Integrating (B4) against the point-state kernel and then $\mu$ uses $d\lambda(t)d\lambda(s)=dz\,dv/2$. The integral in $v$ of $a(v/H)$ is $H$. Expanding $(1-z^2)^R T_{j+2R}(z)$ by the exponential formula for $\sin^{2R}\theta$ gives exactly
$$
 \operatorname{tr} K_j\rho_\mu
  =\sum_{r=0}^{2R}\binom{2R}{r}
  i^{-(j+2r)}\int C_{j+2r}(z)H_\mu(z)\,d\nu(z).
$$
Subtract the known contributions of the sky and $\nu$ and divide by the signal fraction. Thus the map in (16) of NOTES is premultiplied by $U=(I+J)^{2R}$ where $(Jx)_j=x_{j+2}$ on positive indices. Use $D$ from (16) at $2\Delta$. In place of $D E D$ the matrix is
$$
 D E' D,\qquad E'=(I+D^{-1}JD)^{2R}E.
$$
The shifted diagonal $D^{-1}JD$ has norm $\le1/8$ by (6), so the triangular prefactor and its inverse are uniformly bounded for fixed $R$, including on every leading section. On the first $m$ indices the compression of $E'$ differs from the product of the two compressed factors by $O_R(1/m)$ in norm. Indeed only the last $4R$ rows see any higher columns of that prefactor and each crossing entry has a factor $d_{j+2}/d_j=O_R(1/m)$. By (5) the leading inverse of $E'$ is bounded by $C_R$ for large $m$.

**Estimation.** Invert the first $m$ rows and columns of $D E'D$ and apply the conversion (8) with the known constant. The bias from unmeasured coordinates is $O_R(\sqrt{\Delta/m})$ exactly by the first part of the bias bound in NOTES §6, with $E'$ replacing $E$. For the column $z_j$ of this reconstruction multiplying the $j$th centered and rescaled mean, we have
$$
 \|z_j\|\lesssim_R \sum_{i=1}^m\frac{\sqrt{m-i+1}}{d_i d_j}
 \lesssim_R S^{-1}d_m/d_j .
$$
Use setting $j\le m$ with probability proportional to $\|z_j\|(j^{-L}+\sqrt\epsilon/j)$, with inverse-probability weighting as in NOTES. The deterministic mean subtractions can be done after averaging. From (B5) and geometric decay of $d_m/d_j$ the total variance is at most
$$
 \frac{C_R}{n S^2}\left(m^{-2L}+\epsilon/m^2\right).
$$
Here one can use $m/j\le m-j+1$ to sum. This proves (B2).

Finally, (B2) implies divergence of the ratio along $\epsilon\to0$ when $\epsilon\ge m^{-6}$, as $\delta\gtrsim\sqrt\epsilon$. For $\epsilon<m^{-6}$ divide the upper quantum bound in (B1) by the camera lower bound using $r_m(\delta)\lesssim m/\sqrt\delta$. The result is at most
$$
 C m^2\frac{(S/s_k(\Delta))^2}{\delta}+ C m\,\epsilon/\delta=o(1).
$$
For the first term use $\delta\ge\Delta$ and $S/s_k(\Delta)=2^{2k-m}\Delta^{m-k}k!/m!$. This completes the ratio classification. Matching within absolute multiplicative factors throughout the transition between the two quantum terms in (B1) is left open for this extra experiment.

