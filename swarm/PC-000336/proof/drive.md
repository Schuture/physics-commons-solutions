# A finite sample excited from rest

**Theorem P′ (proved).** Use the two sphere media of [C′](jitter.md), or those of [C](cores.md), with all their parameters unchanged. Cut a cube of **physical** radius $4b$ in maximum norm around the origin. There is no torus registration, phase map, periodic continuation or termination rule required for the cut. It can cut through particles. Start at rest. Use only a prescribed electric current inside a cube of radius $w$, independent of particle positions. The following estimates use amplitudes in the field energy norm, so their squares apply to energy. They hold for an open sample surrounded by vacuum. They hold simultaneously for the wider class of passive exteriors described below, which can include reflecting boundaries.

Take $f=f'$, $n_c=\sqrt c$, $A,n,U,d$ as in C, $w=A/n$, $R=U^{5/4}$, and put
$$
                  \sigma=d/2^{60},\qquad b\ge 2000 A .
$$
Use the drive (PA3) below, ending at time zero, of duration $b/32$ or less. Only its time envelope and an overall phase need vary with $b$. Write $u_b(t)$ for the entire resulting state. Field and exterior norms add in quadrature. Use complex notation for two real runs with the two quadratures, adding their energies. Time is measured as in [Y](packet.md).

1. With probability at least $.99$ in the designed medium, for **every** such $b$ and $0\le t\le \exp(\sigma b)$,
$$
 \begin{split}
   &\left|\|1_{\{|x|_\infty\le 1000 A\}}u_b(t)\|-1\right|\le10^{-6},\\
   &\|1_{\{|x|_\infty>b\}}u_b(t)\|\le e^{-200\sigma b}.
 \end{split}                                                       \tag{PA1}
$$
The second restriction includes the whole exterior. The decrease in **total** squared norm from the end of the drive is $\le e^{-200\sigma b}$ over this time. Thus the estimate also controls irreversible energy loss through a passive termination. The exponential factor here concerns leakage to the outside of an increasing cube. The first, fixed inner radius has a fixed accuracy.
2. With probability at least $1-U^{-400}$ in the isotropic comparison, simultaneously for $2000 A\le b\le R/2$, let $Y_b$ be the cube of radius $w$ at $2b e_1$. Then
$$
              \|1_{Y_b} u_b(2n_c b-b/64)\|\ge1-10^{-6}.             \tag{PA2}
$$
There are arbitrarily many octaves of such sizes as the contrast tends to zero. The homogeneous comparisons in C′ and C are used exactly as in [the physical pulse result](core-count.md). No prediction of eventual diffusion is needed.
3. With the *same fixed drive for every size* of duration just $1/f$, one still gets the first line of (PA1), the second with $10^{-6}$ replacing the exponential, and (PA2) at $2n_c b$ on the same events. Moreover at all times between zero and $n_c A/500$ after that drive, the field is within $10^{-5}$ of the initially propagating pulse of (CB10), in either medium on its success event. This version permits a fixed temporal preparation at the cost of a small floor in the leakage test.

Here and below exterior freedom means the following. The time evolution with the drive off is a strongly continuous linear contraction semigroup. Its space contains the energy space inside the sample as an orthogonal summand. On $H(\operatorname{curl})$ pairs supported compactly inside, extended by zero, the generator acts by $2\pi i T$ of (1), with **no** exterior component. The norm on the interior is exactly the energy norm. One example is the full space with vacuum outside the cut, by (1). Other examples include arbitrary bounded positive dielectric continuations with bounded inverse, torus closures and exterior damping by an added bounded, nonnegative operator supported outside. A perfectly conducting box is also allowed. Indeed on the box use curl on electric fields with domain the closure in curl graph norm of compactly supported smooth fields, and on magnetic fields its adjoint (maximal distributional curl by testing). This closed densely defined pair gives the self-adjoint off-diagonal operator by taking the adjoints of its blocks, with the weight argument of (1). A pair supported strictly inside meets the required domain by mollification. The abstract hypothesis does not assume a mode expansion, a spectral gap or a bound on the lifetimes of any exterior modes.

## 1. Current preparation

Use $\mathcal D_{\rm in},u_e,\Psi_0$ of Section 6 in [the count and pulse proof](core-count.md). Denote by $S$ the map $(H,E)\mapsto(H,-E)$, so $ST=-TS$ and
$$
                    v_e=u_e-Su_e=(0,2\mathcal D_{\rm in}/e).
$$
A force $\alpha(t)v_e$ in the evolution equation uses the impressed current $-2\alpha(t)\mathcal D_{\rm in}$ in the usual convention $\partial_t(eE)=\operatorname{curl}H-J_{\rm ext}$. It is divergence free and compactly supported. In particular the preparation does not prescribe electric fields across individual material interfaces. The carrier, polarizations and transverse derivatives in $\mathcal D_{\rm in}$ are given explicitly in the cited section.

Let $M=\lfloor db/1024\rfloor$, $T_*=16/d$ and define
$$
 \begin{split}
   k(x)&=\left(\frac{\sin(\pi T_* x)}{\pi T_*x}\right)^{2M},\qquad
   K(x)= k(x)\big/\int_\mathbb R k,\qquad
   B=K*1_{[f-3d/4,f+3d/4]},\\
   a(s)&=\widehat K(s)e^{2\pi i f s}
                  \frac{\sin(3\pi d s/2)}{\pi s},\qquad
   \alpha(t)=a(t+b/64).
 \end{split}                                                       \tag{PA3}
$$
Here $\widehat K(s)=\int e^{2\pi i x s}K(x)\,dx$ and continuous values are used at zero. Direct Fourier transformation of the normalized interval $[-T_*/2,T_*/2]$ followed by convolution shows that $\widehat K$ is supported on $[-M T_*,M T_*]$. Thus $\alpha$ is supported on $[-b/32,0]$ and
$$
       0\le B\le1,\qquad
       \int |\alpha(t)|dt\le 4+2\log(2+db).
$$
For the latter bound use $|\widehat K|\le1$ and $\min(3d/2,1/(\pi|s|))$ for the other envelope.

For $I=(f-d/2,f+d/2)$ and $J^\circ=(f-d,f+d)$,
$$
                \sup_I(1-B),\ \sup_{(J^\circ)^c} B
                       \le e^{-2M}.                                \tag{PA4}
$$
In fact either tail costs at most the full mass of $K$ on $|x|\ge d/4$. In the variable $z=T_* x$ the unnormalized mass for $|z|\ge4$ is bounded by $2\cdot 4^{1-2M}/((2M-1)\pi^{2M})$. The total mass in this variable is at least $1/(4M)$ by integrating over $|z|\le 1/(4M)$, since $(1-\pi^2/(96M^2))^{2M}\ge1-\pi^2/(48M)$. Their ratio is $\le e^{-2M}$ for $M\ge2$, which holds with much room by (CA1).

Write $U_e(t)=e^{2\pi i t T}$ on the **uncut** medium. Superposition from rest on this medium gives exactly
$$
       u_b^\infty(0)=U_e(b/64) B(T)v_e .
$$
In particular the sign of the carrier in (PA3) selects positive frequencies for the stated evolution. On the physical support event of (CB9) or on the homogeneous event for (CB8),
$$
   \|1_{I^c}(T)u_e\|\le10^{-10},\qquad
   \|B(T)v_e-u_e\|<10^{-9}.                                        \tag{PA5}
$$
The first estimate was proved using the corrected field there, and depends only on the two local tests on cubes meeting the initial support, also valid on the homogeneous event. For the second apply (PA4) at positive and negative frequencies using $S$. Here $f>2d$ and $\|u_e\|$ differs from one by less than $10^{-12}$.

An alternative drive is $\alpha(t)=f e^{2\pi i f t}1_{[-1/f,0]}(t)$. Its response $\int \alpha(t)e^{-2\pi i\lambda t}dt$ is one at $f$ and zero at $-f$, has modulus at most one and derivative bounded by $\pi/f$. Applying this to $v_e$ and using (PA5) at the two signs shows that $u_b^\infty(0)$ then differs from $u_e$ by at most $10^{-9}$. For this version the universal floor applies since there is no assertion like (PA4) away from those two intervals.

## 2. Passage through the cut during preparation

For compactly supported initial fields the full-space evolution travels at speed at most one, since $e\ge1$ in the uncut media. For a direct verification conjugate by $e^{r\phi}$ with $\phi$ a bounded Lipschitz function of slope at most one. The generator changes by a bounded operator of norm at most $r$ by the curl product rule, with the two off-diagonal blocks measured in the weight of (1). Differentiating the norm on the domain and using density bounds the conjugated propagator by $e^{r|t|}$. Use truncated distance from the support for $\phi$ and send $r$ to infinity. If the expanded support remains strictly in the sample, this solution also solves the cut problem. First use compactly supported smooth initial data, so the full-space solution stays in the domain and the local generator condition applies. Differentiate the cut semigroup acting on this solution with time arguments summing to a constant. Then use norm approximation with slightly enlarged initial support. Time integration proves the result for the current drive as well.

Thus the prepared field through time zero is exactly the full-space one, with no exterior state, in either version. For (PA2) the front through the specified time also lies inside, since $w+2n_c b+b/64<4b$, and likewise for the one-period alternative. The translated-pulse argument in (CB8) is uniform for every propagation distance $r\le R$, with the same fixed $w$ and homogeneous success event. The entire path fits in the same large test cube and the integrated residual only decreases with $r$. To spell out the margin, the correction at either endpoint and the initial discrepancy together are bounded by $10/(fw)+20D+200Fl$ in energy norm, using (Y6) as in (CB8). The integrated residual is below $10^{-12}$ there. Thus at $r=2b$ the difference from the translated carrier is less than $10^{-8}$ even adding (PA5). Its norm differs from one by at most $2D$. This proves (PA2). At the earlier times for the one-period version, the same finite-speed argument and (CB10) give the stated approximation.

## 3. Exponential time inside a finite volume

Here is a single event controlling **all** the drives and exterior choices in (PA1). Sum over unit cells at integer sites $x,y$, with $x$ meeting the initial support $X$. With $Z_{xy}$ of C in the physical, infinite medium, one has
$$
 \begin{split}
 \mathbb E\!\!\sum_{x:\,P_x X\ne0}\sum_{|y|_\infty\ge 1000A-1}
             e^{512\sigma |y|_\infty}Z_{xy}^2
     &\le (3A)^3\sum_{j\ge999 A}(24 j^2+2)e^{-500\sigma j}\\
     &< U^{-100}.
 \end{split}                                                       \tag{PA6}
$$
Indeed $|x|_\infty\le A/100$ and $d/2^{50}=1024\sigma$, giving the first inequality by (CA2). For the second keep half the exponential at the lower endpoint and bound the remaining sum by $10^4\sigma^{-3}$ by summing the geometric series and its first two derivatives. Use $\sigma A\ge 2^{40}n^{10}$, $d\ge U^{-1}$ and $A\le U$. Require this random sum to be at most one. Also require the initial clearance and homogeneous-coupling events in (CB9), whose intersection has probability at least $.992-U^{-400}$. Markov and a union bound give more than $.99$. This event uses the full medium only to certify estimates on all its restrictions. In particular each fixed-size result holds for the marginal law of the cut sample.

On this event, for every $\ell\ge1000A$,
$$
       \sup_{|g|\le1}
       \|1_{\{|x|_\infty>\ell\}}g(T)1_{J^\circ}(T)1_X\|
                    \le e^{-250\sigma\ell}.                        \tag{PA7}
$$
Use Cauchy–Schwarz on the matrix of local norms in (PA6), with $|y|_\infty\ge\ell-1$. This covers all Borel multipliers, in particular all time shifts in (PA3).

Use $v=1_{J^\circ}(T)u_b^\infty(0)$ and $\psi(t)=U_e(t)v$. Then $\|u_b^\infty(0)-v\|\le3e^{-2M}$ by (PA4), and the exterior norms of $\psi(t)$ in (PA7) are bounded by $3e^{-250\sigma\ell}$. The frequency bound makes $\psi(t)$ a strong solution. Take a spatial cutoff $\chi$ equal to one in radius $b$ and zero from $b+1$ on, with slope at most one. The cut semigroup acting on $\chi v$ differs from $\chi\psi(t)$ by at most $3t e^{-250\sigma b}$, by integrating the curl commutator of $\chi$ against that contraction semigroup. Only compactly supported interior states $\chi\psi(t)$ enter the generator calculation. Therefore for $0\le t\le e^{\sigma b}$,
$$
             \|u_b(t)-\chi\psi(t)\|
          \le 3e^{-2M}+3(1+t)e^{-250\sigma b}
          \le e^{-240\sigma b}.                                    \tag{PA8}
$$
Here $2M\ge db/1024$ and $\sigma b\gg1$ by (CA1). The norm of $\psi(t)$ is conserved. Its difference in norm from one is below $10^{-8}$ by (PA5). Removing its exterior at $1000A$ and applying (PA8) proves the first line of (PA1). The second follows directly from (PA7)–(PA8). The squared norm at either time $0,t$ differs from $\|v\|^2$ by at most $10e^{-240\sigma b}$ by the same bounds, which gives the assertion about total loss. For the one-period drive $3e^{-2M}$ in (PA8) can be replaced by $2\cdot10^{-9}$ using (PA5) and its one-period consequence. This proves part 3.

## 4. Errors and what the test can distinguish

**Proved, conditional on error budgets.** Let $\gamma$ bound the operator norm per unit time of an additional bounded dissipative term in the evolution, for example electric conductivity with $\|e^{-1}\sigma_{\rm cond}\|_\infty\le\gamma$ in the same time units. Allow also an extra unmodeled force with total time integral of energy norm at most $\beta$ from switch-on through measurement, and receiver error of norm at most $\epsilon_{\rm obs}$. In each predicted amplitude at time $t\ge0$, add at most
$$
          \epsilon_{\rm obs}+\beta+
              3(4+2\log(2+db))\,\gamma(t+b/32).                    \tag{PA9}
$$
For the one-period source replace the factor $4+2\log(2+db)$ by one and $b/32$ by $1/f$. Indeed a bounded added dissipative term gives another contraction. To see this, solve its variation-of-constants equation by iteration, absolutely convergent on bounded times by the exponential series. Uniqueness gives the semigroup law and differentiation at zero on the original domain gives the perturbed generator there. Conversely the integral term divided by time has its prescribed limit for every input, so both generator domains agree. Differentiating squared norms there gives contraction by dissipativity and density. The propagators differ by at most $\gamma$ times elapsed time by the same integral equation. Apply this to the drive with $\|v_e\|\le3$ and use contraction for the extra force. This also justifies the exterior damping example. A known scalar amplitude decay $-\gamma I$ acting on the **whole** state instead gives an exact calibration by multiplication by $e^{\gamma t}$ from the end of preparation. To compensate during preparation multiply the impressed current at negative time $s$ by $e^{-\gamma s}$. Electric-only loss generally need not obey that scalar law.

**Heuristic experimental interpretation.** One can check the onset of propagation, record the retained interior field energy as well as receiver energy, change the cut size or termination, and compare to the independently displaced control. In the ideal model an order-one energy stays near the preparation site for times exponential in sample radius, independent of the boundary, even though in the matched law it reaches the remote receiver on the travel time. A weak transmitted signal alone would not test (PA1). A coherent measurement can combine two real quadratures. A delayed source with a calibrated norm budget is covered by (PA9). Unknown coherent re-emission or arbitrarily long delayed fluorescence cannot be separated by these bounds alone. Even a small fixed uncalibrated loss rate can overwhelm the signal on the predicted time scales. The protocol does not supply that calibration, an experimental realization, or a way around the scale requirements of C′.

**Numerical.** [Finite tests](../code/drive.py) and [output](../data/drive.log) check the band multiplier against the time waveform, electric-only excitation, cutoff comparison with dissipative exteriors, the loss estimate and the scale margins. I subdivided the oscillatory integral to resolve the largest test order. The tiny negative values of out-of-band multipliers in that quadrature measure roundoff. Positivity follows from (PA3).
