# A fixed compact source in ordinary sphere disorder

**Theorem F (proved).** Take the stationary thinning of Poisson centers in [X](rayleigh.md), or any of its local Poisson rules with the stated symmetries. Fix $0<\delta\le M-1$, let $n=\sqrt{c(\delta)}$ be the static effective index in [U](velocity.md), and keep **one fixed input** $\xi_q=\xi_{q,0,v}$ from [K](threshold.md), $q=0,1$. Thus for $q=1$ this is a compact electric-displacement excitation satisfying both divergence constraints, with support, profile of displacement and energy bounds independent of time and frequency. Use $U(t)=\exp(2\pi i tT)$, $d_q=3+2q$. For the physical excitation $d_q=5$.

1. Almost surely, for every fixed $v$ simultaneously, the local magnetic-probe spectral law and its electric counterpart obey
$$
  \lim_{f\downarrow0}f^{-d_q}\|1_{(0,f]}(T)\xi_q\|_W^2
                         =\frac{4\pi n^3}{3d_q}.                    \tag{F16}
$$
This is the mass in a specified probe, not a trace or a claim of absolute continuity.
2. For a fixed smooth $\varphi$ compactly supported away from zero, or a bounded interval indicator supported away from zero, let $\Psi(t)=U(t)\varphi(T/f)\xi_q$. For every $\epsilon>0$ there are $C<\infty$, $a>0$ so that with probability at least $1-\epsilon$ at each sufficiently small $f$, the following holds for **every** $C/f\le t\le a/(\delta^2 f^4)$ and real test $g$ of bound and Lipschitz constant at most one:
$$
 \begin{split}
 \bigg| f^{-d_q}\int g(x/t)|\Psi(t,x)|_W^2\,dx
 -\frac{n^3}{2}\sum_{\sigma=\pm1}\int_0^\infty u^{2+2q}|\varphi(\sigma u)|^2\,du
     \int_{\mathbb S^2} g(-\sigma\omega/n)
                  (1-|v\cdot\omega|^2)\,dS(\omega)\bigg|
                          \le\epsilon .                            \tag{F17}
 \end{split}
$$
Here $dS$ has mass $4\pi$. The angular pattern is the transverse projection of a dipole. The formula is for the **total field energy**.
3. For $J=\mathbb R$ (unfiltered) or $J=(0,b)$, $b>0$ fixed, let $\Psi_J(t)=U(t)1_J(T)\xi_q$. For every $\eta>0$, $\alpha>0$, almost surely for **all sufficiently large times**
$$
 \int_{\{\,||x|-t/n|\le\alpha t\,\}}|\Psi_J(t,x)|_W^2\,dx
                 \ \ge\ c_\eta(\delta^2 t\,(\log t)^{1+\eta})^{-d_q/4}.
                                                                        \tag{F18}
$$
The constant can depend on $\alpha$ and the fixed data. At each large $T_0$, with probability $\ge1-\epsilon$, throughout $[T_0,2T_0]$ we can omit the logarithm, changing the constant. For the moment
$\mathcal M_s(t)=\int (1+|x|)^s|\Psi_J(t,x)|_W^2\,dx$, $s\ge0$, it follows that
$$
 \begin{split}
  \liminf_{t\to\infty}\frac{\log\mathcal M_s(t)}{\log t}
                              &\ge s-d_q/4\quad\text{almost surely},\\
  \sup_{t\ge0}\mathcal M_s(t)&=\infty\quad\text{almost surely if }s\ge d_q/4,\\
  \mathbb E\mathcal M_s(t)&\ge c_s t^{s-d_q/4}
                         \quad\text{for all sufficiently large }t .  \tag{F19}
 \end{split}
$$
These statements are for each choice of the fixed data. One can use the time average over $[0,t]$ in the first and third lines by restricting to $[t/2,t]$.

In particular the spatial **second moment** of a fixed physical pulse in the unmodulated sphere packing is unbounded and grows at least as $t^{3/4}$ up to logarithms, without absorption, delayed radiation or boundary reflection. The transported fraction established by (F18) tends to zero. These results constrain confinement at the low-frequency end. A narrow pulse restricted to a fixed positive band separated from zero is a different test. They do not decide the long-time diffusion of that band.

## 1. Uniform probability budget from U

One feature of the proof of [U](velocity.md) is useful here. For any **fixed** input and accuracy as in (U1), and a chosen time interval
$$
    C/f\le t_1\le t\le t_2\le 1/(K_1\delta^2 f^4),\qquad t_2/t_1\le2,
$$
the failure probability is bounded by
$$
           C_\epsilon(\gamma+\delta^2 f^4 t_2),\qquad
           \gamma=\delta^2 f^2 (1+\log N)^3                          \tag{F20}
$$
for all sufficiently small $f$. Here $N$ is as in U and all constants may depend on the fixed input and filter. Indeed all deterministic errors there are made smaller than their fixed tolerance by choosing $C$ sufficiently large and $f$ sufficiently small. In (U6) apply Markov on the geometric time grid starting at $t_1$ with the chosen fixed ratio, now with only boundedly many points. The proof by net and finite speed has no further probability cost. For an interval filter sum the two corresponding estimates for smooth filters as in the sharp-filter step there. For $t_1=C/f$ and unrestricted ratio use instead $C_\epsilon(\gamma(1+\log N)+\delta^2 f^4 t_2)$, exactly as in U. This also explains why a fixed nonzero failure budget in the theorem does not have to be summed over infinitely many scales.

We will apply U with a smooth compact magnetic input $h$ which need not be transverse, and a filter zero near zero. Replace its Fourier transform on the right by $P_T(k)\widehat h(k)$, where $P_T(k)=I-k k^T/|k|^2$. This is justified on the operator side too. The removed longitudinal part is in the static kernel for every realization, and projection commutes with dilation. The transverse projection can be approximated in $L^2$ by compact smooth transverse data. To see this, cut its Fourier transform smoothly away from both zero and infinity, then invert the curl on that compact annulus by its transverse symbol. The potential obtained is rapidly decreasing with all derivatives. Cut it off on increasing balls and take its curl to obtain the approximation. The two errors in the energy tests are controlled by Cauchy–Schwarz and the bounded filter, including on the Fourier side by Parseval. This argument also allows complex inputs of arbitrary fixed norm and fixed filter bounds by rescaling. For piecewise data $s^q 1_I(s)$ on a bounded interval $I$ away from zero, the endpoint approximation in U works unchanged by multiplying with a smooth compact function equal to $s^q$ there. Thus (F20) still applies with changed fixed constants and arbitrary fixed accuracy.

## 2. Shrinking the preparation relative to a wavelength

The estimate of Kang and Kim, [Theorem 3.1, (3.2)](https://arxiv.org/pdf/1011.3874v2), used in (K5) includes a Hölder seminorm with some exponent $\zeta>0$ depending only on $M$ here. With exactly the verification in [K, Section 1](threshold.md), for unit vectors of spectral support $0<|T|\le L f$, the magnetic field therefore satisfies
$$
 \sup_{|x|\le r/f}|H(x)-H(0)|\le C_{M,L} f^{3/2} r^\zeta
                      \qquad (0<r<1/(2L)).
$$
Fix $L>1$ larger than the absolute filter support. For $r$ as above and $0<f<r$, introduce the magnetic input
$$
      m^{(r)}_f=( (f/r)^3\phi(f\,\cdot/r)v,0).
$$
Both its averaging density and that of $m_{0,v}$ have mass one and support in $|x|\le r/f$. On the spectral interval the norm of the projected difference is at most $2C_{M,L} f^{3/2} r^\zeta$ by duality. Also the projected norm of either input is at most $C_{M,L}f^{3/2}$ by (K5). This is what permits approximation **relative to the small signal**. The total norms of the two preparations would give no such approximation.

Apply the extension of U just proved to $h=r^{-3}\phi(\cdot/r)v$ and filter $s^q\varphi(s)$. Its magnetic input of wavelength scale is $f^{-3/2}m^{(r)}_f$. In the evolved field this differs from $f^{-d_q/2}\Psi(t)$ by at most $C r^\zeta$ in norm, uniformly in time and the dielectric, by the projected difference and spectral calculus. For the energy tests this still costs at most $C' r^\zeta$ by the projected norm bounds. On the Fourier side $P_T(k)\widehat h(k)=\widehat\phi(r k)P_T(k)v$, with $\widehat\phi(r k)\to1$ uniformly on the bounded annulus in the integral. Change variables to $k=n u\omega$. Taking $r$ small enough for the chosen accuracy and **keeping it fixed** when applying U proves (F17), with the additional probability bounds (F20). The same proof works for any real smooth compact averaging profile of integral one, using its support radius and $L^1$ norm in these estimates.

Take $g=1$ and $\varphi=1_{[\lambda,1]}$, $0<\lambda<1$, in (F17). Since $\int_{\mathbb S^2}(1-|v\cdot\omega|^2)\,dS=8\pi/3$, the answer is $4\pi n^3(1-\lambda^{d_q})/(3d_q)$ up to the chosen error. By (K5) the missing positive part below $\lambda f$ costs $O(\lambda^{d_q})$ in the scaled squared norm. Use (F20) at $t_1=t_2=C/f$. For each fixed accuracy the failure probabilities sum on $f=(1+1/k)^{-j}$ for integers $j\ge1$ and fixed integer $k\ge1$. Use a countable sequence of accuracies tending to zero, with the corresponding $\lambda$, then all $k$. Almost sure convergence along these meshes gives convergence at all $f\downarrow0$ by monotonicity of the cumulative measure and $(1+1/k)^{d_q}\downarrow1$. Using a countable dense set of $v$ gives the simultaneous assertion by the uniform quadratic form upper bound (K5). This proves (F16), including possible atoms.

## 3. Recovering the unfiltered front

Take a nonzero smooth filter with values in $[0,1]$ compactly supported in $(1,2)$. On the right of (F17) test with a nonnegative Lipschitz function of velocity which is positive everywhere on the sphere of speed $1/n$, vanishing outside its $\alpha/2$ neighborhood and bounded with Lipschitz constant at most one. For example use
$\min(1,(\alpha/2-||z|-1/n|)_+)$.
With a sufficiently small fixed tolerance, throughout $T_0\le t\le2T_0$ the norm of $\Psi(t)$ on that spatial shell is at least $c f^{d_q/2}$ except with probability $\le C(\gamma+2\delta^2 f^4 T_0)$ by (F20), provided $fT_0\ge C'$ and $2\delta^2 f^4 T_0\le1/K_1$.

For $2f<b$ when needed, $\Psi(t)=\varphi(T/f)\Psi_J(t)$. The operator from outside the $\alpha$ shell to inside the $\alpha/2$ shell has norm $O_l((ft)^{-l})$ for every $l$, by Fourier inversion and finite speed, integrating only $|s|\ge\alpha ft/2$ in $U(s/f)$. On the larger shell the operator norm is at most one. Consequently
$$
 \|1_{\{||x|-t/n|\le\alpha t\}}\Psi_J(t)\|_W
                   \ge c f^{d_q/2}-C_l(fT_0)^{-l}
$$
on the same event. This step uses the filter **after propagation**, so components of the broadband pulse at other frequencies cannot cancel the signal everywhere in the enlarged shell.

For a fixed failure probability choose $f=(a/(2\delta^2T_0))^{1/4}$ with fixed $a>0$ small enough. For the almost sure statement use $T_0=2^j$ and $f=(j^{-1-\eta}/(2\delta^2T_0))^{1/4}$. In both cases $f\to0$, $f T_0\to\infty$, the error with $l=4$ is $o(f^{d_q/2})$ and the time restrictions hold eventually. In the second case $\gamma=O_\delta(2^{-j/2}(1+j)^3)$ and the probability bound is summable in $j$. This proves (F18) by a union bound on all sufficiently late intervals and passage to the limit. The almost sure conclusion can be taken simultaneously for all $\eta,\alpha>0$ by taking countably many values decreasing to zero.

Choose $\alpha<1/(4n)$ so all observation distances are proportional to time. The lower power and expectation in (F19) follow directly. At the borderline $s=d_q/4$, for every $\epsilon>0$ the fixed-probability version on dyadic intervals shows that with probability at least $1-\epsilon$, **infinitely many** of these shells carry a moment bounded below by some $b_\epsilon>0$. Indeed each union over arbitrarily late intervals has at least this probability. Intersecting their decreasing sequence requires no independence. On this event the compactness and bounded time shift argument of [K, Section 4](threshold.md) applies. If the supremum were finite, each new shell could be shifted to restore an earlier finite collection at arbitrarily small cost, retaining a fixed positive moment in a slightly enlarged shell by finite speed. This contradicts boundedness. Letting $\epsilon\to0$ proves the almost sure assertion at equality too.

**Numerical checks.** [front.py](../code/front.py) and [output](../data/front.log) test the two angular moments, spectral powers for the homogeneous radial probes, the comparison of averaging scales and the asymptotic budgets for the time and leakage estimates. They do not test the stochastic limit by simulation.

## 4. Corollary for arbitrary finite-range laws

**Proved.** Under the more general assumptions of [Z](low-fields.md) one still has (F16) and an unbounded second spatial moment for the physical compact pulse, almost surely. More precisely (F18)–(F19) hold with $d_q/4$ replaced by $2d_q/5$ and $\delta^2$ replaced by one. In particular for the electric excitation the second moment conclusion here is the **supremum** assertion at equality. No representation by a local rule on independent input variables is needed.

We give the alternative input to Sections 1–3. For a fixed smooth compact transverse magnetic preparation at the wavelength scale and a fixed smooth filter $\varphi$ supported away from zero, the squared filtered norm differs from its constant-effective-dielectric value by $O_{\varphi,h}(f)$ in expected absolute value. Indeed use (Z16) for the autocorrelation at $t=s/f$ and integrate against the Fourier transform of $|\varphi|^2$. For the constant field the value is given by (U1) at $g=1$ exactly, by direct Fourier transformation. Also for any fixed $\alpha>0$, at $T_0\le t\le2T_0$, if $fT_0$ is sufficiently large, the filtered field lies up to any chosen small fixed norm error inside $||x|-t/\sqrt c|\le\alpha t/2$, simultaneously except with probability
$$
                        C_{\rm err}\big(f+T_0 f^{5/2}\big).
$$
For this, use the time inversion of $\varphi(T/f)$ truncated at $|s|\le B$ in $U(s/f)$, losing at most the fixed error by the rapidly decaying transform and unitarity. Apply (Z16) over $|t|\le 2T_0+B/f$ and Markov. The corrected fields in the integral are supported in a shell with absolute thickness parameter $(A_0+B)/f$ about the indicated radius as in (Z2). These arguments hold for complex inputs by applying (Z16) separately to real and imaginary parts. They require no angular assertion.

The transverse approximation of Section 1 and magnetic averaging of Section 2 are deterministic. They transfer the two preceding fixed-accuracy statements to the small signal, with the same probability powers. The sharp interval approximation for the mass uses a smooth cutoff of small fixed width about the endpoints. Its effective mass is small by the radial integral, so the actual mass there is small outside a set of probability $O_{\rm err}(f)$ by the smooth-filter estimate and Markov, as at the end of U. This cost is summable along the geometric sequences for (F16). For (F18) use a nonzero smooth filter exactly as in Section 3. Now take $f=(a/(2T_0))^{2/5}$ or $f=(j^{-1-\eta}/(2T_0))^{2/5}$. Again $(f T_0)^{-4}=o(f^{d_q/2})$ and the probability budget in the second case is summable. This proves the corollary by the same arguments including the compactness argument at equality.
