# 4F. A fourth-order theorem for arbitrary separated stationary laws

**Proved.** The next result needs no independence, mixing, or nondegeneracy assumption, and permits singular diffraction. Its new restriction compared with Section 4 is that it tests the Lyapunov exponent in frequency. The remainder is for the **actual infinite-volume exponent**. The derivation uses a continuous change of variables and a harmonic test of the log transfer, independently of the arguments in Sections 3.2–4E.

## F1. Statement

Let $\nu=\sum_i\delta_{x_i}$ be any stationary point process on a line with positive deterministic minimum spacing, intensity $\rho>0$ and an exact gap about zero of radius $K$. We require $\nu-\rho\,dx$ to vanish in Fourier variables on $(-K,K)$ almost surely. This follows from the gap of its centered diffraction there: test the centered field against translates of any Schwartz function supported in frequency in the gap. The resulting values have variance and mean zero. It suffices to take a countable family of frequency cutoffs exhausting the interval and rational translates, then use continuity. For an ergodic process a gap on the punctured interval suffices. Indeed each low smoothing then has spectral support at zero only, so its stationary values coincide with all translates in mean square (the difference multiplies the spectral measure by $|1-e^{iqt}|^2$); ergodicity and centering make it zero.

Use $\nu_b=\nu*\rho_b$ with $\rho_b$ as in Section 2, for $b=0$ or nonoverlapping layers of thickness $b>0$. Let $F_b$ be the bounded stationary primitive
$$
             F_b'=\nu_b-\rho\,dx
$$
chosen to have no frequencies in $(-K,K)$ including zero. To construct it choose an even real Schwartz function $\psi$ with Fourier transform one near zero and supported strictly inside the gap, let $H$ be the Heaviside step with midpoint value at zero, and use $(H-H*\psi)*\nu_b$. The kernel has rapidly decreasing tails and its multiplier vanishes near zero. The gap proves the assertions, including boundedness by the local count bound. Uniqueness follows by the derivative equation and absence of a constant. Thus $F_b=F_0*\rho_b$.

For a bounded real stationary field $X$ write $\mathcal P_X$ for its spectral distribution **per physical length**, using
$$
 \mathcal P_X(q)=\int_{\mathbb R} e^{iqs}\mathbb E[X(0)X(s)]\,ds
   =\lim_{L\to\infty}\frac1L\mathbb E
          \left|\int_0^L e^{iqx}X(x)\,dx\right|^2.              \tag{4F.1}
$$
This means testing against smooth compact functions in $q$, without a $1/(2\pi)$ in the test integral. The equality follows by the triangular weight $1-|s|/L$ and the integrability of the test transform. The distribution is positive, i.e. a locally finite measure (its action on a compact set is bounded in the supremum norm by testing a positive majorizing cutoff). An atom from a mean at $q=0$ is harmless. Use the same limit for bounded stationary marks on uniformly separated points. It exists since in the double sum tested with a rapidly decreasing distance kernel one can first allow the second point anywhere at cost $O(1/L)$ by the boundary tail bound. The remaining expected sum is proportional to length by stationarity.

Use
$$
   -u''+W\nu_b u=k^2 u,\quad p^2=k^2-\rho W,\quad
     W=\begin{cases}w& b=0,\\-b\lambda k^2& b>0.\end{cases}
$$
The exponent $\gamma$ is the expected limiting log norm per length, the amplitude convention. Equivalently use $\lim L^{-1}\mathbb E\log\|T_{0,L}\|$ in equal-lead coordinates. This exists by subadditivity and uniform local bounds. For ergodic laws it is the almost sure exponent, as detailed below.

Put $k=\kappa t$ and let the test $\varphi(t)$ have compact support in $t>0$. All integrals below are in $dt$, with slopes for pulling back a measure included. Then
$$
 \boxed{\displaystyle
 \int\varphi(t)\gamma(k^2)\,dt
      =\int\varphi(t)\frac{W^4}{8p^2}\,
                       \mathcal P_{F_b^2}(2p)\,dt+\mathcal E.}   \tag{4F.2}
$$
In the last integral $p=p(\kappa t)>0$. The interpretation of $\mathcal P(2p)\,dt$ for any measure $\mathcal P(dq)$ is to substitute the inverse $t=t(q)$ and multiply by $dt/dq$. The test is smooth, and the estimate holds in the following regimes.

1. **Weak scattering.** Take $\kappa=1$, $\operatorname{supp}\varphi\subset(0,K/2)$. As $w\to0$ or $\lambda\to0$ respectively, $\mathcal E=O_\varphi(|w|^5)$ or $O_\varphi(|\lambda|^5)$. Here $p$ can be replaced throughout the leading integral by $k$, at the cost of another error of this order. Indeed the change of variables differs from the unperturbed one by first order with one derivative on a compact frequency range, and the measure has finite mass there.
2. **Fixed contrast layers.** Take any fixed $-1<\lambda<\infty$, $b>0$, and $\kappa\downarrow0$. Then $p=k\sqrt{1+\rho b\lambda}$ and $\mathcal E=O_\varphi(\kappa^7)$. For example if $\mathcal P_{F_0^2}$ has a continuous density approaching $s>0$ at zero from the right, the answer in this regime is
$$
        \kappa^6\,\frac{b^4\lambda^4 s}{8(1+\rho b\lambda)}
                      \int t^6\varphi(t)\,dt+o(\kappa^6).
                                                               \tag{4F.3}
$$

In both regimes the exact thickness factor is
$$
 \boxed{\displaystyle
    \mathcal P_{F_b^2}(q)
      =\operatorname{sinc}^2(q b/2)\,\mathcal P_{F_0^2}(q)
      =\frac{4\,\operatorname{sinc}^2(q b/2)}{q^2}
          \mathcal P_{\nu F_0^{\rm mid}}(q),
                       \qquad 0<q<K .}                         \tag{4F.4}
$$
Here $F_0^{\rm mid}$ means the midpoint of its left and right values at each point. Thus a nonnegative smooth window seeing positive mass of this marked diffraction, away from any form-factor zeros, has a strictly positive leading weak-scattering term. No positivity of this extra spectrum is assumed as a consequence of stealth. In particular the theorem does not conclude pointwise positivity from a positive window average.

For (4F.4), apply the derivative identity $(F_b^2)'=2 F_b(\nu_b-\rho\,dx)$ with the midpoint convention at jumps. Between the two ends of a layer about $x_i$ the field is
$F_0^{\rm mid}(x_i)+(b^{-1}-\rho)(x-x_i)$
by averaging the sawtooth primitive. The $F_b\,dx$ term tests to zero on the gap. In the product $F_b\nu_b$ the slope term is a common translated shape summed over unmarked points, which likewise vanishes there. Thus differentiation in the gap identifies the Fourier transform of $F_b^2$ with that of the marked measure times the stated sinc and the factor of modulus $2/q$. This identity passes to spectral measures by smoothing with any compact smooth frequency cutoff in the gap, taking expected squares, and using (4F.1). In detail a Schwartz convolution multiplies the limiting spectral measure by the squared transform modulus: one can commute the convolution past the spatial truncation in (4F.1) at bounded unnormalized Fourier-amplitude cost from the two ends, then use Cauchy–Schwarz in the tested square. This proves the factor even for singular measures.

To verify the almost sure convention, on integer lengths the liminf of the normalized log norm is invariant under every real translation by the uniform endpoint bounds (for any fixed length of the extra portions). Hence for an ergodic law it is a constant. Use the greedy good-block proof of Section 3.1 with the decreasing bad events $B_m$ there. It needs only that their upper frequencies go to zero. For any nonnegative $f$ sampled by a measure-preserving shift,
$$
    \mathbb P\left(\sup_{n\ge1}n^{-1}\sum_{i=0}^{n-1} f_i>\delta\right)
                                \le \mathbb E f/\delta .
$$
For a supremum up to $r$, among $N$ possible starting sites scan from the left, skipping the length of a witnessing interval at each success. The disjoint selected intervals contain all successful starts and use at most the first $N+r$ sites. Their length is bounded by the sum there divided by $\delta$. Take expectation, let $N\to\infty$, then $r\to\infty$. Apply to $f=\mathbf1_{B_m}$ and use monotonicity in $m$. This proves almost sure convergence by the argument in Section 3.1 without requiring that the unit shift be ergodic. Arbitrary lengths follow by the local bounds.

## F2. An exact reduction with bounded coefficients

Let $z=t+i y$ in a thin upper strip over a compact interval containing the test support. For weak scattering choose this interval inside $(0,K/2)$. Analytically continue $k=\kappa z$, $W$ as above and $p=\sqrt{k^2-\rho W}$ from their positive-$p$ real values. In both regimes $|p|\asymp\kappa$, $\operatorname{Re}p\asymp\kappa$, $\operatorname{Im}p\asymp\kappa y$, and $2\operatorname{Re}p$ stays uniformly below $K$. In the layer case use $1+\rho b\lambda>0$ by nonoverlap. Write
$$
 J=\operatorname{diag}(1,-1),\quad
 N=\begin{pmatrix}1&1\\-1&-1\end{pmatrix},\quad
 U=N/(2i),\quad X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad F=F_b .
$$
The traveling coordinates $Y=C^{-1}(u,u'/p)^T$ of Section 2 satisfy
$$
          dY=ipJY\,dx+(W/p) UY\,dF .
$$
Set $Y=(1+(W/p)U F)Y_1$. This matches the jumps exactly since $U^2=0$. Within intervals, direct multiplication gives
$$
          Y_1'=\left(ip J+W X F+\frac{i W^2}{2p}N F^2\right)Y_1. \tag{4F.5}
$$
Indeed $i[J,U]=X$, $-i U J U=iN/2$. This equation has bounded coefficients and the transformed solution is continuous across atoms. Use either side values for the change of coordinates at cuts, consistently.

Make a second change $Y_1=\exp(W V)Y_2$ with zero diagonal in $V$ and
$$
      V_{12}=(\partial_x-2ip)^{-1}F,\qquad
      V_{21}=(\partial_x+2ip)^{-1}F .
$$
These inverses on $F$ are well defined and uniformly bounded, analytic in the strip and across the bottom. In the Fourier convention of Section 1 multiply $(i q\mp2ip)^{-1}$ by a smooth high-pass factor zero on a neighborhood of the two possible real singular frequencies and equal to one on $|q|\ge K$. The product and its first $q$ derivative are uniformly square integrable. Its inverse transform is integrable by Cauchy–Schwarz with weight $(1+x^2)^{-1}$. The same estimates on a complex neighborhood give analyticity in this kernel norm. The gap of $F$ gives $V'=[ipJ,V]+X F$, in particular the entries have bounded absolutely continuous representatives on finite intervals.

The exact resulting equation $Y_2'=(ipJ+L)Y_2$ has stationary coefficients satisfying, with $\epsilon=W^2/p$, $h=\sup|W|$ and $\epsilon_0=\sup|\epsilon|$ on the strip,
$$
     \|L\|\le C\epsilon_0,\qquad
      L_{12}=i\epsilon F^2/2+O(\epsilon_0 h),\qquad
      L_{21}=-i\epsilon F^2/2+O(\epsilon_0 h).                \tag{4F.6}
$$
To check the errors, in the conjugation of $ipJ+W X F$ the linear term cancels and the quadratic term is a commutator of two off-diagonal matrices divided by two, hence diagonal. Higher terms are bounded by $C|W|^3$ by the exponential series and the boundedness of $V,V',p$. Conjugating the last term of (4F.5) costs $C|\epsilon W|$. This proves (4F.6), since $p$ is bounded. For real frequencies $L_{22}$ is purely imaginary: in traveling coordinates the original flow preserves the form $J$, the two changes preserve it as well ($U,V$ have imaginary diagonals and conjugate off-diagonals), and one differentiates that identity. All coefficients of $L$ extend analytically across the real interval with uniform bounds.

## F3. A harmonic test of the real exponent

Use the physical solution from $u(0)=1$, $u'(0)=-ik$. Write $a(x),b(x)$ temporarily for its two components in the **host** traveling coordinates, so $u=a+b$, $u'=ik(a-b)$; these symbols are unrelated to geometrical parameters. For $y\ge0$ the flux $\operatorname{Im}(\bar u u')$ starts at $-\operatorname{Re} k$ and is nonincreasing, by (3.4) with energy $k^2$. For any $p$ with positive real part the corresponding pair $a_p,b_p$ gives flux
$$
      \operatorname{Re}p (|a_p|^2-|b_p|^2)
                    -2\operatorname{Im}p\,\operatorname{Im}(\bar b_p a_p).
$$
Consequently $|a_p|\le C|b_p|$ in our sectors and $|b(x)|\ge\operatorname{Re} k/|k|$ by completing the square in host coordinates. The $p$ and host coordinates are uniformly equivalent. Both gauge changes tend uniformly to identity because $h/\kappa\to0$. Thus the lower component of $Y_2$ is comparable in modulus to $|b(x)|$ and the ratio $r=(Y_2)_1/(Y_2)_2$ is uniformly bounded along the **actual** solution. At fixed length $T$ the function
$$
          u_T(z)=T^{-1}\mathbb E\log|b(T)|
$$
is harmonic up to the bottom interval by analytic dependence and nonvanishing. Uniform bounds for its local harmonic identities follow from the flux lower bound and the transfer upper bounds. In particular $|u_T|\le C$ for $T\ge1$ throughout the strip by (4F.6). On the real interval $u_T\to\gamma(k^2)$ by the equal-lead formula (3.2), since $\log|b(T)|$ differs from log norm by at most $\log 2$.

Put $\delta=2\operatorname{Im}p>0$. The ratio solves
$$
  r'=2ip\,r+L_{12}+(L_{11}-L_{22})r-L_{21}r^2 .
$$
We have $|r(x)|\le C(e^{-\delta x}+\epsilon_0/\delta)$ by variation of constants and its uniform bound. In particular, with constants uniform on the strip, for $y>0$
$$
 r(x)=\int_{-\infty}^x e^{2ip(x-s)} L_{12}(s)\,ds
       +O\left(\epsilon_0^2/\delta^2+
              e^{-\delta x}(1+\epsilon_0/\delta+\epsilon_0 x)\right).
$$
For the two terms involving $r$ in the integral use $|r|^2\le C|r|$ and the preceding decay-plus-error bound. The extra integral before zero costs $C\epsilon_0 e^{-\delta x}/\delta$. These estimates remain valid even when $\delta$ is much smaller than $\epsilon_0$.

The log derivative of the lower component is $-ip+L_{22}+L_{21}r$. Integrate, use comparability at both ends, and take expectations using stationarity. With $C_2(s)=\mathbb E[F^2(0) F^2(s)]$ we obtain the bound
$$
 \begin{split}
 \limsup_{T\to\infty}|u_T(z)-\operatorname{Re}H(z)|
       &\le C\left(\frac{\epsilon_0^3}{\delta^2}
                           +\frac{\epsilon_0^2 h}{\delta}\right),\\
 H(z)&=-ip+\mathbb E L_{22}+
             \frac{\epsilon^2}{4}\int_0^\infty
                              e^{2ip s}C_2(s)\,ds .           \tag{4F.7}
 \end{split}
$$
The second error comes from replacing the two coefficients by (4F.6). The decaying initial terms have zero limiting average at each $y>0$. This computation uses neither factorization of correlations nor a stationary choice of initial direction.

Choose a smooth cutoff in $y$ supported within the strip, one near zero. Multiply it by
$\Phi(t,y)=y\varphi(t)-y^3\varphi''(t)/6$
and keep the name $\Phi$. Then $\Delta\Phi=O(y^3)$ near zero, and the bottom pairing of any smooth harmonic function $u$ with $\varphi$ equals $-\int u\,\Delta\Phi\,dt\,dy$ by integration by parts. Apply first to $u_T$. In passing to the limit one may use the limsup bound (4F.7) inside this integral: for each set of parameters the integrable majorant follows from $|u_T|\le C$, $|H|\le C(1+1/y)$ and the vanishing of $\Delta\Phi$. Equivalently use Fatou on the majorant minus the absolute difference. This bounds the total error by
$$
       C_\varphi(\epsilon_0^3/\kappa^2+\epsilon_0^2 h/\kappa),
$$
of the orders asserted in F1. For the first two terms of $H$ the bottom real part is zero. For the last term truncate the $s$ integral at a finite upper limit and use the same harmonic identity, then send the limit to infinity by the same majorant. Its real boundary pairing tends to the first integral on the right of (4F.2) by (4F.1), evenness of $C_2$, and the smooth compact test after changing variables to $2p$. This proves (4F.2). In the fixed-contrast case use $h=O(\kappa^2)$ and $\epsilon_0=O(\kappa^3)$. No regularity of the spectral distribution at zero was used for the $O(\kappa^7)$ remainder.

**Numerical.** [check_universal.py](../scripts/check_universal.py) tests the two continuous changes of variables, flux inequalities and harmonic pairing including narrow poles. It also uses a periodic sample with a single resonant Fourier mode in the window. The predicted integrated coefficient is checked there from the area under the narrow periodic stop band by exact finite-period transfer, both for points and for layers. See [the output](../data/check_universal.txt). This last test concerns an atom in (4F.1), where a density-only formulation would fail.
