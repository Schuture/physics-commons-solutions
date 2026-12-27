# 56. Exact exponents of mean power and fractional transmission moments

**Proved, with Sections 57–58.** This strengthens (D1) and (7.1). It quantifies the contribution of rare samples. In the small-scattering regimes below, **the mean transmitted power decays with an exponential rate asymptotic to half the Lyapunov exponent for amplitude**. In particular it has about one quarter the rate for typical power. In the line example we also get an exact relation between different moment rates at fixed parameters.

## 56.1 The result

Take any of the following one-channel problems.

* The point or slab problem of Sections 1–4 under the conditions of (4.1), including its fixed-contrast slab low-frequency limit. This also includes the absolutely continuous diffraction version of Section 15.1 under its stated restrictions.
* The stacks of Section 5 in any of (6.3), (6.5), (6.7) under the corresponding assumptions, including normal Maxwell transmission in three dimensions for either polarization. Take a fixed crossing angle when an angle parameter occurs.

Use the small parameter $\epsilon$ from Section 4 or 7, and the almost sure log **amplitude** loss $\gamma$. At all sufficiently small $\epsilon>0$ the limit
$$
       R(q)=-\lim_{n\to\infty}\frac1n\log\mathbb E|t_n|^q
                                                              \tag{56.1}
$$
exists for every real $q\ge0$. Length is measured in the same units as in the respective rate formulas. For any fixed $q$,
$$
 \boxed{\displaystyle
    R(q)=\gamma
       \begin{cases}
           q-q^2/2+o(1)&0\le q\le1,\\
           1/2+o(1)&q\ge1
       \end{cases}
          \qquad(\epsilon\downarrow0).}                        \tag{56.2}
$$
In the line example, at fixed small parameters the exact identity
$$
                   R(q)=R(1)\qquad(q\ge1)                    \tag{56.3}
$$
holds with **no** remainder. Neither (56.1) nor (56.3) specifies a prefactor of the exponential. In particular subexponential factors may depend on $q$. At fixed parameters in all these problems
$$
       -\limsup_{n\to\infty}\frac1n\log|\mathbb E t_n|
                              \ \ge\ R(1)                    \tag{56.4}
$$
by the triangle inequality. Thus for example the coherent extinction lower bound on the line for the layers is
$$
          \frac{b^4\lambda^4\mathcal S_D(0)}{16(1+2b\lambda)}
                         k^6+o(k^6)
$$
as $k\downarrow0$ at fixed nonzero contrast, with notation of (4.2). For the Maxwell stack the corresponding lower bound at normal incidence is $\mathcal S_C(0) k^2/(16m^2)+o(k^2)$. Cancellation of complex phases can increase the rate beyond this bound.

For the line another consequence concerns probabilities of unusually transparent samples. For $X_n=-\log|t_n|\ge0$,
$$
 \lim_{u\downarrow0}\liminf_{n\to\infty}
       -n^{-1}\log\mathbb P(X_n\le un)
   =\lim_{u\downarrow0}\limsup_{n\to\infty}
       -n^{-1}\log\mathbb P(X_n\le un)
   =R(1).                                                     \tag{56.5}
$$
Indeed $\mathbb P(X_n\le un)\le e^{un}\mathbb E e^{-X_n}$. In the other direction use $\mathbb E e^{-qX_n}\le\mathbb P(X_n\le un)+e^{-qun}$ with $qu>R(1)$ and $q\ge1$.

We first analyze an angular integral. Section 57 proves its product bounds on the line, and Section 58 calculates the rates in both settings. No independent-phase assumption is made.

## 56.2 Angular moments and a boundary derivative

Write $T$ for a real two-by-two matrix of determinant one, $x=\log\|T\|\ge0$, $v(t)=(\cos t,\sin t)^T$, and set
$$
         J_s(T)=\int_0^\pi \|T v(t)\|^{-s}\frac{dt}{\pi}.
$$
For $0\le s\le1$ we have with absolute comparison constants
$$
       J_s(T)\asymp e^{-s x}
                 [1+\min(x,(1-s)^{-1})],\qquad
              J_{2-s}(T)=J_s(T) .                             \tag{56.6}
$$
Use infinity at $s=1$. In singular coordinates let $y=\log\|Tv(t)\|$ with $\|Tv(t)\|^2=e^{-2x}\cos^2 t+e^{2x}\sin^2 t$. For $x>0$ the image of $e^{-y}dt/\pi$ is
$$
         \frac{2e^{-x}}{\pi}
           \frac{\mathbf1_{\{|y|<x\}}\,dy}
                {\sqrt{(1-e^{-2(x+y)})(1-e^{-2(x-y)})}} .     \tag{56.7}
$$
This follows by differentiation on the two half intervals. It proves symmetry, and (56.6) follows by integrating against $e^{(1-s)y}$. For $x\ge1$ the denominator is comparable to one except within one unit of the ends where it is comparable to the square root of distance. The exponential varies by a factor at most $e$ on a unit interval. For $x\le1$ use $|y|\le1$, also covering $x=0$. In particular $J_s(T)\le1$ on $0\le s\le2$ by the endpoints and Hölder. Another consequence for $0\le s\le1$ is
$$
     J_s(T_2 T_1)\ \ge\
        c\,\frac{J_s(T_1)J_s(T_2)}
                {1+\min(\log\|T_1\|,\log\|T_2\|)}.           \tag{56.8}
$$
Indeed the right-hand profile of (56.6) is decreasing up to an absolute factor. For $s\le1/2$ the bracket lies between 1 and 3, and for $s\ge1/2$ an increase $h\ge0$ in $x$ multiplies the profile by at most $(1+h)e^{-h/2}$. Use submultiplicativity of the norm and (56.6) at the sum. Multiplying on either end by a matrix with log norm $\le h$ changes $J_s$ by factors between $e^{-s h}$ and $e^{s h}$. For the right end this follows also by taking transposes in singular coordinates.

For the line take $T_n=B_{n-1}\cdots B_0$ from D1 of Section 4D. At fixed physical parameters and $p>0$ it can replace $|t_n|^{-1}$ by its norm up to bounded factors by (3.2) and the endpoint changes of D3. Write $Z_n(s)=\mathbb E J_s(T_n)$. Section 57 proves the following with a **single** constant $C_\epsilon$ at those parameters, uniform in $0\le s\le1$ and in $m,n\ge1$:
$$
           C_\epsilon^{-1} Z_n(s)Z_m(s)
           \le Z_{n+m}(s)\le C_\epsilon Z_n(s)Z_m(s) .
                                                               \tag{56.9}
$$
Consequently the limit $P(s)=\lim n^{-1}\log Z_n(s)$ exists and
$$
            |\log Z_n(s)-nP(s)|\le\log C_\epsilon.             \tag{56.10}
$$
Indeed the upper bound gives subadditivity after adding $\log C_\epsilon$ to the logs. Apply both bounds at multiples of $n$ to see (56.10). By (56.6), (56.1) exists with $R(s)=-P(s)$ for $s\le1$ since $x_n=\log\|T_n\|\le C\epsilon n$. The function $P$ is convex, nonincreasing and Lipschitz on $[0,1]$, also by the equivalent limit for $e^{-s x_n}$.

Here the uniformity of (56.10) in $s$ has a useful implication. We show that the left derivative $P'(1-)$ vanishes. In the joint measure of labels and initial angle reweighted by $e^{-y}/Z_n(1)$, with $y=\log\|T_n v(t)\|$, take a subsequential limiting distribution $\mu$ of $y/n$, which stays in a fixed compact interval. This measure has **no atoms off zero**. Indeed conditionally on $T_n$ its prelimit is (56.7) normalized by $J_1$. If $x_n\ge \delta n$, the mass in an interval of length $b$ in $y/n$ is bounded for large $n$ by $C(bn+1)/(\delta n)$ using (56.6)–(56.7). For intervals outside $[-\delta,\delta]$ it is zero when $x_n<\delta n$. Pass to the limit on open intervals.

Put $v_*=-P'(1-)\ge0$. For every fixed $a\ge0$ the exponential moment of $y/n$ at $a$ is $Z_n(1-a/n)/Z_n(1)$. By (56.10), passing to the limit gives
$$
          C_\epsilon^{-2} e^{a v_*}\le
                    \int e^{a t}\,d\mu(t)
                     \le C_\epsilon^2 e^{a v_*}.
$$
The upper bound forces $t\le v_*$ almost surely. Divide by $e^{a v_*}$ and let $a\to\infty$ in the lower bound to get an atom at $v_*$. Thus $v_*=0$.

Finally $n^{-1}\log\mathbb E e^{-q x_n}$ is convex and nonincreasing on $q\ge0$. Its values at $q>1$ lie between its value at 1 and its linear extrapolation from $1-h,1$ with $0<h<1$. Send $n\to\infty$ and then $h\downarrow0$. This proves existence and (56.3) at the same fixed parameters. The argument only uses the derivative from below. In particular it does not presume differentiability of an infinite-volume Lyapunov exponent in energy.

**Numerical.** [check_pressure.py](../scripts/check_pressure.py) and [output](../data/check_pressure.txt) test (56.6)–(56.8), the spreading in (56.7), a small version of the cutoff selection of Section 57 and the tilt calculation of Section 58.
