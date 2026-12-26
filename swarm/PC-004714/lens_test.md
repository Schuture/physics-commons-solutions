# A full-mode check of Eq. (3) at finite focal length

This is a monochromatic test of the target in Section 2. It uses a scalar
periodic cell with the same width as the aperture. The output is the set
of propagating Fourier orders, with the power norm. No claim about a
different choice of ports or a general finite-aperture lens follows.

Set $L=\lambda_c=1$, $F=100$, $W=D=200/\sqrt 3$, and $x=y/W$ in
$[-1/2,1/2]$. The lens phase is
$\ell(x)=\exp[-2\pi i(\sqrt{F^2+W^2x^2}-F)]$. The orders $m=-115,\ldots,115$
propagate. In electric-field coefficients let
$$
 \|f\|_P^2=\sum_{|m|\le115}\gamma_m|\widehat f_m|^2,\qquad
 \gamma_m=\sqrt{1-(m/W)^2}.
$$
For an incident trigonometric polynomial supported in these orders,
the ratio of transmitted to incident *amplitudes* for the reference is
$\|\ell f\|_P/\|f\|_P$. Propagation multiplies each retained coefficient
by a phase. No evanescent order carries outgoing power in this norm.

## Two test inputs suffice

For the normal input $f=1$, Parseval's identity and
$\gamma_m\ge 1-(m/W)^2$ (extending $\gamma_m$ by zero) give
$$
 s_{\max}^2\ \ge\ \|\ell\|_P^2
 \ \ge\ 1-\int_{-1/2}^{1/2}\frac{|\ell'(x)|^2}{(2\pi W)^2}\,dx
 \ \ge\ 1-\mathrm{NA}_{\rm lens}^2=\tfrac34.
$$
Here $\ell$ has matching endpoint values and a square-integrable weak
derivative on the circle. The magnitude of its local angular deflection
is at most $\mathrm{NA}_{\rm lens}=1/2$.

For a packet near $x=-1/3$, take $p=15$, $m_0=100$ and
$$
 f(x)=e^{2\pi i m_0 x}\frac{\cos^{2p}(\pi u)}{\sqrt C},\qquad
 u=x+\tfrac13,\qquad C=2^{-4p}{4p\choose 2p}.
$$
Its only orders are $85$ through $115$, and $\|f\|_2=1$. By the binomial
expansion its incident power is
$$
 A=\|f\|_P^2=\frac{\sum_{j=-p}^p \gamma_{m_0+j}{2p\choose p+j}^2}
                         {{4p\choose 2p}}>0.498.
$$
The carrier after the phase mask at the packet center is
$\mu=m_0+W^2/(3\sqrt{F^2+W^2/9})>141.47$. For $g=\ell f$, Parseval gives
$$
 (\mu-115)^2\|g\|_P^2
 \le \sum_{m\in\mathbb Z}(m-\mu)^2|\widehat g_m|^2
 =\left\|\left(\frac{1}{2\pi i}\frac{d}{dx}-\mu\right)g\right\|_2^2.
$$
The last integrand splits into two squares because the envelope is real.
Its derivative term is $p^2/(4p-1)$, using
$\int |f|^2 \tan^2(\pi u)\,dx=1/(4p-1)$, which follows by integrating
$\cos^{4p-2}-\cos^{4p}$ over one period and dividing by $C$.
The phase term is bounded by
$(W^2/F)^2\int u^2|f|^2dx$ since
$-W^2 x/\sqrt{F^2+W^2x^2}$ has derivative of magnitude at most $W^2/F$.

For $|u|\le1/2$, $u^2\le\tan^2(\pi u)/\pi^2$.
For $1/2<u\le5/6$, use $u^2\le (u-1)^2+1$ and
$\cos^{4p}(\pi u)\le (3/4)^{2p}$. Consequently
$$
 \int u^2 |f|^2dx
 \le B=\frac{1}{\pi^2(4p-1)}+\frac{(3/4)^{2p}}{3C}<0.00230.
$$
Combining the two inputs yields the checkable upper estimate
$$
 \frac{s_{\min}}{s_{\max}}\le
 \frac{\sqrt{p^2/(4p-1)+(W^2/F)^2B}}
      {(\mu-115)\sqrt{3A/4}}<0.42.
$$
The last inequality has slack even with the rounded one-sided bounds
above. The finite sum for $A$ can be checked using integer arithmetic
by replacing each $\gamma_m=\sqrt{40000-3m^2}/200$ by
$\lfloor 10^6\sqrt{40000-3m^2}\rfloor/(200\cdot10^6)$.
Eq. (3) would require a ratio of $1$ for exact unit transmission, or
at least $(\sqrt{0.60}-0.15)/1.15>0.543$ at those example tolerances.
This rules out those specifications for **this full-mode target**.
The function `lens_inequalities` in `verify_revision.py` checks the
one-sided inequalities using rational arithmetic, integer square roots
and $\pi>3.14$.

## Independent Fourier quadrature

`python3 review_examples.py` evaluates the finite sums and also computes the
two output norms by midpoint FFT quadrature. In flux coordinates the matrix
entries, up to row phases, are $\sqrt{\gamma_m/\gamma_n}\,\widehat\ell_{m-n}$.
The factor matters because a thin phase acting on the electric field need
not be a contraction in the flux norm. The calculation uses unit-flux
inputs, including division by $\sqrt A$ for the packet.

| Midpoints | Normal | Packet | Packet / normal |
|---:|---:|---:|---:|
| 1,024 | 0.97542574 | 0.00517318 | 0.00530351 |
| 4,096 | 0.97541195 | 0.00517240 | 0.00530278 |
| 16,384 | 0.97541108 | 0.00517234 | 0.00530273 |
| 65,536 | 0.97541103 | 0.00517234 | 0.00530273 |

These are trial-vector estimates. The analytic inequality above is
independent of FFT accuracy. Setting $\ell=1$ recovers the identity after
removing the row phases. `review_examples.json` also includes a separate
truncated Gaussian diagnostic, with incident electric-field coefficients
proportional to $\exp[-(\pi\,7(m-102)/W)^2+2\pi i\,0.32m]$ on the same orders.

## A sharper enclosure with integer arithmetic

The elementary estimate already suffices to test (3). To check how small
the ratio is, `python3 lens_certificate.py` encloses the norms of the same
two outputs. It uses only Python integers and rational numbers. This
calculation uses a grid starting at $-1/2$, independently of the midpoint
FFT above. For the packet use $h=\sqrt C f$ so that its coefficients are
$$
 h_{100+j}=2^{-30}{30\choose 15+j}e^{2\pi i j/3},\qquad |j|\le15.
$$
Their absolute values sum to one. Omitting the common normalization
has no effect on the output-to-input ratio.

### Sampling error

Only $\widehat\ell_k$ for $|k|\le230$ are needed. Write
$\ell'=2\pi i B_1\ell$, where $B_1(x)=-W^2 x/\sqrt{F^2+W^2x^2}$ satisfies
$|B_1|<58$ and $|B_1'|<134$ in the cell. The values of $\ell$ agree at
the endpoints but its derivative may jump. Two integrations by parts
give, for $k\ne0$,
$$
 |\widehat\ell_k|
 \le \frac{\int|\ell''|+|\ell'(1/2)-\ell'(-1/2)|}{4\pi^2 k^2}
 \le \frac{58^2+(134+116)/(2\pi)}{k^2}
 <\frac{3410}{k^2}.
$$
This also gives absolute convergence of the Fourier series. Sampling at
$x_j=j/N-1/2$, $N=65536$, the normalized DFT with the origin correction
$(-1)^k$ gives the sum of the coefficients at $k+lN$, $l\in\mathbb Z$.
For $|k|\le230$ the sum of the unwanted magnitudes is at most
$4\cdot3410/(N-230)^2$ since $\sum_{l\ge1}1/l^2<2$.

### Arithmetic error

The scale is $S=2^{64}$. A pair of integers $(a,b)$ represents
$(a+ib)/S$. Absolute errors below are in units of $1/S$.

- The program encloses $\pi$ using
  $\pi=16\arctan(1/5)-4\arctan(1/239)$ and the alternating series
  through 24 terms with the first omitted term. This determines
  $\lfloor S\pi\rfloor$. The identity follows from the tangent addition
  formula with the angle chosen in $(0,\pi/2)$ for $\pi/4$.
- Integer square roots give the floor of the scaled optical path.
  The phase in turns has error at most one unit for the lens, the
  packet and the FFT roots. Reduction modulo one turn is exact.
  On reducing to $[-1/2,1/2)$, multiplication by $2\pi$ introduces
  at most two more units, including rounding. Thus the angle error
  modulo $2\pi$ is below $2\pi+2<9$ units.
- `unit` evaluates the degree-36 Taylor polynomial of $e^{i\theta}$
  by the recurrence $p\gets1+i\theta p/k$, starting at 1 and taking
  $k=36,\ldots,1$. As $|\theta|<4$, the Taylor remainder is at most
  $4^{37}/37!<1/S$ in absolute value. Each recurrence step rounds
  both coordinates with total error below two units. The accumulated
  error is bounded by $2\sum_{k\ge0}4^k/k!=2e^4<162$ units. Including
  angle and truncation errors, **256 units** suffice per exponential.
- Each exact normalized FFT butterfly computes $(x\pm w y)/2$ with
  $|w|=1$. Exact intermediates have modulus at most 1 by induction.
  While the accumulated error is below $S$ units, computed intermediate
  magnitudes are at most 2. The error in $w$ then adds at most 256
  units after division by two. The product and average add at most
  three rounding units. The previous maximum input error propagates
  with factor at most one. After 16 stages the total is at most
  $256+16(256+3)<5000$ units, verifying the induction.
- Packet convolution uses exact integer products and sums on the
  computed coefficients. The additional packet phase errors add
  at most $2\cdot256$ units because the binomial weights sum to one
  and the computed Fourier coefficients have modulus below 2.
  Consequently 6000 units cover the arithmetic error in **each**
  output coefficient for either input.

### Final comparison

Since $\gamma_m\le1$ and $\sqrt{231}<16$, either output in power norm
changes by at most
$$
 E=16\left(\frac{4\cdot3410}{(65536-230)^2}+\frac{6000}{2^{64}}\right)
 <0.000052 .
$$
The integer sums in `check()` use lower and upper rational bounds on
$\gamma_m$ from consecutive integers bracketing
$S\sqrt{40000-3m^2}$. They verify that the computed normal output
norm exceeds $0.9754$, the computed packet output norm is below
$0.001171$, and the exact incident norm of $h$ exceeds $0.226$.
Thus
$$
 \boxed{\quad
 \frac{s_{\min}}{s_{\max}}\le
 \frac{\|\ell h\|_P}{\|h\|_P\,\|\ell\|_P}
 \le\frac{0.001171+E}{0.226(0.9754-E)}
 <0.0056 .\quad}
$$
This upper bound uses only the two stated inputs. It does not require
resolving the smallest singular value numerically.
