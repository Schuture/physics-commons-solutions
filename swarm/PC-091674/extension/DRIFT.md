# Interleaving calibration during drift

**Proved scheduling result and computer-assisted finite bound.** A calibration procedure can work through time-varying optics without assuming identical rates on successive photons. Here is one deterministic approach. Use a sweep in which every command (input and setting) samples the same time moments. It exactly balances polynomial drift and has a uniform error bound for smooth departures from a polynomial. The integer schedule in [controls/drift.csv](controls/drift.csv) retains the **10.65 billion** incident count and **0.00951** risk bound of D1 under the nonstationary model in §2. The comparison with the ideal camera remains above **3.15**. This is an alternative timing for that ledger, separate from D6.

## 1. Balancing an arbitrary finite list of exposures

Suppose $M$ commands have desired positive fractions $\pi_j$ of live time summing to one. Given an integer $n\ge1$, partition a cycle $[0,1]$ into at most $2n(M-1)+1$ consecutive windows marked by commands so that
$$
         \int_{\text{windows of }j} P(t)\,dt
                       =\pi_j\int_0^1 P(t)\,dt                    \tag{D7.1}
$$
for every polynomial of degree at most **$2n-1$**. Orders of the windows matter, and fractions need not be equal. Thus when each command has a deterministic Poisson response varying polynomially in time, the count law after pooling is exactly as if **every** command had been measured with its full-cycle average response. This requires the commanded state or mixture whenever the command is live. Drift of the input distribution itself is a separate error. A different time-polynomial response is allowed per cycle, point, port and setting. Only validity of the proof for the **averaged instrument** is then needed.

An explicit construction uses nested fractional subsets of the cycle. We include the proof to avoid relying on numerical moment matching. For $0<\alpha<1$ take the monic degree-$n$ orthogonal polynomial for the probability weight proportional to $t^{-\alpha}(1-t)^\alpha$ on $[0,1]$, with roots $a_i(\alpha)$ in increasing order. Write $b_i=1-a_{n+1-i}$. Then
$$
                  E_\alpha=\bigcup_{i=1}^n [a_i,b_i]             \tag{D7.2}
$$
consists of disjoint intervals. These sets are increasing and their integrals of a polynomial through degree $2n-1$ equal $\alpha$ times its full integral. Take the differences of the sets at successive cumulative fractions, with $E_0$ empty and $E_1$ the full interval. Endpoints carry zero time. This proves the window count and (D7.1).

**Proof of (D7.2).** The orthogonal polynomial exists by positive definiteness. It has $n$ distinct interior roots because otherwise multiplication by the product of its interior sign-change factors would contradict orthogonality. Integration of all polynomials through degree $2n-1$ is exact on those roots with positive quadrature weights $w_i$. Indeed divide by the orthogonal polynomial and interpolate the degree-$<n$ remainder. Integrating squares of the cardinal polynomials proves positivity.

By integration by parts the moments $\mu_j$ of the probability weight obey $\mu_{j+1}/\mu_j=(j+1-\alpha)/(j+2)$. Hence the binomial series gives at zero
$$
 (1-z)^\alpha
      =1-\alpha z\int \frac{d\mu(t)}{1-tz}
      =1-\alpha z\sum_i\frac{w_i}{1-a_i z}+O(z^{2n+1}).
$$
Call the rational function on the right $P(z)/Q(z)$ with $Q=\prod_i(1-a_i z)$. Its numerator and denominator have degree at most $n$, value one at zero, and are relatively prime by nonzero residues. The same argument for $-\alpha$ uses the reflected roots $b_i$. Taking reciprocals shows $P(z)=\prod_i(1-b_i z)$. Indeed the two rational approximants to $(1-z)^{-\alpha}$ agree by cross multiplication, since their cross difference of degree at most $2n$ vanishes to order $2n+1$, and the fractions are reduced. For $z=1/x$ the function $1-\alpha\sum_i w_i/(x-a_i)$ is strictly increasing between its poles and has one zero in each gap and one above the last pole. All of these are the reflected roots in $(0,1)$. This proves $a_1<b_1<a_2<\cdots<a_n<b_n$. Taking logs of $P/Q$ at zero gives $\sum_i (b_i^k-a_i^k)=\alpha$ for $1\le k\le2n$, the stated moment identities.

For nesting, $a_i$ are the eigenvalues of compressed multiplication by $t$ on degrees below $n$ with the indicated weight. In fact the cardinal polynomial $L_i$ at $a_i$ is an eigenvector in this inner product by the quadrature rule applied to $(t-a_i)L_i$ against all lower degrees. All roots are simple and differentiable in $\alpha$ since the moment equations are differentiable. Differentiate the Rayleigh quotient for $L_i$. Its derivatives in the vector cancel by the eigenvector identity, yielding
$$
 a_i'(\alpha)=
 \frac{\int(t-a_i)L_i^2\log((1-t)/t)\,d\mu(t)}
      {\int L_i^2\,d\mu(t)}<0 .
$$
Indeed subtract the value of the log at $a_i$ and use strict decrease. Differentiation in the weight is valid by local integrability of the extra endpoint logs for $|\alpha|<1$. Thus $a_i$ decrease, $b_i$ increase, and the desired nesting follows.

This construction is a scheduling application of polynomial quadrature and diagonal Padé approximation. It makes no optimality claim among possible partitions. It also applies to the Poisson version of A5 for arbitrary numbers of commands whenever the averaged instrument satisfies that theorem's response hypotheses. For a chosen degree the number of switches is independent of the total exposure. An unannounced change synchronized to the schedule is not covered by polynomial averaging.

## 2. Four-strip implementation

Use 1000 identical sweeps of 1.065 live seconds each at $10^7$ mean incident photons per live second. The file lists half-open windows in **nanoseconds** and the input and setting of D1. The 18 durations per cycle are 115, 59, 35, 52, 35, 59 milliseconds for scene and the five near commands respectively, **for each** of the three settings. Their sum is exactly 1.065 seconds. There are 307 windows. The shortest is 455361 ns. The design uses $n=9$ and rounding. Read every window, pool by input and setting, and process the six-row totals by the ordinary [readout](readout.py) in [LAB](LAB.md). A scaled cycle and corresponding repetition count preserving all exposures give the same bound with time frequencies rescaled.

This option requires sufficiently fast, reproducible command switching. Live time ignores any gaps only if **both** incident light and counting are off during switching, with drift specified in the remaining live time. Otherwise the gaps, shutter leakage or command transients must enter the actual rate law. Clock accuracy, exposure normalization, point preparation and transient rejection require separate instrument checks. The duration rounding on the supplied clock is covered here.

**Conditions.** Conditional on an exogenous instrument trajectory, use the independent Poisson processes of D1 with time-dependent rates and fixed incident flux. The trajectory can be random, but its law is independent of the unknown image and shot noise. The rate $r_j(u,t)$ at port $j$ of its designated setting is defined for every time in each cycle, including the unobserved counterfactual commands. It is common to all uses of that point. The scene rate averages it with respect to the same object throughout. This permits drift even between a reference and the scene. The assumptions below apply conditional on every trajectory.

* For the full-live-time mean of these rates over all cycles, impose D1's physical box, or any mixture of such box responses. In fact it suffices that the full-time instrument satisfies the sharper bounds on slope, residual and variance in §3 below. If the instantaneous responses satisfy the physical box throughout, their average qualifies by convexity.
* On each cycle, denote fractional live time by $t\in[0,1]$. For each $u,j$, let
$$
  D_j=(0.00003,0.004,0.00003,0.004,0.006,0.006,0.004,0.004)_j .
$$
Require $0\le r_j(u,t)\le D_j$ and that there be some degree-$\le17$ polynomial of $t$ with supremum approximation error at most $9\cdot10^{-6}D_j$. No knowledge of this polynomial is needed. This is an approximation tolerance, **not** a bound of nine parts per million on the entire drift. The drift may be much larger.
* For example, a degree-$\le17$ trend plus any sum of sinusoids of at most two cycles per sweep and summed amplitudes at most $D_j$ has approximation error below $2\cdot10^{-6}D_j$. It must still meet the rate bounds. Indeed the degree-17 interpolation error on the 18 Chebyshev roots of $[0,1]$ is bounded by the supremum of the eighteenth derivative divided by $18!$ times the monic polynomial supremum $2^{1-36}$, by Rolle's theorem and the Chebyshev leading coefficient. Thus the factor is at most $2\pi^{18}/18!$. This frequency test applies to the **rates**. A sinusoid in an input phase may generate harmonics.

## 3. Verification at the rounded times

For a command $s$ write $I_s$ for averaging over its actual fractional-time windows and $I$ for averaging over a whole cycle. With $T_k$ the Chebyshev polynomials, the exact check gives
$$
        H=\max_s\,2\sum_{k=1}^{17}
                |(I_s-I)T_k(2t-1)| < 0.00000078 .                 \tag{D7.3}
$$
Integrals of constants match. Each Chebyshev coefficient of a polynomial of norm $B$ on this interval is bounded in modulus by $2B$, by Fourier cosine integration. Therefore the departure of any measured rate from its full-time counterpart after pooling is at most $D_j\,e_0$ with
$$
          e_0=2\tau_0+H(1+\tau_0),\qquad \tau_0=9\cdot10^{-6}.
$$
The same bound holds for a mixture of points. Independent counts on the disjoint windows have precisely the Poisson law with the averaged, possibly mismatched, means. Use $w_j$ of D6. Thus every mean feature vector has error due to this mismatch at most $e=e_0\sum_j\|w_j\|D_j$, and the corresponding variance-times-exposure error is bounded by $3e_0\sum_j\|w_j\|^2D_j$.

The sharper full-time D1 bounds verified by [folds.py](folds.py) are slope error below $0.065$, interpolation residual below $0.00905$, and variance-times-exposure at most $10^6(6.325,3.725,5.525,3.725,6.325)$ at the five points and $6.325\cdot10^6$ uniformly. The extra slope error is at most $e\sum_i\|\ell_i\|$ using the cardinal slope vectors in D1. The extra residual in the equation for $R$ in D1 is bounded by $(1+1.81)e$ using the five-node Lebesgue constant as in D6. This includes the mismatched scene mean. No shared effective instrument is needed beyond the full-time approximation. The resulting limits are below $0.071$ on the slope and $0.0181$ on the residual, with fewer than 217 added variance units. Thus all the inequalities needed in (E4) still hold. The Poisson proof is valid conditional on the trajectory, and so is its resulting risk guarantee after averaging trajectories.

[drift.py](drift.py) constructs the orthogonal polynomials from rational moments and isolates the roots by sign bracketing for design. The signed endpoints of each fractional set are rounded with their largest fractional remainders first to restore exactly the required total duration. **The certificate is independent of root accuracy.** The code integrates the shifted Chebyshev polynomials at the final integer times by exact rational antiderivatives. It checks the window coverage, labels, exposure ledger, discrepancies, and propagation into the D1 bounds. To produce an independent copy of the command file use the option shown in the lab guide.

