# Using the reference sampler

**Status.** [classical_sampler.py](classical_sampler.py) implements Section 5 of [containment.md](containment.md). The running-time theorem is asymptotic at fixed physical parameters, TV tolerance and allowed Haar failure fraction. It covers $\alpha(3+\alpha\sinh^2 r)\ge 2$. In particular the finite fallback may take exponential time at many sizes of practical interest. The program is for checking the algorithm. It makes no attempt at a competitive runtime.

From the run directory, with Python 3.9 or later, use for instance

```bash
python3 -B submission/classical_sampler.py <<'INPUT'
{"k":2,"s":"1/10000","epsilon":"1/2","delta":"1/2",
 "U":[[["3/5",0],[0,"4/5"]],[[0,"4/5"],["3/5",0]]]}
INPUT
```

The result contains the sampled mask in row order and the name of the routine used. Each entry of $U$ is a pair of rational real and imaginary parts. Use integers or rational strings. For long entries beyond Python's default decimal conversion limit use integer or numerator/denominator form, which the program parses in short chunks. The first $k$ columns are active. The code expects $s=\sinh^2r>0$, and $0<\epsilon,\delta<1$. It uses Python integers and rational arithmetic. The only randomness in the proof is a bounded number of independent fair bits. The default bit source in the executable is `secrets.randbits`. One can also supply a random-bit source to `Sampler.sample`.

## Error contract, proved

For exact rational physical parameters, call `bounds(m,k,s,epsilon,delta)` on integers and `fractions.Fraction` arguments. Its five entries are
\[
 \tau=\epsilon\delta/32,\quad T=2m\lceil1/\tau\rceil,\quad
 N=\lceil ks/\tau\rceil,\quad
 \xi=\frac{\tau}{100(T+1)(L+1)2^{m+L}},\quad b,
 \qquad L=\max(m^2,N).
\]
Here $2^{-b}\le\tau/(10(T+1)(L+2))$. The intended unitary must be given with operator norm error at most $\xi$, for example by absolute error at most $\xi/(2m)$ per real component. This is an input promise. The code need not know the exact unitary. For efficiently specified $s$ use rational approximations within $\epsilon/(2k)$ and give the program TV budget $\epsilon/2$ with the original $\delta$. The product single-mode score argument in [sampler.md](sampler.md) bounds this extra TV cost by $\epsilon/2$. The input pair states conditional on the total are unchanged. The resulting physical parameter sequence changes the typical total by $O(1)$ and satisfies the same asymptotic proof even at equality. Tolerances can themselves be rounded down to fixed positive rationals.

1. `finite_test` computes (10) of containment.md plus the cap cost, using upper bounds on each square root within $1/m$ by integer square root with upward rounding. This adds at most $4/m$ to the total upper bound. The pair law is $\pi(2j)=c_j\sqrt{a}$, where $a=(1+s)^{-k}$ and $c_j=(k/2)_j(s/(1+s))^j/j!$. If $\bar e_j$ is the average sector error bound over mask sizes at fixed total $2j$, the test checks
\[
                 1-\sqrt{a}\sum_{2j\le m^2}c_j(1-\bar e_j)\le \tau
\]
by testing the sign and squaring. The omitted probability has cost one. The result is independent of $U$. The test eventually passes in the claimed region.
2. `total` uses cumulative thresholds rounded down in multiples of $2^{-b}$. A union bound over the boundaries gives TV cost at most $(L+1)2^{-b}$ per draw. When the test passes there are at most $T$ attempts. Given the total, `rank_mask` uses a weak composition rank from a uniform dyadic variable with $b$ plus the bit length of the number of compositions in random bits. The discretization cost is at most $2^{-b}$ by summing the errors at the boundaries. `likelihood` evaluates the determinant series on a Gaussian integer matrix after clearing the common denominator of the active columns. Homogeneity gives the factor $1/\mathrm{den}^{2n}$ at photon total $n$. Rounding the resulting acceptance probability costs at most $2^{-b}$. Thus all three discretizations together cost less than $\tau$ over the entire run.
3. If the test fails, the cutoff $N$ costs at most $\tau$ by Markov. Overflows return the vacuum mask. For a retained total, `full_mask_weights` raises the raw pair polynomial to the pair count, weights squared moduli by occupation factorials and sums over each support. It normalizes using the actual rounded matrix. The final draw from at most $2^m$ masks uses $b+m$ bits, hence costs at most $2^{-b}$.
4. In either branch the difference in $n$-particle vectors from the input error is at most $n\xi(1+\xi)^{n-1}$ for unit-normalized input. In the fallback, the rounded vector is therefore nonzero. Normalizing adds at most the same norm error, and measurement TV is bounded by the normalized vector difference. In the main routine the absolute probability error in any projection is bounded by the unnormalized vector error times $1+(1+\xi)^n$. Dividing by the containment mean costs at most $2^{m+n}$. The cap is Lipschitz. In both cases the cumulative TV cost of matrix rounding is below $\tau$ with the displayed choice of $\xi$.

Combining these errors with the acceptance and timeout argument of containment.md bounds the Haar-mean TV error by $6\tau$ for the rational parameters. Markov gives the stated Haar guarantee, including when the allowed TV budget of the program was halved for parameter rounding. The code uses polynomially many bits per arithmetic operation in the main branch. The mask spin table in [spin_checks.py](spin_checks.py) uses polynomially many indices and polynomial-bit integers. The finite list of failing dimensions gives a fixed multiplicative cost at fixed parameters. This claim does not bound the size of that constant.

## Two-mode check, computer-assisted

Run `python3 -B submission/sampler_checks.py` and compare to [sampler_checks.txt](sampler_checks.txt). The script computes the entire dyadic sampler distribution for the rational circuit above at $s=1/10000$ and $s=1/16$. It counts the ranks between successive thresholds and sums the finite geometric series for rejection, including timeout. The exact target has vacuum probability $1/(1+s)$ and each marginal no-click probability is
\[
                         [(1+s)^2-s(1+s)(7/25)^2]^{-1/2}.
\]
This follows from the vacuum determinant in [cycles.md](cycles.md), since each diagonal of $UU^t$ is $-7/25$. The script uses rational enclosures of width $10^{-25}$ and convexity of TV in this marginal. These checks exercise both branches and are independent of any asymptotic error estimate. They are examples on one fixed circuit.

