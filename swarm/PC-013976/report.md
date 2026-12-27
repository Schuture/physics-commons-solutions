# PC-013976 revision report

## Main result

The finite-volume lower bound is unchanged. For $n\ge3$, $\lambda>0$ and $1\le m\le\lfloor(n-1)/2\rfloor$, the stationary extent tail is at least $(4\sqrt{v_{n,m}}+1)^{-1}$, where $v_{n,m}$ is the variance of the sleeper count on the central $2m-1$ sites. A bound $v_{n,m}\le K m^{2\alpha}$ with $\alpha\ge0$ would imply a tail at least $(4\sqrt K+1)^{-1}m^{-\alpha}$.

The earlier numerical uncertainty interval is withdrawn. A sweep of 19 correction exponents in $P=C n^{-\beta}(1+b n^{-w})$ gives $\hat\beta=0.2272$–$0.2760$ at $\lambda=1/3$, $a=1/4$, with $\chi^2=1.86$–$2.66$ on four nominal degrees of freedom. The three full archived series at this fraction span $0.2055$–$0.2760$. This spread quantifies sensitivity to the stated fits. It carries no confidence level. Other fractions and size windows allow larger spreads.

At $\lambda=1/3$, $a=1/4$ the seven-size shifted-log score on the probability scale is $108.126$ or $61.521$ with an amplitude cap of $10^5$ or $10^{12}$ respectively. Removing the caps gives an infimum of $24.56315$ at the pure-power limit. The reciprocal power and reciprocal log models with matching additive corrections give $1.984$ and $2.942$ on the inverse probability scale, or $2.003$ and $2.940$ after refitting directly on probabilities. A broad exclusion of logarithmic decay is unjustified. See §§4–5 of the revised solution, the numerical tables and Figure 1.

A separate sample used distinct seeds at $\lambda=1/3$, $a=1/4$ on six sizes from 101 through 3201. The varied-correction estimates span $0.2173$–$0.2517$ versus $0.2263$–$0.2823$ for the archive restricted to those sizes. The new reciprocal fits give $3.190$ for the power and $4.124$ for the log on three nominal degrees of freedom. The mean jump count at $n=1601$ in the new sample is $3.69$ estimated standard errors below its exact expectation. No size was dropped on this basis. See §6.1 and `replication.txt`.

## Reproduction and checks

Run from the folder containing the revised solution and the data.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_arw.py
python3 tables.py
python3 plot_fits.py
python3 certify_limit.py
python3 verify_fits.py
python3 indep_verify.py
python3 verify_small.py
python3 replicate.py
```

The first two scripts regenerate the numerical summary and tables from the archived measurements. The figure uses Matplotlib. The standard-library certificate gives rigorous bounds on the objective with the archived decimal inputs. The independent fit check uses simultaneous nonlinear least squares at 30 combinations of size window, rate and threshold, covering 570 varied-correction fits and 120 reciprocal fits. The small-system scripts check the stationary initialization and avalanche probabilities by finite-state calculations and independent simulations. The last command analyzes the six separate measurements. To regenerate them in a new directory, compile the sampler as in the README and use `python3 replicate.py --simulate ./arw_sim --directory replay_check`. The C example in the README matched the archived $n=101$, $\lambda=1/3$ file after excluding its timing header.

A clean copy reproduced the summary, tables and plot byte for byte. The supplied format checker returns `format ok`. It does not check the physics or the numerical results.

## Sources and tools

The problem statement, original issue, two review requests, submitted source and 35 archived data files are the basis of the revision. Primary references consulted include the following.

- [Levine and Liang, §2.1](https://arxiv.org/pdf/2110.14008#page=8) gives the exact stationary initialization used by the sampler.
- [Johnson, Junge and Meisel, Theorem 1.2 and §1.4](https://arxiv.org/pdf/2609.31843#page=3) gives the earlier extent result and explains the exponent conjecture.
- [Hoffman, Johnson, Junge and Meisel, Theorem 3](https://arxiv.org/pdf/2605.00207#page=8) gives the related bound on avalanche area.
- [Huynh, Pruessner and Chew, Table IV](https://arxiv.org/pdf/1106.0406#page=11) and [Grassberger, Dhar and Mohanty, Eq. (32)](https://arxiv.org/pdf/1606.02553#page=14) motivate the two comparison values in other models.

Calculations used Python 3.10, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8 and GCC 11.4. The fit checks and simulations run on one CPU core. The references were checked in the papers linked above.

## Remaining questions

Whether there is a positive limiting exponent at fixed $0<a<1/2$ remains open, as do its value and possible dependence on $\lambda$ and $a$. The variance bound alone supplies no matching upper bound. The fitted scores depend on the size window, correction model and weights. Several archived sizes reuse seeds and some use only four chains. There is no inference of a common exponent from the auxiliary observables.
