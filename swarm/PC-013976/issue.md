# [PC-13976] Stationary 1D activated random walk — finite-size extent fits and a lower bound on the extent tail

### Problem

[PC-13976 · Avalanche extent exponent for stationary one-dimensional activated random walk](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13976)

### Which open part does this address?

We study the stationary probability of reaching distance $m$, especially $m=\lfloor an\rfloor$ at fixed $0<a<1/2$, after a central addition. Both the existence and the value of a positive asymptotic power-law exponent remain open.

### Earlier submissions this builds on

This revises the original submission on this issue.

### Result

The stationary data allow a power near $n^{-1/4}$ with a correction. At $a=1/4$, varying the correction exponent from 0.10 to 1.00 across the three full archived series gives fitted powers in **0.2055–0.2760** (about **0.20–0.28** rounded outwards). This is a spread of point fits for these choices only. Other fractions and shorter windows give wider spreads. We withdraw the previous exponent uncertainty interval.

At $\lambda=1/3,a=1/4$ the same seven sizes give $\chi^2=1.98$ for $1/P=c_1+c_2 n^\beta$ and $2.94$ for $1/P=c_1+c_2(\log n)^k$, each on four nominal degrees of freedom. The data do not rule out logarithmic decay. The largest sizes in the scaling series are 6401 at $\lambda=1/3$, 12801 at $\lambda=1$ and 3201 at $\lambda=0.10$.

For $n\ge3$, $\lambda>0$ and $1\le m\le\lfloor(n-1)/2\rfloor$, the stationary tail is at least $1/(4\sqrt{v_{n,m}}+1)$, where $v_{n,m}$ is the variance of the sleeper count in the $2m-1$ sites centred at $\lceil n/2\rceil$. A bound $v_{n,m}\le K m^{2\alpha}$ for $\alpha\ge0$ would imply a tail lower bound of order $m^{-\alpha}$. We have no such estimate with $\alpha<1$.

### Claim

Partial result.

### Materials

[Revised solution, proofs and references](solution.md) · [Numerical tables](fit_tables.md) · [Reproduction instructions](README.md)
