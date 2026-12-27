# Transverse displacement after weak conversion

This checks one step in [Section 4.3](solution.md#43-displaced-dijets-before-and-after-conversion). It asks whether finite charged flight or recoil moves the neutral vertices out of the **geometric** window used in the original boost check. The inputs are $m_N=1042$ GeV, $m_C=1045.034$ GeV, $c\tau_N=30$ mm and $c\tau_C\le 0.002633$ mm. The probabilities are conditional on conversion of every charged parent. They are not used to rescale the CMS cross-section limit.

## Bounds at fixed transverse momentum

Write $m=m_N$, $M=m_C$, $x=p_T/M$. The invariant mass of the soft system is nonnegative, so the rest-frame recoil is at most $p^*_{\max}=(M^2-m^2)/(2M)$. Put $u=p^*_{\max}/m$. In the frame with zero longitudinal parent momentum, take the transverse boost along direction 1. The daughter transverse momentum divided by its mass is

$$

\mathbf b=\left(\sqrt{1+x^2}\,\frac{p^*_1}{m}
                 + x\frac{E^*}{m},\frac{p^*_2}{m}\right).

$$

A longitudinal boost leaves this transverse vector unchanged. Since $1\le E^*/m\le\sqrt{1+u^2}$, the triangle inequality gives

$$

\|\mathbf b-(x,0)\|\le d=\sqrt{1+x^2}\,u+x(\sqrt{1+u^2}-1).

$$

Let $X,Y$ be independent unit-mean exponential variables for the two proper flights. In the straight-line approximation the transverse radius of the neutral decay is $R=\|(x,0)c\tau_C X+\mathbf b\,c\tau_N Y\|$. Projection along direction 1 and the triangle inequality give

$$

lY\le R\le aX+hY,\qquad
l=\max(0,x-d)c\tau_N,\quad
h=(x+d)c\tau_N,\quad a=x(c\tau_C)_{\max}.

$$

This uses no model for the angular or invariant-mass distribution of the soft system. In the test $h>a$. The two tail probabilities that bound $\Pr(R>r)$ are

$$

S_{\rm lo}(r)=e^{-r/l},\qquad
S_{\rm hi}(r)=\frac{h\,e^{-r/h}-a\,e^{-r/a}}{h-a}.

$$

The upper expression follows by convolving two exponentials. A zero mean contributes zero survival at positive radius. For $1<R<500$ mm use the lower bound $S_{\rm lo}(1)-S_{\rm hi}(500)$ and upper bound $S_{\rm hi}(1)-S_{\rm lo}(500)$, clipped to $[0,1]$. A directly produced $N$ just uses mean $(p_T/m)c\tau_N$.

## Event check

For each LO production point the two proper decay chains are independent. Both $1-(1-P_1)(1-P_2)$ and $P_1 P_2$ are increasing in each single-particle probability. We integrate their lower and upper values over the appropriate Drell–Yan distribution, including unequal masses for $CN$. The angular weight is $3(1-\cos^2\theta^*)/4$. We use the nominal NLO PDF grid with LO matrix elements.

| Production | At least one neutral vertex in the window | Both neutral vertices in the window |
|---|---:|---:|
| $NN$ | 0.996688 | 0.902110 |
| $CN$ | 0.996727–0.996787 | 0.902906–0.903577 |
| $CC$ | 0.996640–0.996762 | 0.901605–0.902961 |

These are rounded numerical evaluations. Refining $(n_{\hat s},n_y,n_\theta)$ from $(96,64,48)$ to $(160,96,96)$ changes the endpoints by less than $10^{-6}$ in absolute probability. [`conversion_check.py`](conversion_check.py), function `radial_check`, stores both orders and a coarser check in [`data/conversion_30mm.json`](data/conversion_30mm.json) under `radial_check_1042`. [`verify.py`](verify.py) tests the immediate, zero-recoil limit independently.

The radial check says little about soft prompt tracks, primary-vertex compatibility, jet flavor, displaced-track reconstruction, the trigger or the multivariate selection. For scale, [CMS Table 4](https://arxiv.org/pdf/2012.01581#page=20) gives 73.5% final selection efficiency for its own 1 TeV, 30 mm signal in 2017–2018. Treating the geometric probabilities in this table as detector efficiencies would be inappropriate.
