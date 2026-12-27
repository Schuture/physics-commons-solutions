# Independent check of the 2.5-fold inversions

Run `python3 verify_inversions.py` from this directory. This uses the Python standard library and reads [the comparison table](results/qstar_2p5x_inversion.csv) and [the endpoint table](results/inversion_checks.csv). It imports neither the data generator nor its solver. The check concerns the constant-$Q^{\ast}$, $p_2=0$ model with the fixed inputs in [§4.1](solution.md). An exclusion concerns only the stated interval $[-300,+400]$ kJ/mol. No inference about experimental uncertainty is part of the check.

## What is checked

Five temperature pairs each have four diffusion-limited cases, twelve matched oxidised cases and four Houben controls. Each of these 100 rows has six inversions, one for each loading and reference. The script checks this grid explicitly, rejects missing or repeated entries and matches every reported root or exclusion across the two files.

There are two checks with different purposes.

1. A numerical calculation recomputes the isothermal flux, the zero-coupling flux, both endpoint ratios, the entry-rate bound where applicable, and the ratio at each reported root. It uses the spatial profile $k(T(\xi))^2=(1-\xi)k(T_0)^2+\xi k(T_d)^2$ and composite Simpson quadrature in $\xi=x/d$ with 4096 panels. Bisection solves the flux equation. Each root is also tested for a sign change within $\pm10^{-6}$ kJ/mol of the printed heat.
2. A separate interval calculation certifies the rows marked `no_root_in_range`. It does not need the numerical quadrature, the computed endpoint ratios or the accuracy of the isothermal flux in the table. The latter supplies a candidate lower bound which is itself checked.

## Monotonicity

Write $p=p_1>0$, $q=Q^{\ast}$ in J/mol, $u(T)=1/T-1/T_0$, $L=D(T_0)S(T_0)\sqrt p/d$, $B_i=k_r(T_i)S(T_i)^2p$. For each non-isothermal case solve
$$
F(J,q)=
\frac{J}{L}\,I(q)+
\exp[-(E_S+q)u(T_d)/R]\sqrt{J/B_d}
-\sqrt{1-J/B_0}=0,\qquad
I(q)=\int_0^1 \exp[(E_D-q)u(T(\xi))/R]\,d\xi .
$$
In the diffusion limit set $1/B_i=0$, and in the surface limit omit $JI/L$. This is the integrated transport equation normalized by the equilibrium weight on the loaded side (solution §3.4). In each case $F$ is strictly increasing in $J$ from $F(0,q)=-1$ to a positive value at $B_0$ or, in the diffusion limit, to $+\infty$. For any positive trial flux, $F$ decreases with $q$ for hot loading and increases with $q$ for cold loading, since $u$ has constant sign through the wall except at the inlet. This holds for the limiting formulas as well. Hence the maximum flux in the search occurs at $q_m=400000$ J/mol for hot loading or $q_m=-300000$ J/mol for cold loading. The isothermal denominator is positive and independent of $q$.

## Certificate for each excluded row

The following operations are implemented in `exclude` and `lower_sum`.

1. Form $j_-$ by multiplying the isothermal flux printed in the audit row by 0.99999999. Check $j_->0$ and the **upper bound**
   $$
   F_{\rm iso}(j_-)=j_-/L_r+\sqrt{j_-/B_r}-\sqrt{1-j_-/B_r}<0
   $$
   with $L_r,B_r$ evaluated at the reference and the same limit rules. Consequently $j_-<J_{\rm iso}$. The flux $j_t=2.5j_-$ is strictly smaller than the required flux.
2. If the lower bound of $j_t$ exceeds the upper bound of $B_0$, the entry rate alone excludes the target.
3. Otherwise check a **lower bound** for $F(j_t,q_m)$. A strictly positive lower bound gives $J(q_m)<j_t$ and excludes the target throughout the interval. For the integral, use $N$ equal steps in temperature, $t_i=T_0+i(T_d-T_0)/N$. The exponential decreases in this ordering because $(T_d-T_0)(E_D-q_m)>0$ for the tested parameters. The spatial weight of each step is exactly $k((t_{i-1}+t_i)/2)/(N\bar k)$ for linear conductivity. Thus
   $$
   I(q_m)\ \ge\
   \frac{1}{N\bar k}\sum_{i=1}^{N}
   k\!\left(\frac{t_{i-1}+t_i}{2}\right)
   \exp\!\left[\frac{E_D-q_m}{R}\left(\frac{1}{t_i}-\frac{1}{T_0}\right)\right].
   $$
   Increase $N$ until the lower bound separates from zero. Failure to obtain a positive bound raises an error.

The interval calculation takes all specified constants as exact decimal inputs and uses 36-digit `Decimal` arithmetic. Addition and subtraction enclose their extreme endpoint results, multiplication encloses all four corner products, and division uses the reciprocal of a positive interval. For these operations, exponentials and square roots, each enclosure is widened to the next representable number on either side of the rounded extrema. The sign tests use the conservative end of each enclosure.

## Reproduced results

- 351 numerical roots. The largest absolute deviation from 2.5 at a printed root is $5.01\times10^{-10}$. The largest relative deviation between independently computed and stored endpoint ratios is $4.77\times10^{-12}$.
- 249 interval exclusions. The inlet bound suffices for 220, including all six hot-loaded, hot-reference oxidised exclusions at 270/330 °C. The sum suffices for the other 29, with 22 at $N=64$, five at $N=256$ and two at $N=4096$.
- The smallest numerical gap to 2.5 among excluded maxima is about 0.004446. It occurs for the **extra** 400/460 °C case, Forcey, Ox, $10^4$ Pa, HC, hot reference. The rate bound there is about 2.511 but the endpoint ratio is about 2.496. This illustrates why bracket exclusions and the inlet bound are distinguished.

