# Qualifying the four-strip apparatus from counts

**Computer-assisted theorem.** This is a second option for the first experiment. A lab may not know the internal leakage law or trust a bound on a bypass at parts per million. Here a measured near and wide point scan can reject a bad transfer function, without estimating a physical leakage model. It works with **any fixed optical point response** of a specified pupil in each setting. It does require independently accurate probe commands and Poisson photometry. The qualification is a statistical test of the actual apparatus.

* Spend **14 billion** incident photons on qualification and **15.975 billion** on an independent run of the calibrated estimator, including its own noisy pilots. The full ledger is **29.975 billion**. This is below the 33.555 billion necessary in the perfect continuous camera comparison in [FINITE_CAMERA](FINITE_CAMERA.md). The count ratio including qualification is greater than 1.119.
* For every fixed admissible transfer function, if its worst-case total MSE for that estimator exceeds **0.00971**, its probability of passing is **less than 0.003**. Under the nominal working response of [EXPERIMENT](EXPERIMENT.md) specified below, the probability of passing is **greater than 0.98**.
* This is a frequentist guarantee against accepting an unsafe instrument. It is not a posterior probability that an instrument that passes is safe. Use one prospective test of a fixed device. A failed test does not establish any advantage. Repeated alignment and retests need additional error accounting. The risk in the test averages over **new** scene and pilot data. The independent run can be conducted regardless of qualification, with every fallback charged. The earlier unconditional risk theorem for the specified leakage model remains separate.

## 1. Required conditions and procedure

Use $\Delta=1/4$, the 1D wave $e_{\Delta u}$, the ports in E1 order and the same fixed $D,W,T,L_i$ as in D1 (EXPERIMENT). Instead of the two-error model, at each port $p$ assume a rate
$$
       r_p(u)=d_p+\langle e_{\Delta u},E_p e_{\Delta u}\rangle ,
               \quad 0\le E_p\le I,\qquad 0\le d_p\le1 .          \tag{Q1}
$$
Efficiencies, pupil mixing, jitter, background added by random replacement and all other fixed linear channels can be inside the effect. It can be different for each setting. No access to its matrix is needed. Counts at incident exposure $N$ per input are independent Poisson with means $N r_p(u)/3$. The three settings each use a third of the exposure. For arbitrary scenes average these rates over the image. The mean incident exposures, commanded tilt scale and common optical response from point calibrators to scene are assumptions. For example, independent additive jitter of the same law on every input is included. Arbitrary angle-dependent mispreparation, extra light depending on the probe index and response changes in the scene are excluded. A failure of the assumed pupil, flux or stationarity may evade this test. Do not use it to infer those properties.

Two sets of controls are used. The second requires the ability to inject **point waves outside the scene support**. Their only purpose is testing the device. They do not narrow the class of unknown scenes.

1. **Near controls.** At the five D1 nodes $+1,+0.7,0,-0.7,-1$ use $(1.8,2.6,3.2,2.6,1.8)$ billion incident photons. Use the same illumination rate and offsets as for the scene and its own calibration. In the nominal comparison use $c_1=c_2=0.0005$, $f=\zeta=0$, $\eta=1/2$, and $d_p=0.000002$.
2. **Wide controls.** Use the 73 inputs $u=4j$, $-36\le j\le36$, with the integer exposures in [controls/wide.csv](controls/wide.csv), totaling 2 billion. For these controls only, one can change the light level and $d_p$ to a different constant per port. The signal effects in (Q1) must agree. The nominal case takes $d_p=0.00004$ on this scan. With a 20 Hz dark rate use $10^7$ incident photons/s for near inputs and $5\cdot10^5$/s for wide ones. The complete ledger then takes about 1 h 53 min of live time. The wide scan reaches $x=\pm36$, corresponding to 72 radians across the slit. Use a programmable linear ramp, calibrating its command law independently. The strong ports on the wide scan need correspondingly greater count capacity.
3. **Estimation.** For a new unknown image use $3/2$ times **each** D1 exposure, taking a fresh set of five controls. This is 5.175 billion on the unknown, 10.8 billion on calibration. Apply (E2) with fallback cutoff **0.54** instead of 0.43. The estimator itself uses no qualification data. It can be run on the same schedule regardless of qualification. A test that fails must be reported.

Use [qualify.py](qualify.py). The near CSV has five rows with the five input labels as in [LAB](LAB.md), and the wide CSV has 73 rows with labels the integer values of $u$ (from $-144$ to $144$ without leading plus signs). In both cases append all eight integer counts to each label with commas, no header. The independent estimation CSV uses all six rows in D1 order. The design CSV contains the commands, **not** data. Its last two groups of columns are reference rates and polynomial coefficients in units of $10^{-20}$ for evaluation of the test.

```sh
python3 -B submission/qualify.py verify near.csv wide.csv
python3 -B submission/qualify.py estimate fresh.csv
```

For certification and self-tests run the script without arguments. For a separate copy of the design table use the option `--table NEW_FILE`. Assertions check the entire included design, including all rounded weights.

## 2. Four tests and the deterministic implication

Write $w_p=D W_{p,\cdot}^\top$ for the four-component weights, and
$$
      S(u)=\sum_p w_p r_p(u),\qquad
      V(u)=3\sum_p\|w_p\|^2 r_p(u),\qquad G=7{,}000{,}000 .
$$
Write $\mathcal I$ for interpolation on the five near nodes. As in D1, $\mathcal I S=b+A T$. A hat on any of these quantities denotes substitution of the empirical rates $3C_p/N$. Let a superscript 0 denote nominal values. For each near control $v_i$ is the script's rational reference for $V^0(u_i)$, computed as the D1 Taylor upper bound rounded to $10^{-20}$, accurate to within 1.

For the wide controls set $F=(S,V/G)$, a five-dimensional vector with port weights
$$
          w'_p=(w_p,3\|w_p\|^2/G).
$$
The wide offsets may be used here because $(1-\mathcal I)$ annihilates constants. Define $\omega(u)=u(u^2-1)(u^2-0.49)$, $\max_{[-1,1]}|\omega|\le0.114$ by Bernstein coefficients. With $K=96$ let $L^{\rm w}_j$ be the ordinary cardinal polynomials for **all** nodes $4j$, $-K\le j\le K$. Form
$$
          q_j(u)=\frac{L^{\rm w}_j(u)-\mathcal I L^{\rm w}_j(u)}
                            {\omega(u)} .
$$
This is the quotient in polynomial division. Keep $|j|\le36$ and powers through 18, rounding each coefficient to $10^{-20}$. Denote the result by $\bar q_j$. Let $r^*_{jp}$ be the nominal wide rates printed in the table, accurate to $10^{-20}$. Define the random polynomial with vector coefficients
$$
        \widehat X(u)=\sum_{|j|\le36}\bar q_j(u)
               \sum_p w'_p (3 C_{jp}/N_j-r^*_{jp}),\qquad
 \|X\|_*^2=(0.132)^2\sum_{i=0}^{18}4^i\|[u^i]X\|^2 .
$$
This is a Euclidean norm on the appropriately scaled coefficient list. In particular $\sup_{|u|\le1}\|\omega(u)X(u)\|\le\|X\|_*$ by Cauchy–Schwarz and $0.114^2(4/3)<0.132^2$. A single count at $j,p$ has jump vector $J_{jp}=3\bar q_j w'_p/N_j$ in this space. Put
$$
        \widehat v=\sum_{j,p} C_{jp}\|J_{jp}\|_*^2,\qquad
        v=\mathbb E\widehat v=
          \mathbb E\|\widehat X-\mathbb E\widehat X\|_*^2 .
$$

**Require all four tests to pass.**
$$
 \begin{aligned}
 \|\widehat A-I\|_{\rm F}&\le0.115,&
             \max_i |\widehat V(u_i)-v_i|&\le135000,\\
 \|\widehat X\|_*&\le0.006,&
                            \widehat v&\le 2.15\cdot 10^{-6}.
 \end{aligned}                                                    \tag{Q2}
$$
The first two use only the near controls, the other two only the wide ones.

Consider the following sufficient conditions on the fixed transfer:
$$
 \|A-I\|_{\rm F}\le0.24,\qquad
 \max_i|V(u_i)-v_i|\le270000,\qquad
 \|\mathbb E\widehat X\|_*\le0.012,\qquad
             v\le2.25\cdot10^{-6}.                                 \tag{Q3}
$$
We will show below that for the full interval of unknown positions,
$$
 \sup_u\|(1-\mathcal I)(F-F^0)(u)\|
                    \le\|\mathbb E\widehat X\|_*+0.000025 .       \tag{Q4}
$$
The last coordinate uses $G$. The D1 nominal interpolation residual is below $0.00734$ and $\sup V^0<6{,}073{,}000$. The five-node Lebesgue constant is below 1.81 by maximizing the 32 signed sums by Bernstein coefficients. Thus (Q3) gives $\sup\|(1-\mathcal I)S\|\le0.02$ and
$$
       \sup V\le 6{,}073{,}000+1.81(270001)+G(0.012025)
                               \le 6{,}750{,}000 .
$$
The node upper bounds are $10^6(6.35,3.85,5.65,3.85,6.35)$. Now apply (E4) with these variances, $\delta=0.24$, $t=0.54$, $b_*=0.02$ and the new estimation ledger. The bound is below **0.00971** by rational arithmetic. This implication involves no appeal to a fitted model of misalignment.


## 3. Proof of the interpolation certificate

In the normalized pupil measure the pure-state kernel is $\exp(-iv\theta)$, where $v=u/4$ and $\theta=t-s\in[-2,2]$. Let $z=\sin^2(\theta/2)\le z_0=0.71$ by the alternating Taylor bound at 1. Use
$$
  \cos(v\theta)=\sum_{k\ge0} A_k z^k,\qquad
  \sin(v\theta)=\sin\theta\sum_{k\ge0} B_k z^k .
$$
Here $A_0=1$, $B_0=v$, and
$$
  A_{k+1}=\frac{k^2-v^2}{(k+1)(k+1/2)} A_k,\qquad
  B_{k+1}=\frac{(k+1)^2-v^2}{(k+1)(k+3/2)} B_k .
$$
Indeed the cosine as a function of $z$ solves $z(1-z)A''+(1/2-z)A'+v^2 A=0$ by differentiation, and $B=-A'/(2v)$ by continuity at $v=0$. These series converge for $|z|<1$. For integer $|v|\le K$ the series terminate through indices $K$ and $K-1$, respectively. The truncations have degree at most $2K$ in $v$. Thus together they give precisely interpolation at the $2K+1$ wide nodes, including those beyond the measured range. For $|u|\le1$ the coefficients have moduli at most 1. For $f_0=z_0^K/(1-z_0)$ the interpolation error kernel is bounded by $2f_0$, and the absolute value of its $t$ derivative by
$$
   f_0+ K z_0^{K-1}/(1-z_0)+z_0^K/(1-z_0)^2
$$
using $|dz/dt|\le1/2$.

For such a kernel $H$ its trace norm is at most $2(\|H\|_\infty+\|\partial_t H\|_\infty)$. In fact expand in $t$ in normalized cosines $\sqrt{2}\cos(\pi k(t+1)/2)$, $k\ge1$, and the constant. Sum the rank-one trace norms $\|H_k\|_2$ of its rows by Cauchy–Schwarz with $\sum_{k\ge0}(1+k^2)^{-1}<3$. Integration by parts and Bessel for the corresponding sines give $\sum k^2\|H_k\|_2^2\le (2/\pi)^2\|\partial_t H\|_2^2$. This proves the assertion and trace convergence. Thus the interpolation error against **any** effect in (Q1) is below $6\cdot10^{-12}$, also with a constant dark rate.

Apply $1-\mathcal I$ to the difference of true and nominal responses. The two error terms cost at most $2(1+1.81)$ times the last bound per port. For the interpolants use the quotient formula. In the verifier, start with $\prod_{b=-K}^K(u-4b)$ and divide by $u-4j$, by $\omega$ discarding the remainder, and by $(-1)^{K-j}4^{2K}(K+j)!(K-j)!$. This computes $q_j$ exactly because the discarded remainder represents the near interpolant. Reflection gives $q_{-j}(u)=-q_j(-u)$. Summing the absolute coefficients discarded together with upper bounds for rounding gives less than $3.5\cdot10^{-11}$, including removal of the unmeasured nodes. Multiply by $0.114$ and by 2 since both sets of rates lie in $[0,2]$. The wide table uses Taylor sums through degree 200 for each sine and cosine, with error at most $37^{201}/201!<10^{-30}$, followed by rate rounding. The additional error per port is at most $0.114\cdot 2\cdot10^{-20}$ since the sum of the absolute coefficients kept is less than 2. The sum of all port weight norms $\sum_p\|w'_p\|$ is less than 470000. Multiplication gives the remainder in (Q4), with all inequalities verified by the script.

## 4. Protection against incorrect acceptance

For a centered vector of independent Poisson jumps summed in any Euclidean space, let $v$ be the sum of expected squared jump lengths and $j$ an upper bound on each length. Then
$$
    \Pr(\|X\|\ge t)\le
    B(v,j,t)=2\exp\left(-\frac{t^2}{2(v+jt/3)}\right).         \tag{Q5}
$$
To see this, the even-moment recursion in D1 bounds each even moment of the norm by the corresponding moment of $Y=j(\mathrm{Pois}(v/j^2)-v/j^2)$. Equivalently, expand each product of inner products over the jump labels. The scalar centered Poisson moment at each label is a sum over partitions into blocks of size at least two with one intensity per block, by its exponential generating function. After bounding inner products by products of lengths, a block of size $b$ summed over its label contributes at most $vj^{b-2}$, exactly the scalar cumulant for $Y$. Hence $\mathbb E\cosh(\lambda\|X\|)\le\mathbb E\cosh(\lambda Y)\le\mathbb E\exp(\lambda Y)$ for $\lambda\ge0$ by nonnegativity of the odd moments too. The last expression is bounded by $\exp(v\lambda^2/(2(1-\lambda j/3)))$ for $0\le\lambda j<3$, by the factorial series. Use $\cosh x\ge e^x/2$ at $x=\lambda t$ and take $\lambda=t/(v+jt/3)$. Degenerate cases follow directly. For one-sided scalar bounds on either tail one may drop the factor 2 by applying the same exponential majorant to the signed sum.

If (Q3) fails, choose a failed condition as follows, using the true fixed device. For acceptance it must pass its corresponding test. The probability bound is the **maximum** of the following bounds. The device and the failed condition need not be known to the experimenter.

1. If some true near $V_i$ fails, fix one such index. The nonnegative statistic estimating $V_i$ has maximum jump $J=9\max_p\|w_p\|^2/N_i$ and variance at most $JV_i$. Apply the one-sided bound with $v=J(v_i+270000)$ and $t=135000$. This is conservative on the lower bad side. On the upper side the exponent only increases as the mean $y$ increases, by monotonicity of $(y-a)^2/(y+(y-a)/3)$ for $y\ge a\ge0$, with $a$ the pass threshold.
2. Otherwise if the near slope fails, use (Q5) for the Frobenius norm with $v=\sum_i\|\ell_i\|^2 V_i/N_i$ bounded using the five node upper bounds, $j=\max_{i,p}3\|\ell_i\|\|w_p\|/N_i$ and $t=0.125$. Here $\ell_i$ is the nonconstant coefficient vector of the near cardinal in the normalized basis.
3. If the wide variance fails use the same positive-statistic argument as in step 1 for $\widehat v$, with $J=\max\|J_{jp}\|_*^2$, mean at the boundary $2.25\cdot10^{-6}$ and gap $10^{-7}$.
4. If the wide norm condition fails with variance controlled use (Q5) with $v=2.25\cdot10^{-6}$, $j=\sqrt J$ from step 3 and $t=0.006$.

The four upper bounds are below $0.00235,0.00218,2\cdot10^{-14},0.00070$. For the nominal power use a **sum** across all tests. For near variances use the two-sided bound at each node with mean at most $v_i+1$ and gap 134999. For the slope use the D1 nominal bounds and gap $0.115-\|A^0-I\|_{\rm F}$. On the wide scan use the nominal bounds from the table, adding $10^{-20}$ to each rate. This gives $v<1.4\cdot10^{-6}$ and $\sqrt J<4\cdot10^{-6}$. Apply the one-sided upper bound to $\widehat v$ and (Q5) to the wide norm with gap $0.006-10^{-10}$, allowing for the rounding of the reference rates in the weighted coefficient norm. The failure probability sums to less than $0.012$. All exponential tails are bounded above by reciprocals of degree-100 exponential sums at the exponent magnitude capped at 32. The code checks the nominal pass also on a nearest-integer example and exercises deliberately corrupted inputs. These deterministic tests are separate from the probability proof.

