# Verification of the scalar certificate

**Computer-assisted proof, including error control.** From the run directory, on standard x86-64 Linux with binary64 round-to-nearest and gradual underflow, run
```bash
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno \
    submission/spin_bound.cpp -o .tmp/spin_bound
OMP_NUM_THREADS=6 .tmp/spin_bound > .tmp/spin.out
diff -u submission/spin_bound.txt .tmp/spin.out
```


The directory `.tmp` should exist. The recorded run used GCC 11.4.0. The proof checks the signs. Counts of accepted subdivisions can in principle vary on another implementation. The binary prints FAILED and returns nonzero if any box is left. The code uses no library implementations of transcendental functions. It uses IEEE basic operations including square root and exact binary scaling and decomposition. Parallelism is over disjoint initial boxes only. Neither training data nor a stored subdivision tree is needed.

## 1. What is checked

Refer to [scalar.md](scalar.md) for the exact scalar expressions. At each interior point one needs one of two upper bounds to be strictly negative. This is a one-sided certificate. Dropping a nonpositive term, or replacing a positive factor in a negative term by a known lower bound, is allowed even if the interval enclosure of the factor crosses zero. The sign of the **exact** factor is what is used. For example $L_2(-b_0)\ge0$ even on intervals where the transform is hard to enclose directly, and the entire log correction can be omitted there. All choices based on centers or interval sizes are either between valid bounds, or affect the efficiency and subdivision only.

In the main calculation the variables of a closed box are mapped affinely from $[-1,1]$. Actual endpoints of all global subdivisions are dyadic, with at most 34 levels as counted in the driver plus the dyadic scale of the chart. Midpoints are exact, since within a dyadic band they have fewer than 53 significant bits. Integration partitions are defined by their successive floating-point endpoints, shared exactly by the two adjacent intervals. An integration variable is likewise mapped from $[-1,1]$. The chosen step size has no role in the logical test. In particular the computation does not rely on an asymptotic quadrature error formula.

The main routine uses groups as in Section 6 of scalar.md. If the argument to a required function cannot be enclosed in its domain, the trial can throw Split. A box needing further work is replaced by two subboxes covering it, with a failure if the depth bound is reached. A successful test requires a finite strictly negative upper bound. Invalid operations, division by zero or overflow during such a test cause rejection. For the derivative tests the same checks apply and a split request counts as a failure. The verifier must exit successfully with zero failures in all four parts.

## 2. Taylor enclosures

Type $T$ represents a degree-two Taylor model in four variables $\xi_i\in[-1,1]$. With $L$ and $Q$ its ordinary linear and quadratic polynomial parts, it encloses
\[
                    c+L(\xi)+Q(\xi)+[-r,r].
\]
All coefficients and the stored radius are floating-point numbers interpreted as reals. Let $f,h$ be the sums of absolute coefficients of $L,Q$. The range uses $|L|+|Q|\le f+h$. These are ordinary monomial coefficients with ten upper triangular entries for $Q$ in row-major order. The fourth variable is reserved for integration.

* In multiplication keep all coefficients through degree two. For the other operand use $c',g,j,r'$. The discarded products are bounded by
\[
 r(|c'|+g+j+r')+r'(|c|+f+h)+h(g+j)+fj.
\]
* For a unary function at $c$ with first three coefficients $x,y,z$ (including its constant), store $x+yL+yQ+zL^2$ through degree two. With $g=h+r,\ d=f+g$, an absolute error at most $\epsilon$ in **each** of $x,y,z$ and Taylor remainder bounded by $w d^3$, add
\[
       \epsilon(1+d+d^2)+|y|r+|z|g(2f+g)+w d^3 .
\]
Here $y,z$ in the formula are the computed coefficients. The reciprocal and square root put their coefficient error in a separate interval.
* For a reciprocal use $c^{-1},-c^{-2},c^{-3}$ with remainder factor $1/(c^3\inf T)$ by the geometric identity. For a square root use the usual Taylor coefficients and $3/(8c^{5/2})$. Indeed the binomial series for $\sqrt{1+u}$ has absolute coefficient sum from degree three on equal to $3/8$ by taking $u=-1$. Both require positive lower endpoint.
* To integrate, average over the fourth variable. Discard its odd powers and replace its square by $1/3$, retaining the full radius. Multiply by the interval length. In the row sums the half-length is already in the weight, so the averaging function is called with parameter one for the remaining factor two. This returns a model in the other three variables and hence preserves cancellations involving the fields. The exponential weight is included **before** averaging. The stored half-width factors have an extra $10^{-15}$ relative allowance for their evaluation, either in the weight or explicitly in the derivative code.

Here are details of the binary64 guards in this arithmetic. A rounded basic operation contributes at most $2^{-53}$ times the absolute real result plus $2^{-1075}$. The positive sums and products estimating a radius have a final inflation by the function up, multiplying by $1+10^{-13}$ and adding $10^{-250}$. Thus the relative guard even allowing for rounding the guard itself exceeds $9\cdot10^{-14}$. Each such nonnegative expression, including the sums of coefficient magnitudes, needs fewer than 100 scalar operations before this inflation. The relative errors are bounded by $(1-2^{-53})^{-100}-1<1.2\cdot10^{-14}$. This also allows rounding of the decimal guard constants. For ranges $c\pm d$ an extra $10^{-15}|c|$ is included under the inflation. For mapping intervals into the model, $10^{-15}$ times the sum of absolute endpoints covers the two errors in midpoint and half-width. At the binary powers and grid endpoints here no underflow occurs in that mapping.

In addition the radius includes the following guards for **coefficient** arithmetic, as can be checked in the operators. Sums and scalar products have $10^{-15}$ times the sum or product bound respectively. Products of polynomials have $3\cdot10^{-15}(|c|+f+h)(|c'|+g+j)$. Each retained monomial involves a sum of at most four products, so these bounds follow by the same operation count applied to the sum of absolute terms. Unary coefficients have $4\cdot10^{-15}(|y|+|z| f)f+5\cdot10^{-15}|y|g$ for this part, using at most two summands and at most four multiplications per term. The reciprocal adds $4\cdot10^{-15}c^{-1}(1+d/c+(d/c)^2)$ with the computed reciprocal, and square root adds $4\cdot10^{-15}\sqrt c$, using $d<c$ for the latter. Integration adds $2\cdot10^{-15}$ times the magnitudes of the integrated quadratic coefficient and the resulting constant, enough also under cancellation. In the positive sums an absolute underflow contribution to coefficients or a radius is absorbed by $10^{-250}$. For clarity, no potentially large coefficient multiplies an already unguarded underflow in a chain of model operations. Inflation is applied at **each** operator. Within a model product there are just pair products and sums. In the unary expression the only further products after an underflow in a coefficient such as $zL_i$ involve another $L_j$. The unary routine checks a total model magnitude less than $10^{28}$, so even allowing two more factors of $10^{28}$ an error $2^{-1075}$ is below $10^{-267}$. Sums of subnormals in the magnitude calculations are exact when subnormal. The guard covers these contributions. In calculating the unary remainder bounds before this routine, reciprocal centers have reciprocals below $10^{26}$ and root centers exceed $10^{-40}$. Thus none of the powers in their coefficient formulas approach underflow.

## 3. Scalar functions and first derivatives

The scalar exponential reduces by halving until the argument has magnitude at most $1/8$, then uses the Taylor polynomial through degree 14 and squares back. The range is $[-700,650]$. For the small argument the truncation is below $10^{-24}$ and the sum of absolute terms below $1.14$. Thus $6\cdot10^{-15}$ relative error is sufficient there, by the 42-operation bound divided by $\exp(-1/8)$. Repeated squaring at most 13 times gives relative error less than $6\cdot10^{-11}$, using $(1+6.2\cdot10^{-15})^{8192}$. The end values are normal. The model uses $10^{-10}$ relative allowance and $.1666666668$ times the upper-end exponential for the cubic remainder factor.

For the scalar log the mantissa $x$ after extracting a power of two lies in $[1,2)$. Use the odd inverse hyperbolic tangent series at $(x-1)/(x+1)$ through degree 37, with factor two. The argument is in $[0,1/3]$ and the omitted sum is bounded by $2\cdot 3^{-39}/(39(1-1/9))$. The stated decimal for $\log 2$ differs by less than $10^{-16}$ in binary64, verifiable with the same series at $1/3$. With arguments between $10^{-100}$ and $10^{100}$ the power-of-two exponent has magnitude at most 333. The resulting absolute error is below $10^{-12}$, by bounding rounding of the series by 100 operations on an absolute sum below one, a derivative at most 3 for the argument error, and rounding the exponent term and sum. This bound also works when $1-x$ is formed for the log in the next paragraph, with an extra relative rounding before taking the log. There is slack of more than a factor five in the absolute log bound.

The routine special uses the functions $\phi_i$ ($i=1,2,3$) and $L_i$ ($i=1,2$) of scalar.md. It computes the first three ordinary Taylor coefficients about the input center $x$.
* For $|x|\le1/2$, use their series, through power 54 for $L_i$ and through factorial $18!$ for $\phi_i$, differentiating the Horner recurrence. The three tail errors are below $10^{-14}$. For the largest log-series tail the bound is $\sum_{k\ge55} k(k-1)2^{2-k}/(2(k+i))$. The three absolute sums of retained terms at $1/2$ are each below 8. Fewer than 500 individual rounding steps along any expansion path thus suffice for the allowance $10^{-12}$, including the Horner denominators. For example the factorial recurrence starts at one, takes $1+x s/k$ at descending $k=18,\ldots,i+1$ and divides by $i!$ at the end.
* Otherwise start with the exponential or $-\log(1-x)$ and its two higher coefficients. Subtract the appropriate constant and divide by $x$ successively, at most three times. For a numerator whose coefficients after constant subtraction are $y,z,w$, the three new ones are $u=y/x,\ v=(z-u)/x,\ (w-v)/x$. With $r=1/|x|<2$ the error amplification for one step is bounded by $r+r^2+r^3\le 7r$. Two steps give $r^2+2r^3+3r^4\le17r^2\le34r$ for the last coefficient, by expanding the two divisions. Three give at most $r^3+3r^4+6r^5\le124r$. The bounds for the first two coefficients are smaller. With the base errors above, including the products for derivatives, this gives the allowances in the code. For the log the common allowance is $10^{-10}$ times one plus the sum of absolute starting coefficients. For exponentials it is $2\cdot10^{-10}r(1+|\exp x|)$ times 40 or, for three steps, 500. To bound the added arithmetic rounding one may replace the starting errors in these amplification bounds by the starting errors plus $10^{-13}$ times one plus the absolute starting sum. Expand each output as a linear combination of the inputs and the subtracted constants. Each path has fewer than 20 rounded operations and the constants are at most one.
* For the log integral the geometric remainder is bounded by the absolute second coefficient with its error, divided by $1-\sup T$. Indeed the additional factor under the integral after the quadratic term is at most $|u|/(1-\sup T)$ for an increment $u$. For $\phi_i$ use $\int_0^1\exp(r x)(1-r)^{i-1}dr/(i-1)!$. This gives $\max(1,\exp(\sup T))/(3+i)!$ for the third coefficient bound. The code rounds the multipliers upwards with slack, also using the $i=2$ bound at $i=3$.

For the critical corner type $V$ is a pair of models, a value and its first partial derivative. Arithmetic uses the product and chain rules, with $\phi_i'=\phi_i-i\phi_{i+1}$ and $L_1'=1/(1-x)-L_2$. The call for mode zero differentiates with respect to $q/a$ at fixed $a,v$, and mode one with respect to $v$ at fixed $a,q/a$. Formula selection in $H_1$ is between identical functions. Differentiation is before integration. The numerical quadrature partition is simply a covering of the integration domain, including when it varies from one parameter box to another.

## 4. Infinite tails

For $M,M_2$ the two integrands without the exponential weight are bounded by $1+Y$. Use $I\ge a$ on chart zero and $\zeta\le1+T$ on chart one. Hence truncation at 160 with error $10^{-30}$ suffices. In the derivative test at 224 the corresponding functions and their derivatives are bounded by $4(1+Y)^3$. Indeed $m_0=(1+t(q/a)Y\phi_1(-T))^{-1}$ has derivative of magnitude at most $Y$, and $|\partial E|\le Y$. The same $10^{-30}$ suffices.

For the main tail one needs only an **upper** bound. Drop the log correction and the negative term with $\phi_2(L)$. The guard on $g_+$ gives $K'\le 1.5T+3$ by $g_+\ge0,\ b\ge0,\ \zeta R_0\le1$. Thus
\[
  \exp(-Y) E\phi_2(K')\le \tfrac12 \exp(3-Y/2).
\]
Use $\zeta\le1+Y,\ m_0\le1$, and the bounds checked in calc, in particular $|J|<4,\ |E_p|<3,\ |g|<3,\ |Z_h|<8,\ |X_j|<12,\ N<3,\ j<3$. They bound the remaining integrand including its weight by $10^6(1+Y)^2\exp(-Y/2)$. This is also a bound for the upper tail with $t_j+A_1$ in (15), and there one can multiply by $2H$ since $m_0=H\zeta/Y$ for $K=1$. Integration from 160 costs less than $10^{-12}$ or $10^{-12}H$ respectively. In this step the tail is bounded from above in the **final sum**, never used in another nonlinear operation.

For the critical derivative test $\zeta=(q/a)Y m_0$, so $|\partial\zeta|\le Y+Y^2$. In (7) the parameters and first derivatives checked at the end of critical are bounded in magnitude by 10 and 100 respectively. Also $av\le1/32,\ T\le Y/64,\ |b|\le10/32,\ \zeta E\le1$. This gives $|L|,|K'|\le 8+Y/64$ from the two formulas preceding (7). The function $\phi_2$ and its derivative are bounded there by $\exp(8+Y/64)$. For instance in (7) the quantities $R_0,m_0,\zeta,b$ have values and first derivatives bounded by $200(1+Y)^2$. The two arguments $L_b,K_b$ have values bounded by $300(1+Y)$ and derivatives by $10^6(1+Y)^3$ using $|\partial T|\le Y$. Thus $10^{22}(1+Y)^8\exp(8+Y/64)$ bounds both the unweighted integrand and each derivative by the product rule. The integral against $\exp(-Y)$ from 224 is less than $10^{-12}$. This also justifies differentiation at the faces by dominated convergence, with one-sided derivatives where necessary.

These checks complete the arithmetic part. Together with [thin.md](thin.md) and [scalar.md](scalar.md) they prove the strict macroscopic spin inequality needed for the full law.


## 5. Optional sensitivity check

**Computer-assisted diagnostic.** [wider.py](wider.py) writes a temporary copy of the verifier with the main coefficient roundoff allowances multiplied by eight, increased radius inflation and larger allowances for computing the exponential and special functions. It changes only the arithmetic preceding the definition of the integration row. It leaves the analytic tail bounds and all subdivision and acceptance rules unchanged.

~~~bash
python3 -B submission/wider.py
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno \
    .tmp/wider.cpp -o .tmp/wider
OMP_NUM_THREADS=6 .tmp/wider > .tmp/wider.out
diff -u submission/wider.txt .tmp/wider.out
~~~

The [recorded run](wider.txt) has the same leaf counts with zero failures, with the derivative bounds slightly closer to zero. This tests sensitivity to the guards. It shares the analytic formulas and the Taylor arithmetic of the main calculation.
