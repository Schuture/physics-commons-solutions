# A finite check for missing mass and a uniform expected-time algorithm

## What this adds

**Proved.** There is a finite way to use *one-sided* accuracy of proposed probability weights, including when no bound on the total probability of outcomes missed by the evaluator is available. It uses a return experiment for a reversible walk. This file proves the reduction analytically. [audit.md](audit.md) and [twirltest.md](twirltest.md) supply the one-sided algorithm and prove eventual success in the informative regime, using the computer-assisted estimates for [theorem.md](theorem.md).

Together they give a second version of the main result. It avoids needing the unknown switch size and even the unknown successful tuning parameters as inputs. Given the physical parameters with efficient arithmetic and the active count, and rational error budgets, it has a finite correctness guarantee at every size. For each fixed tuple the time and precision are polynomial **in expectation**, uniformly over input circuits. One can put a deterministic polynomial time and precision cap on attempts at any fixed tuning, with a possible indication of failure in preliminary validation. The probability of needing larger caps at one suitable fixed tuning becomes smaller than any inverse polynomial. The original result with *worst-case* polynomial bounds uses existence of constants, as in the statement of theorem.md. We distinguish these two quantifier and runtime guarantees.

The finite check also applies to other evaluation and sampling reductions. The reason for including it here is that the fitted-field proof originally used the limiting entropy and a sequence of concentration statements with no finite-size stopping rule.

## 1. The return experiment

Fix one circuit and an arbitrary table of positive weights $w(s)$ on the output masks. The table can be random, drawn once. Use lazy evaluation of independent entries, keeping a common value upon revisiting an entry. For any path and intermediate tables as in [excursion §§1–3](excursion.md) let $q$ be the **subprobability** of first reaching the top before a return to bottom within $m^5$ steps, and then taking $m^2$ horizontal steps on top. Reverse this procedure from a proposed top state $s$. First take the horizontal steps, then make a walk from the top, succeeding if it reaches bottom through a positive number of steps at most $m^5$ before returning to any top state. Count a first hold at top as a return. Let $b(s)$ be its success probability. Then
\[
                              q(s)=w(s)b(s).                     \tag{1}
\]
This is termwise detailed balance, with bottom mass one. The horizontal steps use the same reversible top weights. One may average over **any** distribution of paths and intermediate tables at the given circuit and top table, using the same distribution in the two procedures. This requires no Haar assumption.

Fix $T=m^5$ for $m\ge2$. Run the forward experiment once. On success at $s$ choose $j$ uniformly from $0,\ldots,T-1$ and run $j$ independent reverse experiments from $s$, with fresh paths and intermediate tables but the same top table. Keep $s$ only if all these experiments fail. Its probability of being kept is
\[
             \frac1T\,w(s)\,[1-(1-b(s))^T].                       \tag{2}
\]
Indeed multiply (1) by the finite geometric average, also valid at $b=0$. The new factor in brackets lies between zero and one. In particular the measure $r$ defined by multiplying the kept subprobability by $T$ is **dominated by the table**, regardless of its total weight.

One can stop and declare no output on exceeding any fixed computational cap in this experiment. The domination remains true. Use rational weights and independent fair bits to make all rational categorical choices, killing the trial if the dyadic interval for a uniform variable still straddles an endpoint after the bit cap. This too can only reduce each kept probability. More formally, run the uncapped finite model with exact categorical choices on a probability space of infinite bit streams and then kill the indicated paths. For an interrupted evaluation use the value assigned by the uncapped model in that comparison only. Internal numerical algorithms defining entries and paths may use any bounded deterministic rounding rules with finite coins. In particular one need not compute a reverse probability or the total weight.

## 2. A one-sided guarantee suffices

Take a rational target $\tau>0$ with $20\tau<\epsilon\delta$ and $\tau<1/100$. Decrease it by a fixed factor if necessary. Suppose the **top** algorithm at a proposed tuning guarantees
\[
                  \mathbb E_{U,\mathrm{table}}\sum_s
                             (w(s)-P_U(s))_+\le \tau .           \tag{3}
\]
No condition is needed on the intermediate weights except the finite table conventions. Redraw the top table and all other randomness on each independent trial, and write $r_U$ for the resulting averaged scaled kept measure. This includes the handling of the input rounding, as specified in §4. By (2) and convexity, the mean total positive excess of $r_U$ is at most $\tau$. If
\[
                           \mathbb E_U r_U(1)\ge1-3\tau,          \tag{4}
\]
where argument 1 denotes total mass, then $\mathbb E_U\|r_U-P_U\|_1\le5\tau$. Normalize by repeating trials up to $\lceil 2T\log(1/\tau)\rceil+1$ times, with any fallback on timeout. On $r_U(1)\ge1/2$ the timeout costs at most $\tau$, and conditional success has TV error at most $\|r_U-P_U\|_1$ by normalization. On the other circuits TV is at most $2\|r_U-P_U\|_1$. The mean TV is thus at most $11\tau$. This analysis uses the actual returned law, including all trial caps.

Estimate (4) *before* using the supplied circuit by drawing independent input circuits and one trial at each. The variables are zero or $T$. Use acceptance threshold $1-2\tau$, requiring error at most $\tau$ except with a prescribed probability $\eta$. It suffices to make the bias of the simulated Haar input below $\tau/2$ on this scale and to use
\[
                \left\lceil 2 T^2\tau^{-2}\log(2/\eta)\right\rceil
\]
trials by Hoeffding. This is polynomial even at $\eta=\exp(-m^C)$ for a fixed $C$. A tuning passing the test outside the indicated statistical error satisfies (4). A tuning with mean at least $1-\tau$ passes outside this error. All acceptance decisions use validation data independent of the supplied network.

## 3. Why the test eventually succeeds

Suppose the top table is as accurate in mean $\ell^1$ as (2) of excursion, with a high fixed exponent $B$, and use the construction there for all the intermediate layers, where the same bound holds at sufficiently large dimensions. It suffices to have these bounds in the comparison model with accurate approximations of its exact matrices and a coupling costing smaller than every inverse power, as in excursion §5. In this argument condition on the given $U$ and top table. Draw all other path data afresh when using (1). The top table is computed from $U$ independently of the other layers.

Let $a$ be the conditional total probability of reaching top. The good-path argument of excursion §§2–3 gives $a\ge c m^{-2}$ except on probability $O(m^{9-B})$ over $U$ and top table for some fixed $c>0$. Indeed the small layers through dimension $m$ on the first path are independent of both conditioning variables. For the bridge use the same Markov argument conditional on both, charging the bad top table as well. With $\Delta=\|w-P_U\|_1$, (6) of excursion gives
\[
             \|q-aP_U\|_1\le (2+2m^2)\Delta+e^{-\Omega(m)} .
\]
In particular $\sum_s w(s)|b(s)-a|$ is at most this bound plus $\Delta$. On $a\ge c m^{-2}$ the mass in $w$ where $b<a/2$ is therefore at most $O(m^4)\Delta+e^{-\Omega(m)}$. On the other strings the missing factor $(1-b)^T$ in (2) is exponentially small. Since $|w(1)-1|\le\Delta$, the mean scaled kept mass is at least
\[
                   1-O(m^{9-B})-e^{-\Omega(m)} .
\]
On bad paths one just uses nonnegativity for this lower bound. Coupling errors and timeout on ambiguous draws cost at most $T$ times their probabilities. For a fixed accurate tuning they can be smaller than any inverse power. In particular a sufficiently high fixed accuracy in the two-sided estimate makes validation pass with the stated confidence for every sufficiently large size. This is where the two-sided asymptotic result is needed. It is absent from the soundness proof in §2.


## 4. Rounding and the search over tunings

Here are precise conventions so the validation applies even with arbitrary input errors at the requested precision. For the comparison trial use an exact Haar $U$ rounded to the nearest point in a dyadic mesh of width $h$ in each real coordinate. The evaluator of audit.md guarantees (3) for the comparison trial, using the deterministic operator error bound $2mh$. During validation, approximate a fresh Haar draw closely enough that the rounded value disagrees with probability below $\tau/(2T)$ in each trial. For actual use, request the same precision or better, so arbitrary entry errors can change the rounded value on a set of Haar probability at most $\tau$ for each selected tuning. Conditional on the independent selection, the same rounded network can be used for all repetitions. This last discrepancy costs at most $\tau$ extra mean TV.

For detail, at $m\ge2$ each real component has density bounded by $2m$ by the sphere marginal (integrate the uniform complex sphere over the remaining coordinates). Thus the chance of any component being within $u<h/4$ of a rounding boundary is at most $100m^3 u/h$ by a union bound. Take $u$ sufficiently small. To simulate a Haar matrix use independent uniform columns on successive complementary spheres as in excursion §5. Alternatively use Gram–Schmidt on an independent complex normal matrix with variance one per entry. Generate normals by the polar transform there. One may use interval arithmetic, aborting on an uncertified large value or small denominator and counting any aborted trial as zero. To bound bias, choose dyadic $\zeta<\tau/(100 T m^3)$. With failure probability below $\tau/(4T)$ all uniforms in those draws are within $[\zeta,1-\zeta]$ and every exact residual norm in Gram–Schmidt exceeds $\zeta$. Indeed given preceding columns even the last residual contains one standard complex normal coordinate, with probability at most $\zeta^2$ of modulus below $\zeta$. Norms on this event are at most $m(1+\log(1/\zeta))$. Use interval error bounds through the elementary arithmetic and normalized columns with denominators bounded below by $\zeta/2$. Products of polynomially many such Lipschitz bounds need only polynomially many guard bits in $m,\log(1/\zeta),\log(1/u)$. Choose $100m^3u/h<\tau/(4T)$. This proves the required bias control. The same generation rule with smaller error can be used for the random completions in audit.md.

For fixed tolerances the following is one uniform scheduling rule. For inverse polynomial tolerances take $\tau$ a sufficiently small fixed inverse power and rational multiple, increasing the powers of accuracy as in the proof. The analytic tests in [audit](audit.md) are sound for **every** rational tuning, using zero if a needed upper bound or computation fails. Enumerate finite tunings and try the first $j$ at stage $j=1,\ldots,m$ with a time cap $m^j$ in an individual forward and return trial, keeping the killing convention of §1. Cap the input mesh bit request by $m^j$ too. A tuning with requests over the cap is skipped. Give every tested tuning statistical failure budget
\[
                         \eta=\tau\,2^{-m^{C_0}}/(m+1)^3
\]
for a sufficiently large fixed integer $C_0$. Round up the validation sizes by computable integer bounds. Any time taken by setup, including preliminary deterministic bounds, can be capped separately at $m^j$ with skipping on exhaustion. Use a fixed universal implementation of the trial and the same time cap in actual use. The generation of approximate Haar test inputs, and the validation loop itself, have their own polynomial overhead in the cap, $m^{C_0}$ and $\tau^{-1}$. Searching through a standard enumeration with polynomial overhead per string suffices. Stop on first validated tuning. If none passes, use the explicit finite enumeration of containment §5 at error at most $\tau$. The latter also handles dimension one. For the closed region the computable finite test of containment §5 is available directly at fixed tolerances. When searching without a branch decision one may first try this test at a small rational part of the error budget, using **only** its certified fast branch on success. For fixed tolerances this suffices also at equality. Our uniform expected-time assertion with inverse powers here concerns the informative regime.

For every size the chance that any statistical test is unsound is at most $\tau$. On the remaining validation outcomes, either §2 applies, with at most $\tau$ extra mean error at the rounded input, or a separately certified algorithm is used. Thus mean TV is below $20\tau$ and Markov gives the claim. Conditional upon the preliminary selection, worst-case cost on the actual input is bounded by the corresponding caps and overhead. A comparison trial described by a fixed successful tuning eventually fits in the caps of some **fixed** stage $j_0$ on every path. It then passes with failure probability at most $\eta$ by §3. Consequently for all sufficiently large $m$ the probability of going beyond that stage is at most $\eta$, even with earlier trials of other tunings. The cost through that stage is polynomial. The maximum cost through the last stage is $\exp(O(m\log(m+1)))$ times polynomial overhead for fixed error exponents. The fallback can use at most $\exp(O(m^2\log(m+1)))$ bit operations eventually by enumerating the sectors through $m^2$ and expanding the pair polynomial, since the physical tail beyond this is eventually negligible. For smaller sizes one can increase the cutoff until the tail test passes. For instance $C_0=6$ suffices. This proves polynomial expected cost at each fixed parameter tuple, uniformly in the supplied network, including the preliminary search and any input precision requested. The argument does not bound the *worst-case* search time by a polynomial with a known exponent.

For a fixed rational tuning the comparison procedure is an ordinary finite randomized algorithm with bounded bit usage. To ensure table consistency under all time caps, define an interrupted trial by prefix truncation of a fixed finite execution with prespecified reading order, dyadic input and independent coin tapes per table entry. Its time is counted as part of the trial. An abort in an internal approximation defining a weight may instead set that entry to its prescribed floor, consistently on any revisit. The time cap on the trial can always kill its output. The sample mean is computed for this very same capped law.


## Finite diagnostic

[return_checks.py](return_checks.py) performs 378 exact comparisons for (1)–(2). It propagates the killed forward and reverse distributions independently at sizes through three, varies the horizontal time and the killing cap, and averages two different intermediate tables with shared top weights. The [output](return_checks.txt) is reproducible with the Python standard library by running the script from the workspace root.
