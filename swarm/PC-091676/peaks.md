# Sharp peak control inside a prescribed gas

**Status: proof.** In a dense gas there is a sharp distinction between what is fixed by its measured local spectrum and what can be programmed coherently. We calculate the maximum field amplitude attainable at a chosen event under a budget on the individual log normings. The **dressed** density of available states gives the coefficient. A consequence is an explicit failure of fourth-moment inference from even the leading fluctuating hydrodynamic measurements alone.

## 1. Result

Use the hypotheses of [proof.md](proof.md), with the original random pole and conditional position samples. Choose any fixed event \((X,T)\) in Euler coordinates. Set
\[
            f=f(X,T,\cdot),\qquad p=f/(1-Kf).
\]
Let \(a(z)\) be bounded measurable on \(S\), bounded below by a positive constant. For any physical scale \(r\to\infty\) with \(r/L\to0\), allow all normings with
\[
               |\log|b_i|-2\eta_i L Y_i|\le r a(z_i)
\]
and unrestricted phase. The global eigenvalues must stay **exactly** the same. Then
\[
 \boxed{\displaystyle
       \frac1r\max_b |q_b(LX,LT)|
               \ \xrightarrow{\Pr}\ 2\int_S a(z)\,p(z)\,dA(z) .}        \tag{F1}
\]
In particular, for placement freedom \(\pm r\) in each physical dressing position, take \(a=2\eta\), giving \(4\int \eta f/(1-Kf)\,dA\). For a uniform log budget use \(a=1\). The same result holds about the original annular moduli since they change the budget by \(O(1)\). Finite maxima exist by compactness and continuity of (8) for each draw. The constructive lower bound below uses only data known at launch, including the prescribed focus event.

To see the consequence, choose a point of positive density and \(L^{1/3}\ll r\ll\sqrt L\). Program the normings by the construction below. Every fixed finite list of macroscopic spectral tests and integrated intensities, at launch and after propagation, has the original law of large numbers and first Gaussian fluctuations. This follows directly from [phases.md](phases.md), (R2). Nevertheless on any fixed Euler cell \([A,B]\) containing \(X\) in its interior,
\[
           \frac1{L(B-A)}\int_{LA}^{LB}|q_b(x,LT)|^4\,dx
                          \ \longrightarrow +\infty
                       \quad\text{in probability}.                     \tag{F2}
\]
The reference fourth moment in the annular ensemble stays bounded in expectation by [local-law.md](local-law.md), §6. This example is outside the equilibrium assumptions behind the usual moment relation. In particular (F2) concerns one fixed time, without time averaging. It demonstrates a need for control of the short-scale ensemble or uniform integrability if connecting a measured DOS to high moments.

## 2. Counting the available labels

In the finite maximizing signs of (L7) at this event set the nominal \(\log|b_i|=2\eta_i L Y_i\). Write \(\lambda_i=\log|(v_i)_1/(v_i)_2|\) for the corresponding raw log ratios at the event. Let \(a_*\) be any fixed bounded measurable function with strictly positive lower bound. Put
\[
            J=\{i:d_i< r a_*(z_i)\}.
\]
For either sign, and any fixed bounded measurable \(w\),
\[
          \frac1r\sum_{i\in J,\ s_i=\pm1} w(z_i)
               \ \xrightarrow{\Pr}\
                    \int_S w(z)\,\frac{p(z)a_*(z)}{2\eta}\,dA(z).
                                                                         \tag{F3}
\]

Here are details for the whole range of \(r\). For \(r\le N^{5/6}\) use the anchor in [mesoscopic.md](mesoscopic.md) at the given event (shift its base point by \(A r/L\)). Use (M4) with \(n=r,D=r a_*\), treating the radial mark as constant. The proof of that estimate only requires the bounds on the thresholds. The integral of the increment times \(L\) equals \(r\) times the right side up to \(O(r^2/L)\) by Lipschitz continuity of \(H_y\). Conditional variance in the replacement law is bounded by the sum of probabilities times squared weights, \(O_{\Pr}(r)\) by the same estimate, so the error divided by \(r\) tends to zero. This proves (F3) for the minus sign. For plus, reverse \(\lambda\) and the signs. The log-weight comparisons are invariant since the channel-one sum changes by a constant under simultaneous reversal. In the calculation of (M4) use \(\widetilde H(u,z)=m(z)-H(-u,z)\), \(\tilde y=-y\), and reverse the location parameter \(X-vT\). The triangle bound is now to the left. The translated conditional density, (M5), the independent tail masks, and every estimate in (M4) have this same reflection. Thus the right side is unchanged.

For \(r>N^{5/6}\), by (15) and concentration as in (M5),
\[
           s_i d_i=2\eta_i L (y(z_i)-Y_i)+O_{\Pr}(\sqrt N\log^2 N)
\]
uniformly, where \(y=h(X,T,\cdot)-vT\). For the nominal indicator that this right-hand main term lies between 0 and \(r a_*\), or between \(-r a_*\) and 0, the independent weighted sum has the same expectation to \(O(r^2/L)\) and variance \(O(r)\). The error in the indicator affects only two strips of total expected count \(O(\sqrt N\log^2 N)=o(r)\) on taking a sufficiently large fixed constant in the uniform bound. This follows from (L6) or the bounded joint density of \(Y,z\). Markov proves (F3).

The opposite signs on this list screen each other's interaction. For each fixed large \(C\),
\[
       \max_{j:\ d_j\le C r}
             \left|\sum_{i\in J,\ i\ne j} s_i G(z_j,z_i)\right|
                                =o_{\Pr}(r).                            \tag{F4}
\]
Indeed for the Green function cut off at a fixed value, (F3) for both signs cancels the limit uniformly in the probe on \(S\) by a finite net and uniform continuity of the truncated kernel, using \(|J|=O_{\Pr}(r)\). To restore the singularity, for any fixed \(\delta>0\) and \(B\ge1\), the expected number of \(j\) with \(d_j\le Cr\) and
\(\sum_{i\in J,i\ne j}(G(z_j,z_i)-B)_+>\delta r\)
is at most
\[
 C' r\exp\left\{-\delta r+C' r
     \sup_{z\in S}\int_S(\exp((G(z,w)-B)_+)-1)dA(w)\right\}.
\]
Distinguish \(j\), expand the exponential moment of the sum as a product and use (L9) as in (P1) of [readout.md](readout.md). The supremum tends to zero by the uniform planar tail. First choose \(B\) large, then \(r\) large. This proves (F4). Furthermore for \(C\) sufficiently large, with probability tending to one,
\[
          \sum_{i\in J}G(z_j,z_i)\le d_j/4
                              \qquad(d_j>C r).                          \tag{F5}
\]
Use the same estimate without truncation, integrating the distinguished margin over \(d>Cr\) against \(e^{-d/4}\), while the other labels cost at most \(\exp(C'' r)\) with \(C''\) independent of \(C\). Choose \(C>\sup a_*\) and \(C>4C''\).

## 3. A deletion leaving a negligible field at the event

Remove \(J\) from the *raw* soliton data, retaining all original norming parameters of the other labels for now. Keep their original maximizing signs. If the log ratios on the remaining labels are also changed by \(\Delta_j\), their new signed margins are
\[
     d_j^- =d_j+s_j\Delta_j
                       +s_j\sum_{i\in J}s_iG(z_j,z_i).
\]
In either of the following situations, with probability tending to one \(d_j^-\ge c d_j\) on the rest, for some \(c>0\).
* Take \(a_*=(1+\epsilon)a\), \(0<\epsilon<1\), and any \(|\Delta_j|\le r a(z_j)\).
* Take \(a_*=(1-\epsilon)a\) and \(\Delta_j=0\).

For \(d_j\le C r\) this is (F4) and \(d_j\ge r a_*(z_j)\). For larger margins use (F5), increasing \(C\) if necessary. All remaining margins thus exceed a positive constant times \(r\). Write the dressing matrix of the remaining poles at the event as
\[
          D_- = E_-\operatorname{diag}(B_+^-,B_-^-)
\]
with these retained signs. Then, uniformly over all allowed changes on the rest in the indicated case and all its phases,
\[
            |q_-|+\max_{i\in J}\|E_-(z_i)-I\|=o_{\Pr}(1).               \tag{F6}
\]
Indeed the sums (L13) with \(c d_j\) on the remaining labels vanish exponentially in probability by (L9), since \(d_j\ge c' r\) there. The inverse in (L3) is then bounded by a Neumann series. In (L8), for evaluation at any removed label use the corresponding inverse distances multiplied by \(e^{-c d_j/2}\). The expectation of the sum of these bounds over the candidates \(d_i\le r\sup a_*\), \(j\ne i,\ d_j\ge c'r\) is \(O(r e^{-c''r})\) by (L9) and planar integrability. The first coefficient at infinity is also small. This proves (F6).

## 4. Upper bound and construction

For the first deletion, putting back the removed labels adds at most \(\sum_{i\in J}2\eta_i\) to the modulus, by (10) in the main proof. Apply (F6) and (F3) to get the upper bound in (F1) with factor \(1+\epsilon\).

Use the second deletion to attain the lower bound. At the event, fix the unit vector \(e=(1,1)^t/\sqrt2\). For each removed label independently prescribe its original Darboux column \(v_i\) at the event parallel to \(D_-(z_i)^{-1} e\). This determines a nonzero finite complex \(b_i\) by (2) on the high-probability event in (F6). Indeed the two components of \(E_-^{-1}(z_i)e\) are near \(1/\sqrt2\). The required raw log ratio is therefore
\[
        \sum_{k\notin J}s_kG(z_i,z_k)+o_{\Pr}(1)
\]
uniformly on the removed list. Its difference from \(\lambda_i\) is bounded by \(d_i+o_{\Pr}(r)\) by (F4). Since \(d_i\le(1-\epsilon)r a(z_i)\), the controls fit the budget with probability tending to one. Use the nominal launch on failure of this explicit feasibility test.

Adding a removed label to the dressed rest now uses exactly the projection \(ee^*\) in (10). Every previously added such factor acts on \(e\) by multiplication by a nonzero scalar at the next pole, so the entire list uses this one projection. The field at the event is exactly \(q_-+\sum_{i\in J}2\eta_i\). Equations (F3) and (F6) give the lower bound with factor \(1-\epsilon\). Let \(\epsilon\downarrow0\) to prove (F1).

For (F2) fix just one \(\epsilon\), for example \(1/2\). On \(|x-LX|\le1\), the changed raw log ratios differ from the nominal ones at the event by at most \(C r\). The same finite tail estimate as (R6) in [phases.md](phases.md), now at orders 1 and 2, gives bounds \(O_{\Pr}(r)\) and \(O_{\Pr}(r^2)\) on the Laurent coefficients, simultaneously on this offset interval. Indeed the active count at threshold \(C' r\) is \(O_{\Pr}(r)\) by (L9), and the elementary-factor expansion bounds each fixed order \(j\) by \(O_{\Pr}(r^j)\) as in §6 of the local proof. Its spatial Lax equation gives \(\sup|q_x|=O_{\Pr}(r^2)\). Thus with probability arbitrarily close to one a peak of height at least \(c r\) has modulus at least \(c r/2\) throughout an interval of length \(c'/r\), with \(c'>0\) chosen for this probability. The fourth-power integral is then bounded below by \(c'' r^3\), proving (F2).

The maximal amplitude of a completely synchronized soliton list and very large coherent waves are known phenomena. The additional constraint in (F1) is the **individual** log budget about a prescribed random gas with the global list held fixed. The factor \(p\), the deletion argument and the persistence of the measured DOS and leading transport fluctuations are important in this setting. See [the source comparisons](sources.md).


## 5. A finite example with all poles retained

**Computer-assisted proof of the example, numerical choice of inputs.** Start with the exact binary inputs of the first 512-pole pair in [finite-pairs.md](finite-pairs.md). Change profile A only, retaining its poles, \(y_i=LY_i\) and 496 of its \(\zeta_i\) exactly. Choose the event \(x=-L/2,t=0\). For the trial design in [peakcheck.py](code/peakcheck.py), use improving single-label flips from the signs of \(x-y_i\), choosing the most negative margin at each step until none is negative. Select the 16 smallest margins. Global optimality of these choices is unnecessary for the example. Pull \((1,1)^t\) back through the remaining dressing factors as in §4. Set the new \(\zeta_i\) to the resulting ratio of second to first component times \(\exp(-2\eta_i y_i-2i z_i x)\), rounded to binary64 per component. The [stored array](results/peak_512_16.npy) defines the exact modified launch. It need not satisfy the original annulus constraint.

The verifier treats every input component as an exact dyadic number. It checks the positions, pointwise values by all-pole sequential dressing, and hard and Jensen populations of the four original measurement windows by the same proof as [finite-pairs.md](finite-pairs.md). The verified log changes are at most 50, corresponding to physical dressing-position changes at most 24. The sum of the 16 one-soliton heights is 32.54610464918. The actual amplitude before and after is **0.48178130186 and 32.54576325437** at the chosen point. These decimals and those for mean intensity below have absolute error less than \(2\cdot10^{-10}\). Counts are exact.

| time | cell | before, three disks | after, three disks | mean intensity before | after |
|---|---|---|---|---:|---:|
| launch | left | 44,54,20 | 44,54,20 | 0.92032737579 | 0.92032737579 |
| launch | right | 57,31,42 | 57,31,42 | 1.02286154696 | 1.02286154696 |
| \(T=1/2\) | left | 32,52,49 | 32,52,49 | 1.03548697429 | 1.03597481930 |
| \(T=1/2\) | right | 36,35,28 | 37,35,28 | 0.77513906903 | 0.78314900711 |

The left and right windows are \([-L,0]\) and \([0,L]\). In particular one downstream hard count *does* change. The comparison concerns the ideal mathematical field. The coherent launch is designed with high precision and no noise tolerance for retaining its peak is inferred. See [the proof output](results/peak_512_16.json). The finite demonstration illustrates the separation between peak and spectral control. The asymptotic coefficient and the divergence in (F2) are proved above independently.

