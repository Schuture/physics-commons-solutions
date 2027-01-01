# The measured joint null probability determines the tolerance

**Theorem 12. Proved.** A common cause of stage correlations is that the amount of phase noise changes from photon to photon. Here is a matching law for *any* distribution of that hidden strength, including intermittent loss of contrast. The receiver never needs to observe the strength on a photon. It uses two interfering path labels at a time to remove an additive leakage offset. The new law can be specified in terms of a joint dark-port measurement on a centered reference.

## 1. Observation channel and result

Use the setup, transmissions and throughput convention of [CASCADE](CASCADE.md), including the ideal rectangular or disk pupil and the discarded local coordinate. Change the number of binary factors on **each** axis to
$$
 K=m+2R,\qquad R=\lfloor Dm/\log(m/\Delta)\rfloor,\qquad
 h=1/(4\sqrt d\,K),
$$
with the same meaning of large fixed $D$. As before $K=O(m)$ uniformly. This change supplies redundancy for the cancellation below. All labels still belong to **one photon**. The same binomial aperture and sequential splitter construction applies with this $K$.

Draw a fresh latent variable, independent of the object, of all displacements and of any sky label. Given it and the position $x$, the transmitted path state is the product from CASCADE §1 with a possibly different dark power $C_i$ on each of the $dK$ labels. Thus its real entries in the bright and dark basis on axis $j$ are
$$
 \begin{pmatrix}
 1-P_i & r_i\sin(2h x_j)/2\\
 r_i\sin(2h x_j)/2 & P_i
 \end{pmatrix},
 \quad P_i=C_i+r_i\sin^2(h x_j),\qquad r_i=1-2C_i .
$$
The latent law may be arbitrary, depending on $m,\Delta$. The main case is $C_i=C\in[0,1/2]$ for all $i$, $\mathbb E C\le1/4$. More generally suppose
$$
 0\le C\le1,\quad 0\le C_i\le1/2,\quad
 c_* C\le C_i\le C_* C,\qquad
 \mathbb E\prod_{i=1}^{dK} r_i\ge e^{-C_0m}                      \tag{J1}
$$
for some random $C$ and fixed positive constants. In the main case the last bound follows by Jensen. Thus the strengths need not agree across labels and can be mutually dependent. The condition concerns conditional **power**, with phases averaged independently given the latent variable. A common coherent phase on all factors need not have this law. Correlations between photons are excluded here.

Keep Gaussian fresh jitter and replacement skies as in THEORY. For $l=\lfloor m/2\rfloor$, choose any $l$ distinct factors, with index set $I$, and put
$$
 P_{\rm null}=\mathbb E\prod_{i\in I} C_i .
$$
This is the probability that all selected factors are dark at $x=0$, **conditional on transmission**, with other labels ignored and with optical illumination and readout imperfections removed. It is between $c_*^l M_l$ and $C_*^l M_l$, where $M_l=\mathbb E C^l$. A direct bypass resetting all labels with probability $f$ may also be added as in CASCADE, in which case the measured null changes to $(1-f)P_{\rm null}+f 2^{-l}$.

For the full transmitted path state, even allowing joint measurements,
$$
 \boxed{\displaystyle
       \eta n_{\rm varying}\doteq a^{-2m}
            (F+P_{\rm null}+f),\qquad
 F=\max\{a,\sigma/\sqrt m\}^{2l}+\sum_i\epsilon_i b_i^{2l},
       \quad a=\Delta/m .}                                       \tag{J2}
$$
One can equivalently replace $P_{\rm null}+f$ by the measured null **including** the bypass, since $2^l\le e^{Cm}$. Under the two readout clocks add the dark term as in (N1), with transmission included in efficiency, for the corresponding one-photon optimum. Charged point probes can replace knowledge of the response law for achievability just as in CASCADE. Equation (J2) is a statement at logarithmic precision. It does not by itself permit a short commissioning measurement of an arbitrarily small probability.

### Consequences

In the main case if the single-label null is $\bar c=\mathbb E C$, then
$$
        \bar c^l\le P_{\rm null}\le 2^{1-l}\bar c .
$$
The bounds follow by Jensen and $C\le1/2$. Both are attained, by a constant strength and by a full loss of contrast on a fraction $2\bar c$ of photons respectively. In particular the calibrated one-label law can be identical on **all** point inputs and yet the log cost can span both extremes in Fig. 1A. Any intermediate $M_l$ is possible by mixing these two strength laws. For example if $\bar c$ is a fixed positive factor times $a^2$ (in range), putting weight $\exp(-\beta L)$ on the second law, $L=m\log(m/\Delta)$, gives every coefficient $2-\min(\beta,1)$, $\beta\ge0$, with the same one-label transfer. The ideal illumination threshold for $P_{\rm null}$ is $a^{2l}$ with the precision of (J2). For general mixtures it is $F$ absent readout noise. With $C$ taking only the values $c$ and $1/2$ the two terms of (N1) are recovered in the new apparatus. No scalar average of the stage powers can specify this phase diagram.

## 2. Canceling the random offset without observing it

Use $y_j=\sin(2h x_j)$. For two distinct binary factors $i,i'$ on axes $j,j'$ (possibly identical axes), project onto
$$
                     (|10\rangle\pm|01\rangle)/\sqrt2 .
$$
Given the strengths and position the **difference** of probabilities is $r_i r_{i'} y_j y_{j'}/2$ and their sum is at most $P_i+P_{i'}$. For a single factor use the difference in the two equal superpositions of bright and dark, giving $r_i y_j$. Thus a power product of total degree $s$ in the $y_j$'s can be obtained by grouping its factors in $\lfloor s/2\rfloor$ pairs and at most one singleton. Use a fresh path label for every factor in the product. The measurement on all these groups has the conditional product law. Score zero unless every pair gives one of the two indicated signs. Otherwise take the product of signs, multiplied by
$$
               2^{\lfloor s/2\rfloor}\big/\mathbb E\prod_{i\ {\rm used}}r_i .
$$
This multiplier is at most $e^{Cm}$ by (J1). Its averaged mean at every $x$ is the desired power product, since the latent variable is independent of $x$. This is why a power of a **sine**, rather than inversion of averaged displaced dark probabilities, is useful here. The two signs on a pair can be implemented by mixing the paths differing only in the indicated labels. The sequential device of CASCADE §2 can extract two factors, test one signed branch and continue. Randomly sampling sign strings and weighting by their reciprocal probabilities also suffices, at most $e^{Cm}$ overhead. There is no exponential number of calibration settings required in the following scheme. For $P_{\rm null}$ one can separately test any desired prefix.

For specificity in a fixed event implementation, conditionally on $x$ and all strengths the product probability of a sign string is a product of pair and singleton terms. If strengths differ, use **the same measurement setting** collecting the string of successful signs on distinct output paths, and pool according to its overall sign, with failures separate. There are two scored event probabilities for each power product, regardless of the number of individual paths. Each can be tested against the complement with a binary POVM. For a sequential network without all those paths, choose independent uniform signs for each group, test only that string, and record the binary hit in a positive or negative bucket according to the chosen product sign. Averaging these settings scales both scored probabilities by $2^{-\lceil s/2\rceil}$, a known common factor. Choosing fresh settings per photon or using fixed proportions for Poisson subexposures yields these same two probability functions and shot-noise bounds. The binary success functions can be measured one at a time by choosing uniformly among strings of a given product sign. For H, randomization within a fixed product sign can be independent on successive gates. Empty products use the constant. In this way a polynomial number of pooled responses suffices for calibration.

For a position component whose moment radius divided by $m$ is $b$ as in CASCADE §2, put
$$
        Q_b=\max(w,b,M_l^{1/(2l)}),\qquad w=\max(a,\sigma/\sqrt m).
$$
For the signal take $b=w$. The rms of each scored observation before bypass is at most $e^{Cm}Q_b^{\min(\lfloor s/2\rfloor,l)}$. Indeed a pair success probability is bounded by $C'(C+h^2|x|^2)$ by (J1). Drop requirements above $l$ and use the $l$-th moment bound on $C$ and the $2l$-th moment of $x$. If $b=1$ use probability at most 1. Expansion of the powers or the $L^l$ triangle inequality gives the claim. In the bypass part just use the multiplier bound.

### Bias, Gaussian correction and allocation

Write $q=2h\Delta\asymp a$. At $x=\Delta u$ use the exact identity
$$
 u_j^s=q^{-s} y_j^s\left(\frac{\arcsin y_j}{y_j}\right)^s .
$$
Truncate the last even series through $y_j^{2R}$, at most $K$ total powers on one axis. The same nonnegative half-radius series bound and tail proof as in CASCADE give pointwise error at most $2^{s+1}(2q^2)^{R+1}$ before products. This is negligible in the full vector after choosing $D$ large. Correct the resulting trigonometric polynomial in the mean by the imaginary Gaussian shift of (N2), now using
$$
 y_j(x+iZ')= y_j(x)\cosh(2hZ'_j)
                 +i\cos(2h x_j)\sinh(2h Z'_j).
$$
Only even powers of the second term survive averaging, so replacing $\cos^2$ by $1-y_j^2$ yields only powers of $y_j$. Every degree drop by $t$ is even and costs at most $e^{Cm}(\sigma/\sqrt m)^t$ by the moment and exponential bounds in (N2). No powers beyond the original are required.

For a monomial of total degree $j$ the weighted sum of rms bounds is consequently at most $e^{Cm}a^{-j}Q_b^{\lfloor j/2\rfloor}$, since the retained powers start at $j$, and the degree-drop factors compensate any losses of pair successes. This is at most $e^{Cm}a^{-m}Q_b^l$. Squaring, averaging over components and applying the same mean subtractions, conversion and allocation as in CASCADE proves the upper bound. The absolute coefficients cost at most $e^{Cm}a^{-m}$. Thus the same readout and calibration argument applies with the pooled event settings. In particular the functions used for charged interpolation are physical probabilities and their supremum over point inputs has the stated variance control. All exponential factors in the summable bias estimate preceding (K3) can be absorbed by choosing $D$ sufficiently large independently of the parameters, since eventually $K\le2m$.


## 3. Converse for redundant labels

The source, sky, bypass and readout terms follow exactly as in CASCADE. The increased number of labels does not affect the input data-processing proof or the lower bound using a maximally mixed bypass, since $dK=O(m)$ and $1/A$ is polynomial. For the new term it suffices to remove the bypass and the skies by data processing. We must control the **whole** output, including unused labels that carry information on the latent strength.

If $M_l\le2w^{2l}$, the source converse suffices. Otherwise define
$$
 g_i=\mathbb E[{\bf1}_{C\ge w^2} C^i],\qquad
 g_l\ge M_l/2 .
$$
The negative testing output of THEORY on the $dK$ labels dominates $e^{-Cm}\Gamma$, where $\Gamma$ is diagonal with entry $g_{|I|}$ on string $I$ of Hamming weight $|I|$. In fact restrict to $C\ge w^2$ and the constant-probability Gaussian event $|Z|\le2\sigma$ (all mass at zero jitter). On this event $|\sin(hx_j)|\le C' w$. Each factor dominates a constant times $\operatorname{diag}(1,C)$ by the scaled determinant argument of CASCADE, using $C_i\asymp C$ and $1-C_i\ge1/2$. Tensor and average. All $g_i$ are positive.

Let $D'$ denote the contrast before losses. We need a little more than the total trace norm estimate when both incident and outgoing strings have high weight. For $i=|I|\le j=|J|$ we have
$$
 |D'_{IJ}|\le e^{Cm}a^m
       \mathbb E\left[\max(w,\sqrt C)^{(i+j-m)_+}\right].         \tag{J3}
$$
To prove this first condition on all the strengths. With $s=\max(w,\sqrt C)$ or $s=1$, vary the source position along the complex line $z u$, $u\in B$, $|z|=s/h$, and average the matrix entry over the real jitter. The entries extend by the explicit sine and cosine formulas without complex conjugation. On that circle the bright diagonal is bounded in modulus by a constant, each single dark index by $C'(s+h|Z|)$ and each pair of dark indices in the same bit by $C'(s+h|Z|)^2$. Indeed the imaginary arguments are bounded, $C_i\le C_* s^2$, and $|\sin v|\le |v|\exp(|\operatorname{Im}v|)$. The jitter-averaged product is bounded by $e^{Cm}s^{i+j}$, since $i+j\le 2dK=O(m)$ and $h\sigma\sqrt m\le C'w$. Analyticity also follows directly from the finite trigonometric polynomials. Taylor coefficients below order $m$ integrate to zero against the testing difference by total-degree matching. Cauchy's bound on the remaining series at $z=\Delta$ gives $e^{Cm}s^{i+j}(\Delta h/s)^m$, since $\Delta h/s\le1/4$. Use $s=1$ for $i+j\le m$, the other choice otherwise. This proves (J3).

The square of the expectation on the right of (J3) is at most $2g_i/g_l$. For $i\le l$ use $g_i\ge g_l$. For $i>l$, $i+j-m\ge i-l$ by $j\ge i$, also for odd $m$. Cauchy–Schwarz bounds the square by
$$
 \mathbb E\max(w^2,C)^{i-l}\le g_{i-l}+w^{2(i-l)}.
$$
Conditional on $C\ge w^2$, the powers $C^l,C^{i-l}$ have nonnegative covariance, by multiplying differences on two independent draws. Hence $g_i/g_l\ge g_{i-l}/g_0\ge g_{i-l}$ and $g_i/g_l\ge w^{2(i-l)}$ as well.

Split the contrast as $H+H^*$ toward the smaller weight, halving at ties. There are at most $e^{Cm}$ entries. Therefore
$$
              \|\Gamma^{-1/2}H\|_{\rm HS}^2
                  \le e^{Cm} a^{2m}/M_l .
$$
Use (8)–(9) of THEORY with the diagonal factor and append the nonnegative remainder of the negative state. This proves the lower bound in (J2), including the case of very rare large strengths. Merely conditioning the test on a revealed strength would give an inverse moment and could fail to prove this claim.

**Experimental meaning.** For the equal-strength model, measuring an ordinary null per stage controls $\mathbb E C$. A product event on the same photon measures a different moment, exactly the term needed in (J2) after specifying illumination and transmission. If mounting errors instead cause a coherent common displacement of the pupil, [MOTION](MOTION.md) is the relevant model. The finite four-strip experiment uses two unequal folds, with its own exact certificate. It tests the predicted role of correlations without assuming that the asymptotic prefactors give accurate counts at four.

## 4. Measuring the required dose with the noise still on

**Proved.** One centered-point setting suffices to **price** the task to the precision of (J2) given a constant-factor gain bracket. The other calibration settings in A5 are still used for reconstruction. Even the gain bracket can be removed, with an extra term in expected exposure when the gain is extremely uncertain. We give both results and a necessity argument for that term.

Use the stationary experiment above, including the Gaussian illumination, A1 skies, independent bypass fraction $f\le1/4$ and clock H or P. Use $\eta'$ for the actual survival probability including the filter. Use two live ports. Define
$$
 \begin{array}{c|cc}
       &g& d\\ \hline
  {\rm P}&\eta'&d_0/\eta'\\
  {\rm H}&e^{-2d_0}\eta'&(1-\eta')d_0/\eta'
 \end{array}
$$
where $d$ in this section denotes effective dark noise. A designated event of conditional optical probability $p$ has measured rate $g(p+d)$, using only solitary detections in H. Use an on-axis point command and collect the event that $l$ specified labels on the first axis are dark, ignoring all other labels. Leave the actual sky, jitter, bypass and readout noise present. Write $q_0$ for this **measured rate**, per incident unit. Then
$$
  U=a^{2l}+q_0/g\ \doteq\ F+P_{\rm null}+f+d ,
      \qquad n_{\rm fixed}\doteq a^{-2m} U/g.                    \tag{J4}
$$

Indeed the upper bound on the optical probability follows from $P_i\le C_i+h^2|x|^2$ and the same moment bounds as in §2. For the lower bound $P_i\ge C_i$ and $P_i\ge\sin^2(hx_1)/2$ since $C_i\in[0,1/2]$. The bypass contributes $f2^{-l}$. For each nonzero $R_i$ keep a fixed fraction of the A1 box with $c R_i\le x_1\le2c R_i$, $c$ small enough that $h x_1\le1$. This has probability at least $e^{-Cm}$ within that component, and the sine is at least $c'R_i/m$. Do the same for the centered Gaussian with radius $\sigma\sqrt m$ when positive, by its density. This proves (J4) including the small-motion case by the explicit clean term. The count assertion follows by (J2) and A4.

**Adaptation theorem.** We now allow an almost surely finite sequence of the A4 settings and count **expected** total incident exposure, including all calibration. Require the same fixed risk bound uniformly, and known uniform bounds on the regularity constants in the hypotheses. There is a single rule, with no supplied gain, dark rate or channel parameters, satisfying
$$
 \sup_\mu\mathbb E_\mu n\ \le\
       e^{Cm}a^{-2m}U/g+
      C\frac{1+d}{g}\log(1+\log(1+d)).                          \tag{J5}
$$
With a constant-factor bracket on $g$ the first term alone suffices. This is an extension of the observation clock for choosing a dose. The fixed-budget conclusions of A4 and A5 do not require such a stopping rule.

### Pricing with a gain estimate

First suppose we have an independent positive $\widehat g$ within a constant factor of $g$ except with probability $C e^{-c m^2}$, with $\mathbb E\widehat g^{-j}\le C g^{-j}$ for $j=1,2$. This includes a deterministic bracket. Take
$$
       N_0=\lceil m^2/(a^{2l}\widehat g)\rceil
$$
fresh centered probes for the single setting defining $q_0$. If $\widehat q$ is their measured rate, budget for **fresh** A5 calibration and imaging
$$
     \left\lceil e^{C_1m}a^{-2m}
                  (a^{2l}+\widehat q/\widehat g)/\widehat g\right\rceil .
$$
Conditional on a good gain estimate, when $q_0/g\ge a^{2l}$ the expected count is at least $c m^2$, so $\widehat q\ge q_0/2$ except with probability $e^{-c'm^2}$ by the Poisson or binomial exponential bound. Otherwise the explicit clean term suffices. Hence with that failure allowance the fresh budget meets A5 and §2 with tolerance $\tau/2$ for large enough $C_1$. Output the coefficients of a probability measure as in A5. Squared loss even on failure is at most $e^{Cm}$ by the uniform polynomial bound. This proves the risk claim. The expected budget including $N_0$ is bounded by the first term of (J5), since the pilot rate is conditionally unbiased, the inverse moments apply and $a^{-2l}\le a^{-2m}a^{2l}$.

### Learning an arbitrarily small gain

Route the entire surviving state to one port, keeping its empty complement live. Use point probes. In H observe only solitary clicks. Count a mark $+1$ for the occupied signal port and $-1$ for the complement. In P use every count with its port mark. Marks are iid with mean
$$
         b=1/(1+2d)
$$
independent of the unmarked arrival process of rate $\Lambda=g(1+2d)$. In H the latter is Bernoulli per gate, in P Poisson. For P take unit exposures and assign independent uniform times within each exposure, which recovers the Poisson process law by the multinomial formula. Finish any started exposure. This adds at most one unit to this pilot cost.

After $M_j=2^j$ marks, $j=0,1,\ldots$, let $B_j$ be their sample average and $T_j$ the time or number of gates to that mark. Stop at the first $J$ with
$$
       B_j\ge 2r_j,\qquad
       r_j=\sqrt{8(m^2+2\log(j+2))/M_j}.
$$
Return $\widehat g=B_J M_J/T_J$. The log mgf of a centered mark is at most half the squared argument by the tilted variance bound of one. Thus $|B_j-b|\le r_j$ simultaneously except with probability $C e^{-4m^2}$ by summation. At stopping on this event $B_J$ is within a factor two of $b$. Conditional on the marks, $T_J$ is a sum of $M_J$ independent exponential or geometric waits of mean $1/\Lambda$. The second moment of $T_J/M_J$ is at most $2/\Lambda^2$. The sum $T_J$ lies between $M_J/(2\Lambda)$ and $2M_J/\Lambda$ except with probability $2e^{-c M_J}$ by applying the count mgf to the two endpoint times. In H round times down when counting through the endpoint. For the later time the expected count is then at least $2M_J-1$. Since $M_J\ge32m^2$, this proves the good-gain probability.

For the expectation bounds let $j_*$ be the first $j$ with $r_j\le b/4$. For $j\ge j_*$,
$$
       \Pr(J>j)\le \exp(-M_j b^2/8).
$$
Consequently stopping is almost sure, $\mathbb E M_J\le C M_{j_*}$, and $\mathbb E B_J^{-2}\le C/b^2$. For the latter use $B_J^{-2}\le1/(4r_J^2)$, with $r_{j_*}>b/(4\sqrt2)$ by minimality and $r_{j_*+i}\ge 2^{-i/2}r_{j_*}$. The tail thus absorbs all later factors $2^i$. The independent waiting-time moments prove both required inverse moments. Finally
$$
 M_{j_*}\le C b^{-2}[m^2+\log(1+\log(1/b))].
$$
For example take the first dyadic integer above the right side with a sufficiently large prefactor. Its index is $O(1+m^2+\log(1/b))$, so the defining inequality holds. Divide by $\Lambda$ to price the waits. The $m^2(1+d)/g$ term is covered by the first term of (J5) by (J4). This proves (J5).

### Why unlimited uncertainty can cost extra

Even with a known optical apparatus and **known** $d_0=1$, in either clock no procedure valid for all $0<\eta'\le A$ can eliminate the last term uniformly. Here $A$ is the fixed filter transmission. More precisely, for each fixed sufficiently large $m$ and fixed width, any such sequential procedure obeys
$$
 \limsup_{\eta'\downarrow0}
 \frac{(\eta')^2\,\sup_\mu \mathbb E_\mu n}
      {\log\log(1/\eta')}\ \ge c>0 .                             \tag{J6}
$$
The statement also allows other one-photon POVMs, history-dependent pilots and exposure lengths as in A4. The constant is absolute. This is a worst-subsequence statement, since a procedure can be tuned to a particular gain. At ordinary efficiency scales the cost in (J4) is much larger than this term.

Use the zero-efficiency process as a common reference law. For every prefix censored at budget $t$ the relative entropy to this reference is at most $C t(\eta')^2$. In P this follows from the Poisson bound in A4 and $\sum p_i^2\le1$. In H the likelihood relative to dark counts is $1+\eta'(\sum p_i x_i-1)$, with chi-squared divergence at most $(\eta')^2$. Include all decisions and random choices by the chain rule. For testing events involving stopping by $t$, skip an exposure that would cross the cap. First restrict to the first $k$ commands, then let $k$ increase for any finite-stop event. This argument requires no stopping under the reference.

Choose two densities with target distance at least one, for example concentrated near opposite endpoints on a diameter. Nearest-target decisions err with probability at most 0.04 under each. Put $\eta_j'=\exp(-j^2)$ and $t_j=c_0/(\eta_j')^2$. For sufficiently small absolute $c_0$ the TV distance between the two laws up to $t_j$ is below $1/4$ by the entropy bounds to the reference. Under either image the probability of stopping by $t_j$ is at most $1/4+0.08$ by splitting into correct and incorrect decisions.

If (J6) failed with sufficiently small $c$, then for all large $j$ the worst expected cost would be less than $2c\log j/(\eta_j')^2$. Thus for one fixed image the stopping event in $(t_j,16c\log j/(\eta_j')^2]$ would have probability at least $1/2$ by Markov. The entropy bound at the upper endpoint and the binary inequality $D(P\|Q)\ge P(E)\log(1/Q(E))-\log 2$ give reference probability at least $\tfrac14 j^{-32 C c}$. These stopping intervals are disjoint eventually. Summing the reference probabilities is impossible for small enough $c$. This proves (J6). For $d_0=1$ the second term of (J5) indeed has this order at small gain in both clocks.


## 5. Can a more elaborate probe detect the correlated failures sooner?

**Proved, separate calibration experiment.** Take the equal-strength latent law from §1, with clean centered calibration available, no sky, jitter, readout noise or bypass, and known throughput $\eta'$ including the filter. Fix the one-label mean $c=a^2$ under **both** hypotheses. For any
$$
        2c^l\le u\le 2^{1-l}c
$$
test $M_l\le u/2$ against $M_l\ge u$. Each error should be at most $1/4$ uniformly in its class. Use independent incident photons with any point commands, possible adaptation and arbitrary joint detection of the released path states. For the minimum fixed budget $n_{\rm test}$ we have
$$
        \frac{c_1}{d K\,2^l u}
          \le\eta' n_{\rm test}\le \frac{C_1}{u}.                 \tag{J7}
$$
Here $d$ again denotes spatial dimension. In particular at the ideal count crossover $u=2a^{2l}$ even a test of whether the joint null has doubled costs $\doteq a^{-2l}$ in detected units. For even $m$ this is already the leading scale of the clean imaging experiment. The full illumination result (J4) gives a way to decide on exposure without having to isolate such a small component.

There is also a sharp finite calculation up to **absolute** constant factors in (J7). Put $D'=dK$. For each hypothesis take the convex set of probability vectors on $0,\ldots,D'$ of the form
$$
    p_j=\mathbb E\left[\binom{D'}j C^j(1-C)^{D'-j}\right],
       \quad 0\le C\le1/2,\quad \mathbb E C=c
$$
with the corresponding constraint on $M_l$. Denote these two sets by $\mathcal P,\mathcal Q$. Let
$$
     \rho_*=\max_{p\in\mathcal P,\,q\in\mathcal Q}
                                      \sum_j\sqrt{p_j q_j}.
$$
Then
$$
              \eta' n_{\rm test}\asymp (1-\rho_*)^{-1}.            \tag{J8}
$$
One may restrict each mixing distribution to $D'+1$ atoms. Indeed the moments through $D'$ lie in the convex hull of the continuous moment curve in $\mathbb R^{D'}$, omitting the known mass. A finite convex combination with more points can be reduced by an affine dependence until one weight vanishes, and the resulting hull is compact by the finite parametrization, so limits are included. All constraints and the objective are therefore finite, with a polynomial description using auxiliary nonnegative square roots.

### Sufficiency of the number of dark labels

Given $C$, draw a string of independent Bernoulli $C$ bits. Rotate the corresponding clean factors by a right angle in their real planes on the indices marked one. By A7 §1 this averaging gives the exact output of the channel on any point input. Conditional on the number $j$ of marks the string is uniform among all strings of that weight. Thus a sample from $p$ at each transmission, together with independent erasures, simulates the entire experiment by randomizing string locations and preparing the requested rotated states. This includes conditional preparation under classical control in the presence of a stored quantum system. Conversely, on a centered command, measuring the weight of the dark string reads out precisely this $j$. No particular stage must be resolved. For example, split the paths by total weight, keeping all paths in each group, then measure which group received the photon. This establishes statistical equivalence for the stated calibration task. The simulation also works for arbitrary input states if the channel on the full label register is specified to be the mixture of these right-angle unitaries.

### Finite testing bounds

Every entry of every vector is positive because $c>0$ and $C\le1/2$. The sets are disjoint since
$$
      \sum_j p_j\binom j l\bigg/\binom{D'}l=M_l
$$
by counting marked subsets. Take a maximizing pair $p_*,q_*$. Differentiating the affinity along any segment from $p_*$ into $\mathcal P$ gives $\sum_j p_j\sqrt{q_{*,j}/p_{*,j}}\le\rho_*$. There is a reciprocal bound on $\mathcal Q$. Use the product of these square-root ratios over observations, assigning factor one to an erasure, and choose the second class above one. By Markov both errors are bounded by $[1-\eta'(1-\rho_*)]^n$. Conversely for the maximizing pair the affinity is exactly that power, so the total variation is bounded by the square root of one minus its square, too small for both errors to be $1/4$ at $n\eta'(1-\rho_*)$ sufficiently small. This proves (J8).

For (J7) it already suffices to observe the joint event on a specified subset of $l$ labels. Its incident probability is $\eta'M_l$. Threshold its empirical frequency at $3\eta'u/4$. Binomial monotonicity and the variance bound at the two endpoints give the upper bound by Chebyshev. For the converse compare $C=c$ with a mixture of that law and the law $C=1/2$ with probability $2c$, zero otherwise. Give the latter component weight
$$
                  w=(u-c^l)/(2^{1-l}c-c^l).
$$
It lies in $[0,1]$, and the alternative has $M_l=u$. Before mixing, the two weight laws differ in TV by at most $(D'+2)c$ by comparison with the all-zero string. Hence after mixing the distance is at most $w(D'+2)c\le C_2D'2^l u$, since $c^l\le2^{1-l}c/2$. Erasure multiplies it by $\eta'$. Subadditivity over independent observations and the simulation above prove (J7). A single-stage measurement on separate fresh photons has identical laws for these alternatives at every point, for any budget.

