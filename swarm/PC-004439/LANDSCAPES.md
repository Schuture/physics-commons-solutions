# Allowing polynomial treatment probabilities

**Proved.** This appendix replaces the last spatial probability step in §7 of INTERVALS. It is used for the longer unconditional theorem in LONG_TIME. Here a failure probability polynomial in the interval length suffices, with a large power that grows as the drive weakens. We adapt the witness construction of DHH §§18–19, especially Lemmas 32–33, Proposition 12 and (18.6), [arXiv:2612.37679v1](https://arxiv.org/pdf/2612.37679v1). The counting below removes polynomial factors in the largest predecessor order of a fusion. A direct substitution of a log for the power in DHH's estimates would leave such factors unpaid.

## 1. Inputs and conclusion — **proved as an implication**

Keep the spatial rules of INTERVALS §3, the activation prescription of §7 and its bound (I31). We use \(T=\log(1/\gamma)\), \(R=L_k=(1+\beta)^k\) at the step starting from \(k\), and
\[
     \eta=\frac{1}{4096\log(2+200K)},\qquad
                   f(u)=1+\eta\log u,\quad u\ge1 .                 \tag{L1}
\]
Here \(K\ge100\). An event local to a set means one determined by the independent fields and kicks in that set and the bonds entirely inside it. Events on disjoint sets are independent. It is enough to have the two inputs below through any prescribed number of steps, with fixed \(b>0\).

1. The resonance events \(\mathcal B_k(Q)\) are local to \(Q\), empty unless \(|Q|\le8KR\), and have probability at most \(\gamma^{bR}\). A newly activated interval \(C\), of order \(v=\max\{\lceil R\rceil,|C|\}\), is not contained in any single old active spot and contains at least \(v/(32KR)\) disjoint such witnesses. New intervals are mutually disjoint.
2. For each prescribed treatable metaspin \(m\) at scale \(k\), failure requires an event local to \(m\) of probability at most \(\gamma^{b f(R)}\).

For sufficiently small \(\gamma\), there exists \(c>0\), uniform in volume and the number of steps, with the following properties.
* A specified site belongs to an active spot at integer or half step \(k,k+1/2\) with probability at most \(\gamma^{c f(L_k)}\) at each available step.
* For each proper interval \(I\) there is an event local to \(I\) of probability at most \(\gamma^{c f(|I|)}\) covering the creation of any metaspin equal to \(I\) in the steps considered. Termination in a chain of length \(l\) has probability at most \(\gamma^{c f(l)}\).
* Let \(\mathcal R\) be the union of the proper intervals with occurring events, including the entire chain on termination. For any set \(D\) of \(N\ge1\) sites in the chain,
\[
          \Pr\{|D\cap\mathcal R|\ge N/2\}\le\gamma^{c' f(N)} .      \tag{L2}
\]
A vanishing density threshold \(\gamma^{c/8} N\) in place of \(N/2\) is also possible, with an exponent \(c\gamma^{c/8} f(N)/8\). Only the fixed fraction will be needed in the unconditional argument.

Constants in positive exponents may be decreased below. For any fixed \(b'>0\) and fixed \(d\ge0\), we will repeatedly use
\[
    \sum_{u\ge\max(1,r)}(1+u)^d\gamma^{b' f(u)}
                              \le \gamma^{b'f(\max(1,r))/2}.       \tag{L3}
\]
The sum is over integers. Half the exponent at \(u\) is enough to sum the series with a bound tending to zero as \(T\to\infty\), since \(\gamma^{b' f(u)/2}=e^{-b'T/2}u^{-\eta b'T/2}\). For any fixed \(C\ge1\) with \(\eta\log C\le1\) we have \(f(Cu)\le2f(u)\). Also \(f(u)/u\) decreases, and \(f(u+v)\le f(u)+f(v)\) for \(u,v\ge1\) by increasing the larger argument by at most a factor two.

## 2. Witness induction and a coverage bound — **proved**

Use the following active-spot orders, precisely those of DHH §3. Upon merging old and new spots by overlap, add their orders. Upon merging disjoint spots whose collars overlap, add their orders and the lengths of the intervening gaps. Upon a bad collar, add its length to the order. On a failed treatment reset to the maximum of \(\lceil R\rceil\) and the enlarged length. By these rules, any active spot has order at least its length and at least \(R/2\) at the integer or next half step. Indeed this holds by induction since a fusion of at least two half-step spots gives order at least \(R\), an unchanged disjoint spot has length greater than \(L_{k+1}\), a bad collar yields length greater than \(K R\), and a reset gives order at least \(R\). This is DHH Lemma 1, Eq. (4.6).

A prescribed new interval \(C\) has a witness of probability at most \(\gamma^{b_0 v}\) local to \(C\). Indeed take the existence of the disjoint witnesses of input 1. For \(r\) disjoint intervals, their left endpoints have at most \(\binom vr\) choices and the lengths at most \((8KR)^r\). Since \(v/r\le32K R\), the union bound using independence is
\[
       \sum_{r\ge v/(32KR)} (C_K R^2\gamma^{bR})^r
                                                    \le\gamma^{b_0 v}
\]
for some \(b_0>0\). This is the estimate in DHH Lemma 32.

Pick a small \(d_*>0\) below and set \(d_j=d_*(1+1/(j+1))\) for integer and half-integer \(j\). We will majorize all possible realizations of each prescribed active interval of order \(u\) at step \(j\) by an event local to the interval with probability at most \(\gamma^{d_j f(u)}\). For each prescribed metaspin of creation scale \(i\), the majorizing event will be local to its core and have probability at most \(\gamma^{(d_*/4)f(L_i)}\). We construct these events by unions over necessary predecessors. They need not require the actual occurrence of the decisions or the absence of others. The induction starts empty.

We first give a bound used in the induction for the metaspins already covered by these estimates. Let \(D\) be any \(N\)-site set and let \(V\) be the maximum number of sites in \(D\) covered by disjoint such metaspins with cores in \(D\) and occurring majorizing events. In particular \(V\) depends only on disorder in \(D\). For \(q=|m|\), \(L_i\le q\le K L_i\), so the event has probability at most \(\gamma^{b_1 f(q)}\), \(b_1=d_*/8\). There are at most \(C N q^C\) prescriptions at length \(q\), by choosing the first core site in \(D\), endpoints within distance \(q\) of it and the creation scale. Set \(t=(b_1/2)T f(N)/N\). As in the proof of (I35), expand \(e^{tV}\) over disjoint subfamilies of a maximizing family. Each subfamily has independent events. Bound by the sum over all disjoint subfamilies and drop disjointness after taking expectations, obtaining
\[
       \mathbb E e^{tV}\le
       \exp\left(N\sum_{q\ge1}Cq^C(e^{t\min(q,N)}-1)
                                       \gamma^{b_1 f(q)}\right)
                            \le e^{tN/4}.
\]
For \(q\le N\) use the decreasing ratio \(f(q)/q\), and for \(q\ge N\) monotonicity of \(f\). Thus \(t\min(q,N)\le(b_1/2)T f(q)\) and (L3) applies after \(e^z-1\le z e^z\). Consequently
\[
                     \Pr\{V\ge N/2\}\le\gamma^{(d_*/64)f(N)} .     \tag{L4}
\]

The available margin for the *unchanged* case at a transition from \(j\) to \(j+1/2\), \(j=k\) or \(k+1/2\), will be
\[
       1-\gamma^{(d_j-d_{j+1/2}) f(u)}\ge c_3/(k+2)^2              \tag{L5}
\]
with fixed \(c_3>0\) for \(T\ge1\). Indeed the difference of the coefficients is \(d_*/(2(j+1)(j+3/2))\), \(f(u)\ge1\), and \(1-e^{-z}\ge\min(1,z)/2\). We bound the sums for all other cases, divided by their target probability, by \(o(1)/(k+2)^2\) uniformly in \(k\), where \(o(1)\to0\) as \(\gamma\to0\). In particular, for any fixed \(c_4>0\)
\[
         \gamma^{c_4 f(\max(1,R/2))} =
                                    o(1)/(k+2)^2                  \tag{L6}
\]
as a uniform upper bound since \(R=(1+\beta)^k\).

## 3. The half step — **proved**

Fix the output interval and its order \(w\). If there are no new activations in its overlap component, use the single unchanged event. Otherwise let the component consist of \(p\ge0\) old intervals of orders \(u_i\) and \(r\ge1\) new ones of orders \(v_j\), each family listed in spatial order. Use the intersection of their respective witnesses. Each family separately uses disjoint intervals. By Hölder the intersection probability is at most \(\gamma\) raised to
\[
      (1-\tau_k)d_k\sum_i f(u_i)+\tau_k b_0\sum_j v_j,\qquad
          \tau_k=\frac{d_k-d_{k+1/2}}{4d_*}.
\]
Here \((1-\tau_k)d_k\ge d_{k+1/2}\). For \(p>0\) let \(U=u_h\) be a largest old order. For the others, adding their lengths in order units one at a time to \(U\) increases \(f\) by at most \(\eta\log2\) apiece. Subadditivity for the new orders gives
\[
        f(w)\le f(U)+(p-1)\eta\log2+\sum_j f(v_j).
\]
For \(p=0\) just use the last sum. Since \(v_j\ge R\) and \(\sup_k f(R)/(\tau_k R)<\infty\), we may choose \(d_*\) so small that \(2d_*f(v_j)\le\tau_k b_0 v_j/2\). Thus after the target \(d_{k+1/2}f(w)\) is deducted, the remaining exponent is at least
\[
          (d_*/2)\sum_{i\ne h} f(u_i)
                       +(b_0\tau_k/2)\sum_j v_j.                   \tag{L7}
\]
The first sum is zero for \(p=0\). In particular there is **no** need to pay any polynomial in \(U\) from (L7), as we now show.

### 3.1. Counting with one omitted length

Fix all new orders and all old orders except the largest. The omitted order is determined by \(w=\sum_i u_i+\sum_j v_j\). We claim at most
\[
       C^{p+r}\prod_{i\ne h}(1+u_i)^2
             \prod_j(1+v_j)^5\ \exp\left(\sum_j v_j/R\right)        \tag{L8}
\]
choices of the predecessor intervals, including the choice of the largest index. For \(p=0\) the connected component consists of one new interval and the bound is immediate.

Represent integer intervals as half-open intervals between integer coordinates. Record the interleaving of the two lists of endpoints and any ties (ends before starts on ties). This takes at most \(C^{p+r}\) choices since within either family all intervals are disjoint and ordered. It fixes the overlap graph and all containment relations. Record all lengths except the selected old one, at cost at most \(\prod_{i\ne h}u_i\prod_j v_j\).

A new interval cannot be contained in a single old one. For each new interval, at most two old ones intersect it without being contained in it, one at either end. Record the two overlap lengths when present, costing at most \(v_j^2\). If the selected old interval is contained in a new one, record its length too, at cost at most one further factor \(v_j\). Otherwise every overlap length is now known, including those of contained old intervals. No triple intersections occur. The output length is the sum of all lengths minus the sum of all overlap lengths. This recovers the omitted length.

If \(a_j\) old intervals are contained in new interval \(j\), record their distinct starts relative to its left endpoint, in at most \(\binom{v_j}{a_j}\) ways. Each intersection edge now fixes the difference of starts of its two intervals. This follows from the overlap length and orientation for a partial crossing and the recorded start for containment. Connectedness therefore fixes all positions up to translation, and the output left endpoint fixes the translation. Finally
\[
       \prod_j\binom{v_j}{a_j}\le R^p\prod_j(1+1/R)^{v_j}
       \le R\prod_{i\ne h}(2u_i)\exp\left(\sum_j v_j/R\right).
\]
In the last inequality \(u_i\ge R/2\), and the extra \(R\) is at most any \(v_j\). This proves (L8).

### 3.2. Summation

Sum (L7) using (L8). For each nonselected old interval the sum including its polynomial factor tends to zero uniformly by (L3). For each new interval use
\[
      \sum_{v\ge R}(1+v)^5 e^{v/R}
                            \gamma^{b_0\tau_k v/2}
                                 \le C e^{-c_5 T\sqrt R}.
\]
Indeed \(\inf_k\tau_k\sqrt R>0\), so \(v/R\le C\tau_k v\), and \(\tau_k v\ge c\sqrt v\) on this range. Absorb the first exponential, then use half the remaining exponent for summability. The sum over \(p,r\) is bounded by geometric series, with at least one of these new-interval factors present. This gives the required \(o(1)/(k+2)^2\) after division by the target. Together with (L5) this proves the half-step bound.

## 4. From the half step to the full step — **proved**

As in DHH §18, each of the eight one-sided layers has hybrid length at most \(L_{k+1}+R\le3R\) since the last object has weight at most \(R\). Endpoints respect all old metaspins by compatibility. Therefore the total added length is at most \(48KR\le50KR\), since each object has physical length at most \(2K\) times its weight. A gap bridged in a fusion has length at most \(100KR\). This remains true in repeated fusions since the collar on an outer side depends only on that endpoint of the fused core and the partition beyond it.

**Fusion.** If \(p\ge2\) disjoint old half-step spots of orders \(u_i\) yield a prescribed interval of order \(w\), use the intersection of their independent witnesses. With \(U=u_h\) a largest order,
\[
      w\le U+\sum_{i\ne h}(u_i+100KR),\qquad
      f(w)\le f(U)+(p-1)\eta\log(2+200K).
\]
The second bound follows by applying the increment bound at an argument at least \(u_i\ge R/2\). The probability exponent left after the target \(d_{k+1} f(w)\) is at least \((d_*/2)\sum_{i\ne h}f(u_i)\). Given the orders other than \(U\), record their lengths and all \(p-1\) intervening gaps. This takes at most \(C_K^p\prod_{i\ne h}(1+u_i)^2\) choices including the index \(h\), since \(R\le2u_i\). The output order recovers \(U\), and the output length recovers the length of that interval. This uses the exact order rule under repeated fusions, in which each intervening gap is charged once. Summing (L3) now gives \(o(1)/(k+2)^2\) after division by the target, by (L6), since \(p-1\ge1\). The same calculation applies to an intermediate fused core before a termination test. If unchanged, use the single predecessor event, with the margin (L5).

**Bad collars.** Let \(u\) be the order of an unfused spot otherwise eligible for treatment and \(D\) its added sites when the collar is bad. Then \(N=|D|\) satisfies \((K-2)R<N\le50KR\) and \(w=u+N\). At most \(24R\) of these sites are singleton objects of the old partition by the hybrid bounds. The rest are in disjoint old metaspins whose cores lie inside \(D\). Thus \(V\ge N/2\) in (L4). This event is independent of the half-step witness on the original interval, so there is an exponent \(d_{k+1/2}f(u)+(d_*/64)f(N)\). Since \(u\ge R/2\),
\[
             f(u+N)-f(u)\le \eta\log(1+100K)\le 1/4096.
\]
At least \((d_*/128)f(N)\) is left after the target. For fixed \(N\) and output, \(u=w-N\) is determined and the side lengths admit at most \(N+1\) choices. Equations (L3) and (L6) give the required sum.

**Failure.** A failed proposal gives the enlarged interval equal to \(m\), with order \(w\le KR\). Use input 2 alone, with at most \((1+KR)^{10}\) prescriptions of the five intervals. Since \(f(w)\le 2 f(R)\), choosing \(4d_*\le b/2\) gives a remaining exponent at least \(b f(R)/2\), absorbing this polynomial and giving the required margin. All these witnesses depend only on the output interval. Combining the disjoint types of construction by a union bound (their majorizing events may overlap), using (L5), proves the bound for active outputs.

**Success.** The prescribed metaspin has an unfused core in the half-step family. Take as witness the union of the active events on that core over orders \(u\ge R/2\), omitting collar and success conditions. The bound \(\gamma^{(d_*/4) f(R)}\) follows from (L3) and \(2 f(\max(1,R/2))\ge f(R)\). This establishes the core locality required for (L4) and finishes the induction.

## 5. Finishing the spatial estimates — **proved**

For active spots, sum over orders \(u\ge R/2\) and at most \(u^2\) intervals through the prescribed site. For a prescribed metaspin interval of length \(q\), sum its local witnesses over at most polynomially many internal endpoints and possible scales. Use (L3) in both cases, reducing the exponent constants if necessary. The bounds apply to all earlier steps even if the construction has been cut off.

For termination at step \(k\) the intermediate core with collars covering the chain has length at least \(l-50KR\). If \(R\le l/(100K)\), the fused or unchanged core bound applies with order at least \(l/2\). Summing over orders, intervals and the \(O(1+\log l)\) possible scales gives \(\gamma^{c f(l)}\) for some \(c>0\). Otherwise a half-step spot must be present. Sum the active-site estimate over \(l\) sites and all \(k\) with \(R>l/(100K)\). Since \(f(L_k)=1+\eta k\log(1+\beta)\), this is a geometric series and admits the same form of bound. Polynomial factors in \(l\) are absorbed by \(\gamma^{c f(l)/2}\) for sufficiently large \(T\). These arguments require only the transitions through the corresponding half steps, whether or not the full steps are reached.

Finally take all proper interval witnesses and the termination witness on the full chain. Denote their union of occurring intervals by \(\mathcal R\), reducing \(c>0\) to a common exponent as needed. For any \(D\) there is a disjoint subfamily covering at least half of \(D\cap\mathcal R\) by the minimal-cover argument of INTERVALS §8.2. Even counting intervals that extend outside \(D\), at most \(Nq\) of length \(q\) meet it. With \(t=(c/2)T f(N)/N\), the proof of (L4) now gives \(\mathbb E e^{tV}\le e^{tN/8}\) for the corresponding maximum \(V\), since the sum to be bounded by \(1/8\) is at most \(\sum_q q^2\gamma^{c f(q)/2}\). Markov on \(V\ge N/4\) gives (L2) with \(c'=c/16\). That sum is even at most \(\gamma^{c/8}/4\) for small enough \(\gamma\), giving the stated variant for the vanishing threshold. This completes the proof.

**Numerical.** verify_landscapes.py checks injectivity for the overlay records of §3.1 on small intervals, including all tied endpoints, and checks the log-cost inequalities and the bound for the Laplace transform by enumerating a test family. The proof handles unbounded orders and arbitrary sizes.
