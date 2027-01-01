# Testing the eight laser commands with a private reference

**Computer-assisted theorem and proposed source audit.** In [D13](AFFINE.md), validating the very small differential errors of the eight laser commands is difficult. A source controller with access to the bright light before attenuation can test the **total field difference**, including pulse energy, transverse shape and timing. For this version allow a common **5% power error**, use a separate reference interferometer on the source side and keep the 171-of-200 rule. The one-sided camera size including a false pass is below 0.000167. Under the good-source conditions below, with the 100-slot detector hold-off of [D14](HOLDOFF.md), the chance of both passing and winning the test exceeds 0.9914 at zero residual afterpulse hazard and 0.9555 at hazard cap 0.05. The respective camera dose ratios exceed 4 and 3.55 at the guaranteed win probabilities.

These statements are conditional. The test requires a stable trusted comparison wave, phase coherence and a monitor sensitive to every relevant mode. It is useful if the static reference can be made more accurately than a fast eight-command steerer. There is no claim that a particular device has met these requirements. This is a source diagnostic on a **separate light budget**. The available order information must be identical for both receivers. Neither is allowed to use the private source records for inference.

## 1. Source and reference

As in D13 use (U1), the same two batches in a private random order, and a common apparatus for both. For each of the eight commands define a reference unit vector $v_i$ on the pupil times the space of all pulse modes. It is the nominal deformed point wave with a common unit time and internal waveform. The actual complex field is $A_i$. The fields, including a consistent phase convention for the interferometer, and a common power multiplier $G\in[0.95,1.05]$ must be fixed for the round **before** the hidden order. They may change between rounds. Use the same command-conditioned response in either batch position.

* Take coherent laser pulses, independent Poisson counts, the private sampling of D12 and no side channels. In the imaging arm use amplitude $\sqrt{\mu G}\,A_i$, $\mu=0.01$. Given a command the mean incident number is $\mu G\|A_i\|^2$. The normalized one-photon mode determines the camera distribution, including any available time or mark coordinates. Distinct pulse slots are separately detected by direct photodetection with no optical interference between slots in the comparator. In the receiver, keep the D13 transfer and residual field allowance 0.0002 on the exact $v_i$, with a passive contraction on the full space. Fixed thinning within a slot and (V1) apply on this arm.
* Before attenuation, split off a bright copy of amplitude $\sqrt{B G}\,A_i$, $B=10^5$. The ratio to the trial arm and the preservation of modes through the attenuator must be validated, with any discrepancy charged to the reference error. Interfere against a trusted beam $\sqrt{B G}\,R_i$ on a balanced difference port. Require
$$
                           \|R_i-v_i\|\le2\cdot10^{-5}.
$$
For instance the same laser can feed a bank of eight separately adjusted, static reference gradients. Select the matching reference with a private switch. The model requires the norm bound at the actual combiner for each command, including switching errors. Known phases can be compensated before comparison. An unknown phase drift can spoil a good-source pass.
* Require that the **monitor** has efficiency between 0.4 and 1 uniformly on the residual field, independent Poisson dark mean at most $3\cdot10^{-8}$ per gate, full recovery in each slot and no other trigger or miss mechanism. Equivalently its conditional click probability must be $1-e^{-\ell}$ with
$$
  0.4\, BG\|A_i-R_i\|^2/2
       \le\ell\le BG\|A_i-R_i\|^2/2+3\cdot10^{-8}.                \tag{V4}
$$
The condition is on the actual response to all modes. A filtered monitor blind to possible time tags could invalidate the result. The factor $1/2$ is from the difference-port beam splitter. The coherent splitting, attenuation, monitor and secrecy requirements are inputs to the audit. It cannot certify its own reference.

Use a fixed private source schedule generated independently of the measurement. Draw the commands afresh at every slot. Keep the reference light, switch information, monitor readings and pass indicators inaccessible to both decision makers, even between rounds. No feedback or postselection of commands or parameter fits based on monitor counts. Archive both runs in full even on a calibration failure. Test only one predeclared primary study.

## 2. Budget and decision

In each round for each command record its frequency and the number of monitor hits in its **first five million occurrences**, or all occurrences if fewer. After all 200 decisions are final, require for **each** of the 1600 cells at least five million commands and at most **130** hits. Otherwise report the failure and make no advantage claim. The scorer also requires the 171 wins of D13 for its fixed test. The separate dose confidence limit can be reported for any score after an audit pass. No repeated tries enter this protocol.

The imaging arm still uses 12 billion slots or 120 million nominal mean photons. If $\|A_i-v_i\|\le0.00007$ throughout, the actual incident mean in a slot is between $0.95(1-0.00007)^2$ and $1.05(1+0.00007)^2$ times nominal. The camera is compared at the same preparations, adding slots to increase dose. For the two inputs to the **source interferometer** the corresponding total over all slots is $2.4\cdot10^{15}$ nominal mean photons, under $2.521\cdot10^{15}$ for those errors. Charge even unexamined slots. At 10 MHz the monitor nominally uses $2\cdot10^{12}$ photons per second. These are preparation resources. Do not interpret the ratio as an advantage in total laser emissions, especially if the reference bank generates and discards extra beams.

### Error probabilities

Define an unsafe command by $\|A_i-v_i\|>0.00007$. In a bad cell with at least five million occurrences, $\|A_i-R_i\|>0.00005$. From (V4) the sum of the conditional hit probability floors is at least $237.494$, using $1-e^{-x}\ge x-x^2/2$ at the worst lower endpoint. For a good source take $\|A_i-R_i\|\le0.000015$ in every cell. The sum of conditional probability ceilings on the monitored slots is then at most $59.213$ per cell. This stronger condition only enters the forecast of passing. It implies safety.

For the bad cell let $Z$ be the monitored hits. Apply Markov to $2^{-Z}$ for the lower tail at 130. Since the slot mgf is $1-p/2\le e^{-p/2}$ for click probability $p$, its probability is at most $\exp(130\log 2-237.494/2)<e^{-28}$. For the good source use $2^Z$ for an upper tail, giving $\exp(59.213-130\log 2)<e^{-28}$. The commands can be exposed first since the conditional monitor model holds for each prescribed sequence. A frequency shortfall for a given command has probability below $e^{-40}$ by the same lower-tail bound with 30 million slots and probability $1/4$. Hence over the entire study
$$
 \begin{aligned}
 \Pr(\text{pass with any unsafe command})&<2\cdot10^{-9},\\
 \Pr(\text{failure for a good source})&<2\cdot10^{-9}.
 \end{aligned}
$$
The arithmetic uses $0.69<\log2<0.694$ and $e>2.71$ from the exponential series with the remainder after degree 10 at arguments at most one bounded by $2/11!$.

## 3. Imaging guarantees on safe fields

Here the reference comparison controls **unnormalized** fields. No separate assumption that the two batches have equal total intensity to one part in ten thousand is required.

### Direct camera

For perfect pulses of mean $\mu'=G\mu$ on the deformed $v_i$, put $u=1.05\mu$. By (U5), (U8) and D13 §4 the squared Hellinger distance between A and B in one slot, divided by $\mu'$, is bounded by
$$
 x_0=6.307\cdot10^{-8}+\frac u2\,3.203\cdot10^{-5}
     +\sum_{j=3,4}\frac{u^{j-1}}{j!}
             (\sqrt{h_j}+\sqrt j/200)^2
     +\frac{2u^4}{120(1-u/6)} .
$$
This follows by conditioning on detected pulse size and dropping the common factor $\exp(-\mu')$. The $h_j$ are from D12. For the actual pulse conditional on a fixed command the distance to its ideal counterpart is at most $\sqrt{\mu'}\|A_i-v_i\|$. Indeed the Poisson intensity measures have this root-distance bound by norm preservation and the reverse triangle inequality on the measurement modes. The full Poisson squared distance is $2-2\exp(-H_{\rm int}^2/2)\le H_{\rm int}^2$ by summing the count series. Averaging over the same private commands cannot increase the bound, by Cauchy–Schwarz for the affinity. The slot squared distance divided by the **nominal** $\mu$ therefore satisfies
$$
     x\le1.05(\sqrt{x_0}+2\cdot0.00007)^2
                      <4.439\cdot10^{-7}<4.702\cdot10^{-7}.
$$
The ordinary affine score bound and D13 §6 dose readout are conservative for this version too. The full trial-arm record, time labels, intensity errors and coincidences are included.

### Two-stage receiver

For a contraction $T$ the change from $\|T v_i\|$ to $\|T A_i\|$ is at most 0.00007. Thus D13 §5 applies with precisely its $s=0.00027$, without a further relative power error, after replacing the signal efficiency by $\eta G$. Any random optical device there must implement the assumed Poisson thinning, as in D13. In the notation of D14 we can keep the same conservative signal and gap terms, now with
$$
 a\le0.901+1.798\,\eta G/0.45 <3.5,\qquad
 b-a\ge4.148\,\eta G/0.45,\qquad L\le4\cdot10^{-7}.
$$
The dark rate is unchanged. The bounds use $\eta G/0.45\in[0.95,1.05\cdot11/9]$. The new slot cap follows from 1.05 times the upper bound in D13. Use (V2)–(V3) with $g=100$ as a worst case. In each of 3500 bins of width $1/1000$, replace the constant 4148 inside the maximum in D14 §3 by $\lfloor4148\cdot0.95\rfloor$ and keep the sloping term the same. Both minima are at bin 2609. The lower bounds for success are 0.9050 and 0.8911 at $r=0,0.05$. With the improved camera $x$ in this chapter the associated dose lower bounds are 4 and 3.55. The scorer uses the slightly larger D13 camera bound to report the lower confidence limit from data.

### Reporting without selection bias

Take the 200-round list of command laws fixed independently of the private random schedule. If all are safe, the camera test bound follows from D13, and the good-source power follows by the same binomial argument with the new win floors, subtracting the audit failure bound. If any law is unsafe the probability of passage is below $2\cdot10^{-9}$ regardless of the score. Thus an upper bound for the probability of a false claim at the 171 threshold is the D13 camera tail plus $2\cdot10^{-9}$. For any other threshold add that allowance to the printed camera tail, capping at one. The D13 confidence bound reserves enough probability because $0.01/(1+10^{-6})+2\cdot10^{-9}<0.01$. This controls the probability of **reporting** an incorrect lower limit. It makes no statement of conditional coverage given a pass. The detector and transfer assumptions only enter the power calculation. A leaked record of reference counts or reference settings invalidates the blindness assumption and hence the comparison.

[Source checks](source_check.py) use upward rational square roots, the integer lower sums of D14, and the D12 exponential and binomial bounds. Run without arguments to reproduce. See [LAB.md](LAB.md) for the private file format.

