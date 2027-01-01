# Private laser steering with a fully time-resolving camera

**Computer-assisted theorem and proposed experiment.** The square test [D10](SQUARE.md) can use an attenuated laser with a **single steering command per pulse**, even when an ideal direct camera knows the pulse index of every photon and uses all coincidences. At 300,000 mean incident photons per batch the nominal prediction is **97.8974%** correct from one binary detector, versus a ceiling of **66.0%** on the full camera. In the simultaneous tolerance model below the limits are **over 89.9%** and **under 72.6%**. Matching these two optical scores requires respectively **over 23** and **over 4** times the nominal dose for the camera, by adding pulses with the same permitted brightness. Unlike D10, a multi-photon pulse can reveal extra information about a vertex. The ceiling here includes that information.

## 1. Source and protocol

Use D10's axial square A and diagonal square B on a disk with $d=\Delta=1/4$. Prepare one batch of each in a secret fair order. In **each** batch of $T=30{,}000{,}000$ pulse slots draw a fresh private uniform two-bit integer at **every** slot. For value $i=0,1,2,3$, command a pupil-plane phase gradient pointing at azimuth $i\pi/2$ for A or $i\pi/2+\pi/4$ for B, of magnitude $d$ in D10 units. All photons of a pulse have the same vertex. Independently across pulses use Poisson emission of mean $\mu=0.01$ per pulse before imperfections. A possible implementation uses a common pulsed laser and two orthogonal electro-optic deflectors, a circular stop and common attenuation. Settle all voltages outside the pulse. Check wavefront, throughput, spatial and temporal signatures for **each** of the eight commands. A public periodic scan or a short repeating private scan would be a different experiment.

Allow small systematic errors. For each slot and orientation take the following conditional model, given the apparatus and any order-independent side information.

* The four command means are $\mu(1+b_i)$ with $|b_i|\le b=0.0003$ and $|\sum_i b_i/4|\le b_0=0.0001$. All public timing, schedule and control records other than the camera observations are independent of the hidden commands and order.
* Given the count and command, the ideal direct record has independent identically distributed photon positions, with possible fine timing or other classical tags. In square-root distance $H$ as in D10 the single-photon law is within $\xi=0.00007$ of its nominal shifted Airy law times a tag law common to all commands and both orientations of that slot. For example a pure normalized space-time field within $\xi$ in norm, up to global phase, of the nominal wave with the common pulse shape suffices by unitary propagation and the reverse triangle inequality. A pure placement error of length 0.0001 costs at most 0.00005 of this allowance. The time label identifying the slot is unrestricted. A tag revealing the command is not covered.
* On the receiver side use the same local errors, loss and field limits as D10 §4. On each command the square root of the modeled pre-efficiency power changes by at most $s=0.0002+\xi$ including preparation. This follows, for instance, from the field condition above for a passive contraction with the stated receiver error. Take one fixed response per command, with the same apparatus on both squares. Within a pulse use independent thinning of the Poisson flux given its command. Add independent Poisson dark counts of common mean at most $3\cdot10^{-8}$ per slot. Record one bit for any hit, with a fully recovered detector at the next gate. No afterpulses or between-gate memory are included.

Slots are independent, conditional on any public nuisance variables. An example timing target is 10 MHz, 1 ns detection gates separated by 100 ns start to start, and at most 30 dark counts/s while open. This is a design specification. One batch takes 3 s of live time. Use **200** fresh independent fair swaps, hence 120 million expected incident photons at nominal preparation, 20 minutes live illumination, 24 billion private steering bits and 200 private order bits. Generate the bits locally in fresh blocks and separate source control from the recorder. Pretests, switching and source verification have separate budgets.

As in D10 count the total number of occupied gates in each batch and designate the larger total as B with a private fair tie break. Commit before the next round. Use **at least 168 correct out of 200** in the local test. Conditional on the specified model the ideal camera probability is below **0.000102** and the test power is above **0.9965**. These claims allow preceding rounds to be used in the camera decision, by the conditional binomial comparison in D10. No unfavorable rounds are deleted.

For a separate correlation control at nominal settings switch both phases to $\pi$ on exactly 15,000 out of 30 million slots and to zero on the others, independently of the vertex commands. Both one-stage marginal powers equal 0.0005 on average. In the local experiment fixed phase errors giving leakage 0.0005 suffice in both stages. Use [LAB](LAB.md) and the pulse mode of its scorer.

## 2. The two-click obstruction

The rest of this chapter proves the guarantees. Use the normalization and symbols $r,\theta,f,F_j$ of [D9](AIRY.md). First take perfect commands. Given $j$ photons in one pulse let $h_j$ bound the squared distance between the two joint laws, with the uniform vertex hidden. Put $h_0=0$ and $h_1=4.788\cdot10^{-8}$ from D9. We prove
$$
                       h_2=2.304\cdot10^{-5}
$$
is valid. The proof has to control two near-zeros that can refer to the *same* vertex.

Let $p_\pm$ be the two joint densities at radii $r,s'$ and angles $\theta,\phi$ of the two clicks. Average the product of the two shifted intensities over the indicated four commands. In the Fourier expansion each pair of indices $k,j$ contributes the product $F_k(r)F_j(s')$ times the angle phase. In $P=(p_++p_-)/2$ only $k+j=0\bmod 8$ terms survive, and in $Q=(p_+-p_-)/2$ only $k+j=4\bmod 8$. Thus
$$
 (\sqrt{p_+}-\sqrt{p_-})^2\le 2Q^2/P .
$$
We lower bound $P/(F_0(r)F_0(s'))$ by a positive number $p_{IJ}$ depending only on the radial bins $I,J$. Form eight integrals per bin,
$$
 X_{I,a}=\int_I\sum_{k=a\bmod 8}\frac{F_k(r)^2}{F_0(r)}\frac r2 dr .
$$
Angular Parseval in both variables then gives
$$
             H^2\le 2\sum_{I,J}\frac{\sum_{a=0}^7 X_{I,a}X_{J,4-a}}{p_{IJ}}.       \tag{P1}
$$
Indices are reduced modulo eight. These are independent one-dimensional calculations. Known common tags disappear.

### Positivity check for the two radii

In each bin enclose $F_2/F_0$ in an interval, and bound $|F_h/F_0|$ by $v,g,h',k'$ for $h=1,3,4,5$ respectively. Let $e$ bound the sup norm, relative to $F_0$, of the omitted frequencies $|h|\ge6$. Use tildes for the other bin. For a lower bound start with
$$
              1-2v\tilde v t+2z(2t^2-1),\qquad t=|\cos(\theta-\phi)|
$$
where $z$ ranges over endpoint products for the two $F_2/F_0$ intervals. Minimize over $0\le t\le1$ and the four products. The quadratic minimum occurs at 1 or, for $4z>v\tilde v$, at $v\tilde v/(4z)$. Subtract
$$
   2(g\tilde g+2h'\tilde h'+k'\tilde k'+g\tilde k'+k'\tilde g)
                + e+\tilde e+5e\tilde e .
$$
Indeed the first five terms inside parentheses count all remaining products with index sum zero modulo eight through absolute order five, after the signs are paired. The truncated normalized intensity averaged over eight vertices is one, and its negative part is bounded by $e$. Its average absolute value is at most $1+2e$. Expanding the product of both truncated intensities plus their remainders proves the last three error terms. This lower bound is the routine lower in [pulse_bound.py](pulse_bound.py), rounded down.

### Independent certificate for the bins and integrals

Use D9's $N=240$, $W=2^{164}$, $K=7$, $H_{\rm grid}=64$ and $R=64$. The following details specify the extensions to signed ratios and odd harmonics in the script. All divisions of intervals that are rounded use integer floor or ceiling in the conservative direction.

1. For $r\le R$ compute the polynomial in D9 §2 for every $h=0,\ldots,9$. Omit $(-1)^h$ throughout. This just shifts the angle by $\pi$. A term at degree $k=2(j-a)+h$ in radius has coefficient $c_j\binom ja\binom j{a-h}d^{2a-h}$. In a derivative of order $t$ use $\binom kt$, evaluate the even powers through degree $k-(h\bmod 2)$ at $r/R=x/(2H_{\rm grid}R)$ and multiply by $(R/x)^t(r/R)^{h\bmod 2}$. Include D9's $2N+4$ grid units of Horner error before this multiplier and one more after it. This produces the Taylor terms in displacement divided by the cell half-width, with a total error including D9's exponential remainders. For harmonics beyond 9 use the bound $4d^{10}/10!$ on their total absolute sum. Indeed a plane wave of frequency at most two gives order-$h$ Fourier modulus at most $(d^h/h!)\exp(d^2/(h+1))$ by the series of the two complex exponentials. Sum the two tails geometrically. Add twice the bounds for orders 6 through 9 to give the absolute remainder after 5.
2. For $r\ge R$ use D9's harmonic differential operators through translation degree **13** for orders 0 through 13. Retain the two homogeneous coordinates $(w,w')$, dividing out the factor $r^{-3}$. The remainder is bounded by $D'(w^2+w'^2)$ as in D9. After keeping orders through 5, a sup error bound in units of $E=w^2+w'^2$ is twice the sum of upper bounds for orders 6 through 13 plus $12D'$. The latter covers the remainder and its projection onto eleven frequencies. For the ratio check use homogeneity, with $(w,w')$ proportional to $(1,t)$ or $(t,1)$ on $-1\le t\le1$. The coefficients of the quadratic forms have centers and errors given by D9, rounded outward in units of $10^{-25}$. Cover the interval by 1024 cells of radius $1/1024$. Within each cell expand the central quadratic exactly and bound all coefficient errors using the maximum of $|t|$. Include the harmonic error $D'(1+t^2)$ before taking ratios. For the tail integrals themselves use D9 §3 directly with $a_*=0.96,c_*=0.029,\sqrt{a_*c_*}\ge0.16$, verified for $F_0$. Use the uniform bounds on each form plus remainder for the respective numerators.
3. In a cell let $A(t),B(t)$ be the computed polynomials for the zeroth and one other harmonic in the normalized variable $|t|\le1$, with absolute errors $E_A,E_B$. Put $a=A(0),b=B(0)$ and $l=a-E_A-\sum_{i\ge1}|A_i|>0$. Enclose the ratio about $b/a$ with error
$$
              \frac{\sum_i|aB_i-bA_i|+a E_B+|b| E_A}{al}.
$$
This cancellation is useful near a ring. Use zero polynomial and the full remainder bound as the error for the omitted frequencies. Round endpoint bounds outward in units of $10^{-7}$. Assign the **entire cell** to the bin given by the lower endpoint for $F_2/F_0$ rounded down to multiples of $0.01$. In the bin use this lower bound and take the largest of each of the other required bounds. Tail cells may enlarge these bounds.
4. For each integral through $R$ use the largest absolute harmonic bound from the Taylor interval, squared, and add the square of the remainder after 5 to **every** residue sum. This is valid by Parseval. Divide by the lower bound for $F_0$, integrate the radial weight exactly as in D9 and round up to units of $10^{-18}$. The outer integrals use the same sum of squares with the tail factor in step 2. For every term involving at least one outer integral use the minimum certified $p_{IJ}$ over **all** bins in (P1). Thus the tail need not be integrated separately in each angular cell of the oscillator.

The program checks the strict positivity in all cells and every bin pair. It bounds (P1) by less than $2.304\cdot10^{-5}$, including the tail. The independent single-photon check is run as well.


## 3. Larger coincidences, preparation errors and camera odds

For $j=3,4$ it suffices to give the camera an arbitrary quantum measurement on the $j$ pupil waves. Let $v_k$ be the tensor power of the normalized wave at angle $k\pi/4$. Use the eight discrete Fourier components $u_l=\sum_k e^{-2\pi i_{\rm imag}kl/8}v_k/8$. These are orthogonal by rotation symmetry. Write $a_l=\|u_l\|^2$. Averaging the projectors on the even and odd vertex sets separately gives the two sums of four unnormalized projectors on $u_l+u_{l+4}$ and $u_l-u_{l+4}$, $0\le l<4$. For any measurement its root affinity is at least $\sum_l |a_l-a_{l+4}|$ with this range of $l$. Indeed apply Cauchy–Schwarz in the four labels at each outcome and then to the measurement vectors, and integrate, using completeness and the triangle inequality per label. A common ancillary tag state changes nothing.

Put $g_k=f(d\sqrt{2-2\cos(k\pi/4)})$. The overlaps are $g_k^j$, so Fourier inversion gives $a_l=\sum_k\cos(2\pi kl/8)g_k^j/8$. Retaining $a_0-a_4+2(a_1-a_3)$ in the affinity lower bound proves the following valid caps,
$$
     h_j=2-(g_1^j+g_3^j)-\sqrt2(g_1^j-g_3^j),\qquad j=3,4 .
$$
The script rounds up, using $\sqrt2>1.414213562373095$ checked by squaring. The amplitude $f$ is decreasing for arguments in $[0,1]$, by the disk average of cosines. The caps are less than 0.000953 and 0.001729. For larger $j$ use 2.

**Unequal brightness.** Relative to a nominal Poisson count $j$, the weight at command $i$ is $g(b_i)$ with $g(x)=e^{-\mu x}(1+x)^j$. Write
$$
 \begin{aligned}
 D_j&=(1+b)^j/(1-\mu b),& c_j&=(j+\mu)D_j,\\
 k_j&=(j(j-1)+2j\mu+\mu^2)D_j,&
 \rho_j&=|j-\mu|b_0+k_j b^2/2,\qquad
 \epsilon_j=(c_j b+\rho_j)/(1-\rho_j).
 \end{aligned}
$$
The derivatives of $g$ of orders one and two are bounded by $c_j,k_j$. Since $g'(0)=j-\mu$, the relative count mass averaged over the four commands differs from one by at most $\rho_j$. The conditional vertex weights given $j$ then have relative deviations at most $\epsilon_j$. Use these quantities through $j=4$, where both are less than one.

The conditional $H$ distance between the two orientations is at most
$$
     B_j=\sqrt{h_j}+\sqrt j\left(2\xi+
                                  \frac{2\epsilon_j d}{2-\epsilon_j}\right).
$$
Product laws increase a single-vertex distance by at most $\sqrt j$ by multiplying affinities. The weight estimate of D10 §3 applies to the nominal product amplitudes because their distance to the centered product is at most $\sqrt j d/2$. The single-amplitude overlap with the centered wave here is real and positive. Couple mixtures of preparation errors with the same perturbed weights. These arguments also cover within-slot tags with the stated product law.

Let $x$ be the following upper bound on squared distance of the two **full slot** laws divided by $\mu$,
$$
        x=\sum_{j=0}^4\frac{\mu^{j-1}}{j!}
         \left(\frac{\rho_j^2}{1-\rho_j}+(1+\rho_j) B_j^2\right)
           +\frac{2\mu^4(1+b)^5}{5![1-\mu(1+b)/6]}.
$$
Indeed the squared distance for each count is the squared difference of the root masses plus the geometric mean of the masses times the conditional squared distance. Use $\sqrt{1+\rho}-\sqrt{1-\rho}\le\rho/\sqrt{1-\rho}$, and sum the larger-count masses of both records geometrically. The result is below $3.776\cdot10^{-7}$, or $1.792\cdot10^{-7}$ for perfect preparation.

For nominal dose $n$ per batch and $n/\mu$ slots, both possible orders have root affinity at least $(1-\mu x/2)^{2n/\mu}$. This holds also with slot-specific parameters within the bounds. By the TV inequality in D10 and $\log(1-u)\ge-u/(1-u)$, the maximum success is at most
$$
      \frac12+\frac12\sqrt{1-\exp[-2n x/(1-\mu x/2)]}.
$$
The rational check uses D10's one-sided exponential series. This proves the ceilings at the stated dose and the matched-score ratios by substitution of the larger doses. All references to an ideal camera on this page allow arbitrary processing of the positions and permitted time information. A change of laser brightness to create larger bursts would change the observation law.

## 4. Binary readout, control and power

First consider a hypothetical Poisson count at the **average pre-clipping detected mean** for each slot, averaging over vertices. D10 §4 applies with $s=0.0002+\xi$, equal command weights before the flux perturbation, and $b$ in place of $\delta_N$ in the final flux comparison. Indeed the four commands are exactly uniform before conditioning on emitted photon counts. Each nonnegative rate is changed by at most a relative $b$ through its own power. In D10's notation use $D=(1-2c)q-2s(\sqrt{a_*}+\sqrt{a_*+q})-s^2$. The smaller Poisson mean over the batch is at most 4.168 and the gap exceeds 4.566.

The actual hit probability is $\mathbb E(1-e^{-\lambda})$ for random slot mean $\lambda\le t=\mu(1+b)V(a_*+q)$, using D10's $V$. Its distance from the hit probability at the mean is at most $t^2/2$ by Taylor expansion. A Poisson variable of that mean differs from its bit with probability at most $t^2/2$ by the second factorial moment. Coupling and a union bound over both batches therefore cost at most $3Tt^2$ with slack, below 0.0000125. Use the unrounded Poisson means and D10's ordering result. The success guarantee after this subtraction exceeds 0.899. The size and power for 200 decisions use the binomial upper tails at 0.726 and 0.899.

**Nominal binary predictions.** Use $\eta=1/2$, dark mean $2\cdot10^{-8}$ per slot and perfect commands. For stage powers both equal to $e$, the pre-efficiency powers at any one vertex of A and B are
$$
    p_A=e^2+(e-2e^2)L,\qquad p_B=p_A+(1-2e)q,
$$
by D10 (Q1), with $e=0.0005$ locally and $e=0,1$ in the two portions of the control. A binary probability for either stream is $1-\exp[-\mu(p/2+2\cdot10^{-6})]$. Thus the total is binomial locally, a convolution of two independent binomials for the control.

| Run | Mean bits A | Mean bits B | Correct probability | 95% prediction in 200 rounds |
|---|---:|---:|---:|---:|
| Local | 1.79607 | 7.84602 | 0.97897430 to 0.97897431 | 191–199 |
| Common flips | 74.25882 | 80.30878 | 0.68703161 to 0.68703162 | 124–150 |

The ratio of the two count-difference variances, control over local, lies between **15.95548 and 15.95549**. These are pre-data shot-noise predictions. The control variance differs slightly from D10 because of the one-bit limit on the high-throughput slots.

[pulse_test.py](pulse_test.py) uses the D10 rational amplitude bounds. For the binary law, enclose the odds $e^\lambda-1$ by the positive series through 15 with a remainder at most $2\lambda^{16}/16!$ for $\lambda<0.01$. Starting at $10^{60}$ multiply by the odds and $(n-k+1)/k$ with directed rounding for successive relative binomial weights through $k=240$ in each segment of length $n$. The upper next ratio bounds all later ratios and is below one. Convolve the retained weights and include an upper bound for any omitted pair by summing the products of each tail and the other total. Normalize using both lower and upper totals. Sum strict wins plus half of ties, adding all omitted mass for the upper bound. Exact binomial tail comparisons then give the two separate prediction intervals. The variance uses $np(1-p)$ for each segment with click probability $p<1/2$.

