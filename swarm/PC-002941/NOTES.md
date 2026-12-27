**Proved for specified laws. Refuted as a universal implication.** The gap in the question does not specify a yes-or-no answer. The missing choices are the law of the disorder, the incident channel and what is measured as attenuation. On the line I give a stationary ergodic example for which identical finite layers and point scatterers **both** have strictly positive fourth-order loss, with positive Lyapunov exponent almost everywhere on the entire positive axis at each fixed nonzero contrast. For layers the exponent is positive at **every** sufficiently small positive frequency and starts as a positive constant times $k^6$ at fixed contrast. I also construct disordered laws with actual zero-exponent bands, including one retaining a nonvanishing coherent mean. In two and three dimensions I prove exponential extinction of coherent transmission for explicit stacks of balls and give different stacks with a coherent band and purely absolutely continuous physical spectrum at low frequency. For disorder in every spatial direction I construct statistically isotropic, translation-mixing examples with an exact gap, no Bragg peaks in the fluctuations and a **strictly positive loss in the inverse mean propagator at the real dispersion crossing**, with decay of the outgoing mean field at each sufficiently low real frequency. These are counterexamples and existence results. The spectrum of individual fully disordered samples in higher dimensions and the answer for the unrestricted collective-coordinate ensembles remain open here.

# Infinite-volume waves in stealthy media

These notes and the linked [proof chapters](proofs/) together form the submission. The chapter numbers and equation numbers are the same in Markdown and PDF. The assertions in the chapters marked **proved** are analytic arguments. The figures and stress tests are **numerical**. No claim depends on a floating-point certificate.

**For a short verification** use [Core.pdf](Core.pdf). It contains the main line and stack counterexamples, including the proofs of the infinite-length limits. To check just the line leading term, read 1, 2, 3.1, 4.2, the real normalization through (4.12) in 4.3 and 4A. To check the all-energy assertion add 3.2 onward and 4B. To check fixed-contrast extinction in two and three dimensions, read 3.1, 4.2, the same mean normalization and 5–7. None of these routes needs the bulk graph expansion or the construction with widely separated scales.

[Proofs.pdf](Proofs.pdf) includes the additional results, with linked contents and formula references. [NUMERICS.md](NUMERICS.md) gives procedures, sample sizes, tables, figures and limitations. [SOURCES.md](SOURCES.md) gives the search scope and numbered source comparisons. [report.md](report.md) contains reproduction instructions and a short account of the results.

## 1. What is being decided

**Proved distinctions.** Use angular wave numbers, unit host speed, positive dielectric constants $1$ and $1+\lambda$, and $\lambda\ne0$. A centered spectral gap means vanishing of the structure **measure** on $0<|q|<K$. It can include singular measures outside that interval. Convolution of the point comb with an identical shape preserves the gap and yields an indicator for nonoverlapping inclusions. For the examples the centered transforms actually vanish against every smooth frequency test supported in the gap. No averaging over small nonzero structure factors or particular finite-size tolerance is used.

* For a single propagating channel $t_N$ is the complex transmission amplitude, with one common phase reference and identical lossless leads. The amplitude Lyapunov exponent is $\gamma=\lim -N^{-1}\log |t_N|$ almost surely at a prescribed energy, in the length units of the example. The typical **power** rate is $2\gamma$. Formula (3.2) fixes this convention. The coherent transmitted field is $\mathbb E t_N$.
* In the bulk the coherent field is the ensemble-averaged outgoing field of a source, with Green matrix $G_p$. On a transverse polarization space we measure inverse loss by $-\operatorname{Im}[(G_p^\perp)^{-1}]$. We also give spatial and temporal estimates for the mean field itself. A bulk linewidth is an energy scale in the plane-source spectral measure. Each result below specifies when the frequency is real, when it is tested against a function, and when a frequency or time scale is changing.
* A square-integrable eigenfunction of a physical sample, an eigenvector in a fixed transverse Bloch sector and an atom of the stationary plane-source spectral measure are different objects. Section 7H gives absolutely continuous physical spectrum in an example with exponential attenuation of a crossing plane wave. Section 4M gives loss of coherent amplitude even with bounded line transfers. Neither inference from one observable to another is assumed.

## 2. One dimension

### A checkable negative answer

**Proved.** Fix $0<a\le.01$ and take independent $A_j$ uniform on $[a,2a]$. The points are
$$
               x_{j,\pm}=j+\tfrac12+c_j\pm A_j+U_0 ,
$$
where $U_0$ is independent uniform on a unit interval. With sequence Fourier convention $\sum_j f_j e^{-itj}$ put $m_n(c,A)=((c+A)^n+(c-A)^n)/2$ pointwise and choose
$$
          c=-\sum_{n\ge2}[\chi(t)(-it)^{n-1}](D)
                                 \frac{m_n(c,A)}{n!}.
$$
Here the bracket denotes a convolution. The smooth cutoff $\chi$ is the convolution of the indicator of $[-2,2]$ with the normalized bump proportional to $\exp(-1/(1-u^2))$ on $|u|<1$, extended periodically after convolution. It is 1 on $[-1,1]$. [Section 1](proofs/01-process.md) proves contraction with constant below $.24$ on $\|c\|_\infty\le a/2$, rapid locality in the inputs and an exact gap $K=1$ by expanding the point transform. All pairs are recognizable in the point set. The process is ergodic, almost surely aperiodic and has independent degrees of freedom at positive density. The random shift removes the choice of origin. This version allows Bragg peaks at large wave numbers. [Sections 14](proofs/14-uniform.md) and [15.1](proofs/15-uniform-waves.md) give an alternative with absolutely continuous centered diffraction and the same conclusions on a smaller protected band.

Use $\rho_0=\delta_0$ or $\rho_b=b^{-1}\mathbf1_{[-b/2,b/2]}$ with $0<b\le a$. With $\nu_b=\sum_{j,\pm}\rho_b(\cdot-x_{j,\pm})$ take
$$
       -u''+W\nu_b u=k^2u,\qquad
       W=w\quad\text{for points},\qquad W=-b\lambda k^2\quad\text{for layers}.
$$
Thus $w$ is a fixed point strength and $b\nu_b$ is the two-phase indicator. For a cell before the random shift let $F_j(x)$ be the primitive from its left boundary of $\nu_b-2\,dx$ in local coordinates $0\le x\le1$. Put
$$
 p^2=k^2-2W,\quad
 B_j(p)=\frac i2\int_0^1 e^{-2ipx}F_j(x)^2\,dx,\quad
 {\cal S}_B(t)=\sum_{\ell\in\mathbb Z}e^{i\ell t}
       \mathbb E[\overline{(B_0-\mathbb E B_0)}(B_{-\ell}-\mathbb E B_0)] .
$$

For $0<2p\le q_0<1$, $|W|\le C p^2$ and $\epsilon=W^2/p\to0$, with the slab contrasts in a fixed compact subset of $(-1,\infty)$,
$$
 \boxed{\displaystyle
   \gamma(k^2)=\frac{W^4}{2p^2}\big({\cal S}_{B(p)}(2p)+o(1)\big),\qquad
   {\cal S}_{B(p)}(t)\ge (.82)^2 a^2/12 .}
$$
The length limit comes first. At fixed $0<k<1/2$ this gives the first nonzero term as $w\to0$ or $\lambda\to0$. For every **fixed** nonzero $\lambda>-1$,
$$
 \boxed{\displaystyle
   \gamma(k^2)=
      \frac{b^4\lambda^4}{8(1+2b\lambda)}{\cal S}_{D}(0) k^6+o(k^6),
  \qquad D_j=(1-b+b^2)/3-2A_j+4A_j^2+4c_j^2 .}
$$
In particular $\mathcal S_D(0)\ge4(.82)^2 a^2/12$. There is no transparent interval anywhere on $k>0$ for either of these models at fixed nonzero physical parameters. In fact $\gamma>0$ for almost every positive energy. The pointwise expansion itself needs $p$ in the specified range.

**Proved, proof outline with dependencies.**

1. [Section 2](proofs/02-cells.md) expands a physical cell about the mean wave number $p$. The first-order off-diagonal entry is a rotation difference with a bounded, rapidly local primitive (2.4)–(2.5). This uses the exact gap. Conjugating removes it and leaves a rotation plus a perturbation of size $\epsilon$. Integrating the ordered second variation gives the square of the primitive in $B_j$. Products of first-order off-diagonal matrices are diagonal. Projection on the centered independent labels, using the derivative bound (2.9), gives the displayed lower bound on the power spectrum of $B$. Low-frequency substitution gives $D_j=2B_j(0)/i$.
2. [Section 3.1](proofs/03-transfer.md) proves the growth limit and its relation to transmission. In [4.2–4.3](proofs/04-leading.md) conjugate the exact mean to a multiple of a rotation. The angular log stretch through order two of this new perturbation has mean $\epsilon^2{\cal S}_{B(p)}(2p)/2+o(\epsilon^2)$. The nonzero lag terms arise from iterating the direction itself. Independence of the positions or a random-phase hypothesis would be unjustified.
3. The delicate issue is dependence on the future arbitrarily far along the sample. [4A](proofs/04a-real.md) proves a conditional total variation estimate by holding the output angles of blocks fixed and using one common label displacement per block. Its derivative is uniformly positive because the oscillating term sums to $O((1+\epsilon l)/p)$ while the diagonal part has order $l$ on blocks of length $l=\lceil\epsilon^{-2/5}\rceil$. Off-diagonal row and column sums in the Jacobian are $O(\epsilon)$ against a diagonal of order $\epsilon l$. The comparison of determinants summing over distances from the changed end is independent of total word length. This is enough for the angular averages. The alternative proof in [Sections 3–4](proofs/04-leading.md) uses imaginary energy, spectral averaging on twisted circles, and a pointwise bound on the error of removing the imaginary part.
4. The assertion for all positive energies uses [3.2 onward](proofs/03-transfer.md) and [4B](proofs/04b-all-energies.md). A positive-measure zero set forces a reflectionless identity on the support. A constant separation background with irrational separation and a one-label change including its entire induced correction are in the support. Linearizing their scattering gives an analytic identity on a passband. The simple periodic or antiperiodic edges and analytic continuation in 4B contradict it. This argument avoids invoking a non-determinism hypothesis on the physical potential.
5. [4C](proofs/04c-localization.md) and [4D](proofs/04d-angles.md) prove almost sure spectral and dynamical localization in the small-scattering range (C1), including an interval down to zero for layers at every fixed contrast. They give exponential bounds on expected eigenfunction correlators on compact subintervals and on mean transmitted power. They do not turn mere positivity almost everywhere into a blanket localization assertion at all energies.

### An ensemble with all free ground-state coordinates

**Proved.** The lower bound is robust to using **flat physical position volume** on an explicit open patch of the stealthy ground-state manifold, with the zero-temperature prescription in [4S](proofs/04s-chart.md). For $2n$ points on a ring of circumference $n$, take coordinates $(A,c)$ as before and let $F$ be $c$ minus the right side of (1.2). Use $A\in[a,2a]^n$, $|c|\le a/2$ and $|F|\le a/8$ coordinatewise. The ordinary constraints and a translation condition are exactly $\widehat F(t)=0$ on the grid $|t|\le1$. All $2n-1-2\lfloor n/(2\pi)\rfloor$ remaining coordinates vary. Start with the indicated volume in the boxes and weight by $e^{-\beta(\mathrm{energy}+(\sum c_j)^2)}$, where energy is any positive weighted sum of the nonzero constrained squared collective amplitudes. Take $\beta\to\infty$ first. For **every** subsequential thermodynamic limit with uniform origin, at small enough $a$ in the regime of (C1),
$$
 \liminf_{\epsilon\to0}\frac{\gamma}{a^2\epsilon^2}\ge
          \frac1{24}-C a,\qquad
 |\mathbb E t_N|\le\mathbb E|t_N|
    \le C_1\exp\{-N a^2\epsilon^2(1/48-Ca-o(1))\}.
$$
The log exponent here uses the limiting expected log norm. Equation (4U.2) also bounds the almost sure lower rate at each energy. [4U](proofs/04u-extinction.md) conditions on the free center modes, separates blocks by preserving output angles, and proves a contraction of the angular integral even for different conditional mean transfers in each block. [4V](proofs/04v-dynamics.md) proves pure point spectrum there, exponential dynamical localization and eigenvalues approaching zero for layers. These results include a second prior with a Gaussian bias. For that prior [4S](proofs/04s-chart.md) proves ergodicity and a tested coefficient estimate, and [4T](proofs/04t-spectral.md) gives a local spectral averaging estimate and a second argument excluding even isolated zero exponents. These are results for restricted patches. The full unrestricted ground-state ensemble is a separate question.

**Proved.** [4W](proofs/04w-support.md) gives full support even with the hard bounds on free center modes. It handles exactly coincident frequency edges in a separation argument. In almost every ergodic component of either law, $\gamma(E)>0$ for Lebesgue-almost every positive energy at each fixed nonzero strength, and the eigenvalues in (C1) are dense.

**Proved without imposed pairs.** In [4X](proofs/04x-single.md) start with just one particle per unit cell. Use flat position volume in a full chart near equally spaced points with gap $K=1$. [4Y](proofs/04y-wide.md) extends this to $0<K<\pi$ with $K/(2\pi)$ irrational. This allows the number of positive constrained harmonics per particle to approach $1/2$. When two variations in the positions cannot reach a desired wave number, the proof uses the first number that can and checks a nonzero pole in the corresponding reflection coefficient. All free displacements fluctuate, subject to a hard box in (4X.1). For arbitrarily small fixed chart size $a>0$ and widths $0<b<1-4a$, one again gets positivity almost everywhere at every fixed nonzero material strength. Moreover $\mathcal P_{F_b^2}(dq)\ge c_J\,dq$ on every compact $J\subset(-K,K)$, for points as well as layers. This gives a strictly positive tested quartic and a fixed-contrast tested $k^6$ lower bound. The spectral comparison uses a localized second difference at $K=1$ and higher differences as needed for wider gaps. Neither a four-point closure nor a small width relative to the mean spacing is required. [GroundStates.pdf](GroundStates.pdf) gathers the line results for these chart laws and their prerequisites.

### What is general about layer thickness

**Proved.** [4F](proofs/04f-general.md) treats **any** stationary separated law with a centered comb gap, including singular diffraction and without the independence assumptions of the example. Here $F_b$ denotes the stationary primitive of $\nu_b-\rho\,dx$ with the zero frequency removed, with intensity $\rho$. Use the physical spectral distribution $\mathcal P$ of (4F.1). For $0<2k<K$ the order-four term for the actual Lyapunov exponent is
$$
           \frac{W^4}{8k^2}\,\mathcal P_{F_b^2}(2k),\qquad
       \mathcal P_{F_b^2}(q)=
            \operatorname{sinc}^2(qb/2)\,\mathcal P_{F_0^2}(q)
                       \quad(0<|q|<K).
$$
Here $\operatorname{sinc} x=\sin(x)/x$. These statements hold **against smooth compact frequency tests**, with remainder $O(|w|^5)$ or $O(|\lambda|^5)$ and the pullback convention of (4F.2). There is a corresponding $O(\kappa^7)$ remainder for the fixed-contrast slab result at $k=\kappa t$ with testing in $t$, replacing $k$ in the spectral argument and denominator by $p=\sqrt{k^2-\rho W}$. Thus at equal integrated strengths the fourth-order effect of finite thickness is an exact form factor. The significance of this formula depends on the spectrum of the squared primitive. It need not be a positive continuous function.

**Refuted as general deductions from the gap.** [4E](proofs/04e-traces.md) checks the ordered sums in [Yuan, Vanoni and Torquato, (8)–(17)](https://arxiv.org/pdf/2610.02501v1). Some literal pointwise limits of finite Taylor coefficients can fail. In the distributional calculation $2\operatorname{Re}Q_N(q)+S_N(2q)$ tends to zero inside the gap. In the law of Section 1 the explicit $S_N(2q)$ term need not vanish for $1/2<q<1$. Dropping the real four-point correction can therefore miss the entire cancellation of that term. The positive coefficient above is obtained without that approximation. This is no assessment of its numerical accuracy on the authors' optimized samples.

### Positive answers and the limit of any universal negative answer

**Proved for other laws.** The law is held fixed as length and frequency vary within each experiment. Some laws are designed **at** a prescribed contrast.

| Result | How to check it |
|---|---|
| At each prescribed admissible nonzero slab contrast a stationary aperiodic law has a whole low band of uniformly bounded transfers, power bounded below, $\gamma=0$ and purely absolutely continuous spectrum. There is also a point version with an open positive band. | [4G](proofs/04g-control.md) solves the rotation problem by a smoothed iteration on an interval, [4H](proofs/04h-bands.md) uses a second separation control in addition to the gap correction. |
| A fixed law independent of the coupling sent to zero can have a strictly positive leading order **any prescribed even integer** $2r\ge6$ on a subinterval, for either points or finite layers. | [4I](proofs/04i-orders.md) cancels finitely many reflection coefficients while retaining an independent direction at the next order. |
| Finite layers can have the bounded band with absolutely continuous centered diffraction. The input disorder is visible in the centers. | [4J](proofs/04j-amorphous.md), [4K](proofs/04k-scaled.md) and [4L](proofs/04l-density.md) give the geometry, interval estimates and marginal correction. |
| Bounded transfers allow dephasing, with coherent transmission tending to zero faster than any power away from possible isolated frequencies. Another choice of positive-entropy inputs controls accumulated phase on the whole band and keeps the coherent mean bounded away from zero. | [4M](proofs/04m-phase.md) and [4N](proofs/04n-balance.md). The second choice changes the input statistics. |
| If **all** frequency-tested Taylor coefficients at a reference contrast with a zero band vanish on an open interval, compact subintervals remain zero bands for nearby contrasts. Otherwise there is a finite even leading order with a positive measure. | [4O](proofs/04o-dichotomy.md) and [4P](proofs/04p-recursion.md) give precise hypotheses and the positive-square recursion. |
| On the same positions the answers for points and layers can differ on a band at fixed strengths. One layer law has a bounded low band at a chosen contrast $\lambda_*$ and localization with $\gamma\sim c(\lambda)k^{10}$ for every other nonzero contrast, on a contrast-dependent low band. | [4Q](proofs/04q-switch.md) and [4R](proofs/04r-contrast.md), especially (4R.1). The same law in 4R still has a nonzero weak-contrast quartic at small fixed frequency. |

The first design step is to solve for a conjugacy to rotations **and** for the positions that remove the obstruction to that conjugacy. At the homogeneous configuration a separation change of the extra pair has a nonzero response after division by the common small frequency factor. In 4G the difference of two formal one-sided solutions is a homogeneous distribution. One Fourier coefficient detects its vanishing in the small neighborhood used there. The iteration corrects that coefficient by moving the additional positions. This differs mathematically from tuning a different finite box for each frequency.

## 3. Two and three dimensions

### Exponential attenuation and a different example with a transmitting band

**Proved.** [Section 5](proofs/05-waveguide.md) places radius $0<R<1/4$ balls at
$$
        (m+\omega_j v,\, j+1/2),\quad
        m\in\mathbb Z^{d-1},\quad v=(1/2,\ldots,1/2),
$$
with independent fair bits $\omega_j$ and a uniform origin. The transverse reciprocal lattice and the equal count in each row give $K=2\pi$. This model is anisotropic with exact transverse periods. Use the full vector Maxwell equation, or $-\Delta F=k^2(1+\lambda I)F$ with indicator $I$. The scalar equation is the other polarization in 2D. It also realizes **longitudinal elasticity** in both dimensions with constant density and shear modulus and first Lamé parameter chosen as in 5.1. No general shear-wave or mode-converting elastic conclusion is intended.

For **every fixed** $-1<\lambda<\infty$ other than zero, at normal incidence and all sufficiently small positive $k$, the single-channel results of [6](proofs/06-stack-rates.md) and [7](proofs/07-mean.md) include
$$
 \begin{aligned}
   \gamma_{\rm Maxwell}&=k^2\frac{\mathcal S_C(0)}{8m^2}+o(k^2),\\
   \gamma_{\rm scalar}&=k^6\frac{\lambda^4}{2m^2}
                             \sum_{l\ge1}H_l^2+o(k^6),\\
   |\mathbb E t_N|^2&\le\mathbb E|t_N|^2
            \le C'\exp(-c N k^\beta),\quad
               \beta=2\ \text{or}\ 6,\ \text{respectively}.
 \end{aligned}
$$
In the Maxwell line $C_j$ is the exact static polarization integrated over row $j$ with mean field $e_1$, $m^2=1+\mathbb E C_0$, and either incident polarization has the same rate in 3D. In the scalar line $m^2=1+\lambda |B_R|$ at normal incidence, and
$$
      H_l=|B_R|^2\sum_{G=2\pi n,\ \sum n_i\ {\rm odd}}
                                   e^{-|G|l}/(2|G|).
$$
Both coefficients are strictly positive. Thus the coherent amplitude has an exponential extinction lower bound in an actual limit inferior, with all evanescent diffraction orders included. Section 6.4 also gives the weak-contrast quartic (6.7).

Here is the mechanism. The nonpropagating orders are inverted in a space weighted in distance from a section, retaining all evanescent interactions. The propagating order has two real coordinates per polarization, depending on the rows on both sides. For the scalar coefficient the random term comes from a pair of rows through odd transverse harmonics. For Maxwell the static minimum for alternating rows is strictly larger than for aligned rows. Equality would imply harmonic continuation of a nontrivial correction through every ball in a periodic cell, a contradiction. A zero sum of covariances of a rapidly local observable would force all periodic inputs to have the same average. This proves the Maxwell variance is positive. Bounded coordinate changes, a positive drift on blocks and an inverse-stretch moment give the mean bounds. Bounding only the expected logarithm would miss rare transparent samples.

* **Proved.** [7B](proofs/07b-oblique.md) and [7C](proofs/07c-products.md) treat the coupled polarizations and all crossing angles at positive contrast. [7D](proofs/07d-band.md) and [7E](proofs/07e-band-products.md) use row spacing $1/3$ and $R\le1/16$. For any fixed cone away from grazing, a **single** sufficiently small fixed nonzero contrast works for **every** $0<k\le K/2=\pi$, with $\mathbb E\|t_N\|^2\le C\exp(-cN\lambda^4 k^\beta)$ in (7D.1).
* **Proved.** At any prescribed admissible nonzero contrast [7F](proofs/07f-design.md) and [7G](proofs/07g-coherent.md) give different, positive-entropy row laws with $\inf_N|\mathbb E t_N|>0$ and uniform sample power bounds for all sufficiently small positive $k$ at normal incidence, simultaneously for both equations. [7H](proofs/07h-ac.md) proves purely absolutely continuous spectrum in **physical space** at low positive frequencies for both the transmitting and attenuating geometries. [7I](proofs/07i-ballistic.md) strengthens this to **ballistic transverse escape**. For any square-integrable packet in this band, the fraction of its norm at transverse distances below $\delta |t|$ or above $|t|/\delta$ becomes arbitrarily small at late times as $\delta\downarrow0$. The proof moves both the transverse momentum and the energy integration, using the positive radial derivative on approximate solutions in 7H. Transverse periodicity is essential in these proofs.

**Proved, finite and infinite transmission statistics.** In the one-channel settings specified in [56](proofs/56-power.md)–[58](proofs/58-tilt.md), including the 1D example, the limit $R(q)=-\lim N^{-1}\log\mathbb E|t_N|^q$ exists at small enough scattering. For fixed $q\ge0$,
$$
 \frac{R(q)}{\gamma}\ \longrightarrow\
      \begin{cases}q-q^2/2& q\le1,\\ 1/2&q\ge1.\end{cases}
$$
Thus the mean-power rate is asymptotically one quarter the typical power rate. The coherent **amplitude** extinction rate is at least $R(1)$ by the triangle inequality. On the line $R(q)=R(1)$ holds exactly for $q\ge1$ in this small-scattering regime. The uniform angular comparison in [57](proofs/57-comparison.md) is needed at the critical power. [59](proofs/59-coherent.md) and [60](proofs/60-angular.md) give the complex coherent amplitude, with phase noise and lead mismatch, on lengths with $N\gamma=O(1)$. [69](proofs/69-fluctuations.md) proves a central limit theorem and log-probability bounds even in joint limits with $N\gamma\to\infty$. [70](proofs/70-moments.md) gives the finite-scale power distribution. The matched coherent modulus $\exp(-2N\gamma)+o(1)$ on the low-frequency attenuation scale does **not** specify the infinite-length log rate of the complex mean.

### Disorder in every spatial direction at fixed contrast

**Proved.** The next results use **no transverse periods**. Here $E=k^2$, $D=-i\nabla$ in the stationary translation representation, $w=1+\lambda I$ and $A(q)=|q|^2$ or $|q|^2\mathbf1-qq^T$. Precisely,
$$
             G_p(z)=P_0(A(D+p)-zw)^{-1}P_0 ,
$$
where $P_0$ takes the mean, viewed as projection onto constants. Write $G^\perp$ for the compression to the input polarizations transverse to $p$, taking all of $G$ for scalar waves. The stationary operator is $w^{-1}A(D+p)$ in the weighted space. Its spectral statements concern the statistics of plane-wave propagation. The construction in [8.2](proofs/08-packets.md) and [61.4](proofs/61-parking.md) identifies this response with the physical averaged kernel.

**Real-frequency result.** Fix any nonzero $\lambda>-1$. In either $d=2$ or 3 one can choose an ergodic, isotropic, translation-mixing law of disjoint identical balls, with absolutely continuous centered diffraction and a true open gap. Hold this law fixed. At each sufficiently low positive $E$ there is an actual dispersion crossing $p=P_c(E)n$ in every direction $n$, where the real part of the inverse transverse Green matrix vanishes. Taking the outgoing boundary value **at that energy**, (63.2) gives
$$
 -\operatorname{Im}[(G^\perp_{P_c(E)n}(E+i0))^{-1}]
   =\sqrt{2/\pi}\,|D_*|\, E^\mu H_{L(E)}(1+o(1))\,\mathbf1 ,
        \qquad E\downarrow0 .
$$
Here $\mu=2$ for the scalar equation, $\mu=1$ for Maxwell. The nonzero constant $D_*$ and the thresholds determining $L(E)$ are specified in [31](proofs/31-static.md), (28.2) and [63](proofs/63-isotropy.md). The factor $H_L$ is the standard deviation of the tail of independent bounded shifts, of order $L^{-3/2}$, and decays more slowly than any positive power of $E$. This is a deliberately long-correlated law. The result is a leading term at an actual crossing, without residual frequency smoothing.

There is also decay in physical distance. In the notation of (34.1), at each such fixed energy the norm of the outgoing mean field between two unit cubes at distance $y$, and of the mean field from a transverse plane sheet, is bounded by
$$
 C_E\exp\left[-\frac{c_E y}
  {\log(e^e+y)\,[\log\log(e^e+y)]^4}\right] .
$$
This bound leaves open a strictly positive exponential spatial rate in this example. The stationary operator has purely absolutely continuous spectrum in the low interval at every momentum.

**Proof route.**

1. [61](proofs/61-parking.md) builds a saturated packing, rounds the local continuum mass to integers using a circle-valued edge flow, and constructs separated anchors and a divergence current of bounded variation per unit cube. [62](proofs/62-current.md) adjusts clusters by a smooth displacement whose gradient is small. The exact low-frequency current identity is the gap certificate. No global orientation or grid phase is shared. The mixing example also addresses the question after Corollary 4.7 of [Björklund, arXiv:2607.25616v1](https://arxiv.org/pdf/2607.25616v1).
2. [28](proofs/28-hierarchy.md)–[33](proofs/33-real-sheet.md) first give the real-axis proof with a cubic law. The low-frequency Schur complement in [29](proofs/29-sign.md) has a strict derivative under a common change of separation. For vectors the first dipole terms of the rotated cluster cancel, so the next term is required. The levels of random shifts are nearly constant on successively larger test regions. [30](proofs/30-averaging.md) controls the boundary value, [31](proofs/31-static.md) fixes the law recursively using static limits, [32](proofs/32-real.md) gives the real profile, and [32B](proofs/32b-shell.md) finds the crossings. The independent tail gives a Gaussian profile on the spatial scale in (28.6).
3. [34](proofs/34-decay.md)–[37](proofs/37-distance.md) use smoother bounded shifts, fixed coordinates at the source and detector, and high-order continuation estimates for an imaginary displacement. These yield the distance bound. [37B](proofs/37b-spectrum.md) treats the whole stationary space. [63](proofs/63-isotropy.md) supplies the replacements for a mixing isotropic geometry, including the sampling inequality, conditional probability estimates, and transfer of the sign and boundary estimates. This route does not need the kinetic expansion.

### Faster decay of correlations

**Proved.** A second isotropic, mixing medium uses a pair per anchor with offsets $\pm a b_j u_j$, iid directions $u_j$ uniform on the sphere and independent random separations as in [64](proofs/64-independent.md). Use its gap $K>0$ (fixed before $a$), anchor intensity $\nu$, and radius $r=a^{1+1/(2d)}$. Take $a$ sufficiently small depending on the fixed nonzero contrast. Correlations of Lipschitz functions on finite lists of cells decay at least as a stretched exponential in (41.1).

1. For every specified $p\ne0$, there are **no atoms** in the stationary spectrum throughout a common low positive energy interval. In 2D this holds also at $p=0$. In particular the long-time average of the squared modulus of the coherent signal restricted to that band vanishes. [67](proofs/67-beam.md) tests the eigen-equation using superpositions over a narrow range of directions at the same energy. A change of the marks of size $R^{-2}$ on a cylinder of volume $O(R^{d+1})$ has bounded probability cost for $d\le3$. The longitudinal cutoff commutator then forces local derivative tests to vanish. [68](proofs/68-polarization.md) contradicts them, including for complex polarizations. This argument does not give a pointwise lower bound on an inverse loss density.
2. For $\kappa=|p|\downarrow0$ each transverse mode has a positive linewidth at **fixed contrast**. On the energy scales
$$
               \Gamma_s=\kappa^{d+6},\qquad
               \Gamma_M=\kappa^{d+2},
$$
respectively, the exact response satisfies, for $\operatorname{Im}\zeta>0$,
$$
        \Gamma G_p^\perp(E_*+\Gamma\zeta)
         \ \longrightarrow\ -\frac{\mathbf1}{m^2\zeta+i c},
                   \qquad c>0.
$$
Here $m^2$ is the scalar mean or the Maxwell static permittivity, $E_*=\kappa^2/m^2+o(\kappa^2)$ is the deterministic center prescribed in (16.11) or Section 23, and $c$ is given by (16.1) or (19.2). The corresponding normalized amplitude after time $2\sqrt{E_*}\,T/\Gamma$, with the central phase removed, tends to $\exp(-c|T|/m^2)$. These are limits on the attenuation scale in an already infinite medium. They do not interchange taking a real boundary value with taking $\kappa\to0$.
3. For fixed incident $p$ and **weak contrast** the order-four inverse loss has a density $C(p)$ at the free energy $|p|^2$, strictly positive on the input space for **every** $0<|p|<K/2$. This term sets the energy width of the peak in the $\lambda\to0$ limit. [65](proofs/65-all-radii.md) proves positivity by varying a mark. [71](proofs/71-pairs.md) gives quantitative coefficients, also for the simple law (1.1)–(1.2) with one pair in each unit cube parallel to a fixed axis and $K=1$. For example with $s_d=|\mathbb S^{d-1}|$, $c_d=\pi s_d/[2(2\pi)^d]$, $f$ the volume of one ball and $\Phi$ the fundamental solution of $-\Delta$ in Section 24.1, the scalar result includes
$$
 \frac{C(p)}{c_d |p|^{d+6} f^4 a^{4-2d}}
     \ \ge\ \nu\operatorname{Var}(2\Phi(2b_j))-o(1)
$$
as $a\downarrow0$, uniformly over this open range and $0<r\le a/2$. For the lattice construction take $\nu=1$, $b_j$ uniform on $[1,2]$. The matching matrix asymptotic in (71.1) uses the electrostatic dipole tensor. Uniformity up to the open threshold follows from a factor flat at the gap edge in the exact point transform. The later weak-contrast limit is pointwise in $p$.

**Proved, dependencies of the linewidth results.** The key obstruction in a fixed-contrast calculation is that the low modes reached after two transfers include arbitrarily nearly resonant modes. The spectral gap alone gives no fixed bound on the resolvent for **return** to low momentum. Here is a more detailed reading path.

* [8](proofs/08-packets.md), [8B](proofs/08b-planar.md) and [9](proofs/09-bulk.md) introduce examples with independent labels throughout space and prove stationary spectral results. [10](proofs/10-cone.md) gives scalar frequency-bin loss. [11](proofs/11-vector.md)–[13](proofs/13-limit.md) obtain the static covariance and vector loss measure. [14](proofs/14-uniform.md)–[15](proofs/15-uniform-waves.md) remove the Bragg peaks. These are useful alternatives if the height and width of a resolved peak are not required.
* [16](proofs/16-linewidth.md)–[18](proofs/18-graphs.md) eliminate the scalar high modes, compensate repeated low-energy returns and estimate the remaining contractions. [19](proofs/19-maxwell-peak.md)–[23](proofs/23-vector-limit.md) give the corresponding vector argument. In particular longitudinal high modes do not have a scalar $|q|^{-2}$ suppression. They must enter the static inverse before calculating the covariance. The graph estimates in 18 and 23 control the errors even at the scale of the peak. [24](proofs/24-dilute.md) evaluates dilute coefficients. [64](proofs/64-independent.md) and [66](proofs/66-random-volume.md) supply the changes needed for the isotropic law, with locality in probability and a fluctuating number of anchors per cube.
* [25](proofs/25-sheet.md)–[27](proofs/27-boundary.md) obtain spatial attenuation for the laws specified in 16 and 19 at $y=2\kappa u/\Gamma$. With a smooth window of width $\Gamma/(1+|\log\kappa|)^{1/4}$ in real energy, the normalized outgoing plane-sheet response tends to $i e^{-c u}$ on the selected mode for $u>0$. This assertion has a shrinking frequency window. The real-axis theorem of Section 63 has different hypotheses.

### Scope beyond the constructions

**Proved, under the indicated additional assumptions.** The implications below are useful when the generation rule for a stealthy sample is not one of the examples.

| Assumption beyond stationarity and a gap | Conclusion and proof |
|---|---|
| Ergodicity and support of the centered two-phase spectrum containing arbitrarily close distinct points, as for a nonzero diffuse component | For almost every $0<\lvert p\rvert<K/2$, the fourth-order positive inverse loss measure has $\lvert p\rvert^2$ in the support of its trace. See [38](proofs/38-bulk-order.md)–[39](proofs/39-rigidity.md). For binary media [40](proofs/40-contrast.md) gives a fixed-contrast result outside at most countably many contrasts. Every open window containing the segment between the two pure-phase energies sees strictly positive trace loss. Neither test alone gives a linewidth. |
| Positive variance before origin randomization and rapid decorrelation (41.1) through four cells | Positive fourth-order density at $\lvert p\rvert^2$ on **all** polarizations, except possibly isolated radii in each fixed direction in $0<\lvert p\rvert<\min(\pi,K/2)$. [41](proofs/41-shell.md)–[42](proofs/42-continuation.md) use the angular continuum. The all-order bound in (41.1) gives a weak-contrast linewidth in [43](proofs/43-weak.md)–[44](proofs/44-modes.md). |
| Continuous rule from compact iid site labels, stretched exponential sensitivity bound in cell $L^2$, binary indicator, random origin, as in 45.1 | The scalar covariance in (16.1) is positive exactly when two periodic **inputs** have different Newton energies. The Maxwell test compares static tensors. See [45](proofs/45-periodic.md)–[46](proofs/46-insertion.md). [47](proofs/47-anisotropy.md)–[49](proofs/49-groups.md) give the anisotropic Maxwell result under the size or contrast conditions of 47. |
| Same iid model and nonzero variance before origin shift | At any admissible fixed nonzero contrast, a **finite** least order $N\ge4$ gives a positive scalar linewidth at scale $\kappa^{2N+d-2}$ outside a proper polynomial zero set of directions. [50](proofs/50-finite.md)–[54](proofs/54-return.md) separate harmonic parts of the radiation amplitudes and use analytic continuation to force a nonzero part. [55](proofs/55-suppression.md) gives examples with delayed orders. |

The last result permits a vanishing Newton variance. It does not assume that a coefficient at weak contrast remains the leading one as frequency tends to zero with contrast fixed.

## 4. What the computations say

**Numerical.** [NUMERICS.md](NUMERICS.md) links the small tests, raw per-seed data, independent validation calculations and figures. The finite tests illustrate why the negative results can be difficult to see.

* On the line, log-log slopes for points and layers versus strength were $4.043\pm.031$ and $3.970\pm.020$ in the selected matched-lead ranges. The fixed-layer-contrast frequency slope was $6.036\pm.022$. At $k=.36,\lambda=4,b=.01$ the predicted loss per cell is about $1.9\times10^{-14}$. Host leads can mask it even with a million cells. See also the independent [long streams](NUMERICS.md#long-independent-streams).
* In the Maxwell stacks at $\lambda=7$, $R=.226$, using 384 words per length and all leading evanescent couplings in a **truncated** computation, the final mean log losses per row were $(2.902\pm.052)\times10^{-8}$ at $k=.28$, $2^{28}$ rows in 2D, and $(2.501\pm.050)\times10^{-9}$ at $k=.56$, $2^{31}$ rows in 3D. Mean power was sensitive to rare events. In 2D the 384-word estimate $.00052$ moved to $.00182$ in a separate experiment using correlated recombinations with independent batches. The coherent means at the longest lengths have large relative sampling errors.
* For the nonperiodic bulk examples I tested the gap and low-frequency power of the **effective** sources on arrays with up to 50,331,648 points, and the positive-frequency double scattering at $|p|=\pi/8$ on tori up to 1,769,472 points. In the latter's largest 3D calculation the scalar ratio to the small-separation prediction was $1.036\pm.052$. These are tests of coefficients. They do not simulate the hierarchy of Section 63 or determine a physical spectral type.

![Amplitude Lyapunov estimates for points and layers](figures/line.png)

![Finite Maxwell stacks in two and three dimensions](figures/transmission.png)

## 5. Comparisons, failures and remaining questions

**Proved results in context.** The closest prior all-orders stack counterexample I found was [Denis Titov, PC-1333 submission 1842](https://github.com/OpenRSI-Foundation/physics-commons/issues/1842), statement (1), a 2D disk stack at weak positive contrast. I used his ideas of eliminating closed channels with a distance weight and retaining control of boundary dependence. I checked these steps by deriving the reduction for the present equations, including the needed gauge change, in Sections 5 and 7. His result is distinct from the fully nonperiodic bulk problem. I also read the Physics Commons accounts of Feng-Yuan Kuang's [6467](https://openrsi.foundation/openrsi-physics/commons/p/PC-003284/) and [6753](https://openrsi.foundation/openrsi-physics/commons/p/PC-007829/) on finite boxes and dimer resonances. I checked the scope of the finite transmission observables, without using the finite computations as certificates. For the line the closest perturbative result is [Yuan, Vanoni and Torquato (8)–(17)](https://arxiv.org/pdf/2610.02501v1). See 4E and the comparison above. The through-three-point transparency in [Kim and Torquato (41)–(47), Appendix B](https://arxiv.org/pdf/2401.08448) is consistent with the higher-order effects here. More precise links, inspections, limitations on access, and the other sources are in [SOURCES.md](SOURCES.md). I make no priority claim.

**Refuted or insufficient routes.**

* A gap in the positions does not give one for $F^2$ or $V G V$. A two-phase constraint such as $I^2=I$ cannot remove the nonconstant propagation kernel between interactions. The examples with strict coefficients refute this inference.
* Taking the infinite-volume limit of individual terms of a finite-box Taylor expansion can fail even for a term that cancels after frequency testing, as in 4E. Boundary fringes can be larger than the signal by many orders. This is why the real infinite-product proof and the distributional identity in 4F use different arguments.
* Independent labels do not give independent positions or independent transfer matrices. Cutting off the future at a fixed distance and sending length to infinity with just a norm estimate on each cell gives no error bound on the resulting exponent. The estimates with fixed output angles in 4A and 57 address this difficulty.
* A positive Lyapunov exponent by itself does not justify the exponential bound on **mean** transmission used here. Likewise a small mean amplitude can result from phase changes alone. See 4M and 7H for different failures of identifying the observables.
* A weak-contrast coefficient need not suffice at fixed contrast. Section 4R gives an explicit exception. The linear statistic of static energy in 45 can itself lose its low frequencies, as in 55. A single finite-order stopping rule based only on the pair structure would be unsafe.

**Heuristic extrapolations and gaps.** Applying an asymptotic power or kinetic formula at one fixed simulation parameter is a diagnostic. The numerical agreement does not upgrade the formula to a uniform error guarantee. The general results do not decide the existence of exact mobility edges, the physical spectral type for the fully disordered examples in 2D or 3D, or the exponential spatial rate at each real frequency there. I have not identified the specified laws with the thermodynamic limits of unrestricted collective-coordinate optimizations. The thermodynamic limits in 4S–4Y use an explicit patch, a specified prior and a specified order of limits. The exact yes and no examples delimit what follows from the stated gap and homogeneity alone.
