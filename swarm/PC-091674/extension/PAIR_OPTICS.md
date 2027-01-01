# A finite optical realization of the pair bound

**Proved in the stated ideal downstream model.** The joint rate in [PAIRS](PAIRS.md) can also be achieved using only single-photon polynomial pupil sorters, finite passive optical networks with feedforward and delays, auxiliary single photons and photon-number-resolving postselection. In dimensions one **and** two, $O(m)$ auxiliary photons per attempted pair suffice. We charge wasted pairs, auxiliary sources and failed preparations. The projection apparatus has inverse-linear heralding factor or better as a function of Schmidt rank, after preparation with a hard cap linear in rank and constant success. This polynomial overhead is separate from the $e^{O(m)}$ precision of the statistical law. This supplies an existence result for optical resources. The near-term experiment in [EXPERIMENT](EXPERIMENT.md) uses a different receiver.

Assume the same incident erasure as in Theorem 8. Downstream optical elements, pair timing and indistinguishability after alignment, auxiliary single photons and number detectors are ideal. Arrival slots for partners can be brought into interference, with the partners initially in distinct rails. The model does not describe stochastic loss inside an auxiliary-state preparation circuit. A false herald could be particularly harmful. [PASSIVE](PASSIVE.md) gives a different, feedforward-free construction that accounts for uniform detector loss and dark counts at leading log precision.

Two ingredients are needed. First, a change of pupil coordinates with a sharp joint aperture as in PAIRS §3 need not have finite Schmidt rank in the original two rails. We construct different tests with rank controlled before optical processing. Second, we provide a postselected optical implementation for those tests.

## 1. Finite local pupil spaces

Keep (P7) in PAIRS, including $w=R_2/m$. First restrict each pupil separately to the centered ball of radius $\lambda=1/4$, with probability $\lambda^{2d}$ for both photons. After rescaling, the pure input on the two unit pupils is
$$
 e_{\lambda(x_1+G_1+Z)}(t_1)\,e_{\lambda(x_2+G_2+Z)}(t_2),
 \qquad x_1=\Delta U,\quad x_2=\Delta V .
$$
For this section $x_i$ denote the positions **before** shifts. Put $x=x_1-x_2,y=x_1+x_2$. At fixed direction $\theta$, take the polynomial $q$ in (P8) as a **univariate** polynomial of $\theta\cdot x$. That construction applies to the scalar projection of the residual $X=G_1-G_2$ because it uses only symmetry and the moment upper bound. Take the even solution, with coefficients $q_{2h}$, $0\le h\le3m$. It suffices to synthesize $q(\theta\cdot x)$ and $q(\theta\cdot x)\theta\cdot y$ through order $12m$ before averaging the residual motion but after averaging the common shift. The residual correction and bias estimates will be as in PAIRS.

For a pair of pupil variables $t=(t_1,t_2)$ and another $s=(s_1,s_2)$ take
$$
 g(t)=(1-|t_1|^2)^{4m+1}(1-|t_2|^2)^{4m+1}.
$$
Construct two Hermitian base kernels $K(t,s)$, each $g(t)g(s)$ times a polynomial with coefficient sum at most $e^{Cm}$ and degree $12m$ or less for the polynomial factor. Require that their mean responses on positions $x_1+Z,x_2+Z$, averaged over $Z$, agree in all derivatives at zero through total order $12m$ with $1$ and $\theta\cdot y$ respectively. To see existence, the derivative test kernels are monomials in $-i\lambda(t-s)$ times the common characteristic multiplier $M$. This multiplier is real by symmetry and bounded below by $1-8\lambda^2\mathbb E|Z|^2\ge 3/4$ by the given moment bound. Use as trial kernels $g(t)g(s)$ times those monomials **without** $M$. The weighted Gram matrix has smallest eigenvalue at least $e^{-Cm}$ by restricting to the half-radius pupils where the weight is at least $e^{-Cm}$ and applying the polynomial coefficient bound of THEORY. Indeed terms independent of $s$ recover the linear combination coefficients up to powers of $\lambda$. The tests and trial kernels are Hermitian, hence all Hilbert–Schmidt pairings are real. Solving gives the asserted coefficient bound. The same construction works after **all** shifts for bounded prescribed derivatives times $e^{Cm}$, because the total characteristic multiplier is still real and bounded below. For example the argument of that characteristic function has second moment at most $16\lambda^2(\mathbb E|Z|^2+\mathbb E|G|^2)$ by independence.

Let $\partial=\theta\cdot(\nabla_{t_1}-\nabla_{t_2})$. Apply $\partial_t^h\partial_s^h/\lambda^{2h}$ to a base kernel. Integration by parts on each side introduces the factor
$$
 (\theta\cdot(x_1+Z-x_2-Z))^{2h}=(\theta\cdot x)^{2h}
$$
in its mean at each common shift. All boundary terms vanish by the powers in $g$. Thus the weighted sum with coefficients $q_{2h}$ has the required derivatives through order $12m$ and hence exactly the construction required before residual averaging. A common shift of any size cancels from the differentiated factors.

### Variance and rank of the terms

Before differentiation each kernel is a linear combination, with coefficient sum at most $e^{Cm}$, of outer products of functions
$$
 f_I(t)=g(t)t^I .
$$
Each such function is a product between the rails. After differentiation put $v_{I,h}=m^{-h}\partial^h f_I$. Then
$$
 \|v_{I,h}\|\le e^{Cm},\qquad
 |\langle v_{I,h},e_{\lambda(x_1+G_1+Z)}\otimes
                           e_{\lambda(x_2+G_2+Z)}\rangle|
 \le (\lambda|\theta\cdot(x+X)|/m)^h.                             \tag{O1}
$$
The norm follows by the monomial coefficient sum and $h$ derivatives of a degree $O(m)$ polynomial. The response follows by the same integration by parts and $\|f_I\|\le1$. Its rms is at most $e^{Cm} w^h$. Expanding the binomial of the difference of the two directional derivatives shows that **each vector has Schmidt rank at most $h+1$**. Each factor in the expansion is a polynomial on one pupil of degree $O(m)$, even on the disk.

By complex polarization a Hermitian combination of two such outer-product terms can be measured by projectors onto normalized sums $v_{I,h}+i^k v_{J,h}$ for $k=0,1,2,3$, omitting zero vectors. For example expanding the squares and summing with fourth roots of unity isolates either cross product. Each such sum has Schmidt rank at most $2(h+1)$. The coefficient of a normalized projector includes the squared norm of its unnormalized vector $v$. Its root probability times that squared norm equals $\|v\|$ times the rms unnormalized response. Thus (O1) controls this quantity by $e^{Cm}w^h$ even for an almost cancelling sum. By (P8) the remaining multiplier $|q_{2h}|m^{2h}/\lambda^{2h}$ is at most $e^{Cm}w^{-h}$. Multiplication and summation give a bound $e^{Cm}$ on the weighted sum of root probabilities. The full kernel norm is at most $e^{Cm}w^{-3m}$ by the same term bounds. The number of terms is polynomial in $m$ in fixed dimension.

After averaging residual shifts, the errors in derivatives through order $4m$ are bounded by $e^{Cm} w^{-3m}w^{8m}$ exactly as for (P7), by the Taylor remainder on $(G_1,G_2)$ and the $12m$ moment bound. Correct these by the full-shift Gram solve above. Its coefficient sum is at most $e^{Cm}w^{5m}$, and polarization of its undifferentiated product terms needs rank at most two. Its variance is adequate by the norm estimate. The remaining point bias is at most $e^{Cm}w^{-3m}a^{4m+1}$ by Taylor expansion. These estimates prove (P7) using a polynomial number of distinct projector settings of rank at most $6m+2$ in Schmidt decomposition. All local one-photon modes lie in explicitly specified finite polynomial subspaces, extended by zero outside the restricted apertures.

## 2. Implementing a projector of specified Schmidt rank

Use local unitary changes of mode basis to write the unit test vector as $\sum_{i=1}^r s_i |i\rangle_A|i\rangle_B$ with $s_i\ge0$, $\sum s_i^2=1$. The local unitaries are on finite one-photon spaces and can be decomposed by eliminating subdiagonal entries one by one with two-mode rotations and phases. We use an auxiliary superposition with one unoccupied mode per rail, an idea related to [Bharos, Markovich & Borregaard, Eqs. (1), (7)](https://arxiv.org/pdf/2401.15066v3). Here it is
$$
 |\chi\rangle=\sum_{i=1}^r s_i
          \prod_{j\ne i} c_j^\dagger d_j^\dagger |0\rangle .
$$

Here we require an effect proportional to **one specified projector**, including the relative phases, with arbitrary unequal $s_i$. An aggregate success rate for projection onto *some* entangled state is a different metric. For example the dimension dependence of qudit fusion rates is discussed in [Ustun et al., §§III–IV](https://arxiv.org/pdf/2505.16816). We include the details of both analysis and preparation.

### Accept all first-stage signs

On the first rail mix mode $A_i$ with $c_i$ for every $i$, using balanced beam splitters. Require exactly one photon in each two-port group, either output. For a particular sign record, let $\sigma_i=\pm1$ encode the relative sign of the $A_i$ amplitude to the $c_i$ amplitude at the recorded port. The coefficient for a general input with amplitudes $\psi_{ij}$ is then represented on $B,d$ by the unnormalized state
$$
 2^{-r/2}\sum_{i,j}s_i\,\sigma_i\psi_{ij}
             B_j^\dagger\prod_{k\ne i} d_k^\dagger|0\rangle
$$
up to an overall phase. Only equal input and missing indices can give one in each group. Apply the measured signs as phase shifts on $d_i$. The factor $\prod_{k\ne i}\sigma_k$ cancels $\sigma_i$ up to a common sign, regardless of the second index. All $2^r$ records now give the same state up to phase.

On the second rail require one count in a designated output of each $B_i,d_i$ splitter and zero in the other. Choose field gains $\sqrt p$ from $B_i$ and $\sqrt{1-p}$ from $d_i$ to this output. Only $j=i$ can survive. Summing over first-stage signs, the probability is
$$
 p(1-p)^{r-1}\left|\sum_i s_i\psi_{ii}\right|^2
   =g_r\left|\sum_i s_i\psi_{ii}\right|^2,\qquad
 g_r=\frac1r(1-1/r)^{r-1}\ge \frac{1}{er}
$$
at $p=1/r$, taking $g_1=1$. The bound follows from $(r-1)\log(1+1/(r-1))\le1$. In particular there is no exponential price for requiring a fixed number pattern on the second rail. Both incoming photons are necessary by total photon number. A mode outside the designated input spaces cannot produce success. No nondestructive aperture herald is necessary.

### Preparing the auxiliary state with constant probability

For every $i$ prepare independently
$$
 |\xi_i\rangle=
  \frac{c_i^\dagger d_i^\dagger + s_i u_i^\dagger v_i^\dagger}
       {\sqrt{1+s_i^2}}|0\rangle ,
$$
using two flag modes $u_i,v_i$. Each is a two-qubit state with one photon in each dual rail. A single postselected controlled sign, conjugated by balanced transformations on the target to make a controlled exchange, suffices. Start with a photon in $(c_i^\dagger+s_i u_i^\dagger)|0\rangle/\sqrt{1+s_i^2}$ and one in $d_i$. Exchange $d_i,v_i$ controlled on occupation of $u_i$.

Here are gate details, using the [Knill–Laflamme–Milburn nonlinear sign operation, Eqs. (8)–(13)](https://arxiv.org/pdf/quant-ph/0006088). A three-mode real unitary with upper $2\times2$ block
$$
 \begin{pmatrix}a&b\\ b&d\end{pmatrix}
   =\begin{pmatrix}1-\sqrt2&2^{-1/4}\\2^{-1/4}&1/2\end{pmatrix}
$$
exists because this symmetric block has eigenvalues $1$ and $1/2-\sqrt2$ in $[-1,1]$. Extend the second eigenvalue by a real two-mode rotation. Add a single photon in mode two and vacuum in mode three, retaining these counts at output. On $j=0,1,2$ photons in mode one the amplitudes are $a^j d+j a^{j-1}b^2$ (second term zero for $j=0$), by choosing which photon goes to output two in the creation-operator expansion. They are $1/2,1/2,-1/2$. Mix two modes of occupation zero or one on a balanced splitter, do this operation on each and undo the mixing. A double input goes to a superposition with two photons in one mode, whereas the other inputs never have two. Hence this implements a controlled sign with success $1/16$. Each trial uses four single photons including the two logic photons. The herald is independent of $s_i$.

Retry failed local preparations separately and store successes. Allocate at most $32r$ trials total, discarding the attempt on the pair if necessary. The expected number before capping is $16r$, so the probability $h_r$ of finishing is at least $1/2$ by Markov's inequality and is exactly the binomial tail at $r$ for $32r$ trials with probability $1/16$.

When all preparations succeed, mix the $u_i$ by the $r$-mode discrete Fourier transform and independently do the same for the $v_i$. Require exactly one photon in each bank, at any two outputs. This chooses exactly one missing index coherently. Each outcome pair leaves the desired $|\chi\rangle$ with a known phase per index, since every Fourier matrix entry has modulus $1/\sqrt r$. Correct the phase by a single phase shifter per $c_i$ depending on the two labels, using the missing index as in the first-stage correction. Summing over outcomes, the probability is
$$
 \frac{\sum_i s_i^2}{\prod_i(1+s_i^2)}=\prod_i(1+s_i^2)^{-1}\ge e^{-1}.
$$
This also follows by counting the flag photons before the Fourier transforms. The transforms erase the index information. Only single photons, delays, heralds and conditional passive optics were used.

### Cost and loss

The probability relative to the desired projector probability on the rescaled pupils is exactly
$$
 \eta^2\lambda^{2d}\,h_r\left[\prod_i(1+s_i^2)^{-1}\right]g_r
       \ge\frac{\eta^2\lambda^{2d}}{2e^2 r}.                       \tag{O2}
$$
Use the indicator divided by this factor. Every failure or unsuccessful preparation contributes zero and costs the incident pair. Its contribution to variance is accounted for because variance is at most the second moment, which increases over the ideal projection by at most the reciprocal factor. The additional photon cost is bounded by $128r$ per attempt. The number of two-mode elements for a finite unitary of dimension $b$ is $O(b^2)$ by elimination, so all networks have polynomial size in $m$. With $r\le6m+2$, the extra cost for realizing each normalized projection including all auxiliary photons is at most polynomial times $\eta^{-2}$. Splitting among the polynomially many settings proves (P9) and (P1) at their stated precision. The optical construction does not control the constants from synthesizing and inverting the moment tests. It also depends strongly on high-quality storage, feedforward and lossless auxiliary measurements. [RANK](RANK.md) proves a limitation on replacing it by any scheme of bounded Schmidt rank on each pair. [GROWTH](GROWTH.md) gives the improved leading rank threshold and a more economical version when there is no residual motion.
