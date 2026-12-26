# Selective mirrors for a complete Maxwell gap

**Proved.** I obtain a lower bound with **any power strictly greater than 10** for \(W_{\rm M}\), including an explicit \(p=10.01\), with both polarizations and all quasi-momenta included. The proof first reduces the scalar dielectric to a separable diagonal one using the supplied attempt B. A hierarchy of one-dimensional blocks limits the number of levels even at grazing incidence. I then choose the phases of weak reflection gratings to exclude one prescribed squared frequency with a quantitative margin. Each potential obstruction is specified by just **two** axial levels. In the remaining direction the probability of hitting a short interval is controlled by moving a grating phase. Only gratings in a narrow frequency range can affect this exclusion appreciably. A local probability argument exploits this, with smaller grating amplitudes near the axial directions to allow for the density of low transverse levels. The constants are very small. The method still incurs a quadratic loss in effective contrast relative to a scalar wave construction.

## 1. Results and organization

**Main theorem [proved].** Put
\[
 0<\delta\le1/2,\qquad
 a=\min(\delta^2/512,\exp(-10^6)),\quad h=\lceil\log(1/a)\rceil,\quad
 g=a^5 h^{-2000}.
 \tag{1}
\]
There is a real measurable scalar \(1\le\varepsilon\le1+\delta\), periodic for \(L\mathbb Z^3\), with a complete gap satisfying
\[
 W_{\rm M}(\delta)\ \ge\
 \frac{2(\lambda_+-\lambda_-)}{\lambda_++\lambda_-}\ \ge\ g ,
 \qquad
 \frac{L\sqrt{\lambda_{\rm mid}}}{2\pi}\le a^{-4}h^{707}.
 \tag{2}
\]
In particular, if \(0<\delta\le \exp(-500000)\) and \(\xi>0\), then
\[
 W_{\rm M}(\delta)\ge
 512^{-5}\,[\max(8,4000/\xi)]^{-2000}\,\delta^{10+\xi}.
 \tag{3}
\]
Indeed \(a=\delta^2/512\) there, \(h\le 8+2\log(1/\delta)\), and maximize \((8+2x)^{2000}\exp(-\xi x)\) for \(x\ge0\). For example \(p=10.01\) works with \(c=10^{-11220}\). An independent, less costly set of constants is given in [BASE.md](BASE.md), which proves \(W_{\rm M}\ge 10^{-254}\delta^{12}\lceil100+\log(2/\delta)\rceil^{-35}\) on the whole range \(0<\delta\le1/2\). Either construction may be used. The definitions in the question require no correction.

**Reading guide and inputs.** [BASE.md](BASE.md) is part of the proof. It also gives the full argument before the phase selection improvement. Here I cite its equations and sections with a B prefix. Sections B1–B2 contain the spectral background, sources opened and theorem numbers, scalar approximation, and polarization-complete separation. I reuse and reprove there the scalar realization, separation, elementary one-dimensional comparisons and labeling argument from the supplied `files/seed/attempt-B/NOTES.md`, specifically Lemma 1, Proposition 2, §§3.3 and 3.9. The large-transfer idea and the use of grids are also inspired by that attempt. Its final bounds and the scalar finite-gap lemma are not inputs. The separation has an earlier source in [user8485720's manuscript, paper/seed.tex](https://github.com/user8485720/maxwell-bethe-sommerfeld/blob/main/paper/seed.tex), as discussed in B1. Sections B4–B7 develop the multiscale argument used here. I use no further published spectral, probabilistic or wave propagation theorem. In particular the reductions to local phase dependence and the probability estimates are proved below.

All assertions in sections marked **proved** are so labeled, subject to any specific labels overriding them. The **numerical** checks are separate. All operators and intervals in the proof concern squared frequency.

### 1.1 Reading the one-dimensional problem [proved]

Use (B3) with functions \(\beta_i(x_i)\) which may now be different, each smooth, real, \(L\)-periodic and bounded by \(a\) in modulus. The proof in B2.2–B2.3 is unchanged. The scalar realization there uses the actual \(\delta\) and may use \(m=F(1-\delta^2/1000)/(1+3a)\) with the smaller \(a\) in (1). We work in the unscaled tensor and want to exclude all \(|\lambda-1|\le g\). Take \(\sigma=\pm1\) and use one-dimensional operators in two equivalent normalizations,
\[
 -\partial_x^2-\sigma\mu Q,\quad t=\mu e,\qquad
 -\mu^{-1}\partial_x^2-\sigma Q,\quad e ,
 \qquad s=\mu^{-1/2},\quad 0<\mu\le3 .
 \tag{4}
\]
We call \(t\) the axial energy. For each ordered Dirichlet or quasi-periodic level let \(f(\mu)\) be its \(e\)-value, \(\rho(\mu)=\mu f(\mu)\). We use (B7)–(B8). In particular \(\rho\) is \(a\)-Lipschitz, \(f\) is nonincreasing, and on a Dirichlet interval of length \(\ell\)
\[
 |\rho(\mu)-\rho^0|\le a\mu,\qquad \rho^0=(n\pi/\ell)^2,\quad n\ge1.
 \tag{5}
\]

In the nonexceptional case of (B5), interchange the outer axes if necessary, and rename them \(X,Y\), with \(C\) the middle axis. The letters also denote their positive couplings. Then
\[
 0<C<\lambda,\qquad X=\lambda+C,\quad Y=\lambda-C,\qquad
 (e_X,e_Y,e_C)=(u,1-u,1-2u),\quad -a\le u\le(1+a)/2 .
 \tag{6}
\]
Signs are \(+,+,\operatorname{sgn}\nu\), respectively. The original sign of \(\nu\) fixes the permutation. The \(e\)'s occur as quasi-periodic levels and the three \(t\)'s sum to \(\lambda\). Thus one of the axial energies is at least \(0.33\), with its coupling at least \(0.32\). The other two energies are at most \(0.68\). We will generally call the first axis the omitted axis because there will be **no label for its level index** in the probability argument.

In the exceptional case we have the two-term equations (B24). Their axial energies again sum to \(\lambda\), and their respective couplings are \((2\lambda,\lambda)\) or \((\lambda,\lambda)\), with the signs and assignments of (B24). We will also reduce (6) with a very small coupling to a two-term condition.

### 1.2 Plan [proved below]

A block means an interval with a real coefficient profile. A prefix is its initial part. All profiles are piecewise smooth before the final mollification. There are three sets of choices.

* A hierarchy of blocks will force large transfers, and will give short lists of Dirichlet levels approximating all lower axial energies. Sampling entire blocks is justified by (B13) and (B16)–(B17).
* Small independent constant offsets on subintervals, called chunks, will control how many low Dirichlet energies can crowd into a small interval.
* Carrier phases, independent between different gratings and between the three axes, will be the last parameters chosen. The first two properties must hold for **every** choice of these phases.

Sections 2–5 build these ingredients. Section 6 estimates the probability of a near hit on the omitted axis. Sections 7–8 count which events can depend on a particular phase and exclude all the events simultaneously.

The following numerical slack will be used throughout, with no unspecified smallness threshold,
\[
 h\ge10^6,\qquad h-1<\log(1/a)\le h,\qquad h^{10000}\le a^{-0.15}.
 \tag{7}
\]
The last follows at \(10^6\) and then by comparing derivatives. All constants in intermediate upper estimates are intentionally rounded up.

## 2. The base blocks [proved, with choices verified in §§3–5]

Use
\[
\begin{split}
 &B=\lceil a^{-2}h^{200}\rceil_2,\quad
 r=\lceil10^{11}h^4\rceil_2,\quad L_j=B r^j,\quad
 K=10^{12}h^5,\quad M=10^8 h,\quad N=\exp(100h),\\
 &S=\lceil h^{20}\rceil_2,\qquad s_*=a^{-2}h^{500},\qquad
 \mu_*=s_*^{-2},\qquad
 J=\min\{j:S r^j\ge s_*\},\qquad L=L_J,\qquad b=a h^{-60}.
\end{split}
 \tag{8}
\]
The subscript 2 means round up to a power of two. Then \(r\le h^6,\ K\le h^7,\ B\le a^{-2}h^{201},\ J\le h,\ s_*\le1024 L_{100}\) and \(L\le B r s_*\le a^{-4}h^{707}\le a^{-5}\). These follow by substitution using (7) and \(r\ge h^4\). All base blocks have length \(B\) and a fixed prefix of length \(B/2\). In the hierarchy each copy of a base block may acquire an additional offset \(c b\) with \(c\) an integer of magnitude at most 100. This offset is constant throughout that copy.

We describe the independent subintervals of the base block. Each chunk \(\ell\) has a constant \(o_\ell\) chosen uniformly from \([-b,b]\), independently between positions. The same choices are used at corresponding positions in every base block. Write the total background there as \(o_\ell+c b\). Each stack specified below occupies its own chunk. In a stack we add a core profile times a taper which equals one throughout the core, decays from one to zero in a specified length on each side and is flat at the ends. The widths include both tapers when calculating total length. We can take a nondecreasing step from zero to one on \([0,1]\) with derivatives of order \(i\le100h+2\) bounded by \((10^4 h)^i\) and constant near 0 and 1. For instance convolve the step at \(1/2\) with \(100h+5\) normalized centered boxes of width \(1/(400h)\), differentiating distinct boxes to bound derivatives by total variation. Scale or reflect for a taper.

### 2.1 Fixed part of the common prefix

Include two constant cores \(+a/2,-a/2\) of length \(2h^{45}/a\) each, with taper lengths \(1/a\). Then use a grid of \(\kappa^2\) in \([a h^{-41},0.30]\) with endpoints and equal mesh at most \(a h^{-46}\), taking the fewest subintervals. At each point include an inactive stack, a core of length \(2h^{45}/a\) with added profile \(10^{-8}a\cos(2\kappa x)\), \(x\) relative to its midpoint, and taper lengths \(1/a\). These stacks have no adjustable phase.

### 2.2 Active stacks

For real \(T\), put
\[
 D(T)=\max(a,|1-T|),\qquad w(T)=a\sqrt{D(T)} .
 \tag{9}
\]
On \([0.29,1+10a]\), starting at \(0.29\), advance by \(10^{-10}w(T)\) to form a grid, shortening the final step to include the right endpoint. Include two successive copies of the following ordered list, called sweeps. The copies have separate offsets and phase parameters. In each sweep, for each grid point \(T_\ell\) include one stack for each pair
\[
 m_\ell\in\{-2,-1,1,2\},\qquad c_\ell\in\{-100,\ldots,100\}.
\]
The ordering can be any fixed order. The index \(\ell\) specifies the sweep, point and pair. Write \(w_\ell=w(T_\ell)\). The stack has
\[
 \kappa_\ell^2=T_\ell+m_\ell(o_\ell+c_\ell b),\qquad
 Q_{\rm added}(x)=\frac{w_\ell}{16}\cos(2\kappa_\ell x+\phi_\ell)
 \quad\text{in the core},
 \tag{10}
\]
where \(x\) starts at zero at the core midpoint. The core has length \(2h^3/w_\ell\), with taper lengths \(1/w_\ell\). Neither length depends on \(o_\ell\). Each \(\phi_\ell\in[-0.01,0.01]\) will be used at all corresponding occurrences, within a single axis. In particular there will be no independent phases for successive copies of the period. We have \(0.535<\kappa_\ell<1.01\).

For use below, the number of active chunks is at most \(h^6/a\) and their total length is at most \(a^{-2}h^{20}\). On a full step of the grid, \(D\) changes by at most a fraction \(10^{-10}\sqrt a\). Thus the number and sum of reciprocal widths, before multiplicities, are bounded respectively by
\[
 2+2\cdot10^{10}\int_{0.29}^{1+10a}\frac{dT}{w(T)},\qquad
 2a^{-3/2}+2\cdot10^{10}\int_{0.29}^{1+10a}\frac{dT}{w(T)^2}.
\]
The integrals are at most \(4/a,\ 4h/a^2\) by direct integration. Multiplication by \(2\cdot4\cdot201\) and the lengths gives the claimed bounds.

### 2.3 Remaining chunks and the random tail

The stacks of §2.1 have total length at most \(a^{-2}h^{96}\) and fit, together with both sweeps, into the common prefix by (7). Place them consecutively with the two sweeps after the inactive stacks. The unused prefix and the whole tail of length \(B/2\) are partitioned separately into chunks of length \(a^{-1}h^{200}\) with possibly shorter last chunks. Including the stacks there are at most \(a^{-1}h^{48}\) chunks, each of length at most \(a^{-3/2}h^{202}\). These estimates follow from the counts above. In particular the total variation of the **offsets** (counting jumps between chunks) in any two adjacent base blocks is at most \(h^{-10}\).

In the tail we add independently switched pairs of layers of amplitude \(b\). Their placement is given in §4. They can straddle the chunk boundaries. They are smoothed at scale \(10^{-6}\) times the length of a half-pair, using the step described above. Concretely one can taper each half-pair plateau to zero over an interval of that length at each end, within the half-pair. All added profiles vanish near the endpoints of the intervals on which they are placed. All sums with the offsets, including the inherited ones in (8), obey \(|Q|\le a\).

## 3. Transfer estimates [proved]

Write \(V=(v,v')^{\mathsf T}\) in the original coordinate for \(-v''=(t+\sigma\mu Q)v\). In a chunk let
\(T'=t+\sigma\mu(o_\ell+c b)\).
The added profiles of §2, excluding these constants, enter multiplied by \(\sigma\mu\).

### 3.1 Strong reflection and midpoints

In a cosine core with carrier \(\kappa\) and amplitude \(A\), rescale length by setting \(y=\kappa x\). Its equation becomes
\[
 -v_{yy}=(1+\xi+\eta\cos(2y+\phi))v,\quad
 \eta=\sigma\mu A/\kappa^2,\quad \xi=(T'-\kappa^2)/\kappa^2.
\]
If \(0<|\eta|\le10^{-7}\), \(|\xi|\le10^{-5}|\eta|\), and \(|\phi|\le0.01\), a period starting at \(0\) has a real expanding multiplier of modulus at least \(\exp(|\eta|/2)\). In the coordinates \((v,v_y)\), both unit eigenvectors have both components of modulus at least \(0.6\), and their basis matrix has condition number at most 3.

Here is a direct check. Write \(J_0=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\), factor out \(\exp(yJ_0)\), and integrate the interaction
\(-(\xi+\eta\cos(2y+\phi))\exp(-yJ_0){\bf E}_{21}\exp(yJ_0)\) on \([0,\pi]\). If \(P\) is the period transfer, the result is
\[
 -P=I+\frac{\pi\xi}{2}J_0+
 \frac{\pi\eta}{4}
 \begin{pmatrix}-\sin\phi&-\cos\phi\\-\cos\phi&\sin\phi\end{pmatrix}
 +R,\qquad \|R\|\le10\eta^2
 \tag{11}
\]
by the exponential series majorant after the linear term. Thus \((-P-I)/\eta\) differs in norm by less than \(0.01\) from \(-(\pi/4)\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\). Each eigenvalue stays within \(0.01\) of the two-point spectrum by the inverse bound for a symmetric matrix, and the counts in the two disjoint disks remain one each by varying the error continuously from zero. Reality follows by conjugation. Projecting a unit eigenvector on the other unperturbed eigenspace gives a component of magnitude at most \(0.01/(\pi/2-0.01)\). These estimates give the assertions. The determinant is one.

For \(s\le S,\ \mu\le3,\ -0.01\le e\le1.1,\ t\le0.72\) there is a prefix subinterval with norm at least \(2N\) in the \((v,sv')\) coordinates, uniformly over phases and all offsets.
For \(e\le a/4\), use the constant core of the appropriate sign, where the exponential rate is at least \(\sqrt{\mu a/5}\). For \(e\ge a/4,\ t\le0.295\), one has \(t\ge a h^{-40}/16\). Take the nearest inactive grid point. Here
\[
 \frac{|T'-\kappa^2|}{10^{-8}a\mu}
 \le10^8(4 h^{-6}+101 h^{-60})<10^{-5},\qquad
 |\eta|<10^{-7}.
\]
A half core contains at least \(h^{45}\kappa/(2\pi a)\) full periods. Multiplying by \(|\eta|/2\) gives more than \(500h\), since \(\mu\ge h^{-40}/4,\ \kappa<1\).

We record the active version for repeated use. Suppose
\[
 0.29\le t\le1+10a,\quad 1/4\le\mu\le3,\qquad
 |\sigma\mu-m|\le 100 D(t),\quad m\in\{-2,-1,1,2\}.
 \tag{12}
\]
With the actual \(c\) of a base block, in each sweep choose a nearest nominal \(T_\ell\) with \(m_\ell=m,\ c_\ell=c\). Then
\[
 |T'-\kappa_\ell^2|\le 10^{-8}w_\ell .
 \tag{13}
\]
Indeed the grid error is at most \(2\cdot10^{-10}w_\ell\), and the remaining change is at most \(100 D(t)\cdot101 b\), with \(D(t)\le2D(T_\ell)\). Thus (11) applies, even with \(10^{-7}w_\ell\) on the right of (13). In this last assertion use \(\mu\ge1/4\) and \(A=w_\ell/16\), so \(16\cdot10^{-7}/\mu<10^{-5}\). A half core gives more than \(500h\) in the exponent by \(h^3/w_\ell\) for the length. This also completes the preceding prefix assertion since \(0.295\le t\le0.72\) there implies \(\mu>1/4\) and allows \(m=\sigma\).

We call an active core with the relaxed detuning \(10^{-7}w_\ell\) and the above \(\mu\)-range resonant. At its midpoint the following hold in physical coordinates.
* A solution on the entire core satisfies \(|V(0)|\le e^{-400h}\sup_{\rm core}|V|\).
* If \(v(0)=0\) and the solution is defined on only the left or only the right half core, the same bound holds with the supremum on that half.

Indeed at the symmetric points an integer number of periods away the two eigendirections gain reciprocal factors, exchanged on going backwards. For a solution on the full core, bound the expanding coefficient from the forward point and the contracting one from the backward point in that basis. For the half core, the Dirichlet line has projection coefficient in either expanding direction bounded below by \(0.6\) for a unit input in the scaled coordinates, by the determinant formula and the first component bounds. The change of units costs at most two in either direction for active stacks.

### 3.2 Removing the carrier phase away from resonance

This step is needed even at very small \(t\), where a plane-wave change of basis can be singular. In an active stack write
\[
 A_0=\begin{pmatrix}0&1\\-T'&0\end{pmatrix},\qquad
 F=-\sigma\mu (w_\ell/16) q(x)\cos\theta\,{\bf E}_{21},\qquad
 \theta=2\kappa_\ell x+\phi_\ell ,
\]
where \(q\) is the envelope including the tapers. Suppose
\[
 -0.1\le T'\le1.04,\qquad |T'-\kappa_\ell^2|\ge h^{12} w_\ell .
 \tag{14}
\]
There is a real change \(V=G(x,\theta)Y\), \(G=I\) near the stack ends, with \(\|G^{\pm1}\|\le2\). The transformed generator is independent of \(\phi_\ell\) up to an error of norm at most \(a^{2000}\), also after one \(\phi_\ell\)-derivative of the error. The precise meaning is
\[
 Y'=(A_0+D(x)+E(x,\theta))Y,\qquad
 \|E\|+\|\partial_\theta E\|\le a^{2000}.
 \tag{15}
\]
Here \(D\) is independent of the phase. We give the estimates, including a variant used for high-energy transmission.

For matrix trigonometric polynomials \(Z=\sum Z_j(x)e^{ij\theta}\) use the submultiplicative norm
\[
 |Z|_m=\sum_{l=0}^m\frac{\Lambda^{-l}}{l!}
   \sum_j\sup_x\|Z_j^{(l)}(x)\| .
 \tag{16}
\]
The derivatives here hold \(\theta\) fixed, and \(|\partial_x Z|_{m-1}\le m\Lambda |Z|_m\). Use \(n=100h,\ \Lambda=h^3 w_\ell\), so \(|F|_{n+1}\le 10 w_\ell\) by the taper estimates. Take \(\Pi\) to be the constant Fourier term and write \(\mathcal L=2\kappa_\ell\partial_\theta-[A_0,\,\cdot\,]\). On the complementary modes
\[
 \|\mathcal L^{-1}\|\le10^4/(h^{12}w_\ell).
\]
For a direct verification, \(P=[A_0,\cdot]\) satisfies \(P^3=-4T' P\) since \(A_0^2=-T'I\). For \(z=2ij\kappa_\ell\) the inverse is \(z^{-1}(I+(zP+P^2)/(z^2+4T'))\). Use \(\|P\|\le2.1\), (14) and \(|j|\ge2\Rightarrow j^2\kappa_\ell^2\ge4(0.535)^2>1.14\).

Start at \(U_0=0\), and for \(i\ge0\) set
\[
 D_i=\Pi(F+F U_i),\qquad
 U_{i+1}=\mathcal L^{-1}
 \big((I-\Pi)(F+F U_i)-U_iD_i-\partial_x U_i\big).
 \tag{17}
\]
These are finite polynomials, the degree of \(U_i\) at most \(i\), and they vanish near the endpoints for \(i\ge1\). The iteration is real in the original coordinates. With \(m=n+1-i\), on the ball \(|U|_m\le1\) the right side is Lipschitz from norm \(m\) to \(m-1\) with constant at most
\[
 \frac{10^4(100 w_\ell+(100h+1)\Lambda)}{h^{12}w_\ell}\le h^{-6}.
 \tag{18}
\]
Its value at zero has norm at most \(10^5 h^{-12}\). Consequently \(|U_i|_{n+1-i}\le2\cdot10^5 h^{-12}\) and successive differences after the first decrease by the factor in (18) with one derivative spent each time. Take \(G=I+U_n,\ D=D_n\). In the equation for \(G\), the remaining defect
\[
 (A_0+F)G-(\partial_x+2\kappa_\ell\partial_\theta)G-G(A_0+D)
 \tag{19}
\]
is the difference of the right hand sides **before** inversion in (17) at \(U_n,U_{n-1}\). It has norm at most
\((100w_\ell+(100h+1)\Lambda)h^{-6(n-1)}\). One \(\theta\) derivative costs at most \(n+1\) in (16). Multiplication by \(G^{-1}\), whose derivative has norm at most \(4n\), gives (15) by (7).

There are two consequences.

1. At fixed \(\mu\) a Dirichlet axial eigenvalue \(t\) has derivative in \(\phi_\ell\) of modulus at most \(a^{1500}\) if all occurrences affected by this phase satisfy (14) and are included as **whole** stacks. This holds with any finite number of occurrences. Indeed writing \(A=A_0+F,\ Z=\partial_\phi G\,G^{-1}\), (15) gives
\[
 \partial_\phi A=Z'+[Z,A]+G(\partial_\phi E)G^{-1}.
\]
The integral of \(V^{\mathsf T}J_0(Z'+[Z,A])V\) is a boundary difference of \(V^{\mathsf T}J_0 Z V\), since \(A^{\mathsf T}J_0+J_0A=0\). It vanishes. For a real Dirichlet eigenfunction normalized in \(L^2\), \(\int |V|^2\le 1+t+3a\le3\) in the range considered. Thus
\[
 \partial_{\phi_\ell}t=-\sigma\mu\int \partial_{\phi_\ell}Q\,v^2
 \tag{20}
\]
has the stated bound by summing on disjoint supports. The formula follows by differentiating the Dirichlet equation and integrating by parts. For completeness, the solution with left data \((0,1)\) depends analytically on the parameters by iteration of the integral equation on a finite interval. At a Dirichlet root its right value has nonzero \(t\)-derivative, by the Wronskian identity with integral \(\int v^2\) and nonzero right derivative \(v'\). The implicit function argument applies to the ordered eigenvalue, which is simple by uniqueness for the initial value problem.
2. For a segment containing complete active stacks, one may compare two choices of phases at fixed parameters obeying (14). Inside each such stack a solution for the first choice, multiplied by \(G_{\rm second}G_{\rm first}^{-1}\), satisfies the second equation with a generator error bounded by \(10a^{2000}\) in physical derivative coordinates. The multiplier equals the identity at the stack ends, and can be left as the identity elsewhere. This follows directly from (15). It remains valid if we use the first and last points of the segment inside fixed, unaltered portions.

### 3.3 Propagation at high axial energy

Throughout this subsection \(0.32\le t\le1.02,\ 0<\mu\le3\). Call an active stack *near* at these parameters if
\[
 |T'-\kappa_\ell^2|< h^{12} w_\ell .
 \tag{21}
\]
Let \(\mathcal E=|v'|^2+t|v|^2\), using the same \(t\) across chunk boundaries. On an interval of at most two consecutive base blocks the following estimates hold.

* In going from one near stack to the next, the ratio of the larger to the smaller endpoint \(\mathcal E\) is bounded. More precisely the **product** of these ratios over all the intervening stretches is at most 2. On each such stretch every interior \(\mathcal E\) is at most 10 times the left value. Here a stretch starts at the end of the taper of a near stack and ends at the start of the next near stack.
* In any active stack, or either half, \(\sup|V|\) is at most \(h^6\) times the larger of its two endpoint norms, with the endpoints of that portion used.

Here are details. In each chunk put \(k=\sqrt{T'}\), so \(0.56<k<1.02\). In the coordinates obtained by taking a unitary pair of conjugate traveling components of \((kv,v')\), the constant generator is \(\operatorname{diag}(ik,-ik)\). For example take \((kv-iv',kv+iv')/\sqrt2\). The added generator from a scalar profile of size \(A\) has norm at most \(3A/k\). Use (16)–(19) now with \(\Pi\) projection onto the diagonal, keeping **all** its harmonics. Both the diagonal and off-diagonal projections have norm at most one. The iteration has the same form since \(U_iD_i\) is off-diagonal. It preserves the reality condition that the components for real vectors are complex conjugates. Thus \(D_i\) is diagonal with conjugate entries. In the absence of the defect, its transfer is a scalar times a unitary. The inverse in (17) now divides by \(2i(j\kappa\pm k)\) on the off-diagonal.

For active stacks satisfying (14), the same bounds (16)–(19) hold. Indeed \(|k-\kappa|\ge h^{12}w_\ell/(k+\kappa)\) and the second harmonic and higher stay separated. At both ends \(G=I\). On the parts of the tail lying in one chunk the smoothed pairs will have half-length at least \(S/65536\) (§4). The derivatives of their added profile through order \(100h+2\) are bounded by \(b(10^{10} h\cdot65536/S)^l\) at order \(l\). Take just the zero harmonic, \(\Lambda=h^{-10}\), \(|F|_{100h+1}\le10b\). With the inverse bounded by 1, the Lipschitz bound in (18) becomes \(100b+(100h+1)h^{-10}\le h^{-6}\). The defect in the transformed generator is at most \(a^{2000}\), and \(G-I\) is bounded by \(20b\) even if a chunk ends in the middle of a switched site. The constant cores and their tapers in §2.1 are treated identically with \(b\) in these estimates replaced by \(a\) and \(\Lambda=h^3 a\). Their endpoint changes of basis are identity.

With the diagonal projection the degrees in (17) can grow faster than \(i\). All the estimates here use the sum over harmonics in (16) directly, without a phase derivative. The degree estimate used for (15) concerns the constant-mode projection in §3.2 only.

For the inactive cosine stacks the first off-diagonal inverse needed has norm at most 100, because \(\kappa\le\sqrt{0.30}\), \(k>0.56\). Use \(\Lambda=h^3 a,\ |F|_3\le10a\). One step gives \(|U_1|_2\le10^3 a\). The defect (19) with \(G=I+U_1,\ D=D_1\) is
\[
 R_1^0-U_1\Pi(FU_1),\qquad
 R_1^0=(I-\Pi)(FU_1)-U_1\Pi F-\partial_x U_1 .
\]
Its norm 1 in (16) is at most \(h^5 a^2\), since \(|R_1^0|_1\le(2\cdot10^4+2\cdot10^3 h^3)a^2\) and the last cubic product has norm at most \(10^7 a^3\).
If \(|2\kappa-k|\ge\sqrt a\), take a truncated second step \(U_2=U_1+\mathcal L^{-1}R_1^0\). Only harmonics of order at most two occur in \(R_1^0\), and the inverse on them has norm at most \(a^{-1/2}\). The cubic term, which may contain a resonant third harmonic, stays in the error. With \(G=I+U_2,\ D=\Pi(F+FU_2)\) we have
\[
 |U_2-U_1|_1\le h^5 a^{3/2},\qquad
 \|(19)\|\le h^{12}a^{5/2}.
\]
The latter follows from \(10^7a^3+(100a+\Lambda)|U_2-U_1|_1\) by the uninverted difference estimate of (18). For \(|2\kappa-k|<\sqrt a\) use just the first step. The possible \(\kappa^2\)'s are within \(3\sqrt a\) of \(t/4\), even accounting for the offsets. There are at most \(h^{47}a^{-1/2}\) of them per base block, thus total length at most \(a^{-3/2}h^{94}\) on the two blocks. All these changes of basis are identity at the stack ends.

For precision about multiplying the estimates, a diagonal generator with equal real parts plus a defect of norm \(d(x)\) gives transfer condition number at most \(\exp(2\int d)\) by the two differential norm bounds. In the original traveling coordinates the transfer has determinant one, so its largest norm and that of its inverse are the square root of its condition number. The summed integrals of the transformed defects just bounded, allowing a factor two for \(G^{-1}\), are at most
\[
 4B(a^{2000}+h^{12}a^{5/2})+2 h^{99}a^{1/2}<h^{-10}.
\]
The log condition number of each endpoint change on the tails is at most \(100b\), with at most \(4a^{-1}h^{48}\) such endpoints. Switching between the norms \((|v'|^2+k^2|v|^2)^{1/2}\) and \(\mathcal E^{1/2}\) at each chunk boundary or end of a stretch costs at most \(10^4 b\) in logarithm per switch, with at most \(10a^{-1}h^{48}\) switches. This proves the product claim by (7), and taking an interior endpoint involves at most one additional change \(G^{\pm1}\) of norm at most 2. This gives the stated interior bound as well.

It remains to check interior growth for an arbitrary active core. A period transfer \(P\) in real \((kv,v')\) coordinates differs from a rotation by \(d\le 10w_\ell\) by variation of constants over length \(\pi/\kappa\), and a partial period costs at most 2. Write \(z=\operatorname{tr}P/2\). If \(|z|\le1\), then
\(\|P-zI\|\le\sqrt{1-z^2}+2d\). Indeed its traceless symmetric part has norm at most \(d\), and the squared magnitude of the skew coefficient equals \(1-z^2\) plus the squared norm of that symmetric part, by determinant one. Using \(z=\cos\theta\), Cayley–Hamilton gives
\(P^m=\cos(m\theta)I+(\sin(m\theta)/\sin\theta)(P-zI)\). Hence \(\|P^m\|\le2+2md\), including the limits at \(\pm1\). For \(|z|>1\) the vectors \(P^m V_0\), multiplied by \((-1)^m\) if necessary, interpolate between the first and last vectors of the same sequence with two nonnegative coefficients each at most one. This follows by solving the second-order recurrence, whose coefficients of interpolation on \(0\le m\le n\) are \(\sinh((n-m)\gamma)/\sinh(n\gamma)\) and \(\sinh(m\gamma)/\sinh(n\gamma)\), \(\cosh\gamma=|z|\). There are at most \(2h^3/w_\ell\) periods. Each of the two taper transfers and their inverses, also on subintervals, has norm at most \(\exp(3/(16 k))<2\) in these coordinates. Including partial periods and the change of units gives the claimed factor \(h^6\).

## 4. Lists valid for all phases [proved]

We give the modifications to the hierarchy of B6, with the same \(K,M,r,p,\alpha,N\) as functions of \(h\), and the new lengths and cutoff (8). At this stage set all phases to zero. Conditional on arbitrary fixed chunk offsets, the samples of the base tails can be taken independent of the offsets. Their probability of giving the required base list will be greater than \(1-1/10\). Higher lists will be chosen only after fixing the base.

On the grid construction of B6.1, use \(s^{-1}\in[1/s_*,1/S]\), \(-1\le e\le3/2\), mesh \(\exp(-250h)\). Extend energies at level \(j\) by \(c b\) with integers \(|c|\le (100-j)_+\). The grid including signs has size at most \(\exp(501h)\). We require

* dispersion \(\mathcal D(v_j,p)\) of the uniform list of \(K\) transfers for \(s\le1024 L_j\), with
\[
 p=10^{-4}/h^2,\qquad v_j=h^{-135}(1-2/h)^j\, a^2 L_j/(h s),
 \tag{22}
\]
* at \(j\ge1\), transfer norm at least \(4N\) over some group of **whole children** in the common prefix when \(s\le S r^j\).

The prefix requirement at \(j=0\) is replaced by §3.1, directly on the continuum where needed.

For \(j\ge1\) take \(R_j=\lfloor r/h\rfloor\) independent children from the preceding list in the prefix. Use \(M\) groups of \(n=\lfloor R_j/M\rfloor\ge250h^2\) consecutive children there. Since \(Sr\le1024 B\), child dispersion applies at every required grid point. For (B13) with \(q=10^{-4}\),
\[
 T=n v_{j-1}\ \ge\
 h^{-135}\cdot\frac{a^2 B}{40h^2 M S}\ \ge\ 10^{18}h^2 .
\]
Use \(n\ge r/(4hM)\) and \((1-2/h)^h>1/10\). The log transfer target \(2\log(4N)\) is smaller than \(\sqrt{T/4}\). As in B6.2 the failure probability is at most \(\exp(-5000h)\) per point, allowing us to fix the prefix.

The tail at level zero starts with just the offsets. At \(j>0\) start with \(r-R_j\) independent uniform children. For new scales at \(0\le j\le100\) include binary site groups as in B6.3. More precisely, set \(P=0\) at level zero and \(P=L_{j-1}\) otherwise. Use powers of two \(d\) from \(S\) at level zero, or \(1024P\) otherwise, through \(1024L_j\). Each group contains \(1+\lfloor L_j/(h d)\rfloor\) independent sites of half-length \(w'=d/32768\) rounded up to a multiple of \(P\) if \(P>0\). There are at most \(10h\) bins as \(\log B\le3h\) and \(\log r\le h\). The length computation in B6.3 applies. These sites lie entirely within the tail. At level zero smooth the on-profile as specified in §2.3. In particular \(w'\ge S/65536\). At positive levels the site contributions are exact constants on whole children. After level 100 all \(s\)'s are in the inherited range. Every block in the resulting line is a listed profile plus a constant \(cb,\ |c|\le (100-j)_+\), in its level \(j\) tiling.

The site calculation B5 applies for \(d\le s<2d\) with \(2^{-16}\le w'/s\le1/200\). The smoothed switch at level zero changes the linearized integral \(F_0\) there by at most \(4\cdot10^{-6}\cdot 9\), by its changed support in the scaled coordinate and \(\|D(y)^{\pm1}\|\le3\) on \(0\le y\le2\). The error bound for replacing the exact integrand by the linearized one is unchanged. Thus (B18) holds, now with \(b=a h^{-60}\). We have site dispersion at \(h^{-130}a^2\), by \(2^{-64} b^2/8\ge h^{-130}a^2\). This is uniform in the realized background, even when the background has jumps.

For explicitness, with \(n_d\) sites in a new group, \(v_j\le h^{-135} n_d a^2\). Condition on the initial tail and the other sites. For \(n_d\ge128\) apply (B13) with \(q=p,\ v=2v_j/n_d\). Otherwise condition on all but one site and use (B18). The resulting lower bound for the expectation with cap \(v_j/p\) is at least \((1+1/(4h))v_j\). For the inherited scales condition on the site choices instead. There are \(r-R_j\) independent child choices at shifted grid energies. By (B13) with \(v=v_{j-1},\ q=p\), the margin is the same, since \((1-50\sqrt p)(1-1/h)\ge(1+1/(4h))(1-2/h)\) and \(v_j\ge(r-R_j)v_{j-1}/2\). This proves the pre-sampling estimate for the same law on both ranges. Apply (B16)–(B17) and the grid union bound. In particular at the base level the conditional failure probability for \(K\) independently sampled tails is at most \(\exp(-499h)\). At all higher levels we can fix the desired lists successively.

### 4.1 The continuum including arbitrary carrier phases

Extend any final word periodically. For the lower axial energy calculation we need, for either sign,
\[
 \mu_*\le\mu\le3,\qquad -0.01\le e\le1.1,\qquad t=\mu e\le0.72 .
\]
Take the least \(j\ge0\) with \(s\le S r^j\). At \(j=0\) use §3.1. At \(j\ge1\), \(s>S\); use the grid as in B6.4, rounding \(1/s\) upwards. There is a group of whole children in each corresponding prefix with grid norm at least \(4N\). For the actual parameters and arbitrary phases the norm from the group start must reach \(N\) somewhere in the group.

To check the last statement, suppose the actual transfers from that start all have norm less than \(N\) in the coordinates \((v,sv')\). Compare with the chosen grid parameters but still with the actual phases, using the numerical two-by-two transfer coordinates of (B6) for each respective \(s\). As in B6.4 the generator error is at most \(6e^{-250h}\). Thus all these grid transfers have norm at most \(2N\), by \(6N^2 L e^{-250h}<1/10\). At these grid parameters (14) holds inside every active stack since \(s\ge S\), including the shifted energies. Apply consequence 2 of §3.2 to the **zero-phase** solutions to transform them into solutions of the actual-phase grid equation with a generator error at most \(10s_*a^{2000}\) in the scaled coordinates, using \(s\le s_*\). This new comparison has unchanged endpoint transfers because both ends are child boundaries. The same variation-of-constants estimate with \(2N\) gives an endpoint norm at most
\(2N\exp(40N^2 L s_*a^{2000})<4N\), a contradiction. In this argument the constant inherited by the whole block can equally be included in its coefficient or in its shifted grid energy, with the sign as in (4).

### 4.2 What the list gives

Put \(\tau=10^4/N\). At a fixed choice of phases denote the resulting piecewise smooth periodic coefficient on one axis by \(Q\). For any smooth periodic \(\beta\) with \(\|\beta-Q\|_{L^2(0,L)}\le1/N,\ |\beta|\le a\), we have the following facts.

* A quasi-periodic level with \(-a\le e\le1+2a,\ \mu_*\le\mu\le3,\ t\le0.71\) for \(\beta\) has \(e\) within \(\tau\) of a Dirichlet function \(f(\mu)\) of \(Q\). This follows exactly from the four-strip construction in B7, using §4.1 above. The one extra prefix and the main block carry their own offsets. All intervals are fixed in advance, independent of the phases. Each affected active stack in such an interval is a whole stack.
* A label consists of \(j\), one block type and two offsets (at most \(201^2 K\) choices at that level), and the Dirichlet index \(n\). Include all indices \(1\le n\le 4B\) at level zero, and \(1\le n\le 2Br/S\) otherwise. These suffice by \(n\le2 L_j/s\) in B7 and the minimal choice of \(j\). When using the label, require \(s\le S\) at level zero and \(S r^{j-1}\le s\le S r^j\) at \(j>0\). In particular \(L_j\le r B s\) at positive levels. The total number per axis and sign is at most
\[
 H=a^{-2}h^{220}.
 \tag{23}
\]
Indeed \(201^2 K\le h^8,\ J\le h\), and \(2r/S<1\). We call the labels at level zero short. The short intervals have lengths between \(B\) and \(2B\). Their \(\rho^0\)'s are those of (5).
* At any axial energy of interest including the high one, before any cutting, the mollification changes the assertion of a quasi-periodic level for \(\beta\) to a quasi-periodic level for \(Q\) within \(3/N\) in \(e\), by the last paragraph of B7. We can always perform this mollification after choosing the phases. We allow three different sets of phases on the three axes, keeping the same fixed block arrangements.

## 5. Fixing the offsets [proved]

We now establish the two extra properties of the base blocks used below. The variable \(c\) in this section always ranges over the 201 possible inherited integer shifts, and \(m\) over the four signed integers in §2.2.

**Offset properties.** There is a simultaneous choice of the chunk offsets and the base list of §4 such that the following hold.

(i) For any fixed \(c,m\), put
\[
 Z_\ell(m,c)=\kappa_\ell^2-m(o_\ell+c b).
\]
At any \(z\in[0.25,1.03]\) there are at most \(h^{35}\) active positions with
\[
 |Z_\ell(m,c)-z|\le h^{18} w_\ell .
 \tag{24}
\]

(ii) At \(\mu=1,2\), for either sign, write \(\bar\rho\) for the short-label axial energies when all carrier phases are zero. For \(-100a\le y\le1\) and \(d_y=\max(a,|y|)\), the number, with multiplicities of labels, satisfying
\[
 |\bar\rho-y|\le h^{21}a\sqrt{d_y}
 \quad\text{is at most}\quad a^{-1}h^{330}.
 \tag{25}
\]
These two properties only involve the base level.

We give the details of the estimates. In both proofs one can restrict the center to a mesh of spacing at most \(a^3\) including endpoints, enlarging the powers 18 and 21 in the windows to 19 and 22 on the mesh. Indeed the smallest \(w_\ell\) is \(a^{3/2}\), and \(d_y\) changes by a factor at most \(1+a^2\) on moving to the mesh. Each grid has at most \(e^{4h}\) points. For independent \(0\le X_i\le U\), the elementary inequality \(\exp(x)\le1+2x\) for \(0\le x\le1\) gives
\[
 \mathbb P\{\textstyle\sum X_i\ge R\}
 \le \exp\big((2\sum\mathbb E X_i-R)/U\big).
 \tag{26}
\]

For (i) fix a mesh point and a family, meaning one sweep and one pair \(m_\ell,c_\ell\). We have
\(Z_\ell=T_\ell+(m_\ell-m)o_\ell+(m_\ell c_\ell-mc)b\). All candidate grid points have \(w_\ell\) between \(w(z)/2\) and \(2w(z)\), by (9) and \(|T_\ell-z|\le h^{19} w_\ell+404b\) which is at most \(D(T_\ell)/10\) by (7). If \(m_\ell=m\), the shift is fixed within the family, so the grid spacing bounds the number by \(10^{12}h^{19}\). Otherwise, for a window enlarged to \(2h^{19} w(z)\) the number of candidates is at most \(10^{12}(h^{19}+b/w(z))\), and each has probability at most \(\min(1,2h^{19}w(z)/b)\). Here one may add one candidate for a shortened grid step, absorbed in \(10^{12}\). The mean total is at most \(h^{26}\) over all families. The indicators are independent by the separate offsets. By (26) and the grid union bound, (i) has failure probability less than \(1/10\).

For (ii), condition first on **any** \(K\) choices of the switched pairs in the base tails, without conditioning on their eventual transfer properties. Each chunk in the common prefix, or in a given tail, has then a fixed extra potential apart from its offset and, in active stacks, the frequency adjustment in (10). First count individual chunks with Dirichlet ends. An active oscillatory term can be deleted at the price of enlarging the window from \(h^{22}a\sqrt{d_y}\) to \(h^{23}a\sqrt{d_y}\). To verify this, the primitive of that term starting at one end has modulus at most \(a\), by one integration by parts using \(\kappa_\ell>0.535\) and total variation 2 of the taper. Its contribution to the form for a unit vector is at most \(4a\|v'\|_2\) by parts and \(\mu\le2\). On a span of eigenfunctions through a level in the indicated window, the kinetic norm on unit vectors is at most \(3\sqrt{d_y}\), by the energy bound, (7) and \(\mu\le2\). First apply min–max on that span, then use the obtained upper bound for the corresponding level of the deleted operator and compare back on its lower spectral span. Even allowing \(5\sqrt{d_y}\) for the latter kinetic norm gives an absolute shift at most \(20a\sqrt{d_y}\). This also shows why the dependence of the active carrier frequency on its own offset causes no circularity.

After that deletion, on every chunk the eigenvalues move exactly by \(-\sigma\mu o_\ell\) with the independent offset. Include a fixed inherited \(c b\) in the nonrandom part. For a chunk of length \(l\) the number that can enter the enlarged window is at most
\[
 h^{25}(1+l a/\sqrt{d_y}).
 \tag{27}
\]
Indeed by free Dirichlet comparison all possible indices have \((n\pi/l)^2\) within \(R=2h^{23}a\sqrt{d_y}+4a\) of \(y\). For \(y\ge a\), the length on taking nonnegative square roots is at most \(2R/\sqrt y\) (also when the lower end is negative). For \(|y|\le100a\) use \(\sqrt{100a+R}\le 40 R/\sqrt{d_y}\). These estimates imply (27). Each possible index has probability at most \(h^{84}\sqrt{d_y}\) of hitting, by the uniform offset and \(b=a h^{-60}\), with the bound allowed to exceed one.

Take a prefix or any one tail separately, so each position has its independent offset. As \(l\le a^{-3/2}h^{202}\), the summands counting hits are bounded by \(U=a^{-1}h^{228}\). Their total mean is at most
\[
 h^{109}(a^{-1} h^{48}+ B a)\le a^{-1}h^{311}.
\]
By (26), with failure probability less than \(\exp(-h^{80})\) the sum is at most \(a^{-1} h^{315}\). This works simultaneously for the grid, both signs and couplings, all shifts and all the sampled tails with failure probability less than \(1/10\).

Finally, on the interval for a short label, insert Dirichlet cuts at the chunk boundaries. Each cut imposes one linear constraint on the form domain. By min–max the count below any endpoint changes by at most the number of cuts, also with a non-strict endpoint. Thus for a window, the count before cutting is at most the sum after cutting plus twice the number of cuts. The interval uses one prefix, a tail and another prefix. We count the two prefixes separately even when identical. Multiply by at most \(201^2 K\) interval types. The above bounds imply (25). The two probability estimates for (i),(ii) and the conditional base sampling estimate of §4 give a simultaneous choice by a union bound, because the initial tail switches and offsets were sampled independently. Now fix the remaining levels as in §4. The whole structure except for the phases has been fixed.

## 6. Moving a high axial level [proved]

Give all active positions independent phases uniform on \([-0.01,0.01]\), independently also between axes. This is the only randomness in the rest of the proof. We need a probability estimate for a single axis, uniform in the target and in all the distant phases.

Fix parameters
\[
 0.329\le t_0\le1+10a,\qquad 0.30\le\mu_0\le2.5,\qquad
 |\sigma\mu_0-m|\le100D(t_0)
 \tag{28}
\]
with one of the four signed integers \(m\). In each sweep in each base block use the resonant midpoint selected by (13) at \((t_0,\mu_0)\), fixing ties by position. These choices depend only on the sweep and on the inherited offset, once the parameters are fixed. They obey the relaxed criterion \(10^{-7}w_\ell\) throughout
\[
 |t-t_0|+|\mu-\mu_0|\le a^3 .
 \tag{29}
\]
Successive cuts bound intervals of length at most \(2B\), of at most \(2\cdot201^2 K\) different profiles. Indeed a cut in the first sweep is followed by one in the second, and one in the second by one in the first sweep of the next block. In the latter case the next cut is still in its common prefix. A given active phase appears **at most once** in such an interval, also when the cuts were made at different carrier indices. This is the reason for using two sweeps.

For the nearby phases take the set of positions with
\[
 |Z_\ell(m,c)-t_0|\le h^{14}w_\ell
 \quad\text{for some } |c|\le100 .
 \tag{30}
\]
Its size is at most \(h^{37}\) by (24). It contains the chosen cuts and all near stacks in (21) for any admissible occurrence and throughout (29). Indeed for a near stack \(|T_\ell-t_0|\le h^{12}w_\ell+1000b+2a^3\), so \(D(T_\ell)\) is within a factor two of \(D(t_0)\). Replacing \(\sigma\mu\) by \(m\) on its offset costs at most \((100D(t_0)+a^3)101b\), which is less than \(w_\ell\) by (7),(9). The same estimates apply to the cut positions.

**Probability estimate.** For \(0<\epsilon\le a^3/2\), the probability that **any** of the intervals between successive cuts has a Dirichlet axial eigenvalue at \(\mu_0\) within \(\epsilon\) of \(t_0\) is at most
\[
 B h^{140}\epsilon .
 \tag{31}
\]
This bound holds when all phases outside (30) have arbitrary fixed values.

### 6.1 Some nearby phase has large derivative

Fix such an eigenvalue \(t\) and a real normalized Dirichlet eigenfunction \(v\). Mark the near stacks in the interval, including the two end portions. Their number is at most \(h^{37}\). Put \(U\) equal to the maximum of \(\mathcal E=|v'|^2+t|v|^2\) over their endpoints, including the two cuts. By §3.3, every \(|V|\) is bounded by \(2h^6\sqrt U\). In particular \(U\ge(8B h^{12})^{-1}\). At the two cuts \(\mathcal E\le U/10\) by the half-core estimate of §3.1 and the last bound. In traversing the interval from the first cut, the product of all possible inflation factors on intervening stretches is at most 2 by §3.3. Therefore some marked portion has endpoint energy difference of modulus at least \(U/(4h^{37})\). Otherwise even after adding all these differences and multiplying by two we could not reach \(U\).

On that portion \([\alpha,\beta]\) write \(A=w_\ell/16\) and \(q\) for the taper. The exact identity
\[
 (v'^2+(t+\sigma\mu_0 Q)v^2)'=\sigma\mu_0 Q' v^2,\qquad
 Q'=2\kappa_\ell \partial_{\phi_\ell}Q + A q'(x)\cos(2\kappa_\ell x+\phi_\ell)
 \tag{32}
\]
uses the one-sided values within the chunk. The integral of the last term including \(\sigma\mu_0 v^2\), and the changes in replacing the two endpoint energies by \(\mathcal E\), cost at most \(100a h^{12} U\) in total, because \(\int |q'|\le2\). This is less than \(U/(8h^{37})\). By (20) and the single occurrence of this phase on the interval, we have proved
\[
 |\partial_{\phi_\ell}t|\ \ge\ (B h^{70})^{-1}
 \tag{33}
\]
for at least one phase in (30). This estimate allows for small transmission as well as strong reflection in the other stacks.

### 6.2 Counting crossings without a bound on the number of intervening levels

Fix an interval profile and one position \(\ell\) from (30) which occurs there, and condition on all other phases. At a fixed real energy \(t\) in the window, propagate from each Dirichlet end up to the respective side of the \(\ell\)-th portion. Normalize these two real data to Euclidean unit vectors \(U_L,U_R\). They do not depend on \(\phi_\ell\), since this phase occurs only once. If \(P(\phi)\) is transfer across the portion, form
\[
 F(\phi)=\det(P(\phi)U_L,U_R).
\]
The Dirichlet roots are \(F=0\). On complex \(|\phi|\le2\), \(F\) is analytic with \(|F|\le\exp(h^4)\). Indeed in \((kv,v')\) coordinates the free flow in the portion at \(k=\sqrt{T'}\) is a rotation and the perturbation has norm at most \(3 w_\ell\cosh(2)/(16 k)\) on length at most \((2h^3+2)/w_\ell\). The exterior data are normalized at the portion, so even a much larger norm elsewhere has no effect on this bound.

At a root with (33), differentiating the transfer with fixed data and using the Wronskian gives
\[
 |F'(\phi)|=\frac{|\partial_{\phi_\ell} t|}{|V(\alpha)|\,|V(\beta)|}
 \ \ge\ (B h^{71})^{-1}.
 \tag{34}
\]
Indeed apply the identity for \(V^{\mathsf T}J_0\partial_\phi V\) with fixed incoming data, whose derivative in \(x\) is \(-\sigma\mu_0(\partial_\phi Q)v^2\). The integral agrees with (20) after rescaling to norm one, and outgoing unit data cost the second endpoint factor. For the inequality, the normalized eigenfunction on the entire interval has \(\|v'\|_2^2\le2,\ \|v''\|_2\le2\). Its length is at least one. The bound \(\sup |f|^2\le\|f\|_2^2+2\|f\|_2\|f'\|_2\) there for \(f=v,v'\) gives \(|V|\le4\).

There are at most \(h^6\) such crossings at each \(t\), across **all indices**. If \(n\) distinct roots include a root \(p_0\) with (34), then
\[
 |F'(p_0)|\le (0.02)^{n-1}\sup_{[-.01,.01]} |F^{(n)}|/n!
 \le (0.02)^{n-1}\exp(h^4).
\]
For the first bound subtract a multiple of the product of the \(n\) linear factors so the difference has a double zero at \(p_0\), and apply Rolle's theorem \(n\) times. The second follows by integrating on the complex circle of radius one around each real point (or the Cauchy coefficient bound). This contradicts (34) for \(n\ge h^6\). An identically zero determinant contributes no crossing with (34).

Integrate in \(t\) over the window. The sum over indices of lengths of the sets of phases where the level is in the window and (33) holds is at most \(2\epsilon B h^{70}h^6\), by ordinary change of variable on intervals of nonvanishing derivative, then summation. There are finitely many possible indices by (5). This estimate survives averaging over the other phases. Divide by 0.02 and sum over (30) and the \(2\cdot201^2 K\) interval profiles to obtain (31).

### 6.3 Using the intervals

We give explicitly the link to an arbitrary quasi-periodic solution, including when phase data outside (30) are unknown.

* If \(Q\) has a quasi-periodic solution at \((t,\mu)\) satisfying (29), one of the intervals between the fixed cuts has a Dirichlet eigenvalue at \(\mu\) within \(e^{-300h}\) of \(t\). Normalize \(\sup|V|=1\); both data at every cut have norm at most \(e^{-400h}\) by §3.1. Take an interval containing a maximum and cut to zero on its first and last unit strips using the cubic of B7. The maximum is outside them by the bounded local growth (at most \(\exp(2)\) over length one). The residual in \(L^2\) is less than \(200e^{-400h}\). The norm is at least \(1/20\) by the calculation of B7. Expand in Dirichlet eigenfunctions.
* Moving \(\mu\) to \(\mu_0\) moves the ordered axial level by at most \(a|\mu-\mu_0|\). If at \(\mu_0\) it is within \(a^3/4\) of \(t_0\), replacing the phases outside (30) by zero costs at most \(a^{1400}\) in the axial level. In fact they only occur as whole stacks, and (14) holds for each as long as the level stays within \(a^3/2\). Use §3.2 along the segments of phase change. There are at most \(h^6/a\) variables of variation less than one each, so the total derivative estimate closes by continuity.
* We can enlarge (30) and fix just the phases outside the enlarged set. Both conclusions, including (31), hold in that form. For (31) average over any additional free phases.

## 7. The events to exclude [proved]

Everything is fixed except the independent phases on the three axes. We use the piecewise smooth \(Q\)'s at this stage.

### 7.1 Witnesses

Use the following finite set of event indices, and call a choice of continuous parameters fulfilling the indicated conditions a witness. In every case \(|\lambda-1|\le g\).

1. **Triples.** Use (6), for either permitted sign and assignment. All three couplings must be at least \(\mu_*\). Choose an omitted axis \(i\) with \(t_i\) maximal, so \(t_i\ge0.33\), and write the other axes as \(x,y\). Assign a label of §4.2 to each of the latter two, with the stated scale restrictions, and require
\[
 |f_x(\mu_x)-e_x|\le\tau,\qquad |f_y(\mu_y)-e_y|\le\tau .
 \tag{35}
\]
Here \(\mu_j\) denotes the coupling of axis \(j\). On axis \(i\) require an actual quasi-periodic axial eigenvalue for \(Q_i\) at \(\mu_i\) within \(\tau\) of \(t_i\).
2. **Pairs.** Use any of the assignments of (B24), so \(\mu_j=m_j\lambda,\ m_j\in\{1,2\}\), and allow
\[
 |t_i+t_y-\lambda|\le10\mu_*,\qquad
 t_i\ge t_y,\qquad -a\le e_i,e_y\le1+10a,\qquad t_j=\mu_j e_j .
 \tag{36}
\]
Omit \(i\), require the same quasi-periodic condition on it and one short label satisfying (35) on \(y\). Then \(t_i\ge0.49\) and \(t_y\le0.52\).

Split each type further into ordinary (\(t_i\le0.99\)) and endpoint (\(t_i\ge0.99\)) indices. Overlap is harmless. The index records the discrete choices, including the list labels, but no continuous parameters. Ties can use both orders. Only indices admitting at least one witness somewhere in the full phase space need be retained. This is a deterministic set.

These conditions are necessary if a fiber is to hit the target interval after mollification. Indeed (6) with couplings at least \(\mu_*\) gives the first case by §4.2. Case E gives (36) directly. If one of \(X,Y,C\) in (6) is below \(\mu_*\), it is \(Y\) or \(C\). Its physical \(t\) is bounded by \(2\mu_*\). Move the other two couplings to their values at \(Y=0\) or \(C=0\), respectively. They move by at most \(\mu_*\) each and the corresponding quasi-periodic **axial** energies of the smooth medium move by at most \(a\mu_*\) by (B7). The two remaining terms therefore satisfy (36), including the \(e\)-bounds by their lower bounds and sum. These have the assignments of (B24). Apply §4.2 in both cases, using \(t_y\le0.52\) for the short label and the uncut quasi-periodic approximation on \(i\).

The following geometry will be used repeatedly. In both types, \(0.33\le t_i\le1+10a,\ 0.31\le\mu_i\le2.1\). The lower bound for \(\mu_i\) uses \(e_i\le1+10a\). For endpoint triples order \(x,y\) and use positive integers \(m_i,m_y\) according to the table
\[
\begin{array}{c|cc|cc}
 i& x&y&m_i&m_y\\\hline
 X&Y&C&2&1\\
 Y&C&X&1&1\\
 C&Y&X&1&2
\end{array}
 \quad
 \mu_x,\quad |\mu_y-m_y|,\quad |\mu_i-m_i|\le10D(t_i).
 \tag{37}
\]
For \(i=X\) use \(X\ge 2t_i/(1+a)\) and \(Y=2\lambda-X\). For \(i=Y\) use \(Y\ge t_i/(1+a)\), and for \(i=C\) use \(C\ge t_i/(1+2a)\). Substitution in (6) gives the displayed bounds. In these triples the \(y\)-label is short, since \(\mu_y\ge0.89\). For endpoint pairs use the \(m_i,m_y\) from (36) and omit \(x\) everywhere. Write \(\sigma_i\) for the sign on the omitted axis. Use \(m=\sigma_i m_i\) in (28) for the endpoint indices. For ordinary indices take \(m_i\) nearest to \(\mu_i\) among \(1,2\) when using (28). The error is at most 0.7 and \(D(t_i)\ge0.01\).

### 7.2 Restricting dependence on phases

For each index use only the following phase coordinates, called its support. The event on this support is the **projection** of the witness condition, i.e. the event occurs if there exists *any* completion of these coordinates and any witness for it. Thus avoiding the events suffices. These are measurable events. All continuous variables can be taken in compact sets and all constraints closed, including the quasi-periodic condition, by continuity of the transfer matrix and \(|\operatorname{tr}G|\le2\) for a real unimodular period transfer. This trace condition just expresses existence of a multiplier of modulus one including at a double root. Dirichlet levels are continuous in the phase and positive coupling parameters by min–max. Projection of a closed set in these compact sets is compact.

* On each labeled axis \(j\), take positions with
\[
 |T_\ell-\rho_j^0|\le h^{16} a .
 \tag{38}
\]
If that axis has a witness then \(\rho_j^0\le0.69\). Thus these positions lie away from \(T=1\) and there are at most \(h^{30}\) of them by the grid spacing. Changing all other phases of that axis to zero changes the axial energy at its witness coupling by at most \(a^{1400}\). To see this, (5) bounds its variation from \(\rho_j^0\) at every phase by \(3a\). Hence every changed stack obeys (14) for the whole variation, including all its occurrences in the fixed interval. Apply (20) and §3.2, and sum over the at most \(h^6/a\) variables. In \(e\) units the cost is at most \(a^{1400}/\mu_*\le a^{1300}\).
* On the omitted axis for an ordinary index take
\[
 |T_\ell-z|\le h^{16} a,\qquad z=1-\sum_{j\ne i}\rho_j^0 ,
 \tag{39}
\]
using just the one label for a pair. By the sum relations and (5), \(|z-t_i|\le 20a\). Again the support has size at most \(h^{30}\) and includes (30) for every witness as reference point.
* On the omitted axis for an endpoint index write
\[
 z=1-\rho_x^0-\bar\rho_y(m_y),\qquad
 |Z_\ell(\sigma_i m_i,c)-z|\le h^{16} w_\ell
 \quad\text{for some } |c|\le100 .
 \tag{40}
\]
The \(x\)-term is absent in a pair. Here \(\bar\rho_y(m_y)\) is the label at the limiting coupling with all phases zero. This support has size at most \(h^{37}\) by (24). To justify the approximation, \(t_y\le0.02\) and \(|\mu_y-m_y|\le10D(t_i)\). At the witness the physical \(y\)-label is within \(3\tau\) of \(t_y\). It moves by at most \(10aD(t_i)\) on changing its coupling to \(m_y\), and then by at most \(a^{1400}\) on zeroing **all** phases, by (5),(14),(20) since the entire level stays below \(0.03\). In a triple \(|t_x-\rho_x^0|\le3\tau+10aD(t_i)\) by (37). Thus in either case
\[
 |z-t_i|\le 50 aD(t_i).
 \tag{41}
\]
This includes the errors in \(\lambda\) and (36). In particular \(z\in[0.25,1.03]\). For every position in (30) at this witness, \(w_\ell\) is within a factor two of \(w(t_i)\) by (9) and the size of the offsets. Then (41) implies membership in (40).

In particular each event has at most \(h^{50}\) phase coordinates. The use of the zero-phase *actual* energy in (40) matters. The error \(O(a)\) from a free comparison alone can exceed the window \(a\sqrt{D(t_i)}\).

### 7.3 Diameters for a fixed pair of labels

Fix the retained phases on the labeled axes, allowing **all** completions and all choices on the omitted axis. For any two witnesses the omitted parameters satisfy
\[
 |t_i-t_i'|+|\mu_i-\mu_i'|\le 10^5 R,\qquad
 R=g\ \text{for triples},\qquad R=\mu_*\ \text{for pairs}.
 \tag{42}
\]
Indeed for the labeled axes use the functions with the same retained phases and all others zero. By (38), (35) then holds with errors bounded by \(g\). For pairs, (36), the \(a\)-Lipschitz bound (5) for the physical level as a function of coupling (from (B7)), and \(|\lambda-\lambda'|\le2g\) prove (42).

For triples suppose \(D_1=C'-C\ge100g\), interchanging witnesses if necessary. Then \(X'-X,\ Y-Y'\in[0.98D_1,1.02D_1]\). If \(Y\) is omitted, the quantity \(2 f_X(X)+f_C(C)\) is within \(3g\) of 1. At the first point at least one of these functions is \(\ge1/4\). By monotonicity of both and (B8), the sum decreases by at least \(0.09 D_1\), impossible. If \(X\) is omitted, \(2 f_Y(Y)-f_C(C)\) is within \(3g\) of 1. The first function is at least 0.49, and that expression increases by at least \(0.4D_1\), again impossible. If \(C\) is omitted then \(C,C'\ge0.32\) by the high energy, so \(Y'\le0.69,\ X'\ge1.31\). Use \(f_X(X)+f_Y(Y)=1\) up to \(2g\). By (B8) its increase is at least
\[
 \left(\frac{0.49\cdot0.98}{0.69}-\frac{0.51\cdot1.02}{1.31}\right)D_1>0.25D_1
\]
using \(u\le(1+a)/2\) and the error allowances in the two coefficients. This too is impossible. Hence \(|C'-C|<100g\). Subtracting the two labeled physical energies from \(\lambda\) and using their Lipschitz bounds proves (42) even if a labeled coupling is very small.

### 7.4 Probability of a projected event

If the set of witnesses for the fixed labeled phases in §7.3 is empty the conditional probability is zero. Otherwise choose **one** of these witnesses as reference, with omitted parameters \((t_0,\mu_0)\). It can be chosen before drawing any of the omitted phases because we are looking at the entire set of possible completions. Equation (28) holds with the signed choice in §7.1. Every possible hit in the projected event now gives, by (42), a quasi-periodic level satisfying (29) at the actual completed phases. Apply §6.3 with the fixed reference cuts, move to \(\mu_0\) and zero all omitted-axis phases outside (39) or (40). These sets contain (30). Some interval then has a Dirichlet axial level within \(10^6 R\) of \(t_0\). This number is less than \(a^3/2\) by (7)–(8). Consequently (31) bounds the conditional probability by \(10^6 B h^{140}R\), uniformly in the retained phases of the other axes. This argument bounds each section of a compact event and requires no measurable selection of reference witnesses. By integration we can use
\[
 p_3=a^{-2}h^{370}g\quad\text{for each triple event},\qquad
 p_2=a^{-2}h^{370}\mu_*\quad\text{for each pair event}.
 \tag{43}
\]

## 8. Dependency count and conclusion [proved]

Fix one phase variable. The number of pair events whose support contains it is at most \(100 H\) by the one label and the finitely many cases. We show that at most
\[
 a^{-3} h^{590}
 \tag{44}
\]
triple events use it. We count possible labels only, allowing repetitions of identical profile functions. Constants from the two signs, three axes and orderings will cost less than \(10^4\).

If it is used on a labeled axis as in (38), that label has \(\rho^0\ge0.28\), so by (5) and the witness conditions the coupling is bounded below by 0.2 and it is a short label. There are at most \(201^2 K\) interval types. For each type, counting integers \(n\) by (5) in an interval of length \(2h^{16}a\) away from zero gives at most \(1+10 B h^{16}a\) possibilities. The other label has at most \(H\) possibilities. The same bound with a factor 100 is valid for (39) since at least one free energy in the sum is at least \(0.004\) (the omitted energy is at most \(0.99\)). That label is short by (5), and can be counted for each fixed choice of the other one.

For (40), fix also the signed integer \(m=\sigma_i m_i\) and the inherited \(c\). Put
\(d_0=1-Z_\ell(m,c),\ D=\max(a,|d_0|)\). Then \(w_\ell\le 2a\sqrt D\), so the needed restriction is
\[
 |\rho_x^0+\bar\rho_y(m_y)-d_0|\ \le\ W,\qquad W=2h^{16}a\sqrt D .
 \tag{45}
\]
In these endpoint triples \(D\le0.02\), by (41) and the support definition, and \(y\) is short. Also \(\bar\rho_y\ge-2a\). If \(D\le 20a\), fix \(x\) and use (25) for \(y\). In fact the center \(d_0-\rho_x^0\), if contributing, is between \(-3a\) and \(20a\) and the window in (25) contains (45). If \(D>20a\) then \(d_0=D>0\), since \(W\le D/100\) by (7) and the sum is at least \(-2a\). When \(\bar\rho_y\ge D/4\) use (25) again with center at least \(D/5\). The counts so far are bounded by \(H a^{-1}h^{330}\) in each case.

In the remaining case \(\bar\rho_y<D/4\) and \(\rho_x^0\ge D/2\). By (5), \(y\) has free energy at most \(D\), so its count is at most \(201^2 K(1+2 B\sqrt D)\le a^{-2} h^{212}\sqrt D\). For \(x\) we have \(\mu_x\ge D/4\) by (35),(5). Therefore the allowed interval lengths at its level are at most \(4rB/\sqrt D\), by §4.2. For each fixed \(y\) and each such interval type, the number of integers in the remaining window for \(\rho_x^0\) is at most
\[
 1+100 rB W / D\le 1+200 rB h^{16}a/\sqrt D
\]
by taking square roots. There are at most \((J+1)201^2 K\) interval types. The factors \(\sqrt D\) cancel in the product. Summing these bounds with the discrete choices, including \(c\) and \(m\), gives (44), since \(H=a^{-2}h^{220},\ B\le a^{-2}h^{201},\ r\le h^6,\ J\le h,\ K\le h^7\). This step uses the increased frequency resolution (9) at the endpoint. A grid of uniform resolution \(a\) with just the free count would leave a square-root loss there.

Join two distinct events if their phase supports intersect. Each event is independent of the collection of all its nonneighbors by disjointness of the variables. Give weight \(2p_j\) to an event of type \(j=2,3\). For every event the sum of weights of its neighbors is bounded by
\[
 h^{50}\big(200 H p_2+2 a^{-3}h^{590}p_3\big)<1/2
 \tag{46}
\]
by (1),(8),(43). Thus there is positive probability that none occurs. Here is the elementary induction. For any event \(E\), conditional on avoidance of any subset of the other events, its probability is at most its weight. Induct on the size of that subset. First condition on avoidance of the nonneighbors, which preserves the unconditional probability. The further conditional probability that all neighbors in the subset are avoided is at least one minus their weight sum by the induction hypothesis and the union bound, if there are any. Dividing by this number gives the assertion by (43). The positive denominators follow at each stage by multiplying the previous conditional avoidance bounds, since the weights are strictly less than one. The same multiplication for the entire finite list proves the claim.

Choose phases avoiding all events. Smooth all three periodic profiles as in §4.2. Were there any fiber eigenfield for the tensor at \(|\lambda-1|\le g\), §7.1 would give a witness, hence a projected event. Therefore there is none. We can apply the scalar realization B2.2 on the entire closed interval divided by \(m\) of B2.2, with no loss of period. Its relative width is \(2g\), so the weaker lower bound in (2) holds for the gap containing its interior by B2.1. The wavelength bound follows there from \(L\le a^{-4}h^{707}\). This proves (2). \(\square\)

## 9. Losses, unsuccessful approaches and checks

**Proved, accounting in this method.** There are two separate costs related to polarization. The diagonal realization B2.2 uses anisotropy only of order \(\delta^2\), from the harmonic means of the scalar laminate. The present argument gives five powers of this usable amplitude up to logarithms. This doubles the exponent compared with using an amplitude of order \(\delta\) in a scalar equation. Additionally the polarization parameter in (6) makes one coupling arbitrarily small. Those small couplings require long periods and extra cases in the count. The hierarchy pays for them in logarithms in the width and in the size of the cell. Merely counting Dirichlet indices up to the final period at every coupling would undo that gain. The bounds are existence results, with no lower bound on the smallest layer thickness in the scalar realization.

**Proved, comparison with the direct count.** The first proof in BASE.md gives six powers of the usable amplitude up to logarithms. Here one saves a power through the dependency count. Roughly, ignoring logarithms in the actual estimates (43)–(46), the probability of a particular pair of labeled levels producing a triple at the target is bounded by \(a^{-2}g\), and a phase coordinate is relevant to at most \(a^{-3}\) such pairs. Only those estimates, with their logarithms, are used in the proof. No independence between overlapping events was assumed.

**Refuted shortcut and other limitations.** B9 gives a free-shear counterexample to cutting at one universally small point of an arbitrary large transfer. In preparing (25),(45), the simpler window count from the free comparison (5) gave an upper bound of order \(B\sqrt a\) near zero, too large for the \(Ba\) count sought here. The random offsets and the adaptive width (9) address this. Direct use of the scalar finite-gap prescription from attempt B would leave unverified the different couplings of the last operator as the other two levels vary. I neither prove optimality nor reach the guessed quadratic rate. The constants in (1) intentionally separate the asymptotic regime from any plausible numerical implementation.

**Numerical.** Run `bash submission/scripts/run_tests.sh` from the repository root. Output is in `submission/output/`. B10 describes the tests of the basic reduction, stopped variance, empirical sampling, gridding and cuts. The additional tests use enlarged parameters, truncated matrices or shortened tapers to make the quantities observable.

* `test_carrier.py` checks (11) against one-period integration, the bounds on powers near a band edge, the inverse used in (17) and suppression of the phase dependence off resonance. In the one-period test the sine signs on the diagonal required correction for the chosen origin.
* `test_tertiary.py` checks the truncation in §3.3, including exact third-harmonic resonance. Inverting the entire second correction would introduce an uncontrolled divisor there. The test exhibits the cubic term retained in the residual.
* `test_phase_motion.py` compares (20),(32) on a cavity between two midpoint cuts with finite differences of the Dirichlet eigenvalue, checks suppression of the cut data, and tests the derivative bound from multiple real zeros. The energy change has the opposite sign to \(2\kappa\,\partial_\phi t\) after subtracting the envelope derivative in these coordinates.
* `test_localization.py` tests the chunk counting and shift estimates, carrier spacing and local pair counts, two-label stability and the conditional avoidance estimate on a finite product. The limiting \(y\) couplings when omitting \(Y\) and \(C\) were interchanged in a preliminary test. Direct substitution in (6) gives 1 and 2, respectively, as in (37).
* `test_selective_constants.py` evaluates the slack in the scale, derivative and probability bounds. None of the numerical tests asserts an end-to-end computation for the extremely large asymptotic cell.

