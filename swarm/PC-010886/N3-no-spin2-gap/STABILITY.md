# Stability near the Wick scalar coupling

## 1. Statements

**Proved.** This is an application of the positive diagonal sum rule to **two** independent variables and to individual primary weights. It clarifies the status of the single-correlator obstructions in §8 of [NOTES.md](NOTES.md). The size of the stress coefficient can go to zero along the finite-jet constructions. When the first scalar also has Wick dimension and coupling, the finite-order constraints force the correlators, with a specified cut, to approach the entire Wick correlator. The result needs no assumption about the other spinning twists.

Fix a closed interval $I\subset(1/2,3/5]$. Use the identical-scalar unitary data, positivity, normal radial convergence and block convention of §§1–4 of the notes. Assume $s\in I$, unit identity and all nonidentity dimensions at least $c-1/10$, where $c=2s$. Suppose there is a scalar at $e$ with $-1/10\le e-c\le1/2$, of squared coupling $L^2$. There is no need for a scalar count restriction. Impose just the identical-scalar crossing jets through total order $m$ in both variables at $z=w=1/2$. Take $m$ odd, decreasing it by one if necessary. Define
\[
 \varepsilon=m^{-1}+|e-c|+(2-L^2)_+,\qquad
 G_{\rm W}(z,w)=1+(zw)^s+
               \left(\frac{zw}{(1-z)(1-w)}\right)^s.
\]
The powers are taken separately in $z,w$, with branches real on $(0,1)$. Denote the cut of the direct radial expansion of $G$ to energies $E\le m/32$ by $G_m$. This keeps all angular components at the retained energies. It includes the identity. Then on every compact set $K$ in $\Omega^2$, $\Omega=\mathbb C\setminus((-\infty,0]\cup[1,\infty))$,
\[
    \sup_K |G_m-G_{\rm W}|\le C_{K,I}\sqrt\varepsilon .           \tag{W1}
\]
The same holds for any fixed derivatives on a compact set by enlarging it slightly. The cut in (W1) matters because a finite number of derivatives cannot be assumed to control arbitrarily high energies at a larger radial modulus.

There is also control of **primary** spectral weights. For $n=0,1,\ldots$ let
\[
 D_n=c+2n,\quad \mathcal B_n=[D_n-1,D_n+1).
\]
For a fixed $n$ and even $\ell\le 2n$, denote by $a^{\rm W}_{n,\ell}$ the squared Wick primary coupling at dimension $D_n$ and spin $\ell$ in (1). Equivalently, one can use the triangular expansion of $G_{\rm W}$ to define these numbers. For $m$ sufficiently large in terms of $n$,
\[
 \begin{split}
 \bigg|\sum_{\ell,\ D\in\mathcal B_n}\kappa^2
                        -a^{\rm W}_{n,\ell}\bigg|&\le C_{I,n}\sqrt\varepsilon,\\
       \sum_{\ell,\ D\in\mathcal B_n}(D-D_n)^2\kappa^2
                         &\le C_{I,n}\varepsilon .                \tag{W2}
 \end{split}
\]
Both sums are at the **specified** spin, with integration for positive measures, and omit the identity. The sums and $L^2$ in this result concern the original data. In particular for any fixed $0<\gamma<1/2$, restricting the first sum to $|D-D_n|\le\varepsilon^\gamma$ adds an error at most $C_{I,n}\varepsilon^{1-2\gamma}$.

Sections 6–8 identify the possible first-order variation when the scalar dimension and weight move together, give the scalar response at every fixed Wick band, and prove a strict second-order cost in (W22).

For full crossing let $m\to\infty$, using radial convergence, and remove $m^{-1}$ in $\varepsilon$. In particular at $e=2s$ and $L^2=2$ the whole two-variable answer must be $G_{\rm W}$, even allowing spectral measures. The positive stress bound is stronger at that particular spin, being of order $\varepsilon$ by [SUMRULE.md](SUMRULE.md). Compare the diagonal generalized-free bound and the discussion of OPE maximization away from the diagonal in [Paulos and Zheng](https://arxiv.org/pdf/2107.01215), (3.15) and Fig. 13 with the text below it. The following argument gives a quantitative implication from a finite Taylor hypothesis. It does not identify the general solution when $L^2$ is free.

## 2. The cut and the energy shifts

**Proved.** Write $d\mu(E,j)$ for the positive measure from (1) of the notes at each state spin $j$, absorbing $4^{-n}$ at descendant level $n$ as in SUMRULE §1. Its marginal is $d\mu(E)$. Thus on the diagonal
\[
          G_m(z,z)=1+\int_{E\le m/32}(4\rho(z))^E\,d\mu(E).
\]
Write $d\nu=4^E d\mu$. For independent variables put $r=\rho(z)$ and $t=\rho(w)$. The angular dependence at each state splits the contribution per $d\nu$ into a probability mixture of
\[
                 r^{a} t^{b},\qquad
 a=(E+k)/2,\quad b=(E-k)/2,\quad |k|\le j,\quad k\ {\rm even}.   \tag{W3}
\]
This is the Legendre expansion in §2 of the notes. Use the same notation $\nu$ with the angular probabilities included. Both exponents are nonnegative, by unitarity.

The aligned bound (D13) of [DIAGONAL.md](DIAGONAL.md) holds with the lower threshold here by SUMRULE §7. In particular $L^2$ is bounded by a constant. On the retained energies define $\Delta(E)=E-D_n$ when $E\in\mathcal B_n$. From (G1), (G3), (G16) we have
\[
 \begin{split}
   |L^2-2|&\le C_I\varepsilon,\\
   \int_{E\le m/32}\Delta(E)^2 E^{-4s-2}\,d\nu(E)
                            &\le C_I\varepsilon.                \tag{W4}
 \end{split}
\]
Indeed for large $m$ the given scalar alone contributes at least $L^2(1-5|e-c|)$ to the cost, so all terms except its leading term cost $O(\varepsilon)$. For $E\in\mathcal B_0$ the weight is uniformly bounded below, and for higher bands $1-\cos(\pi(E-c))\ge 2\Delta(E)^2$. The scalar's own shift contributes $O(|e-c|^2)$ to the second bound. In fact the **whole** mass in the first band apart from that leading term is $O(\varepsilon)$. We may assume $m$ large since the compact bound for smaller $m$ follows directly from (D13).

In each term (W3) in $G_m$ replace $E$ by $D_n$ in both exponents **and** the factor $4^E$. This multiplies the term by $(4r)^{-\Delta(E)/2}(4t)^{-\Delta(E)/2}$. Denote the result by $\widetilde G_m$. Define
\[
   P(z,w)=(zw)^{-s}(\widetilde G_m-G_{\rm W}),\qquad
   Q(z,w)=P(1-z,1-w).
\]
The direct function $P$ is holomorphic on the product of the planes slit only along $[1,\infty)$, including at zero. Indeed $j\le E-1/2<2n+2$ and $j$ is even, so $j\le2n$. The shifted exponents after removing $s$ are $n\pm k/2$, nonnegative integers. Moreover $4\rho(z)/z=4/(1+\sqrt{1-z})^2$ is analytic and has a logarithm there. The same conclusions hold for the Wick terms after the identity cancellation. This extension through the negative cut is the purpose of changing the energies. At the origin,
\[
                   |P(0,0)|\le C_I\varepsilon                    \tag{W5}
\]
by the total mass of the first band and (W4).

At fixed compact subsets of $\Omega^2$ the replacement changes the function by $O(\sqrt\varepsilon)$. For each term the multiplier differs from one by $O_K(|\Delta(E)|)$, since the logarithms of $4r,4t$ are bounded there. Use Cauchy–Schwarz with (W4). The remaining integral of $E^{4s+2}|r|^{2a}|t|^{2b}$ is bounded by (D13) at a slightly larger fixed radial modulus. We next prove complex estimates that extend this argument to the contours needed to determine the analytic part.

## 3. Crossing accuracy and separate radial growth

**Proved.** For the cut $G_m$ write $D(z,w)=(zw)^{-s}G_m(z,w)-((1-z)(1-w))^{-s}G_m(1-z,1-w)$. Let $q(z)$ be (D9), $r_0=\max(|q(z)|,|q(w)|)$. For $r_0\le1-1/m$,
\[
                      |D(z,w)|\le C m^C e^{-b_0 m(1-r_0)}        \tag{W6}
\]
for some $b_0>0$. This is precisely the argument of (S17) of [SPIN.md](SPIN.md) with the simpler cut on radial energies. To spell out its use, in the two coordinates of (D10) the absolute Taylor coefficients of total order $n$ for one state after stripping the even factors and normalizing at the center sum to at most $(4E+8s)_n/n!$. All omitted terms have $E>m/32$. With $j$ odd within two of $m/100$, for $n\le j/100$ this bound is at most $e^{-0.9j}(E/j)^j$ as shown in SPIN §8.1. But the $j$th diagonal coefficient is at least $(E/j)^j$ there, and the absolute moment is polynomially bounded by (D12). Hence the discarded low jets are exponentially small. The retained terms are uniformly bounded near the center by (D13). Cauchy's estimate deals with the rest of the series on a smaller bidisk, giving exponential accuracy there by the crossing jets. The growth on $r_0\le1-1/m$ is at most polynomial by (D13) and the radial inequalities in the proof of (D15). Apply the annulus bound on complex lines in the two $q$ coordinates to get (W6). Here and below $C$ and the positive constants in exponential estimates can change between occurrences.

The key growth estimate is for **unequal** radial arguments. Let $1\le Y\le 3\sqrt m$ and $m^{-1/2}\le\theta\le1$. Suppose
\[
        |\rho(z)|\le1-d Y^{-1/2},\qquad
        |\rho(w)|\le1-d\theta
\]
with a fixed $0<d<1$. Then
\[
     \int_{E\le m/32}|r|^a |t|^b\,d\nu\le C_d Y^s\theta^{-2s}.    \tag{W7}
\]
Indeed increase the two moduli to $1-d/(4\sqrt Y)$ and $1-d\theta/4$. Take the aligned arguments $Z(u)=4u/(1+u)^2$ at these moduli. They are bounded away from zero, with distances from one comparable to $1/Y$ and $\theta^2$ respectively. Their disk slacks in (D9) are bounded below by a constant times $m^{-1/2}$, so (W6) costs less than any fixed inverse power of $m$. The crossed series stays on a fixed smaller radial domain, and the ratio of the legs is $O_d(Y^s\theta^{-2s})$. This proves (W7) by positivity. The bound also applies with $d$ halved, so that
\[
 \int_{E\le m/32} E^{4s+2}|r|^{2a}|t|^{2b}\,d\nu
     \le C_d\,\max(\sqrt Y,1/\theta)^{4s+2}\,Y^s\theta^{-2s}.
                                                                    \tag{W8}
\]
Use $a+b=E$ and the exponential suppression compared to the increased moduli to absorb the power of $E$. In particular one must avoid charging the full diagonal divergence when only one variable approaches the boundary.

## 4. Determining the analytic part

**Proved.** First fix $w$ in a compact subset of $\Omega$. We will also allow $|w|=r_1=1/8$ with $w$ off the negative cut. In the latter case take $\theta=\min(1,\pi-|\arg w|)$ and assume $\theta\ge m^{-1/2}$ for now. For a fixed compact set use $\theta=1$ and constants depending on the compact set. The needed geometric bounds are
\[
  1-|\rho(w)|,\ 1-|\rho(1-w)|,\ 1-|q(w)|\ \ge\ c_1\theta .
\]
Indeed on the indicated circle $\Re\sqrt w$ is bounded below by a positive constant times $\theta$, and $\sqrt{1-w}$ stays in a fixed neighborhood of one. Use $1-|\rho(1-w)|^2=4\Re\sqrt w/|1+\sqrt w|^2$ and (D9), or note that the argument of $w/(1-w)$ approaches the cut transversely there. More explicitly, $\Im(w/(1-w))=\Im w/|1-w|^2$ and the modulus is bounded above and below. The same bounds hold with $1-w$ in place of $w$ for $q$ by antisymmetry.

Put $u=3/4$, $T=\sqrt m$ and split the disk $|\zeta-u|\le T$ by the vertical line through $u$. Use $P(\zeta,w)$ on the left and $Q(\zeta,w)$ on the right. Both are analytic on neighborhoods of their respective closed halves. On the line $\zeta=u+i v$ let $Y=1+|v|$. There $1-|q(\zeta)|\ge c_2/Y$ and both radial slacks are at least $c_2/\sqrt Y$ by the formulas of DIAGONAL §5 (the shift from $1/2$ to $3/4$ does not affect the large-$|v|$ estimates). On the left outer arc the direct radial slack is at least $c_3/\sqrt T$ by $\Re\sqrt{1-\zeta}\ge c_4\sqrt T$ at large $T$. The same holds for the crossed radial slack on the right arc.

The conclusions for the line and arcs are
\[
 \begin{split}
 |P(\zeta,w)-Q(\zeta,w)|&\le
          C\sqrt\varepsilon\,\theta^{-4}Y^{(s+1)/2}
                          &&(\zeta=u+i v,\ |v|\le T),\\
          |P|\text{ on the left arc},\quad |Q|\text{ on the right arc}
                       &\le C\theta^{-2s}.                       \tag{W9}
 \end{split}
\]
In fact on the line (W6) is exponentially accurate in $\sqrt m$. The changes of exponent on either side have multipliers differing from one by at most $C|\Delta(E)|$ because the moduli of both radial variables are bounded below on the line and the logarithms have bounded imaginary parts. By (W4), (W8) and the leg factors the direct change is at most
\[
 C\sqrt\varepsilon\,Y^{-s}\max(\sqrt Y,1/\theta)^{2s+1}
                                   Y^{s/2}\theta^{-s}.
\]
This implies (W9) since $3s+1<4$. The crossed bound is identical, and the Wick terms agree. On the arcs use the original absolute sum bound (W7) with $Y$ comparable to $T$, the leg decay $T^{-s}$ and the bounded multipliers from shifting the exponents. This comparison by moduli works also on a bank of the cut of the individual powers, by taking limits. The elementary Wick terms with their legs are bounded on the arcs.

For any $z,z'$ in a fixed compact subset of $\{\Re z<u\}$ we now have
\[
              |P(z,w)-P(z',w)|\le C\sqrt\varepsilon\,\theta^{-4}.  \tag{W10}
\]
Integrate the two functions around their respective half-disks with kernel
$(z-z')/((\zeta-z)(\zeta-z'))$ and factor $1/(2\pi i)$. The only residues are the two desired values on the left. The arcs cost $O(\theta^{-2s}/T)$ and the line costs the integral of the first bound of (W9) times $C/(1+v^2)$. This is uniformly integrable since $(s+1)/2<1$. This proves (W10).

To fix the additive constant apply the same calculation to $P(\zeta,\zeta)$ and $Q(\zeta,\zeta)$ with $z=1/2$ and $z'=0$. On the vertical line use (W8) with $\theta=Y^{-1/2}$ and leg decay $Y^{-2s}$. The change is $O(\sqrt\varepsilon Y^{1/2})$. On the arcs use (W7) with both slacks proportional to $T^{-1/2}$ and both legs, giving $O(1)$. Equation (W5) therefore gives $P(1/2,1/2)=O(\sqrt\varepsilon)$.

By (W10) and symmetry in $z,w$ this proves $P=O_K(\sqrt\varepsilon)$ on compact subsets of $\Omega^2$. More explicitly, for $\Re z\le 1/2$ replace $z$ by $1/2$ in (W10). For $\Re z>1/2$ replace the pair first by $(1-z,1-w)$ by (W6) and the compact rounding estimate of §2, and do the same. Once the first argument is $1/2$, repeat with the second, with crossing preserving the first. All these operations take place on fixed compact subsets of $\Omega^2$. Removing the leg and undoing the shifts at compact cost $O_K(\sqrt\varepsilon)$ proves (W1).

## 5. Recovering primary masses

**Proved.** For $|z|\le1/8$ and $|w|=1/8$, $\theta\ge m^{-1/2}$ as in §4, (W10) gives
\[
                   |P(z,w)|\le C\sqrt\varepsilon\,\theta^{-4}.
\]
Indeed apply (W10) first to change $z$ to $1/2$, then change $w$ to $1/2$ with the other coordinate fixed there. For $\theta<m^{-1/2}$ the same bound for $\theta>0$ follows from the uniform $O(1)$ bound on the whole small bidisk. For this last bound, use the analytic rounded series in §2, comparing the moduli of $r,t$ to a fixed slightly larger positive radius in (D13) and noting that after removing $s$ the remaining exponents are nonnegative. Thus $(w+1/8)^4 P(z,w)$ is bounded by $C\sqrt\varepsilon$ on the circle, including its negative point by continuity. Apply the maximum modulus principle in $w$ and divide on $|w|\le1/16$. This proves an $O(\sqrt\varepsilon)$ estimate on a whole bidisk about zero, including both removed cuts.

Return to $r,t$ by $Z$ and multiply by $(Z(r)Z(t)/(16rt))^s$, an analytic factor near zero. The result is $(16rt)^{-s}(\widetilde G_m-G_{\rm W})$. Every fixed coefficient is $O_{n,I}(\sqrt\varepsilon)$ by Cauchy's estimate. At total degree $2n$ the direct coefficients before subtracting Wick are the coefficients of the angular expansion at state energies in $\mathcal B_n$, summed over the band and multiplied by $4^{2n}$. Indeed (W3) becomes $r^{n+k/2}t^{n-k/2}$ after these changes. At fixed degree the change between the angular modes and the even Legendre polynomials of degrees $0,2,\ldots,2n$ is invertible, being triangular with nonzero leading coefficients. Thus the integrated measure of each state spin in this band differs from the Wick value by $O_{n,I}(\sqrt\varepsilon)$.

For fixed $n$ all of $\mathcal B_n$ is retained for sufficiently large $m$. The second line of (W2) follows from (W4) since primaries enter with nonnegative weights and no extra factor in $\mu$. For the first, proceed in increasing $n$. Subtract the descendants at levels $2i$ from primaries in $\mathcal B_{n-i}$, $1\le i\le n$. These are the only levels by parity and the half-open convention. Their multipliers $4^{-2i} b_{2i,j}(D,\ell)$ are bounded and Lipschitz on the relevant closed dimension intervals by (2) of the notes. Only even levels occur, so there is no pole at the spinning shortening point, and scalars have $D\ge c-1/10$. For the substitution $D\mapsto D_{n-i}$ the target dimension also obeys unitarity because $\ell\le2(n-i)$. By Cauchy–Schwarz the error of this substitution in the integrated coefficients is $O_{n,I}(\sqrt\varepsilon)$ using the second line of (W2) and bounded mass in each fixed band from (D13). The induction hypothesis now gives the Wick descendant sums to the same accuracy. The primary coefficient at each spin is left with the required error. This proves (W2).

**Numerical small-case tests.** See [search/stability.py](search/stability.py) for the contour orientation and subtraction, the radial slacks, the angular decomposition and a numerical experiment with displaced Wick radial levels. The samples in [output/stability.txt](output/stability.txt) test the estimates only. The shifted state data in that experiment are not claimed to solve crossing or to describe conformal families.

## 6. The limiting shape at near saturation

**Proved.** There is a stronger result on the leading correction. The normalization below measures proximity to the *weighted* scalar bound and permits sequences for which the dimension shift contributes at first order. Write
\[
   \delta=e-2s,\qquad
   \xi=m^{-1}+\delta^2+(2-w_s(e)L^2)_+ .
\]
For full crossing one can set $m^{-1}=0$ and use the full $G$. Use the constant contact Mellin integral
\[
 \begin{split}
 \mathcal A_s(z,w)
    &=-\frac1{I_s}\int
       u^{-A}v^{-B}\Gamma(A)^2\Gamma(B)^2\Gamma(C)^2
                        \frac{dA\,dB}{(2\pi i)^2},\\
   u&=zw,\qquad v=(1-z)(1-w),\qquad A+B+C=s,\qquad
   I_s=\Gamma(s)^4/\Gamma(2s).
 \end{split}                                                       \tag{W11}
\]
The upward lines have $\Re A=\Re B=s/3$. The phases are from the principal logarithms of the individual arguments. The integral is analytic in $\Omega^2$ by the phase bounds (M4) in [TANGENT.md](TANGENT.md). For example the argument of $z/(1-z)$ is in $(-\pi,\pi)$ and equals the difference of the two chosen arguments. Constants on a compact subset are uniform for $s\in I$.

For any sequence with $\xi\to0$,
\[
        (zw)^{-s}(G_m-G_{\rm W})
              =\delta\,\mathcal A_s(z,w)+o_K(\sqrt\xi).           \tag{W12}
\]
In particular at **fixed Wick dimension and coupling** the right side is $o_K(1/\sqrt m)$, including when stress is present. In (W2) the first estimate in that case improves to $o_{I,n}(1/\sqrt m)$. More generally, when $|\delta|=o(\sqrt\xi)$ it improves to $o_{I,n}(\sqrt\xi)$. These statements require no assumption of differentiability in a family of theories. The conclusion is conditional and does not assert that sequences with $|\delta|$ comparable to $\sqrt\xi$ exist. The perturbation in [TANGENT.md](TANGENT.md) has different hypotheses, in particular it controls a residual on compact sets.

### Compactness after division by $\sqrt\xi$

The proof above works with $\sqrt\xi$ in place of $\sqrt\varepsilon$ in (W1) and (W2). Here are the changes. We have
\[
   L^2=2+O(\sqrt\xi),\qquad
   \mu(\mathcal B_0)-L^2=O(\xi),\qquad
   \int_{E\le m/32}\Delta(E)^2 E^{-4s-2}\,d\nu=O(\xi).
\]
Indeed $w_s(e)=1+O(|\delta|)$ uniformly by the integral estimates at (G11)–(G12) and (G18). On the lower side differentiate (G18) with respect to $a_0$, costing at most an extra $C(1+|y|)$ in the bounds there. On the upper side it suffices to use $\phi_s(y)=(8/\pi^2)(-y)_++O(1)$ uniformly, from $J(y)=(-y)_++O(1)$ and convolution in SUMRULE §3. Use (G3) and the definition of $\xi$ for the remaining cost. Hence (W5) now costs $O(\sqrt\xi)$ and all subsequent bounds with $\sqrt\varepsilon$ hold with $\sqrt\xi$. For full solutions, all the finite-order conclusions can be used by taking orders arbitrarily large. To prove the sequential version for full solutions it suffices to approximate each by a cut so large that the compact error is $o(\sqrt\xi)$ and the change to $\xi$ is $o(\xi)$, using increasing compact sets exhausting the domain. If $\xi=0$, the result is already exact by (W1).

Pass to a subsequence with $s\to s_0\in I$ and $\delta/\sqrt\xi\to d$. We claim that, after a further subsequence, the normalized difference tends locally uniformly to a function $F$ with
\[
 \begin{split}
  F&=U(z,w)+(\log u)V(z,w),\qquad V(0,0)=d,\\
  |U|+|V|&\le C(1-t_0)^{-K_0},\qquad
  |V|\le C(1-t_0)^{-4s_0-1},\qquad
  t_0=\max(|\rho(z)|,|\rho(w)|).                                \tag{W13}
 \end{split}
\]
Here $U,V$ are symmetric, analytic in both variables on the product of the planes slit only at $[1,\infty)$, including at zero. The estimates hold throughout that domain. The sum $F$ obeys both crossing identities (R2) of [RIGIDITY.md](RIGIDITY.md), with exponent $s_0$. In this proof functions of $u,v$ are identified with symmetric functions of the two roots $z,w$ on the specified sheet.

To see the decomposition, expand the shift multipliers in reverse, reinstating energy $E$ in the rounded terms to first order. Denote the rounded direct monomials with their $(zw)^{-s}$ leg by $M_{E,k}$ per unit of $\mu$. On compacts in $\Omega^2$,
\[
 \frac{(zw)^{-s}(G_m-G_{\rm W})}{\sqrt\xi}
     =\frac{P}{\sqrt\xi}
       +[\log u+\log(4r/z)+\log(4t/w)]\,V_m+O_K(\sqrt\xi),
 \qquad
 V_m=\int_{E\le m/32} \frac{\Delta(E)}{2\sqrt\xi} M_{E,k}\,d\mu .
\]
Here and in this section $r,t$ denote the two radial variables. The angular probabilities are included. The error follows from the squared estimate with the strict radial slack. The log factors after $\log u$ are analytic on the larger direct planes. The constant term of $V_m$ tends to $d$ by the first-band estimates. For its growth take the larger of the two moduli, at least $1/2$, for both, using the nonnegative integer exponents after removal of $s$. Apply Cauchy–Schwarz with the squared estimate and (D13), increasing the common modulus from $t_0$ to $(1+t_0)/2$ in the second factor. This gives a bound $C(1-t_0)^{-4s-1}$ for $V_m$. Smaller moduli are bounded by the same argument at $1/2$.

We include details giving a polynomial bound on $P/\sqrt\xi$ even through the two negative cuts. This is needed to justify a global Mellin argument. Take $1/2\le t_*<1$ and $|r|=|t|=t_*$. Write
\[
   a_* = 1-t_*,\qquad
   \theta_r=\min(1,\pi-|\arg r|),\quad
   \theta_t=\min(1,\pi-|\arg t|).
\]
If both angles are positive, on these circles we have
\[
 1-|\rho(1-Z(r))|=\frac{4\Re\sqrt r}{|1+\sqrt r|^2},\qquad
 1-|q(Z(r))|^2=\frac{8(1-t_*)\Re\sqrt r}{|1-r+2\sqrt r|^2}.
\]
Here $Z(r)=4r/(1+r)^2$. Also $|Z(r)|,|1-Z(r)|$ and their reciprocals are at most $C a_*^{-2}$, and the direct and crossed radial moduli are bounded below by $c_1 a_*^2$. Apply the same formulas to $t$.

Consequently the estimate $|P|\le C\sqrt\xi$ on compacta in §4 has on these circles a cost of at most a fixed power of $(a_*\,\theta_r\,\theta_t)^{-1}$. We detail the dependence. Let $\eta=c_2 a_*\theta_r\theta_t$ with $c_2$ sufficiently small. If $\eta<m^{-1/2}$ use the direct bound $|P|\le C a_*^{-K_1}$ by (D13) and the shifted exponents, and $1/\sqrt\xi\le\sqrt m$. Otherwise use (W6) first to change $(z,w)$ to $(1-z,1-w)$ if $\Re z>1/2$ and apply the rounding estimate, with at worst polynomial cost in $1/\eta$. Indeed the two radial slacks on either side are at least $\eta$, so (D13) on a slightly larger radius bounds all fixed moments polynomially. The logarithms of the nonvanishing moduli cost at most $C(1+|\log a_*|)$. In (W9)–(W10) one can take $\theta=\eta$ for the fixed argument. Its legs and shift factors cost at most additional powers of $a_*^{-1}$. The moving point has modulus at most $C a_*^{-2}$ and lies at distance at least $1/4$ to the left of the line. For fixed $a_*$ take $m$ sufficiently large that $T$ exceeds four times the bound on the modulus. The line kernel for changing this point to $1/2$ is bounded by $C a_*^{-K_2}/(1+v^2)$, by using the distance to the line up to twice the modulus and the decay thereafter. The outer kernel costs $C a_*^{-K_2}/T^2$. This gives the asserted polynomial dependence when moving the first and then the second argument to the center.

Multiply $P/\sqrt\xi$ in radial variables by $(r+t_*)^k(t+t_*)^k$ with a fixed sufficiently large integer $k$ to absorb the two angular costs. The bound now extends to both full circles by continuity. The maximum modulus principle on both disks and division on the smaller disks of radius $2t_*-1$ give a polynomial bound in $a_*^{-1}$. For each fixed radius this holds eventually along the sequence, with the same power and constant. We can therefore extract locally uniformly converging subsequences of $P/\sqrt\xi$ and $V_m$ on the full direct bidisk, for instance by extracting Taylor coefficients using Cauchy bounds on successively larger disks. Their limits have the required growth, giving (W13). Crossing follows from (W6) after division. For pair interchange first use conjugate configurations, where even spins imply invariance of the direct cut under negating both radial variables. Continue as in (R2). These arguments justify both identities without requiring a convergent OPE on a different sheet.

### Classifying the limit

**Proved.** We give the Mellin details for the logarithmic case, using the method of RIGIDITY §§2–5. In the remainder of this argument write $s=s_0$. We claim the only possible $F$ is $d\,\mathcal A_s$.

First a projection bound replaces (R6). Choose a fixed $0<\lambda<s/3$ small, for instance $1/12$. For real $0<v\le1$ on the disk $|u+2|<3$ one has
\[
    |U|+|V|\le C (3-|u+2|)^{-k}(1+|\log v|)^k v^{-\lambda}.        \tag{W14}
\]
In fact (W13) and the root bounds of RIGIDITY §3 first give a crude bound $C v^{-k_0}$ on this disk for some finite $k_0$. On a small fixed complex disk about $u=1/4$, the crossed series for $v^\lambda F$ at $v=r_0 x$, $x\in(0,1]$, $r_0$ a sufficiently small fixed number, is approximable with uniform error $C2^{-N}$ by the span of
\[
    x^{\lambda+n},\quad x^{\lambda+n}\log x,\qquad 0\le n<N.
\]
Indeed $F(v,u)=U(v,u)+(\log v)V(v,u)$ there, and the two functions are analytic in the first argument on a larger fixed disk, by the same root argument as in RIGIDITY. Use the boundedness of $x^\lambda\log x$.

Use orthogonal projection on this span with weight $x^p$ for an integer $p>2k_0+2$. Its kernel has a uniform polynomial bound in $N$. To verify, apply the proof of RIGIDITY §3 with $p+1$ in place of five and increasing exponents $\lambda+n,\lambda+n+\epsilon$ for $0<\epsilon<1/2$. The left contour edge can be taken at $\Re t=\lambda/2$, with no separate residue at zero. The product bound there is polynomial uniformly in $\epsilon$ by summing reciprocal distances to the exponents. The other edges are unchanged up to constants. The projections converge to the indicated log projection, since replacing the second vector of each pair by the difference quotient gives uniform convergence to $x^{\lambda+n}\log x$ and the limiting Gram matrix is nonsingular (compare the first nonzero power and its log at zero). Thus the kernel bound passes to the limit.

Apply the complementary projection to $v^\lambda U$ and $v^\lambda V$ separately. Their projected parts cost at most polynomial in $N$ uniformly by the crude bound and choice of $p$. On the small $u$ disk the combination of the remainders with factors $1,\log u$ is exponentially small in $N$. Both remainders are analytic in $u$ with bound $C(N+1)^C v^{-k_0}$. Continue the small estimate once about zero as in RIGIDITY §3, using the fixed disk chain there. The logarithm changes by $2\pi i$, so both remainders separately are exponentially small, with the crude prefactor. Continuing to $-2$ and applying the annulus estimate gives the exponent $-cN(3-|u+2|)$. Taking $N$ a sufficiently large multiple of $(1+|\log v|)/(3-|u+2|)$ rounded up proves (W14).

For the inversion step of (R5) the log version is
\[
 \begin{split}
 V(u,v)&=v^{-s}V(u/v,1/v),\\
 U(u,v)&=v^{-s}[U(u/v,1/v)-(\log v)V(u/v,1/v)] .
 \end{split}
\]
Separate the logarithm at small positive $u$ and continue. With (W14) these give the partial transform in $v$ for real $\lambda<B<s-2\lambda$, analytic in the original $u$ variable near $u=1$ by the crossed representation of the **combined** expression. On $|u|<1$ it is $p_B(u)+(\log u)q_B(u)$ with both coefficients bounded by $C|1-u|^{-k}$, just as in (R8). The tail at large $v$ costs at most $C v^{-s+\lambda}(1+\log v)^{k+1}$ per projection. At small $u$ the new logarithm is integrable in the Mellin transform for $\Re A>\lambda$. Thus the inversion and gluing in the strip $|\Im\log u|<2\pi$ in RIGIDITY §4 apply. On a shifted horizontal contour the subtraction of a log power introduces only simple and double denominators $A+n$ or $C+n$ and factors bounded by $1+|\log |u||+2\pi$. The proof of (R10) is unchanged with at most extra polynomial factors, since the remainders for $x=|\log |u||\ge1/N$ are now bounded by $(1+x)\sum_{n\ge N}C(n+1)^k e^{-nx/2}$ after the common phase estimate. Hence the double Mellin transform is
\[
           m(A,B,C)\Gamma(A)^2\Gamma(B)^2\Gamma(C)^2
\]
with $m$ a symmetric polynomial. Indeed the same gamma division as in (R7) uses two copies at shift zero to absorb the double poles. The polynomial bound in $A$ away from disks, extension to their interiors, interpolation in $B$ and Fourier inversion follow exactly as in §4 there. Here the pole lists at the left and right ends are disjoint since $s-B>0$.

To control the polynomial degree use the sheet of (R12)–(R13), with $z=1+i t y,\ w=1+i y/t$, $M=t+t^{-1}$ and $y\downarrow0$. The first-sheet value is $O_t(1+|\log y|)$ by crossing to the origin. After shifting $\log u$ by $-2\pi i$ the only change in (W13) is $-2\pi i V$, so the shifted value is $O_t(y^{-2s-1/2})$. The phase continuation of the Mellin integral to this sheet is justified by (M4) and the path in RIGIDITY §5. If $m$ has degree $J\ge2$ in $A$ at fixed $B$, write $m_J(B)$ for its leading coefficient and $h=J+2s-1$. The analogue of (R13) is
\[
 \lim_{y\downarrow0} y^h F
   = e^{i\pi s}(-i)^J\int_{\mathbb R}
       m_J(B)\Gamma(B)^2\Gamma(h-2B)\,M^{2B-h}\,db,
                           \qquad B=s/3+i b .                    \tag{W15}
\]
For detail, $\Gamma(A)^2\Gamma(C)^2$ on $A=s/3+ia$, as $a\to-\infty$ at fixed $b$, is asymptotic to
$-4\pi^2 e^{-2\pi iA}(-A)^{2s-2-2B}$ by reflection and the same gamma ratio estimate. Put $a=-v/y$ for $v>0$. The phases from this power and the $v$-channel Mellin factor (whose cross ratio is $y^2e^{-i\pi}$) combine with the minus sign to give $e^{i\pi s}$. The remaining integral of $v^{h-1-2B} e^{-Mv}$ gives (W15). For domination the exponential bound is identical to that following (R13). The algebraic bound before scaling is $C y^{-2c_0}(1+|a|)^{J+4c_0-2}(1+|b|)^k$ with $c_0=s/3$. After including measure the powers of $y$ cancel on the negative half, since $h=J+6c_0-1$. The positive half tends to zero. These estimates justify the limit.

The integral cannot vanish for all $M\ge2$ by the same Fourier uniqueness argument as in RIGIDITY. Yet $h>2s+1/2$ for $J\ge2$. Thus $m$ is constant since symmetry under $A,C$ makes $J$ even. The coefficient of $\log u$ at $u=0,v=1$ is now $-m I_s$ by the double pole at $A=0$, where the remaining integral is $\int\Gamma(B)^2\Gamma(s-B)^2\,dB/(2\pi i)=I_s$ by the beta convolution of RIGIDITY §6. The other poles are of higher order in $u$, as is also seen by moving to $\Re A=-1/2$ for $v$ near one. By (W13) the coefficient must equal $d$. This proves the classification.

### Passing back to the data

Every subsequence with convergent $s$ and $\delta/\sqrt\xi$ has the indicated further limit, and (W11) is continuous in $s$ on compact sets by dominated convergence. This proves (W12). When $d=0$ both $U,V$ vanish, by separating the logarithm near the origin. The limits of $P/\sqrt\xi$ and $V_m$ therefore both vanish there, so their fixed Taylor coefficients tend to zero. The integrated state masses in each fixed band then differ by $o(\sqrt\xi)$ from Wick, and the signed first moments of their shifts about $D_n$ are also $o(\sqrt\xi)$, by angular inversion as in §5 and the definition of $V_m$. For the primary comparison subtract descendants first in the signed first moments, then in the masses. In the signed moments use Lipschitz continuity and the squared moment bound, since a descendant has exactly the same shift as its primary relative to the corresponding band. For the masses Taylor expand each fixed-level descendant multiplier through first order with bounded second derivative by the same rational recursion. The linear term costs $o(\sqrt\xi)$ and the remainder $O(\xi)$. This proves the stated improvement to (W2).

## 7. Exact slope of the scalar weight

**Proved.** Independently of whether the nearly extremal sequences in §6 exist, the derivative of the positive weight of SUMRULE at the first energy is
\[
 w_s(2s+\delta)=1+
       [\psi(2s)-2\psi(s)+\psi(1)]\,\delta+O_I(\delta^2),
                    \qquad \psi=\Gamma'/\Gamma.                 \tag{W16}
\]
In particular the one-sided upper estimate on $L^2$ from (G2) has first derivative $-2[\psi(2s)-2\psi(s)+\psi(1)]$ at $\delta=0$. This is the derivative of the bound $2/w_s(2s+\delta)$, with no optimality assertion. The coefficient of $\delta$ in that bound agrees with the constant term of the limiting function in (W12). The contact term in [Paulos and Zheng](https://arxiv.org/pdf/2107.01215), Fig. 13, (5.10)–(5.12), is relevant to this comparison. I normalize (W11) by its first logarithmic coefficient and derive the normalization directly.

First $w_s(2s+\delta)=1+2D_s\delta+O_I(\delta^2)$ with $D_s$ of (G11). On the negative side, differentiate (G18) with $\delta=-a_0$ and use (G10). Two derivatives are integrable uniformly for small $a_0\ge0$, by the same exponential bounds with extra polynomial factors in $|y|$. On the positive side it suffices to see that the remainder of the linear asymptotic of $\phi_s$ on the negative half-line in (G11) is integrable uniformly. In the bracket splitting of (G9) for $J$ the error from the first term at $x<0$ is at most
\[
        \int_{y<x}\phi_s(y)(1-\alpha)(|y|+|x|)\,dy .
\]
The error from the second term is at most the integral of $3\phi_s\alpha w/2$ on $q(y)<x$. These bounds decay exponentially in $|x|$, up to polynomial factors. Indeed $q(y)=y+O(1)$ for $y\le0$ and $q(y)=-y/2+O(1)$ for $y\ge0$. The convolution with $\ell*\ell$ in SUMRULE §3 preserves exponential decay with a possibly smaller exponent after subtracting the linear asymptote. This gives the required error estimate in the integral at (G12).

It remains to calculate $D_s$. Use $A(z)=\mathcal A_s(z,z)$ from (W11). Shifting the $A$ contour there (the Mellin variable) past zero gives as $z\downarrow0$
\[
 A(z)=2\log z+C_s+o(1),\qquad
              C_s=-2\psi(1)+4\psi(s)-2\psi(2s).                 \tag{W17}
\]
Indeed the coefficient of the first power of $A$ in $(A\Gamma(A))^2$ is $2\psi(1)$ and differentiating the remaining Mellin integral in $A$ at $v=1$ contributes $-I_s'$ by its definition through the beta convolution in §6. The overall factor is $-1/I_s$. This proves (W17), with the same expansion in a slit neighborhood by the radial series below.

We justify the boundary argument for this function. The integral is symmetric under $z\mapsto 1-z$ by exchange of its two Mellin variables. The radial proof of [TANGENT.md](TANGENT.md) §§3 and 6 applies to the constant Mellin function alone. More explicitly, use (M3) with $M=-1/I_s$, remove the resulting external factor $u^s$ after expanding and take $\eta=1$ in (M10)–(M12). There is no simple-pole stress term. The contour displacement and the evenness of the two analytic coefficients use only the double poles and $B,C$ symmetry. The same two-contour equations (M12) with the stress terms deleted and the real-axis estimate following them give (M11), since the Mellin factor is constant. Thus
\[
 A(z)=(\rho(z)/z)^{2s}\big[F_0(\rho(z))+
                              F_1(\rho(z))\log(4\rho(z))\big]
\]
with even real analytic coefficients in the radial disk of at most polynomial growth in inverse radial slack. In particular, in the notation (G6),
\[
                          \Re A(-t)=\alpha A(x).
\]
Indeed $\rho(-t)=-\rho(x)$, so the change in the logarithm is purely imaginary and the prefactor gives $\alpha$. At large $|z|$ in the left half-plane $\Re z\le1/2$ the radial formula bounds $A$ by a polynomial in $|z|$, also up to either bank.

In fact $\Re A$ is bounded at infinity. Here are the estimates needed for this improvement. On the upper part $\Re z\le1/2$ away by any fixed angle from the negative ray, $\arg u=\alpha_0=2\arg z$ and $\arg v=\beta_0=2\arg(1-z)$ lie strictly inside $(0,2\pi)$ and $(-2\pi,0)$ respectively, with uniform margins at large radius. Also $\alpha_0-\beta_0<2\pi$. The exponential in (W11) is bounded by
\[
  \exp[-\pi(|a|+|b|+|a+b|)+\alpha_0 a+\beta_0 b]
                         \ \le\ e^{-c'|a+b|}
\]
for some $c'>0$ depending on the angle, by separating the two signs of $a,b$. At fixed $a+b$ the remaining two factors in $a,b$ have powers $2s/3-1$ each, so their product is integrable in $a$ uniformly, by Cauchy–Schwarz and $4s/3-2<-1$. The gamma bounds used are those of RIGIDITY §5. Hence the Mellin integral is bounded here. On the negative ray itself the real part is bounded by the cut identity just proved, symmetry and (W17). Bridge the intervening narrow sector by the harmonic maximum principle. Choose $p$ greater than the polynomial growth power and take the sector thin enough that $\cos(p(\arg z-\theta_0))\ge1/2$ there, with $\theta_0$ its central angle. Compare both signs of the real part to a constant plus $\epsilon |z|^p\cos(p(\arg z-\theta_0))$ on the sector outside a fixed disk, first truncating at a sufficiently large radius. Let $\epsilon$ tend to zero. Conjugation gives the lower part. This proves the bound.

Consequently the real part of $A(z)-4\log B(z)$ in the right $B$ half-plane is bounded near zero and grows at most logarithmically at infinity. The right half-plane Poisson representation in SUMRULE §2 still applies. Indeed after sending an interior point to the disk center, the singular growth on circles at the preimage of infinity is bounded by a constant times one plus the absolute logarithm of the angular distance, an integrable majorant. For this subtracted function the source term $g$ in (G7) is exactly
\[
          -4(y-\alpha q(y))=-4[(1-\alpha)y+3\alpha w/2].
\]
The function on the segment is bounded, and the absolute source is integrable against the uniform bounds for $\phi_r$ in (G8)–(G9). The same iteration and endpoint limit therefore give $C_s=-4D_s$, since $4\log B=2\log z+2\log(1-z)$ on the segment. Combining with (W17) proves (W16).

**Numerical and exact diagnostics for §§6–7.** [search/loggrid.py](search/loggrid.py) independently constructs a log-power orthogonal basis of size twelve over the rationals, checks the disk estimates, tests (W15) on a quadratic via direct quadrature and checks both the residue and the approach to the contact constant in (W17). See [output/loggrid.txt](output/loggrid.txt). The derivative from (W16) can also be compared with [output/green.txt](output/green.txt), obtained from the unrelated integral equation in SUMRULE.

## 8. Forced scalar shifts and a second-order loss

**Proved.** The limiting function in (W12) has a consequence at *every fixed primary band*. In the notation of §6, for a fixed even $\ell\le2n$ let $H_{n,\ell}$ be the signed first moment
\[
       H_{n,\ell}=\sum_{\ell,\ D\in\mathcal B_n}\kappa^2(D-D_n),
       \qquad h=2s-\tfrac32.
\]
As before each sum is only at the specified spin. As $\xi\to0$,
\[
 \begin{split}
      H_{n,0}&=\delta\,B_n(s)+o_{I,n}(\sqrt\xi),\\
      H_{n,\ell}&=o_{I,n}(\sqrt\xi)\qquad(\ell>0),\\
      B_n(s)&=\frac{2(s)_n^4(h)_n}{(2s)_{2n}(n!)^2(h+n)_n}.       \tag{W18}
 \end{split}
\]
In particular $B_0=2$ and $B_n<0$ for **every** $n\ge1$ since $-1/2<h<0$. Thus if $2-w_s(e)L^2=O(\delta^2)$ and $m^{-1}=O(\delta^2)$ the scalar in the first band and the signed mean displacements of scalars in each subsequent fixed band have opposite signs for sufficiently small nonzero $\delta$. The conditions here include a size condition on the scalar OPE weight. None of this reasoning requires a choice of individual trajectories. For example in $\mathcal B_1$ the scalar mean dimension under these conditions is
\[
        2s+2+\frac{3s(2s-3/2)}{(2s+1)(2s-1)}\delta+o_I(|\delta|). \tag{W19}
\]
Compare the first-order scalar data of [Paulos and Zheng](https://arxiv.org/pdf/2107.01215), (5.10)–(5.12). We derive the needed coefficients and their interpretation for a measure below.

### Extraction of the first moments

In the proof of §6, the coefficient of the logarithm in (W13) is the limit of $V_m$. This is the shifted radial series with the moments divided by $2\sqrt\xi$, including the $(zw)^{-s}$ leg. At a fixed radial degree one may replace each descendant coefficient by its value at the band center with error $O(\xi)$ in the unscaled signed moment, by the squared estimate and the same Lipschitz argument as in §5. Therefore the desired primary coefficients are obtained by ordinary triangular block inversion of **twice** the log coefficient of $u^s\mathcal A_s$. This conclusion follows first along each convergent subsequence in §6, then for the stated asymptotic by continuity of the fixed-degree coefficients. The inversion is of a formal series and does not require a sum rule at shifted dimensions.

Write $F_a(v)={}_2F_1(a,a;2a;1-v)$. By the double pole at $A=-j$ in (W11), twice the log coefficient is
\[
             2\sum_{j\ge0} u^{s+j}
                      \frac{(s)_j^4}{(2s)_{2j}(j!)^2} F_{s+j}(v).
                                                                    \tag{W20}
\]
Indeed the integral of $\Gamma(B)^2\Gamma(s+j-B)^2$ against $(B)_k$ equals $I_{s+j}(s+j)_k^2/(2s+2j)_k$, by the beta convolution used above. This gives the series in $1-v$. A finite contour displacement suffices for each fixed degree.

Here is an independent derivation of the scalar block in the same coordinates. For $a>1/2$ use
\[
    G_{2a,0}=\sum_{j\ge0}u^{a+j}
       \frac{(a)_j^4}{(2a)_{2j}j!(2a-1/2)_j}\, F_{a+j}(v).      \tag{W21}
\]
It suffices to verify the radial series at zero. Use the undoubled equal-pair Casimir (the operator of §3 in the notes divided by two). On $u^a F_a(v)$ its result is
\[
   a(2a-3)u^a F_a(v)
           -u^{a+1}\frac{a^3}{2a+1}F_{a+1}(v).
\]
Indeed in the variables $u,v$ the coefficients of $\partial_u^2,\partial_u\partial_v,\partial_v^2,\partial_u,\partial_v$ are respectively
\[
  u^2(1-u+v),\ -2uv(1+u-v),\
  v[(1-v)^2-u(1+v)],\ -u(2+u-v),\ (1-v)^2-u(1+v).
\]
Use $v(1-v)F_a''+[1-(2a+1)v]F_a'-a^2 F_a=0$. The multiplier at the higher power after taking out the minus sign is $2(vF_a')'=a^3 F_{a+1}/(2a+1)$ by the Taylor series. At level $j$ the eigenvalue difference is $2j(2a+j-3/2)$, giving exactly the displayed coefficients. The leading term has the normalization of (1) and all coefficients have the angular degree required by the radial recurrence, which is nonsingular here. This proves (W21).

Equating the coefficients of (W20) with $\sum_{k\ge0}B_k G_{2s+2k,0}$ reduces to
\[
  \frac{2}{(n!)^2}=\sum_{k=0}^n
       \frac{\alpha_k}{(h+2k+1)_{n-k}(n-k)!},\qquad
        \alpha_k=B_k(2s)_{2k}/(s)_k^4 .
\]
The triangular inverse has $(n,j)$ entry
$(-1)^{n-j}/((h+n+j)_{n-j}(n-j)!)$. To check it, for $n>k$ the product entry is an alternating binomial difference of order $n-k$ of a polynomial of degree $n-k-1$ in $j$, since the gamma ratio in the summand is proportional to $(h+j+k+1)_{n-k-1}$. Thus it vanishes. Applying the inverse gives
\[
   \alpha_n=\frac{2(-1)^n}{(h+n)_n n!}
        \sum_{j=0}^n\frac{(-n)_j(h+n)_j}{(j!)^2}
      =\frac{2(h)_n}{(n!)^2(h+n)_n}.
\]
For the finite identity integrate $(1-t)^n$ against the normalized beta density with parameters $b,1-b$ and continue the resulting polynomial identity in $b$ from $0<b<1$ to $b=h+n$. This proves (W18) since the triangular expansion is unique. To obtain (W19) the Wick squared weight is
\[
       a^{\rm W}_{1,0}=\frac{(2s-1)s^2}{3(2s-1/2)} .
\]
One direct check is to expand $(4r)^{2s}(A_-^{-2s}+A_+^{-2s})$ in the frame of the notes, subtract the level-two scalar descendant of the leading squared weight two using $b_{2,0}(2s)=2s/[3(4s-1)]$, project $\eta^2$ onto $1/3$ in spin zero, and divide by 16. The formula follows, and (W2) gives convergence of the mass. Divide (W18) by that mass.

### A uniform loss in addition to the entire leading family

**Proved.** For full crossing let $Z_s(e)L^2$ be the total contribution of the chosen primary and its descendants to (G2). For jets, include only its terms with $E\le m/32$ and use (G3). If the squared weight is zero, take this contribution to be zero. There is a positive constant $b_I$ such that along any sequence with $\delta\ne0$, $\delta\to0$ and $m^{-1}=o(\delta^2)$,
\[
            \liminf \frac{2-Z_s(e)L^2}{\delta^2}\ge b_I>0 .       \tag{W22}
\]
Thus even counting *all* the available cost of the leading family omits a forced loss of order at least the square of the small displacement. This is a bound, with no assertion of sharpness.

Indeed $0\le(Z_s(e)-w_s(e))L^2\le C_I\delta^2$ for large $m$. Every retained descendant is on an even level at least two and so has the same trigonometric factor $O(\delta^2)$ in (G12). Use the large-energy upper bound and the dyadic estimate of SUMRULE §4 on the whole positive series. The same argument applies to full crossing. On any subsequence on which the ratio in (W22) is bounded above we therefore have $\xi=O(\delta^2)$. The ratio is bounded below up to $o(1)$ by positivity and (G3). Apply (W18) with $n=1$ and use the primary scalar exchange alone in $\mathcal B_1$. Define
\[
      d_I=\inf_{s\in I,\ E\in\mathcal B_1,\ E\ne D_1}
                \frac{w_s(E)}{(E-D_1)^2}>0
\]
by (G1) and the uniform estimates there. The cost of those primaries is at least
$d_I H_{1,0}^2/\sum_{\ell=0,\ D\in\mathcal B_1}\kappa^2$
by Cauchy–Schwarz. These are distinct terms from the chosen family, even if there are exact coincidences with some of its descendant energies. Thus one can take
$b_I=d_I\min_{s\in I}B_1(s)^2/a^{\rm W}_{1,0}(s)$,
which is positive by compactness and the displayed formulas. This proves (W22).

**Exact diagnostics.** [search/contact.py](search/contact.py) tests the triangular inverse and the scalar comparison through $n=8$, the hypergeometric derivative through degree 15, the level-two projection and the ratio in (W19) at five rational values of $s$. See [output/contact.txt](output/contact.txt).

### An explicit constant for N1

**Proved.** Throughout N1 one can take $b_I=1/6$ in (W22). Here we retain the full leading family, and there is still the specified additional loss.

It is enough in that proof to use the lower limit of $w_s(E)/(E-D_1)^2$ as $E-D_1\to0$, uniformly in $s\in I$. Indeed on the bounded subsequence considered there, the squared shift integral in $\mathcal B_1$ is $O(\delta^2)$. At any fixed distance $\eta>0$ or greater from $D_1$ the absolute first moment is at most $O(\delta^2/\eta)=o(|\delta|)$. Apply the same Cauchy–Schwarz estimate inside the smaller interval, using the original upper bound on its mass, then send $\eta$ to zero. By (G12) this lower limit is bounded below by the infimum over $s$ of
\[
          \frac{\pi^2}{2}\int\phi_s(y)\, t^{-c}
                                 (4\rho(x))^{c+2}\,dy,\quad c=2s ,
\]
using (G6) and uniform convergence as the energy approaches $D_1$. The convergence follows from the uniform tail bounds of SUMRULE §§3–4, or the same bounds with an additional factor $|\log(4\rho(x))|$.

Use $c\le 13/12$ and the lower mixture bound
$\phi_s(y)\ge(9/13)e^{-y}/(1+e^{-2y}/4)$ from (G21) and the moment argument after it. In the integral without $\pi^2/2$ substitute $v=\sqrt{1-x}$. Here $4\rho(x)/t=4v^2/(1+v)^2\le1$, whose $c$th power is at least its $3/2$ power. The lower integral is
\[
       \frac9{13}\,512\int_0^1
           \frac{v^4(1-v)^2\,dv}{(2-v^2)\sqrt{1-v^2}(1+v)^5}
                             \ >\ \frac{23}{100}.
\]
For the last inequality the reciprocal denominator is log convex on $(0,1)$ by its three factors. Use Jensen at the mean $5/8$ of the measure proportional to $v^4(1-v)^2\,dv$, of total unnormalized mass $1/105$. At the mean bound $\sqrt{1-v^2}<4/5$. Finally
\[
       \frac{B_1^2}{a^{\rm W}_{1,0}}
        =\frac{3s^4(3/2-2s)^2}{(2s+1)^2(2s-1/2)(2s-1)}
                       \ \ge\ 27/175
\]
by using $s\ge1/2$ in $s^4$ and $2s\le13/12$ in the other factors. The product of $23/100$, $49/10$ and $27/175$ exceeds $1/6$, proving the assertion. The rational checks of this comparison and the constants in SUMRULE §7 are included in [search/contact.py](search/contact.py).

