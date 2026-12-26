# Sparsity of slow frequencies and a stronger index bound in 3D

**Proved.** In both 3D problems the index \(b\) below any gap, for **any** lattice of periods, satisfies
\[
       b\ge 2^{-3000}\delta^{-78/31}\log_2^{-72}(2/\delta),
                       \qquad 0<\delta\le 2^{-12000}.           \tag{Js1}
\]
Thus the power \(5/2\) in [index.md](index.md) can be increased, since \(78/31>5/2\). This follows from an upper width bound when the union of certain thin spherical bands has small area. It can apply even if almost all Fourier power lies at the most costly slow transfer lengths in [frequency.md](frequency.md). The period argument uses the **count estimate** behind that width bound.

All statements in §§1–5 are **proved**. We use [uniform.md](uniform.md) for the graph comparison and the extended evolutions and [transport.md](transport.md) for sharp grids. This proof has no dependence on the lower examples or the obstruction.

## 1. An exceptional set of directions

Use 3D normalized units as in (1), with contrast \(e\), \(\|V\|_\infty\le1,\ \ell=\log_2(2/e)\). The same argument applies after the further mean normalization of §1 of index.md. Suppose
\[
             2^{40}e\le r\le H\le2^{-80},\qquad
             \beta=r^2/H .
\]
Let \(P\) be the fraction of the unit sphere covered by the bands
\[
          |\omega\cdot q|\le 4H |q|,\qquad
       \beta\le |q|\le H,\quad V_q\ne0 .                         \tag{Js2}
\]
Define
\[
        G=e r+e^2/\sqrt H+ eH\sqrt P,\qquad
        t=2^{1500}\ell^{48} G .
\]
We claim
\[
            w\le 2^{10}t,                                      \tag{Js3}
\]
and (I2) with this \(t\) if \(t<e\). For instance with
\(H=e^{2/3-2\gamma},\ r=e^{2/3+\gamma}\), \(0<\gamma<1/3\), we get \(5/3+\gamma\) up to logarithms whenever \(P\le C e^{6\gamma}\), for sufficiently small \(e\). It suffices that there be at most \(C e^{-2/3+8\gamma}\) distinct directions up to sign in that range of transfers, by the area of a spherical slab. The power gain uses sparsity in directions without assuming any particular missing direction.

Assume \(t<e\), as otherwise (1) suffices. Then \(e<2^{-1500}\). The main issue is an opposite-sign band of size \(\phi\) with \(r\le\phi\le H\) in the notation of (R3), with the bottom scale now \(r\). Use the windows and extensions (R9) with \(h=2^{-24}\phi\). We modify the extended generator on **one sign at a time**. Write \(q=(u,v)\) in its chart. Put
\[
 a=2^{-16}H,\quad J_s(x)=\min(1,(2-|x|/s)_+),\qquad
      (\widetilde V)_q=J_{2a}(u_1)J_{2a}(u_2)V_q .
\]
Thus \(\|\widetilde V\|_\infty\le9\) by the tent multiplier proof in §2 of frequency.md, the mask is one within a square of side \(a\) for any pair of momenta, and every retained transfer has \(|u|\le6a\). Use this potential throughout the extended evolution \(\mathcal U_I\) of (R9). The **signal** joining two signs uses all of \(V\). The actual evolution \(U_I\) on the sector \(I_i\) also uses the full potential. We will prove
\[
 \left(\mathbb E\|\mathcal U_I J_i-J_i U_I\|_2^2\right)^{1/2}
        \le 2^{330}\ell^{10}
          \left[\frac{e}{\sqrt H}\left(\sqrt S+\frac1\phi\right)
                          +\sqrt P\right],
       \qquad S=|I|\le\min(r^{-2},1/(4t)).                        \tag{Js4}
\]
Here \(J_i\) denotes the window map, with the same conventions for all angular and window translations as in the main proof. The extra \(1/\phi\) is allowed because the signal has second norm of order \(\phi\).

## 2. Free integrals away from the exceptional directions

Take the randomly translated grid of transverse squares of side \(a\) inside the outer disk of (T1). Write \(U^a_I\) for its full disk dynamics with interactions pinched to the grid. Only squares meeting \(\{|p|\le.76\}\) matter below, and these are strictly interior. On every square the compressed potential is unchanged on replacing it by \(\widetilde V\).

Among the indicated squares call one good if at every \(p\) of the square
\[
              |\omega_\sigma(p)\cdot q|\ge H|q|
\]
for all transfers in (Js2). The union of the other indicated squares has area at most \(4\pi P\). Indeed the transverse graph is 2-Lipschitz and their directions therefore belong to (Js2), with area decreasing under projection to the plane. Denote the union of good squares, and also the projection on this union, by \(E\). On the original plane work inside the \(16a\)-neighborhood of \(E\). On the extensions use all copies whose centers \(\alpha\) have distance at most \(3h\) from \(E\). This includes all copies reached by the window map on \(E\).

On the plane for both momenta in this neighborhood, or on the entire selected copies, the free detuning for \(\widetilde V\) satisfies
\[
                |\Delta|\ge H |q|/2\qquad (|q|\ge\beta).          \tag{Js5}
\]
In the range \(|q|\le H\) take a good point \(p_0\) within \(16a\) of the input, or within \(3h\) of the center. The linearized detuning there has modulus
\[
      |v-\sigma\nabla d(p_0)\cdot u|
                       =|\omega_\sigma(p_0)\cdot q|/d(p_0).
\]
Passing to the ordinary difference costs at most \(32(16a+6a)|u|\), by the Hessian bound. For the extended dispersion \(\nabla d_\alpha\) differs from \(\nabla d(\alpha)\) by at most \(7\cdot192h\) everywhere, as in (R10). Thus use \((7\cdot192+3\cdot32)h|u|\) there. Both costs fit within \(H|q|/2\). The same proof with limits covers points in closures. For \(|q|>H\), use \(|u|\le6a\), hence \(|v|\ge .99|q|\) and the gradient bound of three on both models.

Consider free integrals over subintervals of a common interval of length \(1\le s\le r^{-2}\), translating time to \([0,s]\) by conjugation. Use groups of transverse lengths \(Q=1/s,2/s,\ldots\) through the first \(Q\ge6a\), including smaller lengths in the initial group. For a free integrated group \(X_Q\) use the second norm of (P4) restricted to the neighborhood in the plane, or summed per period on the selected copies as in §5.1 of uniform.md. Include expectations in squared norms on the copies. If \(\nu_Q\) denotes the root square mass of the group, the two bounds we use are
\[
     \|X_Q\|_2\ \le\
           2^{18}\nu_Q\min\!\left(\sqrt{s/Q},\,\frac{1}{Q\sqrt H}\right).
                                                                    \tag{Js6}
\]
The first entry of the minimum holds also on the unrestricted disk and all copies. The usual slope bounds (S8), (R12) give it directly, with the initial group using the time bound. On the extensions the selected set only restricts the \(\alpha\)-integral at fixed \(w,\eta\) in (R12). It is permissible first to drop the selection while retaining the lower bound on detuning as an indicator on each entry. The same is true for the plane.

For the initial group the second bound is immediate. If \(Q\le 2\beta\), then \(s Q\le 2/H\) and the first bound suffices, using its smaller constant \(2^{14}\) as in (F5). Otherwise \(|q|\ge|u|\ge Q/2>\beta\). The slope along \(u\) has absolute value at least \(Q/4\) on the unrestricted domain for either integral. In particular this holds under variation of the center on the extensions, using the first translation, not the shift used for (R21). In the resulting detuning variable \(y\), use
\[
                 \int_{|y|\ge H Q/4}\frac4{y^2}\,dy
                           =\frac{32}{H Q}.
\]
Together with the slope, the transverse perpendicular length at most two, period-coordinate volume 64 and the frame bounds, this proves (Js6).

## 3. Comparison of the unitaries

### 3.1. Commutators

We detail the change to (R6) and (R11). For two groups of integrated conjugates with widths \(Q,R\) and common time range \(s\), the unrestricted commutator on the copies selected in §2 has expected per-period first norm at most
\[
             2^{175}\frac{\min(1,s Q R)}{Q R H}\,\nu_Q\nu_R
                     \ \le\ 2^{175}(s/H)\nu_Q\nu_R .             \tag{Js7}
\]
This is also true in the plane for the full commutator **compressed at both ends to \(E\)**, with the raw matrices first defined on the disk of radius .82. All intermediate momenta in this compression stay within \(6a\) of \(E\) and all entries in either order of the two steps lie within the neighborhood in §2. If \(sQR\ge2^{-16}\) use just (Js6) and (P4).

Here are details for the other case. In the Taylor argument (S8) the polydisk radius \(2^{-12}/(sQ)\) gives detuning change at most \(1/(16s)\). The time integral there costs at most \(2s\) and at most \(3/|\Delta|\) in terms of the real detuning, preserving (Js6) up to a constant. In particular the Taylor coefficient of degree \(m\) in one multi-index has second norm in the neighborhood at most
\[
         2^{24}(2^{12}sQ)^m\,\nu_Q/(Q\sqrt H).
\]
In the scalar difference expansion of §4.2 of uniform.md each other group gets a transfer power of modulus at most \(R^m\). In the products of the expansion one can insert the \(16a\)-neighborhood restrictions after taking coefficients and before (P4), since the external endpoints are in \(E\) and the steps have not changed. Sum the geometric bound with \(m+1\) terms at degree \(m\ge1\) and \(2^{12}sQR<1/4\). This gives the gain \(sQR\). The frame replacement for Maxwell has the factor \(2^{12}(Q+R)\le2^{13}sQR\) in the separate product estimates, as in the proof of (R6).

On extensions there are no intermediate projections. At derivative orders one and two in \(p\), the proof of (R12) works with bounds
\[
    2^{42} sQ\,\nu_Q/(Q\sqrt H),\qquad
    2^{74}\big((sQ)^2+sQ/h\big)\nu_Q/(Q\sqrt H)
\]
by (R10) and the same slice estimate for time moments in (Js6). The copy selection is independent of this \(p\) derivative. Periodic translations of \(p\) in (R13) preserve each selected copy's norm. With \(h'=\min(R,h)\), that proof costs \(2^{20}\) times the sum of these bounds multiplied by \(h'\) and \((h')^2\), respectively. Since \(h'\le h,\ sQh'\le sQR<1\), the result is at most \(2^{98} sQR\,\nu_Q/(Q\sqrt H)\). Take the product with (Js6) and include the frame estimate as before. This proves (Js7) on both spaces. Group masks are used just in estimating free integrals, and the estimates pass by Fejér approximation as in (R11).

In the plane take the block diagonal of the compressed commutator on the good squares. To obtain the commutator with pinched generators, remove the products going through a different square. Each such product has intermediate momentum within \(\min(Q,R)\) of a grid edge. The probability for each point is at most \(4\min(Q,R)/a\), discarding the good selection for the upper bound. As in §4.2 of uniform.md, use the intermediate projection in both square norms and Cauchy–Schwarz over the mutually orthogonal external pieces. By the unrestricted slope estimate from (Js6) the error costs at most
\[
           2^{60}\frac{s}{\sqrt{QR}}\frac{\min(Q,R)}{a}
                            \,\nu_Q\nu_R
                \le 2^{76}(s/H)\nu_Q\nu_R.
\]
All external squares here are strictly inside the outer disk, with all relevant intermediate points there as well. Discarding the good selection at this step is legitimate because the unrestricted entries do not depend on the grid.

There are at most \(4\ell\) groups at a time. The first recursion of §4 of uniform.md, first summing over group pairs and then over at most \(4\ell\) subdivisions in depth, therefore gives
\[
 \mathbb E\|(U^a_I-Z^a_I)E\|_1+
 \mathbb E\|\mathcal U_I-\mathcal Z_I\|_{1,\mathrm{per,sel}}
                         \le 2^{210}\ell^3 e^2 S/H .             \tag{Js8}
\]
Here the \(Z\)'s are the single exponentials of \(i\sigma e\) times the free integrated perturbations on \(I\), and the last norm sums over the selected copies. The leaves of length \(s\le1\) have cost at most \(2^{20} e^2 s^2\), by the mass and sup bounds.

### 3.2. Restriction to the windows

Let \(J\) denote the window map with the formula of (R9) on the whole disk. It is a contraction and is isometric on \(E\). In the full transverse square norm we have
\[
       \mathbb E\|(\mathcal B_I J-J B_I^a)E\|_2^2
                 \le 2^{130}\ell^2\left(\frac S H+
                                      \frac{1}{\phi^2 H}\right), \tag{Js9}
\]
where the two \(B\)'s are the integrated free perturbations in (Js8). Use (R16) for restriction of a selected copy to its window. At \(S\le1\) use just the length and sup bounds. For \(S\ge1\), on an input in \(E\) a transfer with \(|u|\le h\) preserves all coefficients on each copy where the input or output window is nonzero, by the doubled region in (R9). If the transfer stays in the same grid square, the only difference comes from the windows, costing the factor \(2^8|u|^2/h^2\) in squared norm per entry summed over copies. For a crossing use the probability \(4|u|/a\) with the unrestricted real slope estimate \(2^6 S/|u|\) for \(u\ne0\), costing at most \(2^{26} S/H\) after summing entries. For \(|u|>h\) take the two terms separately by (Js6) and (R16). In particular all extended terms here only need the selected copies, since the window on the input has to be nonzero. The zero transverse transfer has no difference.

More explicitly, for each group in (Js6) at \(s=S\), apart from the crossing cost just treated we can use (Js6) times \(2^6\min(1,Q/h)\) in second norm. This gives the bound \(2^{24}\nu_Q/(h\sqrt H)\) per group. If only the unrestricted slope is used for \(Q\le2\beta\), its square times the window factor is also sufficient since \(Q/h^2\le2^{49}/H\) there. These estimates and \(h=2^{-24}\phi\) prove (Js9). Time translation in this comparison uses the free groups on both sides, which intertwine on \(E\).

Apply (R16) to the full difference of unitaries on the selected copies, using (Js8) in the second norm by (P4) and the operator norm bound of two. Similarly use the first term of (Js8) on the grid. The difference of exponentials across \(J E\) costs at most \(e\) times the norm in (Js9) before squaring, by the one-step estimate in (R18), since \(E\) commutes with the pinched generator. This gives
\[
 \left(\mathbb E\|(\mathcal U_I J-J U^a_I)E\|_2^2\right)^{1/2}
       \le 2^{120}\ell^2(e/\sqrt H)(\sqrt S+1/\phi).
\]
On the union of the other indicated squares use the bound two in operator norm, hence second norm at most \(2\sqrt{8\pi P}\). Finally, on input \(I_i\) the difference between \(U^a_I\) and the actual sector propagation costs at most \(2^{265}\ell^8 e\sqrt{S/H}\) in root mean square. Indeed compare each to the unpinched disk by (T1), with one coarse partition separating out \(I_i\) and the other at scale \(a\), then restrict the input. The first partition gives exactly the actual dynamics on \(I_i\). The time range is within \(T_0\) of (T1) because \(t\ge 2^{1500}e^2\). This proves (Js4).

## 4. Interactions and counts

Use the dyadic spectral windows of (R4) through the first width at least one. For maximum width \(\lambda_0\) use
\[
                T=\min(r^{-2},1/(4\lambda_0)).
\]
The tail norm is at most \(4e/\sqrt t\). Equal-sign pairs are covered by (T9), using time \(1/(4\lambda_0)\) there. Each such pair of spectral windows costs at most \(2^{455}\ell^{16} e^2\) in the weighted squared and first norms.

For opposite signs group the signal as in (R3) using the fixed bottom \(r\). The bottom costs at most \(2^{10}e^2r^2/t\le2^{10}G\) in weighted square simply by (P6), using the area bound \(4r\) in second norm. On any higher angular band \(\phi>H\), use the sharp-square proof (T10) on the whole signal without radial grouping, so \(\nu\le1\). Summing all transfers in that calculation uses only their total squared mass. The endpoint error has expected square at most \(2^{530}\ell^{16}e^2 S/\phi\) at half-length \(S\) by (T1), as in (T13). Hence by (S15) the expected first cost per split is at most \(2^{340}\ell^8 e S/\sqrt H\), since the integrated signal costs at most \(2^{65}\sqrt S\) in root mean square.

On \(r<\phi\le H\) use the extensions of §1 with the signal (R19), still with full \(V\) in that signal. Then
\[
       \left(\mathbb E\|\mathcal Y(S)\|_2^2\right)^{1/2}
                   \le 2^{65}\min(\sqrt S,S\phi).
\]
This is (R20), since the derivative of the perturbation in (R21) costs at most \(9\cdot2^{13} e \le\phi/64\) after the generator cutoff. The full operator on each copy is used in this estimate. No selection by the good squares is made in the contour argument. By (Js4), (S15) and Cauchy–Schwarz in all translations, each split therefore costs in expected first norm at most
\[
              2^{400}\ell^{10}S\left(e/\sqrt H+H\sqrt P\right).
\]
In fact \((\sqrt S+1/\phi)\min(\sqrt S,S\phi)\le2S\), and \(\phi\le H\).

Stop at lengths at most one where both comparisons cost at most \(2^{16}e S^2\) in first norm by the integral equation and approximate-model and sector sup bounds. For clarity one can take the difference from free conjugation on each side of (S15) before restriction, in second norm, then use the bounded trace mass of the actual sectors after restriction. The instantaneous signal has second norm at most 8, and the two free terms agree. The \(4\ell\) levels and (R4) now give weighted first cost at most \(2^{410}\ell^{11}G\) per angular band and window pair. In weighted square the fine integral term costs at most
\[
             2^{140} e^2/(\lambda_0 T)
                \le 2^{144}(e^2+e^2r^2/t)\le2^{146}G
\]
by either second-norm estimate. This works also when \(T<1\), using the same splitting and only the direct comparison.

Thus the cylindrical estimate (R2) holds with expected squared and first costs at most \(2^{500}\ell^{24}G\) each, summing over at most \((4\ell)^3\) band and window choices by the triangle inequality, on roots for the squared costs. The chart and weight transfer in §7 of transport.md applies verbatim with \(e^2 N\) there replaced by \(G\) and with this larger \(t\). To spell out the budgets, \(G\ge e^2\) and \(e/\sqrt t\le2^{-750}\ell^{-24}\). The diagonal comparison by (S18) at threshold \(2^{-80}\ell^{-2}\) costs integrated rank at most \(2^{264}\ell^{14}e^2\). The cross truncation threshold \(2^{-100}\) costs at most \(2^{720}\ell^{24}G\) in expected integrated rank, allowing \(2^{206}\) for the multiplier on squared costs and \(2^{103}\) for first costs, and the small norms of (S18) and the tail fit within half the threshold. The graph maps have norm at most \(2^{10}\) modulo integrated rank \(2^{265}\ell^{15}e^2\) each. Summing over at most \(2^{54}\) ordered pairs leaves operator norm at most \(2^{-26}\) and expected integrated rank at most \(t/8\), also for the larger weights \(|C_i|+16t\). In particular (I2) holds. The trial count loss is at most \(2^{27}(2^{22}t^2+2^{264}\ell^{14}e^2)<t\). The argument from (S21) then gives (Js3).

## 5. From sparse transfers to a minimum volume

Use the mean normalization of index.md, its \(v'\) and its shortest direct length in the normalized coordinates. We have \(\delta/2\le e\le4\delta\). For \(0<\delta\le2^{-12000}\), §5 there gives a shortest length at least \(2^{-502} e^{-5/6}\) and \(v'\ge2^{-1600} e^{-5/2}\). If \(v'\ge e^{-78/31}\), (Js1) follows from the final comparison of \(N\) and \(v'\) there. Otherwise choose
\[
         H=(e^2/v')^{1/7},\qquad r=e/\sqrt H .
\]
These obey \(e^{20/31}\le H\le 2^{230} e^{9/14}<2^{-80}\), \(2^{40}e\le r\le H\). In particular \(H\ge e^{2/3}\).

The number of reciprocal vectors of length at most \(H\) is at most \(2^{10}v'H^3\). Indeed the ball of radius \(1/H\) in the direct variables projects into the period torus without overlap, since the shortest length is greater than \(2/H\). Call its volume \(B\). Against each indicated reciprocal exponential its indicator has unnormalized integral of modulus at least \(B/2\), by the real part since \(|q\cdot x|\le1\). By orthogonality on the cell the sum of squared integrals against all these exponentials is at most \((2\pi)^3 v' B\). This proves the count. Each band in (Js2) has measure fraction \(4H\) by spherical slicing. Consequently
\[
  P\le 2^{12}v'H^4,\qquad
  G\le 2^7 e^2/\sqrt H=2^7 e^{13/7}(v')^{1/14}
          \le2^7 e^{52/31},
\]
using \(v'H^7=e^2\). In particular \(t<e\). More generally the same calculation with \(v'\le e^{-8/3}\) gives
\[
             w\le2^{1520}\ell^{48} e^{13/7}(v')^{1/14} .        \tag{Js10}
\]
For larger \(v'\) this width bound follows already from (R1), as the right hand side dominates \(2^{410} e^{5/3}\).

For the index apply (I9) using (I2) with our \(t\le 2^{1507}\ell^{48}e^{52/31}\). The same argument as in §5 of index.md now shows that every direct period of the lattice has length at least
\[
                    2^{-901}\ell^{-24}e^{-26/31}
\]
in the normalized variables. Indeed, if shorter, using a multiple if necessary, at lengths \(R,2R\) we have \(2^{10}\le R\le 2R\le 2^{-900}\ell^{-24}e^{-26/31}\) and \(2eR\le2^{-100}\). At either length \(L\), multiplication by \(L^2\) in (I9) gives an upper bound \(2^{60+1507-1800}+2^{320-1800} e^{10/31}\ell^{-44}<2^{-8}\), contradicting the two-length estimate. Packing balls of half this radius bound on length and dividing by \((2\pi)^3\) gives \(v'\ge2^{-2720}\ell^{-72}e^{-78/31}\). Using \(b=N\ge v'\), \(e\le4\delta\) and \(\ell\le2\log_2(2/\delta)\) proves (Js1).

## 6. Checks and limitations

**Numerical.** The tests in scripts/check_sparse.py with stored output check the band enlargement and the detuning on ordinary and clipped dispersions, square pinching errors, a good projection in the unitary comparison, the slope integrals with the central interval removed, cost estimates, the ball transform and lattice count, and exponent balances. See also the scripts for the three proofs used above.

**Heuristic / failed approaches.** Directly dropping all the nonresonant transfers in the one-sign dynamics would lead to a larger cost at small \(\beta\). Keeping them in the extended model permits the use of the window displacement, leading to \(1/\phi\) in (Js4). Estimate (Js10) improves the width power for \(v'\le e^{-8/3+\epsilon}\) with fixed \(\epsilon>0\). It gives no improvement of the unrestricted \(5/3\) power when volumes are allowed to be arbitrarily large.

**Sources.** No further results from outside the submission are used.
