# Necessary excitation on the angular scale of the construction

**Proved.** In an optimal-order gap, directions with very little Fourier mass near backscattering can occupy only a small fraction of the circle, even with angular resolution a fixed multiple of \(\epsilon^{2/3}\). The constants can depend on the allowed exceptional fraction and the width threshold. The estimate counts excited harmonics close to radius two alone, even when there are arbitrary additional slow modes. We use a smooth multiplier inside a single strip and estimate how far it moves under one-sign propagation.

## 1. The critical angular scale (proved)

Normalize at a gap midpoint as in [NOTES.md](NOTES.md) with \(a=1+\delta/2,\ \epsilon=\delta/(2+\delta)\). Use any orthogonal coordinates \(q=(u,v)\) for the resulting reciprocal vectors. Write \(d(p)=\sqrt{1-p^2}\).

**Theorem C.** Suppose the gap in TE, TM or their union has relative width \(w\ge \lambda_*\epsilon^{4/3}\). Choose
\[
 \begin{gathered}
 0<\lambda_*\le1,\qquad 0<\eta\le .001,\qquad
      k=\frac{2^{1000}}{\eta\lambda_*},\qquad 0<\epsilon\le k^{-1000000},\\
        h_*=k^{10000}\epsilon^{2/3},\qquad D=k^{2048}\epsilon .
 \end{gathered}
\]
Then the exceptional set
\[
    \mathcal E=\left\{x\in[-.005,.005]:
           \sum_{\substack{|u-2x|\le10h_*\\ |v-2d(u/2)|\le D}} |V_q|^2
                            \le k^{-1100} h_* \right\}
                      \quad\text{has length at most }\eta .         \tag{F1}
\]
The labels (F1)–(F8) below are local to this file. The smallness hypothesis guarantees \(D,h_*<10^{-10}\). Since \(||q|-2|\le |v-2d(u/2)|\), this conclusion uses radial thickness \(O(\epsilon)\). The angular width is \(O(h_*)\) by the Lipschitz parametrization of that arc. Rotation gives the assertion in any direction. By [directional.md](directional.md) one also has an inverse-mass estimate at coarser resolutions.

**Consequences.** Choose a maximal \(12h_*\)-separated set of points in the complement of \(\mathcal E\) in the indicated interval. There are at least \(1/(4000 h_*)\) such points, by covering length at least .009 with intervals of length \(24 h_*\). The transfer sets in (F1) for these points are disjoint, and each accounts for more than \(k^{-1100} h_*\) of the squared Fourier mass. In particular, deleting **any** \(\lfloor1/(8000h_*)\rfloor\) harmonics leaves squared mass at least \(k^{-1100}/8000\) in \(||q|-2|\le D\). Also the sum of absolute coefficients in this annulus is at least \(k^{-550}/(4000\sqrt{h_*})\).

For a nonzero period of length \(R\) in the scaled coordinates take the transverse axis in its direction. Every excited \(u\) lies in \((2\pi/R)\mathbb Z\), since translation multiplies each Fourier coefficient by its corresponding phase. In \(|u|\le.02\) there are at most \(1+.04 R/(2\pi)\) such values. The disjoint intervals just found thus give length at least \(10^{-3}/h_*\) in physical midgap wavelengths, using the conversion \(R/(2\pi\sqrt a)\). This bound is for optimal-order gaps. See also [area.md](area.md) for the stronger area requirement. In the supplied scalar `wg3-lower2d/complexity.md`, (N2) allows either directions of small modes or directions near backscattering. The proof here forces many substantial packets of actually excited backscattering modes in both polarizations. It assumes no complexity assertion from that file.

## 2. A projection estimate for the coupled strips (proved)

Use the notation and setup of directional.md §2 with one center \(p_i=0,\ r=.01\), \(b\) uniform on \([.01,.02]\). We recall
\[
   t=2^{-14}\lambda_*\epsilon^{4/3},\quad
   \widetilde L=L-\epsilon W,\quad D_t=|L|+t,\quad
   K=-\epsilon D_t^{-1/2} W D_t^{-1/2},\qquad
   \mathcal P={\bf1}_{(-4t,4t)}(\widetilde L).
\]
On these two strips set
\[
 Q_R={\bf1}_{\{|L|\ge Rt\}},\qquad
 n_\nu(Z)=\mathbb E_b\mathcal T({\bf1}_{(\nu,\infty)}(|Z|)).
\]
Let \(A,B\) be the least powers of two at least \(k^{16},k^{128}\), respectively. The following bounds will suffice:
\[
             n_{1/8}(Q_A K)\le k^{-5}t,\qquad
             n_{k^{-11}}(Q_B K)\le k^{-35}t .                    \tag{F2}
\]
For both \(R=A,B\) at the respective threshold \(\nu\), the estimate from [strip.md](strip.md) §2 restricted to these output windows is
\[
     n_\nu(Q_R K)\le
       2^{180}\nu^{-2}\frac{\epsilon^2}{\sqrt{Rt}}(1+\log_2 R).
\]
Here are details of the restriction. The tail beyond the whole list has norm \(\le2\epsilon/\sqrt t\le\nu/4\). The restricted pairs have \(M=\max(a',c')\ge Rt\) for their two widths \(a',c'\). Use the two estimates of directional.md §6 with \(m_i=l_T=a_i=1\), allowing \(2^{140}\epsilon^2/\sqrt M\) in each bound. For this fixed \(r\), one uses all transfers as a single group for all times. In the proof of (D15) one may use \((S/r)\log_2(2+S)\le500 S^{3/2}\) at \(S\ge1\) and the direct comparison at shorter times, so there is no \(l_T\) loss. The bounds in (D11) then follow by (D14)–(D16) and summing \(R_0^{-1/4}\) over all nonbottom bands, with the direct bottom estimate. At \(T\le1\) use the direct time bound on the entire signal as there. Cut the two resulting operators at \(\nu/4\) in place of \(1/32\). The sum of \(1/\sqrt M\) over these pairs is at most \(64(1+\log_2 R)/\sqrt{Rt}\). This proves the estimate and (F2), since \(\epsilon^2/t^{3/2}=2^{21}\lambda_*^{-3/2}\).

We need a small count for \(\mathcal P\) itself. The physical gap gives
\[
                        \mathbb E_b\mathcal T(\mathcal P)\le k^{-4}t .
                                                                    \tag{F3}
\]
To prove it, intersect its range with the condition that \(D_t^{1/2}y\) avoid the right singular space of \(Q_A K\) above \(1/8\). Use \(\mathcal Q\) for the projection onto this intersection. The integrated dimension loss is bounded by the first part of (F2). For \(y=\mathcal Q y\),
\[
 \begin{split}
 \|D_t^{1/2}y\|
   &\le \sqrt{2At}\,\|y\|+\|D_t^{-1/2} Q_A L y\|+\sqrt t\,\|y\|\\
   &\le (\sqrt{2At}+5\sqrt t)\|y\|+\tfrac18\|D_t^{1/2}y\|.
 \end{split}
\]
As for (D7) this gives \(\mathcal Q\le100 A t D_t^{-1}\). The residual inequality \(\epsilon\|Cy\|\ge t\|y\|\) on \(\mathcal P\) and (D8) in directional.md apply since (D1) holds here. Thus
\[
 t^2\mathbb E_b\mathcal T(\mathcal Q)
              \le100 At\cdot 2^{40}\epsilon^3\log_2(2/\epsilon)/r .
\]
Combining gives (F3), using \(2^{80}A\epsilon^3\log_2(2/\epsilon)/t^2\le k^{-10}\) by taking logarithms at \(\epsilon=k^{-1000000}\) and decreasing \(\epsilon\).

## 3. Propagation across an angular cutoff (proved)

Write \(H=H_-\) on the minus strip, and let
\[
         E={\bf1}_{\{|H|<t\}},\qquad E'={\bf1}_{\{|H|<t/2\}}.
\]
For a real multiplier \(0\le\beta(p)\le1\) of Lipschitz constant \(\le1/h_*\) the estimate we need is
\[
         \mathbb E_b\|(1-E)\beta E'\|_{\mathcal T,2}^2
                                   \le k^{-1500} t .              \tag{F4}
\]
First bound the transverse commutator \([e^{-ilH},\beta]\) for \(0\le l\le 8/t\). Use \(n=\lceil k^{4000}\rceil\) time steps of length \(S=l/n\). As in (U12), in each step approximate the unitary by the free step times \(\exp(-i\epsilon B_{[0,S]})\), where \(B_{[0,S]}\) integrates the free conjugates of \(B_{--}\). In mean transverse 1-norm the error over the product is at most
\[
                          2^{70}\epsilon^2 l^{3/2}/\sqrt n .
\]
Indeed this is the trace estimate before the change to squared norm in the proof of (U12), with the fixed interval modification of §2, summed over steps by unitarity. At \(S\le1\) use the norm bound \(\epsilon^2 S^2\) and the strip trace at most one. The commutator of this error with \(\beta\) has mean squared 2-norm bounded by eight times the displayed bound, by (U1) and the difference of unitaries having norm at most two.

For the approximating step, the free group commutes with \(\beta\). The exponential commutator has 2-norm at most \(\epsilon\|[B_{[0,S]},\beta]\|_2\) by integration between unitary factors, and
\[
                    \|[B_{[0,S]},\beta]\|_2^2\le 8S/h_* .
\]
In fact for each transfer \(u\ne0\) the time factor has squared integral in transverse momentum \(\le8S/|u|\) by the detuning derivative in (U10). The multiplier difference squared is \(\le\min(1,u^2/h_*^2)\le |u|/h_*\), and is zero at \(u=0\). Sum against \(|V_q|^2\). Summing the commutators of the \(n\) steps in norm, then squaring and including the first error yields
\[
     \mathbb E_b\|[e^{-ilH},\beta]\|_2^2
       \le 2^{80}\epsilon^2\big(t^{-3/2}/\sqrt n+n/(th_*)\big)
       \le k^{-1500}.                                             \tag{F5}
\]
Here \(\epsilon^2/(th_*)=2^{14}/(\lambda_* k^{10000})\).

At each fiber, expand in an eigenbasis of \(H\). If \(|x-y|\ge t/2\), the mean of \(|e^{-ilx}-e^{-ily}|^2\) over \(0\le l\le 8/t\) is at least one by integrating the cosine. Consequently the left side of (F4) is at most the mean over \(l\) of \(\mathbb E_b\|[e^{-ilH},\beta]E'\|_{\mathcal T,2}^2\). This is \(t\) times the mean of the left side of (F5) by the one-sided identity of (U2). Indeed multiplying the commutator on the left by \(e^{ilH}\) restores independence of the common axial coordinate. This proves (F4).


## 4. Testing from a set of underexcited directions (proved)

Assume \(|\mathcal E|>\eta\), and take
\[
 \beta(p)=\max(0,1-\operatorname{dist}(-p,\mathcal E)/h_*),
 \qquad U=E\beta E'/\sqrt2,\qquad U_1=D_t^{1/2}U/\sqrt t .
\]
The exceptional set is measurable, since only finitely many transfers can enter its definition. Both maps have norm at most one. By (U2) and (F4),
\[
 2\mathbb E_b\mathcal T(U^*U)
    =t\,\mathbb E_b\int_{-b}^b|\beta(p)|^2\,dp
                    -\mathbb E_b\|(1-E)\beta E'\|_{\mathcal T,2}^2
       \ge t(\eta-k^{-1500}).
\]
Consequently, with \(\tau_0=\sqrt\eta/4\),
\[
      n_{\tau_0}(U)\ge\eta t/4,                                   \tag{F6}
\]
since \(\mathbb E_b\mathcal T(E')\le.04t\), and singular values at most \(\tau_0\) contribute at most \(.04t\tau_0^2\) to the trace of \(U^*U\).

We claim that
\[
                    n_{2k^{-11}}(K U_1)\le k^{-4}t.              \tag{F7}
\]
Here is why this suffices. Work on the right singular subspace of \(U\) above \(\tau_0\) and put \(x=U f\) for a vector \(f\) in it. Impose the following three linear constraints:

* \(x\perp\operatorname{ran}\mathcal P\).
* For \(y\) given by inverting \(\widetilde L\) on the complement of \(\mathcal P\) on \(x\), the vector \(D_t^{1/2}y\) avoids the right singular space of \(Q_A K\) above \(1/8\).
* \(f\) avoids the right singular space of \(K U_1\) above \(2k^{-11}\).

The total dimension cost integrated over the fibers and \(b\) is at most \((2k^{-4}+k^{-5})t\) by (F2),(F3),(F7). This is less than (F6). Thus on some fiber for some \(b\) these conditions hold for a nonzero \(f\). We have \(\|x\|>\tau_0\|f\|\), \(\|y\|\le\|x\|/(4t)\). As in §2,
\[
 \tfrac78\|D_t^{1/2}y\|
      \le(\sqrt{2At}+\sqrt t)\|y\|+t^{-1/2}\|x\|,
 \qquad
 \|D_t^{1/2}y\|\le5\sqrt{A/t}\,\|x\| .
\]
Since \(K\) is self-adjoint and \(x\) lies in the \(|L|<t\) window,
\[
 \begin{split}
  \|x\|^2
   &=|\langle x,\widetilde L y\rangle|\\
   &\le t\|x\|\|y\|+\sqrt t\|K U_1 f\|\,\|D_t^{1/2}y\|\\
   &\le\big(\tfrac14+10 k^{-11}\sqrt A/\tau_0\big)\|x\|^2
          <\|x\|^2 .
 \end{split}
\]
This proves (F1) subject to (F7).

## 5. Counting the interactions of the test vectors (proved)

For (F7) discard the right singular space of \(Q_B K U_1\) above \(k^{-11}\), at integrated cost at most \(k^{-35}t\) by (F2) since \(U_1\) is a contraction. The rest of the operator is
\[
 (1-Q_B)K U_1
   =-\frac{\epsilon}{\sqrt{2t}}\,
         D_t^{-1/2}(1-Q_B)B_{+-} E\beta E'.                      \tag{F8}
\]
There is just one input window \(E\), and the signal acts from minus to plus. Set \(F=k^{512}\epsilon^{2/3}\). Split \(B_{+-}\) at the angular cutoff \(\psi(|p+p'|/F)\) as in [area.md](area.md) §2. We first bound the part beyond the cutoff, and then handle the initial cutoff. Throughout, elementary scale comparisons used below are
\[
 \frac{\epsilon^2}{t^{3/2}}\le k^2,\qquad
 \frac{\epsilon^2 F}{t^2}\le k^{515},\qquad
           Bt\le\epsilon,\qquad 2F^2\le\epsilon,\qquad F<h_*/2 .
\]

### 5.1. Larger angles

On the input window \(E\) one may use the blocks of the original \(K\) followed by \(U_1\). The output windows below \(Bt\) have widths \(M=t,2t,\ldots,Bt\), and take \(T=1/(4M)\). For the successive differences at \(\phi=2^j F\), \(j\ge1\), through the first \(\phi\ge.04\), we have \(\phi\sqrt T\ge k^{447}\). Use (D13)–(D16) with all transfers as one group of mass at most one. Exactly as for (A6) of area.md, summing \((\phi\sqrt T)^{-1/4}\) costs at most \(8 k^{-447/4}\). Thus for the resulting split of the weighted block the mean squared full 2-norm and the mean full 1-norm of the respective parts are each bounded by
\[
                 2^{150}\epsilon^2 k^{-110}/\sqrt M .
\]
This includes multiplication by \(U_1\) on the right, by the ideal bound. In summing over the output widths the squared norms add for the first piece and one may use the triangle inequality for the second. The sum of \(1/\sqrt M\) costs at most \(4/\sqrt t\). This gives bounds of \(k^{-100}t\) for each of the two pieces in their respective measures.

### 5.2. Initial cutoff, far from the circle

In the cutoff matrix write \(X_{\rm far}\) for the part with \(|v-2d(u/2)|>D\), and \(X\) for the rest. Both matrices are bounded as the latter has finitely many transfers. Each has squared transverse 2-norm at most \(2F\), by the input length per transfer. As in [energies.md](energies.md) §3 at \(s=0\), filter \(X_{\rm far}\) by \(\Psi(\mathcal D(0)/(Bt))\) with \(\Psi\) from (A7) of area.md. This leaves the block between \(E\) and the output below \(Bt\) unchanged. Here \(\mathcal D(0)\) acts on the Hilbert space of transverse kernels by the two one-sign operators, with free diagonal \(v-d(p')-d(p)\). Its bounded perturbation has norm at most \(4\epsilon\). The diagonal on the indicated support has modulus at least \(D-2F^2\ge D/2\) by evenness and Taylor. For vectors in the range of the filter, restriction to this support thus costs at most \(2(13Bt+4\epsilon)/D\) in norm by applying the diagonal. Taking adjoints gives the filtered transverse norm bound
\[
          \|\Psi(\mathcal D(0)/(Bt))X_{\rm far}\|_2
                  \le \frac{2(13Bt+4\epsilon)}{D}\sqrt{2F}
                  \le k^{-1900}\sqrt F .
\]
By the one-sided (U2) with the input \(E\), the corresponding mean squared full 2-norm of (F8) is at most \(\epsilon^2 k^{-3800}F/t< k^{-100}t\).

### 5.3. Initial cutoff, close to the circle

In the contribution of \(X\), write \(E\beta E'=\beta E'-(1-E)\beta E'\). For the error use (U2) on the output and (F4). By Cauchy–Schwarz and (U1) its mean full 1-norm in (F8) is at most
\[
        \frac{\epsilon}{t}\,(4Bt F)^{1/2}(k^{-1500}t)^{1/2}
                          \le k^{-100}t.
\]
For the principal part the operator \(X\beta\) has entries only where \(-p\) is within \(h_*\) of some \(x\in\mathcal E\), \(|p+p'|\le2F\), and \(p'=p+u\). Thus \(|u-2x|\le4h_*\). Choose a maximal \(h_*\)-separated subset of \(\mathcal E\), of size at most \(2/h_*\). The transfer sets of (F1) for these points include all the transfers in \(X\beta\), so the sum of \(|V_q|^2\) on these transfers is at most \(2 k^{-1100}\). By the input length per transfer,
\[
                        \|X\beta\|_2^2\le4k^{-1100} F .
\]
Apply (U2) with \(E'\). The principal part in (F8) costs at most \(4\epsilon^2 k^{-1100} F/t\le k^{-100}t\) in mean squared full 2-norm.

Finally exclude right singular subspaces of each of the five pieces of §§5.1–5.3 at \(k^{-11}/8\). Their combined integrated count is at most \(5\cdot64 k^{22} k^{-100} t\) by the two ideal estimates. The auxiliary shifts of §5.1 can be averaged after the singular-count inequality, since (F8) itself is independent of them. This proves (F7), including the earlier cost \(k^{-35}t\), and completes the proof.

## 6. Checks and limitations

**Numerical.** [arcs.py](scripts/arcs.py) checks the propagation estimate, the spectral leakage and singular exclusions, the two bounds after splitting the input, the angular cover and the power margins ([output](output/arcs.txt)). The time estimates, weights and filter used here are also tested by the scripts of strip.md, directional.md, area.md and energies.md.

**Open.** The exceptional length can be made arbitrarily small at the expense of the constants. The proof permits individual missing directions, and it permits the required mass in one transfer interval to be spread over many small harmonics. It gives no normalization-independent lower bound on an individual Fourier coefficient.

