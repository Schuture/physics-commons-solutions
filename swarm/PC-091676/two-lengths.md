# Transport from two local window lengths

**Status. Proof.** This is a second deterministic input theorem. It uses only ordinary **scalar zeros** at a single mesoscopic scale, together with a check on total intensity. For a finite record it suffices to scan with two lengths \(k b,(k+1)b\) at stride \(b\). It requires a power law for the measurement error averaged over windows. The exponent can be arbitrarily small. The theorem with macroscopic input windows in [transfer.md](transfer.md) requires no rate. Both concern actual NLS solutions, including radiation. There is no assumption on the way they were made.

The idea is to recover long scalar log transmissions from overlapping shorter ones by a two by two minor identity. In a subtraction of measured logs the terms at the internal ends nearly cancel. Tracking the **first difference** in the window length avoids a multiplicative growth of the error at every doubling. Small spectral regions where this cancellation argument fails are treated by a uniform mean oscillation bound on positive parts of analytic logs. This step and the spatial averaging are essential. We have no pointwise lower bound on an individual measured transmission.

## 1. A sufficient local test

Take a target of §1 of [proof.md](proof.md) as in [transfer.md](transfer.md). Fix \(c>0\) so that \(1-K f_0(X,z)\ge c\) everywhere in the upper half-plane. The lower bound on \(S\) suffices, decreasing it if needed. Indeed \((1-c)\eta-Gf_0(X)\) is harmonic off \(S\), nonnegative on \(S\) and zero on the real line, with nonnegative lower limit at infinity by the kernel bound. Take \(c\le1\) and an integer \(k\ge 8/c\).

The transmitted \(L^2\) record is supported on \([-CL,CL]\) with \(C\) fixed, as is the target in the corresponding coordinates. Extend the waveform by zero. Choose \(b=L^\alpha,\ 0<\alpha<1\), or any comparable length. Use **all** intervals
\[
         I=[j b,(j+i)b],\qquad j\in\mathbb Z,\quad i=k,k+1.            \tag{U1}
\]
Only \(O(L/b)\) have nonzero data. Fix \(0\le\chi\le1\) continuous with compact support \(D_0\Subset\mathbb H\), equal to 1 on a neighborhood of \(S\). Define a measured and a target density, as measures on \(D_0\), by
\[
      m_I^{\rm obs}=|I|^{-1}\sum_{a_I(w)=0}\chi(w)\delta_w,\qquad
      m_I^0(dz)= |I|^{-1}\int_I f_0(x/L,z)\,dx\,dA(z) .
\]
Count multiplicities. The distance \(\|\cdot\|_{\rm BL}\) tests against real functions on \(D_0\) with supremum and Lipschitz constant both at most 1. For some \(p>0\) suppose
\[
 \begin{split}
   L^{-1}\int |q(x,0)|^2dx &\le 4\int\eta m\,dA+O(L^{-p}),\\
   {b\over L}\sum_{I\text{ in (U1)}}\|m_I^{\rm obs}-m_I^0\|_{\rm BL}
                                    &=O(L^{-p}).                        \tag{U2}
 \end{split}
\]
Here \(m\) is the full target marginal. Then the hypotheses (R2) of [transfer.md](transfer.md) hold. In particular at bounded Euler times **all** the macroscopic measured interval spectra, and the intensity, converge as in (R3)–(R4) there. This is a statement of sufficiency. It does not certify an arbitrary field from a few binned tests. The required accuracy concerns the two-dimensional spectrum on the chosen compact. One may replace the spatial average in \(m_I^0\) by its value at the middle with an \(O(b/L)\) change.

We give the proof in the deterministic form. The same conclusion in probability follows if (U2) holds with high probability, or with bounded-in-probability constants, by taking subsequences and decreasing \(p\).

## 2. From local zero measures to scalar log accuracy

For any interval write \(E_I=\int_I |q(x,0)|^2dx\) and \(S_I\) for the unnormalized transfer from left to right of the spatial Zakharov–Shabat equation. Its scalar entry \(A_I=(S_I)_{11}\) gives \(a_I=e^{iz|I|}A_I\). Thus \(|a_I|\le1\) and \(\|S_I\|\le e^{\eta |I|}\). For every interval in (U1) the function
\[
      R_I=-|I|^{-1}\log|a_I|-Gm_I^{\rm obs}
\]
is nonnegative superharmonic upstairs, by division by the finite Blaschke product of the measured zeros, using only the stated fraction of each log if \(\chi<1\). This also follows by Green decomposition. Its asymptotic coefficient at \(iY\) is
\[
       \lim_{Y\to\infty}2Y R_I(iY)=E_I/|I|-4\int\eta\,dm_I^{\rm obs}
                     =:g_I\ge0 .
\]
Indeed use the first ordered term and the elementary large-\(Y\) limit of the kernel as in (R5). The same positive superharmonic argument as for (R5) gives
\[
                    \int_{\mathbb R} R_I(\xi+i y)d\xi\le\pi g_I/2
                     \quad(y>0).                                      \tag{U3}
\]
For each of the two lengths, every spatial point except endpoints belongs to exactly \(i\) of the windows at stride \(b\). Hence \((b/L)\sum E_I/|I|\) at that length is exactly total energy divided by \(L\). The corresponding sum of the target height moments equals \(\int\eta m\,dA\). The height is a bounded Lipschitz test on \(D_0\) up to a fixed factor. Thus (U2) forces convergence of the total energy with a two-sided \(O(L^{-p})\) error and
\[
 {b\over L}\sum_{I\text{ in (U1)}}\left(
     g_I+\left|E_I/|I|-4\int\eta\,dm_I^0\right|\right)=O(L^{-p}).         \tag{U4}
\]
For all longer intervals with endpoints on the basic mesh, the same **upper** energy control in average holds in the following sense. On each elementary segment \(B=[jb,(j+1)b]\) set
\[
      t_B=\left(E_B/b-C_0\right)_+,\qquad
                     C_0=1+4k\sup_X\int\eta f_0(X,z)dA(z).
\]
Use the length-\(k b\) interval starting there to bound \(t_B\) by \(k\) times the absolute error in (U4). Thus \((b/L)\sum_B t_B=O(L^{-p})\). At any length \(l b\), averaged over starts \(jb\), the fraction in these same units for which \(E_I/|I|>C_0+1\) is \(O(L^{-p})\), uniformly in the positive integer \(l\). This follows by summing the average of \(t_B\) over each such interval.

For any interval use the **clipped** unnormalized log and its smooth reference
\[
       u_I={\log^+ |A_I|\over\eta |I|}\in[0,1],\qquad
       r_I=1-Km_I^0\in[c,1].
\]
Here \(\log^+0=0\), and \(|I|r_I\) is additive. On every fixed compact \(D\Subset\mathbb H\),
\[
       {b\over L}\sum_{I\text{ in (U1)}}\int_D |u_I-r_I|\,dA
                                                   =O_D(L^{-p}).       \tag{U5}
\]
Indeed for any measurable test \(\phi\) of modulus at most 1 on \(D\), \(w\mapsto\int_D \phi(z)G(z,w)dA(z)\) is bounded and Lipschitz on \(D_0\) with uniform constants. Integrate the derivative of the log along the segment in \(w\), using the uniform area integral bound for inverse distance, or first smooth the singularity. Thus the area \(L^1\) potential error is bounded by \(C_D\) times the BL error. Use (U3)–(U4), divide by \(\eta\) bounded below on \(D\), and clip, which cannot increase the distance to \(r_I\). This proves (U5).

## 3. A uniform spectral estimate

Fix a compact \(D\Subset\mathbb H\) now for the **output of the argument**. Choose constants \(\tau,\lambda>0\) as small as desired, independently of \(L\). There is a finite weighted area measure \(\nu\) on a larger fixed compact with bounded density there and bounded below by a positive multiple of area on \(D\), such that for **all** intervals
\[
    \nu\{|u_I-r_I|>\tau\}
        \le \lambda\int |u_I-r_I|\,d\nu+C\,1_{E_I/|I|>C_0+1}.          \tag{U6}
\]
Constants here may depend very strongly on \(\tau,\lambda\). Only existence of a fixed measure is needed. We supply details, in particular because subharmonicity does not give an arbitrary pointwise lower bound.

Take a fixed positive lower height below \(D\). Uniformly for every interval and every square \(Q\) of side at most \(d\) above this height, with \(F=|u_I-r_I|\),
\[
              \fint_Q |F-\fint_Q F|\le\omega(d),\qquad
                               \omega(d)\longrightarrow0.              \tag{U7}
\]
To see this, \(r_I\) has uniformly bounded gradient there by integrability of the inverse distance against the bounded compact density. For \(u_I\), rescale at the center \(z_0\) by \(\eta_0=\Im z_0\). The function \(g(w)=\log^+|A_I(z_0+\eta_0 w)|/(\eta_0 |I|)\) is subharmonic and between 0 and 2 in the disk of radius \(1/2\). Its Riesz measure in radius \(s<1/4\) has mass at most \(C/\log(1/(2s))\) by the circle-mean formula at the center. Subtract the log potential of its measure on radius \(1/4\). The remaining harmonic function has bounded area \(L^1\) norm and therefore bounded gradient on radius \(1/8\), uniformly. On a centered square of side \(l\ll1\) in these variables the potential from sources within \(\sqrt l\) has mean oscillation at most \(C/|\log l|\). In fact each individual log has uniformly bounded mean oscillation there by scaling to a unit square and using integrability near its pole and bounded variation away from the square. Integrate this bound against the small mass. Sources farther away contribute \(O(\sqrt l)\) oscillation by the gradient bound. Dividing by \(1+\Im w\) changes the estimate by \(O(l)\) and a fixed factor, since \(g\) is bounded. The side \(l\) is at most a constant times \(d\). Taking the absolute value of a difference costs at most a factor two in mean oscillation. This proves (U7).

Use a rectangular grid of small fixed side \(d\), covering \(D\), extending up to a root square of sufficiently large fixed height \(Y\). A neighboring pair sits inside a square of side \(2d\) above the chosen lower height, with a margin if necessary. Thus its two means differ by at most \(8\omega(2d)\), and on dyadic subdivision of a square the child and parent means differ by at most \(4\omega(d)\). If a predecessor square has mean at most \(\tau/8\), the next has mean at most \(\tau/4\), by choosing \(d\) small. In this latter square the fraction on which \(F>\tau\) is at most
\[
                     C\omega(d)\tau^{-2}\fint_Q F .
\]
Indeed use maximal dyadic subsquares with mean greater than \(\tau/2\). Their total area is at most \(2\int_Q F/\tau\), their means are at most \(3\tau/4\), and Markov on (U7) bounds the bad fraction in each. They cover almost every bad point. Choose \(d\) so the displayed coefficient is at most \(\lambda/2\).

If the energy is at most \((C_0+1)|I|\), the root itself has mean at most \(\tau/8\) for \(Y\) high enough. Indeed \(1-r_I=O(Y^{-2})\) there and \(1-u_I\le-\log|a_I|/(\eta |I|)\), so its average is \(O((C_0+1)/(dY))\) by (R5). Choose \(Y\) after fixing \(d\), possible by uniformity in height in (U7). Join the finite grid by a spanning tree of neighboring squares, starting at this root. Give a square at depth \(s\) the measure \(\beta^s\) times its normalized area. If the predecessor mean is larger than \(\tau/8\), the trivial bound for a bad fraction costs at most \(8/\tau\) times that mean. There are at most four successors per square. Choose \(\beta>0\) sufficiently small and sum. For high energy use the total finite measure as a bound. This proves (U6).


## 4. The scalar overlap identity

For entries of the unnormalized transfer write \(A(x,y)=(S_{[x,y]})_{11}\). For \(x<r<s<y\),
\[
 A(x,y)A(r,s)=A(x,s)A(r,y)
                 +(S_{[s,y]})_{12}(S_{[x,r]})_{21}.                   \tag{U8}
\]
Multiply out the three transfer matrices and use \(\det S_{[r,s]}=1\). This identity uses the full complex scalar and is exact.

We work at scales \(d=2^j b\), always with starts \(x\in b\mathbb Z\). For lengths \(l d\), introduce the unscaled log errors
\[
    R_l(x)=\log^+|A(x,x+ld)|-\eta ld\,r_{[x,x+ld]},\qquad
    p_d(x)={R_k(x)\over\eta k d},\qquad
    q_d(x)={R_{k+1}(x)-R_k(x)\over\eta d}.
\]
Here \(R_l(x)\) is distinct from the residual \(R_I\) of §2. The variables depend on the probe. Both are bounded in modulus by \(2k+1\). Define
\[
       P_d={b\over L}\sum_x\int |p_d(x)|\,d\nu,\qquad
       Q_d={b\over L}\sum_x\int |q_d(x)|\,d\nu .
\]
Their initial values are \(O(L^{-p})\) by (U5). All sums have finite support since the record and target do, and errors for intervals entirely in vacuum vanish.

Fix a start \(x\). At probes where the two input errors \(|u_I-r_I|\) are at most \(\tau\) on all lengths \(k d,(k+1)d\) inside \([x,x+(2k+2)d]\) with starts \(x+i d\), we have
\[
 \begin{split}
 p_{2d}(x)&=\tfrac12 p_d(x)
                +\frac1{2k}\sum_{i=0}^{k-1}q_d(x+i d)+O(e^{-\kappa d}),\\
 q_{2d}(x)&=\tfrac12\left[q_d(x+k d)+q_d(x+(k+1)d)\right]
                                                  +O(e^{-\kappa d}) .   \tag{U9}
 \end{split}
\]
Here \(\kappa>0\), and \(\tau\) is fixed sufficiently small depending on \(k,c\). For detail use (U8) with the two end pieces each of length \(d\), for increasing lengths \(l d,\ l\ge k+2\). Whenever the two crossing intervals of length \((l-1)d\) have unnormalized log at least \(c\eta(l-1)d/2\), their product has log at least \(8\eta d\). The magnitude of the extra term is at most \(e^{2\eta d}\). Thus the ordinary logs obey the recurrence
\[
 R_l(x)=R_{l-1}(x)+R_{l-1}(x+d)-R_{l-2}(x+d)+O(e^{-6\eta d}) .
\]
The reference cancels by additivity. Here use the ordinary log first, before clipping, and note that the divisor pertaining to length \(l-2\) is nonzero by induction. Equivalently
\[
 {R_l(x)\over\eta d}
   =k p_d(x)+\sum_{i=0}^{l-k-1}q_d(x+i d)
                 +O\left(l^2 e^{-6\eta d}/(\eta d)\right) .            \tag{U10}
\]
Indeed the difference of two successive lengths is the previous difference shifted to \(x+d\), up to one recurrence error. Sum twice. Since \(|p_d|\le\tau,\ |q_d|\le(2k+1)\tau\), the error relative to \(\eta l d\) in (U10) is at most \((2k+2)\tau+O(l e^{-6\eta d}/(\eta d))\). Take \(\tau<c/(8(2k+2))\). Each new log therefore also exceeds \(c\eta l d/2\) for large \(L\), proving the induction and inactivity of clipping. This proves (U9) by using \(l=2k,2k+2\), with \(\eta\) bounded below on the squares.

Elsewhere bound all the terms in (U9) by a fixed constant. By (U6), the integrated cost of these failures, summed over starts with weight \(b/L\), is at most
\(C_k\lambda(P_d+Q_d)+C_{\nu,k} L^{-p}\). Indeed each role in the finite list of short intervals shifts the sum over starts, and the length-\((k+1)d\) normalized error is at most \(|p_d|+|q_d|\). The energy bound after (U4) works at either length. Outside the finite range touching the record or target there is no recurrence cost. Thus, for \(d\le L\),
\[
 \begin{split}
 P_{2d}&\le (P_d+Q_d)/2+C_k\lambda(P_d+Q_d)+C_{\nu,k}L^{-p},\\
 Q_{2d}&\le Q_d+C_k\lambda(P_d+Q_d)+C_{\nu,k}L^{-p}.                    \tag{U11}
 \end{split}
\]
Here an exponentially small error on the \(O(L/b)\) relevant starts was absorbed since \(b\) grows as a positive power of \(L\). In particular the maximum of the two quantities grows by a factor at most \(1+2C_k\lambda\) per step, plus an additive \(O_{\nu,k}(L^{-p})\). The coefficient \(C_k\) does not depend on \(\lambda\) or on the size of the spectral grid. Choose \(\lambda\) so \(\log_2(1+2C_k\lambda)<p/4\). There are at most \(\log_2 L+O(1)\) steps. Hence \(P_d+Q_d=O(L^{-p/2})\) at every such scale. The use of a first difference in (U9), with absolute coefficients summing to one in its own recurrence, is what permits any \(p>0\).

## 5. Recovering the input theorem

Choose \(d=2^j b\) with \(L/(2\log L)<d\le L/\log L\). There are \(d/b\) possible grid origins modulo \(d\) among the basic starts. By averaging there is a grid with
\[
       \sum_{x\text{ on grid}}\int_D (|p_d(x)|+|q_d(x)|)\,dA
                       =O_D((L/d)L^{-p/2}) .
\]
The choice can depend on the compact \(D\). By Markov, outside probe area tending to zero both errors are at most \(L^{-p/4}\) at **all** those starts. Thus the same overlap induction (U10) holds simultaneously on all grid intervals of lengths \(l d,\ k\le l\le C_4\log L\), for any fixed \(C_4\). The linear error bound following (U10) again closes that induction, since \(\eta\) has a fixed positive lower bound and \(d\) grows. In particular, uniformly on these intervals off the excluded set,
\[
        -L^{-1}\log|a_I|=G\!\left[\int_{I/L} f_0(U,\cdot)dU\right]
                                      +o(1) .                           \tag{U12}
\]
Choose \(C_4\) large enough to span the full record and any fixed desired cut. On a grid interval enclosing all the data and the target, (U12) gives the full-line log, since vacuum extension changes no scalar transmission. This yields its local area convergence by compactness from (R5). We detail the column conclusion to avoid assuming that a particular scalar component always gives the operator norm.

Fix a slow position \(U\). Choose a subgrid of step \(k d\) with an edge approaching \(LU\) to within \(k d\), extending well beyond both ends. The subgrid and limits in the rest of this paragraph are along the sequence \(L\). Use a subsequence with the uniform bounds of (U12) holding eventually for almost every fixed probe in \(D\), possible since the exceptional areas tend to zero. Write
\[
       p_X=-L^{-1}\log\|l(LX,0)\|,\qquad \Phi_X=G F_0(X)
\]
at these grid ends, with \(l\) the left column of [transfer.md](transfer.md). We have \(p_X\le\Phi_X+o(1)\) uniformly, since \(l_1\) is the scalar from the far left. The zero-length interval at the leftmost end is trivial. If \(\Phi_B-p_B\) stays above some \(\delta>0\) at the approximating edge \(B\), choose a fixed small slow length \(r\) with \(2\eta r<\delta/4\) at the fixed probe. Partition from the exterior left end to \(B\) in a **bounded** number of steps of lengths at most \(2r\), snapping the partition to the subgrid. All positive steps are covered by (U12). For one backward step to \(A\), the adjugate identity (R16) is
\[
 e^{2iz L(B-A)}l_2(LA)=a_{AB}l_2(LB)-(T_{AB})_{21}l_1(LB).
\]
Here \(T_{AB}\) is the normalized contractive transfer. The negative log divided by \(L\) of \(l_2(LB)\) is \(p_B+o(1)\) by the gap to \(l_1\). The first term on the right then dominates since \(\Phi_B-\Phi_A\le\eta(B-A)<\delta/4\). This gives
\[
     \Phi_A-p_A\ \ge\ \Phi_B-p_B
             +2[\eta(B-A)-(\Phi_B-\Phi_A)]-o(1).
\]
It keeps the gap above \(\delta/2\) through the bounded number of steps, a contradiction at the exterior end. Thus the left norm logs converge to \(\Phi_U\), since the negative log norm divided by \(L\) is \(2\eta\)-Lipschitz in slow position. The right argument uses the adjugate transfer, whose 22 entry is again \(a_{AB}\). We obtain both column statements locally in area by (R5) and compactness, using subsequences on arbitrary compacts. Along with (U4) this proves (R2), as claimed.

### What is being tested

The two lengths are needed in this argument to fix a through-going growth rate independently of a common end error. No claim of minimality is made. One may test (U5) directly by log-modulus measurements in place of the scalar zeros condition, together with the energy control and limit used after (U4). The proof requires (U5) with a power rate on fixed compacts, not exact measurements at every probe. The squares for any fixed \(D\) can be large in number. The two-dimensional shape errors and the within-band checks in the numerical part are finite tests, not verification of this infinite sequence of hypotheses.


## 6. Does the prescribed independent launch pass this test?

**Proved.** Yes, for any fixed \(0<\alpha<1\) and fixed Lipschitz cutoff \(\chi\) as above. Choose the record strictly larger than the prescribed spatial support, as in the transmitter estimates. For \(L\) large, a window in (U1) intersecting a record endpoint is entirely in a tail. The tail mass is exponentially small there with high probability by §1 of [coherent.md](coherent.md), so testing above any fixed height on that window is harmless by (E4) of [edges.md](edges.md). The total energy has a power error by the full-line identity and concentration of the independently sampled heights, including exponential tail truncation. On the other windows apply (S1) of [short-windows.md](short-windows.md) simultaneously by a polynomial union bound. On a fixed compact containing a neighborhood of the cutoff support, the normalized scalar log differs from \(-Gm_I^0\) in area \(L^1\) by \(O(L^{-p_1})\) for some \(p_1>0\). The energy per unit length is uniformly bounded with the same high probability, by the corresponding intensity estimate. This bounds the measured counts per length on that compact by the height inequality.

Extend each bounded Lipschitz function in (U2) from \(D_0\) by the infimum of its values plus distance, then clip to \([-1,1]\). Multiply by \(\chi\) and smooth by a unit-integral smooth mollifier of radius \(L^{-p_1/2}\). The uniform error is \(O(L^{-p_1/2})\) and the Laplacian is \(O(L^{p_1/2})\) by the Lipschitz bound and cancellation of the differentiated mollifier. Testing the log error by this Laplacian and using the count bounds for the unsmoothed remainder proves the BL estimate with a positive power. All constants are uniform over the tests. Thus these local data are sufficient input to the deterministic theorem and available in the exact measured spectra of the prescribed ensemble.

