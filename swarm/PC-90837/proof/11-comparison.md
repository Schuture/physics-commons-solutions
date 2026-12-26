# XI. Matching to the ordinary square model

**Proved using the ordinary classical estimates in A–E.** We use no assertion that a quantum chain has the same continuum limit as a classical spin system. We compare two partition-function ratios after a finite number of exact integrations.

## XI.1 Reference data

Write \(Z_b^{\rm cl}(u,v)\) for the classical nearest-neighbor \(S^2\) integral on a square-grid torus of sides \(u,v\), with normalized area measure, precision \(b\) and energy \(\tfrac12\sum|d q|^2\). An additive constant per site in the energy has no effect on any assertion below. We use Sections A–E in the reference directory. Their regular observation is (VI.1), exactly [C3, (3.2)–(3.3)]. Choose the slack of E first and keep the order of choices specified in IV–X, A and D. In particular \(L\) can be taken sufficiently large for both versions of the step and \(H\) can be increased after all finite cap choices.

* There is an allowed interval \(|s|\le R_{\rm off}\), \(R_{\rm off}>4(\gamma+1)\). Put
\[
 \vartheta_j=H_j+(2\pi)^{-1}\log(H_j/H),\qquad
 b_N=\vartheta_N+s.                                         \tag{XI.1}
\]
For all sufficiently large \(H\), at every depth \(N\) the ordinary run from that initial coupling gives \(b_j=\vartheta_j+O_L(1)\) in \([H_j/2,2H_j]\), so \(|b_{j-1}-b_j|\le C_L\). The constants are bounded independently of \(H,N,s\) after fixing the offset radii. The \(b_j\) are continuous in \(s\) on each fixed finite run by C.
* At layer \(j\) the actual ordinary density obtained with observations of precisions \(b_N,\ldots,b_{j+1}\) has the representation of A with coupling \(b_j\), the **same** lift, truncation and clipping as our ordinary step, no explicit affine term, and the extra higher-order slots in (A.1). All its canonical quadratic terms are compensated. Its bulk errors have zero affine Hessian, and period corrections have the winding prices of IV. Its covering factor is one on the all-good configurations.
* There are fixed \(m,N_0\), with \(m\) divisible by any required fixed integer and exceeding any required fixed lower bound, such that for \(N\ge N_0\), \(\ell=mL^N\), uniformly for the above \(s\),
\[
 0\le 4\log Z_{b_N}^{\rm cl}(\ell,\ell)
        -\log Z_{b_N}^{\rm cl}(2\ell,2\ell)\le 2^{-10}.       \tag{XI.2}
\]
This is Section E. Use \(m\) meeting IV.1 and X.4 as well. These requirements depend on the already fixed parameters, never on \(S\).

These are only statements on the classical square. We will use the numbers \(b_j\) as **external** common precisions in VII.1. A convergence rate for a continuum-limit Schwinger function would not suffice in place of (XI.2).

## XI.2 The ordinary affine coefficient in the representation used here

The ordinary reference is also run through our Sections IV–X, starting as in V.3. Denote its affine vector in (IV.7) by \(a_h^{\rm r}\) after \(h=N-j\) steps. We claim
\[
                         a_h^{\rm r}=0 .                     \tag{XI.3}
\]
Both representations use the same ordinary observation and kinetic kernel. They need not allocate individual higher-order errors in the same way.

To see why the affine vector is intrinsic, fix \(N,j,b_N\) and compare on arbitrarily large layer squares of side \(l\), starting with the corresponding enlarged ordinary squares. The two density representations are equal there, by their exact integration of the same original weight against exactly the same sequence of observations. A constant multiplier is irrelevant. In a neighborhood of alignment there are no bad edges for either representation, every mask is on and both covering sums are one. Both densities are smooth through two derivatives there. Even equality almost everywhere implies equality of the logarithmic second derivatives on this neighborhood by continuity, since the ordinary density is strictly positive. For axis \(\mu\) take two tangent fields at a pole \(n\),
\[
                 v\cos(k x_\mu),\qquad v\sin(k x_\mu),
 \qquad k=2\pi/l,\quad v\in n^\perp,\quad |v|=1.
\]
Use the sum of the two second variations of the negative log, divided by \(l^2 k^2\). For each spin-invariant bulk term the constant tangent direction is in the kernel of its Hessian at alignment. In fact the first derivative vanishes by the stabilizer, and differentiating simultaneous rotation invariance gives the kernel assertion. Thus the two modes can be replaced by their differences from the value at the anchor on that term. Their sum of second variations after division by \(k^2\) tends to its unit affine Hessian. For example, combine the modes as \(e^{ikx_\mu}\) and remove the anchor phase. Then \((e^{ik r_\mu}-1)/k\to i r_\mu\) with bound \(|r_\mu|\). This gives a summable majorant per anchor for the canonical and free kernels. For regular errors the directions divided by \(k\) satisfy the affine slot bound of (X.8) with a fixed \(t_j^{-1}\) per slot. Thus dominated convergence applies. Winding terms can even be bounded before taking differences by \(C_{j,N} k^{-2} e^{-c_{j,N}l}\) in the normalized sum. Missing long bulk terms obey the same limit by summability. The argument is made at a **fixed** layer, so no uniformity in those two constants is needed.

For A this limit is \(b_j\operatorname{aff}_\mu(E_j^{\rm r})\), where the affine vector of the energy is taken per site, by the specified compensations. For (IV.7) it is \(b_j\operatorname{aff}_\mu(E_j^{\rm r})+a_{h,\mu}^{\rm r}\). This proves (XI.3). The reasoning is inductive. If all ordinary inputs to a step are within the caps, the new representation and its affine vector are defined by VII.1. The equalities above apply immediately, putting that output back in its cap before the next step. Thus no bound on an unconstructed trajectory is being assumed.


**Alternative with a weaker asymptotic.** For just an exponential lower bound with an unspecified polynomial power, one may instead import the ordinary square theorems of [C3]. Its (12.12) uses \(\vartheta_j=H_j-(\kappa_\infty/\gamma)\log(H_j/H)\) with a finite constant, and strict admission and the offset range are [C3, Proposition 12.3, (12.13)–(12.14)], with continuity by [C3, (5.2), proof of Lemma 12.4]. Its (XI.2) is [C3, Lemma 13.4, (13.5)–(13.6)] at aspect \((1,1)\). The density supplied by [C3, Theorem 5.1, (3.29)] uses the full kinetic kernel [C3, (3.4)–(3.8)], with compensated quadratics [C3, (3.14), (3.17)–(3.18)], normalized errors [C3, (3.23)–(3.25)] and a covering sum [C3, (3.26)] equal to one near alignment. Its aligned slope is \(b_j\) on either axis. The same two-mode proof gives \(a_h^{\rm r}=b_j((1,1)-\operatorname{aff}(E_j^{\rm r}))\), of size \(O_L(b_j e^{-c_L r})\) by the truncation bound in VI.2. It is zero initially and uniformly within the affine cap, which is all that the rest of XI uses. This route needs no new consequence about signed models from [C3]. The sharper power in XII.3 below uses the calibration in B.

## XI.3 Two scalar adjustments

Let superscripts \({\rm q},{\rm r}\) distinguish the quantum and ordinary representations. Use the same \(b_j\) throughout. The rectangular observation occurs only at the first quantum step, the ordinary observations on the two sides agree after it. Take
\[
 \delta a_h=a_h^{\rm q}-a_h^{\rm r},\qquad
 c_h=\alpha_h^{\rm q}(P_{4,h}^{\rm q})-
                   \alpha_h^{\rm r}(P_{4,h}^{\rm r}) .
\]
In particular \(c_0\) here denotes an increment, distinct from the positive direct-channel constant of IV.1. The two sequences of quartics, starting with the fixed lists in V, are defined for all \(h\) by VII.1 independently of the couplings, offsets and errors. In the quantum case the initial leading action is at \(\tau_0\), not at the variable \(\tau\) used in the actual trace. This is why the sequences do not change when the two parameters are adjusted. Their norms are bounded by \(C_L\). From VI and VII, at \(h\ge1\) their discrepancy satisfies
\[
 \|\delta P_{4,h+1}\|_\sigma\le (C/L^2)\|\delta P_{4,h}\|_\sigma
                                      +C_L\rho_0^h .
\]
Consequently for a fixed \(r_0<1\) larger than both decay factors,
\[
 \|\delta P_{4,h}\|_\sigma+\epsilon_h+|c_h|\le C_L r_0^h\quad(h\ge1).
\]
We also have \(|c_0|\le C_L\). Define the fixed vector
\[
                 A_{\rm in}=a_{\rm uv}+\sum_{h=0}^\infty c_h . \tag{XI.4}
\]
The sum is absolutely convergent. It can be used without evaluating any of its entries.

For \(b_*=S/2\) sufficiently large choose \(N\) nearest in (XI.1), in the sense that \(\vartheta_N\) is nearest to \(b_*+\operatorname{av}(A_{\rm in})\), where \(\operatorname{av}(a)=(a_1+a_2)/2\). Break any ties consistently. The increments of \(\vartheta_N\) tend to \(\gamma>0\), so \(N\to\infty\) and, taking \(H\) large,
\[
 |b_*-\vartheta_N+\operatorname{av}(A_{\rm in})|\le\gamma+1.
                                                               \tag{XI.5}
\]
Take \(|s|\le R_{\rm off}\) and \(|z|\le Z_*\) with \(Z_*>1+|(A_{{\rm in},2}-A_{{\rm in},1})/(4M)|\). These bounds ensure \(|b_*-b_N|\le C_L\) with a fixed constant. Equation (V.1) gives
\[
 \delta a_0=(b_*-\vartheta_N-s)(1,1)+(2M,-2M)z
                                 +a_{\rm uv}+\xi_0(s,z),       \tag{XI.6}
\]
with \(\sup|\xi_0|=o(1)\). The bounds on \(b_*-\vartheta_N\) and \(Z_*\) were set by the free and quartic histories alone, prior to fixing the caps on the other inputs.

For \(h\ge1\), in addition to the affine difference track
\[
 D_h=\|\delta I_{2,h}\|_\sigma+
           g_j^{-14/5}\|\delta f_h\|_{7,A}+w_j^{-1}\|\delta k_h\|_A .
\]
The exponent \(14/5\) leaves a \(g_j^{1/5}\) margin for the history term in (VII.2). With \(g=g_j\), the input measure \(u\) there is bounded by
\(C_L g^{-1/5}(D_h+|\delta a_h|+r_0^h)\).
Equations (VII.1), (VII.2), (X.7)–(X.9) now give fixed \(q<1\) and \(C_1\) such that
\[
 \begin{split}
 D_{h+1}&\le q D_h+C_1(|\delta a_h|+r_0^h),\\
 \delta a_{h+1}&=\delta a_h+c_h+\eta_h,\qquad
 |\eta_h|\le \epsilon(H)(D_h+|\delta a_h|+r_0^h),
                      \qquad \epsilon(H)\longrightarrow0 .    \tag{XI.7}
 \end{split}
\]
Here \(\eta_h=e_h^{\rm q}-e_h^{\rm r}\), and the same \(-d_b(1,1)\) has cancelled. In the quadratic recurrence the only input not in its diagonal map is a source depending on the free data, quartic, \(a,d_b\). Its change is bounded by \(C_1(|\delta a_h|+r_0^h)\). In the regular recurrence the extra factor \(g^{1/5}{\rm poly}(R,p)\) is bounded, and the other errors keep a positive power of \(g\). All three diagonal bounds can therefore be made strictly less than one with a common margin by the preceding choices of \(L,H\). The first steps can be different. They give \(D_1\le C_1\) by the individual caps and \(|\eta_0|\le\epsilon(H)\) by (X.9), as well as the displayed affine identity at \(h=0\).

We will use these estimates with independent prescribed trial values \(x_h\) of \(\delta a_h\) at \(1\le h\le N\). Compute the reference trajectory and start the quantum trajectory as above. At the step with incoming index \(h\ge1\) insert \(a_h^{\rm r}+x_h\) for the quantum affine vector, retaining the other actual step outputs from the preceding step, regardless of its affine output. The residual \(\eta_h\) in (XI.7) is computed from this input, before overriding the next affine vector. These are permitted inputs of the step lemma. Thus for trial values the estimates use \(x_h\) on the right. At a solution where every affine output agrees with its next prescribed value, the whole run is exact.

Choose \(\rho\) strictly between \(\max(q,r_0)\) and one. The diagonal constants permit first choosing a fixed upper bound for \(q\) below one, independent of the eventual caps. In maximum norm on the two components set the trial box
\[
              |x_h|\le A_0 \rho^h\quad (1\le h\le N).
\]
Choose \(A_0\) large enough that \(\sum_{i\ge h}|c_i|\le A_0\rho^h/3\) for \(h\ge1\). Fix the affine cap to include these trials, (XI.3), (XI.6) and the first inputs with slack. Now choose the quadratic cap, then the remaining large-\(H\) requirements. For fixed caps, increasing \(C_1\) if necessary, (XI.7) gives
\[
                     D_h\le B_0\rho^h,\qquad
 B_0\ge\max\{C_1/\rho,C_1(A_0+1)/(\rho-q)\}.
\]
This is an induction using the first-step bound. Hence \(\sum_{i=h}^{N-1}|\eta_i|\le C_L\epsilon(H)\rho^h\), also at \(h=0\). Increase \(H\) so this fits the remaining margin of the trial box. The smallness can be required with all constants \(A_0,B_0\) fixed. Finally increase the lower bound on \(S\) for this \(H\).

Define a continuous self-map of the product of the trial box and the two parameter intervals by
\[
 \begin{split}
 \widetilde x_h&=-\sum_{i=h}^{N-1}(c_i+\eta_i),\\
 U&=a_{\rm uv}+\xi_0(s,z)+\sum_{i=0}^{N-1}(c_i+\eta_i),\\
 \widetilde s&=b_*-\vartheta_N+\operatorname{av}(U),\qquad
 \widetilde z=(U_2-U_1)/(4M).
 \end{split}                                                  \tag{XI.8}
\]
The prior bounds ensure the box conditions, since
\(|U-A_{\rm in}|\le C_L(\epsilon(H)+r_0^N)+\sup|\xi_0|\)
and (XI.5) has slack. Continuity follows from XI.1 and X.5. In particular no derivative with respect to a moving geometric cutoff is needed. At a fixed point, (XI.6) gives \(\delta a_0=-\sum_{i=0}^{N-1}(c_i+\eta_i)\), and subtraction of adjacent sums gives exactly the affine recursion at every step with \(\delta a_N=0\). The two real parameter derivatives in (XI.6) have independent directions. This supplies the adjustment even without a smallness bound on \(A_{\rm in}\).

Here is the elementary fixed-point argument included to specify the only topological input to (XI.8). Enclose a finite box in a simplex of the same dimension and compose the given map with coordinate clamping onto the box to extend its domain to that simplex. In barycentric coordinates label each vertex of a triangulation by an index whose coordinate is strictly larger than the corresponding coordinate of its image. If there is no such index the vertex is a fixed point. No face can have a label missing from its vertex index set. In dimension \(d\), count incidences of small \(d\)-simplices with their facets labelled by \(0,\ldots,d-1\), modulo two. Internal facets contribute twice, and on the boundary only the facet opposite \(d\) can contribute, with odd count by induction from a point. Each small simplex with exactly these \(d\) labels has two such facets, one with all \(d+1\) labels has one, and the other cases have none. There is a fully labelled simplex. Iterated barycentric subdivision has mesh tending to zero, since barycentres of nested faces have distance at most \(d/(d+1)\) times the previous diameter by averaging. Take a convergent subsequence of fully labelled simplices shrinking to a point. All coordinates at that point are at least their image coordinates, hence equal by summation and continuity. It belongs to the box, as the image does.

## XI.4 Comparison on a fixed terminal square

At a fixed point consider the actual period \(m\) and also \(2m\) after \(N\) steps. The bulk choices (XI.8) apply to both. Write \(Z_*^{\rm q}, Z_*^{\rm r}\) in this paragraph for the terminal integrals on either period with their respective factors \(e^{v|\Lambda|}\) omitted. The affine vectors agree, \(D_N\le B_0\rho^N\), and the free and quartic differences are \(O_L(r_0^N)\). Since \(H,m\) are now fixed, this implies
\[
              |Z_*^{\rm q}-Z_*^{\rm r}|\le C_{H,L,m}\rho^N .   \tag{XI.9}
\]
Indeed the clipped kinetic exponents differ by at most \(C_{H,L,m}\rho^N\) uniformly on the entire configuration space. The masks and direct clipping agree and the row kernels have the difference bound of VI. All masked polynomial and regular exponent differences have this bound by their norms. The individual exponents are bounded by a constant depending only on those fixed parameters. For the covering sums telescope the product with one changed label and drop all constraints in the absolute sum. On volume \(v_0\) this gives
\[
 \sup|\Xi^{\rm q}-\Xi^{\rm r}|
 \le v_0\|\delta k\|_A\exp\{v_0(\|k^{\rm q}\|_A+\|k^{\rm r}\|_A)\}.
\]
The same threshold for every inventory test is essential here. Multiplying the bounds and integrating proves (XI.9).

The ordinary terminal integrand with its scalar removed is positive, by the original density, strictly positive observation and real bulk rules. One can ensure the rules preserve reality for the ordinary data by doing all linear operations in real coordinates. On a product of caps of radius \(t_0/8\) about one common pole, with \(t_0\) the terminal threshold, the covering factor is one. The real exponent is bounded below there by \(-C_{H,L,m}\), uniformly in \(N,s\), and the product of caps has fixed positive measure. Thus \(Z_*^{\rm r}\) has a strictly positive lower bound independent of \(N\). This uses no positivity assertion on perturbed measures. By (XI.9), the two log **moduli** differ by \(O_{H,L,m}(\rho^N)\). All terminal scalars cancel in the fourfold comparison because each is identical per site on the two periods. The original quantum and classical traces are positive. We get, writing \(\beta_0=M\ell\,\tau/S\) and \(Z(\ell,\beta)=\operatorname{Tr} e^{-\beta H_\ell}\),
\[
 \begin{split}
 4\log Z(\ell,\beta_0)-\log Z(2\ell,2\beta_0)
 &=4\log Z_{b_N}^{\rm cl}(\ell,\ell)
                   -\log Z_{b_N}^{\rm cl}(2\ell,2\ell)
                    +O_{H,L,m}(\rho^N)\\
 &\le 1/200                                                   \tag{XI.10}
 \end{split}
\]
for every sufficiently large **integer** \(S\), by (XI.2). The scalar energy shift in I cancels too. There is no requirement for the number of classical configurations to be comparable to the number of quantum ones. The comparison is of two ratios after discarding their respective exactly extensive factors.
