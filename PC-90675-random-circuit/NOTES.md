# Notes

Status words: [Lean] = proved in Lean, [paper] = proved on paper, [conj] = conjectured.

## Status

- `annealed` : [Lean], theorem `CircuitKPZ.annealed_all`. In `Solution.lean`.
- `quenched_gap:all` : [Lean], theorem `CircuitKPZ.quenched_gap_all`. In `Solution.lean`.
- `quenched_rate:all` : [Lean], theorem `CircuitKPZ.quenched_rate_all`. In `Solution.lean`.
- `self_averaging:all` : [Lean], theorem `CircuitKPZ.self_averaging_all`. In `Solution.lean`.
- `linear_variance:all` : [Lean], theorem `CircuitKPZ.linear_variance_all` (every q >= 2, see R43). In `Solution.lean`.
  The earlier proof for q >= 16 (R41, theorem `CircuitKPZ.linear_variance_large`) is still in the file; R43 reuses most of it.
- `unbounded_variance`, `variance_order`, `tracy_widom` : open here (no proof, no disproof).
- Definitions: read in full; no part was found to be false or trivially true by definition.

## Proof of quenched_gap for every q >= 2  [Lean] (summary of the argument)

P_x(psi) = purity of the sites >= x.  a0 = q/(q^2+1), L = (2 a0)^2 < 1.

1. Gate off the cut: P_x(u psi) = P_x(psi). Haar gate on the cut: E P_x(u psi) = a0 (P_{x-1} + P_{x+1})(psi).
2. Near identity: P_x(u psi) >= (1-d) P_x(psi) for u in a small ball B around 1, uniformly in the environment. p = Haar(B).
3. Tilt w(u) = (1 - e 1_B(u)) / (1 - e p). A tilted layer after an untilted layer has the two-step kernel
   K(x, x+-2) = a0^2/(1-e'), K(x,x) = (2 a0^2 - e'(1-d))/(1-e'), e' = e p, whose total mass is < L (1 - c e').
4. Block of 2J layers, tilt only gates in a strip |z - x0| <= W. Hoelder with theta = r/(r+1):
   E[P^theta | past] <= E[P w | past]^theta * E[w^{-r}]^{1/(r+1)}.
   With J = 2^{8r}, W = 2^{6r}, e = 2^{-7r} the block factor is o(1) L^{J theta} as r -> infinity.
5. Conditioned on the past layers the tilted mean is an exact single-domain-wall sum of purities of the past state,
   so (sum)^theta <= sum ^theta closes the recursion for max_x E[P_x^theta].

## Observations for the variance and rate parts  [paper]

O1. Lipschitz: |ln P_x(psi_{s+1}) - ln P_{x+-1}(psi_s)| <= ln q when the gate at x is active. Hence
    P_x(s+1) = w_{x,s} (P_{x-1}(s) + P_{x+1}(s)) with w in [1/(2q), q/2] and E[w | past] = q/(q^2+1).
    So Z_t IS a directed polymer partition function with positive weights, in an environment that is adapted,
    conditionally independent within a layer and uniformly bounded. It is not i.i.d.: the law of w depends on the state.
O2. For any order of the gates, M_j = E[Z | first j gates]: the martingale part of ln Z has variance O(t), because the
    sum of the Jensen gaps is at most t ln q. Only the fluctuation of the compensator is open.
O3. If rho = E[rho | other gates] + D for one gate g, then relvar_g(Z) <= C E|D|^2 / E_g Z, for the left and for the right
    reduced density matrix. So a gate deep in one phase has small influence.
O4. Purities of regions with three or more walls: E P_A(s+l) <= L_3 max_B P_B(s) + (single walls), L_3 = (2q/(q^2+1))^{3l}, and
    P_x(s+l) >= q^{-l} P_x(s) always. For q >= 3, q (2q/(q^2+1))^3 < 1, so E[P_A(s)/P_x(s)] stays bounded in s.

## Towards unbounded_variance

U1 [paper]. Var S >= sum over gates g of Var(E[S | g]). If the total first-order response of the layer at depth k,
   R_k = sum_i Cov(S, phi(g_{k,i})), satisfies |R_k| >= c for enough k, then Var S >= c' sum_k 1/k -> infinity.
U2 [paper]. Replacing every gate of layer k by the identity merges layers k-1 and k+1, so the mean of S becomes exactly
   E S(t-2). The total (not first-order) response of a whole layer is therefore E S(t) - E S(t-2), on average >= 2 ln((q^2+1)/2q).
U3 [paper]. Dilute each gate independently (identity with probability l). F_t(l) = E_l S goes from E S(t) to 0 on [0,1], so
   the total first-order response is >= c t for some l in (0,1). This gives unbounded variance for some DILUTED circuits,
   not for the Haar circuit l = 0. The missing step is that the Haar law is not a critical point of the rate.
U4 [paper]. For a mean-zero tilt phi of the gate law, E[phi(g) g x g* x g x g*] acts only on the two vectors
   A = |+-> - a0(|++> + |-->), B = |-+> - a0(|++> + |-->). Single walls stay closed if the A-B entries vanish.
U5 [conj]. For large q the rate satisfies v(-eta) - v(0) >= |v_ann'| eta - (v - v_ann) - O(eta^2), a finite-difference
   response. Getting the derivative at 0 from this needs a second-order bound (susceptibility O(t)), which is open.

## Plan for quenched_rate and self_averaging  [plan, 2026-12-23]

Notation: V = circuit with k layers, T_V(x;y) = normalized operator purity of V (final cut x, initial cut y) = purity of the
Choi state of V for the region {outputs >= x} + {references of inputs >= y}. 0 = product state.

R1 [paper]. ln||rho|| is subharmonic: for a projector H and rho(th) = T(e^{i th H} X e^{-i th H}) = sum_{n=-1,0,1} rho_n e^{i n th},
   E_th ln||rho(th)||^2 >= ln||rho_n||^2 - 2 ln 2 for every Fourier coefficient n (Mahler measure bound applied to linear
   functionals). In particular averaging INSIDE the norm over one two-outcome pinching costs at most 2 ln 2 in E ln,
   whatever the dimension. Hence for one gate: E_g ln Z(g) >= ln||T(E_g X)||^2 - C(q).
R2 (step A, open). Lower bound E ln P_x(V psi) >= E ln T_V(x;y) + ln P_y(psi) - o(k). It gives approximate SUBADDITIVITY of the
   point-to-point entropy -ln T_V(x;x+ck), hence a rate v_pp(c) and convergence in probability (Kingman-type argument with
   K blocks: variance of a sum of K independent terms of size t/K).
R3 (step B, q >= 3). Upper bound P_x(V 0) <= e^{o(k)} max_y T_V(x;y): anneal a bottom slab of eps*k layers. From the product
   state the averaged slab is a POSITIVE sum over +- configurations, walls cost (2q/(q^2+1)) per layer each, and
   T_V(three walls) <= poly(k) max_y T_V(x;y) w.h.p. because q (2q/(q^2+1))^3 < 1 for q >= 3 while one wall loses at most 1/q per layer.
R4. A + B give S(t)/t -> min_c v_pp(c) in probability, i.e. quenched_rate and self_averaging for q >= 3.
R5 [paper]. P = ||M||_4^4 (Schatten norm) where the amplitude matrix M is linear in each gate, so ln P is plurisubharmonic in the
   entries of every gate. Hence E ln P(V psi) >= E ln P(V A psi) for every product A of bond contractions sitting next to a
   Haar layer: inserting local projectors never decreases E[-ln P] (with the unnormalized state).
R6 [paper]. For step A it is enough to have the inequality with probability >= c (or k^{-1+d}) for one time slice: there are
   many disjoint slices within eps*k layers and both factors are Lipschitz in time, so one of them works w.h.p.
R7 [paper]. Cost of depolarizing one site j inside E ln: at most C eta_j, eta_j = relative weight of the component that is
   nontrivial at j. A box of up to eps*k sites or gates can therefore be averaged inside the logarithm for free (error C eps k).
   Obstacle: all ~k sites on one side of the cut have to be depolarized; this is cheap only if the sum of eta_j is o(k).
R8 [paper]. Reflection positivity. The operator purity e(U) = <xi, pi(U) xi>, pi(U) = U x U x U* x U*, xi = normalized single-wall
   vector, is a positive definite function on the global unitary group. So for i.i.d. V^*, W and every fixed unitary g and
   every integer n >= 1: E e(V g W)^n <= E e(V W)^n. Inserting anything between independent circuits lowers all integer moments.
   The analogue for E ln e (n -> 0) would give subadditivity; it does not follow, since ln<v,w> is not a conditionally
   positive definite kernel in general.
R9 [sketch only, never checked in detail]. For global Haar scramblers g_L x g_R inserted at a slice, subadditivity holds with an O(1) error, for every V and psi
   (dimension-free Mahler bound). The missing comparison is: local slab versus global scramblers.
R10 [paper]. Partial annealing. For a set A of gates let Z_A = E_A Z and Phi(A) = E ln Z_A. Phi is increasing and
   Phi(all) - Phi(empty) <= t ln q. For a random set A_p of density p, int_0^1 (d/dp) E Phi(A_p) dp <= t ln q, and the derivative is
   the sum of the one-gate Jensen gaps, which bounds the Efron-Stein sum. So for every e > 0 there is p in [0,e] with
   E_A Var(ln Z_{A_p}) <= C t / e : the slightly annealed free energy has LINEAR variance.
   Also E|ln Z_A - ln Z| <= Phi(A) - Phi(empty) + 2. Therefore self_averaging follows if annealing a density p of random gates
   costs at most e(p) t with e(p) -> 0 as p -> 0, uniformly in t (equicontinuity at p = 0). Open: the trivial bound is C p t^2.
R11 [paper sketch]. Anneal every l-th layer. The resulting Z^(l) is a transfer product of positive +- domain configurations, so it is
   polymer-like (rate v_l, concentration). v_l is increasing under doubling of l; let v_inf = lim v_l. Markov gives
   S_t/t >= v_inf - d with high probability, and E min_{|y|<=T} S_T(y) <= v_inf T + o(T). So the LOWER endpoint of S_t/t exists.
   Not excluded by this: S_t/t larger than v_inf with probability bounded away from 0 and 1.
R12 [paper sketch]. Efron-Stein in layers: if for gates in one layer at mutual distance >= d the function Z is additive up to a small
   relative error, then the sum of influences of those gates is O(1) (each term z_j >= -share, shares sum to 1), hence
   Var S <= C d t. So Var S <= C t ln t would follow from exponential decay in the distance of the three-wall part of Z,
   relative to Z itself, for typical gates. For large q three walls cost (2/q) per unit length, slopes of h are the problem.
R13 [paper]. EXACT supermultiplicativity for theta >= 1/2. Since rho -> ||rho||_2^{2 theta} is convex for theta >= 1/2 and the bottom of V
   absorbs one-site unitaries w: E_V ||T_V(X)||^{2theta} = E_V E_w ||T_V(wXw*)||^{2theta} >= E_V ||T_V(E_w wXw*)||^{2theta}.
   Taking w on the sites < y (and then, for the complementary reduced state, on the sites >= y):
       E_V[P_x(V psi)^theta] >= E_V[T_V(x;y)^theta] * P_y(psi)^theta        for every psi, y and theta >= 1/2.
   So -(1/t) ln E[T_V(x;x)^theta] converges for theta in [1/2,1]. For theta < 1/2 the convexity fails: rare w with probability e^{-a}
   can raise P by more than e^{2a}. The quantities of the problem correspond to theta -> 0.
R14 [paper]. Adaptive version: E ln P(V psi) >= E max_{|H| <= m} ln||T_V(dep_H psi psi*)||^2 - C(q) m, where H is a set of sites at one
   time slice that may depend on V and psi, and dep_H depolarizes the sites of H.
R15 [paper]. SLAB INSERTION. For every state phi and even l: |E ln P(V_{k+l} phi) - E ln P(V_k phi)| <= l ln q, because the l extra layers
   may be put on top. Reading V_{k+l} = V_k V_1 with V_1 an l-layer random slab at the bottom:
       E ln P(V psi) >= E ln P(V V_1 psi) - l ln q  >= E ln P(V V_1' psi) - l ln q - C(q) |K|,
   where V_1' is V_1 with the gates of a set K (allowed to depend on V, psi) replaced by any fixed gates (identity, SWAP).
   So local scramblers of depth l that are split along a space-time path of length |K| can be inserted at cost O(l + |K|).
   Mechanism for subadditivity and for O(polylog) layer influence: in the annealed split slab every domain wall that does not run along
   the split pays (2q/(q^2+1)) per layer, so with l = C ln k the walls along the optimal split dominate, and Paley-Zygmund applies.
   To do: a representation in which the sum over the other wall configurations is controlled (bubbles at the slab boundary).
R16 [paper]. alpha0 (q + 1/q) = 1: a wall in a region of maximal slope costs exactly nothing after averaging.

## KEY ARGUMENT for subadditivity (R17)  [paper sketch, to be checked in detail]

Fix a state phi, a random V with k layers, Z = P_x(V phi). For a set Y of vertical cuts let Zbar_l(Y) = E over an l-layer random slab V_1^Y
between V and phi in which the gates crossing the cuts in Y are the identity. Phi_l(Y) = ln Zbar_l(Y).
Take theta = (1/2) ln((q^2+1)/(2q)), Y* = argmax_Y [Phi_l(Y) - theta l |Y|], n_l = |Y*|, Psi(l) = E max_Y[Phi_l(Y) - theta l |Y|], u(l) = Psi(l) - E ln Z.
 (1) In the slab split along Y*, a configuration with an extra wall away from the cuts has weight <= (2a0)^l Zbar_l(Y* + y) <= e^{-theta l} Zbar_l(Y*).
     So for l >> ln k every component between cuts is in a pure phase, typical = average up to a constant per component, and by R15
     E ln Z >= E Phi_l(Y*) - C l (1 + E n_l), i.e.  u(l) <= C l (1 + E n_l).
 (2) Phi_l(Y) is essentially non-increasing in l, so Psi(l) - Psi(2l) >= theta l E n_{2l} - small.
 (1)+(2): u(2l) <= (u(l) + theta l)/(1 + a), a = theta/(2C). Start from u(e0 k) <= C k: u(e k) <= k [C (e0/e)^{a'} + C' e].
 Hence for every phi, y:  E ln P_x(V phi) >= E ln T_V(x;y) + ln P_y(phi) - o(k)   (subadditivity), and annealing a slab costs o(k).
Then: point-to-point rates v(c) exist (convex, even), and for q >= 3 the product initial state satisfies
 P_x(V 0) <= poly max_y T_V(x;y) in mean, because q (2 a0)^3 < 1. This would give quenched_rate and self_averaging.

## R18  Correction and simplification of R17  [paper sketch]

 * Use potentials that do not depend on the slab: W(A) = T_V(x;A) P_A(phi) for unions of intervals A, Psi(lam) = E max_A [ln W(A) - lam |bd A|].
   Then step (2) is exact (envelope): Psi(lam) - Psi(2 lam) >= lam E|bd A_{2 lam}|.
 * GAP in R17 (1): a wall in a region of maximal slope costs nothing (a0 (q+1/q) = 1), so extra walls are not suppressed by (2a0)^l alone.
   Repair: depolarize a density eps of the sites of the slab (cost C eps per site), in the L sense in + components and in the R sense in - components.
   Nontrivial strings are then killed: the hull of a string grows at speed v_B, so a string alive after l layers meets ~ eps v_B l killing sites.
 * TRANSPORT-ENTROPY LEMMA (B): for Z = Z(g_1..g_m) > 0, independent g_i, ln Z with bounded differences c:
     E ln Z >= ln E Z - c sqrt( (m/2) Ent(Z)/E Z ),   Ent(Z)/E Z = D(size-biased law | law) <= sum_i E*[relative entropy in g_i].
   So: few active gates under the size-biased (annealed) measure  ==>  quenched = annealed up to o(m).
 * One inserted Haar layer s already gives E_s P_x(V s phi) >= c T_V(x;y) P_y(phi) (Jensen in the good direction + identity on the cut gate).
   Hence subadditivity holds with error  2 ln q + J_s,  J_s = Jensen gap of ONE layer <= c sqrt(m D_s).  Need D_s = o(k) (few walls at the slice).
 * Still needed for the worst-case route: upper bound of the annealed slab by e^{delta N} max_A W(A) e^{-lam|bd A|} (local equilibrium of the
   string process; a factor (1+1/(q^4-1)) per pair is not allowed). Possible tool: string states {0,1,u}, steering and coalescing the 1's.

## R19  MAIN PLAN for q >= 3 (range "large", q0 = 3)  [paper sketch, first-moment argument]

 rho := q (2 a0)^3 < 1 iff q >= 3  (a0 = q/(q^2+1)).
 * Deterministic: P_A(g psi) >= q^{-1} P_{A+-}(psi) for a gate on a wall, so a single wall loses at most q^{-1} per layer in ANY realization.
 * Annealed: every wall costs a factor 2 a0 per layer.  Three walls (annealed) against one wall (worst case): ratio <= rho per layer.
 * Window trick: at slice s, compare a string/bubble at distance d from the main wall inside the window [s-l2, s+l1] that it needs to reach the main
   wall (l1, l2 >= d/2).  First moment over the window, outer parts arbitrary:
     E[ weight of nontrivial strings at distance d ] <= rho^{l1+l2} * (deterministic lower bound of the one-wall value), then Markov.
   No slope control, no kernel lemma needed (this is exactly what failed for q = 2).
 * Consequence: the gate at distance d from the wall has influence <= C rho^{c d} in expectation, the influence of a layer is O(1):
   LinearVariance q for all q >= 3, and one-layer Jensen gap O(1): subadditivity with O(1) error -> QuenchedRate q for all q >= 3.

## R20  Details for q >= q0 large  [paper sketch]

 * One-sided recursion. Let Den_s >= q^{-1} Den_{s-1} be a one-wall lower bound; for a three-wall region A with smallest gap g:
     R_s(A) = E[P_A(phi_s)/Den_s] satisfies R_{s+1}(A) <= q a0^3 sum_{A'} R_s(A')  =>  R_s(A) <= rho^{min(s, g/2)}.  (easy induction)
 * Two-sided version at slice s: Den_{l1,l2} = max_{|y'-y''|<=l1+l2} T^{(l1)}(y') G^{(l2)}(y''), peel a side only while it still has >= 3 walls.
 * Typical slopes are therefore NOT maximal: P_{y-w}(phi_s) <= q^{(1-c)w} P_y(phi_s) except with probability e^{-c'w} (use a three-wall region
   [y-w, y-w+u) u [y, inf)).
 * WARNING: at a single annealed layer several far apart one-wall positions can compete (pi(y) ~ T(y)G(y) spread out). Then the L and R string
   weights N_i^L, N_i^R are both O(1) although the gate does not matter. Remedies: (i) slab of l = C ln k layers with a cut along the best wall
   (cost C ln k): enough for quenched_rate and self_averaging; (ii) for linear_variance one needs orthogonality of the competitors.
 * Lower tail in the slab: Y = Y_1 + Y_2, E||Y_2||^2 <= k^{-10} ||Y_1||^2 => ln Z >= ln||Y_1||^2 - 2 ln 2 with probability >= 1 - 4 k^{-10}.

## R21  INTERFACE BASIS (exact, very useful)  [checked by hand]

 Site space span{|+>,|->} with <+|-> = c0 = 1/q, s0 = sqrt(1-1/q^2).  e = (|-> - c0|+>)/s0 (orthogonal to +), f = (|+> - c0|->)/s0 (orthogonal to -).
 Scan the chain from left to right with an "attitude" (+ at the left end). Attitude +: site vector is + (stay) or e (attitude becomes -);
 attitude -: site vector is - (stay) or f (attitude becomes +).  For F = set of flip sites this gives vectors c_F, an ORTHONORMAL BASIS.
 Second moment of a Haar gate on (i,i+1) = projection Q on span{++,--}. In this basis, incoming attitude +:
     ++ -> ++ ,   (e f) -> 0 ,   Q restricted to {(+ e), (e -)} = 1/(1+c0^2) [[c0^2, c0],[c0, 1]]  (rank one projection);  same with +/- exchanged.
 So the number of interfaces |F| is conserved, two interfaces on one gate are killed (not annihilated to the vacuum), and the n-interface
 sector decays like (2 a0)^n per layer. No signs problem, no bubble clouds.
 For a state phi: G(c_F) = signed combination of P_A(phi) with at most |F| walls; one interface at y: G(e_y) = (P_y - c0 P_{y+1})/s0 >= 0.

## R22  COMPLETE PLAN for quenched_rate and self_averaging, range "large" (q >= 3)   [paper, every step looks elementary]

 Slice s: V = layers above, phi = state below. T(A) = T_V(x;A) (operator purity), G(A) = P_A(phi), Den = max_y T(y) G(y) (one wall).
 (E1) E[T(A) G(B) / Den] <= 1 + q^{sg(A)-sg(B)} + q^{sg(B)-sg(A)},  sg(A) = alternating sum of the wall positions. Induction on layers:
      a side with >= 3 walls is peeled; Den loses at most q^{-1}; (2a0)^3 q <= 1; q^{+-sg} is exactly harmonic for annihilating walls.
 (U)  E[P_x(V phi)/Den] <= e^{eps k} for k >= k0(eps): anneal a window of l = l(eps) layers around the slice, write the annealed window in the
      interface basis (R21; |F| conserved, collisions kill), use (E1) at the window boundary; sum over interface sets
      sum_F C^{|F|} P_F(survive) <= e^{eps k}, because neighbouring walls with opposite drift collide.
 (L)  Lower bound with NO slab and NO slope control. Insert independent random single-site unitaries (Paulis are enough) at the slice.
      Zbar_H = average with the sites of H depolarized (L sense left of y*, R sense right of y*). Greedy: add a site to H while this lowers
      ln Zbar by >= eta. Then |H| <= Lam/eta with Lam = ln(Zbar/Den), and every remaining site has relative drop < eta.
      Entropy (chain rule): D = D(size-biased | law) <= C sum_i drop_i / Zbar <= C N eta.   For 0<b<1:
         E Z^b >= Zbar^b e^{-(1-b) D}   (Jensen under the size-biased law),   E Z^b <= exp(b E ln Z + b^2 c^2 N/8)   (bounded differences).
      Hence E ln Z >= ln Den - C Lam/eta - C N sqrt(eta) >= ln Den - C Lam^{1/3} N^{2/3}.
 (U)+(L): E |ln Z - ln Den_s| <= eps' k for every slice.
 RATE: slice at the bottom (product state, P_y = 1): P_x(V 0) ~ max_y T_V(x;y). With y0 = argmax T_V(x;.), independent of phi:
       s(t+k) <= s(t) + s(k) + eps'(t+k)   ==>  s(t)/t converges.
 SELF-AVERAGING: S_{2k} <= S'_k + S''_k + small (independent copies), and the means agree to o(k), so S_{2k} is L1-close to S'_k + S''_k;
       V(t) = Var(S_t)/t^2 satisfies V(2k) <= V(k)/2 + delta_k with delta_k -> 0, so V -> 0.

## R23  SIMPLIFIED PLAN (replaces E1, the windows and U of R22)   [Lean; (IV) for q >= 4 in M8, for all q in Q1/Q2, see R27]

 One system with N = 2n sites, n = t+k. V = top k layers, phi = state after the bottom t layers. Patterns A in {+,-}^N, W(A) = T_V(A) G_phi(A).
 (I)  INSERTION: Zbar_0 = twirl average at the slice, Zbar_j = average over j extra Haar layers at the slice. Jensen + moving the extra layers to
      the top (a layer pair changes P_x by >= q^{-2}):   E ln Zbar_0 <= E ln Zbar_j + j ln q.      (all q >= 2)
 (II) DETERMINISTIC: for ANY V, phi:  Zbar_j <= q^{(1-th)N} (1 + C b_th^j)^N max_A W(A),  b_th = a0 (q^th + q^-th) < 1 for th < 1.
      Proof: interface basis; |T_F| <= C^{|F|} max T(A_F); G(A') <= q^{|A D A'|} G(A); |A D A'| <= min(N, sum |d_i|) <= th sum|d_i| + (1-th) N;
      the interface kernel is bounded by independent walks: sum_d m_j(d) q^{th|d|} <= 2 b_th^j.   Best choice: error Lam ~ sqrt(N) log N.
 (I)+(II): E ln Zbar_0 <= E ln max_A W(A) + C sqrt(N) log N;  and Zbar_0 >= W(A) for every A (Jensen, L-depolarize +, R-depolarize -).
 (III) (L) of R22 with the pattern A* as reference: E ln Z >= E ln Zbar_0 - C N^{5/6} (log N)^{1/3} >= E ln W(A) - ...   for every A. ALL q >= 2.
 (IV) BOTTOM SLICE, q >= 4:  Den_V = max_{|y-n|<=k} T_V(w_y).  E[T_V(A)/Den_V] <= C^{#walls} for every pattern A: induction on layers,
      >= 2 walls: q (2a0)^2 <= 1;  one wall outside the light cone or of the wrong type: annealed numerator <= q^{-h}, Den >= q^{-h}.
      Hence E ln P_x(V 0) <= E ln Den_V + C sqrt(N) log N.
 (V)  s(t+k) <= s(t) + s(k) + C (t+k)^{0.9}  => quenched_rate for q >= 4; then self_averaging as in R22.
 For q = 2, 3 only (IV) is missing (multi-wall patterns against one wall at the bottom slice).

## R24  Lean plan for rate and self-averaging, q >= 4   [Lean: finished, superseded by the all-q version]
 Proved in Lean: M1 (one-phase estimates), M2 (abstract lower bound), M3 (combinatorial slice lemma), M5 (Haar pairing), M6 (pinched
 purities), M7/M7b (phases absorbed by layers above/below), M8 (operator ratio, q >= 4), M9 (law of a cut purity does not depend on the
 chain), M10a (almost subadditive => limit; variance recursion), R2, R3, R4 (region and operator purities, layer algebra), S1-S3.
 Parity: for given t,k take n in {t+k, t+k+1} with n = k+1 mod 2 and lowest parity p with p+t odd. Then phi (t layers) has a top layer that
 covers all sites, V (k layers) has lowest parity 1, and the top layer is active at the cut n.
 RATE: -s(t+k) >= E ln bestW - C n^(8/9) (S3 with eta = n^(-2/9), S1, S2);  E ln bestW >= E ln denV - s(t) - ln q;
       E ln denV >= -s(k) - C n^(2/3) (S1 second part with M8, and S2 at the bottom slice with phi = |0..0>).
 SELF-AVERAGING: A(U) = -ln max_{y odd, |y-n|<=k} chT(cut n) V_U (cut y). For each U, with S'(U,U',theta) = -ln purity with phases,
   int_{U'} (S'-c)^2 <= (A(U)+s(t)-c)^2 + Var S_t + K T [ int |S' + ln bestW| + A(U) + s(t) + int ln bestW ],
   E|S' + ln Zph| <= 2 + E(ln Zph - E_theta ln Z),  and the same at the bottom slice gives Var A <= Var S_k + o(T^2).
   So Var S_{t+k} <= Var S_t + Var S_k + o((t+k)^2), and M10a finishes.
 ALL q: only M8 uses q >= 4. For q = 2, 3 use v <= v_ann + (one-gate Jensen gap) < 2 v_ann (0.416 < 0.446 for q=2, 0.879 < 1.022 for q=3)
   and self-averaging of the one-wall quantity; this needs the slice lemmas with spectator sites.

## R25  Ideas for linear_variance / unbounded_variance   [paper sketch, not complete]
 (a) POSITIVITY + FIRST MOMENT.  For a site j left of the wall y: D_{j,y}(V) := T_V(w_y + {j}) - q^-1 T_V(w_y) = |rho_{Rj} - rho_R x 1/q|^2 >= 0,
     and its average over V contains only the one-flip sector with weight q^{-|y-j|} plus three-flip sectors that decay like (2 a0)^3 per layer.
     So E[D_{j,y}/Den] <= C rho^{|y-j|} (split off l ~ |y-j|/2 layers, worst case loss q per layer, q (2a0)^3 < 1).  Same for blocks of sites.
 (b) Single flips have T_{f} = (T(w_f) - c0 T(w_{f+1}))/s0 >= 0 and G_{f} >= 0; with j ~ C log N averaged layers the multi-flip part is N^-c
     relative to the single-flip part (q >= 4).  This should give Var S_t <= C t (log t)^2 (martingale over layers, U = Ubar - Gamma, E Gamma <= C log N).
 (c) For O(1) influence per layer without logs one needs normalization by the sum over walls, and control of the quenched denominator P_X(V K phi)
     under the true (not size-biased) law of K.  Under the size-biased law the total influence is O(1) already.
 (d) The pinching influence min(r^L, r^R) is too large when two far valleys compete (sum ~ t^{1/3}); the true influence of a phase is smaller.
 (e) unbounded_variance would follow from a non-vanishing first-order response of every dyadic block of layers.  Adapted (martingale) tilts are
     allowed: Var S >= (E[S H])^2 / E[H^2] with H a sum of martingale differences.  In the closed model for the wall purities a uniform shift of
     all log P_x in one layer has response exactly 1; for the circuit the dependence of the future on other invariants of the state is the obstacle.

## R26  Linear variance: reduction to a one-layer lower tail   [paper]
 (a) Efron-Stein over LAYERS: Var S_t <= sum_s E Var_s(ln Z), Var_s = variance over layer s only.  With Zbar_s = E_s Z:
     E_s (ln Z - ln Zbar_s)^2 <= C + E_s [ (ln Zbar_s/Z)_+^2 ], because E_s Z/Zbar_s = 1 controls the upper tail.
     So linear_variance  <==  E [ (ln Zbar_s / Z)_+^2 ] <= C uniformly in s, t: only the LOWER TAIL of one layer matters.
 (b) Exact positive decomposition at a slice: A_y = |rho_R with the sites < y depolarized|^2 is decreasing in y, so
     Z = sum_y (A_y - A_{y+1}) + A_N and p_y = (A_y - A_{y+1})/Z is a sub-probability (law of the left end of the operator).  Same in the L view.
 (c) Obstacle: with two far valleys y1 < j < y2 the pinching drop at j is of order one in both views although the gate at j has no influence.
     The influence itself is a 4-copy quantity.

## R27  Bottom-slice bound for ALL q >= 2 by a fractional moment   [Lean: Q1 `frac_op_ratio`, Q2 `bottom_frac`]
 Goal: replace OpBound (q >= 4) in S4/S5.  T_V(A) = chT, den_V = denV.
 (i)  One gate on a wall, any state: Y = P_x(g psi)/(a0(P_{x-1}+P_{x+1})) has mean 1 and lies in [r(1+q^-2), (1-r)(q^2+1)], r = max share >= 1/2.
      ln is concave, so E ln Y >= -gap, gap = two-point value at r = 1/2: a = (1+q^-2)/2, b = (q^2+1)/2.   2 a0 < e^{-gap}:
      q=2: 0.8^5 < 0.625^4*2.5;  q=3: 0.6^10 < (5/9)^9*5;  q>=4: 2 a0 < 1/2 <= a.
      AM-GM: E ln P_x(g psi) >= ln(2 a0) - gap + (ln P_{x-1} + ln P_{x+1})/2.   LINEAR, so it iterates: with v* = -ln(2a0)+gap,
      E ln den_{V K_r} >= ln den_V - v* r - C sqrt(r)   for every V (K_r = r extra bottom layers).
 (ii) For theta small (depending on r): E[(num/den')^theta | V] <= (E num)^theta den^-theta exp(theta (v*+eps) r)   (Hoelder 2,2 and Jensen).
      num linear in T, so annealing gives the exact kernel P^r; >= 2 walls lose (2 a0)^{2r}, and v* < 2 v_ann:  contraction.  One wall: T <= den.
      Result:  E[(T_V(c)/den_V)^theta] <= C |c|_1^theta  for all nonnegative weights c on patterns.
 (iii) Slab of m = C ln n layers on the zero state in the flip basis: coefficient of F is <= (C (2a0)^m)^{|F|}, also summable after the power theta.
      Hence E ln P_x(V 0) <= E ln den_V + C ln n  for every q >= 2.

## R28  Linear variance by DYADIC DOUBLING   [paper, reduction checked; inputs open]
 (a) Psi(k) := sup over deterministic weights a,p >= 0 of Var( ln sum_{x,y} a_x p_y T_{xy}(V_k) ), T_{xy} = operator purity (out-cut x, in-cut y).
     If the one-wall slice reduction  ln Z_{xy}(V1 V2) = ln sum_z T_{xz}(V1) T_{zy}(V2) + err  has ||err||_2 <= C k^{1/2-d}, then Efron-Stein for the
     two independent halves gives sqrt(Psi(2k)) <= sqrt(2 Psi(k)) + C k^{1/2-d}, hence Psi(k) <= C k.   So NO O(1) influence bound per layer is
     needed: any slice error below k^{1/2-d} is enough for linear_variance.
 (b) Lower bound at the slice without the two-valley problem: choose the wall z (independent of the phases) and pinch ONLY the 2d sites next to it
     (cost O(d)): sites left of z in the R sense, right of z in the L sense.  Every operator string of a competing valley crosses this window and
     loses q^{-2} per site.  What is left are strings that are trivial on the window: patterns with >= 3 walls and a gap >= d.
     So E_theta ln Z >= ln(T_z P_z) - C d - (weight of strings with a gap >= d relative to T_z P_z).
 (c) The weight of >= 3 walls with a gap needs regular slopes: in a region of maximal slope a wall costs nothing (a0(q+1/q) = 1).  Plan for that:
     concentration of ln T at scale L with stretched exponential tails (blocks + union over coarse paths), then slopes at scale w = k^{small}.

## R29  Slope control at mesoscopic scales   [paper sketch; q large]
 (a) Bubbles without slopes: for deterministic weights q_z,  E[ sum_z q_z T_{z u B}(V) / sum_z q_z T_z(V) ] <= C (8/q^2)^{|B|/2}  for a bubble B that is
     shorter than its distance to z: peel layers; the main wall has the SAME random-walk kernel in numerator and denominator, the denominator loses at
     most a factor 2 per layer against the annealed one, the two extra walls gain (2 a0)^2.  No slope control is needed.  Two sides: square of it.
 (b) Only patterns a1<a2<a3 with different surviving walls above (a1) and below (a3) need slopes: they are dangerous only if T_{a1}/T_{a3} and
     P_{a3}/P_{a1} are both >= (q/3)^{a3-a1}, i.e. nearly maximal opposite slopes over a length >= d.
 (c) Slopes from concentration: v(c) = rate of T_{x,x+cL}; convex, v(1) = ln q, so v'(c) <= (ln q - v(0))/(1-c) = O(1) for c <= 1/2, q large.
     If ln T at scale L is within L^{1-k} of -L v(c) except with probability exp(-L^c'), then a steep piece at scale d forces a steep piece
     (smaller constant) at scale L = d^{1+k} L layers earlier, ..., after O(1) steps at scale k, where the profile is flat.  So steep pieces of length
     d = k^{small} have stretched exponentially small probability.
 (d) L1 version (elementary): 1/2 E|ln P_a - ln P_{a+d}| = E ln max(P_a,P_{a+d}) - E ln P_a <= C d^{16/17} for typical times, from subadditivity.

## R30  Linear variance: what is still missing   [paper, analysis of the obstacles]
 (a) Exact Efron-Stein scheme: T_k := sum over blocks B of size k of E Var_{K_B}( ln sum_{xy} T_x(V_B) T_{xy}(K_B) P_y(psi_B) ).  Splitting a block in two
     gives sqrt(T_{2k}) <= sqrt(T_k) + sqrt(sum_B E err_B^2);  T_t = Var S_t, T_{k0} <= C k0 t.  Enough: E err_B^2 <= k^{1-2d} on average over B.
     This also removes the entropy loss ln N_c (number of competing valleys), which cannot be avoided for single layers with 2-copy estimates.
 (b) err_B is controlled by the pinching window d around the wall; dangerous patterns are S-shaped walls (a1 survives above, a3 below).  They need nearly
     maximal opposite slopes.  Slopes over a length >= (ln t)^C are controlled by a union bound over all places; for scales between O(1) and (ln t)^C one
     needs the environment SEEN FROM THE WALL (greedy lattice paths: any directed path meets at most C t sqrt(p) bad boxes of density p).
 (c) Mean-level (insertion) arguments give only P(bad at scale d) <= e(d)/d, which is borderline: log-divergent sums.
 (d) In the flip picture the string weight w_y (left end y) is conserved by a gate: w'_i + w'_{i+1} = w_i + w_{i+1}, E w'_{i+1} = (w_i+w_{i+1})/(q^2+1).

## FAILED APPROACHES (linear_variance, unbounded_variance and earlier)   [record]
 1. One-step Jensen gap uniform in the state: false, the gap of one layer can be of order n for special states.
 2. Annealed third Renyi moment as a control of three-wall patterns: the worst-case denominator loses too much.
 3. Deterministic O(1) bound for resampling one layer: false (one bulk gate can change the purity by an exponential factor).
 4. Termwise absolute values at junction layers: the sums diverge in regions of maximal slope.
 5. Superadditivity of the Jensen gaps over sets of gates; convexity of the mean entropy in the dilution parameter: no proof, signs not fixed.
 6. ln<v,w> as a conditionally positive definite kernel: false in general, so R8 does not pass to n -> 0.
 7. Structure-function argument for a flat interface; emulating global scramblers by blocks of gates.
 8. Pointwise domination of the string kernel by a product kernel; slab of l layers with a cut (needs slope control).
 9. Slope control by first moments with a worst-case denominator: a factor 2 per layer is lost and never recovered.
10. Second moment relative to the best wall; many slices with only a positive probability of success per slice.
11. Levi-mass / convexity argument for the total influence; superadditivity plus concentration (circular).
12. R22 first used Paulis and bounded differences for the lower bound: wrong (see 3).  Replaced by random phases (M1, M2).
13. Applying the phase bound twice in sequence at the same slice: the second step needs the first one conditionally.
14. Single-site 2-copy invariants cannot see that two competing valleys are orthogonal; the influence of a gate is a 4-copy quantity.
15. Pinching influence min(L,R) per gate: summed over a layer it is of the order of the number of competing valleys (about t^(1/3)).
16. Mean-level insertion argument alone: gives only P(bad at scale d) <= err(d)/d, not summable (R30 c).
17. Chain of scales with crude constants: the slope thresholds fall below the quenched-annealed gap after finitely many steps.
18. Scale-by-scale tilts for unbounded_variance with slice error ln j: an O(1) response cannot be resolved with that error.

## IDEAS NOT YET USED   [paper sketch]
 V1. E Var_layer(ln Z) <= C E d(omega), d = width of the window that has to be pinched next to the best wall.  So one needs sum_d P(width > d) < infinity,
     averaged over the slices.
 V2. Insertion at a steep place: with opposite slopes >= q/3 per site over d sites at slice s, inserting d layers there costs at most d ln 3, while the
     mean insertion cost is exactly s(t+d) - s(t).  On average over t: P(steep over d) <= C d^(-1/9).
 V3. Annealed response of one layer: replacing the Haar gate at x by the identity changes the averaged purity by
     (1+c0^2)/s0^2 [T_x - a0(T_{x-1}+T_{x+1})][P_x - a0(P_{x-1}+P_{x+1})] plus a swap-pattern part, and summed over x (one-wall sector) it gives
     Z(no layer) - Z(averaged layer).  E ln Z(no layer) = -s(t-2) exactly.  So the annealed response of a layer is >= 2v - (one-layer Jensen gap).
     Missing: the change of the one-layer Jensen gap when one gate is replaced, summed over the gates.
 V4. A bound sum_x E Var_{g_x}(ln Z) <= C per layer gives linear_variance at once, and with C small for large q it should give unbounded_variance.

## R31  NEW TOOLS for large q (2026-12-23, 11:40)   [paper sketch, to be checked numerically and in detail]
 (A) ONE GATE, UNIFORM IN THE STATE.  For H with Frobenius norm 1:  |d/dH P_x(g psi)| <= 4 sqrt(P_x) sqrt(min(P_{x-1},P_{x+1})),  because
     |Tr_i(H X)|_2 <= |H|_F |X|_2.  Poincare/log-Sobolev on U(q^2) (constant ~ 1/q^2) gives Var ln P_x(g psi) <= C/q, and exponential moments:
     E[P_x(g psi)^{-lam}]^{-1/lam} >= e^{-C lam/q} a0 (P_{x-1}+P_{x+1})(psi)   for 0 <= lam <= lam0, for EVERY state psi (spectators allowed).
 (B) ITERATION WITHOUT LOSS.  (U,V) -> (U^{-1/lam}+V^{-1/lam})^{-lam} is concave, and (a,b) -> ln(e^a+e^b) is convex.  So (A) iterates:
        E ln P_x(K_l psi) >= ln sum_y k_l(x,y) P_y(psi) - C l/q,
        E[P_x(K_l psi)^{-lam}]^{-1/lam} >= e^{-C lam l/q} sum_y k_l(x,y) P_y(psi),      k_l = annealed one-wall kernel, for EVERY psi.
     With E P_x(K_l psi) = sum_y k_l P_y this is a two-sided large deviation bound at accuracy C/q per layer; walls with >= 3 flips of psi never matter.
     In particular v <= v_ann + C/q.
 (C) MEAN SLOPES: time average of E ln E_walk[ P_{a+X_l}/P_a ] <= C l/q  (X_l = simple random walk with l steps).
 (D) MARTINGALE INSIDE A LAYER, from left to right.  Z_x = E[Z | gates of the layer up to x], zeta_x = Z_x/Z_{x-1} - 1.  E ln(Z_0/Z_N) and Var_layer(ln Z)
     are controlled by E sum_x zeta_x^2.  Because the gates right of x are averaged, Z_x is a sum over I/S patterns to the right of x, so two competing
     valleys on the two sides of x are DECOHERED: each term has small influence of g_x in its own view (R view for walls right of x, L view for
     walls left of x).  Expected: sum_x E zeta_x^2 <= C + (relative weight of patterns with >= 3 walls).  This removes obstacle R26(c)/failed approach 14.
 (E) LOGARITHMIC ACCURACY IS ENOUGH for slopes.  A light-speed piece of the wall of duration l must keep speed >= 1 - eta_j at all larger scales R^j l, with
     eta_{j+1} <= eta_j + C sqrt(eta_j R eps_j) + C R eps_j, eps_j = accuracy of the concentration of ln T at scale R^j l.  So sum_j sqrt(eps_j) < infinity is
     enough, e.g. eps(L) = (ln L)^{-3} with failure probability L^{-C}: this follows from Var ln T(K_M) <= M^{2-k} by counting bad blocks.

## R32  How the pieces of R31 could close linear_variance (2026-12-23, 12:10)   [paper sketch]
 Numerics (work/num/onegate.py, not a proof): Var ln P_x(g psi) * q^2 <= 0.45 for product, Bell, GHZ, steep and random states, q = 2..8.
 (a) Lower tail of a layer in the pure one-wall model: Z/Zbar = sum_y p_y (1+xi_y), and z -> (ln z)_-^2 is convex on (0,e), so Jensen gives an O(1) bound.
 (b) Entropy of the size-biased law of a layer: D(mu*|mu) = sum_x E*[ln(Z_x/Z_{x-1})] <= C sum_x E[B_x]/Zbar with B_x = annealed weight of strings that
     are nontrivial at x and trivial next to x.  So D = O(1) + (>= 3 walls).  Only 2-copy quantities.  Lower tail under mu itself still needed.
 (c) S-shaped patterns (a1,a2,a3): T_A P_A <= C^{a3-a1} T_{a2} P_{a2} by the Lipschitz bounds, and the entropy factor C^{gap} is really e^{O(gap/q)}.
     So a steep stretch of length d costs only O(d/q) in ln Z, not O(d).
 (d) Moments instead of tails.  If E|ln T(K_d) - mean|^p <= A d^{p chi}, then P(steep at scale d at a given place) <= C d^{p(chi-1)}.  With a union bound over the
     k places of a slice, E err(k)^2 <= sum_d d min(1, k d^{p(chi-1)}), which is << k^{1-2 delta} for p large.  So linear_variance needs moments of high order.
 (e) From Var ln T(K_M) <= M^{2-kappa} to superpolynomial tails at accuracy eps: J blocks, a deviation eps J M needs >= m = eps J/(4 ln q) bad blocks, and
     P(>= m bad blocks) <= (J choose m) (J^2/eps^2 M^{-kappa})^m, no entropy for the good blocks.  Needs the one-block bounds uniformly in the state phi
     (with spectators), then conditional probabilities multiply.
 (f) Accuracy improves by itself: accuracy rho at scale k allows steep stretches of length <= K rho k only, which cost <= C K rho k/q, so rho -> C rho/q + k^{-kappa}.

## R33  Candidate complete route to linear_variance, q large (2026-12-23, 12:17)   [paper sketch; each step still to be checked]
 Reduced functional: for weights a_z >= 0 and a state phi,  X(K) = ln sum_z a_z P_z(K phi)  (exact positivity in z, so no cross terms between valleys on top).
 (1) Two-sided bound from R31(B), for ALL a, phi:  ln sum a k_l P - C l/q <= E ln sum_z a_z P_z(K_l phi) <= ln sum_{z,y} a_z k_l(z,y) P_y(phi).
 (2) Doubling with the reduced functional: V1 V2 -> sum_{z} a_z P_z(V1 phi') against sum_{z,y} a_z T_{zy}(V1) P_y(phi').  For each z only |y-z| <= k matters, so the number of
     competing valleys costs only ln k at scale k, and sum over dyadic k of sqrt(t/k) ln k is O(sqrt t).  So linear_variance follows from
        E^{polymer}[ D^2 ] <= C k^{1-2 delta}   at scale k,    D = length of the steep (light-speed) stretch at the slice near the wall,
     i.e. from P^{pol}(D >= d) <= C d^{-1-2 delta}.
 (3) Mean level: P^{pol}(D >= d) <= err_1(d)/(c d), only d^{-1/9} at the moment, d^{-1+C/q} after bootstrapping.  Not enough by itself.
 (4) Moments: for J blocks, Burkholder gives M_p(J k)^{1/p} <= sqrt(C_p J) (M_p(k)^{1/p} + |err|_p), so exponent 1/2+eps for J large; no slice error is needed for the
     true ln Z, slice errors enter only through the reduced functional.
 (5) Chain of scales with powers: fast at scale L_j (speed >= 1-eta_j) => fast at scale L_{j+1} = L_j^{2-eps}/K with eta_{j+1} = K' eta_j, except with probability L_j^{-3}
     (moments of order p at scale L_{j+1}, and (1) for the comparison sum b_{zy} T_{z,y-d'} >= e^{p' d'} sum b_{zy} T_{z,y} in the mean, no union bound over places).
     After J = J(C') steps the scale is d^{C'}, where the mean-level bound (3) gives d^{-C'/9} <= d^{-3}.  Needs only q >= q0(J), uniformly in t.

## R34  MAIN PLAN for linear_variance, q >= 3 (2026-12-23)   [paper sketch; to be verified step by step]
 (a) EXACT CLOSING COST.  A pair of extra walls at distance g closes with total annealed weight exactly q^{-g}  (a0(sqrt r + 1/sqrt r) = 1 has root sqrt r = 1/q).
     A wall at a1 is exactly independent of all gates to the right of its light ray, so averaging those gates costs NOTHING in the denominator T_{a1}.
 (b) THREE WALLS A = (a1,a2,a3), h = a2-a1, g = a3-a2:   T_A <= xi1 q^{-g} T_{a1} + xi3 q^{-h} T_{a3} + xi (C/q)^{h+g} min_{y in [a1,a3]} T_y,   E xi's = O(1).
     Last term: all three meet at one point after tau >= (h+g)/2 layers: annealed (2a0)^{3 tau} against the deterministic one-wall bound q^{-tau}; needs q(2a0)^3 < 1 (q >= 3).
 (c) S-SHAPE: T_A P_A with a1 surviving above and a3 below is <= xi xi' q^{-(a3-a1)} T_{a1} P_{a3} <= xi xi' min_{y in [a1,a3]} T_y P_y  by the Lipschitz bounds.
     So the sum over all patterns is <= poly(k) * sum_y T_y P_y:   UPPER slice error O(ln k), no slope control.
 (d) LOWER slice error: greedy pinching (M2) on the stretch of length D where multi-wall patterns are not negligible, with Lambda = O(ln k):
     loss <= C D^{2/3} (ln k)^{1/3} + C ln k.   On that stretch T and P are EXACTLY marginal up to poly(k):  P_{a3}/P_{a1} >= q^{a3-a1} k^{-C}, T opposite.
 (e) MEAN LEVEL: inserting d/2 layers at such a slice costs only C ln k (light-speed path), while the mean cost is v d/2.  So P(D >= d) <= C err(d)/d with
     err(d) = excess of the pinned insertion cost over v d.
 (f) E err_B^2 <= sum_{d<=k dyadic} d^{4/3} P(D >= d) (ln k)^{2/3}, so P(D >= d) <= d^{-1/3-eps} is enough for E err_B^2 <= k^{1-eps}, and then the doubling
     R30(a)/R33(2) gives Var S_t <= C t.

## R35  Details for R34   [paper, checked: (a), (b), (c); open: the two slice estimates]
 (a) DOUBLING.  For a block B = K_1 K_2 (K_1 above) with state phi below and circuit V above put  X_B = ln sum_z T_V(z) P_z(K_B phi).
     Efron-Stein: Var_{K_B} X_B <= E Var_{K_1} + E Var_{K_2}; the K_1 term is already of the form X_{B_1}; in the K_2 term replace X_B by
     ln sum_z T_{V K_1}(z) P_z(K_2 phi), error e_B = difference of two slice errors.  With G_j = sum over blocks of level j:
     sqrt(G_j) <= sqrt(G_{j+1}) + sqrt(sum_B E e_B^2).  Last level (one layer): Var_layer(ln sum a_z P_z(g phi)) <= C for ALL a, phi (each gate touches one P_z).
     So E e_B^2 <= C |B|^{1-eps} for all blocks gives Var S_t <= C t.
 (b) INSERTION COST is the same at every slice: E ln Z(V K_d phi) - E ln Z(V phi) = -(s(t+d) - s(t)).
 (c) GOOD TIMES.  Need s(t+d) - s(t) >= c d for ALL d >= 1.  Take t' = argmin_{n>=t} (s(n) - c n).  If s(t+D) - s(t) >= 2 c D - C t^{1/2} for all D, then t' - t <= C t^{1/2},
     and sqrt(Var S_t) <= sqrt(Var S_{t'}) + C (t'-t)?  (layers on top change ln Z by at most ln q each) -- so t'-t = O(t^{1/2}) is allowed.
 (d) Bottom version: s(t+D) - s(t) >= -ln(2 a0) D - (bottom slice errors at time t), by Jensen over the D extra layers next to the product state.

## R36  LOSSLESS UPPER SLICE ESTIMATE (q large)   [paper; the key step, to be checked numerically]
 Single-site averages at the slice give Zbar = sum_F T_F G_F in the interface basis (F = flip sites f_1 < ... < f_{2m+1}).  One flip: sum_f T_f G_f <= C Z_1, Z_1 = sum_y T_y P_y.
 For |F| >= 3 let h_F = number of sites between flips in the S-gaps, g_F = in the I-gaps (inside [f_1, f_last]).  c_F is R-nontrivial at f_1 and L-nontrivial at its last bubble, so
     |T_F| <= xi_F C^{|F|} min{ (C/q)^{h_F} T_{f_last},  (C/q)^{g_F} T_{f_1} },      E xi_F <= 1,                                     (FM)
 by a first moment with worst-case denominators: peel the layers of V next to the slice; numerator (positive in the L view resp. R view) is multiplied by a0^{|F|}
 per layer and summed over the 2^{|F|} moves; the denominator T_{f_last} follows the SAME last walker and loses at most q^{-1} per layer; closing the last bubble
 kills the term (L-trivial), so only the S-gaps can close, which takes >= (gap)/2 layers.  Needs 2^3 a0^3 q < 1 and q large.
 The same for G_F (state side).  Hence |T_F G_F| <= xi xi' C^{|F|} (C/q)^{2 max(g_F,h_F)} (T_{f_1} P_{f_1} + T_{f_last} P_{f_last}), no exponential loss, summable over F:
     E ln Z <= E ln Z_1 + ln(1 + C n).      No slope control, no slab, valid for every slice.
 Compare: termwise bounds with patterns A instead of flips lose C^{|A|}; the point is that T_A = q^{-g} T_{a1} + (L-nontrivial part) EXACTLY.

## R37  COMPLETE PROOF PLAN for linear_variance, q large (2026-12-23)   [paper; every step elementary; supersedes R26, R28-R30, R33-R36]
 Notation: c = 1/q, a0 = q/(q^2+1).  Pattern A = I^{..}S^{h1}I^{g1}S^{h2}...S^{..} with walls a_1<...<a_{2m+1}; w_y one wall.  T_V(A) operator side, P_A(phi) state side.
 N_V(A) := T_V with every I-bubble I^g replaced by I^g - c^g S^g ("L-nontrivial on every I-bubble").  N >= 0 (sum over strings in the L view).  Same N_phi(A).
 (1) EXACT HARMONICITY.  Walls at bond centres, one Haar layer u next to the slice:  E_u N_{V'u}(A) = a0^{2m+1} sum_{+-} N_{V'}(A+-).  N = 0 when an I-bubble closes
     (a0^2(q^{-g-2}+2q^{-g}+q^{-g+2}) = q^{-g});  N(two bubbles, S-gap closed) <= N(merged bubble).
 (2) FIRST MOMENT, POLYMER WEIGHTED.  Fixed weights p_y >= 0:  E[ sum_A c_A p_{a_last} N_V(A) / sum_y p_y T_V(w_y) ] <= sum_{shapes} c_shape rho^{h(shape)},  rho = C a0,
     h = number of sites in the S-gaps.  Proof: denominator loses at most 1/(2q) per layer with the SAME motion of the last wall; numerator a0^{2m+1}.
     State side: same with phi = K_s|0>, bound 1 instead of rho^h is enough.   Mirror version: S-bubbles, R view, first wall, I-gaps.
 (3) UPPER TAIL.  e := ln sum_x a_x P_x(K_1 psi) - ln sum_{x,z} a_x T_{xz}(K_1) P_z(psi).  E e^e <= C (interface basis: |F| >= 3 terms are bounded by (2) and its mirror).
 (4) LOWER TAIL.  Fix x, z = argmax_z T_{xz}P_z.  Pinch the d = C ln k sites left of z (R sense) and right of z (L sense): costs C per site, also for negative moments.
     After pinching, every other string pattern has an I-bubble behind an S-gap >= d (right side, L view) or an S-bubble behind an I-gap >= d (left side, R view), so by
     (2) used on BOTH factors its weight is <= xi xi' rho^{2d} T_{a_last}P_{a_last} <= k^{-C} sum_z T_{xz}P_z.   NO slope condition.
     On the bad event (probability k^{-C}) use the deterministic bound e >= -C k.  Hence E e^2 <= C (ln k)^2.
     Wide a:  e >= sum_x pi_x e_x with pi_x independent of the single-site unitaries at the slice; (2) controls E sum_x pi_x 1(bad_x) without a union bound.
 (5) DOUBLING (R35a): sqrt(G_j) <= sqrt(G_{j+1}) + C sqrt(t/2^j-block count) ln(block size); sum over dyadic scales = O(sqrt t).  One layer: Var <= C.   ==> Var S_t <= C t.

## R38  Details of R37   [paper]
 (a) RECURSION (replaces the dyadic tree).  VV(k) := sup over m >= 0 and weights a >= 0 of E_{K_m} Var_{K_k}( ln sum_x a_x P_x(K_k K_m |0>) ).
     VV(k1+k2) <= VV(k1) + ( sqrt VV(k2) + sup ||e||_2 )^2, e = slice error for V = K_{k1}, state K_{m+k2}|0>.  So ||e||_2 <= C (1 + ln k1) gives VV(2k) <= ( sqrt(2 VV(k)) + C ln k )^2,
     VV(2^j) <= C 2^j, and binary digits (triangle inequality) give VV(t) <= C t.  Var S_t <= VV(t) with a = delta_x.  VV(1) <= C(q) because each gate touches one P_x.
 (b) DUALITY LEMMA.  Call a random pair (b,w), b,w >= 0 on the cuts, r-dominated if E[ sum b_y p_y / sum w_y p_y ] <= r for EVERY p >= 0.  If (b,w) is r-dominated and
     independent of phi, then E[ sum_y b_y N_phi(A_{s,y}) / sum_y w_y P_y(phi) ] <= r lambda(s) for every shape s (y = position of the last wall), with
     lambda_m(s) <= 2 q a0^{|s|} sum_{s'} lambda_{m-1}(s'), lambda = 1 for one wall and for m = 0.   (One layer maps (b,w) to (b(.-1)+b(.+1), w(.-1)+w(.+1)), again r-dominated.)
     Apply it first to V (gives (N_V(A_{s,.}), T_V(.)) is rho^{h(s)}-dominated), then to phi with b = N_V, w = T_V.   No union bound over places.
 (c) Loss constants: the left window d1 must be much longer than the right window d2, because the pinching cost per site C(q) can exceed 2 ln q:  rho^{2 d1} << e^{-C(q) d2}.
 (d) Sums over right structures must use the flip basis (constant factor per flip).  Bounding single strings by runs of I loses (1-c^2)^{-g}, exponential in the bubble length.

## R39  Gap in R37 (lower tail) and a repair   [paper, not yet checked numerically]
 GAP.  R37 step 4 bounds the right excess (window pinned to I^d S^d, right side L-nontrivial) by absolute values in the flip basis and needs max(h,g) >= D/2, i.e. BOTH views.
   For strings with nothing on the left of the window and an odd number of flips on the right, the first S-bubble is the window S^d itself.  It is not orthogonal to I^d,
   so the R view is not available, the interior I-gaps are not suppressed, and the sum diverges.  Cross terms (T close to one valley, P close to another) cannot be bounded
   by the first-moment method.  So R37 as written is incomplete.
 REPAIR.  Put s ~ C ln k averaged layers L between V and psi' :  K = V L psi'.
 (a) Flips are conserved by averaged layers and two flips in one gate give 0 (proved in Lean: M3, m3_gate_ff / _tt / _tf).  A sector with r flips decays like (2 a0)^(r s).
 (b) Let Gbar = E_L P_.(L psi').  Split Gbar = H + Err, H = sector with at most one flip = sum_y beta_y <w_y| , H(w_y) = Gbar(w_y), |beta_y| <= C Gbar(w_y).
     With C2 = c^2 (blocks of two sites) and the window I^d S^d at z:
       <T| Pi x W x Pi |H> - T(w_z) H(w_z) = C2^d sum_{y >= z+d} beta_y N T(I^z S^d I^{y-z-d} S..) + C2^d sum_{y <= z-d} beta_y R T(I^y S^{z-d-y} I^d S..),
     N = last I-bubble subtracted, R = first S-bubble subtracted.  Only patterns with three walls occur, and the factor C2^d is explicit.
 (c) New definition  N T(A) = T(A) - c^g T(A with its LAST I-bubble filled by S), g = size of that bubble.  Nonnegative already by the Lipschitz property, and
     N(avgG T) <= avgG(N T).  First moment with constant potential:  E[ N T_V(A) / T_V(w_last) ] <= C.  The factor rho^h is no longer needed.
 (d) Err has at least two flips.  Its contribution is at most sum_{r>=2} (C M (2 a0)^s)^r q^(s+2), M = O(k) the size of the light cone, so it is tiny for s >= C ln k.
 (e) Still needed: flips outside the light cone of V contribute 0 (light cone lemma), and the first-moment bound jointly for V and psi'.
 Numerical check of R39 (work/num/slice.py, q = 2,3,8, up to 8 sites): identity (b) holds to 1e-16; N >= 0 and N(avg T) <= avg(N T): 0 violations in 64512 cases.

## R40  Final form of the slice estimate, written for Lean   [paper; replaces R37 steps 1-4]
 Notation: c = 1/q, w_y = cutA y, T_x(B) = chT (cutA x) V B, G = P_.(psi'), Gbar = E_L P_.(L psi') with s averaged layers L, tr = flip transform of M3 (flips from the left, background I).
 fw(B) = first S-site.  Rf T(B) = T(B) - c^len T(B with its FIRST S-run replaced by I)  (mirror image of N).
 (1) STEP.  Rf(avgL T)(B) <= sum_B1 w(B1) Rf T(B1);  fw(B1) = fw(B) +- 1 if that wall is active, else fw(B);
     mass for each value of fw(B1) at most (a0 or 1) (2 a0)^(number of other active walls).  If the first S-run closes, the term is 0.
 (2) FM.  If sum_{fw B = y, fw B' = y'} C(x,B,B') <= Q(x,y,y') then E_{V,psi'}[ sum C Rf T_x(B) Rf G(B') / sum Q T_x(w_y) P_{y'}(psi') ] <= const.
     Induction on the depth of V, then of psi'.  A pattern that has become a cut in V is finished with V fixed.  Needs 2 q a0 (2 a0) <= 1/2, i.e. q large.
 (3) PINNING.  For a set W of sites pinned to w_z :  T_W(B) = c^{#(B != w_z on W)} T(B with W set to w_z).  Phase average + Haar layer gives  pair(T_W, Gbar) = sum_F tr T_W(F) tr Gbar(F).
     tr T_W(F) = 0 if F has a flip I->S on a site pinned to I, or S->I on a site pinned to S.
 (4) LEFT EXCESS = sum over F with a flip in [0, z-d), [z-d, z) in W.  Such F start with e_I, which is orthogonal to I, so |tr T_W(F)| <= sum_B |cf| c^{..} Rf T(..).  One flip: factor c^d.
     Two or more flips: every flip gains (2 a0)^s from the s averaged layers, the sum over positions costs O(k) per flip.  Denominator: F_b(phi) >= q^{-(s+4)} D_Q / (2s+3).
     RIGHT EXCESS with the left side pinned to I = mirror image.  Total:  E[ sum_x a_x sum_z excess / F_b ] <= C k^C C^s ( q^-d + q^-s ).
 (5) LOWER TAIL.  Pin the 2d window sites (negative moments of one-phase functions, C per register).  Then E|Y_W - m| <= C sqrt(delta k) m for the remaining sites, since the pinched values
     decrease in mean by at most the excess.  Sites outside the light cone of V cost nothing.
 (6) UPPER TAIL = case d = 0, z = right edge of the light cone.

## R41  linear_variance for every q >= 16   [Lean, 2026-12-23 14:41; proof = R37 with the slice estimate R40]
 Theorem `linear_variance_large : LargeQ LinearVariance` (q0 = 16), axioms propext, Classical.choice, Quot.sound.  Modules, in order:
  G2 definitions (Lip, fw, Rf, pinT, ftr, Zpin, FaP, bW).   N1 `rf_step`: one averaged layer moves the first wall like a walk, all other walls cost 2 a0.
  FM `fm_joint`: joint first moment of patterns with extra walls <= 16 times the single walls.   LC `lc_left, lc_right`: sites outside the light cone are contracted trivially.
  SY `refl_sym`: reflection of the chain preserves the ensemble.   PN `pin_avg`: Haar average of the pinned purities = pairing of flip transforms.
  PA algebra of pinned patterns.   EV `excL_le`: flips to the left of the window have weights lam^s (q^-d + k lam^s), lam = 2q/(q^2+1), s averaged layers.
  EX `exc_total`, XS `exc_slice`: mean relative excess over the single walls.   NG `onePhase_neg, chain_lower`: lower tail for a chain of random phases.
  DN `cut_lays_ge`: cuts at distance <= j before j layers are comparable up to q^(j+2).
  UT `upper_tail`, LT `lower_tail`: the slice error ln F_a(V phi) - ln F_b(phi) has second moment <= C (1 + ln k)^2.
  ES `vb_step`: Var_{k1+k2} <= B1 + (sqrt B2 + C(1+ln k1))^2 (Efron-Stein for two blocks), `vb_base`.   RC `rec_real`: solution A k - B k^(3/4).   LV: assembly.
 Where q >= 16 is used: only in FM (the factor 4 a0 per layer must be <= 1/4) and in the choice of s in UT, LT (q lam^2 <= 4/q <= 1/4).

## FAILED APPROACHES, continued   [record]
 19. Removing the pins on the left window by positivity: mixed positivity in the left and the right view is false.
 20. Peeling extra layers until the light cones of two slices overlap: outward steps of a wall cost a factor 2 per layer in the worst case and never close.
 21. l2 norm of the flip sectors (Cauchy-Schwarz over the whole light cone): loses q^(size of the light cone).
 22. Inserting block-Haar layers at the slice: controls only the mean of ln P, not its fluctuation.
 23. Slice error C ln t at every scale instead of C ln k: gives only Var <= C t ln t.
 24. Uniform one-layer Lipschitz bound of E ln P for all states; operator-norm version of the string bound (loses a factor 4 per layer);
     second-moment bootstrap with union bounds over the places.

## R42  What blocks linear_variance for 2 <= q <= 15, and unbounded_variance   [paper analysis, 2026-12-23 15:28]
 (Status 17:20: the obstruction in (a) for linear_variance was removed by fractional moments, see R43; (b), (c) are kept as a record.)
 (a) Where q >= 16 enters R41.  FM peels layers of the quenched operator and state; patterns with a second wall gain (2a0)^2 per layer, while the single-wall
     denominator loses at most q per layer (deterministic).  Contraction needs 4 q a0^2 < 1, i.e. q >= 4 with a geometric series (q >= 16 with the constant 1/4 used).
     XS compares the single walls of the state below the s averaged layers with those above them; deterministic loss q per layer against the gain (2a0)^2:
     q (2a0)^2 < 1 iff q >= 4.  For q = 2, 3 both comparisons must use the TYPICAL loss e^(v*) of R27 (v* = -ln(2a0) + gap) with fractional moments.
     Margins (2a0)^2 e^(v*) = 2a0 e^(gap): q = 2: 0.970, q = 3: 0.866.  So q = 2 has about 3% per layer.
 (b) A cheaper upper tail for all q.  Compare log F_a(V T psi) with log F_bbar(psi), bbar = weights of V averaged over the s layers T (linear in T).
     The denominator does not depend on T, so E_T F_a / F_bbar = 1 + (relative excess), with no loss q^s.
     The deterministic gap between F_bbar and the quenched F_b(V T) is at most s ln(2 a0 q) + 2 ln q.  But the lower tail still needs the pinned excess to be small relative to
     the QUENCHED wall after T, which again needs 2 a0 e^(gap) < 1 with typical (fractional) bounds, and FM itself needs a fractional version (as Q1, with the joint
     y ~ y' structure).  Not used: R43 does the fractional version of FM and XS directly instead.
 (c) Targeted moves.  The multi-flip weights of EV are uniform in |y - y'| <= s.  A typical bound needs them matched to the one-walker kernel.
     The first flip walks like a persistent walk (moves in runs, switches with weights c^2 v^2 and v^2).  Its large deviations must not be wider than those of the biased AM-GM walk of
     the denominator; with a 3% margin this has to be exact.
 (d) unbounded_variance.  Newman-Piza route: Var S >= sum_layers R_s^2 / (K_s Var h), K_s <= depth + 1 (light cone, LC), R_s = sum_x Cov(S, h(g_x)) for an LU-invariant
     test function h of one gate.  Low-degree test functions suffice in principle (the linear part of -log P in one gate is a degree (2,2) polynomial).
     Missing: R_s >= c.  The one-gate linearization gives R_s ~ -sum_x E[pi_x rho_x] with pi_x a quenched wall occupation, but (i) there is no exact sum rule
     sum_x pi_x = 1 for the circuit (no positive path representation of the quenched purity), (ii) the slice error of R41 is O(ln k) in L2, far too large to be
     subtracted from an O(1) response, (iii) dilution by identity has F(1) - F(0) = E S_t - E S_(t-2) exactly (merging of layers), but the derivative at the Haar point
     needs convexity (supermodularity of S under gate removal), which holds for positive polymers but is unproved here.
     Converting a singular perturbation (identity atom) into a bounded test function costs a polylog factor per layer, and sum 1/(k log^m k) < infinity.
 (e) Further routes for unbounded_variance checked on paper and rejected  [2026-12-23 15:57]:
     25. Two new layers on top: Var S_(t+2) = Var G(psi_t) + E Var(S_(t+2) | psi_t) with G(psi) = S_t + Theta(psi), |Theta| <= C(q).  The fresh layers add c > 0,
         but Theta (local curvature of the entanglement profile at the cut) can lower the variance by 2 C sqrt(Var S_t); one needs Cov(S_t, Theta) >= -small,
         which is false in the KPZ picture (a high value at the cut is smoothed by the next layers).  Same for a new bottom layer.
     26. Jensen gap versus variance: the quenched gap (proved) gives log E e^(-(S - E S)) >= delta t, but bounded variance only bounds the tails from above,
         so there is no contradiction; Freedman's inequality gives only that the predictable quadratic variation is >= c t on SOME event.
     27. Large q: the one-gate variance is O(1/q^2) and quenched = annealed up to C/q per layer (R31), so the weak-noise (Edwards-Wilkinson) regime gives
         Var S_t >= c sqrt(t)/q^2 only for t <= T(q).  UnboundedVariance needs t -> infinity at FIXED q, so this gives sup_t Var S_t >= c(q) with c(q) -> infinity
         as q -> infinity, not the target.
     28. Smooth dilution (gates replaced by a law nu with bounded density near the local unitaries): needs convexity of the dilution polynomial AND a per-layer
         bound O(1) on the total influence; with the deterministic influence bound the loss is a power d^(-9) per layer (codimension 9 of U(2) x U(2) in U(4)).
     29. Definitions re-audited for degeneracies (15:57): airy is absolutely integrable (|integrand| = exp(-s^2 + 1/3 - x)); the Fredholm series of goeTracyWidom
         is absolutely summable by Hadamard's inequality (k-th term <= k^(k/2) C^k / k!), so tsum and the integrals are the genuine ones.  If goeTracyWidom were
         identically 0 or 1, TracyWidomLaw would be trivially true (take v > ln q or v < 0), but it is not.  No part is trivially true or false.
     30. [paper, exact] The Doob martingale of the PURITY is explicit: M_s := E[P_mid(t) | first s layers] = sum_x u_s(x) P_x(psi_s), u_s = annealed backward
         one-wall kernel (A_s^T ... A_(t-1)^T e_mid).  Hence -S_t = t ln(2 a0) + sum_s ln(1 + xi_s), xi_s = sum_x pi_(x,s) (w_(x,s)/a0 - 1), where
         w_(x,s) = P_x(s+1)/(P_(x-1)(s) + P_(x+1)(s)) in [1/(2q), q/2] (O1), pi_(.,s) is predictable with sum_x pi_(x,s) = 1, and the w's of one layer are
         conditionally independent with mean a0.  The martingale part m_s of ln(1+xi_s) has E sum m_s^2 >= c delta t by the quenched gap (localisation of pi),
         and the compensator a_s = E[ln(1+xi_s) | past] <= 0 is comparable to -E[xi_s^2 | past].  Bounded variance would force M_t + A_t to be nearly constant,
         i.e. a near-perfect anticorrelation between the martingale and its compensator; this is consistent (it happens in KPZ up to t^(2/3)), so no contradiction.
         Equivalent form: with G_s = E[S_t | past] + ln M_s (Jensen gap of the future), the increments of E[S_t | past] are -ln(1+xi_s) + (G_(s+1) - G_s);
         a lower bound E[(increment)^2] >= c/(t-s) would give unbounded_variance, but it needs the response of the future Jensen gap to one layer.
     31. Gaussian (Ginibre) gates and the first Wiener chaos  [paper]: S is invariant under a phase g -> e^(i phi) g of each gate, and the first chaos
         (degree (1,0) and (0,1) in the entries of g) is odd under this phase, so it vanishes; the Gaussian lower bound Var S >= sum_g |E grad_g S|^2 is 0.
         The first nonzero chaos has degree (2,2) and needs the same response bound R_s >= c as (d).

## R43  linear_variance for every q >= 2 by fractional moments   [Lean, 2026-12-23 17:01; extends R41 from q >= 16 to q >= 2]
 Theorem `linear_variance_all : AllQ LinearVariance` (module LVF), axioms propext, Classical.choice, Quot.sound.
 R41 used q >= 16 only through DETERMINISTIC losses (a single-wall purity can drop by a factor q per layer).  R43 replaces each of them by the TYPICAL loss,
 measured with the fractional moment theta = 1/11 and the negative moment theta' = theta/(1 - theta) = 1/10 (a Hoelder pair).  Steps and modules:
  1. One gate [NM `negB_ratio`].  For an active cut z and a Haar gate u, X = T(u)(cut z) satisfies A m <= X <= B m with m = E X = a0 (T(z-1) + T(z+1)),
     A = (1 + q^-2)/2, B = (q^2 + 1)/2 (Lipschitz bounds only).  Convexity of x^(-theta') (the chord on [A, B]) gives E (X/m)^(-theta') <= kappa(q), the chord at 1.
     G := kappa^10 is the typical loss per layer.  [Lean `nm_rho`, `nm_G_lt_q`, `nm_G_le_two`]: lamq G < 1 and G < q for every q >= 2
     (q = 2: lamq G <= 0.985; q = 3: <= 0.885; q >= 4: G <= 2, so lamq G <= 4 a0 < 1).  The margin at q = 2 is about 1.5% per layer.
  2. Reverse Minkowski for the exponent -theta' < 0 [NM `negB_sum`, `negB_iter`]: if int X_i^(-theta') <= A_i^(-theta') for each i, then
     int (sum_i X_i)^(-theta') <= (sum_i A_i)^(-theta').  No independence is needed (it follows from convexity).  Iterated over layers with conditional bounds.
     Hoelder [NM `negB_holder`]: int (N/D)^theta <= (int N / A)^theta whenever int D^(-theta') <= A^(-theta').
  3. NS `ns_layers`: a nonnegative combination of cut purities of a state after s Haar layers has the negative-moment bound (its mean) / G^s.
  4. KM `km_flip`: the flip kernel of one gate in the evolution of EV is rank one, v^2 (1, c)^T (1, c), with c = 1/q and v^2 = 1/(1 + c^2).  By an intertwining
     identity the first flip walks EXACTLY like a single wall of the averaged layers: its weight is <= kappa q wkK(evB x, evB y'), where wkK is the single-wall
     kernel of the averaged layers and evB(y) = y + 1 for even y, y for odd y.
  5. EVF `excL_leF`: the flips to the left of the window have weights K (q^-d + (R - L + 1) lam^(m+1)) wkK(evB y, evB y') with K = 360 q^2, i.e. EV with the
     uniform weights replaced by the single-wall kernel.
  6. FMF `fm_jointF`: int (num/den)^theta <= K for the joint first moment of patterns with extra walls (as FM), for every q >= 2.  The cone of patterns is the
     one of FM.  One fractional step has the kernel fmK(r a0, r) and the mean of the denominator is den/r.  Patterns with a second wall satisfy
     K_ext <= rho^theta (K + K_ext) with rho = lamq G < 1, so K_ext <= M K, M = 1/(1 - rho^theta).  All patterns together: G^theta (1 + M) K.
  7. EXF `exc_totalF`: int (total excess / denK)^theta <= K (J (q^-d + (k + 1) lam^(m+1)))^theta, where denK is the reference sum through wkK.
     The left and right parts are bounded separately; each part may be negative, and the total is >= 0 (from XS).  The shift evB is at most 2-to-1.
  8. XSF `exc_sliceF`: int (excS / F_b)^theta <= K (J G^(m+1) (q^-d + (k + 1) lam^(m+1)))^theta.  It uses Hoelder (2) with the negative moment (3) of F_b over
     the top m + 1 layers, whose mean is denK.
  9. UTF `upper_tailF`: the elementary bound (ln f - ln g)_+^2 <= 2 (ln P / theta)^2 + (4/theta^2) P^(-1) (f/g)^theta, with P = 1 + the bound of 8, together with
     phase Jensen as in UT.
     LTF `lower_tailF`: as LT, with the deterministic loss D1 = ln(2k + 1) + (k + 2) ln q of `lt_log_loss` and the bound I <= A0 + (1 + D1^2) (B' x)^theta.
     With d = m + 1, the decay rho' = max(G/q, G lam) < 1 absorbs the polynomial factors.
  10. LVF: the assembly of R41 (ES `vb_step`, RC `rec_real`, `lv_varEntropy`) with these two tails.
 Modules, after those of R41 and in this order: NM KM FMF EVF NS EXF XSF UTF LTF LVF (about 220 kB).  Build of the submitted file, run in work/:
   python3 merge.py cand8 annealed,quenched_gap:all,quenched_rate:all,self_averaging:all,linear_variance:all
     "<CircuitKPZ.annealed_all, CircuitKPZ.quenched_gap_all, CircuitKPZ.quenched_rate_all, CircuitKPZ.self_averaging_all, CircuitKPZ.linear_variance_all>"
     A1 A2 A3 A4 B1 A5 A6 A7 K1 A8 G0 M1 M2 M3 R1 M5 M6 M7 M7b M9 M10a G1 R2 R3 R4 S0 S1 S2 S3 M8 Q1 Q2 S4b S5b G2 N1 PA DN LC PN SY NG FM EV EX XS UT LT ES RC LV
     NM KM FMF EVF NS EXF XSF UTF LTF LVF
   (with the angle brackets of the anonymous constructor in place of < >).

## R44  unbounded_variance: two reductions and a new obstruction   [paper, 2026-12-23 17:45; from an independent pass, not formalised]
 32. Reduction to one response lemma, with all constants fixed  [paper sketch; steps (a), (b) checked by hand, (c) open].
     nu = (1 - eta) (Haar conditioned on a small ball around 1) + eta Haar, so r = d nu / d Haar is bounded; K = ||r||_2^2.  For a set J of gates,
     F(J) = E S_t with the gates of J drawn from nu, a(J) = F(empty) - F(J).  Slab j = layers at depth (A^(j-1), A^j] from the top (A a large constant).
     (a) a(slab j) >= c A^j for a positive fraction of the scales j <= m, for suitable t (near-identity layers raise S by at most kappa per layer on average,
         kappa small; E S_t / t -> v > 0 gives E S_t - E S_(t - A^j) >= (v/2) A^j at many scales).  No slice estimate, no ln k error.
     (b) Tile a slab into blocks B of at most b gates.  a(B) = -E[S (prod_(g in B) r(u_g) - 1)] lies in the Hoeffding components indexed by subsets of B, which
         are orthogonal for disjoint blocks, so Var S_t >= K^(-b) sum_B a(B)^2 >= K^(-b) sum_j (sum_(B in slab j) a(B))^2 / (C A^(2j)).
     (c) KEY LEMMA (open): sum_(B in slab j) a(B) >= c' a(slab j) for the good scales (approximate subadditivity of the response; an error linear in the slab
         depth is allowed, and b may grow like c ln j).  With (a), (b), (c): Var S_t >= c m, i.e. >= c ln t along a sequence of times.
     Contrapositive [paper]: if sup_t Var S_t < infinity then sum_B |a(B)| = o(A^j) on good scales for EVERY bounded-density nu and block size, i.e. the Haar
     law would be a critical point of the entropy velocity in all directions.  (c) is again a first-order response bound (as R42 (d)); it removes only the
     codimension loss of items 28 and (d)(iii).  Numerics, q = 2, t = 6, 8, exact identity instead of nu (evidence only): the per-gate response of K adjacent
     removed gates decreases with K (0.515, 0.487, 0.474 for K = 1, 2, 3 at t = 6, depth 2) and stays above the per-gate value of a full layer (0.448).
 33. Reduction over sparse layers  [paper; the decomposition lemma checked by hand, (i) and (ii) open].  With I_j = E Var(S | all layers except j) and
     I_ij = (1/4) E |Delta_i Delta_j S|^2 (resampling of whole layers), the Hoeffding decomposition over layers gives, for any set Sigma of layers,
     Var S >= sum_(j in Sigma) (I_j - sum_(i in Sigma, i != j) I_ij).  So it suffices to have (i) I_(d_j) >= c at sparse depths d_1 << d_2 << ...
     and (ii) I_(d,D) -> 0 as D -> infinity (loss of memory: two states differing in one distant layer synchronise under the same later gates).
     Both open; (ii) is a "one force, one solution" property for which the usual monotonicity / L1-contraction proofs have no analogue here.
     Caveat [heuristic]: in the KPZ picture the influence of a whole layer at depth d below the top decays (Efron-Stein forces sum_d I_d >= Var ~ t^(2/3),
     consistent with I_d ~ d^(-1/3)), so (i) is expected to FAIL for d_j -> infinity, and with I_d -> 0 the bound sum_j I_(d_j) converges for sparse depths.
     Reduction 33 is therefore not a promising route.
     Numerics, q = 2, t <= 9 (evidence only): Var S_t is about 0.037-0.040 for t = 5..8 with no resolvable growth (crossover regime); I_(0,d)/I_0 decreases
     from 0.20 (d = 1) to 0.07 (d = 4) and is then flat up to d = 7.
 34. Remark on soft arguments [heuristic; no certificate, not a claim of impossibility]: Bernoulli last-passage percolation in 1+1 dimensions with the
     atom at the maximal weight above the oriented-percolation threshold has independent space-time noise, a light cone, translation invariance, linear variance
     bounds and non-trivial one-step noise, but (flat edge, recalled from the literature on oriented percolation, not re-derived here) bounded variance in the
     directions of the flat edge.  An argument that used only these properties would also apply to that model, so a proof for the circuit will need
     Haar-specific input, e.g. the absence of atoms in the Haar law or the layer-merging identity (U2).
 35. Why the response lemma of 32 (c) is hard: an exact split  [paper, 2026-12-23 17:52].  Let psi = psi_s (state after layer s), M_s(psi) = E[P_t | psi_s = psi]
     = sum_y u_s(y) P_y(psi) (annealed future, exact) and J(psi) = E[S_t | psi_s = psi] + ln M_s(psi) >= 0 (Jensen gap of the future).  For a set A of gates of
     layer s replaced by the identity (state psi^A):  a(A) := E S_t - E S_t^(A) = D(A) + E[J(psi) - J(psi^A)],  D(A) = E ln(1 + sum_(y in A) pi_y (R_y - 1)),
     pi_y = u_s(y) P_y(psi)/M_s(psi), R_y = P_y(psi_(s-1))/P_y(psi_s) in [q^-2, q^2].
     (i) [paper] If all R_y >= 1, the direct part is subadditive: ln(1 + a + b) <= ln(1 + a) + ln(1 + b) for a, b >= 0, so sum_y D({y}) >= D(A) (a Newman-Piza
         type sum rule for the ANNEALED future, independent of the spread of pi).  [heuristic] For large q, R_y is typically about q^2/4, but R_y < 1 has positive probability.
     (ii) [heuristic, single-wall model of the future] The future part works against it: J(pi) = -E ln sum_y pi_y W_y with E W_y = 1 satisfies 0 <= J(pi) <= sum_y pi_y J(delta_y), and removing a
         gate concentrates pi, which tends to INCREASE J.  In the KPZ picture the correlation length of the future (depth^(2/3)) equals the spread of pi, so the
         two parts are of the same order and no separation of scales is available.  This is where every route in R42 (d), (e) and R44 stops.
 36. Exponential moments once more  [paper, 2026-12-23 21:49; refines item 26]: the quenched gap gives E e^(-(S - E S)) >= e^(delta t); with 0 <= S <= t ln q this
     only yields P(S <= E S - delta t/2) >= e^(-(ln q - delta) t) (approximately), whose contribution to the variance tends to 0.  A contradiction with bounded variance would need
     sub-exponential control of the lower tail of S at scale O(1); Azuma does not give it (the Doob increment of one layer is only O(t) deterministically) and
     fractional moments of the purity (as in the quenched gap) give only UPPER bounds on the probability of a large purity.  Not a route.
 37. Higher-order dilution terms  [paper, 2026-12-24 01:53; quick check]: in the Hoeffding expansion over the gates of one layer, S = sum_B S_B, the dilution
     values are F(A) - F(empty) = sum over nonempty B contained in A of c_B, with c_B = E[S_B at g_B = identity], and the sum over all B is -(E S_t - E S_(t-2)), about -2v.
     The variance only sees ||S_B||_2^2, and a point value c_B at the identity is not controlled by ||S_B||_2 (the same codimension obstruction as item 28),
     for second- and higher-order terms just as for first-order ones.  Not a route.
