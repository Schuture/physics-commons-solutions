# Notes

Status labels: [Lean] proved in Lean (in `Solution.lean`), [paper] proved on paper, [conj] conjectured, [failed] tried and abandoned.
All lemma names below are in the namespace `BHC` (route construction: `BHC.Prm`) of `Solution.lean`.

## Status
- [Lean] **L4**, `bose_unit_filling : BoseHubbard.UnitFillingCondensation` (`submission.json`: mode `unit_filling`). Official checker on this folder (2026-12-23 11:31 EST): valid, milestone L4, score 100.0.
  Axioms: `propext`, `Classical.choice`, `Quot.sound`.
- [Lean] L3 is contained in it: `BHC.unit_ground : UnitFillingGround` (r_0 = 4*2592).
- The positive temperature part is `BHC.unit_thermal`: there is r_0 such that for all t, U > 0 with t/U > r_0 there are beta_0, c > 0 such that for every beta >= beta_0
  the Gibbs state with N = L^3 on the torus of side L has condensate density >= c for all L >= L_0(beta). r_0 is not computed; it results from a finite chain of explicit choices.
- Open gap: L2 (for every fixed U nu / t, a condensate fraction bounded below uniformly in the filling for all large integer nu) is not proved here. It is a separate milestone. There is no open gap in L4 or L3.
- No code was copied from other projects. Everything in `Solution.lean` was written for this task and uses only Mathlib and the given `BoseHubbard.lean`.
- Sources of the main idea of the L4 proof (second moment comparison of path measures along random routes of cells), both linked in the task statement, both not refereed:
  the preprint on dilute continuum gases (OpenAI, September 27, 2026; read: sections 1-5, 8, 9 and the beginnings of 6 and 10) and its transfer to the lattice at low filling and U/t >= U_0 by
  Goel (hexagonmath 2612.04104, v3; read completely). Neither of them covers filling 1 or U/t -> 0, so neither contains a milestone.
  Ideas taken over from them: exchange of one particle path per cell along a random route inside one short imaginary-time slab, the second moment comparison, random skeletons with bounded encounter moments.
  Derived here: the version for filling 1 and U/t -> 0 with cells of the size of the healing length, the discrete path expansion with a fixed time step, the uniform selection in the smallest sufficiently
  occupied core (in place of detours around bad cells), the environment estimate from the lattice Hamiltonian, the summation over the bad lines, and all proofs.
  Nothing in the Lean file relies on these preprints: everything is proved from Mathlib.
- The L3 proof (two tags on one path) was derived for this task; it uses no idea from a specific paper beyond textbook tools.

## Proof of the positive temperature part (L4) [Lean]
Shift representation as in L3: functions on occupation numbers with weight 1/W(n), W(n) = prod n_x! ; eH_N(b) = exp(-b H_N), Z_N = Tr eH_N(beta) [`Zt`], gam(x,y) = unnormalised one-particle
density matrix [`gam`]. s = cell size with K_0 t <= U s^2 <= 4 K_0 t (healing length) [`cell_size`], Lambda large, slab length tau = s^2/(Lambda t). In the slab a free particle moves only by about s/sqrt(Lambda), and
U tau <= 4K_0/Lambda is small.

1. Path expansion of one slab [`path_expansion`]. For one fine time step tau/M (M depends on the volume) the kernel of exp(-tau H) is, up to a factor 2, a sum over occupation numbers K of discretised paths ("lines")
   with weight mnl(pp)(K)/W(K) * exp(-EE(K)), pp = product of heat kernels, EE = interaction energy. Uniform in N' <= L^3 and in nonnegative boundary functionals. The rest of the time circle enters through one kernel
   RR(final, initial occupation numbers). No limit M -> infinity is needed later.
2. Heat kernel of the torus [`heat_upper`, `heat_moment`, `heat_fail`, `heat_stay`, `heat_box`]: upper bound C/s^3 with exponential decay, exponential moments, paths leaving a box are rare, and a lower bound for paths confined to
   a box with aspect ratio rho (weight >= s^-3 exp(-C rho^2)/C).
3. Trace tools: Hoelder inequality for traces [`TT_holder`], insertion of particles [`insertion`], change of N at bounded cost [`chem_low`, `chem_high`].
4. Density bounds: exponential moments of the density after heat smoothing [`density_exp`], exponentially small probability of a low density in a smooth region [`density_lower`].
5. Environment theorem [`environment`, `env_functions`, `env_torus`]: for the background configuration with holes at the final and initial time (hole functions CY, CS) and an attraction to a few extra lines (cx), the total weight
   of the event "in given cores of radii w_j s there are at most kappa s^3 eligible lines" is at most C exp(C (sum CY + sum CS + sum cx) - c_1 s^3 sum w_j^2) Z. The constant c_1 does not depend on Lambda.
6. Routes. Layers of width s perpendicular to the first axis; a skeleton z_0, ..., z_l of transverse positions with steps <= H s. In layer j one line is chosen uniformly among the eligible lines (those which stay within s of their end point)
   in the smallest core around z_j that contains more than kappa s^3 of them [`rad`, `Good`, `sel`]. The l+1 chosen lines are replaced by new lines: new line i starts where old line i starts and ends where old line i+1 ends;
   the last one ends in the target box; its law is the box-confined free bridge [`NL`, `pb`, `nu`]. The result has one particle displaced from the target box to layer 0 at the final time.
7. Cauchy-Schwarz [`second_moment`, `route_cs`]: (sum_w AA(z^w))^2 <= (weight of the open configurations) * sum_{w,w'} SP(z^w, z^w'). The open weight is <= 2 sum gam(x,y) over the two boxes [`open_le`].
8. First moment [`AA_lower`]: AA >= Z/4, because the event that some layer has no admissible core has small weight by 5.
9. Second moment. After expansion of the products of occupation numbers [`pair_expand`] the summand contains two routes that share the new lines with index in a set h. An index is bad if the two skeletons are close there on the scale 8s, R_j^2 s or
   R'_j^2 s (R_j, R'_j = radii). At quiet indices the lines of the two routes do not meet, and radii and selection probabilities depend only on the common background [`quiet_ne`, `Hit.cnt_eq`, `Hit.sel_eq`]; shared new lines have
   bad indices [`Hit.h_sub`, `Hit.nxs_sub`]. Interaction energies [`Hit.energy`]: EE(K)+EE(K')-EE(Omega) >= EE(background) - attraction of the shared new lines - (U tau/2)(2k_9+1)(13 #bad + 2 #{skeletons close on the scale C_5 H s}).
   Summation over new and quiet old lines costs nothing [`sum_new_lines`, `sum_major`]; the remaining sum over the bad lines is bounded with 5 [`bad_sum`]. Result [`SP_bound`]:
   SP(z,z') <= C Z prod_j (1 + C_2 1{near on 8s} + v 1{near on C_5 H s} + sum_R eps_R 1{near on R^2 s}), v = exp((2k_9+1) U tau) - 1.
10. Unpredictable skeletons [`skeleton`, `skeleton_cost`]: a multiscale random transverse path from a to b with steps <= H s for which the average over z of the product in 9 is bounded by a constant, uniformly in z' and L. C_2 depends on Lambda; H is chosen after C_2.
11. Conclusion [`route_main`, `vol_q`]: Z <= 32 C C_sk sum over the two boxes of gam(x,y), for all pairs of boxes at distance l s with L/(32 s) <= l <= L/(16 s) along the first axis and arbitrary transverse positions. Averaging over the pairs gives the
    condensate density >= c/(10^6 s^6) [`thermal_of_pairs`].
Order of the constants: C_3 (box), C_7, C_5, k_9, upsilon_1 (skeleton), (kappa, c_1, K_0, upsilon_0) (environment), Lambda, C_L, C_b, C_B, C_2, H, minimal s (this fixes r_0), beta_0(t,U), L_0(beta).

## Approaches to L4 that failed or were replaced
- [failed] Two tags on an infinite time axis (the L3 proof) at positive temperature: the time axis is a circle; extra walkers with windings need an unproved bound on Z_N^2/(Z_{N+k} Z_{N-k}).
- [failed] Abstract argument "positive, commutes with J_z, nonnegative in the rotated modes => trace largest at J_z = 0": numerical counterexamples from a linear program for N >= 2.
- [failed] Skipping layers without enough lines: the cost exp(C g^2) of a gap g is larger than its probability exp(-c g).
- [failed] Fixed cell size with U -> 0: no lower density bound below the healing length.
- [failed] Strict (compactly supported) cut-offs in the lower density bound: the density at the boundary is not controlled. Replaced by exponentially decaying functions.
- [failed] Hoelder inequality in the number of extra lines without normalisation per line: diverges as beta -> infinity.
- [failed] Rounding of the skeleton on every scale: the step size grows like log L. Replaced by one rounding at the end.
- [failed] Box of a new line with radius linear in rho: too small for the lower bound of the bridge weight. Replaced by rho s + rho^2 Lambda.
- [replaced] Gaussian selection weights with an extra parameter: they need a correction factor at every quiet index. Replaced by uniform selection in the smallest sufficiently occupied core.
- [failed] Also tried on paper without success: reflection positivity, Berezin-Lieb inequalities, Li-Yau type ratio bounds, single-site routes, cells growing with the distance, multi-scale energy/entropy estimates, single-particle deletion with exponential weights.

## Theorem L3 (ground state part)
For t/U > 10368 and c = min(t/5184, (3/2) t, U/12), every ground state on the torus of side L >= max(2, 2t/c) with N = L^3 bosons has
condensate density >= c/(2t). The constants are far from optimal; the proof needs only 4 U C_S <= t, where C_S is the constant of the Sobolev-type
inequality (S) below.

## Proof of L3 [Lean]. Names in brackets are lemma names in `Solution.lean`.
V = number of sites, H_N = t sum_{bonds}(c_x-c_y)^*(c_x-c_y) + (U/2) sum_x n_x(n_x-1) (= given Hamiltonian + 6tN), E_N its lowest eigenvalue.

0. Shift representation. Write psi(n) = f(n)/sqrt(n!). Then |psi|^2 = I_N(f^2), I_N(g) := sum_{|n|=N} g(n)/n!, annihilation is (c_x f)(k) = f(k+d_x),
   and the basic tool is I_N(n_x g) = I_{N-1}(g(.+d_x)) [`shift`]. Energy form [`En`]: t sum_bonds I_{N-1}((f(.+d_x)-f(.+d_y))^2) + I_N((U/2) sum n_x(n_x-1) f^2).
1. Ground states exist and can be chosen nonnegative [`exists_gs`, `exists_IsGS`]; eigenvalue equation [`eigen`].
2. Convexity: 2 E_N <= E_{N+j} + E_{N-j} [`convex`]. Take two copies a, b of the system and the rotated modes p = (a+b)/sqrt2, m = (a-b)/sqrt2
   [`TR`, `nrm_TR`, `En_TR`]. With the sign (-1)^{floor(#m/2)} the interaction only gains when amplitudes are replaced by absolute values
   [`Enr_abs`], so a minimiser over two-copy states with 2N particles can be taken with nonnegative signed amplitudes in the rotated modes. Such a state has a
   nonzero component in the sector (N,N) of the original modes [`no_vanish`], and the energy decomposes over sectors [`En_decomp`].
3. Sobolev-type inequality on the 3-torus [`sobolev`]: (S) g(x)^2 <= C_S sum_bonds (g(x)-g(y))^2 + (C_S/V) sum g^2, C_S = 2592 (averages over dyadic cubes).
4. Two tags on one path. f >= 0 the N-particle ground state, X = Gam - E_N, |n| = N+1, a(n,x) = f(n-d_x).
   G_0(n) = sum_x n_x a(n,x), Q_0(n,x,y) = 1_{x=y} a(n,x)/n_x, G_{k+1} = (Gam - H_{N+1}) G_k, Q_{k+1} = M Q_k [`Gop`, `Mop`], where
   (M Q)(n,x,y) = D_x D_y / D * Q(n,x,y) + t sum_{jumps z->w} n_z E[Q(n',x',y')]: each tag at z follows the jump independently with probability 1/n_z;
   D = Gam - (diagonal of H_{N+1} at n), D_x = same with the interaction energy of n-d_x.
   Path-space Cauchy-Schwarz, by induction on k [`chain_CS`, uses `push_eq`, `qf_Mop`]:
     (X^k sum_x n_x mu_x a(n,x))^2 <= G_k(n) * sum_{x,y} n_x mu_x n_y mu_y Q_k(n,x,y)   for all real mu.
   Contraction [`chain_contract`]: X^{2k} V^2 <= <G_0,G_k> <Q_0,Q_k>; <G_0,G_k> <= (Gam-E_{N+1})^k |G_0|^2 [`Gop_iter`], |G_0|^2 = V + V n_0 [`nrm_G0`],
   n_0 = <b_0^* b_0>. Inner product on Q: weight n_x n_y/n! [`PP`].
5. Form bound [`form_bound`]: with D~_{xy}(m) = q(m+d_x+d_y,x,y) and F_x(k) = q(k+d_x,x,x),
     <q, M q> <= (Gam+delta) |q|^2 - sum_{xy} En_{N-1}(D~_{xy}) - sum_x En_N(F_x) + 2U sum_x |D~_{xx}|^2 - t sum_x |grad_y D~_{xy}|^2,
   hence by (S), for 4 U C_S <= t:  <q, M q> <= th |q|^2 - c Diag(q), th = Gam - E_{N-1} + t/V + delta, c = min(t/(2C_S), E_N - E_{N-1}),
   Diag(q) = sum_n sum_x n_x^2 q(n,x,x)^2/n!.
6. Resolvent [`resolvent_bd`]: sum_{k<K} th^{-k} <Q_0,Q_k> <= V th/c, using only positivity of all entries and Cauchy-Schwarz.
7. Conclusion [`main_bound`]: sum_k (X^2/((Gam-E_{N+1}) th))^k <= (1+n_0) th/c for every K; by convexity (Gam-E_{N+1}) th <= X(X + t/V + delta) up to O(1),
   and Gam -> infinity, delta -> 0 give  c V <= t (1 + n_0).
8. E_N - E_{N-1} >= E_N/N by convexity [`mu_ge`] and E_V >= 3 V min(t/2, U/36) [`energy_bd`, from `edge_bd`].
9. Translation to the given definitions [`exp_hop`, `exp_ham`, `exp_condensate`, `ground_energy`]. Ground states of arbitrary sign have constant sign along
   k + d_x, x in the torus [`sum_line_sq`], which is all that the condensate density sees.
Step 4-7 give no statement in dimension <= 2 because (S) fails there, as it must.

## Older ideas (kept for the record)
## Working ideas (status as marked)

W1 [paper, elementary] One-slab form. With H psi = E psi and K_T = exp(-T H), P(m,n) = e^{TE} psi(m) K_T(m,n) psi(n)
   is a probability, and <c_x^* c_y> only changes the START of the slab from m to m - e_x + e_y.
W2 [paper, sketch] Route second moment. If w is a positive path weight, gamma a random integer flow from x to y and
   w(K-g) w(K-g') <= e^{eps |g n g'|} w(K) w(K-g-g') for all K, then (Z_open/Z)^2 >= 1 / E e^{eps |g n g'|}.
   For the quantum rotor (no constraint n >= 0, no sqrt(n) factors) the hypothesis is an identity.
   For Bose-Hubbard it FAILS where the overlap runs through a site with occupation <= 1: this is the main obstacle.
W3 [paper, sketch] In first quantization the reversed selection probabilities telescope, so for a fixed route the density
   dP'/dw is a product of empirical averages over the particles in the cells of the route.
W4 [paper, sketch] Ground state only: f(z) = sum_n psi(n) z^n / sqrt(n!) is a real stable polynomial. Hopping is the linear
   substitution z -> e^{sA} z with a nonnegative matrix, exp(-s U n(n-1)/2) is a multiplier sequence (Laguerre), and
   (sum z_x)^N is stable. Consequence: psi(n+v)psi(n-v) <= sqrt(...) psi(n)^2 for v = e_x - e_y, so given all other sites and
   n_x + n_y = M the law of n_x under psi^2 is ultra-log-concave (at least as concentrated as a tilted binomial).
   The inequality needed for phase order goes the OTHER way, so W4 can only help with occupation estimates.
W5 [conj] Joint lower-tail bound P(n_x <= nu/2 for all x in S) <= delta^{|S|}. Needed to control the bad sites in W2.

## Plan for L1 (thermal branch, large filling) - status: [paper, sketch], pointwise inequality still to be checked

Parameters: beta = 1, t = kappa/nu, U = u, nu large. A particle rarely jumps in time beta, a bond sees about kappa jumps.
- Path space: K = (m, h), m = occupations at time 0, h = jump times on directed bonds. Weight w(K) = prod(t sqrt(n(n'+1))) exp(-int V).
- Route move: insert one jump on every bond of a route x_0 -> ... -> x_k at independent uniform times. Closed -> open.
  F_g(K) = sum over choices j of one jump of h on each bond of g of w(K\j)/w(K).
- Broken routes are harmless: the total weight with n(1) = n(0) + D is Tr(Shift_D e^{-H}) <= Z since |Shift_D| <= 1.
- Four-point inequality wanted: w(O) w(O\j + g_{S^c}) <= (C/kappa)^{|S|} e^{eps #common sites} w(O+g) w(O\j).
  True (elementary) when the occupation stays of order nu on the common sites. Fails when a common site is nearly empty.
- Repair at such sites: compare with O\j PLUS k static particles at the site. This changes N to N + k|A| and is paid by
  Z_{N+q} <= C^q Z_N and by the energy gain of filling a nearly empty site. No joint probability estimate is needed.
- <c_x^* c_y> >= <Shift_xy> because sqrt((n_x+1) n_y) >= 1 whenever n_y >= 1.
- Routes: need E (1+eps)^{|g n g'|} <= C uniformly in L (unpredictable paths in d = 3).

## Plan G (ground state, would give L1, L2, L3 at once) - status: [paper, sketch], step (iii) NOT yet checked
Time axis is infinite, so the route is a FREE RANDOM WALK of one extra particle (transient in d = 3). It only adds particles.
 (i)   Closed: N particles on [0,T], free (condensate) end. Open: N+1 particles. P' = N interacting particles + one free walk w
       that ignores the others.
 (ii)  F = dP'/dw at K equals E^tag_K[ exp(U int (n_K(j(s),s)-1) ds) ], j = path of a tagged particle of K (follows an out-jump
       from its site with probability 1/n). For U = 0 this is 1: no cost for the free gas.
 (iii) Second moment: sum_O w(O) E_w[F(O+w)] <= C * (same quantity one particle lower). For ANY fixed path j,
       E_w exp(C int 1{w=j}) <= 1/(1 - C G(0)/t) because w is independent and transient. To check: times when j and w sit together.
 (iv)  Needs Z_N^2 >= Z_{N-1} Z_{N+1} for z_N(T) = <u_N, exp(-T H_N) u_N>, u_N = free condensate.
       [paper] True: exp(-TH) exp(sum z_x) is a stable entire function with nonnegative coefficients, Newton's inequality on
       the diagonal z_x = zeta gives exactly z_N^2 >= z_{N-1} z_{N+1}.

## Plan IR (ground state; would give L1, L2, L3 with r_0 about 0.51) - reduces everything to ONE correlation inequality
Notation: H~ = H + 6tN = sum_k e_k b_k^* b_k + (U/2) sum c^*2 c^2, e_k = 2t sum_i (1 - cos k_i), mu_N = E~_N - E~_{N-1},
 gamma(x-y) = <c_y^* c_x>, K(x-y) = <c_y^* c_x^* c_x c_x>, hats = Fourier transforms, n_k = gamma^(k).
 (I1) [paper] <b_k psi, (H~_{N-1} - E~_{N-1}) b_k psi> >= 0  gives  e_k n_k <= mu_N n_k - U K^(k)   for every k.
 (I2) [paper] <b_0^* psi, (H~_{N+1} - E~_{N+1}) b_0^* psi> >= 0  gives  U K^(0) + 2 U nu >= mu_{N+1} (n_{k=0} + 1).
 (UB) [conj]  U K(r) <= mu_N gamma(r) for every r.  (Bogoliubov theory: K - (mu/U) gamma = n_0 (m + n~)(r) < 0 for all r.)
 (CV) [paper sketch, stable polynomials] E_N convex, i.e. mu_{N+1} >= mu_N.
 Then g = mu gamma - U K >= 0, so g^(k) <= g^(0) <= 2 U nu, hence  n_k <= 2 U nu / e_k  for k != 0 and
 n_0 >= nu (1 - 2 U W), W = lim (1/V) sum_{k != 0} 1/e_k = 0.2527/t. Condensation for t/U > 0.51. No condensation claimed in d <= 2: consistent.
 [paper, via Lieb-Sokal] weaker exact inequality K(r) <= nu gamma(r).
Also [paper, via Lieb-Sokal] f_1^2 >= (1/2) f_0 f_2 for f_k(tau) = <psi| b_0^{*k} exp(-2 tau H) b_0^k |psi>.


## Routes that were abandoned [failed]
- U K(r) <= mu gamma(r) (conjecture UB): violated on small rings (numerics, work/scripts/ub_test.py: ring of 3 sites, N=6, U=5).
- Same with mu_{N+1}: violated at strong coupling (ring of 6 sites, N=5, U=30).
- Reflection positivity and perturbations of it; Berezin-Lieb comparison; Li-Yau type bounds on ratios of psi: no usable inequality found at unit filling.
