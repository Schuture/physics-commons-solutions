# Notes on phase separation in the t-J model

Status labels: [Lean] proved in `Solution.lean`, [paper] proved on paper, [num] numerical evidence only,
[conj] conjectured.

## Submitted result
- [Lean] `TJModel.SeparatesFrom (191 / 50)` (J0 = 3.82): for every J >= 3.82 the energy density is affine on [0,1]
  (complete separation into the undoped antiferromagnet and the empty lattice).

## Notation
S = set of occupied sites, P_b = singlet projector on the bond b, A(S) = largest eigenvalue of the sum of the P_b
inside S, a_m = A(full torus)/|torus|, a = lim a_m (about 1.1694), F(h,l) = A(open h x l rectangle),
K = a J N + H. Complete separation at J is K >= 0 up to boundary terms.

## Lemmas behind it
Static part (no hopping)
- [Lean] `exists_polar`: trace inequality of Kennedy, Lieb and Shastry, from a singular value decomposition.
- [Lean] `chess`: chessboard estimate. Split the bonds of the torus into four perfect matchings (horizontal or
  vertical, even or odd) with any weights w >= 0. The top eigenvalue of sum_b w_b P_b is at most sum_x al(w at x),
  where al(c) is the energy per site when the four matchings carry the constant weights c.
- [Lean] `al_type`, `al_straight`: al <= 0, 1/2, 3/4 (corner), 0.698975 (two opposite bonds), b3, a_m for the sets of
  bonds at a site; b3 bounds the energy per site of the two-leg ladder.
- [Lean] `cluster_upper`: Collatz-Wielandt bound. A positive integer table h on the spin states of a cluster with
  sum_b u_b [spins differ](h+h') <= Lambda h bounds the top eigenvalue of sum_b u_b P_b by Lambda/2.
- [Lean] `rm_ladder`, `rm_ladS'`: the energy per site of a periodic ladder does not increase with its length (traces of positive
  tensor operators on rings), so a ring of ten rungs bounds all longer ones. b3 = 305237/320000 = 0.953866 (exact value about
  0.95304), and the same for ladders in which some classes of bonds are weakened to 9/10.
- [Lean] `F44_upper`: F(4,4) <= 15.1893. `F46_lower`: F(4,6) >= 23.62906, from a mirrored low-rank trial state.
- [Lean] `aa_strip`, `aa_of_strip6`: strip inequality from reflection positivity. For long strips it gives
  a_m >= (F(4,6) - F(4,4))/4 - b3, hence a_m >= 1.155574 for all large m.
- [Lean] `fl_aa` (used in the submitted file): a_m >= 1.16682 for all large m. A chessboard estimate with a staggered field and
  strengthened bonds on the boundary of an open 4x6 rectangle reduces the bound to a mirrored low-rank trial state of 24 spins, whose
  expectation values the kernel evaluates (about 15 s). The energy of the boundary ladders with the field is bounded by ring monotonicity.
- [Lean, not used any more] `mq_aa`: a_m >= 1.1617557 for all large m, from a uniform matrix-product trial state on a strip of six rows (block sizes and
  all expectation values checked by the kernel) and the two-leg ladder bound.
- [Lean, earlier submissions] static bound with part of the exchange kept aside (at most 1/10 per bond), one price per bond end.
- [Lean] `separates_of_clusterM` (modules SM1-SM3): the exchange kept aside is paid for by "moves". A move weakens a set of bonds at a site by
  a fixed step (2/10 or 5/10). The static energy is convex in the weights, so any mixture of moves with total weight at most one per site is allowed.
- [Lean] price table of the moves (SM4-SM6, 130 certified inequalities), from ladders, open chains, three-site cells and
  a 4x4 torus with arbitrary weights on the four matchings (RT1-RT9; it gives 297098/320000 for a corner).
Hopping and spin near holes
- [Lean] `eps_hop`: a gauge that makes the fermion signs of all hops inside a cluster depend on the cluster only.
- [Lean] `hop_weight`, `tel_sums`: hopping weights may depend on the occupation around the bond, if the weights of all
  translates of the cluster that contain the bond add up to 1; telescoping terms sum to zero.
- [Lean] `cluster_energy`: K is at least the sum over all translates of a local quadratic form on the cluster
  (diagonal numbers by occupation pattern, exchange weights kept aside, hopping weights).
- [Lean] operator-valued telescoping (`glx`, `eps_window`): an arbitrary symmetric operator X on the overlap of the cluster with its
  translate can be added and subtracted, because the sum over all translates cancels.
- [Lean] `chkM`, `secGood_chk`: the kernel builds the matrix of each spin sector from the operator tables, factorises it and bounds the
  rounding errors. This certified the local form on eight sites (3x3 without a corner) at J = 4 for all occupations.
- [Lean] `chkL`, `secGoodF_foldS`: the same with packed rows and the mirror symmetry of the cluster built in. The submitted file certifies
  the local form on all nine sites of the 3x3 window at J = 3.88, 24 sectors (earlier submission). At J = 3.82 it certifies 21 sectors with
  three to eight electrons, the classes on the 4x3 cluster and the closures.
- [Lean] combined certificate (modules HY1-HY6, theorem `locPos_hyb9`, used in the submitted file). The 3x3 window form only has to be positive by
  itself for three or more electrons, and there it may give up a diagonal potential u >= 0. For at most two electrons the form is replaced by
  its sum over the two 3x3 windows of a 4x3 cluster, with a telescoping two-electron operator O. Two cases remain: classes with at most three electrons on the 4x3
  cluster, and "closures" (one window with at most two electrons, the last column with two or three), where the dense window is replaced by u.
- [Lean, not used in the submitted file] `locPos_mat` (HY7-HY12): the potential u may be an operator on two columns that depends on the pattern of the third.
- [Lean, not used in the submitted file] `locPos_cnd` (HY13-HY17): the lower bound of a dense window may depend on the number of electrons in the column outside of it. It is
  only needed if that column has at most one electron, so nothing has to be shown when both windows are dense. A spin-flip lemma halves the number of sectors.
- [Lean] `separates_of_clusterU`: this gives `SeparatesFrom J0`, because the exchange part of K is nonnegative.

## Limits of this method
- [paper] Any bound that uses only the number of occupied neighbours of each site and hopping <= |dS| cannot go
  below J = 1/(a - alpha_3), because a single vacancy saturates it (alpha_3 = ladder energy per site).
  [num] That is J = 4.62 with exact constants.
- [num] The two-electron sector of the window forms stops first. Limits of J from two electrons alone (exact a): 8 sites 3.91,
  3x3 3.865 (3.877 with a = 1.16682), 3x4 3.739 (3.747 with a = 1.16682), 4x4 3.645. The dense sectors (three to eight electrons) of the
  3x3 window reach about J = 3.70 with exact constants. (An earlier version of these notes quoted 3.7 for 3x3 and 3.61 for 4x4; those
  numbers were for one hole only.)
- [num] Complete separation itself ends at J1, about 3.4367 (literature value), so this method cannot go below that.

- [num] Limits with a = 1.16682 and the price table: the classes with at most two electrons on 4x3 clusters stop at J = 3.751, one hole in the
  3x3 window at 3.717. The coupling between the two parts costs more: the scheme used here (diagonal potential) has zero margin at J = 3.809. At J = 3.76 the
  margins are -0.0078 (diagonal potential), -0.0049 (`locPos_mat`), -0.0044 (all classes with four electrons on the 4x3 cluster exact, not proved in Lean).

## Open gaps
- Fluid coexistence. [paper, sketch] Below the coupling J1 where complete separation ends (J1 about 3.4367, literature
  value), the hole-rich phase is a dilute gas of pairs. Coexistence would follow from a strictly positive local cost of
  every pattern except the dilute gas at J1. [num] One hole in the solid still has a negative lower bound at J = 3.43
  (-0.15 with 4x4 windows and exact constants), so the needed estimate is missing.
- Separation near J = 0 and at J = 2/5, separation everywhere, failure of separation: no proof, no complete strategy.
  Near J = 0 the missing step is a sharp lower bound on the kinetic energy of dilute holes in arbitrary spin states.

## Failed approaches
- [num] Reflection positivity on 2x2 blocks with exact hopping inside the blocks: cannot go below J = 4.0, and
  the two-block certificate that would be needed is far too weak.
- [num] Pure cluster bounds without reflection positivity (up to 4x4 clusters): negative for nearly full clusters,
  because an open cluster does not reproduce the energy a.
- [num] Cluster forms without fermion and spin signs stay at J = 4.62.
- [num] Two-site cells in the chessboard estimate: no gain with the certified lower bound on a.
- [num] Larger cells or a two-ladder bound for the price of a vacancy or a corner: no gain. A 4x6 torus gives 0.227 instead of 0.213 for bonds at a site with
  four neighbours (3.691 instead of 3.717 for the one-hole limit); not certified, because other sectors stop first.
- [num] 4x4 windows for the part with at most two electrons: no gain, because three electrons on a single 3x3 window then stop first.
- [num] Telescoping potential for the dense windows alone (-0.0062 at J = 3.76), one-sided potentials (-0.0064): small gains only.
- [num] Bounds of two dense windows that only have a nonnegative sum: no gain compared with bounds that are nonnegative separately.

## Reused code
None. The file only uses the pinned Mathlib and `TJModel`.
