# Structure of the proof

G(x) is the disorder-averaged correlation of two spins at distance x, H the field strength, beta the inverse temperature.
The names refer to lemmas and sections of `Solution.lean`.

## Elementary bound (a = 1)
Joint law P(dphi,dtheta) = uniform(dphi) Gibbs_phi(dtheta); translation invariant; phi-marginal iid.
(B) Gibbs inequality + small box around the constant configuration: 1/2 sum_i d_i^2 <= H E n_0.S_0 + delta, d_i^2 = E|S_0-S_{e_i}|^2,
    delta -> 0 as beta -> infinity.
(C) Q_k = {0..2^k-1}^3.  E n_0.(avg_{Q_k}S - avg_{Q_{k+1}}S) = E (avg_{y in Q_k} n_{-y}) . W_k(0), W_k = S - avg_eps S(.+2^k eps),
    <= 2^{-3k/2} * 3*2^k*d.  Telescoping: E n_0.S_0 <= C d + 2^{-3K/2}.
(D) d^2 <= C' H^2 + small, and 1 - G(x) = E|S_0-S_x|^2/2 <= (|x|_1 d)^2/2.

Sharp comparison with the linear spin-wave response (no vortices, no union bound).
Notation: S_x, n_x unit complex numbers; E = joint law (translation invariant); d_i f = f_{e_i} - f_0; m > 0 a mass,
G_m the Green function of -Lap + m^2 on the torus; Psi_x = sum_y G_m(y) n_{x+y}; z_i = d_i Psi;
w_i = (z_i - S_0 S_{e_i} conj z_i)/2.  All steps are [LEAN]:
1. `comparison`: 1/2 sum_i E|d_i S - H w_i|^2 = [1/2 E|grad S|^2 - H E n.S] + H m^2 E Psi.S + H^2/4 sum E|z_i|^2 - H^2/4 Re T,
   T = sum_i E conj(z_i)^2 S_0 S_{e_i}   (exact identity).
2. `variational`: Gibbs variational inequality with an arbitrary (disorder dependent) trial configuration + small box.
3. `trial_value`: energy of the trial field t = H Im Psi:  <= -H^2/4 G(0) + O(H^4/m + H^5/m^2).
4. `T_bound`: multi-scale decoupling |T| <= C(H + ...).
5. `dev_bound`: self-consistent inequality, E|d_i S - H w_i|^2 <= C H^3.
6. `md_line`, `corr_ge_of_lines`, `coherence_three_halves`: sum along lines.

Parameters (`Par`): J mass scales, G = G_{8^-J}, Lam = J+1 >= 10^8, H sqrt8^J Lam^3 <= 1 <= H sqrt8^J Lam^4.
Every translation invariant law P on (disorder, spins) with iid uniform disorder marginal is allowed (`class Law`).
All statements below are [LEAN]; the file name is that of the section in Solution.lean.
- C1 `comparison`: identity 1 above for every such P.  C2 `expm`, `nm_mul_trunc`: exponential moments of linear forms, truncated products.
- C3/C4 Wick-ordered and pure cubic families, their almost orthogonality (kernel bounds `ker`, `Cub`, `sum_cf_le1/2`).
- C5 `rm_bound`: dyadic recursion for the second order remainder of S_{2^q e} - S_0:  |rm_q|_2 <= 2^q Lam^2 (E + H^2).
- C6-C9 `T_bound2`: |T_i(P)| <= Lam^12 (E + H^2) whenever |d_i S - H w_i|_2 <= E (second order decoupling, cubic chain).
- C10-C12b multi-shot trial state; `nm_er_tr`: its deviation is <= H^2 Lam^5.
- C13 `E_bound`: subtract the comparison identities of the Gibbs law and of the trial law; variational inequality; hence E <= H^2 Lam^13.
- C14 `md_bin`, `corr_ge`: binary decomposition along lines, |S_R - S_0| <= Q (90 H sqrt2^Q + 2^Q Lam^2 (E + H^2)) for R < 2^Q.
- C15 `exists_J`, `par_of_J`, `exists_J0`: choice of J; C16 `coherence_lt_two`.
