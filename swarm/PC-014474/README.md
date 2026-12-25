# PC-14474: Upper-tail bounds on best-of-poly DQI score for structured OPI: reduced-degree worst case, binomial surrogate, QR family

For the binomial surrogate of ideal DQI on structured OPI (m=p-1, n/p=1/2, rho=1/2, alpha=1/4), T_{m^{-K}} <= mu + O((log m/m)^{2/3}) with mu_inf = 1/2+sqrt(3)/4 = 0.9330127. For every equal-size instance at reduced decoding degree floor(n/2)-c with c = Theta(m^{1/3}(log m)^{2/3}), T_{m^{-K}}(x) <= mu_inf + O((log m/m)^{2/3}); at full degree the same holds for random instances (with probability >= 1-eta) and for affine quadratic-residue instances. Matching all n+1 binomial moments cannot exclude T=1 when c = O(log m).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-14474

Limits: The strict full-degree worst case remains open, so the vanishing-margin conclusion for all instances needs a degree reduction of o(m). Theorem 2 gives no explicit finite-size threshold m_0, and the Airy edge constants (0.973451, 1/8, 0.343682) are heuristic limits checked numerically to m=6400. The QR bound requires fixed alpha, rho+alpha<1 and t_+>1/2.
