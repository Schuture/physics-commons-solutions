# PC-11484: Lumped Markov dissipation: an observable lower bound, the exact three-state optimum for a two-block family, and tighter brackets

For the renewal family P_q (0<q<1; A-dwells Exp(1+q), B-dwell Laplace transform (2qz/(1+q)+1+q+q^2)/(z^2+2(1+q)z+1+q+q^2)), with k_B=1 and V_n the infimum over n-state finite irreducible bidirectional realizations, V_inf(P_q) >= (2/3)(1-q)ln(1/q) + 2(1-q)^2/(3(1+q)), V_3(P_q) = (1-q)ln(1/q), and exact rational witnesses give 2.470313 <= V_inf(P_{1/20}) <= 2.732016 and V_4(P_{1/20}) <= 2.766014 < V_3(P_{1/20}). Also shown: V_inf(P_q)/(1-q)^2 -> 1 as q->1, V_inf(P_q)/((1-q)ln(1/q)) -> 2/3 as q->0, a lower bound for general lumped laws from a label subset's visit rate, sojourn-time CV<1 and onset density, and, for alternating renewal laws with exponential A-dwells and a finite-mean B-dwell density, a reduction to models with a single A-state.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-11484

Limits: The certified bound V_inf^spec(P_{1/20}) >= 2.723719 holds only on the special branch p(S)1=0, where p(z)=z^2+2(1+q)z+1+q+q^2 and S is the generator block on the hidden B-states; cheaper realizations off that branch are not ruled out. Its bulk-region check uses padded float64 intervals rather than full arbitrary-precision interval arithmetic.
