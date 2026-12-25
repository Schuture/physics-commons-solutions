# PC-13010: Toric ALF instantons: a homogeneous-sign obstruction, 16 candidate rod words excluded, and two counterexamples to the converse

For simply connected toric gravitational instantons with n ≥ 2 fixed points and an ALF end (finite-cover sense), an ALF^- metric with rod word W and degree index r is unique up to scale at fixed asymptotic parameter α, and none exists at any α > 0 if the homogeneous cone invariant μ(W,r) ≥ 0. Using mpmath.iv Krawczyk interval certificates, all 16 candidate words with 6 ≤ n ≤ 8 left uncertified in arXiv:2611.03750 are excluded in either orientation. The converse fails: the 10-fixed-point words (-1,0,-1,1,-1,-1,-1,1,-1) and (1,-1,1,0,1,0,-1,1,-1) have μ ≤ -log 2 < 0 but carry no such instanton.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-13010

Limits: The argument relies on unreproved propositions of arXiv:2610.41875, and the 52 existence certificates and exhaustiveness for 4 ≤ n ≤ 8 are imported from arXiv:2611.03750. The interval certificates use only Python mpmath.iv, with no second interval library or formal proof. arXiv:2611.05333 Section 7 announces unpublished work on general-n convexity and these exclusions, so priority may overlap.
