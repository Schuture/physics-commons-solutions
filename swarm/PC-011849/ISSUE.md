# [PC-11849] Solution: Deterministic 2D forward-ripening AMB/AMB+: sharp-interface two-droplet R^(-2) verification and discretization diagnostics

### Problem

[PC-11849 · Asymptotic coarsening of Active Model B(+) with forward Ostwald ripening: t^(1/3) or a different growth law?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11849)

### Which open part does this address?

Addresses the deterministic 2D sharp-interface Ostwald ripening kinetics ($R^{-2}$ bulk diffusion vs $R^{-3}$ surface diffusion) in controlled single- and two-droplet geometries ($R\le 48\text{--}64$) and quantifies circulating-current and discretization artifacts, without claiming to settle the asymptotic multi-domain coarsening exponent ($t^{1/3}$ vs $t^{1/4}$). Still open: grid-resolved ($\Delta x\le 0.5$ when $\sigma_D\ll\sigma_B$) multi-seed spinodal scaling collapses at $L\ge 512\text{--}1024$ and much later times ($t\gg t^*$), noisy ($D>0$) and 3D coarsening, non-constant mobility, a multi-droplet 2D coarsening theory, and possible $O(1/\ln t)$ corrections.

### Earlier submissions this builds on

None

### Result

For deterministic ($D=0$), constant-mobility 2D AMB/AMB+ ($M=u=\kappa=1, r=-1$), controlled sharp-interface PDE computations verify the Cates–Nardini bulk-diffusion Ostwald ripening law ($-\dot{R}\propto \sigma_{\rm ne} R^{-2}$) in single-domain ($R\le 64$) and droplet-2-excluding two-droplet ($R\le 48\text{--}64$) geometries and diagnose finite-interface and discretization effects, while leaving the asymptotic multi-domain coarsening exponent ($t^{1/3}$ vs $t^{1/4}$) open. In axisymmetric radial ripening ($R=64, \Delta r=0.25$), eight of nine regimes match the exact Cates–Nardini $\sigma_{\rm ne}$ within 0.07%–1.85% ($\lambda=0,\zeta=-3$ is 10.6% low there and $+3.8\%$ at $R=24, \Delta r=0.125$); fine-grid $\Delta r=0.125$ radial scans ($R=16\text{--}48$) show a continuum $O(1/R)$ finite-interface excess growing with $\sigma_B/\sigma_D$ ($+0.45/R$ for passive MB to $+1.18\text{--}1.54/R$ for $\lambda=0,\zeta=-2$). In the periodic two-droplet geometry ($R_1=R, R_2=1.5R$), droplet 2 touches and extends across $x=0$ in a narrow $L=6R$ box ($\phi(0,0)=+0.09\text{--}+0.16$), so integrating over $X<0$ undercounts $-\dot{M}_1$ by 8%–25% (making passive MB read 0.385–0.396 instead of 0.43100 and causing artificial cancellation at $\lambda=0,\zeta=-2$). Measuring droplet 1 cleanly via the non-touching $L=8R$ box (gap $=1.5R$, exact MFS $C_{\rm geom}=0.23108$, residual $2.4\times 10^{-12}$, mid-gap strip $x\in[-3.75R,-0.25R]$ matching $X<0$ to 0.1%–0.5%) at $\Delta x=0.5$ shows monotonic $O(1/R)$ approach from above toward $C_{\rm geom}$ while $-\dot{R}_1 R_1^3$ grows linearly with $R$: at $R=16, 24, 32, 48$, passive MB gives 0.2426, 0.2384, 0.2363, 0.2344 ($+1.43\%$ at $R=48$, Richardson 0.2306, $-0.19\%$); AMB $\lambda=2$ gives 0.2408, 0.2360, 0.2344, 0.2330 ($+0.81\%$, Richardson 0.2302); AMB+ BM $\lambda=-1,\nu=0.5,\zeta=1$ gives 0.2515, 0.2435, 0.2402, 0.2368 ($+2.48\%$, Richardson 0.2301); AMB+ $\lambda=0,\zeta=-1$ ($R=16\text{--}32$) gives 0.2606, 0.2499, 0.2445 ($+5.82\%$, Richardson 0.2285); AMB+ $\lambda=0,\zeta=-2$ gives 0.2746, 0.2583, 0.2506, 0.2434 ($+5.32\%$ at $R=48$, Richardson 0.2289, $-0.97\%$, quadratic $1/R$ 0.2301, $-0.41\%$; $\Delta x=0.25$ at $R=16$ agrees to 0.43%, while $\Delta x=1.0$ drifts from $-5.2\%$ to $+22.4\%$); and AMB+ $\lambda=2,\zeta=-2$ ($R=16\text{--}32$) gives 0.2566, 0.2449, 0.2407 ($+4.16\%$, Richardson 0.2282, $-1.24\%$). In the corrected $L=6R$ mid-gap strip $x\in[-2.75R,-0.25R]$ ($C_{\rm geom}=0.43100$) extended to $R=64$, passive MB converges 0.4829→0.4641→0.4551→0.4467→0.4425 ($+2.66\%$, Richardson 0.4299, $-0.25\%$) and $\lambda=0,\zeta=-2$ converges 0.6325→0.5486→0.5132→0.4824→0.4681 ($+8.61\%$, Richardson 0.4250, $-1.38\%$, quadratic $1/R$ 0.4322, $+0.28\%$). Applying Tjhung, Nardini & Cates (PRX 2018, Sec. I and Eqs. 12–13, 20–22) — noting divergence-free $\mathbf{J}_{\rm sol}$ drops out of $\partial_t\phi$ and giving the $\nu=0$ pseudo-tension — yields at $\lambda=\nu=0, \zeta\le 0$ that $\sigma_D,\sigma_B>0$ with $\sigma_B/\sigma_D=\exp(|\zeta|\Delta\phi)$, explaining the amplified FD/spectral discretization errors and larger finite-$R$ excess. In spinodal diagnostics ($\Delta x=1.0$), $L=256$ ($n=3$) runs at $\lambda=0,\zeta=-2$ show strong post-pinch-off slowing without a plateau ($dL_C^3/dt=0.1115, 0.0819, 0.0637$ in seed 1 to $t=68{,}737$), and $L=512$ ($n=3$) passive off-critical controls ($\phi_0=-0.118$, $dL_C^3/dt=0.867\pm 0.057$ on [5k,15k]) show the earlier single-seed $L=256$ collapse was a finite-size artifact; because single-domain tests, finite-$R$ two-droplet runs, and non-plateaued spinodal runs do not establish the multi-domain asymptotic coarsening exponent, the multi-domain law remains open.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- E. Tjhung, C. Nardini, and M. E. Cates, Cluster Phases and Bubbly Phase Separation in Active Fluids: Reversal of the Ostwald Process, Phys. Rev. X 8, 031080 (2018), arXiv:1801.07687, https://arxiv.org/abs/1801.07687
- M. E. Cates and C. Nardini, Active phase separation: new phenomenology from non-equilibrium physics, Rep. Prog. Phys. 88, 056601 (2025), arXiv:2412.02854, https://arxiv.org/abs/2412.02854
- P. K. Yadav, S. Mishra, and S. Puri, Coarsening Kinetics in Active Model B+: Macroscale and Microscale Phase Separation, Phys. Rev. E 112, 035412 (2025), arXiv:2506.14548v2, https://arxiv.org/abs/2506.14548
- A. Bhowmick and P. K. Mohanty, Critical scaling and supercritical coarsening in Active Model B+, Phys. Rev. E 114, 024134 (2026), arXiv:2604.07247v1, https://arxiv.org/abs/2604.07247
- G. Fejős, Z. Szép, and N. Yamamoto, Scaling Behaviors in Active Model B+ via the Functional Renormalization Group, Phys. Rev. E 113, 014130 (2026), arXiv:2508.12065v2, https://arxiv.org/abs/2508.12065
- S. Dikshit, S. Pattanayak, S. Mishra, and S. Puri, Domain growth kinetics of active model B with thermal fluctuations, arXiv:2402.18977v1, https://arxiv.org/abs/2402.18977
- S. Pattanayak, S. Mishra, and S. Puri, Ordering kinetics in the active model B, Phys. Rev. E 104, 014606 (2021), arXiv:2101.10626, https://arxiv.org/abs/2101.10626
