# Strict positivity of the 2+2 contact forms for 5/68 < α < 68/5 (paper version)

This is the analytic input that was missing for the 2+2 half of `EndoCastin` away from equal masses: two up and two down
particles with contact interactions at infinite scattering length have no Efimov effect of their own on the whole interval of the
mass ratio, up to the end point 68/5 = 13.6, which lies just below the threshold 13.607 of the 2+1 problem. The Lean names of the
statements are given in brackets; all of them are in the namespace `NC`.

## 0. The statement

Total momentum zero, two up particles with momenta p₀, p₁, two down particles with momenta k₀, k₁, kinetic energy
h_α = |p₀|² + |p₁|² + α(|k₀|² + |k₁|²). A charge η(p, k) is a function of the momenta of the up and the down particle that do not
belong to the contact pair. There are four contact pairs s = (i, j), with signs ε_s = (−1)^(i+j) and remaining momenta r_s = (p_{1−i}, k_{1−j}). For E > 0 and a set
J of pairs [`phQ`]

  Q_J(η) = Σ_{s∈J} ( 2π²(1+α)^(−3/2) ∫ √(W_α + E) |η|² − Σ_{t∈J, t≠s} ε_s ε_t X_{st}(η) ),   X_{st}(η) = ∫ Re( conj η(r_s) η(r_t) ) / (h_α + E),

W_α(p, k) = |p|² + α|k|² + α/(1+α)·|p+k|². `NonNeg α`: Q_J(η) ≥ 0 for all J, E, η. `Stab α`: there is c > 0 with
Q_J(η) ≥ c ∫ √(|p+k|² + E) |η|² for all nonempty J, and Q_J(η) ≥ c · (diagonal part) for the two pairs of a 2+1 subsystem.

**Theorem** [`stab_full`]. `Stab α` holds for every 5/68 < α < 68/5.

`Stab α` implies the lower bounds of all contact systems and all truncated kernels that the proof of the cluster formula uses
[`rep_stbP`, `NB.kco_of_stb`], hence the formula for B_{2,2} and the trace formula at the mass ratio α
[`fourthCluster22_of_stab`, `traceFormula22_of_stab`].

## 1. One mass ratio is enough

*Concavity* [`con_key`, `con_stab`]. For fixed η, J, E the function α ↦ (1+α)² Q_J(η) is concave. With u = 1+α, y = h_α + E, both affine in α, and α = tα₁ + (1−t)α₂,

  t u₁²/y₁ + (1−t) u₂²/y₂ − u²/y = t(1−t)(u₁y₂ − u₂y₁)² / (y₁ y₂ y) =: B ≥ 0,   u₁y₂ − u₂y₁ = (α₁−α₂)(Σ|p|² − Σ|k|² + E),

and the integral of B |Σ_{s∈J} ε_s η(r_s)|² over all momenta is the defect of concavity (the divergent parts of the diagonal terms are affine in α and cancel).

*Exchange of the species* [`swp_nonneg`]. `NonNeg α` implies `NonNeg α⁻¹`.

So `NonNeg α₁` for one α₁ > 1, together with `Stab 1`, gives `Stab α` for 1/α₁ < α < α₁ [`stab_interval`]. `Stab 1` is the equal-mass case [`rep_stab_one`]. It remains to prove

**Proposition** [`nonneg_full`]. `NonNeg (68/5)`.

## 2. Splitting of the diagonal part

Units: kinetic energy divided by 1+α; a = α/(1+α), a₀ = 1/(1+α), c = 1/(1+a), e₀ = 2a/(1+a). For r = (p, k): P = p+k, n = p + (a/(1+a))k = P − ck, κ = a₀p − ak,

  D² = W_α/(1+α) = (1−a²)|n|² + e₀|k|² = |κ|² + 2a₀a|P|².

The reflection R : n → −n at fixed k leaves D invariant and maps P to −P'', P'' = P − 2ck. Let η_o = (η − η∘R)/2.
A pair s has at most one partner with the same down particle, one with the same up particle, and one opposite pair. So `NonNeg α` follows [`hsplit`] from the three bounds

(A) −X_up(η) ≤ 2π²/(1+α) ∫ D q |η_o|²            [`exUpO`]
(B) −X_dn(η) ≤ 2π²/(1+α) ∫ D θ |η|²              [`exDnO`]
(C) X_opp(η) ≤ 2π²/(1+α) ( ∫ D(1−θ)|η|² − ∫ D q |η_o|² ), and the right side is ≥ 0   [`exOppP`]

The new point is that the exchange of the two up particles is negative only on the odd part η_o, and that (C) can use this.
A splitting without parity (weights that depend on |η|² only) works up to α = 10 [`split`, `nonneg_ten`], but our numerical optimisation
found no usable slack near 13.6.

### (A), (B): one light particle, two heavy particles [`oneOdd`]
At fixed k the form of −X_up is −∬ conj G(n) G(n')/(|n|²+|n'|²+2a n·n'+D₀). It is ≤ 0 on even G. An odd G is a sum of orthogonal parts that are odd in one
coordinate (axis 3 along k). For G odd in the coordinate i the kernel is ½|K₋(n,n') − K₋(n,σ_i n')|, and the Schur test uses the trial function
|n_i|( |n|⁻³ + L/(|k|² dist) on the two near balls ), dist = min(|P|, |P''|), near balls: dist < ρ|k|. The first part gives the exact integral
(4π/a²) D (z − arctan z), z = a|n|/D, the second part is estimated explicitly [`sH`]. The result is the weight q = `rA α ρ L` in (A), and θ = `rB α ρ₂ L₂` in (B) (species exchanged, |η_o|² estimated by the mean of |η|² over the orbit).

### (C): opposite pairs
1. *Parity.* X_opp and the right side split into the parts of η that are even and odd under r → −r, and X_opp ≤ 0 on the odd part. So let η be even. Then R acts as (n, k) → (n, −k).
2. *Fibres* [`fibI`]. X_opp(η) = 1/(1+α) ∫₀^∞ dt e^(−tE/(1+α)) ∫ dP |A_t(P)|², A_t(P) = ∫ dκ e^(−t(|κ|²+a₀a|P|²)) η(aP+κ, a₀P−κ).
3. *Weights.* m(r) with m ≤ 1; 1/N(P) = μ/D + (1−μ)/(D+τ|P|); trial function g_P(κ) = μ/|κ|² + (1−μ)/(|κ|²+τ²|P|²); ĝ(t,P) = ∫ e^(−t|κ|²) g_P(κ) dκ; ρ_t = e^(−tD²) ĝ(t,P) m N/(2π²), which satisfies ∫₀^∞ ρ_t dt = m.
   A *positive definite* kernel 𝒦(P, P''), y = D √(m m'' N N'') 𝒦(P, P''), λ = y/(2(1+y)).
4. *Inequality in one fibre* [`fibT`]. With w_t(r) = D[ (1−λ)ρ_t|η|² + λ√(ρ_t ρ_t∘R) Re(conj η · η∘R) ],

     ∫ |A_t|² dP ≤ 2π² ∫ w_t dr.

   Proof. Write ∫|A_t|² = ∫ conj B · η with B(r) = A_t(P)e^(−t(|κ|²+a₀a|P|²)), and apply on each orbit {r, Rr} the Cauchy inequality for the matrix [[1−λ, λ],[λ, 1−λ]], whose inverse is (1+y/2) on the diagonal and −y/2 off the diagonal. The diagonal part of
   the dual form is ≤ 2∫|A_t|² by the pointwise condition (P2) below [`fibD`]. The off-diagonal part is −∫ 𝒦(P,P'') conj h(P) h(P'') e^(−s|P−P''|²) dr with s > 0, which is ≤ 0 because 𝒦 is positive definite. So 4∫|A_t|² ≤ 4π²∫w_t + 2∫|A_t|².
5. *Integration over the fibres* [`timeI`]. ∫₀^∞ ρ_t dt = m, and √(m m'' N N'')/N(√M) ≤ ∫₀^∞ √(ρ_t ρ_t∘R) dt ≤ 1 with M = (|P|²+|P''|²)/2. So (C) follows from the pointwise conditions

   (P1) q ≤ y/(1+y) · √(m m'' N N'') / N(√M),
   (P2) Φ(κ) + Φ(−κ) ≤ g̃_P(κ) + g̃_P(−κ) at fixed P, Φ = (1+y/2)/(D N m), g̃_P(κ) = μ/|k|² + (1−μ)/(|κ|²+τ²|P|²), k = a₀P − κ
        (uses ∫ e^(−t|κ|²)/|κ−w|² dκ ≤ ∫ e^(−t|κ|²)/|κ|² dκ),
   (PM) (1−λ)m + λ ≤ 1 − θ.

The kernel [`kH`, `posK_kH`]: M = (|P|²+|P''|²)/2, S = P·P'',

  𝒦 = A₁ |P||P''| (M+S)/M³ + A₃ S²/(M(M−S)(M−q₁S)) + A₄ S/(M−q₂S)².

It is a superposition of Gaussians e^(−u(|P|²+|P''|²) − v|P−P''|²) times S, S² and |P||P''|, hence positive definite.

## 3. Certificate at α = 68/5

Constants: ρ = 1/7, L = 13/8, ρ₂ = 6/25, L₂ = 3/5, μ = τ = 3/5, q₁ = 12/13, q₂ = 7/10, A₁ = 13/200, A₃ = 109/2500, A₄ = 163/5000;
m = 1 − min(1/2, (1 + (|n|²+|k|²)/(|n|²+11|k|²)) θ̄), θ̄ an explicit upper bound of θ [`mV`, `tV`].

By rotation invariance and scaling (P1), (P2), (PM) become conditions in two variables on four unit squares (`Cert`: for (P1) and for an auxiliary bound y ≤ (n²+k²)/(5k²),
which gives (PM), the charts |k| = 1, |n| ≤ 1 and |n| = 1, |k| ≤ 1; for (P2) the charts |P| = 1, |κ| ≤ 1 and |κ| = 1, |P| ≤ 1; the second variable is 1 − cos of the angle, between 0 and 1).
Three programs on natural numbers (`kp1`, `kp3`, `kp2`; fixed-point arithmetic with 40 binary digits, every operation rounded to the safe side) check one box each. The squares are divided by bisection trees with together 6547 boxes, and the
kernel evaluates the programs (`decide +kernel`, no compiled code) [`kt_p1N`, `kt_p1F`, `kt_p3N`, `kt_p3F`, `kt_p2A`, `kt_p2B`]. The programs are proved sound with respect to the real functions [`kp1_sound`, `kp3_sound`, `kp2_sound`], which gives `cert_all : Cert`.
In floating point (P2) has a slack of about 2.4 % in the first chart. Near P → 0 both sides of (P2) agree to leading order, and the programs work with regrouped terms in which the common leading part is cancelled exactly.
