# PC-012045 · Does the bonding band make a γ pocket under pressure?

**Partial result.** The sign at the zone corner depends on the model and on how the orbital energies are treated. For the two-dimensional Luo bilayer at three electrons per dimer, $U=3.7$ eV and $J=0.6$ eV, the paramagnetic two-site rotationally invariant slave-boson (RISB) calculation places the bonding maximum **below** the Fermi level without subtraction and **above** it with self-consistent Hartree–Fock (HF) subtraction. On a common $96\times96$ mesh the zero-frequency crossing diagnostics are $-0.03547$ and $+0.09515$ eV. The corresponding quasiparticle maxima are $-0.02561$ and $+0.06529$ eV. Keeping only the parameters listed in Sakakibara et al.'s Table 1 gives a negative diagnostic even with subtraction.

**The $+0.070$ eV cluster-DMFT estimate with HF subtraction is indicative only. It does not independently confirm that γ is present.** The four-bath estimate was $-0.121$ eV, and the positive six-bath run has about 2.59 electrons on the impurity against a lattice target of 3. With the same stopping criterion, changing the six-bath allocation changes the sign from $+0.06985$ to $-0.09649$ eV. An eight-bath test gives $+0.06778$ eV in a single-state approximation that omits thermally relevant states (section 4). These calculations leave the crossing in the real pressurized bulk crystal open.

## 1. What is being tested?

### 1.1 Bilayer and interaction

The two Ni sites $A,B$ each carry $x=d_{x^2-y^2}$ and $z=d_{3z^2-r^2}$ Wannier orbitals. In the even/odd basis $m_\pm=(m_A\pm m_B)/\sqrt2$, ordered $(x_+,z_+,x_-,z_-)$, the two blocks of $H_0$ have diagonals and off-diagonal element
$$
 T_m^\pm=\epsilon_m+2t_1^m(c_x+c_y)+4t_2^m c_x c_y\pm t_\perp^m,\qquad
 V^\pm=2(t_3^{xz}\pm t_4^{xz})(c_x-c_y),\qquad c_i=\cos k_i .
$$
Momenta refer to the square-lattice bilayer cell with $M=(\pi,\pi)$. The main calculations omit hopping between bilayers. The two inputs in `models.py` refer to structures near 29.5 GPa. Entries are in eV.

| Input | $t_1^x$ | $t_1^z$ | $t_2^x$ | $t_2^z$ | $t_3^{xz}$ | $t_4^{xz}$ | $t_\perp^x$ | $t_\perp^z$ | $\epsilon_x-\epsilon_z$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| L, [Luo et al., Table 1](https://arxiv.org/abs/2305.15564) | −0.483 | −0.110 | 0.069 | −0.017 | 0.239 | −0.034 | 0.005 | −0.635 | 0.367 |
| S, [Sakakibara et al., Table 1](https://arxiv.org/abs/2306.06039) only | −0.491 | −0.117 | 0 | 0 | −0.242 | 0 | 0 | −0.664 | 0.372 |

We set $\epsilon_z=0.409$ eV in both. In S the zeros are our truncation of a list of important parameters. We draw no inference about the unlisted matrix elements of the full RESPACK fit.

We use the on-site Slater–Kanamori interaction on each layer with $U'=U-2J$, spin flip and pair hopping of strength $J$. The state is normal, paramagnetic and layer symmetric. Interlayer self-energy is allowed on the dimer. In the symmetry-adapted basis its $z$ component corresponds to $(\Sigma_{z_+}-\Sigma_{z_-})/2$ in the site off-diagonal entry. A site-local approximation forces that difference to zero.

At fixed filling a common orbital shift can be absorbed in $\mu$. For spin-summed occupations per Ni, $\Sigma_x^{\rm HF}=Un_x/2+(U'-J/2)n_z$, with $x,z$ interchanged for $\Sigma_z^{\rm HF}$. Hence
$$
 \Sigma_x^{\rm HF}-\Sigma_z^{\rm HF}=(U-5J)(n_z-n_x)/2 .
$$
`none` retains this shift. `hf_bare` subtracts the HF potentials at the noninteracting occupations. `hf_sc` updates the subtraction using the lattice occupations at each step, specifically the quasiparticle (QP) densities in RISB and the Matsubara lattice densities in ED. In cluster RISB the physical embedded occupations need not equal the QP occupations. In ED the discrete impurity and lattice occupations can differ substantially. Thus `hf_sc` is a prescription for the relative level position, without a unique interpretation as separating static from dynamical physics. At $J/U=1/5$ the **relative** subtraction vanishes algebraically. This equality applies to corresponding solutions of the equations and does not select a branch.

### 1.2 From a sign at M to a sheet

We call the real zero-frequency diagnostic
$$
 D_M=T_z^+(M)+\operatorname{Re}\Sigma^{\rm lat}_{z_+}(0)-\mu ,
 \qquad \Sigma^{\rm lat}=\Sigma^{\rm imp}-\Sigma^{\rm DC}.
$$
The RISB saddle uses $H_{\rm QP}=R(H_0-h_{\rm loc})R+\Lambda$, where $R$ and $\Lambda$ are real and diagonal and $h_{\rm loc}$ contains all one-body terms internal to the correlated unit. For a dimer $h_{{\rm loc},z_+}=\epsilon_z+t_\perp^z$. The QP maximum relative to the QP chemical potential is
$$
 E_M^{\rm QP}=Z_{z_+}\,[T_z^+(M)-h_{{\rm loc},z_+}]+\Lambda_{z_+}-\mu_{\rm QP}
              =Z_{z_+}D_M,\qquad Z_{z_+}=R_{z_+}^2>0 .
$$
The old field `eM_phys` stores $D_M$, a sign diagnostic. `eM_qp` stores the QP energy. Neither is a measured binding energy.

For the 2D RISB comparisons, the lower even eigenvalue is bounded above by its $z_+$ diagonal. That diagonal is maximal at M since $2t_1^z+4|t_2^z|<0$. At M the mixing vanishes and the $x_+$ diagonal is higher, so the bound is attained. In $u=1+c_x,\ v=1+c_y$ coordinates, both diagonals decrease along rays from $(0,0)$ since the same inequality holds for $x$. The magnitude of the mixing grows or stays zero along each ray. The lower eigenvalue therefore decreases. On $u=2$ or $v=2$ its upper bound divided by $Z_{z_+}$ is $D_M+4t_1^z-8t_2^z<0$ for the points in `risb_comparison.json`. Thus positive $D_M$ gives an M-centered hole contour and negative $D_M$ puts this band below the chemical potential. `band_checks` in `run_comparison.py` checks these inequalities and the band maximum. We use a finite-smearing zero-energy contour, without inferring a thermodynamic transition at finite temperature.

## 2. RISB results at the reference interaction

The embedding is solved in its ground state with Fermi smearing $\beta=145$ eV$^{-1}$ (about 80 K) for the QP bands. This is an approximate low-energy saddle point. At $U=3.7,\ J=0.6$ eV on a $96\times96$ mesh, $n_z$ is the QP occupation per Ni and $\Delta\Sigma_z=\operatorname{Re}(\Sigma_{z_-}-\Sigma_{z_+})(0)$. Energies are in eV.

| Model and solver | Subtraction | $n_z$ | $\Delta\Sigma_z$ | $D_M$ | $E_M^{\rm QP}$ | γ in the QP model |
|---|---|---:|---:|---:|---:|---|
| L single-site | `none` | 0.8314 | 0 | +0.15545 | +0.10623 | yes |
| L dimer | `none` | 0.9457 | 1.0471 | −0.03547 | −0.02561 | no |
| L dimer | `hf_bare` | 0.8807 | 0.4708 | +0.08120 | +0.05585 | yes |
| L dimer | `hf_sc` | 0.8687 | 0.4077 | +0.09515 | +0.06529 | yes |
| S dimer | `none` | 0.9422 | 1.1838 | −0.22795 | −0.17338 | no |
| S dimer | `hf_sc` | 0.9300 | 1.1013 | −0.07814 | −0.05942 | no |

The self-consistent HF solution itself gives $D_M=+0.11502$ eV for L without subtraction. The change in the dimer splitting between `none` and `hf_sc` shows why subtracting a constant from the final spectrum would miss part of the response. For the ten sampled single-site L points at $U=0,1.5,2,2.5,3,3.5,3.7,4.18,4.5,5$ eV and $J=(0.6/3.7)U$, `none` gives positive $D_M$ throughout. This tests those inputs only.

For an implementation check, denote the QP occupation per spin by $p_l$ and the auxiliary embedding orbital by $f_l$. The equations imposed in `solve_risb` include
$$
 \langle f_l^\dagger f_l\rangle=1-p_l,\qquad
 \langle d_l^\dagger f_l\rangle=R_l\sqrt{p_l(1-p_l)} .
$$
`verify_embedding.py` rebuilds the dimer Hamiltonians in the physical site basis using a separate determinant construction without restricting mirror parity. It recomputes the constraints from the saved $R,\Lambda$ and chemical potentials. Over all 53 dimer calculations the largest absolute residual is below $4\times10^{-11}$, and the embedded total differs from 3 by less than $9\times10^{-11}$. Individual $d_l$ densities can differ from $p_l$. This check concerns the chosen saddle equations and says nothing about the thermodynamic preference between roots.

### Mesh check

| $n_k$ per axis | L `none` | L `hf_sc` | S `hf_sc` |
|---:|---:|---:|---:|
| 40 | −0.03779 | +0.09299 | −0.07132 |
| 48 | −0.03529 | +0.09619 | −0.07746 |
| 64 | −0.03555 | +0.09406 | −0.08081 |
| 96 | −0.03547 | +0.09515 | −0.07814 |
| 128 | −0.03575 | +0.09556 | −0.07760 |

The earlier $+0.093$ and $-0.071$ eV values are the $n_k=40$ results. The largest change across the three columns from 96 to 128 is 0.54 meV. The largest absolute saddle-equation residual in `risb_comparison.json` is below $4\times10^{-11}$. These checks measure mesh and equation-solving sensitivity. They provide no estimate of model error.

### Sensitivity to the initial solution

![Pairs of sampled U values that give opposite signs on the RISB grid](fig1_phase_diagram.png)

**Figure 1.** In the archived $40\times40$ dimer grid (`phase_diagram` in `risb_results.json`), each vertical segment connects consecutive sampled $U$ values with positive (open) and negative (filled) $D_M$. Symbols are offset horizontally for clarity. Missing segments mean the tested grid from 1.5 to 5.5 eV did not bracket such a switch. The dotted line marks zero relative HF shift.

These intervals depend on how the solver selects a root. For example, two initial $R$ vectors at $U=3.86$ eV, $J/U=0.20$ in L with `none` give $D_M=+0.02389$ and $-0.03824$ eV, both with equation residuals below $5\times10^{-12}$ (`hysteresis_ju020`, `fix_risb_pd.py`). This explains why algebraic equivalence of the subtractions does not guarantee identical numerical searches. We have removed the earlier precise phase boundaries and first-order interpretation. We did not compare thermodynamic potentials.

## 3. Comparison with related calculations

### 3.1 Two-site slave bosons at the same Hund settings

[Lechermann, Bötzel and Eremin, arXiv:2503.12412v2](https://arxiv.org/abs/2503.12412v2), Secs. II–III and Fig. 4(a,c), use paramagnetic two-site, four-orbital RISB at $n=3$, on-site Kanamori interactions and interlayer self-energies. In Sec. III.2 the default is their $Fmmm$ Wannier Hamiltonian at formal $T=0$. They see enhanced γ filling, particularly for $J=0$, while the band remains incompletely filled. At $U=3$ eV the lower panels show roughly 1.9 electrons at $J=0$ and 1.8 at $J=U/4$ (visual estimates from the plotted symbols). At finite Hund coupling they emphasize its distance from complete filling. Their zero-Hund panel ends at $U=3$ eV. Their $J=U/4$ panel **holds $J=1$ eV above $U=4$ eV**. Extrapolating a fixed-ratio curve above that point would compare different interactions.

For a comparable observable we integrate the lower even QP band,
$$
 n_\gamma^{\rm QP}=2\sum_{\mathbf k}w_{\mathbf k} f_\beta(E_{\rm even,lower}^{\rm QP}(\mathbf k)-\mu_{\rm QP}),\qquad \sum_{\mathbf k}w_{\mathbf k}=1 .
$$
This counts up to two electrons per dimer. For the 53 dimer comparisons the integral using the lowest energy at each momentum across both parity blocks agrees with this assignment to within $10^{-10}$ electrons. It differs from the occupation of a $z$ orbital because the band mixes with $x$ away from the diagonal. Smearing can give a small occupation deficit even with a negative maximum. We use `none` as the direct comparison to their written Hamiltonian, which specifies no analogous orbital-dependent HF subtraction. The next table gives $D_M$ in eV for L with `none`. The last column reduces the smearing and increases the mesh.

| $U$ | $J$ | $D_M$ at $96,145$ | $n_\gamma^{\rm QP}$ at $96,145$ | $D_M$ at $128,1000$ |
|---:|---:|---:|---:|---:|
| 3.0 | 0 | −0.07419 | 1.999997 | −0.07663 |
| 3.0 | 0.75 | +0.11520 | 1.777443 | +0.11458 |
| 4.0 | 1.00 | +0.08861 | 1.825970 | +0.08802 |
| 5.0 | 1.00 | −0.25470 | 2.000000 | −0.25799 |

Here $(n_k,\beta)$ labels the two numerical settings. The partly occupied band at $J=U/4$ at $U=3$ and 4 eV agrees qualitatively with Fig. 4(c). There is a real difference at $(3,0)$ and again at $(5,1)$ on their capped path. The posted point $(3.7,0.6)$ lies on neither cut. For example, at the same $U=3.7$ changing $J$ from 0.6 to 0.925 eV gives $D_M=+0.09719$ eV with `none`. A negative maximum is a statement about the QP band. It need not imply complete localization of $z$ electrons into singlets.

**What would our HF subtraction do on these cuts?** As a separate check we turn on `hf_sc` in L at $n_k=96$, $\beta=145$ eV$^{-1}$. At $U=3$ eV the relative HF shift $\Sigma_x^{\rm HF}-\Sigma_z^{\rm HF}$ changes from $+0.19216$ eV for $J=0$ to $-0.10478$ eV for $J=U/4$. The factor $U-5J$ in section 1.1 changes sign. Correspondingly, at $J=0$ the subtraction raises $D_M$ to $+0.16068$ eV ($n_\gamma^{\rm QP}=1.69875$), whereas at $J=U/4$ it lowers $D_M$ to $+0.07207$ eV ($n_\gamma^{\rm QP}=1.85676$). At $(4,1)$ it gives $-0.21647$ eV. At $(5,1)$ the relative shift vanishes and we recover $-0.25470$ eV. Thus adding this subtraction can keep the band partly occupied at $(3,0)$ but also remove the pocket at $(4,1)$. It does not reconcile the two calculations across both cuts.

**Test of the one-body inputs.** In the convention $(\epsilon_z-\epsilon_x,t_\perp^z,t_\perp^x)$ the $Fmmm$ values in their Sec. III.1 are $(-0.161,-0.783,-0.008)$ eV, compared with $(-0.367,-0.635,+0.005)$ in L. At $(U,J)=(3,0)$, keeping all in-plane L hoppings fixed, we get

| L with the indicated substitutions | $D_M$ (eV) | $n_\gamma^{\rm QP}$ |
|---|---:|---:|
| unchanged | −0.07419 | 1.999997 |
| only the crystal-field difference | +0.17355 | 1.677639 |
| only the two interlayer hoppings | −0.25409 | 2.000000 |
| all three local inputs | −0.00394 | 1.991442 |

The changes act in opposing directions. Together they move the maximum close to zero but do not recover the reported filling. At $(3,0.75)$ the same three substitutions give $D_M=+0.12410$ eV and $n_\gamma^{\rm QP}=1.76239$. At $(5,1)$ they give $-0.03977$ eV and 1.99956, still at odds with Fig. 4(c). This is a sensitivity test within L. The full four-orbital dispersions and symmetry assumptions differ. Their supplemental Table S1 is for the **three**-orbital minimal cluster of Sec. III.3. It would be inappropriate to use that table for a reproduction of Fig. 4. We leave the quantitative discrepancy unresolved.

**Could the discrepancy be due to the initial solution?** We tested three additional starts at each of eleven L points on the $96\times96$ mesh (`verify_seeds.py` and `seed_checks.json`). Two starts use different $R$ vectors and a third takes $R,\Lambda$ from a neighboring interaction or the other subtraction. Of 33 attempts, 31 recover the corresponding $D_M$ within $10^{-7}$ eV, including all six at $(3.7,0.6)$ and all twelve for the four `hf_sc` tests on the Hund cuts above. A start at $(4,1)$ from $(5,1)$ misses the equation tolerance ($r_{\rm RISB}=0.00221$) and is excluded.

The remaining start, $R=(0.78,0.65,0.78,0.55)$ at $(3,0)$, finds a different saddle. The even and odd $z$ QP occupations are 0.00150 and 1.99373. The lower even band has occupation 0.506 and is still $+0.319$ eV at $X=(\pi,0)$. It fails the zone-edge test in section 1.2. A positive M-point sign on this inverted branch cannot be read as an isolated γ pocket. For this unsubtracted comparison, `verify_embedding.py` evaluates the internal-energy estimate per dimer
$$
 E=2\sum_{\mathbf k} w_{\mathbf k}\operatorname{Tr}\!\left[R(H_0-h_{\rm loc})R\,\rho_{\rm QP}(\mathbf k)\right]
 +\langle H_{\rm loc}^{(1)}+H_{\rm int}\rangle_{\rm emb},
$$
where $\rho_{\rm QP}$ is per spin and the local term includes both spins and the intradimer hopping. The alternative is higher by 0.2540 eV. We retain the ordinary bonding branch in the comparison. This limited test neither ranks all extrema by free energy nor explains the discrepancy with Fig. 4(a).

### 3.2 DFT-based cluster DMFT at 30 GPa

[LaBollita, Millis and Gingras, arXiv:2606.07199v1](https://arxiv.org/abs/2606.07199v1), Fig. 1(e,h,i) and Supplement S3, use pressure-specific DFT Wannier bands, a bilayer $e_g$ cluster, continuous-time hybridization-expansion Monte Carlo, $n=3$, $U=4$, $J=0.8$ eV and $\beta=40$ eV$^{-1}$ (about 290 K). Hydrostatic pressure brings γ toward $E_F$, with the band still below it at 30 GPa in Fig. 1. Their transport discussion also refers to γ reaching $E_F$. Their Fig. 2(b) shows a near-Fermi peak in a **local** $z$ spectrum at $\beta=100$ eV$^{-1}$. That observable alone does not locate a momentum-resolved maximum. The comparison here concerns the $k_z=0$ Fermi surface and M-point binding energy in Fig. 1.

At $(4,0.8)$ eV L dimer RISB ($n_k=96$) gives $D_M=-0.00180$ eV at $\beta=40$ and $-0.06290$ eV at $\beta=145$. The former is marginal compared with $1/\beta=0.025$ eV. At $J/U=0.20$ all three subtractions give the latter value on the checked branch. The negative sign is consistent with their result, but the dispersions, temperature treatment and spectral methods differ. Their spectral peak and $D_M$ cannot be compared as the same energy.

### 3.3 A larger cluster with Luo hoppings

[Zong, Yu and Li, arXiv:2605.10101v2](https://arxiv.org/abs/2605.10101v2), Eq. (4) and Fig. 2, use Luo parameters at 1.5 electrons per Ni. Their normal-state spectra come from ground-state correlation functions evaluated by time-dependent variational principle evolution and cluster perturbation theory (TDVP-CPT) on a $2\times2\times2$ cluster. This includes in-plane correlations within the cluster. At $(3.7,0.6)$ eV γ lies below $E_F$ in their Fig. 2(h,l), agreeing in sign with unsubtracted dimer RISB and differing from `hf_sc`. Their γ pocket is already lost at $(2.5,0.5)$ eV in Fig. 2(g,k), where our `none` still gives $+0.11177$ eV. The agreement at one point does not extend to a common interaction threshold. The normal-state comparison uses their zero pairing-field calculation.

### 3.4 Relation to the bulk question

[Ryee, Witt and Wehling](https://arxiv.org/abs/2310.17465), Fig. 2 and Supplemental Material, find that bilayer cluster DMFT removes the pocket retained in single-site DMFT at $(3.7,0.6)$ eV and about 80 K. This resembles the `none` comparison in section 2. Their Wannier $t_\perp^{x,z}=(-0.049,-0.628)$ eV differ from L. The sign agreement is qualitative.

The earlier [Inoue et al. tight-binding result](https://doi.org/10.1038/s42005-026-02511-z) ([Fig. 1](https://arxiv.org/abs/2503.12925)) has γ with interbilayer hopping set to zero. [Zhou, Song and Lu](https://arxiv.org/abs/2608.02261), Fig. 3, find an increasing γ pocket under compression in charge-self-consistent DFT+DMFT at 80 K. These are calculated results with different inputs and correlation treatments. Our fixed-filling exercise tests why the additional sheet is sensitive to those choices. It does not select the physical crystal field or resolve the bulk dispersion.

## 4. What the discrete-bath calculation can establish

### 4.1 The original sign conflict

Here ED-CDMFT denotes cellular dynamical mean-field theory with an exact-diagonalization impurity solver. Bath counts are **spatial** bath orbitals in $(x_+,z_+,x_-,z_-)$ order. We compare L at $n=3$, $(U,J)=(3.7,0.6)$ eV, $\beta=145$ eV$^{-1}$, $n_k=32$. These are the submitted checkpoints in `ed_results.json` and `ed_final_summary.json`. The latter rounds the individual impurity populations.

| Subtraction | Bath | $D_M$ (eV) | Iteration residual (eV) | $n_{\rm imp}$ | Qualification |
|---|---|---:|---:|---:|---|
| `hf_sc` | (1,1,1,1) | −0.1210 | 0.00424 | 2.485 | 25 iterations, above tolerance |
| `hf_sc` | (1,2,1,2) | +0.0699 | 0.00085 | ≈2.59 | passes iteration test only |
| `none` | (1,2,1,2) | −0.0605 | 0.00094 | ≈2.72 | passes iteration test only |
| `none` | (2,2,2,2) | −0.0855 | 0.0066 | ≈2.78 | 8 iterations, above tolerance, ground-state impurity |

The last line changes the subtraction relative to the disputed case and uses `use_boltzmann=False`. It cannot validate the positive six-bath estimate. The legacy field `gamma_present` in ED files is the Boolean test `eM_zp_0 > 0`, even for unfinished iterations. It carries no convergence assessment. We withdraw the attribution of the four-bath sign to a spurious doublet. Ground-state particle numbers of the **combined bath and impurity** can differ across discretizations. They do not pick the reliable sign.

### 4.2 Matched bath tests

The lattice chemical potential is adjusted with 200 positive Matsubara frequencies and a single-pole high-frequency tail for each orbital. The bath approximates $\Delta_l$ by $\sum_b V_{lb}^2/(i\omega-\epsilon_{lb})$. Three different diagnostics matter.

* The stopping residual $r$ is the largest absolute **unmixed** self-energy update over all orbitals and the first 20 frequencies. It measures stationarity of the iteration with a specified bath.
* The fit loss `fit_errs` is a weighted **mean square** in eV$^2$ for each hybridization over the first 80 frequencies, with normalized weights proportional to $1/\omega_n$. Allocating poles to one orbital can leave large errors on another.
* $n_{\rm imp}=\sum_l n_l^{\rm imp}$ counts the four correlated orbitals, including both spins, excluding the bath. The lattice constraint does not enforce $n_{\rm imp}=3$. A mismatch also matters for the HF potentials since they are evaluated at the lattice densities.

The sign estimate uses a linear fit of $\operatorname{Re}\Sigma_{z_+}^{\rm lat}(i\omega_n)$ versus $\omega_n^2$ for the first three positive frequencies, evaluated at zero. We also report the value obtained by using only the first Matsubara frequency. This is a sensitivity check on the extrapolation. Neither is a real-axis spectral peak. In particular, the sign of $\operatorname{Re}G(M,i\omega_0)$ follows from the same denominator and is no independent check.

The thermal runs in `run_bath_check.py` use mixing 0.45 and target $r<0.001$ eV. They start from zero lattice self-energy after HF subtraction and retain a truncated set of low-energy states. The first iteration searches equal-spin-count sectors. Later iterations search near the preceding charge, include adjacent odd charges with both spin orientations, and use up to eight eigenstates per large equal-count sector and four per large unequal-count sector. States beyond $\beta(E-E_{\min})=14$ and contributions with normalized weight below $10^{-4}$ are dropped. In particular, even-charge spin multiplets are sampled only at $S_z=0$. This is not a full finite-temperature trace. For the reruns with one $x$ pole per channel, the Lanczos resolvent is split by the conserved parity of the total $x$ count, with a check that the discarded off-block entries vanish. The thermal state selection is unchanged. Residuals and bath fits refer to the last unmixed step. The reported lattice result follows the final mixing step and chemical potential readjustment.

The longer four-bath run meets the iteration tolerance and retains the original negative sign. With two poles on **each $x$ orbital** and one on each $z$ orbital we reproduce the reviewer's negative six-bath estimate. The table gives the re-evaluated lattice filling and the last impurity filling. The last column is the range of intercepts from fits using two through five frequencies. Energies are in eV.

| Bath | Iterations | $r$ | $n_{\rm lat}$ | $n_{\rm imp}$ | First frequency | $D_M$ | Fit range |
|---|---:|---:|---:|---:|---:|---:|---|
| (1,1,1,1) | 37 | 0.000957 | 3.000000 | 2.48116 | −0.12266 | −0.12105 | [−0.12339, −0.11775] |
| (1,2,1,2) | 34 | 0.000848 | 2.999999 | 2.58656 | +0.06980 | +0.06985 | [+0.06884, +0.07022] |
| (2,1,2,1) | 30 | 0.000915 | 3.000000 | 2.87466 | −0.09681 | −0.09649 | [−0.09755, −0.09338] |

The last-step fit losses in eV$^2$ show the trade-off between the two six-bath allocations.

| Bath | $x_+$ | $z_+$ | $x_-$ | $z_-$ |
|---|---:|---:|---:|---:|
| (1,1,1,1) | 0.3050 | 0.0111 | 0.1677 | 0.0590 |
| (1,2,1,2) | 0.2910 | 0.0035 | 0.1714 | 0.0087 |
| (2,1,2,1) | 0.0711 | 0.0109 | 0.0398 | 0.0333 |

Improving the $z$ fit alone does not establish the relative level positions. The $x$ states also enter the chemical potential, the HF subtraction and the impurity interaction. The two six-bath estimates differ by **0.16634 eV** despite both meeting the same stopping criterion. The difference is much larger than the variation within each set of low-frequency fits. This comparison measures sensitivity to the choice of discrete bath and supplies no error bound for an infinite bath.

We can quantify one consequence of the density mismatch without choosing between baths. Evaluating the relative HF shift on the last impurity densities instead of the final lattice densities would change it by
$$
 \delta_{\rm HF}=\tfrac12(U-5J)
 [(n_z-n_x)_{\rm imp}-(n_z-n_x)_{\rm lat}]
$$
with the $n_m$ per Ni. This gives approximately $+0.068$ eV for (1,2,1,2) and $+0.045$ eV for (2,1,2,1). This is a difference of two HF inputs. It cannot be applied as a correction to $D_M$ without re-solving the model.

![Dependence of the imaginary-frequency diagnostic and impurity filling on the bath layout](fig2_self_energy.png)

**Figure 2.** Left, the M-point diagnostic at nonzero imaginary frequencies. Open symbols are extrapolations. Right, the fillings of the four impurity orbitals combined. All curves use the new `bath_1111.json`, `bath_1212.json` and `bath_2121.json` runs. The positive (1,2,1,2) run also reproduces the older 25-step checkpoint in `ed_sigma_curves.json` ($r=0.00621$ eV, $D_M=+0.07011$ eV, $n_{\rm imp}=2.58958$) before reaching the tighter residual in the table.

As a check on the numerical implementation, `verify_thermal.py` takes **one more update** from each stored six-bath solution. Using either the direct or parity-split resolvent gives $D_M=+0.06985$ eV for (1,2,1,2) and $-0.09646$ eV for (2,1,2,1) after mixing and refitting $\mu$. Raising the number of requested eigenstates per large equal-count sector from 8 to 16 changes each value by less than $10^{-9}$ eV. Then increasing the limit for large odd-charge sectors from 4 to 8 changes each estimate by less than $2\times10^{-7}$ eV.

Finally, retaining those larger limits and reducing the normalized weight cutoff from $10^{-4}$ to $10^{-6}$ gives $+0.06991$ and $-0.09643$ eV, respectively (`thermal_validation_1212.json`, `thermal_validation_2121.json`). Both signs survive this single update. The unmixed residuals are now $0.001496$ and $0.000609$ eV. **The positive run no longer meets the iteration tolerance under the tighter cut.** These tests hold the input self-energy fixed. They do not provide self-consistent results for the modified truncation.

### 4.3 A separate ground-state test

We also tested a faster impurity solver that follows one state in a specified symmetry sector (`ground_check.py`). The lattice and bath fit still use $\beta=145$ eV$^{-1}$. The impurity Green function now uses a **single state**, omitting thermal averaging. Starting from a thermal six-bath self-energy, the iteration uses 120 Lanczos steps at most per resolvent, mixing 0.6 with up to six Pulay history vectors, and a stopping threshold of $0.0005$ eV. The four sector labels count up and down electrons on the impurity **plus bath**, then give the parity bits for mirror-odd and $x$ orbitals including their baths. Pair hopping changes the $x$ count by an even number.

At the last impurity Hamiltonian we rediagonalize from fresh starts in both parities of each kind for five total charges $N_0-2,\ldots,N_0+2$, using minimal $|S_z|$ by spin symmetry. We also check $S_z=1$ in the tracked charge and parity sector. This local search checks for competing states. It does not establish a global energy gap.

A useful negative control is `ground_2121.json`, started from the thermal (2,1,2,1) run. Following $(3,3,0,0)$ gives $r=0.000149$ eV, yet $(4,4,0,0)$ is lower in energy by **8.11 meV** at the final Hamiltonian. We reject that fixed-sector candidate as a ground state. The thermal calculation in section 4.2 reselects sectors during iteration. On a separate test Hamiltonian built from thermal six-bath data (`ground_validation.json`), the projected and original ground-state solvers agree in the Green function to within $3\times10^{-10}$ eV$^{-1}$ across 200 frequencies. This comparison tests the implementation of one solver step.

For **eight bath orbitals with HF subtraction**, we start separately from each thermal six-bath solution. In each channel with just one pole we add a zero-energy pole with hybridization 0.25 eV. We refit all baths and follow $(5,5,0,0)$ in both runs. The two starts have opposite signs before the bath enlargement.

| Starting bath | Iterations | $r$ (eV) | $n_{\rm lat}$ | $n_{\rm imp}$ | $D_M$ (eV) | Fit losses in orbital order (eV$^2$) |
|---|---:|---:|---:|---:|---:|---|
| (2,1,2,1) | 19 | 0.000439 | 3.000000 | 2.82212 | +0.06778 | 0.0803, 0.0033, 0.0395, 0.0071 |
| (1,2,1,2) | 20 | 0.00000110 | 3.000000 | 2.82226 | +0.06774 | 0.0803, 0.0033, 0.0395, 0.0071 |

The estimates differ by 0.039 meV in this sector. Both candidates are lowest within their respective 21-sector scans (`ground_2222.json` and `ground_2222_from_1212.json`). The closest other sector, $(5,4,0,0)$, lies 8.65 and 8.66 meV higher, respectively.

For the first run, the first-frequency value is $+0.06815$ eV and the two- to five-point intercepts range from $+0.06410$ to $+0.06926$ eV. At fixed last impurity Hamiltonian, increasing the Lanczos limit from 120 to 200 changes the fitted real self-energy intercept by less than $10^{-9}$ eV. Refitting the bath once more at the saved mixed self-energy gives a residual of $0.000328$ eV for the first start and $0.00000103$ eV for the second (`verify_eight.py`, `eight_validation.json`, `eight_validation_from_1212.json`).

**Thermal limitation.** For the first run, even one state in the closest other sector would have relative Boltzmann weight $\exp[-145(0.00865)]\simeq0.285$ compared with the tracked state. Counting one state per scanned sector and its spin-reflected partner for $S_z\ne0$ gives a sum of relative weights of 2.071. The tracked state accounts for only 48.3% even in that restricted sum (`review_checks.json`). Additional states would further reduce its share at this fixed Hamiltonian. The impurity also lacks about 0.18 electrons relative to the lattice. The eight-bath result is evidence for a positive estimate **within the single-state calculation**. It does not establish the thermal sign or converge the bath discretization.

## 5. Sensitivities and scope

### 5.1 Changing the hoppings

The one-body sensitivity also appears within L at $(3.7,0.6)$ eV. Each row uses $n_k=96$ and $\beta=145$ eV$^{-1}$ throughout (`ablation_96.json`). All three columns give $D_M$ in eV.

| Change | Bare | Dimer `none` | Dimer `hf_sc` |
|---|---:|---:|---:|
| L unchanged | +0.14499 | −0.03547 | +0.09515 |
| Only $t_2^x$ set to zero | +0.12911 | −0.24834 | −0.08862 |
| Only $t_4^{xz}$ set to zero | +0.12073 | −0.15939 | −0.02443 |
| S for comparison | +0.15924 | −0.22795 | −0.07814 |

Neither of these L hoppings enters $T_z^+(M)$ directly. Nevertheless removing them individually changes $D_M$ with HF subtraction by $-0.18376$ and $-0.11958$ eV. Even the bare chemical potential responds to changes away from M. The auxiliary Löwdin estimate in `lowdin_dp.py` retains diagonal ligand levels only. It illustrates one possible dependence of the hoppings on the ligand energies, without solving for the interacting chemical potential.

### 5.2 What is missing for pressurized bulk material?

![Model paths changing the hopping scale and interaction, and changing only the filling](fig3_pressure_doping.png)

**Figure 3.** In the left panel we multiply the in-plane hoppings, $t_4^{xz}$ and $t_\perp^z$ of L by the displayed scale, leaving $t_\perp^x$ and the orbital energies fixed. From left to right $U=(3.95,4.18,4.18,4.15,4.00,3.85)$ eV and $J=0.63$ eV. This is an assumed path motivated by the interaction scales of [Zhou et al.](https://arxiv.org/abs/2608.02261). The pressure labels in `pressure_trajectory` are illustrative. They do not determine a pressure for a change of sign. Both panels use $n_k=40$. At scale 1.08 with `none` the dimer result from the default start fails the residual test ($7.17\times 10^{-4}$ in the rerun). Starting from the preceding point instead gives $D_M=-0.04034$ eV with residual below $10^{-12}$ (`run_paths.py`). We use this value in the revised figure. The right panel varies only the filling of L at fixed parameters. HF denotes `hf_sc`. Chemical substitution, vacancies and structural relaxation are not modeled.

In the illustrative 3D test the body-centered hopping $4t_1^{\rm ib}\cos(k_x/2)\cos(k_y/2)e^{ik_z/2}$ vanishes at M, but can still change $\mu$ and the self-energy. We corrected the earlier $k_z$ integration to use its full $4\pi$ period at fixed in-plane momentum. The on-site average of this term then vanishes. At $(3.7,0.6)$ eV, `none`, $n_k=28$ and 12 $k_z$ samples for nonzero hopping, $t_1^{\rm ib}=0,0.02,0.04$ eV gives $D_M=-0.03396,-0.03288,-0.02933$ eV. A separate same-layer vertical term $2t_c\cos k_z$ alone with $t_c=0.02$ eV gives $[-0.04715,+0.03285]$ eV (`interbilayer_3d`). Its width $4|t_c|$ follows at fixed self-consistent potentials from the cosine. These are assumed couplings.

The sign tests isolate model choices that can change the answer. The material question still requires the relative orbital energies and three-dimensional dispersion appropriate to the pressurized crystal, as well as control of screening, in-plane correlations and low-frequency spectral weight. The main two-dimensional calculations omit those effects or treat them approximately. They leave both the existence and the $k_z$ extent of a normal-state bulk γ sheet unresolved.

## 6. Reproduction

Run from the directory containing this file with Python 3.10 or later, NumPy, SciPy and Matplotlib. The scripts use local paths and a single numerical thread.

```bash
bash reproduce_all.sh --check
```

This runs the Kanamori basis and atomic tests, verifies the supplied numerical data and regenerates the figures. `verify_review.py` uses full square meshes and analytic two-band eigenvalues for the RISB sign and band-occupation checks. For ED it directly inverts the $4\times4$ lattice Green matrices, checks the density using the same tail convention, and recomputes the low-frequency fits. `review_checks.json` records the results. The additional losses `fit_on_final_lattice` use the final mixed lattice target, so they can differ slightly from `fit_errs`.

* `bash reproduce_all.sh --review` repeats the targeted calculations, including `run_comparison.py` and `verify_seeds.py` for sections 2–3, `run_bath_check.py` and both eight-bath starts in `ground_check.py` for section 4, and the hopping tests in section 5. `python3 run_bath_check.py 2121 --force` repeats just the alternate six-bath test.
* `bash reproduce_all.sh --all` additionally rebuilds the original sweeps and checkpoints. `run_ed_study.py` generates `ed_results.json`, `run_ed_final.py` generates `ed_final_summary.json` and `save_fig2_sigma.py` generates the older, shorter `ed_sigma_curves.json` series. The optional `run_ed8_checkpoint.py` starts from four baths and is separate from both eight-bath comparisons. The long ED runs are unnecessary for checking the saved data.

`verify_limits.py` prints additional baselines. For example, at $U=J=0$, $n_k=40$, $\beta=145$ eV$^{-1}$, the short four-bath ED run differs from the noninteracting $D_M$ by about 0.7 meV. This comparison includes numerical density summation and impurity truncation. It gives no bound on errors at finite interaction.

The longer commands overwrite numerical outputs. Sparse eigenvectors in nearly degenerate sectors and roots selected by nonlinear iteration may vary between numerical libraries. The quoted residuals concern the supplied runs.
