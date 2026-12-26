#include "ch4_pimc.hpp"
#include <cstdio>
#include <vector>
#include <cmath>

using namespace ch4;

// Helper: mean and block-averaged SE
void stats(const std::vector<double>& v, double& mean, double& se) {
    int n = (int)v.size();
    mean = 0.0; for (double x : v) mean += x; mean /= n;
    double var = 0.0; for (double x : v) var += (x - mean)*(x - mean);
    se = std::sqrt(var / (n * (n - 1.0)));
}

int main() {
    std::mt19937_64 rng(12345);
    int fails = 0;

    printf("=== TEST 1: SO(3) Rotational Propagator J-series vs Poisson-resummed ===\n");
    double max_lr_err = 0.0, max_dn_err = 0.0;
    for (double tb : {0.15, 0.25, 0.34, 0.35, 0.36, 0.5}) {
        for (double w : {0.0, 1e-7, 1e-4, 0.1, 0.5, 1.2, 2.0, 2.8, PI}) {
            double lr1, dn1, lr2, dn2;
            RotPropagator::eval_dist(w, tb, lr1, dn1);
            RotPropagator::eval_dist_J(w, tb, lr2, dn2);
            double elr = std::fabs(lr1 - lr2);
            double edn = std::fabs(dn1 - dn2) / std::max(1.0, std::fabs(dn2));
            if (elr > max_lr_err) max_lr_err = elr;
            if (edn > max_dn_err) max_dn_err = edn;
            if (!std::isfinite(elr+edn) || elr > 1e-9 || edn > 1e-9) {
                printf("  MISMATCH tb=%.2f w=%.6f: lr=%.12g vs %.12g, dn=%.12g vs %.12g\n", tb, w, lr1, lr2, dn1, dn2);
                fails++;
            }
        }
    }
    printf("  Max |d log_rho| = %.3e, Max rel |d(-dln rho/dtb)| = %.3e\n", max_lr_err, max_dn_err);

    printf("\n=== TEST 2: Free Quantum Spherical-Top Rotor (PIMC vs exact J-sum) ===\n");
    for (int smode : {0, 1, 2}) {
        double T = 10.0; int P = 8;
        double Fex, Eex, Cvex, Zex;
        RotPropagator::free_rotor_exact(T, B_CH4, smode, Fex, Eex, Cvex, Zex);
        // Simulate 1 non-interacting molecule
        Model m0 = Model::opls_aa(0.0, 10.0);
        m0.eps[0][0]=m0.eps[0][1]=m0.eps[1][0]=m0.eps[1][1]=0.0; m0.init();
        Cell c; c.a={20,0,0}; c.b={0,20,0}; c.c={0,0,20}; c.update();
        PIMCSys sys; sys.init(m0, c, 1, P, T, smode); sys.rebuild_sites();
        int nblocks = 30, bsteps = 300;
        for (int s=0; s<1000; s++) sys.sweep(rng, 0.2, 0.2, 0.6, 1.5, false, 0, 0, false, 0, 0.2);
        std::vector<double> erot_b(nblocks);
        for (int b=0; b<nblocks; b++) {
            double acc = 0.0;
            for (int s=0; s<bsteps; s++) {
                sys.sweep(rng, 0.2, 0.2, 0.6, 1.5, false, 0, 0, false, 0, 0.2);
                acc += sys.rprop.e_rot_exact(sys.q[0], sys.q[1 % P]);
            }
            erot_b[b] = acc / bsteps;
        }
        double em, ese; stats(erot_b, em, ese);
        double z = std::fabs(em - Eex) / std::max(ese, 1e-6);
        printf("  spin_mode=%d T=%.1f K P=%d: E_exact=%.4f K  E_PIMC=%.4f +/- %.4f K  (z=%.2f)\n",
               smode, T, P, Eex, em, ese, z);
        if (!std::isfinite(z) || z > 4.0) fails++;
    }

    printf("\n=== TEST 3: Ideal 3D Quantum Einstein Crystal (PIMC vs exact discrete-P HO) ===\n");
    {
        double T = 10.0, kE = 150.0; // hbar*w/kB ~ sqrt(150 * 3.0257) ~ 21.3 K (strongly quantum!)
        int P = 8;
        double F1d, E1d; einstein_ho_exact_1d(T, kE, M_CH4, P, F1d, E1d);
        double E3d = 3.0 * E1d, F3d = 3.0 * F1d;
        Model m0 = Model::opls_aa(0.0, 10.0);
        m0.eps[0][0]=m0.eps[0][1]=m0.eps[1][0]=m0.eps[1][1]=0.0; m0.init();
        Cell c; c.a={20,0,0}; c.b={0,20,0}; c.c={0,0,20}; c.update();
        PIMCSys sys; sys.init(m0, c, 1, P, T, 0);
        sys.ti_mode = true; sys.lambda = 0.0;
        sys.set_reference({{0,0,0}}, {{1,0,0,0}}, kE, 0.0, {0}, false);
        sys.rebuild_sites();
        for (int s=0; s<1000; s++) sys.sweep(rng, 0.35, 0.35, 0.5, 1.0);
        int nb = 30, bs = 400;
        std::vector<double> evir(nb), eprim(nb), epot(nb);
        for (int b=0; b<nb; b++) {
            double av=0, ap=0, au=0;
            for (int s=0; s<bs; s++) {
                sys.sweep(rng, 0.35, 0.35, 0.5, 1.0);
                double u, kp, kv, kr, pr;
                sys.energies(u, kp, kv, kr, pr);
                au += sys.total_U_ref(); av += kv; ap += kp;
            }
            epot[b]=au/bs; evir[b]=av/bs; eprim[b]=ap/bs;
        }
        double um,use,vm,vse,pm,pse;
        stats(epot,um,use); stats(evir,vm,vse); stats(eprim,pm,pse);
        printf("  Exact:  E_tot=%.4f K (U=K=%.4f K)  F_3D=%.4f K\n", E3d, 0.5*E3d, F3d);
        printf("  PIMC:   U=%.4f+/-%.4f  K_vir=%.4f+/-%.4f  K_prim=%.4f+/-%.4f  E_tot=%.4f K\n",
               um,use,vm,vse,pm,pse,um+vm);
        // Check exact continuum limit too
        double hw = std::sqrt(kE * HBAR2_OVER_M_K);
        double F_cont = 3.0 * T * std::log(2.0 * std::sinh(0.5 * hw / T));
        printf("  (Continuum P->inf: hw=%.2f K, F_cont=%.4f K, discrete P=8 F=%.4f K)\n", hw, F_cont, F3d);
        if (std::fabs(um+vm - E3d) > 4.0*(use+vse)) fails++;
    }

    printf("\n=== TEST 4: Single-molecule Td crystal field (PIMC+TI vs direct Haar Monte Carlo at P=1) ===\n");
    {
        // U(q) = k_rot * (1 - oct_dot(q, q0)) at T=15 K, k_rot=40 K
        double T = 15.0, k_rot = 40.0;
        Quat q0{1,0,0,0};
        auto oct0 = octupole_components(q0);
        // Estimate the P=1 field free energy using 200k independent Haar orientations.
        int NS = 200000;
        double sum_w = 0.0, sum_wu = 0.0;
        std::mt19937_64 r2(999);
        for (int s=0; s<NS; s++) {
            Quat q = rand_quat(r2);
            double u = 1.0 - octupole_dot(octupole_components(q), oct0);
            double w = std::exp(-k_rot * u / T);
            sum_w += w; sum_wu += w * u;
        }
        double dF_exact = -T * std::log(sum_w / NS);
        double E_exact = k_rot * (sum_wu / sum_w);
        // Now compute via PIMC+TI with 8-node Gauss-Legendre at P=1!
        Model m0 = Model::opls_aa(0.0, 10.0);
        m0.eps[0][0]=m0.eps[0][1]=m0.eps[1][0]=m0.eps[1][1]=0.0; m0.init();
        Cell c; c.a={20,0,0}; c.b={0,20,0}; c.c={0,0,20}; c.update();
        std::vector<double> lx, lw; gauss_legendre_01(8, lx, lw);
        double dF_ti = 0.0, var_ti = 0.0;
        for (int g=0; g<8; g++) {
            PIMCSys sys; sys.init(m0, c, 1, 1, T, 0);
            sys.ti_mode = true; sys.lambda = 1.0 - lx[g]; // lam=0 -> k_rot full, lam=1 -> free
            sys.set_reference({{0,0,0}}, {q0}, 0.0, k_rot, {1}, false);
            sys.rebuild_sites();
            for (int s=0; s<1000; s++) sys.sweep(rng, 0.2, 0.2, 0.8, 0.8, false, 0, 0, false, 0, 0.3);
            int nb=20, bs=500;
            std::vector<double> ub(nb);
            for (int b=0; b<nb; b++) {
                double acc=0;
                for (int s=0; s<bs; s++) {
                    sys.sweep(rng, 0.2, 0.2, 0.8, 0.8, false, 0, 0, false, 0, 0.3);
                    acc += k_rot * (1.0 - octupole_dot(octupole_components(sys.q[0]), oct0));
                }
                ub[b] = acc / bs;
            }
            double um, use; stats(ub, um, use);
            dF_ti += lw[g] * um;
            var_ti += (lw[g]*use)*(lw[g]*use);
        }
        double se_ti = std::sqrt(var_ti);
        printf("  Direct SO(3) MC(200k): dF = %.4f K, <U(1)> = %.4f K\n", dF_exact, E_exact);
        printf("  PIMC-TI (P=1, GL-8):   dF = %.4f +/- %.4f K (diff = %+.4f K)\n", dF_ti, se_ti, dF_ti - dF_exact);
        if (std::fabs(dF_ti - dF_exact) > 4.0*se_ti + 0.05) fails++;
    }

    printf("\n=== TEST 5: Coupled N=8 harmonic crystal (separate TI implementation vs normal modes) ===\n");
    {
        // Independent check of the mode normalization, not a test of the production moves.
        int N = 8, P = 4; double T = 20.0; double kE = 150.0, k_nn = 40.0;
        // Build exact eigenvalue spectrum of N-site 1D ring (each coord x,y,z independent, same ring Laplacian!)
        double F_exact_cm = 0.0;
        double hbar_fac = std::sqrt(2.0 * HBAR2_2K_U_A2 / M_CH4);
        for (int q=1; q<N; q++) { // q=0 is the fixed CM mode (excluded!)
            double keff = k_nn * 4.0 * std::sin(PI * q / N) * std::sin(PI * q / N);
            double F1d, E1d; einstein_ho_exact_1d(T, keff, M_CH4, P, F1d, E1d);
            F_exact_cm += 3.0 * F1d;
        }
        // Restore the free CM of mass N*M in volume V/N in both evaluations.
        double Lambda2 = 2.0 * PI * HBAR2_OVER_M_K / T;
        double V = 400.0;
        double F_exact_phys = F_exact_cm + 1.5*T*std::log(Lambda2 / N) - T*std::log(V / N);

        // Integrate between pinned Einstein modes and the harmonic ring.
        auto U_ring = [&](const std::vector<Vec3>& r, int k) {
            double u = 0.0;
            for (int i=0; i<N; i++) {
                int j = (i + 1) % N;
                Vec3 d = r[k*N+j] - r[k*N+i];
                u += 0.5 * k_nn * d.norm2();
            }
            return u;
        };
        std::vector<double> lx, lw; gauss_legendre_01(10, lx, lw);
        double beta = 1.0 / T, tau = beta / P;
        double ktr = P * T / (2.0 * HBAR2_OVER_M_K);
        double ti_int = 0.0, ti_var = 0.0;
        std::vector<Vec3> r0(N, {0,0,0});
        for (int g=0; g<10; g++) {
            double lam = lx[g];
            std::vector<Vec3> r(N*P, {0,0,0});
            std::uniform_real_distribution<double> U(0,1);
            auto eval_k = [&](int k) {
                double u1 = U_ring(r, k);
                double u0 = 0.0;
                for (int i=0; i<N; i++) u0 += 0.5*kE*r[k*N+i].norm2();
                return lam*u1 + (1-lam)*u0;
            };
            auto sp_i = [&](int i, int k) {
                if (P==1) return 0.0;
                int km=(k+P-1)%P, kp=(k+1)%P;
                return -ktr*((r[k*N+i]-r[km*N+i]).norm2() + (r[kp*N+i]-r[k*N+i]).norm2());
            };
            auto step_mc = [&]() {
                for (int s=0; s<N*P; s++) {
                    int i = (int)(U(rng)*N), j = (int)(U(rng)*(N-1)); if (j>=i) j++;
                    int k = (int)(U(rng)*P);
                    Vec3 dr{(2*U(rng)-1)*0.4, (2*U(rng)-1)*0.4, (2*U(rng)-1)*0.4};
                    double old = sp_i(i,k)+sp_i(j,k) - tau*eval_k(k);
                    r[k*N+i]+=dr; r[k*N+j]-=dr;
                    double nw = sp_i(i,k)+sp_i(j,k) - tau*eval_k(k);
                    if (nw < old && U(rng) >= std::exp(nw-old)) { r[k*N+i]-=dr; r[k*N+j]+=dr; }
                }
            };
            for (int s=0; s<800; s++) step_mc();
            int nb=30, bs=200;
            std::vector<double> dv(nb);
            for (int b=0; b<nb; b++) {
                double acc=0;
                for (int s=0; s<bs; s++) {
                    step_mc();
                    double u1=0, u0=0;
                    for (int k=0; k<P; k++) {
                        u1 += U_ring(r, k);
                        for (int i=0; i<N; i++) u0 += 0.5*kE*r[k*N+i].norm2();
                    }
                    acc += (u1 - u0) / P;
                }
                dv[b] = acc / bs;
            }
            double m, se; stats(dv, m, se);
            ti_int += lw[g] * m;
            ti_var += (lw[g]*se)*(lw[g]*se);
        }
        double F1dE, E1dE; einstein_ho_exact_1d(T, kE, M_CH4, P, F1dE, E1dE);
        // Exact all-slice-CM-pinned correction (valid for ALL P >= 1, ALL N >= 1!):
        // F_phys = 3*(N-1)*F1dE + TI_int + 1.5*T*ln(Lambda^2/N) - T*ln(V/N)
        double F_ti_phys = 3.0 * (N - 1) * F1dE + ti_int + 1.5*T*std::log(Lambda2 / N) - T*std::log(V / N);
        double se_ti = std::sqrt(ti_var);
        printf("  Exact F_phys/N = %.4f K\n", F_exact_phys / N);
        printf("  TI    F_phys/N = %.4f +/- %.4f K (diff = %+.4f K, z=%.2f)\n",
               F_ti_phys/N, se_ti/N, (F_ti_phys-F_exact_phys)/N, std::fabs(F_ti_phys-F_exact_phys)/se_ti);
        if (std::fabs(F_ti_phys - F_exact_phys) > 4.0*se_ti) fails++;
        (void)hbar_fac;
    }

    printf("\n=== TEST 6: Force finite-difference & LJ cutoff tail convergence ===\n");
    {
        Model m = Model::opls_aa(0.06, 10.5);
        std::array<Vec3,5> s1, s2;
        Quat q1 = rand_quat(rng), q2 = rand_quat(rng);
        make_sites(q1, s1); make_sites(q2, s2);
        Vec3 rij{3.2, -1.7, 2.1};
        Vec3 f1, t1;
        double e0 = m.pair_energy_force(rij, s1, s2, f1, t1);
        double h = 1e-6;
        Vec3 fd;
        double* p[3] = {&rij.x, &rij.y, &rij.z};
        double* fp[3] = {&fd.x, &fd.y, &fd.z};
        for (int a=0;a<3;a++) {
            double orig = *p[a];
            *p[a] = orig + h; double ep = m.pair_energy(rij, s1, s2);
            *p[a] = orig - h; double em = m.pair_energy(rij, s1, s2);
            *p[a] = orig;
            // F_on_i = -dU/dr_i = +dU/d(r_j - r_i) = +dU/d(rij)!
            *fp[a] = (ep - em) / (2.0 * h);
        }
        double ferr = (f1 - fd).norm() / fd.norm();
        printf("  Force vs central-FD rel error = %.3e (e0=%.4f K)\n", ferr, e0);
        if (ferr > 1e-6) fails++;

        // Cutoff convergence on FCC (Z=4, a=5.82 A)
        printf("  Cutoff convergence (FCC a=5.82 A, aligned ferro, OPLS-AA qH=0.06):\n");
        double e_ref = 0.0;
        for (double rc : {8.0, 10.5, 12.0, 15.0, 20.0}) {
            Model mr = Model::opls_aa(0.06, rc);
            Cell c; c.a={5.82,0,0}; c.b={0,5.82,0}; c.c={0,0,5.82}; c.update();
            PIMCSys sys; sys.init(mr, c, 4, 1, 30.0, 0);
            double b[4][3]={{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
            for (int i=0;i<4;i++) sys.r[i]={b[i][0]*5.82, b[i][1]*5.82, b[i][2]*5.82};
            sys.rebuild_sites();
            double e = sys.total_U_ch4() / 4.0;
            if (rc == 20.0) e_ref = e;
            printf("    rc=%4.1f A: E/N = %.4f K  (tail=%.2f K, n_shifts=%zu)\n",
                   rc, e, mr.tail_total(4, c.V)/4.0, sys.img_shifts.size());
        }
        // Compare the four-molecule cell with a 256-molecule supercell.
        Model ms = Model::opls_aa(0.143, 10.5);
        Cell c4; c4.a={5.82,0,0}; c4.b={0,5.82,0}; c4.c={0,0,5.82}; c4.update();
        PIMCSys s4; s4.init(ms, c4, 4, 1, 30.0, 0);
        double b[4][3]={{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
        for (int i=0;i<4;i++) s4.r[i]={b[i][0]*5.82, b[i][1]*5.82, b[i][2]*5.82};
        s4.rebuild_sites();
        double e4 = s4.total_U_ch4() / 4.0;

        Cell c32; c32.a={4*5.82,0,0}; c32.b={0,4*5.82,0}; c32.c={0,0,4*5.82}; c32.update();
        PIMCSys s32; s32.init(ms, c32, 256, 1, 30.0, 0);
        int idx=0;
        for(int x=0;x<4;x++) for(int y=0;y<4;y++) for(int z=0;z<4;z++) for(int k=0;k<4;k++)
            s32.r[idx++] = {(x+b[k][0])*5.82, (y+b[k][1])*5.82, (z+b[k][2])*5.82};
        s32.rebuild_sites();
        double e32 = s32.total_U_ch4() / 256.0;
        printf("  Cell-size invariance: Z=4 (image-sum, use_mi=%d) E/N=%.10f vs Z=256 (min-img, use_mi=%d) E/N=%.10f  diff=%.3e\n",
               (int)s4.use_min_image, e4, (int)s32.use_min_image, e32, std::fabs(e4-e32));
        if (std::fabs(e4 - e32) > 1e-8) fails++;

        // Compare the Verlet list with brute force for N=32.
        Cell c32s; c32s.a={2*5.82,0,0}; c32s.b={0,2*5.82,0}; c32s.c={0,0,2*5.82}; c32s.update();
        PIMCSys sv; sv.init(ms, c32s, 32, 2, 30.0, 0);
        int ii=0;
        for(int x=0;x<2;x++) for(int y=0;y<2;y++) for(int z=0;z<2;z++) for(int k=0;k<4;k++) {
            Vec3 p{(x+b[k][0])*5.82, (y+b[k][1])*5.82, (z+b[k][2])*5.82};
            Quat qq = rand_quat(rng);
            sv.r[ii] = p; sv.r[32+ii] = p + Vec3{0.12,-0.08,0.05};
            sv.q[ii] = qq; sv.q[32+ii] = qmul(rand_small_rot(rng, 0.2), qq);
            ii++;
        }
        sv.rebuild_sites();
        double e_bf = sv.total_U_ch4();
        double m0_bf = sv.mol_slice_energy(3, 1);
        double p03_bf = sv.pair_slice_energy(0, 3, 1);
        sv.build_nlist();
        double e_nl = sv.total_U_ch4();
        double m0_nl = sv.mol_slice_energy(3, 1);
        double p03_nl = sv.pair_slice_energy(0, 3, 1);
        printf("  Verlet-nlist vs brute-force (N=32, P=2): |dU|=%.3e  |dmol|=%.3e  |dpair|=%.3e  (avg nbrs=%.1f vs N*shifts=%zu)\n",
               std::fabs(e_bf-e_nl), std::fabs(m0_bf-m0_nl), std::fabs(p03_bf-p03_nl),
               (double)sv.nlist[0].size(), 32*sv.img_shifts.size());
        if (std::fabs(e_bf-e_nl)>1e-9 || std::fabs(m0_bf-m0_nl)>1e-9 || std::fabs(p03_bf-p03_nl)>1e-9) fails++;

        // Verify pressure estimator P_inst vs exact central finite difference -d(U_ch4)/dV (at T=0 kinetic omitted)!
        double u_dummy, kp, kv, kr, P_est;
        sv.use_nlist = false;
        sv.energies(u_dummy, kp, kv, kr, P_est);
        double P_vir_only = P_est - (32.0 / sv.cell.V) * sv.T;
        double dv = 1e-4; // fractional d(ln V)
        double sc_p = std::exp(dv/3.0), sc_m = std::exp(-dv/3.0);
        auto eval_at_scale = [&](double sc) {
            PIMCSys st = sv;
            std::vector<Vec3> cent(32); for (int i=0;i<32;i++) cent[i] = sv.centroid(i);
            st.cell.a = sv.cell.a*sc; st.cell.b = sv.cell.b*sc; st.cell.c = sv.cell.c*sc; st.update_images();
            for (int i=0;i<32;i++) { Vec3 sh = cent[i]*(sc-1.0); for (int k=0;k<2;k++) st.r[k*32+i] += sh; }
            return st.total_U_ch4();
        };
        double P_fd = -(eval_at_scale(sc_p) - eval_at_scale(sc_m)) / (2.0 * dv * sv.cell.V);
        printf("  Pressure virial vs -dU/dV (K/A^3): P_est=%.6f  P_fd=%.6f  diff=%.3e\n",
               P_vir_only, P_fd, std::fabs(P_vir_only - P_fd));
        if (std::fabs(P_vir_only - P_fd) > 1e-3) fails++;
        (void)e_ref;
    }

    printf("\n=== TEST 7: Skew cell, moving neighbors, and all-slice CM constraint ===\n");
    {
        Cell h;
        h.a={5.83,0,0}; h.b={.25,5.79,0}; h.c={-.4,.55,5.92}; h.update();
        double inv_err=0;
        for(int m=-1;m<5;++m) {
            Cell h1=PIMCSys::deformed(h,m,.042);
            Cell h2=PIMCSys::deformed(h1,m,-.042);
            inv_err=std::max({inv_err,(h2.a-h.a).norm(),(h2.b-h.b).norm(),(h2.c-h.c).norm()});
            if(m>=0 && std::abs(h1.V-h.V)>1e-10) ++fails;
        }
        std::vector<Vec3> pos={{},(h.b+h.c)*.5,(h.a+h.c)*.5,(h.a+h.b)*.5};
        std::vector<Quat> ori={{1,0,0,0},{.8,0,.6,0},{.5,.5,.5,.5},{.6,0,0,.8}};
        Model m=Model::opls_aa(.060,10.5);
        PIMCSys sys; sys.init(m,h,4,8,50,0);
        for(int a=0;a<sys.N*sys.P;++a) {
            sys.r[a]=pos[a%4]; sys.q[a]=ori[a%4];
        }
        sys.rebuild_sites();
        double initial=sys.total_U_ch4()/4;
        printf("  Skew reference U/N including tail = %.14f K\n",initial);
        for(int k=0;k<sys.P;++k) sys.r[4*k]+=h.a*3-h.b*2+h.c;
        double wrap=std::abs(sys.total_U_ch4()/4-initial);
        for(int k=0;k<sys.P;++k) sys.r[4*k]=pos[0];
        sys.ti_mode=true; sys.lambda=.75;
        sys.set_reference(pos,ori,700,0,{0,0,0,0},true);
        double cm_err=0,cache_err=0;
        auto check_cache=[&](){
            double u1=sys.total_U_ch4();
            sys.use_nlist=false;
            double u2=sys.total_U_ch4();
            sys.use_nlist=true;
            if(!std::isfinite(u1+u2)) ++fails;
            cache_err=std::max(cache_err,std::abs(u1-u2));
        };
        for(int s=0;s<70;++s) {
            sys.sweep(rng,.05,.15,.6,.9);
            check_cache();
            for(int k=0;k<sys.P;++k) {
                Vec3 drift{};
                for(int i=0;i<4;++i) drift+=sys.r[4*k+i]-pos[i];
                cm_err=std::max(cm_err,drift.norm()/4);
            }
        }
        sys.ti_mode=false; sys.cm_pin=false;
        for(int s=0;s<80;++s) {
            sys.sweep(rng,.05,.15,.6,.9,true,0,.015,true,.045);
            check_cache();
        }
        printf("  Max discrepancies: strain inverse %.3e A, wrap %.3e K/molecule, cache %.3e K, CM %.3e A\n",
               inv_err,wrap,cache_err,cm_err);
        if(!std::isfinite(initial) || inv_err>1e-10 || wrap>1e-8 || cache_err>1e-8 || cm_err>1e-10 ||
           !sys.n_strain_acc || !sys.n_vol_acc || !sys.n_stg_acc || !sys.n_cm_acc) ++fails;
    }

    printf("\nTOTAL FAILS = %d\n", fails);
    return fails ? 1 : 0;
}
