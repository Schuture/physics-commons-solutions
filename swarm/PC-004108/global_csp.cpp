#include "ch4_pimc.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>

using namespace ch4;

// Generate a completely random, symmetry-agnostic triclinic cell with Z molecules
// (No crystal prototype seeding. Reject C-C separations below 2.9 A.)
bool make_random_candidate(std::mt19937_64& rng, int Z, double vpm_lo, double vpm_hi,
                           Cell& cell, std::vector<Vec3>& pos, std::vector<Quat>& q) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double vpm = vpm_lo + U(rng) * (vpm_hi - vpm_lo);
    double Vtarget = Z * vpm;

    // Random side length ratios and interaxial angles (general triclinic)
    double la = 0.75 + 0.65 * U(rng);
    double lb = 0.75 + 0.65 * U(rng);
    double lc = 0.75 + 0.65 * U(rng);
    double alpha = (60.0 + 60.0 * U(rng)) * PI / 180.0;
    double beta  = (60.0 + 60.0 * U(rng)) * PI / 180.0;
    double gamma = (60.0 + 60.0 * U(rng)) * PI / 180.0;
    double ca = std::cos(alpha), cb = std::cos(beta), cg = std::cos(gamma);
    double disc = 1.0 - ca*ca - cb*cb - cg*cg + 2.0*ca*cb*cg;
    if (disc < 0.25) return false; // avoid overly flat cell

    cell.a = {la, 0.0, 0.0};
    cell.b = {lb*cg, lb*std::sin(gamma), 0.0};
    double cx = lc*cb;
    double cy = lc*(ca - cb*cg)/std::sin(gamma);
    double cz2 = lc*lc - cx*cx - cy*cy;
    if (cz2 <= 0.1*lc*lc) return false;
    cell.c = {cx, cy, std::sqrt(cz2)};
    cell.update();
    double sc = std::cbrt(Vtarget / cell.V);
    cell.a = cell.a * sc; cell.b = cell.b * sc; cell.c = cell.c * sc;
    cell.update();

    pos.assign(Z, {0,0,0});
    // Place Z molecules randomly with minimum distance 2.9 A across all periodic images
    int na, nb, nc; cell.image_bounds(3.0, na, nb, nc);
    // A small box can also clash with a copy of the same molecule.
    if (cell.min_height()<1.6) return false;
    for (Vec3 sh:cell.shifts(2.9))
        if (sh.norm2()>0 && sh.norm2()<2.9*2.9) return false;
    for (int i=0; i<Z; i++) {
        bool placed = false;
        for (int tries=0; tries<400; tries++) {
            Vec3 s{U(rng), U(rng), U(rng)};
            Vec3 cand = cell.frac_to_cart(s);
            bool ok = true;
            for (int j=0; j<i && ok; j++) {
                Vec3 base = cell.min_image(cand - pos[j]);
                for (int ia=-na; ia<=na && ok; ia++)
                for (int ib=-nb; ib<=nb && ok; ib++)
                for (int ic=-nc; ic<=nc && ok; ic++) {
                    Vec3 d = base + cell.frac_to_cart({(double)ia, (double)ib, (double)ic});
                    if (d.norm2() < 2.9*2.9) ok = false;
                }
            }
            if (ok) { pos[i] = cand; placed = true; break; }
        }
        if (!placed) return false;
    }
    q.resize(Z);
    for (int i=0; i<Z; i++) q[i] = rand_quat(rng);
    return true;
}

// Compute translational centroid mean force & apply gentle steepest-descent centroid move
// (Uses path-integral mean force <F_i>_PI averaged over the extended nuclear ring-polymer cloud!)
void quantum_mean_force_relax_step(PIMCSys& sys, double eta) {
    sys.use_nlist = false; // moving centroids invalidates the cached edge energies
    int N = sys.N, P = sys.P;
    double rc2 = sys.model.rc * sys.model.rc;
    std::vector<Vec3> Fmean(N, {0,0,0});
    for (int k=0; k<P; k++) {
        int off = k * N;
        if (sys.use_min_image) {
            for (int i=0; i<N; i++) for (int j=i+1; j<N; j++) {
                Vec3 rij = sys.cell.min_image(sys.r[off+j] - sys.r[off+i]);
                if (rij.norm2() < rc2) {
                    Vec3 fi, ti;
                    sys.model.pair_energy_force(rij, sys.sites[off+i], sys.sites[off+j], fi, ti);
                    Fmean[i] += fi; Fmean[j] -= fi;
                }
            }
        } else {
            for (int i=0; i<N; i++) for (int j=i+1; j<N; j++) {
                Vec3 base = sys.cell.min_image(sys.r[off+j] - sys.r[off+i]);
                for (const Vec3& sh : sys.img_shifts) {
                    Vec3 rij = base + sh;
                    if (rij.norm2() < rc2) {
                        Vec3 fi, ti;
                        sys.model.pair_energy_force(rij, sys.sites[off+i], sys.sites[off+j], fi, ti);
                        Fmean[i] += fi; Fmean[j] -= fi;
                    }
                }
            }
        }
    }
    double max_step = 0.08;
    std::vector<Vec3> old_r = sys.r;
    double u_old = sys.total_U_ch4();
    for (int i=0; i<N; i++) {
        Vec3 f = Fmean[i] * (1.0 / P);
        Vec3 dr = f * eta;
        double dn = dr.norm();
        if (dn > max_step) dr = dr * (max_step / dn);
        for (int k=0; k<P; k++) sys.r[k*N+i] += dr;
    }
    double u_new = sys.total_U_ch4();
    if (!(u_new < u_old)) sys.r = old_r; // safeguard
}

struct CandResult {
    int id, Z, P;
    double H_pm, U_pm, Ktr_pm, Krot_pm, V_pm;
    double L_mean, L_min, L_max, frac_free, sig_tr;
    Cell cell;
    std::vector<Vec3> cent;
    std::vector<Quat> rep_q;
    std::vector<double> L_mol;
    bool mutated = false;
};

CandResult run_candidate(int id, int Z, int P, double T, double P_ext_GPa, const Model& mod,
                         const Cell& init_cell, const std::vector<Vec3>& init_pos, const std::vector<Quat>& init_q,
                         std::mt19937_64& rng, bool static_quench, bool mutated=false) {
    double P_ext = P_ext_GPa * GPA_TO_K_A3;
    PIMCSys sys;
    // Anneal from a hotter starting temperature.
    double T_start = static_quench ? 120.0 : std::max(140.0, 2.5 * T);
    double T_end = static_quench ? 0.5 : T;
    sys.init(mod, init_cell, Z, P, T_start, 0);
    for (int i=0; i<Z; i++) {
        for (int k=0; k<P; k++) {
            sys.r[k*Z+i] = init_pos[i];
            sys.q[k*Z+i] = init_q[i];
        }
    }
    sys.rebuild_sites();

    // Gentle pre-relaxation of steric clashes using mean force (crucial for random packings!)
    for (int step=0; step<40; step++) quantum_mean_force_relax_step(sys, 1e-4);

    // Phase 1: Annealed NPT quantum ring-polymer search with FULL triclinic cell strain moves!
    int n_stages = 8;
    int sweeps_per = (Z <= 4) ? 55 : 35;
    if (P > 1) sweeps_per = (Z <= 4) ? 35 : 22;
    for (int st=0; st<n_stages; st++) {
        double frac = (double)st / (n_stages - 1);
        double Ts = T_start * std::pow(T_end / T_start, frac);
        sys.T = Ts; sys.beta = 1.0 / Ts; sys.tau = sys.beta / P;
        sys.k_tr_spring = P * Ts / (2.0 * HBAR2_OVER_M_K);
        if (P > 1) sys.rprop.init(sys.tau, B_CH4, 0);
        double step_tr = 0.04 + 0.08 * std::sqrt(20.0 / std::max(Ts, 5.0)) / std::sqrt((double)P);
        double step_cm = 0.10 + 0.18 * (1.0 - 0.6 * frac);
        double ang_b = (P > 1) ? std::min(0.9, 0.35 + 0.4 * (1.0 - frac)) : 0.0;
        double ang_w = 0.35 + 0.8 * (1.0 - frac);
        double dlnV = 0.025 + 0.03 * (1.0 - frac);
        double dstr = 0.04 + 0.06 * (1.0 - frac);
        for (int s=0; s<sweeps_per; s++) {
            sys.sweep(rng, step_tr, step_cm, ang_b, ang_w, true, P_ext, dlnV, true, dstr,
                      static_quench ? 0.25 : 0.30);
            if (!static_quench && s % 8 == 0 && st >= 4) {
                quantum_mean_force_relax_step(sys, 2e-5);
            }
        }
    }

    // Phase 2: Equilibrate & sample extended quantum distribution at target (P_ext, T)
    sys.T = T_end; sys.beta = 1.0 / T_end; sys.tau = sys.beta / P;
    sys.k_tr_spring = P * T_end / (2.0 * HBAR2_OVER_M_K);
    if (P > 1) sys.rprop.init(sys.tau, B_CH4, 0);
    double step_tr = (P>1) ? std::min(0.14, 0.22*std::sqrt(15.0/std::max(T_end,5.0))/std::sqrt((double)P)) : 0.0;
    double step_cm = static_quench ? 0.04 : std::min(0.20, 0.08 + 0.003*T_end);
    double ang_b = (P>1) ? std::min(0.85, 1.0/std::sqrt((double)P)*std::sqrt(std::max(T_end,5.0)/15.0)) : 0.0;
    double ang_w = static_quench ? 0.08 : std::min(0.95, 0.25 + 0.015*T_end);
    int eq_s = (Z <= 4) ? 60 : 40;
    int pr_s = (Z <= 4) ? 100 : 70;
    if (P > 1) { eq_s = (Z <= 4) ? 45 : 30; pr_s = (Z <= 4) ? 80 : 55; }
    for (int s=0; s<eq_s; s++) {
        sys.sweep(rng, step_tr, step_cm, ang_b, ang_w, true, P_ext, 0.015, true, 0.025, static_quench ? 0.05 : 0.25);
    }

    double sumU=0, sumV=0, sumKtr=0, sumKrot=0, sumSig=0;
    int nE=0;
    std::vector<std::array<double,10>> avg_oct(Z);
    for (int i=0; i<Z; i++) avg_oct[i] = {};
    // Accumulate time-averaged cell matrix & unwrapped fractional centroids!
    Vec3 avg_a{0,0,0}, avg_b{0,0,0}, avg_c{0,0,0};
    std::vector<Vec3> frac0(Z), avg_frac(Z, {0,0,0}), prev_frac(Z);
    for (int i=0; i<Z; i++) {
        frac0[i] = sys.cell.cart_to_frac(sys.centroid(i));
        prev_frac[i] = frac0[i];
    }
    for (int s=0; s<pr_s; s++) {
        sys.sweep(rng, step_tr, step_cm, ang_b, ang_w, true, P_ext, 0.012, true, 0.018, static_quench ? 0.05 : 0.25);
        sumV += sys.cell.V / Z;
        avg_a += sys.cell.a; avg_b += sys.cell.b; avg_c += sys.cell.c;
        if (s % 4 == 0) {
            double u, kp, kv, kr, pr;
            sys.energies(u, kp, kv, kr, pr);
            sumU += u; sumKtr += kv; sumKrot += kr; nE++;
        }
        for (int i=0; i<Z; i++) {
            Vec3 cm = sys.centroid(i);
            Vec3 fr = sys.cell.cart_to_frac(cm);
            // Continuous unwrap relative to previous step
            Vec3 df = fr - prev_frac[i];
            df.x -= std::round(df.x); df.y -= std::round(df.y); df.z -= std::round(df.z);
            prev_frac[i] += df;
            avg_frac[i] += prev_frac[i];
            for (int k=0; k<P; k++) {
                sumSig += (sys.r[k*Z+i] - cm).norm2();
                auto ot = octupole_components(sys.q[k*Z+i]);
                for (int m=0; m<10; m++) avg_oct[i][m] += ot[m];
            }
        }
    }

    CandResult res;
    res.id = id; res.Z = Z; res.P = P; res.mutated = mutated;
    res.U_pm = sumU / nE;
    res.Ktr_pm = static_quench ? 0.0 : (sumKtr / nE);
    res.Krot_pm = static_quench ? 0.0 : (sumKrot / nE);
    res.V_pm = sumV / pr_s;
    // This screening criterion omits entropy. TI is a separate calculation.
    res.H_pm = res.U_pm + P_ext * res.V_pm;
    res.sig_tr = std::sqrt(sumSig / (pr_s * Z * P));
    res.L_mol.resize(Z);
    double Lsum=0, Lmin=1e9, Lmax=-1; int nfree=0;
    for (int i=0; i<Z; i++) {
        for (int m=0; m<10; m++) avg_oct[i][m] /= (pr_s * P);
        double li = octupole_L(avg_oct[i]);
        res.L_mol[i] = li;
        Lsum += li;
        if (li < Lmin) Lmin = li;
        if (li > Lmax) Lmax = li;
        if (li < 0.25) nfree++;
    }
    res.L_mean = Lsum / Z; res.L_min = Lmin; res.L_max = Lmax; res.frac_free = (double)nfree / Z;
    res.cell.a = avg_a * (1.0 / pr_s);
    res.cell.b = avg_b * (1.0 / pr_s);
    res.cell.c = avg_c * (1.0 / pr_s);
    res.cell.update();
    res.cent.resize(Z); res.rep_q.resize(Z);
    for (int i=0; i<Z; i++) {
        Vec3 sf = avg_frac[i] * (1.0 / pr_s);
        res.cent[i] = res.cell.wrap(res.cell.frac_to_cart(sf));
        res.rep_q[i] = sys.q[i]; // bead 0 representative orientation
    }
    return res;
}

int main(int argc, char** argv) {
    // Args: out_json qH T P_ext_GPa P n_rand_total seed [mode: quantum|static]
    if (argc < 8) {
        fprintf(stderr, "Usage: %s out.json qH T P_GPa P n_rand_total seed [quantum|static]\n", argv[0]);
        return 1;
    }
    std::string out_path = argv[1];
    double qH = std::atof(argv[2]);
    double T = std::atof(argv[3]);
    double P_GPa = std::atof(argv[4]);
    int P = std::atoi(argv[5]);
    int n_tot = std::atoi(argv[6]);
    uint64_t seed = std::strtoull(argv[7], nullptr, 10);
    bool static_quench = (argc >= 9 && std::string(argv[8]) == "static");
    if (static_quench) P = 1;
    if(P<1 || T<=0 || n_tot<1) {
        fprintf(stderr,"P, T and search size must be positive\n"); return 2;
    }

    // Use a shorter cutoff for inexpensive screening.
    double rc_search = 8.5;
    Model mod = Model::opls_aa(qH, rc_search);
    std::mt19937_64 rng(seed);

    // Search across Z = 1, 2, 4, 8 (completely symmetry-agnostic!)
    // Z=1 can find fcc/bcc/sc; Z=2 hcp/tet; Z=4 Pa-3/P4_2/mnm/fcc; Z=8 Fm-3c(prim!)/Pbca/etc.
    std::vector<int> Zlist = {1, 2, 4, 8};
    std::vector<int> counts = {n_tot/6, n_tot/4, n_tot/3, n_tot - n_tot/6 - n_tot/4 - n_tot/3};

    double vpm_lo = (P_GPa > 0.5) ? 28.0 : 38.0;
    double vpm_hi = (P_GPa > 0.5) ? 45.0 : 62.0;

    std::vector<CandResult> results;
    int cid = 0;
    for (size_t zi=0; zi<Zlist.size(); zi++) {
        int Z = Zlist[zi];
        int cnt = std::max(2, counts[zi]);
        for (int m=0; m<cnt; m++) {
            Cell c; std::vector<Vec3> pos; std::vector<Quat> q;
            bool ok = false;
            for (int t=0; t<200 && !ok; t++) ok = make_random_candidate(rng, Z, vpm_lo, vpm_hi, c, pos, q);
            if (!ok) continue;
            auto res = run_candidate(cid++, Z, P, T, P_GPa, mod, c, pos, q, rng, static_quench, false);
            if (res.H_pm < 1e6 && std::isfinite(res.H_pm)) results.push_back(res);
        }
        printf("Finished random search Z=%d (%d candidates), total valid=%zu\n", Z, cnt, results.size());
        fflush(stdout);
    }

    // Evolutionary / Basin-Hopping mutation round: take top 6 candidates (plus top 2 of Z=8), mutate cell/centroids/orientations!
    std::sort(results.begin(), results.end(), [](const CandResult& a, const CandResult& b){ return a.H_pm < b.H_pm; });
    std::vector<CandResult> seeds;
    for (size_t i=0; i<std::min<size_t>(6, results.size()); i++) seeds.push_back(results[i]);
    int n_z8 = 0;
    for (const auto& r : results) if (r.Z == 8 && n_z8 < 2) { seeds.push_back(r); n_z8++; }

    std::uniform_real_distribution<double> U(0, 1);
    std::normal_distribution<double> G(0, 1);
    for (const auto& base : seeds) {
        for (int mu=0; mu<2; mu++) {
            Cell mc = base.cell;
            // Random cell shear/strain mutation
            auto mutv = [&](const Vec3& v) -> Vec3 {
                return {v.x*(1+0.08*G(rng)) + 0.12*G(rng)*v.y + 0.08*G(rng)*v.z,
                        v.y*(1+0.08*G(rng)) + 0.12*G(rng)*v.z,
                        v.z*(1+0.08*G(rng))};
            };
            mc.a = mutv(mc.a); mc.b = mutv(mc.b); mc.c = mutv(mc.c);
            mc.update();
            if (mc.V < 20.0*base.Z || mc.V>90.0*base.Z || mc.min_height() < 3.5) mc = base.cell;
            std::vector<Vec3> mpos(base.Z);
            std::vector<Quat> mq(base.Z);
            for (int i=0; i<base.Z; i++) {
                Vec3 s = base.cell.cart_to_frac(base.cent[i]);
                s.x += 0.06*G(rng); s.y += 0.06*G(rng); s.z += 0.06*G(rng);
                mpos[i] = mc.frac_to_cart(s);
                mq[i] = (U(rng) < 0.5) ? rand_quat(rng) : qmul(rand_small_rot(rng, 0.8), base.rep_q[i]);
                mq[i].normalize();
            }
            auto res = run_candidate(cid++, base.Z, P, T, P_GPa, mod, mc, mpos, mq, rng, static_quench, true);
            if (res.H_pm < 1e6 && std::isfinite(res.H_pm)) results.push_back(res);
        }
    }

    std::sort(results.begin(), results.end(), [](const CandResult& a, const CandResult& b){ return a.H_pm < b.H_pm; });
    printf("\nTop 12 discovered candidates (qH=%.3f, T=%.1f K, P=%.2f GPa, Trotter P=%d, %s):\n",
           qH, T, P_GPa, P, static_quench ? "STATIC" : "QUANTUM");
    for (size_t i=0; i<std::min<size_t>(12, results.size()); i++) {
        const auto& r = results[i];
        printf("  #%2zu id=%3d Z=%d%s H=%8.2f K  U=%8.2f K  Ktr=%5.2f  Krot=%5.2f  V=%5.2f A3  <L>=%.3f [%.2f,%.2f] f_free=%.2f sig=%.3f A\n",
               i+1, r.id, r.Z, r.mutated?"*":" ", r.H_pm, r.U_pm, r.Ktr_pm, r.Krot_pm, r.V_pm,
               r.L_mean, r.L_min, r.L_max, r.frac_free, r.sig_tr);
    }

    // Write JSON
    FILE* fp = fopen(out_path.c_str(), "w");
    if(!fp) {perror(out_path.c_str()); return 2;}
    fprintf(fp, "{\n  \"qH\": %.6f, \"T\": %.3f, \"P_GPa\": %.4f, \"Trotter_P\": %d, \"rc_search\": %.2f, \"mode\": \"%s\", \"seed\": %llu,\n",
            qH, T, P_GPa, P, rc_search, static_quench ? "static" : "quantum", (unsigned long long)seed);
    fprintf(fp, "  \"candidates\": [\n");
    for (size_t i=0; i<results.size(); i++) {
        const auto& r = results[i];
        fprintf(fp, "    {\"id\": %d, \"Z\": %d, \"mutated\": %s, \"H_pm\": %.4f, \"U_pm\": %.4f, \"Ktr_pm\": %.4f, \"Krot_pm\": %.4f, \"V_pm\": %.4f, \"L_mean\": %.4f, \"L_min\": %.4f, \"L_max\": %.4f, \"frac_free\": %.4f, \"sig_tr\": %.4f, ",
                r.id, r.Z, r.mutated?"true":"false", r.H_pm, r.U_pm, r.Ktr_pm, r.Krot_pm, r.V_pm,
                r.L_mean, r.L_min, r.L_max, r.frac_free, r.sig_tr);
        fprintf(fp, "\"cell\": [[%.6f,%.6f,%.6f],[%.6f,%.6f,%.6f],[%.6f,%.6f,%.6f]], ",
                r.cell.a.x, r.cell.a.y, r.cell.a.z, r.cell.b.x, r.cell.b.y, r.cell.b.z, r.cell.c.x, r.cell.c.y, r.cell.c.z);
        fprintf(fp, "\"cent\": [");
        for (int j=0; j<r.Z; j++) fprintf(fp, "%s[%.6f,%.6f,%.6f]", j?",":"", r.cent[j].x, r.cent[j].y, r.cent[j].z);
        fprintf(fp, "], \"rep_q\": [");
        for (int j=0; j<r.Z; j++) fprintf(fp, "%s[%.6f,%.6f,%.6f,%.6f]", j?",":"", r.rep_q[j].w, r.rep_q[j].x, r.rep_q[j].y, r.rep_q[j].z);
        fprintf(fp, "], \"L_mol\": [");
        for (int j=0; j<r.Z; j++) fprintf(fp, "%s%.4f", j?",":"", r.L_mol[j]);
        fprintf(fp, "]}%s\n", (i+1<results.size())?",":"");
    }
    fprintf(fp, "  ]\n}\n");
    fclose(fp);
    printf("Saved %zu candidates to %s\n", results.size(), out_path.c_str());
    return 0;
}
