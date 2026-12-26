#include "ch4_pimc.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <stdexcept>
#include <cctype>

using namespace ch4;

static void block_stats(const std::vector<double>& v, double& mean, double& se, double& tau_int) {
    int n = (int)v.size();
    if (n == 0) { mean=se=tau_int=0; return; }
    mean = 0.0; for (double x : v) mean += x; mean /= n;
    if (n < 2) { se = 0; tau_int = 1; return; }
    double var = 0.0; for (double x : v) var += (x - mean)*(x - mean);
    var /= (n - 1.0);
    se = std::sqrt(var / n);
    // Estimate lag-1..M autocorrelation time tau_int (Sokal window)
    if (var <= 1e-20) { tau_int = 1.0; return; }
    double sum_rho = 0.0;
    int maxlag = std::min(n / 4, 15);
    for (int lag=1; lag<=maxlag; lag++) {
        double c = 0.0;
        for (int i=0; i<n-lag; i++) c += (v[i] - mean)*(v[i+lag] - mean);
        c /= ((n - lag) * var);
        if (c <= 0.0) break;
        sum_rho += c;
    }
    tau_int = 1.0 + 2.0 * sum_rho;
}

// Prototype starting arrangements. Labels refer to initial conditions only.
void build_proto(const std::string& proto, double vpm, int rep, Cell& cell,
                 std::vector<Vec3>& pos, std::vector<Quat>& q, std::vector<int>& is_ord, std::mt19937_64& rng) {
    pos.clear(); q.clear(); is_ord.clear();
    if (proto == "fm3m" || proto == "fcc_ferro" || proto == "pa3" || proto == "fm3c") {
        // fcc cubic cell of side a = cbrt(4*vpm)
        double a = std::cbrt(4.0 * vpm);
        int nx = (proto == "fm3c") ? 2 * rep : rep; // fm3c requires multiple of 2!
        cell.a = {nx*a, 0, 0}; cell.b = {0, nx*a, 0}; cell.c = {0, 0, nx*a}; cell.update();
        double b[4][3] = {{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
        double c45 = std::cos(PI/8), s45 = std::sin(PI/8);
        Quat pa0{std::cos(PI/6), std::sin(PI/6)/std::sqrt(3), std::sin(PI/6)/std::sqrt(3), std::sin(PI/6)/std::sqrt(3)};
        Quat pa_q[4] = {pa0, qmul({0,1,0,0}, pa0), qmul({0,0,1,0}, pa0), qmul({0,0,0,1}, pa0)};
        for (int x=0; x<nx; x++) for (int y=0; y<nx; y++) for (int z=0; z<nx; z++) {
            for (int k=0; k<4; k++) {
                Vec3 p{(x+b[k][0])*a, (y+b[k][1])*a, (z+b[k][2])*a};
                pos.push_back(p);
                if (proto == "fm3m") {
                    q.push_back(rand_quat(rng));
                    is_ord.push_back(0);
                } else if (proto == "fcc_ferro") {
                    q.push_back({1,0,0,0});
                    is_ord.push_back(1);
                } else if (proto == "pa3") {
                    q.push_back(pa_q[k]);
                    is_ord.push_back(1);
                } else { // fm3c
                    int ix=(int)std::round(2*p.x/a), iy=(int)std::round(2*p.y/a), iz=(int)std::round(2*p.z/a);
                    if (ix%2==0 && iy%2==0 && iz%2==0) {
                        q.push_back(rand_quat(rng));
                        is_ord.push_back(0);
                    } else {
                        int par = ((ix+iy+iz)/2) % 2;
                        int s = (par == 0) ? 1 : -1;
                        if (iz%2==0) q.push_back({c45, 0, 0, s*s45});
                        else if (iy%2==0) q.push_back({c45, 0, s*s45, 0});
                        else q.push_back({c45, s*s45, 0, 0});
                        is_ord.push_back(1);
                    }
                }
            }
        }
    } else if (proto == "hcp" || proto == "hcp_ord") {
        double ca = std::sqrt(8.0/3.0);
        double a = std::cbrt(2.0 * vpm / std::sqrt(2.0));
        double c = ca * a;
        // Orthorhombic supercell of HCP (4 mol per cell: a, sqrt(3)*a, c) -> easy tiling & clean min_image!
        int nx = rep, ny = std::max(1, (int)std::round(rep / std::sqrt(3.0))), nz = std::max(1, (int)std::round(rep / ca));
        if (rep == 2) { nx=3; ny=2; nz=2; } // 4*12 = 48 mol, heights ~ 12.2, 14.1, 13.3 A!
        if (rep == 3) { nx=4; ny=2; nz=3; } // 4*24 = 96 mol
        if (rep == 4) { nx=6; ny=3; nz=4; } // 4*72 = 288 mol
        double ly = std::sqrt(3.0) * a;
        cell.a = {nx*a, 0, 0}; cell.b = {0, ny*ly, 0}; cell.c = {0, 0, nz*c}; cell.update();
        double basis[4][3] = {
            {0.0, 0.0, 0.0},
            {0.5, 0.5, 0.0},
            {0.5, 1.0/6.0, 0.5},
            {0.0, 2.0/3.0, 0.5}
        };
        for (int x=0; x<nx; x++) for (int y=0; y<ny; y++) for (int z=0; z<nz; z++) {
            for (int k=0; k<4; k++) {
                pos.push_back({(x+basis[k][0])*a, (y+basis[k][1])*ly, (z+basis[k][2])*c});
                q.push_back((proto == "hcp") ? rand_quat(rng) : Quat{1,0,0,0});
                is_ord.push_back((proto == "hcp") ? 0 : 1);
            }
        }
    } else if (proto == "bcc" || proto == "bcc_ord") {
        double a = std::cbrt(2.0 * vpm);
        int n = (rep == 2) ? 3 : rep; // 3^3*2 = 54 mol (L~14 A)
        cell.a = {n*a, 0, 0}; cell.b = {0, n*a, 0}; cell.c = {0, 0, n*a}; cell.update();
        for (int x=0; x<n; x++) for (int y=0; y<n; y++) for (int z=0; z<n; z++) {
            pos.push_back({x*a, y*a, z*a});
            q.push_back((proto == "bcc") ? rand_quat(rng) : Quat{1,0,0,0});
            is_ord.push_back((proto == "bcc") ? 0 : 1);
            pos.push_back({(x+0.5)*a, (y+0.5)*a, (z+0.5)*a});
            q.push_back((proto == "bcc") ? rand_quat(rng) : Quat{1,0,0,0});
            is_ord.push_back((proto == "bcc") ? 0 : 1);
        }
    } else if (proto == "sc") {
        double a = std::cbrt(vpm);
        int n = (rep == 2) ? 3 : rep; // 3^3 = 27 mol
        cell.a = {n*a, 0, 0}; cell.b = {0, n*a, 0}; cell.c = {0, 0, n*a}; cell.update();
        for (int x=0; x<n; x++) for (int y=0; y<n; y++) for (int z=0; z<n; z++) {
            pos.push_back({x*a, y*a, z*a});
            q.push_back(rand_quat(rng));
            is_ord.push_back(0);
        }
    } else {
        fprintf(stderr, "Unknown proto: %s\n", proto.c_str());
        exit(1);
    }
}

// Minimal JSON loader for a single candidate entry from global_csp output (by candidate id or rank index)
bool load_csp_candidate(const std::string& path, int rank_idx, int target_min_N, double target_min_h,
                        Cell& out_cell, std::vector<Vec3>& out_pos, std::vector<Quat>& out_q,
                        std::vector<int>& out_ord, double& out_Lmean, int& out_Z, int& out_id) {
    std::ifstream ifs(path);
    if (!ifs) { fprintf(stderr, "Cannot open %s\n", path.c_str()); return false; }
    std::string line;
    int cur = -1;
    std::string chosen;
    while (std::getline(ifs, line)) {
        if (line.find("\"id\":") != std::string::npos) {
            cur++;
            if (cur == rank_idx) { chosen = line; break; }
        }
    }
    if (chosen.empty()) { fprintf(stderr, "Rank %d not found in %s\n", rank_idx, path.c_str()); return false; }
    auto get_num = [&](const std::string& key) -> double {
        size_t p = chosen.find("\"" + key + "\":");
        if (p == std::string::npos) return 0.0;
        p += key.size() + 3;
        return std::atof(chosen.c_str() + p);
    };
    auto parse_floats = [&](const std::string& key) -> std::vector<double> {
        size_t p = chosen.find("\"" + key + "\":");
        if (p == std::string::npos) return {};
        p = chosen.find('[', p);
        std::vector<double> vals;
        int depth = 0;
        size_t i = p;
        while (i < chosen.size()) {
            char ch = chosen[i];
            if (ch == '[') { depth++; i++; }
            else if (ch == ']') { depth--; i++; if (depth == 0) break; }
            else if (std::isdigit(ch) || ch == '-' || ch == '+') {
                char* endp = nullptr;
                double v = std::strtod(chosen.c_str() + i, &endp);
                vals.push_back(v);
                i = (size_t)(endp - chosen.c_str());
            } else i++;
        }
        return vals;
    };
    out_id = (int)get_num("id");
    out_Z = (int)get_num("Z");
    out_Lmean = get_num("L_mean");
    auto cv = parse_floats("cell");
    auto pv = parse_floats("cent");
    auto qv = parse_floats("rep_q");
    auto lv = parse_floats("L_mol");
    if (out_Z<1 || cv.size()!=9 || pv.size()!=3u*out_Z || qv.size()!=4u*out_Z || lv.size()!=size_t(out_Z)) {
        fprintf(stderr,"Invalid data in candidate %d\n",rank_idx); return false;
    }
    Cell base;
    base.a = {cv[0], cv[1], cv[2]};
    base.b = {cv[3], cv[4], cv[5]};
    base.c = {cv[6], cv[7], cv[8]};
    base.update();
    double ha, hb, hc; base.heights(ha, hb, hc);
    int nx = std::max(1, (int)std::ceil(target_min_h / ha));
    int ny = std::max(1, (int)std::ceil(target_min_h / hb));
    int nz = std::max(1, (int)std::ceil(target_min_h / hc));
    while (nx * ny * nz * out_Z < target_min_N) {
        if (nx*ha <= ny*hb && nx*ha <= nz*hc) nx++;
        else if (ny*hb <= nz*hc) ny++;
        else nz++;
    }
    out_cell.a = base.a * nx; out_cell.b = base.b * ny; out_cell.c = base.c * nz; out_cell.update();
    out_pos.clear(); out_q.clear(); out_ord.clear();
    for (int ix=0; ix<nx; ix++) for (int iy=0; iy<ny; iy++) for (int iz=0; iz<nz; iz++) {
        Vec3 sh = base.frac_to_cart({(double)ix, (double)iy, (double)iz});
        for (int j=0; j<out_Z; j++) {
            out_pos.push_back(Vec3{pv[3*j], pv[3*j+1], pv[3*j+2]} + sh);
            Quat qq{qv[4*j], qv[4*j+1], qv[4*j+2], qv[4*j+3]}; qq.normalize();
            out_q.push_back(qq);
            out_ord.push_back((lv[j] > 0.35) ? 1 : 0);
        }
    }
    return true;
}

// Estimate single-molecule orientational tether free energy F_rot(k_rot) - F_rot(0)
// via independent N=1, GL-12 PIMC-TI (with exact rotational kinetic propagator!)
double single_mol_rot_teth_dF(double T, int P, int spin_mode, double k_rot, double& se_out, std::mt19937_64& rng) {
    if (k_rot <= 0.0) { se_out = 0.0; return 0.0; }
    Model m0 = Model::opls_aa(0.0, 10.0);
    m0.eps[0][0]=m0.eps[0][1]=m0.eps[1][0]=m0.eps[1][1]=0.0; m0.init();
    Cell c; c.a={20,0,0}; c.b={0,20,0}; c.c={0,0,20}; c.update();
    Quat q0{1,0,0,0};
    auto oct0 = octupole_components(q0);
    std::vector<double> lx, lw; gauss_legendre_01(12, lx, lw);
    double dF = 0.0, var = 0.0;
    for (int g=0; g<12; g++) {
        // U(lam) = lam * k_rot * u_rot^T -> dF = int_0^1 <k_rot * u_rot^T> dlam
        PIMCSys sys; sys.init(m0, c, 1, P, T, spin_mode);
        sys.ti_mode = true; sys.lambda = 1.0 - lx[g];
        sys.set_reference({{0,0,0}}, {q0}, 0.0, k_rot, {1}, false);
        sys.rebuild_sites();
        double ang_b = (P>1) ? std::min(0.8, 1.5/std::sqrt((double)P)) : 0.0;
        double ang_w = 0.8;
        for (int s=0; s<800; s++) sys.sweep(rng, 0.0, 0.0, ang_b, ang_w, false, 0,0,false,0, 0.35);
        int nb = 20, bs = 250;
        std::vector<double> vb(nb);
        for (int b=0; b<nb; b++) {
            double acc = 0.0;
            for (int s=0; s<bs; s++) {
                sys.sweep(rng, 0.0, 0.0, ang_b, ang_w, false, 0,0,false,0, 0.35);
                double u = 0.0;
                for (int k=0; k<P; k++) u += k_rot * (1.0 - octupole_dot(octupole_components(sys.q[k]), oct0));
                acc += u / P;
            }
            vb[b] = acc / bs;
        }
        double mn, se, tau; block_stats(vb, mn, se, tau);
        dF += lw[g] * mn;
        var += (lw[g] * se) * (lw[g] * se);
    }
    se_out = std::sqrt(var);
    return dF;
}

// Matrix rows in the files are the three direct vectors. Each production
// block carries the mean matrix and the mean fractional centroids after
// removing just the translation of the system as a whole.
struct CellBlock {
    Vec3 a{},b{},c{};
    std::vector<Vec3> frac;
    explicit CellBlock(int n):frac(n) {}
    void add(const PIMCSys& sys, const std::vector<Vec3>& start, double weight) {
        a+=sys.cell.a*weight; b+=sys.cell.b*weight; c+=sys.cell.c*weight;
        // r is unwrapped. Cell proposals act on centroids in fractional
        // coordinates without wrapping, preserving site labels.
        Vec3 drift{};
        std::vector<Vec3> f(sys.N);
        for(int i=0;i<sys.N;++i) {
            f[i]=sys.cell.cart_to_frac(sys.centroid(i));
            drift+=f[i]-start[i];
        }
        drift=drift*(1./sys.N);
        for(int i=0;i<sys.N;++i) frac[i]+=(f[i]-drift)*weight;
    }
};
static void vec_json(FILE *f,Vec3 v) { fprintf(f,"[%.14g,%.14g,%.14g]",v.x,v.y,v.z); }
static void vecs_json(FILE *f,const std::vector<Vec3>& v) {
    fprintf(f,"[");
    for(size_t i=0;i<v.size();++i) { if(i) fprintf(f,","); vec_json(f,v[i]); }
    fprintf(f,"]");
}
template<class V> static void array_json(FILE *f,const V& v) {
    fprintf(f,"[");
    for(size_t i=0;i<v.size();++i) fprintf(f,"%s%.15g",i?",":"",double(v[i]));
    fprintf(f,"]");
}

int main(int argc, char** argv) {
    // --strain 1 samples shape. It defaults on for saved search candidates.
    std::string proto = "fm3m", json_path = "", hist_out = "", json_out = "";
    int json_rank = 0;
    double qH = 0.06, rc = 10.5, T = 30.0, P_GPa = 0.0;
    double vpm_init = 45.0, kE = -1.0, k_rot = 0.0, dstr=0.045;
    int P = 8, rep = 2, spin_mode = 0, n_lam = 12;
    int npt_eq = 200, npt_prod = 350, ti_eq = 220, ti_blocks = 24, ti_bs = 40;
    int fix_vol = 0, all_rot_teth = 0, do_npt_strain = -1;
    int seed = 2026;
    std::string mode = "full"; // full | npt | ti

    for (int i=1; i<argc; i++) {
        std::string a = argv[i];
        auto next = [&]() {
            if(i+1>=argc) { fprintf(stderr,"Missing value for %s\n",a.c_str()); exit(2); }
            return argv[++i];
        };
        if (a=="--proto") proto = next();
        else if (a=="--json") json_path = next();
        else if (a=="--rank") json_rank = std::atoi(next());
        else if (a=="--qH") qH = std::atof(next());
        else if (a=="--rc") rc = std::atof(next());
        else if (a=="--T") T = std::atof(next());
        else if (a=="--PGPa") P_GPa = std::atof(next());
        else if (a=="--P") P = std::atoi(next());
        else if (a=="--rep") rep = std::atoi(next());
        else if (a=="--spin") spin_mode = std::atoi(next());
        else if (a=="--vpm") vpm_init = std::atof(next());
        else if (a=="--kE") kE = std::atof(next());
        else if (a=="--krot") k_rot = std::atof(next());
        else if (a=="--allteth") all_rot_teth = std::atoi(next());
        else if (a=="--nlam") n_lam = std::atoi(next());
        else if (a=="--npt_eq") npt_eq = std::atoi(next());
        else if (a=="--npt_prod") npt_prod = std::atoi(next());
        else if (a=="--ti_eq") ti_eq = std::atoi(next());
        else if (a=="--ti_blocks") ti_blocks = std::atoi(next());
        else if (a=="--ti_bs") ti_bs = std::atoi(next());
        else if (a=="--fix_vol") fix_vol = std::atoi(next());
        else if (a=="--dstr") dstr = std::atof(next());
        else if (a=="--strain") do_npt_strain = std::atoi(next());
        else if (a=="--seed") seed = std::atoi(next());
        else if (a=="--mode") mode = next();
        else if (a=="--hist") hist_out = next();
        else if (a=="--out") json_out = next();
        else { fprintf(stderr,"Unknown argument %s\n",a.c_str()); return 2; }
    }
    if (do_npt_strain<0) do_npt_strain=!json_path.empty();
    if (T<=0 || P<1 || rep<1 || rc<=0 || n_lam<2 || ti_blocks<2 || ti_bs<1 ||
        ti_eq<0 || npt_eq<0 || npt_prod<1 || spin_mode<0 || spin_mode>2 ||
        (do_npt_strain && dstr<=0) || (mode!="full" && mode!="npt")) {
        fprintf(stderr,"Invalid parameters (mode must be full or npt)\n"); return 2;
    }

    std::mt19937_64 rng((uint64_t)seed);
    Model mod = Model::opls_aa(qH, rc);
    double P_ext = P_GPa * GPA_TO_K_A3;

    Cell cell; std::vector<Vec3> pos; std::vector<Quat> q_init; std::vector<int> is_ord;
    std::string label = proto;
    if (!json_path.empty()) {
        double lm=0; int Z=0, cid=0;
        if (!load_csp_candidate(json_path, json_rank, 32, 10.6, cell, pos, q_init, is_ord, lm, Z, cid)) return 1;
        char buf[128]; snprintf(buf, sizeof(buf), "csp_rank%d_id%d_Z%d", json_rank, cid, Z);
        label = buf;
        vpm_init = cell.V / pos.size();
    } else {
        build_proto(proto, vpm_init, rep, cell, pos, q_init, is_ord, rng);
    }
    if(do_npt_strain && (cell.a.y!=0 || cell.a.z!=0 || cell.b.z!=0 ||
        cell.a.x<=0 || cell.b.y<=0 || cell.c.z<=0)) {
        fprintf(stderr,"Strain requires upper triangular direct columns with positive diagonal\n");
        return 2;
    }
    int N = (int)pos.size();
    if (all_rot_teth) std::fill(is_ord.begin(), is_ord.end(), 1);

    // Set the 1D classical displacement scale to about 0.27 A at 50 K.
    if (kE <= 0.0) {
        kE = std::max(180.0, 14.0 * T); // at T=10 -> 180, T=30 -> 420, T=50 -> 700
    }

    printf("=== FREE_ENERGY %s | N=%d P=%d T=%.2f K P_ext=%.3f GPa qH=%.3f rc=%.2f spin=%d kE=%.1f krot=%.1f ===\n",
           label.c_str(), N, P, T, P_GPa, qH, rc, spin_mode, kE, k_rot);
    fflush(stdout);

    // ---------------------------------------------------------------
    // STEP A: NPT-PIMC equilibration & extended-distribution sampling
    // ---------------------------------------------------------------
    PIMCSys npt; npt.init(mod, cell, N, P, T, spin_mode);
    for (int i=0; i<N; i++) for (int k=0; k<P; k++) {
        npt.r[k*N+i] = pos[i];
        npt.q[k*N+i] = q_init[i];
    }
    npt.rebuild_sites();

    double step_tr = (P>1) ? std::min(0.16, 0.22*std::sqrt(15.0/T)/std::sqrt((double)P)) : 0.0;
    double step_cm = std::min(0.22, 0.08 + 0.004*T);
    double ang_b = (P>1) ? std::min(0.9, 1.1/std::sqrt((double)P) * std::sqrt(T/15.0)) : 0.0;
    double ang_w = std::min(1.0, 0.25 + 0.015*T);
    double dlnV = 0.015 * std::sqrt(32.0 / N);

    for (int s=0; s<npt_eq; s++) {
        npt.sweep(rng, step_tr, step_cm, ang_b, ang_w, !fix_vol, P_ext, dlnV, do_npt_strain != 0, dstr, 0.25);
    }

    int nb_npt = std::min(20,npt_prod);
    while(npt_prod%nb_npt) --nb_npt;
    int bs_npt = npt_prod / nb_npt;
    std::vector<Vec3> start_frac;
    for(auto v:pos) start_frac.push_back(cell.cart_to_frac(v));
    std::vector<CellBlock> cells(nb_npt,CellBlock(N));
    std::array<long,5> eq_att=npt.shape_att,eq_acc=npt.shape_acc;
    auto eq_start=npt.cell;
    std::vector<double> vb_V(nb_npt), vb_U(nb_npt), vb_Ktr(nb_npt), vb_Kpr(nb_npt), vb_Krot(nb_npt), vb_P(nb_npt), vb_sig(nb_npt);
    std::vector<std::array<double,10>> avg_oct(N);
    for (int i=0; i<N; i++) avg_oct[i] = {};
    // Accumulate orientational overlap P(c) histogram (40 bins on [-1, 1]) separately for ord (is_ord==1) and free (is_ord==0)
    static constexpr int NHIST = 40;
    std::vector<double> hist_all(NHIST, 0.0), hist_ord(NHIST, 0.0), hist_free(NHIST, 0.0);
    std::vector<std::array<double,10>> oct_ref(N);
    for (int i=0; i<N; i++) oct_ref[i] = octupole_components(q_init[i]);
    // Also H-atom spherical density on (cos_theta, phi): 18 x 36
    static constexpr int NCT = 18, NPH = 36;
    std::vector<double> hmap_all(NCT*NPH, 0.0), hmap_free(NCT*NPH, 0.0), hmap_ord(NCT*NPH, 0.0);
    double sum_wlink = 0.0, sum_rgyr_rot = 0.0, n_rgyr = 0.0;
    double sum_msd_tr = 0.0;
    int n_hist = 0, n_ord_cnt = 0, n_free_cnt = 0;

    for (int b=0; b<nb_npt; b++) {
        double sV=0, sU=0, sKv=0, sKp=0, sKr=0, sPr=0, sSig=0;
        int ne=0;
        for (int s=0; s<bs_npt; s++) {
            npt.sweep(rng, step_tr, step_cm, ang_b, ang_w, !fix_vol, P_ext, dlnV, do_npt_strain != 0, dstr, 0.25);
            cells[b].add(npt,start_frac,1./bs_npt);
            sV += npt.cell.V / N;
            if (s % 4 == 0) {
                double u, kp, kv, kr, pr;
                npt.energies(u, kp, kv, kr, pr);
                sU += u; sKv += kv; sKp += kp; sKr += kr; sPr += pr; ne++;
            }
            for (int i=0; i<N; i++) {
                Vec3 cm = npt.centroid(i);
                double msd_i = 0.0;
                for (int k=0; k<P; k++) {
                    double dr2 = (npt.r[k*N+i] - cm).norm2();
                    sSig += dr2;
                    msd_i += dr2;
                    if (P > 1) sum_wlink += q_angle(npt.q[k*N+i], npt.q[((k+1)%P)*N+i]);
                    auto ot = octupole_components(npt.q[k*N+i]);
                    for (int m=0; m<10; m++) avg_oct[i][m] += ot[m];
                    if (s % 5 == 0) {
                        double c = octupole_dot(ot, oct_ref[i]);
                        int bi = std::clamp((int)((c + 1.0) * 0.5 * NHIST), 0, NHIST - 1);
                        hist_all[bi] += 1.0;
                        if (is_ord[i]) hist_ord[bi] += 1.0; else hist_free[bi] += 1.0;
                        // H atom directions (4 H sites)
                        for (int h=1; h<=4; h++) {
                            Vec3 hv = npt.sites[k*N+i][h] * (1.0 / R_CH);
                            int ic = std::clamp((int)((hv.z + 1.0) * 0.5 * NCT), 0, NCT - 1);
                            double ph = std::atan2(hv.y, hv.x); if (ph < 0) ph += 2*PI;
                            int ip = std::clamp((int)(ph / (2*PI) * NPH), 0, NPH - 1);
                            hmap_all[ic*NPH+ip] += 1.0;
                            if (is_ord[i]) hmap_ord[ic*NPH+ip] += 1.0; else hmap_free[ic*NPH+ip] += 1.0;
                        }
                        if (P > 1 && k > 0) sum_rgyr_rot += q_angle(npt.q[k*N+i], npt.q[i]);
                        n_rgyr += 1.0;
                    }
                }
                sum_msd_tr += msd_i / P;
            }
            n_hist++;
        }
        vb_V[b] = sV / bs_npt;
        vb_U[b] = sU / ne; vb_Ktr[b] = sKv / ne; vb_Kpr[b] = sKp / ne;
        vb_Krot[b] = sKr / ne; vb_P[b] = sPr / (ne * GPA_TO_K_A3);
        vb_sig[b] = std::sqrt(sSig / (bs_npt * N * P));
    }

    double Vm, Vse, Vt, Um, Use, Ut, Kvm, Kvse, Kvt, Kpm, Kpse, Kpt, Krm, Krse, Krt, Prm, Prse, Prt, Sigm, Sigse, Sigt;
    block_stats(vb_V, Vm, Vse, Vt);
    block_stats(vb_U, Um, Use, Ut);
    block_stats(vb_Ktr, Kvm, Kvse, Kvt);
    block_stats(vb_Kpr, Kpm, Kpse, Kpt);
    block_stats(vb_Krot, Krm, Krse, Krt);
    block_stats(vb_P, Prm, Prse, Prt);
    block_stats(vb_sig, Sigm, Sigse, Sigt);

    double L_mean=0, L_min=1e9, L_max=-1, L_ord=0, L_free=0; int nfree_obs=0;
    for (int i=0; i<N; i++) {
        for (int m=0; m<10; m++) avg_oct[i][m] /= (n_hist * P);
        double li = octupole_L(avg_oct[i]);
        L_mean += li;
        if (li < L_min) L_min = li;
        if (li > L_max) L_max = li;
        if (li < 0.25) nfree_obs++;
        if (is_ord[i]) { L_ord += li; n_ord_cnt++; }
        else { L_free += li; n_free_cnt++; }
    }
    L_mean /= N;
    double w_link = (P > 1) ? sum_wlink / (n_hist * N * P) : 0.0;
    double rgyr_rot = (P > 1 && n_rgyr > 0) ? sum_rgyr_rot / ((P-1.0)/P * n_rgyr) : 0.0;
    double a_eff = std::cbrt(4.0 * Vm);
    double E_tot_pm = Um + Kvm + Krm;
    double H_pm = E_tot_pm + P_ext * Vm;

    printf("  NPT: V/N=%.3f+/-%.3f A^3 (a_fcc=%.3f A)  P_inst=%.4f+/-%.4f GPa\n", Vm, Vse, a_eff, Prm, Prse);
    printf("       U=%.2f+/-%.2f K  K_tr(vir)=%.2f+/-%.2f (prim=%.2f+/-%.2f)  K_rot=%.2f+/-%.2f  E=%.2f  H=%.2f K\n",
           Um, Use, Kvm, Kvse, Kpm, Kpse, Krm, Krse, E_tot_pm, H_pm);
    printf("       <L>=%.3f [%.3f,%.3f] f_free=%.2f", L_mean, L_min, L_max, (double)nfree_obs/N);
    if (n_ord_cnt>0 && n_free_cnt>0) printf("  L_ord=%.3f L_free=%.3f", L_ord/n_ord_cnt, L_free/n_free_cnt);
    printf("  sig_tr=%.3f A  w_link=%.3f rad  rot_spread=%.3f rad\n", Sigm, w_link, rgyr_rot);
    printf("       acc: tr=%.1f%% cm=%.1f%% stg=%.1f%% rot=%.1f%% rcm=%.1f%% grot=%.1f%% rstg=%.1f%% vol=%.1f%%\n",
           100.0*npt.n_tr_acc/std::max(1L,npt.n_tr_att), 100.0*npt.n_cm_acc/std::max(1L,npt.n_cm_att),
           100.0*npt.n_stg_acc/std::max(1L,npt.n_stg_att), 100.0*npt.n_rot_acc/std::max(1L,npt.n_rot_att),
           100.0*npt.n_rcm_acc/std::max(1L,npt.n_rcm_att), 100.0*npt.n_grot_acc/std::max(1L,npt.n_grot_att),
           100.0*npt.n_rstg_acc/std::max(1L,npt.n_rstg_att), 100.0*npt.n_vol_acc/std::max(1L,npt.n_vol_att));
    fflush(stdout);

    if (!hist_out.empty()) {
        FILE* hf = fopen(hist_out.c_str(), "w");
        if(!hf) { perror(hist_out.c_str()); return 2; }
        fprintf(hf, "# bin c_center P_all P_ord P_free\n");
        double sa=0, so=0, sf=0;
        for (int i=0;i<NHIST;i++){ sa+=hist_all[i]; so+=hist_ord[i]; sf+=hist_free[i]; }
        for (int i=0;i<NHIST;i++) {
            double cc = -1.0 + (i + 0.5) * (2.0 / NHIST);
            fprintf(hf, "%2d %7.4f %9.6f %9.6f %9.6f\n", i, cc,
                    sa>0?hist_all[i]/sa:0, so>0?hist_ord[i]/so:0, sf>0?hist_free[i]/sf:0);
        }
        fclose(hf);
    }

    // STEP B: TI at the measured full cell and measured site centers.
    // The tiny common rescaling enforces det H = <V> instead of det <H>.
    // Never project a strained cell onto a prototype or back onto its input.
    Cell eq_cell;
    std::vector<Vec3> mean_frac(N), r_ref(N);
    for(const auto& h:cells) {
        eq_cell.a+=h.a*(1./nb_npt);
        eq_cell.b+=h.b*(1./nb_npt);
        eq_cell.c+=h.c*(1./nb_npt);
        for(int i=0;i<N;++i) mean_frac[i]+=h.frac[i]*(1./nb_npt);
    }
    eq_cell.update();
    double sc=std::cbrt(N*Vm/eq_cell.V);
    eq_cell.a=eq_cell.a*sc; eq_cell.b=eq_cell.b*sc; eq_cell.c=eq_cell.c*sc;
    eq_cell.update();
    for(int i=0;i<N;++i) r_ref[i]=eq_cell.frac_to_cart(mean_frac[i]);
    printf("  Cell: det/N=%.6f  shape accepts=%ld/%ld  mean-cell correction=%.8f\n",
           eq_cell.V/N,npt.n_strain_acc,npt.n_strain_att,sc);
    fflush(stdout);

    auto write_cell=[&](FILE* fp,const Cell& used,const std::vector<Vec3>& used_ref) {
        fprintf(fp,"  \"strain\": %d, \"dstr\": %.10g, \"fix_vol\": %d, \"npt_eq\": %d, \"npt_prod\": %d, \"ti_eq\": %d,\n",
                do_npt_strain,dstr,fix_vol,npt_eq,npt_prod,ti_eq);
        fprintf(fp,"  \"input_cell\": "); vecs_json(fp,{cell.a,cell.b,cell.c});
        fprintf(fp,",\n  \"input_centers\": "); vecs_json(fp,pos);
        fprintf(fp,",\n  \"after_eq\": "); vecs_json(fp,{eq_start.a,eq_start.b,eq_start.c});
        fprintf(fp,",\n  \"prod_shape_att\": ");
        auto att=npt.shape_att,acc=npt.shape_acc;
        for(int d=0;d<5;++d) {att[d]-=eq_att[d]; acc[d]-=eq_acc[d];}
        array_json(fp,att);
        fprintf(fp,", \"prod_shape_acc\": "); array_json(fp,acc);
        fprintf(fp,",\n  \"cell_blocks\": [");
        for(int b=0;b<nb_npt;++b) {
            const auto& h=cells[b];
            fprintf(fp,"%s\n    {\"V_pm\":%.14g,\"U_pm\":%.14g,\"cell\":",b?",":"",vb_V[b],vb_U[b]);
            vecs_json(fp,{h.a,h.b,h.c});
            fprintf(fp,",\"frac\":"); vecs_json(fp,h.frac); fprintf(fp,"}");
        }
        fprintf(fp,"\n  ],\n  \"ti_cell\": "); vecs_json(fp,{used.a,used.b,used.c});
        fprintf(fp,",\n  \"ti_centers\": "); vecs_json(fp,used_ref);
        fprintf(fp,",\n  \"hist_all_counts\": "); array_json(fp,hist_all);
        fprintf(fp,",\n  \"L_sites\": [");
        for(int i=0;i<N;++i) fprintf(fp,"%s%.12g",i?",":"",octupole_L(avg_oct[i]));
        fprintf(fp,"]");
    };
    // Save the measured geometry before TI and a recoverable block record
    // during TI. A successful run removes the intermediate file.
    std::string partial=json_out+".partial";
    if(!json_out.empty()) {
            FILE* fp=fopen((mode=="npt"?json_out:partial).c_str(),"w");
            if(!fp) { perror(json_out.c_str()); return 2; }
            fprintf(fp,"{\n  \"mode\":\"npt\", \"label\":\"%s\", \"N\":%d, \"P\":%d, \"T\":%.10g, \"V_pm\":%.14g, \"L_mean\":%.10g,\n",
                    label.c_str(),N,P,T,Vm,L_mean);
            fprintf(fp,"  \"U_pm\":%.12g, \"seed\":%d, \"rc\":%.8g, \"qH\":%.8g, \"P_GPa\":%.8g, \"spin_mode\":%d,\n",
                    Um,seed,rc,qH,P_GPa,spin_mode);
            write_cell(fp,eq_cell,r_ref);
            fprintf(fp,"\n}\n"); fclose(fp);
    }
    if(mode=="npt") return 0;
    std::vector<int> rteth(N, 0);
    int n_teth = 0;
    if (k_rot > 0.0) {
        for (int i=0; i<N; i++) { rteth[i] = is_ord[i]; n_teth += rteth[i]; }
    }

    // Reference free energy with the center of mass pinned on every slice.
    // Since pair moves (i+=dr, j-=dr) pin sum_i r_{i,k} = N*cm0 for every slice k=0..P-1,
    // use the free CM contribution in the single-solid convention:
    //   F_phys/N = 3*((N-1)/N)*F_HO^(1D)(kE, P) + F_rot_ref + TI_int_per_molecule
    //              + (3T/(2N))*ln(Lambda^2/N) - (T/N)*ln(V/N)
    // The separate N=8 harmonic test checks the mode counting.
    double F1d, E1d; einstein_ho_exact_1d(T, kE, M_CH4, P, F1d, E1d);
    double F_E_3d = 3.0 * F1d;
    double F_rot_free, E_rot_free, Cv_rf, Z_rf;
    RotPropagator::free_rotor_exact(T, B_CH4, spin_mode, F_rot_free, E_rot_free, Cv_rf, Z_rf);
    double dF_rot_teth = 0.0, se_rot_teth = 0.0;
    if (n_teth > 0) {
        dF_rot_teth = single_mol_rot_teth_dF(T, P, spin_mode, k_rot, se_rot_teth, rng);
        printf("  Ref rot tether (k_rot=%.1f K, %d/%d sites): dF_rot_teth = %.4f +/- %.4f K\n",
               k_rot, n_teth, N, dF_rot_teth, se_rot_teth);
    }
    double F_ref_pm = F_E_3d + F_rot_free + ((double)n_teth / N) * dF_rot_teth;
    double beta = 1.0 / T;
    double Lambda2 = 2.0 * PI * HBAR2_OVER_M_K / T;
    double F_cm_corr_pm = -(3.0 / N) * F1d + (1.5 * T / N) * std::log(Lambda2 / N) - (T / N) * std::log(eq_cell.V / N);

    // Initialize n_lam power-law warped Gauss-Legendre nodes: lambda(u) = u^pow_lam, dlam = pow_lam * u^(pow_lam-1) du
    // Warping clusters nodes smoothly near lambda=0 where free-rotor H-H clashes create steep slope & high variance!
    int pow_lam = (k_rot > 0.0) ? 1 : 3;
    std::vector<double> ux, uw, lx(n_lam), lw(n_lam);
    gauss_legendre_01(n_lam, ux, uw);
    for (int g=0; g<n_lam; g++) {
        double u = ux[g];
        lx[g] = std::pow(u, pow_lam);
        lw[g] = uw[g] * pow_lam * std::pow(u, pow_lam - 1);
    }
    std::vector<PIMCSys> reps(n_lam);
    for (int g=0; g<n_lam; g++) {
        reps[g].init(mod, eq_cell, N, P, T, spin_mode);
        reps[g].ti_mode = true;
        reps[g].lambda = lx[g];
        reps[g].set_reference(r_ref, q_init, kE, k_rot, rteth, true);
        for (int i=0; i<N; i++) {
            Quat qi = (n_teth>0 && rteth[i]) ? q_init[i] :
                      (g<n_lam/2 ? rand_quat(rng) : npt.q[i]);
            for (int k=0; k<P; k++) {
                reps[g].r[k*N+i]=r_ref[i];
                reps[g].q[k*N+i]=qi;
            }
        }
        reps[g].rebuild_sites();
    }

    // Track <dU/dlam> = <U_CH4 - U_ref> per node per block
    std::vector<std::vector<double>> blk_dU(n_lam, std::vector<double>(ti_blocks, 0.0));
    std::vector<long> pt_att(n_lam - 1, 0), pt_acc(n_lam - 1, 0);
    std::uniform_real_distribution<double> U(0, 1);

    std::vector<double> cache_dU(n_lam, 0.0);
    auto do_replica_exch = [&](int step) {
        int parity = step & 1;
        for (int g=parity; g+1<n_lam; g+=2) {
            double dUa = cache_dU[g];
            double dUb = cache_dU[g+1];
            // d(beta E) = beta*(lam_a - lam_b)*(dUb - dUa)
            double dlog = -beta * (lx[g] - lx[g+1]) * (dUb - dUa);
            pt_att[g]++;
            if (dlog >= 0.0 || U(rng) < std::exp(dlog)) {
                std::swap(reps[g].r, reps[g+1].r);
                std::swap(reps[g].q, reps[g+1].q);
                std::swap(reps[g].sites, reps[g+1].sites);
                std::swap(reps[g].nlist, reps[g+1].nlist);
                std::swap(reps[g].edges, reps[g+1].edges);
                std::swap(reps[g].nlist_ref_r, reps[g+1].nlist_ref_r);
                std::swap(reps[g].use_nlist, reps[g+1].use_nlist);
                std::swap(cache_dU[g], cache_dU[g+1]);
                pt_acc[g]++;
            }
        }
    };

    double ti_step_tr = (P>1) ? std::min(0.14, 0.22*std::sqrt(15.0/T)/std::sqrt((double)P)) : 0.0;
    double ti_step_cm = std::min(0.18, 0.08 + 0.003*T);
    double ti_ang_b = (P>1) ? std::min(0.9, 1.1/std::sqrt((double)P)*std::sqrt(T/15.0)) : 0.0;
    double ti_ang_w = std::min(1.0, 0.30 + 0.015*T);

    for (int s=0; s<ti_eq; s++) {
        for (int g=0; g<n_lam; g++) reps[g].sweep(rng, ti_step_tr, ti_step_cm, ti_ang_b, ti_ang_w, false, 0,0,false,0, 0.25);
        if (s % 4 == 0) {
            for (int g=0; g<n_lam; g++) cache_dU[g] = reps[g].total_U_ch4() - reps[g].total_U_ref();
            do_replica_exch(s / 4);
        }
    }

    auto write_result = [&](int completed) {
        bool final=(completed==ti_blocks);
        double ti_int = 0.0, ti_var = 0.0;
        double max_tau = 1.0;
        if(final) printf("  TI nodes (GL-%d, replica-exchange):\n", n_lam);
        for (int g=0; g<n_lam; g++) {
            double mn, se, tau; block_stats(std::vector<double>(blk_dU[g].begin(),blk_dU[g].begin()+completed), mn, se, tau);
            ti_int += lw[g] * mn;
            ti_var += (lw[g] * se) * (lw[g] * se);
            if (tau > max_tau) max_tau = tau;
            double pta = (g+1<n_lam) ? 100.0*pt_acc[g]/std::max(1L,pt_att[g]) : -1.0;
            if(final) printf("    g=%2d lam=%.4f w=%.4f <dU>/N=%9.2f +/- %5.2f K  tau=%.2f%s\n",
                   g, lx[g], lw[g], mn, se, tau, (pta>=0)?(std::string("  PT=")+std::to_string((int)pta)+"%").c_str():"");
        }
        double se_ti = std::sqrt(ti_var + ((double)n_teth/N)*((double)n_teth/N)*se_rot_teth*se_rot_teth);
        double F_pm = F_ref_pm + ti_int + F_cm_corr_pm;
        double G_pm = F_pm + P_ext * Vm;
        if(final) printf("  SUMMARY %s: F_ref=%.2f  TI_int=%.2f+/-%.2f  CM_corr=%.2f  => F/N = %.3f +/- %.3f K  G/N = %.3f +/- %.3f K  (max_tau=%.2f)\n",
               label.c_str(), F_ref_pm, ti_int, se_ti, F_cm_corr_pm, F_pm, se_ti, G_pm, se_ti, max_tau);
        fflush(stdout);

        if (!json_out.empty()) {
            std::string tmp_output=json_out+".tmp";
            FILE* fp = fopen(tmp_output.c_str(), "w");
            if(!fp) { perror(json_out.c_str()); return 2; }
            fprintf(fp, "{\n");
            write_cell(fp,reps[0].cell,reps[0].ref);
            fprintf(fp,",\n  \"lambda\": "); array_json(fp,lx);
            fprintf(fp,",\n  \"weight\": "); array_json(fp,lw);
            fprintf(fp,",\n  \"dU_blocks\": [");
            for(int g=0;g<n_lam;++g) {
                fprintf(fp,"%s\n    ",g?",":""); array_json(fp,std::vector<double>(blk_dU[g].begin(),blk_dU[g].begin()+completed));
            }
            fprintf(fp,"\n  ],\n  \"swap_attempts\": "); array_json(fp,pt_att);
            fprintf(fp,", \"swap_accepts\": "); array_json(fp,pt_acc);
            fprintf(fp,",\n  \"F1d\": %.14g, \"Frot\": %.14g, \"tether_dF\": %.14g, \"tether_se\": %.14g,\n",F1d,F_rot_free,dF_rot_teth,se_rot_teth);
            fprintf(fp, "  \"label\": \"%s\", \"N\": %d, \"P\": %d, \"T\": %.4f, \"P_GPa\": %.4f, \"qH\": %.4f, \"rc\": %.3f, \"spin_mode\": %d,\n",
                    label.c_str(), N, P, T, P_GPa, qH, rc, spin_mode);
            fprintf(fp, "  \"kE\": %.2f, \"k_rot\": %.2f, \"n_teth\": %d, \"n_lam\": %d, \"ti_blocks\": %d, \"ti_bs\": %d, \"seed\": %d,\n",
                    kE, k_rot, n_teth, n_lam, completed, ti_bs, seed);
            fprintf(fp, "  \"V_pm\": %.13g, \"V_se\": %.4f, \"a_eff\": %.4f, \"P_inst_GPa\": %.5f, \"P_inst_se\": %.5f,\n",
                    Vm, Vse, a_eff, Prm, Prse);
            fprintf(fp, "  \"U_pm\": %.4f, \"U_se\": %.4f, \"K_tr_vir\": %.4f, \"K_tr_prim\": %.4f, \"K_rot\": %.4f, \"E_pm\": %.4f, \"H_pm\": %.4f,\n",
                    Um, Use, Kvm, Kpm, Krm, E_tot_pm, H_pm);
            fprintf(fp, "  \"L_mean\": %.4f, \"L_min\": %.4f, \"L_max\": %.4f, \"f_free\": %.4f, \"sig_tr\": %.4f, \"w_link\": %.4f, \"rot_spread\": %.4f,\n",
                    L_mean, L_min, L_max, (double)nfree_obs/N, Sigm, w_link, rgyr_rot);
            fprintf(fp, "  \"F_ref\": %.13g, \"TI_int\": %.13g, \"CM_corr\": %.13g, \"F_pm\": %.13g, \"F_se\": %.4f, \"G_pm\": %.4f, \"max_tau\": %.3f\n",
                    F_ref_pm, ti_int, F_cm_corr_pm, F_pm, se_ti, G_pm, max_tau);
            fprintf(fp, "}\n");
            if(fclose(fp) || std::rename(tmp_output.c_str(), (final?json_out:partial).c_str())) {
                perror("writing TI record"); return 2;
            }
            if(final) std::remove(partial.c_str());
        }
        return 0;
    };

    for (int b=0; b<ti_blocks; b++) {
        std::vector<double> acc(n_lam, 0.0);
        int n_samp = 0;
        for (int s=0; s<ti_bs; s++) {
            for (int g=0; g<n_lam; g++) {
                reps[g].sweep(rng, ti_step_tr, ti_step_cm, ti_ang_b, ti_ang_w, false, 0,0,false,0, 0.25);
            }
            if (s % 2 == 0) {
                for (int g=0; g<n_lam; g++) {
                    cache_dU[g] = reps[g].total_U_ch4() - reps[g].total_U_ref();
                    acc[g] += cache_dU[g] / N;
                }
                n_samp++;
                if (s % 4 == 0) do_replica_exch((b*ti_bs + s) / 4);
            }
        }
        for (int g=0; g<n_lam; g++) blk_dU[g][b] = acc[g] / n_samp;
        if ((b+1)%4==0 || b+1==ti_blocks) {
            if (write_result(b+1)) return 2;
            printf("  TI blocks completed: %d/%d\n",b+1,ti_blocks); fflush(stdout);
        }
    }

    return 0;
}
