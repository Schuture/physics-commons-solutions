// Minimal exact 2D diluted triangular central-force fiber network (Lees-Edwards PBCs)
// for apples-to-apples validation of our FSS analysis pipeline against literature
// (Arzash, Shivers, MacKintosh, Soft Matter 16, 6784 (2020), arXiv:2004.09582:
//  at z=3.3, f ~ 0.79, nu ~ 1.4, finite K_c > 0).
//
// Energy: E = 0.5 * sum_e (l_e - l_e0)^2 / l_e0  (mu = 1, l_e0 = 1).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

struct Vec2 {
    double x = 0.0, y = 0.0;
    Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    Vec2 operator*(double s) const { return {x * s, y * s}; }
    double dot(const Vec2& o) const { return x * o.x + y * o.y; }
    double norm2() const { return x * x + y * y; }
    double norm() const { return std::sqrt(x * x + y * y); }
};

struct Fiber2D {
    int W = 0, N = 0, NE = 0;
    double Lx = 0.0, Ly = 0.0, gamma = 0.0, gmod = 0.0;
    double l0 = 1.0;
    std::vector<Vec2> r;
    std::vector<std::array<int, 2>> edges;
    std::vector<std::array<int, 2>> esh; // sx, sy of w rel to u
    std::vector<Vec2> grad, e_vec, e_u;
    std::vector<double> e_len;
    double last_E = 0.0, last_sig = 0.0, last_born = 0.0;

    void init(int W_, double z_target, uint64_t seed) {
        W = W_; N = W * W;
        Lx = W; Ly = W * (std::sqrt(3.0) * 0.5);
        gamma = 0.0; gmod = 0.0;
        r.resize(N);
        for (int iy = 0; iy < W; ++iy) {
            for (int ix = 0; ix < W; ++ix) {
                int i = iy * W + ix;
                double x = ix + 0.5 * (iy & 1);
                double y = iy * (std::sqrt(3.0) * 0.5);
                if (x >= Lx) x -= Lx;
                r[i] = {x, y};
            }
        }
        // Build all 3N triangular lattice edges
        std::vector<std::array<int, 4>> all;
        all.reserve(3 * N);
        auto id = [&](int x, int y) {
            int sy = 0;
            if (y < 0) { y += W; sy = -1; }
            else if (y >= W) { y -= W; sy = +1; }
            int sx = 0;
            if (x < 0) { x += W; sx = -1; }
            else if (x >= W) { x -= W; sx = +1; }
            return std::array<int,3>{y * W + x, sx, sy};
        };
        for (int iy = 0; iy < W; ++iy) {
            for (int ix = 0; ix < W; ++ix) {
                int u = iy * W + ix;
                // right neighbor
                auto n1 = id(ix + 1, iy);
                all.push_back({u, n1[0], n1[1], n1[2]});
                // up-right and up-left (depends on row parity)
                if ((iy & 1) == 0) {
                    auto n2 = id(ix, iy + 1);
                    auto n3 = id(ix - 1, iy + 1);
                    all.push_back({u, n2[0], n2[1], n2[2]});
                    all.push_back({u, n3[0], n3[1], n3[2]});
                } else {
                    auto n2 = id(ix + 1, iy + 1);
                    auto n3 = id(ix, iy + 1);
                    all.push_back({u, n2[0], n2[1], n2[2]});
                    all.push_back({u, n3[0], n3[1], n3[2]});
                }
            }
        }
        // Fix shift for parity wrap in sheared lattice!
        // Basis: a1 = (Lx, 0), a2 = (gmod * Ly, Ly) (at gamma=0, gmod=0, a2=(0, Ly)).
        // Keep exact shifts by checking actual minimum image at gamma=0!
        std::mt19937_64 rng(seed);
        std::shuffle(all.begin(), all.end(), rng);
        int keep = std::min((int)all.size(), (int)std::llround(0.5 * z_target * N));
        edges.clear(); esh.clear();
        for (int i = 0; i < keep; ++i) {
            int u = all[i][0], w = all[i][1];
            double dx = r[w].x - r[u].x, dy = r[w].y - r[u].y;
            int sy = (int)std::llround(-dy / Ly);
            dy += sy * Ly;
            int sx = (int)std::llround(-dx / Lx);
            edges.push_back({u, w});
            esh.push_back({sx, sy});
        }
        NE = (int)edges.size();
        grad.assign(N, {0, 0}); e_vec.assign(NE, {0, 0}); e_u.assign(NE, {0, 0}); e_len.assign(NE, 0.0);
    }

    inline Vec2 edge_vec(int e) const {
        int u = edges[e][0], w = edges[e][1];
        return {r[w].x - r[u].x + esh[e][0] * Lx + esh[e][1] * gmod * Ly,
                r[w].y - r[u].y + esh[e][1] * Ly};
    }

    void apply_affine_shear(double dgamma) {
        gamma += dgamma;
        gmod = gamma - std::round(gamma);
        for (int i = 0; i < N; ++i) r[i].x += dgamma * r[i].y;
        // simple wrap
        double ng = gamma - std::round(gamma);
        (void)ng;
    }

    double compute(bool need_grad = true, bool need_stress = true, bool need_born = false) {
        if (need_grad) std::fill(grad.begin(), grad.end(), Vec2{0, 0});
        double E = 0.0, sig = 0.0, born = 0.0;
        double V = Lx * Ly;
        for (int e = 0; e < NE; ++e) {
            Vec2 lv = edge_vec(e);
            double ell = lv.norm();
            e_vec[e] = lv; e_len[e] = ell;
            Vec2 uv = (ell > 1e-30) ? lv * (1.0 / ell) : Vec2{0, 0};
            e_u[e] = uv;
            double dl = ell - l0;
            E += 0.5 * dl * dl / l0;
            double T = dl / l0;
            if (need_grad) {
                Vec2 f = uv * T;
                grad[edges[e][1]] = grad[edges[e][1]] + f;
                grad[edges[e][0]] = grad[edges[e][0]] - f;
            }
            if (need_stress) sig += T * uv.x * lv.y;
            if (need_born && ell > 1e-30) {
                double dldg = uv.x * lv.y;
                double d2ldg2 = (lv.y * lv.y / ell) * (1.0 - uv.x * uv.x);
                born += (1.0 / l0) * dldg * dldg + T * d2ldg2;
            }
        }
        last_E = E;
        if (need_stress) last_sig = sig / V;
        if (need_born) last_born = born / V;
        return E;
    }

    void hess_vec(const std::vector<Vec2>& x, std::vector<Vec2>& y, double reg = 0.0) const {
        y.assign(N, {0, 0});
        for (int e = 0; e < NE; ++e) {
            Vec2 dx = x[edges[e][1]] - x[edges[e][0]];
            double proj = dx.dot(e_u[e]);
            double ell = e_len[e];
            double T = (ell - l0) / l0;
            Vec2 f = e_u[e] * (proj / l0);
            if (ell > 1e-24) f = f + (dx - e_u[e] * proj) * (T / ell);
            y[edges[e][1]] = y[edges[e][1]] + f;
            y[edges[e][0]] = y[edges[e][0]] - f;
        }
        if (reg != 0.0) for (int i = 0; i < N; ++i) { y[i].x += reg * x[i].x; y[i].y += reg * x[i].y; }
    }

    bool minimize_fire(double ftol, int max_iter, double& fmax_out) {
        double dt = 0.1, dt_max = 0.5, dt_min = 1e-6, alpha = 0.25, alpha0 = 0.25;
        int n_pos = 0;
        std::vector<Vec2> vel(N, {0, 0});
        compute(true, false);
        auto fn = [&]() { double mx = 0; for (auto& g : grad) mx = std::max(mx, g.norm2()); return std::sqrt(mx); };
        fmax_out = fn();
        if (fmax_out < ftol) { compute(true, true); return true; }
        for (int it = 1; it <= max_iter; ++it) {
            double P = 0, vn2 = 0, fn2 = 0;
            for (int i = 0; i < N; ++i) {
                double fx = -grad[i].x, fy = -grad[i].y;
                vel[i].x += 0.5 * dt * fx; vel[i].y += 0.5 * dt * fy;
                P += vel[i].x * fx + vel[i].y * fy;
                vn2 += vel[i].norm2(); fn2 += fx * fx + fy * fy;
            }
            if (P > 0) { if (++n_pos > 20) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; } }
            else {
                for (int i = 0; i < N; ++i) { r[i].x -= 0.5 * dt * vel[i].x; r[i].y -= 0.5 * dt * vel[i].y; vel[i] = {0, 0}; }
                n_pos = 0; dt = std::max(dt * 0.5, dt_min); alpha = alpha0;
                compute(true, false); fmax_out = fn();
                if (fmax_out < ftol) { compute(true, true); return true; }
                continue;
            }
            double c1 = 1.0 - alpha, c2 = (fn2 > 0) ? alpha * std::sqrt(vn2 / fn2) : 0.0;
            for (int i = 0; i < N; ++i) {
                vel[i].x = c1 * vel[i].x + c2 * (-grad[i].x);
                vel[i].y = c1 * vel[i].y + c2 * (-grad[i].y);
                r[i].x += dt * vel[i].x; r[i].y += dt * vel[i].y;
            }
            compute(true, false);
            for (int i = 0; i < N; ++i) { vel[i].x += 0.5 * dt * (-grad[i].x); vel[i].y += 0.5 * dt * (-grad[i].y); }
            fmax_out = fn();
            if (fmax_out < ftol) { compute(true, true); return true; }
        }
        compute(true, true); return false;
    }

    struct State { double gamma, gmod; std::vector<Vec2> r; };
    State save() const { return {gamma, gmod, r}; }
    void load(const State& s) { gamma = s.gamma; gmod = s.gmod; r = s.r; }

    void probe_fd(double dg_p, double ftol, int max_iter, double& K_out, double& dG_out) {
        State s0 = save();
        double sig0 = last_sig;
        std::vector<Vec2> r0 = r;
        apply_affine_shear(dg_p);
        double fm; minimize_fire(ftol, max_iter, fm);
        K_out = (last_sig - sig0) / dg_p;
        double mx = 0, my = 0;
        for (int i = 0; i < N; ++i) { mx += r[i].x - (r0[i].x + dg_p * r0[i].y); my += r[i].y - r0[i].y; }
        mx /= N; my /= N;
        double s2 = 0;
        for (int i = 0; i < N; ++i) {
            double dx = r[i].x - (r0[i].x + dg_p * r0[i].y) - mx, dy = r[i].y - r0[i].y - my;
            s2 += dx * dx + dy * dy;
        }
        dG_out = s2 / (N * dg_p * dg_p);
        load(s0); compute(true, true);
    }
};

int main(int argc, char** argv) {
    int W = 30, nseeds = 10; uint64_t seed0 = 1;
    double z = 3.3, dg = 5e-3, gmax = 0.8, ftol = 1e-12, thresh = 1e-9, probe = 1e-5;
    int bisect = 26, maxiter = 200000;
    std::string out_path = "";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--W") W = std::stoi(argv[++i]);
        else if (a == "--z") z = std::stod(argv[++i]);
        else if (a == "--nseeds") nseeds = std::stoi(argv[++i]);
        else if (a == "--seed0") seed0 = std::stoull(argv[++i]);
        else if (a == "--dg") dg = std::stod(argv[++i]);
        else if (a == "--ftol") ftol = std::stod(argv[++i]);
        else if (a == "--out") out_path = argv[++i];
    }
    FILE* fp = out_path.empty() ? stdout : std::fopen(out_path.c_str(), "w");
    std::vector<double> dgs;
    for (double x = 1e-4; x <= 0.1601; x *= 1.4142135623730951) dgs.push_back(x);
    std::fprintf(fp, "# fiber2d W=%d N=%d z=%.3f nseeds=%d\n", W, W*W, z, nseeds);
    for (int s = 0; s < nseeds; ++s) {
        uint64_t seed = seed0 + s;
        Fiber2D f; f.init(W, z, seed * 1000003ULL + W * 7919ULL);
        // keep gamma unwrapped for simplicity (tiny shift <= 0.8)
        double fm; f.minimize_fire(ftol, maxiter, fm);
        auto fl_s = f.save(); double gf = 0, gr = 0; bool found = false;
        while (f.gamma < gmax) {
            auto prev = f.save(); double gp = f.gamma;
            f.gamma += dg; f.gmod = f.gamma;
            for (int i = 0; i < f.N; ++i) f.r[i].x += dg * f.r[i].y;
            f.minimize_fire(ftol, maxiter, fm);
            if (f.last_sig > thresh || f.last_E / f.N > 1e-16) {
                fl_s = prev; gf = gp; gr = f.gamma; found = true; break;
            }
        }
        if (!found) continue;
        auto rg_s = f.save();
        for (int b = 0; b < bisect; ++b) {
            double gm = 0.5 * (gf + gr);
            f.load(fl_s);
            double step = gm - f.gamma;
            f.gamma = gm; f.gmod = gm;
            for (int i = 0; i < f.N; ++i) f.r[i].x += step * f.r[i].y;
            f.minimize_fire(ftol, maxiter, fm);
            if (f.last_sig > thresh || f.last_E / f.N > 1e-16) { gr = gm; rg_s = f.save(); }
            else { gf = gm; fl_s = f.save(); }
        }
        f.load(rg_s); f.compute(true, true);
        double Kc, dGc;
        auto pr_fn = [&](double dp, double& Ko, double& dGo) {
            auto s0 = f.save(); double sig0 = f.last_sig; std::vector<Vec2> r0 = f.r;
            f.gamma += dp; f.gmod = f.gamma;
            for (int i = 0; i < f.N; ++i) f.r[i].x += dp * f.r[i].y;
            double fm2; f.minimize_fire(ftol, maxiter, fm2);
            Ko = (f.last_sig - sig0) / dp;
            double mx = 0, my = 0;
            for (int i = 0; i < f.N; ++i) { mx += f.r[i].x - (r0[i].x + dp*r0[i].y); my += f.r[i].y - r0[i].y; }
            mx /= f.N; my /= f.N; double s2 = 0;
            for (int i = 0; i < f.N; ++i) { double dx = f.r[i].x - (r0[i].x + dp*r0[i].y) - mx, dy = f.r[i].y - r0[i].y - my; s2 += dx*dx + dy*dy; }
            dGo = s2 / (f.N * dp * dp);
            f.load(s0); f.compute(true, true);
        };
        pr_fn(probe, Kc, dGc);
        // Density of length rho = sum(l0) / V
        double rho = f.NE / (f.Lx * f.Ly);
        std::fprintf(fp, "SAMPLE,%d,%.3f,%llu,%.12f,%.12e,%.12e,%.6f\n", W, z, (unsigned long long)seed, gr, Kc, dGc, rho);
        double cur = 0;
        for (double tdg : dgs) {
            while (cur + 1e-12 < tdg) {
                double st = std::min(tdg - cur, 5e-3);
                f.gamma += st; f.gmod = f.gamma;
                for (int i = 0; i < f.N; ++i) f.r[i].x += st * f.r[i].y;
                f.minimize_fire(ftol, maxiter, fm);
                cur += st;
            }
            double K, dG; double pr = std::min(probe, std::max(1e-6, 0.05 * tdg));
            pr_fn(pr, K, dG);
            std::fprintf(fp, "CURVE,%d,%.3f,%llu,%.10e,%.12e,%.12e,%.12e\n", W, z, (unsigned long long)seed, tdg, f.last_sig, K, dG);
        }
        std::fflush(fp);
    }
    if (!out_path.empty()) std::fclose(fp);
    return 0;
}
