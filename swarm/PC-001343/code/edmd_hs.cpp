// edmd_hs.cpp — Cache-Line-Optimized 3D Event-Driven Molecular Dynamics for Hard Spheres
// Single-next-event-per-particle indexed binary min-heap + 64-byte Particle struct (1 cache line/particle).
// Supports monodisperse & Gaussian polydisperse hard spheres, Lubachevsky-Stillinger compression,
// and supercritical seeded growth (fcc, rhcp, twin111, deca5) or spontaneous nucleation (none).
//
// Compile: g++ -O3 -march=native -std=c++17 -o edmd_hs edmd_hs.cpp -lm
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr double INF_TIME = 1e30;
static constexpr double PI = 3.14159265358979323846;

enum EventType : uint8_t {
    EV_NONE = 0,
    EV_COLLISION = 1,
    EV_CELL = 2
};

// Exactly 64 bytes = 1 cache line!
struct alignas(64) Particle {
    double rx, ry, rz;
    double vx, vy, vz;
    double rad;
    double t_last;
};

struct IndexedMinHeap {
    int n = 0;
    std::vector<int> heap;
    std::vector<int> pos;
    std::vector<double> key;

    void init(int N) {
        n = N;
        heap.resize(N);
        pos.resize(N);
        key.assign(N, INF_TIME);
        for (int i = 0; i < N; ++i) { heap[i] = i; pos[i] = i; }
    }
    inline int top_id() const { return heap[0]; }
    inline double top_key() const { return key[heap[0]]; }

    inline void sift_up(int p) {
        int id = heap[p];
        double k = key[id];
        while (p > 0) {
            int par = (p - 1) >> 1;
            int pid = heap[par];
            if (key[pid] <= k) break;
            heap[p] = pid; pos[pid] = p;
            p = par;
        }
        heap[p] = id; pos[id] = p;
    }

    inline void sift_down(int p) {
        int id = heap[p];
        double k = key[id];
        while (true) {
            int l = (p << 1) + 1;
            if (l >= n) break;
            int r = l + 1;
            int c = (r < n && key[heap[r]] < key[heap[l]]) ? r : l;
            int cid = heap[c];
            if (k <= key[cid]) break;
            heap[p] = cid; pos[cid] = p;
            p = c;
        }
        heap[p] = id; pos[id] = p;
    }

    inline void update(int id, double new_k) {
        double old_k = key[id];
        key[id] = new_k;
        if (new_k < old_k) sift_up(pos[id]);
        else if (new_k > old_k) sift_down(pos[id]);
    }
};

struct EDMD {
    int N = 0;
    double L = 1.0, halfL = 0.5, invL = 1.0;
    int M = 1;
    double cellSize = 1.0, invCellSize = 1.0;

    double sim_time = 0.0;
    double growth_rate = 0.0;
    double t_growth_ref = 0.0;
    bool has_frozen = false;

    std::vector<Particle> P;
    std::vector<uint64_t> version;
    std::vector<uint8_t> frozen;
    std::vector<double> ux, uy, uz;

    std::vector<int> cell_head, cell_next, cell_prev, p_cell, p_cx, p_cy, p_cz;
    std::vector<int> ev_partner;
    std::vector<uint64_t> ev_ver_b;
    std::vector<EventType> ev_type;
    IndexedMinHeap heap;

    uint64_t n_collisions = 0;
    uint64_t n_cell_crossings = 0;
    double virial_sum = 0.0;

    inline double wrap(double x) const {
        x -= L * std::floor(x * invL);
        if (x >= L) x -= L;
        if (x < 0.0) x += L;
        return x;
    }

    inline double pbc_delta(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    inline int cell_idx(int cx, int cy, int cz) const {
        return (cx * M + cy) * M + cz;
    }

    inline double current_radius(int i, double t) const {
        if (growth_rate == 0.0 || frozen[i]) return P[i].rad;
        return P[i].rad + growth_rate * (t - t_growth_ref);
    }

    inline void sync_particle(int i, double t) {
        Particle& pi = P[i];
        double dt = t - pi.t_last;
        if (dt == 0.0) return;
        if (!has_frozen || !frozen[i]) {
            double dx = pi.vx * dt;
            double dy = pi.vy * dt;
            double dz = pi.vz * dt;
            pi.rx += dx; pi.ry += dy; pi.rz += dz;
            double xlo = p_cx[i] * cellSize, xhi = xlo + cellSize;
            double ylo = p_cy[i] * cellSize, yhi = ylo + cellSize;
            double zlo = p_cz[i] * cellSize, zhi = zlo + cellSize;
            if (pi.rx < xlo) pi.rx = xlo; else if (pi.rx > xhi) pi.rx = xhi;
            if (pi.ry < ylo) pi.ry = ylo; else if (pi.ry > yhi) pi.ry = yhi;
            if (pi.rz < zlo) pi.rz = zlo; else if (pi.rz > zhi) pi.rz = zhi;
            ux[i] += dx; uy[i] += dy; uz[i] += dz;
        }
        pi.t_last = t;
    }

    void sync_all() {
        for (int i = 0; i < N; ++i) sync_particle(i, sim_time);
    }

    void freeze_growth() {
        sync_all();
        if (growth_rate != 0.0) {
            double dt = sim_time - t_growth_ref;
            for (int i = 0; i < N; ++i) {
                if (!frozen[i]) P[i].rad += growth_rate * dt;
            }
            growth_rate = 0.0;
            t_growth_ref = sim_time;
        }
    }

    inline void cell_remove(int i) {
        int c = p_cell[i];
        int pr = cell_prev[i], nx = cell_next[i];
        if (pr >= 0) cell_next[pr] = nx; else cell_head[c] = nx;
        if (nx >= 0) cell_prev[nx] = pr;
    }

    inline void cell_insert(int i, int cx, int cy, int cz) {
        int c = cell_idx(cx, cy, cz);
        p_cx[i] = cx; p_cy[i] = cy; p_cz[i] = cz; p_cell[i] = c;
        int h = cell_head[c];
        cell_prev[i] = -1;
        cell_next[i] = h;
        if (h >= 0) cell_prev[h] = i;
        cell_head[c] = i;
    }

    void build_cells(double max_diam) {
        M = std::max(3, (int)std::floor(L / (max_diam * 1.02)));
        if (M > 96) M = 96;
        cellSize = L / M;
        invCellSize = 1.0 / cellSize;
        cell_head.assign(M * M * M, -1);
        cell_next.assign(N, -1);
        cell_prev.assign(N, -1);
        p_cell.assign(N, -1);
        p_cx.assign(N, 0); p_cy.assign(N, 0); p_cz.assign(N, 0);
        for (int i = 0; i < N; ++i) {
            int cx = std::min(M - 1, std::max(0, (int)(P[i].rx * invCellSize)));
            int cy = std::min(M - 1, std::max(0, (int)(P[i].ry * invCellSize)));
            int cz = std::min(M - 1, std::max(0, (int)(P[i].rz * invCellSize)));
            cell_insert(i, cx, cy, cz);
        }
    }

    // Fast specialized collision time for NVE (growth_rate == 0, !has_frozen)
    inline double pair_collision_time_nve(const Particle& pi, const Particle& pj) const {
        double dtj = sim_time - pj.t_last;
        double dx = pbc_delta(pi.rx - (pj.rx + pj.vx * dtj));
        double dy = pbc_delta(pi.ry - (pj.ry + pj.vy * dtj));
        double dz = pbc_delta(pi.rz - (pj.rz + pj.vz * dtj));
        double dvx = pi.vx - pj.vx;
        double dvy = pi.vy - pj.vy;
        double dvz = pi.vz - pj.vz;
        double b = dx * dvx + dy * dvy + dz * dvz;
        if (b >= 0.0) return INF_TIME;
        double sig = pi.rad + pj.rad;
        double c = dx * dx + dy * dy + dz * dz - sig * sig;
        if (c <= 0.0) return sim_time;
        double a = dvx * dvx + dvy * dvy + dvz * dvz;
        double disc = b * b - a * c;
        if (disc < 0.0) return INF_TIME;
        double dt = (-b - std::sqrt(disc)) / a;
        return sim_time + (dt > 0.0 ? dt : 0.0);
    }

    double pair_collision_time_gen(int i, int j) const {
        if (frozen[i] && frozen[j]) return INF_TIME;
        const Particle& pi = P[i];
        const Particle& pj = P[j];
        double dti = sim_time - pi.t_last;
        double dtj = sim_time - pj.t_last;
        double xi = pi.rx + (frozen[i] ? 0.0 : pi.vx * dti);
        double yi = pi.ry + (frozen[i] ? 0.0 : pi.vy * dti);
        double zi = pi.rz + (frozen[i] ? 0.0 : pi.vz * dti);
        double xj = pj.rx + (frozen[j] ? 0.0 : pj.vx * dtj);
        double yj = pj.ry + (frozen[j] ? 0.0 : pj.vy * dtj);
        double zj = pj.rz + (frozen[j] ? 0.0 : pj.vz * dtj);

        double dx = pbc_delta(xi - xj);
        double dy = pbc_delta(yi - yj);
        double dz = pbc_delta(zi - zj);
        double dvx = (frozen[i] ? 0.0 : pi.vx) - (frozen[j] ? 0.0 : pj.vx);
        double dvy = (frozen[i] ? 0.0 : pi.vy) - (frozen[j] ? 0.0 : pj.vy);
        double dvz = (frozen[i] ? 0.0 : pi.vz) - (frozen[j] ? 0.0 : pj.vz);

        double sig = current_radius(i, sim_time) + current_radius(j, sim_time);
        double dsig = (frozen[i] ? 0.0 : growth_rate) + (frozen[j] ? 0.0 : growth_rate);
        double r2 = dx * dx + dy * dy + dz * dz;
        double b = dx * dvx + dy * dvy + dz * dvz - sig * dsig;
        double c = r2 - sig * sig;

        if (growth_rate == 0.0) {
            if (b >= 0.0) return INF_TIME;
            if (c <= 0.0) return sim_time;
            double a = dvx * dvx + dvy * dvy + dvz * dvz;
            double disc = b * b - a * c;
            if (disc < 0.0) return INF_TIME;
            double dt = (-b - std::sqrt(disc)) / a;
            return sim_time + (dt > 0.0 ? dt : 0.0);
        } else {
            double a = dvx * dvx + dvy * dvy + dvz * dvz - dsig * dsig;
            if (c <= 0.0 && b < 0.0) return sim_time;
            if (a > 0.0) {
                if (b >= 0.0) return INF_TIME;
                double disc = b * b - a * c;
                if (disc < 0.0) return INF_TIME;
                double dt = (-b - std::sqrt(disc)) / a;
                return sim_time + (dt > 0.0 ? dt : 0.0);
            } else if (a < 0.0) {
                double disc = b * b - a * c;
                if (disc < 0.0) return INF_TIME;
                double dt = (-b - std::sqrt(disc)) / a;
                if (dt < 0.0) dt = (-b + std::sqrt(disc)) / a;
                return sim_time + (dt > 0.0 ? dt : 0.0);
            } else {
                if (b < 0.0) {
                    double dt = -c / (2.0 * b);
                    return sim_time + (dt > 0.0 ? dt : 0.0);
                }
                return INF_TIME;
            }
        }
    }

    // Assume particle i is synced at sim_time!
    void update_particle_event(int i) {
        double best_t = INF_TIME;
        int best_b = -1;
        EventType best_type = EV_NONE;
        uint64_t best_vb = 0;

        const Particle& pi = P[i];
        int cx0 = p_cx[i], cy0 = p_cy[i], cz0 = p_cz[i];

        if (!has_frozen || !frozen[i]) {
            double best_dt = INF_TIME;
            int wall = -1;
            if (pi.vx > 0.0) { double dt = ((cx0 + 1) * cellSize - pi.rx) / pi.vx; if (dt < best_dt) { best_dt = dt; wall = 0; } }
            else if (pi.vx < 0.0) { double dt = (cx0 * cellSize - pi.rx) / pi.vx; if (dt < best_dt) { best_dt = dt; wall = 1; } }
            if (pi.vy > 0.0) { double dt = ((cy0 + 1) * cellSize - pi.ry) / pi.vy; if (dt < best_dt) { best_dt = dt; wall = 2; } }
            else if (pi.vy < 0.0) { double dt = (cy0 * cellSize - pi.ry) / pi.vy; if (dt < best_dt) { best_dt = dt; wall = 3; } }
            if (pi.vz > 0.0) { double dt = ((cz0 + 1) * cellSize - pi.rz) / pi.vz; if (dt < best_dt) { best_dt = dt; wall = 4; } }
            else if (pi.vz < 0.0) { double dt = (cz0 * cellSize - pi.rz) / pi.vz; if (dt < best_dt) { best_dt = dt; wall = 5; } }
            if (wall >= 0) {
                best_t = sim_time + (best_dt > 0.0 ? best_dt : 0.0);
                best_b = wall;
                best_type = EV_CELL;
            }
        }

        const bool fast_nve = (growth_rate == 0.0 && !has_frozen);
        int cx_arr[3] = {(cx0 == 0 ? M - 1 : cx0 - 1), cx0, (cx0 == M - 1 ? 0 : cx0 + 1)};
        int cy_arr[3] = {(cy0 == 0 ? M - 1 : cy0 - 1), cy0, (cy0 == M - 1 ? 0 : cy0 + 1)};
        int cz_arr[3] = {(cz0 == 0 ? M - 1 : cz0 - 1), cz0, (cz0 == M - 1 ? 0 : cz0 + 1)};

        for (int ix = 0; ix < 3; ++ix) {
            int cxM = cx_arr[ix] * M;
            for (int iy = 0; iy < 3; ++iy) {
                int cbase = (cxM + cy_arr[iy]) * M;
                for (int iz = 0; iz < 3; ++iz) {
                    for (int j = cell_head[cbase + cz_arr[iz]]; j >= 0; j = cell_next[j]) {
                        if (j == i) continue;
                        double tc = fast_nve ? pair_collision_time_nve(pi, P[j]) : pair_collision_time_gen(i, j);
                        if (tc < best_t) {
                            best_t = tc;
                            best_b = j;
                            best_type = EV_COLLISION;
                            best_vb = version[j];
                        }
                    }
                }
            }
        }

        ev_partner[i] = best_b;
        ev_type[i] = best_type;
        ev_ver_b[i] = best_vb;
        heap.update(i, best_t);
    }

    void rebuild_events() {
        ev_partner.assign(N, -1);
        ev_ver_b.assign(N, 0);
        ev_type.assign(N, EV_NONE);
        heap.init(N);
        for (int i = 0; i < N; ++i) update_particle_event(i);
    }

    void resolve_collision(int i, int j) {
        sync_particle(i, sim_time);
        sync_particle(j, sim_time);

        Particle& pi = P[i];
        Particle& pj = P[j];
        double dx = pbc_delta(pi.rx - pj.rx);
        double dy = pbc_delta(pi.ry - pj.ry);
        double dz = pbc_delta(pi.rz - pj.rz);
        double inv_r2 = 1.0 / (dx * dx + dy * dy + dz * dz);

        if (!has_frozen && growth_rate == 0.0) {
            double dvx = pi.vx - pj.vx, dvy = pi.vy - pj.vy, dvz = pi.vz - pj.vz;
            double b = dx * dvx + dy * dvy + dz * dvz;
            double fac = -b * inv_r2;
            double jx = fac * dx, jy = fac * dy, jz = fac * dz;
            pi.vx += jx; pi.vy += jy; pi.vz += jz;
            pj.vx -= jx; pj.vy -= jy; pj.vz -= jz;
            virial_sum += (dx * jx + dy * jy + dz * jz);
        } else {
            double dvx = (frozen[i] ? 0.0 : pi.vx) - (frozen[j] ? 0.0 : pj.vx);
            double dvy = (frozen[i] ? 0.0 : pi.vy) - (frozen[j] ? 0.0 : pj.vy);
            double dvz = (frozen[i] ? 0.0 : pi.vz) - (frozen[j] ? 0.0 : pj.vz);
            double sig = current_radius(i, sim_time) + current_radius(j, sim_time);
            double dsig = (frozen[i] ? 0.0 : growth_rate) + (frozen[j] ? 0.0 : growth_rate);
            double b = dx * dvx + dy * dvy + dz * dvz;
            if (!frozen[i] && !frozen[j]) {
                double fac = (growth_rate > 0.0) ? (-(b - 2.0 * sig * dsig) * inv_r2) : (-b * inv_r2);
                double jx = fac * dx, jy = fac * dy, jz = fac * dz;
                pi.vx += jx; pi.vy += jy; pi.vz += jz;
                pj.vx -= jx; pj.vy -= jy; pj.vz -= jz;
                virial_sum += (dx * jx + dy * jy + dz * jz);
            } else if (!frozen[i] && frozen[j]) {
                double fac = -2.0 * (b - 1.5 * sig * dsig) * inv_r2;
                pi.vx += fac * dx; pi.vy += fac * dy; pi.vz += fac * dz;
            } else if (frozen[i] && !frozen[j]) {
                double fac = -2.0 * (b - 1.5 * sig * dsig) * inv_r2;
                pj.vx -= fac * dx; pj.vy -= fac * dy; pj.vz -= fac * dz;
            }
        }

        version[i]++;
        version[j]++;
        n_collisions++;
        update_particle_event(i);
        update_particle_event(j);
    }

    inline void resolve_cell_cross(int i, int wall) {
        sync_particle(i, sim_time);
        int cx = p_cx[i], cy = p_cy[i], cz = p_cz[i];
        Particle& pi = P[i];
        if (wall == 0) { cx = (cx + 1 == M) ? 0 : cx + 1; pi.rx = cx * cellSize; }
        else if (wall == 1) { cx = (cx == 0) ? M - 1 : cx - 1; pi.rx = (cx + 1) * cellSize; }
        else if (wall == 2) { cy = (cy + 1 == M) ? 0 : cy + 1; pi.ry = cy * cellSize; }
        else if (wall == 3) { cy = (cy == 0) ? M - 1 : cy - 1; pi.ry = (cy + 1) * cellSize; }
        else if (wall == 4) { cz = (cz + 1 == M) ? 0 : cz + 1; pi.rz = cz * cellSize; }
        else if (wall == 5) { cz = (cz == 0) ? M - 1 : cz - 1; pi.rz = (cz + 1) * cellSize; }
        cell_remove(i);
        cell_insert(i, cx, cy, cz);
        n_cell_crossings++;
        update_particle_event(i);
    }

    void advance_until(double t_end) {
        while (true) {
            double t = heap.top_key();
            if (t > t_end) break;
            int i = heap.top_id();
            EventType tp = ev_type[i];
            int b = ev_partner[i];
            if (tp == EV_COLLISION) {
                if (ev_ver_b[i] != version[b]) {
                    sim_time = t;
                    sync_particle(i, sim_time);
                    update_particle_event(i);
                    continue;
                }
                sim_time = t;
                resolve_collision(i, b);
            } else if (tp == EV_CELL) {
                sim_time = t;
                resolve_cell_cross(i, b);
            } else {
                break;
            }
        }
        sim_time = t_end;
        sync_all();
    }

    void rescale_velocities(double T = 1.0) {
        double px = 0, py = 0, pz = 0; int n_mob = 0;
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            px += P[i].vx; py += P[i].vy; pz += P[i].vz; n_mob++;
        }
        if (n_mob == 0) return;
        px /= n_mob; py /= n_mob; pz /= n_mob;
        double ke = 0.0;
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) { P[i].vx = P[i].vy = P[i].vz = 0.0; continue; }
            P[i].vx -= px; P[i].vy -= py; P[i].vz -= pz;
            ke += P[i].vx*P[i].vx + P[i].vy*P[i].vy + P[i].vz*P[i].vz;
        }
        double s = std::sqrt(3.0 * n_mob * T / ke);
        for (int i = 0; i < N; ++i) if (!frozen[i]) { P[i].vx *= s; P[i].vy *= s; P[i].vz *= s; }
    }

    double kinetic_temp() const {
        double ke = 0.0; int n_mob = 0;
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            ke += P[i].vx*P[i].vx + P[i].vy*P[i].vy + P[i].vz*P[i].vz;
            n_mob++;
        }
        return (n_mob > 0) ? ke / (3.0 * n_mob) : 0.0;
    }

    double min_gap() const {
        double mg = 1e9;
        for (int i = 0; i < N; ++i) {
            int cx0 = p_cx[i], cy0 = p_cy[i], cz0 = p_cz[i];
            for (int dx = -1; dx <= 1; ++dx) {
                int cx = (cx0 + dx + M) % M;
                for (int dy = -1; dy <= 1; ++dy) {
                    int cy = (cy0 + dy + M) % M;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int cz = (cz0 + dz + M) % M;
                        for (int j = cell_head[cell_idx(cx, cy, cz)]; j >= 0; j = cell_next[j]) {
                            if (j <= i) continue;
                            double ddx = pbc_delta(P[i].rx - P[j].rx);
                            double ddy = pbc_delta(P[i].ry - P[j].ry);
                            double ddz = pbc_delta(P[i].rz - P[j].rz);
                            double g = std::sqrt(ddx*ddx + ddy*ddy + ddz*ddz) - (P[i].rad + P[j].rad);
                            if (g < mg) mg = g;
                        }
                    }
                }
            }
        }
        return mg;
    }

    double packing_fraction() const {
        double vol = 0.0;
        for (int i = 0; i < N; ++i) {
            double r = current_radius(i, sim_time);
            vol += (4.0 / 3.0) * PI * r * r * r;
        }
        return vol / (L * L * L);
    }

    void write_snapshot(const std::string& path) const {
        FILE* fp = std::fopen(path.c_str(), "wb");
        if (!fp) { std::perror("fopen snapshot"); std::exit(1); }
        int32_t n32 = N;
        std::fwrite(&n32, sizeof(int32_t), 1, fp);
        std::fwrite(&L, sizeof(double), 1, fp);
        std::fwrite(&sim_time, sizeof(double), 1, fp);
        std::vector<double> buf(4 * N);
        for (int i = 0; i < N; ++i) {
            buf[4*i+0] = wrap(P[i].rx);
            buf[4*i+1] = wrap(P[i].ry);
            buf[4*i+2] = wrap(P[i].rz);
            buf[4*i+3] = 2.0 * P[i].rad;
        }
        std::fwrite(buf.data(), sizeof(double), 4 * N, fp);
        std::fclose(fp);
    }
};

static void build_crystal_seed(
    const std::string& seed_type, int target_N_seed, double rho_crys, double L,
    std::mt19937_64& rng,
    std::vector<double>& sx, std::vector<double>& sy, std::vector<double>& sz)
{
    sx.clear(); sy.clear(); sz.clear();
    if (seed_type == "none" || target_N_seed <= 0) return;

    double a_nn = std::cbrt(std::sqrt(2.0) / rho_crys);
    double R_est = std::cbrt(3.0 * target_N_seed / (4.0 * PI * rho_crys));
    double R_gen = R_est * 1.45 + 3.0 * a_nn;

    struct Pt { double r2, x, y, z; };
    std::vector<Pt> pts;

    if (seed_type == "fcc" || seed_type == "rhcp" || seed_type == "twin111") {
        double dz = a_nn * std::sqrt(2.0 / 3.0);
        int nz = (int)std::ceil(R_gen / dz) + 2;
        int nxy = (int)std::ceil(R_gen / a_nn) + 3;
        std::vector<int> seq(2 * nz + 1, 0);
        if (seed_type == "fcc") {
            for (int k = 0; k <= 2 * nz; ++k) seq[k] = k % 3;
        } else if (seed_type == "twin111") {
            int mid = nz;
            for (int k = mid; k <= 2 * nz; ++k) seq[k] = (k - mid) % 3;
            for (int k = mid - 1; k >= 0; --k) seq[k] = (mid - k) % 3;
        } else {
            std::uniform_int_distribution<int> coin(0, 1);
            seq[0] = 0; seq[1] = 1;
            for (int k = 2; k <= 2 * nz; ++k) seq[k] = (seq[k-1] + (coin(rng) ? 1 : 2)) % 3;
        }
        double shx[3] = {0.0, 0.5 * a_nn, 0.0};
        double shy[3] = {0.0, a_nn / (2.0 * std::sqrt(3.0)), a_nn / std::sqrt(3.0)};
        for (int iz = -nz; iz <= nz; ++iz) {
            int st = seq[iz + nz];
            double z = iz * dz;
            for (int ix = -nxy; ix <= nxy; ++ix)
                for (int iy = -nxy; iy <= nxy; ++iy) {
                    double x = (ix + 0.5 * iy) * a_nn + shx[st];
                    double y = (iy * std::sqrt(3.0) * 0.5) * a_nn + shy[st];
                    double r2 = x*x + y*y + z*z;
                    if (r2 <= R_gen * R_gen) pts.push_back({r2, x, y, z});
                }
        }
    } else if (seed_type == "deca5") {
        double a_eff = a_nn * 1.03;
        double a_fcc = a_eff * std::sqrt(2.0);
        int nmax = (int)std::ceil(R_gen / a_fcc) + 2;
        double half_ang = PI / 5.0;
        double ideal_half = std::atan(1.0 / std::sqrt(2.0));
        double ang_scale = half_ang / ideal_half;
        std::vector<Pt> wedge;
        double basis[4][3] = {{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
        for (int ix = -nmax; ix <= nmax; ++ix)
            for (int iy = -nmax; iy <= nmax; ++iy)
                for (int iz = -nmax; iz <= nmax; ++iz)
                    for (int b = 0; b < 4; ++b) {
                        double cx = (ix + basis[b][0]) * a_fcc;
                        double cy = (iy + basis[b][1]) * a_fcc;
                        double cz = (iz + basis[b][2]) * a_fcc;
                        double x = (cx - cy) / std::sqrt(2.0);
                        double z = (cx + cy) / std::sqrt(2.0);
                        double y = cz;
                        double rho_xy = std::hypot(x, y);
                        if (rho_xy < 1e-9) {
                            if (std::abs(z) <= R_gen) pts.push_back({z*z, 0.0, 0.0, z});
                            continue;
                        }
                        double ang = std::atan2(x, y);
                        if (ang >= -ideal_half + 1e-6 && ang < ideal_half - 1e-6) {
                            double ang_s = ang * ang_scale;
                            double xs = rho_xy * std::sin(ang_s);
                            double ys = rho_xy * std::cos(ang_s);
                            double r2 = xs*xs + ys*ys + z*z;
                            if (r2 <= R_gen * R_gen) wedge.push_back({r2, xs, ys, z});
                        }
                    }
        for (int w = 0; w < 5; ++w) {
            double rot = w * 2.0 * PI / 5.0;
            double cr = std::cos(rot), sr = std::sin(rot);
            for (const auto& p : wedge)
                pts.push_back({p.r2, cr * p.x - sr * p.y, sr * p.x + cr * p.y, p.z});
        }
        std::sort(pts.begin(), pts.end(), [](const Pt& a, const Pt& b){ return a.r2 < b.r2; });
        std::vector<Pt> clean;
        for (const auto& p : pts) {
            bool ok = true;
            for (const auto& q : clean) {
                double dx = p.x-q.x, dy = p.y-q.y, dz = p.z-q.z;
                if (dx*dx + dy*dy + dz*dz < 1.004 * 1.004) { ok = false; break; }
            }
            if (ok) clean.push_back(p);
            if ((int)clean.size() >= target_N_seed + 50) break;
        }
        pts.swap(clean);
    }

    std::normal_distribution<double> nd(0.0, 1.0);
    double q0 = nd(rng), q1 = nd(rng), q2 = nd(rng), q3 = nd(rng);
    double qn = std::sqrt(q0*q0 + q1*q1 + q2*q2 + q3*q3);
    q0 /= qn; q1 /= qn; q2 /= qn; q3 /= qn;
    double Rmat[3][3] = {
        {1 - 2*(q2*q2 + q3*q3), 2*(q1*q2 - q0*q3),     2*(q1*q3 + q0*q2)},
        {2*(q1*q2 + q0*q3),     1 - 2*(q1*q1 + q3*q3), 2*(q2*q3 - q0*q1)},
        {2*(q1*q3 - q0*q2),     2*(q2*q3 + q0*q1),     1 - 2*(q1*q1 + q2*q2)}
    };

    std::sort(pts.begin(), pts.end(), [](const Pt& a, const Pt& b){ return a.r2 < b.r2; });
    int n_take = std::min((int)pts.size(), target_N_seed);
    sx.resize(n_take); sy.resize(n_take); sz.resize(n_take);
    double halfL = 0.5 * L;
    for (int i = 0; i < n_take; ++i) {
        double x = pts[i].x, y = pts[i].y, z = pts[i].z;
        sx[i] = halfL + Rmat[0][0]*x + Rmat[0][1]*y + Rmat[0][2]*z;
        sy[i] = halfL + Rmat[1][0]*x + Rmat[1][1]*y + Rmat[1][2]*z;
        sz[i] = halfL + Rmat[2][0]*x + Rmat[2][1]*y + Rmat[2][2]*z;
    }
}

int main(int argc, char** argv) {
    int N = 32768;
    double eta_target = 0.535;
    double poly = 0.0;
    std::string seed_type = "none";
    int N_seed = 0;
    double t_max = 400.0;
    double dt_snap = 25.0;
    double dt_log = 5.0;
    double ls_rate = 0.015; // fast compression to fluid state
    uint64_t rng_seed = 12345;
    std::string out_prefix = "run";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--N" && i+1 < argc) N = std::atoi(argv[++i]);
        else if (a == "--eta" && i+1 < argc) eta_target = std::atof(argv[++i]);
        else if (a == "--poly" && i+1 < argc) poly = std::atof(argv[++i]);
        else if (a == "--seed_type" && i+1 < argc) seed_type = argv[++i];
        else if (a == "--N_seed" && i+1 < argc) N_seed = std::atoi(argv[++i]);
        else if (a == "--t_max" && i+1 < argc) t_max = std::atof(argv[++i]);
        else if (a == "--dt_snap" && i+1 < argc) dt_snap = std::atof(argv[++i]);
        else if (a == "--dt_log" && i+1 < argc) dt_log = std::atof(argv[++i]);
        else if (a == "--ls_rate" && i+1 < argc) ls_rate = std::atof(argv[++i]);
        else if (a == "--rng" && i+1 < argc) rng_seed = std::stoull(argv[++i]);
        else if (a == "--out" && i+1 < argc) out_prefix = argv[++i];
    }

    std::mt19937_64 rng(rng_seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::uniform_real_distribution<double> ud(0.0, 1.0);

    std::vector<double> target_rad(N, 0.5);
    if (poly > 0.0) {
        double mean_d = 0.0;
        for (int i = 0; i < N; ++i) {
            double d = std::max(1.0 - 3.0*poly, std::min(1.0 + 3.0*poly, 1.0 + poly * nd(rng)));
            target_rad[i] = 0.5 * d;
            mean_d += d;
        }
        mean_d /= N;
        for (int i = 0; i < N; ++i) target_rad[i] /= mean_d;
    }

    double rho_crys = 1.041 + 1.15 * std::max(0.0, eta_target - 0.494);
    if (poly > 0.0) rho_crys = 1.06 + 1.1 * std::max(0.0, eta_target - 0.515);

    std::vector<double> sx, sy, sz;
    if (seed_type != "none" && N_seed > 0 && poly > 0.0) {
        double max_seed_r = 0.0;
        for (int i = 0; i < N_seed; ++i) {
            double d = std::max(1.0 - 1.5*poly, std::min(1.0 + 1.5*poly, 1.0 + 0.5*poly * nd(rng)));
            target_rad[i] = 0.5 * d;
            max_seed_r = std::max(max_seed_r, target_rad[i]);
        }
        double a_min = 2.0 * max_seed_r * 1.015;
        rho_crys = std::min(rho_crys, std::sqrt(2.0) / (a_min*a_min*a_min));
    }

    double v_seed_p = 0.0, v_fluid_p = 0.0;
    for (int i = 0; i < N; ++i) {
        double vp = (4.0 / 3.0) * PI * target_rad[i] * target_rad[i] * target_rad[i];
        if (seed_type != "none" && i < N_seed) v_seed_p += vp; else v_fluid_p += vp;
    }
    double V_box = (seed_type != "none" && N_seed > 0)
                 ? (N_seed / rho_crys + v_fluid_p / eta_target)
                 : ((v_seed_p + v_fluid_p) / eta_target);
    double L = std::cbrt(V_box);

    if (seed_type != "none" && N_seed > 0) {
        build_crystal_seed(seed_type, N_seed, rho_crys, L, rng, sx, sy, sz);
        N_seed = (int)sx.size();
    }

    EDMD sim;
    sim.N = N; sim.L = L; sim.halfL = 0.5 * L; sim.invL = 1.0 / L;
    sim.P.resize(N);
    sim.version.assign(N, 0);
    sim.frozen.assign(N, 0);
    sim.ux.assign(N, 0.0); sim.uy.assign(N, 0.0); sim.uz.assign(N, 0.0);
    sim.has_frozen = (N_seed > 0);

    double R_seed_max = 0.0;
    for (int i = 0; i < N_seed; ++i) {
        sim.P[i] = {sim.wrap(sx[i]), sim.wrap(sy[i]), sim.wrap(sz[i]), 0, 0, 0, target_rad[i], 0.0};
        sim.frozen[i] = 1;
        double d = std::sqrt((sx[i]-0.5*L)*(sx[i]-0.5*L) + (sy[i]-0.5*L)*(sy[i]-0.5*L) + (sz[i]-0.5*L)*(sz[i]-0.5*L));
        if (d > R_seed_max) R_seed_max = d;
    }

    double alpha_init = 0.55;
    double r_cav = (N_seed > 0) ? (R_seed_max + 0.55 + 0.55 * alpha_init) : 0.0;
    int n_grid = (int)std::ceil(std::cbrt((double)N * 1.35)) + 1;
    double dg = L / n_grid;
    double max_t_rad = *std::max_element(target_rad.begin(), target_rad.end());
    alpha_init = std::min(alpha_init, 0.42 * dg / max_t_rad);

    std::vector<int> grid_pts;
    grid_pts.reserve(n_grid * n_grid * n_grid);
    for (int ix = 0; ix < n_grid; ++ix)
        for (int iy = 0; iy < n_grid; ++iy)
            for (int iz = 0; iz < n_grid; ++iz) {
                double x = (ix + 0.5) * dg, y = (iy + 0.5) * dg, z = (iz + 0.5) * dg;
                if (N_seed > 0) {
                    double dx = sim.pbc_delta(x - 0.5*L), dy = sim.pbc_delta(y - 0.5*L), dz = sim.pbc_delta(z - 0.5*L);
                    if (dx*dx + dy*dy + dz*dz < r_cav*r_cav) continue;
                }
                grid_pts.push_back((ix * n_grid + iy) * n_grid + iz);
            }
    if ((int)grid_pts.size() < N - N_seed) {
        std::fprintf(stderr, "ERROR: grid_pts %zu < fluid N %d\n", grid_pts.size(), N - N_seed);
        return 1;
    }
    std::shuffle(grid_pts.begin(), grid_pts.end(), rng);
    for (int k = 0; k < N - N_seed; ++k) {
        int idx = grid_pts[k];
        int iz = idx % n_grid; idx /= n_grid;
        int iy = idx % n_grid; int ix = idx / n_grid;
        int i = N_seed + k;
        sim.P[i] = {
            sim.wrap((ix + 0.5 + 0.05*(ud(rng)-0.5)) * dg),
            sim.wrap((iy + 0.5 + 0.05*(ud(rng)-0.5)) * dg),
            sim.wrap((iz + 0.5 + 0.05*(ud(rng)-0.5)) * dg),
            nd(rng), nd(rng), nd(rng),
            alpha_init * target_rad[i], 0.0
        };
    }
    sim.rescale_velocities(1.0);
    sim.build_cells(2.0 * max_t_rad);

    double g0 = sim.min_gap();
    if (g0 < 0.0) { std::fprintf(stderr, "ERROR: initial overlap %.6g\n", g0); return 1; }

    // Melt dilute fluid
    sim.growth_rate = 0.0; sim.t_growth_ref = 0.0;
    sim.rebuild_events();
    sim.advance_until(1.5);
    sim.rescale_velocities(1.0);

    // LS compression to exact target_rad
    double min_t_rad = *std::min_element(target_rad.begin() + N_seed, target_rad.end());
    double dr_max_allowed = min_t_rad * 0.75;
    double dr_tot = 0.0;
    for (int i = N_seed; i < N; ++i) dr_tot = std::max(dr_tot, target_rad[i] - sim.P[i].rad);
    if (dr_tot > dr_max_allowed) {
        double pre_dr = dr_tot - dr_max_allowed;
        sim.growth_rate = ls_rate * 2.0; sim.t_growth_ref = sim.sim_time;
        sim.rebuild_events();
        sim.advance_until(sim.sim_time + pre_dr / sim.growth_rate);
        sim.freeze_growth(); sim.rescale_velocities(1.0);
        dr_tot = dr_max_allowed;
    }
    for (int i = N_seed; i < N; ++i) sim.P[i].rad = target_rad[i] - dr_tot;
    int n_stages = 6;
    double dt_stage = (dr_tot / ls_rate) / n_stages;
    for (int st = 0; st < n_stages; ++st) {
        sim.growth_rate = ls_rate; sim.t_growth_ref = sim.sim_time;
        sim.rebuild_events();
        sim.advance_until(sim.sim_time + dt_stage);
        sim.freeze_growth(); sim.rescale_velocities(1.0);
    }
    for (int i = N_seed; i < N; ++i) sim.P[i].rad = target_rad[i];

    // Equilibrate fluid briefly around frozen seed, then unfreeze seed
    sim.growth_rate = 0.0; sim.t_growth_ref = sim.sim_time;
    if (N_seed > 0) {
        sim.rebuild_events();
        sim.advance_until(sim.sim_time + 1.0);
        for (int i = 0; i < N_seed; ++i) {
            sim.frozen[i] = 0;
            sim.P[i].vx = nd(rng); sim.P[i].vy = nd(rng); sim.P[i].vz = nd(rng);
        }
        sim.has_frozen = false;
        sim.rescale_velocities(1.0);
    }

    // Reset clock for production NVE
    sim.sim_time = 0.0;
    for (int i = 0; i < N; ++i) { sim.P[i].t_last = 0.0; sim.ux[i] = sim.uy[i] = sim.uz[i] = 0.0; }
    sim.n_collisions = 0; sim.n_cell_crossings = 0; sim.virial_sum = 0.0;
    sim.rebuild_events();

    double gap_start = sim.min_gap();
    double T_start = sim.kinetic_temp();
    double eta_actual = sim.packing_fraction();
    std::printf("# EDMD_HS N=%d N_seed=%d seed_type=%s eta_target=%.5f eta_box=%.5f poly=%.4f L=%.5f M=%d min_gap=%.3e T0=%.8f\n",
                N, N_seed, seed_type.c_str(), eta_target, eta_actual, poly, L, sim.M, gap_start, T_start);
    std::fflush(stdout);

    {
        char buf[512];
        std::snprintf(buf, sizeof(buf), "%s_t%06.1f.bin", out_prefix.c_str(), 0.0);
        sim.write_snapshot(buf);
    }

    FILE* flog = std::fopen((out_prefix + "_log.csv").c_str(), "w");
    std::fprintf(flog, "time,Z_inst,msd_fluid,D_L_inst,T_kin,n_coll\n");
    double t_next_snap = dt_snap, prev_msd = 0.0, prev_t = 0.0, prev_vir = 0.0;

    for (double t_step = dt_log; t_step <= t_max + 1e-9; t_step += dt_log) {
        double t_target = std::min(t_step, t_max);
        sim.advance_until(t_target);
        double dt_win = sim.sim_time - prev_t;
        double dvir = sim.virial_sum - prev_vir;
        double T_now = sim.kinetic_temp();
        double Z_inst = 1.0 + dvir / (3.0 * N * T_now * dt_win);
        double msd = 0.0; int nf = N - N_seed;
        for (int i = N_seed; i < N; ++i)
            msd += sim.ux[i]*sim.ux[i] + sim.uy[i]*sim.uy[i] + sim.uz[i]*sim.uz[i];
        msd /= nf;
        double D_inst = (msd - prev_msd) / (6.0 * dt_win);
        std::fprintf(flog, "%.4f,%.6f,%.6f,%.6e,%.8f,%llu\n",
                     sim.sim_time, Z_inst, msd, D_inst, T_now, (unsigned long long)sim.n_collisions);
        std::fflush(flog);
        prev_msd = msd; prev_t = sim.sim_time; prev_vir = sim.virial_sum;

        if (sim.sim_time >= t_next_snap - 1e-9) {
            char buf[512];
            std::snprintf(buf, sizeof(buf), "%s_t%06.1f.bin", out_prefix.c_str(), sim.sim_time);
            sim.write_snapshot(buf);
            t_next_snap += dt_snap;
        }
    }
    std::fclose(flog);

    double gap_end = sim.min_gap();
    double T_end = sim.kinetic_temp();
    std::printf("# DONE t=%.2f n_coll=%llu dT/T=%.3e min_gap=%.3e\n",
                sim.sim_time, (unsigned long long)sim.n_collisions, (T_end - T_start)/T_start, gap_end);
    return 0;
}
