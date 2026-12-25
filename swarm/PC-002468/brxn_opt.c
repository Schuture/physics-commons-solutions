#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

typedef struct { double t, x, y, z; } V4;
typedef struct { int is, js, k; } ActiveItem;

static inline V4 v4_add(V4 a, V4 b) { return (V4){a.t+b.t, a.x+b.x, a.y+b.y, a.z+b.z}; }
static inline V4 v4_sub(V4 a, V4 b) { return (V4){a.t-b.t, a.x-b.x, a.y-b.y, a.z-b.z}; }
static inline V4 v4_scl(double s, V4 a) { return (V4){s*a.t, s*a.x, s*a.y, s*a.z}; }
static inline double v4_dot(V4 a, V4 b) { return -a.t*b.t + a.x*b.x + a.y*b.y + a.z*b.z; }

/* Build orthonormal spacelike basis (ec, ed) perpendicular to Ap, Bp, with V.ed = 0. */
static inline int make_cd(V4 Ap, V4 Bp, V4 V, V4 *ec_out, V4 *ed_out) {
    double ux = Bp.x, uy = Bp.y, uz = Bp.z;
    double vx = Ap.x, vy = Ap.y, vz = Ap.z;
    double cx = uy*vz - uz*vy;
    double cy = uz*vx - ux*vz;
    double cz = ux*vy - uy*vx;
    double nc2 = cx*cx + cy*cy + cz*cz;
    double c = ux*vx + uy*vy + uz*vz;
    if (1.0 - c < 1e-14) return -1;
    V4 ec, ed;
    if (nc2 < 1e-24) {
        double tx = (fabs(ux) < 0.8) ? 1.0 : 0.0;
        double ty = (fabs(ux) < 0.8) ? 0.0 : 1.0;
        cx = -uz*ty; cy = uz*tx; cz = ux*ty - uy*tx;
        double inv_nc = 1.0 / sqrt(cx*cx + cy*cy + cz*cz);
        cx *= inv_nc; cy *= inv_nc; cz *= inv_nc;
        ec = (V4){0.0, cx, cy, cz};
        ed = (V4){0.0, cy*uz - cz*uy, cz*ux - cx*uz, cx*uy - cy*ux};
    } else {
        double inv_nc = 1.0 / sqrt(nc2);
        ec = (V4){0.0, cx*inv_nc, cy*inv_nc, cz*inv_nc};
        double alpha = 1.0 / sqrt(1.0 - c*c);
        ed = (V4){alpha*(1.0 + c), alpha*(ux + vx), alpha*(uy + vy), alpha*(uz + vz)};
    }
    double Vc = v4_dot(V, ec);
    double Vd = v4_dot(V, ed);
    double r2 = Vc*Vc + Vd*Vd;
    if (r2 > 1e-30) {
        double inv_r = 1.0 / sqrt(r2);
        double cs = Vc * inv_r, sn = Vd * inv_r;
        V4 ec2 = {cs*ec.t + sn*ed.t, cs*ec.x + sn*ed.x, cs*ec.y + sn*ed.y, cs*ec.z + sn*ed.z};
        V4 ed2 = {-sn*ec.t + cs*ed.t, -sn*ec.x + cs*ed.x, -sn*ec.y + cs*ed.y, -sn*ec.z + cs*ed.z};
        ec = ec2; ed = ed2;
    }
    *ec_out = ec; *ed_out = ed;
    return 0;
}

static inline int tip_cross(V4 Om0, V4 V, double *x_out) {
    double OV = v4_dot(Om0, V);
    if (OV < -1e-15) {
        *x_out = -v4_dot(Om0, Om0) / OV;
        return 1;
    }
    return 0;
}

static inline double safe_log_ratio(double a, double b, double v, double dx, double eps2) {
    double dv = 0.5 * v * dx;
    if (fabs(v) < 1e-12 || fabs(dv) < 1e-6 * fmax(fabs(a), fabs(b)) + 1e-15) {
        double m = 0.5 * (a + b);
        return dx * m / (m*m + eps2);
    }
    return (1.0 / v) * log((b*b + eps2) / (a*a + eps2));
}

/* Optimized version: hoists make_cd and observer projections once per (diamond, jo),
   and caches precomputed basis (ec, ed) across all 3 sub-intervals (past, mid, future)! */
static inline void accum_F(
    double Fu, double Fv, double Fc, double Fd,
    int sameA, int sameB, double inv4Z,
    V4 Ap_s, V4 Bp_s, V4 ec, V4 ed,
    double Aau, double Aav, double Aac, double Aad,
    double Abu, double Abv, double Abc, double Abd,
    double star, V4 *dN_out
) {
    double dNu = 0.0, dNv = 0.0, dNc = 0.0, dNd = 0.0;
    if (sameA) {
        double FA = 2.0 * Fv;
        dNc = Abc * FA;
        dNd = Abd * FA;
    } else if (sameB) {
        double FB = 2.0 * Fu;
        dNc = Aac * FB;
        dNd = Aad * FB;
    } else {
        double FA = Fu * Aau + Fv * Aav + Fc * Aac + Fd * Aad;
        double FB = Fu * Abu + Fv * Abv + Fc * Abc + Fd * Abd;
        dNu = inv4Z * star * Fv;
        dNv = inv4Z * star * Fu;
        dNc = Aac * FB + Abc * FA - Fc * star;
        dNd = Aad * FB + Abd * FA - Fd * star;
    }
    dN_out->t += 0.5 * dNu * Bp_s.t + 0.5 * dNv * Ap_s.t + dNc * ec.t + dNd * ed.t;
    dN_out->x += 0.5 * dNu * Bp_s.x + 0.5 * dNv * Ap_s.x + dNc * ec.x + dNd * ed.x;
    dN_out->y += 0.5 * dNu * Bp_s.y + 0.5 * dNv * Ap_s.y + dNc * ec.y + dNd * ed.y;
    dN_out->z += 0.5 * dNu * Bp_s.z + 0.5 * dNv * Ap_s.z + dNc * ec.z + dNd * ed.z;
}

static inline int eval_diamond_opt(
    int is, int js, int k, int io, int jo, int skip_self,
    V4 Xobs0, V4 V, double seg_len, V4 Abar, V4 Bbar,
    const V4 *Ap, const V4 *Bp, const double *sa, const double *sb,
    const double *Z_arr, const V4 *C_arr, const V4 *dE_arr, const V4 *dP1_arr,
    int nb, double halfL, double eps2, V4 *dN
) {
    int idx = is * nb + js;
    V4 base = v4_sub(Xobs0, C_arr[idx]);
    base.t -= k * halfL;
    V4 dE = dE_arr[idx];

    double xS, xE;
    int okS = tip_cross(v4_sub(base, dE), V, &xS);
    int okE = tip_cross(v4_add(base, dE), V, &xE);
    if (!okE) xE = 1e30;

    if (!skip_self && okS && xS < seg_len && xE > 0.0) {
        double Z = Z_arr[idx];
        if (Z <= -1e-14) {
            double xa = (xS > 0.0) ? xS : 0.0;
            double xb = (xE < seg_len) ? xE : seg_len;
            if (xb - xa > 1e-15) {
                V4 Ap_s = Ap[is], Bp_s = Bp[js];
                int sameA = (is == io) || (v4_dot(Abar, Ap_s) > -1e-12);
                int sameB = (js == jo) || (v4_dot(Bbar, Bp_s) > -1e-12);
                if (!(sameA && sameB)) {
                    V4 ec, ed;
                    if (make_cd(Ap_s, Bp_s, V, &ec, &ed) == 0) {
                        double LA = 0.5 * sa[is];
                        double LB = 0.5 * sb[js];
                        double invZ2 = 2.0 / Z;
                        double inv4Z = -4.0 / Z;
                        double Vu = invZ2 * v4_dot(Ap_s, V);
                        double Vv = invZ2 * v4_dot(Bp_s, V);
                        double Vc = v4_dot(ec, V);
                        /* Linear representations in x: u(x) = u0 + 0.5*Vu*x, v(x) = v0 + 0.5*Vv*x, c(x) = c0 + 0.5*Vc*x */
                        double u0 = invZ2 * v4_dot(Ap_s, base);
                        double v0 = invZ2 * v4_dot(Bp_s, base);
                        double c0 = v4_dot(ec, base);
                        double d = v4_dot(ed, base);
                        double d2 = d * d + eps2;
                        double sd = (d >= 0.0) ? sqrt(d2) : -sqrt(d2);

                        double Abu = 0, Abv = 0, Abc = 0, Abd = 0;
                        double Aau = 0, Aav = 0, Aac = 0, Aad = 0, star = 0;
                        if (sameA) {
                            Abc = v4_dot(ec, Bbar); Abd = v4_dot(ed, Bbar);
                        } else if (sameB) {
                            Aac = v4_dot(ec, Abar); Aad = v4_dot(ed, Abar);
                        } else {
                            Abu = invZ2 * v4_dot(Ap_s, Bbar); Abv = invZ2 * v4_dot(Bp_s, Bbar);
                            Abc = v4_dot(ec, Bbar); Abd = v4_dot(ed, Bbar);
                            Aau = invZ2 * v4_dot(Ap_s, Abar); Aav = invZ2 * v4_dot(Bp_s, Abar);
                            Aac = v4_dot(ec, Abar); Aad = v4_dot(ed, Abar);
                            star = Aac * Abc + Aad * Abd;
                        }

                        V4 dP1 = dP1_arr[idx];
                        double xP1, xP2;
                        if (!tip_cross(v4_add(base, dP1), V, &xP1)) xP1 = 1e30;
                        if (!tip_cross(v4_sub(base, dP1), V, &xP2)) xP2 = 1e30;
                        double x1 = (xP1 < xP2) ? xP1 : xP2;
                        double x2 = (xP1 < xP2) ? xP2 : xP1;
                        int mid_type = (xP1 < xP2) ? 1 : 2;

                        /* Accumulate net (Fu, Fv, Fc, Fd) directly across the 3 sub-intervals! */
                        double Fu = 0.0, Fv = 0.0, Fc = 0.0, Fd = 0.0;
                        double pts[4]; int types[3]; int nsub = 0;
                        if (x1 > xa) { pts[nsub] = xa; types[nsub] = 0; nsub++; }
                        double mlo = (x1 > xa) ? x1 : xa;
                        double mhi = (x2 < xb) ? x2 : xb;
                        if (mhi > mlo) { pts[nsub] = mlo; types[nsub] = mid_type; nsub++; }
                        if (x2 < xb) { pts[nsub] = (x2 > xa) ? x2 : xa; types[nsub] = 3; nsub++; }
                        /* End points */
                        double ends[3];
                        int ksub = 0;
                        if (x1 > xa) { ends[ksub++] = (x1 < xb) ? x1 : xb; }
                        if (mhi > mlo) { ends[ksub++] = mhi; }
                        if (x2 < xb) { ends[ksub++] = xb; }

                        for (int s = 0; s < nsub; s++) {
                            double xi = pts[s], xf = ends[s];
                            double dx = xf - xi;
                            if (dx <= 1e-15) continue;
                            int ct = types[s];
                            if (ct == 1) {
                                if (!sameA) {
                                    double Eiu = u0 + 0.5*Vu*xi - LB, Efu = u0 + 0.5*Vu*xf - LB;
                                    Fu += safe_log_ratio(Eiu, Efu, Vu, dx, eps2)
                                        - safe_log_ratio(Eiu + 2.0*LB, Efu + 2.0*LB, Vu, dx, eps2);
                                }
                            } else if (ct == 2) {
                                if (!sameB) {
                                    double Eiv = v0 + 0.5*Vv*xi - LA, Efv = v0 + 0.5*Vv*xf - LA;
                                    Fv += safe_log_ratio(Eiv, Efv, Vv, dx, eps2)
                                        - safe_log_ratio(Eiv + 2.0*LA, Efv + 2.0*LA, Vv, dx, eps2);
                                }
                            } else {
                                double sgn = (ct == 3) ? 1.0 : -1.0;
                                if (!sameA) {
                                    double sh = (ct == 3) ? -LB : LB;
                                    Fu += sgn * safe_log_ratio(u0 + 0.5*Vu*xi + sh, u0 + 0.5*Vu*xf + sh, Vu, dx, eps2);
                                }
                                if (!sameB) {
                                    double sh = (ct == 3) ? -LA : LA;
                                    Fv += sgn * safe_log_ratio(v0 + 0.5*Vv*xi + sh, v0 + 0.5*Vv*xf + sh, Vv, dx, eps2);
                                }
                                if (!sameA && !sameB) {
                                    double ci = c0 + 0.5*Vc*xi, cf = c0 + 0.5*Vc*xf;
                                    double ri2 = ci*ci + d2, rf2 = cf*cf + d2;
                                    double dci = 0.5 * Vc * dx;
                                    if (fabs(Vc) < 1e-12 || fabs(dci) < 1e-6 * sqrt(fmax(ri2, rf2)) + 1e-15) {
                                        double cm = 0.5 * (ci + cf);
                                        double rm2 = cm*cm + d2;
                                        Fc -= sgn * 2.0 * dx * cm / rm2;
                                        Fd -= sgn * 2.0 * dx * d / rm2;
                                    } else {
                                        Fc -= sgn * (2.0 / Vc) * log(rf2 / ri2);
                                        Fd -= sgn * (4.0 / Vc) * (atan(cf / sd) - atan(ci / sd));
                                    }
                                }
                            }
                        }
                        accum_F(Fu, Fv, Fc, Fd, sameA, sameB, inv4Z, Ap_s, Bp_s, ec, ed,
                                Aau, Aav, Aac, Aad, Abu, Abv, Abc, Abd, star, dN);
                    }
                }
            }
        }
    }
    return (xE > seg_len);
}

static void run_side(
    int n_obs, int n_step, int is_A,
    const V4 *Ap, const V4 *Bp, const double *sa, const double *sb,
    const V4 *Amid, const V4 *Bmid, const V4 *Astart, const V4 *Bstart,
    const double *Z_arr, const V4 *C_arr, const V4 *dE_arr, const V4 *dP1_arr,
    int na, int nb, double L, double halfL, double eps2,
    double *d_out, int *max_act_io
) {
    int ntot = na * nb;
    int cap = 8 * (na + nb) + 64;
    ActiveItem *act = (ActiveItem*)malloc(sizeof(ActiveItem) * cap);
    ActiveItem *next_act = (ActiveItem*)malloc(sizeof(ActiveItem) * cap);
    int *seen_stamp = (int*)calloc(ntot, sizeof(int));
    int *seen_k = (int*)calloc(ntot, sizeof(int));
    int stamp = 1;
    int max_act = 0;

    for (int obs = 0; obs < n_obs; obs++) {
        V4 dN = {0,0,0,0};
        int nact = 0;
        V4 Xinit = is_A ? v4_scl(0.5, v4_add(Amid[obs], Bstart[0]))
                        : v4_scl(0.5, v4_add(Bmid[obs], Astart[0]));
        V4 V0 = is_A ? Bp[0] : Ap[0];
        /* Note: X_s(k) has center C + k*halfL*e_t, and k range tight */
        for (int is = 0; is < na; is++) {
            double LA = 0.5 * sa[is];
            for (int js = 0; js < nb; js++) {
                int idx = is * nb + js;
                double LB = 0.5 * sb[js];
                double base_t = Xinit.t - C_arr[idx].t;
                double t_span = 0.5 * (LA + LB);
                int kmin = (int)floor((base_t - (halfL + t_span + 0.05*L)) / halfL);
                int kmax = (int)ceil((base_t + (t_span + 0.05*L)) / halfL);
                for (int k = kmin; k <= kmax; k++) {
                    V4 base = v4_sub(Xinit, C_arr[idx]);
                    base.t -= k * halfL;
                    double xS, xE;
                    int okS = tip_cross(v4_sub(base, dE_arr[idx]), V0, &xS);
                    if (!okS || xS > 1e-12 * L) continue;
                    int okE = tip_cross(v4_add(base, dE_arr[idx]), V0, &xE);
                    if (!okE || xE > -1e-12 * L) {
                        if (nact >= cap) {
                            cap *= 2;
                            act = (ActiveItem*)realloc(act, sizeof(ActiveItem) * cap);
                            next_act = (ActiveItem*)realloc(next_act, sizeof(ActiveItem) * cap);
                        }
                        act[nact++] = (ActiveItem){is, js, k};
                    }
                }
            }
        }
        for (int st = 0; st < n_step; st++) {
            int io = is_A ? obs : st;
            int jo = is_A ? st : obs;
            V4 Abar = Ap[io], Bbar = Bp[jo];
            V4 V = is_A ? Bbar : Abar;
            V4 Xobs0 = is_A ? v4_scl(0.5, v4_add(Amid[io], Bstart[jo]))
                            : v4_scl(0.5, v4_add(Bmid[jo], Astart[io]));
            double seg_len = is_A ? sb[jo] : sa[io];

            stamp++;
            if (stamp == 0) { memset(seen_stamp, 0, sizeof(int) * ntot); stamp = 1; }
            for (int q = 0; q < nact; q++) {
                int idx = act[q].is * nb + act[q].js;
                seen_stamp[idx] = stamp;
                seen_k[idx] = act[q].k;
            }
            int nnext = 0;
            for (int q = 0; q < nact; q++) {
                ActiveItem it = act[q];
                int skip = (it.is == io && it.js == jo);
                int stays = eval_diamond_opt(it.is, it.js, it.k, io, jo, skip, Xobs0, V, seg_len,
                                             Abar, Bbar, Ap, Bp, sa, sb, Z_arr, C_arr, dE_arr, dP1_arr,
                                             nb, halfL, eps2, &dN);
                if (stays) {
                    next_act[nnext++] = it;
                } else {
                    int nis = it.is + 1, njs = it.js + 1, nk = it.k;
                    if (nis == na) { nis = 0; nk++; }
                    if (njs == nb) { njs = 0; nk++; }
                    int nidx = nis * nb + njs;
                    int dup = (seen_stamp[nidx] == stamp && seen_k[nidx] == nk);
                    if (!dup) {
                        if (seen_stamp[nidx] == stamp) {
                            for (int r = 0; r < nact; r++) {
                                if (act[r].is == nis && act[r].js == njs && act[r].k == nk) { dup = 1; break; }
                            }
                        }
                        if (!dup) {
                            seen_stamp[nidx] = stamp;
                            seen_k[nidx] = nk;
                            if (nact >= cap) {
                                cap *= 2;
                                act = (ActiveItem*)realloc(act, sizeof(ActiveItem) * cap);
                                next_act = (ActiveItem*)realloc(next_act, sizeof(ActiveItem) * cap);
                            }
                            act[nact++] = (ActiveItem){nis, njs, nk};
                        }
                    }
                }
            }
            if (nact > max_act) max_act = nact;
            ActiveItem *tmp = act; act = next_act; next_act = tmp;
            nact = nnext;
        }
        d_out[4*obs]   = dN.t;
        d_out[4*obs+1] = dN.x;
        d_out[4*obs+2] = dN.y;
        d_out[4*obs+3] = dN.z;
    }
    if (max_act > *max_act_io) *max_act_io = max_act;
    free(act); free(next_act); free(seen_stamp); free(seen_k);
}

void compute_backreaction_fast(
    int na, const double *da, int nb, const double *db,
    double eps_rel, double *dAp_out, double *dBp_out, int *max_active_out
) {
    V4 *Ap = (V4*)malloc(sizeof(V4) * na);
    V4 *Bp = (V4*)malloc(sizeof(V4) * nb);
    V4 *Amid = (V4*)malloc(sizeof(V4) * na);
    V4 *Bmid = (V4*)malloc(sizeof(V4) * nb);
    V4 *Astart = (V4*)malloc(sizeof(V4) * na);
    V4 *Bstart = (V4*)malloc(sizeof(V4) * nb);
    double *sa = (double*)malloc(sizeof(double) * na);
    double *sb = (double*)malloc(sizeof(double) * nb);

    V4 Aacc = {0,0,0,0};
    for (int i = 0; i < na; i++) {
        double x = da[3*i], y = da[3*i+1], z = da[3*i+2];
        double s = sqrt(x*x + y*y + z*z);
        sa[i] = s; Ap[i] = (V4){1.0, x/s, y/s, z/s};
        V4 dA = {s, x, y, z};
        Astart[i] = Aacc; Amid[i] = v4_add(Aacc, v4_scl(0.5, dA)); Aacc = v4_add(Aacc, dA);
    }
    V4 Bacc = {0,0,0,0};
    for (int j = 0; j < nb; j++) {
        double x = db[3*j], y = db[3*j+1], z = db[3*j+2];
        double s = sqrt(x*x + y*y + z*z);
        sb[j] = s; Bp[j] = (V4){1.0, x/s, y/s, z/s};
        V4 dB = {s, x, y, z};
        Bstart[j] = Bacc; Bmid[j] = v4_add(Bacc, v4_scl(0.5, dB)); Bacc = v4_add(Bacc, dB);
    }
    double L = 0.5 * (Aacc.t + Bacc.t);
    double halfL = 0.5 * L;
    double eps2 = (eps_rel * L) * (eps_rel * L);

    int ntot = na * nb;
    double *Z_arr = (double*)malloc(sizeof(double) * ntot);
    V4 *C_arr = (V4*)malloc(sizeof(V4) * ntot);
    V4 *dE_arr = (V4*)malloc(sizeof(V4) * ntot);
    V4 *dP1_arr = (V4*)malloc(sizeof(V4) * ntot);
    for (int is = 0; is < na; is++) {
        double LA = 0.5 * sa[is];
        V4 LA_A = v4_scl(LA, Ap[is]);
        for (int js = 0; js < nb; js++) {
            double LB = 0.5 * sb[js];
            V4 LB_B = v4_scl(LB, Bp[js]);
            int idx = is * nb + js;
            Z_arr[idx] = v4_dot(Ap[is], Bp[js]);
            C_arr[idx] = v4_scl(0.5, v4_add(Amid[is], Bmid[js]));
            dE_arr[idx] = v4_scl(-0.5, v4_add(LA_A, LB_B));
            dP1_arr[idx] = v4_scl(0.5, v4_sub(LA_A, LB_B));
        }
    }

    int max_act = 0;
    run_side(na, nb, 1, Ap, Bp, sa, sb, Amid, Bmid, Astart, Bstart,
             Z_arr, C_arr, dE_arr, dP1_arr, na, nb, L, halfL, eps2, dAp_out, &max_act);
    run_side(nb, na, 0, Ap, Bp, sa, sb, Amid, Bmid, Astart, Bstart,
             Z_arr, C_arr, dE_arr, dP1_arr, na, nb, L, halfL, eps2, dBp_out, &max_act);

    if (max_active_out) *max_active_out = max_act;
    free(Ap); free(Bp); free(Amid); free(Bmid); free(Astart); free(Bstart);
    free(sa); free(sb); free(Z_arr); free(C_arr); free(dE_arr); free(dP1_arr);
}

/* Exact 4D diamond-pair self-intersection detector over one oscillation t in [0, L/2). */
static inline int solve4x4(double M[4][4], const double rhs[4], double sol[4]) {
    double A[4][5];
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) A[i][j] = M[i][j];
        A[i][4] = rhs[i];
    }
    for (int col = 0; col < 4; col++) {
        int piv = col; double mx = fabs(A[col][col]);
        for (int r = col + 1; r < 4; r++) { double v = fabs(A[r][col]); if (v > mx) { mx = v; piv = r; } }
        if (mx < 1e-14) return 0;
        if (piv != col) {
            for (int j = col; j < 5; j++) { double tmp = A[col][j]; A[col][j] = A[piv][j]; A[piv][j] = tmp; }
        }
        double inv = 1.0 / A[col][col];
        for (int r = col + 1; r < 4; r++) {
            double f = A[r][col] * inv;
            for (int j = col + 1; j < 5; j++) A[r][j] -= f * A[col][j];
        }
    }
    for (int i = 3; i >= 0; i--) {
        double s = A[i][4];
        for (int j = i + 1; j < 4; j++) s -= A[i][j] * sol[j];
        sol[i] = s / A[i][i];
    }
    return 1;
}

int find_intersections(
    int na, const double *da, int nb, const double *db,
    int max_out, double *ev_out
) {
    V4 *Ap = (V4*)malloc(sizeof(V4) * na);
    V4 *Bp = (V4*)malloc(sizeof(V4) * nb);
    V4 *Amid = (V4*)malloc(sizeof(V4) * na);
    V4 *Bmid = (V4*)malloc(sizeof(V4) * nb);
    double *sa = (double*)malloc(sizeof(double) * na);
    double *sb = (double*)malloc(sizeof(double) * nb);
    double *vc = (double*)malloc(sizeof(double) * na);
    double *uc = (double*)malloc(sizeof(double) * nb);

    V4 Aacc = {0,0,0,0};
    for (int i = 0; i < na; i++) {
        double x = da[3*i], y = da[3*i+1], z = da[3*i+2];
        double s = sqrt(x*x + y*y + z*z);
        sa[i] = s; Ap[i] = (V4){1.0, x/s, y/s, z/s};
        V4 dA = {s, x, y, z};
        vc[i] = Aacc.t + 0.5 * s;
        Amid[i] = v4_add(Aacc, v4_scl(0.5, dA));
        Aacc = v4_add(Aacc, dA);
    }
    V4 Bacc = {0,0,0,0};
    for (int j = 0; j < nb; j++) {
        double x = db[3*j], y = db[3*j+1], z = db[3*j+2];
        double s = sqrt(x*x + y*y + z*z);
        sb[j] = s; Bp[j] = (V4){1.0, x/s, y/s, z/s};
        V4 dB = {s, x, y, z};
        uc[j] = Bacc.t + 0.5 * s;
        Bmid[j] = v4_add(Bacc, v4_scl(0.5, dB));
        Bacc = v4_add(Bacc, dB);
    }
    double L = 0.5 * (Aacc.t + Bacc.t);
    double halfL = 0.5 * L;

    int ntot = na * nb;
    V4 *C = (V4*)malloc(sizeof(V4) * ntot);
    double *rx = (double*)malloc(sizeof(double) * ntot);
    double *ry = (double*)malloc(sizeof(double) * ntot);
    double *rz = (double*)malloc(sizeof(double) * ntot);
    double *rt = (double*)malloc(sizeof(double) * ntot);
    for (int i = 0; i < na; i++) {
        double LA = 0.5 * sa[i];
        for (int j = 0; j < nb; j++) {
            double LB = 0.5 * sb[j];
            int id = i * nb + j;
            C[id] = v4_scl(0.5, v4_add(Amid[i], Bmid[j]));
            rt[id] = 0.5 * (LA + LB);
            rx[id] = 0.5 * (LA * fabs(Ap[i].x) + LB * fabs(Bp[j].x));
            ry[id] = 0.5 * (LA * fabs(Ap[i].y) + LB * fabs(Bp[j].y));
            rz[id] = 0.5 * (LA * fabs(Ap[i].z) + LB * fabs(Bp[j].z));
        }
    }

    int count = 0;
    double tol = 1e-10 * L;
    for (int id1 = 0; id1 < ntot; id1++) {
        int i1 = id1 / nb, j1 = id1 % nb;
        double LA1 = 0.5 * sa[i1], LB1 = 0.5 * sb[j1];
        V4 c1 = C[id1];
        for (int id2 = id1 + 1; id2 < ntot; id2++) {
            int i2 = id2 / nb, j2 = id2 % nb;
            int di = abs(i1 - i2); if (di > na - di) di = na - di;
            int dj = abs(j1 - j2); if (dj > nb - dj) dj = nb - dj;
            if (di <= 1 && dj <= 1) continue;
            V4 c2 = C[id2];
            if (fabs(c2.x - c1.x) > rx[id1] + rx[id2] + tol) continue;
            if (fabs(c2.y - c1.y) > ry[id1] + ry[id2] + tol) continue;
            if (fabs(c2.z - c1.z) > rz[id1] + rz[id2] + tol) continue;
            double LA2 = 0.5 * sa[i2], LB2 = 0.5 * sb[j2];
            double tsum = rt[id1] + rt[id2] + tol;
            double dt0 = c2.t - c1.t;
            int kmin = (int)floor((-dt0 - tsum) / halfL);
            int kmax = (int)ceil((-dt0 + tsum) / halfL);
            for (int k = kmin; k <= kmax; k++) {
                double dt = dt0 + k * halfL;
                if (fabs(dt) > tsum) continue;
                double M[4][4] = {
                    {0.5*Ap[i1].t, 0.5*Bp[j1].t, -0.5*Ap[i2].t, -0.5*Bp[j2].t},
                    {0.5*Ap[i1].x, 0.5*Bp[j1].x, -0.5*Ap[i2].x, -0.5*Bp[j2].x},
                    {0.5*Ap[i1].y, 0.5*Bp[j1].y, -0.5*Ap[i2].y, -0.5*Bp[j2].y},
                    {0.5*Ap[i1].z, 0.5*Bp[j1].z, -0.5*Ap[i2].z, -0.5*Bp[j2].z},
                };
                double rhs[4] = {dt, c2.x - c1.x, c2.y - c1.y, c2.z - c1.z};
                double sol[4];
                if (!solve4x4(M, rhs, sol)) continue;
                double v1 = sol[0], u1 = sol[1], v2 = sol[2], u2 = sol[3];
                if (fabs(v1) <= LA1 + 1e-12*L && fabs(u1) <= LB1 + 1e-12*L &&
                    fabs(v2) <= LA2 + 1e-12*L && fabs(u2) <= LB2 + 1e-12*L) {
                    /* Normalize t_int into [0, halfL) */
                    double t_int = c1.t + 0.5 * (v1 + u1);
                    t_int = t_int - floor(t_int / halfL) * halfL;
                    if (count < max_out && ev_out) {
                        double U1 = fmod(uc[j1] + u1 + 10.0*L, L);
                        double V1 = fmod(vc[i1] + v1 + 10.0*L, L);
                        double U2 = fmod(uc[j2] + u2 + 10.0*L, L);
                        double V2 = fmod(vc[i2] + v2 + 10.0*L, L);
                        ev_out[5*count + 0] = U1;
                        ev_out[5*count + 1] = V1;
                        ev_out[5*count + 2] = U2;
                        ev_out[5*count + 3] = V2;
                        ev_out[5*count + 4] = t_int;
                    }
                    count++;
                }
            }
        }
    }

    free(Ap); free(Bp); free(Amid); free(Bmid);
    free(sa); free(sb); free(vc); free(uc);
    free(C); free(rx); free(ry); free(rz); free(rt);
    return count;
}
