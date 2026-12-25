#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Precomputed tables for iterative radix-2 Cooley-Tukey FFT (power-of-2 M). */
typedef struct {
    int M;
    int *bitrev;
    double *wr_fwd, *wi_fwd;
    double *wr_inv, *wi_inv;
    double invM;
} FFTPlan;

static FFTPlan *make_fft_plan(int M) {
    FFTPlan *p = (FFTPlan *)malloc(sizeof(FFTPlan));
    p->M = M;
    p->invM = 1.0 / (double)M;
    p->bitrev = (int *)malloc(M * sizeof(int));
    int logM = 0;
    for (int t = M; t > 1; t >>= 1) logM++;
    for (int i = 0; i < M; i++) {
        int j = 0, x = i;
        for (int b = 0; b < logM; b++) {
            j = (j << 1) | (x & 1);
            x >>= 1;
        }
        p->bitrev[i] = j;
    }
    p->wr_fwd = (double *)malloc(M * sizeof(double));
    p->wi_fwd = (double *)malloc(M * sizeof(double));
    p->wr_inv = (double *)malloc(M * sizeof(double));
    p->wi_inv = (double *)malloc(M * sizeof(double));
    for (int len = 2; len <= M; len <<= 1) {
        int half = len >> 1;
        double ang = 2.0 * M_PI / (double)len;
        for (int k = 0; k < half; k++) {
            double c = cos(ang * (double)k);
            double s = sin(ang * (double)k);
            p->wr_fwd[half + k] = c;
            p->wi_fwd[half + k] = -s;
            p->wr_inv[half + k] = c;
            p->wi_inv[half + k] = s;
        }
    }
    return p;
}

static void free_fft_plan(FFTPlan *p) {
    free(p->bitrev);
    free(p->wr_fwd); free(p->wi_fwd);
    free(p->wr_inv); free(p->wi_inv);
    free(p);
}

static inline void fft_exec(const FFTPlan *p, double *re, double *im, int dir) {
    int M = p->M;
    const int *br = p->bitrev;
    for (int i = 0; i < M; i++) {
        int j = br[i];
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
    const double *wr_t = (dir < 0) ? p->wr_fwd : p->wr_inv;
    const double *wi_t = (dir < 0) ? p->wi_fwd : p->wi_inv;
    for (int len = 2; len <= M; len <<= 1) {
        int half = len >> 1;
        for (int i = 0; i < M; i += len) {
            for (int k = 0; k < half; k++) {
                double wr = wr_t[half + k];
                double wi = wi_t[half + k];
                int u = i + k;
                int v = u + half;
                double vr = re[v] * wr - im[v] * wi;
                double vi = re[v] * wi + im[v] * wr;
                double ur = re[u];
                double ui = im[u];
                re[u] = ur + vr;
                im[u] = ui + vi;
                re[v] = ur - vr;
                im[v] = ui - vi;
            }
        }
    }
    if (dir > 0) {
        double invM = p->invM;
        for (int i = 0; i < M; i++) {
            re[i] *= invM;
            im[i] *= invM;
        }
    }
}

static void apply_disp(const FFTPlan *p, double *re, double *im, const double *pr, const double *pi, int N) {
    int M = p->M;
    for (int n = 0; n < N; n++) {
        double *rr = re + n * M;
        double *ii = im + n * M;
        fft_exec(p, rr, ii, -1);
        for (int m = 0; m < M; m++) {
            double a = rr[m], b = ii[m];
            rr[m] = a * pr[m] - b * pi[m];
            ii[m] = a * pi[m] + b * pr[m];
        }
        fft_exec(p, rr, ii, +1);
    }
}

/* RHS of normalized coupled Lugiato-Lefever equations (anomalous dispersion d2 > 0):
 *   dA_n/dtau = -(loss_rate + i*zeta_n(th))*A_n + i*d2*d^2A_n/dphi^2 + i*|A_n|^2*A_n
 *               + i*(J_n(th)*A_{n+1} + J_{n-1}(th)*A_{n-1}) + f_n
 */
static inline void compute_rhs(
    const double *re, const double *im,
    const double *zeta, const double *J,
    const double *fr, const double *fi,
    double loss_rate,
    double *dr, double *di,
    int N, int M, int pbc
) {
    for (int n = 0; n < N; n++) {
        double zn = zeta[n];
        double fnr = fr[n], fni = fi[n];
        int has_p = pbc || (n + 1 < N);
        int has_m = pbc || (n > 0);
        int np = (n + 1 == N) ? 0 : (n + 1);
        int nm = (n == 0) ? (N - 1) : (n - 1);
        double jp = has_p ? J[n] : 0.0;
        double jm = has_m ? J[nm] : 0.0;
        const double *r0 = re + n * M;
        const double *i0 = im + n * M;
        const double *rp = re + np * M;
        const double *ip = im + np * M;
        const double *rm = re + nm * M;
        const double *im_ = im + nm * M;
        double *orr = dr + n * M;
        double *oii = di + n * M;
        for (int m = 0; m < M; m++) {
            double ar = r0[m], ai = i0[m];
            double det = ar * ar + ai * ai - zn;
            double cr = jp * rp[m] + jm * rm[m];
            double ci = jp * ip[m] + jm * im_[m];
            orr[m] = -loss_rate * ar - det * ai - ci + fnr;
            oii[m] = -loss_rate * ai + det * ar + cr + fni;
        }
    }
}

/* Lattice modulation protocols at pump phase th:
 *   0: Rice-Mele (q=2)
 *   1: Aubry-Andre-Harper (q)
 *   2: Trivial Rice-Mele loop (shifted center extra[0], extra[1])
 *   6: Trivial AAH loop (oscillating phase th_eff = extra[0] + extra[1]*sin(th))
 *   9: Off-diagonal AAH (q)
 */
static inline void eval_params(
    int model_type, int N, int q, double th,
    double zeta0, double d_zeta, double J0, double d_J,
    const double *dis_z, const double *dis_J,
    const double *extra,
    double *zeta, double *J
) {
    if (model_type == 0) {
        double sz = d_zeta * sin(th);
        double cj = d_J * cos(th);
        for (int n = 0; n < N; n++) {
            double sgn = (n & 1) ? -1.0 : 1.0;
            zeta[n] = zeta0 + sgn * sz + (dis_z ? dis_z[n] : 0.0);
            J[n] = J0 - sgn * cj + (dis_J ? dis_J[n] : 0.0);
        }
    } else if (model_type == 1) {
        for (int n = 0; n < N; n++) {
            zeta[n] = zeta0 + d_zeta * cos(2.0 * M_PI * (double)n / (double)q + th) + (dis_z ? dis_z[n] : 0.0);
            J[n] = J0 + (dis_J ? dis_J[n] : 0.0);
        }
    } else if (model_type == 2) {
        double dz_c = extra ? extra[0] : 0.0;
        double dJ_c = extra ? extra[1] : 0.0;
        double sz = dz_c + d_zeta * sin(th);
        double cj = dJ_c + d_J * cos(th);
        for (int n = 0; n < N; n++) {
            double sgn = (n & 1) ? -1.0 : 1.0;
            zeta[n] = zeta0 + sgn * sz + (dis_z ? dis_z[n] : 0.0);
            J[n] = J0 - sgn * cj + (dis_J ? dis_J[n] : 0.0);
        }
    } else if (model_type == 6) {
        double th0 = extra ? extra[0] : 0.0;
        double amp = extra ? extra[1] : 0.9;
        double th_eff = th0 + amp * sin(th);
        for (int n = 0; n < N; n++) {
            zeta[n] = zeta0 + d_zeta * cos(2.0 * M_PI * (double)n / (double)q + th_eff) + (dis_z ? dis_z[n] : 0.0);
            J[n] = J0 + (dis_J ? dis_J[n] : 0.0);
        }
    } else {
        for (int n = 0; n < N; n++) {
            zeta[n] = zeta0 + (dis_z ? dis_z[n] : 0.0);
            J[n] = J0 + d_J * cos(2.0 * M_PI * (double)n / (double)q + th) + (dis_J ? dis_J[n] : 0.0);
        }
    }
}

static void record_obs(
    const double *A_re, const double *A_im, int N, int M, int pbc,
    double th, double t, double *x_prev, double *x_unw,
    double *Er, double *Iphi, double *h, int *blowup
) {
    double Et = 0.0, pk = 0.0, bgm = 0.0, sumEr2 = 0.0;
    int peak_ring = 0;
    double maxEr = -1.0;
    double dphi = 2.0 * M_PI / (double)M;
    for (int m = 0; m < M; m++) Iphi[m] = 0.0;
    for (int n = 0; n < N; n++) {
        const double *rr = A_re + n * M;
        const double *ii = A_im + n * M;
        double mn = 1e300;
        for (int m = 0; m < M; m++) {
            double v = rr[m] * rr[m] + ii[m] * ii[m];
            if (v < mn) mn = v;
            if (v > pk) pk = v;
            if (!isfinite(v) || v > 1e8) *blowup = 1;
        }
        if (mn > bgm) bgm = mn;
        double er = 0.0;
        for (int m = 0; m < M; m++) {
            double v = rr[m] * rr[m] + ii[m] * ii[m] - mn;
            if (v > 0.0) { er += v; Iphi[m] += v; }
        }
        er *= dphi;
        Er[n] = er;
        Et += er;
        sumEr2 += er * er;
        if (er > maxEr) { maxEr = er; peak_ring = n; }
    }
    double pr_val = (Et > 1e-9 && sumEr2 > 0.0) ? (Et * Et / sumEr2) : 0.0;
    if (Et > 1e-6) {
        if (pbc) {
            double cr = 0.0, ci = 0.0;
            for (int n = 0; n < N; n++) {
                double a = 2.0 * M_PI * (double)n / (double)N;
                cr += Er[n] * cos(a);
                ci += Er[n] * sin(a);
            }
            double xm = atan2(ci, cr) * (double)N / (2.0 * M_PI);
            if (xm < 0.0) xm += (double)N;
            if (*x_prev < -1e8) { *x_prev = xm; *x_unw = xm; }
            else {
                double dx = xm - *x_prev;
                while (dx > 0.5 * N) dx -= N;
                while (dx < -0.5 * N) dx += N;
                *x_unw += dx;
                *x_prev = xm;
            }
        } else {
            double sumx = 0.0;
            for (int n = 0; n < N; n++) sumx += Er[n] * (double)n;
            *x_unw = sumx / Et;
        }
    }
    double mxphi = 0.0;
    for (int m = 0; m < M; m++) if (Iphi[m] > mxphi) mxphi = Iphi[m];
    int above = 0;
    if (mxphi > 1e-6) {
        for (int m = 0; m < M; m++) if (Iphi[m] >= 0.5 * mxphi) above++;
    }
    h[0] = th;
    h[1] = t;
    h[2] = *x_unw;
    h[3] = Et;
    h[4] = pk;
    h[5] = bgm;
    h[6] = pr_val;
    h[7] = (double)above * dphi;
    h[8] = (double)peak_ring;
}

/* Fused Strang split-step RK4 integrator:
 * Combines adjacent exp(dt/2 * L_phi) half-steps into a single exp(dt * L_phi) between RK4 steps
 * (halving FFT count!), with precomputed twiddle tables. */
int run_lle(
    double *A_re, double *A_im,
    int N, int M, int pbc,
    int model_type, int q,
    double loss_rate, double d2, double zeta0, double d_zeta, double J0, double d_J,
    const double *dis_z, const double *dis_J, const double *extra,
    const double *f_re, const double *f_im,
    double theta_start, double theta_rate,
    double dt, int n_steps,
    int sample_every, double *hist, int max_samples,
    int snap_every, double *snap_re, double *snap_im, int max_snaps,
    int *out_samples, int *out_snaps
) {
    int NM = N * M;
    FFTPlan *plan = make_fft_plan(M);
    double *hr = (double *)malloc(M * sizeof(double));
    double *hi = (double *)malloc(M * sizeof(double));
    double *frp = (double *)malloc(M * sizeof(double));
    double *fip = (double *)malloc(M * sizeof(double));
    for (int m = 0; m < M; m++) {
        int mu = (m <= M / 2) ? m : (m - M);
        double ang = -0.5 * dt * d2 * (double)mu * (double)mu;
        hr[m] = cos(ang); hi[m] = sin(ang);
        frp[m] = cos(2.0 * ang); fip[m] = sin(2.0 * ang);
    }
    double *k1r = (double *)malloc(NM * sizeof(double));
    double *k1i = (double *)malloc(NM * sizeof(double));
    double *k2r = (double *)malloc(NM * sizeof(double));
    double *k2i = (double *)malloc(NM * sizeof(double));
    double *k3r = (double *)malloc(NM * sizeof(double));
    double *k3i = (double *)malloc(NM * sizeof(double));
    double *k4r = (double *)malloc(NM * sizeof(double));
    double *k4i = (double *)malloc(NM * sizeof(double));
    double *tr  = (double *)malloc(NM * sizeof(double));
    double *ti  = (double *)malloc(NM * sizeof(double));
    double *z1  = (double *)malloc(N * sizeof(double));
    double *J1  = (double *)malloc(N * sizeof(double));
    double *zm  = (double *)malloc(N * sizeof(double));
    double *Jm  = (double *)malloc(N * sizeof(double));
    double *z2  = (double *)malloc(N * sizeof(double));
    double *J2  = (double *)malloc(N * sizeof(double));
    double *Er  = (double *)malloc(N * sizeof(double));
    double *Iphi = (double *)malloc(M * sizeof(double));

    double th = theta_start;
    double x_prev = -1e9, x_unw = 0.0;
    int ns = 0, nsp = 0, blowup = 0;
    int in_half = 0;  /* 1 if current A has been propagated by +dt/2 L_phi */
    double dt6 = dt / 6.0;

    for (int s = 0; s <= n_steps; s++) {
        int need_obs = ((s % sample_every == 0 || s == n_steps) && ns < max_samples);
        int need_snap = (snap_every > 0 && snap_re && snap_im && (s % snap_every == 0 || s == n_steps) && nsp < max_snaps);
        if ((need_obs || need_snap) && in_half) {
            /* Close the half-step before observing/snapping */
            apply_disp(plan, A_re, A_im, hr, hi, N);
            in_half = 0;
        }
        if (need_obs) {
            record_obs(A_re, A_im, N, M, pbc, th, (double)s * dt, &x_prev, &x_unw, Er, Iphi, hist + ns * 9, &blowup);
            ns++;
        }
        if (need_snap) {
            memcpy(snap_re + nsp * NM, A_re, NM * sizeof(double));
            memcpy(snap_im + nsp * NM, A_im, NM * sizeof(double));
            nsp++;
        }
        if (blowup || s == n_steps) break;

        if (!in_half) {
            apply_disp(plan, A_re, A_im, hr, hi, N);
            in_half = 1;
        } else {
            apply_disp(plan, A_re, A_im, frp, fip, N);
        }

        eval_params(model_type, N, q, th, zeta0, d_zeta, J0, d_J, dis_z, dis_J, extra, z1, J1);
        if (theta_rate == 0.0) {
            compute_rhs(A_re, A_im, z1, J1, f_re, f_im, loss_rate, k1r, k1i, N, M, pbc);
            for (int i = 0; i < NM; i++) { tr[i] = A_re[i] + 0.5 * dt * k1r[i]; ti[i] = A_im[i] + 0.5 * dt * k1i[i]; }
            compute_rhs(tr, ti, z1, J1, f_re, f_im, loss_rate, k2r, k2i, N, M, pbc);
            for (int i = 0; i < NM; i++) { tr[i] = A_re[i] + 0.5 * dt * k2r[i]; ti[i] = A_im[i] + 0.5 * dt * k2i[i]; }
            compute_rhs(tr, ti, z1, J1, f_re, f_im, loss_rate, k3r, k3i, N, M, pbc);
            for (int i = 0; i < NM; i++) { tr[i] = A_re[i] + dt * k3r[i]; ti[i] = A_im[i] + dt * k3i[i]; }
            compute_rhs(tr, ti, z1, J1, f_re, f_im, loss_rate, k4r, k4i, N, M, pbc);
        } else {
            eval_params(model_type, N, q, th + 0.5 * dt * theta_rate, zeta0, d_zeta, J0, d_J, dis_z, dis_J, extra, zm, Jm);
            eval_params(model_type, N, q, th + dt * theta_rate, zeta0, d_zeta, J0, d_J, dis_z, dis_J, extra, z2, J2);
            compute_rhs(A_re, A_im, z1, J1, f_re, f_im, loss_rate, k1r, k1i, N, M, pbc);
            for (int i = 0; i < NM; i++) { tr[i] = A_re[i] + 0.5 * dt * k1r[i]; ti[i] = A_im[i] + 0.5 * dt * k1i[i]; }
            compute_rhs(tr, ti, zm, Jm, f_re, f_im, loss_rate, k2r, k2i, N, M, pbc);
            for (int i = 0; i < NM; i++) { tr[i] = A_re[i] + 0.5 * dt * k2r[i]; ti[i] = A_im[i] + 0.5 * dt * k2i[i]; }
            compute_rhs(tr, ti, zm, Jm, f_re, f_im, loss_rate, k3r, k3i, N, M, pbc);
            for (int i = 0; i < NM; i++) { tr[i] = A_re[i] + dt * k3r[i]; ti[i] = A_im[i] + dt * k3i[i]; }
            compute_rhs(tr, ti, z2, J2, f_re, f_im, loss_rate, k4r, k4i, N, M, pbc);
        }
        for (int i = 0; i < NM; i++) {
            A_re[i] += dt6 * (k1r[i] + 2.0 * k2r[i] + 2.0 * k3r[i] + k4r[i]);
            A_im[i] += dt6 * (k1i[i] + 2.0 * k2i[i] + 2.0 * k3i[i] + k4i[i]);
        }
        th += dt * theta_rate;
    }
    if (in_half) apply_disp(plan, A_re, A_im, hr, hi, N);

    *out_samples = ns;
    *out_snaps = nsp;
    free_fft_plan(plan);
    free(hr); free(hi); free(frp); free(fip);
    free(k1r); free(k1i); free(k2r); free(k2i); free(k3r); free(k3i); free(k4r); free(k4i);
    free(tr); free(ti);
    free(z1); free(J1); free(zm); free(Jm); free(z2); free(J2);
    free(Er); free(Iphi);
    return blowup;
}

/* Discrete 1D Ikeda map (Hashemi & Mittal 2024 SI Eqs. S3-S5) with precomputed FFT plans. */
int run_ikeda(
    double *E_re, double *E_im,
    int N, int M, int pbc,
    int model_type, int q,
    double alpha, double theta_io, double D2,
    double delta0, double d_delta, double kappa0, double d_kappa,
    const double *dis_d, const double *dis_k, const double *extra,
    const double *Ein_re, const double *Ein_im,
    double theta_start, double dtheta_per_rt,
    int n_rt, int n_sub,
    int sample_every, double *hist, int max_samples,
    int *out_samples
) {
    FFTPlan *plan = make_fft_plan(M);
    double dz = 1.0 / (double)n_sub;
    double *disp_r = (double *)malloc(M * sizeof(double));
    double *disp_i = (double *)malloc(M * sizeof(double));
    double half_loss = exp(-0.25 * alpha * dz);
    for (int m = 0; m < M; m++) {
        int mu = (m <= M / 2) ? m : (m - M);
        double ang = -0.5 * dz * 0.5 * D2 * (double)mu * (double)mu;
        disp_r[m] = half_loss * cos(ang);
        disp_i[m] = half_loss * sin(ang);
    }
    double *det = (double *)malloc(N * sizeof(double));
    double *kap = (double *)malloc(N * sizeof(double));
    double *Er = (double *)malloc(N * sizeof(double));
    double *Iphi = (double *)malloc(M * sizeof(double));
    double t_io = sqrt(1.0 - theta_io);
    double s_io = sqrt(theta_io);

    double th = theta_start;
    double x_prev = -1e9, x_unw = 0.0;
    int ns = 0, blowup = 0;

    for (int rt = 0; rt <= n_rt; rt++) {
        if ((rt % sample_every == 0 || rt == n_rt) && ns < max_samples) {
            record_obs(E_re, E_im, N, M, pbc, th, (double)rt, &x_prev, &x_unw, Er, Iphi, hist + ns * 9, &blowup);
            ns++;
        }
        if (blowup || rt == n_rt) break;

        eval_params(model_type, N, q, th, delta0, d_delta, kappa0, d_kappa, dis_d, dis_k, extra, det, kap);
        for (int s = 0; s < n_sub; s++) {
            apply_disp(plan, E_re, E_im, disp_r, disp_i, N);
            for (int n = 0; n < N; n++) {
                double dn = det[n];
                double *rr = E_re + n * M;
                double *ii = E_im + n * M;
                for (int m = 0; m < M; m++) {
                    double ar = rr[m], ai = ii[m];
                    double ph = dz * (ar * ar + ai * ai - dn);
                    double cp = cos(ph), sp = sin(ph);
                    rr[m] = ar * cp - ai * sp;
                    ii[m] = ar * sp + ai * cp;
                }
            }
            apply_disp(plan, E_re, E_im, disp_r, disp_i, N);
        }
        for (int parity = 0; parity < 2; parity++) {
            for (int n = parity; n < N; n += 2) {
                if (!pbc && n + 1 >= N) continue;
                int np = (n + 1) % N;
                double k = kap[n];
                if (k > 0.999999) k = 0.999999;
                if (k < -0.999999) k = -0.999999;
                double t = sqrt(1.0 - k * k);
                double *ra = E_re + n * M, *ia = E_im + n * M;
                double *rb = E_re + np * M, *ib = E_im + np * M;
                for (int m = 0; m < M; m++) {
                    double ar = ra[m], ai = ia[m];
                    double br = rb[m], bi = ib[m];
                    ra[m] = t * ar - k * bi;
                    ia[m] = t * ai + k * br;
                    rb[m] = t * br - k * ai;
                    ib[m] = t * bi + k * ar;
                }
            }
        }
        for (int n = 0; n < N; n++) {
            double er_in = s_io * Ein_re[n];
            double ei_in = s_io * Ein_im[n];
            double *rr = E_re + n * M;
            double *ii = E_im + n * M;
            for (int m = 0; m < M; m++) {
                rr[m] = t_io * rr[m] + er_in;
                ii[m] = t_io * ii[m] + ei_in;
            }
        }
        th += dtheta_per_rt;
    }

    *out_samples = ns;
    free_fft_plan(plan);
    free(disp_r); free(disp_i); free(det); free(kap); free(Er); free(Iphi);
    return blowup;
}
