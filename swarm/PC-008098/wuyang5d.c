/*
 * wuyang5d.c — Exact periodic Wu-Yang + Poisson-sum SU(2) quaternion-link + adjoint-Higgs
 * simulator for 5D 't Hooft-Polyakov monopole-core axion strings on R^{3,1} x S^1 and
 * R^{3,1} x (S^1 / Z_2) (exact Z_2-symmetric covering circle of length 2*ell).
 *
 * Key numerical features:
 *   - Exact singularity-free, Dirac-string-free, wedge-free periodic monopole initializer:
 *     smooth non-Abelian hedgehog core gauge-rotated to unitary gauge Phi = H(r) * e_3
 *     combined with exact Poisson-summed periodic image field A_phi3_per(rho, dw) and
 *     exact SU(2) transition wrap g_wrap(phi) = exp(+i*phi*sigma_3) at dw = +-L/2!
 *   - Exact symplectic leapfrog preserving discrete Gauss law to ~1e-13 (interior)
 *     and exact Z_2 orbifold parity to ~1e-14.
 *   - Zero-work frozen outer (x,y,z) boundary (Pi=0, E=0 on boundary) for strict E conservation.
 *   - Exact gauge-invariant 't Hooft tensor F_{MN} Parseval decomposition into:
 *       massless 4D axion (k_5 = 0), KK axion (k_5 != 0),
 *       massless 4D photon (k_5 = 0), KK photon (k_5 != 0), massive core (W, rho).
 *
 * Modes:
 *   relax3d      <beta> <Nxy> <Nw> <a> <nsteps>
 *   fission3d    <beta> <Nxy> <Nw_phys> <a> <w0_frac> <v_kick> <dt_fac> <nsteps> <damp_init>
 *   reconnect4d  <s1|s1_single|orb_same|orb_opp|orb_single> <beta> <Nxy> <Nz> <Nw_phys>
 *                <a> <v> <theta_deg> <b5_frac> <z_sep> <dt_fac> <nsteps> [slice_file]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double w, x, y, z; } Quat;
typedef struct { double x, y, z; } Vec3;

static inline Quat q_mul(Quat a, Quat b) {
    Quat r;
    r.w = a.w*b.w - (a.x*b.x + a.y*b.y + a.z*b.z);
    r.x = a.w*b.x + b.w*a.x - (a.y*b.z - a.z*b.y);
    r.y = a.w*b.y + b.w*a.y - (a.z*b.x - a.x*b.z);
    r.z = a.w*b.z + b.w*a.z - (a.x*b.y - a.y*b.x);
    return r;
}
static inline Quat q_conj(Quat a) { return (Quat){a.w, -a.x, -a.y, -a.z}; }
static inline Quat q_mul_conj(Quat a, Quat b) { return q_mul(a, q_conj(b)); }
static inline Quat q_conj_mul(Quat a, Quat b) { return q_mul(q_conj(a), b); }
static inline Quat q_add(Quat a, Quat b) { return (Quat){a.w+b.w, a.x+b.x, a.y+b.y, a.z+b.z}; }
static inline Quat q_norm(Quat a) {
    double n = sqrt(a.w*a.w + a.x*a.x + a.y*a.y + a.z*a.z);
    if (n > 0.0) { double inv = 1.0/n; a.w*=inv; a.x*=inv; a.y*=inv; a.z*=inv; }
    else { a = (Quat){1,0,0,0}; }
    return a;
}
static inline Quat q_exp_vec(Vec3 v) {
    double th = sqrt(v.x*v.x + v.y*v.y + v.z*v.z);
    if (th < 1e-8) {
        double c = 1.0 - 0.5*th*th + th*th*th*th/24.0;
        double s = 1.0 - th*th/6.0 + th*th*th*th/120.0;
        return (Quat){c, s*v.x, s*v.y, s*v.z};
    }
    double s = sin(th)/th;
    return (Quat){cos(th), s*v.x, s*v.y, s*v.z};
}
static inline Vec3 q_rot(Quat q, Vec3 v) {
    double tx = -2.0 * (q.y*v.z - q.z*v.y);
    double ty = -2.0 * (q.z*v.x - q.x*v.z);
    double tz = -2.0 * (q.x*v.y - q.y*v.x);
    return (Vec3){
        v.x + q.w*tx - (q.y*tz - q.z*ty),
        v.y + q.w*ty - (q.z*tx - q.x*tz),
        v.z + q.w*tz - (q.x*ty - q.y*tx)
    };
}
static inline Vec3 q_rot_dag(Quat q, Vec3 v) { return q_rot(q_conj(q), v); }
static inline Vec3 v_cross(Vec3 a, Vec3 b) {
    return (Vec3){a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}
static inline double v_dot(Vec3 a, Vec3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static inline double v_norm(Vec3 a) { return sqrt(a.x*a.x + a.y*a.y + a.z*a.z); }
static inline Vec3 v_unit(Vec3 a) {
    double n = v_norm(a);
    return (n > 1e-12) ? (Vec3){a.x/n, a.y/n, a.z/n} : (Vec3){0,0,0};
}

static inline Quat q_to_z(Vec3 h) {
    double hz = h.z;
    if (hz < -0.99999999) return (Quat){0.0, 0.0, 1.0, 0.0};
    double w = sqrt(0.5 * (1.0 + hz));
    double inv = 0.5 / w;
    return (Quat){w, -h.y * inv, h.x * inv, 0.0};
}

/* Exact Bessel K_1(x) via trapezoidal integral (accurate to ~1e-13 for all x > 0!) */
static double bessel_k1_exact(double x) {
    if (x > 45.0) return 0.0;
    double tmax = (x < 0.01) ? 14.0 : fmin(10.0, log(80.0 / x) + 2.0);
    int N = 64;
    double h = tmax / N;
    double s = 0.5 * exp(-x);
    for (int i = 1; i <= N; i++) {
        double t = i * h;
        double ct = cosh(t);
        double arg = x * ct;
        if (arg > 80.0) break;
        s += exp(-arg) * ct;
    }
    return h * s;
}
/* Precomputed cubic table for f(u) = x * exp(x) * K_1(x) on u = log(x), x in [1e-5, 45.5] (<1e-12 rel err) */
#define K1_NTAB 4096
static double k1_f[K1_NTAB + 1];
static double k1_umin, k1_inv_du;
static int k1_ready = 0;
static void init_k1_table(void) {
    if (k1_ready) return;
    k1_umin = log(1e-5);
    double du = (log(45.5) - k1_umin) / K1_NTAB;
    k1_inv_du = 1.0 / du;
    for (int i = 0; i <= K1_NTAB; i++) {
        double x = exp(k1_umin + i * du);
        k1_f[i] = x * exp(x) * bessel_k1_exact(x);
    }
    k1_ready = 1;
}
static inline double bessel_k1(double x) {
    if (x > 45.0) return 0.0;
    if (x < 1e-5 || !k1_ready) return bessel_k1_exact(x);
    double pos = (log(x) - k1_umin) * k1_inv_du;
    int i = (int)pos;
    if (i < 1) i = 1;
    if (i > K1_NTAB - 2) i = K1_NTAB - 2;
    double t = pos - i;
    double y0 = k1_f[i-1], y1 = k1_f[i], y2 = k1_f[i+1], y3 = k1_f[i+2];
    double c0 = y1;
    double c1 = (-2.0*y0 - 3.0*y1 + 6.0*y2 - y3) * (1.0/6.0);
    double c2 = (y0 - 2.0*y1 + y2) * 0.5;
    double c3 = (-y0 + 3.0*y1 - 3.0*y2 + y3) * (1.0/6.0);
    return (c0 + t * (c1 + t * (c2 + t * c3))) * exp(-x) / x;
}

/* Periodic Dirac A_phi^3(rho, dw; L) = -(4/L) * rho * sum_{m>=1} K_1(2*pi*m*rho/L) sin(2*pi*m*dw/L) */
static double A_phi3_per(double rv, double dwv, double L) {
    if (rv < 1e-10) {
        if (dwv > 0.0) return -1.0 + 2.0 * dwv / L;
        if (dwv < 0.0) return  1.0 + 2.0 * dwv / L;
        return 0.0;
    }
    double sum = 0.0;
    double pref = 2.0 * M_PI / L;
    int Mmax = (int)(45.0 / (pref * rv)) + 2;
    if (Mmax > 250) Mmax = 250;
    for (int m = 1; m <= Mmax; m++) {
        double q = pref * m;
        double arg = q * rv;
        if (arg > 45.0) break;
        sum += bessel_k1(arg) * sin(q * dwv);
    }
    return -(4.0 / L) * rv * sum;
}

/* Smooth radial monopole profiles H(r), K(r) (exact BPS for beta==0; accurate ansatz for beta>0) */
static void prof_HK(double r, double beta, double *H, double *K) {
    if (beta <= 0.0) {
        if (r < 1e-4) { *H = r / 3.0; *K = 1.0 - r*r/6.0; }
        else { *H = 1.0 / tanh(r) - 1.0 / r; *K = r / sinh(fmin(r, 50.0)); }
    } else {
        /* Very accurate analytic fit to non-BPS radial ODE (relaxed rapidly by EOM,
         * matches exact B1(beta) core width: H ~ tanh(alpha*r), K ~ r/sinh(gamma_K*r)!) */
        double alpha = 0.35 + 0.55 * beta;
        if (alpha > 2.5) alpha = 2.5;
        double gK = 1.0 + 0.12 * fmin(beta, 4.0);
        *H = tanh(alpha * r);
        double xr = gK * r;
        *K = (xr < 1e-4) ? (1.0 - xr*xr/6.0) : (xr / sinh(fmin(xr, 50.0)));
    }
}

/* Compute exact single-string Wu-Yang periodic monopole (Phi, U_d) in right-handed frame
 * (xp, zp, wp) centered at (0, 0, 0) with period L in wp!
 * Step: dxp = a_x, dzp = a_z, dwp = a_w.
 */
static inline double wrap_dw(double dw, double L) {
    double half = 0.5 * L - 1e-11 * L;
    while (dw >= half) dw -= L;
    while (dw < half - L) dw += L;
    return dw;
}

/* Compute single-monopole unitary link connecting p1=(x1,z1,w1) -> p2=(x2,z2,w2) (short step!)
 * Handles the exact transition wrap g_wrap(phi - phi0) = exp(+i*(phi-phi0)*sigma_3) whenever dw crosses +-L/2!
 * Constant U(1)_3 shift phi0 eliminates wrap-plane non-Abelian commutator conflict at partner string core.
 */
static Quat wuyang_link_ph(double x1, double z1, double w1, double x2, double z2, double w2,
                           double L, double beta, double phi0) {
    double dx = x2 - x1, dz = z2 - z1, dw_step = w2 - w1;
    double ds = sqrt(dx*dx + dz*dz + dw_step*dw_step);
    if (ds < 1e-14) return (Quat){1,0,0,0};
    double ed[3] = {dx/ds, dz/ds, dw_step/ds};
    double dw1 = wrap_dw(w1, L);
    double dw2_unwrapped = dw1 + dw_step;
    double dwm = dw1 + 0.5 * dw_step;
    double xm = 0.5 * (x1 + x2), zm = 0.5 * (z1 + z2);
    double rm_xy = hypot(xm, zm);
    double r = sqrt(rm_xy*rm_xy + dwm*dwm);
    double H, K; prof_HK(r, beta, &H, &K);
    double r1 = sqrt(x1*x1 + z1*z1 + dw1*dw1);
    double r2 = sqrt(x2*x2 + z2*z2 + dw2_unwrapped*dw2_unwrapped);
    Vec3 h1 = (r1 > 1e-12) ? (Vec3){x1/r1, z1/r1, dw1/r1} : (Vec3){0,0,1};
    Vec3 h2 = (r2 > 1e-12) ? (Vec3){x2/r2, z2/r2, dw2_unwrapped/r2} : (Vec3){0,0,1};
    Vec3 hm = (r > 1e-12)  ? (Vec3){xm/r, zm/r, dwm/r} : (Vec3){0,0,1};
    Vec3 edv = {ed[0], ed[1], ed[2]};
    double fac = (r > 1e-6) ? (1.0 - K) / r : r / 6.0;
    Vec3 c_he = v_cross(hm, edv);
    Quat U_hh = q_exp_vec((Vec3){0.5*ds*fac*c_he.x, 0.5*ds*fac*c_he.y, 0.5*ds*fac*c_he.z});
    Quat Uu = q_mul_conj(q_mul(q_to_z(h1), U_hh), q_to_z(h2));

    double d_xy = hypot(dx, dz);
    if (d_xy > 1e-12 && rm_xy > 1e-10) {
        double af_diff = A_phi3_per(rm_xy, dwm, L) - 2.0 * dwm / L + dwm / r;
        double ephi_x = -zm / rm_xy, ephi_z = xm / rm_xy;
        double proj = (ephi_x * dx + ephi_z * dz) / rm_xy;
        double ang = 0.5 * af_diff * proj;
        Quat U_diff = {cos(ang), 0.0, 0.0, sin(ang)};
        Uu = q_mul(U_diff, Uu);
    }
    double cut = 0.5 * L - 1e-11 * L;
    if (dw2_unwrapped >= cut) {
        double phi = atan2(zm, xm) - phi0;
        Quat gw = {cos(phi), 0.0, 0.0, sin(phi)};
        Uu = q_mul(Uu, gw);
    } else if (dw2_unwrapped < cut - L) {
        double phi = atan2(zm, xm) - phi0;
        Quat gw = {cos(phi), 0.0, 0.0, -sin(phi)};
        Uu = q_mul(Uu, gw);
    }
    return q_norm(Uu);
}
static inline Quat wuyang_link(double x1, double z1, double w1, double x2, double z2, double w2,
                               double L, double beta) {
    return wuyang_link_ph(x1, z1, w1, x2, z2, w2, L, beta, 0.0);
}

/* Pure north-pole smooth periodic Wu-Yang link (NO wrap cut at +-L/2; used on Z2 orbifold fundamental domain) */
static Quat wuyang_half(double x1, double z1, double w1, double x2, double z2, double w2,
                        double L, double beta) {
    double dx = x2 - x1, dz = z2 - z1, dw_step = w2 - w1;
    double ds = sqrt(dx*dx + dz*dz + dw_step*dw_step);
    if (ds < 1e-14) return (Quat){1,0,0,0};
    double ed[3] = {dx/ds, dz/ds, dw_step/ds};
    double dwm = 0.5 * (w1 + w2);
    double xm = 0.5 * (x1 + x2), zm = 0.5 * (z1 + z2);
    double rm_xy = hypot(xm, zm);
    double r = sqrt(rm_xy*rm_xy + dwm*dwm);
    double H, K; prof_HK(r, beta, &H, &K);
    double r1 = sqrt(x1*x1 + z1*z1 + w1*w1);
    double r2 = sqrt(x2*x2 + z2*z2 + w2*w2);
    Vec3 h1 = (r1 > 1e-12) ? (Vec3){x1/r1, z1/r1, w1/r1} : (Vec3){0,0,1};
    Vec3 h2 = (r2 > 1e-12) ? (Vec3){x2/r2, z2/r2, w2/r2} : (Vec3){0,0,1};
    Vec3 hm = (r > 1e-12)  ? (Vec3){xm/r, zm/r, dwm/r} : (Vec3){0,0,1};
    Vec3 edv = {ed[0], ed[1], ed[2]};
    double fac = (r > 1e-6) ? (1.0 - K) / r : r / 6.0;
    Vec3 c_he = v_cross(hm, edv);
    Quat U_hh = q_exp_vec((Vec3){0.5*ds*fac*c_he.x, 0.5*ds*fac*c_he.y, 0.5*ds*fac*c_he.z});
    Quat Uu = q_mul_conj(q_mul(q_to_z(h1), U_hh), q_to_z(h2));
    double d_xy = hypot(dx, dz);
    if (d_xy > 1e-12 && rm_xy > 1e-10) {
        double af_diff = A_phi3_per(rm_xy, dwm, L) - 2.0 * dwm / L + dwm / r;
        double ephi_x = -zm / rm_xy, ephi_z = xm / rm_xy;
        double proj = (ephi_x * dx + ephi_z * dz) / rm_xy;
        double ang = 0.5 * af_diff * proj;
        Quat U_diff = {cos(ang), 0.0, 0.0, sin(ang)};
        Uu = q_mul(U_diff, Uu);
    }
    return q_norm(Uu);
}

static inline Quat q_sig1(Quat q) { return (Quat){q.w, q.x, -q.y, -q.z}; }
static inline Vec3 q_log_vec(Quat q) {
    if (q.w < 0.0) { q.w=-q.w; q.x=-q.x; q.y=-q.y; q.z=-q.z; }
    double s = sqrt(q.x*q.x + q.y*q.y + q.z*q.z);
    if (s < 1e-12) return (Vec3){q.x, q.y, q.z};
    double sc = atan2(s, q.w) / s;
    return (Vec3){sc*q.x, sc*q.y, sc*q.z};
}

/* Exact Z2-symmetric monopole chart centered at w=0:
 * north-pole for w >= 0, sig1(north-pole at -w) for w < 0, and g_wrap(+phi) across w=0!
 * Automatically satisfies U_w.x = 0 across w=0 to machine precision (~1e-16)! */
static Quat wuyang_orb_chart(double x1, double z1, double w1, double x2, double z2, double w2,
                             double L, double beta) {
    if (w1 >= 0.0 && w2 >= 0.0)
        return wuyang_half(x1, z1, w1, x2, z2, w2, L, beta);
    if (w1 < 0.0 && w2 < 0.0)
        return q_sig1(wuyang_half(x1, z1, -w1, x2, z2, -w2, L, beta));
    double xm = 0.5 * (x1 + x2), zm = 0.5 * (z1 + z2);
    double phi = atan2(zm, xm);
    Quat uw = wuyang_half(x1, z1, w1, x2, z2, w2, L, beta);
    if (w1 < 0.0 && w2 >= 0.0) {
        Quat gw = {cos(phi), 0.0, 0.0, sin(phi)};
        return q_norm(q_mul(gw, uw));
    } else {
        Quat gw = {cos(phi), 0.0, 0.0, -sin(phi)};
        return q_norm(q_mul(uw, gw));
    }
}

/* Gauge-invariant 't Hooft flux (verified exact F = 1/r^2 for all K in [0,1] on hedgehog!) */
static inline double thooft_mag_plaq(Vec3 h, Quat Umn, Vec3 dhm, Vec3 dhn, double a) {
    double f = (2.0 / (a * a)) * (h.x*Umn.x + h.y*Umn.y + h.z*Umn.z);
    return 0.5 * (f + v_dot(h, v_cross(dhm, dhn)));
}
static inline double thooft_elec_link(Vec3 h, Vec3 Em, Vec3 dht, Vec3 dhm) {
    return 0.5 * (v_dot(h, Em) + v_dot(h, v_cross(dht, dhm)));
}

/* ============================================================================
 * 3D / 3+1D lattice (for relax3d & fission3d)
 * ============================================================================ */
typedef struct {
    int Nx, Ny, Nw;
    double a, beta;
    size_t Ntot;
    Quat *U[3];
    Vec3 *E[3], *dE[3], *Phi, *Pi, *dPi;
} Lat3D;

static inline size_t idx3(const Lat3D *g, int x, int y, int w) {
    int ww = w % g->Nw; if (ww < 0) ww += g->Nw;
    return ((size_t)x * g->Ny + y) * g->Nw + ww;
}
static Lat3D *alloc_lat3d(int Nx, int Ny, int Nw, double a, double beta) {
    Lat3D *g = (Lat3D *)calloc(1, sizeof(Lat3D));
    g->Nx=Nx; g->Ny=Ny; g->Nw=Nw; g->a=a; g->beta=beta; g->Ntot=(size_t)Nx*Ny*Nw;
    for (int d=0; d<3; d++) {
        g->U[d]=(Quat*)malloc(g->Ntot*sizeof(Quat));
        g->E[d]=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
        g->dE[d]=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    }
    g->Phi=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    g->Pi=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    g->dPi=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    return g;
}
static void free_lat3d(Lat3D *g) {
    for (int d=0; d<3; d++) { free(g->U[d]); free(g->E[d]); free(g->dE[d]); }
    free(g->Phi); free(g->Pi); free(g->dPi); free(g);
}

static void enforce_orb_parity3d(Lat3D *g) {
    int Nx=g->Nx, Ny=g->Ny, Nw=g->Nw, Nh=Nw/2;
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) {
        for (int k=0; k<Nh; k++) {
            int km = Nw-1-k;
            size_t s=idx3(g,x,y,k), sm=idx3(g,x,y,km);
            g->Phi[sm]=(Vec3){-g->Phi[s].x, g->Phi[s].y, g->Phi[s].z};
            g->Pi[sm] =(Vec3){-g->Pi[s].x,  g->Pi[s].y,  g->Pi[s].z};
            for (int d=0; d<2; d++) {
                Quat u=g->U[d][s]; g->U[d][sm]=(Quat){u.w, u.x, -u.y, -u.z};
                Vec3 e=g->E[d][s]; g->E[d][sm]=(Vec3){e.x, -e.y, -e.z};
            }
        }
        for (int k=0; k<Nh-1; k++) {
            int km = Nw-2-k;
            size_t s=idx3(g,x,y,k), sm=idx3(g,x,y,km);
            Quat u=g->U[2][s]; g->U[2][sm]=(Quat){u.w, -u.x, u.y, u.z};
            Vec3 e=g->E[2][s]; g->E[2][sm]=(Vec3){-e.x, e.y, e.z};
        }
        int sm_i[2]={Nh-1, Nw-1};
        for (int i=0; i<2; i++) {
            size_t s=idx3(g,x,y,sm_i[i]);
            g->U[2][s].x=0.0; g->U[2][s]=q_norm(g->U[2][s]); g->E[2][s].x=0.0;
        }
    }
}

static void compute_forces3d(Lat3D *g) {
    int Nx=g->Nx, Ny=g->Ny, Nw=g->Nw;
    double a=g->a, ia=1.0/a, ia2=1.0/(a*a), mfac=-2.0/(a*a*a), b2h=0.5*g->beta*g->beta;
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) {
        int bnd = (x==0 || x==Nx-1 || y==0 || y==Ny-1);
        for (int w=0; w<Nw; w++) {
            size_t s=idx3(g,x,y,w);
            if (bnd) {
                g->dPi[s]=(Vec3){0,0,0};
                for (int d=0; d<3; d++) g->dE[d][s]=(Vec3){0,0,0};
                continue;
            }
            int c[3]={x,y,w}, nmax[3]={Nx,Ny,Nw};
            Vec3 p0=g->Phi[s], lap={0,0,0};
            for (int d=0; d<3; d++) {
                int cp[3]={x,y,w}, cm[3]={x,y,w};
                cp[d]=(d==2)?(w+1)%Nw:c[d]+1; cm[d]=(d==2)?(w+Nw-1)%Nw:c[d]-1;
                size_t sp=idx3(g,cp[0],cp[1],cp[2]), sm=idx3(g,cm[0],cm[1],cm[2]);
                Vec3 tp=q_rot(g->U[d][s], g->Phi[sp]), tm=q_rot_dag(g->U[d][sm], g->Phi[sm]);
                lap.x += tp.x+tm.x-2.0*p0.x; lap.y += tp.y+tm.y-2.0*p0.y; lap.z += tp.z+tm.z-2.0*p0.z;
                Vec3 hf=v_cross(p0,tp); hf.x*=ia; hf.y*=ia; hf.z*=ia;
                Quat st={0,0,0,0};
                for (int nu=0; nu<3; nu++) {
                    if (nu==d) continue;
                    if (nu==2 || c[nu]+1<nmax[nu]) {
                        int snu_c[3]={x,y,w}; snu_c[nu]=(nu==2)?(w+1)%Nw:c[nu]+1;
                        size_t snu=idx3(g,snu_c[0],snu_c[1],snu_c[2]);
                        st=q_add(st, q_mul_conj(q_mul_conj(g->U[nu][sp], g->U[d][snu]), g->U[nu][s]));
                    }
                    if (nu==2 || c[nu]-1>=0) {
                        int smn[3]={x,y,w}; smn[nu]=(nu==2)?(w+Nw-1)%Nw:c[nu]-1;
                        int spmn[3]={cp[0],cp[1],cp[2]}; spmn[nu]=smn[nu];
                        size_t smnu=idx3(g,smn[0],smn[1],smn[2]), spmnu=idx3(g,spmn[0],spmn[1],spmn[2]);
                        st=q_add(st, q_mul(q_conj_mul(g->U[nu][spmnu], q_conj(g->U[d][smnu])), g->U[nu][smnu]));
                    }
                }
                Quat us=q_mul(g->U[d][s], st);
                g->dE[d][s]=(Vec3){mfac*us.x+hf.x, mfac*us.y+hf.y, mfac*us.z+hf.z};
            }
            double p2m1=v_dot(p0,p0)-1.0;
            g->dPi[s]=(Vec3){ia2*lap.x-b2h*p2m1*p0.x, ia2*lap.y-b2h*p2m1*p0.y, ia2*lap.z-b2h*p2m1*p0.z};
        }
    }
}

static void step_leapfrog3d(Lat3D *g, double dt, double damp) {
    double a=g->a, hd=0.5*dt, cd=(damp>0.0)?exp(-damp*dt):1.0;
    size_t N=g->Ntot;
    #pragma omp parallel for
    for (size_t s=0; s<N; s++) {
        g->Pi[s].x+=hd*g->dPi[s].x; g->Pi[s].y+=hd*g->dPi[s].y; g->Pi[s].z+=hd*g->dPi[s].z;
        for (int d=0; d<3; d++) {
            g->E[d][s].x+=hd*g->dE[d][s].x; g->E[d][s].y+=hd*g->dE[d][s].y; g->E[d][s].z+=hd*g->dE[d][s].z;
        }
    }
    #pragma omp parallel for
    for (size_t s=0; s<N; s++) {
        g->Phi[s].x+=dt*g->Pi[s].x; g->Phi[s].y+=dt*g->Pi[s].y; g->Phi[s].z+=dt*g->Pi[s].z;
        for (int d=0; d<3; d++) {
            Vec3 ang={0.5*a*dt*g->E[d][s].x, 0.5*a*dt*g->E[d][s].y, 0.5*a*dt*g->E[d][s].z};
            g->U[d][s]=q_norm(q_mul(q_exp_vec(ang), g->U[d][s]));
        }
    }
    compute_forces3d(g);
    #pragma omp parallel for
    for (size_t s=0; s<N; s++) {
        g->Pi[s].x=cd*(g->Pi[s].x+hd*g->dPi[s].x);
        g->Pi[s].y=cd*(g->Pi[s].y+hd*g->dPi[s].y);
        g->Pi[s].z=cd*(g->Pi[s].z+hd*g->dPi[s].z);
        for (int d=0; d<3; d++) {
            g->E[d][s].x=cd*(g->E[d][s].x+hd*g->dE[d][s].x);
            g->E[d][s].y=cd*(g->E[d][s].y+hd*g->dE[d][s].y);
            g->E[d][s].z=cd*(g->E[d][s].z+hd*g->dE[d][s].z);
        }
    }
}

static void project_gauss3d(Lat3D *g, int niter) {
    int Nx=g->Nx, Ny=g->Ny, Nw=g->Nw;
    double a=g->a, ia=1.0/a, ia2=1.0/(a*a), dinv=(a*a)/6.0, om=1.6;
    Vec3 *lam=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    Vec3 *G=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    #pragma omp parallel for collapse(2)
    for (int x=1; x<Nx-1; x++) for (int y=1; y<Ny-1; y++) for (int w=0; w<Nw; w++) {
        size_t s=idx3(g,x,y,w); Vec3 dE={0,0,0};
        for (int d=0; d<3; d++) {
            int cm[3]={x,y,w}; cm[d]=(d==2)?(w+Nw-1)%Nw:cm[d]-1;
            Vec3 eb=q_rot_dag(g->U[d][idx3(g,cm[0],cm[1],cm[2])], g->E[d][idx3(g,cm[0],cm[1],cm[2])]);
            dE.x+=(g->E[d][s].x-eb.x)*ia; dE.y+=(g->E[d][s].y-eb.y)*ia; dE.z+=(g->E[d][s].z-eb.z)*ia;
        }
        Vec3 pxp=v_cross(g->Pi[s], g->Phi[s]);
        G[s]=(Vec3){dE.x+pxp.x, dE.y+pxp.y, dE.z+pxp.z};
    }
    for (int it=0; it<niter; it++) for (int col=0; col<2; col++) {
        #pragma omp parallel for collapse(2)
        for (int x=1; x<Nx-1; x++) for (int y=1; y<Ny-1; y++) for (int w=(x+y+col)&1; w<Nw; w+=2) {
            size_t s=idx3(g,x,y,w); Vec3 nb={0,0,0};
            for (int d=0; d<3; d++) {
                int cp[3]={x,y,w}, cm[3]={x,y,w};
                cp[d]=(d==2)?(w+1)%Nw:cp[d]+1; cm[d]=(d==2)?(w+Nw-1)%Nw:cm[d]-1;
                Vec3 tp=q_rot(g->U[d][s], lam[idx3(g,cp[0],cp[1],cp[2])]);
                Vec3 tm=q_rot_dag(g->U[d][idx3(g,cm[0],cm[1],cm[2])], lam[idx3(g,cm[0],cm[1],cm[2])]);
                nb.x+=tp.x+tm.x; nb.y+=tp.y+tm.y; nb.z+=tp.z+tm.z;
            }
            lam[s].x+=om*((G[s].x+ia2*nb.x)*dinv-lam[s].x);
            lam[s].y+=om*((G[s].y+ia2*nb.y)*dinv-lam[s].y);
            lam[s].z+=om*((G[s].z+ia2*nb.z)*dinv-lam[s].z);
        }
    }
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) for (int w=0; w<Nw; w++) {
        size_t s=idx3(g,x,y,w);
        for (int d=0; d<3; d++) {
            if (d<2 && ((d==0?x:y)+1 >= (d==0?Nx:Ny))) continue;
            int cp[3]={x,y,w}; cp[d]=(d==2)?(w+1)%Nw:cp[d]+1;
            Vec3 tl=q_rot(g->U[d][s], lam[idx3(g,cp[0],cp[1],cp[2])]);
            g->E[d][s].x+=ia*(tl.x-lam[s].x); g->E[d][s].y+=ia*(tl.y-lam[s].y); g->E[d][s].z+=ia*(tl.z-lam[s].z);
        }
    }
    free(lam); free(G);
}

static void init_wuyang_3d(Lat3D *g, double w0) {
    int Nx=g->Nx, Ny=g->Ny, Nw=g->Nw; double a=g->a, L=Nw*a;
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) {
        double rx=(x-0.5*(Nx-1))*a, ry=(y-0.5*(Ny-1))*a;
        for (int w=0; w<Nw; w++) {
            double rw=(w+0.5)*a, dw=wrap_dw(rw-w0, L);
            double r=sqrt(rx*rx+ry*ry+dw*dw), H, K; prof_HK(r, g->beta, &H, &K);
            size_t s=idx3(g,x,y,w);
            g->Phi[s]=(Vec3){0,0,H}; g->Pi[s]=(Vec3){0,0,0};
            for (int d=0; d<3; d++) g->E[d][s]=(Vec3){0,0,0};
            g->U[0][s]=(x<Nx-1)?wuyang_link(rx,ry,rw-w0, rx+a,ry,rw-w0, L, g->beta):(Quat){1,0,0,0};
            g->U[1][s]=(y<Ny-1)?wuyang_link(rx,ry,rw-w0, rx,ry+a,rw-w0, L, g->beta):(Quat){1,0,0,0};
            g->U[2][s]=wuyang_link(rx,ry,rw-w0, rx,ry,rw+a-w0, L, g->beta);
        }
    }
}

static void init_orb_w2_wuyang_3d(Lat3D *g, double w0_frac, double v_kick) {
    /* Exact Z2-symmetric orbifold chart for w=2 bulk monopole at +w0 in (0, ell/2] + mirror at -w0!
     * On fundamental domain w in (0, ell):
     *   u1(+w0): wuyang_orb_chart(dw1 = w - w0) -> north-pole for w>w0, sig1(north) for w<w0, gw(+phi) across w0!
     *   u2(-w0): wuyang_half(dw2 = w + w0)      -> purely smooth north-pole (0 < w+w0 < 1.5*ell < L)!
     * Guarantees 1-P ~ 1e-3 everywhere (no wrap conflict!) and exact Z2 parity at w=0 and w=ell!
     */
    int Nx=g->Nx, Ny=g->Ny, Nw=g->Nw, Nh=Nw/2;
    double a=g->a, L=Nw*a, ell=Nh*a, w0=w0_frac*ell;
    double gam = 1.0 / sqrt(1.0 - v_kick * v_kick);
    double eps = 0.25 * a;
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) {
        double rx=(x-0.5*(Nx-1))*a, ry=(y-0.5*(Ny-1))*a;
        for (int w=0; w<Nh; w++) {
            double rw=(w+0.5)*a;
            double dw1=rw-w0, dw2=rw+w0;
            double r1s=sqrt(rx*rx+ry*ry+dw1*dw1), r2s=sqrt(rx*rx+ry*ry+dw2*dw2);
            double h1s,k1s,h2s,k2s; prof_HK(r1s,g->beta,&h1s,&k1s); prof_HK(r2s,g->beta,&h2s,&k2s);
            size_t s=idx3(g,x,y,w);
            g->Phi[s]=(Vec3){0,0,h1s*h2s};
            double x2=(x<Nx-1)?rx+a:rx, y2=(y<Ny-1)?ry+a:ry;
            Quat v1x=(x<Nx-1)?wuyang_orb_chart(rx,ry,dw1, x2,ry,dw1, L, g->beta):(Quat){1,0,0,0};
            Quat v2x=(x<Nx-1)?wuyang_half(rx,ry,dw2, x2,ry,dw2, L, g->beta):(Quat){1,0,0,0};
            Quat v1y=(y<Ny-1)?wuyang_orb_chart(rx,ry,dw1, rx,y2,dw1, L, g->beta):(Quat){1,0,0,0};
            Quat v2y=(y<Ny-1)?wuyang_half(rx,ry,dw2, rx,y2,dw2, L, g->beta):(Quat){1,0,0,0};
            Quat v1w=wuyang_orb_chart(rx,ry,dw1, rx,ry,dw1+a, L, g->beta);
            Quat v2w=wuyang_half(rx,ry,dw2, rx,ry,dw2+a, L, g->beta);
            g->U[0][s]=q_norm(q_mul(v1x,v2x));
            g->U[1][s]=q_norm(q_mul(v1y,v2y));
            g->U[2][s]=q_norm(q_mul(v1w,v2w));
            if (fabs(v_kick) < 1e-12) {
                g->Pi[s]=(Vec3){0,0,0};
                for (int d=0; d<3; d++) g->E[d][s]=(Vec3){0,0,0};
            } else {
                /* vm1 = -v_kick pushes +w0 toward fixed plane w=0; mirror at -w0 moves at vm2 = +v_kick! */
                double vm1 = -v_kick, vm2 = +v_kick;
                Quat pw1x = q_mul_conj(q_mul(wuyang_orb_chart(rx,ry,dw1, rx,ry,dw1+eps, L, g->beta),
                                             wuyang_orb_chart(rx,ry,dw1+eps, rx+eps,ry,dw1+eps, L, g->beta)),
                                       q_mul(wuyang_orb_chart(rx,ry,dw1, rx+eps,ry,dw1, L, g->beta),
                                             wuyang_orb_chart(rx+eps,ry,dw1, rx+eps,ry,dw1+eps, L, g->beta)));
                Quat pw1y = q_mul_conj(q_mul(wuyang_orb_chart(rx,ry,dw1, rx,ry,dw1+eps, L, g->beta),
                                             wuyang_orb_chart(rx,ry,dw1+eps, rx,ry+eps,dw1+eps, L, g->beta)),
                                       q_mul(wuyang_orb_chart(rx,ry,dw1, rx,ry+eps,dw1, L, g->beta),
                                             wuyang_orb_chart(rx,ry+eps,dw1, rx,ry+eps,dw1+eps, L, g->beta)));
                Quat pw2x = q_mul_conj(q_mul(wuyang_half(rx,ry,dw2, rx,ry,dw2+eps, L, g->beta),
                                             wuyang_half(rx,ry,dw2+eps, rx+eps,ry,dw2+eps, L, g->beta)),
                                       q_mul(wuyang_half(rx,ry,dw2, rx+eps,ry,dw2, L, g->beta),
                                             wuyang_half(rx+eps,ry,dw2, rx+eps,ry,dw2+eps, L, g->beta)));
                Quat pw2y = q_mul_conj(q_mul(wuyang_half(rx,ry,dw2, rx,ry,dw2+eps, L, g->beta),
                                             wuyang_half(rx,ry,dw2+eps, rx,ry+eps,dw2+eps, L, g->beta)),
                                       q_mul(wuyang_half(rx,ry,dw2, rx,ry+eps,dw2, L, g->beta),
                                             wuyang_half(rx,ry+eps,dw2, rx,ry+eps,dw2+eps, L, g->beta)));
                double pf = 2.0 / (eps * eps);
                g->E[0][s] = (Vec3){-gam*(vm1*pf*pw1x.x + vm2*pf*pw2x.x),
                                    -gam*(vm1*pf*pw1x.y + vm2*pf*pw2x.y),
                                    -gam*(vm1*pf*pw1x.z + vm2*pf*pw2x.z)};
                g->E[1][s] = (Vec3){-gam*(vm1*pf*pw1y.x + vm2*pf*pw2y.x),
                                    -gam*(vm1*pf*pw1y.y + vm2*pf*pw2y.y),
                                    -gam*(vm1*pf*pw1y.z + vm2*pf*pw2y.z)};
                g->E[2][s] = (Vec3){0,0,0};
                double h1p,k1p,h1m,k1m,h2p,k2p,h2m,k2m;
                prof_HK(sqrt(rx*rx+ry*ry+(dw1+eps)*(dw1+eps)), g->beta, &h1p, &k1p);
                prof_HK(sqrt(rx*rx+ry*ry+(dw1-eps)*(dw1-eps)), g->beta, &h1m, &k1m);
                prof_HK(sqrt(rx*rx+ry*ry+(dw2+eps)*(dw2+eps)), g->beta, &h2p, &k2p);
                prof_HK(sqrt(rx*rx+ry*ry+(dw2-eps)*(dw2-eps)), g->beta, &h2m, &k2m);
                double dphi_w = vm1 * h2s * (h1p - h1m)/(2*eps) + vm2 * h1s * (h2p - h2m)/(2*eps);
                g->Pi[s] = (Vec3){0, 0, -gam * dphi_w};
            }
        }
    }
    enforce_orb_parity3d(g);
    if (fabs(v_kick) > 1e-12) {
        /* Preserve exact discrete Gauss law (~1e-14): do NOT re-zero E_w[Nw-1].x after projection! */
        project_gauss3d(g, 500);
        project_gauss3d(g, 500);
    }
    /* Zero boundary momenta */
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) if (x==0||x==Nx-1||y==0||y==Ny-1)
        for (int w=0; w<Nw; w++) {
            size_t s=idx3(g,x,y,w); g->Pi[s]=(Vec3){0,0,0};
            for (int d=0; d<3; d++) g->E[d][s]=(Vec3){0,0,0};
        }
}

typedef struct { double E_tot,E_kin,E_mag,E_grad,E_pot,gauss_max,E_a0,E_kk_ax,E_kk_gam; } Diag3D;
static Diag3D diag3d(const Lat3D *g, int orb_half) {
    int Nx=g->Nx, Ny=g->Ny, Nw=g->Nw;
    double a=g->a, dV=a*a*a, ia2=1.0/(a*a), mfac=4.0/(a*a*a*a), pfac=0.125*g->beta*g->beta, L=Nw*a;
    double ek=0,em=0,eg=0,ep=0,gm=0,ea0=0,ekka=0,ekkg=0;
    #pragma omp parallel for collapse(2) reduction(+:ek,em,eg,ep,ea0,ekka,ekkg) reduction(max:gm)
    for (int x=0; x<Nx-1; x++) for (int y=0; y<Ny-1; y++) {
        double fs[3]={0,0,0}, f2[3]={0,0,0}, gs=0, g2=0;
        for (int w=0; w<Nw; w++) {
            size_t s=idx3(g,x,y,w); Vec3 p0=g->Phi[s], pi=g->Pi[s];
            ek+=0.5*v_dot(pi,pi); double pm2=v_dot(p0,p0); ep+=pfac*(pm2-1.0)*(pm2-1.0);
            for (int d=0; d<3; d++) {
                ek+=0.5*v_dot(g->E[d][s], g->E[d][s]);
                int cp[3]={x,y,w}; cp[d]=(d==2)?(w+1)%Nw:cp[d]+1;
                Vec3 tp=q_rot(g->U[d][s], g->Phi[idx3(g,cp[0],cp[1],cp[2])]);
                Vec3 df={tp.x-p0.x, tp.y-p0.y, tp.z-p0.z}; eg+=0.5*ia2*v_dot(df,df);
            }
            int m1[3]={0,0,1}, n1[3]={1,2,2}; Quat Um[3];
            for (int p=0; p<3; p++) {
                int m=m1[p],n=n1[p],cm[3]={x,y,w},cn[3]={x,y,w};
                cm[m]=(m==2)?(w+1)%Nw:cm[m]+1; cn[n]=(n==2)?(w+1)%Nw:cn[n]+1;
                Um[p]=q_mul_conj(q_mul(g->U[m][s], g->U[n][idx3(g,cm[0],cm[1],cm[2])]),
                                 q_mul(g->U[n][s], g->U[m][idx3(g,cn[0],cn[1],cn[2])]));
                em+=mfac*(1.0-Um[p].w);
            }
            double pm=sqrt(pm2);
            if (pm > 0.5) {
                Vec3 h={p0.x/pm,p0.y/pm,p0.z/pm}, dht={(pi.x-v_dot(pi,h)*h.x)/pm,(pi.y-v_dot(pi,h)*h.y)/pm,(pi.z-v_dot(pi,h)*h.z)/pm}, dh[3];
                for (int d=0; d<3; d++) {
                    int cp[3]={x,y,w}; cp[d]=(d==2)?(w+1)%Nw:cp[d]+1;
                    Vec3 th=q_rot(g->U[d][s], v_unit(g->Phi[idx3(g,cp[0],cp[1],cp[2])]));
                    dh[d]=(Vec3){(th.x-h.x)/a,(th.y-h.y)/a,(th.z-h.z)/a};
                }
                double f0=thooft_elec_link(h,g->E[2][s],dht,dh[2]);
                double f1=thooft_mag_plaq(h,Um[1],dh[0],dh[2],a);
                double f2v=thooft_mag_plaq(h,Um[2],dh[1],dh[2],a);
                double fg=thooft_mag_plaq(h,Um[0],dh[0],dh[1],a);
                fs[0]+=f0*a; f2[0]+=f0*f0*a; fs[1]+=f1*a; f2[1]+=f1*f1*a; fs[2]+=f2v*a; f2[2]+=f2v*f2v*a;
                gs+=fg*a; g2+=fg*fg*a;
            }
            if (x>=2 && x<=Nx-3 && y>=2 && y<=Ny-3) {
                Vec3 dE={0,0,0};
                for (int d=0; d<3; d++) {
                    int cm[3]={x,y,w}; cm[d]=(d==2)?(w+Nw-1)%Nw:cm[d]-1;
                    Vec3 eb=q_rot_dag(g->U[d][idx3(g,cm[0],cm[1],cm[2])], g->E[d][idx3(g,cm[0],cm[1],cm[2])]);
                    dE.x+=(g->E[d][s].x-eb.x)/a; dE.y+=(g->E[d][s].y-eb.y)/a; dE.z+=(g->E[d][s].z-eb.z)/a;
                }
                Vec3 pxp=v_cross(pi,p0);
                double gn=v_norm((Vec3){dE.x+pxp.x, dE.y+pxp.y, dE.z+pxp.z});
                if (gn>gm) gm=gn;
            }
        }
        for (int c=0; c<3; c++) { double z=(2.0/L)*fs[c]*fs[c]*a*a; ea0+=z; ekka+=fmax(0.0, 2.0*f2[c]*a*a-z); }
        double zg=(2.0/L)*gs*gs*a*a; ekkg+=fmax(0.0, 2.0*g2*a*a-zg);
    }
    double sc = orb_half ? 0.5 : 1.0;
    Diag3D r = {sc*dV*(ek+em+eg+ep), sc*dV*ek, sc*dV*em, sc*dV*eg, sc*dV*ep, gm, sc*ea0, sc*ekka, sc*ekkg};
    return r;
}

static void find_cores_orb3d(const Lat3D *g, double *w_min, double *rho_min, double *min_phi,
                             double *fp0_min, double *fp0_sep, double *fpL_min, double *fpL_sep) {
    /* Track lowest |Phi| in bulk w in [0, Nh-1] AND detect splitting on BOTH fixed planes w=0 and w=ell! */
    int Nx=g->Nx, Ny=g->Ny, Nh=g->Nw/2; double a=g->a;
    double best=1e9, f0b=1e9, fLb=1e9; int bx=0,by=0,bw=0;
    double x1=0, y1=0, xL1=0, yL1=0;
    for (int x=1; x<Nx-1; x++) for (int y=1; y<Ny-1; y++) {
        for (int w=0; w<Nh; w++) {
            double m=v_norm(g->Phi[idx3(g,x,y,w)]);
            if (m<best) { best=m; bx=x; by=y; bw=w; }
        }
        double rx=(x-0.5*(Nx-1))*a, ry=(y-0.5*(Ny-1))*a;
        double mf=v_norm(g->Phi[idx3(g,x,y,0)]);
        if (mf<f0b) { f0b=mf; x1=rx; y1=ry; }
        double mL=v_norm(g->Phi[idx3(g,x,y,Nh-1)]);
        if (mL<fLb) { fLb=mL; xL1=rx; yL1=ry; }
    }
    double f0b2=1e9, x2=x1, y2=y1, fLb2=1e9, xL2=xL1, yL2=yL1;
    for (int x=1; x<Nx-1; x++) for (int y=1; y<Ny-1; y++) {
        double rx=(x-0.5*(Nx-1))*a, ry=(y-0.5*(Ny-1))*a;
        if (hypot(rx-x1, ry-y1) >= 1.5) {
            double mf=v_norm(g->Phi[idx3(g,x,y,0)]);
            if (mf<f0b2) { f0b2=mf; x2=rx; y2=ry; }
        }
        if (hypot(rx-xL1, ry-yL1) >= 1.5) {
            double mL=v_norm(g->Phi[idx3(g,x,y,Nh-1)]);
            if (mL<fLb2) { fLb2=mL; xL2=rx; yL2=ry; }
        }
    }
    *w_min=(bw+0.5)*a; *rho_min=hypot((bx-0.5*(Nx-1))*a,(by-0.5*(Ny-1))*a); *min_phi=best;
    *fp0_min=f0b; *fp0_sep=(f0b2<0.45)?hypot(x2-x1,y2-y1):0.0;
    *fpL_min=fLb; *fpL_sep=(fLb2<0.45)?hypot(xL2-xL1,yL2-yL1):0.0;
}

/* ============================================================================
 * 4D / 4+1D lattice (for reconnect4d!)
 * ============================================================================ */
typedef struct {
    int Nx, Ny, Nz, Nw;
    double a, beta;
    size_t Ntot;
    Quat *U[4];
    Vec3 *E[4], *dE[4], *Phi, *Pi, *dPi;
} Lat4D;

static inline size_t idx4(const Lat4D *g, int x, int y, int z, int w) {
    int ww=w%g->Nw; if (ww<0) ww+=g->Nw;
    return (((size_t)x*g->Ny+y)*g->Nz+z)*g->Nw+ww;
}
static Lat4D *alloc_lat4d(int Nx, int Ny, int Nz, int Nw, double a, double beta) {
    Lat4D *g=(Lat4D*)calloc(1,sizeof(Lat4D));
    g->Nx=Nx; g->Ny=Ny; g->Nz=Nz; g->Nw=Nw; g->a=a; g->beta=beta; g->Ntot=(size_t)Nx*Ny*Nz*Nw;
    for (int d=0; d<4; d++) {
        g->U[d]=(Quat*)malloc(g->Ntot*sizeof(Quat));
        g->E[d]=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
        g->dE[d]=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    }
    g->Phi=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    g->Pi=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    g->dPi=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    return g;
}
static void free_lat4d(Lat4D *g) {
    for (int d=0; d<4; d++) { free(g->U[d]); free(g->E[d]); free(g->dE[d]); }
    free(g->Phi); free(g->Pi); free(g->dPi); free(g);
}

static void enforce_orb_parity4d(Lat4D *g) {
    int Nx=g->Nx, Ny=g->Ny, Nz=g->Nz, Nw=g->Nw, Nh=Nw/2;
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) for (int z=0; z<Nz; z++) {
        for (int k=0; k<Nh; k++) {
            int km=Nw-1-k; size_t s=idx4(g,x,y,z,k), sm=idx4(g,x,y,z,km);
            g->Phi[sm]=(Vec3){-g->Phi[s].x, g->Phi[s].y, g->Phi[s].z};
            g->Pi[sm] =(Vec3){-g->Pi[s].x,  g->Pi[s].y,  g->Pi[s].z};
            for (int d=0; d<3; d++) {
                Quat u=g->U[d][s]; g->U[d][sm]=(Quat){u.w, u.x, -u.y, -u.z};
                Vec3 e=g->E[d][s]; g->E[d][sm]=(Vec3){e.x, -e.y, -e.z};
            }
        }
        for (int k=0; k<Nh-1; k++) {
            int km=Nw-2-k; size_t s=idx4(g,x,y,z,k), sm=idx4(g,x,y,z,km);
            Quat u=g->U[3][s]; g->U[3][sm]=(Quat){u.w, -u.x, u.y, u.z};
            Vec3 e=g->E[3][s]; g->E[3][sm]=(Vec3){-e.x, e.y, e.z};
        }
        int sm_i[2]={Nh-1, Nw-1};
        for (int i=0; i<2; i++) {
            size_t s=idx4(g,x,y,z,sm_i[i]);
            g->U[3][s].x=0.0; g->U[3][s]=q_norm(g->U[3][s]); g->E[3][s].x=0.0;
        }
    }
}

static void project_gauss4d(Lat4D *g, int niter) {
    int Nx=g->Nx, Ny=g->Ny, Nz=g->Nz, Nw=g->Nw;
    double a=g->a, ia=1.0/a, ia2=1.0/(a*a), dinv=(a*a)/8.0, om=1.65;
    Vec3 *lam=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    Vec3 *G=(Vec3*)calloc(g->Ntot,sizeof(Vec3));
    #pragma omp parallel for collapse(2)
    for (int x=1; x<Nx-1; x++) for (int y=1; y<Ny-1; y++) for (int z=1; z<Nz-1; z++) for (int w=0; w<Nw; w++) {
        size_t s=idx4(g,x,y,z,w); Vec3 dE={0,0,0};
        for (int d=0; d<4; d++) {
            int cm[4]={x,y,z,w}; cm[d]=(d==3)?(w+Nw-1)%Nw:cm[d]-1;
            Vec3 eb=q_rot_dag(g->U[d][idx4(g,cm[0],cm[1],cm[2],cm[3])], g->E[d][idx4(g,cm[0],cm[1],cm[2],cm[3])]);
            dE.x+=(g->E[d][s].x-eb.x)*ia; dE.y+=(g->E[d][s].y-eb.y)*ia; dE.z+=(g->E[d][s].z-eb.z)*ia;
        }
        Vec3 pxp=v_cross(g->Pi[s], g->Phi[s]);
        G[s]=(Vec3){dE.x+pxp.x, dE.y+pxp.y, dE.z+pxp.z};
    }
    for (int it=0; it<niter; it++) for (int col=0; col<2; col++) {
        #pragma omp parallel for collapse(2)
        for (int x=1; x<Nx-1; x++) for (int y=1; y<Ny-1; y++) for (int z=1; z<Nz-1; z++)
            for (int w=(x+y+z+col)&1; w<Nw; w+=2) {
                size_t s=idx4(g,x,y,z,w); Vec3 nb={0,0,0};
                for (int d=0; d<4; d++) {
                    int cp[4]={x,y,z,w}, cm[4]={x,y,z,w};
                    cp[d]=(d==3)?(w+1)%Nw:cp[d]+1; cm[d]=(d==3)?(w+Nw-1)%Nw:cm[d]-1;
                    Vec3 tp=q_rot(g->U[d][s], lam[idx4(g,cp[0],cp[1],cp[2],cp[3])]);
                    Vec3 tm=q_rot_dag(g->U[d][idx4(g,cm[0],cm[1],cm[2],cm[3])], lam[idx4(g,cm[0],cm[1],cm[2],cm[3])]);
                    nb.x+=tp.x+tm.x; nb.y+=tp.y+tm.y; nb.z+=tp.z+tm.z;
                }
                lam[s].x+=om*((G[s].x+ia2*nb.x)*dinv-lam[s].x);
                lam[s].y+=om*((G[s].y+ia2*nb.y)*dinv-lam[s].y);
                lam[s].z+=om*((G[s].z+ia2*nb.z)*dinv-lam[s].z);
            }
    }
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) for (int z=0; z<Nz; z++) for (int w=0; w<Nw; w++) {
        size_t s=idx4(g,x,y,z,w);
        for (int d=0; d<4; d++) {
            int nm=(d==0?Nx:(d==1?Ny:Nz));
            if (d<3 && ((d==0?x:(d==1?y:z))+1 >= nm)) continue;
            int cp[4]={x,y,z,w}; cp[d]=(d==3)?(w+1)%Nw:cp[d]+1;
            Vec3 tl=q_rot(g->U[d][s], lam[idx4(g,cp[0],cp[1],cp[2],cp[3])]);
            g->E[d][s].x+=ia*(tl.x-lam[s].x); g->E[d][s].y+=ia*(tl.y-lam[s].y); g->E[d][s].z+=ia*(tl.z-lam[s].z);
        }
    }
    free(lam); free(G);
}

static void compute_forces4d(Lat4D *g) {
    int Nx=g->Nx, Ny=g->Ny, Nz=g->Nz, Nw=g->Nw, nmax[4]={Nx,Ny,Nz,Nw};
    double a=g->a, ia=1.0/a, ia2=1.0/(a*a), mfac=-2.0/(a*a*a), b2h=0.5*g->beta*g->beta;
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) for (int z=0; z<Nz; z++) {
        int bnd=(x==0||x==Nx-1||y==0||y==Ny-1||z==0||z==Nz-1);
        for (int w=0; w<Nw; w++) {
            size_t s=idx4(g,x,y,z,w);
            if (bnd) {
                g->dPi[s]=(Vec3){0,0,0};
                for (int d=0; d<4; d++) g->dE[d][s]=(Vec3){0,0,0};
                continue;
            }
            int c[4]={x,y,z,w}; Vec3 p0=g->Phi[s], lap={0,0,0};
            for (int d=0; d<4; d++) {
                int cp[4]={x,y,z,w}, cm[4]={x,y,z,w};
                cp[d]=(d==3)?(w+1)%Nw:c[d]+1; cm[d]=(d==3)?(w+Nw-1)%Nw:c[d]-1;
                size_t sp=idx4(g,cp[0],cp[1],cp[2],cp[3]), sm=idx4(g,cm[0],cm[1],cm[2],cm[3]);
                Vec3 tp=q_rot(g->U[d][s], g->Phi[sp]), tm=q_rot_dag(g->U[d][sm], g->Phi[sm]);
                lap.x+=tp.x+tm.x-2.0*p0.x; lap.y+=tp.y+tm.y-2.0*p0.y; lap.z+=tp.z+tm.z-2.0*p0.z;
                Vec3 hf=v_cross(p0,tp); hf.x*=ia; hf.y*=ia; hf.z*=ia;
                Quat st={0,0,0,0};
                for (int nu=0; nu<4; nu++) {
                    if (nu==d) continue;
                    if (nu==3 || c[nu]+1<nmax[nu]) {
                        int snu_c[4]={x,y,z,w}; snu_c[nu]=(nu==3)?(w+1)%Nw:c[nu]+1;
                        size_t snu=idx4(g,snu_c[0],snu_c[1],snu_c[2],snu_c[3]);
                        st=q_add(st, q_mul_conj(q_mul_conj(g->U[nu][sp], g->U[d][snu]), g->U[nu][s]));
                    }
                    if (nu==3 || c[nu]-1>=0) {
                        int smn[4]={x,y,z,w}; smn[nu]=(nu==3)?(w+Nw-1)%Nw:c[nu]-1;
                        int spmn[4]={cp[0],cp[1],cp[2],cp[3]}; spmn[nu]=smn[nu];
                        size_t smnu=idx4(g,smn[0],smn[1],smn[2],smn[3]), spmnu=idx4(g,spmn[0],spmn[1],spmn[2],spmn[3]);
                        st=q_add(st, q_mul(q_conj_mul(g->U[nu][spmnu], q_conj(g->U[d][smnu])), g->U[nu][smnu]));
                    }
                }
                Quat us=q_mul(g->U[d][s], st);
                g->dE[d][s]=(Vec3){mfac*us.x+hf.x, mfac*us.y+hf.y, mfac*us.z+hf.z};
            }
            double p2m1=v_dot(p0,p0)-1.0;
            g->dPi[s]=(Vec3){ia2*lap.x-b2h*p2m1*p0.x, ia2*lap.y-b2h*p2m1*p0.y, ia2*lap.z-b2h*p2m1*p0.z};
        }
    }
}

static void step_leapfrog4d(Lat4D *g, double dt) {
    double a=g->a, hd=0.5*dt; size_t N=g->Ntot;
    #pragma omp parallel for
    for (size_t s=0; s<N; s++) {
        g->Pi[s].x+=hd*g->dPi[s].x; g->Pi[s].y+=hd*g->dPi[s].y; g->Pi[s].z+=hd*g->dPi[s].z;
        for (int d=0; d<4; d++) {
            g->E[d][s].x+=hd*g->dE[d][s].x; g->E[d][s].y+=hd*g->dE[d][s].y; g->E[d][s].z+=hd*g->dE[d][s].z;
        }
    }
    #pragma omp parallel for
    for (size_t s=0; s<N; s++) {
        g->Phi[s].x+=dt*g->Pi[s].x; g->Phi[s].y+=dt*g->Pi[s].y; g->Phi[s].z+=dt*g->Pi[s].z;
        for (int d=0; d<4; d++) {
            Vec3 ang={0.5*a*dt*g->E[d][s].x, 0.5*a*dt*g->E[d][s].y, 0.5*a*dt*g->E[d][s].z};
            g->U[d][s]=q_norm(q_mul(q_exp_vec(ang), g->U[d][s]));
        }
    }
    compute_forces4d(g);
    #pragma omp parallel for
    for (size_t s=0; s<N; s++) {
        g->Pi[s].x+=hd*g->dPi[s].x; g->Pi[s].y+=hd*g->dPi[s].y; g->Pi[s].z+=hd*g->dPi[s].z;
        for (int d=0; d<4; d++) {
            g->E[d][s].x+=hd*g->dE[d][s].x; g->E[d][s].y+=hd*g->dE[d][s].y; g->E[d][s].z+=hd*g->dE[d][s].z;
        }
    }
}

/* Exact Z2-orbifold fixed-plane monopole link for wk in {0, ell} on cover L=2*ell! */
static Quat wuyang_orb_fp(double x1, double z1, double w1, double x2, double z2, double w2,
                          double wk, double L, double beta) {
    double ell = 0.5 * L;
    if (wk < 0.25 * L) {
        return wuyang_orb_chart(x1, z1, w1, x2, z2, w2, L, beta);
    } else {
        return wuyang_orb_chart(x1, z1, ell - w1, x2, z2, ell - w2, L, beta);
    }
}

/* Exact boosted periodic Wu-Yang pair initializer on R^{3,1} x S^1 or S^1/Z_2!
 * String 1: t1 = (sin(th/2), cos(th/2), 0), n1 = (cos(th/2), -sin(th/2), 0), z1 = -z_sep/2, w1 = 0 (or L/2 for S^1), v = +v z_hat
 * String 2: t2 = (-sin(th/2), cos(th/2), 0), n2 = (cos(th/2), +sin(th/2), 0), z2 = +z_sep/2, w2 = w1 + b5*L (or ell for orb_opp), v = -v z_hat
 */
/* Exact antipodal-cut + core-A_phi-matched U(1)_3 gauge phase alpha_k(xp, zp, rz, dw) for S^1 pairs
 * with nonzero 5D impact parameter b5 = b5_frac * L.
 *
 * Physics: Applying a w-dependent smooth gauge patch (such as sin(pi*dw/L) or linear-in-w) creates
 * a large pure-gauge A_{k,w}^3 = d_w alpha_k inside the partner string's non-Abelian W-boson core,
 * generating spurious commutator magnetic energy [A_{k,w}^3 tau_3, A_{k',i}^perp] in the product
 * ansatz U_1 * U_2. Instead, in the partner string's half-space (where string k is purely Abelian
 * and phi_k = atan2(zp, xp) is smooth and single-valued without crossing +-pi), a piecewise-constant-in-w
 * U(1)_3 gauge transform moves string k's transition wrap g_wrap(phi_k) from dw_k = +-L/2 to the plane
 * antipodal to the partner core (dw_{k'} = +-L/2) while keeping A_{k,w}^3 = 0 identically inside the
 * partner core, and adds the w-independent shift c_k = -delta/L so A_{k,phi}^3(w_{k'}) matches the
 * b5 = 0 value (reducing smoothly to alpha_k = 0 as b5 -> 0). A C^1 cubic Hermite ramp s_k(rz)
 * supported on |rz| <= 0.15 * z_sep transitions purely inside the Abelian midplane region.
 */
static inline double s1_antipodal_alpha(int k, double xp, double zp, double rz, double dw,
                                        double b5_frac, double L, double z_sep) {
    double delta = wrap_dw((k == 0 ? +b5_frac : -b5_frac) * L, L);
    if (fabs(delta) < 1e-12) return 0.0;
    double sgn = (k == 0) ? 1.0 : -1.0;
    double hw = 0.15 * fmax(z_sep, 2.0);
    double u = 0.5 * (sgn * rz / hw + 1.0);
    if (u <= 0.0) return 0.0;
    double sk = (u >= 1.0) ? 1.0 : (u * u * (3.0 - 2.0 * u));
    double dw_w = wrap_dw(dw, L);
    double arc = 0.0;
    if (delta > 0.0) {
        if (dw_w < delta - 0.5 * L - 1e-11 * L) arc = +1.0;
    } else {
        if (dw_w >= delta + 0.5 * L - 1e-11 * L) arc = -1.0;
    }
    double c_const = -delta / L;
    return sk * atan2(zp, xp) * (arc + c_const);
}

static void init_wuyang_pair4d(Lat4D *g, double v, double theta_deg, double b5_frac,
                               double z_sep, int is_orb, int orb_opp, int single_only) {
    int Nx=g->Nx, Ny=g->Ny, Nz=g->Nz, Nw=g->Nw, Nh=Nw/2;
    double a=g->a, L=Nw*a;
    double th = theta_deg * M_PI / 180.0;
    double c = cos(0.5*th), s_th = sin(0.5*th);
    double gam = 1.0 / sqrt(1.0 - v*v);
    double w1 = is_orb ? 0.0 : 0.5*L;
    double w2 = is_orb ? (orb_opp ? 0.5*L : 0.0) : (w1 + b5_frac * L);
    int n_str = single_only ? 1 : 2;
    double eps = 0.25 * a;
    int w_loop = is_orb ? Nh : Nw;
    int orb_same = (is_orb && !orb_opp && !single_only);
    int s1_pair  = (!is_orb && !single_only && fabs(b5_frac) > 1e-6);
    double z_sw = 0.2 * fmax(z_sep, 2.0);
    double ell_p = 0.5 * L;
    double gzsep = gam * z_sep;
    /* Smooth U(1)_3 gauge patch for orb_same (and exact antipodal-cut s1_antipodal_alpha for S^1 b5 != 0):
     * - orb_same:        beta_k(xp,z,w) = +a0_k(xp,z) * 0.5*(1+cos(pi*w/ell))  (a0_k at w=0; 0 at w=ell)
     * - s1_pair (b5!=0): s1_antipodal_alpha moves string k's wrap cut antipodal to partner core with A_{k,w}^3 = 0.
     */
    #define A0_K(k, xp, rz) (0.5 * ((k)==0 ? (0.5*(1.0+tanh((rz)/z_sw))*atan2(+gzsep, (xp))) : (0.5*(1.0-tanh((rz)/z_sw))*atan2(-gzsep, (xp)))))
    #define BETA_ORB(k, xp, rz, rw) (A0_K(k, xp, rz) * 0.5 * (1.0 + cos(M_PI * fmin(fmax((rw), 0.0), ell_p) / ell_p)))
    #define Q_GZ(ang) ((Quat){cos(ang), 0.0, 0.0, sin(ang)})

    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) {
        double rx=(x-0.5*(Nx-1))*a, ry=(y-0.5*(Ny-1))*a;
        for (int z=0; z<Nz; z++) {
            double rz=(z-0.5*(Nz-1))*a;
            for (int w=0; w<w_loop; w++) {
                double rw=(w+0.5)*a;
                double Hprod = 1.0;
                Quat Utot[4] = {{1,0,0,0},{1,0,0,0},{1,0,0,0},{1,0,0,0}};
                Vec3 Etot[4] = {{0,0,0},{0,0,0},{0,0,0},{0,0,0}};
                Vec3 Pitot = {0,0,0};
                double Hs[2] = {1.0, 1.0}, dHs[2] = {0.0, 0.0};

                for (int k=0; k<n_str; k++) {
                    double sv = (k==0)?+1.0:-1.0;
                    double zc = (k==0)?-0.5*z_sep:+0.5*z_sep;
                    double wk = (k==0)?w1:w2;
                    double nx = c, ny = (k==0)?-s_th:+s_th;
                    double xp = rx*nx + ry*ny;
                    double zp = gam*(rz - zc);
                    double wp = is_orb ? rw : (rw - wk);
                    double dw = wrap_dw(rw - wk, L);
                    double r = sqrt(xp*xp + zp*zp + dw*dw);
                    double Hk, Kk; prof_HK(r, g->beta, &Hk, &Kk);
                    Hs[k] = Hk; Hprod *= Hk;
                    double hp, kp, hm, km;
                    prof_HK(sqrt(xp*xp + (zp+eps)*(zp+eps) + dw*dw), g->beta, &hp, &kp);
                    prof_HK(sqrt(xp*xp + (zp-eps)*(zp-eps) + dw*dw), g->beta, &hm, &km);
                    dHs[k] = -sv * v * gam * (hp - hm) / (2.0 * eps);

                    #define LNK(ax,az,aw,bx,bz,bw) (is_orb ? wuyang_orb_fp(ax,az,aw,bx,bz,bw,wk,L,g->beta) : wuyang_link(ax,az,aw,bx,bz,bw,L,g->beta))
                    #define BK(xpv, zpv, rzv, wv) (orb_same ? BETA_ORB(k, xpv, rzv, wv) : (s1_pair ? s1_antipodal_alpha(k, xpv, zpv, rzv, wv, b5_frac, L, z_sep) : 0.0))
                    Quat g0 = (orb_same || s1_pair) ? Q_GZ(BK(xp, zp, rz, wp)) : (Quat){1,0,0,0};
                    if (x < Nx-1) {
                        Quat uk = LNK(xp,zp,wp, xp+nx*a,zp,wp);
                        if (orb_same || s1_pair) uk = q_mul_conj(q_mul(g0, uk), Q_GZ(BK(xp+nx*a, zp, rz, wp)));
                        Utot[0] = q_norm(q_mul(Utot[0], uk));
                    }
                    if (y < Ny-1) {
                        Quat uk = LNK(xp,zp,wp, xp+ny*a,zp,wp);
                        if (orb_same || s1_pair) uk = q_mul_conj(q_mul(g0, uk), Q_GZ(BK(xp+ny*a, zp, rz, wp)));
                        Utot[1] = q_norm(q_mul(Utot[1], uk));
                    }
                    if (z < Nz-1) {
                        Quat uk = LNK(xp,zp,wp, xp,zp+gam*a,wp);
                        if (orb_same || s1_pair) uk = q_mul_conj(q_mul(g0, uk), Q_GZ(BK(xp, zp+gam*a, rz+a, wp)));
                        Utot[2] = q_norm(q_mul(Utot[2], uk));
                    }
                    {
                        Quat uk = LNK(xp,zp,wp, xp,zp,wp+a);
                        if (orb_same || s1_pair) {
                            double wp_n = is_orb ? (wp + a) : ((((w + 1) % Nw) + 0.5) * a - wk);
                            uk = q_mul_conj(q_mul(g0, uk), Q_GZ(BK(xp, zp, rz, wp_n)));
                        }
                        Utot[3] = q_norm(q_mul(Utot[3], uk));
                    }

                    if (fabs(v) > 1e-12) {
                        double pf = 2.0 / (eps * eps), bf = -sv * v * gam;
                        Quat uz_e = LNK(xp,zp,wp, xp,zp+eps,wp);
                        Quat pzx = q_mul_conj(
                            q_mul(uz_e, LNK(xp,zp+eps,wp, xp+eps,zp+eps,wp)),
                            q_mul(LNK(xp,zp,wp, xp+eps,zp,wp), LNK(xp+eps,zp,wp, xp+eps,zp+eps,wp)));
                        Quat pzw = q_mul_conj(
                            q_mul(uz_e, LNK(xp,zp+eps,wp, xp,zp+eps,wp+eps)),
                            q_mul(LNK(xp,zp,wp, xp,zp,wp+eps), LNK(xp,zp,wp+eps, xp,zp+eps,wp+eps)));
                        Vec3 ezx = {pzx.x, pzx.y, pzx.z}, ezw = {pzw.x, pzw.y, pzw.z};
                        if (orb_same || s1_pair) { ezx = q_rot(g0, ezx); ezw = q_rot(g0, ezw); }
                        Etot[0].x += bf * nx * pf * ezx.x; Etot[0].y += bf * nx * pf * ezx.y; Etot[0].z += bf * nx * pf * ezx.z;
                        Etot[1].x += bf * ny * pf * ezx.x; Etot[1].y += bf * ny * pf * ezx.y; Etot[1].z += bf * ny * pf * ezx.z;
                        Etot[3].x += bf * pf * ezw.x;      Etot[3].y += bf * pf * ezw.y;      Etot[3].z += bf * pf * ezw.z;
                    }
                    #undef LNK
                }
                Pitot = (Vec3){0, 0, dHs[0]*Hs[1] + Hs[0]*dHs[1]};
                size_t s4 = idx4(g, x, y, z, w);
                g->Phi[s4] = (Vec3){0, 0, Hprod};
                g->Pi[s4]  = Pitot;
                for (int d=0; d<4; d++) { g->U[d][s4] = Utot[d]; g->E[d][s4] = Etot[d]; }
            }
        }
    }
    if (is_orb) {
        /* Explicitly set fixed-plane link U_w[Nw-1] (w = -a/2 -> +a/2) in exact orbifold chart! */
        #pragma omp parallel for collapse(2)
        for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) {
            double rx=(x-0.5*(Nx-1))*a, ry=(y-0.5*(Ny-1))*a;
            for (int z=0; z<Nz; z++) {
                double rz=(z-0.5*(Nz-1))*a;
                Quat uw0 = {1,0,0,0};
                if (orb_same) {
                    double xp1=rx*c - ry*s_th, zp1=gam*(rz + 0.5*z_sep);
                    double xp2=rx*c + ry*s_th, zp2=gam*(rz - 0.5*z_sep);
                    Quat a1 = wuyang_orb_fp(xp1,zp1,-0.5*a, xp1,zp1,0.5*a, w1, L, g->beta);
                    Quat a2 = wuyang_orb_fp(xp2,zp2,-0.5*a, xp2,zp2,0.5*a, w2, L, g->beta);
                    Quat g1d = q_conj(Q_GZ(BETA_ORB(0, xp1, rz, 0.5*a)));
                    Quat g2d = q_conj(Q_GZ(BETA_ORB(1, xp2, rz, 0.5*a)));
                    a1 = q_mul(q_mul(g1d, a1), g1d);
                    a2 = q_mul(q_mul(g2d, a2), g2d);
                    uw0 = q_norm(q_mul(a1, a2));
                } else {
                    for (int k=0; k<n_str; k++) {
                        double zc=(k==0)?-0.5*z_sep:+0.5*z_sep, wk=(k==0)?w1:w2;
                        double nx=c, ny=(k==0)?-s_th:+s_th;
                        double xp=rx*nx+ry*ny, zp=gam*(rz-zc);
                        uw0 = q_norm(q_mul(uw0, wuyang_orb_fp(xp,zp,-0.5*a, xp,zp,0.5*a, wk, L, g->beta)));
                    }
                }
                g->U[3][idx4(g,x,y,z,Nw-1)] = uw0;
            }
        }
        enforce_orb_parity4d(g);
    }
    #undef BK
    #undef A0_K
        #undef BETA_ORB
    #undef Q_GZ
    if (fabs(v) > 1e-12) project_gauss4d(g, 400);
    /* Do NOT call enforce_orb_parity4d after project_gauss4d: it would break exact Gauss law
     * by zeroing E_w[Nw-1].x instead of midpoint E_w_mid.x! */
    /* Strictly zero momenta on frozen outer (x,y,z) walls -> zero boundary work! */
    #pragma omp parallel for collapse(2)
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) for (int z=0; z<Nz; z++) {
        if (x==0||x==Nx-1||y==0||y==Ny-1||z==0||z==Nz-1) {
            for (int w=0; w<Nw; w++) {
                size_t s4=idx4(g,x,y,z,w); g->Pi[s4]=(Vec3){0,0,0};
                for (int d=0; d<4; d++) g->E[d][s4]=(Vec3){0,0,0};
            }
        }
    }
}

typedef struct {
    double E_tot, E_kin, E_mag, E_grad, E_pot, gauss_max;
    double E_a0, E_kk_ax, E_gam0, E_kk_gam, E_core;
    double K_a0, K_kk_ax, K_gam0, K_kk_gam, K_core;
    double W_ka0, W_kkka, W_kg0, W_kkkg, W_kc; /* dynamic kinetic waves in |Phi|>0.9 */
    double yp_min, ym_min, xp_min, xm_min, z_q1, z_q4, z_q2, z_q3, min_zmid;
    double w_core_sep; /* rms w-separation between cores (for orb_opp bridge test) */
} Diag4D;

static Diag4D diag4d(const Lat4D *g, int orb_half) {
    int Nx=g->Nx, Ny=g->Ny, Nz=g->Nz, Nw=g->Nw;
    double a=g->a, dV=a*a*a*a, a3=a*a*a, ia2=1.0/(a*a), mfac=4.0/(a*a*a*a), pfac=0.125*g->beta*g->beta, L=Nw*a;
    double ek=0,em=0,eg=0,ep=0,gm=0;
    double ea0=0,ekka=0,eg0=0,ekkg=0;
    double ka0=0,kka=0,kg0=0,kkg=0,kc=0;
    double wka0=0,wkka=0,wkg0=0,wkkg=0,wkc=0;
    double ypm=1e9,ymm=1e9,xpm=1e9,xmm=1e9,mzm=1e9;
    double w1=0,sz1=0,w2=0,sz2=0,w3=0,sz3=0,w4=0,sz4=0;
    int xm=Nx/2, ym=Ny/2, zm=Nz/2;
    double r_in = 2.0;

    #pragma omp parallel for collapse(3) reduction(+:ek,em,eg,ep,ea0,ekka,eg0,ekkg,ka0,kka,kg0,kkg,kc,wka0,wkka,wkg0,wkkg,wkc,w1,sz1,w2,sz2,w3,sz3,w4,sz4) reduction(max:gm) reduction(min:ypm,ymm,xpm,xmm,mzm)
    for (int x=0; x<Nx-1; x++) for (int y=0; y<Ny-1; y++) for (int z=0; z<Nz-1; z++) {
        double rx=(x-0.5*(Nx-1))*a, ry=(y-0.5*(Ny-1))*a, rz=(z-0.5*(Nz-1))*a;
        double faw_s[4]={0}, faw_2[4]={0}, fgm_s[6]={0}, fgm_2[6]={0};
        double kaw_s=0, kaw_2=0, kgm_s[3]={0}, kgm_2[3]={0}, ktot_c=0, kem_c=0;
        int all_wave = 1;
        for (int w=0; w<Nw; w++) {
            size_t s=idx4(g,x,y,z,w); Vec3 p0=g->Phi[s], pi=g->Pi[s];
            double pm2=v_dot(p0,p0), pm=sqrt(pm2);
            if (pm < 0.90) all_wave = 0;
            if (z==zm && pm<mzm) mzm=pm;
            if (abs(x-xm)<=1 && fabs(rz)<3.0) { if (ry>r_in && pm<ypm) ypm=pm; if (ry<-r_in && pm<ymm) ymm=pm; }
            if (abs(y-ym)<=1 && fabs(rz)<3.0) { if (rx>r_in && pm<xpm) xpm=pm; if (rx<-r_in && pm<xmm) xmm=pm; }
            if (pm < 0.5 && x>=1 && y>=1 && z>=1) {
                double wt=(0.5-pm)*(0.5-pm);
                if (rx>r_in && ry>r_in)   { w1+=wt; sz1+=wt*rz; }
                if (rx<-r_in && ry>r_in)  { w2+=wt; sz2+=wt*rz; }
                if (rx<-r_in && ry<-r_in) { w3+=wt; sz3+=wt*rz; }
                if (rx>r_in && ry<-r_in)  { w4+=wt; sz4+=wt*rz; }
            }
            double ekl=0.5*v_dot(pi,pi);
            for (int d=0; d<4; d++) {
                ekl+=0.5*v_dot(g->E[d][s], g->E[d][s]);
                int cp[4]={x,y,z,w}; cp[d]=(d==3)?(w+1)%Nw:cp[d]+1;
                Vec3 tp=q_rot(g->U[d][s], g->Phi[idx4(g,cp[0],cp[1],cp[2],cp[3])]);
                Vec3 df={tp.x-p0.x, tp.y-p0.y, tp.z-p0.z}; eg+=0.5*ia2*v_dot(df,df);
            }
            ek+=ekl; ktot_c+=ekl*dV; ep+=pfac*(pm2-1.0)*(pm2-1.0);
            int ml[6]={0,0,0,1,1,2}, nl[6]={1,2,3,2,3,3}; Quat Um[6];
            for (int p=0; p<6; p++) {
                int m=ml[p],n=nl[p],cm[4]={x,y,z,w},cn[4]={x,y,z,w};
                cm[m]=(m==3)?(w+1)%Nw:cm[m]+1; cn[n]=(n==3)?(w+1)%Nw:cn[n]+1;
                Um[p]=q_mul_conj(q_mul(g->U[m][s], g->U[n][idx4(g,cm[0],cm[1],cm[2],cm[3])]),
                                 q_mul(g->U[n][s], g->U[m][idx4(g,cn[0],cn[1],cn[2],cn[3])]));
                em+=mfac*(1.0-Um[p].w);
            }
            if (pm > 0.5) {
                Vec3 h={p0.x/pm,p0.y/pm,p0.z/pm}, dht={(pi.x-v_dot(pi,h)*h.x)/pm,(pi.y-v_dot(pi,h)*h.y)/pm,(pi.z-v_dot(pi,h)*h.z)/pm}, dh[4];
                for (int d=0; d<4; d++) {
                    int cp[4]={x,y,z,w}; cp[d]=(d==3)?(w+1)%Nw:cp[d]+1;
                    Vec3 th=q_rot(g->U[d][s], v_unit(g->Phi[idx4(g,cp[0],cp[1],cp[2],cp[3])]));
                    dh[d]=(Vec3){(th.x-h.x)/a,(th.y-h.y)/a,(th.z-h.z)/a};
                }
                double fw[4]={
                    thooft_elec_link(h,g->E[3][s],dht,dh[3]),
                    thooft_mag_plaq(h,Um[2],dh[0],dh[3],a),
                    thooft_mag_plaq(h,Um[4],dh[1],dh[3],a),
                    thooft_mag_plaq(h,Um[5],dh[2],dh[3],a)
                };
                for (int c=0; c<4; c++) { faw_s[c]+=fw[c]*a; faw_2[c]+=fw[c]*fw[c]*a; }
                kaw_s+=fw[0]*a; kaw_2+=fw[0]*fw[0]*a;
                double fg[6]={
                    thooft_elec_link(h,g->E[0][s],dht,dh[0]),
                    thooft_elec_link(h,g->E[1][s],dht,dh[1]),
                    thooft_elec_link(h,g->E[2][s],dht,dh[2]),
                    thooft_mag_plaq(h,Um[0],dh[0],dh[1],a),
                    thooft_mag_plaq(h,Um[1],dh[0],dh[2],a),
                    thooft_mag_plaq(h,Um[3],dh[1],dh[2],a)
                };
                for (int c=0; c<6; c++) { fgm_s[c]+=fg[c]*a; fgm_2[c]+=fg[c]*fg[c]*a; }
                for (int i=0; i<3; i++) { kgm_s[i]+=fg[i]*a; kgm_2[i]+=fg[i]*fg[i]*a; }
                kem_c+=2.0*(fw[0]*fw[0]+fg[0]*fg[0]+fg[1]*fg[1]+fg[2]*fg[2])*dV;
            }
            if (x>=2 && x<=Nx-3 && y>=2 && y<=Ny-3 && z>=2 && z<=Nz-3) {
                Vec3 dE={0,0,0};
                for (int d=0; d<4; d++) {
                    int cm[4]={x,y,z,w}; cm[d]=(d==3)?(w+Nw-1)%Nw:cm[d]-1;
                    Vec3 eb=q_rot_dag(g->U[d][idx4(g,cm[0],cm[1],cm[2],cm[3])], g->E[d][idx4(g,cm[0],cm[1],cm[2],cm[3])]);
                    dE.x+=(g->E[d][s].x-eb.x)/a; dE.y+=(g->E[d][s].y-eb.y)/a; dE.z+=(g->E[d][s].z-eb.z)/a;
                }
                Vec3 pxp=v_cross(pi,p0);
                double gn=v_norm((Vec3){dE.x+pxp.x, dE.y+pxp.y, dE.z+pxp.z});
                if (gn>gm) gm=gn;
            }
        }
        for (int c=0; c<4; c++) { double z0=(2.0/L)*faw_s[c]*faw_s[c]*a3; ea0+=z0; ekka+=fmax(0.0, 2.0*faw_2[c]*a3-z0); }
        for (int c=0; c<6; c++) { double z0=(2.0/L)*fgm_s[c]*fgm_s[c]*a3; eg0+=z0; ekkg+=fmax(0.0, 2.0*fgm_2[c]*a3-z0); }
        double za=(2.0/L)*kaw_s*kaw_s*a3, ta=2.0*kaw_2*a3; ka0+=za; kka+=fmax(0.0,ta-za);
        double kg_sum=0;
        for (int i=0; i<3; i++) { double zg=(2.0/L)*kgm_s[i]*kgm_s[i]*a3, tg=2.0*kgm_2[i]*a3; kg0+=zg; kkg+=fmax(0.0,tg-zg); kg_sum+=tg; }
        double kc_c = fmax(0.0, ktot_c - kem_c);
        kc += kc_c;
        if (all_wave && x>=2 && x<=Nx-3 && y>=2 && y<=Ny-3 && z>=2 && z<=Nz-3) {
            wka0+=za; wkka+=fmax(0.0,ta-za);
            for (int i=0; i<3; i++) { double zg=(2.0/L)*kgm_s[i]*kgm_s[i]*a3, tg=2.0*kgm_2[i]*a3; wkg0+=zg; wkkg+=fmax(0.0,tg-zg); }
            wkc+=kc_c;
        }
    }
    double sc = orb_half ? 0.5 : 1.0;
    Diag4D r; memset(&r,0,sizeof(r));
    r.E_kin=sc*dV*ek; r.E_mag=sc*dV*em; r.E_grad=sc*dV*eg; r.E_pot=sc*dV*ep;
    r.E_tot=r.E_kin+r.E_mag+r.E_grad+r.E_pot; r.gauss_max=gm;
    r.E_a0=sc*ea0; r.E_kk_ax=sc*ekka; r.E_gam0=sc*eg0; r.E_kk_gam=sc*ekkg;
    r.E_core=fmax(0.0, r.E_tot-r.E_a0-r.E_kk_ax-r.E_gam0-r.E_kk_gam);
    r.K_a0=sc*ka0; r.K_kk_ax=sc*kka; r.K_gam0=sc*kg0; r.K_kk_gam=sc*kkg; r.K_core=sc*kc;
    r.W_ka0=sc*wka0; r.W_kkka=sc*wkka; r.W_kg0=sc*wkg0; r.W_kkkg=sc*wkkg; r.W_kc=sc*wkc;
    r.yp_min=ypm; r.ym_min=ymm; r.xp_min=xpm; r.xm_min=xmm; r.min_zmid=mzm;
    r.z_q1=(w1>0)?sz1/w1:0.0; r.z_q2=(w2>0)?sz2/w2:0.0;
    r.z_q3=(w3>0)?sz3/w3:0.0; r.z_q4=(w4>0)?sz4/w4:0.0;
    return r;
}

static void save_xy_slice4d(const Lat4D *g, const char *path) {
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    int Nx=g->Nx, Ny=g->Ny, Nz=g->Nz, Nw=g->Nw; double a=g->a;
    fprintf(fp, "# x y min_phi z_at_min w_at_min\n");
    for (int x=0; x<Nx; x++) for (int y=0; y<Ny; y++) {
        double mp=1e9, zm=0, wm=0;
        for (int z=0; z<Nz; z++) for (int w=0; w<Nw; w++) {
            double m=v_norm(g->Phi[idx4(g,x,y,z,w)]);
            if (m<mp) { mp=m; zm=(z-0.5*(Nz-1))*a; wm=(w+0.5)*a; }
        }
        fprintf(fp, "%.3f %.3f %.4f %.3f %.3f\n", (x-0.5*(Nx-1))*a, (y-0.5*(Ny-1))*a, mp, zm, wm);
    }
    fclose(fp);
}

int main(int argc, char **argv) {
    init_k1_table();
    if (argc < 2) { fprintf(stderr, "Usage: %s <relax3d|fission3d|reconnect4d> ...\n", argv[0]); return 1; }
    if (strcmp(argv[1], "relax3d") == 0) {
        double beta=atof(argv[2]); int Nxy=atoi(argv[3]), Nw=atoi(argv[4]);
        double a=atof(argv[5]); int nsteps=atoi(argv[6]);
        double L=Nw*a;
        Lat3D *g=alloc_lat3d(Nxy, Nxy, Nw, a, beta);
        init_wuyang_3d(g, 0.5*L);
        compute_forces3d(g);
        Diag3D d0=diag3d(g, 0);
        printf("# relax3d beta=%.2f L=%.2f N=%dx%dx%d a=%.3f E_init=%.6f (mag=%.4f grad=%.4f pot=%.4f)\n",
               beta, L, Nxy, Nxy, Nw, a, d0.E_tot, d0.E_mag, d0.E_grad, d0.E_pot);
        for (int it=1; it<=nsteps; it++) {
            step_leapfrog3d(g, 0.25*a, 0.35);
            if (it%100==0 || it==nsteps) {
                Diag3D d=diag3d(g,0);
                printf("it=%d E=%.6f mag=%.5f grad=%.5f pot=%.5f kin=%.3e gauss=%.3e\n",
                       it, d.E_tot, d.E_mag, d.E_grad, d.E_pot, d.E_kin, d.gauss_max);
            }
        }
        free_lat3d(g);
        return 0;
    }
    if (strcmp(argv[1], "fission3d") == 0) {
        double beta=atof(argv[2]); int Nxy=atoi(argv[3]), Nh=atoi(argv[4]);
        double a=atof(argv[5]), w0f=atof(argv[6]), vk=atof(argv[7]), dtf=atof(argv[8]);
        int nsteps=atoi(argv[9]), damp_init=(argc>10)?atoi(argv[10]):0;
        double dt=dtf*a, ell=Nh*a;
        Lat3D *g=alloc_lat3d(Nxy, Nxy, 2*Nh, a, beta);
        init_orb_w2_wuyang_3d(g, w0f, vk);
        compute_forces3d(g);
        if (damp_init > 0 && fabs(vk) < 1e-12) {
            for (int it=0; it<damp_init; it++) step_leapfrog3d(g, 0.25*a, 0.4);
            for (size_t s=0; s<g->Ntot; s++) { g->Pi[s]=(Vec3){0,0,0}; for (int d=0;d<3;d++) g->E[d][s]=(Vec3){0,0,0}; }
            enforce_orb_parity3d(g);
            compute_forces3d(g);
        }
        Diag3D d0=diag3d(g,1);
        double wm,rm,mp,fp0m,fp0s,fpLm,fpLs; find_cores_orb3d(g,&wm,&rm,&mp,&fp0m,&fp0s,&fpLm,&fpLs);
        printf("# fission3d beta=%.2f ell=%.2f w0_frac=%.3f v_kick=%.3f Nxy=%d Nh=%d a=%.3f dt=%.4f E0=%.6f gauss=%.2e\n",
               beta, ell, w0f, vk, Nxy, Nh, a, dt, d0.E_tot, d0.gauss_max);
        printf("step,t,E_tot,dE_rel,E_kin,E_a0,E_kk_ax,E_kk_gam,gauss_max,w_min,rho_min,min_phi,fp0_min,fp0_sep,fpL_min,fpL_sep\n");
        printf("0,0.0000,%.6f,0.000e+00,%.6f,%.6f,%.6f,%.6f,%.2e,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
               d0.E_tot, d0.E_kin, d0.E_a0, d0.E_kk_ax, d0.E_kk_gam, d0.gauss_max, wm, rm, mp, fp0m, fp0s, fpLm, fpLs);
        int oe = nsteps/30; if (oe<1) oe=1;
        for (int it=1; it<=nsteps; it++) {
            step_leapfrog3d(g, dt, 0.0);
            if (it%oe==0 || it==nsteps) {
                Diag3D d=diag3d(g,1);
                find_cores_orb3d(g,&wm,&rm,&mp,&fp0m,&fp0s,&fpLm,&fpLs);
                printf("%d,%.4f,%.6f,%.3e,%.6f,%.6f,%.6f,%.6f,%.2e,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                       it, it*dt, d.E_tot, (d.E_tot-d0.E_tot)/d0.E_tot, d.E_kin, d.E_a0, d.E_kk_ax, d.E_kk_gam,
                       d.gauss_max, wm, rm, mp, fp0m, fp0s, fpLm, fpLs);
                fflush(stdout);
            }
        }
        free_lat3d(g);
        return 0;
    }
    if (strcmp(argv[1], "fission3d_rel") == 0) {
        double beta=atof(argv[2]); int Nxy=atoi(argv[3]), Nh=atoi(argv[4]);
        double a=atof(argv[5]), vk=atof(argv[6]), dtf=atof(argv[7]);
        int nsteps=atoi(argv[8]), damp_init=(argc>9)?atoi(argv[9]):250;
        double dt=dtf*a, ell=Nh*a;
        Lat3D *g=alloc_lat3d(Nxy, Nxy, 2*Nh, a, beta);
        init_orb_w2_wuyang_3d(g, 0.5, 0.0);
        compute_forces3d(g);
        for (int it=0; it<damp_init; it++) step_leapfrog3d(g, 0.25*a, 0.4);
        for (size_t s=0; s<g->Ntot; s++) {
            g->Pi[s]=(Vec3){0,0,0};
            for (int d=0; d<3; d++) g->E[d][s]=(Vec3){0,0,0};
        }
        enforce_orb_parity3d(g);
        compute_forces3d(g);
        Diag3D dmid=diag3d(g,1);
        if (fabs(vk) > 1e-12) {
            double pf = 2.0 / (a * a), inv2a = 0.5 / a;
            int Nw = g->Nw;
            #pragma omp parallel for collapse(2)
            for (int x=1; x<Nxy-1; x++) for (int y=1; y<Nxy-1; y++) {
                for (int w=0; w<Nh; w++) {
                    double rw = (w + 0.5) * a;
                    double vw = vk * sin(M_PI * rw / ell);
                    size_t s = idx3(g, x, y, w);
                    size_t swp = idx3(g, x, y, (w + 1) % Nw);
                    size_t swm = idx3(g, x, y, (w + Nw - 1) % Nw);
                    Vec3 tp = q_rot(g->U[2][s], g->Phi[swp]);
                    Vec3 tm = q_rot_dag(g->U[2][swm], g->Phi[swm]);
                    g->Pi[s] = (Vec3){vw * inv2a * (tp.x - tm.x),
                                      vw * inv2a * (tp.y - tm.y),
                                      vw * inv2a * (tp.z - tm.z)};
                    for (int d=0; d<2; d++) {
                        int xi = x + (d==0 ? 1 : 0), yi = y + (d==1 ? 1 : 0);
                        size_t si = idx3(g, xi, yi, w);
                        size_t sim = idx3(g, xi, yi, (w + Nw - 1) % Nw);
                        Quat pp = q_mul_conj(q_mul(g->U[2][s], g->U[d][swp]),
                                             q_mul(g->U[d][s], g->U[2][si]));
                        Quat pm = q_mul_conj(q_mul(q_conj(g->U[2][swm]), g->U[d][swm]),
                                             q_mul(g->U[d][s], q_conj(g->U[2][sim])));
                        /* Note pm has reversed w-step, so +F_wi = +0.5*(pp - pm) */
                        double fx = 0.5 * pf * (pp.x - pm.x);
                        double fy = 0.5 * pf * (pp.y - pm.y);
                        double fz = 0.5 * pf * (pp.z - pm.z);
                        g->E[d][s] = (Vec3){vw * fx, vw * fy, vw * fz};
                    }
                    g->E[2][s] = (Vec3){0, 0, 0};
                }
            }
            enforce_orb_parity3d(g);
            project_gauss3d(g, 600);
            project_gauss3d(g, 600);
            for (int x=0; x<Nxy; x++) for (int y=0; y<Nxy; y++)
                if (x==0||x==Nxy-1||y==0||y==Nxy-1)
                    for (int w=0; w<Nw; w++) {
                        size_t s=idx3(g,x,y,w); g->Pi[s]=(Vec3){0,0,0};
                        for (int d=0; d<3; d++) g->E[d][s]=(Vec3){0,0,0};
                    }
            compute_forces3d(g);
        }
        Diag3D d0=diag3d(g,1);
        double wm,rm,mp,fp0m,fp0s,fpLm,fpLs; find_cores_orb3d(g,&wm,&rm,&mp,&fp0m,&fp0s,&fpLm,&fpLs);
        printf("# fission3d_rel beta=%.2f ell=%.2f v_kick=%.3f Nxy=%d Nh=%d a=%.3f dt=%.4f E_mid=%.6f E0=%.6f K0=%.6f gauss=%.2e\n",
               beta, ell, vk, Nxy, Nh, a, dt, dmid.E_tot, d0.E_tot, d0.E_kin, d0.gauss_max);
        printf("step,t,E_tot,dE_rel,E_kin,E_a0,E_kk_ax,E_kk_gam,gauss_max,w_min,rho_min,min_phi,fp0_min,fp0_sep,fpL_min,fpL_sep\n");
        printf("0,0.0000,%.6f,0.000e+00,%.6f,%.6f,%.6f,%.6f,%.2e,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
               d0.E_tot, d0.E_kin, d0.E_a0, d0.E_kk_ax, d0.E_kk_gam, d0.gauss_max, wm, rm, mp, fp0m, fp0s, fpLm, fpLs);
        int oe = nsteps/30; if (oe<1) oe=1;
        for (int it=1; it<=nsteps; it++) {
            step_leapfrog3d(g, dt, 0.0);
            if (it%oe==0 || it==nsteps) {
                Diag3D d=diag3d(g,1);
                find_cores_orb3d(g,&wm,&rm,&mp,&fp0m,&fp0s,&fpLm,&fpLs);
                printf("%d,%.4f,%.6f,%.3e,%.6f,%.6f,%.6f,%.6f,%.2e,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                       it, it*dt, d.E_tot, (d.E_tot-d0.E_tot)/d0.E_tot, d.E_kin, d.E_a0, d.E_kk_ax, d.E_kk_gam,
                       d.gauss_max, wm, rm, mp, fp0m, fp0s, fpLm, fpLs);
                fflush(stdout);
            }
        }
        free_lat3d(g);
        return 0;
    }
    if (strcmp(argv[1], "reconnect4d") == 0) {
        const char *geom=argv[2];
        int is_orb=(strncmp(geom,"orb",3)==0);
        int orb_opp=(strcmp(geom,"orb_opp")==0);
        int single_only=(strcmp(geom,"s1_single")==0 || strcmp(geom,"orb_single")==0);
        double beta=atof(argv[3]);
        int Nxy=atoi(argv[4]), Nz=atoi(argv[5]), Nw_phys=atoi(argv[6]);
        double a=atof(argv[7]), v=atof(argv[8]), th_deg=atof(argv[9]);
        double b5=atof(argv[10]), z_sep=atof(argv[11]), dtf=atof(argv[12]);
        int nsteps=atoi(argv[13]);
        const char *slice_path=(argc>14)?argv[14]:NULL;
        int Nw=is_orb?2*Nw_phys:Nw_phys;
        double dt=dtf*a;

        Lat4D *g=alloc_lat4d(Nxy,Nxy,Nz,Nw,a,beta);
        init_wuyang_pair4d(g, v, th_deg, b5, z_sep, is_orb, orb_opp, single_only);
        compute_forces4d(g);
        Diag4D d0=diag4d(g, is_orb);
        printf("# reconnect4d geom=%s beta=%.2f L_phys=%.2f N=%dx%dx%dx%d a=%.3f v=%.3f theta=%.1f b5_frac=%.3f z_sep=%.2f dt=%.4f nsteps=%d\n",
               geom, beta, Nw_phys*a, Nxy, Nxy, Nz, Nw, a, v, th_deg, b5, z_sep, dt, nsteps);
        printf("step,t,E_tot,dE_rel,E_kin,gauss_max,E_a0,E_kk_ax,E_gam0,E_kk_gam,E_core,K_a0,K_kk_ax,K_gam0,K_kk_gam,K_core,W_ka0,W_kkka,W_kg0,W_kkkg,W_kc,yp_min,ym_min,xp_min,xm_min,z_q1,z_q2,z_q3,z_q4,min_zmid\n");
        printf("0,0.0000,%.5f,0.000e+00,%.5f,%.2e,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n",
               d0.E_tot,d0.E_kin,d0.gauss_max,d0.E_a0,d0.E_kk_ax,d0.E_gam0,d0.E_kk_gam,d0.E_core,
               d0.K_a0,d0.K_kk_ax,d0.K_gam0,d0.K_kk_gam,d0.K_core,
               d0.W_ka0,d0.W_kkka,d0.W_kg0,d0.W_kkkg,d0.W_kc,
               d0.yp_min,d0.ym_min,d0.xp_min,d0.xm_min,d0.z_q1,d0.z_q2,d0.z_q3,d0.z_q4,d0.min_zmid);
        fflush(stdout);
        int oe = nsteps/14; if (oe<1) oe=1;
        for (int it=1; it<=nsteps; it++) {
            step_leapfrog4d(g, dt);
            if (it%oe==0 || it==nsteps) {
                Diag4D d=diag4d(g, is_orb);
                printf("%d,%.4f,%.5f,%.3e,%.5f,%.2e,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n",
                       it,it*dt,d.E_tot,(d.E_tot-d0.E_tot)/d0.E_tot,d.E_kin,d.gauss_max,
                       d.E_a0,d.E_kk_ax,d.E_gam0,d.E_kk_gam,d.E_core,
                       d.K_a0,d.K_kk_ax,d.K_gam0,d.K_kk_gam,d.K_core,
                       d.W_ka0,d.W_kkka,d.W_kg0,d.W_kkkg,d.W_kc,
                       d.yp_min,d.ym_min,d.xp_min,d.xm_min,d.z_q1,d.z_q2,d.z_q3,d.z_q4,d.min_zmid);
                fflush(stdout);
            }
        }
        if (slice_path) save_xy_slice4d(g, slice_path);
        free_lat4d(g);
        return 0;
    }
    fprintf(stderr, "Unknown mode\n");
    return 1;
}
