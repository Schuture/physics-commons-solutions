/*
 * Batched 1D check of mgo_sbe.c modes 0, 3 and 4 on the two symmetry lines.
 * See the derivation in solution.md. The filled, uncoupled p orbitals carry
 * zero net current on these uniform grids. We use the real two-orbital
 * Hamiltonian in (p_parallel, -i s), so only one coherence is needed.
 * All trial scissor shifts and template T2 values share the same trajectory.
 */
#define main original_program
#include "mgo_sbe.c"
#undef main

typedef struct {
    double g, c2, s2, vcv, dg2, dmean;
} Line;

static inline Line line_bands(const MgOParams *p, int diagonal, double k) {
    const double h = A_LAT / (2.0 * (diagonal ? M_SQRT2 : 1.0));
    double c = cos(h*k), s = sin(h*k), dc = -h*s;
    double a = p->vpp_s_OO, b = p->vpp_p_OO;
    double pp, ss, dpp, dss;
    if (!diagonal) {
        pp = p->ep + 4*(a+b)*c + 4*b;
        ss = p->es + 4*p->vss_Mg*(2*c+1);
        dpp = 4*(a+b)*dc;
        dss = 8*p->vss_Mg*dc;
    } else {
        /* The symmetric combination (p_x+p_y)/sqrt(2) couples to s. */
        pp = p->ep + 2*(a+b)*c*(c+1) + 4*b*c - 2*(a-b)*s*s;
        ss = p->es + 4*p->vss_Mg*(c*c + 2*c);
        dpp = (2*(a+b)*(2*c+1) + 4*b + 4*(a-b)*c)*dc;
        dss = 8*p->vss_Mg*(c+1)*dc;
    }
    double u = (diagonal ? M_SQRT2 : 1.0)*2*p->vsp_OMg;
    double off = u*s, doff = u*h*c, delta = ss-pp, dd = dss-dpp;
    double g = sqrt(delta*delta + 4*off*off);
    double c2 = delta/g, s2 = 2*off/g;  /* cos and sin of twice the mixing angle */
    Line r = {g, c2, s2, doff*c2 - 0.5*dd*s2, 0.5*dd*c2 + doff*s2, 0.5*(dss+dpp)};
    return r;
}

/* Returns pop_end. For each of the ntheta phases, rows of current are
 * FULL, ADIABATIC_STARK, FULL(interband), then each mode-3 template.
 * curr is zero-initialized by the caller and has shape (ntheta,Nt,3+n).
 * Shift and dephasing arrays use eV and fs. Data are always at T_data.
 */
double line_currents(int diagonal, double eg, double vsp, double field, double omega,
                     int nk, int nc, int spc, int ntheta, double eps, double T_data,
                     int n, const double *shifts, const double *T_model, double *curr) {
    MgOParams p;
    init_mgo_params(&p, diagonal ? 3 : 2, eg, vsp, 0);
    const int nt = nc*spc;
    const double tmax = 0.5*nc*(2*M_PI/omega), dt=2*tmax/nt;
    const double L = 4*M_PI/A_LAT*(diagonal ? M_SQRT2 : 1.0);
    const double rate_data = 1.0/(T_data*FS);
    const double decay = exp(-0.5*dt*rate_data);
    const double wk = 1.0/nk;
    double dx[n], rate[n], pr[n], pi[n], xr[n], xi[n];
    double A[nt], E[nt];
    for (int j=0; j<n; ++j) {
        dx[j] = shifts[j]/EV;
        rate[j] = 1.0/(T_model[j]*FS);
        pr[j] = exp(-0.5*dt*rate[j])*cos(0.5*dt*dx[j]);
        pi[j] = -exp(-0.5*dt*rate[j])*sin(0.5*dt*dx[j]);
    }
    double pop = 0.0;
    for (int ith=0; ith<ntheta; ++ith) {
        for (int it=0; it<nt; ++it)
            eval_field(-tmax+(it+0.5)*dt,tmax,field,omega,eps,M_PI*ith/ntheta,&A[it],&E[it]);
        for (int ik=0; ik<nk; ++ik) {
            double k0 = -0.5*L + (ik+0.5)*(L/nk);
            Line prev = line_bands(&p,diagonal,k0);
            double z=1.0;       /* valence minus conduction population */
            cplx x=0.0, xa=0.0;
            for (int j=0; j<n; ++j) xr[j]=xi[j]=0.;
            for (int it=0; it<nt; ++it) {
                double *row = curr + (ith*nt+it)*(3+n);
                Line b = line_bands(&p,diagonal,k0+A[it]);
                double cd = b.c2*prev.c2+b.s2*prev.s2;
                double sd = b.s2*prev.c2-b.c2*prev.s2;
                prev = b;
                double re = 0.5*sd*z + cd*creal(x);
                z = cd*z - 2*sd*creal(x);
                double er=cos(0.5*dt*b.g), ei=-sin(0.5*dt*b.g);
                cplx half = decay*(er+I*ei);
                x = (re + I*cimag(x))*half;
                double inter = -2*b.vcv*creal(x);
                row[0] += wk*(b.dg2*z - b.dmean + inter);
                row[2] += wk*inter;
                x *= half;
                /* The two projected basis overlaps multiply to cos^2(delta_theta). */
                double ov = 0.5*(1.0+cd);
                double src = -E[it]*b.vcv/b.g;
                double ga = sqrt(b.g*b.g + 4*src*src);
                cplx ea = decay*(cos(0.5*dt*ga)-I*sin(0.5*dt*ga));
                cplx eq = src/(rate_data+I*ga);
                xa = eq + ea*(ov*xa-eq);
                row[1] -= wk*2*b.vcv*creal(xa);
                xa = eq + ea*(xa-eq);
                /* The mode-3 solution for one half step is x_eq + exp(-iz dt/2)
                 * times the displacement from x_eq, with iz = rate+i*(g+dx). */
                for (int j=0; j<n; ++j) {
                    double r=er*pr[j]-ei*pi[j], i=er*pi[j]+ei*pr[j];
                    double g=b.g+dx[j], w=src/(rate[j]*rate[j]+g*g);
                    double sr=w*rate[j], si=-w*g;
                    double ar=ov*xr[j]-sr, ai=ov*xi[j]-si;
                    double br=r*ar-i*ai, bi=r*ai+i*ar;
                    row[3+j] -= wk*2*b.vcv*(br+sr);
                    xr[j]=r*br-i*bi+sr;
                    xi[j]=r*bi+i*br+si;
                }
            }
            pop += 0.5*(1-z)*wk/ntheta;
        }
    }
    return pop;
}
