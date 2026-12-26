/*
 * Slanted-gravity settling droplet DNS + directional RDF g(r, theta) + linearized droplet gradient check.
 * Supports anisotropic periodic box Lx x Ly x Lz = (2*pi) x (2*pi) x (2*pi * az) with Nx x Ny x Nz!
 * (Allows explicit vertical periodicity convergence check per Ireland, Bragg & Collins 2016 Pt 2!)
 *
 * Compile:
 *   gcc -O3 -fopenmp -march=native settling_rdf.c -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o settling_rdf
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef double fftw_complex[2];
typedef void *fftw_plan;
#define FFTW_MEASURE 0
#define FFTW_ESTIMATE 64

extern int fftw_init_threads(void);
extern void fftw_plan_with_nthreads(int nthreads);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_destroy_plan(fftw_plan p);
extern void fftw_cleanup_threads(void);

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static uint64_t rng_next(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}
static double rng_unif(uint64_t *s) {
    return (double)(rng_next(s) >> 11) * (1.0 / 9007199254740992.0);
}
static double rng_gauss(uint64_t *s) {
    double u1 = rng_unif(s); if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * rng_unif(s));
}
static inline int kidx(int i, int N) { return (i <= N/2) ? i : i - N; }

typedef struct {
    int Nx, Ny, Nz, Nz2;
    double Lx, Ly, Lz, hx, hy, hz;
    double kx_max, ky_max, kz_max; /* 2/3-rule physical wavenumber cutoffs */
    double kf_max;
    size_t nr, nc;
    double nu, eps_inj, inv_nr;
    fftw_complex *uhat[3], *u0[3], *k0[3], *k1[3], *work_c[3];
    double *u_phys[3], *w_phys[3];
    double *bsx, *bsy, *bsz;
    fftw_plan p_r2c, p_c2r;
} BoxSolver;

static BoxSolver *box_create(int Nx, int Ny, int Nz, double az, double nu, double eps_inj, double kf_max, int nt) {
    BoxSolver *s = calloc(1, sizeof(BoxSolver));
    s->Nx = Nx; s->Ny = Ny; s->Nz = Nz; s->Nz2 = Nz/2 + 1;
    s->Lx = 2.0*M_PI; s->Ly = 2.0*M_PI; s->Lz = 2.0*M_PI*az;
    s->hx = s->Lx/Nx; s->hy = s->Ly/Ny; s->hz = s->Lz/Nz;
    /* 2/3 rule using isotropic physical cutoff matching the smallest k_max */
    double kmx = (double)(Nx/3);
    double kmy = (double)(Ny/3);
    double kmz = (double)(Nz/3) / az;
    double km = fmin(kmx, fmin(kmy, kmz));
    s->kx_max = s->ky_max = s->kz_max = km;
    s->kf_max = kf_max;
    s->nr = (size_t)Nx * Ny * Nz;
    s->nc = (size_t)Nx * Ny * s->Nz2;
    s->nu = nu; s->eps_inj = eps_inj;
    s->inv_nr = 1.0 / (double)s->nr;
    fftw_plan_with_nthreads(nt);
    for (int d = 0; d < 3; d++) {
        s->uhat[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->u0[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->k0[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->k1[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->work_c[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->u_phys[d] = fftw_malloc(s->nr * sizeof(double));
        s->w_phys[d] = fftw_malloc(s->nr * sizeof(double));
        memset(s->uhat[d], 0, s->nc * sizeof(fftw_complex));
    }
    s->p_r2c = fftw_plan_dft_r2c_3d(Nx, Ny, Nz, s->u_phys[0], s->work_c[0], FFTW_MEASURE);
    s->p_c2r = fftw_plan_dft_c2r_3d(Nx, Ny, Nz, s->work_c[0], s->u_phys[0], FFTW_MEASURE);
    s->bsx = malloc(Nx*sizeof(double));
    s->bsy = malloc(Ny*sizeof(double));
    s->bsz = malloc(Nz*sizeof(double));
    for (int i=0;i<Nx;i++){ double k=kidx(i,Nx); double sym=(2+cos(k*s->hx))/3.0; s->bsx[i]=(fabs(k)<=kmx&&sym>1e-6)?1/sym:0; }
    for (int j=0;j<Ny;j++){ double k=kidx(j,Ny); double sym=(2+cos(k*s->hy))/3.0; s->bsy[j]=(fabs(k)<=kmy&&sym>1e-6)?1/sym:0; }
    for (int k=0;k<Nz;k++){ double kk=kidx(k,Nz)/az; double sym=(2+cos(kk*s->hz))/3.0; s->bsz[k]=(fabs(kk)<=kmz&&sym>1e-6)?1/sym:0; }
    return s;
}

static void box_free(BoxSolver *s) {
    for (int d=0;d<3;d++){
        fftw_free(s->uhat[d]); fftw_free(s->u0[d]); fftw_free(s->k0[d]); fftw_free(s->k1[d]);
        fftw_free(s->work_c[d]); fftw_free(s->u_phys[d]); fftw_free(s->w_phys[d]);
    }
    free(s->bsx); free(s->bsy); free(s->bsz);
    fftw_destroy_plan(s->p_r2c); fftw_destroy_plan(s->p_c2r);
    free(s);
}

static void box_project(BoxSolver *s, fftw_complex *v[3]) {
    int Nx=s->Nx, Ny=s->Ny, Nz2=s->Nz2;
    double az = s->Lz / (2.0*M_PI);
    double km2 = s->kx_max * s->kx_max;
    #pragma omp parallel for collapse(2)
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++) {
        double kx = (double)kidx(i,Nx), ky = (double)kidx(j,Ny);
        size_t row = ((size_t)i*Ny + j)*Nz2;
        for (int k=0;k<Nz2;k++) {
            double kz = (double)k / az;
            double k2 = kx*kx + ky*ky + kz*kz;
            size_t id = row + k;
            if (k2 < 1e-12 || k2 > km2) {
                v[0][id][0]=v[0][id][1]=v[1][id][0]=v[1][id][1]=v[2][id][0]=v[2][id][1]=0.0;
            } else {
                double ik2 = 1.0/k2;
                double dr = kx*v[0][id][0]+ky*v[1][id][0]+kz*v[2][id][0];
                double di = kx*v[0][id][1]+ky*v[1][id][1]+kz*v[2][id][1];
                v[0][id][0]-=kx*dr*ik2; v[0][id][1]-=kx*di*ik2;
                v[1][id][0]-=ky*dr*ik2; v[1][id][1]-=ky*di*ik2;
                v[2][id][0]-=kz*dr*ik2; v[2][id][1]-=kz*di*ik2;
            }
        }
    }
}

static void box_init(BoxSolver *s, uint64_t seed, double E0) {
    int Nx=s->Nx, Ny=s->Ny, Nz2=s->Nz2;
    double az = s->Lz / (2.0*M_PI);
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++) for (int k=0;k<Nz2;k++) {
        double kx=kidx(i,Nx), ky=kidx(j,Ny), kz=(double)k/az;
        double km = sqrt(kx*kx+ky*ky+kz*kz);
        size_t id = ((size_t)i*Ny + j)*Nz2 + k;
        if (km >= 0.9 && km <= 6.5) {
            double amp = km * exp(-0.5*(km/2.5)*(km/2.5));
            for (int d=0;d<3;d++){
                s->uhat[d][id][0] = amp*rng_gauss(&seed);
                s->uhat[d][id][1] = (k==0)?0.0:amp*rng_gauss(&seed);
            }
        } else {
            for (int d=0;d<3;d++) s->uhat[d][id][0]=s->uhat[d][id][1]=0.0;
        }
    }
    box_project(s, s->uhat);
    for (int i=0;i<Nx;i++){ int ic=(Nx-i)%Nx; for (int j=0;j<Ny;j++){ int jc=(Ny-j)%Ny;
        size_t i1=((size_t)i*Ny+j)*Nz2, i2=((size_t)ic*Ny+jc)*Nz2;
        if (i1<i2){ for (int d=0;d<3;d++){ s->uhat[d][i2][0]=s->uhat[d][i1][0]; s->uhat[d][i2][1]=-s->uhat[d][i1][1]; } }
        else if (i1==i2){ for (int d=0;d<3;d++) s->uhat[d][i1][1]=0.0; }
    }}
    double E=0;
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++) for (int k=0;k<Nz2;k++){
        double w=(k==0)?1:2; size_t id=((size_t)i*Ny+j)*Nz2+k;
        for (int d=0;d<3;d++) E+=0.5*w*(s->uhat[d][id][0]*s->uhat[d][id][0]+s->uhat[d][id][1]*s->uhat[d][id][1]);
    }
    double sc=sqrt(E0/E);
    for (int d=0;d<3;d++) for (size_t id=0;id<s->nc;id++){ s->uhat[d][id][0]*=sc; s->uhat[d][id][1]*=sc; }
}

static void box_stats(BoxSolver *s, double *Eout, double *epsout) {
    int Nx=s->Nx, Ny=s->Ny, Nz2=s->Nz2;
    double az = s->Lz/(2.0*M_PI);
    double E=0, k2E=0;
    #pragma omp parallel for collapse(2) reduction(+:E,k2E)
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++){
        double kx=kidx(i,Nx), ky=kidx(j,Ny); size_t row=((size_t)i*Ny+j)*Nz2;
        for (int k=0;k<Nz2;k++){
            double kz=(double)k/az; double k2=kx*kx+ky*ky+kz*kz;
            double w=(k==0)?1:2; size_t id=row+k;
            double e2=0; for (int d=0;d<3;d++) e2+=s->uhat[d][id][0]*s->uhat[d][id][0]+s->uhat[d][id][1]*s->uhat[d][id][1];
            E+=0.5*w*e2; k2E+=0.5*w*k2*e2;
        }
    }
    *Eout=E; *epsout=2.0*s->nu*k2E;
}

static void box_rhs(BoxSolver *s, fftw_complex *uhat[3], fftw_complex *out[3], double *umax_out) {
    int Nx=s->Nx, Ny=s->Ny, Nz2=s->Nz2;
    double az = s->Lz/(2.0*M_PI), kf2 = s->kf_max*s->kf_max;
    #pragma omp parallel for collapse(2)
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++){
        double kx=kidx(i,Nx), ky=kidx(j,Ny); size_t row=((size_t)i*Ny+j)*Nz2;
        for (int k=0;k<Nz2;k++){
            double kz=(double)k/az; size_t id=row+k;
            double u0r=uhat[0][id][0],u0i=uhat[0][id][1],u1r=uhat[1][id][0],u1i=uhat[1][id][1],u2r=uhat[2][id][0],u2i=uhat[2][id][1];
            s->work_c[0][id][0]=-(ky*u2i-kz*u1i); s->work_c[0][id][1]=(ky*u2r-kz*u1r);
            s->work_c[1][id][0]=-(kz*u0i-kx*u2i); s->work_c[1][id][1]=(kz*u0r-kx*u2r);
            s->work_c[2][id][0]=-(kx*u1i-ky*u0i); s->work_c[2][id][1]=(kx*u1r-ky*u0r);
        }
    }
    for (int d=0;d<3;d++) fftw_execute_dft_c2r(s->p_c2r, s->work_c[d], s->w_phys[d]);
    for (int d=0;d<3;d++){ memcpy(s->work_c[0], uhat[d], s->nc*sizeof(fftw_complex)); fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->u_phys[d]); }
    double umax=0;
    #pragma omp parallel for reduction(max:umax)
    for (size_t i=0;i<s->nr;i++){
        double ux=s->u_phys[0][i], uy=s->u_phys[1][i], uz=s->u_phys[2][i];
        double wx=s->w_phys[0][i], wy=s->w_phys[1][i], wz=s->w_phys[2][i];
        double m = fabs(ux)+fabs(uy)+fabs(uz); if (m>umax) umax=m;
        s->u_phys[0][i]=uy*wz-uz*wy; s->u_phys[1][i]=uz*wx-ux*wz; s->u_phys[2][i]=ux*wy-uy*wx;
    }
    if (umax_out) *umax_out=umax;
    double inv=s->inv_nr;
    for (int d=0;d<3;d++){
        fftw_execute_dft_r2c(s->p_r2c, s->u_phys[d], out[d]);
        #pragma omp parallel for
        for (size_t id=0;id<s->nc;id++){ out[d][id][0]*=inv; out[d][id][1]*=inv; }
    }
    box_project(s, out);
    double Ef=0;
    #pragma omp parallel for collapse(2) reduction(+:Ef)
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++){
        double kx=kidx(i,Nx), ky=kidx(j,Ny); size_t row=((size_t)i*Ny+j)*Nz2;
        for (int k=0;k<Nz2;k++){
            double kz=(double)k/az; double k2=kx*kx+ky*ky+kz*kz;
            if (k2>=0.99 && k2<=kf2+0.01){ double w=(k==0)?1:2; size_t id=row+k;
                for (int d=0;d<3;d++) Ef+=0.5*w*(uhat[d][id][0]*uhat[d][id][0]+uhat[d][id][1]*uhat[d][id][1]);
            }
        }
    }
    double alpha=(Ef>1e-12)?(s->eps_inj/(2.0*Ef)):0.0; if (alpha>5.0) alpha=5.0;
    #pragma omp parallel for collapse(2)
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++){
        double kx=kidx(i,Nx), ky=kidx(j,Ny); size_t row=((size_t)i*Ny+j)*Nz2;
        for (int k=0;k<Nz2;k++){
            double kz=(double)k/az; double k2=kx*kx+ky*ky+kz*kz;
            if (k2>=0.99 && k2<=kf2+0.01){ size_t id=row+k;
                for (int d=0;d<3;d++){ out[d][id][0]+=alpha*uhat[d][id][0]; out[d][id][1]+=alpha*uhat[d][id][1]; }
            }
        }
    }
}

static void box_step(BoxSolver *s, double dt, double *umax_out) {
    int Nx=s->Nx, Ny=s->Ny, Nz2=s->Nz2;
    double az=s->Lz/(2.0*M_PI), nu=s->nu;
    for (int d=0;d<3;d++) memcpy(s->u0[d], s->uhat[d], s->nc*sizeof(fftw_complex));
    box_rhs(s, s->u0, s->k0, umax_out);
    #pragma omp parallel for collapse(2)
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++){
        double kx=kidx(i,Nx), ky=kidx(j,Ny); size_t row=((size_t)i*Ny+j)*Nz2;
        for (int k=0;k<Nz2;k++){
            double kz=(double)k/az; double E=exp(-0.5*nu*(kx*kx+ky*ky+kz*kz)*dt); size_t id=row+k;
            for (int d=0;d<3;d++){
                s->uhat[d][id][0]=E*(s->u0[d][id][0]+0.5*dt*s->k0[d][id][0]);
                s->uhat[d][id][1]=E*(s->u0[d][id][1]+0.5*dt*s->k0[d][id][1]);
            }
        }
    }
    box_rhs(s, s->uhat, s->k1, NULL);
    #pragma omp parallel for collapse(2)
    for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++){
        double kx=kidx(i,Nx), ky=kidx(j,Ny); size_t row=((size_t)i*Ny+j)*Nz2;
        for (int k=0;k<Nz2;k++){
            double kz=(double)k/az; double E=exp(-0.5*nu*(kx*kx+ky*ky+kz*kz)*dt), E2=E*E; size_t id=row+k;
            for (int d=0;d<3;d++) for (int c=0;c<2;c++){
                double a0=E2*s->u0[d][id][c], g0=E2*s->k0[d][id][c], g1=E*s->k1[d][id][c];
                s->uhat[d][id][c]=a0+dt*(-g0+2*g1);
                s->u0[d][id][c]=a0+(dt/6.0)*(g0+4*g1);
            }
        }
    }
    box_rhs(s, s->uhat, s->k0, NULL);
    #pragma omp parallel for
    for (size_t id=0;id<s->nc;id++) for (int d=0;d<3;d++){
        s->uhat[d][id][0]=s->u0[d][id][0]+(dt/6.0)*s->k0[d][id][0];
        s->uhat[d][id][1]=s->u0[d][id][1]+(dt/6.0)*s->k0[d][id][1];
    }
    box_project(s, s->uhat);
}

static void box_prefilter_u(BoxSolver *s) {
    int Nx=s->Nx, Ny=s->Ny, Nz2=s->Nz2;
    for (int d=0;d<3;d++){
        #pragma omp parallel for collapse(2)
        for (int i=0;i<Nx;i++) for (int j=0;j<Ny;j++){
            double bxy=s->bsx[i]*s->bsy[j]; size_t row=((size_t)i*Ny+j)*Nz2;
            for (int k=0;k<Nz2;k++){
                double bf=bxy*s->bsz[k]; size_t id=row+k;
                s->work_c[0][id][0]=bf*s->uhat[d][id][0]; s->work_c[0][id][1]=bf*s->uhat[d][id][1];
            }
        }
        fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->u_phys[d]);
    }
}

static inline double bspl3(const double *f, const BoxSolver *s, double x, double y, double z) {
    x -= s->Lx * floor(x / s->Lx); y -= s->Ly * floor(y / s->Ly); z -= s->Lz * floor(z / s->Lz);
    double sx=x/s->hx, sy=y/s->hy, sz=z/s->hz;
    int ix=(int)floor(sx), iy=(int)floor(sy), iz=(int)floor(sz);
    double fx=sx-ix, fy=sy-iy, fz=sz-iz;
    double wx[4],wy[4],wz[4];
    double fx2=fx*fx,fx3=fx2*fx,mx=1-fx;
    wx[0]=mx*mx*mx/6; wx[1]=(3*fx3-6*fx2+4)/6; wx[2]=(-3*fx3+3*fx2+3*fx+1)/6; wx[3]=fx3/6;
    double fy2=fy*fy,fy3=fy2*fy,my=1-fy;
    wy[0]=my*my*my/6; wy[1]=(3*fy3-6*fy2+4)/6; wy[2]=(-3*fy3+3*fy2+3*fy+1)/6; wy[3]=fy3/6;
    double fz2=fz*fz,fz3=fz2*fz,mz=1-fz;
    wz[0]=mz*mz*mz/6; wz[1]=(3*fz3-6*fz2+4)/6; wz[2]=(-3*fz3+3*fz2+3*fz+1)/6; wz[3]=fz3/6;
    int jx[4],jy[4],jz[4];
    for (int a=0;a<4;a++){ jx[a]=(ix+a-1+s->Nx)%s->Nx; jy[a]=(iy+a-1+s->Ny)%s->Ny; jz[a]=(iz+a-1+s->Nz)%s->Nz; }
    double val=0;
    for (int a=0;a<4;a++){ size_t rx=(size_t)jx[a]*s->Ny; double vy=0;
        for (int b=0;b<4;b++){ const double *row=f+(rx+jy[b])*s->Nz;
            vy += wy[b]*(wz[0]*row[jz[0]]+wz[1]*row[jz[1]]+wz[2]*row[jz[2]]+wz[3]*row[jz[3]]);
        }
        val += wx[a]*vy;
    }
    return val;
}

/* Cell-linked-list O(Np) directional RDF g(r, |cos(theta)|) w.r.t. unit gravity vector ghat */
static void accum_rdf(int Np, const double *px, const double *py, const double *pz,
                      double Lx, double Ly, double Lz, const double ghat[3],
                      double rmin, double rmax, int nrb, int ncb, double *hist) {
    /* Linked list with cell size >= rmax */
    int ncx = (int)floor(Lx / rmax); if (ncx < 3) ncx = 3;
    int ncy = (int)floor(Ly / rmax); if (ncy < 3) ncy = 3;
    int ncz = (int)floor(Lz / rmax); if (ncz < 3) ncz = 3;
    int nctot = ncx * ncy * ncz;
    int *head = malloc(nctot * sizeof(int));
    int *next = malloc(Np * sizeof(int));
    for (int c=0;c<nctot;c++) head[c]=-1;
    double cx=Lx/ncx, cy=Ly/ncy, cz=Lz/ncz;
    for (int p=0;p<Np;p++){
        int ix=(int)(px[p]/cx); if (ix>=ncx) ix=ncx-1; if (ix<0) ix=0;
        int iy=(int)(py[p]/cy); if (iy>=ncy) iy=ncy-1; if (iy<0) iy=0;
        int iz=(int)(pz[p]/cz); if (iz>=ncz) iz=ncz-1; if (iz<0) iz=0;
        int c=(ix*ncy+iy)*ncz+iz;
        next[p]=head[c]; head[c]=p;
    }
    double lrm = log(rmin), dl = (log(rmax)-log(rmin))/nrb;
    double rmax2 = rmax*rmax, rmin2 = rmin*rmin;
    double g0=ghat[0], g1=ghat[1], g2=ghat[2];
    double hLx=0.5*Lx, hLy=0.5*Ly, hLz=0.5*Lz;
    #pragma omp parallel
    {
        double *lh = calloc(nrb*ncb, sizeof(double));
        #pragma omp for schedule(dynamic, 4)
        for (int ix=0; ix<ncx; ix++) {
            for (int iy=0; iy<ncy; iy++) {
                for (int iz=0; iz<ncz; iz++) {
                    int c0 = (ix*ncy+iy)*ncz+iz;
                    for (int p=head[c0]; p>=0; p=next[p]) {
                        double xp=px[p], yp=py[p], zp=pz[p];
                        for (int dx=-1; dx<=1; dx++) {
                            int nx=(ix+dx+ncx)%ncx;
                            for (int dy=-1; dy<=1; dy++) {
                                int ny=(iy+dy+ncy)%ncy;
                                for (int dz=-1; dz<=1; dz++) {
                                    int nz=(iz+dz+ncz)%ncz;
                                    int c1=(nx*ncy+ny)*ncz+nz;
                                    for (int q=head[c1]; q>=0; q=next[q]) {
                                        if (q <= p) continue;
                                        double rx=px[q]-xp, ry=py[q]-yp, rz=pz[q]-zp;
                                        if (rx > hLx) rx -= Lx; else if (rx < -hLx) rx += Lx;
                                        if (ry > hLy) ry -= Ly; else if (ry < -hLy) ry += Ly;
                                        if (rz > hLz) rz -= Lz; else if (rz < -hLz) rz += Lz;
                                        double r2 = rx*rx + ry*ry + rz*rz;
                                        if (r2 >= rmin2 && r2 < rmax2) {
                                            double r = sqrt(r2);
                                            int ir = (int)((log(r)-lrm)/dl);
                                            if (ir >= 0 && ir < nrb) {
                                                double ct = fabs((rx*g0 + ry*g1 + rz*g2)/r);
                                                int ic = (int)(ct * ncb);
                                                if (ic >= ncb) ic = ncb - 1;
                                                lh[ir*ncb + ic] += 1.0;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        #pragma omp critical
        for (int m=0; m<nrb*ncb; m++) hist[m] += lh[m];
        free(lh);
    }
    free(head); free(next);
}

int main(int argc, char **argv) {
    /* CLI: settling_rdf <out.csv> <Nx> <Ny> <Nz> <az> <nu> <eps_inj> <dt> <T_spin> <T_pwarm> <T_prod> <rdf_every> <Np> <St> <Fr> <slant:0|1> <seed> */
    if (argc < 18) {
        fprintf(stderr, "Usage: %s out.csv Nx Ny Nz az nu eps_inj dt T_spin T_pwarm T_prod rdf_every Np St Fr slant seed\n", argv[0]);
        return 1;
    }
    const char *outcsv = argv[1];
    int Nx=atoi(argv[2]), Ny=atoi(argv[3]), Nz=atoi(argv[4]);
    double az=atof(argv[5]), nu=atof(argv[6]), eps_inj=atof(argv[7]), dt=atof(argv[8]);
    double T_spin=atof(argv[9]), T_pwarm=atof(argv[10]), T_prod=atof(argv[11]);
    int rdf_every=atoi(argv[12]), Np=atoi(argv[13]);
    double St=atof(argv[14]), Fr=atof(argv[15]);
    int slant=atoi(argv[16]);
    uint64_t seed=strtoull(argv[17], NULL, 10);

    int nt=2; const char *env=getenv("OMP_NUM_THREADS"); if (env){ int t=atoi(env); if (t>=1&&t<=16) nt=t; }
    fftw_init_threads();
    BoxSolver *s = box_create(Nx, Ny, Nz, az, nu, eps_inj, 2.0, nt);
    box_init(s, seed, 1.0);
    double ghat[3];
    if (slant) {
        /* Mildly irrational direction close to z-axis (like Fouxon-Lee-Lee 2022) to suppress fast periodic wrap! */
        double gn = sqrt(1.0 + 0.13*0.13 + 0.29*0.29);
        ghat[0]=0.13/gn; ghat[1]=0.29/gn; ghat[2]=1.0/gn;
    } else {
        ghat[0]=0.0; ghat[1]=0.0; ghat[2]=1.0;
    }
    double t0 = omp_get_wtime();
    int n_spin = (int)llround(T_spin / dt);
    double eps_acc=0, E_acc=0; int n_acc=0;
    for (int st=1; st<=n_spin; st++){
        double um; box_step(s, dt, &um);
        if (um*dt/s->hx > 0.85 || !isfinite(um)){ fprintf(stderr,"BLOWUP spin %d\n",st); return 2; }
        if (st > n_spin/2 && st % 25 == 0){ double E, ep; box_stats(s,&E,&ep); E_acc+=E; eps_acc+=ep; n_acc++; }
    }
    double eps_ref = eps_acc/n_acc, E_ref = E_acc/n_acc;
    double eta_ref = pow(nu*nu*nu/eps_ref, 0.25), tau_ref = sqrt(nu/eps_ref);
    double up_ref = sqrt(2.0*E_ref/3.0), ReL_ref = sqrt(15.0/(nu*eps_ref))*up_ref*up_ref;
    double tau_p = St * tau_ref;
    double g_mag = pow(eps_ref, 0.75) / (Fr * pow(nu, 0.25));
    double vg_mag = g_mag * tau_p;
    double gx = -g_mag*ghat[0], gy = -g_mag*ghat[1], gz = -g_mag*ghat[2];
    double vg_dt_eta = vg_mag * dt / eta_ref;
    double ell_g_eta = g_mag * tau_p * tau_p / eta_ref;
    double ell_g_Lz = (g_mag * tau_p * tau_p) / s->Lz;
    printf("SETTLE %s | %dx%dx%d az=%.2f Re_lam=%.2f eta=%.5f kmax*eta=%.3f St=%.2f Fr=%.4f g=%.3f vg=%.3f vg*dt/eta=%.3f ell_g/eta=%.2f ell_g/Lz=%.3f\n",
           outcsv, Nx, Ny, Nz, az, ReL_ref, eta_ref, s->kx_max*eta_ref, St, Fr, g_mag, vg_mag, vg_dt_eta, ell_g_eta, ell_g_Lz);
    fflush(stdout);

    double *px=malloc(Np*sizeof(double)), *py=malloc(Np*sizeof(double)), *pz=malloc(Np*sizeof(double));
    double *vx=malloc(Np*sizeof(double)), *vy=malloc(Np*sizeof(double)), *vz=malloc(Np*sizeof(double));
    double *uold=malloc(3*Np*sizeof(double));
    box_prefilter_u(s);
    uint64_t pseed = seed ^ 0xa5a5a5a55a5a5a5aULL;
    for (int p=0;p<Np;p++){
        px[p]=s->Lx*rng_unif(&pseed); py[p]=s->Ly*rng_unif(&pseed); pz[p]=s->Lz*rng_unif(&pseed);
        double ux=bspl3(s->u_phys[0],s,px[p],py[p],pz[p]);
        double uy=bspl3(s->u_phys[1],s,px[p],py[p],pz[p]);
        double uz=bspl3(s->u_phys[2],s,px[p],py[p],pz[p]);
        vx[p]=ux+gx*tau_p; vy[p]=uy+gy*tau_p; vz[p]=uz+gz*tau_p;
        uold[3*p]=ux; uold[3*p+1]=uy; uold[3*p+2]=uz;
    }
    /* Warm up particles for T_pwarm (explicitly long enough relative to 1/lambda_1 ~ 13-20 tau_p!) */
    int n_pw = (int)llround(T_pwarm / dt); if (n_pw < 50) n_pw = 50;
    printf("  Particle warmup: %d steps (T_pwarm=%.3f = %.2f tau_p)\n", n_pw, n_pw*dt, (n_pw*dt)/tau_p);
    fflush(stdout);
    double r_st = dt / tau_p, e_st = exp(-r_st), w1 = 1.0 - e_st;
    double w2 = (r_st > 1e-4) ? (1.0 - w1/r_st) : (0.5*r_st - r_st*r_st/6.0);
    for (int st=1; st<=n_pw; st++){
        double um; box_step(s, dt, &um); box_prefilter_u(s);
        #pragma omp parallel for
        for (int p=0;p<Np;p++){
            double x0=px[p],y0=py[p],z0=pz[p], vx0=vx[p],vy0=vy[p],vz0=vz[p];
            double xp=x0+dt*vx0, yp=y0+dt*vy0, zp=z0+dt*vz0;
            double unx=bspl3(s->u_phys[0],s,xp,yp,zp), uny=bspl3(s->u_phys[1],s,xp,yp,zp), unz=bspl3(s->u_phys[2],s,xp,yp,zp);
            double vnx=e_st*vx0+w1*(uold[3*p]+gx*tau_p)+w2*(unx-uold[3*p]);
            double vny=e_st*vy0+w1*(uold[3*p+1]+gy*tau_p)+w2*(uny-uold[3*p+1]);
            double vnz=e_st*vz0+w1*(uold[3*p+2]+gz*tau_p)+w2*(unz-uold[3*p+2]);
            double x1=x0+0.5*dt*(vx0+vnx), y1=y0+0.5*dt*(vy0+vny), z1=z0+0.5*dt*(vz0+vnz);
            unx=bspl3(s->u_phys[0],s,x1,y1,z1); uny=bspl3(s->u_phys[1],s,x1,y1,z1); unz=bspl3(s->u_phys[2],s,x1,y1,z1);
            vnx=e_st*vx0+w1*(uold[3*p]+gx*tau_p)+w2*(unx-uold[3*p]);
            vny=e_st*vy0+w1*(uold[3*p+1]+gy*tau_p)+w2*(uny-uold[3*p+1]);
            vnz=e_st*vz0+w1*(uold[3*p+2]+gz*tau_p)+w2*(unz-uold[3*p+2]);
            px[p]=x1-s->Lx*floor(x1/s->Lx); py[p]=y1-s->Ly*floor(y1/s->Ly); pz[p]=z1-s->Lz*floor(z1/s->Lz);
            vx[p]=vnx; vy[p]=vny; vz[p]=vnz;
            uold[3*p]=unx; uold[3*p+1]=uny; uold[3*p+2]=unz;
        }
    }

    int nrb = 16, ncb = 10; /* r log-bins from 0.25*eta to 12*eta; |cos theta| uniform in [0, 1] */
    double rmin = 0.25 * eta_ref, rmax = fmin(12.0 * eta_ref, 0.3 * s->Lx);
    double *hist = calloc(nrb * ncb, sizeof(double));
    double *hist_snap = calloc(nrb * ncb, sizeof(double));
    double *hist_half1 = calloc(nrb * ncb, sizeof(double));
    double *hist_half2 = calloc(nrb * ncb, sizeof(double));
    double vol = s->Lx * s->Ly * s->Lz;
    double pairs_tot = 0.5 * (double)Np * (double)(Np - 1);
    double lrm = log(rmin), dl = (log(rmax)-log(rmin))/nrb;
    char serpath[512];
    snprintf(serpath, sizeof(serpath), "%s.series.csv", outcsv);
    FILE *fser = fopen(serpath, "w");
    fprintf(fser, "t_over_taup,E,eps,g_hor_1_3,g_ver_1_3,g_all_1_3,g_hor_05_15,g_ver_05_15\n");
    int n_rdf = 0;
    int n_prod = (int)llround(T_prod / dt);
    double Ep_acc=0, epsp_acc=0; int np_acc=0;
    for (int st=1; st<=n_prod; st++){
        double um; box_step(s, dt, &um);
        if (um*dt/s->hx > 0.85 || !isfinite(um)){ fprintf(stderr,"BLOWUP prod %d\n",st); return 2; }
        box_prefilter_u(s);
        #pragma omp parallel for
        for (int p=0;p<Np;p++){
            double x0=px[p],y0=py[p],z0=pz[p], vx0=vx[p],vy0=vy[p],vz0=vz[p];
            double xp=x0+dt*vx0, yp=y0+dt*vy0, zp=z0+dt*vz0;
            double unx=bspl3(s->u_phys[0],s,xp,yp,zp), uny=bspl3(s->u_phys[1],s,xp,yp,zp), unz=bspl3(s->u_phys[2],s,xp,yp,zp);
            double vnx=e_st*vx0+w1*(uold[3*p]+gx*tau_p)+w2*(unx-uold[3*p]);
            double vny=e_st*vy0+w1*(uold[3*p+1]+gy*tau_p)+w2*(uny-uold[3*p+1]);
            double vnz=e_st*vz0+w1*(uold[3*p+2]+gz*tau_p)+w2*(unz-uold[3*p+2]);
            double x1=x0+0.5*dt*(vx0+vnx), y1=y0+0.5*dt*(vy0+vny), z1=z0+0.5*dt*(vz0+vnz);
            unx=bspl3(s->u_phys[0],s,x1,y1,z1); uny=bspl3(s->u_phys[1],s,x1,y1,z1); unz=bspl3(s->u_phys[2],s,x1,y1,z1);
            vnx=e_st*vx0+w1*(uold[3*p]+gx*tau_p)+w2*(unx-uold[3*p]);
            vny=e_st*vy0+w1*(uold[3*p+1]+gy*tau_p)+w2*(uny-uold[3*p+1]);
            vnz=e_st*vz0+w1*(uold[3*p+2]+gz*tau_p)+w2*(unz-uold[3*p+2]);
            px[p]=x1-s->Lx*floor(x1/s->Lx); py[p]=y1-s->Ly*floor(y1/s->Ly); pz[p]=z1-s->Lz*floor(z1/s->Lz);
            vx[p]=vnx; vy[p]=vny; vz[p]=vnz;
            uold[3*p]=unx; uold[3*p+1]=uny; uold[3*p+2]=unz;
        }
        if (st % rdf_every == 0) {
            memset(hist_snap, 0, nrb*ncb*sizeof(double));
            accum_rdf(Np, px, py, pz, s->Lx, s->Ly, s->Lz, ghat, rmin, rmax, nrb, ncb, hist_snap);
            for (int m=0;m<nrb*ncb;m++){
                hist[m] += hist_snap[m];
                if (st <= n_prod/2) hist_half1[m] += hist_snap[m];
                else hist_half2[m] += hist_snap[m];
            }
            n_rdf++;
            double E, ep; box_stats(s,&E,&ep); Ep_acc+=E; epsp_acc+=ep; np_acc++;
            /* Per-snapshot stationarity series (bins in [1,3] eta and [0.5,1.5] eta) */
            double c_h13=0,e_h13=0,c_v13=0,e_v13=0,c_a13=0,e_a13=0;
            double c_h05=0,e_h05=0,c_v05=0,e_v05=0;
            for (int ir=0; ir<nrb; ir++) {
                double r0=exp(lrm+ir*dl), r1=exp(lrm+(ir+1)*dl), rc_e=sqrt(r0*r1)/eta_ref;
                double dV=(4.0*M_PI/3.0)*(r1*r1*r1-r0*r0*r0)/ncb;
                double es = pairs_tot * (dV / vol);
                if (rc_e >= 1.0 && rc_e <= 3.0) {
                    c_h13 += hist_snap[ir*ncb+0]+hist_snap[ir*ncb+1]; e_h13 += 2*es;
                    c_v13 += hist_snap[ir*ncb+8]+hist_snap[ir*ncb+9]; e_v13 += 2*es;
                    for (int ic=0;ic<ncb;ic++) c_a13 += hist_snap[ir*ncb+ic];
                    e_a13 += ncb*es;
                }
                if (rc_e >= 0.5 && rc_e <= 1.5) {
                    c_h05 += hist_snap[ir*ncb+0]+hist_snap[ir*ncb+1]; e_h05 += 2*es;
                    c_v05 += hist_snap[ir*ncb+8]+hist_snap[ir*ncb+9]; e_v05 += 2*es;
                }
            }
            fprintf(fser, "%.4f,%.6e,%.6e,%.5f,%.5f,%.5f,%.5f,%.5f\n",
                    (st*dt)/tau_p, E, ep,
                    e_h13>0?c_h13/e_h13:0, e_v13>0?c_v13/e_v13:0, e_a13>0?c_a13/e_a13:0,
                    e_h05>0?c_h05/e_h05:0, e_v05>0?c_v05/e_v05:0);
            fflush(fser);
        }
    }
    fclose(fser);
    double E_m=Ep_acc/np_acc, eps_m=epsp_acc/np_acc;
    double eta_m=pow(nu*nu*nu/eps_m,0.25), up_m=sqrt(2*E_m/3.0), ReL_m=sqrt(15/(nu*eps_m))*up_m*up_m;
    int nh1 = n_rdf / 2, nh2 = n_rdf - nh1;
    if (nh1 < 1) nh1 = 1;
    if (nh2 < 1) nh2 = 1;

    FILE *fp = fopen(outcsv, "w");
    fprintf(fp, "# Nx=%d Ny=%d Nz=%d az=%.3f nu=%.6g Re_lam=%.4f eps=%.6e eta=%.6e kmax_eta=%.4f St=%.4f Fr=%.5f slant=%d Np=%d n_rdf=%d T_pwarm=%.3f T_prod=%.3f dt=%.5f vg_dt_eta=%.4f ell_g_Lz=%.4f wall=%.1fs\n",
            Nx, Ny, Nz, az, nu, ReL_m, eps_m, eta_m, s->kx_max*eta_m, St, Fr, slant, Np, n_rdf, T_pwarm, T_prod, dt, vg_dt_eta, ell_g_Lz, omp_get_wtime()-t0);
    fprintf(fp, "r_over_eta,cos_lo,cos_hi,g,g_half1,g_half2,counts\n");
    for (int ir=0; ir<nrb; ir++){
        double r0 = exp(lrm + ir*dl), r1 = exp(lrm + (ir+1)*dl);
        double rc = sqrt(r0*r1);
        double dV_shell = (4.0*M_PI/3.0)*(r1*r1*r1 - r0*r0*r0);
        for (int ic=0; ic<ncb; ic++){
            double dV = dV_shell / ncb;
            double exp_per_snap = pairs_tot * (dV / vol);
            double g_val = hist[ir*ncb+ic] / (n_rdf * exp_per_snap);
            double g1 = hist_half1[ir*ncb+ic] / (nh1 * exp_per_snap);
            double g2 = hist_half2[ir*ncb+ic] / (nh2 * exp_per_snap);
            fprintf(fp, "%.6f,%.3f,%.3f,%.6f,%.6f,%.6f,%.0f\n",
                    rc/eta_m, (double)ic/ncb, (double)(ic+1)/ncb, g_val, g1, g2, hist[ir*ncb+ic]);
        }
    }
    fclose(fp);
    printf("DONE %s (%.1fs): Re_lam=%.2f n_rdf=%d | r~1eta: g(0)/g(pi/2) check:\n", outcsv, omp_get_wtime()-t0, ReL_m, n_rdf);
    for (int ir=0; ir<nrb; ir+=3){
        double r0=exp(lrm+ir*dl), r1=exp(lrm+(ir+1)*dl), rc=sqrt(r0*r1);
        double dV=(4.0*M_PI/3.0)*(r1*r1*r1-r0*r0*r0)/ncb;
        double e=n_rdf*pairs_tot*(dV/vol);
        double g_hor = hist[ir*ncb+0]/e, g_ver = hist[ir*ncb+(ncb-1)]/e;
        printf("  r/eta=%.2f: g_hor(cos<0.1)=%.3f, g_ver(cos>0.9)=%.3f, ratio=%.3f (cnt_h=%.0f, cnt_v=%.0f)\n",
               rc/eta_m, g_hor, g_ver, g_ver/(g_hor>1e-9?g_hor:1e-9), hist[ir*ncb+0], hist[ir*ncb+(ncb-1)]);
    }
    free(px);free(py);free(pz);free(vx);free(vy);free(vz);free(uold);
    free(hist);free(hist_snap);free(hist_half1);free(hist_half2);
    box_free(s);
    fftw_cleanup_threads();
    return 0;
}
