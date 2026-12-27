#ifndef FFTW3_MIN_H
#define FFTW3_MIN_H

#ifdef USE_SYSTEM_FFTW3_H
#include <fftw3.h>
#else
#include <stddef.h>

typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;

#define FFTW_MEASURE  (0U)
#define FFTW_ESTIMATE (1U << 6)

#ifdef __cplusplus
extern "C" {
#endif

extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2,
                                     double *in, fftw_complex *out,
                                     unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2,
                                     fftw_complex *in, double *out,
                                     unsigned flags);
extern void fftw_execute(const fftw_plan p);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);
extern void fftw_cleanup(void);

extern int fftw_init_threads(void);
extern void fftw_plan_with_nthreads(int nthreads);
extern void fftw_cleanup_threads(void);

#ifdef __cplusplus
}
#endif
#endif /* USE_SYSTEM_FFTW3_H */

#endif /* FFTW3_MIN_H */
