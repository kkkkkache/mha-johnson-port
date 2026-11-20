/* mhaport.h - shared helpers for openMHA algorithm kernels ported
 * off the openMHA framework (target: Cadence HiFi 5 DSP, float32).
 *
 * Semantics of every helper mirror the original libmha implementation
 * exactly (bit-level), see pointers in comments.
 */
#ifndef MHAPORT_H
#define MHAPORT_H

#include <math.h>
#include <float.h>

#ifdef __cplusplus
extern "C" {
#endif

/* status codes */
#define MHAPORT_OK            0
#define MHAPORT_EINVAL       -1
#define MHAPORT_ENOMEM       -2

/* ---- MHAFilter::make_friendly_number (libmha/src/mha_filter.hh:41) ----
 * flush denormals/underflow to zero, replace inf/nan with zero */
static inline float mhaport_friendly(float x)
{
    if (!(-FLT_MAX <= x && x <= FLT_MAX)) /* catches inf and NaN */
        return 0.0f;
    if (x > 0.0f && x < FLT_MIN)
        return 0.0f;
    if (x < 0.0f && x > -FLT_MIN)
        return 0.0f;
    return x;
}

/* ---- MHASignal::pa2dbspl (libmha/src/mha_signal.hh:130) ----
 * linear Pa -> dB SPL with 5e4 reference and floor eps */
static inline float mhaport_pa2dbspl(float x, float eps)
{
    /* original: 20.0f * log10f(5e+4f * std::max(x, eps)) */
    float m = (x > eps) ? x : eps;
    return 20.0f * log10f(5e+4f * m);
}

/* ---- MHAFilter::o1_lp_coeffs (libmha/src/mha_filter.cpp:590) ----
 * first order lowpass coefficients; original computes exp() on doubles
 * (argument -1.0/(tau*fs) is a double expression) and stores to float */
static inline void mhaport_o1_lp_coeffs(float tau, float fs,
                                        float *c1, float *c2)
{
    if (tau > 0.0f && fs > 0.0f)
        *c1 = (float)exp(-1.0 / ((double)tau * (double)fs));
    else
        *c1 = 0.0f;
    *c2 = 1.0f - *c1;
}


/* ---- double-precision variant of make_friendly_number ----
 * MHAFilter::filter_t keeps coefficients and state in double; the
 * original template is instantiated for double there (mha_filter.hh:41). */
static inline double mhaport_friendly_d(double x)
{
    if (!(-DBL_MAX <= x && x <= DBL_MAX)) /* catches inf and NaN */
        return 0.0;
    if (x > 0.0 && x < DBL_MIN)
        return 0.0;
    if (x < 0.0 && x > -DBL_MIN)
        return 0.0;
    return x;
}
#ifdef __cplusplus
}
#endif
#endif /* MHAPORT_H */
