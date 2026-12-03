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
#include <stdint.h>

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

/* ---- single-precision fast exp/log (atanh series + range reduction) ----
 * HiFi 5 has no hardware double: the double log()/exp() per FFT bin in the
 * nr stages and the per-sample log10f/pow() in the broadband compressor are
 * software-emulated there. These helpers keep every step in float32.
 *
 * Accuracy (PC, step-by-step float32 recompute vs double libm, measured):
 *   fast_logf  relative error <= 2.1e-7,  fast_expf <= 4e-7 (full range)
 * far below the 1e-4 port comparison tolerance. Non-finite edges mirror
 * expf/logf (x <= 0 -> -inf/NaN, exp overflow -> +inf); callers apply
 * make_friendly_number where the original does, so flushed results match.
 * Overflow threshold of exp is slightly early (|x| > ~88.4 vs 88.7); the
 * only site without friendly() downstream (npest GLR) saturates explicitly.
 * NOTE: these are NOT bit-exact to libm - do not use where bit-level
 * parity with the original is still asserted. */
#define MHAPORT_LN2     0.693147180559945f
#define MHAPORT_INV_LN2 1.4426950408889634f
#define MHAPORT_LN2_HI  0.693359375f             /* exact in float32        */
#define MHAPORT_LN2_LO  -2.121944400546705e-4f   /* ln2 - ln2hi, keeps r exact */

static inline float mhaport_fast_logf(float x)
{
    union { float f; int32_t i; } u;
    int32_t e;
    float m, s, s2;
    if (!(x > 0.0f))                       /* zero, negative, NaN */
        return x == 0.0f ? -INFINITY : (float)NAN;
    u.f = x;
    if (u.i <= 0x007FFFFF) {               /* denormal: scale by 2^25 */
        u.f = x * 33554432.0f;
        return mhaport_fast_logf(u.f) - 25.0f * MHAPORT_LN2;
    }
    e = ((u.i >> 23) & 0xFF) - 127;        /* unbiased exponent */
    u.i = (u.i & 0x007FFFFF) | 0x3F800000; /* m in [1, 2) */
    m = u.f;
    /* keep m in [sqrt(1/2), sqrt(2)) -> |s| <= 0.1716 */
    if (m > 1.4142135f) {
        m *= 0.5f;
        e += 1;
    }
    s = (m - 1.0f) / (m + 1.0f);
    s2 = s * s;
    /* log(m) = 2*atanh(s) = 2s(1 + s2/3 + s2^2/5 + s2^3/7 + s2^4/9);
     * series tail <= 3e-8 abs at |s| = 0.1716 */
    s2 = s2 * (1.0f / 3.0f + s2 * (0.2f + s2 * (1.0f / 7.0f + s2 * (1.0f / 9.0f))));
    return 2.0f * s * (1.0f + s2) + (float)e * MHAPORT_LN2;
}

static inline float mhaport_fast_expf(float x)
{
    union { float f; int32_t i; } u;
    int k;
    float r;
    if (x != x)                            /* NaN in, NaN out */
        return x;
    k = (int)(x * MHAPORT_INV_LN2 + (x >= 0.0f ? 0.5f : -0.5f));
    if (k > 127)
        return INFINITY;
    if (k < -126)
        return 0.0f;                       /* exp < min normal; callers flush */
    /* r = x - k*ln2, via hi/lo split: k*ln2hi is exact in float32 and the
     * Sterbenz-exact subtraction keeps r accurate for large |k| too */
    r = (x - (float)k * MHAPORT_LN2_HI) - (float)k * MHAPORT_LN2_LO;
    /* exp(r), Taylor to r^7: tail r^8/8! <= 5e-9 */
    r = 1.0f + r * (1.0f + r * (0.5f + r * (1.0f / 6.0f + r * (1.0f / 24.0f
        + r * (1.0f / 120.0f + r * (1.0f / 720.0f + r * (1.0f / 5040.0f)))))));
    u.i = (k + 127) << 23;                 /* 2^k */
    return r * u.f;
}

/* pa2dbspl with the per-sample log10f replaced by fast_logf */
static inline float mhaport_pa2dbspl_fast(float x, float eps)
{
    float m = (x > eps) ? x : eps;
    return mhaport_fast_logf(5e+4f * m) * (20.0f / 2.302585092994046f);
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
