/* iir_port.h - generic IIR filter (direct form II), ported from openMHA
 * plugin "iirfilter" (mha/plugins/iirfilter, 62 lines) whose whole DSP is
 * MHAFilter::iir_filter_t / iir_filter_state_t / filter_t
 * (libmha/src/mha_filter.cpp:27-176, 357-410).
 *
 * Semantics preserved (numerics matter here):
 *  - coefficients A/B and the delay lines are kept in **double**, exactly like
 *    filter_t (A, B, state are double[]); the audio samples are float.
 *  - normalisation by A[0] happens once, in float arithmetic, when the
 *    coefficients are installed (iir_filter_state_t ctor):
 *        A[0] = 1;  A[k] = cf_A[k]/A0;  B[k] = cf_B[k]/A0;   (A0 is float)
 *  - installing coefficients resets the delay lines to zero (the ctor news a
 *    fresh filter_t).  Installing coefficients is therefore a *state reset*,
 *    the same as pushing a new config in openMHA.
 *  - per frame/channel, direct form II:
 *        shift state, state[0] = x,
 *        state[0] -= sum_{n>=1} state[n]*A[n],  friendly(state[0]),
 *        y = sum_{n=0..len_B-1} state[n]*B[n],  y /= A[0], friendly(y)
 *    The accumulator y is a float running sum (dest[] is mha_real_t) while the
 *    products are double, so each += rounds to float - replicated here.
 *  - len = max(len_A, len_B) delay slots per channel.
 */
#ifndef IIR_PORT_H
#define IIR_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct iir iir_t;

size_t iir_memsize(unsigned channels, unsigned len_A, unsigned len_B);
int    iir_init_inplace(void *mem, size_t bytes, iir_t **s,
                        unsigned channels, unsigned len_A, unsigned len_B);
/* install coefficients (resets delay lines). nA/nB must match init. */
int    iir_set_coeffs(iir_t *s, const float *cf_A, unsigned nA,
                      const float *cf_B, unsigned nB);
void   iir_reset_state(iir_t *s);

/* in-place, interleaved: buf[ch + channels*k] */
void   iir_process(iir_t *s, float *buf, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif
