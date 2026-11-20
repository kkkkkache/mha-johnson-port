/* nlms_port.h - NLMS adaptive filter, ported from
 * openMHA plugin "nlms_wave" (mha/plugins/nlms_wave/nlms_wave.cpp, 439 lines).
 *
 * openMHA-specific couplings replaced by an explicit interface:
 *   - AC variables name_u/name_d/name_e  -> u[], d[], e[] arguments
 *     (e may be NULL: error computed internally, mirrors empty name_e)
 *   - stream input s (filtered input uflt) -> uflt[] argument
 *   - output fuflt -> out[] argument
 *   - AC publish of F (insert()) -> dropped (read taps via nlms_get_taps if needed)
 *
 * Semantics preserved (bit-level on default build):
 *  - per channel: error = rho*(y_prev - fu_prev) or rho*e[k]
 *  - normalization: kw [none default sum] -> indices 0/1/2
 *      0 none: no normalization
 *      1 default: err /= (Pu[ch] + c)
 *      2 sum:     P_Sum = lambda*P_Sum + (1-lambda)*(err^2 + U_read^2);
 *                 err /= (P_Sum*ntaps + c)
 *  - estimation: kw [previous current] -> indices 0/1
 *      0 previous: taps updated from history, current sample shifted in after
 *      1 current:  oldest tap energy removed, current sample included in update
 *  - tap coefficients limited to +-1e20 (mirrors make_friendly_number_by_limiting)
 *  - F/U/Uflt zero-initialized (mirrors MHASignal::waveform_t ctor memset)
 *
 * Known upstream quirk, replicated as documented behavior:
 *  - NORM_SUM reads the delay line at index (ch + channels*k) which lies
 *    outside the ntaps*channels delay buffer when frames > ntaps. In openMHA
 *    this reads adjacent heap (nondeterministic). Here the U/Uflt history
 *    buffers are allocated with (ntaps + max_block) channels-steps so the read
 *    is deterministic (zeros beyond the delay line).
 */
#ifndef NLMS_PORT_H
#define NLMS_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define NLMS_NORM_NONE    0
#define NLMS_NORM_DEFAULT 1
#define NLMS_NORM_SUM     2
#define NLMS_ESTIM_PREV   0
#define NLMS_ESTIM_CUR    1

typedef struct {
    float    rho;          /* convergence coefficient, (0,2] */
    float    c;            /* stabilization parameter, >0 */
    float    lambda_smooth;/* sum-norm smoothing, [0,1) */
    unsigned ntaps;        /* number of filter taps */
    unsigned norm_type;    /* NLMS_NORM_* */
    unsigned estim_type;   /* NLMS_ESTIM_* */
    int      n_no_update;  /* iterations without tap update */
} nlms_params_t;

typedef struct nlms nlms_t;

size_t nlms_memsize(unsigned channels, unsigned ntaps, unsigned max_block);
int    nlms_init_inplace(void *mem, size_t bytes, nlms_t **s,
                         unsigned channels, unsigned ntaps, unsigned max_block);
void   nlms_set_params(nlms_t *s, const nlms_params_t *p);

/* one processing block. All arrays interleaved (idx = ch + channels*k).
 * e may be NULL -> internal error = rho*(y_prev - fu_prev).
 * uflt may be NULL -> treated as zeros (filters a zero delayed input).
 * out receives the filtered input fuflt. */
void nlms_process(nlms_t *s, const float *u, const float *d,
                  const float *e, const float *uflt,
                  float *out, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif
