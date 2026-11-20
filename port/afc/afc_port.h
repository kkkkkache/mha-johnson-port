/* afc_port.h - adaptive feedback canceller, ported from openMHA plugin
 * "adaptive_feedback_canceller" (mha/plugins/adaptive_feedback_canceller, 379
 * lines): prediction-error method, single-channel-per-band NLMS on an FIR
 * estimate of the acoustic feedback path.
 *
 * Structure of the reference process() call, split at the forward-path
 * sub-plugin so the DSP can run its own forward path between the two halves:
 *
 *   afc_forward(mic, &forward):
 *       ERR    = mic - FBsig_estim(previous frame)
 *       forward = delay_forward_path(ERR)        (per-channel delay line)
 *   [ caller runs the forward path: forward -> LS ]   (e.g. gain/compression)
 *   afc_backward(LS, out):
 *       out      = LS                            (LSsig_output, no extra delay)
 *       white_ls = delay_update(LS)              (per-channel delay line)
 *       NLMS: for each frame (oldest window in ring buffer, ntaps = filter_length):
 *           p    = sum(rb[tap]^2)                        (power before update)
 *           est  = stepsize * ERR / (p + min_const)
 *           B[tap] += est * rb[ntaps-1-tap]   (no_update blocks respected)
 *           ring: discard(1), write(white_ls frame)
 *       LS       = delay_roundtrip(LS)           (per-channel delay line, in place)
 *       FBsig_estim = FIR_B(LS)                  (B coefficients = the estimate)
 *
 * Numerical conventions kept from the C++:
 *   - FIR B coefficients and filter state accumulate in double; products with
 *     float signals round to float first, exactly like `dest += state[n]*B[n]`
 *     with float dest / double operands.
 *   - power accumulates float(v*v) where v*v is exact in double.
 *   - tap updates are clamped to +-1e20 (make_friendly_number_by_limiting).
 *   - use_lpc_decorr is ported in its reference state: the LPC filter is
 *     identity and white_ERRsig stays zero, i.e. no adaptation (the plugin
 *     documents it as "not yet implemented").
 */
#ifndef AFC_PORT_H
#define AFC_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct afc afc_t;

size_t afc_memsize(unsigned channels, unsigned fragsize, unsigned ntaps,
                   int delay_forward_path, int delay_roundtrip,
                   int delay_update);
void afc_reset(afc_t *a);
int  afc_init(void *mem, size_t bytes, afc_t **a,
              unsigned channels, unsigned fragsize, unsigned ntaps,
              float stepsize, float min_const, unsigned blocks_no_update,
              int delay_forward_path,   /* >= 0, uniform across channels */
              int delay_roundtrip,      /* >= 0  (measured - fragsize)   */
              int delay_update,         /* >= 0  (measured - 1)          */
              int use_lpc_decorr);      /* 0 = normal, 1 = reference stub */

/* phase 1: `mic` (fragsize x channels) in, delayed prediction error out.
 * forward_out may alias mic. */
void afc_forward(afc_t *a, const float *mic, float *forward_out);

/* phase 2: forward-path-processed block in, undelayed output block out.
 * out must not alias ls_in; ls_in is modified (roundtrip delay is applied
 * in place, like the reference). */
void afc_backward(afc_t *a, const float *ls_in, float *out);

/* read back the current feedback-path estimate (ntaps x channels) */
const double *afc_taps(const afc_t *a);

#ifdef __cplusplus
}
#endif
#endif
