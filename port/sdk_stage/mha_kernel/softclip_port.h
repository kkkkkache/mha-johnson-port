/* softclip_port.h - broadband soft-clipping limiter, ported from openMHA
 * plugin "softclip" (mha/plugins/softclip, 114 lines).
 *
 * Algorithm (identical to original):
 *   start_lin = 2e-5 * 10^(0.05*start_dB)      (double pow, stored float)
 *   alpha     = slope_dB - 1
 *   attack = 1st-order lowpass (o1flt_lowpass_t), tau_attack
 *   decay  = 1st-order max tracker (o1flt_maxtrack_t), tau_decay
 *   both filters start at start_lin (cfg_t ctor passes it as startval)
 *   per sample:
 *     val = decay(attack(|x|))
 *     if (val > start_lin) x *= (val/start_lin)^alpha
 *
 * Notes
 *  - the per-sample pow() is in the audio path (same as dc_simple's 10^(g/20)).
 *    On a DSP this wants a table or a fast pow; kept faithful here.
 *  - filter coefficients come from mhaport_o1_lp_coeffs(tau, srate); the max
 *    tracker uses (0,1) for the rising branch (tau_attack=0) and the
 *    exponential decay for the falling branch, exactly as
 *    MHAFilter::o1flt_maxtrack_t::set_tau does.
 *  - changing tau/start/slope re-creates cfg_t in openMHA, i.e. the filter
 *    state is reset to start_lin.
 */
#ifndef SOFTCLIP_PORT_H
#define SOFTCLIP_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct softclip softclip_t;

size_t softclip_memsize(unsigned channels);
int    softclip_init_inplace(void *mem, size_t bytes, softclip_t **s,
                             unsigned channels, unsigned sample_rate);
/* tau_attack/tau_decay in s, start_dB absolute level (Pa->dB SPL scale),
 * slope_db in dB/dB. Resets filter state to start_lin. */
int    softclip_set_params(softclip_t *s, float tau_attack, float tau_decay,
                           float start_dB, float slope_db);

/* in-place, interleaved: buf[ch + channels*k] */
void   softclip_process(softclip_t *s, float *buf, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif
