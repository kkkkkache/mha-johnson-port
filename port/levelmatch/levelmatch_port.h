/* levelmatch_port.h - input level matching between channel pairs, ported from
 * openMHA plugin "level_matching" (mha/plugins/level_matching, 245 lines).
 *
 * Wave-domain algorithm (level_matching_config_t::process(mha_wave_t*)):
 *   1. tmp = FIR_lowpass(s)              designed with firdesign_lowpass
 *      (MHAFilter::filter_t with A={1}, B=fir  ==  the iir_port kernel)
 *   2. for every configured channel pair (a,b):
 *        la = pa2dbspl(max(2e-10, rms(tmp, a)))
 *        lb = pa2dbspl(max(2e-10, rms(tmp, b)))
 *        mismatch = lp_level(la - lb)     one-pole lowpass, tau = lp_level_tau
 *        scale channel b by db2lin(clamp(mismatch, -range, +range))
 *
 * `rms(tmp, ch)` is MHASignal::rmslevel over the block (sqrt of the mean of
 * squares, float accumulator), `pa2dbspl(x) = 20*log10(5e4*x)`.
 *
 * The FIR coefficients are an input here: the reference designs them with an
 * FFT of length fs (see firdesign_port.h), which is a design-time step, not
 * something to run on the DSP working buffer.
 */
#ifndef LEVELMATCH_PORT_H
#define LEVELMATCH_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct levelmatch levelmatch_t;

size_t levelmatch_memsize(unsigned channels, unsigned npairs,
                          unsigned fir_len, unsigned max_frames);
/* fir: fir_len coefficients (A[0]=1 implied), level_tau in s, range in dB.
 * NOTE level_rate is the rate at which the level mismatch filter is called,
 * i.e. the BLOCK rate (srate/fragsize), because the mismatch is computed once
 * per block (openMHA: channel_pair(..., cfg_.srate/cfg_.fragsize, level_tau_)).
 * The mismatch filter starts at 1 dB (the plugin passes startval 1.0f). */
int  levelmatch_init(void *mem, size_t bytes, levelmatch_t **lm,
                     unsigned channels, unsigned npairs,
                     float level_rate, const float *fir, unsigned fir_len,
                     float level_tau, float range, unsigned max_frames);
/* pairs: 2*npairs channel indices */
int  levelmatch_set_pairs(levelmatch_t *lm, const unsigned *pairs);
/* in-place, interleaved: buf[ch + channels*k] */
void levelmatch_process(levelmatch_t *lm, float *buf, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif
