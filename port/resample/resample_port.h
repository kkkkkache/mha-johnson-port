/* resample_port.h - rational polyphase sample-rate converter, ported from
 *   MHAFilter::polyphase_resampling_t              (mha_filter.cpp:1077-1190)
 *   MHAFilter::blockprocessing_polyphase_resampling_t (mha_filter.cpp:1192-1300)
 *   MHAFilter::resampling_factors / gcd / sinc
 *   MHASignal::ringbuffer_t                        (mha_signal.hh:1028)
 * which implement the "resampling" plugin (mha/plugins/resampling, 218 lines).
 *
 * Structure of the reference
 * -------------------------
 * polyphase core:
 *   up/down factors from resampling_factors(source, target)  (rational, gcd
 *   reduced; the source/target rates must produce integers at a common factor)
 *   windowed-sinc anti-aliasing filter at the interpolation rate:
 *       q = nyquist_ratio / max(up, down)
 *       h[k] = w[k] * sinc(pi*q*(k - (n_irs-1)/2))      (w = the window passed in,
 *                                                        MHAWindow::fun_t hanning)
 *       h[k] *= up / sum(h)
 *   a ringbuffer holds the source samples; read() walks the interpolated grid:
 *       for each output frame: input_index = now/up, conv_index = now % up
 *       accumulate h[conv] * x[input] while conv < n_irs, then now += down
 *       afterwards discard the consumed input frames and rebase now
 *
 * block wrapper:
 *   own the ringbuffer sizing, prefill and minimum delay so that write(one
 *   source block) / can_read() / read(one target block) can be used in a loop
 *
 * The plugin itself just brackets a sub-plugin with two of these
 * (outer->inner, inner->outer); `resample_*` here are the two converters, and
 * the caller performs that loop, exactly like the mband port does with its
 * compressor.
 */
#ifndef RESAMPLE_PORT_H
#define RESAMPLE_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct resampler resampler_t;

/* memory needed for the given configuration (see resample_init) */
size_t resample_memsize(unsigned channels, unsigned source_fragsize,
                        float source_srate, unsigned target_fragsize,
                        float target_srate, float irslen, int add_delay);

/* nyquist_ratio ~ 0.8..0.9, irslen in seconds, add_delay selects the
 * "prevent underrun" delay variant of the reference */
int  resample_init(void *mem, size_t bytes, resampler_t **r,
                   unsigned channels,
                   unsigned source_fragsize, float source_srate,
                   unsigned target_fragsize, float target_srate,
                   float nyquist_ratio, float irslen, int add_delay);

unsigned resample_up(const resampler_t *r);
unsigned resample_down(const resampler_t *r);
unsigned resample_source_fragsize(const resampler_t *r);
unsigned resample_target_fragsize(const resampler_t *r);

/* push one source block (source_fragsize frames, interleaved) */
void resample_write(resampler_t *r, const float *block);
/* enough data for one target block? */
int  resample_can_read(const resampler_t *r);
/* pop one target block (target_fragsize frames, interleaved) */
void resample_read(resampler_t *r, float *out);

#ifdef __cplusplus
}
#endif
#endif
