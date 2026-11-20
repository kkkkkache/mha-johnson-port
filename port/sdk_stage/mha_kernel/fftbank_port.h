/* fftbank_port.h - time-domain FIR filterbank driven by the fftfb band
 * weights, ported from
 *   MHAOvlFilter::overlap_save_filterbank_t  (libmha/src/mha_fftfb.cpp:842)
 *   MHAFilter::smoothspec_t::spec2fir        (mha_filter.cpp:665-731)
 *   MHAFilter::fftfilterbank_t               (mha_filter.cpp:740-826)
 * which together implement the "fftfilterbank" plugin.
 *
 * Chain reproduced:
 *   1. band weights (fftfb) are taken as a REAL spectrum, one channel per band
 *   2. spec2fir, linear phase (default phasemodel): inverse FFT, multiply by a
 *      hanning window of length W = fftlen-fragsize+1 split around the IR,
 *      scale by 1/fftlen, then shift the a-causal IR to the start
 *   3. set_ir: zero-pad the IR to fftlen, FFT it and multiply the spectrum by
 *      fftlen (cancels the 1/N of the FFT wrapper -> raw DFT of h)
 *   4. process: zero-pad the input block to fftlen, FFT (1/N), multiply per
 *      band, inverse FFT, then accumulate the convolution tail
 *      (overlap-add, tail length fftlen-fragsize)
 *
 * Output channel layout: out channel = in_channel*firchannels + band, exactly
 * like fftfilterbank_t.
 *
 * Not ported: phasemodel=minimal (cepstral minimum phase).  The plugin default
 * is linear phase, and every example chain uses it.
 */
#ifndef FFTBANK_PORT_H
#define FFTBANK_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct fftbank fftbank_t;

size_t fftbank_memsize(unsigned fragsize, unsigned inputchannels,
                       unsigned firchannels, unsigned fftlen);
size_t fftbank_arena_memsize(unsigned fftlen);

/* arena holds the kissfft plans (see stft_alloc.h) */
int  fftbank_init(void *mem, size_t bytes, fftbank_t **fb,
                  void *arena, size_t arena_bytes,
                  unsigned fragsize, unsigned inputchannels,
                  unsigned firchannels, unsigned fftlen);

/* Build the linear-phase FIRs from real band weights.
 * weights: firchannels * nbins, band-major (as produced by fftfb_weights),
 *          nbins = fftlen/2+1
 * ir_out:  ir_frames * firchannels, interleaved (ir_frames = fftlen-fragsize+1)
 * Returns the IR length actually used. */
unsigned fftbank_ir_from_weights(fftbank_t *fb, const float *weights,
                                 float *ir_out);

/* install IRs (ir_frames * firchannels, interleaved) */
int  fftbank_set_ir(fftbank_t *fb, const float *ir, unsigned ir_frames);

/* in:  fragsize * inputchannels,  interleaved
 * out: fragsize * inputchannels*firchannels, interleaved */
void fftbank_process(fftbank_t *fb, const float *in, float *out);

unsigned fftbank_output_channels(const fftbank_t *fb);

#ifdef __cplusplus
}
#endif
#endif
