/* levelmeter_port.h - broadband RMS / peak meter, ported from openMHA
 * plugin "levelmeter" (mha/plugins/levelmeter, 112 lines) whose DSP is
 * MHASignal::async_rmslevel_t (libmha/src/mha_signal.cpp:2371-2441).
 *
 * Semantics preserved:
 *  - circular buffer of `ring_frames` frames (openMHA: srate*tau, min 1) per
 *    channel, interleaved. `filled` starts at 1, like the ctor.
 *  - process():
 *      ring_frames > block  -> append sample by sample, wrapping
 *      ring_frames <= block -> keep the FIRST ring_frames frames of the block
 *                              (openMHA: copy(range(*s,0,num_frames)))
 *      then clamp filled to ring_frames
 *  - rms/peak are computed over the first min(filled, ring_frames) frames,
 *    with a floor of 2e-15, then converted to dB SPL via 20*log10(x*5e4):
 *      rms  = sqrt(sum(x^2)/frames) computed with a float accumulator
 *      peak = max(|x|) starting from 0
 *  - the meter does not modify the audio (process() copies into the ring and
 *    returns the block unchanged).
 *
 * `mode` in the plugin is a display option (Pa vs dB FS, subtracting
 * PASCALE = 20*log10(5e4) = 93.9794); the kernel always returns dB SPL and the
 * caller subtracts that constant if it wants dB FS.
 */
#ifndef LEVELMETER_PORT_H
#define LEVELMETER_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define LEVELMETER_PASCALE 93.979400086720375f  /* 20*log10(5e4) */

typedef struct levelmeter levelmeter_t;

size_t levelmeter_memsize(unsigned channels, unsigned ring_frames);
int    levelmeter_init_inplace(void *mem, size_t bytes, levelmeter_t **m,
                               unsigned channels, unsigned ring_frames);
/* convenience: ring_frames = (unsigned)(srate*tau), at least 1 */
int    levelmeter_init_tau(void *mem, size_t bytes, levelmeter_t **m,
                           unsigned channels, float srate, float tau);

/* feed a block (does not modify buf); interleaved */
void   levelmeter_process(levelmeter_t *m, const float *buf, unsigned frames);

/* current levels in dB SPL, one value per channel */
void   levelmeter_rms_db(const levelmeter_t *m, float *out);
void   levelmeter_peak_db(const levelmeter_t *m, float *out);

#ifdef __cplusplus
}
#endif
#endif
