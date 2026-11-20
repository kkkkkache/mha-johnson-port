/* fader_port.h - click-free linear gain cross-fade, ported from openMHA plugin
 * "fader_wave" (mha/plugins/fader_wave, 144 lines).
 *
 * Semantics reproduced:
 *   ilen = max(1, (unsigned)(srate*ramplen))     cross-fade length in samples
 *   w[k] = 0.5 + 0.5*cos(pi*k/ilen)              hanning over [0,1] (k<ilen)
 *   a new gain target starts a fade from the current target towards the new
 *   one; the fade position walks from ilen-1 down to 0 (w goes 0 -> 1):
 *     gain_frame[k][ch] = w[pos]*new[ch] + (1-w[pos])*old[ch]
 *     if (pos) pos--;
 *   the per-frame gain is then multiplied onto the block.
 *
 * Note the plugin only adopts a pending target when the previous fade has
 * finished (can_update(): pos == 0); a mid-fade change is deferred.  This port
 * keeps that behaviour.
 */
#ifndef FADER_PORT_H
#define FADER_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct fader fader_t;

size_t fader_memsize(unsigned channels, unsigned max_ramp);
int    fader_init(void *mem, size_t bytes, fader_t **f, unsigned channels,
                  float srate, float ramplen, const float *gain_linear,
                  unsigned max_ramp);
/* request a new linear gain vector; applied when the running fade finished */
int    fader_set_gain(fader_t *f, const float *gain_linear);
/* in-place, interleaved */
void   fader_process(fader_t *f, float *buf, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif
