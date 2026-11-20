/* sine_port.h - sinusoid generator, ported from openMHA plugin "sine"
 * (mha/plugins/sine, 163 lines).
 *
 * Semantics reproduced:
 *   phase_increment_div_2pi = f / srate                     (double)
 *   amplitude               = 2e-5 * 10^(lev/20) * sqrt(2)  (double)
 *   per frame:
 *     amplitude ramps linearly from the value used in the previous block to
 *     the current one across THIS block (click-free level changes):
 *       a = old + (new - old) * frame / frames
 *     phase += increment; phase -= floor(phase)
 *     tone = a * sin(2*pi*phase)
 *     for every selected channel:  x = x * mix + tone
 *
 * `mix` is the plugin's "mix" variable: 0 replaces the channel content with the
 * tone, 1 adds the tone to the existing signal.
 *
 * The generator ADDS into the buffer; it does not clear it.
 */
#ifndef SINE_PORT_H
#define SINE_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct sinegen sinegen_t;

size_t sinegen_memsize(unsigned nsel);
int    sinegen_init(void *mem, size_t bytes, sinegen_t **s,
                    double srate, float freq_hz, float lev_db, int mix,
                    const unsigned *sel_channels, unsigned nsel);
/* change frequency/level/mix; keeps the phase and the amplitude ramp source */
int    sinegen_set(sinegen_t *s, double srate, float freq_hz, float lev_db,
                   int mix);
/* the phase is also reset to 0 when the increment becomes 0 (as in the plugin) */
void   sinegen_process(sinegen_t *s, float *buf, unsigned frames,
                       unsigned channels);

#ifdef __cplusplus
}
#endif
#endif
