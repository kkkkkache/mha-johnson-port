/* delay_port.h - per-channel integer delay line, ported from
 * openMHA plugin "delay" (mha/plugins/delay) whose core is
 * MHASignal::delay_t (libmha/src/mha_signal.cpp:2610).
 *
 * Semantics preserved:
 *  - per-channel circular buffer of length delays[ch] (alloc delays+1 like
 *    the original, last slot unused), in-place swap of oldest sample
 *  - zero initial history (mirrors constructor)
 *  - changing delays re-creates the line -> history reset to zero
 *    (mirrors push_config(new delay_t(...)) on parameter change)
 *  - delay 0 = pass-through (mirrors `if (delays[ch])` guard)
 *  - in-place processing, interleaved layout
 */
#ifndef DELAY_PORT_H
#define DELAY_PORT_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct delayline delay_t;

int  delay_init(delay_t **d, const unsigned *delays_samples, unsigned channels);
void delay_free(delay_t *d);

/* re-creates the line (history reset), delays_samples has n == channels */
int  delay_set_delays(delay_t *d, const unsigned *delays_samples);

/* in-place, interleaved: buf[ch + channels*k] */
void delay_process(delay_t *d, float *buf, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif

/* ---- inplace variants (no heap; carve from caller-provided memory) ------- */
#include <stddef.h>
size_t delay_memsize(const unsigned *delays_samples, unsigned channels);
int    delay_init_inplace(void *mem, size_t bytes, delay_t **d,
                         const unsigned *delays_samples, unsigned channels);
