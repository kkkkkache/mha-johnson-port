/* gain_port.h - static per-channel gain, ported from
 * openMHA plugin "gain" (mha/plugins/gain/gain.cpp, 161 lines).
 *
 * Semantics preserved:
 *  - gain in dB, linear factor = 10^(dB/20) computed on double, stored float
 *    (mirrors scaler_t constructor)
 *  - "set_gains" accepts either nchannels values or a single value broadcast
 *    to all channels (mirrors scaler_t)
 *  - set_gains does NOT clamp against the limits (mirrors gains.writeaccess
 *    -> update_gain); set_limits clamps the stored gains and recomputes
 *    (mirrors update_minmax)
 *  - in-place processing, interleaved layout
 */
#ifndef GAIN_PORT_H
#define GAIN_PORT_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct gain gain_t;

int  gain_init(gain_t **g, unsigned channels);
void gain_free(gain_t *g);

/* n == channels, or 1 to apply the same gain to all channels */
int  gain_set_gains(gain_t *g, const float *gain_db, unsigned n);
/* clamps stored gains into [min_db, max_db] and recomputes factors */
void gain_set_limits(gain_t *g, float min_db, float max_db);

/* in-place, interleaved: buf[ch + channels*k] */
void gain_process(gain_t *g, float *buf, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif

/* ---- inplace variants (no heap; carve from caller-provided memory) ------- */
#include <stddef.h>
size_t gain_memsize(unsigned channels);
int    gain_init_inplace(void *mem, size_t bytes, gain_t **g, unsigned channels);
