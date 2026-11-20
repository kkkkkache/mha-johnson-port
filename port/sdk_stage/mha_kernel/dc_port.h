/* dc_port.h - multiband dynamic compression with gain table, ported from
 * openMHA plugin "dc" (mha/plugins/dc, 180 lines) plus
 * MHATableLookup::linear_table_t (libmha/src/mha_tablelookup.cpp).
 *
 * Algorithm (wave domain, identical to dc_t::process(mha_wave_t*)):
 *   per band b and audio channel a (ch_idx = b + nbands*a):
 *     level_pa2  = rmslevel(ch_idx, x*x)      1st order lowpass on the SQUARE,
 *                                             tau = tau_rmslev, start 65 dB SPL
 *     level_db   = pa22dbspl(level_pa2) = 10*log10(25e8 * level_pa2)
 *     level_adj  = decay(ch_idx, attack(ch_idx, level_db))
 *                                             attack: lowpass on dB, tau_attack
 *                                             decay:  max tracker,  tau_decay
 *                                             both start at 65 dB
 *     gain       = table[ch_idx].interp(level_adj + level_offset[ch_idx])
 *     if log_interp: gain = 10^(gain/20)
 *     if gain < 0:   gain = 0
 *     x *= gain
 *
 * Gain table (linear_table_t, one row per channel):
 *   entries y[i] (converted to linear here unless log_interp),
 *   x[i] = gtmin + i*gtstep, scalefac = len/(xmax-xmin) with
 *   xmax = gtmin + len*gtstep, and linear interpolation that **extrapolates**
 *   outside the range using the outermost two points.
 *
 * Not ported: the spectral-domain process (dc_t::process(mha_spec_t*)) which
 * needs MHASignal::colored_intensity over each band channel.  The DSP chains
 * run dc after a time-domain filterbank, i.e. the wave path.
 */
#ifndef DC_PORT_H
#define DC_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct dc dc_t;

size_t dc_memsize(unsigned nch, unsigned max_table_len);
int    dc_init(void *mem, size_t bytes, dc_t **dc, unsigned nch,
               unsigned max_table_len, float filter_rate);
/* install one channel's gain table (gains_dB as configured) and its grid */
int    dc_set_table(dc_t *dc, unsigned ch_idx, const float *gains_dB,
                    unsigned len, float gtmin, float gtstep, int log_interp);
/* per-channel time constants and level offsets; n == nch or 1 (broadcast) */
int    dc_set_filters(dc_t *dc, const float *tau_rms, const float *tau_attack,
                      const float *tau_decay, const float *level_offset,
                      unsigned n);
void   dc_reset_state(dc_t *dc);

/* in-place, interleaved: buf[ch_idx + nch*k] */
void   dc_process(dc_t *dc, float *buf, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif
