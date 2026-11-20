/* dc_simple_port.h - single-channel-per-band dynamic compressor, ported
 * from openMHA plugin "dc_simple" (mha/plugins/dc_simple, 402 lines +
 * libmha filter primitives MHAFilter::o1flt_lowpass_t / o1flt_maxtrack_t /
 * o1_lp_coeffs / MHASignal::pa2dbspl).
 *
 * Algorithm (identical to original):
 *   per channel, per sample:
 *     l  = 20*log10(5e4 * max(|x|, 1e-10))            [dB SPL]
 *     l1 = lowpass(l, tau_attack)   (first order, attack==release coeff)
 *     l2 = maxtrack(l1, tau_decay)  (instant attack, exp decay)
 *     gain rule (piecewise linear in dB domain, continuous at joints):
 *       l2 <= expansion_threshold: expansion line (slope = expansion_slope-1)
 *       l2 <= limiter_threshold:   compression line through (50,g50),(80,g80)
 *       else:                      limiter line (slope -1)
 *     g   = min(gain_dB, maxgain);  x *= 10^(g/20)   [double pow -> float]
 *
 * Semantics preserved:
 *  - coefficient computation on double, stored float (mirrors o1_lp_coeffs)
 *  - denormal flush / inf/nan -> 0 after every filter step
 *    (mirrors make_friendly_number)
 *  - filter state starts at 65.0 dB (mirrors level_smoother_t constructor
 *    with startval 65)
 *  - set_params recomputes the piecewise lines AND resets the level filter
 *    state to 65 dB. In openMHA, changing g50/g80/maxgain or the expansion
 *    and limiter thresholds recomputes only the lines (stateless), while
 *    changing tau_attack/tau_decay resets only the filters; a full parameter
 *    write does both. If you need
 *    the exact split semantics, call dc_simple_set_lines() (lines only) or
 *    dc_simple_reset_state() (filters only) instead of set_params.
 *  - all parameter vectors take n values or 1 value broadcast (force_resize)
 *  - in-place processing, interleaved layout, block-wise: the whole block is
 *    level-filtered first, then gains applied (mirrors dc_if_t::process
 *    calling LEVEL::process on the full block before DC::process)
 */
#ifndef DC_SIMPLE_PORT_H
#define DC_SIMPLE_PORT_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct dc_simple dc_simple_t;

typedef struct {
    float g50;                  /* gain [dB] at 50 dB input level          */
    float g80;                  /* gain [dB] at 80 dB input level          */
    float maxgain;              /* maximal amplification [dB]              */
    float expansion_threshold;  /* noise gate threshold [dB SPL]           */
    float expansion_slope;      /* IO slope below threshold [dB/dB]        */
    float limiter_threshold;    /* limiter threshold [dB SPL]              */
    float tau_attack;           /* attack time constant [s]                */
    float tau_decay;            /* decay/release time constant [s]         */
} dc_simple_ch_params_t;

typedef struct {
    int bypass;                 /* 1 = pass input through untouched        */
    unsigned channels;
    dc_simple_ch_params_t *ch;  /* resolved per-channel parameters         */
} dc_simple_params_t;

int  dc_simple_init(dc_simple_t **s, unsigned channels, float sample_rate,
                    unsigned max_block_frames);
void dc_simple_free(dc_simple_t *s);

/* applies full parameter set (lines recomputed, filter state reset to 65 dB),
 * each field of ch[] takes n == channels entries or 1 entry broadcast */
int  dc_simple_set_params(dc_simple_t *s, const dc_simple_params_t *p);
/* lines only, filter state untouched (mirrors g50/g80/maxgain/... writes) */
void dc_simple_set_lines(dc_simple_t *s);
/* filter state reset to 65 dB (mirrors tau_attack/tau_decay writes) */
void dc_simple_reset_state(dc_simple_t *s);

/* in-place, interleaved: buf[ch + channels*k]; frames <= max_block_frames.
 * input samples are NOT preserved (original also modifies s in place) */
void dc_simple_process(dc_simple_t *s, float *buf, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif

/* ---- inplace variants (no heap; carve from caller-provided memory) ------- */
#include <stddef.h>
size_t dc_simple_memsize(unsigned channels, unsigned max_block);
int    dc_simple_init_inplace(void *mem, size_t bytes, dc_simple_t **s,
                              unsigned channels, float sample_rate,
                              unsigned max_block_frames);
