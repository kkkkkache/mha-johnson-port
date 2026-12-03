/* dc_simple_port.c - see dc_simple_port.h */
#include "dc_simple_port.h"
#include "../common/mhaport.h"
#include <stdlib.h>
#include <string.h>

struct dc_simple {
    unsigned channels;
    float srate;
    unsigned max_block;
    int bypass;
    float *levels;             /* per-block smoothed levels (like level_wave) */
    /* per-channel parameters (resolved) */
    dc_simple_ch_params_t *ch;
    /* piecewise IO lines per channel: gain = m*l + y0 */
    float *m_comp, *y0_comp;
    float *m_exp,  *y0_exp;
    float *m_lim,  *y0_lim;
    /* level filter state per channel (cascaded attack -> decay) */
    float *atk_state, *dec_state;
    float atk_c1, atk_c2;      /* lowpass: c1==c1_a==c1_r, c2==1-c1   */
    float dec_c1_r, dec_c2_r;  /* maxtrack: attack coeffs are 0 and 1 */
    /* monitors (last computed value per channel), kept for parity */
    float *mon_l, *mon_g;
};

/* ---- line_t helpers (dc_simple.cpp:69) ------------------------------------ */
/* compression line through (50,g50) and (80,g80): m=(y2-y1)/(x2-x1), y0=y1-m*x1
 * x2-x1 == 30, never zero -> no not_zero() check needed here */
static void line_two_points(float x1, float y1, float x2, float y2,
                            float *m, float *y0)
{
    *m = (y2 - y1) / (x2 - x1);
    *y0 = y1 - *m * x1;
}
/* line through (x1,y1) with slope m */
static void line_point_slope(float x1, float y1, float m,
                             float *m_out, float *y0)
{
    *m_out = m;
    *y0 = y1 - m * x1;
}

static float line_eval(float m, float y0, float x)
{
    return m * x + y0;
}

/* ---- state reset (level_smoother_t constructor, startval 65) -------------- */
void dc_simple_reset_state(dc_simple_t *s)
{
    unsigned ch;
    for (ch = 0; ch < s->channels; ch++) {
        s->atk_state[ch] = 65.0f;
        s->dec_state[ch] = 65.0f;
    }
}

/* ---- lines from parameters (dc_t constructor) ----------------------------- */
void dc_simple_set_lines(dc_simple_t *s)
{
    unsigned k;
    for (k = 0; k < s->channels; k++) {
        const dc_simple_ch_params_t *p = &s->ch[k];
        /* compression through (50,g50),(80,g80) */
        line_two_points(50.0f, p->g50, 80.0f, p->g80,
                        &s->m_comp[k], &s->y0_comp[k]);
        /* expansion through (et, compression(et)) with slope p->expansion_slope-1 */
        {
            float y1 = line_eval(s->m_comp[k], s->y0_comp[k],
                                 p->expansion_threshold);
            float m = p->expansion_slope - 1.0f;
            line_point_slope(p->expansion_threshold, y1, m,
                             &s->m_exp[k], &s->y0_exp[k]);
        }
        /* limiter through (lt, compression(lt)) with slope -1 */
        {
            float y1 = line_eval(s->m_comp[k], s->y0_comp[k],
                                 p->limiter_threshold);
            line_point_slope(p->limiter_threshold, y1, -1.0f,
                             &s->m_lim[k], &s->y0_lim[k]);
        }
    }
}

/* ---- parameter application (mirrors force_resize + update_dc/update_level) */
int dc_simple_set_params(dc_simple_t *s, const dc_simple_params_t *p)
{
    unsigned k, ch;
    if (!s || !p || !p->ch)
        return MHAPORT_EINVAL;
    s->bypass = p->bypass;
    /* force_resize semantics: n == channels, or single value broadcast */
    for (k = 0; k < s->channels; k++) {
        ch = (p->channels == 1) ? 0 : k;
        if (p->channels != 1 && p->channels != s->channels)
            return MHAPORT_EINVAL;
        s->ch[k] = p->ch[ch];
    }
    dc_simple_set_lines(s);
    dc_simple_reset_state(s);
    return MHAPORT_OK;
}

int dc_simple_init(dc_simple_t **s, unsigned channels, float sample_rate,
                   unsigned max_block_frames)
{
    if (!s || channels == 0 || sample_rate <= 0.0f || max_block_frames == 0)
        return MHAPORT_EINVAL;
    *s = (dc_simple_t *)calloc(1, sizeof(dc_simple_t));
    if (!*s)
        return MHAPORT_ENOMEM;
    (*s)->channels = channels;
    (*s)->srate = sample_rate;
    (*s)->max_block = max_block_frames;
    (*s)->levels = (float *)calloc((size_t)channels * max_block_frames,
                                   sizeof(float));
    (*s)->ch = (dc_simple_ch_params_t *)calloc(channels, sizeof(*(*s)->ch));
    (*s)->m_comp = (float *)calloc(channels, sizeof(float));
    (*s)->y0_comp = (float *)calloc(channels, sizeof(float));
    (*s)->m_exp = (float *)calloc(channels, sizeof(float));
    (*s)->y0_exp = (float *)calloc(channels, sizeof(float));
    (*s)->m_lim = (float *)calloc(channels, sizeof(float));
    (*s)->y0_lim = (float *)calloc(channels, sizeof(float));
    (*s)->atk_state = (float *)calloc(channels, sizeof(float));
    (*s)->dec_state = (float *)calloc(channels, sizeof(float));
    (*s)->mon_l = (float *)calloc(channels, sizeof(float));
    (*s)->mon_g = (float *)calloc(channels, sizeof(float));
    if (!(*s)->levels || !(*s)->ch || !(*s)->m_comp || !(*s)->y0_comp || !(*s)->m_exp ||
        !(*s)->y0_exp || !(*s)->m_lim || !(*s)->y0_lim || !(*s)->atk_state ||
        !(*s)->dec_state || !(*s)->mon_l || !(*s)->mon_g) {
        dc_simple_free(*s);
        return MHAPORT_ENOMEM;
    }
    /* openMHA defaults (dc_vars_t constructor) */
    {
        dc_simple_params_t p;
        p.bypass = 0;
        p.channels = 1;
        p.ch = (dc_simple_ch_params_t *)calloc(1, sizeof(*p.ch));
        if (!p.ch) {
            dc_simple_free(*s);
            return MHAPORT_ENOMEM;
        }
        p.ch[0].g50 = 0.0f;
        p.ch[0].g80 = 0.0f;
        p.ch[0].maxgain = 80.0f;
        p.ch[0].expansion_threshold = 0.0f;
        p.ch[0].expansion_slope = 1.0f;
        p.ch[0].limiter_threshold = 100.0f;
        p.ch[0].tau_attack = 0.005f;
        p.ch[0].tau_decay = 0.05f;
        dc_simple_set_params(*s, &p);
        free(p.ch);
    }
    return MHAPORT_OK;
}

void dc_simple_free(dc_simple_t *s)
{
    if (!s) return;
    free(s->levels);
    free(s->ch);
    free(s->m_comp);  free(s->y0_comp);
    free(s->m_exp);   free(s->y0_exp);
    free(s->m_lim);   free(s->y0_lim);
    free(s->atk_state);
    free(s->dec_state);
    free(s->mon_l);
    free(s->mon_g);
    free(s);
}

/* ---- per-sample level cascade ---------------------------------------------
 * attack: o1flt_lowpass_t, set_tau => attack==release coeffs (same tau)
 * decay:  o1flt_maxtrack_t, set_tau => tau_attack=0 (c1=0,c2=1: instant up),
 *         tau_release=tau (exp decay)                                  */
static inline float level_step(dc_simple_t *s, unsigned ch, float l)
{
    /* attack lowpass first: buf = c1*buf + c2*l (both AR pairs identical) */
    float a = s->atk_c1 * s->atk_state[ch] + s->atk_c2 * l;
    s->atk_state[ch] = mhaport_friendly(a);
    /* decay maxtrack takes the ATTACK OUTPUT as its input
     * (original: level = decay(attack(pa2dbspl(|x|)))) */
    float d;
    if (a >= s->dec_state[ch])
        d = a;  /* maxtrack rise: c1_a=0, c2_a=1 -> instant */
    else
        d = s->dec_c1_r * s->dec_state[ch] + s->dec_c2_r * a;
    s->dec_state[ch] = mhaport_friendly(d);
    return s->dec_state[ch];
}

void dc_simple_process(dc_simple_t *s, float *buf, unsigned frames)
{
    unsigned t, k;
    if (s->bypass)
        return;
    if (frames > s->max_block)
        frames = s->max_block; /* safety clamp; caller contract: never exceed */
    /* mirror update_level(): wave-domain filter rate == srate */
    mhaport_o1_lp_coeffs(s->ch[0].tau_attack, s->srate,
                         &s->atk_c1, &s->atk_c2);
    {
        float c1, c2;
        mhaport_o1_lp_coeffs(s->ch[0].tau_decay, s->srate, &c1, &c2);
        s->dec_c1_r = c1;
        s->dec_c2_r = c2;
    }
    /* pass 1: level cascade into separate level buffer, mirroring
     * level_smoother_t::process writing level_wave(t,k); input untouched */
    for (k = 0; k < s->channels; k++) {
        for (t = 0; t < frames; t++) {
            float x = buf[k + s->channels * t];
            /* fast pa2dbspl: per-sample log10f -> atanh-series logf (2e-7 rel,
             * DSP target has no hardware transcendentals at all) */
            float l = mhaport_pa2dbspl_fast(fabsf(x), 1e-10f);
            s->levels[k + s->channels * t] = level_step(s, k, l);
        }
    }
    /* pass 2: gain computation and application (mirrors DC::process(s,level)) */
    for (k = 0; k < s->channels; k++) {
        const dc_simple_ch_params_t *p = &s->ch[k];
        float l = 0.0f, g = 0.0f;
        for (t = 0; t < frames; t++) {
            l = s->levels[k + s->channels * t];  /* level in dB SPL */
            if (l <= p->expansion_threshold)
                g = line_eval(s->m_exp[k], s->y0_exp[k], l);
            else if (l <= p->limiter_threshold)
                g = line_eval(s->m_comp[k], s->y0_comp[k], l);
            else
                g = line_eval(s->m_lim[k], s->y0_lim[k], l);
            if (g > p->maxgain)  /* std::min(g, maxgain) */
                g = p->maxgain;
            {
                /* fast expf replaces per-sample double pow(10, g/20):
                 * 10^(g/20) = expf(g * 0.05 * ln10), ~1e-7 rel */
                float linear = mhaport_fast_expf(g * 0.11512925464970229f);
                buf[k + s->channels * t] *= linear;
            }
        }
        s->mon_l[k] = l;
        s->mon_g[k] = g;
    }
}

/* ---- inplace variants ----------------------------------------------------- */
/* memsize must mirror the init_inplace carve segment by segment: every
 * sub-array starts at an 8-byte boundary, so the footprint is the sum of
 * the ROUNDED segment sizes, not the flat total (each rounding adds up to
 * 7 bytes; 12 arrays can add far more than a fixed slack covers).
 * Requires mem to be 8-aligned, as guaranteed by TAKE_MEM in mha_chain
 * and the other callers. */
static size_t dc_simple_a8(size_t x) { return (x + 7u) & ~(size_t)7u; }

size_t dc_simple_memsize(unsigned channels, unsigned max_block)
{
    /* after mon_g the running base is still 8-aligned (every prior advance
     * was rounded up), so the final rounding before levels is a no-op and
     * the levels array ends exactly at this total */
    return dc_simple_a8(sizeof(dc_simple_t))
         + dc_simple_a8((size_t)channels * sizeof(dc_simple_ch_params_t))
         + 10u * dc_simple_a8((size_t)channels * sizeof(float))  /* m/y0 comp/exp/lim + atk/dec + mon_l/mon_g */
         + (size_t)channels * max_block * sizeof(float);         /* levels */
}

int dc_simple_init_inplace(void *mem, size_t bytes, dc_simple_t **s,
                           unsigned channels, float sample_rate,
                           unsigned max_block_frames)
{
    unsigned k;
    if (!mem || !s || channels == 0 || sample_rate <= 0.0f || max_block_frames == 0)
        return MHAPORT_EINVAL;
    if (bytes < dc_simple_memsize(channels, max_block_frames))
        return MHAPORT_ENOMEM;
    memset(mem, 0, dc_simple_memsize(channels, max_block_frames));
    {
        uintptr_t base = (uintptr_t)mem;
        dc_simple_t *inst = (dc_simple_t *)base;
        base += (sizeof(dc_simple_t) + 7u) & ~(uintptr_t)7;
        inst->channels = channels;
        inst->srate = sample_rate;
        inst->max_block = max_block_frames;
        inst->ch = (dc_simple_ch_params_t *)base; base += channels * sizeof(dc_simple_ch_params_t) + 7u & ~(uintptr_t)7;
        inst->m_comp = (float *)base;  base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->y0_comp = (float *)base; base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->m_exp = (float *)base;   base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->y0_exp = (float *)base;  base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->m_lim = (float *)base;   base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->y0_lim = (float *)base;  base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->atk_state = (float *)base; base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->dec_state = (float *)base; base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->mon_l = (float *)base;   base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        inst->mon_g = (float *)base;   base += channels * sizeof(float) + 7u & ~(uintptr_t)7;
        base = (base + 7u) & ~(uintptr_t)7;
        inst->levels = (float *)base;
        *s = inst;
        /* openMHA defaults, mirroring dc_simple_init */
        for (k = 0; k < channels; k++) {
            inst->ch[k].g50 = 0.0f;
            inst->ch[k].g80 = 0.0f;
            inst->ch[k].maxgain = 80.0f;
            inst->ch[k].expansion_threshold = 0.0f;
            inst->ch[k].expansion_slope = 1.0f;
            inst->ch[k].limiter_threshold = 100.0f;
            inst->ch[k].tau_attack = 0.005f;
            inst->ch[k].tau_decay = 0.05f;
        }
        dc_simple_set_lines(inst);
        dc_simple_reset_state(inst);
    }
    return MHAPORT_OK;
}
