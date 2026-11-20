/* dc_port.c - see dc_port.h */
#include "dc_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

/* level filter start states (dc_t ctor): 65 dB SPL */
#define DC_START_DB 65.0f

typedef struct {
    unsigned len;
    int      log_interp;
    float    xmin, xmax, scalefac;
    float   *y;
} dc_table_t;

struct dc {
    unsigned nch;
    unsigned max_table_len;
    float    filter_rate;
    dc_table_t *tab;
    /* per channel filter state */
    float *rms_state;   /* Pa^2 */
    float *atk_state;   /* dB    */
    float *dec_state;   /* dB    */
    float *rms_c1, *rms_c2;
    float *atk_c1, *atk_c2;
    float *dec_c1r, *dec_c2r;
    float *offset;
};

size_t dc_memsize(unsigned nch, unsigned max_table_len)
{
    /* per channel: a dc_table_t descriptor (carved as nch*sizeof(dc_table_t)
     * in init), the gain-table storage, and 10 state/coefficient arrays */
    return sizeof(struct dc)
         + (size_t)nch * sizeof(dc_table_t)
         + (size_t)nch * max_table_len * sizeof(float)
         + (size_t)nch * 10u * sizeof(float)
         + 64;
}

int dc_init(void *mem, size_t bytes, dc_t **dc, unsigned nch,
            unsigned max_table_len, float filter_rate)
{
    struct dc *inst;
    uintptr_t base;
    unsigned k;

    if (!mem || !dc || nch == 0 || max_table_len < 2u || filter_rate <= 0.0f)
        return MHAPORT_EINVAL;
    if (bytes < dc_memsize(nch, max_table_len))
        return MHAPORT_ENOMEM;

    memset(mem, 0, dc_memsize(nch, max_table_len));
    base = (uintptr_t)mem;
    inst = (struct dc *)base;
    base += (sizeof(struct dc) + 7u) & ~(uintptr_t)7;
    inst->nch = nch;
    inst->max_table_len = max_table_len;
    inst->filter_rate = filter_rate;
    inst->tab = (dc_table_t *)base;
    base += (size_t)nch * sizeof(dc_table_t);
    base = (base + 7u) & ~(uintptr_t)7;
#define CARVE(dst, count, type)                          \
    do {                                                 \
        base = (base + 7u) & ~(uintptr_t)7;              \
        inst->dst = (type *)base;                        \
        base += (size_t)(count) * sizeof(type);          \
    } while (0)
    /* one shared gain-table storage block, sliced per channel */
    CARVE(rms_state, nch, float);
    CARVE(atk_state, nch, float);
    CARVE(dec_state, nch, float);
    CARVE(rms_c1, nch, float);
    CARVE(rms_c2, nch, float);
    CARVE(atk_c1, nch, float);
    CARVE(atk_c2, nch, float);
    CARVE(dec_c1r, nch, float);
    CARVE(dec_c2r, nch, float);
    CARVE(offset, nch, float);
#undef CARVE
    /* gain table storage goes last, contiguous */
    {
        float *gains;
        base = (base + 7u) & ~(uintptr_t)7;
        gains = (float *)base;
        for (k = 0; k < nch; k++) {
            inst->tab[k].y = gains + (size_t)k * max_table_len;
            inst->tab[k].len = 0;
        }
    }
    *dc = inst;
    return MHAPORT_OK;
}

int dc_set_table(dc_t *dc, unsigned ch_idx, const float *gains_dB,
                 unsigned len, float gtmin, float gtstep, int log_interp)
{
    unsigned i;
    if (!dc || !gains_dB || ch_idx >= dc->nch || len < 2u)
        return MHAPORT_EINVAL;
    if (len > dc->max_table_len)
        return MHAPORT_EINVAL;
    for (i = 0; i < len; i++)
        dc->tab[ch_idx].y[i] = log_interp ? gains_dB[i]
                                          : (float)pow(10.0, 0.05 * (double)gains_dB[i]);
    dc->tab[ch_idx].len = len;
    dc->tab[ch_idx].log_interp = log_interp;
    dc->tab[ch_idx].xmin = gtmin;
    dc->tab[ch_idx].xmax = gtmin + (float)len * gtstep;
    if (dc->tab[ch_idx].xmax <= dc->tab[ch_idx].xmin)
        return MHAPORT_EINVAL;
    dc->tab[ch_idx].scalefac = (float)len / (dc->tab[ch_idx].xmax - dc->tab[ch_idx].xmin);
    return MHAPORT_OK;
}

/* linear_table_t::interp */
static float table_interp(const dc_table_t *t, float x)
{
    float ind = (x - t->xmin) * t->scalefac;
    unsigned dw;
    float frac;
    if (t->len < 2u)
        return 0.0f;
    if (ind < 0.0f) {
        frac = ind;
        return t->y[0] + frac * (t->y[1] - t->y[0]);
    }
    if (ind > (float)t->len - 2.0f) {
        frac = ind - (float)t->len + 2.0f;
        dw = t->len - 2u;
        return t->y[dw] + frac * (t->y[dw + 1] - t->y[dw]);
    }
    dw = (unsigned)ind;
    frac = ind - (float)dw;
    return t->y[dw] + frac * (t->y[dw + 1] - t->y[dw]);
}

int dc_set_filters(dc_t *dc, const float *tau_rms, const float *tau_attack,
                   const float *tau_decay, const float *level_offset,
                   unsigned n)
{
    unsigned k;
    float frate;
    if (!dc || !tau_rms || !tau_attack || !tau_decay)
        return MHAPORT_EINVAL;
    if (n != dc->nch && n != 1u)
        return MHAPORT_EINVAL;
    frate = dc->filter_rate;
    for (k = 0; k < dc->nch; k++) {
        unsigned i = (n == 1u) ? 0u : k;
        mhaport_o1_lp_coeffs(tau_rms[i], frate, &dc->rms_c1[k], &dc->rms_c2[k]);
        mhaport_o1_lp_coeffs(tau_attack[i], frate, &dc->atk_c1[k], &dc->atk_c2[k]);
        mhaport_o1_lp_coeffs(tau_decay[i], frate, &dc->dec_c1r[k], &dc->dec_c2r[k]);
        dc->offset[k] = level_offset ? ((n == 1u) ? level_offset[0] : level_offset[k]) : 0.0f;
    }
    dc_reset_state(dc);
    return MHAPORT_OK;
}

void dc_reset_state(dc_t *dc)
{
    unsigned k;
    if (!dc) return;
    for (k = 0; k < dc->nch; k++) {
        /* dc_t ctor: rms level starts at 65 dB SPL expressed in Pa^2 */
        dc->rms_state[k] = (float)(pow(10.0, DC_START_DB * 0.1) * 4e-10);
        dc->atk_state[k] = DC_START_DB;
        dc->dec_state[k] = DC_START_DB;
    }
}

void dc_process(dc_t *dc, float *buf, unsigned frames)
{
    unsigned k, ch, nch = dc->nch;

    for (k = 0; k < frames; k++) {
        for (ch = 0; ch < nch; ch++) {
            unsigned idx = ch + nch * k;
            float x2 = buf[idx] * buf[idx];
            float level_pa2, level_db, level_adj, gain;

            /* rmslevel: 1st order lowpass on the squared sample */
            dc->rms_state[ch] = dc->rms_c1[ch] * dc->rms_state[ch]
                              + dc->rms_c2[ch] * x2;
            dc->rms_state[ch] = mhaport_friendly(dc->rms_state[ch]);
            level_pa2 = dc->rms_state[ch];

            /* A silent band drives the smoothed power to 0, and
             * 10*log10(0) = -inf then turns the gain-table interpolation into
             * -inf * 0 = NaN on any flat segment.  Clamp to a floor far below
             * any real level (-106 dB SPL) so the lookup stays finite; the
             * gain it returns there is the table's low-level end, which is the
             * intended behaviour anyway. */
            if (level_pa2 < 1e-20f) level_pa2 = 1e-20f;

            /* pa22dbspl: 10*log10(25e8 * level) */
            level_db = 10.0f * log10f(25e8f * level_pa2);

            /* attack lowpass on the dB level */
            dc->atk_state[ch] = dc->atk_c1[ch] * dc->atk_state[ch]
                              + dc->atk_c2[ch] * level_db;
            dc->atk_state[ch] = mhaport_friendly(dc->atk_state[ch]);

            /* decay: max tracker on the attack output */
            if (dc->atk_state[ch] >= dc->dec_state[ch])
                level_adj = dc->atk_state[ch];
            else
                level_adj = dc->dec_c1r[ch] * dc->dec_state[ch]
                          + dc->dec_c2r[ch] * dc->atk_state[ch];
            dc->dec_state[ch] = mhaport_friendly(level_adj);

            gain = table_interp(&dc->tab[ch], level_adj + dc->offset[ch]);
            if (dc->tab[ch].log_interp)   /* dB -> linear, as in dc_t */
                gain = (float)pow(10.0, 0.05 * (double)gain);
            if (gain < 0.0f)
                gain = 0.0f;
            buf[idx] *= gain;
        }
    }
}
