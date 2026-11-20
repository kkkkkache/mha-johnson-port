/* softclip_port.c - see softclip_port.h */
#include "softclip_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

struct softclip {
    unsigned channels;
    unsigned srate;
    float start_lin;
    float alpha;
    float *atk;        /* attack lowpass state, per channel */
    float *dec;        /* decay max-tracker state, per channel */
    float atk_c1, atk_c2;
    float dec_c1_r, dec_c2_r;  /* falling branch (rising branch is instant) */
};

size_t softclip_memsize(unsigned channels)
{
    return sizeof(struct softclip) + 2u * channels * sizeof(float) + 32;
}

int softclip_init_inplace(void *mem, size_t bytes, softclip_t **s,
                          unsigned channels, unsigned sample_rate)
{
    if (!mem || !s || channels == 0 || sample_rate == 0)
        return MHAPORT_EINVAL;
    if (bytes < softclip_memsize(channels))
        return MHAPORT_ENOMEM;
    memset(mem, 0, softclip_memsize(channels));
    {
        uintptr_t base = (uintptr_t)mem;
        struct softclip *inst = (struct softclip *)base;
        base += (sizeof(struct softclip) + 7u) & ~(uintptr_t)7;
        inst->channels = channels;
        inst->srate = sample_rate;
        inst->atk = (float *)base; base += channels * sizeof(float);
        base = (base + 7u) & ~(uintptr_t)7;
        inst->dec = (float *)base;
        *s = inst;
    }
    /* defaults mirror the plugin's parser defaults */
    softclip_set_params(*s, 0.002f, 0.05f, 110.0f, 0.125f);
    return MHAPORT_OK;
}

int softclip_set_params(softclip_t *s, float tau_attack, float tau_decay,
                        float start_dB, float slope_db)
{
    unsigned ch;
    if (!s) return MHAPORT_EINVAL;

    /* cfg_t ctor: start_lin uses double pow, stored to float */
    s->start_lin = (float)(2e-5 * pow(10.0, 0.05 * (double)start_dB));
    s->alpha = slope_db - 1.0f;

    mhaport_o1_lp_coeffs(tau_attack, (float)s->srate, &s->atk_c1, &s->atk_c2);
    {
        float c1, c2;
        mhaport_o1_lp_coeffs(tau_decay, (float)s->srate, &c1, &c2);
        s->dec_c1_r = c1;
        s->dec_c2_r = c2;
    }
    /* filters are constructed with startval = start_lin */
    for (ch = 0; ch < s->channels; ch++) {
        s->atk[ch] = s->start_lin;
        s->dec[ch] = s->start_lin;
    }
    return MHAPORT_OK;
}

void softclip_process(softclip_t *s, float *buf, unsigned frames)
{
    unsigned k, ch;
    unsigned channels = s->channels;
    float start = s->start_lin;
    float alpha = s->alpha;

    for (k = 0; k < frames; k++) {
        for (ch = 0; ch < channels; ch++) {
            unsigned idx = ch + channels * k;
            float x = buf[idx];
            float val;

            /* attack: 1st order lowpass on |x| */
            s->atk[ch] = s->atk_c1 * s->atk[ch] + s->atk_c2 * fabsf(x);
            s->atk[ch] = mhaport_friendly(s->atk[ch]);

            /* decay: max tracker takes the lowpass output */
            if (s->atk[ch] >= s->dec[ch])
                val = s->atk[ch];
            else
                val = s->dec_c1_r * s->dec[ch] + s->dec_c2_r * s->atk[ch];
            s->dec[ch] = mhaport_friendly(val);

            /* original: value *= pow(val/start_lin, alpha) with the
             * multiplication promoted to double, then rounded to float */
            if (val > start)
                buf[idx] = (float)((double)x *
                                   pow((double)(val / start), (double)alpha));
        }
    }
}
