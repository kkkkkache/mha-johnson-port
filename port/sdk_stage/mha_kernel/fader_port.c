/* fader_port.c - see fader_port.h */
#include "fader_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

struct fader {
    unsigned channels;
    unsigned ilen;      /* cross-fade length */
    unsigned pos;       /* fade position, counts down to 0 */
    unsigned max_ramp;
    float   *wnd;       /* ilen */
    float   *l_new;     /* channels */
    float   *l_old;     /* channels */
    float   *pending;   /* channels, deferred target */
    int      has_pending;
    float   *frame_gain;/* channels, last computed per-frame gain */
};

size_t fader_memsize(unsigned channels, unsigned max_ramp)
{
    return sizeof(struct fader)
         + (size_t)(max_ramp ? max_ramp : 1u) * sizeof(float)
         + (size_t)channels * 4u * sizeof(float)
         + 64;
}

int fader_init(void *mem, size_t bytes, fader_t **f, unsigned channels,
               float srate, float ramplen, const float *gain_linear,
               unsigned max_ramp)
{
    struct fader *inst;
    uintptr_t base;
    unsigned k, ilen;

    if (!mem || !f || !gain_linear || channels == 0 || srate <= 0.0f)
        return MHAPORT_EINVAL;
    ilen = (unsigned)(srate * ramplen);
    if (ilen < 1u) ilen = 1u;
    if (max_ramp < ilen) max_ramp = ilen;
    if (bytes < fader_memsize(channels, max_ramp))
        return MHAPORT_ENOMEM;

    memset(mem, 0, fader_memsize(channels, max_ramp));
    base = (uintptr_t)mem;
    inst = (struct fader *)base;
    base += (sizeof(struct fader) + 7u) & ~(uintptr_t)7;
    inst->channels = channels;
    inst->ilen = ilen;
    inst->max_ramp = max_ramp;
    inst->pos = ilen - 1;
#define CARVE(dst, count)                          \
    do {                                           \
        base = (base + 7u) & ~(uintptr_t)7;         \
        inst->dst = (float *)base;                 \
        base += (size_t)(count) * sizeof(float);   \
    } while (0)
    CARVE(wnd, max_ramp);
    CARVE(l_new, channels);
    CARVE(l_old, channels);
    CARVE(pending, channels);
    CARVE(frame_gain, channels);
#undef CARVE

    /* MHAWindow::fun_t(ilen, hanning, 0, 1): x = k/ilen */
    for (k = 0; k < ilen; k++)
        inst->wnd[k] = 0.5f + 0.5f * (float)cos(M_PI * (double)k / (double)ilen);

    /* the plugin starts with previous level 0 and the configured gain as new */
    for (k = 0; k < channels; k++) {
        inst->l_new[k] = gain_linear[k];
        inst->l_old[k] = 0.0f;
    }
    *f = inst;
    return MHAPORT_OK;
}

int fader_set_gain(fader_t *f, const float *gain_linear)
{
    unsigned k;
    if (!f || !gain_linear) return MHAPORT_EINVAL;
    if (f->pos == 0u) {
        /* can_update(): adopt immediately, fade from the current target */
        for (k = 0; k < f->channels; k++) {
            f->l_old[k] = f->l_new[k];
            f->l_new[k] = gain_linear[k];
        }
        f->pos = f->ilen - 1u;
        f->has_pending = 0;
    } else {
        for (k = 0; k < f->channels; k++)
            f->pending[k] = gain_linear[k];
        f->has_pending = 1;
    }
    return MHAPORT_OK;
}

void fader_process(fader_t *f, float *buf, unsigned frames)
{
    unsigned k, ch;

    /* the plugin polls a newly pushed config only when the fade has finished */
    if (f->pos == 0u && f->has_pending) {
        for (k = 0; k < f->channels; k++) {
            f->l_old[k] = f->l_new[k];
            f->l_new[k] = f->pending[k];
        }
        f->pos = f->ilen - 1u;
        f->has_pending = 0;
    }

    /* one per-frame gain vector for the whole block, then multiply */
    for (k = 0; k < frames; k++) {
        for (ch = 0; ch < f->channels; ch++)
            f->frame_gain[ch] = f->wnd[f->pos] * f->l_new[ch]
                              + (1.0f - f->wnd[f->pos]) * f->l_old[ch];
        for (ch = 0; ch < f->channels; ch++)
            buf[ch + f->channels * k] *= f->frame_gain[ch];
        if (f->pos)
            f->pos--;
    }
}
