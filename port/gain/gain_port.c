/* gain_port.c - see gain_port.h */
#include "gain_port.h"
#include "../common/mhaport.h"
#include <stdlib.h>
#include <string.h>

struct gain {
    unsigned channels;
    float   *gain_db;  /* stored parameter (for limit clamping) */
    float   *linear;   /* 10^(dB/20) per channel                */
};

int gain_init(gain_t **g, unsigned channels)
{
    if (!g || channels == 0)
        return MHAPORT_EINVAL;
    *g = (gain_t *)calloc(1, sizeof(gain_t));
    if (!*g)
        return MHAPORT_ENOMEM;
    (*g)->channels = channels;
    (*g)->gain_db = (float *)calloc(channels, sizeof(float));
    (*g)->linear  = (float *)calloc(channels, sizeof(float));
    if (!(*g)->gain_db || !(*g)->linear) {
        gain_free(*g);
        return MHAPORT_ENOMEM;
    }
    return MHAPORT_OK;
}

void gain_free(gain_t *g)
{
    if (!g) return;
    free(g->gain_db);
    free(g->linear);
    free(g);
}

/* mirrors scaler_t constructor: factor = pow(10.0, 0.05*dB), double pow */
static void gain_recompute(gain_t *g)
{
    unsigned ch;
    for (ch = 0; ch < g->channels; ch++)
        g->linear[ch] = (float)pow(10.0, 0.05 * (double)g->gain_db[ch]);
}

int gain_set_gains(gain_t *g, const float *gain_db, unsigned n)
{
    unsigned ch;
    if (!g || !gain_db)
        return MHAPORT_EINVAL;
    if (n != g->channels && n != 1)
        return MHAPORT_EINVAL;
    if (n == 1) {
        for (ch = 0; ch < g->channels; ch++)
            g->gain_db[ch] = gain_db[0];
    } else {
        memcpy(g->gain_db, gain_db, n * sizeof(float));
    }
    gain_recompute(g);
    return MHAPORT_OK;
}

void gain_set_limits(gain_t *g, float min_db, float max_db)
{
    unsigned ch;
    if (!g) return;
    for (ch = 0; ch < g->channels; ch++) {
        if (g->gain_db[ch] < min_db) g->gain_db[ch] = min_db;
        if (g->gain_db[ch] > max_db) g->gain_db[ch] = max_db;
    }
    gain_recompute(g);
}

void gain_process(gain_t *g, float *buf, unsigned frames)
{
    unsigned k, ch;
    for (ch = 0; ch < g->channels; ch++)
        for (k = 0; k < frames; k++)
            buf[ch + g->channels * k] *= g->linear[ch];
}

/* ---- inplace variants ----------------------------------------------------- */
size_t gain_memsize(unsigned channels)
{
    return sizeof(gain_t) + 2u * channels * sizeof(float) + 8; /* + align slack */
}

int gain_init_inplace(void *mem, size_t bytes, gain_t **g, unsigned channels)
{
    if (!mem || !g || channels == 0)
        return MHAPORT_EINVAL;
    if (bytes < gain_memsize(channels))
        return MHAPORT_ENOMEM;
    memset(mem, 0, gain_memsize(channels));
    {
        uintptr_t base = (uintptr_t)mem;
        gain_t *inst = (gain_t *)base;
        base += (sizeof(gain_t) + 7u) & ~(uintptr_t)7;
        inst->channels = channels;
        inst->gain_db  = (float *)base; base += channels * sizeof(float);
        inst->linear   = (float *)base;
        /* 0 dB / unity, not silence: memset() gave 0 dB-gain = mute, which
         * turns any chain that forgets to call gain_set_gains() into a
         * silent one. */
        {
            unsigned ch;
            for (ch = 0; ch < channels; ch++) {
                inst->gain_db[ch] = 0.0f;
                inst->linear[ch] = 1.0f;
            }
        }
        *g = inst;
    }
    return MHAPORT_OK;
}
