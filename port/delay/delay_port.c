/* delay_port.c - see delay_port.h */
#include "delay_port.h"
#include "../common/mhaport.h"
#include <stdlib.h>
#include <string.h>

struct delayline {
    unsigned   channels;
    unsigned  *delays;
    unsigned  *pos;
    float    **buffer;   /* per channel, length delays[ch]+1 */
};

int delay_init(delay_t **d, const unsigned *delays_samples, unsigned channels)
{
    unsigned ch, k;
    if (!d || !delays_samples || channels == 0)
        return MHAPORT_EINVAL;
    *d = (delay_t *)calloc(1, sizeof(delay_t));
    if (!*d)
        return MHAPORT_ENOMEM;
    (*d)->channels = channels;
    (*d)->delays  = (unsigned *)calloc(channels, sizeof(unsigned));
    (*d)->pos     = (unsigned *)calloc(channels, sizeof(unsigned));
    (*d)->buffer  = (float **)calloc(channels, sizeof(float *));
    if (!(*d)->delays || !(*d)->pos || !(*d)->buffer) {
        delay_free(*d);
        return MHAPORT_ENOMEM;
    }
    for (ch = 0; ch < channels; ch++) {
        (*d)->delays[ch] = delays_samples[ch];
        (*d)->pos[ch] = 0;
        (*d)->buffer[ch] = (float *)calloc(delays_samples[ch] + 1, sizeof(float));
        if (!(*d)->buffer[ch]) {
            delay_free(*d);
            return MHAPORT_ENOMEM;
        }
        for (k = 0; k < delays_samples[ch]; k++)
            (*d)->buffer[ch][k] = 0.0f;
    }
    return MHAPORT_OK;
}

void delay_free(delay_t *d)
{
    unsigned ch;
    if (!d) return;
    for (ch = 0; ch < d->channels; ch++)
        free(d->buffer[ch]);
    free(d->buffer);
    free(d->delays);
    free(d->pos);
    free(d);
}

int delay_set_delays(delay_t *d, const unsigned *delays_samples)
{
    unsigned ch, k;
    if (!d || !delays_samples)
        return MHAPORT_EINVAL;
    for (ch = 0; ch < d->channels; ch++) {
        d->delays[ch] = delays_samples[ch];
        d->pos[ch] = 0;
        memset(d->buffer[ch], 0, (delays_samples[ch] + 1) * sizeof(float));
        for (k = 0; k < delays_samples[ch]; k++)
            d->buffer[ch][k] = 0.0f;
    }
    return MHAPORT_OK;
}

void delay_process(delay_t *d, float *buf, unsigned frames)
{
    unsigned k, ch;
    unsigned idx;
    float tmp;
    for (ch = 0; ch < d->channels; ch++) {
        if (d->delays[ch]) {
            for (k = 0; k < frames; k++) {
                idx = ch + d->channels * k;
                tmp = d->buffer[ch][d->pos[ch]];
                d->buffer[ch][d->pos[ch]] = buf[idx];
                buf[idx] = tmp;
                d->pos[ch]++;
                if (d->pos[ch] >= d->delays[ch])
                    d->pos[ch] = 0;
            }
        }
    }
}

/* ---- inplace variants ----------------------------------------------------- */
size_t delay_memsize(const unsigned *delays_samples, unsigned channels)
{
    size_t need = sizeof(struct delayline) + channels * (sizeof(unsigned) * 2 + sizeof(float *)) + 8;
    unsigned ch;
    for (ch = 0; ch < channels; ch++)
        need += (delays_samples[ch] + 1) * sizeof(float) + 8;
    return need;
}

int delay_init_inplace(void *mem, size_t bytes, delay_t **d,
                       const unsigned *delays_samples, unsigned channels)
{
    unsigned ch, k;
    if (!mem || !d || !delays_samples || channels == 0)
        return MHAPORT_EINVAL;
    if (bytes < delay_memsize(delays_samples, channels))
        return MHAPORT_ENOMEM;
    memset(mem, 0, delay_memsize(delays_samples, channels));
    {
        uintptr_t base = (uintptr_t)mem;
        struct delayline *inst = (struct delayline *)base;
        base += (sizeof(struct delayline) + 7u) & ~(uintptr_t)7;
        inst->channels = channels;
        inst->delays  = (unsigned *)base; base += channels * sizeof(unsigned) + 7u & ~(uintptr_t)7;
        inst->pos     = (unsigned *)base; base += channels * sizeof(unsigned) + 7u & ~(uintptr_t)7;
        inst->buffer  = (float **)base;   base += channels * sizeof(float *) + 7u & ~(uintptr_t)7;
        for (ch = 0; ch < channels; ch++) {
            inst->delays[ch] = delays_samples[ch];
            inst->pos[ch] = 0;
            base = (base + 7u) & ~(uintptr_t)7;
            inst->buffer[ch] = (float *)base;
            base += (delays_samples[ch] + 1) * sizeof(float);
            for (k = 0; k < delays_samples[ch]; k++)
                inst->buffer[ch][k] = 0.0f;
        }
        *d = inst;
    }
    return MHAPORT_OK;
}
