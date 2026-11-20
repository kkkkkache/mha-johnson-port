/* levelmeter_port.c - see levelmeter_port.h */
#include "levelmeter_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

struct levelmeter {
    unsigned channels;
    unsigned ring_frames;
    unsigned pos;
    unsigned filled;   /* starts at 1, like MHASignal::async_rmslevel_t */
    float   *ring;     /* ring_frames * channels, interleaved */
};

size_t levelmeter_memsize(unsigned channels, unsigned ring_frames)
{
    return sizeof(struct levelmeter)
         + (size_t)ring_frames * channels * sizeof(float) + 32;
}

int levelmeter_init_inplace(void *mem, size_t bytes, levelmeter_t **m,
                            unsigned channels, unsigned ring_frames)
{
    if (!mem || !m || channels == 0 || ring_frames == 0)
        return MHAPORT_EINVAL;
    if (bytes < levelmeter_memsize(channels, ring_frames))
        return MHAPORT_ENOMEM;
    memset(mem, 0, levelmeter_memsize(channels, ring_frames));
    {
        uintptr_t base = (uintptr_t)mem;
        struct levelmeter *inst = (struct levelmeter *)base;
        base += (sizeof(struct levelmeter) + 7u) & ~(uintptr_t)7;
        inst->channels = channels;
        inst->ring_frames = ring_frames;
        inst->pos = 0;
        inst->filled = 1;   /* mirrors the original ctor */
        inst->ring = (float *)base;
        *m = inst;
    }
    return MHAPORT_OK;
}

int levelmeter_init_tau(void *mem, size_t bytes, levelmeter_t **m,
                        unsigned channels, float srate, float tau)
{
    /* openMHA: std::max(1u, (unsigned)(srate*tau)) */
    unsigned frames = (unsigned)(srate * tau);
    if (frames < 1u) frames = 1u;
    return levelmeter_init_inplace(mem, bytes, m, channels, frames);
}

void levelmeter_process(levelmeter_t *m, const float *buf, unsigned frames)
{
    unsigned k, ch;
    unsigned channels = m->channels;

    if (m->ring_frames > frames) {
        /* incremental append, wrapping */
        for (k = 0; k < frames; k++) {
            m->pos++;
            m->filled++;
            if (m->pos >= m->ring_frames)
                m->pos = 0;
            for (ch = 0; ch < channels; ch++)
                m->ring[ch + channels * m->pos] = buf[ch + channels * k];
        }
    } else {
        /* keep the first ring_frames frames of this block */
        m->filled = m->ring_frames;
        memcpy(m->ring, buf, (size_t)m->ring_frames * channels * sizeof(float));
    }
    if (m->filled > m->ring_frames)
        m->filled = m->ring_frames;
}

void levelmeter_rms_db(const levelmeter_t *m, float *out)
{
    unsigned range = (m->filled < m->ring_frames) ? m->filled : m->ring_frames;
    unsigned ch, k;
    if (!out) return;
    if (range == 0) {
        for (ch = 0; ch < m->channels; ch++) out[ch] = -200.0f;
        return;
    }
    for (ch = 0; ch < m->channels; ch++) {
        float acc = 0.0f;                 /* float accumulator, as original */
        for (k = 0; k < range; k++) {
            float v = m->ring[ch + m->channels * k];
            acc += v * v;
        }
        {
            float rms = sqrtf(acc / (float)range);
            if (rms < 2e-15f) rms = 2e-15f;
            out[ch] = 20.0f * log10f(rms * 5e4f);
        }
    }
}

void levelmeter_peak_db(const levelmeter_t *m, float *out)
{
    unsigned range = (m->filled < m->ring_frames) ? m->filled : m->ring_frames;
    unsigned ch, k;
    if (!out) return;
    if (range == 0) {
        for (ch = 0; ch < m->channels; ch++) out[ch] = -200.0f;
        return;
    }
    for (ch = 0; ch < m->channels; ch++) {
        float peak = 0.0f;                /* starts at 0, as original */
        for (k = 0; k < range; k++) {
            float v = fabsf(m->ring[ch + m->channels * k]);
            if (v > peak) peak = v;
        }
        if (peak < 2e-15f) peak = 2e-15f;
        out[ch] = 20.0f * log10f(peak * 5e4f);
    }
}
