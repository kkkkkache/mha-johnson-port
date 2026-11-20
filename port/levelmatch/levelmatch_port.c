/* levelmatch_port.c - see levelmatch_port.h */
#include "levelmatch_port.h"
#include "../common/mhaport.h"
#include "../iir/iir_port.h"
#include <string.h>
#include <math.h>

struct levelmatch {
    unsigned channels;
    unsigned npairs;
    unsigned fir_len;
    iir_t   *lp;          /* FIR lowpass, A={1}, B=fir            */
    float   *tmp;         /* filtered signal, channels*frames_cap  */
    unsigned frames_cap;
    unsigned *pairs;      /* 2*npairs                              */
    float   *mismatch;    /* npairs, lowpass state                 */
    float    level_c1, level_c2;
    float    range;
};

size_t levelmatch_memsize(unsigned channels, unsigned npairs,
                          unsigned fir_len, unsigned max_frames)
{
    unsigned len = (fir_len > 1u) ? fir_len : 1u;
    return sizeof(struct levelmatch)
         + iir_memsize(channels, 1, len)
         + (size_t)channels * max_frames * sizeof(float)   /* tmp */
         + 2u * npairs * sizeof(unsigned)
         + npairs * sizeof(float)
         + 64;
}

int levelmatch_init(void *mem, size_t bytes, levelmatch_t **lm,
                    unsigned channels, unsigned npairs,
                    float level_rate, const float *fir, unsigned fir_len,
                    float level_tau, float range, unsigned max_frames)
{
    struct levelmatch *inst;
    uintptr_t base;
    unsigned k;
    float one = 1.0f;

    if (!mem || !lm || !fir || channels == 0 || npairs == 0 || fir_len == 0)
        return MHAPORT_EINVAL;
    if (max_frames == 0) return MHAPORT_EINVAL;
    if (bytes < levelmatch_memsize(channels, npairs, fir_len, max_frames))
        return MHAPORT_ENOMEM;

    memset(mem, 0, levelmatch_memsize(channels, npairs, fir_len, max_frames));
    base = (uintptr_t)mem;
    inst = (struct levelmatch *)base;
    base += (sizeof(struct levelmatch) + 7u) & ~(uintptr_t)7;
    inst->channels = channels;
    inst->npairs = npairs;
    inst->fir_len = fir_len;
    inst->range = range;
    inst->frames_cap = max_frames;

    /* FIR lowpass: filter_t with A={1}, B=fir */
    {
        unsigned len = (fir_len > 1u) ? fir_len : 1u;
        size_t sz = iir_memsize(channels, 1, len);
        base = (base + 7u) & ~(uintptr_t)7;
        if (iir_init_inplace((void *)base, sz, &inst->lp, channels, 1, len))
            return MHAPORT_ENOMEM;
        iir_set_coeffs(inst->lp, &one, 1, fir, fir_len);
        base += (sz + 7u) & ~(uintptr_t)7;
    }
    inst->pairs = (unsigned *)base; base += 2u * npairs * sizeof(unsigned);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->mismatch = (float *)base; base += npairs * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->tmp = (float *)base;

    mhaport_o1_lp_coeffs(level_tau, level_rate, &inst->level_c1,
                        &inst->level_c2);
    /* o1flt_lowpass_t(tau, filter_rate, 1.0f): start value 1 dB */
    for (k = 0; k < npairs; k++)
        inst->mismatch[k] = 1.0f;

    *lm = inst;
    return MHAPORT_OK;
}

int levelmatch_set_pairs(levelmatch_t *lm, const unsigned *pairs)
{
    if (!lm || !pairs) return MHAPORT_EINVAL;
    memcpy(lm->pairs, pairs, 2u * lm->npairs * sizeof(unsigned));
    return MHAPORT_OK;
}

/* MHASignal::rmslevel(wave, ch): sqrt(sum(x^2)/frames), float accumulator */
static float block_rms(const float *buf, unsigned channels, unsigned frames,
                       unsigned ch)
{
    float acc = 0.0f;
    unsigned k;
    for (k = 0; k < frames; k++) {
        float v = buf[ch + channels * k];
        acc += v * v;
    }
    return sqrtf(acc / (float)frames);
}

void levelmatch_process(levelmatch_t *lm, float *buf, unsigned frames)
{
    unsigned p, ch;
    unsigned channels = lm->channels;

    if (frames == 0) return;
    if (frames > lm->frames_cap) frames = lm->frames_cap;

    /* 1. tmp = lowpass(s) */
    memcpy(lm->tmp, buf, (size_t)frames * channels * sizeof(float));
    iir_process(lm->lp, lm->tmp, frames);

    /* 2. per pair: mismatch lowpass, then scale the second channel */
    for (p = 0; p < lm->npairs; p++) {
        unsigned a = lm->pairs[2 * p], b = lm->pairs[2 * p + 1];
        float ra = block_rms(lm->tmp, channels, frames, a);
        float rb = block_rms(lm->tmp, channels, frames, b);
        float la, lb, diff, m, g;

        if (ra < 2e-10f) ra = 2e-10f;
        if (rb < 2e-10f) rb = 2e-10f;
        la = mhaport_pa2dbspl(ra, 0.0f);
        lb = mhaport_pa2dbspl(rb, 0.0f);
        diff = la - lb;
        lm->mismatch[p] = lm->level_c1 * lm->mismatch[p] + lm->level_c2 * diff;
        lm->mismatch[p] = mhaport_friendly(lm->mismatch[p]);
        m = lm->mismatch[p];
        if (m > lm->range) m = lm->range;
        if (m < -lm->range) m = -lm->range;
        g = (float)pow(10.0, 0.05 * (double)m);
        for (ch = 0; ch < frames; ch++)
            buf[b + channels * ch] *= g;
    }
}
