/* wn_port.c - see wn_port.h */
#include "wn_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

struct wn {
    unsigned nfreq, channels;
    float alpha_lowpass;
    float lowpass_fraction;
    unsigned bin_low;
    float *psd_lowpass;   /* nfreq*ch */
    float *powspec;       /* nfreq*ch */
};

size_t wn_memsize(unsigned nfreq, unsigned channels)
{
    return sizeof(struct wn) + 2u * nfreq * channels * sizeof(float) + 64;
}

int wn_init(void *mem, size_t bytes, wn_t **w,
            unsigned nfreq, unsigned channels,
            unsigned fragsize, float srate, unsigned fftlen,
            float tau_lowpass, float lowpass_cutoff_hz,
            float lowpass_fraction_db)
{
    struct wn *s;
    uintptr_t base;
    unsigned k, cnt = nfreq * channels;

    if (!mem || !w || nfreq == 0 || channels == 0) return MHAPORT_EINVAL;
    if (bytes < wn_memsize(nfreq, channels)) return MHAPORT_ENOMEM;
    memset(mem, 0, wn_memsize(nfreq, channels));
    s = (struct wn *)mem;
    base = (uintptr_t)mem;
    base += (sizeof(struct wn) + 7u) & ~(uintptr_t)7;
    s->nfreq = nfreq;
    s->channels = channels;
    s->alpha_lowpass = (float)exp((double)fragsize
                                  / -(tau_lowpass * (double)srate));
    s->lowpass_fraction = (float)pow(10.0, lowpass_fraction_db / 20.0);
    {
        float bin = lowpass_cutoff_hz * fftlen / srate;
        s->bin_low = (unsigned)ceilf(bin);
        if (s->bin_low > nfreq) s->bin_low = nfreq;
    }
    s->psd_lowpass = (float *)base; base += cnt * sizeof(float);
    s->powspec = (float *)base;
    for (k = 0; k < cnt; k++) s->psd_lowpass[k] = 0.0f;
    *w = s;
    return MHAPORT_OK;
}

void wn_process(wn_t *s, float *sre, float *sim,
                unsigned *detected, float *quotient)
{
    unsigned k, ch;
    unsigned nfreq = s->nfreq, C = s->channels;
    float one_minus = 1.0f - s->alpha_lowpass;

    /* 1. powspec + PSD smoothing */
    for (ch = 0; ch < C; ch++)
        for (k = 0; k < nfreq; k++) {
            size_t i = (size_t)ch * nfreq + k;
            float pw = 0.0025f * (sre[i] * sre[i] + sim[i] * sim[i]);
            s->psd_lowpass[i] = s->alpha_lowpass * s->psd_lowpass[i]
                              + one_minus * pw;
        }

    /* 2. low-frequency quotient per channel */
    for (ch = 0; ch < C; ch++) {
        float sum_low = 0.0f, sum_bb = 0.0f;
        for (k = 0; k < nfreq; k++) {
            float fb = (k > 0u && k < nfreq - 1u) ? 1.0f : 0.5f;
            float fl = (k < s->bin_low) ? fb : 0.0f;
            float v = s->psd_lowpass[(size_t)ch * nfreq + k];
            sum_bb += v * fb;
            sum_low += v * fl;
        }
        quotient[ch] = sum_low / sum_bb;
        detected[ch] = quotient[ch] > s->lowpass_fraction ? 1u : 0u;
    }

    /* 3. remapping: -1 when all quotients are identical */
    {
        /* remapping: -1 (no replacement) when all quotients are identical */
        unsigned all_equal = 1u;
        int best = 0;
        for (ch = 1; ch < C; ch++)
            if (quotient[ch] != quotient[0]) { all_equal = 0u; break; }
        if (!all_equal) {
            for (ch = 1; ch < C; ch++)
                if (quotient[ch] < quotient[best]) best = (int)ch;
            for (ch = 0; ch < C; ch++)
                if ((unsigned)best != ch) {
                    memcpy(sre + (size_t)ch * nfreq,
                           sre + (size_t)best * nfreq, nfreq * sizeof(float));
                    memcpy(sim + (size_t)ch * nfreq,
                           sim + (size_t)best * nfreq, nfreq * sizeof(float));
                }
        }
    }
}
