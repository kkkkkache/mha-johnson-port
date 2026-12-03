/* npest_port.c - see npest_port.h */
#include "npest_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>
#include <stdint.h>

#define NPEST_POWSCALE 5.2429e7f   /* 1/POWSPEC_FACTOR / OVERLAP_FACTOR-ish:
                                      the plugin hardcodes this */

struct npest {
    unsigned nbins, channels, frameno;
    float alphaPH1mean, alphaPSD, priorFact, xiOpt, logGLRFact, GLRexp;
    float *noisyPer;   /* nbins*ch */
    float *PH1mean;    /* nbins*ch, init 0.5 */
    float *noisePow;   /* nbins*ch, init 0.5 */
};

size_t npest_memsize(unsigned nbins, unsigned channels)
{
    return sizeof(struct npest) + 3u * nbins * channels * sizeof(float) + 64;
}

int npest_init(void *mem, size_t bytes, npest_t **n,
               unsigned nbins, unsigned channels,
               float alpha_ph1mean, float alpha_psd,
               float q, float xi_opt_db)
{
    struct npest *s;
    uintptr_t base;
    size_t cnt;
    unsigned k;

    if (!mem || !n || nbins == 0 || channels == 0) return MHAPORT_EINVAL;
    if (bytes < npest_memsize(nbins, channels)) return MHAPORT_ENOMEM;
    memset(mem, 0, npest_memsize(nbins, channels));
    s = (struct npest *)mem;
    base = (uintptr_t)mem;
    base += (sizeof(struct npest) + 7u) & ~(uintptr_t)7;
    cnt = (size_t)nbins * channels;
    s->nbins = nbins;
    s->channels = channels;
    s->alphaPH1mean = alpha_ph1mean;
    s->alphaPSD = alpha_psd;
    s->priorFact = q / (1.0f - q);
    s->xiOpt = powf(10.0f, xi_opt_db / 10.0f);
    s->logGLRFact = (float)log(1.0 / (1.0 + s->xiOpt));
    s->GLRexp = s->xiOpt / (1.0f + s->xiOpt);
    s->frameno = 0;
#define CARVE(dst)  do { s->dst = (float *)base; base += cnt * sizeof(float); } while (0)
    CARVE(noisyPer);
    CARVE(PH1mean);
    CARVE(noisePow);
#undef CARVE
    for (k = 0; k < cnt; k++) {
        s->PH1mean[k] = 0.5f;
        s->noisePow[k] = 0.5f;
    }
    *n = s;
    return MHAPORT_OK;
}

void npest_process(npest_t *s, const float *sre, const float *sim)
{
    unsigned k, cnt = s->nbins * s->channels;
    float powscale = 0.0025f * NPEST_POWSCALE;

    for (k = 0; k < cnt; k++) {
        float val = powscale * (sre[k] * sre[k] + sim[k] * sim[k]);
        s->noisyPer[k] = val;
    }
    if (s->frameno < 5u) {
        for (k = 0; k < cnt; k++)
            s->noisePow[k] += s->noisyPer[k] / 5.0f;
    }
    for (k = 0; k < cnt; k++) {
        /* float32 + fast expf: the original computes this per bin in double,
         * which is software-emulated on the DSP target; ~1e-7 rel */
        float snrPost1 = s->noisyPer[k] / s->noisePow[k];
        float gexp = s->logGLRFact + s->GLRexp * snrPost1;
        float GLR = s->priorFact * mhaport_fast_expf(gexp < 200.0f ? gexp : 200.0f);
        /* the original computes exp() on doubles (exp(200) = 7e86, finite):
         * PH1 = GLR/(1+GLR) saturates to 1. Float expf overflows to inf for
         * gexp > ~88.4, and inf/inf = NaN would poison PH1mean/noisePow
         * forever - saturate instead so PH1 reaches 1.0f the same way */
        if (GLR > FLT_MAX)
            GLR = FLT_MAX;
        float PH1 = GLR / (1.0f + GLR);
        s->PH1mean[k] = s->alphaPH1mean * s->PH1mean[k]
                      + (1.0f - s->alphaPH1mean) * PH1;
        if (s->PH1mean[k] > 0.99f)
            PH1 = (PH1 < 0.99f) ? PH1 : 0.99f;
        {
            float estimate = PH1 * s->noisePow[k]
                           + (1.0f - PH1) * s->noisyPer[k];
            s->noisePow[k] = s->alphaPSD * s->noisePow[k]
                           + (1.0f - s->alphaPSD) * estimate;
        }
    }
    s->frameno++;
}

const float *npest_noise_pow(const npest_t *n) { return n->noisePow; }
