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
        double snrPost1 = s->noisyPer[k] / s->noisePow[k];
        double gexp = s->logGLRFact + (double)s->GLRexp * snrPost1;
        double GLR = (double)s->priorFact * exp(gexp < 200.0 ? gexp : 200.0);
        double PH1 = GLR / (1.0 + GLR);
        s->PH1mean[k] = (float)(s->alphaPH1mean * s->PH1mean[k]
                                + (1.0f - s->alphaPH1mean) * PH1);
        if (s->PH1mean[k] > 0.99f)
            PH1 = (PH1 < 0.99) ? PH1 : 0.99;
        {
            double estimate = PH1 * s->noisePow[k]
                            + (1.0 - PH1) * s->noisyPer[k];
            s->noisePow[k] = (float)(s->alphaPSD * s->noisePow[k]
                                     + (1.0f - s->alphaPSD) * estimate);
        }
    }
    s->frameno++;
}

const float *npest_noise_pow(const npest_t *n) { return n->noisePow; }
