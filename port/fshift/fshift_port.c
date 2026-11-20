/* fshift_port.c - see fshift_port.h */
#include "fshift_port.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../common/mhaport.h"

struct fshift {
    unsigned channels;
    unsigned fftlen;
    float srate;
    int kmin, kmax, dfb;
    float delta_phi_re, delta_phi_im;   /* per-block advance exp(i*2*pi*df*fragsize/srate) */
    float dpt_re, dpt_im;               /* accumulated total, kept unit magnitude */
};

/* fft_find_bin (fshift.cpp:20): round(f*fftlen/srate) */
static int fshift_find_bin(float frequency, unsigned fftlen, float srate)
{
    return (int)floor((double)frequency * fftlen / (double)srate + 0.5);
}

/* fshift_config_t ctor (fshift.cpp:31): bins from (fftlen,srate),
 * phase advance from (fragsize, df, srate) — all computed on double */
static void fshift_recompute(fshift_t *s, float fmin, float fmax, float df,
                             unsigned fragsize)
{
    s->kmin = fshift_find_bin(fmin, s->fftlen, s->srate);
    s->kmax = fshift_find_bin(fmax, s->fftlen, s->srate);
    s->dfb  = fshift_find_bin(df,  s->fftlen, s->srate);
    {
        double w = (double)fragsize * (double)df * 2.0 * M_PI / (double)s->srate;
        s->delta_phi_re = (float)cos(w);
        s->delta_phi_im = (float)sin(w);
    }
    s->dpt_re = 1.0f;
    s->dpt_im = 0.0f;
}

size_t fshift_memsize(void)
{
    return sizeof(fshift_t) + 16;
}

int fshift_init_inplace(void *mem, size_t bytes, fshift_t **s,
                        float fmin, float fmax, float df,
                        unsigned fftlen, unsigned fragsize,
                        float srate, unsigned channels)
{
    if (!mem || !s || channels == 0 || fftlen == 0 || fragsize == 0 || srate <= 0.0f)
        return MHAPORT_EINVAL;
    if (bytes < fshift_memsize())
        return MHAPORT_ENOMEM;
    memset(mem, 0, fshift_memsize());
    {
        uintptr_t base = (uintptr_t)mem;
        fshift_t *inst = (fshift_t *)base;
        inst->channels = channels;
        inst->fftlen = fftlen;
        inst->srate = srate;
        *s = inst;
    }
    fshift_set_params(*s, fmin, fmax, df, fragsize);
    return MHAPORT_OK;
}

void fshift_set_params(fshift_t *s, float fmin, float fmax, float df, unsigned fragsize)
{
    if (!s) return;
    /* prepare() clamping (fshift.cpp:96): |df| <= srate/2, fmax <= srate/2 */
    {
        float frate = 0.5f * s->srate;
        if (df > frate)  df = frate;
        if (df < -frate) df = -frate;
        if (fmax > frate) fmax = frate;
    }
    fshift_recompute(s, fmin, fmax, df, fragsize);
}

void fshift_process_spec(fshift_t *s, float *re, float *im)
{
    unsigned ch;
    int df = s->dfb;
    if (df == 0)
        return;
    for (ch = 0; ch < s->channels; ++ch) {
        size_t base = (size_t)ch * s->fftlen;
        if (df < 0) {
            for (int fr = s->kmin; fr <= s->kmax; ++fr) {
                int idx = fr + df;
                if (idx >= 0 && idx < (int)s->fftlen) {
                    /* bin[idx] += bin[fr] * dpt (complex) */
                    float fre = re[base + fr], fim = im[base + fr];
                    re[base + idx] += fre * s->dpt_re - fim * s->dpt_im;
                    im[base + idx] += fre * s->dpt_im + fim * s->dpt_re;
                    re[base + fr] = 0.0f;
                    im[base + fr] = 0.0f;
                }
            }
        } else {
            for (int fr = s->kmax; fr + 1 > s->kmin; --fr) {
                int idx = fr + df;
                if (idx >= 0 && idx < (int)s->fftlen) {
                    float fre = re[base + fr], fim = im[base + fr];
                    re[base + idx] += fre * s->dpt_re - fim * s->dpt_im;
                    im[base + idx] += fre * s->dpt_im + fim * s->dpt_re;
                    re[base + fr] = 0.0f;
                    im[base + fr] = 0.0f;
                }
            }
        }
    }
    /* dpt *= delta_phi; dpt /= |dpt| (fshift.cpp:59-60) */
    float nre = s->dpt_re * s->delta_phi_re - s->dpt_im * s->delta_phi_im;
    float nim = s->dpt_re * s->delta_phi_im + s->dpt_im * s->delta_phi_re;
    float mag = sqrtf(nre * nre + nim * nim);
    s->dpt_re = nre / mag;
    s->dpt_im = nim / mag;
}
