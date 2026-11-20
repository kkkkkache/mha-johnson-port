/* coherence_port.c - see coherence_port.h */
#include "coherence_port.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../common/mhaport.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

struct coherence {
    unsigned nbands, nbins;
    float block_rate;
    int avg_ipd, invert, ltg_comp;

    /* per-band filter coefficients and state (o1flt_lowpass_t:
     * buf = c1*buf + c2*x, then make_friendly_number) */
    float *lp1r_c1, *lp1r_c2, *lp1r_buf;
    float *lp1i_c1, *lp1i_c2, *lp1i_buf;
    float *ltg_c1, *ltg_c2, *ltg_buf;

    float alpha;
    float limit;            /* scaled: 2.0*limit_db/pi (float, as the plugin) */
    float c_scale, c_min;
    float staticgain;       /* linear */

    float *coh_c;           /* 2*nbands: re,im per band (AC var coh_c) */
    float *coh_rlp;         /* nbands (AC var coh_rlp) */

    /* gain delay ring (delay_wave_t): (delay+1) slots of 2*nbands */
    unsigned delay, dpos;
    float *ring;
};

static void o1_set_tau(float *c1, float *c2, float tau, float rate)
{
    mhaport_o1_lp_coeffs(tau, rate, c1, c2);
}

/* o1_ar_filter_t::operator(): state = c1*state + c2*x, then friendly */
static float o1_step(float *state, float c1, float c2, float x)
{
    *state = c1 * *state + c2 * x;
    *state = mhaport_friendly(*state);
    return *state;
}

/* MHASignal::abs(mha_complex_t) = (float)sqrt((double)abs2) */
static float cplx_abs(float re, float im)
{
    float a2 = re * re + im * im;           /* abs2 in float */
    return (float)sqrt((double)a2);
}

/* getcipd (coherence.cpp:198): unit phasor of the conjugate product
 * c.re = xl.re*xr.re + xl.im*xr.im
 * c.im = xl.im*xr.re - xl.re*xr.im */
static void getcipd(float *cre, float *cim,
                    float xl_re, float xl_im, float xr_re, float xr_im)
{
    float re = xl_re * xr_re + xl_im * xr_im;
    float im = xl_im * xr_re - xl_re * xr_im;
    float a = cplx_abs(re, im);
    if (a > 0.0f) {
        re /= a;
        im /= a;
    }
    *cre = re;
    *cim = im;
}

size_t coherence_memsize(unsigned nbands, unsigned delay_blocks)
{
    size_t slots = (size_t)delay_blocks + 1u;
    return sizeof(struct coherence) + 64u
         + (size_t)6u * nbands * sizeof(float)              /* lp state+c1+c2 (r,i) */
         + (size_t)3u * nbands * sizeof(float)              /* ltg buf+c1+c2 */
         + (size_t)2u * nbands * sizeof(float)              /* coh_c */
         + (size_t)nbands * sizeof(float)                   /* coh_rlp */
         + slots * 2u * nbands * sizeof(float);             /* delay ring */
}

int coherence_init(void *mem, size_t bytes, coherence_t **s,
                   unsigned nbands, float block_rate,
                   float tau_s, int tau_periods, const float *band_f0_hz,
                   float alpha, float limit_db,
                   float mapping_min, float mapping_max,
                   int avg_ipd, int invert,
                   int ltg_comp, float ltg_tau_s,
                   float staticgain_db,
                   unsigned delay_blocks)
{
    struct coherence *c;
    uint8_t *p;
    size_t need;

    if (!mem || !s || nbands == 0 || block_rate <= 0.0f) return MHAPORT_EINVAL;
    need = coherence_memsize(nbands, delay_blocks);
    if (bytes < need) return MHAPORT_ENOMEM;

    memset(mem, 0, need);
    c = (struct coherence *)mem;
    c->nbands = nbands;
    c->nbins = 0;                 /* captured on the first process call */
    c->block_rate = block_rate;
    c->avg_ipd = avg_ipd;
    c->invert = invert;
    c->ltg_comp = ltg_comp;
    c->delay = delay_blocks;
    c->dpos = 0;

    p = (uint8_t *)mem;
    p += sizeof(struct coherence) + 64u;
#define TAKE(n, var) do { (var) = (float *)p; p += (size_t)(n) * sizeof(float); } while (0)
    TAKE(nbands, c->lp1r_c1); TAKE(nbands, c->lp1r_c2); TAKE(nbands, c->lp1r_buf);
    TAKE(nbands, c->lp1i_c1); TAKE(nbands, c->lp1i_c2); TAKE(nbands, c->lp1i_buf);
    TAKE(nbands, c->ltg_c1);  TAKE(nbands, c->ltg_c2);  TAKE(nbands, c->ltg_buf);
    TAKE(2u * nbands, c->coh_c);
    TAKE(nbands, c->coh_rlp);
    {
        size_t slots = (size_t)delay_blocks + 1u;
        TAKE(slots * 2u * nbands, c->ring);
    }
#undef TAKE

    /* delay_wave_t starts fully zeroed */
    memset(c->ring, 0, ((size_t)delay_blocks + 1u) * 2u * nbands * sizeof(float));
    c->dpos = 0;

    coherence_set_params(c, tau_s, tau_periods, band_f0_hz,
                         alpha, limit_db, mapping_min, mapping_max,
                         avg_ipd, invert, ltg_comp, ltg_tau_s, staticgain_db);
    *s = c;
    return MHAPORT_OK;
}

void coherence_set_params(coherence_t *s,
                          float tau_s, int tau_periods, const float *band_f0_hz,
                          float alpha, float limit_db,
                          float mapping_min, float mapping_max,
                          int avg_ipd, int invert,
                          int ltg_comp, float ltg_tau_s,
                          float staticgain_db)
{
    unsigned b;
    float cscale, cmin;
    if (!s) return;
    if (mapping_max <= mapping_min) return;   /* ctor would throw */
    s->avg_ipd = avg_ipd;
    s->invert = invert;
    s->ltg_comp = ltg_comp;
    s->alpha = alpha;
    /* cohflt_t ctor: limit(2.0*v.limit.data/M_PI) */
    s->limit = (float)(2.0 * (double)limit_db / M_PI);
    cscale = 1.0f / (mapping_max - mapping_min);
    cmin = mapping_min;
    s->c_scale = cscale;
    s->c_min = cmin;
    /* staticgain[k] = pow(10.0, 0.05*staticgain[k]) — double pow, float store */
    s->staticgain = (float)pow(10.0, 0.05 * (double)staticgain_db);

    /* fresh lowpass instances: zero state, per-band coefficients
     * (set_tau per band; periods mode divides by the band centre frequency) */
    memset(s->lp1r_buf, 0, s->nbands * sizeof(float));
    memset(s->lp1i_buf, 0, s->nbands * sizeof(float));
    memset(s->ltg_buf, 0, s->nbands * sizeof(float));
    for (b = 0; b < s->nbands; b++) {
        float tau = tau_s;
        if (tau_periods) {
            float f0 = band_f0_hz ? band_f0_hz[b] : 1000.0f;
            tau = tau_s / f0;                 /* periods[k]/f_hz[k], float div */
        }
        o1_set_tau(&s->lp1r_c1[b], &s->lp1r_c2[b], tau, s->block_rate);
        o1_set_tau(&s->lp1i_c1[b], &s->lp1i_c2[b], tau, s->block_rate);
        o1_set_tau(&s->ltg_c1[b], &s->ltg_c2[b],
                   ltg_tau_s > 0.0f ? ltg_tau_s : 0.0f, s->block_rate);
    }
    /* fresh coh_c/coh_rlp (a pushed cohflt_t starts with zero matrices) */
    memset(s->coh_c, 0, 2u * s->nbands * sizeof(float));
    memset(s->coh_rlp, 0, s->nbands * sizeof(float));
}

void coherence_process_spec(coherence_t *s, float *re, float *im,
                            unsigned nbins, const fftfb_t *fb)
{
    const float *w = fftfb_weights(fb);
    unsigned band, k;

    if (!s || nbins == 0) return;
    if (s->nbins == 0) s->nbins = nbins;
    if (nbins != s->nbins) return;

    for (band = 0; band < s->nbands; band++) {
        float cg_re = 0.0f, cg_im = 0.0f;
        unsigned bin1, bin2;

        fftfb_bin_range(fb, band, &bin1, &bin2);
        if (s->avg_ipd) {
            /* binaural phase ratio per bin, power-weighted average */
            for (k = bin1; k < bin2; k++) {
                float sl_re = re[k],            sl_im = im[k];
                float sr_re = re[nbins + k],    sr_im = im[nbins + k];
                float wt = w[(size_t)band * nbins + k];
                float p, lc_re, lc_im;
                sl_re *= wt; sl_im *= wt;
                sr_re *= wt; sr_im *= wt;
                p = (sl_re * sl_re + sl_im * sl_im)
                  + (sr_re * sr_re + sr_im * sr_im);
                getcipd(&lc_re, &lc_im, sl_re, sl_im, sr_re, sr_im);
                lc_re *= p;
                lc_im *= p;
                cg_re += lc_re;
                cg_im += lc_im;
            }
        } else {
            /* amplitude-weighted complex average, then the phase ratio */
            float lcgl_re = 0.0f, lcgl_im = 0.0f, lcgr_re = 0.0f, lcgr_im = 0.0f;
            for (k = bin1; k < bin2; k++) {
                float sl_re = re[k],            sl_im = im[k];
                float sr_re = re[nbins + k],    sr_im = im[nbins + k];
                float wt = w[(size_t)band * nbins + k];
                sl_re *= wt; sl_im *= wt;
                sr_re *= wt; sr_im *= wt;
                lcgl_re += sl_re; lcgl_im += sl_im;
                lcgr_re += sr_re; lcgr_im += sr_im;
            }
            getcipd(&cg_re, &cg_im, lcgl_re, lcgl_im, lcgr_re, lcgr_im);
        }

        {
            float a = cplx_abs(cg_re, cg_im);
            if (a > 0.0f) {
                cg_re /= a;
                cg_im /= a;
            }
        }
        s->coh_c[2u * band]      = cg_re;
        s->coh_c[2u * band + 1u] = cg_im;

        cg_re = o1_step(&s->lp1r_buf[band], s->lp1r_c1[band], s->lp1r_c2[band], cg_re);
        cg_im = o1_step(&s->lp1i_buf[band], s->lp1i_c1[band], s->lp1i_c2[band], cg_im);

        {
            float g = cplx_abs(cg_re, cg_im);
            s->coh_rlp[band] = g;
            /* mapping to [0,1], exponent, soft limit, invert, ltg */
            g = (g - s->c_min) * s->c_scale;
            if (g < 0.0f) g = 0.0f;
            if (g > 1.0f) g = 1.0f;
            g = (float)pow((double)g, (double)s->alpha);
            if (s->limit < 0.0f) {
                if (g < 1e-10f)
                    g = (float)pow(10.0, 0.05 * (double)s->limit);
                else
                    g = (float)pow(10.0, 0.05 * (double)s->limit
                                        * atan(20.0 * log10((double)g)
                                               / (double)s->limit));
            }
            if (s->invert)
                g = 1.0f - g;
            if (s->ltg_comp) {
                float xin = (g > 1e-10f) ? g : 1e-10f;    /* std::max(g,1e-10f) */
                double gc = o1_step(&s->ltg_buf[band], s->ltg_c1[band],
                                    s->ltg_c2[band],
                                    (float)(20.0 * log10((double)xin)));
                g *= (float)pow(10.0, -0.05 * gc);
            }
            g *= s->staticgain;
            /* gains waveform: interleaved [ch + 2*band], same value both ears */
            s->ring[s->dpos * 2u * s->nbands + 2u * band]      = g;
            s->ring[s->dpos * 2u * s->nbands + 2u * band + 1u] = g;
        }
    }

    /* delay_wave_t::process: overwrite current slot, advance, return the
     * slot that just fell out (the gains from `delay` blocks ago) */
    s->dpos = (s->dpos + 1u) % (s->delay + 1u);
    {
        unsigned ridx = s->dpos;
        const float *g = s->ring + (size_t)ridx * 2u * s->nbands;
        fftfb_apply_gains(fb, re, im, 2u, g, re, im);
    }
}

void coherence_free(coherence_t *s)
{
    /* all memory is caller-owned (single arena block) — nothing to free */
    (void)s;
}

const float *coherence_coh_rlp(const coherence_t *s) { return s ? s->coh_rlp : NULL; }
const float *coherence_coh_c(const coherence_t *s)   { return s ? s->coh_c : NULL; }
