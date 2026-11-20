/* fftfb_port.c - see fftfb_port.h */
#include "fftfb_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>
#include <float.h>

#define FFTFB_PM_INF FLT_MAX    /* openMHA uses numeric_limits<float>::max() */

struct fftfb {
    unsigned fftlen, nbins, nbands;
    float    srate;
    float   *w;          /* nbands * nbins, band-major contiguous */
    unsigned *bin1;
    unsigned *bin2;
    fftfb_band_t *bands;
};

/* ---- frequency scales (MHAOvlFilter::FreqScaleFun) -------------------- */
static float scale_hz(float x, fftfb_scale_t s)
{
    switch (s) {
    case FFTFB_SCALE_LINEAR:
        return x;
    case FFTFB_SCALE_BARK:      /* hz2bark_analytic */
        return 13.0f * (float)atan(0.00076 * (double)x)
             + 3.5f * (float)atan(((double)x / 7500.0) * ((double)x / 7500.0));
    case FFTFB_SCALE_LOG:       /* "log" == hz2octave */
        return log2f(x / 1000.0f);
    case FFTFB_SCALE_ERB:       /* hz2erb */
        return 21.36554f * log10f(0.004368f * x + 1.0f);
    }
    return x;
}

/* ---- band shapes (MHAOvlFilter::ShapeFun) ----------------------------- */
static float shape_apply(float x, fftfb_shape_t s)
{
    switch (s) {
    case FFTFB_SHAPE_RECT:
        return (x >= -0.5f && x < 0.5f) ? 1.0f : 0.0f;
    case FFTFB_SHAPE_LINEAR:
        return (fabsf(x) > 1.0f) ? 0.0f : (1.0f - fabsf(x));
    case FFTFB_SHAPE_HANNING:
        return (fabsf(x) > 1.0f) ? 0.0f : (0.5f + 0.5f * (float)cos(M_PI * (double)x));
    }
    return 0.0f;
}

/* ---- filtershapefun (mha_fftfb.cpp:232) ------------------------------ */
static float filtershapefun(float f, const fftfb_band_t *b, float plateau)
{
    float f_co_l = (1.0f - plateau) * b->cf_l + plateau * b->ef_l;
    float f_co_h = (1.0f - plateau) * b->cf_h + plateau * b->ef_h;
    float f_pl_l = (1.0f - plateau) * b->cf   + plateau * b->ef_l;
    float f_pl_h = (1.0f - plateau) * b->cf   + plateau * b->ef_h;

    if (b->low_side_flat  && f <= b->cf) return 0.0f;
    if (b->high_side_flat && f >= b->cf) return 0.0f;
    if (f <= f_co_l) return -1.0f;
    if (f >= f_co_h) return  1.0f;
    if (f_pl_l <= f && f <= f_pl_h) return 0.0f;
    if (f_co_l < f && f < b->ef_l)
        return 0.5f * (f - f_co_l) / (b->ef_l - f_co_l) - 1.0f;
    if (b->ef_l <= f && f < f_pl_l)
        return 0.5f * (f - b->ef_l) / (f_pl_l - b->ef_l) - 0.5f;
    if (f_pl_h < f && f <= b->ef_h)
        return 0.5f * (f - f_pl_h) / (b->ef_h - f_pl_h);
    if (b->ef_h < f && f < f_co_h)
        return 0.5f * (f - b->ef_h) / (f_co_h - b->ef_h) + 0.5f;
    /* unreachable: f >= f_co_h returned above */
    return 1.0f;
}

size_t fftfb_memsize(unsigned nbins, unsigned nbands)
{
    return sizeof(struct fftfb)
         + (size_t)nbins * nbands * sizeof(float)
         + 2u * nbands * sizeof(unsigned)
         + nbands * sizeof(fftfb_band_t)
         + 32;
}

/* edge-frequency layout (fspacing_t::ef2bands) */
static void bands_from_edges(fftfb_band_t *b, unsigned nbands,
                             const float *hz, fftfb_scale_t sc)
{
    unsigned k;
    for (k = 0; k < nbands; k++) {
        b[k].ef_l = scale_hz(hz[k], sc);
        b[k].ef_h = scale_hz(hz[k + 1], sc);
        b[k].cf = 0.5f * (b[k].ef_l + b[k].ef_h);
        b[k].low_side_flat = 0;
        b[k].high_side_flat = 0;
    }
    for (k = 1; k < nbands; k++) b[k].cf_l = b[k - 1].cf;
    for (k = 0; k + 1 < nbands; k++) b[k].cf_h = b[k + 1].cf;
    /* virtual neighbour band has the same bandwidth as this one */
    b[0].cf_l = 2.0f * b[0].ef_l - b[0].cf;
    b[nbands - 1].cf_h = 2.0f * b[nbands - 1].ef_h - b[nbands - 1].cf;
}

/* centre-frequency layout (fspacing_t::cf2bands) */
static void bands_from_centers(fftfb_band_t *b, unsigned nbands,
                               const float *hz, fftfb_scale_t sc)
{
    unsigned k;
    for (k = 0; k < nbands; k++) {
        b[k].cf = scale_hz(hz[k], sc);
        b[k].low_side_flat = 0;
        b[k].high_side_flat = 0;
    }
    for (k = 1; k < nbands; k++) {
        b[k].cf_l = b[k - 1].cf;
        b[k].ef_l = 0.5f * (b[k].cf + b[k].cf_l);
    }
    for (k = 0; k + 1 < nbands; k++) {
        b[k].cf_h = b[k + 1].cf;
        b[k].ef_h = 0.5f * (b[k].cf + b[k].cf_h);
    }
    /* outmost bands: (approximately) flat response */
    b[0].cf_l = b[0].ef_l = -FFTFB_PM_INF;
    b[nbands - 1].cf_h = b[nbands - 1].ef_h = FFTFB_PM_INF;
    b[0].low_side_flat = 1;
    b[nbands - 1].high_side_flat = 1;
}

int fftfb_init(void *mem, size_t bytes, fftfb_t **fb,
               unsigned fftlen, float srate,
               const float *freqs_hz, unsigned nfreq,
               fftfb_ftype_t ftype, fftfb_scale_t scale,
               fftfb_shape_t shape, float plateau, int normalize)
{
    struct fftfb *inst;
    uintptr_t base;
    unsigned nbins, nbands, band, bin;
    float wsum = 0.0f;

    if (!mem || !fb || !freqs_hz || fftlen < 2u || srate <= 0.0f)
        return MHAPORT_EINVAL;
    nbins = fftlen / 2u + 1u;
    if (ftype == FFTFB_FTYPE_EDGE) {
        if (nfreq < 2u) return MHAPORT_EINVAL;
        nbands = nfreq - 1u;
    } else {
        if (nfreq < 1u) return MHAPORT_EINVAL;
        nbands = nfreq;
    }
    if (bytes < fftfb_memsize(nbins, nbands))
        return MHAPORT_ENOMEM;

    memset(mem, 0, fftfb_memsize(nbins, nbands));
    base = (uintptr_t)mem;
    inst = (struct fftfb *)base;
    base += (sizeof(struct fftfb) + 7u) & ~(uintptr_t)7;
    inst->fftlen = fftlen;
    inst->nbins = nbins;
    inst->nbands = nbands;
    inst->srate = srate;
    inst->w     = (float *)base; base += (size_t)nbins * nbands * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->bin1  = (unsigned *)base; base += nbands * sizeof(unsigned);
    inst->bin2  = (unsigned *)base; base += nbands * sizeof(unsigned);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->bands = (fftfb_band_t *)base;

    if (ftype == FFTFB_FTYPE_EDGE)
        bands_from_edges(inst->bands, nbands, freqs_hz, scale);
    else
        bands_from_centers(inst->bands, nbands, freqs_hz, scale);

    /* weights: w(bin,band) = shape(filtershapefun(scale(bin*srate/nfft))) */
    for (band = 0; band < nbands; band++) {
        for (bin = 0; bin < nbins; bin++) {
            /* f = scale(bin*srate/nfft)  (mha_min_1(nfft) == nfft here) */
            float f = scale_hz((float)bin * srate / (float)fftlen, scale);
            float shape_v = shape_apply(
                filtershapefun(f, &inst->bands[band], plateau), shape);
            inst->w[band * nbins + bin] = shape_v;
            wsum += shape_v;
        }
    }
    if (normalize && wsum != 0.0f) {
        float g = (float)fftlen / (2.0f * wsum);
        unsigned i;
        for (i = 0; i < nbins * nbands; i++)
            inst->w[i] *= g;
    }

    /* active bin range: first/last non-zero weight (fftfb_t ctor) */
    for (band = 0; band < nbands; band++) {
        unsigned b1 = 0, b2 = nbins;
        if (nbins > 1u) {
            while (b2 > 0 && inst->w[band * nbins + (b2 - 1)] == 0.0f) b2--;
            if (b2 > 0)
                while (b1 < b2 - 1 && inst->w[band * nbins + b1] == 0.0f) b1++;
        }
        inst->bin1[band] = b1;
        inst->bin2[band] = b2;
    }

    *fb = inst;
    return MHAPORT_OK;
}

unsigned fftfb_nbands(const fftfb_t *fb) { return fb->nbands; }
unsigned fftfb_nbins(const fftfb_t *fb)  { return fb->nbins; }
const float *fftfb_weights(const fftfb_t *fb) { return fb->w; }
const fftfb_band_t *fftfb_bands(const fftfb_t *fb) { return fb->bands; }

void fftfb_bin_range(const fftfb_t *fb, unsigned band,
                     unsigned *bin1, unsigned *bin2)
{
    if (bin1) *bin1 = fb->bin1[band];
    if (bin2) *bin2 = fb->bin2[band];
}

void fftfb_fbpower(const fftfb_t *fb, const float *re, const float *im,
                   unsigned channels, float *out_linear)
{
    unsigned band, ch, fr;
    unsigned nbins = fb->nbins, nbands = fb->nbands;
    /* no Nyquist bin for odd fft lengths (one past last valid index) */
    unsigned nyquist_index = fb->fftlen / 2u + (fb->fftlen & 1u);

    for (band = 0; band < nbands; band++) {
        for (ch = 0; ch < channels; ch++) {
            float acc = 0.0f;
            const float *w = fb->w + (size_t)band * nbins;
            for (fr = fb->bin1[band]; fr < fb->bin2[band]; fr++) {
                float factor = (fr == 0u || fr == nyquist_index) ? 1.0f : 2.0f;
                float wr = w[fr];
                float xr = re[ch * nbins + fr];
                float xi = im[ch * nbins + fr];
                acc += factor * wr * wr * (xr * xr + xi * xi);
            }
            out_linear[ch + channels * band] = acc;
        }
    }
}

void fftfb_fbpower_db(const fftfb_t *fb, const float *re, const float *im,
                      unsigned channels, float *out_db)
{
    unsigned n = fb->nbands * channels, k;
    fftfb_fbpower(fb, re, im, channels, out_db);
    for (k = 0; k < n; k++)
        out_db[k] = 10.0f * log10f(out_db[k] / 4.0e-10f);
}

void fftfb_apply_gains(const fftfb_t *fb, const float *re, const float *im,
                       unsigned channels, const float *gains,
                       float *out_re, float *out_im)
{
    unsigned fr, ch, band;
    unsigned nbins = fb->nbins, nbands = fb->nbands;

    /* fftfb_t::apply_gains: y(fr,ch) = sum_band g(band,ch)*w(fr,band)*x(fr,ch) */
    for (fr = 0; fr < nbins; fr++) {
        for (ch = 0; ch < channels; ch++) {
            float vr = re[ch * nbins + fr];
            float vi = im[ch * nbins + fr];
            float orr = 0.0f, oii = 0.0f;
            for (band = 0; band < nbands; band++) {
                float g = gains[ch + channels * band]
                        * fb->w[band * nbins + fr];
                orr += g * vr;
                oii += g * vi;
            }
            out_re[ch * nbins + fr] = orr;
            out_im[ch * nbins + fr] = oii;
        }
    }
}
