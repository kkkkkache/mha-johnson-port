/* firdesign_port.c - see firdesign_port.h */
#include "firdesign_port.h"
#include "../common/mhaport.h"
#include "../stft/stft_alloc.h"
#include "kiss_fftr.h"
#include <string.h>
#include <math.h>

/* ---- window functions (mha_windowparser.cpp) -------------------------- */
static float wfun(float x, firdesign_window_t w)
{
    if (x < -1.0f || x > 1.0f) return 0.0f;
    switch (w) {
    case FIRDESIGN_WND_RECT:    return 1.0f;
    case FIRDESIGN_WND_HANNING: return 0.5f + 0.5f * (float)cos(M_PI * (double)x);
    case FIRDESIGN_WND_HAMMING: return 0.54f + 0.46f * (float)cos(M_PI * (double)x);
    case FIRDESIGN_WND_BARTLETT: return (x < 0.0f) ? (x + 1.0f) : (1.0f - x);
    case FIRDESIGN_WND_BLACKMAN: {
        double c = 0.42 - 0.5 * cos(M_PI * ((double)x + 1.0))
                 + 0.08 * cos(2.0 * M_PI * ((double)x + 1.0));
        return (c < 0.0) ? 0.0f : (float)c;
    }
    }
    return 0.0f;
}

/* MHAWindow::fun_t(n, fun, xmin, xmax, min_included, max_included) */
static void build_window(float *buf, unsigned n, firdesign_window_t w,
                         float xmin, float xmax, int min_incl, int max_incl)
{
    float virtn = (float)(n - (unsigned)min_incl - (unsigned)max_incl + 1u);
    float xmin1 = xmin;
    unsigned k;
    if (virtn < 1.0f) virtn = 1.0f;          /* mha_min_1 */
    if (!min_incl)
        xmin1 += (xmax - xmin) / virtn;
    for (k = 0; k < n; k++)
        buf[k] = wfun(xmin1 + (float)k * (xmax - xmin) / virtn, w);
}

size_t firdesign_arena_memsize(unsigned fftlen)
{
    return (size_t)(16u * fftlen + 2048u) * sizeof(float) + 4096u;
}

size_t firdesign_scratch_memsize(unsigned fftlen)
{
    /* spec bins (2 floats) + waveform + window + kiss buffers */
    return (size_t)(2u * (fftlen / 2u + 1u) + 2u * fftlen) * sizeof(float)
         + (size_t)fftlen * sizeof(kiss_fft_scalar)
         + (size_t)(fftlen / 2u + 1u) * sizeof(kiss_fft_cpx)
         + 128;
}

void firdesign_spec2fir(const float *spec_re, const float *spec_im,
                        unsigned fftlen, firdesign_window_t wnd,
                        unsigned window_len, void *scratch,
                        void *arena, size_t arena_bytes, float *fir_out)
{
    unsigned nbins = fftlen / 2u + 1u;
    unsigned if_b, if_a, sf_a, sf_b, k;
    float *spec_r, *spec_i, *wave, *win;
    kiss_fft_scalar *kbuf;
    kiss_fft_cpx *kbin;
    kiss_fftr_cfg inv;
    uintptr_t p = (uintptr_t)scratch;

#define TAKE(dst, count, type)                    \
    do {                                          \
        p = (p + 7u) & ~(uintptr_t)7;              \
        dst = (type *)p;                          \
        p += (size_t)(count) * sizeof(type);      \
    } while (0)
    TAKE(spec_r, nbins, float);
    TAKE(spec_i, nbins, float);
    TAKE(wave, fftlen, float);
    TAKE(win, window_len, float);
    TAKE(kbuf, fftlen, kiss_fft_scalar);
    TAKE(kbin, nbins, kiss_fft_cpx);
#undef TAKE

    mhp_kiss_arena_reset(arena, arena_bytes);
    inv = kiss_fftr_alloc((int)fftlen, 1, 0, 0);
    if (!inv) return;

    /* inverse transform, unscaled (spec2wave) */
    for (k = 0; k < nbins; k++) {
        spec_r[k] = spec_re[k];
        spec_i[k] = spec_im[k];
        kbin[k].r = (kiss_fft_scalar)spec_r[k];
        kbin[k].i = (kiss_fft_scalar)spec_i[k];
    }
    kiss_fftri(inv, kbin, kbuf);
    for (k = 0; k < fftlen; k++)
        wave[k] = (float)kbuf[k];

    build_window(win, window_len, wnd, -1.0f, 1.0f, 1, 1);   /* both ends in */

    /* internal_fir split: wnd2b = W/2, wnd2a = W-wnd2b */
    if_b = window_len / 2u;
    if_a = window_len - if_b;
    for (k = 0; k < if_a; k++)
        wave[k] *= win[if_b + k];
    for (k = if_a; k < fftlen - if_b; k++)
        wave[k] = 0.0f;
    for (k = 0; k < if_b; k++)
        wave[fftlen - if_b + k] *= win[k];

    for (k = 0; k < fftlen; k++)
        wave[k] *= 1.0f / (float)fftlen;

    /* spec2fir split: wnd2a = W/2, wnd2b = W-wnd2a  (halves swapped!) */
    sf_a = window_len / 2u;
    sf_b = window_len - sf_a;
    for (k = 0; k < sf_b; k++)
        fir_out[k] = wave[fftlen - sf_b + k];
    for (k = 0; k < sf_a; k++)
        fir_out[sf_b + k] = wave[k];

    mhp_kiss_free(inv);
}

size_t firdesign_lowpass_scratch_memsize(unsigned fftlen)
{
    unsigned nbins = fftlen / 2u + 1u;
    return firdesign_scratch_memsize(fftlen)
         + (size_t)2u * nbins * sizeof(float) + 16u;
}

void firdesign_lowpass(float f_pass, float f_stop, float fs, unsigned order,
                       void *scratch, void *arena, size_t arena_bytes,
                       float *fir_out)
{
    /* the design grid has one bin per Hz: fftlen = (unsigned)fs */
    unsigned fftlen = (unsigned)fs;
    unsigned nbins = fftlen / 2u + 1u;
    unsigned k;
    /* the magnitude spectrum lives after the spec2fir scratch so that the two
     * do not alias */
    uintptr_t magp = ((uintptr_t)scratch + firdesign_scratch_memsize(fftlen)
                      + 7u) & ~(uintptr_t)7;
    float *spec_r = (float *)magp;
    float *spec_i = spec_r + nbins;

    for (k = 0; k < nbins; k++) {
        float f = (float)k;
        if (f < f_pass)
            spec_r[k] = 1.0f;
        else if (f < f_stop)
            spec_r[k] = wfun(0.5f * ((float)k - f_pass) / (f_stop - f_pass),
                             FIRDESIGN_WND_HANNING);
        else
            spec_r[k] = 0.0f;
        spec_i[k] = 0.0f;
    }
    firdesign_spec2fir(spec_r, spec_i, fftlen, FIRDESIGN_WND_HAMMING, order,
                       scratch, arena, arena_bytes, fir_out);
}
