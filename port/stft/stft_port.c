/* stft_port.c - see stft_port.h */
#include "stft_port.h"
#include "stft_alloc.h"
#include "../common/mhaport.h"
#include "kiss_fftr.h"
#include <string.h>
#include <math.h>

struct stft {
    unsigned channels, fftlen, wndlen, fragsize;
    unsigned nbins, n_zero, n_pad1, n_pad2;
    float *prewnd;      /* wndlen                        */
    float *postwnd;     /* fftlen                        */
    float *wave_in1;    /* wndlen * channels,  interleaved */
    float *wave_out1;   /* fftlen * channels,  interleaved */
    float *out_buf;     /* fftlen * channels,  interleaved */
    float *spec_re;     /* nbins * channels, channel-major */
    float *spec_im;
    float *scratch;     /* fftlen, one channel at a time   */
    kiss_fft_scalar *kbuf;   /* fftlen real samples       */
    kiss_fft_cpx    *kbin;   /* nbins complex             */
    kiss_fftr_cfg    fwd, inv;
};

/* ---- window functions (mha_windowparser.cpp) -------------------------- */
static float wnd_hanning(float x)
{
    if (x < -1.0f || x >= 1.0f) return 0.0f;
    return 0.5f + 0.5f * (float)cos(M_PI * (double)x);
}
static float wnd_rect(float x)
{
    if (x < -1.0f || x >= 1.0f) return 0.0f;
    return 1.0f;
}
static float wnd_hamming(float x)
{
    if (x < -1.0f || x >= 1.0f) return 0.0f;
    return 0.54f + 0.46f * (float)cos(M_PI * (double)x);
}
static float wnd_blackman(float x)
{
    double c = 0.42 - 0.5 * cos(M_PI * ((double)x + 1.0))
             + 0.08 * cos(2.0 * M_PI * ((double)x + 1.0));
    if (x < -1.0f || x >= 1.0f) return 0.0f;
    return (c < 0.0) ? 0.0f : (float)c;
}
static float wnd_bartlett(float x)
{
    if (x < -1.0f || x >= 1.0f) return 0.0f;
    if (x < 0.0f) return x + 1.0f;
    return 1.0f - x;
}

static float (*wnd_fun(stft_window_t t))(float)
{
    switch (t) {
    case STFT_WND_RECT:     return wnd_rect;
    case STFT_WND_HAMMING:  return wnd_hamming;
    case STFT_WND_BLACKMAN: return wnd_blackman;
    case STFT_WND_BARTLETT: return wnd_bartlett;
    case STFT_WND_HANN:
    default:                return wnd_hanning;
    }
}

/* MHAWindow::fun_t ctor with xmin=-1, xmax=1, min_included, !max_included */
static void build_window(float *buf, unsigned n, float (*fun)(float))
{
    float virtn = (float)n;          /* n - 1 - 0 + 1 */
    unsigned k;
    for (k = 0; k < n; k++)
        buf[k] = fun(-1.0f + (float)k * 2.0f / virtn);
}

size_t stft_arena_memsize(unsigned fftlen)
{
    /* kiss_fftr plans keep twiddles + factors; be generous, the arena only
     * costs working-buffer bytes once per stream */
    return (size_t)(16u * fftlen + 2048u) * sizeof(float) + 4096u;
}

size_t stft_memsize(unsigned channels, unsigned fftlen, unsigned wndlen,
                    unsigned fragsize)
{
    size_t nbins = fftlen / 2u + 1u;
    (void)fragsize;
    return sizeof(struct stft)
         + (size_t)(wndlen + fftlen) * sizeof(float)                  /* windows */
         + (size_t)(wndlen + 2u * fftlen) * channels * sizeof(float)  /* buffers */
         + 2u * nbins * channels * sizeof(float)                      /* spec    */
         + (size_t)fftlen * sizeof(float)                             /* scratch */
         + (size_t)fftlen * sizeof(kiss_fft_scalar)
         + (size_t)nbins * sizeof(kiss_fft_cpx)
         + 128;
}

int stft_init(void *mem, size_t bytes, stft_t **s,
              void *arena, size_t arena_bytes,
              unsigned channels, unsigned fftlen, unsigned wndlen,
              unsigned fragsize, stft_window_t wnd, float wndexp,
              float wndpos)
{
    struct stft *inst;
    uintptr_t base;
    size_t nbins = fftlen / 2u + 1u;
    unsigned k;
    float sumsq = 0.0f, rms_of_window, zp_comp, scale_fac, scale_postfac;

    if (!mem || !s || !arena || channels == 0 || fragsize == 0)
        return MHAPORT_EINVAL;
    if (fftlen < 2u || wndlen == 0 || wndlen > fftlen)
        return MHAPORT_EINVAL;
    if (bytes < stft_memsize(channels, fftlen, wndlen, fragsize))
        return MHAPORT_ENOMEM;

    memset(mem, 0, stft_memsize(channels, fftlen, wndlen, fragsize));
    base = (uintptr_t)mem;
    inst = (struct stft *)base;
    base += (sizeof(struct stft) + 7u) & ~(uintptr_t)7;
    inst->channels = channels;
    inst->fftlen = fftlen;
    inst->wndlen = wndlen;
    inst->fragsize = fragsize;
    inst->nbins = nbins;
    inst->n_zero = fftlen - wndlen;
    inst->n_pad1 = (unsigned)(wndpos * (float)inst->n_zero);
    inst->n_pad2 = inst->n_zero - inst->n_pad1;

    inst->prewnd   = (float *)base; base += (size_t)wndlen * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->postwnd  = (float *)base; base += (size_t)fftlen * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->wave_in1 = (float *)base; base += (size_t)wndlen * channels * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->wave_out1= (float *)base; base += (size_t)fftlen * channels * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->out_buf  = (float *)base; base += (size_t)fftlen * channels * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->spec_re  = (float *)base; base += (size_t)nbins * channels * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->spec_im  = (float *)base; base += (size_t)nbins * channels * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->scratch  = (float *)base; base += (size_t)fftlen * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->kbuf     = (kiss_fft_scalar *)base;
    base += (size_t)fftlen * sizeof(kiss_fft_scalar);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->kbin     = (kiss_fft_cpx *)base;

    /* pre window: window(wndlen) ^ wndexp, then apply scale_fac */
    if (wndexp == 0.0f) {
        for (k = 0; k < wndlen; k++) inst->prewnd[k] = 1.0f;
    } else {
        build_window(inst->prewnd, wndlen, wnd_fun(wnd));
        if (wndexp != 1.0f)
            for (k = 0; k < wndlen; k++)
                inst->prewnd[k] = (float)pow((double)inst->prewnd[k], (double)wndexp);
    }
    /* post window: ones when wndexp == 1 (exponent 1-wndexp == 0) */
    if (wndexp == 1.0f) {
        for (k = 0; k < fftlen; k++) inst->postwnd[k] = 1.0f;
    } else {
        build_window(inst->postwnd, fftlen, wnd_fun(wnd));
        for (k = 0; k < fftlen; k++)
            inst->postwnd[k] = (float)pow((double)inst->postwnd[k],
                                          (double)(1.0 - (double)wndexp));
    }

    for (k = 0; k < wndlen; k++) sumsq += inst->prewnd[k] * inst->prewnd[k];
    rms_of_window = sqrtf(sumsq / (float)wndlen);
    zp_comp = sqrtf((float)fftlen / (float)wndlen);
    scale_fac = zp_comp / rms_of_window;
    scale_postfac = scale_fac * (float)wndlen / (2.0f * (float)fragsize);
    switch (wnd) {
    case STFT_WND_HANN:
    case STFT_WND_BARTLETT:
        break;
    case STFT_WND_RECT:
        scale_postfac *= 2.0f;
        break;
    case STFT_WND_HAMMING:
        scale_postfac *= 1.08f;
        break;
    case STFT_WND_BLACKMAN:
        scale_postfac *= (wndlen / fragsize == 2u) ? 0.847585f : 0.84f;
        break;
    }
    for (k = 0; k < wndlen; k++) inst->prewnd[k] *= scale_fac;
    for (k = 0; k < fftlen; k++) inst->postwnd[k] *= 1.0f / scale_postfac;

    /* kissfft plans live in the caller arena */
    mhp_kiss_arena_reset(arena, arena_bytes);
    inst->fwd = kiss_fftr_alloc((int)fftlen, 0, 0, 0);
    inst->inv = kiss_fftr_alloc((int)fftlen, 1, 0, 0);
    if (!inst->fwd || !inst->inv)
        return MHAPORT_ENOMEM;

    *s = inst;
    return MHAPORT_OK;
}

unsigned stft_nbins(const stft_t *s)     { return s->nbins; }
unsigned stft_frames(const stft_t *s)    { return s->fftlen; }
unsigned stft_fragsize(const stft_t *s)  { return s->fragsize; }
unsigned stft_channels(const stft_t *s)  { return s->channels; }

void stft_wave2spec(stft_t *s, const float *wave, float *re, float *im)
{
    unsigned ch, k;
    unsigned P = s->fragsize, M = s->wndlen, N = s->fftlen;
    unsigned C = s->channels;

    /* 1. hop forward: slide history, append new block */
    for (ch = 0; ch < C; ch++) {
        for (k = 0; k + P < M; k++)
            s->wave_in1[ch + C * k] = s->wave_in1[ch + C * (k + P)];
        for (k = 0; k < P; k++)
            s->wave_in1[ch + C * (M - P + k)] = wave[ch + C * k];
    }

    /* 2+3. zero pad into the N buffer, window the M samples at n_pad1 */
    memset(s->wave_out1, 0, (size_t)N * C * sizeof(float));
    for (ch = 0; ch < C; ch++)
        for (k = 0; k < M; k++)
            s->wave_out1[ch + C * (s->n_pad1 + k)] =
                s->wave_in1[ch + C * k] * s->prewnd[k];

    /* 4. real FFT with 1/N pre-scaling (fft_t::scale) */
    {
        float scale = 1.0f / (float)N;
        for (ch = 0; ch < C; ch++) {
            for (k = 0; k < N; k++)
                s->kbuf[k] = (kiss_fft_scalar)(s->wave_out1[ch + C * k] * scale);
            kiss_fftr(s->fwd, s->kbuf, s->kbin);
            for (k = 0; k < s->nbins; k++) {
                s->spec_re[ch * s->nbins + k] = (float)s->kbin[k].r;
                s->spec_im[ch * s->nbins + k] = (float)s->kbin[k].i;
            }
        }
    }
    if (re) memcpy(re, s->spec_re, (size_t)s->nbins * C * sizeof(float));
    if (im) memcpy(im, s->spec_im, (size_t)s->nbins * C * sizeof(float));
}

void stft_spec2wave(stft_t *s, const float *re, const float *im, float *wave)
{
    unsigned ch, k;
    unsigned P = s->fragsize, N = s->fftlen, C = s->channels;

    /* 5. inverse real FFT (no extra scaling) */
    for (ch = 0; ch < C; ch++) {
        for (k = 0; k < s->nbins; k++) {
            s->kbin[k].r = (kiss_fft_scalar)re[ch * s->nbins + k];
            s->kbin[k].i = (kiss_fft_scalar)im[ch * s->nbins + k];
        }
        kiss_fftri(s->inv, s->kbin, s->kbuf);
        for (k = 0; k < N; k++)
            s->scratch[k] = (float)s->kbuf[k];
        /* 6. post window over the whole N buffer */
        for (k = 0; k < N; k++)
            s->scratch[k] *= s->postwnd[k];
        /* 7. slide the accumulator and add */
        for (k = 0; k + P < N; k++)
            s->out_buf[ch + C * k] = s->out_buf[ch + C * (k + P)];
        for (k = N - P; k < N; k++)
            s->out_buf[ch + C * k] = 0.0f;
        for (k = 0; k < N; k++)
            s->out_buf[ch + C * k] += s->scratch[k];
        /* 8. output the first P frames */
        for (k = 0; k < P; k++)
            wave[ch + C * k] = s->out_buf[ch + C * k];
    }
}
