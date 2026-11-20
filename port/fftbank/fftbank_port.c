/* fftbank_port.c - see fftbank_port.h */
#include "fftbank_port.h"
#include "../common/mhaport.h"
#include "../stft/stft_alloc.h"
#include "kiss_fftr.h"
#include <string.h>
#include <math.h>

struct fftbank {
    unsigned fragsize, inputchannels, firchannels, outputchannels, fftlen;
    unsigned nbins, tailframes;

    /* coefficient side */
    float *hs_re, *hs_im;      /* nbins * firchannels  */
    float *hw;                 /* fftlen * firchannels (scratch for set_ir) */

    /* input side */
    float *xw;                 /* fftlen * inputchannels (scratch)          */
    float *xs_re, *xs_im;      /* nbins * inputchannels                     */

    /* output side */
    float *ys_re, *ys_im;      /* nbins * outputchannels                     */
    float *yw;                 /* fftlen * outputchannels                    */
    float *tail;               /* tailframes * outputchannels                */

    float *spec_re, *spec_im;  /* nbins, one channel scratch                */
    float *wavebuf;            /* fftlen, one channel scratch               */
    float *win;                /* fftlen, hanning window for the IR         */
    kiss_fft_scalar *kbuf;
    kiss_fft_cpx    *kbin;
    kiss_fftr_cfg fwd, inv;
};

size_t fftbank_arena_memsize(unsigned fftlen)
{
    return (size_t)(16u * fftlen + 2048u) * sizeof(float) + 4096u;
}

size_t fftbank_memsize(unsigned fragsize, unsigned inputchannels,
                       unsigned firchannels, unsigned fftlen)
{
    unsigned nbins = fftlen / 2u + 1u;
    unsigned outch = inputchannels * firchannels;
    unsigned tail = (fftlen > fragsize ? fftlen : fragsize) - fragsize;
    return sizeof(struct fftbank)
         + (size_t)nbins * firchannels * 2u * sizeof(float)   /* hs       */
         + (size_t)fftlen * firchannels * sizeof(float)       /* hw       */
         + (size_t)fftlen * inputchannels * sizeof(float)     /* xw       */
         + (size_t)nbins * inputchannels * 2u * sizeof(float) /* xs       */
         + (size_t)nbins * outch * 2u * sizeof(float)         /* ys       */
         + (size_t)fftlen * outch * sizeof(float)             /* yw       */
         + (size_t)tail * outch * sizeof(float)               /* tail     */
         + (size_t)nbins * 2u * sizeof(float)                 /* spec     */
         + 2u * (size_t)fftlen * sizeof(float)                /* wavebuf, win */
         + (size_t)fftlen * sizeof(kiss_fft_scalar)
         + (size_t)nbins * sizeof(kiss_fft_cpx)
         + 256;
}

int fftbank_init(void *mem, size_t bytes, fftbank_t **fb,
                 void *arena, size_t arena_bytes,
                 unsigned fragsize, unsigned inputchannels,
                 unsigned firchannels, unsigned fftlen)
{
    struct fftbank *inst;
    uintptr_t base;

    if (!mem || !fb || !arena || fragsize == 0 || inputchannels == 0 ||
        firchannels == 0 || fftlen < 2u)
        return MHAPORT_EINVAL;
    if (fftlen < fragsize)          /* fftfilterbank_t requires this */
        return MHAPORT_EINVAL;
    if (bytes < fftbank_memsize(fragsize, inputchannels, firchannels, fftlen))
        return MHAPORT_ENOMEM;

    memset(mem, 0, fftbank_memsize(fragsize, inputchannels, firchannels, fftlen));
    base = (uintptr_t)mem;
    inst = (struct fftbank *)base;
    base += (sizeof(struct fftbank) + 7u) & ~(uintptr_t)7;
    inst->fragsize = fragsize;
    inst->inputchannels = inputchannels;
    inst->firchannels = firchannels;
    inst->outputchannels = inputchannels * firchannels;
    inst->fftlen = fftlen;
    inst->nbins = fftlen / 2u + 1u;
    inst->tailframes = ((fftlen > fragsize) ? fftlen : fragsize) - fragsize;

#define CARVE(dst, count, type)                              \
    do {                                                     \
        base = (base + 7u) & ~(uintptr_t)7;                   \
        inst->dst = (type *)base;                            \
        base += (size_t)(count) * sizeof(type);              \
    } while (0)

    CARVE(hs_re, inst->nbins * firchannels, float);
    CARVE(hs_im, inst->nbins * firchannels, float);
    CARVE(hw,    inst->fftlen * firchannels, float);
    CARVE(xw,    inst->fftlen * inputchannels, float);
    CARVE(xs_re, inst->nbins * inputchannels, float);
    CARVE(xs_im, inst->nbins * inputchannels, float);
    CARVE(ys_re, inst->nbins * inst->outputchannels, float);
    CARVE(ys_im, inst->nbins * inst->outputchannels, float);
    CARVE(yw,    inst->fftlen * inst->outputchannels, float);
    CARVE(tail,  inst->tailframes * inst->outputchannels, float);
    CARVE(spec_re, inst->nbins, float);
    CARVE(spec_im, inst->nbins, float);
    CARVE(wavebuf, inst->fftlen, float);
    CARVE(win,    inst->fftlen, float);
    CARVE(kbuf,  inst->fftlen, kiss_fft_scalar);
    CARVE(kbin,  inst->nbins, kiss_fft_cpx);
#undef CARVE

    mhp_kiss_arena_reset(arena, arena_bytes);
    inst->fwd = kiss_fftr_alloc((int)fftlen, 0, 0, 0);
    inst->inv = kiss_fftr_alloc((int)fftlen, 1, 0, 0);
    if (!inst->fwd || !inst->inv)
        return MHAPORT_ENOMEM;

    *fb = inst;
    return MHAPORT_OK;
}

unsigned fftbank_output_channels(const fftbank_t *fb)
{
    return fb->outputchannels;
}

/* hanning window of MHAWindow::fun_t's default range [-1, 1) */
static void hann_window(float *w, unsigned n)
{
    unsigned k;
    for (k = 0; k < n; k++)
        w[k] = 0.5f + 0.5f * (float)cos(M_PI * (-1.0 + 2.0 * (double)k / (double)n));
}

unsigned fftbank_ir_from_weights(fftbank_t *fb, const float *weights,
                                 float *ir_out)
{
    unsigned W = fb->fftlen - fb->fragsize + 1;   /* FIRLength */
    /* openMHA declares the split twice with the two halves swapped:
     *   internal_fir: wnd2b = W/2,  wnd2a = W-wnd2b
     *   spec2fir    : wnd2a = W/2,  wnd2b = W-wnd2a
     * For odd W that puts one more sample at the head in the windowing step and
     * one more at the tail in the copy step, i.e. the finished IR sits one
     * sample earlier than a symmetric implementation would place it.  This
     * asymmetry is part of the reference behaviour (measured: 1-sample offset,
     * cross-correlation error 1e-6 at lag -1 otherwise) and is reproduced. */
    unsigned if_b = W / 2u, if_a = W - if_b;   /* internal_fir split */
    unsigned sf_a = W / 2u, sf_b = W - sf_a;   /* spec2fir split     */
    unsigned band, k;
    float *win;

    win = fb->win;                 /* W <= fftlen, so the buffer is big enough */
    hann_window(win, W);

    for (band = 0; band < fb->firchannels; band++) {
        /* 2. inverse FFT of the real weight spectrum (unscaled) */
        for (k = 0; k < fb->nbins; k++) {
            fb->kbin[k].r = (kiss_fft_scalar)weights[band * fb->nbins + k];
            fb->kbin[k].i = 0;
        }
        kiss_fftri(fb->inv, fb->kbin, fb->kbuf);
        for (k = 0; k < fb->fftlen; k++)
            fb->wavebuf[k] = (float)fb->kbuf[k];

        /* window: second half at the beginning, first half at the end,
         * middle zeroed (smoothspec_t::internal_fir, linear phase) */
        for (k = 0; k < if_a; k++)
            fb->wavebuf[k] *= win[if_b + k];
        for (k = if_a; k < fb->fftlen - if_b; k++)
            fb->wavebuf[k] = 0.0f;
        for (k = 0; k < if_b; k++)
            fb->wavebuf[fb->fftlen - if_b + k] *= win[k];

        /* scale and shift the a-causal IR to the start (spec2fir) */
        {
            float s = 1.0f / (float)fb->fftlen;
            for (k = 0; k < fb->fftlen; k++)
                fb->wavebuf[k] *= s;
        }
        for (k = 0; k < sf_b; k++)
            ir_out[band + fb->firchannels * k] =
                fb->wavebuf[fb->fftlen - sf_b + k];
        for (k = 0; k < sf_a; k++)
            ir_out[band + fb->firchannels * (sf_b + k)] = fb->wavebuf[k];
    }
    return W;
}

int fftbank_set_ir(fftbank_t *fb, const float *ir, unsigned ir_frames)
{
    unsigned band, k;

    if (!fb || !ir) return MHAPORT_EINVAL;
    /* fftfilterbank_t::update_coeffs: ir_frames + fragsize - 1 <= fftlen */
    if (ir_frames + fb->fragsize - 1 > fb->fftlen)
        return MHAPORT_EINVAL;

    /* zero pad the impulse response and transform it */
    memset(fb->hw, 0, (size_t)fb->fftlen * fb->firchannels * sizeof(float));
    for (band = 0; band < fb->firchannels; band++)
        for (k = 0; k < ir_frames; k++)
            fb->hw[band + fb->firchannels * k] = ir[band + fb->firchannels * k];

    for (band = 0; band < fb->firchannels; band++) {
        for (k = 0; k < fb->fftlen; k++)
            fb->kbuf[k] = (kiss_fft_scalar)(fb->hw[band + fb->firchannels * k]
                                           / (float)fb->fftlen);
        kiss_fftr(fb->fwd, fb->kbuf, fb->kbin);
        for (k = 0; k < fb->nbins; k++) {
            /* fftfilterbank_t::update_coeffs does Hs *= fftlen, which cancels
             * the 1/N of the FFT wrapper -> Hs is the raw DFT of the IR */
            fb->hs_re[band * fb->nbins + k] =
                (float)fb->kbin[k].r * (float)fb->fftlen;
            fb->hs_im[band * fb->nbins + k] =
                (float)fb->kbin[k].i * (float)fb->fftlen;
        }
    }
    memset(fb->tail, 0, (size_t)fb->tailframes * fb->outputchannels * sizeof(float));
    return MHAPORT_OK;
}

void fftbank_process(fftbank_t *fb, const float *in, float *out)
{
    unsigned ch, band, k, oc;
    unsigned P = fb->fragsize, N = fb->fftlen;
    unsigned C = fb->inputchannels, F = fb->firchannels;
    unsigned OC = fb->outputchannels;
    unsigned tailadd = (N - P < P) ? (N - P) : P;      /* min(fftlen-fragsize, fragsize) */
    unsigned shift_loops = ((N - P > P) ? (N - P) : P) - P; /* max(fftlen-fragsize,fragsize)-fragsize */

    /* 4a. zero-pad the input block and transform */
    memset(fb->xw, 0, (size_t)N * C * sizeof(float));
    for (k = 0; k < P; k++)
        for (ch = 0; ch < C; ch++)
            fb->xw[ch + C * k] = in[ch + C * k];

    for (ch = 0; ch < C; ch++) {
        for (k = 0; k < N; k++)
            fb->kbuf[k] = (kiss_fft_scalar)(fb->xw[ch + C * k] / (float)N);
        kiss_fftr(fb->fwd, fb->kbuf, fb->kbin);
        for (k = 0; k < fb->nbins; k++) {
            fb->xs_re[ch * fb->nbins + k] = (float)fb->kbin[k].r;
            fb->xs_im[ch * fb->nbins + k] = (float)fb->kbin[k].i;
        }
    }

    /* 4b. per band: multiply, inverse transform */
    for (ch = 0; ch < C; ch++) {
        for (band = 0; band < F; band++) {
            oc = ch * F + band;
            for (k = 0; k < fb->nbins; k++) {
                float xr = fb->xs_re[ch * fb->nbins + k];
                float xi = fb->xs_im[ch * fb->nbins + k];
                float hr = fb->hs_re[band * fb->nbins + k];
                float hi = fb->hs_im[band * fb->nbins + k];
                fb->kbin[k].r = (kiss_fft_scalar)(xr * hr - xi * hi);
                fb->kbin[k].i = (kiss_fft_scalar)(xr * hi + xi * hr);
            }
            kiss_fftri(fb->inv, fb->kbin, fb->kbuf);
            for (k = 0; k < N; k++)
                fb->yw[oc + OC * k] = (float)fb->kbuf[k];
        }
    }

    /* 4c. tail accumulation (fftfilterbank_t::filter) */
    for (oc = 0; oc < OC; oc++) {
        for (k = 0; k < P; k++)
            out[oc + OC * k] = fb->yw[oc + OC * k];
        for (k = 0; k < tailadd; k++)
            out[oc + OC * k] += fb->tail[oc + OC * k];
        for (k = 0; k < shift_loops; k++)
            fb->tail[oc + OC * k] = fb->tail[oc + OC * (k + P)]
                                  + fb->yw[oc + OC * (k + P)];
        for (k = shift_loops; k < fb->tailframes; k++)
            fb->tail[oc + OC * k] = fb->yw[oc + OC * (k + P)];
    }
}
