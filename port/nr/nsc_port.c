/* nsc_port.c - see nsc_port.h */
#include "nsc_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include "../stft/kiss_fft_alloc_cfg.h"
#include "../stft/kiss_fftr.h"

#define NSC_EPS 1e-10f

struct nsc {
    unsigned channels, fftlen, nfreq;
    float srate;
    float xi_min, gain_min, kappa_const, beta_const, alpha_pitch;
    float lambda_thresh, delta_pitch, priorFact, xiOpt, logGLRFact, GLRexp;
    int q_low, q_high;
    unsigned n_win;

    kiss_fftr_cfg fwd, inv;
    float *noise_pow;        /* nfreq*ch (copied in per frame)  */
    float *pow_spec;         /* nfreq*ch */
    float *lambda_ml;        /* nfreq*ch (log domain)           */
    float *ceps;             /* nfreq*ch   (backward output)    */
    float *ml_smooth;        /* nfreq*ch                        */
    float *alpha_const;      /* nfreq*ch */
    float *alpha_prev;       /* nfreq*ch */
    float *alpha_frame;      /* nfreq*ch */
    float *lambda_ceps;      /* nfreq*ch                        */
    float *lambda_ceps_prev; /* nfreq*ch */
    float *lambda_spec;      /* nfreq*ch */
    float *fft_buf;          /* fftlen reals                    */
    kiss_fft_cpx *cbuf;      /* fftlen/2+1 complex scratch      */
    float *win_f0;           /* n_win */
    float *max_val;          /* ch */
    int *max_q, *pitch_first, *pitch_last;  /* ch */
};

size_t nsc_arena_memsize(unsigned fftlen)
{
    /* two kiss_fftr plans (twiddles + super twiddles); be generous */
    return 8u * fftlen * sizeof(float) + 4096;
}

size_t nsc_memsize(unsigned channels, unsigned fftlen)
{
    unsigned nfreq = fftlen / 2u + 1u;
    /* float regions, one nfreq*ch each (keep in sync with the CARVE list in
     * init): noise_pow pow_spec lambda_ml ceps ml_smooth alpha_const
     * alpha_prev alpha_frame lambda_ceps lambda_ceps_prev lambda_spec = 11 */
    size_t floats = (size_t)nfreq * channels * 11u
                  + (size_t)fftlen + (size_t)channels + 64u;
    return sizeof(struct nsc) + floats * sizeof(float)
         + (size_t)fftlen * sizeof(kiss_fft_cpx)
         + (size_t)channels * (sizeof(int) + sizeof(int) + sizeof(int)
                               + sizeof(float)) + 128
         + 256;   /* alignment slack for the 8-byte-carved regions */
}

int nsc_init(void *mem, size_t bytes, nsc_t **s,
             void *arena, size_t arena_bytes,
             unsigned channels, unsigned fftlen, float srate,
             float xi_min_db, float f0_low, float f0_high,
             float delta_pitch, float lambda_thresh, float alpha_pitch,
             float beta_const, float kappa_const, float gain_min_db,
             const float *win_f0, unsigned n_win,
             const float *alpha_const_vals, unsigned n_vals,
             const float *alpha_const_limits_hz, unsigned n_limits,
             float prior_q, float xi_opt_db)
{
    struct nsc *st;
    uintptr_t base;
    unsigned nfreq = fftlen / 2u + 1u, f, b;
    size_t cnt = (size_t)nfreq * channels;
    size_t need = nsc_memsize(channels, fftlen);

    if (!mem || !s || !arena || !win_f0 || !alpha_const_vals || !channels)
        return MHAPORT_EINVAL;
    if (fftlen < 8 || (fftlen & 1u)) return MHAPORT_EINVAL;
    if (bytes < need) return MHAPORT_ENOMEM;

    memset(mem, 0, need);
    st = (struct nsc *)mem;
    base = (uintptr_t)mem;
    base += (sizeof(struct nsc) + 7u) & ~(uintptr_t)7;
    st->channels = channels;
    st->fftlen = fftlen;
    st->nfreq = nfreq;
    st->srate = srate;
    st->xi_min = (float)pow(10.0, xi_min_db / 10.0);
    st->gain_min = (float)pow(10.0, gain_min_db / 20.0);
    st->kappa_const = kappa_const;
    st->beta_const = beta_const;
    st->alpha_pitch = alpha_pitch;
    st->lambda_thresh = lambda_thresh;
    st->delta_pitch = delta_pitch;
    st->priorFact = prior_q / (1.0f - prior_q);
    st->xiOpt = (float)pow(10.0, xi_opt_db / 10.0);
    st->logGLRFact = (float)log(1.0 / (1.0 + st->xiOpt));
    st->GLRexp = st->xiOpt / (1.0f + st->xiOpt);
    st->q_low = (int)floor(srate / f0_high);
    st->q_high = (int)floor(srate / f0_low);
    st->n_win = n_win;
    (void)n_limits;

    mhp_kiss_arena_reset(arena, arena_bytes);
    st->fwd = kiss_fftr_alloc((int)fftlen, 0, 0, 0);
    st->inv = kiss_fftr_alloc((int)fftlen, 1, 0, 0);
    if (!st->fwd || !st->inv) return MHAPORT_ENOMEM;

#define CARVE(dst, count) do { st->dst = (float *)base; base += (size_t)(count) * sizeof(float); } while (0)
    CARVE(noise_pow, cnt);
    CARVE(pow_spec, cnt);
    CARVE(lambda_ml, cnt);
    CARVE(ceps, cnt);
    CARVE(ml_smooth, cnt);
    CARVE(alpha_const, cnt);
    CARVE(alpha_prev, cnt);
    CARVE(alpha_frame, cnt);
    CARVE(lambda_ceps, cnt);
    CARVE(lambda_ceps_prev, cnt);
    CARVE(lambda_spec, cnt);
    CARVE(fft_buf, fftlen);
    CARVE(max_val, channels);
    CARVE(win_f0, n_win);
#undef CARVE
    st->cbuf = (kiss_fft_cpx *)base; base += (size_t)fftlen * sizeof(kiss_fft_cpx);
    st->max_q = (int *)base; base += channels * sizeof(int);
    st->pitch_first = (int *)base; base += channels * sizeof(int);
    st->pitch_last = (int *)base; base += channels * sizeof(int);

    memcpy(st->win_f0, win_f0, n_win * sizeof(float));

    /* steady-state alphas, piecewise by frequency band */
    b = 0;
    for (f = 0; f < nfreq; f++) {
        float hz = (float)f * srate / (float)fftlen;
        while (b + 1u < n_vals && hz >= alpha_const_limits_hz[b])
            b++;
        for (unsigned c = 0; c < channels; c++) {
            st->alpha_const[(size_t)c * nfreq + f] = alpha_const_vals[b];
            st->lambda_ceps_prev[(size_t)c * nfreq + f] = 0.0f;
        }
    }
    memcpy(st->alpha_prev, st->alpha_const, cnt * sizeof(float));
    (void)f;
    *s = st;
    return MHAPORT_OK;
}

void nsc_process(nsc_t *s, const float *sre, const float *sim,
                 const float *noise_pow, float *ore, float *oim)
{
    unsigned f, c, w;
    unsigned nfreq = s->nfreq, fftlen = s->fftlen, C = s->channels;
    int halfWin = (int)s->n_win / 2;
    float ola_scale = (float)fftlen * (float)fftlen / 0.0025f / 2.0f;
    size_t cnt = (size_t)nfreq * C;

    memcpy(s->noise_pow, noise_pow, cnt * sizeof(float));

    /* 1. power spectrum */
    for (f = 0; f < nfreq; f++)
        for (c = 0; c < C; c++) {
            size_t i = (size_t)c * nfreq + f;
            s->pow_spec[i] = 0.0025f * (sre[i] * sre[i] + sim[i] * sim[i])
                           * ola_scale;
        }

    /* 2-3. a-priori SNR ML estimate in log domain */
    for (f = 0; f < nfreq; f++)
        for (c = 0; c < C; c++) {
            size_t i = (size_t)c * nfreq + f;
            float denom = s->noise_pow[i] > NSC_EPS ? s->noise_pow[i] : NSC_EPS;
            float gamma_post = s->pow_spec[i] / denom;
            float xi_ml = gamma_post - 1.0f;
            float lam = s->noise_pow[i]
                      * (xi_ml > s->xi_min ? xi_ml : s->xi_min);
            /* fast logf replaces per-bin double log(): 2e-7 rel (DSP target
             * has no hardware double); lam <= 0 -> -inf, friendly() -> 0
             * like the original log path */
            float lg = mhaport_fast_logf(lam);
            s->lambda_ml[i] = mhaport_friendly(lg);
        }

    /* 4. IFFT: build mirrored real input, backward transform (1/N) */
    for (c = 0; c < C; c++) {
        /* half spectrum (Hermitian, real signal): bins 0..N/2, im = 0 */
        for (f = 0; f < nfreq; f++) {
            s->cbuf[f].r = s->lambda_ml[(size_t)c * nfreq + f];
            s->cbuf[f].i = 0.0f;
        }
        kiss_fftri(s->inv, s->cbuf, s->fft_buf);
        for (f = 0; f < fftlen; f++)
            s->fft_buf[f] /= (float)fftlen;                 /* backward 1/N */
        for (f = 0; f < nfreq; f++)
            s->ceps[(size_t)c * nfreq + f] = s->fft_buf[f];
    }

    /* 5. windowed smoothing of the cepstrum */
    for (f = 0; f < nfreq; f++)
        for (c = 0; c < C; c++) {
            float acc = 0.0f;
            for (w = 0; w < s->n_win; w++) {
                int idx = (int)f + (int)w - halfWin;
                if (idx < 0) continue;
                if (idx >= (int)nfreq) continue;
                acc += s->ceps[(size_t)c * nfreq + (unsigned)idx] * s->win_f0[w];
            }
            s->ml_smooth[(size_t)c * nfreq + f] = acc;
        }

    /* 6. pitch search */
    for (c = 0; c < C; c++) { s->max_val[c] = -10000.0f; s->max_q[c] = -1; }
    int qhi = s->q_high < (int)nfreq ? s->q_high : (int)nfreq - 1;
    for (int q = s->q_low; q <= qhi; q++)
        for (c = 0; c < C; c++) {
            float v = s->ml_smooth[(size_t)c * nfreq + (unsigned)q];
            if (v > s->max_val[c]) { s->max_val[c] = v; s->max_q[c] = q; }
        }
    for (c = 0; c < C; c++) {
        float c1 = s->ceps[(size_t)c * nfreq + 1];
        if (s->max_val[c] > s->lambda_thresh && c1 > 0.0f) {
            s->pitch_first[c] = s->max_q[c] - (int)s->delta_pitch;
            s->pitch_last[c] = s->max_q[c] + (int)s->delta_pitch;
        } else {
            s->pitch_first[c] = -1;
            s->pitch_last[c] = -1;
        }
    }

    /* 7. alpha smoothing factors */
    for (f = 0; f < nfreq; f++)
        for (c = 0; c < C; c++) {
            size_t i = (size_t)c * nfreq + f;
            float fv = s->beta_const * s->alpha_prev[i]
                     + (1.0f - s->beta_const) * s->alpha_const[i];
            s->alpha_frame[i] = mhaport_friendly(fv);
        }
    for (c = 0; c < C; c++)
        if (s->pitch_first[c] > 0)
            for (int q = s->pitch_first[c];
                 q <= s->pitch_last[c] && q < (int)nfreq; q++)
                s->alpha_frame[(size_t)c * nfreq + (unsigned)q] = s->alpha_pitch;
    memcpy(s->alpha_prev, s->alpha_frame, cnt * sizeof(float));

    /* 8. temporal cepstrum smoothing */
    for (f = 0; f < nfreq; f++)
        for (c = 0; c < C; c++) {
            size_t i = (size_t)c * nfreq + f;
            float a = s->alpha_frame[i];
            float fv = a * s->lambda_ceps_prev[i]
                     + (1.0f - a) * s->ceps[i];
            fv = mhaport_friendly(fv);
            s->lambda_ceps[i] = fv;
            s->lambda_ceps_prev[i] = fv;
        }

    /* 9. FFT back to log-spectral domain (forward, no scale) */
    for (c = 0; c < C; c++) {
        s->fft_buf[0] = s->lambda_ceps[(size_t)c * nfreq];
        for (f = 1; f < nfreq; f++) {
            s->fft_buf[f] = s->lambda_ceps[(size_t)c * nfreq + f];
            s->fft_buf[fftlen - f] = s->lambda_ceps[(size_t)c * nfreq + f];
        }
        kiss_fftr(s->fwd, s->fft_buf, s->cbuf);
        for (f = 0; f < nfreq; f++)
            s->lambda_spec[(size_t)c * nfreq + f] = s->cbuf[f].r;
    }

    /* 10. Wiener gain and apply */
    for (f = 0; f < nfreq; f++)
        for (c = 0; c < C; c++) {
            size_t i = (size_t)c * nfreq + f;
            float denom = s->noise_pow[i] > NSC_EPS ? s->noise_pow[i] : NSC_EPS;
            float lambda_spec = mhaport_fast_expf(s->kappa_const + s->lambda_spec[i]);
            lambda_spec = mhaport_friendly(lambda_spec);
            float xi = lambda_spec / denom;
            xi = xi > s->xi_min ? xi : s->xi_min;
            float gain = xi / (1.0f + xi);
            gain = gain > s->gain_min ? gain : s->gain_min;
            ore[i] = sre[i] * gain;
            oim[i] = sim[i] * gain;
        }
}
