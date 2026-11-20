/* afc_port.c - see afc_port.h */
#include "afc_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

struct afc {
    unsigned channels, fr, ntaps;
    float stepsize, min_const;
    unsigned n_no_update, no_update_count;
    int use_lpc_decorr;

    float *err;        /* fr*ch: prediction error (undelayed) = white_ERRsig   */
    float *fwd;        /* fr*ch: err delayed by forward-path delay             */
    float *white_ls;   /* fr*ch: LS delayed by delay_update                    */
    float *fb_est;     /* fr*ch: feedback estimate for the next frame          */

    double *B;         /* ntaps*ch: FIR feedback-path estimate (double)        */
    double *fstate;    /* ntaps*ch: FIR state                                  */
    float  *rb;        /* ntaps*ch ring of white_ls, prefilled full of zeros   */
    unsigned rb_read, rb_contained;

    float *d_fwd, *d_rt, *d_upd;   /* delay lines, each delays[ch] entries      */
    unsigned *pos_fwd, *pos_rt, *pos_upd;   /* persistent line positions        */
    unsigned l_fwd, l_rt, l_upd;   /* total sizes for reset */
};

/* the port applies one uniform delay value per line across channels; the
 * reference allows per-channel vectors (delay_t takes a vector), which the
 * symmetric HA use case never needs */
/* single source of truth for the memory layout: fills off[] with the
 * 8-byte-aligned start offset of each region and returns the total size */
static size_t afc_layout(unsigned ch, unsigned fr, unsigned nt,
                         int df, int dr, int du, size_t off[10])
{
    uintptr_t p = ((uintptr_t)sizeof(struct afc) + 7u) & ~(uintptr_t)7;
    off[0] = p; p += (size_t)fr * ch * 4;      /* err      */
    off[1] = p; p += (size_t)fr * ch * 4;      /* fwd      */
    off[2] = p; p += (size_t)fr * ch * 4;      /* white_ls */
    off[3] = p; p += (size_t)fr * ch * 4;      /* fb_est   */
    p = (p + 7u) & ~(uintptr_t)7;
    off[4] = p; p += (size_t)ch * (df + 1) * 4;  /* d_fwd */
    off[5] = p; p += (size_t)ch * (dr + 1) * 4;  /* d_rt  */
    off[6] = p; p += (size_t)ch * (du + 1) * 4;  /* d_upd */
    p = (p + 7u) & ~(uintptr_t)7;
    off[7] = p; p += (size_t)nt * ch * 4;      /* rb       */
    p = (p + 7u) & ~(uintptr_t)7;
    off[8] = p; p += 3u * ch * sizeof(unsigned); /* line positions */
    p = (p + 7u) & ~(uintptr_t)7;
    off[9] = p; p += (size_t)nt * ch * 8 * 2;  /* B, state */
    return (size_t)p;
}

size_t afc_memsize(unsigned channels, unsigned fr, unsigned ntaps,
                   int d_fwd, int d_rt, int d_upd)
{
    size_t off[10];
    if (channels == 0 || fr == 0 || ntaps == 0) return 0;
    if (d_fwd < 0 || d_rt < 0 || d_upd < 0) return 0;
    return afc_layout(channels, fr, ntaps, d_fwd, d_rt, d_upd, off);
}

int afc_init(void *mem, size_t bytes, afc_t **a,
             unsigned channels, unsigned fr, unsigned ntaps,
             float stepsize, float min_const, unsigned blocks_no_update,
             int delay_forward_path, int delay_roundtrip, int delay_update,
             int use_lpc_decorr)
{
    struct afc *s;
    uintptr_t base;
    unsigned ch, i;

    if (!mem || !a) return MHAPORT_EINVAL;
    if (delay_forward_path < 0 || delay_roundtrip < 0 || delay_update < 0)
        return MHAPORT_EINVAL;
    if (bytes < afc_memsize(channels, fr, ntaps, delay_forward_path,
                            delay_roundtrip, delay_update))
        return MHAPORT_ENOMEM;

    memset(mem, 0, bytes);
    base = (uintptr_t)mem;
    s = (struct afc *)base;
    {
        size_t off[10];
        (void)afc_layout(channels, fr, ntaps, delay_forward_path,
                         delay_roundtrip, delay_update, off);
        s->err =      (float *)(base + off[0]);
        s->fwd =      (float *)(base + off[1]);
        s->white_ls = (float *)(base + off[2]);
        s->fb_est =   (float *)(base + off[3]);
        s->d_fwd =    (float *)(base + off[4]);
        s->d_rt =     (float *)(base + off[5]);
        s->d_upd =    (float *)(base + off[6]);
        s->rb =       (float *)(base + off[7]);
        s->pos_fwd =  (unsigned *)(base + off[8]);
        s->pos_rt =   s->pos_fwd + channels;
        s->pos_upd =  s->pos_rt + channels;
        s->B =        (double*)(base + off[9]);
        s->fstate =   (double*)(base + off[9] + (size_t)ntaps * channels * 8);
    }
    s->channels = channels;
    s->fr = fr;
    s->ntaps = ntaps;
    s->stepsize = stepsize;
    s->min_const = min_const;
    s->n_no_update = blocks_no_update;
    s->no_update_count = 0;
    s->use_lpc_decorr = use_lpc_decorr;
    /* reference zeroes B[0] explicitly after filter_t identity init
     * (adaptive_feedback_canceller.cpp:82): B starts as all zeros */
    (void)base;
    (void)ch;

    s->rb_read = 0;
    s->rb_contained = ntaps;    /* prefilled with ntaps zero frames */

    /* remember line lengths for reset (uniform per-channel delays in port) */
    s->l_fwd = (unsigned)(delay_forward_path + 1);
    s->l_rt = (unsigned)(delay_roundtrip + 1);
    s->l_upd = (unsigned)(delay_update + 1);
    (void)i;
    *a = s;
    return MHAPORT_OK;
}

void afc_reset(afc_t *s)
{
    size_t n = (size_t)s->fr * s->channels;
    memset(s->err, 0, n * sizeof(float));
    memset(s->fwd, 0, n * sizeof(float));
    memset(s->white_ls, 0, n * sizeof(float));
    memset(s->fb_est, 0, n * sizeof(float));
    memset(s->fstate, 0, (size_t)s->ntaps * s->channels * sizeof(double));
    memset(s->B, 0, (size_t)s->ntaps * s->channels * sizeof(double));
    memset(s->d_fwd, 0, (size_t)s->l_fwd * s->channels * sizeof(float));
    memset(s->d_rt, 0, (size_t)s->l_rt * s->channels * sizeof(float));
    memset(s->d_upd, 0, (size_t)s->l_upd * s->channels * sizeof(float));
    memset(s->pos_fwd, 0, (size_t)s->channels * sizeof(unsigned));
    memset(s->pos_rt, 0, (size_t)s->channels * sizeof(unsigned));
    memset(s->pos_upd, 0, (size_t)s->channels * sizeof(unsigned));
    memset(s->rb, 0, (size_t)s->ntaps * s->channels * sizeof(float));
    s->rb_read = 0;
    s->rb_contained = s->ntaps;
    s->no_update_count = 0;
}

/* MHASignal::delay_t::process: in-place per-channel delay of one block.
 * pos[] persists across calls, exactly like the reference member state. */
static void delay_inplace(float *line, unsigned *pos, unsigned delay,
                          unsigned channels, float *buf, unsigned frames)
{
    unsigned ch, k;
    if (delay == 0) return;
    for (ch = 0; ch < channels; ch++) {
        for (k = 0; k < frames; k++) {
            float tmp = line[ch * delay + pos[ch]];
            line[ch * delay + pos[ch]] = buf[ch + channels * k];
            buf[ch + channels * k] = tmp;
            pos[ch]++;
            if (pos[ch] >= delay) pos[ch] = 0;
        }
    }
}

void afc_forward(afc_t *s, const float *mic, float *forward_out)
{
    unsigned k, n = s->fr * s->channels;
    /* ERRsig.copy(MICsig); ERRsig -= FBsig_estim;  (float, no friendly) */
    for (k = 0; k < n; k++)
        s->err[k] = mic[k] - s->fb_est[k];
    /* forward_sig.copy(ERRsig); delay_forward_path.process(&forward_sig); */
    memcpy(s->fwd, s->err, n * sizeof(float));
    delay_inplace(s->d_fwd, s->pos_fwd, s->l_fwd - 1u, s->channels, s->fwd, s->fr);
    if (forward_out != s->fwd)
        memcpy(forward_out, s->fwd, n * sizeof(float));
}

/* ringbuffer_t::value (oldest = index 0) */
static float rb_value(const struct afc *s, unsigned frame, unsigned ch)
{
    unsigned idx = s->rb_read + frame;
    if (idx >= s->ntaps) idx -= s->ntaps;
    return s->rb[idx * s->channels + ch];
}

void afc_backward(afc_t *s, const float *ls_in, float *out)
{
    unsigned kf, ch, tap;
    unsigned C = s->channels, nt = s->ntaps;
    float *ls = s->white_ls;

    /* LSsig_output.copy(*LSsig) */
    memcpy(out, ls_in, (size_t)s->fr * C * sizeof(float));
    /* white path: identity FIR in both modes == copy of LS, then
     * delay_update in place; use_lpc_decorr only zeroes white_ERRsig
     * (handled in the update below) */
    memcpy(ls, ls_in, (size_t)s->fr * C * sizeof(float));
    delay_inplace(s->d_upd, s->pos_upd, s->l_upd - 1u, C, ls, s->fr);

    /* NLMS tap update */
    for (kf = 0; kf < s->fr; kf++) {
        for (ch = 0; ch < C; ch++) {
            float power = 0.0f;
            float werr = s->use_lpc_decorr ? 0.0f : s->err[ch + C * kf];
            float estim;
            for (tap = 0; tap < nt; tap++) {
                float v = rb_value(s, tap, ch);
                power = (float)((double)power + (double)v * (double)v);
            }
            estim = s->stepsize * werr / (power + s->min_const);
            if (s->no_update_count >= s->n_no_update) {
                double *Bch = &s->B[(size_t)ch * nt];
                for (tap = 0; tap < nt; tap++) {
                    float v = rb_value(s, nt - 1u - tap, ch);
                    /* C++ contraction: product stays exact in double */
                    double b = Bch[tap] + (double)estim * (double)v;
                    if (b > 1.0e20) b = 1.0e20;
                    if (b < -1.0e20) b = -1.0e20;
                    Bch[tap] = b;
                }
            }
        }
        /* rb.discard(1); rb.write(white_LSsig frame kf) */
        s->rb_read++;
        if (s->rb_read >= nt) s->rb_read = 0;
        {
            unsigned wpos = s->rb_read + s->rb_contained - 1u;
            if (wpos >= nt) wpos -= nt;
            for (ch = 0; ch < C; ch++)
                s->rb[wpos * C + ch] = ls[ch + C * kf];
        }
    }

    /* delay_roundtrip.process(LSsig) in place */
    {
        /* the reference mutates the plugin output buffer; the port API gets a
         * const input, so mutate our own copy (values identical) */
        float *rt = ls;   /* ls currently holds the delayed white copy */
        memcpy(rt, ls_in, (size_t)s->fr * C * sizeof(float));
        delay_inplace(s->d_rt, s->pos_rt, s->l_rt - 1u, C, rt, s->fr);
        /* FBsig_estim = FIR_B per channel */
        for (ch = 0; ch < C; ch++) {
            double *st = &s->fstate[(size_t)ch * nt];
            double *Bc = &s->B[(size_t)ch * nt];
            for (kf = 0; kf < s->fr; kf++) {
                unsigned n;
                float y = 0.0f;
                for (n = nt - 1u; n > 0; n--)
                    st[n] = st[n - 1u];
                st[0] = rt[ch + C * kf];
                for (n = 0; n < nt; n++)
                    y = (float)((double)y + st[n] * Bc[n]);
                s->fb_est[ch + C * kf] = mhaport_friendly(y);
            }
        }
    }

    if (s->no_update_count < s->n_no_update)
        s->no_update_count++;
}

const double *afc_taps(const afc_t *a) { return a->B; }
