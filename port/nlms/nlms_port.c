/* nlms_port.c - see nlms_port.h */
#include "nlms_port.h"
#include "../common/mhaport.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define NLMS_LIMIT 1.0e20f

static inline float nlms_limit(float x)
{
    if (x >  NLMS_LIMIT) return  NLMS_LIMIT;
    if (x < -NLMS_LIMIT) return -NLMS_LIMIT;
    return x;
}

struct nlms {
    unsigned channels;
    unsigned ntaps;
    unsigned frames_cap;      /* max_block */
    /* parameters */
    float rho, c, lambda_smooth;
    unsigned norm_type, estim_type;
    int n_no_update, no_iter;
    /* delay line / filter state: ntaps * channels each (history part:
     * U/Uflt carry ntaps*channels valid taps; NORM_SUM may read up to
     * (ntaps + frames)*channels due to the upstream overread, hence the
     * extra frames*channels zeroed slack) */
    float *F, *U, *Uflt, *Pu, *P_Sum;
    /* per-sample working values: frames_cap * channels each */
    float *fu, *fuflt, *fu_prev, *y_prev;
};

size_t nlms_memsize(unsigned channels, unsigned ntaps, unsigned max_block)
{
    size_t hist = (size_t)(ntaps + max_block) * channels;
    return sizeof(nlms_t)
         + hist * 3u * sizeof(float)              /* F, U, Uflt */
         + (size_t)ntaps * channels * sizeof(float) /* Pu */
         + (size_t)channels * sizeof(float)         /* P_Sum */
         + 4u * (size_t)max_block * channels * sizeof(float) /* fu/fuflt/fu_prev/y_prev */
         + 64;
}

int nlms_init_inplace(void *mem, size_t bytes, nlms_t **s,
                      unsigned channels, unsigned ntaps, unsigned max_block)
{
    if (!mem || !s || channels == 0 || ntaps == 0 || max_block == 0)
        return MHAPORT_EINVAL;
    if (bytes < nlms_memsize(channels, ntaps, max_block))
        return MHAPORT_ENOMEM;
    memset(mem, 0, nlms_memsize(channels, ntaps, max_block));
    {
        uintptr_t base = (uintptr_t)mem;
        nlms_t *inst = (nlms_t *)base;
        size_t hist = (size_t)(ntaps + max_block) * channels;
        base += (sizeof(nlms_t) + 7u) & ~(size_t)7;
        inst->channels = channels;
        inst->ntaps = ntaps;
        inst->frames_cap = max_block;
        inst->F    = (float *)base; base += hist * sizeof(float) + 7u & ~(size_t)7;
        inst->U    = (float *)base; base += hist * sizeof(float) + 7u & ~(size_t)7;
        inst->Uflt = (float *)base; base += hist * sizeof(float) + 7u & ~(size_t)7;
        inst->Pu   = (float *)base; base += (size_t)ntaps * channels * sizeof(float) + 7u & ~(size_t)7;
        inst->P_Sum = (float *)base; base += channels * sizeof(float) + 7u & ~(size_t)7;
        inst->fu       = (float *)base; base += (size_t)max_block * channels * sizeof(float) + 7u & ~(size_t)7;
        inst->fuflt    = (float *)base; base += (size_t)max_block * channels * sizeof(float) + 7u & ~(size_t)7;
        inst->fu_prev  = (float *)base; base += (size_t)max_block * channels * sizeof(float) + 7u & ~(size_t)7;
        inst->y_prev   = (float *)base; base += (size_t)max_block * channels * sizeof(float) + 7u & ~(size_t)7;
        /* defaults: rho=0.01 c=1e-5 lambda=0.9 norm=default(1) estim=prev(0) n_no_update=0 */
        inst->rho = 0.01f; inst->c = 1e-5f; inst->lambda_smooth = 0.9f;
        inst->norm_type = NLMS_NORM_DEFAULT; inst->estim_type = NLMS_ESTIM_PREV;
        inst->n_no_update = 0; inst->no_iter = 0;
        *s = inst;
    }
    return MHAPORT_OK;
}

void nlms_set_params(nlms_t *s, const nlms_params_t *p)
{
    if (!s || !p) return;
    s->rho = p->rho;
    s->c = p->c;
    s->lambda_smooth = p->lambda_smooth;
    s->ntaps = p->ntaps ? p->ntaps : s->ntaps; /* ntaps change needs re-init */
    s->norm_type = p->norm_type;
    s->estim_type = p->estim_type;
    s->n_no_update = p->n_no_update;
}

void nlms_process(nlms_t *s, const float *u, const float *d,
                  const float *e, const float *uflt,
                  float *out, unsigned frames)
{
    unsigned ch, kf, kh, idx, fidx;
    float err, u_input, d_desired;
    unsigned ntaps = s->ntaps, channels = s->channels;

    if (s->no_iter < s->n_no_update)
        s->no_iter++;

    for (ch = 0; ch < channels; ch++) {
        for (kf = 0; kf < frames; kf++) {
            idx = ch + channels * kf;
            u_input = u[idx];
            d_desired = d[idx];

            s->fu[idx] = 0.0f;
            s->fuflt[idx] = 0.0f;

            if (e == NULL)
                err = s->rho * (s->y_prev[ch] - s->fu_prev[ch]);
            else
                err = s->rho * e[idx];

            float uread_nlms = 0.0f, uread_nlms2 = 0.0f;
            switch (s->estim_type) {

            case NLMS_ESTIM_PREV:
                switch (s->norm_type) {
                case NLMS_NORM_DEFAULT:
                    err /= (s->Pu[ch] + s->c);
                    break;
                case NLMS_NORM_SUM: {
                    uread_nlms = s->U[ch + channels * kf];
                    s->P_Sum[ch] = s->lambda_smooth * s->P_Sum[ch]
                                 + (1.0f - s->lambda_smooth) *
                                   (err * err + uread_nlms * uread_nlms);
                    err /= (s->P_Sum[ch] * ntaps + s->c);
                    break;
                }
                default: /* NORM_NONE */
                    break;
                }

                s->y_prev[ch] = d_desired;
                s->Pu[ch] = 0.0f;

                for (kh = ntaps - 1; kh > 0; kh--) {
                    fidx = ch + channels * kh;
                    if (s->no_iter >= s->n_no_update) {
                        s->F[fidx] += err * s->U[fidx];
                        s->F[fidx] = nlms_limit(s->F[fidx]);
                    }
                    s->U[fidx] = s->U[fidx - channels];
                    s->Uflt[fidx] = s->Uflt[fidx - channels];
                    s->Pu[ch] += s->U[fidx] * s->U[fidx];
                    s->fu[idx] += s->F[fidx] * s->U[fidx];
                    s->fuflt[idx] += s->F[fidx] * s->Uflt[fidx];
                }

                s->F[ch] += err * s->U[ch];
                s->U[ch] = u_input;
                s->Uflt[ch] = uflt ? uflt[idx] : 0.0f;
                break;

            case NLMS_ESTIM_CUR:
                fidx = ch + channels * (ntaps - 1);
                s->Pu[ch] -= s->U[fidx] * s->U[fidx];
                s->Pu[ch] += u_input * u_input;

                switch (s->norm_type) {
                case NLMS_NORM_DEFAULT:
                    err /= (s->Pu[ch] + s->c);
                    break;
                case NLMS_NORM_SUM: {
                    uread_nlms2 = s->U[ch + channels * kf];
                    s->P_Sum[ch] = s->lambda_smooth * s->P_Sum[ch]
                                 + (1.0f - s->lambda_smooth) *
                                   (err * err + uread_nlms2 * uread_nlms2);
                    err /= (s->P_Sum[ch] * ntaps + s->c);
                    break;
                }
                default:
                    break;
                }

                for (kh = ntaps - 1; kh > 0; kh--) {
                    fidx = ch + channels * kh;
                    s->U[fidx] = s->U[fidx - channels];
                    s->Uflt[fidx] = s->Uflt[fidx - channels];
                    if (s->no_iter >= s->n_no_update) {
                        s->F[fidx] += err * s->U[fidx];
                        s->F[fidx] = nlms_limit(s->F[fidx]);
                    }
                    s->fu[idx] += s->F[fidx] * s->U[fidx];
                    s->fuflt[idx] += s->F[fidx] * s->Uflt[fidx];
                }

                s->U[ch] = u_input;
                s->Uflt[ch] = uflt ? uflt[idx] : 0.0f;

                if (s->no_iter >= s->n_no_update)
                    s->F[ch] += err * s->U[ch];
                break;
            }

            /* apply filter to zero delay */
            s->fu[idx] += s->F[ch] * s->U[ch];
            s->fuflt[idx] += s->F[ch] * s->Uflt[ch];
            s->fu_prev[ch] = s->fu[idx];
#ifdef NLMS_DEBUG_TRACE
    if (ch == 0 && kf < 6)
        fprintf(stderr, "PORT kf=%u err=%+.6g Pu=%+.6g F0=%+.6g U0=%+.6g U1=%+.6g y_prev=%+.4g fu_prev=%+.4g fu=%+.4g\n",
                kf, err, s->Pu[ch], s->F[ch], s->U[ch],
                s->U[ch + s->channels], s->y_prev[ch], s->fu_prev[ch], s->fu[idx]);
#endif
        }
    }

    /* copy fuflt -> out (original returns the fuflt buffer) */
    if (out != uflt)
        memcpy(out, s->fuflt, (size_t)frames * channels * sizeof(float));
    (void)d;
}
