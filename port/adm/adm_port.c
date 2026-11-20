/* adm_port.c - see adm_port.h */
#include "adm_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>

#define ADM_C 340.0
#define ADM_DELAY_FREQ 2000.0
#define ADM_START_BETA 0.5f

/* ---- subsample delay (ADM::Delay) ------------------------------------- */
typedef struct {
    unsigned full;
    float coeff, norm;
    float *state;      /* full+1 */
    unsigned now_in;
} adelay_t;

static double delay_coeff(double samples, double f_design, double fs)
{
    double omega = 2.0 * M_PI * f_design / fs;
    return 1.0 / (sin(omega) / tan(samples * omega) + cos(omega));
}

static void adelay_init(adelay_t *d, float samples, float fs, float *state)
{
    d->full = (unsigned)samples;                    /* truncation, like C++ */
    d->coeff = (float)delay_coeff(samples - d->full, ADM_DELAY_FREQ, (double)fs);
    d->norm = 1.0f - d->coeff;
    d->now_in = 0;
    d->state = state;
    memset(d->state, 0, (d->full + 1u) * sizeof(float));
}

static inline float adelay_process(adelay_t *d, float in)
{
    unsigned m1 = d->full + 1u;
    unsigned now_out = (d->now_in + 1u) % m1;
    unsigned prev_index = (d->now_in + m1 - 1u) % m1;
    float prev_value = d->state[prev_index];
    d->state[d->now_in] = mhaport_friendly(prev_value * d->coeff
                                           + d->norm * in);
    d->now_in = (d->now_in + 1u) % m1;
    return d->state[now_out];
}

/* ---- linear-phase FIR (ADM::Linearphase_FIR) -------------------------- */
typedef struct {
    unsigned order;
    float *alphas;     /* order/2 + 1 */
    float *output;     /* order + 1  */
    unsigned now;
} lpfir_t;

static void lpfir_init(lpfir_t *f, unsigned order, const float *alphas,
                       float **cur)
{
    f->order = order;
    f->now = 0;
    *cur = (float *)(((uintptr_t)*cur + 7u) & ~(uintptr_t)7);
    f->alphas = *cur;
    *cur += order / 2u + 1u;
    f->output = *cur;
    *cur += order + 1u;
    memcpy(f->alphas, alphas, (order / 2u + 1u) * sizeof(float));
    memset(f->output, 0, (order + 1u) * sizeof(float));
}

static inline float lpfir_process(lpfir_t *f, float in)
{
    unsigned i1, i2, fi;
    float addend, out_sample;
    if (f->order == 0u) return in;
    i1 = f->now;
    i2 = (f->now + f->order) % (f->order + 1u);
    for (fi = 0; fi < f->order / 2u; fi++) {
        addend = f->alphas[fi] * in;
        f->output[i1] += addend;
        f->output[i2] += addend;
        i1 = (i1 + 1u) % (f->order + 1u);
        i2 = (i2 + f->order) % (f->order + 1u);
    }
    addend = f->alphas[f->order / 2u] * in;
    f->output[i1] += addend;
    out_sample = f->output[f->now];
    f->output[f->now] = 0.0f;
    f->now = (f->now + 1u) % (f->order + 1u);
    return out_sample;
}

/* ---- ADM set ----------------------------------------------------------- */
typedef struct {
    adelay_t delay_front, delay_back;
    lpfir_t lp_bf, lp_res, decomb;
    float beta, mu_beta, powerfilter_coeff, powerfilter_norm, powerfilter_state;
} admcore_t;

struct adm_set {
    unsigned n_adm, lp_order, decomb_order;
    float fs;
    admcore_t *core;
};

size_t adm_memsize(unsigned n_adm, unsigned lp_order, unsigned decomb_order,
                   float fs, const float *dist)
{
    size_t need = sizeof(struct adm_set) + (size_t)n_adm * sizeof(admcore_t);
    for (unsigned i = 0; i < n_adm; i++) {
        unsigned d = (unsigned)(dist[i] / (float)ADM_C * fs);
        need += 2u * (d + 1u) * sizeof(float);
        need += 2u * ((lp_order / 2u + 1u) + (lp_order + 1u)) * sizeof(float)
              + ((decomb_order / 2u + 1u) + (decomb_order + 1u)) * sizeof(float)
              + 3u * 8u;
    }
    return need + 64u;
}

int adm_init(void *mem, size_t bytes, adm_set_t **a, unsigned n_adm,
             float fs, const float *dist,
             const float *lp_fir, unsigned lp_order,
             const float *decomb_fir, unsigned decomb_order,
             const float *tau_beta, const float *mu_beta)
{
    struct adm_set *s;
    float *cur;
    size_t need;

    if (!mem || !a || !dist || !lp_fir || !decomb_fir || !tau_beta || !mu_beta)
        return MHAPORT_EINVAL;
    if (n_adm == 0 || (lp_order % 2u) || (decomb_order % 2u))
        return MHAPORT_EINVAL;
    need = adm_memsize(n_adm, lp_order, decomb_order, fs, dist);
    if (bytes < need) return MHAPORT_ENOMEM;
    memset(mem, 0, need);
    s = (struct adm_set *)mem;
    s->n_adm = n_adm;
    s->lp_order = lp_order;
    s->decomb_order = decomb_order;
    s->fs = fs;
    s->core = (admcore_t *)(((uintptr_t)mem + sizeof(struct adm_set) + 7u)
                            & ~(uintptr_t)7);
    cur = (float *)(s->core + n_adm);
    for (unsigned i = 0; i < n_adm; i++) {
        admcore_t *c = &s->core[i];
        float samples = dist[i] / (float)ADM_C * fs;
        adelay_init(&c->delay_front, samples, fs, cur);
        cur += (unsigned)samples + 1u;
        adelay_init(&c->delay_back, samples, fs, cur);
        cur += (unsigned)samples + 1u;
        lpfir_init(&c->lp_bf, lp_order, lp_fir, &cur);
        lpfir_init(&c->lp_res, lp_order, lp_fir, &cur);
        lpfir_init(&c->decomb, decomb_order, decomb_fir, &cur);
        c->beta = ADM_START_BETA;
        c->mu_beta = mu_beta[i];
        c->powerfilter_coeff = (float)exp(-1.0 / (double)fs / tau_beta[i]);
        c->powerfilter_norm = 1.0f - c->powerfilter_coeff;
        c->powerfilter_state = mu_beta[i];   /* avoid division by zero */
    }
    *a = s;
    return MHAPORT_OK;
}

void adm_process(adm_set_t *s, const float *in, unsigned n_in_channels,
                 const unsigned *front_ch, const unsigned *rear_ch,
                 float *out, unsigned frames,
                 int bypass, float beta_ext, unsigned adaptation_ratio)
{
    for (unsigned oc = 0; oc < s->n_adm; oc++) {
        admcore_t *c = &s->core[oc];
        unsigned front_i = front_ch[oc], rear_i = rear_ch[oc];
        unsigned framecnt = 1;
        for (unsigned fr = 0; fr < frames; fr++) {
            int calc_beta = (int)framecnt >= (int)adaptation_ratio;
            framecnt = calc_beta ? 1u : framecnt + 1u;
            if (bypass == 1) { out[oc + s->n_adm * fr] = in[front_i + n_in_channels * fr]; continue; }
            if (bypass >= 2) { out[oc + s->n_adm * fr] = in[rear_i + n_in_channels * fr]; continue; }
            {
                float front = in[front_i + n_in_channels * fr];
                float back = in[rear_i + n_in_channels * fr];
                float delayed_front = adelay_process(&c->delay_front, front);
                float delayed_back = adelay_process(&c->delay_back, back);
                float front_facing = front - delayed_back;
                float back_facing = back - delayed_front;
                float comb = front_facing - c->beta * back_facing;

                if (beta_ext >= 0.0f) {
                    c->beta = beta_ext;
                } else if (calc_beta) {
                    float lp_bf = lpfir_process(&c->lp_bf, back_facing);
                    float lp_res = lpfir_process(&c->lp_res, comb);
                    c->powerfilter_state =
                        c->powerfilter_state * c->powerfilter_coeff
                        + c->powerfilter_norm * lp_bf * lp_bf;
                    {
                        float inc = c->mu_beta * lp_bf * lp_res
                                  / c->powerfilter_state;
                        if (!isnan(inc))
                            c->beta += inc;
                        if (c->beta < 0.0f) c->beta = -c->beta;
                        if (c->beta > 1.0f) c->beta = 1.0f;
                    }
                }
                out[oc + s->n_adm * fr] = lpfir_process(&c->decomb, comb);
#ifdef ADM_TRACE
                if (oc == 0) fprintf(stderr, "%u %.9g\n", fr, c->beta);
#endif
            }
        }
    }
}

const float *adm_beta(const adm_set_t *a) { return &a->core[0].beta; }
