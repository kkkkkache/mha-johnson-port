/* iir_port.c - see iir_port.h */
#include "iir_port.h"
#include "../common/mhaport.h"
#include <string.h>

struct iir {
    unsigned channels;
    unsigned len_A;
    unsigned len_B;
    unsigned len;      /* max(len_A, len_B) delay slots */
    double  *A;
    double  *B;
    double  *state;    /* len * channels, interleaved by channel */
};

size_t iir_memsize(unsigned channels, unsigned len_A, unsigned len_B)
{
    unsigned len = (len_A > len_B) ? len_A : len_B;
    return sizeof(struct iir)
         + (size_t)(len_A + len_B) * sizeof(double)
         + (size_t)len * channels * sizeof(double)
         + 32;
}

int iir_init_inplace(void *mem, size_t bytes, iir_t **s,
                     unsigned channels, unsigned len_A, unsigned len_B)
{
    unsigned len;
    if (!mem || !s || channels == 0 || len_A == 0 || len_B == 0)
        return MHAPORT_EINVAL;
    if (bytes < iir_memsize(channels, len_A, len_B))
        return MHAPORT_ENOMEM;
    len = (len_A > len_B) ? len_A : len_B;
    memset(mem, 0, iir_memsize(channels, len_A, len_B));
    {
        uintptr_t base = (uintptr_t)mem;
        struct iir *inst = (struct iir *)base;
        base += (sizeof(struct iir) + 7u) & ~(uintptr_t)7;
        inst->channels = channels;
        inst->len_A = len_A;
        inst->len_B = len_B;
        inst->len = len;
        inst->A = (double *)base; base += (size_t)len_A * sizeof(double);
        inst->B = (double *)base; base += (size_t)len_B * sizeof(double);
        base = (base + 7u) & ~(uintptr_t)7;
        inst->state = (double *)base;
        /* identity filter, like filter_t ctor (A[0]=B[0]=1, rest 0) */
        inst->A[0] = 1.0;
        inst->B[0] = 1.0;
        *s = inst;
    }
    return MHAPORT_OK;
}

void iir_reset_state(iir_t *s)
{
    if (!s) return;
    memset(s->state, 0, (size_t)s->len * s->channels * sizeof(double));
}

int iir_set_coeffs(iir_t *s, const float *cf_A, unsigned nA,
                   const float *cf_B, unsigned nB)
{
    unsigned k;
    float A0 = 1.0f;
    if (!s || !cf_A || !cf_B)
        return MHAPORT_EINVAL;
    if (nA != s->len_A || nB != s->len_B)
        return MHAPORT_EINVAL;

    /* iir_filter_state_t ctor: normalise by A[0] in float, store to double */
    if (nA) {
        A0 = cf_A[0];
        s->A[0] = 1.0;
    }
    for (k = 1; k < nA; k++)
        s->A[k] = (double)(cf_A[k] / A0);
    for (k = 0; k < nB; k++)
        s->B[k] = (double)(cf_B[k] / A0);

    /* a new config in openMHA allocates a fresh filter_t: zeroed delay lines */
    iir_reset_state(s);
    return MHAPORT_OK;
}

void iir_process(iir_t *s, float *buf, unsigned frames)
{
    unsigned ch, fr, n, idx;
    unsigned channels = s->channels;
    unsigned len = s->len, len_A = s->len_A, len_B = s->len_B;
    double *A = s->A, *B = s->B, *state = s->state;

    for (fr = 0; fr < frames; fr++) {
        for (ch = 0; ch < channels; ch++) {
            idx = ch + channels * fr;          /* interleaved layout */
            /* shift delay line for this channel */
            for (n = len - 1; n > 0; n--)
                state[channels * n + ch] = state[channels * (n - 1) + ch];
            /* new input sample */
            state[ch] = (double)buf[idx];
            /* recursive part */
            for (n = 1; n < len_A; n++)
                state[ch] -= state[channels * n + ch] * A[n];
            state[ch] = mhaport_friendly_d(state[ch]);
            /* non-recursive part: float running sum (dest[] is float) */
            {
                float y = 0.0f;
                for (n = 0; n < len_B; n++)
                    y = (float)((double)y + state[channels * n + ch] * B[n]);
                y = (float)((double)y / A[0]);
                buf[idx] = mhaport_friendly(y);
            }
        }
    }
}
