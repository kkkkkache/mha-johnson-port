/* gtfb_port.c - see gtfb_port.h */
#include "gtfb_port.h"
#include "../common/mhaport.h"
#include <string.h>

struct gtfb {
    unsigned channels, bands, order;
    unsigned max_frames;
    unsigned out_channels;

    float *coeff_re, *coeff_im;   /* bands          */
    float *norm_re,  *norm_im;    /* bands          */
    float *state_re, *state_im;   /* channels*bands*order */
};

size_t gtfb_memsize(unsigned channels, unsigned bands, unsigned order,
                    unsigned max_frames)
{
    (void)max_frames;
    return sizeof(struct gtfb)
         + (size_t)bands * 4u * sizeof(float)                       /* coeff/norm */
         + (size_t)channels * bands * order * 2u * sizeof(float)    /* state      */
         + 64;
}

int gtfb_init(void *mem, size_t bytes, gtfb_t **g,
              unsigned channels, unsigned bands, unsigned order,
              unsigned max_frames,
              const float *coeff_re, const float *coeff_im,
              const float *norm_re, const float *norm_im)
{
    struct gtfb *inst;
    uintptr_t base;

    if (!mem || !g || !coeff_re || !coeff_im || !norm_re || !norm_im)
        return MHAPORT_EINVAL;
    if (channels == 0 || bands == 0 || order == 0)
        return MHAPORT_EINVAL;
    if (bytes < gtfb_memsize(channels, bands, order, max_frames))
        return MHAPORT_ENOMEM;

    memset(mem, 0, gtfb_memsize(channels, bands, order, max_frames));
    base = (uintptr_t)mem;
    inst = (struct gtfb *)base;
    base += (sizeof(struct gtfb) + 7u) & ~(uintptr_t)7;
    inst->channels = channels;
    inst->bands = bands;
    inst->order = order;
    inst->max_frames = max_frames;
    inst->out_channels = channels * bands * 2u;
#define CARVE(dst, count)                          \
    do {                                           \
        base = (base + 7u) & ~(uintptr_t)7;         \
        inst->dst = (float *)base;                 \
        base += (size_t)(count) * sizeof(float);   \
    } while (0)
    CARVE(coeff_re, bands);
    CARVE(coeff_im, bands);
    CARVE(norm_re, bands);
    CARVE(norm_im, bands);
    CARVE(state_re, (size_t)channels * bands * order);
    CARVE(state_im, (size_t)channels * bands * order);
#undef CARVE

    memcpy(inst->coeff_re, coeff_re, bands * sizeof(float));
    memcpy(inst->coeff_im, coeff_im, bands * sizeof(float));
    memcpy(inst->norm_re, norm_re, bands * sizeof(float));
    memcpy(inst->norm_im, norm_im, bands * sizeof(float));

    *g = inst;
    return MHAPORT_OK;
}

void gtfb_reset(gtfb_t *g)
{
    size_t n;
    if (!g) return;
    n = (size_t)g->channels * g->bands * g->order;
    memset(g->state_re, 0, n * sizeof(float));
    memset(g->state_im, 0, n * sizeof(float));
}

void gtfb_process(gtfb_t *g, const float *in, float *out, unsigned frames)
{
    unsigned fr, ch, band, k;
    unsigned B = g->bands, O = g->order, C = g->channels;
    unsigned OC = g->out_channels;

    for (fr = 0; fr < frames; fr++) {
        for (ch = 0; ch < C; ch++) {
            float x = in[ch + C * fr];
            for (band = 0; band < B; band++) {
                /* filter_real(): the cascade input is norm_phase*x */
                float in_re = g->norm_re[band] * x - g->norm_im[band] * 0.0f;
                float in_im = g->norm_re[band] * 0.0f + g->norm_im[band] * x;
                float cr = g->coeff_re[band], ci = g->coeff_im[band];
                const size_t base = ((size_t)ch * B + band) * O;
                for (k = 0; k < O; k++) {
                    /* state *= coeff; state += input */
                    float sr = g->state_re[base + k];
                    float si = g->state_im[base + k];
                    float nr = sr * cr - si * ci;
                    float ni = sr * ci + si * cr;
                    nr += in_re;
                    ni += in_im;
                    g->state_re[base + k] = nr;
                    g->state_im[base + k] = ni;
                    /* the next stage's input is this stage's output */
                    in_re = nr;
                    in_im = ni;
                }
                {
                    unsigned oc = ((ch * B) + band) * 2u;
                    out[oc + 0 + OC * fr] = mhaport_friendly(in_re);
                    out[oc + 1 + OC * fr] = mhaport_friendly(in_im);
                }
            }
        }
    }
}
