/* mband_port.c - see mband_port.h */
#include "mband_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

void mband_levels(const fftfb_t *fb, const float *re, const float *im,
                  unsigned channels, float *levels)
{
    unsigned nbands = fftfb_nbands(fb);
    unsigned n = nbands * channels, k;

    /* plugin_signals_t::update_levels: sqrt of the band power */
    fftfb_fbpower(fb, re, im, channels, levels);
    for (k = 0; k < n; k++)
        levels[k] = sqrtf(levels[k]);
}

void mband_gains_from_levels(const float *levels, const float *comp_out,
                             unsigned nbands, unsigned channels, float *gains)
{
    unsigned n = nbands * channels, k;
    for (k = 0; k < n; k++) {
        float lvl = levels[k];
        if (lvl < 1e-20f) lvl = 1e-20f;
        gains[k] = comp_out[k] / lvl;
    }
}

/* ---- DynComp::interp1 (gaintable.cpp:123) ----------------------------- */
static float mylogf(float x)
{
    return logf((x > 1e-5f) ? x : 1e-5f);
}

static float interp1(const float *vx_log, const float *vy, unsigned n, float x)
{
    unsigned i;
    if (n == 0) return 0.0f;
    if (n == 1) return vy[0];
    i = 0;
    while (i < n && vx_log[i] < x) i++;
    if (i == n) i = n - 1;
    {
        unsigned in = (i == 0) ? (i + 1) : (i - 1);
        return vy[in] + (vy[i] - vy[in]) * (x - vx_log[in])
                       / (vx_log[i] - vx_log[in]);
    }
}

size_t mband_burn_memsize(unsigned nbands, unsigned channels)
{
    return sizeof(mband_burn_t)
         + (size_t)nbands * 4u * sizeof(float)
         + (size_t)channels * nbands * sizeof(float)
         + (size_t)nbands * sizeof(float)   /* log f scratch, reused via cf_hz */
         + 64;
}

int mband_burn_init(void *mem, size_t bytes, mband_burn_t **b,
                    const float *cf_hz, unsigned nbands, unsigned channels,
                    const float *f_hz, const float *drain, const float *conflux,
                    const float *maxgain, const float *mpo, unsigned nf,
                    float taugain, float sample_rate, int bypass)
{
    mband_burn_t *inst;
    uintptr_t base;
    unsigned k;

    if (!mem || !b || !cf_hz || !f_hz || !drain || !conflux || !maxgain ||
        !mpo || nf == 0 || nbands == 0 || channels == 0)
        return MHAPORT_EINVAL;
    if (bytes < mband_burn_memsize(nbands, channels))
        return MHAPORT_ENOMEM;

    memset(mem, 0, mband_burn_memsize(nbands, channels));
    base = (uintptr_t)mem;
    inst = (mband_burn_t *)base;
    base += (sizeof(mband_burn_t) + 7u) & ~(uintptr_t)7;
    inst->nbands = nbands;
    inst->channels = channels;
    inst->bypass = bypass;
#define CARVE(dst, count)                                 \
    do {                                                  \
        base = (base + 7u) & ~(uintptr_t)7;                \
        inst->dst = (float *)base;                         \
        base += (size_t)(count) * sizeof(float);           \
    } while (0)
    CARVE(drain_inv, nbands);
    CARVE(conflux, nbands);
    CARVE(maxgain, nbands);
    CARVE(mpo_inv, nbands);
    CARVE(lp_state, (size_t)channels * nbands);
    CARVE(flog, nf);
#undef CARVE

    for (k = 0; k < nf; k++)
        inst->flog[k] = mylogf(f_hz[k]);
    for (k = 0; k < nbands; k++) {
        float cfl = mylogf(cf_hz[k]);
        inst->drain_inv[k] = (float)pow(10.0, -0.05 * (double)interp1(inst->flog, drain, nf, cfl));
        inst->conflux[k]   = (float)pow(10.0,  0.05 * (double)interp1(inst->flog, conflux, nf, cfl));
        inst->maxgain[k]   = (float)pow(10.0,  0.05 * (double)interp1(inst->flog, maxgain, nf, cfl));
        inst->mpo_inv[k]   = (float)pow(10.0, -0.05 * (double)interp1(inst->flog, mpo, nf, cfl)) / 2e-5f;
    }
    mhaport_o1_lp_coeffs(taugain, sample_rate, &inst->lp_c1, &inst->lp_c2);
    /* o1flt_lowpass_t(tau, srate): default start value 0 */
    /* Seed the gain smoothing to unity instead of zero.  The reference starts
     * at 0 so its very first block is silent and the gain then ramps up over
     * taugain (measured: block 0 = -175 dB, block 1 = -24 dB, unity after
     * ~0.2 s).  That is a fade-in on every session start; seeding to the
     * neutral value removes it without changing steady-state behaviour. */
    {
        unsigned k;
        for (k = 0; k < (size_t)channels * nbands; k++)
            inst->lp_state[k] = 1.0f;
    }

    *b = inst;
    return MHAPORT_OK;
}

void mband_burn(mband_burn_t *b, float *gains, const float *levels,
                unsigned band, unsigned channel)
{
    unsigned idx, lp_idx;
    float Gin, Lin, vent, limited, mpo_gain, mod;

    if (!b || b->bypass) return;
    idx = band + b->nbands * channel;
    lp_idx = channel * b->nbands + band;   /* lp[channel](band, ...) */
    Gin = gains[idx];
    Lin = levels[idx];

    vent = Gin * b->drain_inv[band] - b->conflux[band];
    limited = (vent > 0.0f) ? vent : 0.0f;
    if (b->maxgain[band] < limited) limited = b->maxgain[band];

    {
        float denom = Gin * Lin * b->mpo_inv[band];
        if (denom < 1.0f) denom = 1.0f;
        mpo_gain = limited / denom;
    }
    {
        float target = mpo_gain / ((Gin > 1e-20f) ? Gin : 1e-20f);
        b->lp_state[lp_idx] = b->lp_c1 * b->lp_state[lp_idx] + b->lp_c2 * target;
        b->lp_state[lp_idx] = mhaport_friendly(b->lp_state[lp_idx]);
        mod = b->lp_state[lp_idx];
    }
    gains[idx] *= mod;
}

void mband_burn_seed(mband_burn_t *b, float value)
{
    unsigned k;
    if (!b || !b->lp_state) return;
    for (k = 0; k < (size_t)b->channels * b->nbands; k++)
        b->lp_state[k] = value;
}

void mband_apply(const fftfb_t *fb, const float *re, const float *im,
                 unsigned channels, const float *gains,
                 float *out_re, float *out_im)
{
    fftfb_apply_gains(fb, re, im, channels, gains, out_re, out_im);
}
