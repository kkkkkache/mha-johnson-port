/* sine_port.c - see sine_port.h */
#include "sine_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

struct sinegen {
    double   phase_div_2pi;
    double   phase_inc;
    double   amplitude;       /* currently configured amplitude */
    double   amplitude_used;  /* amplitude at the end of the last block */
    int      mix;
    unsigned nsel;
    unsigned *sel;
};

size_t sinegen_memsize(unsigned nsel)
{
    return sizeof(struct sinegen) + (size_t)nsel * sizeof(unsigned) + 32;
}

int sinegen_init(void *mem, size_t bytes, sinegen_t **s,
                 double srate, float freq_hz, float lev_db, int mix,
                 const unsigned *sel_channels, unsigned nsel)
{
    struct sinegen *inst;
    uintptr_t base;

    if (!mem || !s || srate <= 0.0 || (!sel_channels && nsel))
        return MHAPORT_EINVAL;
    if (bytes < sinegen_memsize(nsel))
        return MHAPORT_ENOMEM;

    memset(mem, 0, sinegen_memsize(nsel));
    base = (uintptr_t)mem;
    inst = (struct sinegen *)base;
    base += (sizeof(struct sinegen) + 7u) & ~(uintptr_t)7;
    inst->sel = (unsigned *)base;
    inst->nsel = nsel;
    if (nsel)
        memcpy(inst->sel, sel_channels, nsel * sizeof(unsigned));

    inst->phase_div_2pi = 0.0;
    inst->amplitude_used = 0.0;   /* the plugin starts at 0 before the 1st block */
    sinegen_set(inst, srate, freq_hz, lev_db, mix);
    *s = inst;
    return MHAPORT_OK;
}

int sinegen_set(sinegen_t *s, double srate, float freq_hz, float lev_db,
                int mix)
{
    if (!s || srate <= 0.0)
        return MHAPORT_EINVAL;
    /* sine_cfg_t ctor: doubles for the increment, amplitude via pow and sqrt */
    s->phase_inc = (double)freq_hz / srate;
    s->amplitude = 2e-5 * pow(10.0, (double)lev_db / 20.0) * sqrt(2.0);
    s->mix = mix;
    return MHAPORT_OK;
}

void sinegen_process(sinegen_t *s, float *buf, unsigned frames,
                     unsigned channels)
{
    double old_amp = s->amplitude_used;
    unsigned frame, k;

    /* the plugin resets the phase when the frequency is zero */
    if (s->phase_inc == 0.0)
        s->phase_div_2pi = 0.0;

    for (frame = 0; frame < frames; frame++) {
        double a = old_amp + (s->amplitude - old_amp)
                            * (double)frame / (double)frames;
        float tone;

        s->phase_div_2pi += s->phase_inc;
        s->phase_div_2pi -= floor(s->phase_div_2pi);
        tone = (float)(a * sin(2.0 * M_PI * s->phase_div_2pi));

        for (k = 0; k < s->nsel; k++) {
            unsigned idx = s->sel[k] + channels * frame;
            buf[idx] = buf[idx] * (float)s->mix + tone;
        }
    }
    /* the amplitude used for the next block starts at the configured value */
    s->amplitude_used = s->amplitude;
}
