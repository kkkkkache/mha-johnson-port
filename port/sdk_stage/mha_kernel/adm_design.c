/* adm_design.c - coefficient design for adm_port, using the validated
 * firdesign spec2fir (MHAFilter::spec2fir semantics, hamming window on
 * [-1,1) with both ends included, design grid fftlen = (unsigned)fs). */
#include "adm_port.h"
#include "../firdesign/firdesign_port.h"
#include <math.h>
#include <string.h>

/* spectrum grid: fftlen = (unsigned)fs, one bin per Hz */
static void design_common(const float *mag, float fs, float *fir,
                          unsigned order, void *scratch, void *arena,
                          size_t arena_bytes)
{
    unsigned fftlen = (unsigned)fs;
    unsigned nbins = fftlen / 2u + 1u;
    float *sre = (float *)scratch;
    float *sim = sre + nbins;
    for (unsigned k = 0; k < nbins; k++) { sre[k] = mag[k]; sim[k] = 0.0f; }
    firdesign_spec2fir(sre, sim, fftlen, FIRDESIGN_WND_HAMMING, order,
                       scratch, arena, arena_bytes, fir);
}

void adm_design_lp(float fs, float *fir, unsigned order,
                   void *scratch, void *arena, size_t arena_bytes)
{
    unsigned fftlen = (unsigned)fs;
    unsigned nbins = fftlen / 2u + 1u;
    unsigned f_pass = 5000u, f_stop = 6000u, k;
    float *mag = (float *)((uintptr_t)scratch
                           + firdesign_scratch_memsize(fftlen));
    for (k = 0; k < f_pass && k < nbins; k++) mag[k] = 1.0f;
    for (; k < f_stop && k < nbins; k++)
        mag[k] = (float)pow(cos(0.5 * M_PI * (double)(k - f_pass)
                                / (double)(f_stop - f_pass)), 2.0);
    for (; k < nbins; k++) mag[k] = 0.0f;
    design_common(mag, fs, fir, order, scratch, arena, arena_bytes);
}

void adm_design_decomb(float fs, float dist_m, float *fir, unsigned order,
                       void *scratch, void *arena, size_t arena_bytes)
{
    unsigned fftlen = (unsigned)fs;
    unsigned nbins = fftlen / 2u + 1u;
    unsigned f_min = 200u < fs / 2u + 1u ? 200u : fs / 2u + 1u;
    unsigned f_max = (unsigned)(0.25 * 340.0 / dist_m);
    float amplitude = 1.9f;
    float *mag = (float *)((uintptr_t)scratch
                           + firdesign_scratch_memsize(fftlen));
    if (f_max > nbins) f_max = nbins;
    for (unsigned k = 0; k < nbins; k++) {
        double a = 1.0 - (double)k / f_min;
        double b = sin(0.5 * (double)k * M_PI / f_max) * amplitude;
        double c = k > f_max ? 1.0 : 0.0;
        double m = a > b ? a : b;
        m = m > c ? m : c;
        mag[k] = (float)(1.0 / m);
    }
    design_common(mag, fs, fir, order, scratch, arena, arena_bytes);
}

size_t adm_design_scratch_memsize(float fs)
{
    return firdesign_scratch_memsize((unsigned)fs)
         + ((unsigned)fs / 2u + 1u) * 2u * sizeof(float);
}

size_t adm_design_arena_memsize(float fs)
{
    return firdesign_arena_memsize((unsigned)fs);
}
