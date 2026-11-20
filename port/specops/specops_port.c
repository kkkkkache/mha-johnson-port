/* specops_port.c - see specops_port.h */
#include "specops_port.h"

void specops_equalize(float *re, float *im, unsigned nbins, unsigned channels,
                      const float *gains)
{
    unsigned ch, b;
    /* equalize: freqgains_t::process walks the spectrum buffer linearly and
     * multiplies by the matching gains entry */
    for (ch = 0; ch < channels; ch++) {
        for (b = 0; b < nbins; b++) {
            unsigned idx = ch * nbins + b;
            float g = gains[idx];
            re[idx] *= g;
            im[idx] *= g;
        }
    }
}

void specops_complex_scale(float *re, float *im, unsigned nbins,
                           unsigned channel, float scale_re, float scale_im)
{
    unsigned b;
    unsigned base = channel * nbins;
    /* spectral *= mha_complex_t : (a+bi)(c+di) */
    for (b = 0; b < nbins; b++) {
        float a = re[base + b];
        float c = im[base + b];
        re[base + b] = a * scale_re - c * scale_im;
        im[base + b] = a * scale_im + c * scale_re;
    }
}
