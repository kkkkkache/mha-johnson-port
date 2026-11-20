/* fftfb_port.h - FFT filterbank analysis (overlapping band filters), ported
 * from openMHA's MHAOvlFilter::fspacing_t / fftfb_t
 * (libmha/src/mha_fftfb.cpp) which back the "fftfilterbank" and "fftfbpow"
 * plugins and, through them, "dc" (multiband) and "multibandcompressor".
 *
 * What is reproduced:
 *   frequency scales      linear | bark(analytic) | log(=octave) | erb
 *   band layout           ftype = center | edge, with plateau
 *   band shape            rect | linear | hanning   (exp/gauss omitted)
 *   weights               w(bin,band) = shape(filtershapefun(f, band, plateau))
 *                         with f = scale(bin*srate/nfft)
 *   active bin range      bin1/bin2 = first/last non-zero weight of the band
 *   band power            get_fbpower / get_fbpower_db
 *                              P(b,ch) = sum_{bin1<=fr<bin2} factor * w^2 * |X|^2
 *                              factor = 2 except DC and Nyquist (factor 1)
 *                         dB = 10*log10(P / 4e-10)
 *   normalisation         w *= nfft/(2*sum(w)) when requested
 *
 * Deliberate deviations (same values, better data layout):
 *   - weights are stored band-major contiguous (w[band*nbins + bin]) instead of
 *     openMHA's interleaved waveform_t (w[band + nbands*bin]); the band power
 *     loop therefore walks contiguous memory on the DSP.
 *   - frequencies are always given in Hz here.  openMHA lets you enter them in
 *     the selected scale's unit and converts; passing Hz is the equivalent and
 *     unambiguous form.
 *   - the exp/gauss band shapes are not ported (unused in the hearing-aid
 *     chains); they are two lines each if ever needed.
 */
#ifndef FFTFB_PORT_H
#define FFTFB_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    FFTFB_SCALE_LINEAR = 0,
    FFTFB_SCALE_BARK,
    FFTFB_SCALE_LOG,     /* openMHA "log" == hz2octave */
    FFTFB_SCALE_ERB
} fftfb_scale_t;

typedef enum {
    FFTFB_SHAPE_RECT = 0,
    FFTFB_SHAPE_LINEAR,
    FFTFB_SHAPE_HANNING
} fftfb_shape_t;

typedef enum {
    FFTFB_FTYPE_CENTER = 0,
    FFTFB_FTYPE_EDGE
} fftfb_ftype_t;

typedef struct {
    float cf_l, ef_l, cf, ef_h, cf_h;
    int   low_side_flat, high_side_flat;
} fftfb_band_t;

typedef struct fftfb fftfb_t;

size_t fftfb_memsize(unsigned nbins, unsigned nbands);
/* freqs_hz: centre or edge frequencies in Hz (nfreq entries) */
int    fftfb_init(void *mem, size_t bytes, fftfb_t **fb,
                  unsigned fftlen, float srate,
                  const float *freqs_hz, unsigned nfreq,
                  fftfb_ftype_t ftype, fftfb_scale_t scale,
                  fftfb_shape_t shape, float plateau, int normalize);

unsigned fftfb_nbands(const fftfb_t *fb);
unsigned fftfb_nbins(const fftfb_t *fb);
const float *fftfb_weights(const fftfb_t *fb);      /* nbands*nbins */
const fftfb_band_t *fftfb_bands(const fftfb_t *fb); /* nbands */
void fftfb_bin_range(const fftfb_t *fb, unsigned band,
                     unsigned *bin1, unsigned *bin2);

/* spectrum is channel-major (re/im[ch*nbins + bin]); output is interleaved
 * per band: out[ch + channels*band], both dB (this call) and linear. */
void fftfb_fbpower_db(const fftfb_t *fb, const float *re, const float *im,
                      unsigned channels, float *out_db);
void fftfb_fbpower(const fftfb_t *fb, const float *re, const float *im,
                   unsigned channels, float *out_linear);

/* synthesis: out(fr,ch) = sum_band gains(band,ch) * w(fr,band) * in(fr,ch)
 * gains layout matches fbpow: gains[ch + channels*band].
 * out_* may alias re/im. */
void fftfb_apply_gains(const fftfb_t *fb, const float *re, const float *im,
                       unsigned channels, const float *gains,
                       float *out_re, float *out_im);

#ifdef __cplusplus
}
#endif
#endif
