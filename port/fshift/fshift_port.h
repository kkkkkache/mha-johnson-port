/* fshift_port.h - quantized spectral frequency shift, ported from
 * openMHA plugin "fshift" (mha/plugins/fshift/fshift.cpp, 171 lines).
 *
 * DOMAIN: SPECTRAL (STFT bins). The caller must provide FFT analysis/
 * synthesis (overlapadd-style) — the kernel only performs the bin move and
 * phase accumulation, exactly like the original inside MHA's overlapadd
 * container.
 *
 * Algorithm (identical to original):
 *   kmin = round(fmin*fftlen/srate), kmax = round(fmax*fftlen/srate),
 *   dfb  = round(df*fftlen/srate)
 *   delta_phi = exp(+i*2*pi*fragsize*df/srate)   (per-block phase advance,
 *                fragsize = block size in samples, compensates STFT framing)
 *   per block, per channel:
 *     df<0: for k = kmin..kmax:        bin[k+dfb] += bin[k]*dpt; bin[k] = 0
 *     df>0: for k = kmax..kmin desc:   bin[k+dfb] += bin[k]*dpt; bin[k] = 0
 *   dpt *= delta_phi; dpt /= |dpt|     (unit magnitude kept)
 *   df == 0: bypass (no phase accumulation)
 *
 * Layout: channel-major SoA — re[ch*fftlen + k], im[ch*fftlen + k]
 * (better vectorization on HiFi 5 than the interleaved complex original;
 * per-bin math is identical).
 */
#ifndef FSHIFT_PORT_H
#define FSHIFT_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct fshift fshift_t;

size_t fshift_memsize(void);
/* fmin/fmax/df in Hz; fftlen = STFT length; fragsize = block size in samples
 * (mirrors mhaconfig_t.fragsize used by the original phase advance) */
int  fshift_init_inplace(void *mem, size_t bytes, fshift_t **s,
                         float fmin, float fmax, float df,
                         unsigned fftlen, unsigned fragsize,
                         float srate, unsigned channels);
void fshift_set_params(fshift_t *s, float fmin, float fmax, float df, unsigned fragsize);
/* in-place, SoA: re/im arrays of channels*fftlen floats */
void fshift_process_spec(fshift_t *s, float *re, float *im);

#ifdef __cplusplus
}
#endif
#endif
