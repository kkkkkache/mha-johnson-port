/* fshift_port.h - quantized spectral frequency shift, ported from
 * openMHA plugin "fshift" (mha/plugins/fshift/fshift.cpp, 171 lines).
 *
 * DOMAIN: SPECTRAL (STFT bins). The caller must provide FFT analysis/
 * synthesis (overlapadd-style) — the kernel only performs the bin move and
 * phase accumulation, exactly like the original inside MHA's overlapadd
 * container.
 *
 * Algorithm (identical to original, including the loop bounds):
 *   kmin = round(fmin*fftlen/srate), kmax = round(fmax*fftlen/srate),
 *   dfb  = round(df*fftlen/srate)
 *   delta_phi = exp(+i*2*pi*fragsize*df/srate)   (per-block phase advance,
 *                fragsize = block size in samples, compensates STFT framing)
 *   per block, per channel (num_frames = nbins = fftlen/2+1):
 *     df<0: for fr = kmin..kmax-1:     bin[fr+dfb] += bin[fr]*dpt; bin[fr] = 0
 *     df>0: for fr = kmax..kmin desc:  bin[fr+dfb] += bin[fr]*dpt; bin[fr] = 0
 *           (skipped when fr+dfb falls outside [0, nbins))
 *   dpt *= delta_phi; dpt /= |dpt|     (unit magnitude kept)
 *   df == 0: bypass (no phase accumulation)
 *
 * Layout: channel-major SoA — re[ch*nbins + k], im[ch*nbins + k], i.e. the
 * mha_spec_t half spectrum the original plugin sees (the original iterates
 * the same bin range with num_frames bounds; per-bin math is identical).
 */
#ifndef FSHIFT_PORT_H
#define FSHIFT_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct fshift fshift_t;

size_t fshift_memsize(void);
/* fmin/fmax/df in Hz; fftlen = STFT length; nbins = fftlen/2+1 (the number
 * of frames of the mha_spec_t the original plugin processed); fragsize =
 * block size in samples (mirrors mhaconfig_t.fragsize used by the original
 * phase advance) */
int  fshift_init_inplace(void *mem, size_t bytes, fshift_t **s,
                         float fmin, float fmax, float df,
                         unsigned fftlen, unsigned nbins, unsigned fragsize,
                         float srate, unsigned channels);
void fshift_set_params(fshift_t *s, float fmin, float fmax, float df, unsigned fragsize);
/* in-place, SoA: re/im arrays of channels*nbins floats */
void fshift_process_spec(fshift_t *s, float *re, float *im);

#ifdef __cplusplus
}
#endif
#endif
