/* specops_port.h - small spectral-domain building blocks, ported from
 *   "equalize"               (mha/plugins/equalize, 140 lines)
 *   "complex_scale_channel"  (mha/plugins/complex_scale_channel, 182 lines)
 *
 * Both plugins only touch the STFT spectrum bin by bin and are trivially
 * portable once the spectrum layout is known.  That layout is openMHA's
 * mha_spec_t: **channel-major**, i.e. bin b of channel ch lives at
 *      index ch*nbins + b
 * (this is the opposite of the time-domain waveform layout).
 *
 * equalize:
 *      for every bin and channel:  X *= gains[ch*nbins + b]
 *   `gains` is the plugin's "gains" matrix (linear factors, one row per
 *   channel, fftlen/2+1 entries per row).  The parse-time check
 *   "one row per channel, exactly nbins entries per row" is the caller's job
 *   here.
 *
 * complex_scale_channel:
 *      for every bin of the selected channel:  X *= (scale_re + i*scale_im)
 */
#ifndef SPECOPS_PORT_H
#define SPECOPS_PORT_H

#ifdef __cplusplus
extern "C" {
#endif

/* per-bin real gains, channel-major spectrum, gains[ch*nbins + bin] */
void specops_equalize(float *re, float *im, unsigned nbins, unsigned channels,
                      const float *gains);

/* complex multiply one channel of the spectrum */
void specops_complex_scale(float *re, float *im, unsigned nbins,
                           unsigned channel, float scale_re, float scale_im);

#ifdef __cplusplus
}
#endif
#endif
