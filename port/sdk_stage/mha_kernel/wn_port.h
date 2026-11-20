/* windnoise_port.h - wind-noise detector and channel replacement, ported from
 * openMHA plugin "windnoise" (mha/plugins/windnoise, 211 lines).
 *
 * Works in the STFT spectral domain, in place:
 *
 *   1. PSD smoothing: pow = 0.0025*(re^2+im^2)  (MHASignal::waveform_t::powspec)
 *      PSD_Lowpass = alpha*PSD_Lowpass + (1-alpha)*pow
 *      alpha = exp(fragsize / -(tau_Lowpass * srate))
 *   2. detection per channel: quotient = sum(PSD[k]*w_lo(k)) / sum(PSD[k]*w_bb(k))
 *      w_bb(k) = 1 interior, 0.5 at k=0 and k=nfreq-1 (trapezoid)
 *      w_lo(k) = w_bb(k) if k < ceil(freq2bin(500 Hz)) else 0
 *      detected = quotient > 10^(LowPassFraction_dB/20)   (default -1 dB)
 *   3. replacement: if quotients are not all equal, every channel's spectrum
 *      is replaced by the channel with the smallest quotient (the cleanest);
 *      if all equal, nothing is replaced.
 *
 * Default parameters: tau_Lowpass 1 s, LowPassCutOffFrequency 500 Hz,
 * LowPassFraction -1 dB, diffsum detector.  (The LowPassWindGain and
 * UseChannel_LF_attenuation options of the original are unused by the
 * default diffsum path and are not ported.)
 */
#ifndef WN_PORT_H
#define WN_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct wn wn_t;

size_t wn_memsize(unsigned nbins, unsigned channels);
int  wn_init(void *mem, size_t bytes, wn_t **w,
             unsigned nbins, unsigned channels,
             unsigned fragsize, float srate, unsigned fftlen,
             float tau_lowpass, float lowpass_cutoff_hz,
             float lowpass_fraction_db);
/* spec: channel-major re/im (nbins each), processed in place */
void wn_process(wn_t *w, float *sre, float *sim,
                unsigned *detected, float *quotient);

#ifdef __cplusplus
}
#endif
#endif
