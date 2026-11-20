/* npest_port.h - noise PSD estimator (speech presence probability weighted),
 * ported from openMHA plugin "noise_psd_estimator"
 * (mha/plugins/noise_psd_estimator, 246 lines; algorithm by Gerkmann &
 * Hendriks: MMSE noise PSD estimation with speech presence, IEEE TSL 2012).
 *
 * Per bin/channel element (all doubles inside, floats in state):
 *   pow      = 0.0025 * (re^2 + im^2) * 5.2429e7      (POWSPEC_FACTOR, scaled)
 *   if frameno < 5: noisePow += pow / 5              (first 5 frames: average)
 *   snrPost = pow / noisePow
 *   GLR     = priorFact * exp(min(logGLRFact + GLRexp*snrPost, 200))
 *   PH1     = GLR / (1 + GLR)                        (speech presence prob.)
 *   PH1mean = aPH1 * PH1mean + (1-aPH1) * PH1
 *   if PH1mean > 0.99: PH1 = min(PH1, 0.99)
 *   est     = PH1 * noisePow + (1-PH1) * pow
 *   noisePow= aPSD * noisePow + (1-aPSD) * est
 *
 * with priorFact = q/(1-q), xiOpt = 10^(xiOptDb/10),
 *      logGLRFact = log(1/(1+xiOpt)), GLRexp = xiOpt/(1+xiOpt)
 * State init: PH1mean = noisePow = 0.5 (plugin defaults: 0.9 / 0.8 / 0.5 / 15dB)
 *
 * The resulting noisePow (same units as the input power spectrum) is what the
 * smooth_cepstrum port consumes; query it with npest_noise_pow().
 */
#ifndef NPEST_PORT_H
#define NPEST_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct npest npest_t;

size_t npest_memsize(unsigned nbins, unsigned channels);
int  npest_init(void *mem, size_t bytes, npest_t **n,
                unsigned nbins, unsigned channels,
                float alpha_ph1mean, float alpha_psd,
                float q, float xi_opt_db);
/* spec input in the port convention: channel-major re/im arrays (nbins each) */
void npest_process(npest_t *n, const float *sre, const float *sim);
const float *npest_noise_pow(const npest_t *n);

#ifdef __cplusplus
}
#endif
#endif
