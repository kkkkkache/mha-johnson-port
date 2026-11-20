/* nsc_port.h - single-channel noise reduction with cepstral smoothing of the
 * a-priori-SNR magnitude estimate, ported from openMHA plugin
 * "smooth_cepstrum" (mha/plugins/smooth_cepstrum, 465 lines).
 *
 * Chain per frame (fftlen-point FFT; nbins = fftlen/2+1):
 *   1. powSpec = 0.0025*(re^2+im^2) * ola_scale, ola_scale = fftlen^2/0.0025/2
 *      (same units as the noisePow the npest port produces)
 *   2. gamma_post = powSpec/max(noisePow,EPS); xi_ml = gamma_post - 1
 *   3. log-lambda: lambda_ml[f] = log(noisePow*max(xi_ml, xi_min)), mirrored
 *      to fftlen-f, IFFT (backward, 1/N) -> cepstrum
 *   4. lambda_ml_smooth[f] = windowed sum of cepstrum bins (win_f0, halfWin)
 *   5. pitch search: argmax of lambda_ml_smooth over q in [fs/f0_high, fs/f0_low];
 *      if max > lambda_thresh and cepstrum[1] > 0: set alpha=alpha_pitch in
 *      [max_q-delta_pitch, max_q+delta_pitch]
 *   6. alpha_hat = beta*alpha_prev + (1-beta)*alpha_const (piecewise
 *      steady-state alphas by frequency), then temporal smoothing
 *      lambda_ceps = alpha*lambda_ceps_prev + (1-alpha)*cepstrum
 *   7. mirror, FFT (forward, no scale), lambda_spec = exp(kappa + log_spec)
 *   8. xi_est = max(lambda_spec/max(noisePow,EPS), xi_min)
 *      Wiener gain = clamp(xi/(1+xi), gain_min, 1); spec_out = spec * gain
 *
 * Only the real half (nbins) of each symmetric spectrum is stored; the
 * fftlen-point transforms run through kiss_fftr from the caller arena.
 */
#ifndef NSC_PORT_H
#define NSC_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct nsc nsc_t;

size_t nsc_arena_memsize(unsigned fftlen);
size_t nsc_memsize(unsigned channels, unsigned fftlen);
int  nsc_init(void *mem, size_t bytes, nsc_t **s,
              void *arena, size_t arena_bytes,
              unsigned channels, unsigned fftlen, float srate,
              float xi_min_db, float f0_low, float f0_high,
              float delta_pitch, float lambda_thresh, float alpha_pitch,
              float beta_const, float kappa_const, float gain_min_db,
              const float *win_f0, unsigned n_win,
              const float *alpha_const_vals, unsigned n_vals,
              const float *alpha_const_limits_hz, unsigned n_limits,
              float prior_q, float xi_opt_db);
/* spec: channel-major re/im (nbins each); noise_pow: nbins*ch from npest;
 * out: channel-major re/im (nbins each), may alias spec */
void nsc_process(nsc_t *s, const float *sre, const float *sim,
                 const float *noise_pow, float *ore, float *oim);

#ifdef __cplusplus
}
#endif
#endif
