/* adm_port.h - adaptive differential microphone (first-order ADM with
 * beta-gradient adaptation), ported from openMHA plugin "adm"
 * (mha/plugins/adm: adm.cpp 438 lines + adm.hh 397 lines).
 *
 * Per output channel (one ADM per front/rear mic pair):
 *
 *   delayed_front = SubDelay(front)          inter-mic delay dist/340*fs
 *   delayed_back  = SubDelay(back)           subsample part via 1st-order
 *   front_facing  = front - delayed_back     recursive lowpass @2000 Hz design
 *   back_facing   = back - delayed_front
 *   comb          = front_facing - beta * back_facing
 *
 *   beta adaptation (NLMS on lowpassed signals, when beta_ext < 0 and the
 *   frame counter hits adaptation_ratio):
 *     lp_bf  = LP_FIR(back_facing)
 *     lp_res = LP_FIR(comb)
 *     power  = power*pc + (1-pc) * lp_bf^2        (pc = exp(-1/fs/tau_beta))
 *     beta  += mu * lp_bf * lp_res / power
 *     beta   = clamp(|beta|, 0, 1)
 *   out = Decomb_FIR(comb)
 *
 * Coefficient design (design-time, uses the firdesign port's spec2fir):
 *   LP fir: magnitude 1 below 5 kHz, cos^2 rolloff 5..6 kHz, 0 above;
 *           windowed (hamming, -1..1, both ends), grid fftlen = fs, order 46
 *           (plugin default lp_order; official example uses 128)
 *   decomb: f[k] = 1/max(1-k/f_min, max(sin(0.5*pi*k/f_max)*1.9, k>f_max))
 *           with f_min = min(200, fs/2+1), f_max = 0.25*340/dist, order 54
 *           (default; example: 128)
 *
 * Runtime state per ADM: two delay lines, two adaptation lowpass FIRs, one
 * decomb FIR, beta (init 0.5), power filter state (init mu_beta).
 */
#ifndef ADM_PORT_H
#define ADM_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* design-time: coefficients into caller buffers (lp: order+1 samples for the
 * linear-phase FIR representation of length lp_order; decomb likewise).
 * firdesign machinery does the spec2fir work. */
void adm_design_lp(float fs, float *fir, unsigned order,
                   void *scratch, void *arena, size_t arena_bytes);
void adm_design_decomb(float fs, float dist_m, float *fir, unsigned order,
                       void *scratch, void *arena, size_t arena_bytes);

/* scratch/arena needs of the design helpers */
size_t adm_design_scratch_memsize(float fs);
size_t adm_design_arena_memsize(float fs);

typedef struct adm_set adm_set_t;

size_t adm_memsize(unsigned n_adm, unsigned lp_order, unsigned decomb_order,
                   float fs, const float *dist);
int  adm_init(void *mem, size_t bytes, adm_set_t **a, unsigned n_adm,
              float fs, const float *dist,
              const float *lp_fir, unsigned lp_order,
              const float *decomb_fir, unsigned decomb_order,
              const float *tau_beta, const float *mu_beta);
/* wave in: nchannels interleaved; wave out: n_adm interleaved.
 * beta_ext >= 0 fixes beta; otherwise adaptive (updated on the frames where
 * the per-channel counter hits adaptation_ratio). */
void adm_process(adm_set_t *a, const float *in, unsigned n_in_channels,
                 const unsigned *front_ch, const unsigned *rear_ch,
                 float *out, unsigned frames,
                 int bypass, float beta_ext, unsigned adaptation_ratio);
const float *adm_beta(const adm_set_t *a);

#ifdef __cplusplus
}
#endif
#endif
