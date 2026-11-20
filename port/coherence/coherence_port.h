/* coherence_port.h - binaural coherence filter, ported from the openMHA
 * plugin "coherence" (mha/plugins/coherence/coherence.cpp, 305 lines).
 *
 * DOMAIN: SPECTRAL (STFT bins), channels == 2 (binaural L/R), exactly like
 * the original plugin (it rejects any other channel count in prepare()).
 * The caller provides the STFT analysis/synthesis and the FFT filterbank
 * (fftfb_port) that supplies the band layout, the per-bin band weights w
 * and the gain application (weighted band sum, MHAOvlFilter::fftfb_t::
 * apply_gains: out(fr,ch) = sum_band gains(band,ch) * w(fr,band) * in(fr,ch)).
 *
 * Per block and band (exactly coherence.cpp:200-257):
 *   IPD mode   cg = sum_bins p * unit( cipd(w*s_l, w*s_r) ),  p = |w*s_l|^2+|w*s_r|^2
 *   spec mode  cg = unit( cipd( sum_bins w*s_l, sum_bins w*s_r ) )
 *     with cipd(xl,xr).re = xl.re*xr.re + xl.im*xr.im
 *          cipd(xl,xr).im = xl.im*xr.re - xl.re*xr.im   (fshift-style conjugate
 *          product; identical to the original getcipd)
 *   cg = unit(cg); re/im smoothed by per-band 1st-order lowpasses (tau, at the
 *   block rate srate/fragsize); g = |cg| after smoothing;
 *   g = clamp((g - map_min)*(1/(map_max-map_min)), 0, 1) ^ alpha
 *   soft limit (limit_db < 0): g = 10^(0.05*lim*atan(20*log10(g)/lim)),
 *     lim = 2*limit_db/pi (the plugin stores the same scaled constant),
 *     fully-attenuated input maps to 10^(0.05*lim)
 *   invert: g = 1 - g
 *   long-term gain compensation (ltg): lp-smoothed 20*log10(g) subtracted
 *   staticgain_db per band, applied linear
 *   gains delayed by `delay_blocks` blocks (delay_wave_t ring semantics:
 *   (delay+1) zero-initialised slots), then applied via fftfb_apply_gains.
 *
 * All arithmetic replicates the original expression order and the
 * double-promotion habits of the C++ original (pow/log10/atan/sqrt on
 * doubles, coefficients (float)exp(-1.0/(double)tau*(double)fs), abs(complex)
 * = (float)sqrt((double)(re*re+im*im)), results truncated to float), so a
 * single-stage run is bit-identical to the plugin.
 */
#ifndef COHERENCE_PORT_H
#define COHERENCE_PORT_H

#include <stddef.h>
#include "../fftfb/fftfb_port.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct coherence coherence_t;

size_t coherence_memsize(unsigned nbands, unsigned delay_blocks);

/* block_rate = srate/fragsize (the plugin constructs its lowpasses with
 * icf.srate/mha_min_1(icf.fragsize)); band_f0_hz = per-band centre
 * frequencies (used only when tau_periods is nonzero). */
int  coherence_init(void *mem, size_t bytes, coherence_t **s,
                    unsigned nbands, float block_rate,
                    float tau_s, int tau_periods, const float *band_f0_hz,
                    float alpha, float limit_db,
                    float mapping_min, float mapping_max,
                    int avg_ipd, int invert,
                    int ltg_comp, float ltg_tau_s,
                    float staticgain_db,
                    unsigned delay_blocks);

/* hot parameters, plugin push_config semantics: coefficients are recomputed
 * and the smoothing state resets to zero (a pushed cohflt_t starts fresh) */
void coherence_set_params(coherence_t *s,
                          float tau_s, int tau_periods, const float *band_f0_hz,
                          float alpha, float limit_db,
                          float mapping_min, float mapping_max,
                          int avg_ipd, int invert,
                          int ltg_comp, float ltg_tau_s,
                          float staticgain_db);

/* in place on the half spectrum (re/im[ch*nbins + bin]); needs channels == 2
 * (enforced at chain level) and nbins == the init value */
void coherence_process_spec(coherence_t *s, float *re, float *im,
                            unsigned nbins, const fftfb_t *fb);

void coherence_free(coherence_t *s);

/* diagnostics (the plugin's AC variables coh_rlp / coh_c):
 * rlp: per-band smoothed |cg|; c: per-band smoothed phasor, re/im pairs */
const float *coherence_coh_rlp(const coherence_t *s);
const float *coherence_coh_c(const coherence_t *s);

#ifdef __cplusplus
}
#endif
#endif
