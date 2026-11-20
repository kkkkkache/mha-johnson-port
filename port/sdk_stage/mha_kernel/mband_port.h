/* mband_port.h - multiband compressor glue, ported from openMHA plugin
 * "multibandcompressor" (mha/plugins/multibandcompressor, 286 lines).
 *
 * The plugin is a *composition*, not new DSP: it
 *   1. turns the spectrum into one "pseudo sample" per band and channel, whose
 *      magnitude is the band level so that a level computed from it equals the
 *      band level (plugin_signals_t::update_levels),
 *   2. feeds that pseudo signal (1 frame per block, `nbands*channels` channels,
 *      at the block rate) to a configured compressor plugin (dc_simple / dc),
 *   3. divides the compressor output by the level to obtain a gain per band,
 *      runs the dc_afterburn stage, and
 *   4. applies the band gains to the spectrum with fftfb_apply_gains
 *      (plugin_signals_t::apply_gains).
 *
 * This port keeps the same decomposition so the already validated dc_simple /
 * dc / fftfb kernels are reused unchanged: the caller runs its compressor on
 * `levels` and hands the result back.
 *
 * Level / gain layout (identical to the plugin):
 *   levels[band + nbands*channel]   (band-major within an audio channel)
 *
 * dc_afterburn (DynComp::dc_afterburn_t) is included because it is enabled by
 * default and shapes the gain (drain / conflux / maxgain / mpo / lowpass):
 *      Gain_vent  = G*drain_inv - conflux
 *      G_limited  = min(maxgain, max(0, Gain_vent))
 *      G_mpo      = G_limited / max(1, G*Lin*mpo_inv)
 *      modifier   = lp(ch, G_mpo / G)          (1st order, tau = taugain,
 *                                               starts at 0)
 *      G         *= modifier
 *   with per-band parameters obtained by linear interpolation of the
 *   configured (f, value) pairs on a log frequency axis
 *   (DynComp::interp1), and
 *      drain_inv = 10^(-drain/20), conflux = 10^(+conflux/20),
 *      maxgain   = 10^(+maxgain/20), mpo_inv = 10^(-mpo/20)/2e-5
 */
#ifndef MBAND_PORT_H
#define MBAND_PORT_H

#include <stddef.h>
#include "../fftfb/fftfb_port.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---- band levels ------------------------------------------------------- */
/* levels[band + nbands*ch] = sqrt(fftfb band power) */
void mband_levels(const fftfb_t *fb, const float *re, const float *im,
                  unsigned channels, float *levels);

/* ---- gains ------------------------------------------------------------- */
/* gains[band + nbands*ch] = comp_out / max(1e-20, level) */
void mband_gains_from_levels(const float *levels, const float *comp_out,
                             unsigned nbands, unsigned channels, float *gains);

/* ---- dc_afterburn ------------------------------------------------------ */
typedef struct {
    unsigned nbands, channels;
    int      bypass;
    float   *drain_inv, *conflux, *maxgain, *mpo_inv;
    float   *lp_state;    /* channels*nbands */
    float   *flog;        /* nf, log frequency grid (scratch) */
    float    lp_c1, lp_c2;
} mband_burn_t;

size_t mband_burn_memsize(unsigned nbands, unsigned channels);
/* f/drain/conflux/maxgain/mpo: nf entries each (dB for all but f, Hz);
 * sample_rate = block rate (audio_srate/fragsize); taugain in s */
int  mband_burn_init(void *mem, size_t bytes, mband_burn_t **b,
                     const float *cf_hz, unsigned nbands, unsigned channels,
                     const float *f_hz, const float *drain, const float *conflux,
                     const float *maxgain, const float *mpo, unsigned nf,
                     float taugain, float sample_rate, int bypass);
/* gain[band + nbands*ch]; Lin is the band level */
void mband_burn(mband_burn_t *b, float *gains, const float *levels,
                unsigned band, unsigned channel);

/* re-seed the gain-smoothing state (the chain calls this with 1.0f at init so
 * the compressor does not fade in from silence) */
void mband_burn_seed(mband_burn_t *b, float value);

/* ---- apply ------------------------------------------------------------- */
/* apply band gains to the spectrum in place (out_* may alias re/im) */
void mband_apply(const fftfb_t *fb, const float *re, const float *im,
                 unsigned channels, const float *gains,
                 float *out_re, float *out_im);

#ifdef __cplusplus
}
#endif
#endif
