/* mha_chain.h - the hearing-aid processing chain: the ported openMHA kernels
 * arranged in the standard HA order, with an independent on/off switch per
 * stage.
 *
 *   in (input_channels)
 *     |
 *     +- [BEAM]  adaptive differential microphone      in_ch -> channels
 *     +- [DC]    dc_simple                             (Pa/SPL domain)
 *     +- [AFC]   adaptive feedback canceller, 1st half
 *     |
 *     +- [STFT]  analysis                              \
 *     |    +- [WINDNOISE] detection + channel replace   | one shared
 *     |    +- [NOISE_RED] npest + nsc (cepstral/Wiener) | transform
 *     |    +- [BANDS]     fftfb -> mband WDRC -> apply   | frame
 *     +- [STFT]  synthesis                             /
 *     |
 *     +- [AFC]   adaptive feedback canceller, 2nd half
 *     +- [LIMITER] softclip
 *   out (channels)
 *
 * Design decisions worth knowing:
 *
 *  - The frequency-domain stages share ONE STFT analysis/synthesis pair
 *    instead of each running its own overlap-add round trip.  That is one
 *    FFT pair instead of three and one window overlap-add instead of three,
 *    which is what a real HA does.  It means the chain is not bit-identical
 *    to a chain of separate openMHA `overlapadd` instances; each stage on its
 *    own has been validated against its plugin, and the chain is validated
 *    against a single-overlapadd multi-plugin configuration.
 *
 *  - BEAM coefficients are supplied pre-designed (adm_design_* runs a
 *    fftlen = fs spectral design, ~0.5 MB of scratch at 44.1 kHz: fine on the
 *    host, not on the DSP).  Design once offline, flash the tables.
 *
 *  - AFC spans the forward path: afc_forward() runs before the frequency
 *    block, afc_backward() after it, so everything in between is the
 *    "forward path" whose transfer function the canceller learns.
 *
 *  - Enabling a stage reserves its memory for the lifetime of the instance;
 *    mha_chain_set_enabled() only gates execution, so the layout never moves
 *    at runtime.
 *
 * No heap: mha_chain_memsize() + mha_chain_arena_memsize() describe
 * everything, mha_chain_init() carves it out of caller memory.
 */
#ifndef MHA_CHAIN_H
#define MHA_CHAIN_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define MHA_CHAIN_MAX_BANDS 16
/* input-level grid for the per-band compression rule: gain_table_db holds
 * bands*channels rows of table_len gains, row (band*channels + ch) */
#define MHA_CHAIN_MAX_GAIN_POINTS 32

typedef enum {
    MHA_STAGE_HPF = 0,      /* anti-DC / subsonic high-pass (1st order)  */
    MHA_STAGE_BEAM,         /* adaptive differential microphone          */
    MHA_STAGE_COMP,         /* dc_simple: broadband dynamic compression  */
    MHA_STAGE_AFC,          /* adaptive feedback canceller               */
    MHA_STAGE_WINDNOISE,    /* wind detection + clean-channel replacement*/
    MHA_STAGE_COHERENCE,    /* binaural coherence filter (2 channels)    */
    MHA_STAGE_NOISE_RED,    /* noise PSD estimation + cepstral Wiener     */
    MHA_STAGE_BANDS,        /* WDRC: fftfb bands -> mband -> apply       */
    MHA_STAGE_FSHIFT,       /* quantized spectral frequency shift        */
    MHA_STAGE_LIMITER,      /* softclip                                  */
    MHA_STAGE_COUNT
} mha_stage_t;

/* ---- per-stage configuration ------------------------------------------- */

typedef struct {
    int      enabled;
    /* Wind guard: run the wind detector on the MICROPHONE channels before the
     * beamformer and, while wind is flagged, fall back to the front
     * microphones (omni).  A differential beamformer amplifies low-frequency
     * wind noise and mis-adapts on it, so detection has to precede spatial
     * processing.  The detector gets its own analysis-only STFT: no
     * resynthesis, therefore no additional audio latency, only one frame of
     * control lag. */
    int      wind_guard;
    float    wind_tau_s;
    float    wind_cutoff_hz;
    float    wind_threshold_db;
    unsigned n_adm;             /* output channels of the beamformer      */
    float    dist_m[2];         /* mic spacing per ADM                    */
    unsigned lp_order, decomb_order;   /* even; 0 disables that FIR      */
    const float *lp_fir;        /* lp_order + 1 pre-designed coefficients */
    const float *decomb_fir;    /* decomb_order + 1, per ADM (n_adm sets) */
    const unsigned *front_ch;   /* n_adm entries, input channel indices   */
    const unsigned *rear_ch;
    float    tau_beta[2], mu_beta[2];
    int      bypass;            /* 0 = process, 1 = front, 2 = rear       */
    float    beta;              /* >= 0 fixes beta, < 0 adaptive          */
    unsigned adaptation_ratio;
} mha_beam_cfg_t;

/* Broadband dynamic compression (openMHA "dc_simple"), NOT a DC blocker.
 * Its rule has an expansion region, a compression region and a limiter
 * region, so "expansion for quiet environments" comes from here. */
typedef struct {
    int   enabled;
} mha_comp_cfg_t;

/* Anti-DC / subsonic high-pass, first stage of the chain.  Not a ported
 * openMHA plugin: openMHA has no DC-blocker plugin, but the chain needs one
 * because a microphone/ADC offset is common to neither microphone, so the
 * beamformer's difference does not cancel it, and the level-based stages
 * would measure the offset as signal.  Run as a 1st-order high-pass in the
 * already-validated iir kernel:  b = [1,-1,0], a = [1,-R,0],
 * R = 1 - 2*pi*fc/fs. */
typedef struct {
    int   enabled;
    float fc_hz;            /* corner frequency, default 20 Hz           */
} mha_hpf_cfg_t;

typedef struct {
    int      enabled;
    unsigned ntaps;             /* feedback path FIR length                */
    unsigned d_forward;         /* delay line after the prediction error  */
    unsigned d_roundtrip;       /* measured latency - fragsize            */
    unsigned d_update;          /* measured latency - 1                   */
    float    stepsize, min_const;
    unsigned blocks_no_update;
    float    beta_fixed;        /* unused by the port, kept for symmetry  */
} mha_afc_cfg_t;

/* binaural coherence filter (ex17 "coh"): needs exactly 2 working channels;
 * the band layout comes from cfg.bands (shared fftfb instance) */
typedef struct {
    int   enabled;
    float tau_s;                /* coherence smoothing time constant (0.04 s)*/
    int   tau_periods;          /* nonzero: tau is PERIODS per band instead  */
    float alpha;                /* gain exponent (1.0)                       */
    float limit_db;             /* soft limit / dB, 0 disables              */
    float mapping_min, mapping_max;   /* coherence-to-gain interval [0 1]   */
    int   avg_ipd;              /* 1 = ipd (default), 0 = spectral average  */
    int   invert;               /* invert the mapped gain                    */
    int   ltg_comp;             /* long-term gain compensation               */
    float ltg_tau_s;            /* its smoothing time constant (1 s)        */
    float staticgain_db;        /* per-band static gain / dB, uniform       */
    unsigned delay_blocks;      /* gain delay in fragments (0)              */
} mha_coh_cfg_t;

/* quantized spectral frequency shift (ex05/ex17 "fshift", anti-howling) */
typedef struct {
    int   enabled;
    float fmin, fmax, df;       /* Hz; df > 0 shifts energy up             */
} mha_fshift_cfg_t;

typedef struct {
    unsigned fftlen;            /* even, power of two                     */
    unsigned wndlen;            /* <= fftlen                              */
    float    wnd_exp, wnd_pos;
    unsigned fragsize;          /* hop = frames per process call          */
} mha_fft_cfg_t;

typedef struct {
    int   enabled;
    float tau_s;                /* PSD smoothing time constant            */
    float cutoff_hz;            /* low/high band split                    */
    float threshold_db;         /* quotient threshold                     */
} mha_wn_cfg_t;

typedef struct {
    int   enabled;
    /* noise PSD estimator */
    float alpha_ph1mean, alpha_psd, prior_q, xi_opt_db;
    /* cepstral / Wiener stage */
    float xi_min_db, gain_min_db;
    float f0_low, f0_high, delta_pitch, lambda_thresh, alpha_pitch;
    float beta_const, kappa_const;
    float spp_prior_q, spp_xi_opt_db;
} mha_nr_cfg_t;

typedef struct {
    int      enabled;
    unsigned nbands;            /* <= MHA_CHAIN_MAX_BANDS                 */
    float    fc_hz[MHA_CHAIN_MAX_BANDS];
    /* MPO / drain / maxgain stage (mband_burn).  Its parameters
     * (drain_db, conflux_db, maxgain_db, mpo_db) are per-band FITTING DATA:
     * with invented values the stage saturates at maxgain and applies it as a
     * huge boost, so the chain keeps it off unless real values are supplied.
     * The output limiter (softclip) covers MPO safety meanwhile. */
    int      mpo_stage;
    float    fb_hz, drain_db, conflux_db, maxgain_db, mpo_db;
    float    taugain_s;
    float    fftfb_plateau;
    int      fftfb_normalize;

    /* ---- the compression rule (WDRC) ----
     * gain_table_db is the fitting prescription: for each band and channel a
     * list of insertion gains in dB, sampled on an input-level grid that
     * starts at gt_min_db and advances by gt_step_db per entry.  Row
     * (band*channels + ch) has table_len entries, levels are dB SPL of the
     * band level.  NULL or table_len == 0 means "unity gain everywhere"
     * (the chain then passes audio unchanged apart from the MPO ceiling) --
     * a real prescription is fitting data, like the gammatone coefficients. */
    const float *gain_table_db;
    unsigned table_len;
    float    gt_min_db, gt_step_db;
    int      gt_log_interp;
    float    dc_tau_rms, dc_tau_attack, dc_tau_decay, dc_level_offset;
} mha_bands_cfg_t;

/* the ported softclip kernel covers the gain-filter part of the plugin
 * (tau_clip / max_clipped / do_clipping belong to the plugin's clip detector
 * and are not part of the port, see softclip/softclip_port.h) */
typedef struct {
    int   enabled;
    float tau_attack;   /* s                                        */
    float tau_decay;    /* s                                        */
    float start_db;     /* start level re 2e-5 Pa; the limiter runs in
                         * the caller's unit, so 0.6 FS -> 89.5 dB   */
    float slope_db;     /* dB/dB                                    */
} mha_lim_cfg_t;

typedef struct {
    unsigned input_channels;    /* == channels unless BEAM is enabled     */
    unsigned channels;          /* working channel count                  */
    unsigned srate;
    unsigned max_block;         /* frames per mha_chain_process() call    */

    /* The chain works in pascal internally: every level-based stage
     * (dc_simple, band compression, limiter) uses openMHA's dB SPL scale,
     * which is only meaningful once the input is calibrated.  Set this to
     * 10^(dB_SPL_at_full_scale/20)/5e4 (1.0 FS -> Pa) or 1.0 to have full
     * scale read as 94 dB SPL.  Applied at the chain input and undone at
     * the output, so all stages see pascal and the caller keeps its unit. */
    float    pa_per_unit;

    mha_hpf_cfg_t   hpf;
    mha_beam_cfg_t  beam;
    mha_comp_cfg_t  comp;
    mha_afc_cfg_t   afc;
    mha_coh_cfg_t   coh;
    mha_fft_cfg_t   fft;
    mha_wn_cfg_t    wn;
    mha_nr_cfg_t    nr;
    mha_bands_cfg_t bands;
    mha_fshift_cfg_t fshift;
    mha_lim_cfg_t   lim;
} mha_chain_cfg_t;

/* Fills cfg with a safe, all-stages-off default for the given format. */
void mha_chain_cfg_default(mha_chain_cfg_t *cfg,
                           unsigned input_channels, unsigned channels,
                           unsigned srate, unsigned max_block);

typedef struct mha_chain mha_chain_t;

/* Bytes for the instances and their working buffers (no heap, no arena). */
size_t mha_chain_memsize(const mha_chain_cfg_t *cfg);
/* Bytes of kissfft plan arena on top of memsize. */
size_t mha_chain_arena_memsize(const mha_chain_cfg_t *cfg);

int  mha_chain_init(void *mem, size_t bytes, mha_chain_t **c,
                    void *arena, size_t arena_bytes,
                    const mha_chain_cfg_t *cfg);

/* Runtime gate, independent per stage.  Only top-level stages can be
 * switched: the frequency-domain ones need the shared STFT, which is always
 * built when any of WINDNOISE / NOISE_RED / BANDS is enabled. */
int  mha_chain_set_enabled(mha_chain_t *c, mha_stage_t stage, int on);
int  mha_chain_enabled(const mha_chain_t *c, mha_stage_t stage);
/* clear every stage's filter state (as if freshly initialized) */
void mha_chain_reset(mha_chain_t *c);

/* process `frames` interleaved frames: in has input_channels, out has
 * channels.  `frames` must be <= max_block.  in may equal out only when
 * input_channels == channels and BEAM is off. */
void mha_chain_process(mha_chain_t *c, const float *in, float *out,
                       unsigned frames);

/* install a new compression prescription at runtime (same layout/size as
 * cfg.bands.gain_table_db); pass NULL to revert to unity gain. */
int  mha_chain_set_gain_table(mha_chain_t *c, const float *gain_table_db,
                              unsigned table_len);

/* per-stage audio controls that make sense as live parameters */
int  mha_chain_set_gain_db(mha_chain_t *c, const float *gain_db);
int  mha_chain_set_band_gains_db(mha_chain_t *c, const float *gain_db);

/* diagnostics for the coherence stage (the plugin's AC variables):
 * coh_rlp: per-band smoothed |cg|; coh_c: per-band smoothed phasor (re,im) */
const float *mha_chain_coh_rlp(const mha_chain_t *c);
const float *mha_chain_coh_c(const mha_chain_t *c);

/* diagnostics: the last wind-noise quotients and detected flags */
const float *mha_chain_wind_quotient(const mha_chain_t *c);
const unsigned *mha_chain_wind_detected(const mha_chain_t *c);
/* peak |sample| seen at the chain output since the last reset call */
float mha_chain_out_peak(const mha_chain_t *c);
/* number of samples the non-finite guard had to replace with silence.  A
 * non-zero count means some stage went unstable and should be investigated;
 * keeping the count out of the audio path is what makes a bad parameter set
 * degrade instead of poisoning the session. */
unsigned mha_chain_nfc_count(const mha_chain_t *c);
/* how often the feedback canceller had to be restarted because its taps ran
 * away.  Note that an AFC only converges inside the real acoustic loop: when
 * the chain is driven open-loop (which is what an offline test does) the
 * canceller is trying to predict a signal that is not there and this counter
 * will grow.  Wire it to a log line, not to an assertion. */
unsigned mha_chain_afc_recoveries(const mha_chain_t *c);

#ifdef __cplusplus
}
#endif
#endif
