/* mha_chain.c - see mha_chain.h */
#include "mha_chain.h"
#include "../common/mhaport.h"
#include "../dc_simple/dc_simple_port.h"
#include "../iir/iir_port.h"
#include "../afc/afc_port.h"
#include "../adm/adm_port.h"
#include "../stft/stft_port.h"
#include "../windnoise/wn_port.h"
#include "../nr/npest_port.h"
#include "../nr/nsc_port.h"
#include "../fftfb/fftfb_port.h"
#include "../mband/mband_port.h"
#include "../dc/dc_port.h"
#include "../softclip/softclip_port.h"
#include "../firdesign/firdesign_port.h"
#include "../gain/gain_port.h"
#include "../coherence/coherence_port.h"
#include "../fshift/fshift_port.h"
#include <string.h>
#include <math.h>
#include <stdint.h>

/* cepstral-smoothing constants that are not part of the public interface
 * of the openMHA plugin (f0 window, piecewise steady-state alphas) */
static const float nsc_win_f0[8] = { 0.0207f, 0.0656f, 0.1664f, 0.2473f,
                                     0.2473f, 0.1664f, 0.0656f, 0.0207f };
static const float nsc_alpha_vals[3] = { 0.2f, 0.4f, 0.92f };
static const float nsc_alpha_lims[2] = { 93.75f, 625.0f };

struct mha_chain {
    unsigned input_channels, channels, srate, max_block;
    unsigned enabled;              /* bitmask over mha_stage_t            */

    /* stage instances (NULL when the stage was not reserved) */
    adm_set_t   *beam;
    dc_simple_t *comp;
    iir_t       *hpf;
    afc_t       *afc;
    stft_t      *stft;
    wn_t        *wn;
    npest_t     *npest;
    nsc_t       *nsc;
    fftfb_t     *fftfb;
    mband_burn_t *mband;
    dc_t        *dc_band;     /* per-band compression rule (WDRC)        */
    float       *gtab;        /* table_len*bands*channels, or NULL       */
    unsigned     gt_len;
    softclip_t  *lim;
    gain_t      *pre;              /* 0 dB placeholders for live gain     */
    coherence_t *coh;
    fshift_t    *fshift;

    unsigned nbins, bands, hop;
    /* working buffers */
    float *fbuf;        /* interleaved, channels * max_block             */
    float *beam_buf;    /* interleaved, beam.n_adm * max_block           */
    float *sre, *sim;   /* spectrum, channel-major, channels*nbins        */
    float *lvl, *cout, *gains;   /* bands*channels                        */
    float *det_f, *quot_f;
    unsigned *det_u;
    float *band_gain_db;         /* per band*channel user gain, dB        */
    float out_peak;
    float pa_per_unit;
    unsigned nfc_sanitized;
    unsigned afc_ntaps;
    int      mpo_stage;
    float   *inbuf;           /* input_channels * max_block              */
    unsigned fftlen;
    stft_t  *stft_det;        /* analysis only, feeds the wind guard      */
    wn_t    *wn_det;
    float   *dre, *dim;
    unsigned *det_in;
    float   *quot_in;
    int      wind_guard;
    unsigned afc_recoveries;

    /* beamformer runtime parameters (owned copies of the cfg pointers) */
    const unsigned *beam_front, *beam_rear;
    int    beam_bypass;
    float  beam_beta;
    unsigned beam_ratio;
};

/* ---- layout ------------------------------------------------------------ */
/* one source of truth: the byte size of every stage's block, in layout
 * order.  init() walks the same list, so memsize() can never disagree. */
enum {
    L_INST = 0,   /* the struct itself */
    L_HPF,
    L_COMP,
    L_AFC,
    L_STFT,
    L_WN,
    L_NPEST,
    L_NSC,
    L_FFTFB,
    L_MBAND,
    L_DC_MB,
    L_GTAB,
    L_COH,
    L_FSHIFT,
    L_LIM,
    L_GAIN,
    L_BUF,
    L_BEAM,
    L_STFT_DET,
    L_WN_DET,
    L_BUF_DET,
    L_COUNT
};

/* stages whose presence is implied by another one */
static int chain_needs_fft(const mha_chain_cfg_t *cfg)
{
    return cfg->wn.enabled || cfg->nr.enabled || cfg->bands.enabled
        || cfg->coh.enabled || cfg->fshift.enabled;
}

/* the fftfb band table is shared: the WDRC stage needs it for the band
 * powers, the coherence stage for the weights and the bin ranges */
static int chain_needs_fftfb(const mha_chain_cfg_t *cfg)
{
    return cfg->bands.enabled || cfg->coh.enabled;
}

static int chain_needs_beam(const mha_chain_cfg_t *cfg)
{
    return cfg->beam.enabled;
}

static unsigned chain_nbins(const mha_chain_cfg_t *cfg)
{
    return chain_needs_fft(cfg) ? cfg->fft.fftlen / 2u + 1u : 0u;
}

static size_t chain_layout(const mha_chain_cfg_t *cfg, size_t sz[L_COUNT])
{
    unsigned ch = cfg->channels;
    unsigned nbins = chain_nbins(cfg);
    unsigned maxb = cfg->max_block;
    unsigned bands = chain_needs_fftfb(cfg) ? cfg->bands.nbands : 0u;
    int i;

    for (i = 0; i < L_COUNT; i++) sz[i] = 0;

    sz[L_INST] = sizeof(struct mha_chain);

    if (cfg->hpf.enabled)
        sz[L_HPF] = iir_memsize(ch, 2u, 2u);
    if (cfg->comp.enabled)
        sz[L_COMP] = dc_simple_memsize(cfg->beam.enabled ? cfg->input_channels
                                                         : ch,
                                       maxb);

    if (cfg->afc.enabled)
        sz[L_AFC] = afc_memsize(ch, cfg->fft.fragsize ? cfg->fft.fragsize : maxb,
                                cfg->afc.ntaps, (int)cfg->afc.d_forward,
                                (int)cfg->afc.d_roundtrip,
                                (int)cfg->afc.d_update);

    if (chain_needs_fft(cfg))
        sz[L_STFT] = stft_memsize(ch, cfg->fft.fftlen, cfg->fft.wndlen,
                                  cfg->fft.fragsize ? cfg->fft.fragsize : maxb);

    if (cfg->wn.enabled)
        sz[L_WN] = wn_memsize(nbins, ch);

    if (cfg->nr.enabled) {
        sz[L_NPEST] = npest_memsize(nbins, ch);
        sz[L_NSC] = nsc_memsize(ch, cfg->fft.fftlen);
    }

    if (cfg->bands.enabled || cfg->coh.enabled)
        sz[L_FFTFB] = fftfb_memsize(nbins, cfg->bands.nbands);

    if (cfg->coh.enabled)
        sz[L_COH] = coherence_memsize(cfg->bands.nbands, cfg->coh.delay_blocks);

    if (cfg->fshift.enabled)
        sz[L_FSHIFT] = fshift_memsize();

    if (cfg->bands.enabled) {
        sz[L_MBAND] = mband_burn_memsize(cfg->bands.nbands, ch);
        /* the compression rule runs at the block rate on bands*channels
         * "channels" (one value per band), so its channel count is
         * bands*channels */
        /* table_len 0 means "unity prescription", which is still a one-entry
         * table; the layout and init must agree on that number */
        /* the compression rule needs at least a 2-point table */
        sz[L_DC_MB] = dc_memsize(bands * ch,
                                 cfg->bands.table_len ? cfg->bands.table_len
                                                      : 2u);
        sz[L_GTAB] = cfg->bands.table_len
                   ? (size_t)bands * ch * cfg->bands.table_len * sizeof(float)
                   : 0u;
    }

    if (cfg->lim.enabled)
        sz[L_LIM] = softclip_memsize(ch);

    /* unity pre-gain per channel (live gain control) */
    sz[L_GAIN] = gain_memsize(ch);

    /* working buffers: fbuf + beam_buf + sre/sim + lvl/cout/gains + flags */
    {
        size_t floats = (size_t)ch * maxb                     /* fbuf      */
                      + (size_t)cfg->input_channels * maxb    /* inbuf     */
                      + (size_t)cfg->beam.n_adm * maxb        /* beam_buf  */
                      + 2u * (size_t)ch * nbins               /* sre, sim  */
                      + 3u * (size_t)bands * ch               /* lvl etc   */
                      + 2u * ch                               /* det/quot  */
                      + (size_t)ch;                           /* det_u     */
        sz[L_BUF] = floats * sizeof(float) + ch * sizeof(unsigned)
                  + (size_t)bands * ch * sizeof(float)        /* band gain */
                  + 64u;
    }

    if (chain_needs_beam(cfg)) {
        /* adm instance (coefficients are caller-supplied) */
        sz[L_BEAM] = adm_memsize(cfg->beam.n_adm, cfg->beam.lp_order,
                                 cfg->beam.decomb_order, (float)cfg->srate,
                                 cfg->beam.dist_m);
        if (cfg->beam.wind_guard) {
            unsigned fl = cfg->fft.fftlen ? cfg->fft.fftlen : 256u;
            unsigned ic = cfg->input_channels;
            sz[L_STFT_DET] = stft_memsize(ic, fl, fl, fl / 2u);
            sz[L_WN_DET] = wn_memsize(fl / 2u + 1u, ic);
            sz[L_BUF_DET] = (size_t)2u * ic * (fl / 2u + 1u) * sizeof(float)
                          + ic * (sizeof(float) + sizeof(unsigned)) + 64u;
        }
    }
    return 0;
}

static size_t chain_total(const size_t sz[L_COUNT])
{
    size_t total = 0;
    int i;
    for (i = 0; i < L_COUNT; i++)
        total += (sz[i] + 7u) & ~(size_t)7u;
    return total + 64u;
}

size_t mha_chain_memsize(const mha_chain_cfg_t *cfg)
{
    size_t sz[L_COUNT];
    if (!cfg || cfg->channels == 0 || cfg->max_block == 0) return 0;
    if (cfg->input_channels == 0) return 0;
    if (chain_needs_beam(cfg) && cfg->beam.n_adm == 0) return 0;
    /* the coherence stage is strictly binaural, like the plugin */
    if (cfg->coh.enabled && cfg->channels != 2) return 0;
    chain_layout(cfg, sz);
    return chain_total(sz);
}

size_t mha_chain_arena_memsize(const mha_chain_cfg_t *cfg)
{
    size_t total = 0;
    if (!cfg) return 64u;
    if (chain_needs_fft(cfg))
        total += stft_arena_memsize(cfg->fft.fftlen);
    if (cfg->nr.enabled)
        total += nsc_arena_memsize(cfg->fft.fftlen);
    if (cfg->beam.enabled && cfg->beam.wind_guard) {
        unsigned fl = cfg->fft.fftlen ? cfg->fft.fftlen : 256u;
        total += stft_arena_memsize(fl);
    }
    /* each FFT owner gets its own sub-arena: kissfft plan allocations reset
     * the arena, so sharing one would wipe the other's plan */
    return total + 192u;
}

void mha_chain_cfg_default(mha_chain_cfg_t *cfg,
                           unsigned input_channels, unsigned channels,
                           unsigned srate, unsigned max_block)
{
    memset(cfg, 0, sizeof(*cfg));
    cfg->input_channels = input_channels;
    cfg->channels = channels;
    cfg->srate = srate;
    cfg->max_block = max_block;

    cfg->beam.enabled = 0;
    cfg->beam.n_adm = channels;
    cfg->beam.dist_m[0] = 0.0149f;
    cfg->beam.dist_m[1] = 0.0149f;
    cfg->beam.lp_order = 64;
    cfg->beam.decomb_order = 64;
    cfg->beam.tau_beta[0] = cfg->beam.tau_beta[1] = 50e-3f;
    cfg->beam.mu_beta[0] = cfg->beam.mu_beta[1] = 1e-4f;
    cfg->beam.bypass = 0;
    cfg->beam.beta = -1.0f;
    cfg->beam.adaptation_ratio = 1;

    cfg->pa_per_unit = 1.0f;
    cfg->hpf.enabled = 0;
    cfg->hpf.fc_hz = 20.0f;
    cfg->comp.enabled = 0;

    cfg->afc.enabled = 0;
    cfg->afc.ntaps = 64;
    cfg->afc.d_forward = 96;
    cfg->afc.d_roundtrip = 0;
    cfg->afc.d_update = 0;
    cfg->afc.stepsize = 0.01f;
    /* the plugin default is 1e-20, which divides by ~0 during digital silence
     * and makes the taps diverge; the chain keeps an absolute floor */
    cfg->afc.min_const = 1e-6f;
    cfg->afc.blocks_no_update = 4;

    /* Latency budget: the STFT round trip delays by hop = fftlen/2 samples
     * (measured), and a hearing aid has to stay under ~10 ms or the wearer
     * hears their own voice boomy and lips fall out of sync.  Pick the
     * largest power-of-two window that keeps hop <= 8 ms:
     *   16 kHz -> 256 (hop 128 = 8.0 ms), 32/48 kHz -> 512 (hop 256 = 5.3 ms).
     * Cfgs that want more frequency resolution can override, but the default
     * must be a compliant one. */
    {
        unsigned fl = (srate >= 32000u) ? 512u : 256u;
        cfg->fft.fftlen = fl;
        cfg->fft.wndlen = fl;
        cfg->fft.fragsize = fl / 2u;
        if (cfg->fft.fragsize > max_block) cfg->fft.fragsize = max_block;
    }
    cfg->fft.wnd_exp = 0.5f;
    cfg->fft.wnd_pos = 0.5f;

    cfg->wn.enabled = 0;
    cfg->wn.tau_s = 1.0f;
    cfg->wn.cutoff_hz = 500.0f;
    cfg->wn.threshold_db = -1.0f;

    cfg->nr.enabled = 0;
    cfg->nr.alpha_ph1mean = 0.9f;
    cfg->nr.alpha_psd = 0.8f;
    cfg->nr.prior_q = 0.5f;
    cfg->nr.xi_opt_db = 15.0f;
    cfg->nr.xi_min_db = -27.0f;
    cfg->nr.gain_min_db = -17.0f;
    cfg->nr.f0_low = 70.0f;
    cfg->nr.f0_high = 300.0f;
    cfg->nr.delta_pitch = 2.0f;
    cfg->nr.lambda_thresh = 0.2f;
    cfg->nr.alpha_pitch = 0.15f;
    cfg->nr.beta_const = 0.96f;
    cfg->nr.kappa_const = 0.2886f;
    cfg->nr.spp_prior_q = 0.5f;
    cfg->nr.spp_xi_opt_db = 15.0f;

    cfg->bands.enabled = 0;
    cfg->bands.nbands = 2;
    cfg->bands.fc_hz[0] = 500.0f;
    cfg->bands.fc_hz[1] = 2000.0f;
    cfg->bands.mpo_stage = 0;
    cfg->bands.fb_hz = 1000.0f;
    cfg->bands.drain_db = 0.0f;
    cfg->bands.conflux_db = -120.0f;
    cfg->bands.maxgain_db = 40.0f;
    cfg->bands.mpo_db = 120.0f;
    cfg->bands.taugain_s = 0.2f;
    cfg->bands.fftfb_plateau = 0.0f;
    cfg->bands.fftfb_normalize = 0;
    /* no prescription by default: unity gain until a fitting is installed */
    cfg->bands.gain_table_db = NULL;
    cfg->bands.table_len = 0;
    cfg->bands.gt_min_db = 0.0f;
    cfg->bands.gt_step_db = 5.0f;
    cfg->bands.gt_log_interp = 0;
    cfg->bands.dc_tau_rms = 0.01f;
    cfg->bands.dc_tau_attack = 0.005f;
    cfg->bands.dc_tau_decay = 0.02f;
    cfg->bands.dc_level_offset = 0.0f;

    cfg->lim.enabled = 0;
    cfg->lim.tau_attack = 0.002f;
    cfg->lim.tau_decay = 0.005f;
    cfg->lim.start_db = 100.0f;
    cfg->lim.slope_db = 0.5f;

    /* coherence filter: plugin defaults (tau 0.04 s, alpha 1, mapping [0 1],
     * average ipd, no limit, no invert, no ltg, staticgain 0, delay 0) */
    cfg->coh.enabled = 0;
    cfg->coh.tau_s = 0.04f;
    cfg->coh.tau_periods = 0;
    cfg->coh.alpha = 1.0f;
    cfg->coh.limit_db = 0.0f;
    cfg->coh.mapping_min = 0.0f;
    cfg->coh.mapping_max = 1.0f;
    cfg->coh.avg_ipd = 1;
    cfg->coh.invert = 0;
    cfg->coh.ltg_comp = 0;
    cfg->coh.ltg_tau_s = 1.0f;
    cfg->coh.staticgain_db = 0.0f;
    cfg->coh.delay_blocks = 0;

    /* fshift: plugin defaults (fmin 4000 Hz, fmax 16000 Hz — clamped to
     * srate/2 at init, df 40 Hz) */
    cfg->fshift.enabled = 0;
    cfg->fshift.fmin = 4000.0f;
    cfg->fshift.fmax = 16000.0f;
    cfg->fshift.df = 40.0f;
}

/* ---- construction ------------------------------------------------------ */

int mha_chain_init(void *mem, size_t bytes, mha_chain_t **c,
                   void *arena, size_t arena_bytes,
                   const mha_chain_cfg_t *cfg)
{
    struct mha_chain *s;
    size_t sz[L_COUNT];
    size_t need;
    uint8_t *p;
    unsigned ch = cfg->channels;
    unsigned nbins, bands;
    unsigned k;

    if (!mem || !c || !cfg) return MHAPORT_EINVAL;
    need = mha_chain_memsize(cfg);
    if (!need || bytes < need) return MHAPORT_ENOMEM;
    if (chain_needs_fft(cfg) && (!arena || arena_bytes < mha_chain_arena_memsize(cfg)))
        return MHAPORT_ENOMEM;

    memset(mem, 0, need);
    chain_layout(cfg, sz);
    nbins = chain_nbins(cfg);
    bands = chain_needs_fftfb(cfg) ? cfg->bands.nbands : 0u;

    p = (uint8_t *)mem;
    s = (struct mha_chain *)p;
    p += (sz[L_INST] + 7u) & ~(size_t)7u;
    s->input_channels = cfg->input_channels;
    s->channels = ch;
    s->srate = cfg->srate;
    s->max_block = cfg->max_block;
    s->nbins = nbins;
    s->bands = bands;
    s->hop = cfg->fft.fragsize ? cfg->fft.fragsize : cfg->max_block;
    s->afc_ntaps = cfg->afc.ntaps;
    s->mpo_stage = cfg->bands.mpo_stage;
    s->fftlen = cfg->fft.fftlen;
    s->pa_per_unit = cfg->pa_per_unit > 0.0f ? cfg->pa_per_unit : 1.0f;
    s->out_peak = 0.0f;

#define TAKE_MEM(idx, memvar)                               \
    do {                                                    \
        p = (uint8_t *)(((uintptr_t)p + 7u) & ~(uintptr_t)7); \
        memvar = p;                                         \
        p += (sz[idx] + 7u) & ~(size_t)7u;                   \
    } while (0)

    if (cfg->hpf.enabled) {
        uint8_t *m;
        float fc = cfg->hpf.fc_hz > 0.0f ? cfg->hpf.fc_hz : 20.0f;
        float R = 1.0f - 2.0f * (float)M_PI * fc / (float)cfg->srate;
        float A[2] = { 1.0f, -R };
        float B[2] = { 1.0f, -1.0f };
        if (R < 0.0f) R = 0.0f;
        A[1] = -R;
        TAKE_MEM(L_HPF, m);
        if (iir_init_inplace(m, sz[L_HPF], &s->hpf,
                             cfg->beam.enabled ? cfg->input_channels : ch, 2u, 2u))
            return MHAPORT_EINVAL;
        if (iir_set_coeffs(s->hpf, A, 2u, B, 2u)) return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_HPF;
    }
    if (cfg->comp.enabled) {
        uint8_t *m;
        TAKE_MEM(L_COMP, m);
        if (dc_simple_init_inplace(m, sz[L_COMP], &s->comp,
                                   cfg->beam.enabled ? cfg->input_channels : ch,
                                   (float)cfg->srate, cfg->max_block))
            return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_COMP;
    }
    if (cfg->afc.enabled) {
        unsigned frm = cfg->fft.fragsize ? cfg->fft.fragsize : cfg->max_block;
        uint8_t *m;
        TAKE_MEM(L_AFC, m);
        if (afc_init(m, sz[L_AFC], &s->afc, ch, frm, cfg->afc.ntaps,
                     cfg->afc.stepsize, cfg->afc.min_const,
                     cfg->afc.blocks_no_update,
                     (int)cfg->afc.d_forward, (int)cfg->afc.d_roundtrip,
                     (int)cfg->afc.d_update, 0))
            return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_AFC;
    }
    if (chain_needs_fft(cfg)) {
        void *ar = arena;
        unsigned hop = cfg->fft.fragsize ? cfg->fft.fragsize : cfg->max_block;
        uint8_t *m;
        TAKE_MEM(L_STFT, m);
        if (stft_init(m, sz[L_STFT], &s->stft, ar,
                      stft_arena_memsize(cfg->fft.fftlen), ch,
                      cfg->fft.fftlen, cfg->fft.wndlen, hop,
                      STFT_WND_HANN, cfg->fft.wnd_exp, cfg->fft.wnd_pos))
            return MHAPORT_EINVAL;
        /* next FFT owner gets its own slice, offset past the stft plans */
        ar = (uint8_t *)arena + stft_arena_memsize(cfg->fft.fftlen);
    }
    if (cfg->wn.enabled) {
        unsigned hop = cfg->fft.fragsize ? cfg->fft.fragsize : cfg->max_block;
        uint8_t *m;
        TAKE_MEM(L_WN, m);
        if (wn_init(m, sz[L_WN], &s->wn, nbins, ch, hop,
                    (float)cfg->srate, cfg->fft.fftlen, cfg->wn.tau_s,
                    cfg->wn.cutoff_hz, cfg->wn.threshold_db))
            return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_WINDNOISE;
    }
    if (cfg->nr.enabled) {
        void *ar = (void *)((uint8_t *)arena
                            + stft_arena_memsize(cfg->fft.fftlen));
        size_t arsz = nsc_arena_memsize(cfg->fft.fftlen);
        uint8_t *m;
        TAKE_MEM(L_NPEST, m);
        if (npest_init(m, sz[L_NPEST], &s->npest, nbins, ch,
                       cfg->nr.alpha_ph1mean, cfg->nr.alpha_psd,
                       cfg->nr.prior_q, cfg->nr.xi_opt_db))
            return MHAPORT_EINVAL;
        uint8_t *mn;
        TAKE_MEM(L_NSC, mn);
        if (nsc_init(mn, sz[L_NSC], &s->nsc, ar, arsz, ch,
                     cfg->fft.fftlen, (float)cfg->srate,
                     cfg->nr.xi_min_db, cfg->nr.f0_low, cfg->nr.f0_high,
                     cfg->nr.delta_pitch, cfg->nr.lambda_thresh,
                     cfg->nr.alpha_pitch, cfg->nr.beta_const,
                     cfg->nr.kappa_const, cfg->nr.gain_min_db,
                     nsc_win_f0, 8, nsc_alpha_vals, 3, nsc_alpha_lims, 2,
                     cfg->nr.spp_prior_q, cfg->nr.spp_xi_opt_db))
            return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_NOISE_RED;
    }
    if (chain_needs_fftfb(cfg)) {
        uint8_t *m;
        TAKE_MEM(L_FFTFB, m);
        if (fftfb_init(m, sz[L_FFTFB], &s->fftfb, cfg->fft.fftlen,
                       (float)cfg->srate, cfg->bands.fc_hz, cfg->bands.nbands,
                       FFTFB_FTYPE_CENTER, FFTFB_SCALE_LINEAR,
                       FFTFB_SHAPE_HANNING, cfg->bands.fftfb_plateau,
                       cfg->bands.fftfb_normalize))
            return MHAPORT_EINVAL;
    }
    if (cfg->coh.enabled) {
        uint8_t *m;
        /* band centre frequencies, for the tau-in-periods option */
        float f0[MHA_CHAIN_MAX_BANDS];
        const fftfb_band_t *bt = fftfb_bands(s->fftfb);
        for (k = 0; k < cfg->bands.nbands; k++) f0[k] = bt[k].cf;
        TAKE_MEM(L_COH, m);
        if (coherence_init(m, sz[L_COH], &s->coh, cfg->bands.nbands,
                           (float)cfg->srate
                           / (float)(cfg->fft.fragsize ? cfg->fft.fragsize
                                                       : cfg->max_block),
                           cfg->coh.tau_s, cfg->coh.tau_periods, f0,
                           cfg->coh.alpha, cfg->coh.limit_db,
                           cfg->coh.mapping_min, cfg->coh.mapping_max,
                           cfg->coh.avg_ipd, cfg->coh.invert,
                           cfg->coh.ltg_comp, cfg->coh.ltg_tau_s,
                           cfg->coh.staticgain_db, cfg->coh.delay_blocks))
            return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_COHERENCE;
    }
    if (cfg->fshift.enabled) {
        uint8_t *m;
        TAKE_MEM(L_FSHIFT, m);
        if (fshift_init_inplace(m, sz[L_FSHIFT], &s->fshift,
                                cfg->fshift.fmin, cfg->fshift.fmax,
                                cfg->fshift.df, cfg->fft.fftlen, nbins,
                                cfg->fft.fragsize ? cfg->fft.fragsize
                                                  : cfg->max_block,
                                (float)cfg->srate, ch))
            return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_FSHIFT;
    }
    if (cfg->bands.enabled) {
        uint8_t *m;
        TAKE_MEM(L_MBAND, m);
        {
            float fb = cfg->bands.fb_hz, drain = cfg->bands.drain_db;
            float conflux = cfg->bands.conflux_db;
            float maxg = cfg->bands.maxgain_db, mpo = cfg->bands.mpo_db;
            float blk_rate = (float)cfg->srate
                           / (float)(cfg->fft.fragsize ? cfg->fft.fragsize
                                                       : cfg->max_block);
            if (mband_burn_init(m, sz[L_MBAND], &s->mband,
                                cfg->bands.fc_hz, bands, ch,
                                &fb, &drain, &conflux, &maxg, &mpo, 1,
                                cfg->bands.taugain_s, blk_rate, 0))
                return MHAPORT_EINVAL;
        }
        /* ---- the WDRC rule itself: dc, driven at the block rate with one
         * measurement channel per (band, audio channel) ---- */
        {
            uint8_t *m;
            size_t i, n;
            float blk_rate = (float)cfg->srate
                           / (float)(cfg->fft.fragsize ? cfg->fft.fragsize
                                                       : cfg->max_block);
            TAKE_MEM(L_DC_MB, m);
            if (dc_init(m, sz[L_DC_MB], &s->dc_band, bands * ch,
                        cfg->bands.table_len ? cfg->bands.table_len : 2u,
                        blk_rate))
                return MHAPORT_EINVAL;
            s->gt_len = cfg->bands.table_len;
            if (s->gt_len) {
                float tau_r = cfg->bands.dc_tau_rms;
                float tau_a = cfg->bands.dc_tau_attack;
                float tau_d = cfg->bands.dc_tau_decay;
                float off = cfg->bands.dc_level_offset;
                if (s->gt_len > MHA_CHAIN_MAX_GAIN_POINTS) return MHAPORT_EINVAL;
                TAKE_MEM(L_GTAB, m);
                s->gtab = (float *)m;
                memcpy(s->gtab, cfg->bands.gain_table_db,
                       (size_t)bands * ch * s->gt_len * sizeof(float));
                for (i = 0; i < (size_t)bands * ch; i++) {
                    if (dc_set_table(s->dc_band, (unsigned)i, s->gtab + i * s->gt_len,
                                     s->gt_len, cfg->bands.gt_min_db,
                                     cfg->bands.gt_step_db,
                                     cfg->bands.gt_log_interp))
                        return MHAPORT_EINVAL;
                }
                if (dc_set_filters(s->dc_band, &tau_r, &tau_a, &tau_d, &off, 1))
                    return MHAPORT_EINVAL;
                /* seed the level trackers to 65 dB SPL (dc_t's own start
                 * value) -- without it the first block measures silence and
                 * the compressor mutes the session start */
                dc_reset_state(s->dc_band);
                n = (size_t)bands * ch;
                for (i = 0; i < n; i++) { /* keep buffers in scope */ }
            } else {
                /* unity prescription: 0 dB gain at every level */
                static const float unity[2] = { 0.0f, 0.0f };
                float tau_r = 0.01f, tau_a = 0.005f, tau_d = 0.02f, off = 0.0f;
                for (i = 0; i < (size_t)bands * ch; i++)
                    if (dc_set_table(s->dc_band, (unsigned)i, unity, 2u, 0.0f, 60.0f, 0))
                        return MHAPORT_EINVAL;
                if (dc_set_filters(s->dc_band, &tau_r, &tau_a, &tau_d, &off, 1))
                    return MHAPORT_EINVAL;
                dc_reset_state(s->dc_band);
            }
        }
        s->enabled |= 1u << MHA_STAGE_BANDS;
    }
    if (cfg->lim.enabled) {
        uint8_t *m;
        TAKE_MEM(L_LIM, m);
        if (softclip_init_inplace(m, sz[L_LIM], &s->lim, ch,
                                  (float)cfg->srate))
            return MHAPORT_EINVAL;
        if (softclip_set_params(s->lim, cfg->lim.tau_attack, cfg->lim.tau_decay,
                                cfg->lim.start_db, cfg->lim.slope_db))
            return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_LIMITER;
    }
    {
        uint8_t *m;
        TAKE_MEM(L_GAIN, m);
        if (gain_init_inplace(m, sz[L_GAIN], &s->pre, ch)) return MHAPORT_EINVAL;
    }

    /* working buffers out of L_BUF */
    {
        uint8_t *b;
        TAKE_MEM(L_BUF, b);
        s->fbuf = (float *)b;
        b += (size_t)ch * cfg->max_block * sizeof(float);
        s->inbuf = (float *)b;
        b += (size_t)cfg->input_channels * cfg->max_block * sizeof(float);
        s->beam_buf = (float *)b;
        b += (size_t)cfg->beam.n_adm * cfg->max_block * sizeof(float);
        s->sre = (float *)b; b += (size_t)ch * nbins * sizeof(float);
        s->sim = (float *)b; b += (size_t)ch * nbins * sizeof(float);
        s->lvl = (float *)b; b += (size_t)bands * ch * sizeof(float);
        s->cout = (float *)b; b += (size_t)bands * ch * sizeof(float);
        s->gains = (float *)b; b += (size_t)bands * ch * sizeof(float);
        b = (uint8_t *)(((uintptr_t)b + 7u) & ~(uintptr_t)7);
        s->det_f = (float *)b; b += ch * sizeof(float);
        s->quot_f = (float *)b; b += ch * sizeof(float);
        s->band_gain_db = (float *)b; b += (size_t)bands * ch * sizeof(float);
        b = (uint8_t *)(((uintptr_t)b + 3u) & ~(uintptr_t)3);
        s->det_u = (unsigned *)b;
        for (k = 0; k < ch; k++) s->det_u[k] = 0u;
        for (k = 0; k < (size_t)bands * ch; k++) s->band_gain_db[k] = 0.0f;
    }

    if (chain_needs_beam(cfg)) {
        uint8_t *m;
        s->beam_front = cfg->beam.front_ch;
        s->beam_rear = cfg->beam.rear_ch;
        s->beam_bypass = cfg->beam.bypass;
        s->beam_beta = cfg->beam.beta;
        s->beam_ratio = cfg->beam.adaptation_ratio;
        if (!cfg->beam.front_ch || !cfg->beam.rear_ch ||
            !cfg->beam.lp_fir || !cfg->beam.decomb_fir)
            return MHAPORT_EINVAL;
        TAKE_MEM(L_BEAM, m);
        if (adm_init(m, sz[L_BEAM], &s->beam, cfg->beam.n_adm,
                     (float)cfg->srate, cfg->beam.dist_m,
                     cfg->beam.lp_fir, cfg->beam.lp_order,
                     cfg->beam.decomb_fir, cfg->beam.decomb_order,
                     cfg->beam.tau_beta, cfg->beam.mu_beta))
            return MHAPORT_EINVAL;
        s->enabled |= 1u << MHA_STAGE_BEAM;
        if (cfg->beam.wind_guard) {
            unsigned fl = cfg->fft.fftlen ? cfg->fft.fftlen : 256u;
            unsigned ic = cfg->input_channels;
            unsigned nb = fl / 2u + 1u;
            void *ar;
            uint8_t *m;
            /* its own arena slice: kissfft plan allocation resets the arena */
            ar = (uint8_t *)arena + mha_chain_arena_memsize(cfg)
                 - 192u - stft_arena_memsize(fl);
            TAKE_MEM(L_STFT_DET, m);
            if (stft_init(m, sz[L_STFT_DET], &s->stft_det, ar,
                          stft_arena_memsize(fl), ic, fl, fl, fl / 2u,
                          STFT_WND_HANN, 0.5f, 0.5f))
                return MHAPORT_EINVAL;
            TAKE_MEM(L_WN_DET, m);
            if (wn_init(m, sz[L_WN_DET], &s->wn_det, nb, ic, fl / 2u,
                        (float)cfg->srate, fl, cfg->beam.wind_tau_s,
                        cfg->beam.wind_cutoff_hz, cfg->beam.wind_threshold_db))
                return MHAPORT_EINVAL;
            TAKE_MEM(L_BUF_DET, m);
            s->dre = (float *)m; m += (size_t)ic * nb * sizeof(float);
            s->dim = (float *)m; m += (size_t)ic * nb * sizeof(float);
            s->quot_in = (float *)m; m += ic * sizeof(float);
            s->det_in = (unsigned *)m;
            s->wind_guard = 1;
        }
    }
#undef TAKE_MEM

    *c = s;
    return MHAPORT_OK;
}

/* ---- runtime switches -------------------------------------------------- */
int mha_chain_set_enabled(mha_chain_t *c, mha_stage_t stage, int on)
{
    if (!c || stage >= MHA_STAGE_COUNT) return MHAPORT_EINVAL;
    /* the instance must exist to be switched on */
    switch (stage) {
    case MHA_STAGE_BEAM:       if (!c->beam) return MHAPORT_EINVAL; break;
    case MHA_STAGE_HPF:        if (!c->hpf) return MHAPORT_EINVAL; break;
    case MHA_STAGE_COMP:       if (!c->comp) return MHAPORT_EINVAL; break;
    case MHA_STAGE_AFC:        if (!c->afc) return MHAPORT_EINVAL; break;
    case MHA_STAGE_WINDNOISE:  if (!c->wn) return MHAPORT_EINVAL; break;
    case MHA_STAGE_COHERENCE:  if (!c->coh) return MHAPORT_EINVAL; break;
    case MHA_STAGE_NOISE_RED:  if (!c->nsc) return MHAPORT_EINVAL; break;
    case MHA_STAGE_BANDS:      if (!c->fftfb) return MHAPORT_EINVAL; break;
    case MHA_STAGE_FSHIFT:     if (!c->fshift) return MHAPORT_EINVAL; break;
    case MHA_STAGE_LIMITER:    if (!c->lim) return MHAPORT_EINVAL; break;
    default: break;
    }
    if (on) c->enabled |= 1u << stage;
    else    c->enabled &= ~(1u << stage);
    return MHAPORT_OK;
}

int mha_chain_enabled(const mha_chain_t *c, mha_stage_t stage)
{
    if (!c || stage >= MHA_STAGE_COUNT) return 0;
    return (c->enabled >> stage) & 1u;
}

void mha_chain_reset(mha_chain_t *c)
{
    if (!c) return;
    c->out_peak = 0.0f;
    if (c->afc) afc_reset(c->afc);
    if (c->comp) dc_simple_reset_state(c->comp);
    if (c->hpf) iir_reset_state(c->hpf);
    /* stft / wn / npest / nsc / mband keep running state by design; a full
     * re-init is the caller's mha_chain_init() path */
}

int mha_chain_set_gain_db(mha_chain_t *c, const float *gain_db)
{
    if (!c || !gain_db || !c->pre) return MHAPORT_EINVAL;
    /* gain_set_gains takes n entries (1 = broadcast) */
    return gain_set_gains(c->pre, gain_db, c->channels);
}

int mha_chain_set_gain_table(mha_chain_t *c, const float *gain_table_db,
                             unsigned table_len)
{
    unsigned i;
    if (!c || !c->dc_band) return MHAPORT_EINVAL;
    if (table_len != c->gt_len) return MHAPORT_EINVAL;
    if (table_len == 0) return MHAPORT_OK;
    if (!gain_table_db) return MHAPORT_EINVAL;
    memcpy(c->gtab, gain_table_db,
           (size_t)c->bands * c->channels * table_len * sizeof(float));
    for (i = 0; i < c->bands * c->channels; i++)
        if (dc_set_table(c->dc_band, i, c->gtab + (size_t)i * table_len, table_len,
                         /* grid params are re-applied by the caller's cfg
                          * copy; keep the ones in use */ 0.0f, 5.0f, 0))
            return MHAPORT_EINVAL;
    dc_reset_state(c->dc_band);
    return MHAPORT_OK;
}

int mha_chain_set_band_gains_db(mha_chain_t *c, const float *gain_db)
{
    unsigned i, n;
    if (!c || !gain_db || !c->band_gain_db) return MHAPORT_EINVAL;
    n = c->bands * c->channels;
    for (i = 0; i < n; i++) c->band_gain_db[i] = gain_db[i];
    return MHAPORT_OK;
}

const float *mha_chain_wind_quotient(const mha_chain_t *c)
{ return c ? c->quot_f : NULL; }
const unsigned *mha_chain_wind_detected(const mha_chain_t *c)
{ return c ? c->det_u : NULL; }
const float *mha_chain_coh_rlp(const mha_chain_t *c)
{ return c && c->coh ? coherence_coh_rlp(c->coh) : NULL; }
const float *mha_chain_coh_c(const mha_chain_t *c)
{ return c && c->coh ? coherence_coh_c(c->coh) : NULL; }
float mha_chain_out_peak(const mha_chain_t *c) { return c ? c->out_peak : 0.0f; }
unsigned mha_chain_nfc_count(const mha_chain_t *c)
{ return c ? c->nfc_sanitized : 0u; }
unsigned mha_chain_afc_recoveries(const mha_chain_t *c)
{ return c ? c->afc_recoveries : 0u; }

/* ---- processing -------------------------------------------------------- */
void mha_chain_process(mha_chain_t *c, const float *in, float *out,
                       unsigned frames)
{
    unsigned ch, k;
    unsigned hop;
    float peak = 0.0f;

    if (!c || !in || !out || frames == 0) return;
    if (frames > c->max_block) frames = c->max_block;

    /* ---- front of the chain -------------------------------------------------
     * Order matters (see mha_chain.h): anti-DC and wind detection are
     * microphone-domain operations and must happen before anything adaptive;
     * the beamformer turns input_channels into working channels; the caller's
     * unit is converted to pascal only after that, once, so every level-based
     * stage sees the same calibrated domain.
     */
    {
        unsigned ic = c->input_channels;
        int beam_on = mha_chain_enabled(c, MHA_STAGE_BEAM) && c->beam;
        int comp_on = mha_chain_enabled(c, MHA_STAGE_COMP) && c->comp;
        int hpf_on = mha_chain_enabled(c, MHA_STAGE_HPF) && c->hpf;

        if (beam_on) {
            /* 1. microphone signals, unmodified */
            for (k = 0; k < frames * ic; k++) c->inbuf[k] = in[k];

            /* 2. anti-DC per microphone, before anything that measures or
             *    differentiates the signals */
            if (hpf_on) iir_process(c->hpf, c->inbuf, frames);

            /* 3. broadband level normalisation (compression rule) */
            if (comp_on) dc_simple_process(c->comp, c->inbuf, frames);

            /* 3. wind detection on the microphones (control only, no
             *    resynthesis, therefore no extra audio latency) */
            if (c->wind_guard && c->wn_det) {
                unsigned hop2 = c->hop ? c->hop : 128u, kk;
                for (kk = 0; kk < frames; kk += hop2) {
                    unsigned n2 = frames - kk;
                    if (n2 > hop2) n2 = hop2;
                    if (n2 < hop2)
                        memset(c->inbuf + (size_t)(kk + n2) * ic, 0,
                               (size_t)(hop2 - n2) * ic * sizeof(float));
                    stft_wave2spec(c->stft_det,
                                   c->inbuf + (size_t)kk * ic, c->dre, c->dim);
                    wn_process(c->wn_det, c->dre, c->dim, c->det_in, c->quot_in);
                }
            }

            /* 4. spatial filtering, or omni fallback while wind is present */
            {
                unsigned i, windy = 0;
                if (c->wind_guard)
                    for (i = 0; i < ic; i++) windy |= c->det_in[i];
                if (windy) {
                    unsigned j;
                    for (j = 0; j < frames; j++)
                        for (i = 0; i < c->channels; i++)
                            c->fbuf[i + c->channels * j] =
                                c->inbuf[(i < ic ? i : 0u) + ic * j];
                } else {
                    adm_process(c->beam, c->inbuf, ic,
                                c->beam_front, c->beam_rear, c->fbuf, frames,
                                c->beam_bypass, c->beam_beta, c->beam_ratio);
                }
            }
        } else {
            /* no beamformer: map the caller's channels onto the working ones */
            unsigned n = c->channels < ic ? c->channels : ic;
            for (k = 0; k < frames; k++) {
                for (ch = 0; ch < n; ch++)
                    c->fbuf[ch + c->channels * k] = in[ch + ic * k];
                for (; ch < c->channels; ch++)
                    c->fbuf[ch + c->channels * k] = 0.0f;
            }
            if (hpf_on) iir_process(c->hpf, c->fbuf, frames);
            if (comp_on) dc_simple_process(c->comp, c->fbuf, frames);
        }
    }

    /* ---- unit conversion: caller unit -> pascal (the internal domain) ---- */
    if (c->pa_per_unit != 1.0f) {
        unsigned n = frames * c->channels;
        for (k = 0; k < n; k++) c->fbuf[k] *= c->pa_per_unit;
    }

    hop = c->hop;

    /* helper: zero-pad the tail of a sub-block to `hop` frames, because the
     * afc and stft instances were built for exactly `hop`. */
#ifndef PAD_TAIL
#define PAD_TAIL(base, n, frames_todo)                                        \
    do {                                                                      \
        if ((n) < (frames_todo)) {                                            \
            memset((base) + (size_t)(n) * c->channels, 0,                      \
                   (size_t)((frames_todo) - (n)) * c->channels * sizeof(float));\
        }                                                                     \
    } while (0)
#endif

    /* ---- AFC 1st half: prediction error -> delay -> forward path ---- */
    if (mha_chain_enabled(c, MHA_STAGE_AFC) && c->afc) {
        for (k = 0; k < frames; k += hop) {
            unsigned n = frames - k;
            float *blk = c->fbuf + (size_t)k * c->channels;
            if (n > hop) n = hop;
            if (n < hop) PAD_TAIL(c->fbuf, k + n, k + hop);
            afc_forward(c->afc, blk, blk);
        }
    }

    /* ---- frequency-domain block ----
     * Only entered when a frequency-domain stage is actually enabled: an
     * always-on STFT round trip is not transparent (window overlap-add adds
     * latency and shapes the signal), so an all-off chain must skip it to
     * stay a true passthrough. */
    if (c->stft && (mha_chain_enabled(c, MHA_STAGE_WINDNOISE)
                    || mha_chain_enabled(c, MHA_STAGE_COHERENCE)
                    || mha_chain_enabled(c, MHA_STAGE_NOISE_RED)
                    || mha_chain_enabled(c, MHA_STAGE_BANDS)
                    || mha_chain_enabled(c, MHA_STAGE_FSHIFT))) {
        hop = c->hop;
        for (k = 0; k < frames; k += hop) {
            unsigned n = frames - k;
            float *blk;
            if (n > hop) n = hop;
            blk = c->fbuf + (size_t)k * c->channels;
            if (n < hop) PAD_TAIL(c->fbuf, k + n, k + hop);
            stft_wave2spec(c->stft, blk, c->sre, c->sim);

            if (mha_chain_enabled(c, MHA_STAGE_WINDNOISE) && c->wn) {
                wn_process(c->wn, c->sre, c->sim, c->det_u, c->quot_f);
            }

            /* the binaural coherence filter: needs the band weights and is
             * strictly 2-channel (enforced at init) */
            if (mha_chain_enabled(c, MHA_STAGE_COHERENCE) && c->coh)
                coherence_process_spec(c->coh, c->sre, c->sim, c->nbins,
                                       c->fftfb);

            if (mha_chain_enabled(c, MHA_STAGE_NOISE_RED) && c->nsc) {
                npest_process(c->npest, c->sre, c->sim);
                nsc_process(c->nsc, c->sre, c->sim, npest_noise_pow(c->npest),
                            c->sre, c->sim);
            }

            if (mha_chain_enabled(c, MHA_STAGE_BANDS) && c->fftfb) {
                unsigned b, cc;
                mband_levels(c->fftfb, c->sre, c->sim, c->channels, c->lvl);
                /* WDRC: the compression rule maps the measured band level to
                 * the target band level; the gain is their ratio */
                memcpy(c->cout, c->lvl,
                       (size_t)c->bands * c->channels * sizeof(float));
                if (c->dc_band)
                    dc_process(c->dc_band, c->cout, 1);
                mband_gains_from_levels(c->lvl, c->cout, c->bands,
                                        c->channels, c->gains);
                for (b = 0; b < c->bands; b++)
                    for (cc = 0; cc < c->channels; cc++) {
                        unsigned i = cc + c->channels * b;
                        /* user trim on top of the prescription */
                        c->gains[i] *= (float)pow(10.0, c->band_gain_db[i] / 20.0);
                        /* MPO/drain stage only with real fitting data */
                        if (c->mpo_stage)
                            mband_burn(c->mband, c->gains, c->lvl, b, cc);
                    }
                mband_apply(c->fftfb, c->sre, c->sim, c->channels, c->gains,
                            c->sre, c->sim);
            }

            /* the frequency shifter runs last in the frequency block, after
             * the WDRC (ex17 order coh -> mbc -> fshift) */
            if (mha_chain_enabled(c, MHA_STAGE_FSHIFT) && c->fshift)
                fshift_process_spec(c->fshift, c->sre, c->sim);

            stft_spec2wave(c->stft, c->sre, c->sim, blk);
        }
    }

    /* ---- AFC 2nd half ---- */
    if (mha_chain_enabled(c, MHA_STAGE_AFC) && c->afc) {
        for (k = 0; k < frames; k += hop) {
            unsigned n = frames - k;
            if (n > hop) n = hop;
            /* output already holds the forward-path result; afc_backward
             * returns it unchanged and updates the estimate */
            afc_backward(c->afc, c->fbuf + (size_t)k * c->channels,
                         out + (size_t)k * c->channels);
            memcpy(c->fbuf + (size_t)k * c->channels,
                   out + (size_t)k * c->channels, (size_t)n * c->channels * sizeof(float));
            /* divergence valve (see the note above the function) */
            {
                const double *b = afc_taps(c->afc);
                size_t i, ntaps_n = (size_t)c->afc_ntaps * c->channels;
                int diverge = 0;
                for (i = 0; i < ntaps_n; i++) {
                    double v = b[i] < 0.0 ? -b[i] : b[i];
                    if (v > 1e3) { diverge = 1; break; }
                }
                if (diverge) {
                    afc_reset(c->afc);
                    c->afc_recoveries++;
                }
            }
        }
        /* the limiter/pre-gain below still apply: fall through with the
         * result already in fbuf */
    }

    /* ---- pre-gain (live volume control) ---- */
    gain_process(c->pre, c->fbuf, frames);

    /* ---- out: pascal -> caller unit ---- */
    if (c->pa_per_unit != 1.0f) {
        float inv = 1.0f / c->pa_per_unit;
        unsigned n = frames * c->channels;
        for (k = 0; k < n; k++) c->fbuf[k] *= inv;
    }

    /* ---- LIMITER: after the unit conversion, i.e. in the caller's
     * full-scale domain.  Output protection has to relate to the DAC/stream
     * full scale, not to pascal: the stage sees the same numbers the
     * framework will play out.  softclip's start_db is on openMHA's
     * 2e-5 Pa reference, so a full-scale threshold of X corresponds to
     * start_db = 20*log10(X/2e-5)  (0.6 FS -> 89.5 dB). ---- */
    if (mha_chain_enabled(c, MHA_STAGE_LIMITER) && c->lim)
        softclip_process(c->lim, c->fbuf, frames);
    for (k = 0; k < frames * c->channels; k++) {
        float v = c->fbuf[k];
        float a;
        /* non-finite guard: on the DSP a NaN/Inf that reaches a recursive
         * state (STFT history, filter state, AFC taps) never washes out, so
         * it is caught here instead of being passed to the framework */
        if (!(v == v) || v > 1e9f || v < -1e9f) {
            v = 0.0f;
            c->nfc_sanitized++;
        }
        a = v < 0.0f ? -v : v;
        if (a > peak) peak = a;
        out[k] = v;
    }
    if (peak > c->out_peak) c->out_peak = peak;
}
