/* mha_kernel_stream.c - stream_feature glue wiring the ported openMHA
 * kernels (gain / delay / iir / softclip / dc_simple / levelmeter) into the
 * Airoha AB159x DSP audio framework.
 *
 * Buffer layout (important on this framework):
 *   the framework hands out ONE BUFFER PER CHANNEL
 *   (stream_function_get_inout_buffer(para, ch+1)) and
 *   stream_function_get_output_size() is the PER-CHANNEL byte count.
 *   The ported kernels work on interleaved float (buf[ch + channels*k]), so
 *   this glue gathers planar -> interleaved before the chain and scatters
 *   interleaved -> planar afterwards.
 *
 * Units / calibration:
 *   openMHA plugins work in pascal (dB SPL = 20log10(pa*5e4)), while the DSP
 *   stream is normalised to +-1.0 full scale.  dc_simple, softclip and
 *   levelmeter are level based, so feeding full-scale samples straight in
 *   makes every threshold meaningless (this is why the first on-board test of
 *   dc_simple produced noise).  MHA_PA_PER_FS converts: with the default 1.0,
 *   1.0 FS reads as 94 dB SPL.  Set it to 10^(dB_SPL_at_FS/20)/5e4 for the
 *   real calibration, e.g. 6.31 for 110 dB SPL at full scale.
 *
 * No heap in the process path: every instance lives in the framework working
 * buffer declared by FUNCTION_MHA_KERNEL_MEMORY_SIZE.
 */
#include "dsp_sdk.h"
#include "dsp_feature_interface.h"
#include "mha_kernel_stream.h"
#include "gain_port.h"
#include "delay_port.h"
#include "iir_port.h"
#include "softclip_port.h"
#include "levelmeter_port.h"
#if MHA_KERNEL_ENABLE_DC_SIMPLE
#include "dc_simple_port.h"
#endif
#include <string.h>
#include <math.h>

/* ---- compile-time chain configuration ---------------------------------- */
/* dc_simple stays off: level-domain port needs the Pa calibration below to
 * be verified on hardware before it is safe to enable. */
#ifndef MHA_KERNEL_ENABLE_DC_SIMPLE
#define MHA_KERNEL_ENABLE_DC_SIMPLE 0
#endif

#define MHA_KERNEL_MAGIC        0x4D48414Bu  /* "MHAK" */
#define MHA_KERNEL_MAX_CHANNELS 2
#define MHA_KERNEL_MAX_BLOCK    512          /* max frames per process call */
#define MHA_KERNEL_SRATE        48000
#define MHA_KERNEL_IIR_LEN      3            /* biquad */
#define MHA_KERNEL_LM_TAU       0.01f        /* level meter ring = 480 frames */

/* full-scale sample -> pascal.  see "Units / calibration" above. */
volatile float g_mha_pa_per_fs = 1.0f;
/* runtime gain control (linear factor and dB), written by the CCNI handler */
volatile float g_mha_rt_gain_linear = 1.0f;
volatile float g_mha_rt_dB = 0.0f;

typedef struct {
    uint32_t     magic;
    uint32_t     channels;
    uint32_t     frames_cap;
    gain_t      *gain;
    delay_t     *delay;
    iir_t       *iir;
    softclip_t  *softclip;
    levelmeter_t *levelmeter;
#if MHA_KERNEL_ENABLE_DC_SIMPLE
    dc_simple_t *dc;
#endif
    float       *fbuf;
    float       *lmrms;
    float       *lmpeak;
} mha_inst_t;

/* active instance for runtime CCNI control (last initialized stream wins) */
static gain_t  *g_mha_rt_gain_inst = NULL;
static unsigned g_mha_rt_channels = 0;

/* ---- realtime control hooks (called from the CCNI handler) ------------- */
void mha_kernel_rt_set_gain(float gain_l, float gain_r)
{
    if (g_mha_rt_gain_inst) {
        float g[2] = { gain_l, gain_r };
        unsigned n = (g_mha_rt_channels == 1) ? 1u : 2u;
        gain_set_gains(g_mha_rt_gain_inst, g, n);
    }
}

/* ---- instance construction inside the framework working buffer --------- */
static void mha_kernel_setup(uint8_t *wb, unsigned ch)
{
    unsigned delays[2] = { 0, 0 };
    float identity_A[MHA_KERNEL_IIR_LEN] = { 1.0f, 0.0f, 0.0f };
    float identity_B[MHA_KERNEL_IIR_LEN] = { 1.0f, 0.0f, 0.0f };
    uint8_t *p;
    size_t sz;
    mha_inst_t *inst;

    memset(wb, 0, FUNCTION_MHA_KERNEL_MEMORY_SIZE);
    p = wb;
    inst = (mha_inst_t *)p;
    p += (sizeof(mha_inst_t) + 7u) & ~(size_t)7;

    sz = gain_memsize(ch);
    if (gain_init_inplace(p, sz, &inst->gain, ch)) return;
    p += (sz + 7u) & ~(size_t)7;

    sz = delay_memsize(delays, ch);
    if (delay_init_inplace(p, sz, &inst->delay, delays, ch)) return;
    p += (sz + 7u) & ~(size_t)7;

    sz = iir_memsize(ch, MHA_KERNEL_IIR_LEN, MHA_KERNEL_IIR_LEN);
    if (iir_init_inplace(p, sz, &inst->iir, ch, MHA_KERNEL_IIR_LEN,
                         MHA_KERNEL_IIR_LEN)) return;
    iir_set_coeffs(inst->iir, identity_A, MHA_KERNEL_IIR_LEN,
                   identity_B, MHA_KERNEL_IIR_LEN);
    p += (sz + 7u) & ~(size_t)7;

    sz = softclip_memsize(ch);
    if (softclip_init_inplace(p, sz, &inst->softclip, ch, MHA_KERNEL_SRATE)) return;
    p += (sz + 7u) & ~(size_t)7;

    {
        unsigned lm_frames = (unsigned)(MHA_KERNEL_SRATE * MHA_KERNEL_LM_TAU);
        if (lm_frames < 1u) lm_frames = 1u;
        sz = levelmeter_memsize(ch, lm_frames);
        if (levelmeter_init_inplace(p, sz, &inst->levelmeter, ch, lm_frames)) return;
        p += (sz + 7u) & ~(size_t)7;
    }

#if MHA_KERNEL_ENABLE_DC_SIMPLE
    sz = dc_simple_memsize(ch, MHA_KERNEL_MAX_BLOCK);
    if (dc_simple_init_inplace(p, sz, &inst->dc, ch, MHA_KERNEL_SRATE,
                               MHA_KERNEL_MAX_BLOCK)) return;
    /* dc_simple thresholds are dB SPL: scale for the actual calibration */
    {
        dc_simple_params_t dp;
        dc_simple_ch_params_t chp;
        chp.g50 = 0.0f;
        chp.g80 = 0.0f;
        chp.maxgain = 80.0f;
        chp.expansion_threshold = 0.0f;
        chp.expansion_slope = 1.0f;
        chp.limiter_threshold = 100.0f;
        chp.tau_attack = 0.005f;
        chp.tau_decay = 0.05f;
        dp.bypass = 0;
        dp.channels = 1;
        dp.ch = &chp;
        dc_simple_set_params(inst->dc, &dp);
    }
    p += (sz + 7u) & ~(size_t)7;
#endif

    inst->fbuf   = (float *)p; p += (size_t)MHA_KERNEL_MAX_BLOCK * ch * sizeof(float);
    p = (uint8_t *)(((uintptr_t)p + 7u) & ~(uintptr_t)7);
    inst->lmrms  = (float *)p; p += (size_t)ch * sizeof(float);
    p = (uint8_t *)(((uintptr_t)p + 7u) & ~(uintptr_t)7);
    inst->lmpeak = (float *)p;

    inst->magic = MHA_KERNEL_MAGIC;
    inst->channels = ch;
    inst->frames_cap = MHA_KERNEL_MAX_BLOCK;

    g_mha_rt_gain_inst = inst->gain;
    g_mha_rt_channels = ch;
}

/* ---- framework entries ------------------------------------------------- */
bool stream_function_mha_kernel_initialize(void *para)
{
    uint8_t *wb = (uint8_t *)stream_function_get_working_buffer(para);
    unsigned ch = stream_function_get_channel_number(para);

    if (wb == NULL)
        return true;
    if (ch == 0 || ch > MHA_KERNEL_MAX_CHANNELS)
        ch = MHA_KERNEL_MAX_CHANNELS;

    mha_kernel_setup(wb, ch);

    DSP_MW_LOG_I("[MHA_KERNEL] init done ch=%u srate=%u pa_per_fs=%d/1000", 3,
                 ch, (unsigned)MHA_KERNEL_SRATE, (int)(g_mha_pa_per_fs * 1000.0f));
    return false;
}

bool stream_function_mha_kernel_process(void *para)
{
    mha_inst_t *inst = (mha_inst_t *)stream_function_get_working_buffer(para);
    stream_resolution_t res;
    uint32_t size, frames, k, c, off, n;
    unsigned bps, ch;
    float pa_per_fs;

    if (inst == NULL || inst->magic != MHA_KERNEL_MAGIC) {
        static int dbg_cnt = 0;
        if (dbg_cnt++ == 0)
            DSP_MW_LOG_E("[MHA_KERNEL] process entry: inst=0x%x magic=0x%x (expect 0x%x)",
                         3, (unsigned)(uintptr_t)inst,
                         inst ? (unsigned)inst->magic : 0u,
                         (unsigned)MHA_KERNEL_MAGIC);
        return false;
    }

    ch = stream_function_get_channel_number(para);
    if (ch == 0 || ch > MHA_KERNEL_MAX_CHANNELS)
        ch = MHA_KERNEL_MAX_CHANNELS;
    /* the channel count reported at init can be unreliable: re-arm on the
     * first real block if it disagrees */
    if (ch != inst->channels) {
        mha_kernel_setup((uint8_t *)inst, ch);
        DSP_MW_LOG_I("[MHA_KERNEL] re-init ch=%u", 1, ch);
    }

    res = stream_function_get_output_resolution(para);
    size = stream_function_get_output_size(para);   /* per-channel bytes */
    bps = (res == RESOLUTION_32BIT) ? 4u : 2u;
    frames = size / bps;
    if (frames == 0)
        return false;
    {
        static int proc_cnt = 0;
        if (proc_cnt++ == 0)
            DSP_MW_LOG_I("[MHA_KERNEL] process first call ch=%u frames=%u res=%d size=%u",
                         4, ch, frames, (int)res, size);
        else if (proc_cnt % 5000 == 0)
            DSP_MW_LOG_I("[MHA_KERNEL] heartbeat cnt=%d rt_dB=%d", 2,
                         proc_cnt, (int)(g_mha_rt_dB * 100.0f));
    }

    pa_per_fs = g_mha_pa_per_fs;

    /* the block may exceed frames_cap: process it in chunks */
    for (off = 0; off < frames; off += n) {
        void *cb[MHA_KERNEL_MAX_CHANNELS];
        n = frames - off;
        if (n > inst->frames_cap)
            n = inst->frames_cap;

        /* gather: planar per-channel -> interleaved float, FS -> pascal */
        for (c = 0; c < ch; c++) {
            cb[c] = stream_function_get_inout_buffer(para, c + 1);
            if (cb[c] == NULL)
                return false;
            if (res == RESOLUTION_32BIT) {
                int32_t *s = (int32_t *)cb[c];
                for (k = 0; k < n; k++)
                    inst->fbuf[k * ch + c] =
                        (float)s[off + k] * (1.0f / 2147483648.0f) * pa_per_fs;
            } else {
                int16_t *s = (int16_t *)cb[c];
                for (k = 0; k < n; k++)
                    inst->fbuf[k * ch + c] =
                        (float)s[off + k] * (1.0f / 32768.0f) * pa_per_fs;
            }
        }

        /* ---- the ported kernel chain, in openMHA units (pascal) ---- */
        gain_process(inst->gain, inst->fbuf, n);
        delay_process(inst->delay, inst->fbuf, n);
        iir_process(inst->iir, inst->fbuf, n);
        softclip_process(inst->softclip, inst->fbuf, n);
#if MHA_KERNEL_ENABLE_DC_SIMPLE
        dc_simple_process(inst->dc, inst->fbuf, n);
#endif
        /* level meter is passive (does not modify audio) */
        levelmeter_process(inst->levelmeter, inst->fbuf, n);
        levelmeter_rms_db(inst->levelmeter, inst->lmrms);
        levelmeter_peak_db(inst->levelmeter, inst->lmpeak);

        /* runtime gain */
        {
            float rt = g_mha_rt_gain_linear * powf(10.0f, g_mha_rt_dB / 20.0f);
            if (rt != 1.0f)
                for (k = 0; k < n * ch; k++)
                    inst->fbuf[k] *= rt;
        }

        /* scatter: interleaved pascal -> planar FS */
        for (c = 0; c < ch; c++) {
            if (res == RESOLUTION_32BIT) {
                int32_t *s = (int32_t *)cb[c];
                for (k = 0; k < n; k++) {
                    float v = inst->fbuf[k * ch + c] / pa_per_fs;
                    if (v > 0.0f) v += 0.5f / 2147483648.0f;
                    else          v -= 0.5f / 2147483648.0f;
                    if (v > 0.999999f) v = 0.999999f;
                    if (v < -1.0f) v = -1.0f;
                    s[off + k] = (int32_t)(v * 2147483648.0f);
                }
            } else {
                int16_t *s = (int16_t *)cb[c];
                for (k = 0; k < n; k++) {
                    float v = inst->fbuf[k * ch + c] / pa_per_fs * 32768.0f;
                    if (v > 32767.0f) v = 32767.0f;
                    if (v < -32768.0f) v = -32768.0f;
                    s[off + k] = (int16_t)((v >= 0.0f) ? (v + 0.5f) : (v - 0.5f));
                }
            }
        }
    }
    return false;
}
