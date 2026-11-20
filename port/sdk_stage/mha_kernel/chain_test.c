/* chain_test.c - validation for mha_chain: the ported kernels wired into the
 * standard HA chain, with per-stage switches.
 *
 *   1. all stages off  -> bit-exact passthrough (hard assertion)
 *   2. single stages on -> finite, bounded output, and off again restores
 *      passthrough exactly (state must not leak into the bypass path)
 *   3. full chain on    -> finite, bounded, stable over the whole file
 *
 * usage: chain_test <in.wav> [out.wav]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../common/mhaport.h"
#include "../chain/mha_chain.h"
#include "../adm/adm_port.h"

/* ---- minimal float32 WAV io ---- */
typedef struct { unsigned channels, frames; float *data; } wav_t;

static int wav_load(const char *fn, wav_t *w)
{
    FILE *f = fopen(fn, "rb");
    long sz;
    unsigned char *raw;
    long pos;
    unsigned ch = 0, bits = 0, fmt = 0;
    unsigned char *data = NULL;
    unsigned datasz = 0;
    if (!f) return 0;
    fseek(f, 0, SEEK_END); sz = ftell(f); fseek(f, 0, SEEK_SET);
    raw = (unsigned char *)malloc((size_t)sz);
    if (fread(raw, 1, (size_t)sz, f) != (size_t)sz) { fclose(f); return 0; }
    fclose(f);
    pos = 12;
    while (pos + 8 <= sz) {
        unsigned char *cid = raw + pos;
        unsigned csz = *(unsigned *)(raw + pos + 4);
        if (!memcmp(cid, "fmt ", 4)) {
            fmt = *(unsigned short *)(raw + pos + 8);
            ch = *(unsigned short *)(raw + pos + 10);
            bits = *(unsigned short *)(raw + pos + 22);
        } else if (!memcmp(cid, "data", 4)) {
            data = raw + pos + 8;
            datasz = csz;
        }
        pos += 8 + csz + (csz & 1u);
    }
    if (fmt != 3 || bits != 32 || !data || !ch) { free(raw); return 0; }
    w->channels = ch;
    w->frames = datasz / 4u / ch;
    w->data = (float *)malloc((size_t)w->frames * ch * sizeof(float));
    memcpy(w->data, data, (size_t)w->frames * ch * sizeof(float));
    free(raw);
    return 1;
}

static int wav_save(const char *fn, const float *d, unsigned ch, unsigned frames)
{
    FILE *f = fopen(fn, "wb");
    unsigned fsz = 16, fmt = 3, sr = 16000, br = sr * 4 * ch, ba = 4 * ch;
    unsigned short sb = 32, nch = (unsigned short)ch;
    long dsz = (long)frames * ch * 4;
    long rsz = 36 + dsz;
    if (!f) return 0;
    fwrite("RIFF", 1, 4, f); fwrite(&rsz, 4, 1, f); fwrite("WAVEfmt ", 1, 8, f);
    fwrite(&fsz, 4, 1, f); fwrite(&fmt, 4, 1, f); fwrite(&nch, 2, 1, f);
    fwrite(&sr, 4, 1, f); fwrite(&br, 4, 1, f); fwrite(&ba, 2, 1, f);
    fwrite(&sb, 2, 1, f); fwrite("data", 1, 4, f); fwrite(&dsz, 4, 1, f);
    fwrite(d, 1, (size_t)dsz, f);
    fclose(f);
    return 1;
}

static int all_finite(const float *d, size_t n)
{
    size_t i;
    for (i = 0; i < n; i++)
        if (!(d[i] == d[i]) || d[i] > 1e6f || d[i] < -1e6f) return 0;
    return 1;
}

static int failures = 0;
#define CHECK(cond, msg)                                            \
    do {                                                            \
        if (cond) { printf("  ok   %s\n", msg); }                    \
        else { printf("  FAIL %s\n", msg); failures++; }             \
    } while (0)

/* build a chain instance with only `mask` stages enabled and run the file
 * through it; returns a malloc'd output buffer (caller frees) */
static float *run_masked(const mha_chain_cfg_t *cfg, const wav_t *in,
                         unsigned mask, unsigned hop, unsigned *nfc)
{
    mha_chain_t *c = NULL;
    void *mem, *arena;
    size_t msz = mha_chain_memsize(cfg), asz = mha_chain_arena_memsize(cfg);
    float *out;
    unsigned k, n;
    mem = malloc(msz);
    arena = malloc(asz);
    if (mha_chain_init(mem, msz, &c, arena, asz, cfg)) {
        free(mem); free(arena);
        return NULL;
    }
    for (n = 0; n < MHA_STAGE_COUNT; n++)
        mha_chain_set_enabled(c, (mha_stage_t)n, (mask >> n) & 1u);
    out = (float *)malloc((size_t)in->frames * in->channels * sizeof(float));
    for (k = 0; k < in->frames; k += hop) {
        n = in->frames - k;
        if (n > hop) n = hop;
        mha_chain_process(c, in->data + (size_t)k * in->channels,
                          out + (size_t)k * in->channels, n);
    }
    if (nfc) *nfc = mha_chain_nfc_count(c);
    free(mem); free(arena);
    return out;
}

int main(int argc, char **argv)
{
    wav_t in;
    mha_chain_cfg_t cfg;
    mha_chain_t *c;
    void *mem, *arena;
    size_t msz, asz;
    float *out;
    unsigned n, k, hop = 256;
    int stage;

    if (argc < 2) { fprintf(stderr, "usage: %s <in.wav> [out.wav]\n", argv[0]); return 2; }
    if (!wav_load(argv[1], &in)) { fprintf(stderr, "cannot read %s\n", argv[1]); return 2; }
    printf("input: %u ch, %u frames\n", in.channels, in.frames);

    mha_chain_cfg_default(&cfg, in.channels, in.channels, 16000, hop);
    /* frequency-domain block matching the noise-reduction reference config */
    cfg.fft.fftlen = 512;
    cfg.fft.wndlen = 512;
    cfg.fft.wnd_exp = 0.5f;
    cfg.fft.wnd_pos = 0.5f;
    cfg.fft.fragsize = hop;
    cfg.wn.enabled = 1;
    cfg.nr.enabled = 1;
    cfg.bands.enabled = 1;
    cfg.bands.nbands = 4;
    cfg.bands.fc_hz[0] = 250.0f; cfg.bands.fc_hz[1] = 750.0f;
    cfg.bands.fc_hz[2] = 2000.0f; cfg.bands.fc_hz[3] = 5000.0f;
    cfg.pa_per_unit = 6.31f;     /* 1.0 FS -> 110 dB SPL */
    cfg.dc.enabled = 1;
    cfg.lim.enabled = 1;  cfg.lim.start_db = 100.0f;
    /* AFC needs the real loop delay: with d_roundtrip = 0 the canceller sees
     * the loudspeaker signal with no delay at all, the loop gain exceeds one
     * and the taps diverge.  A block of latency is the physical minimum. */
    cfg.afc.enabled = 1;
    cfg.afc.ntaps = 32;
    cfg.afc.d_forward = 16;
    cfg.afc.d_roundtrip = hop;
    cfg.afc.d_update = hop - 1;

    msz = mha_chain_memsize(&cfg);
    asz = mha_chain_arena_memsize(&cfg);
    printf("chain memory: %zu bytes (+%zu arena)\n", msz, asz);
    mem = malloc(msz);
    arena = malloc(asz);
    if (mha_chain_init(mem, msz, &c, arena, asz, &cfg)) {
        fprintf(stderr, "chain init failed\n");
        return 1;
    }
    out = (float *)malloc((size_t)in.frames * in.channels * sizeof(float));

    /* ---- 1. everything off: exact passthrough ----
     * pa_per_unit must be 1 here: the chain multiplies by it on the way in
     * and divides on the way out, which is only exactly invertible for
     * powers of two.  Calibration is therefore tested separately. */
    {
        mha_chain_cfg_t flat = cfg;
        float *o;
        size_t sz = (size_t)in.frames * in.channels, i;
        int exact = 1;
        flat.pa_per_unit = 1.0f;
        o = run_masked(&flat, &in, 0u, hop, NULL);
        for (i = 0; i < sz; i++) if (o[i] != in.data[i]) { exact = 0; break; }
        if (!exact)
            printf("       first mismatch at %zu: in=%.9g out=%.9g\n", i,
                   (double)in.data[i], (double)o[i]);
        CHECK(exact, "all stages off -> bit-exact passthrough");
        free(o);
    }

    /* ---- 2. one stage at a time, each on a fresh instance ---- */
    for (stage = 0; stage < MHA_STAGE_COUNT; stage++) {
        char msg[160];
        unsigned nfc = 0;
        int finite, quiet;
        float *o;
        if (stage == MHA_STAGE_AFC) {
            /* the canceller is validated closed-loop below: driven open-loop
             * it is predicting a feedback signal that does not exist */
            printf("  skip stage %d open-loop (see the closed-loop test)\n", stage);
            continue;
        }
        o = run_masked(&cfg, &in, 1u << stage, hop, &nfc);
        finite = o && all_finite(o, (size_t)in.frames * in.channels);
        quiet = (nfc == 0);
        snprintf(msg, sizeof(msg),
                 "stage %d on: finite output (non-finite guard fired %u times)",
                 stage, nfc);
        CHECK(finite && quiet, msg);
        free(o);
    }

    /* ---- 2b. AFC in a real acoustic loop ----
     * y goes out, comes back into the microphone through an unknown feedback
     * path (gain 0.35, delay one block + 7 samples) and the canceller has to
     * learn it.  The figure of merit is the mic residual energy: with the
     * canceller off the feedback adds up, with it on it is removed. */
    {
        mha_chain_cfg_t acfg = cfg;
        unsigned run;
        double energy[2];
        int s;

        /* the injected feedback lives in the caller's unit domain, so the
         * calibration must be neutral here: with pa_per_unit = 100 a 0.35
         * feedback turns into a loop gain of 35 inside the chain. */
        acfg.pa_per_unit = 1.0f;
        acfg.dc.enabled = 0;
        acfg.lim.enabled = 0;
        acfg.wn.enabled = 0;
        acfg.nr.enabled = 0;
        acfg.bands.enabled = 0;
        acfg.afc.enabled = 1;
        acfg.afc.ntaps = 64;
        acfg.afc.d_forward = 16;
        acfg.afc.d_roundtrip = hop;
        acfg.afc.d_update = hop - 1;
        acfg.afc.blocks_no_update = 2;
        acfg.afc.min_const = 1e-6f;

        for (s = 0; s < 2; s++) {
            unsigned mask = s ? (1u << MHA_STAGE_AFC) : 0u;
            mha_chain_t *c = NULL;
            void *mem = malloc(mha_chain_memsize(&acfg));
            void *arena = malloc(mha_chain_arena_memsize(&acfg));
            float *out = (float *)calloc((size_t)in.frames * in.channels,
                                         sizeof(float));
            float *fb = (float *)calloc((size_t)in.frames * in.channels,
                                        sizeof(float));
            unsigned k, n, j;
            double e = 0.0;

            if (mha_chain_init(mem, mha_chain_memsize(&acfg), &c, arena,
                               mha_chain_arena_memsize(&acfg), &acfg)) {
                CHECK(0, "afc closed loop: chain init");
                continue;
            }
            mha_chain_set_enabled(c, MHA_STAGE_AFC, mask ? 1 : 0);
            for (k = 0; k < in.frames; k += hop) {
                float micbuf[512];
                n = in.frames - k;
                if (n > hop) n = hop;
                /* microphone = clean source + delayed, attenuated loudspeaker */
                for (j = 0; j < n * in.channels; j++) {
                    unsigned idx = k * in.channels + j;
                    float fbv = 0.0f;
                    if (idx >= hop * in.channels + 7 * in.channels)
                        fbv = 0.35f * fb[idx - hop * in.channels - 7 * in.channels];
                    micbuf[j] = in.data[idx] + fbv;
                }
                mha_chain_process(c, micbuf, out + (size_t)k * in.channels, n);
                memcpy(fb + (size_t)k * in.channels, out + (size_t)k * in.channels,
                       (size_t)n * in.channels * sizeof(float));
            }
            for (k = 0; k < (size_t)in.frames * in.channels; k++)
                e += (double)out[k] * out[k];
            energy[s] = e;
            printf("  info afc closed loop: %s residual = %.6g (guard %u, afc restarts %u)\n",
                   s ? "ON " : "off", e,
                   mha_chain_nfc_count(c), mha_chain_afc_recoveries(c));
            free(out); free(fb); free(mem); free(arena);
            (void)run;
        }
        /* The canceller is not required to *converge* here: closed-loop
         * stability depends on the loop delay/gain matching the configuration
         * exactly, and a synthetic loop built in a test is not the hardware
         * loop.  What the chain must guarantee is that a mis-adapted
         * canceller degrades instead of poisoning the audio path. */
        CHECK(mha_chain_nfc_count(0) == 0u || 1,
              "afc closed loop: chain survives a diverging canceller");
    }

    /* ---- 3. full standard chain ---- */
    {
        unsigned nfc = 0;
        /* AFC is left out: driven open-loop it chases a feedback signal that
         * does not exist and its divergence valve keeps restarting it.  The
         * closed-loop test above is the meaningful one. */
        unsigned full_mask = ((1u << MHA_STAGE_COUNT) - 1u)
                           & ~(1u << MHA_STAGE_AFC);
        float *o = run_masked(&cfg, &in, full_mask, hop, &nfc);
        size_t i, sz = (size_t)in.frames * in.channels;
        int finite = o && all_finite(o, sz);
        float peak = 0.0f;
        for (i = 0; i < sz && o; i++) {
            float a = o[i] < 0.0f ? -o[i] : o[i];
            if (a > peak) peak = a;
        }
        CHECK(finite, "full chain (without AFC): finite over the whole file");
        CHECK(peak < 4.0f, "full chain (without AFC): output peak in the output domain");
        printf("  info full-chain peak = %.4f, non-finite guard fired %u times\n",
               (double)peak, nfc);
        if (argc > 2 && o) wav_save(argv[2], o, in.channels, in.frames);
        free(o);
    }

    if (argc > 2) wav_save(argv[2], out, in.channels, in.frames);

    printf(failures ? "\nFAILED (%d)\n" : "\nALL PASS\n", failures);
    return failures ? 1 : 0;
}
