/* harness.c - drives the ported kernels over a float32 WAV file, block-wise
 * (64 frames, mirroring typical openMHA fragsize), and writes a float32 WAV.
 *
 * usage: harness <gain|delay|dc_simple> <in.wav> <out.wav>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../common/mhaport.h"
#include "../gain/gain_port.h"
#include "../delay/delay_port.h"
#include "../dc_simple/dc_simple_port.h"
#include "../iir/iir_port.h"
#include "../softclip/softclip_port.h"
#include "../stft/stft_port.h"
#include "../fftfb/fftfb_port.h"
#include "../fftbank/fftbank_port.h"
#include "../dc/dc_port.h"
#include "../mband/mband_port.h"
#include "../sine/sine_port.h"
#include "../fader/fader_port.h"
#include "../specops/specops_port.h"
#include "../firdesign/firdesign_port.h"
#include "../levelmatch/levelmatch_port.h"
#include "../resample/resample_port.h"
#include "../gtfb/gtfb_port.h"
#include "../afc/afc_port.h"
#include "../nr/npest_port.h"
#include "../nr/nsc_port.h"
#include "../adm/adm_port.h"
#include "../windnoise/wn_port.h"
#include "../fshift/fshift_port.h"
#include "../coherence/coherence_port.h"

#define BLOCK 64

/* ---- minimal float32 WAV IO (PCM fmt=3, mono/stereo) ---------------------- */
static float *wav_read(const char *fn, unsigned *channels, unsigned *frames)
{
    FILE *f = fopen(fn, "rb");
    unsigned char hdr[12], chdr[8];
    unsigned audio_format = 0, ch = 0, bits = 0, dat = 0;
    long data_off = -1;
    float *buf;
    if (!f) return NULL;
    if (fread(hdr, 1, 12, f) != 12) { fclose(f); return NULL; }
    if (memcmp(hdr, "RIFF", 4) || memcmp(hdr + 8, "WAVE", 4))
        { fclose(f); return NULL; }
    /* chunk walk: handles extra chunks (PEAK/fact/LIST) written by libsndfile */
    while (fread(chdr, 1, 8, f) == 8) {
        unsigned sz = chdr[4] | (chdr[5]<<8) | (chdr[6]<<16) | ((unsigned)chdr[7]<<24);
        if (!memcmp(chdr, "fmt ", 4)) {
            unsigned char f16[16];
            if (fread(f16, 1, 16, f) != 16) { fclose(f); return NULL; }
            audio_format = f16[0] | (f16[1]<<8);
            ch  = f16[2] | (f16[3]<<8);
            bits = f16[14] | (f16[15]<<8);
            if (sz > 16) fseek(f, (long)(sz - 16), SEEK_CUR);
        } else if (!memcmp(chdr, "data", 4)) {
            dat = sz;
            data_off = ftell(f);
            fseek(f, (long)(sz + (sz & 1)), SEEK_CUR);
        } else {
            fseek(f, (long)(sz + (sz & 1)), SEEK_CUR);
        }
    }
    if (audio_format != 3 || bits != 32 || data_off < 0 || !dat)
        { fclose(f); return NULL; }
    *channels = ch;
    *frames = dat / 4 / ch;
    buf = (float *)malloc((size_t)dat);
    if (!buf) { fclose(f); return NULL; }
    if (fseek(f, data_off, SEEK_SET) ||
        fread(buf, 1, dat, f) != dat) { free(buf); fclose(f); return NULL; }
    fclose(f);
    return buf;
}

static int wav_write(const char *fn, const float *buf,
                     unsigned channels, unsigned frames)
{
    FILE *f = fopen(fn, "wb");
    unsigned dat = frames * channels * 4, sr = 44100;
    unsigned char hdr[44];
    if (!f) return -1;
    hdr[0]='R';hdr[1]='I';hdr[2]='F';hdr[3]='F';
    { unsigned v = 36 + dat;
      hdr[4]=v; hdr[5]=v>>8; hdr[6]=v>>16; hdr[7]=v>>24; }
    hdr[8]='W';hdr[9]='A';hdr[10]='V';hdr[11]='E';
    hdr[12]='f';hdr[13]='m';hdr[14]='t';hdr[15]=' ';
    { unsigned v = 16;
      hdr[16]=v; hdr[17]=v>>8; hdr[18]=v>>16; hdr[19]=v>>24; }
    hdr[20]=3;hdr[21]=0;               /* IEEE float */
    hdr[22]=channels;hdr[23]=0;
    hdr[24]=sr;hdr[25]=sr>>8;hdr[26]=sr>>16;hdr[27]=sr>>24;
    { unsigned v = sr*channels*4;
      hdr[28]=v; hdr[29]=v>>8; hdr[30]=v>>16; hdr[31]=v>>24; }
    hdr[32]=channels*4;hdr[33]=0;
    hdr[34]=32;hdr[35]=0;
    hdr[36]='d';hdr[37]='a';hdr[38]='t';hdr[39]='a';
    hdr[40]=dat; hdr[41]=dat>>8; hdr[42]=dat>>16; hdr[43]=dat>>24;
    fwrite(hdr, 1, 44, f);
    fwrite(buf, 4, (size_t)frames*channels, f);
    fclose(f);
    return 0;
}

/* ---- main ----------------------------------------------------------------- */
int main(int argc, char **argv)
{
    unsigned channels, frames, k;
    float *buf;
    const char *algo, *fin, *fout;
    static const float dist_default[2] = { 0.0149f, 0.0149f };
    static const float tau_default[2] = { 0.05f, 0.05f };
    static const float mu_default[2] = { 1e-4f, 1e-4f };
    int rc = 1;
    if (argc != 4) {
        fprintf(stderr, "usage: harness <gain|delay|dc_simple> <in.wav> <out.wav>\n");
        return 2;
    }
    algo = argv[1]; fin = argv[2]; fout = argv[3];
    buf = wav_read(fin, &channels, &frames);
    if (!buf) { fprintf(stderr, "wav_read failed (need float32 WAV)\n"); return 2; }
    fprintf(stderr, "read %s: %u ch, %u frames\n", fin, channels, frames);

    if (!strcmp(algo, "gain")) {
        gain_t *g;
        float gains[2] = { 3.0f, -4.5f };
        if (gain_init(&g, channels)) goto out;
        gain_set_gains(g, gains, 2);
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            gain_process(g, buf + (size_t)k * channels, BLOCK);
        if (frames % BLOCK)
            gain_process(g, buf + (size_t)k * channels, frames - k);
        gain_free(g);
    } else if (!strcmp(algo, "delay")) {
        delay_t *d;
        unsigned delays[2] = { 37, 441 };
        if (delay_init(&d, delays, channels)) goto out;
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            delay_process(d, buf + (size_t)k * channels, BLOCK);
        if (frames % BLOCK)
            delay_process(d, buf + (size_t)k * channels, frames - k);
        delay_free(d);
    } else if (!strcmp(algo, "dc_simple")) {
        dc_simple_t *s;
        dc_simple_params_t p;
        dc_simple_ch_params_t chp[2];
        chp[0].g50 = 5;   chp[1].g50 = -3;
        chp[0].g80 = -10; chp[1].g80 = -20;
        chp[0].maxgain = 40; chp[1].maxgain = 40;
        chp[0].expansion_threshold = 30; chp[1].expansion_threshold = 30;
        chp[0].expansion_slope = 3;      chp[1].expansion_slope = 3;
        chp[0].limiter_threshold = 75;   chp[1].limiter_threshold = 70;
        chp[0].tau_attack = 0.003f;      chp[1].tau_attack = 0.003f;
        chp[0].tau_decay = 0.02f;        chp[1].tau_decay = 0.02f;
        p.bypass = 0; p.channels = 2; p.ch = chp;
        if (dc_simple_init(&s, channels, 44100.0f, BLOCK)) goto out;
        dc_simple_set_params(s, &p);
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            dc_simple_process(s, buf + (size_t)k * channels, BLOCK);
        if (frames % BLOCK)
            dc_simple_process(s, buf + (size_t)k * channels, frames - k);
        dc_simple_free(s);
    } else if (!strcmp(algo, "iir")) {
        iir_t *s;
        size_t ms = iir_memsize(channels, 3, 3);
        float A[3] = { 1.0f, -1.6f, 0.7f };
        float B[3] = { 0.05f, 0.1f, 0.05f };
        if (iir_init_inplace(malloc(ms), ms, &s, channels, 3, 3)) goto out;
        iir_set_coeffs(s, A, 3, B, 3);
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            iir_process(s, buf + (size_t)k * channels, BLOCK);
        if (frames % BLOCK)
            iir_process(s, buf + (size_t)k * channels, frames - k);
    } else if (!strcmp(algo, "softclip")) {
        softclip_t *s;
        size_t ms = softclip_memsize(channels);
        if (softclip_init_inplace(malloc(ms), ms, &s, channels, 44100)) goto out;
        softclip_set_params(s, 0.002f, 0.05f, 60.0f, 0.125f);
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            softclip_process(s, buf + (size_t)k * channels, BLOCK);
        if (frames % BLOCK)
            softclip_process(s, buf + (size_t)k * channels, frames - k);
    } else if (!strcmp(algo, "nr")) {
        /* overlapadd(512/256@16k) -> noise_psd_estimator -> smooth_cepstrum,
         * ref_nr.cfg: fftlen 512, wnd 512 exp 0.5, fragsize 256 @16k, mono,
         * all plugin parameters at their defaults */
        const unsigned NRHOP = 256, NRFFT = 512;
        stft_t *s;
        npest_t *np;
        nsc_t *ns;
        unsigned nbins;
        size_t ms, as, nms, sms;
        void *ar, *sar;
        float *sre, *sim, *ore, *oim;
        static const float win_f0[8] = { 0.0207f, 0.0656f, 0.1664f, 0.2473f,
                                         0.2473f, 0.1664f, 0.0656f, 0.0207f };
        static const float acv[3] = { 0.2f, 0.4f, 0.92f };
        static const float acl[2] = { 93.75f, 625.0f };
        if (channels != 1) goto out;
        if (stft_init(malloc(ms = stft_memsize(channels, NRFFT, NRFFT, NRHOP)),
                      ms, &s, ar = malloc(as = stft_arena_memsize(NRFFT)), as,
                      channels, NRFFT, NRFFT, NRHOP,
                      STFT_WND_HANN, 0.5f, 0.5f)) goto out;
        nbins = stft_nbins(s);
        nms = npest_memsize(nbins, channels);
        if (npest_init(malloc(nms), nms, &np, nbins, channels,
                       0.9f, 0.8f, 0.5f, 15.0f)) goto out;
        { size_t nas = nsc_arena_memsize(NRFFT);
          sar = malloc(nas);
          sms = nsc_memsize(channels, NRFFT);
          if (nsc_init(malloc(sms), sms, &ns, sar, nas, channels, NRFFT, 16000.0f,
                     -27.0f, 70.0f, 300.0f, 2.0f, 0.2f, 0.15f,
                     0.96f, 0.2886f, -17.0f,
                     win_f0, 8, acv, 3, acl, 2, 0.5f, 15.0f)) goto out;
        }
        sre = malloc((size_t)nbins * channels * sizeof(float));
        sim = malloc((size_t)nbins * channels * sizeof(float));
        ore = malloc((size_t)nbins * channels * sizeof(float));
        oim = malloc((size_t)nbins * channels * sizeof(float));
        for (k = 0; k + NRHOP <= frames; k += NRHOP) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            npest_process(np, sre, sim);
            nsc_process(ns, sre, sim, npest_noise_pow(np), ore, oim);
            stft_spec2wave(s, ore, oim, blk);
        }
    } else if (!strcmp(algo, "adm")) {
        /* adaptive differential microphone, official example 02 parameters:
         * 4 mics -> 2 ADMs (front 0,1 / rear 2,3), dist 0.0149, orders 128,
         * 44.1k, defaults otherwise (bypass 0, beta -1, mu 1e-4, tau 50ms) */
        adm_set_t *as;
        unsigned front[2] = { 0, 1 }, rear[2] = { 2, 3 };
        size_t ms, dscr, darena;
        void *dscr_p, *darena_p;
        float lp_fir[129], decomb_fir[129];
        if (channels != 4) goto out;
        dscr = adm_design_scratch_memsize(44100.0f);
        darena = adm_design_arena_memsize(44100.0f);
        dscr_p = malloc(dscr); darena_p = malloc(darena);
        adm_design_lp(44100.0f, lp_fir, 128, dscr_p, darena_p, darena);
        adm_design_decomb(44100.0f, 0.0149f, decomb_fir, 128,
                          dscr_p, darena_p, darena);
        ms = adm_memsize(2, 128, 128, 44100.0f, dist_default);
        {
            static float mu[2];
            mu[0] = mu[1] = getenv("ADM_MU") ? atof(getenv("ADM_MU")) : mu_default[0];
            if (adm_init(malloc(ms), ms, &as, 2, 44100.0f, dist_default,
                         lp_fir, 128, decomb_fir, 128,
                         tau_default, mu)) goto out;
        }
        {
            float *outbuf = calloc((size_t)frames * 2, sizeof(float));
            adm_process(as, buf, channels, front, rear, outbuf, frames,
                        0, getenv("ADM_BETA") ? atof(getenv("ADM_BETA")) : -1.0f,
                        getenv("ADM_RATIO") ? atoi(getenv("ADM_RATIO")) : 1);
            if (getenv("ADM_BETA_DUMP")) {
                FILE *bd = fopen(getenv("ADM_BETA_DUMP"), "w");
                const float *b = adm_beta(as);
                fprintf(bd, "%d %.9g\n", 0, b[0]);
                fclose(bd);
            }
            wav_write(fout, outbuf, 2, frames);
            rc = 0;
            free(outbuf);
        }
        goto out;
    } else if (!strcmp(algo, "wn")) {
        /* windnoise detector + channel replacement, spectral plugin between
         * our stft analysis/synthesis (ref_wn.cfg: 16k, fftlen 512, wnd 512
         * exp 0.5, hop 256, defaults tau 1s / 500 Hz / -1 dB) */
        const unsigned NRHOP = 256, NRFFT = 512;
        stft_t *s;
        wn_t *wn;
        unsigned nbins;
        size_t ms, as_;
        void *ar;
        float *sre, *sim;
        unsigned *det;
        float *quot;
        if (channels != 2) goto out;
        if (stft_init(malloc(ms = stft_memsize(channels, NRFFT, NRFFT, NRHOP)),
                      ms, &s, ar = malloc(as_ = stft_arena_memsize(NRFFT)), as_,
                      channels, NRFFT, NRFFT, NRHOP,
                      STFT_WND_HANN, 0.5f, 0.5f)) goto out;
        nbins = stft_nbins(s);
        ms = wn_memsize(nbins, channels);
        if (wn_init(malloc(ms), ms, &wn, nbins, channels, NRHOP, 16000.0f,
                    NRFFT, 1.0f, 500.0f, -1.0f)) goto out;
        sre = malloc((size_t)nbins * channels * sizeof(float));
        sim = malloc((size_t)nbins * channels * sizeof(float));
        det = malloc(channels * sizeof(unsigned));
        quot = malloc(channels * sizeof(float));
        for (k = 0; k + NRHOP <= frames; k += NRHOP) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            wn_process(wn, sre, sim, det, quot);
            stft_spec2wave(s, sre, sim, blk);
        }
    } else if (!strcmp(algo, "fshift")) {
        /* quantized spectral frequency shift, spectral plugin between our
         * stft analysis/synthesis (ref_fshift.cfg: 16k, fftlen 256, wnd 256
         * exp 0.5, hop 128, stereo, fmin 4000 fmax 7500; df from FSHIFT_DF,
         * default +500) */
        const unsigned FHOP = 128, FFFT = 256;
        stft_t *s;
        fshift_t *fs;
        unsigned nbins;
        size_t ms, as_;
        void *ar;
        float *sre, *sim;
        float df = 500.0f;
        if (channels != 2) goto out;
        if (getenv("FSHIFT_DF")) df = (float)atof(getenv("FSHIFT_DF"));
        if (stft_init(malloc(ms = stft_memsize(channels, FFFT, FFFT, FHOP)),
                      ms, &s, ar = malloc(as_ = stft_arena_memsize(FFFT)), as_,
                      channels, FFFT, FFFT, FHOP,
                      STFT_WND_HANN, 0.5f, 0.5f)) goto out;
        nbins = stft_nbins(s);
        ms = fshift_memsize();
        if (fshift_init_inplace(malloc(ms), ms, &fs, 4000.0f, 7500.0f, df,
                                FFFT, nbins, FHOP, 16000.0f, channels)) goto out;
        sre = malloc((size_t)nbins * channels * sizeof(float));
        sim = malloc((size_t)nbins * channels * sizeof(float));
        for (k = 0; k + FHOP <= frames; k += FHOP) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            fshift_process_spec(fs, sre, sim);
            stft_spec2wave(s, sre, sim, blk);
        }
    } else if (!strcmp(algo, "coh")) {
        /* binaural coherence filter, spectral plugin between our stft
         * analysis/synthesis (ref_coherence.cfg: 16k, fftlen 256, wnd 256
         * exp 0.5, hop 128, stereo, 3 linear hanning bands at
         * 500/2000/4000 Hz, tau 0.04 s, alpha 1, mapping [0 1], ipd) */
        const unsigned CHOP = 128, CFFT = 256;
        const float cfreq[3] = { 500.0f, 2000.0f, 4000.0f };
        stft_t *s;
        coherence_t *coh;
        fftfb_t *fb;
        unsigned nbins;
        size_t ms, as_, fms, cms;
        void *ar;
        float *sre, *sim;
        if (channels != 2) goto out;
        if (stft_init(malloc(ms = stft_memsize(channels, CFFT, CFFT, CHOP)),
                      ms, &s, ar = malloc(as_ = stft_arena_memsize(CFFT)), as_,
                      channels, CFFT, CFFT, CHOP,
                      STFT_WND_HANN, 0.5f, 0.5f)) goto out;
        nbins = stft_nbins(s);
        fms = fftfb_memsize(nbins, 3u);
        if (fftfb_init(malloc(fms), fms, &fb, CFFT, 16000.0f, cfreq, 3u,
                       FFTFB_FTYPE_CENTER, FFTFB_SCALE_LINEAR,
                       FFTFB_SHAPE_HANNING, 0.0f, 0)) goto out;
        cms = coherence_memsize(3u, 0u);
        if (coherence_init(malloc(cms), cms, &coh, 3u, 16000.0f / CHOP,
                           0.04f, 0, cfreq, 1.0f, 0.0f,
                           0.0f, 1.0f, 1, 0, 0, 1.0f, 0.0f, 0u)) goto out;
        sre = malloc((size_t)nbins * channels * sizeof(float));
        sim = malloc((size_t)nbins * channels * sizeof(float));
        for (k = 0; k + CHOP <= frames; k += CHOP) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            coherence_process_spec(coh, sre, sim, nbins, fb);
            stft_spec2wave(s, sre, sim, blk);
        }
    } else if (!strcmp(algo, "afc")) {
        /* zero the partial trailing block: afc only processes full blocks
         * and the reference transcription writes silence for the tail */
        { unsigned full = frames / BLOCK * BLOCK;
           memset(buf + (size_t)full * channels, 0,
                  ((size_t)frames - full) * channels * sizeof(float)); }
        /* adaptive feedback canceller with identity forward path, matching
         * ref_afc.cfg: ntaps=32, d_fwd=16, measured roundtrip 128,
         * fragsize 64 -> d_rt = 128-64 = 64, d_upd = 128-1 = 127 */
        afc_t *a;
        size_t ms;
        float *fwd, *outblk;
        if (channels != 1) goto out;
        ms = afc_memsize(channels, BLOCK, 32, 16, 64, 127);
        if (!ms) goto out;
        if (afc_init(malloc(ms), ms, &a, channels, BLOCK, 32,
                     0.01f, 1e-20f, 2, 16, 64, 127, 0)) goto out;
        fwd = malloc((size_t)BLOCK * channels * sizeof(float));
        outblk = malloc((size_t)BLOCK * channels * sizeof(float));
        for (k = 0; k + BLOCK <= frames; k += BLOCK) {
            const float *blk = buf + (size_t)k * channels;
            afc_forward(a, blk, fwd);
            afc_backward(a, fwd, outblk);   /* identity forward path */
            memcpy((void*)blk, outblk, (size_t)BLOCK * channels * sizeof(float));
        }
    } else if (!strcmp(algo, "gtfb")) {
        /* 32-band order-4 complex gammatone analyzer, coefficients from the
         * HSIM example (gtfb_coeff.txt / gtfb_norm.txt) */
        gtfb_t *g;
        unsigned bands = 32, order = 4, oc, i;
        float *cr, *ci, *nr, *ni, *outbuf;
        FILE *f;
        size_t ms;
        cr = malloc(bands * sizeof(float)); ci = malloc(bands * sizeof(float));
        nr = malloc(bands * sizeof(float)); ni = malloc(bands * sizeof(float));
        f = fopen("gtfb_coeff.txt", "r");
        if (!f) goto out;
        for (i = 0; i < bands; i++)
            if (fscanf(f, "%f %f", &cr[i], &ci[i]) != 2) goto out;
        fclose(f);
        f = fopen("gtfb_norm.txt", "r");
        if (!f) goto out;
        for (i = 0; i < bands; i++)
            if (fscanf(f, "%f %f", &nr[i], &ni[i]) != 2) goto out;
        fclose(f);
        ms = gtfb_memsize(channels, bands, order, BLOCK);
        if (gtfb_init(malloc(ms), ms, &g, channels, bands, order, BLOCK,
                      cr, ci, nr, ni)) goto out;
        oc = channels * bands * 2u;
        outbuf = calloc((size_t)frames * oc, sizeof(float));
        for (k = 0; k < oc; k++) { (void)k; }
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            gtfb_process(g, buf + (size_t)k * channels,
                         outbuf + (size_t)k * oc, BLOCK);
        wav_write(fout, outbuf, oc, frames);
        rc = 0;
        goto out;
    } else if (!strcmp(algo, "resample")) {
        /* 44100/64 -> 14700/21 (identity) -> 44100/64, like the reference plugin */
        resampler_t *o2i, *i2o;
        size_t ms1, ms2;
        float *inner, *outblk;
        unsigned inner_frag = 21;
        /* the plugin uses add_delay=true for outer->inner and false for
         * inner->outer (resampling.cpp ctor) */
        ms1 = resample_memsize(channels, BLOCK, 44100.0f, inner_frag, 14700.0f,
                               7e-4f, 1);
        ms2 = resample_memsize(channels, inner_frag, 14700.0f, BLOCK, 44100.0f,
                               7e-4f, 0);
        if (!ms1 || !ms2) goto out;
        if (resample_init(malloc(ms1), ms1, &o2i, channels, BLOCK, 44100.0f,
                          inner_frag, 14700.0f, 0.85f, 7e-4f, 1)) goto out;
        if (resample_init(malloc(ms2), ms2, &i2o, channels, inner_frag, 14700.0f,
                          BLOCK, 44100.0f, 0.85f, 7e-4f, 0)) goto out;
        inner = malloc((size_t)inner_frag * channels * sizeof(float));
        outblk = malloc((size_t)BLOCK * channels * sizeof(float));
        for (k = 0; k + BLOCK <= frames; k += BLOCK) {
            float *blk = buf + (size_t)k * channels;
            resample_write(o2i, blk);
            while (resample_can_read(o2i)) {
                resample_read(o2i, inner);
                resample_write(i2o, inner);   /* identity inner plugin */
            }
            resample_read(i2o, outblk);
            memcpy(blk, outblk, (size_t)BLOCK * channels * sizeof(float));
        }
    } else if (!strcmp(algo, "lmatch")) {
        /* level_matching between channels 0 and 1, FIR lowpass 100/200 Hz */
        levelmatch_t *lm;
        unsigned npairs = 1, fir_len = 64, nbins;
        unsigned pairs[2] = { 0, 1 };
        unsigned fftlen_design = 44100;
        float *fir, *scratch, *arena;
        size_t ms, ss, as;
        /* design the FIR (design-time step: fftlen = fs) */
        ss = firdesign_lowpass_scratch_memsize(fftlen_design);
        as = firdesign_arena_memsize(fftlen_design);
        scratch = malloc(ss);
        arena = malloc(as);
        fir = malloc(fir_len * sizeof(float));
        firdesign_lowpass(100.0f, 200.0f, 44100.0f, fir_len, scratch, arena, as, fir);
        ms = levelmatch_memsize(channels, npairs, fir_len, BLOCK);
        if (levelmatch_init(malloc(ms), ms, &lm, channels, npairs,
                            44100.0f / (float)BLOCK,
                            fir, fir_len, 0.01f, 20.0f, BLOCK)) goto out;
        if (levelmatch_set_pairs(lm, pairs)) goto out;
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            levelmatch_process(lm, buf + (size_t)k * channels, BLOCK);
        if (frames % BLOCK)
            levelmatch_process(lm, buf + (size_t)k * channels, frames - k);
    } else if (!strcmp(algo, "cscale")) {
        /* STFT -> scale channel 1 by (0.5+0.3i) -> iSTFT */
        stft_t *s;
        unsigned nbins;
        size_t ms, as;
        void *ar;
        float *sre, *sim;
        if (stft_init(malloc(ms = stft_memsize(channels, 128, 128, BLOCK)),
                      ms, &s, ar = malloc(as = stft_arena_memsize(128)), as,
                      channels, 128, 128, BLOCK,
                      STFT_WND_RECT, 1.0f, 0.0f)) goto out;
        nbins = stft_nbins(s);
        sre = malloc(nbins * channels * sizeof(float));
        sim = malloc(nbins * channels * sizeof(float));
        for (k = 0; k + BLOCK <= frames; k += BLOCK) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            specops_complex_scale(sre, sim, nbins, 1, 0.5f, 0.3f);
            stft_spec2wave(s, sre, sim, blk);
        }
    } else if (!strcmp(algo, "equalize")) {
        /* STFT -> per-bin gains from equalize_gains.txt -> iSTFT */
        stft_t *s;
        unsigned nbins;
        size_t ms, as;
        void *ar;
        float *sre, *sim, *g;
        FILE *gf;
        if (stft_init(malloc(ms = stft_memsize(channels, 128, 128, BLOCK)),
                      ms, &s, ar = malloc(as = stft_arena_memsize(128)), as,
                      channels, 128, 128, BLOCK,
                      STFT_WND_RECT, 1.0f, 0.0f)) goto out;
        nbins = stft_nbins(s);
        sre = malloc(nbins * channels * sizeof(float));
        sim = malloc(nbins * channels * sizeof(float));
        g = malloc(nbins * channels * sizeof(float));
        gf = fopen("equalize_gains.txt", "r");
        for (k = 0; k < nbins * channels; k++)
            if (fscanf(gf, "%f", &g[k]) != 1) goto out;
        fclose(gf);
        for (k = 0; k + BLOCK <= frames; k += BLOCK) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            specops_equalize(sre, sim, nbins, channels, g);
            stft_spec2wave(s, sre, sim, blk);
        }
    } else if (!strcmp(algo, "sine")) {
        /* additive 1 kHz tone at 65 dB SPL on both channels */
        sinegen_t *sg;
        unsigned sel[2] = { 0, 1 };
        size_t ms = sinegen_memsize(2);
        if (sinegen_init(malloc(ms), ms, &sg, 44100.0, 1000.0f, 65.0f, 1,
                         sel, 2)) goto out;
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            sinegen_process(sg, buf + (size_t)k * channels, BLOCK, channels);
        if (frames % BLOCK)
            sinegen_process(sg, buf + (size_t)k * channels, frames - k, channels);
    } else if (!strcmp(algo, "fader")) {
        /* hanning gain cross-fade to [0.5 2.0] over 10 ms */
        fader_t *fd;
        float g[2] = { 0.5f, 2.0f };
        size_t ms = fader_memsize(channels, 1024);
        if (fader_init(malloc(ms), ms, &fd, channels, 44100.0f, 0.01f, g,
                       1024)) goto out;
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            fader_process(fd, buf + (size_t)k * channels, BLOCK);
        if (frames % BLOCK)
            fader_process(fd, buf + (size_t)k * channels, frames - k);
    } else if (!strcmp(algo, "mband")) {
        /* STFT -> multibandcompressor (nbands levels -> dc_simple unity ->
         * band gains -> afterburn -> synthesis) */
        stft_t *s;
        fftfb_t *fbw;
        mband_burn_t *burn;
        dc_simple_t *dcs;
        dc_simple_params_t dp;
        dc_simple_ch_params_t dch[6];
        unsigned nbins, nbands, nbc, i;
        float freqs[3] = { 250.0f, 1000.0f, 4000.0f };
        float cf[3], fb_hz[1] = { 1000.0f };
        float drain[1] = { 0.0f }, conflux[1] = { -120.0f };
        float maxg[1] = { 80.0f }, mpo[1] = { 120.0f };
        size_t ms, bms;
        void *ar, *ar2;
        float *sre, *sim, *lvl, *cout, *gains;
        unsigned band, ch;
        if (stft_init(malloc(ms = stft_memsize(channels, 512, 256, BLOCK)),
                      ms, &s, ar = malloc(stft_arena_memsize(512)),
                      stft_arena_memsize(512), channels, 512, 256, BLOCK,
                      STFT_WND_HANN, 1.0f, 0.5f)) goto out;
        nbins = stft_nbins(s);
        {
            size_t fms = fftfb_memsize(nbins, 3);
            if (fftfb_init(malloc(fms), fms, &fbw, 512, 44100.0f, freqs, 3,
                           FFTFB_FTYPE_CENTER, FFTFB_SCALE_LINEAR,
                           FFTFB_SHAPE_HANNING, 0.0f, 0)) goto out;
        }
        nbands = fftfb_nbands(fbw);
        nbc = nbands * channels;
        /* unity dc_simple: g50=g80=0, wide thresholds -> gain 1 */
        for (i = 0; i < nbc; i++) {
            dch[i].g50 = 10.0f; dch[i].g80 = -10.0f;
            dch[i].maxgain = 40.0f;
            dch[i].expansion_threshold = 30.0f;
            dch[i].expansion_slope = 3.0f;
            dch[i].limiter_threshold = 75.0f;
            dch[i].tau_attack = 0.005f; dch[i].tau_decay = 0.05f;
        }
        dp.bypass = 0; dp.channels = nbc; dp.ch = dch;
        if (dc_simple_init(&dcs, nbc, 44100.0f / (float)BLOCK, 1)) goto out;
        dc_simple_set_params(dcs, &dp);
        for (i = 0; i < nbands; i++)
            cf[i] = fftfb_bands(fbw)[i].cf;
        bms = mband_burn_memsize(nbands, channels);
        ar2 = malloc(bms);
        if (mband_burn_init(ar2, bms, &burn, cf, nbands, channels, fb_hz,
                            drain, conflux, maxg, mpo, 1, 0.2f,
                            (float)(44100.0 / BLOCK), 0)) goto out;
        sre = malloc(nbins * channels * sizeof(float));
        sim = malloc(nbins * channels * sizeof(float));
        lvl = malloc(nbc * sizeof(float));
        cout = malloc(nbc * sizeof(float));
        gains = malloc(nbc * sizeof(float));
        for (k = 0; k + BLOCK <= frames; k += BLOCK) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            mband_levels(fbw, sre, sim, channels, lvl);
            memcpy(cout, lvl, nbc * sizeof(float));
            dc_simple_process(dcs, cout, 1);      /* one pseudo sample per band */
            mband_gains_from_levels(lvl, cout, nbands, channels, gains);
            for (band = 0; band < nbands; band++)
                for (ch = 0; ch < channels; ch++)
                    mband_burn(burn, gains, lvl, band, ch);
            mband_apply(fbw, sre, sim, channels, gains, sre, sim);
            stft_spec2wave(s, sre, sim, blk);
        }
    } else if (!strcmp(algo, "dc")) {
        /* multiband dc with a per-channel gain table (2 audio channels,
         * 1 band each: no upstream filterbank) */
        dc_t *d;
        float g0[5] = { 10.0f, 8.0f, 0.0f, -6.0f, -12.0f };
        float g1[5] = { 8.0f, 6.0f, 0.0f, -6.0f, -12.0f };
        float tau_r = 0.01f, tau_a = 0.005f, tau_d = 0.02f, off[2] = { 0.0f, 0.0f };
        size_t ms = dc_memsize(channels, 5);
        if (dc_init(malloc(ms), ms, &d, channels, 5, 44100.0f)) goto out;
        if (dc_set_table(d, 0, g0, 5, 30.0f, 5.0f, 0)) goto out;
        if (dc_set_table(d, 1, g1, 5, 30.0f, 5.0f, 0)) goto out;
        if (dc_set_filters(d, &tau_r, &tau_a, &tau_d, off, 1)) goto out;
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            dc_process(d, buf + (size_t)k * channels, BLOCK);
        if (frames % BLOCK)
            dc_process(d, buf + (size_t)k * channels, frames - k);
    } else if (!strcmp(algo, "fftbank")) {
        /* wave-domain FIR filterbank driven by fftfb band weights
         * (openMHA "fftfilterbank"): 2 in -> 6 out channels */
        fftfb_t *fbw;
        fftbank_t *fbb;
        unsigned nbins, oc, ir_len;
        const float fftlen_bank = 128.0f;
        float freqs[3] = { 250.0f, 1000.0f, 4000.0f };
        size_t wms, bms, bas, ir_bytes, obytes;
        void *war, *bar, *fb_mem, *bank_mem;
        float *ir, *outbuf;
        unsigned n;
        nbins = (unsigned)fftlen_bank / 2u + 1u;
        wms = fftfb_memsize(nbins, 3);
        fb_mem = malloc(wms);
        war = malloc(stft_arena_memsize((unsigned)fftlen_bank));
        bas = stft_arena_memsize((unsigned)fftlen_bank);
        if (fftfb_init(fb_mem, wms, &fbw, (unsigned)fftlen_bank, 44100.0f,
                       freqs, 3, FFTFB_FTYPE_CENTER, FFTFB_SCALE_LINEAR,
                       FFTFB_SHAPE_HANNING, 0.0f, 0)) goto out;
        bms = fftbank_memsize(BLOCK, channels, 3, (unsigned)fftlen_bank);
        bank_mem = malloc(bms);
        bar = malloc(bas);
        if (fftbank_init(bank_mem, bms, &fbb, bar, bas, BLOCK, channels, 3,
                         (unsigned)fftlen_bank)) goto out;
        oc = fftbank_output_channels(fbb);
        ir_len = (unsigned)fftlen_bank - BLOCK + 1u;
        ir = malloc(ir_len * 3 * sizeof(float));
        ir_len = fftbank_ir_from_weights(fbb, fftfb_weights(fbw), ir);
        if (fftbank_set_ir(fbb, ir, ir_len)) goto out;
        outbuf = calloc((size_t)frames * oc, sizeof(float));
        for (k = 0; k + BLOCK <= frames; k += BLOCK)
            fftbank_process(fbb, buf + (size_t)k * channels,
                            outbuf + (size_t)k * oc);
        n = frames - (frames % BLOCK);
        if (n < frames)
            fftbank_process(fbb, buf + (size_t)n * channels,
                            outbuf + (size_t)n * oc);
        wav_write(fout, outbuf, oc, frames);
        rc = 0;
        goto out;
    } else if (!strcmp(algo, "fbpow")) {
        /* STFT -> fftfb band power in dB, dumped as raw float32 per block */
        stft_t *s;
        fftfb_t *fb;
        unsigned nbins, nbands, nb, i;
        size_t ms = stft_memsize(channels, 512, 256, BLOCK);
        size_t as = stft_arena_memsize(512);
        void *ar = malloc(as);
        float freqs[3] = { 250.0f, 1000.0f, 4000.0f };
        float *sre, *sim, *db;
        FILE *fout;
        if (stft_init(malloc(ms), ms, &s, ar, as, channels, 512, 256, BLOCK,
                      STFT_WND_HANN, 1.0f, 0.5f)) goto out;
        nbins = stft_nbins(s);
        {
            size_t fms = fftfb_memsize(nbins, 3);
            if (fftfb_init(malloc(fms), fms, &fb, 512, 44100.0f, freqs, 3,
                           FFTFB_FTYPE_CENTER, FFTFB_SCALE_LINEAR,
                           FFTFB_SHAPE_HANNING, 0.0f, 0)) goto out;
        }
        nbands = fftfb_nbands(fb);
        sre = malloc(nbins * channels * sizeof(float));
        sim = malloc(nbins * channels * sizeof(float));
        db  = malloc(nbands * channels * sizeof(float));
        fout = fopen("fbpow_port.bin", "wb");
        for (k = 0; k + BLOCK <= frames; k += BLOCK) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            fftfb_fbpower_db(fb, sre, sim, channels, db);
            fwrite(db, sizeof(float), nbands * channels, fout);
        }
        fclose(fout);
        (void)nb; (void)i;
    } else if (!strcmp(algo, "stft")) {
        /* STFT round trip with an identity inner plugin: must reproduce the
         * openMHA overlapadd container. */
        stft_t *s;
        unsigned nbins;
        size_t ms = stft_memsize(channels, 512, 256, BLOCK);
        size_t as = stft_arena_memsize(512);
        void *ar = malloc(as);
        float *sre, *sim;
        if (stft_init(malloc(ms), ms, &s, ar, as, channels, 512, 256, BLOCK,
                      STFT_WND_HANN, 1.0f, 0.5f)) goto out;
        nbins = stft_nbins(s);
        sre = malloc(nbins * channels * sizeof(float));
        sim = malloc(nbins * channels * sizeof(float));
        for (k = 0; k + BLOCK <= frames; k += BLOCK) {
            float *blk = buf + (size_t)k * channels;
            stft_wave2spec(s, blk, sre, sim);
            stft_spec2wave(s, sre, sim, blk);
        }
    } else {
        fprintf(stderr, "unknown algo %s\n", algo);
        goto out;
    }

    if (wav_write(fout, buf, channels, frames)) {
        fprintf(stderr, "wav_write failed\n");
        goto out;
    }
    fprintf(stderr, "wrote %s\n", fout);
    rc = 0;
out:
    free(buf);
    return rc;
}
