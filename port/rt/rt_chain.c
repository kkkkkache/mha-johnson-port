/* rt_chain.c - real-time JACK wrapper around the ported hearing-aid chain
 * (port/chain/mha_chain.c).
 *
 *   system:capture_* -> [full mha_chain] -> system:playback_*
 *
 * The chain processes fixed hop-sized blocks; JACK delivers smaller
 * periodic buffers, so the wrapper accumulates `hop` frames, runs
 * mha_chain_process once per hop, and drains the result across the next
 * callbacks.  Added latency: hop (STFT) + accumulator (<= hop).
 *
 * usage: rt_chain [options]
 *   --no-hpf --no-comp --no-wn --no-nr --no-bands --no-coh --no-fshift --no-lim
 *       disable that stage (default: everything except BEAM/AFC on)
 *   --beam   enable the ADM (needs >= 2 real microphones, front/rear pairs
 *            0/1 -> hard-coded routing of the two capture ports)
 *   --afc    enable the feedback canceller (d_roundtrip = hop; only
 *            meaningful with a real acoustic loop)
 *   --gain <dB>   live pre-gain, default 0
 *   --list   print the stage switches and exit
 *
 * Ctrl-C: clean shutdown, prints final diagnostics.
 */
#include <jack/jack.h>
#include <stdatomic.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include "../common/mhaport.h"
#include "../chain/mha_chain.h"

#define HOP        128u     /* STFT hop (fftlen/2)                      */
#define FFTLEN     256u     /* STFT length; 2.9 ms per hop @44.1 kHz    */
#define MAXBLOCK   1024u    /* chain max_block; >= any JACK period      */

static jack_client_t  *client;
static jack_port_t    *in_p[2], *out_p[2];
static mha_chain_t    *chain;
static float          *accin, *accout;   /* hop*2 each */
static unsigned        hop = HOP;         /* STFT hop; fixed after startup */
static unsigned        in_pos, drain_pos;
static int             out_valid;
static atomic_int      quit_flag = 0;
static atomic_uint     xruns = 0;
static atomic_int      dup_mono = 0;     /* only one capture port wired */
static atomic_ullong   cb_count = 0;

static void on_signal(int sig) { (void)sig; atomic_store(&quit_flag, 1); }

static int on_process(jack_nframes_t nframes, void *arg)
{
    (void)arg;
    const float *in0 = jack_port_get_buffer(in_p[0], nframes);
    const float *in1 = jack_port_get_buffer(in_p[1], nframes);
    float *o0 = jack_port_get_buffer(out_p[0], nframes);
    float *o1 = jack_port_get_buffer(out_p[1], nframes);
    int dup = atomic_load(&dup_mono);
    unsigned i;

    if (!in0 || !in1 || !o0 || !o1) return 0;

    for (i = 0; i < nframes; i++) {
        /* capture */
        accin[(size_t)in_pos * 2u]      = in0[i];
        accin[(size_t)in_pos * 2u + 1u] = dup ? in0[i] : in1[i];
        in_pos++;

        /* one full hop -> run the chain */
        if (in_pos == hop) {
            mha_chain_process(chain, accin, accout, hop);
            in_pos = 0;
            out_valid = 1;
            drain_pos = 0;
        }

        /* drain the processed output */
        if (out_valid) {
            o0[i] = accout[(size_t)drain_pos * 2u];
            o1[i] = accout[(size_t)drain_pos * 2u + 1u];
            drain_pos++;
        } else {
            o0[i] = 0.0f;
            o1[i] = 0.0f;
        }
    }
    atomic_fetch_add(&cb_count, 1);
    return 0;
}

static int on_xrun(void *arg) { (void)arg; atomic_fetch_add(&xruns, 1); return 0; }

int main(int argc, char **argv)
{
    mha_chain_cfg_t cfg;
    mha_chain_t *ch = NULL;
    void *mem, *arena;
    size_t msz, asz;
    jack_options_t jopt = JackNullOption;
    jack_status_t jst;
    float gain_db = 0.0f;
    float fs_df = 0.0f;         /* 0 = keep the band-limited default */
    int fitting = 0;
    unsigned i;
    int no[16];     /* per-stage --no flags, indexed by mha_stage_t */
    int want_beam = 0, want_afc = 0;
    const char *stage_name[10] = {
        "hpf", "beam", "comp", "afc", "wn", "nr", "bands", "fshift", "lim", 0
    };

    memset(no, 0, sizeof(no));
    for (i = 1; i < (unsigned)argc; i++) {
        if (!strcmp(argv[i], "--no-hpf"))        no[MHA_STAGE_HPF] = 1;
        else if (!strcmp(argv[i], "--no-comp"))  no[MHA_STAGE_COMP] = 1;
        else if (!strcmp(argv[i], "--no-wn"))    no[MHA_STAGE_WINDNOISE] = 1;
        else if (!strcmp(argv[i], "--no-nr"))    no[MHA_STAGE_NOISE_RED] = 1;
        else if (!strcmp(argv[i], "--no-bands")) no[MHA_STAGE_BANDS] = 1;
        else if (!strcmp(argv[i], "--no-coh"))   no[MHA_STAGE_COHERENCE] = 1;
        else if (!strcmp(argv[i], "--no-fshift"))no[MHA_STAGE_FSHIFT] = 1;
        else if (!strcmp(argv[i], "--no-lim"))   no[MHA_STAGE_LIMITER] = 1;
        else if (!strcmp(argv[i], "--beam"))     want_beam = 1;
        else if (!strcmp(argv[i], "--afc"))      want_afc = 1;
        else if (!strcmp(argv[i], "--gain") && (int)i + 1 < argc) gain_db = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--fshift-df") && (int)i + 1 < argc) fs_df = (float)atof(argv[++i]);
        else if (!strcmp(argv[i], "--fitting")) fitting = 1;
        else if (!strcmp(argv[i], "--list")) {
            printf("on by default: hpf comp wn nr bands coh fshift lim\n"
                   "off by default: beam afc\n"
                   "usage: rt_chain [--no-<stage>]... [--beam] [--afc] [--gain <dB>]\n"
                   "                [--fshift-df <Hz>] [--fitting]\n"
                   "  --fshift-df <Hz>  full-band frequency shift (demo: 300 is clearly audible)\n"
                   "  --fitting         install an exaggerated WDRC prescription so the\n"
                   "                    compressor is audible (+30 dB for quiet, -10 for loud)\n");
            return 0;
        }
        else { fprintf(stderr, "unknown option %s (see --list)\n", argv[i]); return 2; }
    }

    signal(SIGINT, on_signal);
    signal(SIGTERM, on_signal);

    client = jack_client_open("rt_chain", jopt, &jst);
    if (!client) {
        fprintf(stderr, "cannot connect to the JACK server - "
                        "start qjackctl (or jackd) first\n");
        return 1;
    }

    {
        jack_nframes_t rate = jack_get_sample_rate(client);
        jack_nframes_t period = jack_get_buffer_size(client);
        if (rate < 16000u) {
            fprintf(stderr, "JACK sample rate %u too low (need >= 16000)\n", rate);
            return 1;
        }
        if (HOP % period != 0u) {
            fprintf(stderr, "JACK period %u must divide the chain hop %u "
                            "(run jackd with -p 64 or -p 128)\n", period, HOP);
            return 1;
        }

        mha_chain_cfg_default(&cfg, 2u, 2u, rate, MAXBLOCK);
        cfg.fft.fftlen   = FFTLEN;
        cfg.fft.wndlen   = FFTLEN;
        cfg.fft.fragsize = HOP;             /* the STFT hop                 */
        hop = HOP;
        cfg.hpf.enabled  = 1;
        cfg.comp.enabled = 1;
        cfg.wn.enabled   = 1;
        cfg.nr.enabled   = 1;
        cfg.bands.enabled= 1;
        if (fitting) {
            /* exaggerated WDRC prescription: grid 0..120 dB SPL, +30 dB for
             * quiet speech, -10 dB for loud input - compression becomes
             * audible without real fitting data */
            static const float row[5] = { 30.0f, 30.0f, 10.0f, 0.0f, -10.0f };
            unsigned r, rows = cfg.bands.nbands * 2u;
            float *tab = malloc((size_t)rows * 5u * sizeof(float));
            for (r = 0; r < rows; r++)
                memcpy(tab + (size_t)r * 5u, row, sizeof(row));
            cfg.bands.gain_table_db = tab;
            cfg.bands.table_len     = 5u;
            cfg.bands.gt_min_db     = 0.0f;
            cfg.bands.gt_step_db    = 30.0f;
        }
        cfg.coh.enabled  = 1;
        cfg.fshift.enabled = 1;
        cfg.lim.enabled  = 1;
        cfg.lim.start_db = 89.5f;           /* 0.6 FS soft limit            */
        if (want_beam) {
            static unsigned front[2] = { 0u, 1u }, rear[2] = { 1u, 0u };
            static float nofir[2] = { 1.0f, 0.0f };
            cfg.beam.enabled   = 1;
            cfg.beam.n_adm     = 2;
            cfg.beam.front_ch  = front;
            cfg.beam.rear_ch   = rear;
            cfg.beam.lp_fir    = nofir;  cfg.beam.lp_order = 2;
            cfg.beam.decomb_fir= nofir;  cfg.beam.decomb_order = 2;
        }
        if (want_afc) {
            cfg.afc.enabled       = 1;
            cfg.afc.ntaps         = 64;
            cfg.afc.d_forward     = 16;
            cfg.afc.d_roundtrip   = HOP;      /* best guess; tune on target */
            cfg.afc.d_update      = HOP - 1;
            cfg.afc.blocks_no_update = 2;
            cfg.afc.min_const     = 1e-6f;
        }
        /* apply --no-<stage> switches (instances still get built, matching
         * the plugin-freedom to toggle at runtime) */
        for (i = 0; i < 10u && stage_name[i]; i++) {
            if (no[i]) {
                mha_stage_t st = (mha_stage_t)i;
                switch (st) {
                case MHA_STAGE_HPF:        cfg.hpf.enabled    = 0; break;
                case MHA_STAGE_COMP:       cfg.comp.enabled   = 0; break;
                case MHA_STAGE_WINDNOISE:  cfg.wn.enabled     = 0; break;
                case MHA_STAGE_NOISE_RED:  cfg.nr.enabled     = 0; break;
                case MHA_STAGE_BANDS:      cfg.bands.enabled  = 0; break;
                case MHA_STAGE_COHERENCE:  cfg.coh.enabled    = 0; break;
                case MHA_STAGE_FSHIFT:     cfg.fshift.enabled = 0; break;
                case MHA_STAGE_LIMITER:    cfg.lim.enabled    = 0; break;
                default: break;
                }
            }
        }

        if (fs_df != 0.0f) {
            /* demo: widen the shift to the full band so it is clearly audible
             * (the default only moves content above 4 kHz by 40 Hz) */
            cfg.fshift.fmin = 0.0f;
            cfg.fshift.fmax = 16000.0f;   /* clamped to srate/2 at init */
            cfg.fshift.df = fs_df;
        }

        msz = mha_chain_memsize(&cfg);
        asz = mha_chain_arena_memsize(&cfg);
        mem = malloc(msz);
        arena = malloc(asz);
        if (!mem || !arena || mha_chain_init(mem, msz, &ch, arena, asz, &cfg)) {
            fprintf(stderr, "chain init failed (channels=2 required: "
                            "coherence is binaural)\n");
            return 1;
        }
        chain = ch;
        if (gain_db != 0.0f) {
            float g[2] = { gain_db, gain_db };
            mha_chain_set_gain_db(chain, g);
        }
        if (fitting)
            printf("fitting: +30 dB < 30 dB SPL, 0 dB @ 60, -10 dB > 90 (WDRC audible)\n");

        accin  = calloc(HOP * 2u, sizeof(float));
        accout = calloc(HOP * 2u, sizeof(float));
        in_pos = 0; drain_pos = 0; out_valid = 0;

        printf("jack: %u Hz, period %u | chain: hop %u, fft %u | "
               "latency ~ %.1f ms (hop + accumulator)\n",
               rate, period, HOP, FFTLEN,
               1000.0 * ((double)(HOP + HOP)) / rate);
    }

    in_p[0] = jack_port_register(client, "in_l",  JACK_DEFAULT_AUDIO_TYPE, JackPortIsInput,  0);
    in_p[1] = jack_port_register(client, "in_r",  JACK_DEFAULT_AUDIO_TYPE, JackPortIsInput,  0);
    out_p[0]= jack_port_register(client, "out_l", JACK_DEFAULT_AUDIO_TYPE, JackPortIsOutput, 0);
    out_p[1]= jack_port_register(client, "out_r", JACK_DEFAULT_AUDIO_TYPE, JackPortIsOutput, 0);
    if (!in_p[0] || !in_p[1] || !out_p[0] || !out_p[1]) {
        fprintf(stderr, "port registration failed\n");
        return 1;
    }
    jack_set_process_callback(client, on_process, NULL);
    jack_set_xrun_callback(client, on_xrun, NULL);
    if (jack_activate(client)) {
        fprintf(stderr, "cannot activate JACK client\n");
        return 1;
    }

    /* auto-wire to the system ports; failures are fine (qjackctl wiring).
     * with the openMHA-analysis aggregate: playback_1/2 = BlackHole probe
     * (Friture), playback_3/4 = the audible device (headphones/speakers) */
    jack_connect(client, "system:capture_1", "rt_chain:in_l");
    jack_connect(client, "system:capture_2", "rt_chain:in_r");
    jack_connect(client, "rt_chain:out_l", "system:playback_1");
    jack_connect(client, "rt_chain:out_r", "system:playback_2");
    jack_connect(client, "rt_chain:out_l", "system:playback_3");
    jack_connect(client, "rt_chain:out_r", "system:playback_4");

    printf("running - Ctrl-C to stop. toggle wiring in qjackctl as usual.\n");
    while (!atomic_load(&quit_flag)) {
        usleep(200000);
        /* refresh the mono-duplicate flag outside the audio callback */
        {
            int one = jack_port_connected(in_p[0]);
            int two = jack_port_connected(in_p[1]);
            atomic_store(&dup_mono, (one != 0 && two == 0) ? 1 : 0);
        }
    }

    jack_deactivate(client);
    jack_client_close(client);

    printf("\n--- diagnostics ---\n"
           "callbacks      : %llu\n"
           "xruns          : %u\n"
           "out peak (FS)  : %.4f\n"
           "non-finite cnt : %u\n"
           "afc recoveries : %u\n",
           (unsigned long long)atomic_load(&cb_count),
           atomic_load(&xruns),
           mha_chain_out_peak(chain),
           mha_chain_nfc_count(chain),
           mha_chain_afc_recoveries(chain));

    (void)stage_name;
    return 0;
}
