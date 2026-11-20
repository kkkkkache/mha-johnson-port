/* resample_port.c - see resample_port.h */
#include "resample_port.h"
#include "../common/mhaport.h"
#include <string.h>
#include <math.h>

struct resampler {
    unsigned up, down;
    unsigned channels;
    unsigned irs_len;
    float   *ir;              /* irs_len taps of the interpolation-rate filter */

    /* ringbuffer over source samples */
    float   *ring;            /* ring_frames * channels, interleaved */
    unsigned ring_frames;
    unsigned next_read;       /* index of the oldest source frame  */
    unsigned next_write;      /* index of the first free frame     */
    unsigned contained;       /* frames currently stored           */

    unsigned now_index;       /* position on the interpolated grid */
    int      underflow;

    unsigned src_frag, tgt_frag;
};

/* ---- helpers ----------------------------------------------------------- */
static unsigned mha_gcd(unsigned a, unsigned b)
{
    while (b) { unsigned t = a % b; a = b; b = t; }
    return a;
}

/* MHAFilter::resampling_factors with the default factor 1 */
static int resampling_factors(float src, float tgt, unsigned *up, unsigned *down)
{
    float factor = 1.0f;
    float sp, tp;
    unsigned si, ti, g;
    if (src <= 0.0f || tgt <= 0.0f) return MHAPORT_EINVAL;
    sp = src * factor;
    tp = tgt * factor;
    if (sp != roundf(sp) || tp != roundf(tp)) return MHAPORT_EINVAL;
    si = (unsigned)sp;
    ti = (unsigned)tp;
    if ((float)si != sp || (float)ti != tp) return MHAPORT_EINVAL;
    g = mha_gcd(ti, si);
    *up = ti / g;          /* interpolation rate / source rate */
    *down = si / g;        /* interpolation rate / target rate */
    return MHAPORT_OK;
}

/* MHAFilter's sinc: note the argument already contains the pi factor */
static double mha_sinc(double x)
{
    if (x == 0.0) return 1.0;
    return sin(x) / x;
}

/* MHAWindow::fun_t hanning over [-1,1) used for the anti-aliasing filter */
static void build_irs(float *ir, unsigned n, double q, unsigned up)
{
    unsigned k;
    double sum = 0.0;
    for (k = 0; k < n; k++) {
        /* hanning over the window range: x = -1 + 2k/n */
        double x = -1.0 + 2.0 * (double)k / (double)n;
        double w = 0.5 + 0.5 * cos(M_PI * x);
        ir[k] = (float)(w * mha_sinc(M_PI * q * ((double)k - ((double)n - 1.0) / 2.0)));
        sum += ir[k];
    }
    for (k = 0; k < n; k++)
        ir[k] = (float)((double)ir[k] * (double)up / sum);
}

/* ---- ringbuffer -------------------------------------------------------- */
static float *ring_value(struct resampler *r, unsigned frame, unsigned ch)
{
    unsigned idx = r->next_read + frame;
    if (idx >= r->ring_frames) idx -= r->ring_frames;
    return &r->ring[idx * r->channels + ch];
}

static void ring_write(struct resampler *r, const float *block, unsigned frames)
{
    unsigned k, ch, idx = r->next_write;
    for (k = 0; k < frames; k++) {
        for (ch = 0; ch < r->channels; ch++)
            r->ring[idx * r->channels + ch] = block[ch + r->channels * k];
        if (++idx >= r->ring_frames) idx = 0;
    }
    r->next_write = idx;
    r->contained += frames;
}

static void ring_discard(struct resampler *r, unsigned frames)
{
    r->next_read += frames;
    r->next_read %= r->ring_frames;
    r->contained -= frames;
}

/* ---- sizing (blockprocessing_polyphase_resampling_t ctor) -------------- */
static int compute_layout(unsigned channels, unsigned src_frag, float src_srate,
                          unsigned tgt_frag, float tgt_srate, float irslen,
                          int add_delay,
                          unsigned *up_out, unsigned *down_out,
                          unsigned *irs_samples_out, unsigned *ring_frames_out,
                          unsigned *prefill_out, unsigned *delay_out)
{
    unsigned up, down, irs_samples, interp_src_frag, interp_tgt_frag;
    unsigned interp_min_delay, src_min_delay, prod, m;
    unsigned interp_ring, src_ring, prefill;
    float interp_srate;

    if (resampling_factors(src_srate, tgt_srate, &up, &down)) return MHAPORT_EINVAL;
    interp_srate = src_srate * (float)up;
    if (!(irslen > 0.0f)) return MHAPORT_EINVAL;
    irs_samples = (unsigned)ceilf(irslen * interp_srate);
    if (irs_samples < 1u) irs_samples = 1u;

    interp_src_frag = src_frag * up;
    interp_tgt_frag = tgt_frag * down;

    if (add_delay) {
        interp_min_delay = interp_tgt_frag - mha_gcd(interp_tgt_frag, interp_src_frag);
    } else {
        interp_min_delay = interp_src_frag - mha_gcd(interp_src_frag, interp_tgt_frag);
    }
    src_min_delay = 0u;
    if (interp_min_delay > 0u)
        src_min_delay = (interp_min_delay - 1u) / up + 1u;

    prod = src_min_delay * up;
    m = 2u * ((interp_src_frag > interp_tgt_frag) ? interp_src_frag : interp_tgt_frag);
    interp_ring = prod + m + irs_samples + 1u;
    src_ring = (interp_ring - 1u) / up + 1u;
    prefill = (irs_samples - 1u) / up + 1u;

    *up_out = up;
    *down_out = down;
    *irs_samples_out = irs_samples;
    *ring_frames_out = src_ring;
    *prefill_out = prefill;
    *delay_out = src_min_delay;
    return MHAPORT_OK;
}

size_t resample_memsize(unsigned channels, unsigned source_fragsize,
                        float source_srate, unsigned target_fragsize,
                        float target_srate, float irslen, int add_delay)
{
    unsigned up, down, irs, ring, prefill, delay;
    if (compute_layout(channels, source_fragsize, source_srate,
                       target_fragsize, target_srate, irslen, add_delay,
                       &up, &down, &irs, &ring, &prefill, &delay))
        return 0;
    return sizeof(struct resampler)
         + (size_t)irs * sizeof(float)
         + (size_t)ring * channels * sizeof(float)
         + 64;
}

int resample_init(void *mem, size_t bytes, resampler_t **r,
                  unsigned channels,
                  unsigned source_fragsize, float source_srate,
                  unsigned target_fragsize, float target_srate,
                  float nyquist_ratio, float irslen, int add_delay)
{
    struct resampler *inst;
    uintptr_t base;
    unsigned up, down, irs, ring, prefill, delay;
    double q;
    size_t need;

    if (!mem || !r || channels == 0 || source_fragsize == 0 ||
        target_fragsize == 0)
        return MHAPORT_EINVAL;

    if (compute_layout(channels, source_fragsize, source_srate,
                       target_fragsize, target_srate, irslen, add_delay,
                       &up, &down, &irs, &ring, &prefill, &delay))
        return MHAPORT_EINVAL;

    need = resample_memsize(channels, source_fragsize, source_srate,
                            target_fragsize, target_srate, irslen, add_delay);
    if (bytes < need) return MHAPORT_ENOMEM;

    memset(mem, 0, need);
    base = (uintptr_t)mem;
    inst = (struct resampler *)base;
    base += (sizeof(struct resampler) + 7u) & ~(uintptr_t)7;
    inst->up = up;
    inst->down = down;
    inst->channels = channels;
    inst->irs_len = irs;
    inst->src_frag = source_fragsize;
    inst->tgt_frag = target_fragsize;
    inst->ir = (float *)base; base += (size_t)irs * sizeof(float);
    base = (base + 7u) & ~(uintptr_t)7;
    inst->ring = (float *)base;
    inst->ring_frames = ring;
    inst->next_read = 0;
    inst->next_write = prefill;      /* prefilled_frames of zeros */
    inst->contained = prefill;
    inst->now_index = up * prefill - 1;
    inst->underflow = 0;

    q = (double)nyquist_ratio / (double)((up > down) ? up : down);
    build_irs(inst->ir, irs, q, up);

    /* the add_delay variant writes a zero delay line first
     * (resampling->write(delay)); the storage is already zeroed, so only the
     * write pointers need to advance */
    if (add_delay && delay > 0u) {
        inst->next_write = (inst->next_write + delay) % inst->ring_frames;
        inst->contained += delay;
    }
    *r = inst;
    return MHAPORT_OK;
}

unsigned resample_up(const resampler_t *r) { return r->up; }
unsigned resample_down(const resampler_t *r) { return r->down; }
unsigned resample_source_fragsize(const resampler_t *r) { return r->src_frag; }
unsigned resample_target_fragsize(const resampler_t *r) { return r->tgt_frag; }

void resample_write(resampler_t *r, const float *block)
{
    if (r->underflow) return;
    ring_write(r, block, r->src_frag);
}

/* polyphase_resampling_t::readable_frames */
static unsigned readable_frames(const struct resampler *r)
{
    unsigned long interp = (unsigned long)r->contained * r->up;
    if (interp < r->now_index) return 0u;
    return (unsigned)((interp - r->now_index + r->down - 1u) / r->down);
}

int resample_can_read(const resampler_t *r)
{
    return readable_frames(r) >= r->tgt_frag;
}

void resample_read(resampler_t *r, float *out)
{
    unsigned out_index, ch;
    unsigned tgt = r->tgt_frag;
    /* sentinel value of the reference implementation */
    unsigned input_index = (unsigned)-1;

    memset(out, 0, (size_t)tgt * r->channels * sizeof(float));
    if (r->underflow) return;

    for (out_index = 0; out_index < tgt; out_index++) {
        unsigned conv_index;
        input_index = r->now_index / r->up;
        conv_index = r->now_index - input_index * r->up;

        for (; conv_index < r->irs_len; ) {
            if (input_index == (unsigned)-1) {
                r->underflow = 1;
                return;
            }
            for (ch = 0; ch < r->channels; ch++) {
                float in = *ring_value(r, input_index, ch);
                out[ch + r->channels * out_index] += in * r->ir[conv_index];
            }
            --input_index;
            conv_index += r->up;
        }
        r->now_index += r->down;
    }

    if (input_index != (unsigned)-1) {
        ring_discard(r, input_index);
        r->now_index -= input_index * r->up;
    }
}
