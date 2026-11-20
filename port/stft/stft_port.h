/* stft_port.h - STFT (short-time Fourier transform) container, ported from
 * openMHA's overlapadd plugin (mha/plugins/overlapadd/overlapadd.cpp) and the
 * FFT layer it uses (MHASignal::fft_t, libmha/src/mha_signal.cpp).
 * The FFT backend is kissfft instead of FFTW2 (same transform, same scaling).
 *
 * Reproduced exactly:
 *   forward per block of P = fragsize frames:
 *     1. slide the M = wndlen input history by P, append the new block
 *     2. zero a buffer of N = fftlen, place the history at offset n_pad1
 *        (n_pad1 = (unsigned)(wndpos*(N-M)), n_pad2 = N-M-n_pad1)
 *     3. multiply the M windowed samples by prewnd
 *     4. real FFT with 1/N pre-scaling (fft_t::scale = 1.0/nfft)
 *   inverse per spectrum:
 *     5. inverse real FFT (no extra scaling -> round trip is identity)
 *     6. multiply the whole N buffer by postwnd
 *     7. slide the N accumulator by P and add
 *     8. output = first P frames of the accumulator
 *
 * Window / scaling (overlapadd_t ctor):
 *      w[k] = fun(xmin1 + k*(xmax-xmin)/n),  xmin1 = -1, n = wndlen
 *      hann(x) = 0.5 + 0.5*cos(pi*x)  (0 outside [-1,1))
 *      rms_of_window = sqrt(sumsq(prewnd)/wndlen)
 *      zeropadding_compensation = sqrt(fftlen/wndlen)
 *      scale_fac = zeropadding_compensation / rms_of_window
 *      scale_postfac = scale_fac * wndlen / (2*fragsize) * wndtype_factor
 *      prewnd *= scale_fac ; postwnd *= 1/scale_postfac
 *   wndtype_factor: hann/bartlett/user 1.0, rect 2.0, hamming 1.08,
 *                   blackman 0.847585 when wndlen/fragsize==2 else 0.84
 *
 * Layouts (matching openMHA, and they differ!):
 *   wave:  interleaved  buf[ch + channels*k]
 *   spec:  channel-major buf[ch*nbins + bin], nbins = fftlen/2 + 1
 */
#ifndef STFT_PORT_H
#define STFT_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    STFT_WND_HANN = 0,
    STFT_WND_RECT,
    STFT_WND_HAMMING,
    STFT_WND_BLACKMAN,
    STFT_WND_BARTLETT
} stft_window_t;

typedef struct stft stft_t;

/* plan arena needed in addition to stft_memsize (kissfft plan structs) */
size_t stft_arena_memsize(unsigned fftlen);
size_t stft_memsize(unsigned channels, unsigned fftlen, unsigned wndlen,
                    unsigned fragsize);
/* `arena`/`arena_bytes` hold the kissfft plans (must outlive the instance) */
int    stft_init(void *mem, size_t bytes, stft_t **s,
                 void *arena, size_t arena_bytes,
                 unsigned channels, unsigned fftlen, unsigned wndlen,
                 unsigned fragsize, stft_window_t wnd, float wndexp,
                 float wndpos);

/* wave block (fragsize frames, interleaved) -> spectrum (channel-major) */
void stft_wave2spec(stft_t *s, const float *wave, float *re, float *im);
/* spectrum -> wave block (fragsize frames, interleaved) */
void stft_spec2wave(stft_t *s, const float *re, const float *im, float *wave);

unsigned stft_nbins(const stft_t *s);
unsigned stft_frames(const stft_t *s);
unsigned stft_fragsize(const stft_t *s);
unsigned stft_channels(const stft_t *s);

#ifdef __cplusplus
}
#endif
#endif
