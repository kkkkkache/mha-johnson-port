/* firdesign_port.h - windowed FIR design, ported from
 *   MHAFilter::fir_lp            (libmha/src/mha_filter.cpp:215)
 *   MHAFilter::smoothspec_t      (spec2fir, linear phase)
 *   MHAWindow::fun_t             (window generator)
 *
 * fir_lp builds its target magnitude response on an FFT grid of length fs, so
 * one bin is exactly 1 Hz, then inverse-transforms with a Hamming window:
 *
 *   spec[k] = 1                      for k < f_pass
 *           = hanning(0.5*(k-f_pass)/(f_stop-f_pass))   for f_pass <= k < f_stop
 *           = 0                      for k >= f_stop
 *   fir     = spec2fir(spec, fftlen = (unsigned)fs, hamming(order, -1..1))
 *
 * spec2fir (linear phase) is the same routine the filterbank uses: inverse FFT
 * without scaling, split window around the impulse response, scale by 1/fftlen
 * and shift the a-causal IR to the start.  Note that the split halves swap
 * between the windowing step and the copy step (see fftbank_port.c) - that
 * asymmetry is part of the reference behaviour and is reproduced here.
 *
 * COST: an fftlen = fs (e.g. 44100) transform.  That is fine offline or at
 * plugin prepare time on a host, but it is far too much scratch memory for the
 * DSP working buffer: on the DSP the coefficients should be designed offline
 * and shipped as a table.  This module is therefore the *design-time* tool.
 */
#ifndef FIRDESIGN_PORT_H
#define FIRDESIGN_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    FIRDESIGN_WND_HANNING = 0,
    FIRDESIGN_WND_HAMMING,
    FIRDESIGN_WND_RECT,
    FIRDESIGN_WND_BARTLETT,
    FIRDESIGN_WND_BLACKMAN
} firdesign_window_t;

/* plans live in the caller arena (see stft_alloc.h); the arena must be at
 * least firdesign_arena_memsize(fftlen) bytes */
size_t firdesign_arena_memsize(unsigned fftlen);
/* scratch needed by firdesign_spec2fir */
size_t firdesign_scratch_memsize(unsigned fftlen);
/* scratch needed by firdesign_lowpass (= spec2fir scratch + its own magnitude
 * spectrum, which is placed after the spec2fir area to avoid aliasing) */
size_t firdesign_lowpass_scratch_memsize(unsigned fftlen);

/* generic linear-phase spec2fir: spec is given as real/imag arrays of
 * fftlen/2+1 bins (one channel).  fir_out must hold window_len samples. */
void firdesign_spec2fir(const float *spec_re, const float *spec_im,
                        unsigned fftlen, firdesign_window_t wnd,
                        unsigned window_len, void *scratch,
                        void *arena, size_t arena_bytes, float *fir_out);

/* MHAFilter::fir_lp: returns `order` coefficients */
void firdesign_lowpass(float f_pass, float f_stop, float fs, unsigned order,
                       void *scratch, void *arena, size_t arena_bytes,
                       float *fir_out);

#ifdef __cplusplus
}
#endif
#endif
