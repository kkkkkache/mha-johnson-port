/* kiss_fft_alloc_cfg.h - force-included into kiss_fft.c / kiss_fftr.c so their
 * plan allocations come from the caller arena instead of malloc
 * (the DSP framework forbids heap use). */
#ifndef KISS_FFT_ALLOC_CFG_H
#define KISS_FFT_ALLOC_CFG_H
#include "stft_alloc.h"
#undef KISS_FFT_MALLOC
#undef KISS_FFT_FREE
#define KISS_FFT_MALLOC mhp_kiss_alloc
#define KISS_FFT_FREE   mhp_kiss_free
#endif
