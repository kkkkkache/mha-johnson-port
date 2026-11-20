/* stft_alloc.h - bump allocator for kissfft plans.
 *
 * kissfft allocates its plans with KISS_FFT_MALLOC (= malloc by default).  The
 * DSP audio framework forbids heap use, so kiss_fft.c / kiss_fftr.c are
 * compiled with
 *      -DKISS_FFT_MALLOC=mhp_kiss_alloc -DKISS_FFT_FREE=mhp_kiss_free
 * and the plans are carved out of the caller-provided arena (the framework
 * working buffer).  Plans are created once in stft_init and never freed, so a
 * bump allocator is enough.  The arena is process-global: one STFT instance
 * per stream, as in the DSP firmware.
 */
#ifndef MHP_KISS_ALLOC_H
#define MHP_KISS_ALLOC_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* (re)point the bump arena; must be called before stft_init allocates a plan */
void  mhp_kiss_arena_reset(void *mem, size_t bytes);
void *mhp_kiss_alloc(size_t bytes);
void  mhp_kiss_free(void *p);
size_t mhp_kiss_arena_used(void);

#ifdef __cplusplus
}
#endif
#endif
