/* nlms_ref.h - verbatim-transcription reference of the original
 * nlms_wave.cpp algorithm (see nlms_ref.c) */
#ifndef NLMS_REF_H
#define NLMS_REF_H
#include <stddef.h>
void nlms_ref_init(unsigned channels, unsigned ntaps, unsigned frames);
void nlms_ref_process(const float *u, const float *d, const float *e,
                      const float *sUD, float *out, unsigned frames,
                      float rho, float c, unsigned norm_type,
                      unsigned estim_type, float lambda_smooth, int n_no_update);
#endif
