/* gtfb_port.h - complex gammatone filterbank analyzer, ported from openMHA
 * plugin "gtfb_analyzer" (mha/plugins/gtfb_analyzer, 320 lines).
 *
 * The DSP is a cascade of `order` complex one-pole filters per band, applied
 * to a real input sample that is first scaled by the band's normalisation and
 * phase-correction factor:
 *
 *      x0 = norm_phase[band] * x
 *      state[i] = state[i] * coeff[band] + (i == 0 ? x0 : state[i-1])
 *      y        = state[order-1]
 *
 * i.e. filter_complex() recursed over the order, which is what the recursive
 * helpers below unroll.  The coefficients are NOT computed here: in openMHA they
 * are configuration data ("coeff" / "norm_phase", normally produced offline by
 * the Matlab fitting/analysis scripts), so on the DSP they are a table too.
 *
 * Output packing (plugin doc, gtfb_analyzer_cpp:49):
 *   every band contributes a complex channel pair, real first:
 *     ch0_b0_re ch0_b0_im ch0_b1_re ch0_b1_im ...
 *   i.e. out_channel = (channel*bands + band)*2 + {0,1}
 */
#ifndef GTFB_PORT_H
#define GTFB_PORT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct gtfb gtfb_t;

size_t gtfb_memsize(unsigned channels, unsigned bands, unsigned order,
                    unsigned max_frames);
int  gtfb_init(void *mem, size_t bytes, gtfb_t **g,
               unsigned channels, unsigned bands, unsigned order,
               unsigned max_frames,
               const float *coeff_re, const float *coeff_im,
               const float *norm_re, const float *norm_im);
void gtfb_reset(gtfb_t *g);

/* in:  wave, interleaved, `frames` x channels
 * out: wave, interleaved, `frames` x (channels*bands*2), packed as documented
 *      above.  `out` must hold frames*channels*bands*2 floats. */
void gtfb_process(gtfb_t *g, const float *in, float *out, unsigned frames);

#ifdef __cplusplus
}
#endif
#endif
