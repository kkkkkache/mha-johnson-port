/* mha_kernel_stream.h - stream_feature glue for the ported openMHA kernels
 * (gain / delay / iir / softclip / levelmeter, optional dc_simple) on the
 * Airoha AB159x DSP.  Registered as FUNC_MHA_KERNEL in the stream feature
 * tables.
 */
#ifndef MHA_KERNEL_STREAM_H
#define MHA_KERNEL_STREAM_H

#include <stdint.h>
#include <stdbool.h>

/* working buffer reserved by the framework for FUNC_MHA_KERNEL.
 * Budget with 2 channels @48 kHz: gain+delay+iir+softclip+levelmeter(480
 * frames) + 512-frame float block = ~8.5 KB, so 16 KB leaves headroom for
 * dc_simple (~4.2 KB) when it is enabled. */
#ifndef FUNCTION_MHA_KERNEL_MEMORY_SIZE
#define FUNCTION_MHA_KERNEL_MEMORY_SIZE   (16 * 1024)
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* framework entries (stream_feature_entry_t compatible: bool (*)(void *)) */
bool stream_function_mha_kernel_initialize(void *para);
bool stream_function_mha_kernel_process(void *para);

/* realtime gain, dB (identical for all channels) */
void mha_kernel_rt_set_gain(float gain_l, float gain_r);

#ifdef __cplusplus
}
#endif
#endif
