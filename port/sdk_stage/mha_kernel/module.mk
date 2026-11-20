###################################################
# MHA ported kernels
#   time domain : gain delay dc_simple iir softclip levelmeter (+fshift nlms)
#   frequency   : stft fftfb fftbank dc mband (kissfft based)
MHA_KERNEL_PATH = $(MIDDLEWARE_PROPRIETARY)/dspalg/mha_kernel

ifeq ($(AIR_MHA_KERNEL_ENABLE), y)
    C_SRC += $(MHA_KERNEL_PATH)/mha_kernel_stream.c \
             $(MHA_KERNEL_PATH)/gain_port.c \
             $(MHA_KERNEL_PATH)/delay_port.c \
             $(MHA_KERNEL_PATH)/dc_simple_port.c \
             $(MHA_KERNEL_PATH)/iir_port.c \
             $(MHA_KERNEL_PATH)/softclip_port.c \
             $(MHA_KERNEL_PATH)/levelmeter_port.c \
             $(MHA_KERNEL_PATH)/stft_alloc.c \
             $(MHA_KERNEL_PATH)/kiss_fft.c \
             $(MHA_KERNEL_PATH)/kiss_fftr.c \
             $(MHA_KERNEL_PATH)/stft_port.c \
             $(MHA_KERNEL_PATH)/fftfb_port.c \
             $(MHA_KERNEL_PATH)/fftbank_port.c \
             $(MHA_KERNEL_PATH)/dc_port.c \
             $(MHA_KERNEL_PATH)/mband_port.c \
             $(MHA_KERNEL_PATH)/sine_port.c \
             $(MHA_KERNEL_PATH)/fader_port.c \
             $(MHA_KERNEL_PATH)/specops_port.c \
             $(MHA_KERNEL_PATH)/firdesign_port.c \
             $(MHA_KERNEL_PATH)/levelmatch_port.c \
             $(MHA_KERNEL_PATH)/resample_port.c \
             $(MHA_KERNEL_PATH)/gtfb_port.c \
             $(MHA_KERNEL_PATH)/afc_port.c \
             $(MHA_KERNEL_PATH)/npest_port.c \
             $(MHA_KERNEL_PATH)/nsc_port.c \
             $(MHA_KERNEL_PATH)/adm_port.c \
             $(MHA_KERNEL_PATH)/adm_design.c \
             $(MHA_KERNEL_PATH)/wn_port.c \
             $(MHA_KERNEL_PATH)/mha_chain.c
    # kissfft plan allocation must come from the working buffer, not the heap
    CFLAGS += -include $(MHA_KERNEL_PATH)/kiss_fft_alloc_cfg.h
endif

###################################################
# include path

ifeq ($(AIR_MHA_KERNEL_ENABLE),y)
    INC += $(MHA_KERNEL_PATH)
endif
