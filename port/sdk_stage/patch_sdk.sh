#!/bin/bash
# patch_sdk.sh - register FUNC_MHA_KERNEL into the AB159x DSP SDK. Idempotent.
set -e
SDK="/c/IoT_SDK_for_BT_Audio_V5.10.0.AB159x_exe_V5.10.0.AB159x"
# install module dir (idempotent)
rm -rf "$SDK/dsp/middleware/airoha/dspalg/mha_kernel"
cp -r /c/Users/penglei/mha_stage/mha_kernel "$SDK/dsp/middleware/airoha/dspalg/mha_kernel"
echo "INSTALLED: dspalg/mha_kernel"
P="$SDK/dsp/middleware/airoha/dspfw/port/chip/ab159x"
H="$P/inc/dsp/dsp_sdk.h"
C="$P/src/dsp_sdk.c"
M1="$SDK/dsp/project/ab15xx/apps/dsp1_headset_ref_design/XT-XCC/Makefile"
M0="$SDK/dsp/project/ab15xx/apps/dsp0_headset_ref_design/XT-XCC/Makefile"

# insert_after <file> <anchor_substring> <insert_line> <idempotency_token>
insert_after () {
    local f="$1" anchor="$2" ins="$3" token="$4"
    if grep -qF "$token" "$f"; then echo "SKIP: $f ($token present)"; return 0; fi
    local cnt=$(grep -cF "$anchor" "$f" || true)
    if [ "$cnt" != "1" ]; then echo "PATCH FAIL: anchor x$cnt in $f: $anchor"; exit 1; fi
    cp "$f" "$f.orig_mha"
    awk -v a="$anchor" -v i="$ins" '
        !done && index($0, a) > 0 { print; print i; done = 1; next }
        { print }
    ' "$f" > "$f.new"
    if ! grep -qF "$token" "$f.new"; then echo "PATCH FAIL: token missing $f"; rm -f "$f.new"; exit 1; fi
    mv "$f.new" "$f"
    echo "PATCHED: $f ($token)"
}

echo "== 1. dsp_sdk.h enum"
insert_after "$H" \
  'FUNC_SAMPLE,                                /**< FUNCTION type: example for customer. */' \
  '    FUNC_MHA_KERNEL,                            /*< MHA ported kernels (gain/delay/dc_simple). */' \
  'FUNC_MHA_KERNEL'

echo "== 2. dsp_sdk.h working buffer macro"
insert_after "$H" \
  '#define FUNCTION_SAMPLE_MEMORY_SIZE' \
  '#define FUNCTION_MHA_KERNEL_MEMORY_SIZE   (16 * 1024) /* MHA ported kernels */' \
  'FUNCTION_MHA_KERNEL_MEMORY_SIZE'

echo "== 3a. dsp_sdk.c include"
insert_after "$C" \
  '#include "sw_gain_interface.h"' \
  '#include "mha_kernel_stream.h"' \
  'mha_kernel_stream.h'

echo "== 3b. dsp_sdk.c feature function definition"
insert_after "$C" \
  'stream_feature_sample_function = {' \
  'stream_feature_function_t  stream_feature_mha_kernel    = {            FUNC_MHA_KERNEL,  FUNCTION_MHA_KERNEL_MEMORY_SIZE,  0,            stream_function_mha_kernel_initialize, stream_function_mha_kernel_process};' \
  'stream_feature_mha_kernel'

echo "== 4. loopback feature list"
if sed -n '/stream_feature_list_audio_loopback_test\[\] = {/,/};/p' "$C" | grep -q FUNC_MHA_KERNEL; then
    echo "SKIP loopback"
else
    cnt=$(grep -cF '    FUNC_AUDIO_LOOPBACK_TEST,' "$C" || true)
    if [ "$cnt" != "1" ]; then echo "PATCH FAIL: loopback anchor x$cnt"; exit 1; fi
    cp "$C" "$C.orig_mha_lb"
    awk '
        $0 == "    FUNC_AUDIO_LOOPBACK_TEST," && !done {
            print "    FUNC_MHA_KERNEL,"; print; done = 1; next
        }
        { print }
    ' "$C" > "$C.new" && mv "$C.new" "$C"
    echo "PATCHED: loopback list"
fi

echo "== 5. a2dp feature list"
if sed -n '/stream_feature_list_a2dp\[\] = {/,/};/p' "$C" | grep -q FUNC_MHA_KERNEL; then
    echo "SKIP a2dp"
else
    cnt=$(grep -cF '    FUNC_CLK_SKEW_A2DP_DL,' "$C" || true)
    if [ "$cnt" != "1" ]; then echo "PATCH FAIL: a2dp anchor x$cnt"; exit 1; fi
    cp "$C" "$C.orig_mha_a2dp"
    awk '
        $0 == "    FUNC_CLK_SKEW_A2DP_DL," && !done {
            print "    FUNC_MHA_KERNEL,"; print; done = 1; next
        }
        { print }
    ' "$C" > "$C.new" && mv "$C.new" "$C"
    echo "PATCHED: a2dp list"
fi

echo "== 6. DSP0/DSP1 Makefiles"
for M in "$M1" "$M0"; do
    if grep -q "AIR_MHA_KERNEL_ENABLE" "$M"; then
        echo "SKIP (already patched): $M"
    else
        cp "$M" "$M.orig_mha"
        printf '\n###################################################\n# MHA ported kernels (openMHA gain/delay/dc_simple)\nAIR_MHA_KERNEL_ENABLE              := y\ninclude $(strip $(ROOTDIR))/middleware/airoha/dspalg/mha_kernel/module.mk\n' >> "$M"
        echo "PATCHED: $M"
    fi
done

echo "== ALL PATCHES DONE =="
