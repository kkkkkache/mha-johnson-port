#!/bin/bash
# Port validation: original openMHA plugin (reference) vs ported kernel.
# Run from port/tests/:  ./run_all.sh /path/to/openMHA
set -e
OMHA="${1:-$(cd ../.. && pwd)}"
MHA_BIN="$OMHA/mha/frameworks/arm64-Darwin-clang/mha"
LIBMHA="$OMHA/mha/libmha/arm64-Darwin-clang"

export MHA_LIBRARY_PATH="$HOME/.local/lib/openmha-plugins"
export DYLD_LIBRARY_PATH="$LIBMHA"

echo "== 1. generate input"
python3 gen_input.py test_input.wav

echo "== 2. build harness"
cc -O2 -std=c99 -Wall -I../common -I../stft -I../fftfb -I../fftbank -I../dc -I../mband -I../sine -I../fader -I../specops -I../iir -I../firdesign -I../levelmatch -I../resample -I../gtfb -I../afc -I../nr -I../adm -I../windnoise -I../fshift -I../coherence harness.c \
   ../gain/gain_port.c ../delay/delay_port.c ../dc_simple/dc_simple_port.c \
   ../iir/iir_port.c ../softclip/softclip_port.c ../stft/stft_port.c \
   ../stft/stft_alloc.c ../fftfb/fftfb_port.c ../fftbank/fftbank_port.c \
   ../specops/specops_port.c ../firdesign/firdesign_port.c ../levelmatch/levelmatch_port.c \
   ../resample/resample_port.c ../gtfb/gtfb_port.c ../afc/afc_port.c \
   ../nr/npest_port.c ../nr/nsc_port.c ../adm/adm_port.c ../adm/adm_design.c \
   ../windnoise/wn_port.c ../fshift/fshift_port.c ../coherence/coherence_port.c \
   ../dc/dc_port.c ../mband/mband_port.c ../sine/sine_port.c ../fader/fader_port.c \
   -include ../stft/kiss_fft_alloc_cfg.h ../stft/kiss_fft.c ../stft/kiss_fftr.c \
   -lm -o harness

echo "== 3. reference outputs (original plugins, offline mha)"
cd "$OMHA/examples/00-gain"
python3 "$OMHA/port/tests/gen_input.py" "$OMHA/port/tests/test_input16.wav" mono 16000
python3 "$OMHA/port/tests/gen_input.py" "$OMHA/port/tests/test_wind16.wav" wind
cp "$OMHA/examples/02-adaptive-differential-microphone/1speaker_diffNoise_4ch.wav" \
   "$OMHA/port/tests/test_adm4.wav"
for name in gain delay dc_simple iir softclip sine fader lmatch resample gtfb nr wn; do
    case "$name" in
        nr) cp "$OMHA/port/tests/ref_$name.cfg" "$OMHA/port/tests/test_input16.wav" . ;;
        wn) cp "$OMHA/port/tests/ref_$name.cfg" "$OMHA/port/tests/test_wind16.wav" . ;;
        *)  cp "$OMHA/port/tests/ref_$name.cfg" "$OMHA/port/tests/test_input.wav" . ;;
    esac
    MHA_LIBRARY_PATH="$MHA_LIBRARY_PATH" DYLD_LIBRARY_PATH="$DYLD_LIBRARY_PATH" \
        timeout 60 "$MHA_BIN" "?read:ref_$name.cfg" "cmd=start" "cmd=quit" 2>&1 | rg -i "error" && exit 1 || true
    [ -f "ref_$name.wav" ] || { echo "reference $name missing"; exit 1; }
    mv "ref_$name.wav" "$OMHA/port/tests/ref_$name.wav"
    rm -f "ref_$name.cfg" "test_input.wav" "test_input16.wav" "test_wind16.wav"
done
cd - > /dev/null

echo "== 3c. fshift + coherence references (binaural input)"
cd "$OMHA/examples/00-gain"
python3 "$OMHA/port/tests/gen_input.py" "$OMHA/port/tests/test_bin16.wav" binaural
for name in fshift fshiftdn coherence; do
    cp "$OMHA/port/tests/ref_$name.cfg" "$OMHA/port/tests/test_bin16.wav" .
    MHA_LIBRARY_PATH="$MHA_LIBRARY_PATH" DYLD_LIBRARY_PATH="$DYLD_LIBRARY_PATH" \
        timeout 60 "$MHA_BIN" "?read:ref_$name.cfg" "cmd=start" "cmd=quit" 2>&1 | rg -i "error" && exit 1 || true
    [ -f "ref_$name.wav" ] || { echo "reference $name missing"; exit 1; }
    mv "ref_$name.wav" "$OMHA/port/tests/ref_$name.wav"
    rm -f "ref_$name.cfg" "test_bin16.wav"
done
cd - > /dev/null

echo "== 3a. adm reference (official example 02 chain, mu_beta = 0 so that the
#    chaotic beta loop cannot amplify float rounding; the adaptive beta
#    trajectory is validated against the bare ADM<> class, see README)"
cd "$OMHA/examples/02-adaptive-differential-microphone"
cp "$OMHA/port/tests/test_adm4.wav" .
cp "$OMHA/port/tests/ref_adm.cfg" .
echo "mha.adm.mu_beta = [0 0]" >> ref_adm.cfg
MHA_LIBRARY_PATH="$MHA_LIBRARY_PATH" DYLD_LIBRARY_PATH="$DYLD_LIBRARY_PATH" \
    timeout 120 "$MHA_BIN" "?read:ref_adm.cfg" "cmd=start" "cmd=quit" 2>&1 | grep -i error && exit 1 || true
mv ref_adm.wav "$OMHA/port/tests/ref_adm.wav"
rm -f ref_adm.cfg test_adm4.wav 1speaker_diffNoise_4ch_OUT.wav
cd - > /dev/null

echo "== 3b. afc reference (1:1 transcription afc_ref.c; closed-loop adaptation
#    amplifies any FP-contraction difference vs the .so, so the automated
#    reference is the transcription, itself validated against the plugin)"
cc -O2 -std=c99 -o afc_ref afc_ref.c -lm
python3 gen_input.py test_input_mono.wav mono
./afc_ref test_input_mono.wav ref_afc.wav >/dev/null 2>&1

echo "== 4. port kernel outputs"
for name in gain delay dc_simple iir softclip sine fader lmatch resample gtfb; do
    ./harness $name test_input.wav port_$name.wav
done
./harness afc test_input_mono.wav port_afc.wav
python3 gen_input.py test_input16.wav mono 16000
python3 gen_input.py test_wind16.wav wind
ADM_MU=0 ./harness adm test_adm4.wav port_adm.wav
./harness nr test_input16.wav port_nr.wav
./harness wn test_wind16.wav port_wn.wav
./harness fshift test_bin16.wav port_fshift.wav
FSHIFT_DF=-500 ./harness fshift test_bin16.wav port_fshiftdn.wav
./harness coh test_bin16.wav port_coh.wav

echo "== 4b. chain integration test (standard HA chain, per-stage switches)"
cc -O2 -std=c99 -w -I../common -I../stft -I../fftfb -I../fftbank -I../dc -I../mband \
   -I../sine -I../fader -I../specops -I../iir -I../firdesign -I../levelmatch \
   -I../resample -I../gtfb -I../afc -I../nr -I../adm -I../windnoise -I../chain \
   -I../dc -I../gain -I../softclip -I../fshift -I../coherence \
   chain_test.c ../chain/mha_chain.c ../gain/gain_port.c ../dc_simple/dc_simple_port.c \
   ../dc/dc_port.c ../iir/iir_port.c \
   ../afc/afc_port.c ../adm/adm_port.c ../stft/stft_port.c ../stft/stft_alloc.c \
   ../windnoise/wn_port.c ../nr/npest_port.c ../nr/nsc_port.c ../fftfb/fftfb_port.c \
   ../mband/mband_port.c ../softclip/softclip_port.c ../firdesign/firdesign_port.c \
   ../fshift/fshift_port.c ../coherence/coherence_port.c \
   -include ../stft/kiss_fft_alloc_cfg.h ../stft/kiss_fft.c ../stft/kiss_fftr.c \
   -lm -o chain_test
python3 gen_input.py chain_in16.wav wind
./chain_test chain_in16.wav || fail_chain=1

echo "== 5. compare"
fail=0
for name in gain delay dc_simple iir softclip sine fader lmatch resample gtfb; do
    echo "--- $name"
    python3 compare.py ref_$name.wav port_$name.wav || fail=1
done
echo "--- afc"
python3 compare.py ref_afc.wav port_afc.wav || fail=1
echo "--- nr"
python3 compare.py ref_nr.wav port_nr.wav || fail=1
echo "--- adm"
python3 compare.py ref_adm.wav port_adm.wav || fail=1
echo "--- wn"
python3 compare.py ref_wn.wav port_wn.wav || fail=1
echo "--- fshift"
python3 compare.py ref_fshift.wav port_fshift.wav || fail=1
echo "--- fshiftdn"
python3 compare.py ref_fshiftdn.wav port_fshiftdn.wav || fail=1
echo "--- coherence"
python3 compare.py ref_coherence.wav port_coh.wav || fail=1
echo "--- chain (integration)"
if ./chain_test chain_in16.wav | tail -1 | grep -q "ALL PASS"; then
    echo "chain integration: PASS"
else
    echo "chain integration: FAIL"; fail=1
fi
exit $fail
