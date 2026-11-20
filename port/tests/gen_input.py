#!/usr/bin/env python3
"""Generate the port test input: stereo float32 WAV exercising all three
regions of the dc_simple gain rule (limiter / compression / expansion),
plus silence segments for release-tail observation."""
import struct, math, sys

SR = 44100
if len(sys.argv) > 3:
    SR = int(sys.argv[3])
def seg_sil(dur):        return [0.0] * int(dur * SR)
def seg_sin(dur, f, pk):
    return [pk * math.sin(2 * math.pi * f * k / SR) for k in range(int(dur * SR))]

# ch0: limiter / compression / near-expansion / deep expansion regions
ch0  = seg_sil(0.5)
ch0 += seg_sin(1.0, 1000, 0.30)     # ~83.5 dB SPL  -> limiter (>75)
ch0 += seg_sil(0.5)
ch0 += seg_sin(1.0,  500, 0.03)     # ~59.5 dB SPL  -> compression
ch0 += seg_sil(0.5)
ch0 += seg_sin(1.0, 2000, 0.003)    # ~39.5 dB SPL  -> compression (low)
ch0 += seg_sil(0.5)
ch0 += seg_sin(1.0, 1000, 0.00003)  # ~3.5 dB SPL   -> expansion (<30)
ch0 += seg_sil(0.5)
# ch1: same contour at half amplitude (different region positions)
ch1  = [0.5 * v for v in ch0]

assert len(ch0) == len(ch1)
n = len(ch0)
frames = [b for t in range(n) for b in (ch0[t], ch1[t])]
data = struct.pack("<%df" % len(frames), *frames)

# float32 WAV: fmt chunk audio_format=3
byte_rate = SR * 2 * 4
hdr = (b"RIFF" + struct.pack("<I", 36 + len(data)) + b"WAVE"
       + b"fmt " + struct.pack("<IHHIIHH", 16, 3, 2, SR, byte_rate, 8, 32)
       + b"data" + struct.pack("<I", len(data)))
out = sys.argv[1] if len(sys.argv) > 1 else "test_input.wav"
mode = sys.argv[2] if len(sys.argv) > 2 else ""
mono = mode == "mono"

if mode == "wind":
    # 2ch @16k: ch0 wind-like rumble (150 Hz + noise), ch1 clean 3 kHz bursts
    import random
    random.seed(11)
    WSR = 16000
    wn = WSR * 4
    wd = bytearray()
    for i in range(wn):
        tt = i / WSR
        v0 = (0.4 * math.sin(2 * math.pi * 150 * tt) + 0.3 * random.uniform(-1, 1)
              + 0.05 * math.sin(2 * math.pi * 600 * tt))
        burst = 1.0 if (i // 8000) % 2 == 0 else 0.0
        v1 = burst * 0.3 * math.sin(2 * math.pi * 3000 * tt)
        wd += struct.pack("<2f", max(-1, min(1, v0)), max(-1, min(1, v1)))
    whdr = (b"RIFF" + struct.pack("<I", 36 + len(wd)) + b"WAVE"
            + b"fmt " + struct.pack("<IHHIIHH", 16, 3, 2, WSR, WSR * 8, 8, 32)
            + b"data" + struct.pack("<I", len(wd)))
    with open(out, "wb") as f:
        f.write(whdr + bytes(wd))
    print("wrote %s: wind test %d frames, float32 stereo @16k" % (out, wn))
    sys.exit(0)
if mode == "binaural":
    # 2ch @16k binaural pair covering the coherence range: identical ears
    # (coh~1), independent noise (coh~0), partially correlated mix, silence
    import random
    random.seed(23)
    BSR = 16000
    bn = BSR * 6
    bd = bytearray()
    phase = 0.0
    for i in range(bn):
        tt = i / BSR
        seg = (i // BSR) % 6
        c = 0.3 * math.sin(2 * math.pi * 1000 * tt) + 0.05 * math.sin(2 * math.pi * 3000 * tt)
        n0 = random.uniform(-0.2, 0.2)
        n1 = random.uniform(-0.2, 0.2)
        if seg in (0, 1):          # identical ears -> coherence ~ 1
            v0, v1 = c, c
        elif seg in (2, 3):        # independent noise -> coherence ~ 0
            v0, v1 = n0 * 3.0, n1 * 3.0
        elif seg in (4, 5):        # partial: 0.6 correlated + 0.4 noise
            v0 = 0.6 * c + 0.4 * n0 * 3.0
            v1 = 0.6 * c + 0.4 * n1 * 3.0
        else:                      # silence
            v0 = v1 = 0.0
        bd += struct.pack("<2f", max(-1, min(1, v0)), max(-1, min(1, v1)))
    bhdr = (b"RIFF" + struct.pack("<I", 36 + len(bd)) + b"WAVE"
            + b"fmt " + struct.pack("<IHHIIHH", 16, 3, 2, BSR, BSR * 8, 8, 32)
            + b"data" + struct.pack("<I", len(bd)))
    with open(out, "wb") as f:
        f.write(bhdr + bytes(bd))
    print("wrote %s: binaural test %d frames, float32 stereo @16k" % (out, bn))
    sys.exit(0)
if mono:
    mono_data = struct.pack("<%df" % n, *ch0)
    hdr = (b"RIFF" + struct.pack("<I", 36 + len(mono_data)) + b"WAVE"
           + b"fmt " + struct.pack("<IHHIIHH", 16, 3, 1, SR, SR * 4, 4, 32)
           + b"data" + struct.pack("<I", len(mono_data)))
    with open(out, "wb") as f:
        f.write(hdr + mono_data)
    print("wrote %s: %.2f s, %d frames, float32 mono" % (out, n / SR, n))
else:
    with open(out, "wb") as f:
        f.write(hdr + data)
    print("wrote %s: %.2f s, %d frames, float32 stereo" % (out, n / SR, n))
