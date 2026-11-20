#!/usr/bin/env python3
"""Independent check of the levelmeter port.

Recomputes the expected RMS/peak from the same input data, following the
original MHASignal::async_rmslevel_t semantics, and compares with the values
printed by validate4.

usage: compare_lm.py <datadir> <A_ring32_line> <B_ring128_line>
"""
import struct, sys, math, re

CH, BLOCK, BLOCKS = 2, 64, 40


def main():
    datadir = sys.argv[1]
    lines = sys.argv[2:]          # "A ring32  rms=.. ..  peak=.. .."
    data = open(datadir + "/lm_input.bin", "rb").read()
    x = list(struct.unpack("<%df" % (len(data) // 4), data))

    def block_frames(b):
        return [x[(b * BLOCK + k) * CH:(b * BLOCK + k + 1) * CH] for k in range(BLOCK)]

    def levels(frames, ch):
        vals = [fr[ch] for fr in frames]
        acc = 0.0
        for v in vals:                      # float accumulator, as original
            acc = struct.unpack("<f", struct.pack("<f", acc + v * v))[0]
        rms = math.sqrt(acc / float(len(vals)))
        rms = max(rms, 2e-15)
        peak = max([abs(v) for v in vals] + [0.0])
        peak = max(peak, 2e-15)
        return 20 * math.log10(rms * 5e4), 20 * math.log10(peak * 5e4)

    # case A: ring 32 < block 64 -> ring holds the FIRST 32 frames of last block
    a_frames = block_frames(BLOCKS - 1)[:32]
    # case B: ring 128 > block 64 -> ring holds the last 128 frames
    b_frames = []
    for b in (BLOCKS - 2, BLOCKS - 1):
        b_frames += block_frames(b)

    ok = True
    for line in lines:
        tag = line.split()[0]
        m = re.findall(r"[-+]?\d+\.\d+", line)
        got_rms = [float(m[0]), float(m[1])]
        got_peak = [float(m[2]), float(m[3])]
        frames = a_frames if tag == "A" else b_frames
        exp_rms = [levels(frames, ch)[0] for ch in range(CH)]
        exp_peak = [levels(frames, ch)[1] for ch in range(CH)]
        dr = max(abs(g - e) for g, e in zip(got_rms, exp_rms))
        dp = max(abs(g - e) for g, e in zip(got_peak, exp_peak))
        passed = dr < 1e-4 and dp < 1e-4
        ok &= passed
        print(f"levelmeter {tag}: rms exp={[round(v,4) for v in exp_rms]} "
              f"got={[round(v,4) for v in got_rms]} maxd={dr:.3g} | "
              f"peak exp={[round(v,4) for v in exp_peak]} "
              f"got={[round(v,4) for v in got_peak]} maxd={dp:.3g} -> "
              f"{'PASS' if passed else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
