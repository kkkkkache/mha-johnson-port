#!/usr/bin/env python3
"""Compare port kernel output against the original openMHA plugin reference.
usage: compare.py <ref.wav> <port.wav> [tolerance_abs]
"""
import struct, sys

def wav_read(fn):
    with open(fn, "rb") as f:
        d = f.read()
    assert d[:4] == b"RIFF" and d[8:12] == b"WAVE", fn + ": not a WAV"
    pos = 12
    fmt = ch = bits = None
    data = b""
    # chunk walk: handles extra chunks (PEAK/fact/LIST) written by libsndfile
    while pos + 8 <= len(d):
        cid = d[pos:pos+4]
        sz = int.from_bytes(d[pos+4:pos+8], "little")
        body = d[pos+8:pos+8+sz]
        if cid == b"fmt ":
            fmt = int.from_bytes(body[0:2], "little")
            ch = int.from_bytes(body[2:4], "little")
            bits = int.from_bytes(body[14:16], "little")
        elif cid == b"data":
            data = body
        pos += 8 + sz + (sz & 1)
    assert fmt == 3 and bits == 32, fn + ": expected float32 WAV"
    vals = struct.unpack("<%df" % (len(data) // 4), data)
    return ch, list(vals)

ref_ch, ref = wav_read(sys.argv[1])
port_ch, port = wav_read(sys.argv[2])
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-4
assert ref_ch == port_ch, "channel count mismatch"
assert len(ref) == len(port), f"length mismatch: {len(ref)} vs {len(port)}"
maxd = max(abs(a - b) for a, b in zip(ref, port))
maxref = max(abs(v) for v in ref)
print(f"channels={ref_ch} samples={len(ref)//ref_ch} "
      f"max|ref|={maxref:.6g} max|diff|={maxd:.6g} tol={tol:g}")
if maxd <= tol:
    print("PASS")
    sys.exit(0)
# locate worst offender for debugging
worst = max(range(len(ref)), key=lambda i: abs(ref[i] - port[i]))
print(f"FAIL at sample {worst // ref_ch} ch {worst % ref_ch}: "
      f"ref={ref[worst]!r} port={port[worst]!r}")
sys.exit(1)
