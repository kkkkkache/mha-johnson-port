#!/usr/bin/env python3
"""Replicates the ORIGINAL openMHA C++ semantics of nlms_wave/fshift
(line-by-line from source reading) and compares against the C kernel outputs
produced by validate2. usage: compare2.py <workdir>"""
import struct, math, sys, os

def rf(p):
    d = open(p, "rb").read()
    return list(struct.unpack("<%df" % (len(d)//4), d))

def cmp(a, b, tol=1e-5, name=""):
    assert len(a) == len(b), name + ": length mismatch"
    m = max(abs(x-y) for x, y in zip(a, b))
    ok = m <= tol
    print(f"{name}: max|diff|={m:.6g} tol={tol:g} -> {'PASS' if ok else 'FAIL'}")
    return ok

W = sys.argv[1]
ok = True

# ================= NLMS: original C++ semantics =================
CH, NTAPS, BLOCK, BLOCKS = 2, 8, 16, 20
N = BLOCK*CH*BLOCKS
u  = rf(os.path.join(W, "nlms_u.bin"))
d  = rf(os.path.join(W, "nlms_d.bin"))
uf = rf(os.path.join(W, "nlms_uflt.bin"))
e  = rf(os.path.join(W, "nlms_e.bin"))

def sim(prev_or_cur, norm_sum, ext_e):
    N = BLOCK*CH*BLOCKS
    # mirrors rt_nlms_t::process with defaults rho=0.01 c=1e-5 (prev/def pass)
    # and the set params for cur/sum pass (rho=0.1, norm SUM, estim CUR, ext e)
    rho, c = (0.01, 1e-5) if prev_or_cur == 0 else (0.1, 1e-5)
    lam = 0.9
    F    = [0.0]*(NTAPS*CH + BLOCK*CH)   # slack, zeros (not touched by code)
    U    = [0.0]*(NTAPS*CH + BLOCK*CH)
    Uflt = [0.0]*(NTAPS*CH + BLOCK*CH)
    Pu   = [0.0]*(NTAPS*CH)
    P_Sum= [0.0]*CH
    fu   = [0.0]*N; fuflt=[0.0]*N
    fu_prev=[0.0]*CH; y_prev=[0.0]*CH
    no_iter = 0
    out = [0.0]*N
    for b in range(BLOCKS):
        off = b*BLOCK*CH
        for ch in range(CH):
            for kf in range(BLOCK):
                idx = ch + CH*kf
                u_input = u[idx]; d_des = d[idx]
                j = off + idx
                if not (0 <= j < N): print('BAD', b, ch, kf, off, idx, N)
                fu[j]=0.0; fuflt[j]=0.0
                if not ext_e:
                    err = rho*(y_prev[ch]-fu_prev[ch])
                else:
                    err = rho*e[j]
                if prev_or_cur == 0:
                    if norm_sum:
                        uread = U[ch+CH*kf]
                        P_Sum[ch] = lam*P_Sum[ch] + (1-lam)*(err*err + uread*uread)
                        err /= (P_Sum[ch]*NTAPS + c)
                    else:
                        err /= (Pu[ch]+c)
                    y_prev[ch] = d_des
                    Pu[ch] = 0.0
                    for kh in range(NTAPS-1, 0, -1):
                        fidx = ch+CH*kh
                        if no_iter >= 0:
                            F[fidx] += err*U[fidx]
                            F[fidx] = max(-1e20, min(1e20, F[fidx]))
                        U[fidx] = U[fidx-CH]
                        Uflt[fidx] = Uflt[fidx-CH]
                        Pu[ch] += U[fidx]*U[fidx]
                        fu[j] += F[fidx]*U[fidx]
                        fuflt[j] += F[fidx]*Uflt[fidx]
                    F[ch] += err*U[ch]
                    U[ch] = u_input
                    Uflt[ch] = uf[j]
                else:
                    fidx = ch+CH*(NTAPS-1)
                    Pu[ch] -= U[fidx]*U[fidx]
                    Pu[ch] += u_input*u_input
                    if norm_sum:
                        uread = U[ch+CH*kf]
                        P_Sum[ch] = lam*P_Sum[ch] + (1-lam)*(err*err + uread*uread)
                        err /= (P_Sum[ch]*NTAPS + c)
                    else:
                        err /= (Pu[ch]+c)
                    for kh in range(NTAPS-1, 0, -1):
                        fidx = ch+CH*kh
                        U[fidx] = U[fidx-CH]
                        Uflt[fidx] = Uflt[fidx-CH]
                        if no_iter >= 0:
                            F[fidx] += err*U[fidx]
                            F[fidx] = max(-1e20, min(1e20, F[fidx]))
                        fu[j] += F[fidx]*U[fidx]
                        fuflt[j] += F[fidx]*Uflt[fidx]
                    U[ch] = u_input
                    Uflt[ch] = uf[j]
                    if no_iter >= 0:
                        F[ch] += err*U[ch]
                fu[j] += F[ch]*U[ch]
                fuflt[j] += F[ch]*Uflt[ch]
                fu_prev[ch] = fu[j]
                out[j] = fuflt[j]
    return out

# pass1: prev/default (no external error) — note: no_iter>=0 always, and
# n_no_update=0 -> taps always updated
ok &= cmp(sim(0, False, False), rf(os.path.join(W,"nlms_out_prev_def.bin")), 1e-5, "nlms prev/def")
# pass2: cur/sum with external error
ok &= cmp(sim(1, True, True), rf(os.path.join(W,"nlms_out_cur_sum.bin")), 1e-5, "nlms cur/sum")

# ================= FSHIFT: original C++ semantics =================
CH, FFTLEN, BLOCKS, FRAG = 2, 64, 5, 16
def sim_fshift(df, prefix):
    srate = 16000.0
    kmin = int(math.floor(2000*FFTLEN/srate + 0.5))
    kmax = int(math.floor(6000*FFTLEN/srate + 0.5))
    dfb  = int(math.floor(df*FFTLEN/srate + 0.5))
    w = 2*math.pi*FRAG*df/srate
    dpr, dpi = math.cos(w), math.sin(w)
    tpr, tpi = 1.0, 0.0
    res = []
    for b in range(BLOCKS):
        re = rf(os.path.join(W, f"{prefix}_in_re_{b}.bin"))
        im = rf(os.path.join(W, f"{prefix}_in_im_{b}.bin"))
        if dfb != 0:
            for ch in range(CH):
                base = ch*FFTLEN
                rng = range(kmin, kmax+1) if dfb < 0 else range(kmax, kmin-1, -1)
                for fr in rng:
                    idx = fr + dfb
                    if 0 <= idx < FFTLEN:
                        fre, fim = re[base+fr], im[base+fr]
                        re[base+idx] += fre*tpr - fim*tpi
                        im[base+idx] += fre*tpi + fim*tpr
                        re[base+fr] = 0.0
                        im[base+fr] = 0.0
        tpr, tpi = tpr*dpr - tpi*dpi, tpr*dpi + tpi*dpr
        mag = math.hypot(tpr, tpi)
        tpr, tpi = tpr/mag, tpi/mag
        res += re + im
    return res

for df, pfx in ((250.0, "fshift"), (-250.0, "fshiftn")):
    simout = sim_fshift(df, pfx)
    exp = []
    for b in range(BLOCKS):
        exp += rf(os.path.join(W, f"{pfx}_out_re_{b}.bin")) + rf(os.path.join(W, f"{pfx}_out_im_{b}.bin"))
    ok &= cmp(simout, exp, 1e-5, f"fshift df={df}")

print("ALL:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
