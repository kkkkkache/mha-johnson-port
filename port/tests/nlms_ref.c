/* nlms_ref.c - 1:1 transcription of the ORIGINAL openMHA nlms_wave.cpp
 * algorithm (rt_nlms_t::process), framework stripped but semantics,
 * memory layout and operation order preserved verbatim.
 *
 * Used as the reference implementation to validate nlms_port.
 *
 * Differences vs original framework use (intentional, semantics-free):
 *  - u/d/e arrive as arrays (in openMHA they come from AC variables)
 *  - sUflt arrives as an array (in openMHA it is the stream input)
 *  - output written to out[] (in openMHA it is the returned fuflt buffer)
 */
#include <math.h>
#include <string.h>
#include <stdio.h>

#define NLIMIT(x) ((x) > 1.0e20f ? 1.0e20f : ((x) < -1.0e20f ? -1.0e20f : (x)))

/* state, exactly the members of rt_nlms_t */
typedef struct {
    unsigned ntaps, frames, channels;
    float F[1024], U[1024], Uflt[1024], Pu[1024];
    float fu[1024], fuflt[1024], fu_previous[1024], y_previous[1024];
    float P_Sum[8];
    int n_no_update_, no_iter;
} nlms_ref_t;

static nlms_ref_t R;

void nlms_ref_init(unsigned channels, unsigned ntaps, unsigned frames)
{
    memset(&R, 0, sizeof(R));
    R.channels = channels; R.ntaps = ntaps; R.frames = frames;
    R.no_iter = 0;
    /* MHASignal::waveform_t ctor memset()s to zero ✓ */
}

/* verbatim rt_nlms_t::process. sUD = plugin stream input (sUflt).
 * u/d/e = AC variables name_u/name_d/name_e (e==NULL mirrors empty name_e).
 * rho/c/norm/estim/lambda from parser. out receives fuflt. */
void nlms_ref_process(const float *u_var, const float *d_var, const float *e_var,
                      const float *sUD, float *out, unsigned frames,
                      float rho, float c, unsigned norm_type,
                      unsigned estim_type, float lambda_smooth, int n_no_update)
{
    float *F = R.F, *U = R.U, *Uflt = R.Uflt, *Pu = R.Pu;
    float *fu = R.fu, *fuflt = R.fuflt, *fu_previous = R.fu_previous;
    float *y_previous = R.y_previous, *P_Sum = R.P_Sum;
    unsigned ntaps = R.ntaps, channels = R.channels;
    int *no_iter = &R.no_iter;

    R.frames = frames;
    (void)n_no_update;

    if (*no_iter < n_no_update)
        (*no_iter)++;

    float s_E[1024]; /* AC var name_e, e_var copied in (or unused) */
    if (e_var) memcpy(s_E, e_var, sizeof(float) * frames * channels);

    unsigned ch, kf, kh, idx, fidx;
    float err, u_input, d_desired;
    for (ch = 0; ch < channels; ch++)
        for (kf = 0; kf < frames; kf++) {
            idx = ch + channels * kf;
            u_input = u_var[idx];
            d_desired = d_var[idx];

            fu[idx] = 0;
            fuflt[idx] = 0;
            if (!e_var)
                err = rho * (y_previous[ch] - fu_previous[ch]);
            else
                err = rho * s_E[idx];

            switch (estim_type) {

            case 0: /* ESTIM_PREV */
                switch (norm_type) {
                case 1: /* NORM_DEFAULT */
                    err /= (Pu[ch] + c);
                    break;
                case 2: /* NORM_SUM */
                    P_Sum[ch] = lambda_smooth * P_Sum[ch]
                              + (1 - lambda_smooth) * (err * err + U[ch + channels * kf] * U[ch + channels * kf]);
                    err /= (P_Sum[ch] * ntaps + c);
                    break;
                }
                y_previous[ch] = d_desired;
                Pu[ch] = 0;
                for (kh = ntaps - 1; kh > 0; kh--) {
                    fidx = ch + channels * kh;
                    if (*no_iter >= n_no_update) {
                        F[fidx] += err * U[fidx];
                        F[fidx] = NLIMIT(F[fidx]);
                    }
                    U[fidx] = U[fidx - channels];
                    Uflt[fidx] = Uflt[fidx - channels];
                    Pu[ch] += U[fidx] * U[fidx];
                    fu[idx] += F[fidx] * U[fidx];
                    fuflt[idx] += F[fidx] * Uflt[fidx];
                }
                F[ch] += err * U[ch];
                U[ch] = u_input;
                Uflt[ch] = sUD[idx];
                break;

            case 1: /* ESTIM_CUR */
                fidx = ch + channels * (ntaps - 1);
                Pu[ch] -= U[fidx] * U[fidx];
                Pu[ch] += u_input * u_input;
                switch (norm_type) {
                case 1:
                    err /= (Pu[ch] + c);
                    break;
                case 2:
                    P_Sum[ch] = lambda_smooth * P_Sum[ch]
                              + (1 - lambda_smooth) * (err * err + U[ch + channels * kf] * U[ch + channels * kf]);
                    err /= (P_Sum[ch] * ntaps + c);
                    break;
                }
                for (kh = ntaps - 1; kh > 0; kh--) {
                    fidx = ch + channels * kh;
                    U[fidx] = U[fidx - channels];
                    Uflt[fidx] = Uflt[fidx - channels];
                    F[fidx] += err * U[fidx];
                    F[fidx] = NLIMIT(F[fidx]);
                    fu[idx] += F[fidx] * U[fidx];
                    fuflt[idx] += F[fidx] * Uflt[fidx];
                }
                U[ch] = u_input;
                Uflt[ch] = sUD[idx];
                if (*no_iter >= n_no_update)
                    F[ch] += err * U[ch];
                break;
            }

            fu[idx] += F[ch] * U[ch];
            fuflt[idx] += F[ch] * Uflt[ch];
            fu_previous[ch] = fu[idx];
            out[idx] = fuflt[idx];
#ifdef NLMS_DEBUG_TRACE
            if (ch == 0 && kf < 6)
                fprintf(stderr, "REF  kf=%u err=%+.6g Pu=%+.6g F0=%+.6g U0=%+.6g U1=%+.6g y_prev=%+.4g fu_prev=%+.4g fu=%+.4g\n",
                        kf, err, Pu[ch], F[ch], U[ch],
                        U[ch + channels], y_previous[ch], fu_previous[ch], fu[idx]);
#endif
        }
}
