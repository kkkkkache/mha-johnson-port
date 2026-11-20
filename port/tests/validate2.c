/* validate2.c - generates deterministic test inputs, runs the ported
 * nlms/fshift kernels, writes inputs+outputs as raw float32 files for
 * python-side comparison against the original openMHA C++ semantics.
 *
 * usage: validate2 <workdir>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../common/mhaport.h"
#include "../nlms/nlms_port.h"
#include "../fshift/fshift_port.h"

static unsigned lcg_state = 42;
static float frand(void)
{
    lcg_state = lcg_state * 1103515245u + 12345u;
    return ((float)(lcg_state >> 8) / 8388608.0f - 1.0f) * 0.3f;
}

static void wf(FILE *f, const float *v, size_t n)
{
    fwrite(v, sizeof(float), n, f);
}

int main(int argc, char **argv)
{
    char path[512];
    if (argc < 2) { fprintf(stderr, "usage: validate2 <workdir>\n"); return 2; }
    const char *dir = argv[1];

    /* ================= NLMS ================= */
    {
        const unsigned CH = 2, NTAPS = 8, BLOCK = 16, BLOCKS = 20;
        const size_t N = (size_t)BLOCK * CH * BLOCKS;
        float u[N], d[N], uflt[N], e[N];
        for (size_t i = 0; i < N; i++) { u[i] = frand(); d[i] = frand(); uflt[i] = frand(); e[i] = frand(); }

        FILE *f;
        snprintf(path, sizeof path, "%s/nlms_u.bin", dir);   f = fopen(path, "wb"); wf(f,u,N); fclose(f);
        snprintf(path, sizeof path, "%s/nlms_d.bin", dir);   f = fopen(path, "wb"); wf(f,d,N); fclose(f);
        snprintf(path, sizeof path, "%s/nlms_uflt.bin", dir);f = fopen(path, "wb"); wf(f,uflt,N); fclose(f);
        snprintf(path, sizeof path, "%s/nlms_e.bin", dir);   f = fopen(path, "wb"); wf(f,e,N); fclose(f);

        nlms_t *s;
        if (nlms_init_inplace(malloc(nlms_memsize(CH, NTAPS, BLOCK)),
                              nlms_memsize(CH, NTAPS, BLOCK), &s, CH, NTAPS, BLOCK))
            return 1;
        /* defaults: rho 0.01 c 1e-5 norm=default(1) estim=prev(0) — like
         * openMHA parser defaults */
        float out[N];
        for (int b = 0; b < BLOCKS; b++)
            nlms_process(s, u + b*BLOCK*CH, d + b*BLOCK*CH, NULL,
                         uflt + b*BLOCK*CH, out + b*BLOCK*CH, BLOCK);
        snprintf(path, sizeof path, "%s/nlms_out_prev_def.bin", dir);
        f = fopen(path, "wb"); wf(f,out,N); fclose(f);

        /* re-init, then: norm=sum(2) estim=cur(1), external error e */
        if (nlms_init_inplace(malloc(nlms_memsize(CH, NTAPS, BLOCK)),
                              nlms_memsize(CH, NTAPS, BLOCK), &s, CH, NTAPS, BLOCK))
            return 1;
        {
            nlms_params_t p = { .rho=0.1f, .c=1e-5f, .lambda_smooth=0.9f,
                .ntaps=NTAPS, .norm_type=NLMS_NORM_SUM, .estim_type=NLMS_ESTIM_CUR,
                .n_no_update=0 };
            nlms_set_params(s, &p);
        }
        for (int b = 0; b < BLOCKS; b++)
            nlms_process(s, u + b*BLOCK*CH, d + b*BLOCK*CH, e + b*BLOCK*CH,
                         uflt + b*BLOCK*CH, out + b*BLOCK*CH, BLOCK);
        snprintf(path, sizeof path, "%s/nlms_out_cur_sum.bin", dir);
        f = fopen(path, "wb"); wf(f,out,N); fclose(f);
    }

    /* ================= FSHIFT ================= */
    {
        const unsigned CH = 2, FFTLEN = 64, BLOCKS = 5;
        const size_t N = (size_t)CH * FFTLEN;
        float re[N], im[N];

        fshift_t *s;
        void *mem = malloc(fshift_memsize());

        /* df = +250 Hz (dfb=1), 5 blocks for phase-accumulator continuity */
        if (fshift_init_inplace(mem, fshift_memsize(), &s,
                                2000.0f, 6000.0f, 250.0f, FFTLEN, 16, 16000.0f, CH))
            return 1;
        for (int b = 0; b < BLOCKS; b++) {
            lcg_state = 100 + b;
            for (size_t i = 0; i < N; i++) { re[i] = frand(); im[i] = frand(); }
            FILE *f;
            snprintf(path, sizeof path, "%s/fshift_in_re_%d.bin", dir, b);
            f = fopen(path, "wb"); wf(f,re,N); fclose(f);
            snprintf(path, sizeof path, "%s/fshift_in_im_%d.bin", dir, b);
            f = fopen(path, "wb"); wf(f,im,N); fclose(f);
            fshift_process_spec(s, re, im);
            snprintf(path, sizeof path, "%s/fshift_out_re_%d.bin", dir, b);
            f = fopen(path, "wb"); wf(f,re,N); fclose(f);
            snprintf(path, sizeof path, "%s/fshift_out_im_%d.bin", dir, b);
            f = fopen(path, "wb"); wf(f,im,N); fclose(f);
        }

        /* df = -250 Hz */
        fshift_set_params(s, 2000.0f, 6000.0f, -250.0f, 16);
        for (int b = 0; b < BLOCKS; b++) {
            lcg_state = 200 + b;
            for (size_t i = 0; i < N; i++) { re[i] = frand(); im[i] = frand(); }
            FILE *f;
            snprintf(path, sizeof path, "%s/fshiftn_in_re_%d.bin", dir, b);
            f = fopen(path, "wb"); wf(f,re,N); fclose(f);
            snprintf(path, sizeof path, "%s/fshiftn_in_im_%d.bin", dir, b);
            f = fopen(path, "wb"); wf(f,im,N); fclose(f);
            fshift_process_spec(s, re, im);
            snprintf(path, sizeof path, "%s/fshiftn_out_re_%d.bin", dir, b);
            f = fopen(path, "wb"); wf(f,re,N); fclose(f);
            snprintf(path, sizeof path, "%s/fshiftn_out_im_%d.bin", dir, b);
            f = fopen(path, "wb"); wf(f,im,N); fclose(f);
        }
    }
    printf("VALIDATE2_DONE\n");
    return 0;
}
