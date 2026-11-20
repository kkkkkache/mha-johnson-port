/* validate3.c - nlms: run reference (verbatim transcription) and ported
 * kernel on identical inputs, compare in-process.
 * usage: validate3  (prints PASS/FAIL) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../common/mhaport.h"
#include "../nlms/nlms_port.h"
#include "nlms_ref.h"

void nlms_ref_init(unsigned channels, unsigned ntaps, unsigned frames);
void nlms_ref_process(const float *u, const float *d, const float *e,
                      const float *sUD, float *out, unsigned frames,
                      float rho, float c, unsigned norm_type,
                      unsigned estim_type, float lambda_smooth, int n_no_update);

static unsigned lcg_state = 42;
static float frand(void)
{
    lcg_state = lcg_state * 1103515245u + 12345u;
    return ((float)(lcg_state >> 8) / 8388608.0f - 1.0f) * 0.3f;
}

static int run_case(const char *name, unsigned channels, unsigned ntaps,
                    unsigned block, unsigned blocks,
                    float rho, float cc, unsigned norm, unsigned estim,
                    float lambda, int n_no_update, int with_e, int uflt_null)
{
    unsigned frames_total = block * blocks * channels;
    static float u[20*16*2], d[20*16*2], uf[20*16*2], e[20*16*2];
    static float out_ref[20*16*2], out_port[20*16*2];
    lcg_state = 42;
    for (size_t i = 0; i < frames_total; i++) { u[i]=frand(); d[i]=frand(); uf[i]=frand(); e[i]=frand(); }

    /* reference (openMHA's sUD is always a real stream buffer; for the
     * port's NULL-uflt contract we feed zeros to the reference) */
    if (uflt_null) memset(uf, 0, sizeof(uf));
    nlms_ref_init(channels, ntaps, block);
    for (unsigned b = 0; b < blocks; b++)
        nlms_ref_process(u + b*block*channels, d + b*block*channels,
                         with_e ? e + b*block*channels : NULL,
                         uf + b*block*channels,
                         out_ref + b*block*channels, block,
                         rho, cc, norm, estim, lambda, n_no_update);

    /* port */
    nlms_t *s;
    size_t ms = nlms_memsize(channels, ntaps, block);
    void *mem = malloc(ms);
    if (nlms_init_inplace(mem, ms, &s, channels, ntaps, block)) { printf("init fail\n"); return 1; }
    {
        nlms_params_t p = { .rho=rho, .c=cc, .lambda_smooth=lambda,
            .ntaps=ntaps, .norm_type=norm, .estim_type=estim,
            .n_no_update=n_no_update };
        nlms_set_params(s, &p);
    }
    for (unsigned b = 0; b < blocks; b++)
        nlms_process(s, u + b*block*channels, d + b*block*channels,
                     with_e ? e + b*block*channels : NULL,
                     uflt_null ? NULL : uf + b*block*channels,
                     out_port + b*block*channels, block);
    free(mem);

    float maxd = 0; size_t wi = 0;
    for (size_t i = 0; i < frames_total; i++) {
        float dd = fabsf(out_ref[i] - out_port[i]);
        if (dd > maxd) { maxd = dd; wi = i; }
    }
    int pass = maxd <= 1e-5f;
    printf("%-28s max|diff|=%.6g -> %s\n",
           name, maxd, pass ? "PASS" : "FAIL");
    return pass ? 0 : 1;
}

int main(void)
{
    int fail = 0;
    setvbuf(stdout, NULL, _IONBF, 0);
    /* defaults: rho=0.01 c=1e-5 norm=default estim=prev lambda=0.9 */
    fail |= run_case("prev/default",       2, 8, 16, 20, 0.01f, 1e-5f, 1, 0, 0.9f, 0, 0, 0);
    /* external error signal */
    fail |= run_case("prev/default + e",   2, 8, 16, 20, 0.01f, 1e-5f, 1, 0, 0.9f, 0, 1, 0);
    /* norm=sum, estim=current, no uflt */
    fail |= run_case("cur/sum no-uflt",    2, 8, 16, 20, 0.1f,  1e-5f, 2, 1, 0.9f, 0, 1, 1);
    /* norm=none */
    fail |= run_case("prev/none",          2, 8, 16, 20, 0.05f, 1e-4f, 0, 0, 0.5f, 0, 0, 0);
    /* n_no_update = 5 */
    fail |= run_case("prev/default frozen",2, 8, 16, 20, 0.01f, 1e-5f, 1, 0, 0.9f, 5, 0, 0);
    /* longer filter */
    fail |= run_case("prev/default ntaps32",2, 32, 16, 20, 0.01f, 1e-5f, 1, 0, 0.9f, 0, 0, 0);
    /* mono */
    fail |= run_case("mono",               1, 8, 16, 20, 0.02f, 1e-5f, 1, 0, 0.9f, 0, 0, 0);
    printf(fail ? "VALIDATE3: FAIL\n" : "VALIDATE3: ALL PASS\n");
    return fail;
}
