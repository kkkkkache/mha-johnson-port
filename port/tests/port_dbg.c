/* port_dbg.c - run afc_port.c (identity forward path) with the same per-block
 * debug dump as afc_ref.c, for numerical diffing. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../afc/afc_port.c"  /* include for struct access */

int main(int argc, char **argv)
{
    const unsigned FR = 64, C = 1;
    FILE *f = fopen(argv[1], "rb");
    fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
    char *raw = malloc(sz); fread(raw, 1, sz, f); fclose(f);
    unsigned datasz = *(unsigned *)(raw + 40);
    unsigned frames = datasz / 4 / C;
    float *mic = malloc((size_t)frames * C * 4);
    memcpy(mic, raw + 44, (size_t)frames * C * 4);

    size_t ms = afc_memsize(C, FR, 32, 16, 64, 127);
    afc_t *a;
    if (afc_init(malloc(ms), ms, &a, C, FR, 32, 0.01f, 1e-20f, 2,
                 16, 64, 127, 0)) { fprintf(stderr, "init fail\n"); return 1; }
    float *fwd = malloc(FR * C * 4), *out = malloc(FR * C * 4);
    float *errsave = malloc(FR * C * 4);
    FILE *dbg = fopen(argv[2], "w");
    float *outall = calloc((size_t)frames * C, 4);
    const double *B;
    for (unsigned blk = 0; blk + FR <= frames; blk += FR) {
        afc_forward(a, mic + (size_t)blk * C, fwd);
        afc_backward(a, fwd, out);
        memcpy(outall + (size_t)blk * C, out, FR * C * 4);
        for (unsigned kf = 0; kf < FR; kf++)
            fprintf(dbg, "%.17g%c", a->err[kf], kf == FR - 1 ? '\n' : '\t');
        /* power/estim not stored in port; dump the white_ls window instead */
        for (unsigned kf = 0; kf < FR; kf++) fprintf(dbg, "%.17g%c", a->white_ls[kf], kf == FR-1 ? '\n' : '\t');
        for (unsigned kf = 0; kf < FR; kf++) fprintf(dbg, "0%c", kf == FR - 1 ? '\n' : '\t');
        B = afc_taps(a);
        for (unsigned tap = 0; tap < 32; tap++)
            fprintf(dbg, "%.17g%c", B[tap], tap == 31 ? '\n' : '\t');
    }
    fclose(dbg);
    /* write output wav */
    FILE *o = fopen(argv[3], "wb");
    long dsz = (long)frames * C * 4;
    unsigned fsz = 16; unsigned short fmt = 3, ch = C, sb = 32;
    unsigned sr = 44100, br = sr * 4, ba = 4; long rsz = 36 + dsz;
    fwrite("RIFF", 1, 4, o); fwrite(&rsz, 4, 1, o); fwrite("WAVEfmt ", 1, 8, o);
    fwrite(&fsz, 4, 1, o);
    fwrite(&fmt, 2, 1, o); fwrite(&ch, 2, 1, o); fwrite(&sr, 4, 1, o);
    fwrite(&br, 4, 1, o); fwrite(&ba, 2, 1, o); fwrite(&sb, 2, 1, o);
    fwrite("data", 1, 4, o); fwrite(&dsz, 4, 1, o);
    fwrite(outall, 1, dsz, o); fclose(o);
    (void)errsave;
    return 0;
}
