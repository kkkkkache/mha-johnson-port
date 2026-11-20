/* validate4.c - levelmeter port validation.
 * Feeds a deterministic test signal through the meter and prints the final
 * RMS/peak levels (dB SPL); the raw input is written so compare_lm.py can
 * compute the expected values independently.
 *
 * usage: validate4 <datadir>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../common/mhaport.h"
#include "../levelmeter/levelmeter_port.h"

#define BLOCK 64

static unsigned lcg_state = 42;
static float frand(void)
{
    lcg_state = lcg_state * 1103515245u + 12345u;
    return ((float)(lcg_state >> 8) / 8388608.0f - 1.0f) * 0.3f;
}

int main(int argc, char **argv)
{
    char path[512];
    const char *dir;
    enum { CH = 2, BLOCKS = 40 };
    static float buf[(size_t)BLOCK * CH * BLOCKS];
    float rms[CH], peak[CH];
    levelmeter_t *m;
    void *mem;
    size_t ms;
    int b;
    FILE *f;

    if (argc < 2) { fprintf(stderr, "usage: validate4 <datadir>\n"); return 2; }
    dir = argv[1];

    for (size_t i = 0; i < sizeof(buf) / sizeof(buf[0]); i++)
        buf[i] = frand();

    snprintf(path, sizeof path, "%s/lm_input.bin", dir);
    f = fopen(path, "wb");
    fwrite(buf, sizeof(float), sizeof(buf) / sizeof(buf[0]), f);
    fclose(f);

    /* case A: ring (32) smaller than block (64) -> bulk-copy branch */
    ms = levelmeter_memsize(CH, 32);
    mem = malloc(ms);
    if (levelmeter_init_inplace(mem, ms, &m, CH, 32)) return 1;
    for (b = 0; b < BLOCKS; b++)
        levelmeter_process(m, buf + (size_t)b * BLOCK * CH, BLOCK);
    levelmeter_rms_db(m, rms);
    levelmeter_peak_db(m, peak);
    printf("A ring32  rms=%.6f %.6f  peak=%.6f %.6f\n",
           rms[0], rms[1], peak[0], peak[1]);
    free(mem);

    /* case B: ring (128) larger than block (64) -> incremental branch */
    ms = levelmeter_memsize(CH, 128);
    mem = malloc(ms);
    if (levelmeter_init_inplace(mem, ms, &m, CH, 128)) return 1;
    for (b = 0; b < BLOCKS; b++)
        levelmeter_process(m, buf + (size_t)b * BLOCK * CH, BLOCK);
    levelmeter_rms_db(m, rms);
    levelmeter_peak_db(m, peak);
    printf("B ring128 rms=%.6f %.6f  peak=%.6f %.6f\n",
           rms[0], rms[1], peak[0], peak[1]);
    free(mem);

    return 0;
}
