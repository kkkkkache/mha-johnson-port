/* stft_alloc.c - see stft_alloc.h */
#include "stft_alloc.h"

static unsigned char *g_arena = 0;
static size_t g_left = 0;
static size_t g_used = 0;

void mhp_kiss_arena_reset(void *mem, size_t bytes)
{
    /* keep 8-byte alignment for any plan struct */
    unsigned char *p = (unsigned char *)mem;
    p += (8u - ((size_t)p & 7u)) & 7u;
    bytes -= (size_t)(p - (unsigned char *)mem);
    g_arena = p;
    g_left = bytes;
    g_used = 0;
}

void *mhp_kiss_alloc(size_t bytes)
{
    unsigned char *p;
    bytes = (bytes + 7u) & ~(size_t)7u;
    if (bytes > g_left)
        return 0;                 /* out of arena: kiss returns NULL and we
                                     detect it in stft_init */
    p = g_arena;
    g_arena += bytes;
    g_left -= bytes;
    g_used += bytes;
    return p;
}

void mhp_kiss_free(void *p)
{
    (void)p;                      /* bump allocator: plans live for the stream */
}

size_t mhp_kiss_arena_used(void)
{
    return g_used;
}
