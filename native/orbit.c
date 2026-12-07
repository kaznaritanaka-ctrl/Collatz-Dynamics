/* C23 fixed-width checked integer kernels, no GMP. */
#include <stdint.h>
#include <stddef.h>
#include <string.h>

#define VALUE uint64_t
#define KERNEL orbit64
#include "orbit_kernel.h"
#undef VALUE
#undef KERNEL

#define VALUE unsigned _BitInt(576)
#define KERNEL orbit576
#include "orbit_kernel.h"
#undef VALUE
#undef KERNEL

#ifdef _WIN32
__declspec(dllexport)
#endif
int collatz_orbit(const uint64_t *input, size_t words, uint64_t k, uint64_t limit,
                  uint64_t *out, uint64_t *counts) {
    if (words == 1) return orbit64(input, words, k, limit, out, counts);
    /* Use all nine output limbs for the wide specialization. */
    if (words == 9) return orbit576(input, words, k, limit, out, counts);
    return -1;
}
