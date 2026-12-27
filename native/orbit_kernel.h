/* Included once per width by orbit.c. Word 0 is least significant. */
static int KERNEL(const uint64_t *input, size_t words, uint64_t k, uint64_t limit,
                  uint64_t *out, uint64_t *counts) {
    VALUE n = 0;
    for (size_t i = words; i > 0; --i) {
        /* Two shifts keep each shift smaller than even the 64-bit type. */
        n = ((n << 32) << 32) | input[i - 1];
    }
    VALUE y = n, ht = n, hc = n, x = n, prefix = n, tail = n;
    uint64_t t = 0, c = 0, peak_t = 0, peak_c = 0, sigma = 0, odds = 0;
    const VALUE odd_limit = (((VALUE)-1) - 1) / 3;
    while (y != 1 && t < limit) {
        unsigned odd = (unsigned)(y & 1);
        if (c > UINT64_MAX - 2) return 1;
        if (odd) {
            if (y > odd_limit) return 1;
            VALUE mid = 3 * y + 1;
            if (mid > hc) { hc = mid; peak_c = c + 1; }
            y = mid >> 1;
        } else {
            y >>= 1;
        }
        ++t;
        c += 1 + odd;
        if (y > ht) { ht = y; peak_t = t; }
        if (y < n && !sigma) sigma = c;
        if (t <= k) {
            odds += odd;
            x = tail = y;
            prefix = ht;
        } else if (y > tail) {
            tail = y;
        }
    }
    VALUE values[] = {ht, hc, x, prefix, tail};
    for (size_t row = 0; row < 5; ++row) {
        for (size_t i = 0; i < words; ++i) {
            out[row * words + i] = (uint64_t)values[row];
            values[row] = (values[row] >> 32) >> 32;
        }
    }
    uint64_t stats[] = {peak_t, peak_c, t, c, sigma, odds, y == 1};
    memcpy(counts, stats, sizeof(stats));
    return 0;
}
