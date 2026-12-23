// Coarse necessary test for n |<Bn-f(An)>| <= 64.
// All arithmetic is integer. Operations on uint64_t wrap modulo 2^64.
// The table, slopes and inclusive upper bound are supplied by target.py.
#include <cstdint>
#include <cstdio>
#include <cinttypes>
#include <algorithm>
#include <iostream>
using U = std::uint64_t;
using I = std::int64_t;

int main() {
    U max_n, step_a, step_b;
    constexpr int bits = 14;
    constexpr int frac = 20;
    constexpr int cells = 1 << bits;
    constexpr I scale = I(1) << 40;
    I phase[cells+1];
    if (!(std::cin >> max_n >> step_a >> step_b)) return 1;
    if (max_n > 20'000'000'000ULL) return 2;
    for (int i=0; i<=cells; ++i) {
        if (!(std::cin >> phase[i]) || phase[i] < -scale/8 || phase[i] > scale/8) return 3;
    }
    // For each dyadic block use a conservative threshold determined by
    // its first index. A slack of scale * 8e-9 covers all fixed point errors.
    for (U start=1; start<=max_n; start*=2) {
        U stop = std::min(max_n+1, 2*start);
        I threshold = 64*scale/I(start) + 8800;
        U a = start*step_a;
        U b = start*step_b;
        for (U n=start; n<stop; ++n, a+=step_a, b+=step_b) {
            U i = a >> (64-bits);
            I w = I((a >> (64-bits-frac)) & ((1<<frac)-1));
            I correction = phase[i] + (phase[i+1]-phase[i])*w/(1<<frac);
            // Truncation of a negative integer division is toward zero.
            I residue = I(b >> 24) - scale/2 - correction;
            // |residue| <= 5 scale / 8. For n>=256 and unwrapped
            // residue in [-.625,.625], <residue> near zero implies the
            // residue itself is near zero. Keep every smaller n.
            if ((residue <= threshold && residue >= -threshold) || n<256)
                std::printf("%" PRIu64 "\n", n);
        }
    }
}
