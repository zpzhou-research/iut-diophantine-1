// Finite step in the proof of Lemma 2.8.
// Check f_1(n) < n/2 + 19n/(1000 log n) on consecutive integer blocks.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

namespace {
constexpr int first_n = 600'000;
constexpr int last_n = 10'000'000;

// Store every bound as its numerator over 2^40. Even the product
// 19 * last_n * scale^2 fits in a signed 128-bit integer.
using Wide = __int128_t;
constexpr std::int64_t scale = std::int64_t{1} << 40;

struct Bounds {
    Wide lower;
    Wide upper;
};

Wide ceil_div(Wide numerator, Wide denominator) {
    // All divisions here have a nonnegative numerator and a positive denominator.
    return (numerator + denominator - 1) / denominator;
}

Bounds reduced_log(int n, int d) {
    // For 1 <= n/d <= 2, set z = (n-d)/(n+d). Then 0 <= z <= 1/3
    // and log(n/d) = 2 * (z + z^3/3 + z^5/5 + ...).
    const Wide numerator = Wide(n - d) * scale;
    const Bounds z{numerator / (n + d), ceil_div(numerator, n + d)};
    const Bounds z_squared{z.lower * z.lower / scale, ceil_div(z.upper * z.upper, scale)};

    Bounds power = z;
    Bounds sum{0, 0};
    for (int k = 1; k <= 27; k += 2) {
        sum.lower += power.lower / k;
        sum.upper += ceil_div(power.upper, k);
        power.lower = power.lower * z_squared.lower / scale;
        power.upper = ceil_div(power.upper * z_squared.upper, scale);
    }
    // The scaled tail is at most 2 * scale * (1/3)^29 / (29 * (1 - 1/9)) < 1.
    return {2 * sum.lower, 2 * sum.upper + 1};
}

Bounds log_bounds(int n) {
    static const Bounds log_two = reduced_log(2, 1);
    int exponent = 0;
    while ((1 << (exponent + 1)) <= n) {
        ++exponent;
    }
    const Bounds remainder = reduced_log(n, 1 << exponent);
    return {exponent * log_two.lower + remainder.lower,
            exponent * log_two.upper + remainder.upper};
}

std::vector<int> primes_up_to(int limit) {
    std::vector<bool> prime(limit + 1, true);
    prime[0] = prime[1] = false;
    for (int p = 2; p <= limit / p; ++p) {
        if (prime[p]) {
            for (int multiple = p * p; multiple <= limit; multiple += p) {
                prime[multiple] = false;
            }
        }
    }
    std::vector<int> primes;
    for (int p = 2; p <= limit; ++p) {
        if (prime[p]) {
            primes.push_back(p);
        }
    }
    return primes;
}

// Both prime ranges in f_1 grow with x. Each prime enters each sum at most once.
struct PrimeSums {
    std::size_t count = 0;
    std::size_t small_count = 0;
    Wide harmonic_upper = 0;   // sum log(p)/(p-1)
    Wide theta_upper = 0;      // sum log(p)
    Wide weighted_lower = 0;   // sum (p-1) log(p)
    Wide small_log_lower = 0;  // sum log(p-1) for (p-1)^2 < x

    Wide f1_upper(int x, const std::vector<int>& primes) {
        while (count < primes.size() && primes[count] <= x) {
            const int p = primes[count++];
            const Bounds log_p = log_bounds(p);
            harmonic_upper += ceil_div(log_p.upper, p - 1);
            theta_upper += log_p.upper;
            weighted_lower += (p - 1) * log_p.lower;
        }

        // The strict cutoff p < sqrt(x) + 1 excludes equality at a square.
        while (small_count < primes.size()) {
            const Wide offset = primes[small_count] - 1;
            if (offset * offset >= x) {
                break;
            }
            small_log_lower += log_bounds(primes[small_count] - 1).lower;
            ++small_count;
        }

        // Round subtracted quantities down to obtain an upper bound.
        const Wide middle = theta_upper - weighted_lower / x;
        const Wide last = small_count * log_bounds(x).upper - small_log_lower;
        return harmonic_upper + middle + last;
    }
};

Wide rhs_lower(int n) {
    // Use the upper log bound in the denominator and round the quotient down.
    return Wide(n) * scale / 2 + Wide(19) * n * scale * scale / (1000 * log_bounds(n).upper);
}
}  // namespace

int main() {
    const auto primes = primes_up_to(last_n);
    PrimeSums sums;
    int blocks = 0;
    int worst_left = 0;
    int worst_right = 0;
    Wide minimum_gap = 0;

    for (int left = first_n; left <= last_n;) {
        const int width = std::max(1, left / 100'000);
        const int right = std::min(last_n, left + width - 1);

        // Both sides increase. In particular the middle terms in f_1 are
        // (1 - (p-1)/x) log(p). One comparison covers every n in [left, right].
        const Wide gap = rhs_lower(left) - sums.f1_upper(right, primes);
        if (gap <= 0) {
            std::cerr << "undecided at " << left << '\n';
            return 1;
        }
        if (blocks == 0 || gap < minimum_gap) {
            minimum_gap = gap;
            worst_left = left;
            worst_right = right;
        }
        ++blocks;
        left = right + 1;
    }

    if (minimum_gap > std::numeric_limits<std::int64_t>::max()) {
        std::cerr << "gap numerator exceeds the output range\n";
        return 1;
    }
    std::cout << "{\"first\":" << first_n << ",\"last\":" << last_n
              << ",\"integers\":" << last_n - first_n + 1
              << ",\"blocks\":" << blocks << ",\"primes\":" << sums.count
              << ",\"worst_block\":[" << worst_left << ',' << worst_right << ']'
              << ",\"gap_lower_numerator\":" << static_cast<std::int64_t>(minimum_gap)
              << ",\"gap_denominator\":" << scale << "}\n";
}
