// Corollary 4.4. Search a + b = c with 2^m <= a <= b and abc <= 2^h - 1.
// Each value must be a power of exponent >= m. The Python driver supplies
// dyadic bands for c and checks one final JSON record per band.
// With --progress the worker also reports counts while a band is in progress.
#include <gmpxx.h>

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

using Z = mpz_class;
using Word = unsigned long;  // GMP's native type for a base
using u32 = std::uint32_t;
using u64 = std::uint64_t;

// Every possible a has a residue in each of the two tables below. The
// two moduli are 2^23 - 1 and 2^23 - 3. Each bitset uses about 1 MiB.
constexpr u32 mod1 = 8'388'607;
constexpr u32 mod2 = 8'388'605;
constexpr Word tile_width = 32'768;  // in units of the base of an m-th power

Z power(Word base, unsigned exponent) {
    Z result;
    mpz_ui_pow_ui(result.get_mpz_t(), base, exponent);
    return result;
}

Z floor_root(const Z& value, unsigned exponent) {
    Z result;
    mpz_root(result.get_mpz_t(), value.get_mpz_t(), exponent);
    return result;
}

Word as_base(const Z& value) {
    if (!value.fits_ulong_p()) {
        throw std::range_error("base exceeds unsigned long");
    }
    return value.get_ui();
}

unsigned bit_length(const Z& n) {
    return mpz_sizeinbase(n.get_mpz_t(), 2);
}

u32 residue(const Z& n, u32 modulus) {
    return mpz_fdiv_ui(n.get_mpz_t(), modulus);
}

u32 subtract_mod(u32 c, u32 b, u32 modulus) {
    return c >= b ? c - b : c + (modulus - b);
}

// One bit per possible residue of a. A missing bit rules out c - b.
struct ResidueSet {
    std::vector<u64> words;

    explicit ResidueSet(u32 modulus) : words((modulus + 63) / 64) {}

    void insert(u32 i) { words[i / 64] |= u64{1} << (i % 64); }
    bool contains(u32 i) const { return (words[i / 64] >> (i % 64)) & 1; }
};

struct Power {
    Z value;
    Word base;
    unsigned exponent;
    u32 r1, r2;
};

// Merge the increasing sequences x^d in [low, high]. A value may occur in
// several sequences. Keep the largest exponent for a canonical witness.
std::vector<Power> distinct_powers(const Z& low, const Z& high, unsigned m) {
    struct Stream {
        Word base, last;
        unsigned exponent;
        Z value;
    };
    std::vector<Stream> streams;
    std::size_t capacity = 0;
    for (unsigned d = m; d < bit_length(high); ++d) {
        const Word first = std::max<Word>(2, as_base(floor_root(low - 1, d)) + 1);
        const Word last = as_base(floor_root(high, d));
        if (first <= last) {
            streams.push_back({first, last, d, power(first, d)});
            capacity += last - first + 1;
        }
    }

    auto later = [&](unsigned i, unsigned j) { return streams[i].value > streams[j].value; };
    std::priority_queue<unsigned, std::vector<unsigned>, decltype(later)> queue(later);
    for (unsigned i = 0; i < streams.size(); ++i) {
        queue.push(i);
    }

    std::vector<Power> result;
    result.reserve(capacity);
    while (!queue.empty()) {
        const unsigned i = queue.top();
        queue.pop();
        auto& s = streams[i];
        if (result.empty() || result.back().value != s.value) {
            result.push_back({s.value, s.base, s.exponent,
                              residue(s.value, mod1), residue(s.value, mod2)});
        } else if (result.back().exponent < s.exponent) {
            result.back().base = s.base;
            result.back().exponent = s.exponent;
        }
        if (s.base < s.last) {
            mpz_ui_pow_ui(s.value.get_mpz_t(), ++s.base, s.exponent);
            queue.push(i);
        }
    }
    return result;
}

// Keep the residue tests in a compact array. Only survivors need the GMP value.
struct Entry {
    u32 index, r1, r2;
};
using Entries = std::vector<Entry>;

struct ParityIndex {
    u32 modulus;
    Entries odd, even;
    std::vector<Entries> odd_classes;
    // even_before[i] counts the even values with index strictly below i.
    // Thus i - even_before[i] counts the odd ones.
    std::vector<u32> even_before;

    // For odd b, dropping the final 1 bit numbers the odd residues modulo 2^m.
    u32 odd_class(const Z& value) const {
        return (value.get_ui() & (modulus - 1)) / 2;
    }

    ParityIndex(const std::vector<Power>& powers, unsigned m)
        : modulus(u32{1} << m), odd_classes(modulus / 2), even_before(powers.size() + 1) {
        for (u32 i = 0; i < powers.size(); ++i) {
            const Power& b = powers[i];
            const Entry entry{i, b.r1, b.r2};
            if (mpz_odd_p(b.value.get_mpz_t())) {
                odd.push_back(entry);
                odd_classes[odd_class(b.value)].push_back(entry);
            } else {
                even.push_back(entry);
            }
            even_before[i + 1] = even.size();
        }
    }
};

// The admissible b values form a window [lo, hi) in the sorted array.
// For b >= c/2, bc(c-b) decreases with b and increases with c at fixed b.
// Both endpoints therefore move only to the right as c increases.
struct SummandWindow {
    u32 lo = 0, hi = 0;
    Z half, cut, difference, product;  // reuse GMP storage across c values

    void advance(const std::vector<Power>& powers, const Z& c, const Z& minimum, const Z& limit) {
        // First impose ceil(c/2) <= b <= c - minimum.
        half = (c + 1) / 2;
        cut = c - minimum;
        while (hi < powers.size() && powers[hi].value <= cut) {
            ++hi;
        }
        while (lo < hi && powers[lo].value < half) {
            ++lo;
        }
        // Discard the initial segment with bc(c-b) > limit. A discarded
        // b still violates the bound for every larger c.
        while (lo < hi) {
            difference = c - powers[lo].value;
            product = powers[lo].value * difference;
            product *= c;
            if (product <= limit) break;
            ++lo;
        }
    }
};

struct BandResult {
    u64 c_values = 0, pairs = 0, parity = 0, residue1 = 0, residue2 = 0;
    u64 exact = 0, primitive = 0;
    std::vector<std::string> witnesses;

    void write(unsigned band, const Z& low, const Z& high) const {
        std::cout << "{\"band\":" << band << ",\"first\":" << low << ",\"last\":" << high
                  << ",\"c_values\":" << c_values << ",\"pairs\":" << pairs
                  << ",\"parity\":" << parity << ",\"residue1\":" << residue1
                  << ",\"residue2\":" << residue2 << ",\"exact\":" << exact
                  << ",\"primitive\":" << primitive << ",\"witnesses\":[";
        for (std::size_t i = 0; i < witnesses.size(); ++i) {
            std::cout << (i ? "," : "") << witnesses[i];
        }
        std::cout << "]}\n" << std::flush;
    }
};

// Send cumulative counts after whole c values, including those with no b.
// Reporting is optional and never changes which pairs are checked.
struct Progress {
    unsigned band;  // zero disables reporting
    u64 last_c = 0, last_pairs = 0;

    void update(const BandResult& result) {
        if (!band) return;
        if (result.c_values - last_c < 500'000 && result.pairs - last_pairs < 50'000'000) {
            return;
        }
        last_c = result.c_values;
        last_pairs = result.pairs;
        std::cout << "{\"band\":" << band << ",\"progress\":true,\"c_values\":" << last_c
                  << ",\"pairs\":" << last_pairs << "}\n" << std::flush;
    }
};

struct Search {
    unsigned m;
    Z limit, minimum, max_c;
    ResidueSet first{mod1}, second{mod2};

    // abc >= 2^m c^2 / 2 since b >= c/2. Also abc >= 2a^3 since b >= a.
    Search(unsigned min_exponent, unsigned height_bits)
        : m(min_exponent), limit((Z(1) << height_bits) - 1),
          minimum(Z(1) << m), max_c(floor_root(limit / (minimum / 2), 2)) {
        // Leave room for the last tile endpoint even on a 32-bit unsigned long.
        if (floor_root(max_c, m) > (Z(1) << 30)) {
            throw std::range_error("base too large");
        }
        u64 representations = 0;
        for (unsigned d = m; d < bit_length(max_c); ++d) {
            representations += as_base(floor_root(max_c, d)) - 1;
        }
        // The square of this count bounds the number of pairs in any band.
        if (representations > UINT32_MAX) {
            throw std::range_error("too many powers");
        }

        // Since b >= a and c >= 2a, every possible a satisfies 2a^3 <= limit.
        // Mark its two residues. A missing residue rules out a candidate.
        const Z max_a = floor_root(limit / 2, 3);
        for (unsigned d = m; d < bit_length(max_a); ++d) {
            const Word last = as_base(floor_root(max_a, d));
            for (Word x = 2; x <= last; ++x) {
                const Z a = power(x, d);
                first.insert(residue(a, mod1));
                second.insert(residue(a, mod2));
            }
        }
    }

    // The least integer b >= c/2 satisfying the product bound, allowing b = c.
    Z lower_b(const Z& c) const {
        Z left = (c + 1) / 2, right = c;
        if (left * c * (c - left) <= limit) return left;
        while (left < right) {
            const Z mid = (left + right) / 2;
            if (mid * c * (c - mid) <= limit) {
                right = mid;
            } else {
                left = mid + 1;
            }
        }
        return left;
    }

    void check_difference(const Power& b, const Power& c, BandResult& result) const {
        const Z a = c.value - b.value;
        if (!mpz_perfect_power_p(a.get_mpz_t())) return;

        // GMP accepts exponents below m as well. Check the allowed exponents in descending order.
        Z x, gcd;
        for (unsigned r = bit_length(a) - 1; r >= m; --r) {
            if (!mpz_root(x.get_mpz_t(), a.get_mpz_t(), r)) continue;
            ++result.exact;
            mpz_gcd(gcd.get_mpz_t(), b.value.get_mpz_t(), c.value.get_mpz_t());
            if (gcd == 1) ++result.primitive;
            result.witnesses.push_back(
                "[" + x.get_str() + "," + std::to_string(r) + "," +
                std::to_string(b.base) + "," + std::to_string(b.exponent) + "," +
                std::to_string(c.base) + "," + std::to_string(c.exponent) + "]");
            return;
        }
    }

    // Test the powers b at indices lo <= i < hi for this c.
    void check_pairs(const Power& c, const std::vector<Power>& powers,
                     const ParityIndex& index, u32 lo, u32 hi, BandResult& result) const {
        result.pairs += hi - lo;
        auto test_residues = [&](Entries::const_iterator begin, Entries::const_iterator end) {
            result.parity += end - begin;
            for (auto it = begin; it != end; ++it) {
                if (!first.contains(subtract_mod(c.r1, it->r1, mod1))) continue;
                ++result.residue1;
                if (!second.contains(subtract_mod(c.r2, it->r2, mod2))) continue;
                ++result.residue2;
                check_difference(powers[it->index], c, result);
            }
        };

        const u32 even_lo = index.even_before[lo], even_hi = index.even_before[hi];
        if (mpz_even_p(c.value.get_mpz_t())) {
            // Even b would give gcd(b,c) >= 2. Test all odd b in the window.
            test_residues(index.odd.begin() + (lo - even_lo), index.odd.begin() + (hi - even_hi));
            return;
        }

        // For odd c, every even b passes the parity test.
        test_residues(index.even.begin() + even_lo, index.even.begin() + even_hi);

        // If b is also odd, a = c-b is even. Its base must be even,
        // so 2^m divides a. Keep b congruent to c modulo 2^m.
        const Entries& group = index.odd_classes[index.odd_class(c.value)];
        auto before = [](const Entry& entry, u32 i) { return entry.index < i; };
        auto begin = std::lower_bound(group.begin(), group.end(), lo, before);
        auto end = std::lower_bound(begin, group.end(), hi, before);
        test_residues(begin, end);
    }

    // The tile [low, high] restricts c alone. Since lower_b is nondecreasing,
    // starting at lower_b(low) includes all possible b, even those in earlier bands.
    void search_tile(const Z& low, const Z& high, BandResult& result, Progress& progress) const {
        const Z start = std::max(minimum, lower_b(low));
        const auto powers = distinct_powers(start, high, m);
        if (powers.size() >= UINT32_MAX) {
            throw std::range_error("tile too large");
        }
        const ParityIndex index(powers, m);
        SummandWindow window;
        for (const Power& c : powers) {
            if (c.value < low) continue;
            window.advance(powers, c.value, minimum, limit);
            if (window.lo < window.hi) {
                check_pairs(c, powers, index, window.lo, window.hi, result);
            }
            ++result.c_values;
            progress.update(result);
        }
    }

    void band(unsigned j, bool report) const {
        Z low = Z(1) << j, high = 2 * low - 1;
        if (low < 2 * minimum) low = 2 * minimum;
        high = std::min(high, max_c);
        if (low > high) throw std::range_error("empty band");

        BandResult result;
        Progress progress{report ? j : 0};
        for (Z start = low; start <= high;) {
            Z stop = power(as_base(floor_root(start, m)) + tile_width, m) - 1;
            stop = std::min(stop, high);
            search_tile(start, stop, result, progress);
            start = stop + 1;
        }
        result.write(j, low, high);
    }
};

int main(int argc, char** argv) {
    try {
        const bool report = argc == 4 && std::string(argv[3]) == "--progress";
        if (argc != 3 && !report) {
            throw std::invalid_argument("usage: search MIN_EXP HEIGHT_BITS [--progress] < bands");
        }
        const auto m = std::stoul(argv[1]);
        const auto h = std::stoul(argv[2]);
        if (m < 2 || m > 9 || h < 10 || h > 527) {
            throw std::range_error("unsupported parameters");
        }
        Search search(m, h);
        unsigned j;
        while (std::cin >> j) {
            if (j > h) throw std::range_error("invalid dyadic exponent");
            search.band(j, report);
        }
        if (!std::cin.eof()) throw std::runtime_error("invalid band input");
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
