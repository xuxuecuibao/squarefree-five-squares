// Finite four-square certificate. Build with GNU C++17 or another compiler
// providing __builtin_clzll. OpenMP is optional and changes only runtime.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Integer = std::uint64_t;
using Bits = std::vector<Integer>;
static_assert(std::numeric_limits<Integer>::digits == 64);
static_assert(std::numeric_limits<unsigned long long>::digits == 64);
static_assert(std::numeric_limits<std::size_t>::max() >= (1ULL << 32));

constexpr Integer bound = 48000000000ULL;
constexpr Integer words = (bound / 8 + 64) / 64;
constexpr Integer stripe_words = 65536;
constexpr Integer block_odds = 1000000;

struct Interval {
    Integer low;
    Integer high;
};

struct FourthSquareResult {
    Integer last_root;
    Integer next_root;
    Interval interval;
};

constexpr std::array<Interval, 2> known_three{{
    {79131, 47999999995ULL},
    {8430, 47999999998ULL}
}};

constexpr std::array<FourthSquareResult, 2> known_four{{
    {1505481623, 1505481639, {79132, 2266474965190714124ULL}},
    {857404238, 857404266, {8434, 735142075340360642ULL}}
}};

void check(bool success, const char *message) {
    if (!success) throw std::runtime_error(message);
}

Integer integer_sqrt(Integer n) {
    Integer root = static_cast<Integer>(std::sqrt(static_cast<long double>(n)));
    while (root + 1 <= n / (root + 1)) ++root;
    while (root && root > n / root) --root;
    return root;
}

std::vector<Integer> primes_up_to(Integer limit) {
    std::vector<bool> composite(limit + 1);
    std::vector<Integer> primes;
    for (Integer i = 2; i <= limit; ++i) {
        if (composite[i]) continue;
        primes.push_back(i);
        for (Integer j = i*i; j <= limit; j += i) composite[j] = true;
    }
    return primes;
}

std::array<std::vector<Integer>, 2> squarefree_squares() {
    const Integer limit = integer_sqrt(bound);
    std::vector<bool> squarefree(limit + 1, true);
    for (Integer p : primes_up_to(integer_sqrt(limit))) {
        for (Integer j = p*p; j <= limit; j += p*p) squarefree[j] = false;
    }

    std::array<std::vector<Integer>, 2> squares;
    for (Integer root = 1; root <= limit; ++root) {
        if (squarefree[root]) squares[root % 2 == 0].push_back(root*root);
    }
    return squares;
}

Bits two_odd_squares(const std::vector<Integer>& odd_squares) {
    // For a sum congruent to 2 mod 8, bit k means that 8k+2 is attained.
    Bits sums(words);
    #pragma omp parallel for schedule(dynamic)
    for (Integer first = 0; first < words; first += stripe_words) {
        // A stripe owns all bits in its words, so parallel updates are disjoint.
        const Integer low = 512 * first;
        const Integer high = std::min(bound, 512 * (first + stripe_words) - 1);
        for (auto a = odd_squares.begin(); a != odd_squares.end() && 2 * *a <= high; ++a) {
            auto b = a;
            if (2 * *a < low) b = std::lower_bound(a, odd_squares.end(), low - *a);
            for (; b != odd_squares.end() && *b <= high - *a; ++b) {
                const Integer k = (*a + *b) / 8;
                sums[k/64] |= Integer{1} << (k%64);
            }
        }
    }
    return sums;
}

void include_shift(Bits& sums, const Bits& pairs, Integer shift) {
    const Integer word_shift = shift / 64;
    const Integer bit_shift = shift % 64;
    #pragma omp parallel for schedule(static)
    for (Integer k = word_shift; k < words; ++k) {
        Integer value = pairs[k - word_shift] << bit_shift;
        if (bit_shift && k > word_shift) {
            value |= pairs[k - word_shift - 1] >> (64 - bit_shift);
        }
        sums[k] |= value;
    }
}

Interval complete_suffix(const Bits& sums, Integer residue) {
    const Integer top_bit = (bound - residue) / 8;
    Integer first_covered = 0;
    for (Integer k = 0; k <= top_bit/64; ++k) {
        Integer missing = ~sums[k];
        // The last word may contain bits above the bound.
        if (k == top_bit/64 && top_bit%64 != 63) {
            missing &= (Integer{1} << (1 + top_bit%64)) - 1;
        }
        if (missing) {
            const Integer highest_missing = 63 - __builtin_clzll(missing);
            first_covered = 64*k + highest_missing + 1;
        }
    }
    return {8*first_covered + residue, 8*top_bit + residue};
}

std::array<Interval, 2> verify_three_squares() {
    const auto squares = squarefree_squares();
    const Bits pairs = two_odd_squares(squares[0]);
    std::array<Interval, 2> intervals;
    for (unsigned type = 0; type < 2; ++type) {
        Bits sums(words);
        const Integer residue = type == 0 ? 3 : 6;
        for (Integer square : squares[type]) {
            // No carry mod 8: the pair residue is 2 and the new residue is 1 or 4.
            include_shift(sums, pairs, square/8);
            // An occasional scan saves unnecessary shifts once the target is met.
            if (square >= 20000 && square%23 == 1) {
                if (complete_suffix(sums, residue).low <= known_three[type].low) break;
            }
        }
        const Interval result = complete_suffix(sums, residue);
        check(result.low == known_three[type].low && result.high == known_three[type].high,
              "Unexpected three-square endpoints");
        intervals[type] = result;
        std::cout << "three " << type << " " << result.low << " " << result.high << std::endl;
    }
    return intervals;
}

void verify_four_squares(const std::array<Interval, 2>& intervals) {
    // Both fourth roots are generated from odd squarefree u: root=u or root=2u.
    std::array<bool, 2> done{false, false};
    Integer previous = 1;
    for (Integer low = 1; !done[0] || !done[1]; low += 2*block_odds) {
        const Integer high = low + 2*(block_odds-1);
        check(high <= 1510000001, "Fourth-square sieve exceeded its certified range");
        std::vector<bool> good(block_odds, true);
        for (Integer p : primes_up_to(integer_sqrt(high))) {
            if (p == 2) continue;
            const Integer square = p*p;
            Integer j = ((low + square-1)/square)*square;
            if (j%2 == 0) j += square;
            for (; j <= high; j += 2*square) good[(j-low)/2] = false;
        }
        for (Integer j = 0; j < block_odds; ++j) {
            if (!good[j]) continue;
            const Integer current = low + 2*j;
            for (unsigned type = 0; type < 2; ++type) {
                if (done[type]) continue;
                const Integer root_factor = type == 0 ? 1 : 2;
                const Integer scale = root_factor * root_factor;
                const Interval base = intervals[type];
                // All u <= 1.51e9, so 4*u^2 fits in 64 bits.
                const Integer gap = scale * (current-previous) * (current+previous);
                if (gap <= base.high - base.low + 8) continue;

                const Integer last_root = root_factor * previous;
                const Integer next_root = root_factor * current;
                check(last_root <= (std::numeric_limits<Integer>::max() - base.high) / last_root,
                      "Fourth-square endpoint exceeds 64 bits");
                const Interval result{base.low + scale, base.high + last_root * last_root};
                const auto expected = known_four[type];
                check(last_root == expected.last_root && next_root == expected.next_root &&
                      result.low == expected.interval.low && result.high == expected.interval.high,
                      "Unexpected fourth-square endpoint or final root gap");
                std::cout << "four " << type << " last-root " << last_root
                          << " next-root " << next_root << " from " << result.low
                          << " to " << result.high << std::endl;
                done[type] = true;
            }
            previous = current;
        }
    }
}

int main() {
    verify_four_squares(verify_three_squares());
}
