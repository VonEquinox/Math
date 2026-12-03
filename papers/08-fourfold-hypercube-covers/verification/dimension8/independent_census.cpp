// Independently regenerate the seven-label extension data and all dimension-eight trace orbits.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>

namespace {

constexpr int prime = 257;
using Bits = std::uint64_t;
using LongBits = __uint128_t;
using Normal = std::array<int, 9>;
using Layers = std::array<int, 4>;

std::array<int, prime> inverses() {
    std::array<int, prime> result{};
    result[1] = 1;
    for (int value = 2; value < prime; ++value) {
        result[value] = prime - (prime / value) * result[prime % value] % prime;
    }
    return result;
}

const auto inverse = inverses();

class Rank {
    int dimension;
    int found = 0;
    std::array<std::array<int, 8>, 8> pivots{};

public:
    explicit Rank(int dimension) : dimension(dimension) {}

    bool add(unsigned vertex) {
        std::array<int, 8> row{};
        for (int bit = 0; bit < dimension; ++bit) {
            row[bit] = (vertex >> bit) & 1U;
        }
        for (int column = 0; column < dimension; ++column) {
            int leading = row[column];
            if (leading == 0) {
                continue;
            }
            auto& pivot = pivots[column];
            if (pivot[column] == 0) {
                for (int j = column; j < dimension; ++j) {
                    pivot[j] = row[j] * inverse[leading] % prime;
                }
                return ++found == dimension;
            }
            for (int j = column + 1; j < dimension; ++j) {
                row[j] = (row[j] + prime * prime - leading * pivot[j]) % prime;
            }
        }
        return false;
    }
};

int pop(unsigned bits) {
    return __builtin_popcount(bits);
}

int factorial(int n) {
    int result = 1;
    for (int i = 2; i <= n; ++i) {
        result *= i;
    }
    return result;
}

class Census {
    Normal normal{};
    std::array<int, 256> prefix_sums{};
    int seven_orbits = 0;
    int absolute_orbits = 0;
    int eight_orbits = 0;
    int cuts = 0;
    std::int64_t labeled = 0;
    std::array<int, 2> caps{};
    std::array<int, 10> area_by_support{};
    std::ostream& rows;

    void record(int denominator, Normal coefficients, const Layers& layers) {
        std::sort(coefficients.begin(), coefficients.end());
        if (denominator == 1 && coefficients == Normal{0, 0, 0, 0, 0, 0, 0, 1, 1}) {
            ++cuts;
            return;
        }
        int permutations = factorial(9);
        int support = 0;
        for (int start = 0; start < 9;) {
            int stop = start + 1;
            while (stop < 9 && coefficients[stop] == coefficients[start]) {
                ++stop;
            }
            permutations /= factorial(stop - start);
            if (coefficients[start] % 2 != 0) {
                support += stop - start;
            }
            start = stop;
        }
        labeled += permutations;
        ++eight_orbits;
        const int mass = 75 * layers[0] + 15 * layers[1] + 7 * layers[2] + 3 * layers[3];
        caps[denominator % 2] = std::max(caps[denominator % 2], mass);
        area_by_support[support] = std::max(
            area_by_support[support], std::accumulate(layers.begin(), layers.end(), 0));
        rows << denominator;
        for (int item : coefficients) {
            rows << ' ' << item;
        }
        for (int count : layers) {
            rows << ' ' << count;
        }
        rows << '\n';
    }

    void zero_last(int total, int divisor) {
        std::array<LongBits, 33> hit{};
        std::array<int, 33> sizes{};
        for (int vertex = 1; vertex < 128; ++vertex) {
            int sum = prefix_sums[vertex];
            if (sum > 0 && sum <= 32) {
                hit[sum] |= LongBits{1} << vertex;
                ++sizes[sum];
            }
        }
        for (int last = normal[6]; last <= 14; ++last) {
            int sum = total + last;
            if (sum <= 0 || sum > 64 || sum % 2 != 0) {
                continue;
            }
            int denominator = sum / 2;
            if (sizes[denominator] < 7 || std::gcd(std::gcd(divisor, last), denominator) != 1) {
                continue;
            }
            Rank rank(7);
            bool spanning = false;
            for (LongBits remaining = hit[denominator]; remaining; remaining &= remaining - 1) {
                auto low = static_cast<Bits>(remaining);
                unsigned vertex = low ? __builtin_ctzll(low) :
                    64 + __builtin_ctzll(static_cast<Bits>(remaining >> 64));
                if (rank.add(vertex)) {
                    spanning = true;
                    break;
                }
            }
            if (!spanning) {
                continue;
            }
            ++seven_orbits;
            normal[7] = last;
            Layers layers{};
            for (unsigned vertex = 1; vertex < 256; ++vertex) {
                int sum = prefix_sums[vertex & 127] + (vertex & 128 ? last : 0);
                if (sum == denominator) {
                    int weight = pop(vertex);
                    ++layers[std::min(weight, 9 - weight) - 1];
                }
            }
            record(denominator, normal, layers);
        }
    }

    void zero_prefix(int depth, int lower, int total, int divisor) {
        if (depth == 7) {
            zero_last(total, divisor);
            return;
        }
        for (int value = lower; value <= 14; ++value) {
            normal[depth] = value;
            int length = 1 << depth;
            for (int subset = 0; subset < length; ++subset) {
                prefix_sums[length | subset] = prefix_sums[subset] + value;
            }
            zero_prefix(depth + 1, value, total + value, std::gcd(divisor, value));
        }
    }

    void signed_orbits(const std::vector<unsigned>& hits, int position, unsigned mask,
                       int denominator, Normal& weights) {
        if (position == 9) {
            if (denominator <= 0) {
                return;
            }
            Layers layers{};
            for (unsigned hit : hits) {
                int weight = pop(hit ^ mask);
                assert(weight > 0 && weight < 9);
                ++layers[std::min(weight, 9 - weight) - 1];
            }
            record(denominator, weights, layers);
            return;
        }
        const int value = normal[position];
        int end = position + 1;
        while (end < 9 && normal[end] == value) {
            ++end;
        }
        std::fill(weights.begin() + position, weights.begin() + end, value);
        signed_orbits(hits, end, mask, denominator, weights);
        for (int j = position; j < end; ++j) {
            weights[j] = -value;
            mask |= 1U << j;
            denominator -= value;
            signed_orbits(hits, end, mask, denominator, weights);
        }
    }

    void positive_last(int total, int divisor) {
        std::array<Bits, 193> masks{};
        for (int subset = 0; subset < 64; ++subset) {
            masks[prefix_sums[subset]] |= Bits{1} << subset;
        }
        for (int x = normal[5]; x <= 32; ++x) {
            for (int y = x; y <= 32; ++y) {
                const int end_divisor = std::gcd(std::gcd(divisor, x), y);
                int subtotal = total + x + y;
                for (int z = y + ((subtotal + y) & 1); z <= 32; z += 2) {
                    if (std::gcd(end_divisor, z) != 1) {
                        continue;
                    }
                    int half = (subtotal + z) / 2;
                    std::array<Bits, 4> partition{};
                    int count = 0;
                    for (unsigned choices = 0; choices < 4; ++choices) {
                        int target = half - ((choices & 1) ? x : 0) - ((choices & 2) ? y : 0);
                        if (target >= 0 && target <= total) {
                            partition[choices] = masks[target];
                            count += __builtin_popcountll(partition[choices]);
                        }
                    }
                    if (count < 8) {
                        continue;
                    }
                    Rank rank(8);
                    bool spanning = false;
                    for (unsigned group = 0; group < 4 && !spanning; ++group) {
                        for (Bits active = partition[group]; active; active &= active - 1) {
                            if (rank.add((group << 6) | __builtin_ctzll(active))) {
                                spanning = true;
                                break;
                            }
                        }
                    }
                    if (!spanning) {
                        continue;
                    }
                    ++absolute_orbits;
                    normal[6] = x;
                    normal[7] = y;
                    normal[8] = z;
                    std::vector<unsigned> hits;
                    hits.reserve(count);
                    for (unsigned group = 0; group < 4; ++group) {
                        for (Bits active = partition[group]; active; active &= active - 1) {
                            hits.push_back((group << 6) | __builtin_ctzll(active));
                        }
                    }
                    Normal weights{};
                    signed_orbits(hits, 0, 0, half, weights);
                }
            }
        }
    }

    void positive_prefix(int depth, int lower, int total, int divisor) {
        if (depth == 6) {
            positive_last(total, divisor);
            return;
        }
        for (int value = lower; value <= 32; ++value) {
            normal[depth] = value;
            int length = 1 << depth;
            for (int subset = 0; subset < length; ++subset) {
                prefix_sums[length | subset] = prefix_sums[subset] + value;
            }
            positive_prefix(depth + 1, value, total + value, std::gcd(divisor, value));
        }
    }

public:
    explicit Census(std::ostream& rows) : rows(rows) {}

    void run() {
        normal[8] = 0;
        zero_prefix(0, -14, 0, 0);
        assert(seven_orbits == 5235);
        positive_prefix(0, 1, 0, 0);
        assert(absolute_orbits == 3287);
        assert(cuts == 1 && eight_orbits == 428449 && labeled == 82974313665LL);
        assert(caps[0] == 480 && caps[1] == 816);
        assert(area_by_support[4] == 96 && area_by_support[6] == 80 && area_by_support[8] == 70);
        std::cerr << "PASS: " << seven_orbits << " zero-augmented orbits with cut; "
                  << absolute_orbits << " positive absolute types; "
                  << eight_orbits << " noncut orbits; " << labeled << " labeled traces; "
                  << "odd/even layer mass " << caps[1] << '/' << caps[0] << ".\n";
    }
};
} // namespace

int main(int argc, char* argv[]) {
    if (argc != 2) {
        std::cerr << "usage: independent-census OUTPUT\n";
        return 2;
    }
    std::ofstream rows(argv[1]);
    if (!rows) {
        return 2;
    }
    Census census(rows);
    census.run();
    rows.close();
    return rows ? 0 : 2;
}
