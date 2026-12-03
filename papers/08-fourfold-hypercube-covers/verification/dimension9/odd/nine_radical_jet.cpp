// Exact cubic and real-rank exclusions for the six nine-cube root geometries.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Bits = std::uint32_t;
constexpr int dimensions = 9;
constexpr int root_dimensions = 3;
constexpr int shear_bits = 27;
constexpr int vectors = 1 << dimensions;
constexpr int pairs_per_root = dimensions * (dimensions + 1) / 2;
constexpr int root_tests = root_dimensions * pairs_per_root;
using Basis = std::array<Bits, dimensions>;
using Span = std::array<Bits, vectors>;

int lowest_bit(Bits word) {
    int index = 0;
    while ((word & 1U) == 0) {
        word >>= 1;
        ++index;
    }
    return index;
}

bool pairing(Bits left, Bits right) {
    return std::bitset<32>(left & right).count() % 2;
}

Span span(const Basis& basis) {
    Span words{};
    for (Bits index = 1; index < words.size(); ++index) {
        words[index] = words[index & (index - 1)] ^ basis[lowest_bit(index)];
    }
    return words;
}

// Binary row echelon form with the lowest set bit as pivot.
template<int width>
struct BinarySystem {
    std::array<Bits, width> rows{};
    std::array<bool, width> right{};

    bool add(Bits row, bool value) {
        while (row != 0) {
            int column = lowest_bit(row);
            if (rows[column] == 0) {
                rows[column] = row;
                right[column] = value;
                return true;
            }
            row ^= rows[column];
            value ^= right[column];
        }
        return !value;
    }

    std::vector<int> free_columns() const {
        std::vector<int> columns;
        for (int i = 0; i < width; ++i) {
            if (rows[i] == 0) {
                columns.push_back(i);
            }
        }
        return columns;
    }

    Bits solve(const std::vector<int>& columns, Bits index) const {
        Bits answer = 0;
        for (std::size_t i = 0; i < columns.size(); ++i) {
            answer |= ((index >> i) & 1U) << columns[i];
        }
        for (int i = width - 1; i >= 0; --i) {
            if (rows[i] != 0) {
                answer |= Bits(right[i] ^ pairing(answer, rows[i])) << i;
            }
        }
        return answer;
    }
};

struct Geometry {
    std::array<Bits, dimensions * dimensions> products;
    Span physical;
};

Geometry read_geometry(const std::string& line) {
    std::istringstream stream(line);
    Geometry geometry{};
    Basis basis;
    for (Bits& product : geometry.products) {
        if (!(stream >> product) || product >= vectors) {
            throw std::runtime_error("invalid physical product index");
        }
    }
    for (Bits& vector : basis) {
        if (!(stream >> vector) || vector >= vectors) {
            throw std::runtime_error("invalid physical basis vector");
        }
    }
    std::string leftover;
    if (stream >> leftover) {
        throw std::runtime_error("extra geometry data");
    }
    geometry.physical = span(basis);
    const std::set<Bits> independent(geometry.physical.begin(), geometry.physical.end());
    if (independent.size() != vectors) {
        throw std::runtime_error("physical basis is singular");
    }
    for (int i = 0; i < dimensions; ++i) {
        for (int j = 0; j < dimensions; ++j) {
            if (geometry.physical[geometry.products[dimensions * i + j]] != (basis[i] & basis[j])) {
                throw std::runtime_error("physical product table disagrees with its basis");
            }
        }
    }
    return geometry;
}

Basis base_code() {
    Basis code{};
    for (int i = 0; i < root_dimensions; ++i) {
        for (Bits point = 0; point < 16; ++point) {
            code[i] |= ((point >> i) & 1U) << point;
        }
    }
    int index = root_dimensions;
    for (int i = 0; i < root_dimensions; ++i) {
        for (int j = i + 1; j < root_dimensions; ++j) {
            code[index++] = code[i] & code[j];
        }
    }
    return code;
}

Basis shear(const Basis& base, Bits mask) {
    Basis basis = base;
    for (int i = 0; i < shear_bits; ++i) {
        if (((mask >> i) & 1U) == 0) {
            continue;
        }
        if (i < 9) {
            basis[3 + i / 3] ^= base[i % 3];
        } else {
            basis[6 + (i - 9) / 6] ^= base[(i - 9) % 6];
        }
    }
    return basis;
}

// Values at the zero shear and each unit shear recover the affine-linear
// equations in the 27 shear bits. First pack these values as bit columns.
struct RootEquations {
    std::array<Bits, root_tests> cubic{};
    std::array<Bits, root_tests> dot{};
};

RootEquations root_equations(const Geometry& geometry, const Basis& base) {
    RootEquations result;
    for (int sample = 0; sample <= shear_bits; ++sample) {
        Basis basis = shear(base, sample == 0 ? 0 : 1U << (sample - 1));
        Span code = span(basis);
        int equation = 0;
        for (int i = 0; i < root_dimensions; ++i) {
            for (int j = 0; j < dimensions; ++j) {
                for (int k = j; k < dimensions; ++k, ++equation) {
                    const bool cubic = pairing(basis[i], basis[j] & basis[k])
                        ^ pairing(code[geometry.products[dimensions * i + j]], basis[k])
                        ^ pairing(code[geometry.products[dimensions * i + k]], basis[j]);
                    result.cubic[equation] |= Bits(cubic) << sample;
                    result.dot[equation] |= Bits(pairing(basis[j], basis[k])) << sample;
                }
            }
        }
    }
    return result;
}

bool add_root_equations(const RootEquations& equations, Bits eta, BinarySystem<shear_bits>& system) {
    constexpr Bits all_coefficients = (1U << shear_bits) - 1;
    for (int row = 0; row < root_tests; ++row) {
        Bits evaluations = equations.cubic[row];
        if ((eta >> (row / pairs_per_root)) & 1U) {
            evaluations ^= equations.dot[row];
        }
        const bool constant = evaluations & 1U;
        const Bits linear = (evaluations >> 1) ^ (constant ? all_coefficients : 0);
        if (!system.add(linear, constant)) {
            return false;
        }
    }
    return true;
}

bool check_remaining_eta(const Geometry& geometry, const Basis& basis, const Span& code) {
    BinarySystem<dimensions> system;
    for (int i = root_dimensions; i < dimensions; ++i) {
        for (int j = i + 1; j < dimensions; ++j) {
            for (int k = j + 1; k < dimensions; ++k) {
                const bool constant = pairing(basis[i], basis[j] & basis[k])
                    ^ pairing(code[geometry.products[dimensions * i + j]], basis[k])
                    ^ pairing(code[geometry.products[dimensions * i + k]], basis[j])
                    ^ pairing(code[geometry.products[dimensions * j + k]], basis[i]);
                const Bits coefficients = (Bits(pairing(basis[j], basis[k])) << i)
                    | (Bits(pairing(basis[i], basis[k])) << j)
                    | (Bits(pairing(basis[i], basis[j])) << k);
                if (!system.add(coefficients, constant)) {
                    return false;
                }
            }
        }
    }
    return true;
}

bool contradicted_by_real_rank(const Span& code, const Span& physical) {
    std::vector<int> weight_four;
    for (int i = 1; i < vectors; ++i) {
        if (std::bitset<32>(code[i]).count() == 4) {
            weight_four.push_back(i);
        }
    }
    for (int sheet = 1; sheet < 16; ++sheet) {
        if (sheet == 8) {
            continue;
        }
        constexpr int sign_columns = dimensions + 1;
        std::array<std::array<int, sign_columns>, sign_columns> echelon{};
        int rank = 0;
        for (int index : weight_four) {
            if (((code[index] >> sheet) & 1U) == 0) {
                continue;
            }
            std::array<int, sign_columns> row;
            row[dimensions] = 1;  // The reference sign is fixed at +1.
            for (int i = 0; i < dimensions; ++i) {
                row[i] = 1 + ((physical[index] >> i) & 1U);
            }
            for (int i = 0; i < sign_columns; ++i) {
                if (row[i] == 0) {
                    continue;
                }
                const int leading = row[i];
                if (echelon[i][i] == 0) {
                    for (int j = i; j < sign_columns; ++j) {
                        echelon[i][j] = leading * row[j] % 3;
                    }
                    ++rank;
                    break;
                }
                for (int j = i; j < sign_columns; ++j) {
                    row[j] = (row[j] - leading * echelon[i][j] + 6) % 3;
                }
            }
            if (rank == sign_columns) {
                return true;
            }
        }
    }
    return false;
}

struct Counts {
    int gl_eta = 0;
    int rough = 0;
    int all_jet = 0;
    int real_rank_survivors = 0;
    int min_rank = shear_bits;
    int max_rank = 0;
};

Counts verify(const Geometry& geometry) {
    Basis base = base_code();
    std::array<Bits, 8> linear_forms{};
    for (Bits index = 1; index < linear_forms.size(); ++index) {
        linear_forms[index] = linear_forms[index & (index - 1)] ^ base[lowest_bit(index)];
    }
    Counts result;
    std::set<Basis> jet_maps;
    int gl_count = 0;
    for (Bits a = 1; a < 8; ++a) {
        for (Bits b = 1; b < 8; ++b) {
            for (Bits c = 1; c < 8; ++c) {
                if (a == b || a == c || b == c || (a ^ b ^ c) == 0) {
                    continue;
                }
                ++gl_count;
                // The two omitted positions are 0 and 8, both with u=0.
                constexpr Bits t_is_one = 0xff00;
                base[6] = linear_forms[a] & t_is_one;
                base[7] = linear_forms[b] & t_is_one;
                base[8] = linear_forms[c] & t_is_one;
                const RootEquations equations = root_equations(geometry, base);
                for (Bits eta = 0; eta < 8; ++eta) {
                    BinarySystem<shear_bits> system;
                    if (!add_root_equations(equations, eta, system)) {
                        continue;
                    }
                    const auto free = system.free_columns();
                    const int rank = shear_bits - static_cast<int>(free.size());
                    ++result.gl_eta;
                    result.min_rank = std::min(result.min_rank, rank);
                    result.max_rank = std::max(result.max_rank, rank);
                    const Bits candidates = 1U << free.size();
                    result.rough += candidates;
                    for (Bits index = 0; index < candidates; ++index) {
                        Basis basis = shear(base, system.solve(free, index));
                        Span code = span(basis);
                        if (!check_remaining_eta(geometry, basis, code)) {
                            continue;
                        }
                        ++result.all_jet;
                        jet_maps.insert(basis);
                        if (!contradicted_by_real_rank(code, geometry.physical)) {
                            ++result.real_rank_survivors;
                        }
                    }
                }
            }
        }
    }
    if (gl_count != 168 || jet_maps.size() != static_cast<std::size_t>(result.all_jet)) {
        throw std::runtime_error("incorrect GL(3,2) scope or repeated physical maps");
    }
    return result;
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: nine_radical_jet GEOMETRIES\n";
        return 2;
    }
    try {
        std::ifstream input(argv[1]);
        if (!input) {
            throw std::runtime_error("cannot open geometry file");
        }
        std::string line;
        int index = 0;
        while (std::getline(input, line)) {
            ++index;
            const Counts got = verify(read_geometry(line));
            std::cout << "geometry " << index << ": (GL3, eta) " << got.gl_eta
                      << ", rough shears " << got.rough << ", all jets " << got.all_jet
                      << ", rank survivors " << got.real_rank_survivors;
            if (got.gl_eta != 0) {
                std::cout << ", binary ranks " << got.min_rank << "--" << got.max_rank;
            }
            std::cout << '\n';
            if (got.gl_eta != (index == 4 ? 168 : 0)
                || got.rough != (index == 4 ? 86016 : 0)
                || got.all_jet != (index == 4 ? 9216 : 0)
                || got.real_rank_survivors != 0
                || (index == 4 && (got.min_rank != 18 || got.max_rank != 18))) {
                throw std::runtime_error("unexpected terminal counts");
            }
        }
        if (index != 6 || input.bad()) {
            throw std::runtime_error("expected exactly six geometry rows");
        }
        std::cout << "PASS: every all-odd nine-dimensional model is excluded\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
