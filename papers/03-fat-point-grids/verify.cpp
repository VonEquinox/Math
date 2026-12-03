#include <algorithm>
#include <array>
#include <iostream>
#include <utility>
#include <vector>

namespace {
constexpr int prime = 251;
constexpr int degree = 36;
constexpr int test_degree = 5;
constexpr int column_count = degree * (degree + 1) / 2;

using Series = std::array<std::array<int, degree + 1>, degree + 1>;
using Factors = std::vector<std::pair<int, int>>;
using Matrix = std::vector<std::vector<int>>;

int mod(int value) {
    int remainder = value % prime;
    return remainder < 0 ? remainder + prime : remainder;
}

int inverse(int value) {
    int power = value;
    int result = 1;
    for (int exponent = prime - 2; exponent > 0; exponent /= 2) {
        if (exponent % 2 != 0) {
            result = result * power % prime;
        }
        power = power * power % prime;
    }
    return result;
}

Series multiply(const Series& left, const Series& right, int limit) {
    Series product{};
    for (int i = 0; i <= limit; ++i) {
        for (int j = 0; i + j <= limit; ++j) {
            int value = left[i][j];
            if (value == 0) {
                continue;
            }
            int remaining = limit - i - j;
            for (int k = 0; k <= remaining; ++k) {
                for (int l = 0; k + l <= remaining; ++l) {
                    int& coefficient = product[i + k][j + l];
                    coefficient = (coefficient + value * right[k][l]) % prime;
                }
            }
        }
    }
    return product;
}

Series generator(const Series& x, const Series& y, bool first,
                 const Factors& factors, int limit) {
    Series result = first ? x : y;
    for (auto [a, b] : factors) {
        Series factor{};
        factor[0][0] = 1;
        for (int i = 0; i <= limit; ++i) {
            for (int j = 0; i + j <= limit; ++j) {
                if (i + j > 0) {
                    factor[i][j] = mod(a * x[i][j] + b * y[i][j]);
                }
            }
        }
        result = multiply(result, factor, limit);
    }
    return result;
}

Matrix residue_matrix(const Series& x, const Series& y) {
    std::array<Series, test_degree + 1> x_powers{}, y_powers{};
    x_powers[0][0][0] = y_powers[0][0][0] = 1;
    for (int u = 1; u <= test_degree; ++u) {
        x_powers[u] = multiply(x_powers[u - 1], x, degree);
        y_powers[u] = multiply(y_powers[u - 1], y, degree);
    }

    Matrix matrix;
    for (int u = 0; u <= test_degree; ++u) {
        for (int v = 0; u + v <= test_degree; ++v) {
            if (u + v == 0) {
                continue;
            }
            Series power = multiply(x_powers[u], y_powers[v], degree);
            for (int i = u; i <= degree - v; ++i) {
                auto& row = matrix.emplace_back();
                row.reserve(column_count);
                for (int e = 0; e < degree; ++e) {
                    for (int w = 0; w <= e; ++w) {
                        int r = i - w;
                        int s = degree - i - e + w;
                        row.push_back(r < 0 || s < 0 ? 0 : power[r][s]);
                    }
                }
            }
        }
    }
    return matrix;
}

int determinant(Matrix minor) {
    int result = 1;
    for (int column = 0; column < column_count; ++column) {
        int pivot = column;
        while (pivot < column_count && minor[pivot][column] == 0) {
            ++pivot;
        }
        if (pivot == column_count) {
            return 0;
        }
        if (pivot != column) {
            std::swap(minor[pivot], minor[column]);
            result = mod(-result);
        }
        result = result * minor[column][column] % prime;
        int pivot_inverse = inverse(minor[column][column]);
        for (int row = column + 1; row < column_count; ++row) {
            int multiple = mod(-minor[row][column] * pivot_inverse);
            if (multiple == 0) {
                continue;
            }
            minor[row][column] = 0;
            for (int j = column + 1; j < column_count; ++j) {
                minor[row][j] = (minor[row][j] + multiple * minor[column][j]) % prime;
            }
        }
    }
    return result;
}

bool verify(const char* name, const Factors& first, const Factors& second,
            int expected) {
    Series s{}, t{};
    s[1][0] = t[0][1] = 1;
    Series x = s, y = t;
    for (int d = 2; d <= degree; ++d) {
        Series f = generator(x, y, true, first, d);
        Series g = generator(x, y, false, second, d);
        // Through degree d, a degree-d input correction affects only
        // the linear part of each generator.
        for (int i = 0; i <= d; ++i) {
            int j = d - i;
            x[i][j] = mod(x[i][j] - f[i][j]);
            y[i][j] = mod(y[i][j] - g[i][j]);
        }
    }
    if (generator(x, y, true, first, degree) != s ||
        generator(x, y, false, second, degree) != t) {
        std::cerr << name << " recomposition failed\n";
        return false;
    }

    Matrix matrix = residue_matrix(x, y);
    if (matrix.size() != 670 || matrix.front().size() != column_count) {
        std::cerr << name << " unexpected matrix dimensions\n";
        return false;
    }
    matrix.resize(column_count);
    int actual = determinant(std::move(matrix));
    std::cout << name << " first " << column_count << " rows: determinant "
              << actual << " modulo " << prime << '\n';
    return actual == expected;
}

bool general_position(const Factors& first, const Factors& second) {
    std::vector<std::array<int, 3>> lines{{1, 0, 0}, {0, 1, 0}};
    for (const auto* family : {&first, &second}) {
        for (auto [a, b] : *family) {
            lines.push_back({a, b, 1});
        }
    }
    for (std::size_t i = 0; i < lines.size(); ++i) {
        auto [a, b, c] = lines[i];
        for (std::size_t j = i + 1; j < lines.size(); ++j) {
            auto [d, e, f] = lines[j];
            if (mod(a * e - b * d) == 0) {
                return false;
            }
            for (std::size_t k = j + 1; k < lines.size(); ++k) {
                auto [g, h, l] = lines[k];
                if (mod(a * (e * l - f * h) - b * (d * l - f * g)
                        + c * (d * h - e * g)) == 0) {
                    return false;
                }
            }
        }
    }
    return true;
}
}  // namespace

int main() {
    Factors horizontal, vertical;
    for (int root : {1, 2, 3, 4, 5, 6}) {
        vertical.emplace_back(mod(-inverse(root)), 0);
    }
    for (int root : {1, 2, 3, 4, 5, 7}) {
        horizontal.emplace_back(0, mod(-inverse(root)));
    }
    bool cartesian = verify("Cartesian grid", vertical, horizontal, 223);
    const Factors first{{212, 189}, {110, 44}, {87, 49}, {179, 98}, {98, 18}, {1, 138}};
    const Factors second{{91, 215}, {5, 227}, {122, 173}, {131, 82}, {208, 150}, {35, 17}};
    if (!general_position(first, second)) {
        std::cerr << "The projective arrangement failed its incidence check\n";
        return 1;
    }
    bool projective = verify("Projective grid", first, second, 225);
    return cartesian && projective ? 0 : 1;
}
