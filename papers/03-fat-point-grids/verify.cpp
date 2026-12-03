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
using Powers = std::array<std::array<Series, test_degree + 1>,
                          test_degree + 1>;
using Factors = std::vector<std::pair<int, int>>;
using Matrix = std::vector<std::vector<int>>;

int mod(long long value) {
    int remainder = static_cast<int>(value % prime);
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

Series unit(const Series& x, const Series& y, const Factors& factors,
            int limit) {
    Series result{};
    result[0][0] = 1;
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

std::vector<Series> powers(const Series& series, int maximum) {
    std::vector<Series> result(maximum + 1);
    result[0][0][0] = 1;
    for (int i = 1; i <= maximum; ++i) {
        result[i] = multiply(result[i - 1], series, degree);
    }
    return result;
}

Powers monomials(const Series& x, const Series& y) {
    auto x_powers = powers(x, test_degree);
    auto y_powers = powers(y, test_degree);
    Powers result{};
    for (int u = 0; u <= test_degree; ++u) {
        for (int v = 0; u + v <= test_degree; ++v) {
            result[u][v] = multiply(x_powers[u], y_powers[v], degree);
        }
    }
    return result;
}

Series reciprocal(const Series& series) {
    // Solve series * result = 1 in increasing total degree.
    Series result{};
    result[0][0] = 1;
    for (int d = 1; d <= degree; ++d) {
        for (int i = 0; i <= d; ++i) {
            int j = d - i;
            long long sum = 0;
            for (int a = 0; a <= i; ++a) {
                for (int b = 0; b <= j; ++b) {
                    if (a + b != 0) {
                        sum += series[a][b] * result[i - a][j - b];
                    }
                }
            }
            result[i][j] = mod(-sum);
        }
    }
    return result;
}

Series derivative(const Series& series, bool respect_x) {
    Series result{};
    for (int i = 0; i < degree; ++i) {
        for (int j = 0; i + j < degree; ++j) {
            result[i][j] = respect_x ? mod((i + 1) * series[i + 1][j])
                                     : mod((j + 1) * series[i][j + 1]);
        }
    }
    return result;
}

Powers residue_monomials(const Factors& first, const Factors& second) {
    Series x{}, y{};
    x[1][0] = y[0][1] = 1;
    Series U = unit(x, y, first, degree);
    Series V = unit(x, y, second, degree);
    Series F = multiply(x, U, degree);
    Series G = multiply(y, V, degree);
    Series J = multiply(derivative(F, true), derivative(G, false), degree);
    Series cross =
        multiply(derivative(F, false), derivative(G, true), degree);
    for (int i = 0; i <= degree; ++i) {
        for (int j = 0; i + j <= degree; ++j) {
            J[i][j] = mod(J[i][j] - cross[i][j]);
        }
    }

    auto up = powers(reciprocal(U), degree + 1);
    auto vp = powers(reciprocal(V), degree + 1);
    Powers result{};
    for (int i = 0; i <= degree; ++i) {
        for (int j = 0; i + j <= degree; ++j) {
            // Coefficient kernel J * U^(-i-1) * V^(-j-1).
            Series kernel = multiply(up[i + 1], vp[j + 1], i + j);
            kernel = multiply(J, kernel, i + j);
            for (int u = 0; u <= i && u <= test_degree; ++u) {
                for (int v = 0; v <= j && u + v <= test_degree; ++v) {
                    result[u][v][i][j] = kernel[i - u][j - v];
                }
            }
        }
    }
    return result;
}

Matrix residue_matrix(const Powers& coefficients) {
    Matrix matrix;
    for (int u = 0; u <= test_degree; ++u) {
        for (int v = 0; u + v <= test_degree; ++v) {
            if (u + v == 0) {
                continue;
            }
            const Series& power = coefficients[u][v];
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
                minor[row][j] =
                    (minor[row][j] + multiple * minor[column][j]) % prime;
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
        Series f = multiply(x, unit(x, y, first, d), d);
        Series g = multiply(y, unit(x, y, second, d), d);
        // Through degree d, a degree-d input correction affects only
        // the linear part of each generator.
        for (int i = 0; i <= d; ++i) {
            int j = d - i;
            x[i][j] = mod(x[i][j] - f[i][j]);
            y[i][j] = mod(y[i][j] - g[i][j]);
        }
    }
    if (multiply(x, unit(x, y, first, degree), degree) != s ||
        multiply(y, unit(x, y, second, degree), degree) != t) {
        std::cerr << name << " recomposition failed\n";
        return false;
    }

    Powers coefficients = monomials(x, y);
    if (coefficients != residue_monomials(first, second)) {
        std::cerr << name << " coefficient routes disagree\n";
        return false;
    }
    Matrix matrix = residue_matrix(coefficients);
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
                int det = a * (e * l - f * h) - b * (d * l - f * g)
                        + c * (d * h - e * g);
                if (mod(det) == 0) {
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
    const Factors first{
        {212, 189}, {110, 44}, {87, 49}, {179, 98}, {98, 18}, {1, 138}
    };
    const Factors second{
        {91, 215}, {5, 227}, {122, 173}, {131, 82}, {208, 150}, {35, 17}
    };
    if (!general_position(first, second)) {
        std::cerr << "The projective arrangement failed its incidence check\n";
        return 1;
    }
    bool projective = verify("Projective grid", first, second, 225);
    return cartesian && projective ? 0 : 1;
}
