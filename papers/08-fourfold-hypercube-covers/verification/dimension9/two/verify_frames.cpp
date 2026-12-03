#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <set>
#include <stdexcept>
#include <unordered_set>
#include <vector>

using Vector = std::vector<int>;
using Mask = std::uint64_t;

constexpr int dimension = 9;
constexpr int points = 1 << dimension;
constexpr int section_points = 1 << 7;
constexpr int odd_rows = 12;
constexpr int total_rows = 14;

int parity(int value) {
    return __builtin_parity(static_cast<unsigned int>(value));
}

struct Totals {
    int frames = 0;
    int lifts = 0;
    int roots = 0;
    int bases = 0;
};

class Model {
public:
    explicit Model(std::istream& input) {
        input >> common_size >> first_size >> second_size;
        for (auto& vector : section) input >> vector;
        for (auto& target : lift_targets) input >> target;
        for (auto& form : forms) input >> form;
        for (int row = 0; row < total_rows; ++row) {
            int count;
            if (!(input >> count) || count < 0 || count >= 64) {
                throw std::runtime_error("Invalid forced-hit count");
            }
            Vector hits(count);
            for (int& point : hits) {
                if (!(input >> point) || point <= 0 || point >= points) {
                    throw std::runtime_error("Invalid forced-hit point");
                }
            }
            hit_mask[row] = (Mask{1} << count) - 1;
            for (int character = 0; character < points; ++character) {
                Mask values = 0;
                for (int i = 0; i < count; ++i) {
                    values |= Mask{parity(character & hits[i]) != 0} << i;
                }
                evaluations[row][character] = values;
                linear_values[row].insert(values);
            }
        }
        for (auto form : forms) cut_difference.at(form) = true;
        span_position.fill(-1);
        span_position[0] = 0;
    }

    void check(Totals& totals) {
        const auto frames = section_frames();
        totals.frames += frames.size();
        for (const auto& frame : frames) {
            auto first = sections(frame, lift_targets[0]);
            auto second = sections(frame, lift_targets[1]);
            for (int x : first) {
                for (int y : second) {
                    Vector labels{384};
                    int sum = 0;
                    for (int i = 0; i < common_size; ++i) {
                        int character = frame[i] | ((x >> i & 1) << 7) | ((y >> i & 1) << 8);
                        labels.push_back(character);
                        sum ^= character;
                    }
                    if (sum != 128 && sum != 256) continue;
                    const int actual_first = common_size + (common_size % 2 ? 1 : (sum == 256 ? 0 : 2));
                    const int actual_second = 2 * (common_size + 1) - actual_first;
                    if (actual_first != first_size || actual_second != second_size) continue;
                    ++totals.lifts;

                    int depth = 0;
                    for (int label : labels) {
                        if (!append(depth, label)) break;
                        ++depth;
                    }
                    if (depth == static_cast<int>(labels.size())) {
                        ++totals.roots;
                        extend(depth, 1, totals);
                    }
                    while (depth > 0) remove(--depth);
                }
            }
        }
    }

private:
    int common_size = 0;
    int first_size = 0;
    int second_size = 0;
    std::array<int, 7> section{};
    std::array<int, 2> lift_targets{};
    std::array<int, total_rows> forms{};
    std::array<Mask, total_rows> hit_mask{};
    std::array<std::array<Mask, points>, total_rows> evaluations{};
    std::array<std::unordered_set<Mask>, total_rows> linear_values;
    std::array<bool, points> cut_difference{};
    std::array<int, dimension> selected{};
    std::array<int, points> span{};
    std::array<int, points> span_position{};

    std::set<Vector> section_frames() const {
        std::array<int, section_points> preimage;
        preimage.fill(-1);
        Vector image;
        for (int vector = 0; vector < section_points; ++vector) {
            int value = 0;
            for (int bit = 0; bit < 7; ++bit) {
                if (vector >> bit & 1) value ^= section[bit];
            }
            if (value && preimage[value] < 0) image.push_back(value);
            preimage[value] = vector;
        }

        const bool odd = common_size % 2 != 0;
        const int clique_size = common_size - !odd;
        std::set<Vector> frames;
        Vector chosen;
        std::function<void(const Vector&)> visit = [&](const Vector& candidates) {
            const int needed = clique_size - static_cast<int>(chosen.size());
            if (!needed) {
                if (odd) {
                    auto frame = chosen;
                    std::sort(frame.begin(), frame.end());
                    frames.insert(frame);
                } else {
                    for (int anchor = 0; anchor < section_points; ++anchor) {
                        if (preimage[anchor] >= 0) continue;
                        Vector frame{anchor};
                        for (int value : chosen) frame.push_back(value ^ anchor);
                        std::sort(frame.begin(), frame.end());
                        frames.insert(frame);
                    }
                }
                return;
            }
            for (int i = 0; i + needed <= static_cast<int>(candidates.size()); ++i) {
                const int value = candidates[i];
                Vector next;
                for (int j = i + 1; j < static_cast<int>(candidates.size()); ++j) {
                    if (parity(preimage[value] & candidates[j])) next.push_back(candidates[j]);
                }
                chosen.push_back(value);
                visit(next);
                chosen.pop_back();
            }
        };
        visit(image);
        return frames;
    }

    Vector sections(const Vector& frame, int target) const {
        Vector subsets;
        for (int subset = 0; subset < (1 << common_size); ++subset) {
            int value = 0;
            for (int i = 0; i < common_size; ++i) {
                if (subset >> i & 1) value ^= frame[i];
            }
            if (value == target) subsets.push_back(subset);
        }
        return subsets;
    }

    bool append(int depth, int label) {
        if (span_position[label] >= 0 || cut_difference[label]) return false;
        for (int i = 0; i < depth; ++i) {
            if (cut_difference[label ^ selected[i]]) return false;
        }
        for (int row = 0; row < total_rows; ++row) {
            const int subset = span_position[forms[row] ^ label];
            if (subset < 0) continue;
            Mask low = 0;
            Mask high = 0;
            for (int i = 0; i < depth; ++i) {
                if (!(subset >> i & 1)) continue;
                const Mask values = evaluations[row][selected[i]];
                high ^= low & values;
                low ^= values;
            }
            high ^= low & evaluations[row][label];
            if (row >= odd_rows) high ^= hit_mask[row];
            if (!linear_values[row].count(high)) return false;
        }
        selected[depth] = label;
        const int size = 1 << depth;
        for (int i = 0; i < size; ++i) {
            const int value = span[i] ^ label;
            span[i + size] = value;
            span_position[value] = i + size;
        }
        return true;
    }

    void remove(int depth) {
        const int size = 1 << depth;
        for (int i = size; i < 2 * size; ++i) {
            span_position[span[i]] = -1;
        }
    }

    void extend(int depth, int first, Totals& totals) {
        if (depth == dimension) {
            ++totals.bases;
            return;
        }
        for (int label = first; label < points; ++label) {
            if (!append(depth, label)) continue;
            extend(depth + 1, label + 1, totals);
            remove(depth);
        }
    }
};

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: verify_frames MODELS\n";
        return 2;
    }
    std::ifstream input(argv[1]);
    int models;
    if (!(input >> models) || models != 88) {
        std::cerr << "Expected 88 section models\n";
        return 2;
    }
    Totals totals;
    for (int i = 0; i < models; ++i) {
        Model model(input);
        model.check(totals);
    }
    std::cout << totals.frames << " section frames, " << totals.lifts << " lifts, "
              << totals.roots << " partial bases, " << totals.bases << " complete bases\n";
    return !(totals.frames == 141392 && totals.lifts == 549248
             && totals.roots == 2304 && totals.bases == 0);
}
