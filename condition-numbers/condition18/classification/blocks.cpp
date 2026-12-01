#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>

using Mask = unsigned;
using Marginals = std::array<int, 9>;
using Triple = std::array<Mask, 3>;
using Block = std::array<Mask, 9>;

unsigned count(Mask bits) {
    return __builtin_popcount(bits);
}

bool rook(int u, int v) {
    return u / 3 == v / 3 || u % 3 == v % 3;
}

int main() {
    std::array<Marginals, 512> marginal{};
    std::vector<Mask> words;
    for (Mask bits = 0; bits < 512; ++bits) {
        if (count(bits) != 3) continue;
        words.push_back(bits);
        for (int v = 0; v < 9; ++v) {
            for (int w = 0; w < 9; ++w) {
                if (!(bits & (1U << w))) continue;
                marginal[bits][v] += v / 3 == w / 3;
                marginal[bits][v] += v % 3 == w % 3;
            }
        }
    }

    std::unordered_map<std::uint64_t, std::vector<Triple>> groups;
    for (Mask a : words) for (Mask b : words) for (Mask c : words) {
        if (count(a & b) > 1 || count(a & c) > 1 || count(b & c) > 1) continue;
        const Triple line{a, b, c};
        std::uint64_t key = 0;
        bool valid = true;
        for (int v = 0; v < 9; ++v) {
            const int u = ((a >> v) & 1U) + ((b >> v) & 1U) + ((c >> v) & 1U);
            int total = 0;
            for (Mask m : line) {
                const int value = marginal[m][v] - u;
                if (value < 0 || value > 3) valid = false;
                total += value;
                key = (key << 2) | static_cast<unsigned>(value);
            }
            if (total != 3) valid = false;
        }
        if (valid) groups[key].push_back(line);
    }
    std::size_t lines = 0, pairs = 0;
    std::vector<Block> blocks;
    for (const auto& [key, group] : groups) {
        lines += group.size();
        pairs += group.size() * group.size();
        std::array<Marginals, 3> v{};
        std::uint64_t unpack = key;
        for (int j = 8; j >= 0; --j) for (int i = 2; i >= 0; --i) {
            v[i][j] = unpack & 3U;
            unpack >>= 2;
        }
        for (const auto& first : group) for (const auto& second : group) {
            Triple third{};
            bool valid = true;
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 9; ++j) {
                const int value = v[i][j] - int((first[i] >> j) & 1U) -
                                  int((second[i] >> j) & 1U);
                if (value < 0 || value > 1) valid = false;
                if (value == 1) third[i] |= 1U << j;
            }
            if (!valid) continue;
            if (count(third[0]) != 3 || count(third[1]) != 3 || count(third[2]) != 3) continue;
            Marginals third_sum{};
            for (int j = 0; j < 9; ++j) {
                for (Mask m : third) third_sum[j] += (m >> j) & 1U;
                for (int i = 0; i < 3; ++i) {
                    if (marginal[third[i]][j] - third_sum[j] != v[i][j]) valid = false;
                }
            }
            if (!valid) continue;
            const Block block{first[0], first[1], first[2], second[0], second[1], second[2],
                              third[0], third[1], third[2]};
            std::array<Mask, 9> transpose{};
            for (int j = 0; j < 9; ++j) for (int i = 0; i < 9; ++i) {
                transpose[j] |= ((block[i] >> j) & 1U) << i;
            }
            for (int i = 0; i < 9; ++i) for (int j = 0; j < i; ++j) {
                const unsigned limit = rook(i, j) ? 1 : 2;
                if (count(block[i] & block[j]) > limit ||
                    count(transpose[i] & transpose[j]) > limit) valid = false;
            }
            if (!valid) continue;
            blocks.push_back(block);
        }
    }
    std::sort(blocks.begin(), blocks.end());
    for (const Block& block : blocks) {
        for (Mask m : block) std::cout << m << ' ';
        std::cout << '\n';
    }
    std::cerr << "Line signatures " << groups.size() << ", lines " << lines
              << ", ordered pairs " << pairs << ", blocks " << blocks.size() << '\n';
}
