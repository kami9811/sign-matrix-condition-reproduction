#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <vector>

using Block = std::array<unsigned, 9>;
using Bucket = std::vector<int>;

Block transpose(const Block& a) {
    Block result{};
    for (int j = 0; j < 9; ++j) for (int i = 0; i < 9; ++i) {
        result[j] |= ((a[i] >> j) & 1U) << i;
    }
    return result;
}

std::string gram(const Block& a) {
    std::string result;
    for (int i = 0; i < 9; ++i) for (int j = 0; j < i; ++j) {
        result.push_back(static_cast<char>(__builtin_popcount(a[i] & a[j])));
    }
    return result;
}

std::string complement(std::string key) {
    int k = 0;
    for (int i = 0; i < 9; ++i) for (int j = 0; j < i; ++j) {
        const int target = (i / 3 != j / 3 && i % 3 != j % 3) ? 2 : 1;
        key[k] = target - key[k];
        ++k;
    }
    return key;
}

bool cross_equal(const Block& a, const Block& b, const Block& c, const Block& d) {
    for (int i = 0; i < 9; ++i) for (int j = 0; j < 9; ++j) {
        if (__builtin_popcount(a[i] & b[j]) != __builtin_popcount(c[i] & d[j])) return false;
    }
    return true;
}

int main() {
    std::vector<Block> blocks, transposed;
    std::map<std::string, Bucket> rows, columns, both;
    std::vector<std::string> row_grams, column_grams;
    for (Block block; std::cin >> block[0]; ) {
        for (int i = 1; i < 9; ++i) {
            if (!(std::cin >> block[i])) return 1;
        }
        const Block rotated = transpose(block);
        const std::string row = gram(block), col = gram(rotated);
        const int id = static_cast<int>(blocks.size());
        blocks.push_back(block);
        transposed.push_back(rotated);
        row_grams.push_back(row);
        column_grams.push_back(col);
        rows[row].push_back(id);
        columns[col].push_back(id);
        both[row + col].push_back(id);
    }
    std::vector<const Bucket*> row_partners, column_partners;
    std::vector<std::string> row_keys, column_keys;
    const Bucket empty;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        row_keys.push_back(complement(row_grams[i]));
        column_keys.push_back(complement(column_grams[i]));
        const auto r = rows.find(row_keys.back());
        const auto c = columns.find(column_keys.back());
        row_partners.push_back(r == rows.end() ? &empty : &r->second);
        column_partners.push_back(c == columns.end() ? &empty : &c->second);
    }
    std::map<std::string, int> row_ids, column_ids;
    auto index = [](std::map<std::string, int>& ids, const std::string& key) {
        return ids.emplace(key, ids.size()).first->second;
    };
    std::vector<int> row_types, column_types;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        row_types.push_back(index(row_ids, row_keys[i]));
        column_types.push_back(index(column_ids, column_keys[i]));
    }
    std::vector<std::vector<const Bucket*>> finish(
        row_ids.size(), std::vector<const Bucket*>(column_ids.size(), &empty));
    for (const auto& [row, row_id] : row_ids) {
        for (const auto& [col, col_id] : column_ids) {
            const auto hits = both.find(row + col);
            if (hits != both.end()) finish[row_id][col_id] = &hits->second;
        }
    }
    std::uint64_t triples = 0, diagonal = 0, row_cross = 0, full = 0;
    for (std::size_t a = 0; a < blocks.size(); ++a) {
        for (int b : *row_partners[a]) for (int c : *column_partners[a]) {
            ++triples;
            for (int d : *finish[row_types[c]][column_types[b]]) {
                ++diagonal;
                if (!cross_equal(blocks[a], blocks[c], blocks[b], blocks[d])) continue;
                ++row_cross;
                if (!cross_equal(transposed[a], transposed[b], transposed[c], transposed[d])) continue;
                ++full;
                std::cout << a << ' ' << b << ' ' << c << ' ' << d << '\n';
            }
        }
    }
    std::cerr << "Compatible triples " << triples << ", diagonal Gram " << diagonal
              << ", row Gram " << row_cross << ", both Grams " << full << '\n';
}
