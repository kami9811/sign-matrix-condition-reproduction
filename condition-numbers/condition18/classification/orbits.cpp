#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_set>
#include <vector>

using Block = std::array<unsigned, 9>;
using Permutation = std::array<int, 9>;
using Quadruple = std::array<unsigned, 4>;
using Code = std::uint64_t;

Code encode(const Quadruple& ids) {
    Code result = 0;
    for (unsigned i : ids) result = (result << 12) | i;
    return result;
}

Quadruple decode(Code value) {
    Quadruple result;
    for (int i = 3; i >= 0; --i) {
        result[i] = value & 4095;
        value >>= 12;
    }
    return result;
}

Block permute_rows(const Block& block, const Permutation& permutation) {
    Block result;
    for (int i = 0; i < 9; ++i) result[i] = block[permutation[i]];
    return result;
}

Block permute_columns(const Block& block, const Permutation& permutation) {
    Block result{};
    for (int i = 0; i < 9; ++i) for (int j = 0; j < 9; ++j) {
        result[i] |= ((block[i] >> permutation[j]) & 1U) << j;
    }
    return result;
}

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    std::ifstream block_input(argv[1]), solution_input(argv[2]);
    std::ifstream query_input(argv[3]);
    if (!block_input || !solution_input || !query_input) return 1;
    std::map<Block, unsigned> ids;
    std::vector<Block> blocks;
    for (Block block; block_input >> block[0]; ) {
        for (int i = 1; i < 9; ++i) {
            if (!(block_input >> block[i])) return 1;
        }
        if (!ids.emplace(block, blocks.size()).second) return 1;
        blocks.push_back(block);
    }
    if (blocks.size() >= 4096) return 1;
    std::vector<Code> queries;
    for (Block block; query_input >> block[0]; ) {
        Quadruple query;
        for (std::size_t i = 0; i < query.size(); ++i) {
            if (i > 0 && !(query_input >> block[0])) return 1;
            for (int j = 1; j < 9; ++j) {
                if (!(query_input >> block[j])) return 1;
            }
            query[i] = ids.at(block);
        }
        queries.push_back(encode(query));
    }
    std::vector<std::size_t> query_orbits(queries.size(), 0);
    std::array<Permutation, 3> generators;
    for (int i = 0; i < 9; ++i) {
        const int x = i / 3, y = i % 3;
        generators[0][i] = (x == 2 ? x : 1 - x) * 3 + y;
        generators[1][i] = ((x + 1) % 3) * 3 + y;
        generators[2][i] = 3 * y + x;
    }
    using Moves = std::array<unsigned, 3>;
    std::vector<Moves> rows(blocks.size()), columns(blocks.size());
    for (std::size_t i = 0; i < blocks.size(); ++i) for (int j = 0; j < 3; ++j) {
        rows[i][j] = ids.at(permute_rows(blocks[i], generators[j]));
        columns[i][j] = ids.at(permute_columns(blocks[i], generators[j]));
    }

    std::unordered_set<Code> visited;
    std::size_t solutions = 0, orbits = 0;
    for (Quadruple seed; solution_input >> seed[0]; ) {
        for (int i = 1; i < 4; ++i) {
            if (!(solution_input >> seed[i])) return 1;
        }
        ++solutions;
        if (!visited.insert(encode(seed)).second) continue;
        ++orbits;
        std::vector<Code> orbit{encode(seed)};
        auto push = [&](const Quadruple& ids) {
            const Code code = encode(ids);
            if (visited.insert(code).second) orbit.push_back(code);
        };
        for (std::size_t i = 0; i < orbit.size(); ++i) {
            const auto [a, b, c, d] = decode(orbit[i]);
            for (int j = 0; j < 3; ++j) {
                push({rows[a][j], rows[b][j], c, d});
                push({a, b, rows[c][j], rows[d][j]});
                push({columns[a][j], b, columns[c][j], d});
                push({a, columns[b][j], c, columns[d][j]});
            }
            push({c, d, a, b});
            push({b, a, d, c});
        }
        std::cout << "Orbit " << orbits << ", size " << orbit.size() << ", seed";
        for (unsigned id : seed) {
            std::cout << " [";
            for (unsigned row : blocks[id]) std::cout << ' ' << row;
            std::cout << " ]";
        }
        std::cout << '\n';
        for (std::size_t i = 0; i < queries.size(); ++i) {
            if (query_orbits[i] == 0 && visited.count(queries[i])) query_orbits[i] = orbits;
        }
    }
    std::cout << "Labeled solutions " << solutions << ", orbits " << orbits << '\n';
    for (std::size_t i = 0; i < queries.size(); ++i) {
        std::cout << "Query " << i + 1 << ", orbit " << query_orbits[i] << '\n';
        if (query_orbits[i] == 0) return 1;
    }
    if (visited.size() != solutions) return 1;
}
