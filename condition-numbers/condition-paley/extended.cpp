// Exact verification of Paley sign-support pairs from a multiplicative search.
// Build with c++ -O3 -std=c++20 extended.cpp -o /tmp/paley-extended
// Run with /tmp/paley-extended q index for a prime q = 1 mod 4.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Mask = std::uint32_t;
using Fingerprint = std::uint64_t;
constexpr int MAX_Q = 448;
constexpr int MAX_INDEX = 28;
constexpr int WORDS = MAX_Q / 64;
using Word = std::array<std::uint64_t, WORDS>;
using Profile = std::array<int, MAX_INDEX>;

void add_bit(Word& word, int x) {
    word[x / 64] |= std::uint64_t(1) << (x % 64);
}

bool bit(const Word& word, int x) {
    return (word[x / 64] >> (x % 64)) & 1;
}

std::string decimal(const Word& word, int q) {
    std::vector<int> digits{0};
    for (int x = q - 1; x >= 0; --x) {
        int carry = bit(word, x);
        for (auto& digit : digits) {
            int value = 2 * digit + carry;
            digit = value % 10;
            carry = value / 10;
        }
        if (carry) digits.push_back(carry);
    }
    std::string result;
    for (auto it = digits.rbegin(); it != digits.rend(); ++it)
        result += char('0' + *it);
    return result;
}

void combine(Word& out, const Word& a, const Word& b) {
    for (int i = 0; i < WORDS; ++i) out[i] = a[i] | b[i];
}

struct Canonical {
    Fingerprint hash;
    int shift;
};

struct Lookup {
    std::vector<Word> low;
    std::vector<Word> high;
};

class Search {
    int q;
    int d;
    int half;
    int length;
    int terms;
    int orbit_size;
    int minus_index;
    int upper_bit;
    Mask limit;
    std::vector<int> powers;
    std::vector<Lookup> lag_tables;

    std::vector<int> generator_powers() const {
        for (int generator = 2; generator < q; ++generator) {
            std::vector<int> result;
            int x = 1;
            do {
                result.push_back(x);
                x = (x * generator) % q;
            } while (x > 1 && result.size() < std::size_t(q));
            if (x == 1 && result.size() == std::size_t(q - 1)) return result;
        }
        throw std::runtime_error("expected a prime field");
    }

    Lookup translation_tables(int lag) const {
        std::vector<Word> orbits(d);
        for (int exponent = 0; exponent < q - 1; ++exponent)
            add_bit(orbits[exponent % d], (powers[exponent] + lag) % q);

        Lookup maps{std::vector<Word>(1U << half), std::vector<Word>(1U << (d-half))};
        for (Mask m = 1; m < maps.low.size(); ++m)
            combine(maps.low[m], maps.low[m & (m-1)], orbits[std::countr_zero(m)]);
        for (Mask m = 1; m < maps.high.size(); ++m)
            combine(maps.high[m], maps.high[m & (m-1)], orbits[half+std::countr_zero(m)]);
        return maps;
    }

    Mask rotate(Mask m, int shift) const {
        return ((m << shift) | (m >> (d-shift))) & limit;
    }

    bool representative(Mask m) const {
        for (int i = 2; i < d; i += 2)
            if (rotate(m, i) < m) return false;
        return true;
    }

    Word expand(Mask m, int zero) const {
        Word result;
        const auto& maps = lag_tables[length];
        combine(result, maps.low[m & ((1U << half)-1)], maps.high[m >> half]);
        if (zero) add_bit(result, 0);
        return result;
    }

    Profile profile(Mask m, int zero) const {
        const Mask lo = m & ((1U << half)-1);
        const Mask hi = m >> half;
        Word word = expand(m, 0);
        Profile result{};
        for (int k = 0; k < length; ++k) {
            const auto& maps = lag_tables[k];
            const auto& a = maps.low[lo];
            const auto& b = maps.high[hi];
            int count = 0;
            for (int j = 0; j < terms; ++j)
                count += std::popcount(word[j] & (a[j] | b[j]));
            if (zero) count += ((m >> k) & 1) + ((m >> ((k+minus_index)%d)) & 1);
            result[k] = count;
        }
        return result;
    }

    Canonical canonical(const Profile& p) const {
        int best = 0;
        for (int shift = 2; shift < length; shift += 2) {
            for (int j = 0; j < length; ++j) {
                int a = p[(shift+j) % length], b = p[(best+j) % length];
                if (a == b) continue;
                if (a < b) best = shift;
                break;
            }
        }
        Fingerprint hash = 14695981039346656037ULL;
        for (int j = 0; j < length; ++j)
            hash = (hash ^ Fingerprint(p[(best+j) % length])) * 1099511628211ULL;
        return {hash, best};
    }

    template<typename Callback>
    bool candidates(int selected, Callback callback) const {
        if (selected <= 0 || selected > d) return false;
        for (Mask m = (1U << selected) - 1; m <= limit;) {
            if (representative(m) && callback(m)) return true;
            const Mask low = m & (~m + 1), next = m + low;
            m = next | (((next ^ m) >> 2) / low);
        }
        return false;
    }

    bool check(const Word& a, const Word& b) const {
        std::vector<bool> square(q);
        for (int x = 1; x < q; ++x) square[x*x % q] = true;
        for (int shift = 0; shift < q; ++shift) {
            int got = 0;
            for (int i = 0; i < q; ++i) {
                int j = (i + shift) % q;
                got += 2 - 2 * (int(bit(a,i) != bit(a,j)) + int(bit(b,i) != bit(b,j)));
            }
            int expected = shift == 0 ? 2*q : (square[shift] ? 2 : -2);
            if (got != expected) return false;
        }
        return true;
    }

public:
    Search(int prime, int index)
        : q(prime), d(index), half(d/2), length((q-1)/d % 2 ? d/2 : d),
          terms((q+63)/64), orbit_size((q-1)/d), minus_index((q-1)/2 % d),
          upper_bit(31), limit((1U << d)-1), powers(generator_powers()) {
        if (length % 2) throw std::runtime_error("the reduced period must be even");
        for (int k = 0; k < length; ++k)
            lag_tables.push_back(translation_tables(powers[k]));
        lag_tables.push_back(translation_tables(0));
    }

    bool run() const {
        for (int a = 1; a*a <= q; a += 2) {
            int b = int(std::sqrt(2*q-a*a));
            if (a*a + b*b != 2*q) continue;
            int wa = (q-a)/2, wb = (q-b)/2;
            if (wa > wb) std::swap(wa,wb);
            for (int za = 0; za <= 1; ++za) {
                if ((wa-za) % orbit_size) continue;
                for (int zb = 0; zb <= 1; ++zb) {
                    if ((wb-zb) % orbit_size) continue;
                    // Only verified hits are reported. Fingerprint collisions
                    // are skipped by the independent exact test.
                    std::unordered_map<Fingerprint,std::uint64_t> profiles;
                    candidates((wa-za)/orbit_size, [&](Mask m) {
                        auto key = canonical(profile(m,za));
                        profiles.try_emplace(key.hash, std::uint64_t(m) | (std::uint64_t(key.shift) << upper_bit));
                        return false;
                    });
                    std::cerr << q << ' ' << d << " indexed " << profiles.size() << " fingerprints\n";
                    if (candidates((wb-zb)/orbit_size, [&](Mask m) {
                        Profile target = profile(m,zb);
                        for (int k = 0; k < length; ++k)
                            target[k] = wa+wb-(q-(k%2 ? -1 : 1))/2-target[k];
                        auto key = canonical(target);
                        auto it = profiles.find(key.hash);
                        if (it == profiles.end()) return false;
                        int offset = (key.shift-int(it->second >> upper_bit)+d)%d;
                        Word left = expand(rotate(Mask(it->second)&limit,offset),za);
                        Word right = expand(m,zb);
                        if (!check(left,right)) return false;
                        std::cout << q << ' ' << d << ' ' << decimal(left,q) << ' ' << decimal(right,q) << std::endl;
                        return true;
                    })) return true;
                }
            }
        }
        return false;
    }
};

int main(int argc, char** argv) {
    if (argc != 3) throw std::runtime_error("usage: paley-extended q index");
    int q = std::stoi(argv[1]), d = std::stoi(argv[2]);
    if (q < 5 || q > MAX_Q || q % 4 != 1 || d < 2 ||
        d > MAX_INDEX || d % 2 || (q-1) % d)
        throw std::runtime_error("unsupported q or index");
    return Search(q,d).run() ? 0 : 1;
}
