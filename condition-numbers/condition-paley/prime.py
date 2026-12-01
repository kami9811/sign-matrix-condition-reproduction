"""Search for sign circulants whose paired autocorrelation is twice the Paley character."""

from itertools import combinations
from math import isqrt
import sys

popcount = getattr(int, "bit_count", lambda n: bin(n).count("1"))


def field_orbits(q, index):
    for g in range(2, q):
        powers = [pow(g, i, q) for i in range(q - 1)]
        if len(set(powers)) == q - 1:
            break
    else:
        raise ValueError("expected a prime")
    return [powers[i::index] for i in range(index)]


def weight_pairs(q):
    pairs = []
    for a in range(1, isqrt(q) + 1, 2):
        b = isqrt(2*q - a*a)
        if a*a + b*b == 2*q:
            pairs.append(((q - a)//2, (q - b)//2))
    return pairs


def search(q, index):
    orbits = field_orbits(q, index)
    orbit_size = len(orbits[0])
    representatives = [orbit[0] for orbit in orbits]
    masks = [sum(1 << i for i in orbit) for orbit in orbits]
    squares = {i*i % q for i in range(1, q)}
    full = (1 << q) - 1

    def candidates(weight):
        for zero in (0, 1):
            k, extra = divmod(weight - zero, orbit_size)
            if extra:
                continue
            for indices in combinations(range(index), k):
                word = zero + sum(masks[i] for i in indices)
                profile = tuple(popcount(word & (((word << s) & full) | (word >> (q - s))))
                                for s in representatives)
                yield word, profile

    for wa, wb in weight_pairs(q):
        profile_a = {p: word for word, p in candidates(wa)}
        if not profile_a:
            continue
        target = [wa + wb - (q - (1 if s in squares else -1))//2 for s in representatives]
        for word, p in candidates(wb):
            partner = profile_a.get(tuple(v - count for v, count in zip(target, p)))
            if partner is not None:
                return partner, word


def check(q, pair):
    # Directly compare all lags, independently of the multiplier reduction.
    signs = [[1 - 2*((word >> i) & 1) for i in range(q)] for word in pair]
    for s in range(q):
        got = sum(row[i] * row[(i+s) % q] for row in signs for i in range(q))
        wanted = 2*q if s == 0 else 2*(1 if pow(s, (q-1)//2, q) == 1 else -1)
        assert got == wanted, (q, s, got, wanted)


if __name__ == "__main__":
    max_index = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    max_prime = int(sys.argv[2]) if len(sys.argv) > 2 else 500
    for q in range(13, max_prime + 1, 4):
        if any(q % k == 0 for k in range(2, isqrt(q) + 1)):
            continue
        for index in range(2, min(max_index, q - 1) + 1, 2):
            if (q-1) % index:
                continue
            pair = search(q, index)
            if pair is not None:
                check(q, pair)
                print(q, index, *pair, flush=True)
                break
