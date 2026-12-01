"""Find and verify Paley sign supports over small nonprime fields."""

from itertools import combinations
from pathlib import Path
import sys

from prime import popcount, weight_pairs

# Field elements are integers encoding coefficients from low to high in
# base p. The tuples are the lower coefficients of the monic modulus.
FIELDS = {
    49: (7, (1, 0)),
    81: (3, (2, 1, 0, 0)),
    121: (11, (1, 0)),
}
INDICES = {49: (12, 16), 81: (16, 20), 121: (20,)}


class Field:
    def __init__(self, q):
        self.q = q
        self.p, self.modulus = FIELDS[q]
        self.degree = len(self.modulus)
        self.powers = [self.p**i for i in range(self.degree)]
        self.digits = [tuple((x // b) % self.p for b in self.powers)
                       for x in range(q)]

    def encode(self, coefficients):
        return sum((c % self.p)*b for c, b in zip(coefficients, self.powers))

    def add(self, x, y):
        return self.encode(a+b for a, b in zip(self.digits[x], self.digits[y]))

    def mul(self, x, y):
        work = [0] * (2*self.degree-1)
        for i, a in enumerate(self.digits[x]):
            for j, b in enumerate(self.digits[y]):
                work[i+j] += a*b
        for i in range(len(work)-1, self.degree-1, -1):
            for j, c in enumerate(self.modulus):
                work[i-self.degree+j] -= work[i]*c
        return self.encode(work)

    def generator_powers(self):
        for g in range(2, self.q):
            powers = [1]
            x = g
            while x not in (0, 1) and len(powers) < self.q:
                powers.append(x)
                x = self.mul(x, g)
            if len(powers) == self.q-1:
                assert x == 1 and len(set(powers)) == self.q-1
                return g, powers
        raise ValueError("modulus did not produce a field")


def search(field, index):
    q = field.q
    assert (q-1) % index == 0 and index % 2 == 0
    _, powers = field.generator_powers()
    orbits = [powers[i::index] for i in range(index)]
    orbit_size = len(orbits[0])
    representatives = powers[:index]
    shifts = [0] + representatives
    translated = [tuple(sum(1 << field.add(x, s) for x in orbit)
                        for s in shifts) for orbit in orbits]
    zero_translate = tuple(1 << s for s in shifts)

    def candidates(weight):
        for zero in (0, 1):
            selected, extra = divmod(weight-zero, orbit_size)
            if extra:
                continue
            for chosen in combinations(translated, selected):
                words = tuple(sum(v) for v in zip(*chosen))
                if zero:
                    words = tuple(a | b for a, b in zip(words, zero_translate))
                word = words[0]
                yield word, tuple(popcount(word & w) for w in words[1:])

    for wa, wb in weight_pairs(q):
        left = {profile: word for word, profile in candidates(wa)}
        if not left:
            continue
        target = [wa+wb-(q-(1 if i % 2 == 0 else -1))//2
                  for i in range(index)]
        for word, profile in candidates(wb):
            partner = left.get(tuple(v-a for v, a in zip(target, profile)))
            if partner is not None:
                return partner, word


def check(field, pair):
    q = field.q
    squares = {field.mul(i, i) for i in range(1, q)}
    assert len(squares) == (q-1)//2
    characters = [0]+[1 if s in squares else -1 for s in range(1, q)]
    signs = [[1-2*((mask >> i) & 1) for i in range(q)] for mask in pair]
    for s in range(q):
        translated = [field.add(i, s) for i in range(q)]
        corr = sum(row[i]*row[j] for i, j in enumerate(translated) for row in signs)
        assert corr == (2*q if s == 0 else 2*characters[s]), (q, s, corr)
        character_corr = sum(characters[i]*characters[j] for i, j in enumerate(translated))
        assert character_corr == (q-1 if s == 0 else -1), (q, s, character_corr)


def main():
    if sys.argv[1:] == ["--verify"]:
        lines = Path(__file__).with_name("power-witnesses.tsv").read_text().splitlines()
        for line in lines:
            if not line.strip() or line.startswith("#"):
                continue
            q, index, a, b = map(int, line.split())
            f = Field(q)
            assert index in INDICES[q]
            f.generator_powers()
            check(f, (a, b))
            print(q, "verified", flush=True)
        return
    values = tuple(int(x) for x in sys.argv[1:]) or (49, 81)
    for q in values:
        f = Field(q)
        generator, _ = f.generator_powers()
        for index in INDICES[q]:
            pair = search(f, index)
            if pair:
                check(f, pair)
                print(q, index, *pair, "p", f.p, "modulus", f.modulus,
                      "generator", generator, flush=True)
                break
            print(q, index, "no match", flush=True)


if __name__ == "__main__":
    main()
