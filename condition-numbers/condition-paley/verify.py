"""Check certificates using elementary field arithmetic, without the discovery search."""
from math import isqrt
from pathlib import Path

for line in Path(__file__).with_name("witnesses.tsv").read_text().splitlines():
    if not line or line.startswith("#"):
        continue
    q, _, first, second = map(int, line.split())
    assert q % 4 == 1 and q >= 13 and all(q % divisor for divisor in range(2, isqrt(q) + 1))
    assert isqrt(q+1)**2 != q+1
    squares = {i*i % q for i in range(1, q)}
    character = [0] + [1 if i in squares else -1 for i in range(1, q)]
    assert sum(character) == 0 and all(character[s] == character[-s] for s in range(q))
    assert 0 <= max(first, second) < 1 << q
    sequences = [[1 - 2*((word >> i) & 1) for i in range(q)] for word in (first, second)]
    for s in range(q):
        # These are all entries of C² and of PPᵀ+QQᵀ up to translation.
        core_square = sum(character[j] * character[(j-s) % q] for j in range(q))
        assert core_square == q*int(not s) - 1
        gram = sum(row[j] * row[(j-s) % q] for row in sequences for j in range(q))
        assert gram == 2*(q*int(not s) + character[s])
    print(f"order {2*q}: both Gram blocks 2({q}I+C), C²={q}I−J")
