"""Verify a 50 by 50 sign witness using arithmetic on the additive group F_5^2."""

from itertools import product
from pathlib import Path
import sys

P = 5
POINTS = tuple(product(range(P), repeat=2))
M = len(POINTS)
A_SUPPORT = {
    (0, 0), (0, 1), (1, 0), (1, 2), (1, 4),
    (2, 1), (2, 2), (3, 2), (3, 4), (4, 0),
}
B_SUPPORT = {
    (0, 0), (0, 1), (0, 3), (0, 4), (1, 0),
    (1, 2), (2, 0), (2, 1), (2, 2), (3, 0),
}


def subtract(x, y):
    return ((x[0]-y[0]) % P, (x[1]-y[1]) % P)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def circulant(support):
    return [[1 - 2*(subtract(y, x) in support) for y in POINTS]
            for x in POINTS]


def seidel_entry(x, y):
    if x == y:
        return 0
    a, b = subtract(y, x)
    return 1 if a == 0 or b == 0 or a == b else -1


def construct():
    a, b = circulant(A_SUPPORT), circulant(B_SUPPORT)
    top = [r + s for r, s in zip(a, b)]
    bottom = [[-v for v in r] + list(s) for r, s in zip(zip(*b), zip(*a))]
    return top + bottom


def verify(x):
    s = [[seidel_entry(a, b) for b in POINTS] for a in POINTS]
    assert all(sum(row) == 0 for row in s)
    for i, j in product(range(M), repeat=2):
        assert dot(s[i], s[j]) == M*(i == j)-1

    assert len(x) == 2*M and all(len(row) == 2*M and set(row) <= {-1, 1} for row in x)
    for i, j in product(range(2*M), repeat=2):
        expected = 2*M*(i == j)
        if i//M == j//M:
            expected += 2*s[i % M][j % M]
        assert dot(x[i], x[j]) == expected


def main():
    x = construct()
    verify(x)
    target = Path(__file__).with_name("witness.txt")
    signs = "\n".join("".join("+" if v == 1 else "-" for v in row) for row in x) + "\n"
    if sys.argv[1:] == ["--write-witness"]:
        target.write_text(signs)
    else:
        assert target.read_text() == signs
    print("Two half-Gram blocks 25I+S with S²=25I−J and S1=0.")
    print("Half-Gram spectrum: 20 (24 times), 25 (twice), 30 (24 times).")
    print("Condition number squared: 3/2.")


if __name__ == "__main__":
    main()
