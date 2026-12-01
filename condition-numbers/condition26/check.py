"""Build and verify an exact order-26 condition-number witness."""

from itertools import product
from pathlib import Path
import sys

P = 13
A_SUPPORT = {6, 8, 11, 12}
B_SUPPORT = {0, 1, 2, 3, 6, 10}


def circulant(support):
    return [[1 - 2 * ((j - i) % P in support) for j in range(P)]
            for i in range(P)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def construct():
    a, b = circulant(A_SUPPORT), circulant(B_SUPPORT)
    x = [r + s for r, s in zip(a, b)]
    x += [[-v for v in r] + list(s) for r, s in zip(zip(*b), zip(*a))]
    return x


def verify(x):
    squares = {i*i % P for i in range(1, P)}
    seidel = [[0 if i == j else (1 if (j-i) % P in squares else -1)
               for j in range(P)] for i in range(P)]
    assert all(sum(row) == 0 for row in seidel)
    for i, j in product(range(P), repeat=2):
        assert dot(seidel[i], seidel[j]) == P * (i == j) - 1

    assert len(x) == 2 * P
    assert all(len(row) == 2 * P and set(row) <= {-1, 1} for row in x)
    for i, j in product(range(2*P), repeat=2):
        expected = 2 * P * (i == j)
        if i // P == j // P:
            expected += 2 * seidel[i % P][j % P]
        assert dot(x[i], x[j]) == expected


def main():
    x = construct()
    verify(x)
    witness = Path(__file__).with_name("witness.txt")
    sign_lines = "\n".join("".join("+" if a == 1 else "-" for a in row)
                           for row in x) + "\n"
    if sys.argv[1:] == ["--write-witness"]:
        witness.write_text(sign_lines)
    else:
        assert witness.read_text() == sign_lines
    print("Both half-Gram blocks are 13I+S with S^2=13I-J.")
    print("Half-Gram eigenvalues are 13 (multiplicity 2) and 13 ± sqrt(13) (12 each).")


if __name__ == "__main__":
    main()
