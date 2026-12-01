"""Verify the exact order-11 reduction to simple graphs."""

from fractions import Fraction


def rayleigh(gram, vector):
    numerator = sum(
        gram[i][j] * left * right
        for i, left in enumerate(vector) for j, right in enumerate(vector)
    )
    return Fraction(numerator, sum(value ** 2 for value in vector))


def check(gram, low, high, expected_low, expected_high):
    lower = rayleigh(gram, low)
    upper = rayleigh(gram, high)
    assert (lower, upper) == (expected_low, expected_high)
    assert 8 * upper > 25 * lower


def main():
    triples = [
        (-5, -5, (-1, -1, -1), (0, -1, 1), 1, 16),
        (-5, -1, (-1, -1, -1), (-1, 1, 1), Fraction(11, 3), 17),
        (-5, 3, (-1, -1, 0), (-1, 1, 1), 6, Fraction(59, 3)),
        (3, 3, (-1, -1, 1), (-1, 1, 0), Fraction(11, 3), 16),
    ]
    for a, b, low, high, expected_low, expected_high in triples:
        gram = [[11, -5, a], [-5, 11, b], [a, b, 11]]
        check(gram, low, high, expected_low, expected_high)
    quadruples = [
        (-5, (0, -1, 1, 1), (-1, 1, 1, 0), Fraction(11, 3), 17),
        (-1, (-1, -2, 1, 1), (-2, 2, 1, 1), 5, 18),
        (3, (-1, -1, 0, 0), (-1, 1, 1, 1), 6, 19),
    ]
    for c, low, high, expected_low, expected_high in quadruples:
        gram = [[11, -5, -1, -1], [-5, 11, 3, 3], [-1, 3, 11, c], [-1, 3, c, 11]]
        check(gram, low, high, expected_low, expected_high)
    assert Fraction(22, 25) * (Fraction(75, 4) - Fraction(128, 25)) < 14
    assert 73 > Fraction(41, 5) ** 2
    assert Fraction(16, 4) > Fraction(25, 8)
    assert 33 ** 2 * 28 > 170 ** 2
    print("n=11: all seven Rayleigh exclusions and compression bound verified")


if __name__ == "__main__":
    main()
