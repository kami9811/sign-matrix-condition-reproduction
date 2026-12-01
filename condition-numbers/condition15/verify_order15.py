"""Check order-15 local exclusions, survivors, and exact equality witness."""

from fractions import Fraction
from pathlib import Path
import sys

from emit_clusters import graph6

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "condition10"))

from check_order11 import inertia_test, ratio_test
from verify import characteristic_polynomial, multiply, polynomial_from_roots
from verify_order11_reduction import rayleigh


def test_local_exclusions():
    triplets = [
        (-5, -5, (-1, -1, -1), (0, -1, 1)),
        (-5, -1, (-1, -1, -1), (-1, 1, 1)),
        (-5, 3, (-1, -1, 0), (-1, 1, 1)),
        (3, 3, (-1, -1, 1), (-1, 1, 0)),
    ]
    for a, b, low, high in triplets:
        gram = [[15, -5, a], [-5, 15, b], [a, b, 15]]
        assert 3 * rayleigh(gram, high) > 7 * rayleigh(gram, low)

    quadruplets = [
        (-5, (0, -1, 1, 1), (1, -1, 0, -1)),
        (-1, (-1, -2, 1, 1), (2, -2, -1, -1)),
        (3, (-2, -2, 0, 1), (2, -2, -2, -2)),
    ]
    for c, low, high in quadruplets:
        gram = [[15, -5, -1, -1], [-5, 15, 3, 3], [-1, 3, 15, c], [-1, 3, c, 15]]
        assert 3 * rayleigh(gram, high) > 7 * rayleigh(gram, low)

    assert Fraction(10, 7) * (Fraction(70, 3) - Fraction(60, 7)) < 22
    assert Fraction(22, 8) > Fraction(7, 3)
    assert 59 ** 2 < 7 ** 2 * 73
    assert 28 > 5 ** 2
    assert 10 ** 2 * 153 > 108 ** 2
    assert Fraction(20, 8) > Fraction(7, 3)
    assert 27 <= (Fraction(300, 7) - 14) * Fraction(15, 16) < 28


def witness():
    """Smith–Cohn matrix from Orrick, section 5.2.2, verified below."""
    def signs(rows):
        return [[1 if entry == "+" else -1 for entry in row] for row in rows.split()]

    a = signs("---- -+-- --+- ---+")
    b = signs("+--- --++ -+-+ -++-")
    c = signs("-+++ ++++ ++++ ++++")
    d = signs("--- +-- -+- --+")
    e = signs("-+-- --+- ---+")
    j = signs("+++ +++ +++")
    blocks = ((a, b, c, d), (c, a, b, d), (b, c, a, d), (e, e, e, j))
    return [
        [value for row in rows for value in row]
        for block_row in blocks for rows in zip(*block_row)
    ]


def main(directory):
    test_local_exclusions()
    assert not (directory / "clawfree-survivors.txt").read_text().splitlines()
    assert not (directory / "trianglefree-survivors.txt").read_text().splitlines()
    line, = (directory / "cluster-survivors.txt").read_text().splitlines()
    label, normalized_det = line.split()
    assert label == graph6((3, 4, 4, 4))
    assert int(normalized_det) == 25515

    matrix = witness()
    gram = multiply(matrix, list(zip(*matrix)))
    assert gram == [[15 if i == j else 3 if i // 4 == j // 4 else -1 for j in range(15)] for i in range(15)]
    roots = [12] * 12 + [25, 28, 28]
    assert characteristic_polynomial(gram) == polynomial_from_roots(roots)
    kind, determinant = inertia_test(gram)
    assert (kind, determinant) == ("positive", (25515 * 2 ** 14) ** 2)
    assert ratio_test(gram, numerator=7, denominator=3) == "semidefinite"
    print(f"n=15: kappa^2 = 7/3, normalized sign determinant = {normalized_det}, Gram eigenvalues = {roots}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE)
