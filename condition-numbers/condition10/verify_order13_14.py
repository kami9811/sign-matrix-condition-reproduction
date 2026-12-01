"""Exact witness and lower-bound checks for orders 13 and 14."""

from fractions import Fraction
from itertools import combinations, permutations, product

from check_order11 import ratio_test
from verify import characteristic_polynomial, multiply, polynomial_from_roots
from verify_order11_reduction import rayleigh


def gram_matrix(witness):
    return multiply(witness, list(zip(*witness)))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_order13():
    order = 13
    # First nonzero coordinate 1 chooses one vector in each projective point.
    representatives = [
        vector for vector in product(range(3), repeat=3)
        if any(vector) and next(value for value in vector if value) == 1
    ]
    assert len(representatives) == order
    witness = [
        [-1 if dot(line, point) % 3 == 0 else 1 for point in representatives]
        for line in representatives
    ]
    gram = gram_matrix(witness)
    assert gram == [[order if i == j else 1 for j in range(order)] for i in range(order)]
    roots = [12] * 12 + [25]
    assert characteristic_polynomial(gram) == polynomial_from_roots(roots)

    threshold = Fraction(25, 12)
    assert Fraction(18, 8) > threshold
    assert Fraction(16, 7) > threshold
    assert 37 ** 2 * 28 > 182 ** 2
    assert Fraction(20, 8) > threshold
    path = [[13 if i == j else -3 if abs(i - j) == 1 else 1 for j in range(5)] for i in range(5)]
    low = rayleigh(path, (-1, -1, 0, 1, 1))
    high = rayleigh(path, (1, -1, 1, -1, 1))
    assert (low, high) == (8, Fraction(93, 5))
    assert high / low > threshold
    assert Fraction(16, 1) / Fraction(45, 7) > threshold
    assert 73 > (27 - 2 * Fraction(253, 13) / threshold) ** 2
    assert Fraction(277, 13) > 10 * threshold
    print(f"n=13: kappa^2 = {threshold}, Gram eigenvalues = {roots}")


def graph_orbit_representatives(order):
    """Find every simple graph up to relabeling by marking the whole orbit."""
    edges = list(combinations(range(order), 2))
    edge_indices = {edge: index for index, edge in enumerate(edges)}
    permuted_edges = [
        [1 << edge_indices[tuple(sorted((perm[i], perm[j])))] for i, j in edges]
        for perm in permutations(range(order))
    ]
    seen = set()
    for mask in range(1 << len(edges)):
        if mask in seen:
            continue
        yield tuple(edge for k, edge in enumerate(edges) if mask >> k & 1)
        selected = [k for k in range(len(edges)) if mask >> k & 1]
        seen.update(sum(mapping[k] for k in selected) for mapping in permuted_edges)


def check_order14():
    counts = {"indefinite": 0, "positive": 0, "semidefinite": 0}
    for negative_edges in graph_orbit_representatives(6):
        block = [[14 if i == j else 2 for j in range(7)] for i in range(7)]
        for i, j in negative_edges:
            block[i + 1][j + 1] = block[j + 1][i + 1] = -2
        kind = ratio_test(block, numerator=13, denominator=6)
        counts[kind] += 1
        assert kind == ("indefinite" if negative_edges else "semidefinite")
    assert counts == {"indefinite": 155, "positive": 0, "semidefinite": 1}

    size = 7
    a = [[-1 if (j - i) % size in {0, 1, 3} else 1 for j in range(size)] for i in range(size)]
    b = [[-1 if i == j else 1 for j in range(size)] for i in range(size)]
    witness = [row_a + row_b for row_a, row_b in zip(a, b)] + [
        [-value for value in row_b] + list(column_a)
        for row_b, column_a in zip(b, zip(*a))
    ]
    gram = gram_matrix(witness)
    assert gram == [
        [14 if i == j else 2 if i // size == j // size else 0 for j in range(14)]
        for i in range(14)
    ]
    roots = [12] * 12 + [26, 26]
    assert characteristic_polynomial(gram) == polynomial_from_roots(roots)
    assert Fraction(20, 8) > Fraction(13, 6)
    assert Fraction(26, 10) > Fraction(13, 6)
    print(f"n=14: kappa^2 = 13/6, Gram eigenvalues = {roots}, blocks = {counts}")


if __name__ == "__main__":
    check_order13()
    check_order14()
