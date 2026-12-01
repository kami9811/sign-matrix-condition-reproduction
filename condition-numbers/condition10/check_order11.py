"""Exhaustively check the order-11 Gram candidates with integer arithmetic."""

from collections import Counter
from itertools import combinations
from math import isqrt
from pathlib import Path

from verify import characteristic_polynomial, multiply, polynomial_from_roots


ORDER = 11
NORMALIZING_SQUARE = 1 << (2 * (ORDER - 1))


def graphs_from_graph6(path):
    lines = path.read_text().splitlines()
    assert len(lines) == len(set(lines)) == 5088
    for line in lines:
        assert len(line) == 11 and ord(line[0]) - 63 == ORDER
        bits = [(ord(c) - 63) >> k & 1 for c in line[1:] for k in range(5, -1, -1)]
        assert not any(bits[55:])
        # graph6 writes (0,1),(0,2),(1,2),(0,3),... rather than lexicographic pairs.
        edges = tuple(
            edge for edge, bit in zip(
                ((i, j) for i in range(ORDER) for j in range(i)), bits
            ) if bit
        )
        yield line, edges


def has_induced_square(edges):
    adjacent = [set() for _ in range(ORDER)]
    for i, j in edges:
        adjacent[i].add(j)
        adjacent[j].add(i)
    for i, j in combinations(range(ORDER), 2):
        if j in adjacent[i]:
            continue
        # Nonadjacent i, j are opposite in an induced square precisely
        # when two of their common neighbors are nonadjacent.
        if any(b not in adjacent[a] for a, b in combinations(adjacent[i] & adjacent[j], 2)):
            return True
    return False


def partitions(total, minimum=1):
    if total == 0:
        yield ()
    for part in range(minimum, total + 1):
        for rest in partitions(total - part, part):
            yield (part,) + rest


def cluster_graph(parts):
    offset = 0
    edges = []
    for part in parts:
        edges.extend(combinations(range(offset, offset + part), 2))
        offset += part
    return edges


def gram_from_edges(edges):
    gram = [[11 if i == j else -1 for j in range(ORDER)] for i in range(ORDER)]
    for i, j in edges:
        gram[i][j] = gram[j][i] = 3
    return gram


def inertia_test(matrix):
    """Return positive, semidefinite, or indefinite and last exact elimination pivot."""
    a = [row[:] for row in matrix]
    n = len(a)
    previous = 1
    singular = False
    for i in range(n):
        pivot = a[i][i]
        if pivot < 0:
            return "indefinite", pivot
        if pivot == 0:
            if any(a[i][j] for j in range(i + 1, n)):
                return "indefinite", pivot
            singular = True
            continue
        for j in range(i + 1, n):
            for k in range(j, n):
                numerator = pivot * a[j][k] - a[i][j] * a[i][k]
                entry, remainder = divmod(numerator, previous)
                assert remainder == 0
                a[j][k] = entry
        previous = pivot
    return ("semidefinite", 0) if singular else ("positive", previous)


def ratio_test(gram, numerator=25, denominator=8):
    order = len(gram)
    matrix = [
        [
            (numerator * gram[j][l] if i == k else 0) -
            (denominator * gram[i][k] if j == l else 0)
            for k in range(order) for l in range(order)
        ]
        for i in range(order) for j in range(order)
    ]
    return inertia_test(matrix)[0]


def check(name, edges, stats):
    stats["graphs"] += 1
    gram = gram_from_edges(edges)
    kind, determinant = inertia_test(gram)
    if kind != "positive":
        return
    stats["positive"] += 1
    d, remainder = divmod(determinant, NORMALIZING_SQUARE)
    if remainder or isqrt(d) ** 2 != d:
        return
    stats["square"] += 1
    ratio_type = ratio_test(gram)
    stats[f"ratio_{ratio_type}"] += 1
    if ratio_type != "indefinite":
        print(f"{name}: normdet={isqrt(d)} edges={len(edges)} ratio-test={ratio_type}")


def check_witness():
    negative_masks = [0, 15, 51, 60, 85, 474, 1626, 742, 1382, 873, 1257]
    witness = [
        [-1 if mask >> j & 1 else 1 for j in range(ORDER)]
        for mask in negative_masks
    ]
    gram = multiply(witness, list(zip(*witness)))
    assert gram == gram_from_edges(cluster_graph((5, 2, 2, 2)))
    roots = [8] * 8 + [16, 16, 25]
    assert characteristic_polynomial(gram) == polynomial_from_roots(roots)
    print(f"witness Gram eigenvalues = {roots}")


def main():
    path = Path(__file__).with_name("order11-graphs.g6")
    stats = Counter()
    for name, edges in graphs_from_graph6(path):
        if not has_induced_square(edges):
            check(name, edges, stats)
    print("filtered graph list", dict(stats))
    assert stats["square"] == stats["ratio_indefinite"]
    stats = Counter()
    for parts in partitions(ORDER):
        if max(parts) >= 4:
            check(str(parts), cluster_graph(parts), stats)
    print("cluster graphs containing a K4", dict(stats))
    assert stats["square"] == stats["ratio_indefinite"] + stats["ratio_semidefinite"]
    assert stats["ratio_semidefinite"] == 1
    check_witness()


if __name__ == "__main__":
    main()
