"""Enumerate order-nine sign factors of the four-edge matching Gram matrix."""

from itertools import permutations, product

ORDER = 9
EDGES = ((0, 5), (1, 6), (2, 7), (3, 8))
POPCOUNT = [bin(i).count("1") for i in range(1 << ORDER)]
FULL = (1 << ORDER) - 1
DISTANCE = [[4] * ORDER for _ in range(ORDER)]
for i in range(ORDER):
    DISTANCE[i][i] = 0
for i, j in EDGES:
    DISTANCE[i][j] = DISTANCE[j][i] = 6


def rows_up_to_column_permutation(rows, blocks):
    """Generate one extension for every choice of negatives in each column block."""
    if len(rows) == ORDER:
        yield rows
        return

    index = len(rows)
    candidates = [
        [sum(1 << column for column in block[:count]) for count in range(len(block) + 1)]
        for block in blocks
    ]
    for selection in product(*candidates):
        mask = sum(selection)
        if any(POPCOUNT[mask ^ previous] != DISTANCE[index][j]
               for j, previous in enumerate(rows)):
            continue
        next_blocks = [
            subblock
            for block in blocks
            for subblock in (
                tuple(c for c in block if mask & (1 << c)),
                tuple(c for c in block if not mask & (1 << c)),
            )
            if subblock
        ]
        yield from rows_up_to_column_permutation(rows + (mask,), next_blocks)


def graph_automorphisms():
    for edge_permutation in permutations(EDGES):
        for swap in product((False, True), repeat=len(EDGES)):
            perm = list(range(ORDER))
            for (i, j), (a, b), swap_edge in zip(EDGES, edge_permutation, swap):
                perm[i], perm[j] = (b, a) if swap_edge else (a, b)
            yield tuple(perm)


def columns(rows):
    return tuple(sorted(sum(((row >> c) & 1) << r for r, row in enumerate(rows))
                        for c in range(ORDER)))


def permute_and_normalize_rows(rows, permutation):
    base = rows[permutation[0]]
    return tuple(rows[i] ^ base for i in permutation)


def verify():
    solutions = list(rows_up_to_column_permutation((0,), [tuple(range(ORDER))]))
    group = tuple(graph_automorphisms())
    unseen = {columns(rows): rows for rows in solutions}
    assert len(unseen) == len(solutions)
    orbit_sizes = []
    while unseen:
        rows = next(iter(unseen.values()))
        orbit = {columns(permute_and_normalize_rows(rows, perm)) for perm in group}
        for key in orbit:
            del unseen[key]
        orbit_sizes.append(len(orbit))
    print("Column-permutation classes with fixed Gram and first row positive:", len(solutions))
    print("Matching graph automorphisms:", len(group))
    print("Signed row/column-permutation orbit sizes:", sorted(orbit_sizes))
    print("Representative row masks:", *solutions[0])


if __name__ == "__main__":
    verify()
