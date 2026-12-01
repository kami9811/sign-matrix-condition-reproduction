"""Enumerate two-coordinate quadratic-character templates over the listed prime fields."""

from itertools import combinations_with_replacement, product

import numpy as np


def test_prime(p):
    squares = {x * x % p for x in range(1, p)}
    nonsquare = next(x for x in range(2, p) if x not in squares)
    classes = np.array([0 if x == 0 else 1 if x in squares else 2 for x in range(p)])
    cells = 3 * classes[:, None] + classes[None, :]
    # An independent overall sign does not affect either autocorrelation.
    patterns = np.array([(1, *bits) for bits in product((1, -1), repeat=8)])
    arrays = patterns[:, cells]
    shifts = list(product((0, 1, nonsquare), repeat=2))[1:]
    profiles = np.array([
        (arrays * np.roll(arrays, shift, axis=(1, 2))).sum(axis=(1, 2))
        for shift in shifts
    ]).T
    row_sums = arrays.sum(axis=(1, 2))
    count = 0
    for i, j in combinations_with_replacement(range(len(arrays)), 2):
        if row_sums[i] ** 2 + row_sums[j] ** 2 != 2 * p ** 2:
            continue
        paired = profiles[i] + profiles[j]
        if not (np.abs(paired) == 2).all():
            continue
        seidel = np.concatenate(([0], paired // 2))[cells]
        # Translation symmetry and separate multiplication by squares in each
        # coordinate reduce all nonzero lags to these eight representatives.
        if all((seidel * np.roll(seidel, shift, axis=(0, 1))).sum() == -1 for shift in shifts):
            count += 1
    return count


if __name__ == "__main__":
    expected = {3: 1944, 5: 4, 7: 0, 11: 0, 13: 0, 17: 0, 19: 0,
                23: 0, 29: 0, 31: 0, 37: 0, 41: 0, 43: 0}
    for prime, expected_count in expected.items():
        count = test_prime(prime)
        if count != expected_count:
            raise ValueError((prime, count, expected_count))
        print(prime, count)
