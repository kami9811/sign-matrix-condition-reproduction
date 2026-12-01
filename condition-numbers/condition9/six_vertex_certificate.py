"""Check that a qualifying order-nine Gram graph cannot contain an induced P3."""

from fractions import Fraction
from itertools import combinations

ORDER = 6
DENOMINATOR = 128
# Every order-six Gram candidate has |eigenvalue| <= 9 + 5*3 = 24.
SPECTRAL_BOUND = 25 * DENOMINATOR


def positive_definite(gram, shift, sign):
    """Use leading Bareiss pivots to check sign*(128*gram-shift*I) > 0."""
    matrix = [
        [
            sign * (DENOMINATOR * entry - (shift if i == j else 0))
            for j, entry in enumerate(row)
        ]
        for i, row in enumerate(gram)
    ]
    previous = 1
    for k in range(ORDER):
        pivot = matrix[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, ORDER):
            for j in range(k + 1, ORDER):
                numerator = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j]
                matrix[i][j], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = pivot
    return True


def first_false(predicate):
    """Return the first false grid point, given true at zero and false at 25."""
    low, high = 0, SPECTRAL_BOUND
    while high - low > 1:
        middle = (low + high) // 2
        if predicate(middle):
            low = middle
        else:
            high = middle
    return high


def verify():
    # The three fixed entries induce path 0-1-2. All other edges may vary.
    fixed = {(0, 1): -3, (0, 2): 1, (1, 2): -3}
    free = [pair for pair in combinations(range(ORDER), 2) if pair not in fixed]
    nonpositive = 0
    least_certified_ratio = None
    for mask in range(1 << len(free)):
        gram = [[9 if i == j else 1 for j in range(ORDER)] for i in range(ORDER)]
        for (i, j), entry in fixed.items():
            gram[i][j] = gram[j][i] = entry
        for bit, (i, j) in enumerate(free):
            if mask & (1 << bit):
                gram[i][j] = gram[j][i] = -3

        if not positive_definite(gram, 0, 1):
            nonpositive += 1
            continue
        # Each endpoint bounds the corresponding extremal eigenvalue on
        # the correct side, including equality on the grid.
        upper_min = first_false(lambda shift: positive_definite(gram, shift, 1))
        reflected_lower_max = first_false(
            lambda reflected: positive_definite(gram, SPECTRAL_BOUND - reflected, -1)
        )
        lower_max = SPECTRAL_BOUND - reflected_lower_max
        # lower_max / upper_min > (21 + sqrt(41)) / 8.
        left = 8 * lower_max - 21 * upper_min
        if left <= 0 or left**2 <= 41 * upper_min**2:
            raise AssertionError((mask, lower_max, upper_min))
        ratio = Fraction(lower_max, upper_min)
        if least_certified_ratio is None or ratio < least_certified_ratio:
            least_certified_ratio = ratio

    print("Fixed-P3 six-vertex completions:", 1 << len(free))
    print("Non-positive-definite completions:", nonpositive)
    print("Positive-definite completions rejected by ratio:", (1 << len(free)) - nonpositive)
    print("Least certified Gram eigenvalue ratio:", least_certified_ratio)


if __name__ == "__main__":
    verify()
