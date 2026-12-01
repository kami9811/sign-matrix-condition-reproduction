"""Exact checks for the condition-number proofs for orders 6, 7, and 10."""

from fractions import Fraction


def multiply(left, right):
    return [
        [sum(x * y for x, y in zip(row, column)) for column in zip(*right)]
        for row in left
    ]


def characteristic_polynomial(matrix):
    """Return coefficients in descending degree via the trace identities."""
    order = len(matrix)
    power = matrix
    traces = []
    coefficients = [1]
    for degree in range(1, order + 1):
        traces.append(sum(power[i][i] for i in range(order)))
        numerator = -sum(
            coefficients[i] * traces[degree - 1 - i]
            for i in range(degree)
        )
        coefficient, remainder = divmod(numerator, degree)
        assert remainder == 0
        coefficients.append(coefficient)
        power = multiply(power, matrix)
    return coefficients


def polynomial_from_roots(roots):
    coefficients = [1]
    for root in roots:
        coefficients = [
            left - root * right
            for left, right in zip(coefficients + [0], [0] + coefficients)
        ]
    return coefficients


def block_witness(order):
    size = order // 2
    diagonal = [
        [1 if order == 6 or i != j else -1 for j in range(size)]
        for i in range(size)
    ]
    off_diagonal = [[-1 if i == j else 1 for j in range(size)] for i in range(size)]
    return [
        left + right for left, right in zip(diagonal, off_diagonal)
    ] + [
        [-value for value in left] + right
        for left, right in zip(off_diagonal, diagonal)
    ]


def check_witness(order, kappa_squared):
    size = order // 2
    witness = block_witness(order)
    assert all(value in (-1, 1) for row in witness for value in row)
    gram = multiply(witness, list(zip(*witness)))
    expected = [
        [order if i == j else 2 if i // size == j // size else 0 for j in range(order)]
        for i in range(order)
    ]
    assert gram == expected
    small, large = order - 2, 2 * order - 2
    roots = [small] * (order - 2) + [large] * 2
    assert characteristic_polynomial(gram) == polynomial_from_roots(roots)
    assert Fraction(large, small) == kappa_squared
    assert Fraction(order + 4, order - 4) > kappa_squared
    print(f"n={order}: kappa^2 = {kappa_squared}, Gram eigenvalues = {roots}")


def check_order_seven():
    positive_columns = [
        range(7), (0, 1, 2), (0, 1, 3), (0, 4, 5),
        (1, 4, 5), (2, 3, 4), (2, 3, 5),
    ]
    witness = [[1 if j in columns else -1 for j in range(7)] for columns in positive_columns]
    gram = multiply(witness, list(zip(*witness)))
    expected = [[7 if i == j else -1 for j in range(7)] for i in range(7)]
    for left, right in [(1, 2), (3, 4), (5, 6)]:
        expected[left][right] = expected[right][left] = 3
    assert gram == expected
    roots = [4, 4, 4, 4, 9, 12, 12]
    assert characteristic_polynomial(gram) == polynomial_from_roots(roots)
    assert Fraction(12, 4) == 3
    assert Fraction(7 + 5, 7 - 5) > 3
    assert Fraction(13, 4) > 3
    assert 4 * 73 > 13 ** 2
    assert Fraction(10, 3) > 3
    assert 4 * 1 - 12 < 0
    print(f"n=7: kappa^2 = 3, Gram eigenvalues = {roots}")


def main():
    check_witness(6, Fraction(5, 2))
    check_order_seven()
    check_witness(10, Fraction(9, 4))
    assert Fraction(8, 2) > Fraction(5, 2)
    assert Fraction(14, 6) > Fraction(9, 4)
    assert Fraction(12, 2) > Fraction(9, 4)
    assert Fraction(18, 6) > Fraction(9, 4)


if __name__ == "__main__":
    main()
