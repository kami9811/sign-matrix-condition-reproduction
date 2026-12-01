"""Check the rational window margins and the ordinary equality block criterion."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys


def check_window():
    eta = F(1, 100)
    delta = F(3, 200)
    c_floor = F(227, 1000)
    e_cap = eta / 11
    tau_cap = F(26, 100)
    theta_cap = F(27, 100)
    assert (1 - (11 + eta) / 11**2) / 4 > c_floor
    assert e_cap < F(1, 1000)
    assert eta + e_cap / c_floor + e_cap**2 / (4 * c_floor) < delta
    assert eta + (1 + e_cap)**2 / (4 * c_floor) < 2
    assert delta + 1 / c_floor < 5
    assert (2 + delta) / c_floor < 9
    assert 6 - 9 * c_floor < 4 - delta
    assert delta / c_floor < tau_cap**2
    assert tau_cap + e_cap / (2 * c_floor) < theta_cap
    assert delta + 2 * tau_cap < 1
    assert eta + (1 + e_cap) * theta_cap + theta_cap**2 / 4 + 2 * theta_cap < 1
    print("Exact rational margins for the inflated spectral window passed.")


def transpose(mat):
    return list(map(list, zip(*mat)))


def multiply(a, b):
    cols = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def gram(mat):
    return multiply(mat, transpose(mat))


def parity_order(mat):
    return sorted(range(len(mat)), key=lambda i: mat[i].count(-1) % 2)


def core_signs(mat, m):
    g = gram(mat)
    assert all(g[i][j] == 0 for i in range(m) for j in range(m, 2 * m))
    signs = []
    for base in (0, m):
        core = [[g[base + i][base + j] // 2 - m * (i == j)
                 for j in range(m)] for i in range(m)]
        assert all(abs(core[i][j]) == (i != j) for i, j in product(range(m), repeat=2))
        square = gram(core)
        switch = [m * (j == 0) - square[0][j] for j in range(m)]
        assert all(abs(v) == 1 for v in switch)
        assert all(square[i][j] == m * (i == j) - switch[i] * switch[j]
                   for i, j in product(range(m), repeat=2))
        signs.extend(switch)
    return signs


def sign(value):
    assert value != 0
    return 1 if value > 0 else -1


def verify_witness(path):
    raw = path.read_text().splitlines()
    n = len(raw)
    assert n % 2 == 0 and all(len(row) == n and set(row) <= {"+", "-"} for row in raw)
    m = n // 2
    x = [[1 if c == "+" else -1 for c in row] for row in raw]
    rows = parity_order(x)
    cols = parity_order(transpose(x))
    x = [[x[i][j] for j in cols] for i in rows]
    left, right = core_signs(x, m), core_signs(transpose(x), m)
    x = [[left[i] * x[i][j] * right[j] for j in range(n)] for i in range(n)]

    def block(r, c):
        return [row[c * m:(c + 1) * m] for row in x[r * m:(r + 1) * m]]

    col_signs = [sign(sum(block(0, c)[0])) for c in range(2)]
    row_signs = [1, -sign(sum(block(1, 0)[0])) * col_signs[0]]
    quotient = [[row_signs[r] * col_signs[c] * sum(block(r, c)[0])
                 for c in range(2)] for r in range(2)]
    a, b = quotient[0]
    assert quotient == [[a, b], [-b, a]]
    assert a % 2 == b % 2 == 1 and a * a + b * b == 2 * m
    k, ell = (m - a) // 2, (m - b) // 2

    coded = []
    for r, c in product(range(2), repeat=2):
        signed = row_signs[r] * col_signs[c] * (-1 if r > c else 1)
        matrix = [[(1 - signed * v) // 2 for v in row] for row in block(r, c)]
        degree = k if r == c else ell
        assert all(sum(row) == degree for row in matrix + transpose(matrix))
        coded.append(matrix)
    aa, bb, cc, dd = coded
    assert multiply(aa, transpose(cc)) == multiply(bb, transpose(dd))
    assert multiply(transpose(aa), bb) == multiply(transpose(cc), dd)
    for u, v in ((aa, bb), (cc, dd), (transpose(aa), transpose(cc)),
                 (transpose(bb), transpose(dd))):
        gu, gv = gram(u), gram(v)
        graph = [[((m - 1) // 2) * (i == j) + (m + 1 - a - b) // 2 - gu[i][j] - gv[i][j]
                  for j in range(m)] for i in range(m)]
        assert all(graph[i][j] in (0, 1) and (i != j or graph[i][j] == 0)
                   for i, j in product(range(m), repeat=2))
        seidel = [[int(i != j) - 2 * graph[i][j] for j in range(m)] for i in range(m)]
        square = gram(seidel)
        assert all(square[i][j] == m * (i == j) - 1
                   for i, j in product(range(m), repeat=2))
    print(f"Order {n}: quotient magnitudes {a}, {b}; four conference adjacencies verified.")


if __name__ == "__main__":
    check_window()
    parent = Path(__file__).resolve().parent.parent
    files = list(map(Path, sys.argv[1:])) or [
        parent / "condition26" / "witness.txt",
        parent / "condition50" / "witness.txt",
    ]
    for path in files:
        verify_witness(path)
