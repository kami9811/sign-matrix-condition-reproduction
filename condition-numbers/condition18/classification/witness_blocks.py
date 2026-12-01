"""Encode the affine witness and its transpose in normalized block form."""

import sys
from pathlib import Path


def transpose(block):
    return tuple(sum(((block[i] >> j) & 1) << i for i in range(9)) for j in range(9))


def blocks(matrix):
    for row_block, col_block in ((0, 0), (0, 1), (1, 0), (1, 1)):
        sign = -1 if (row_block, col_block) == (1, 0) else 1
        yield tuple(
            sum((matrix[9 * row_block + i][9 * col_block + j] != sign) << j
                for j in range(9))
            for i in range(9)
        )


if __name__ == "__main__":
    matrix = [list(map(int, line.split())) for line in Path(sys.argv[1]).read_text().splitlines()]
    assert len(matrix) == 18
    assert all(len(row) == 18 and set(row) <= {-1, 1} for row in matrix)
    a, b, c, d = blocks(matrix)
    assert (transpose(b), transpose(a)) == (c, d)
    for query in ((a, b, c, d), (transpose(a), transpose(c), transpose(b), transpose(d))):
        for block in query:
            print(*block)
