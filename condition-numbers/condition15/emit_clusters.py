"""Emit all 15-vertex cluster graphs with a K4 in graph6 format."""


def partitions(total, minimum=1):
    if total == 0:
        yield ()
    for first in range(minimum, total + 1):
        for tail in partitions(total - first, first):
            yield (first,) + tail


def graph6(parts):
    components = [i for i, size in enumerate(parts) for _ in range(size)]
    bits = [int(components[i] == components[j]) for j in range(15) for i in range(j)]
    bits.extend([0] * (-len(bits) % 6))
    payload = "".join(
        chr(63 + sum(bit << (5 - k) for k, bit in enumerate(bits[i:i + 6])))
        for i in range(0, len(bits), 6)
    )
    return "N" + payload


if __name__ == "__main__":
    for shape in partitions(15):
        if max(shape) >= 4:
            print(graph6(shape))
