"""General (J, C) parameter recovery shape grid and information-matrix blocking."""
import itertools


def shapes():
    return [(j, c, nr, int(nr * ratio)) for j, c, nr, ratio in itertools.product(
        (3, 5, 10, 20), (4, 5, 6, 7), (200, 1000), (0.5, 1, 2))]


def information_blocks(p, max_elements=96):
    blocks = []
    batch = []
    left = max_elements
    for i in range(p):
        start = 0
        while start <= i:
            stop = min(i + 1, start + left)
            batch.append((i, start, stop))
            left -= stop - start
            start = stop
            if not left:
                blocks.append(batch)
                batch, left = [], max_elements
    if batch:
        blocks.append(batch)
    return blocks
