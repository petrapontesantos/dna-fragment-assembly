"""Index the non-empty subsets of n vertices, ordered by size.

Smaller subsets always come first, so a dynamic programming table can be filled
row by row. A subset is a list of 0s and 1s, one per vertex.
"""
from itertools import combinations


def genallindex(n):
    """Subsets as integers, by size. The first n are the single vertices, in order."""
    masks = []
    for size in range(1, n + 1):
        for chosen in combinations(range(n), size):
            masks.append(sum(1 << (n - 1 - v) for v in chosen))
    return masks


def inverselist(masks):
    """Position of each subset in the list given by genallindex."""
    position = [0] * (len(masks) + 1)
    for i, mask in enumerate(masks):
        position[mask] = i
    return position


def convipl(masks, i, n):
    """Row index -> subset as a list of 0s and 1s."""
    return [(masks[i] >> (n - 1 - v)) & 1 for v in range(n)]


def convlpi(position, subset):
    """Subset as a list of 0s and 1s -> row index."""
    return position[int("".join(map(str, subset)), 2)]
