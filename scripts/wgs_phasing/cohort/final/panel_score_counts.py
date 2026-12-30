"""Pairwise phase continuity on the exact same eligible SNPs in one contig."""

from bisect import bisect_right

BANDS = ((1, 1000), (1001, 10000), (10001, 100000), (100001, 500000), (500001, 5000000))


def _counts(positions, totals):
    """Accumulate unordered pairs at positive separations, inclusive of each upper bound."""
    if len(positions) < 2:
        return
    for i, pos in enumerate(positions):
        left = i + 1
        if left == len(positions):
            break
        if positions[left] == pos:
            left = bisect_right(positions, pos, left)
        for j, (_, high) in enumerate(BANDS):
            right = bisect_right(positions, pos + high, left)
            totals[j] += right - left
            if right == len(positions):
                break
            left = right
