"""Experimental gap-1-or-2 variant of Erdős 357. Python 3, no dependencies.

python3 search.py 120 > values.csv
Each row gives n, the maximum length in [1,n], and one attaining sequence.
"""
import csv
import sys
from itertools import accumulate, combinations


def table(limit):
    # First record an optimum with each exact last element.
    best = [()] * (limit + 1)

    def extend(seq, suffixes, seen):
        last = seq[-1]
        if len(seq) > len(best[last]):
            best[last] = seq
        for x in (last + 1, last + 2):
            if x > limit:
                break
            # Bit s denotes a sum s. The new blocks are the singleton x
            # and each former suffix extended by x. They differ by positivity.
            new = (suffixes | 1) << x
            if not new & seen:
                extend(seq + (x,), new, seen | new)

    for first in range(1, limit + 1):
        extend((first,), 1 << first, 1 << first)

    for n in range(1, limit + 1):
        if len(best[n - 1]) >= len(best[n]):
            best[n] = best[n - 1]
        seq = best[n]
        # Recheck the witness by a separate prefix-sum calculation.
        assert 1 <= seq[0] and seq[-1] <= n
        assert all(y - x in (1, 2) for x, y in zip(seq, seq[1:]))
        sums = {b - a for a, b in combinations([0, *accumulate(seq)], 2)}
        assert len(sums) == len(seq) * (len(seq) + 1) // 2
        yield n, len(seq), " ".join(map(str, seq))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("n", "length", "witness"))
    writer.writerows(table(int(sys.argv[1]) if len(sys.argv) > 1 else 120))
