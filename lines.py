"""Finite line counts. Python 3.10+ and the standard library only."""
from itertools import combinations
from fractions import Fraction


def run(m):
    r = 2**m - 1
    labels = range(1, r + 1)
    lines = {sum(1 << (x-1) for x in (a, b, a ^ b))
             for a, b in combinations(labels, 2)}
    assert len(lines) == r*(r-1)//6
    # Change of basis is transitive on nonzero linear forms.
    kernel = sum(1 << (x-1) for x in labels if x % 2 == 0)
    full = 2**r - 1
    masks = (full, kernel)
    best = [Fraction(0), Fraction(0)]
    tight = [0, 0]
    for wins in range(full+1):
        won = sum(wins & line == line for line in lines)
        for i, mask in enumerate(masks):
            errors = (wins & mask).bit_count()
            assert 3*won <= r*errors
            if errors:
                best[i] = max(best[i], Fraction(won, errors))
                tight[i] += 3*won == r*errors
    assert best == [Fraction(r-1, 6), Fraction(r, 3)]
    print(m, r, len(lines), full+1, *best, *tight)


if __name__ == '__main__':
    print("m R lines patterns max-ratio-zero max-ratio-nonzero tight-zero tight-nonzero")
    for dim in [2, 3, 4]:
        run(dim)
