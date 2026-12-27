"""Finite checks for simultaneous.md. Python 3.10+, standard library."""
from collections import Counter
from itertools import product
from random import Random

from repair import bits, profile, tournament


def check_instance(losses, n):
    table = profile(losses, n)
    missing = [w for w, (g, _) in table.items() if not g]
    if not 1 <= len(missing) <= 3:
        return Counter()

    def move(w, x):
        y, = (a for a in bits(w) if losses[x] & a)
        return (w, x, y)

    pools = [[move(w, x) for x in bits(table[w][1])] for w in missing]
    options = [item for pool in pools for item in pool]
    # Enumerate forbidden events as sets of simultaneous option choices.
    first, second = set(), set()
    for a in options:
        w, x, y = a
        for b in options:
            v, z, t = b
            if v != w and z & w and x == t:
                first.add(frozenset((a, b)))
    h, j = Counter(), Counter()
    for test, (good, _) in table.items():
        s = good.bit_count()
        if not s:
            continue
        attacks = []
        for winner in bits(good):
            moves = [a for a in options if a[2] == winner and a[1] & test]
            attacks.append(moves)
            h[test] += len(moves)
            for w, x, y in moves:
                j[w, s] += 1
        if s <= len(missing):
            for prescribed in product(*attacks):
                if len({a[0] for a in prescribed}) == s:
                    second.add(frozenset(prescribed))
    assert sum(h.values()) == sum(j.values())
    result = Counter(examples=1, first=len(first), second=len(second),
                     multiple=sum(len(event) > 1 for event in second))
    for selection in product(*pools):
        bad1 = any(event.issubset(selection) for event in first)
        bad2 = any(event.issubset(selection) for event in second)
        changed = losses.copy()
        for x, y in {(x, y) for w, x, y in selection}:
            changed[x] ^= y
            changed[y] ^= x
        final = profile(changed, n)
        assert bad1 == any(not (final[w][0] & x) for w, x, _ in selection)
        assert bad2 == any(g and not (g & final[test][0])
                           for test, (g, _) in table.items())
        ok = all(g for g, _ in final.values())
        if not (bad1 or bad2):
            assert ok
            result['avoiding'] += 1
        result['tested'] += 1
        result['failed'] += int(not ok)
    return result


if __name__ == '__main__':
    rng = Random(902)
    total = Counter()
    for _ in range(600):
        total += check_instance(tournament(19, rng), 2)
    assert total['multiple'] > 0 and total['first'] > 0
    assert total['failed'] > 0 and total['avoiding'] > 0
    print('n=2 M=19 seed=902 draws=600 with 1 to 3 uncovered tests')
    for key in sorted(total):
        print(key, total[key])
