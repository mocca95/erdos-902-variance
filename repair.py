"""Finite tests of simultaneous repairs, using only the Python standard library."""
from fractions import Fraction
from itertools import combinations, product
from math import comb
from random import Random


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def tournament(size, rng):
    losses = {1 << j: 0 for j in range(size)}
    for a, b in combinations(losses, 2):
        winner, loser = (a, b) if rng.getrandbits(1) else (b, a)
        losses[loser] |= winner
    return losses


def profile(losses, n):
    """For each target set, return the masks of winners and of players losing at most once."""
    full = sum(losses)
    result = {}
    for players in combinations(losses, n):
        target = sum(players)
        good = almost = full ^ target
        for y in players:
            almost = good | (almost & losses[y])
            good &= losses[y]
        result[target] = (good, almost)
    return result


def threats(profile, empty, active):
    def assign(xs, used):
        if not xs:
            return True
        x, *others = xs
        return any(w not in used and x & w and assign(others, used | {w})
                   for w in adjacent)

    threatened = []
    for target, (good, _) in profile.items():
        if good.bit_count() > len(empty):
            continue
        adjacent = [w for w in empty if w & good and target & active[w]]
        if len(adjacent) >= good.bit_count() and assign(list(bits(good)), set()):
            threatened.append(target)
    return threatened


def candidates(profile, lists=None):
    """Optional masks in lists restrict the allowed candidates of each uncovered set."""
    empty = [w for w, (g, _) in profile.items() if not g]
    active = {w: g or near for w, (g, near) in profile.items()}
    if lists is not None:
        for w in empty:
            assert not lists[w] & ~active[w]
            active[w] = lists[w]
    danger = threats(profile, empty, active)
    result = []
    for w in empty:
        mask = active[w]
        for target in danger:
            if w & active[target]:
                mask &= ~target
        result.append(tuple(bits(mask)))
    return empty, result, danger


def check_repair(losses, empty, assignment, target_rows):
    flips = set()
    for w, x in zip(empty, assignment):
        y, = [a for a in bits(w) if not (losses[a] & x)]
        assert y & losses[x]
        flips.add((x, y))
    repaired = losses.copy()
    for x, y in flips:
        repaired[x] ^= y
        repaired[y] ^= x
    # Compute independently, using only the ordinary predecessor relation.
    for first, rest in target_rows:
        mask = repaired[first]
        for player in rest:
            mask &= repaired[player]
        if not mask:
            return False
    return True


def examples(size, n, repetitions, list_size):
    rng = Random(902)
    cases = rejected = trials = choices = protected = 0
    target_rows = [(a, others) for a, *others in combinations((1 << j for j in range(size)), n)]
    for _ in range(repetitions):
        losses = tournament(size, rng)
        table = profile(losses, n)
        initial = [t for t, (g, _) in table.items() if not g]
        if not 1 <= len(initial) <= 3:
            continue
        lists = None
        if list_size:
            lists = {}
            for w in initial:
                pool = tuple(bits(table[w][1]))
                lists[w] = sum(rng.sample(pool, min(list_size, len(pool))))
        empty, safe, danger = candidates(table, lists)
        if not all(safe):
            continue
        cases += 1
        protected += int(len(danger) > len(empty))
        for selection in product(*safe):
            assert check_repair(losses, empty, selection, target_rows)
            choices += 1
        if len(empty) == 1:
            unrestricted = [tuple(bits(lists[w] if lists else table[w][1])) for w in empty]
            for selection in product(*unrestricted):
                trials += 1
                rejected += int(not check_repair(losses, empty, selection, target_rows))
    assert protected > 0 and rejected > 0 and choices > 0
    print("n", n, "order", size, "random tournaments", repetitions, "list size", list_size or "all")
    print("repairable examples", cases, "with covered threatened sets", protected)
    print("all protected assignments tested", choices, "failures 0")
    print("one uncovered set, unrestricted assignments", trials, "failures", rejected)


def moments():
    checks = 0
    for m in range(3, 14):
        for n in range(2, m + 1):
            for h in range(m):
                # h is the size of H without the prescribed vertex x.
                exact = sum(1 << sum(v < h for v in sample)
                            for sample in combinations(range(m - 1), n - 1))
                expansion = sum(comb(h, j) * comb(m-1-j, n-1-j)
                                for j in range(min(h, n-1) + 1))
                assert exact == expansion
                assert Fraction(exact, comb(m-1, n-1)) <= (1 + Fraction(n-1, m-1))**h
                checks += 1
    print("intersection moment checks", checks)


if __name__ == "__main__":
    moments()
    examples(23, 2, 1000, None)
    examples(23, 2, 1000, 3)
    examples(88, 3, 30, 2)
