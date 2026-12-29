"""Exact finite checks for the two layers. Python 3.10+ standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import prod

if not __debug__:
    raise RuntimeError("Enable Python assertions")


def marks():
    # A forward mark gains one bit per excess target. The backward count
    # includes every target on the marked unit, including its first player.
    trials = small = large = 0
    prob = F(1, 4)
    for length in range(1, 6):
        for sizes in combinations_with_replacement(range(1, 7), length):
            cases = Counter()
            for states in product((1, 0, -1), repeat=length):
                forward = sum(j-1 for j, a in zip(sizes, states) if a == 1)
                reverse = sum(j for j, a in zip(sizes, states) if a == -1)
                cases[forward, reverse] += 2**states.count(0)
            total = 4**length
            assert sum(cases.values()) == total
            mean = prob*(sum(sizes)-length)
            assert F(sum(g*f for (g, b), f in cases.items()), total) == mean
            assert F(sum(b*f for (g, b), f in cases.items()), total) == prob*sum(sizes)
            second = F(sum(g*g*f for (g, b), f in cases.items()), total)
            assert second == mean**2 + prob*(1-prob)*sum((j-1)**2 for j in sizes)
            trials += 1
            if mean == 0:
                continue
            limit = sum(sizes)//2
            # Check large single gains and the second moment alternative.
            if max(sizes)-1 >= 3:
                hit = F(sum(f for (g, b), f in cases.items() if g >= 3 and b <= limit), total)
                assert hit >= prob*(1-prob*sum(sizes)/(limit+1))
                large += 1
            else:
                hit = F(sum(f for (g, b), f in cases.items()
                            if 2*g >= mean and b <= limit), total)
                assert hit >= mean**2/(4*second) - prob*sum(sizes)/(limit+1)
                small += 1
    print("Sizes at one scale", trials, "single large gain", large, "bounded gains", small)


def intersection(a, b):
    c = Counter()
    for (x, j), (y, k) in product(a.items(), b.items()):
        c[x & y] += j*k
    return c


def fresh(size, draws, num=1, den=2):
    # Distribution of the intersection of independent Bernoulli rows.
    return Counter({m: num**(draws*m.bit_count()) *
                    (den**draws-num**draws)**(size-m.bit_count())
                    for m in range(1 << size)})


def stages(tags):
    # States for one candidate team against one listed team.
    yield "forward", F(1, 4)
    yield "reverse", F(1, 4)
    for x in product((1, 0, -1), repeat=len(tags)):
        yield x, F(2**x.count(0), 2*4**len(x))


def dot(v, x):
    return (v & x).bit_count() % 2


def two_layers():
    # A, two singleton vectors. B, two listed teams consisting of three
    # players on two tags, and four players on two tags respectively.
    # One reserve that a candidate beats with probability 3/5.
    V = range(8)
    K = (0, 4)
    teams = ((1, 2), (2, 2))
    base = fresh(len(V), 1, 3, 5)
    for w in (1, 2):
        law = Counter(sum(1 << x for x in V if bit ^ dot(w ^ a, x))
                      for bit, a in product((0, 1), K))
        base = intersection(base, law)

    kept = raw = trimmed = weighted = pair_total = hit_total = 0
    count = conditioned = 0
    for marks in product(*(stages(t) for t in teams)):
        count += 1
        mass = prod(w for _, w in marks)
        # Expose reverse team games and condition on winning them.
        team_loss = tag_loss = gain = fresh_count = 0
        for tags, (state, _) in zip(teams, marks):
            if state == "reverse":
                team_loss += sum(tags)
            elif state == "forward":
                gain += sum(tags)-1
                fresh_count += 1
            else:
                for j, flag in zip(tags, state):
                    if flag == 1:
                        gain += j-1
                        fresh_count += 1
                    elif flag == -1:
                        tag_loss += j
                    else:
                        fresh_count += j
        assert gain+team_loss+tag_loss+fresh_count == 7
        raw += mass
        if team_loss > 4 or tag_loss > 2:
            continue
        kept += mass
        conditioned += 1
        weighted += mass*F(1, 2**team_loss)*2**team_loss
        # Independently thin each successful label after a large gain.
        excess = max(0, gain-1)
        trimmed += bool(excess)
        law = intersection(base, fresh(len(V), fresh_count+excess))
        # Unexposed reverse tag games give one shared all-or-nothing event.
        law[0] += (2**tag_loss-1)*sum(law.values())
        total = sum(law.values())
        p = F(3, 5) * F(2**(team_loss+min(1, gain)), 2**9)
        for x, z in product(V, repeat=2):
            pair_mask = (1 << x) | (1 << (x ^ z))
            joint = F(sum(j for winners, j in law.items()
                          if winners & pair_mask == pair_mask), total)
            second = F(1)
            if z:
                second = F(3, 5*2**(fresh_count+excess))
                for w in (1, 2):
                    second *= F(sum(not dot(w ^ a, z) for a in K), len(K))
            assert joint == p*second
        mean = F(sum(x.bit_count()*j for x, j in law.items()), total)
        square = F(sum(x.bit_count()**2*j for x, j in law.items()), total)
        hit = 1-F(law[0], total)
        assert mean == len(V)*p and mean**2 <= hit*square
        pair_total += mass*F(1, 2**team_loss)*square
        hit_total += mass*F(1, 2**team_loss)*hit
    assert raw == 1 and weighted == kept
    print("Two scales", count, "retained", conditioned, "thinned", trimmed,
          "retained mass", kept)
    print("Retained and thinned law, second moment", pair_total, "hit", hit_total)


if __name__ == "__main__":
    marks()
    two_layers()
