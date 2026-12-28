"""Finite rational checks for weightedprobes.md, using the earlier coupling."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb

from probes import coupling, distance, uniform

if not __debug__:
    raise RuntimeError("Run without -O")


def check_weights():
    # A row's label is the first restriction at which it disappears.
    rows = tuple(range(6))
    k, d = 3, 5
    paths = steps = empty = 0
    for last in (1, 3):
        scores = {(h, x): (x + 2*h)**2 if h <= last else 0
                  for h in range(1, k+1) for x in rows}
        total = sum(scores.values())
        weights = {hx: Q(v, total) for hx, v in scores.items()}
        for loss in product(range(1, k+2), repeat=len(rows)):
            if max(loss) <= k:
                continue
            paths += 1
            r, charge, size = Q(1), Q(), Q(1)
            for i in range(k):
                old = [x for x in rows if loss[x] > i]
                new = [x for x in old if loss[x] > i+1]
                future = {x: sum(weights[h, x] for h in range(i+1, k+1))
                          for x in old}
                assert r == 2**i * sum(future.values())
                a = 1 - Q(len(new), len(old))
                if r:
                    c = 1 - 2**i * sum(future[x] for x in new)/r
                else:
                    c = Q(1, 2)
                    empty += 1
                before = r + charge
                charge += 2**(i+1) * sum(weights[i+1, x] for x in new)
                next_r = 2**(i+1) * sum(weights[h, x] for x in new
                                         for h in range(i+2, k+1))
                next_size = Q(2**(i+1)*len(new), len(rows))
                change = before - next_r - charge
                assert change == r*(2*c-1)
                assert next_size/size == 2*(1-a)
                # The two scalar bounds used before taking logarithms in (7).
                assert 2*a <= size/next_size
                assert ceil(d*r)*(2*c-1) <= d*change + 1
                r, size = next_r, next_size
                steps += 1
            assert not r
            assert charge == sum(2**h * w for (h, x), w in weights.items()
                                 if loss[x] > h)
    print("Weighted identities:", paths, "paths,", steps, "steps,",
          empty, "steps without future mass")


def check_sampling(forced):
    # The transversal from paley67/README.md. Use the actual minimum
    # multiplicity for the lists enumerated here in place of its lower bound.
    rows = (3, 8, 12, 13, 28, 31, 32, 42, 43, 44, 46, 50, 51, 53, 58)
    squares = {i*i % 67 for i in range(1, 67)}
    pred = {x: {y for y in range(67) if (x-y) % 67 in squares} for x in rows}
    law = {x: Q(i+1, 120) for i, x in enumerate(rows)}
    assert sum(law.values()) == 1
    t = 2
    inputs = uniform(rows, t)
    joint = {y: Counter() for y in range(67)}
    minimum = 67
    for xs, p in inputs.items():
        for z, w in law.items():
            support = set.intersection(*(pred[x] for x in xs+(z,)+forced))
            minimum = min(minimum, len(support))
            assert support
            for y in support:
                joint[y][xs] += p*w/len(support)
    q = {y: sum(row.values()) for y, row in joint.items()}
    assert sum(q.values()) == 1
    selected = [y for y, p in q.items() if y not in rows and p >= Q(1, 134)]
    norm = sum(q[y] for y in selected)
    assert norm
    mixture = Counter()
    ratios = []
    for y in selected:
        beaten = [x for x in rows if y in pred[x]]
        a = Q(len(beaten), len(rows))
        c = sum(law[x] for x in beaten)
        cap = a**t * c/minimum
        assert q[y] <= cap
        ratios.append(cap/q[y])
        ref = uniform(beaten, t)
        for xs, p in joint[y].items():
            assert p/q[y] <= ratios[-1]*ref[xs]
            mixture[xs] += p/norm
    assert sum(mixture.values()) == 1
    assert all(p <= inputs[xs]/norm for xs, p in mixture.items())
    groups = 0
    for bits in product((0, 1), repeat=8):
        group = [x for x, bit in zip(rows, bits) if bit]
        mass = sum(q[y] for y in selected if all(y not in pred[x] for x in group))
        assert mass/norm <= (1-Q(len(group), len(rows)))**t/norm
        groups += 1
    print("Paley 67:", len(forced), "prescribed,", len(inputs)*len(rows),
          "lists, minimum", minimum, "retained", len(selected),
          "maximum conditional cap", max(ratios), "groups", groups)


def tail(s, q, h):
    return sum(comb(s, i)*q**i*(1-q)**(s-i) for i in range(max(h, 0), s+1))


def check_tails():
    # This rectangle exercises pruning and the transfer for all subsets.
    rows = tuple(range(5))
    sets = ((0, 1, 2, 3), (0, 1, 2, 4), (0, 1))
    q = (Q(9, 20), Q(9, 20), Q(1, 10))
    s = 3
    components = [uniform(T, s) for T in sets]
    mixture = Counter()
    for mass, component in zip(q, components):
        for x, p in component.items():
            mixture[x] += mass*p
    joint = coupling(rows, s, mixture)
    bad = [sum(p*law.get(y, 0)/mixture[y] for (x, y), p in joint.items()
               if distance(x, y) > 1) for law in components]
    keep = [i for i, p in enumerate(bad) if p <= Q(1, 4)]
    norm = sum(q[i] for i in keep)
    assert Q(1, 2) <= norm < 1
    cases = 0
    for bits in product((0, 1), repeat=len(rows)):
        prob = Q(sum(bits), len(rows))
        for h in range(s+1):
            good = []
            for i in keep:
                fraction = Q(sum(bits[x] for x in sets[i]), len(sets[i]))
                if tail(s, fraction, h) >= Q(3, 4):
                    good.append(i)
                    conditional = sum(p*components[i].get(y, 0)/mixture[y]
                                      for (x, y), p in joint.items()
                                      if sum(bits[a] for a in x) >= h-1)
                    assert conditional >= Q(1, 2)
            assert sum(q[i] for i in good)/norm <= 4*tail(s, prob, h-1)
            cases += 1
    print("Group tails:", cases, "tests, retained mass", norm,
          "discarded histories", len(q)-len(keep))


if __name__ == "__main__":
    check_weights()
    check_sampling(())
    check_sampling((3,))
    check_tails()
