"""Finite checks for coding.md. Run with Python 3.10+ and assertions enabled."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import fsum, log

if not __debug__:
    raise RuntimeError("Run without -O")

PLAYERS = range(7)
PAIRS = tuple(product(PLAYERS, repeat=2))
GROUPS = [tuple(x for x in PLAYERS if bits >> x & 1)
          for bits in range(1, 1 << 7)]
TOL = 1e-10


def beats(y, x):
    return int((x-y) % 7 in (1, 2, 4))


def pattern(y, group):
    return sum(beats(y, x) << i for i, x in enumerate(group))


def entropy(counts):
    total = sum(counts.values())
    return fsum(w/total * log(total/w) for w in counts.values() if w)


def conditional(pairs):
    """Conditional entropy of the first variable given the second."""
    joint, side = Counter(), Counter()
    for u, v, weight in pairs:
        joint[u, v] += weight
        side[v] += weight
    return entropy(joint) - entropy(side)


def binary_entropy(p):
    return entropy({0: 1-p, 1: p})


def experiment():
    # The denominator 147 gives integral weights even for repeated inputs.
    events = []
    marginal = Counter()
    for x, z in PAIRS:
        wins = [y for y in PLAYERS if beats(y, x) and beats(y, z)]
        assert len(wins) == (3 if x == z else 1)
        counts = tuple((x, z).count(i) for i in PLAYERS)
        for y in wins:
            w = 3 // len(wins)
            events.append((x, counts, y, w))
            marginal[y] += w
    assert all(marginal[y] == 21 for y in PLAYERS)
    return events


EVENTS = experiment()


def poisson_cost(group, tag):
    """Expected KL to product Poisson(2/7) given tag(Y)."""
    mean = 2/7
    # For one coordinate, E log(N_x!) = P(N_x=2) log 2.
    cross = mean*(1-log(mean)) + log(2)/49
    return len(group)*cross - conditional(
        (tuple(counts[i] for i in group), tag(y), w)
        for _, counts, y, w in EVENTS)


def check_information(tag):
    costs = [poisson_cost(PLAYERS[:i], tag) for i in range(8)]
    charges = [b-a for a, b in zip(costs, costs[1:])]
    assert min(charges) >= -TOL
    # Conditioning the independent Poisson variables on sum two costs
    # -log P(Pois(2)=2) = 2-log 2.
    label_info = entropy(Counter(map(tag, PLAYERS))) - conditional(
        (tag(y), counts, w) for _, counts, y, w in EVENTS)
    assert abs(sum(charges) - label_info - (2-log(2))) < TOL
    strict, checked = 0, 0
    for group in GROUPS:
        charge = sum(charges[i] for i in group)
        base = poisson_cost(group, tag)
        assert base <= charge + TOL  # (2)
        strict += base < charge - TOL
        for parity in (False, True):
            def rule(y):
                bits = pattern(y, group)
                return bits.bit_count() % 2 if parity else bits

            def full(y):
                return rule(y), tag(y)

            # Compare the divergence after keeping only the means to
            # the full conditional divergence and then to I(Y;R|V).
            joint, output = Counter(), Counter()
            for x, _, y, w in EVENTS:
                joint[x, full(y)] += w
                output[full(y)] += w
            means = fsum(2*w/147 * log(7*w/output[z])
                         for (x, z), w in joint.items() if x in group)
            cost = poisson_cost(group, full)
            info = conditional((rule(y), tag(y), 1) for y in PLAYERS)
            assert means <= cost + TOL
            assert means - charge <= cost - base + TOL
            assert cost - base <= info + TOL  # (4)
            checked += 1
    return sum(charges), strict, checked


def optimal_list(group, tag, errors):
    """Find a best pair of matrices for each label pair.

    The samples are equiprobable. Every center covering a sample
    differs from that sample in at most one bit in the tests here.
    Retain one center per distinct set of covered samples.
    """
    assert errors in (0, 1)
    size = len(group)
    changes = [0] + ([1 << i for i in range(2*size)] if errors else [])
    profiles = defaultdict(list)
    for y, z in PAIRS:
        profiles[tag(y), tag(z)].append((y, z))
    accepted = {}
    for pairs in profiles.values():
        cover = Counter()
        for k, (y, z) in enumerate(pairs):
            value = pattern(y, group) | (pattern(z, group) << size)
            for diff in changes:
                cover[value ^ diff] |= 1 << k
        centers = {mask: word for word, mask in cover.items()}
        one, two = max(combinations_with_replacement(centers, 2),
                       key=lambda pair: (pair[0] | pair[1]).bit_count())
        for k, pair in enumerate(pairs):
            bit = 1 << k
            if (one | two) & bit:
                word = centers[one if one & bit else two]
                rows = (word & ((1 << size)-1), word >> size)
                assert sum((r ^ pattern(y, group)).bit_count()
                           for r, y in zip(rows, pair)) <= errors
                accepted[pair] = rows
    return accepted


def check_list(group, tag, accepted):
    # The conditional law given success is uniform on accepted pairs.
    n_ok = len(accepted)
    cost = log(49/n_ok)
    joint_info = conditional((rows, tuple(map(tag, pair)), 1)
                             for pair, rows in accepted.items())
    assert joint_info <= log(2) + TOL
    sum_info = sum_kl = 0
    for i in (0, 1):
        joint = Counter((pair[i], rows[i]) for pair, rows in accepted.items())
        margin = Counter(pair[i] for pair in accepted)
        sum_kl += log(7) - entropy(margin)
        tv = sum(abs(margin[y]/n_ok - 1/7) for y in PLAYERS)/2

        # Extend the rule from the common part of the two input laws.
        extension = Counter()
        for (y, r), weight in joint.items():
            extension[y, r] += weight/margin[y] * min(margin[y]/n_ok, 1/7)
        for y in PLAYERS:
            extension[y, 0] += max(0, 1/7 - margin[y]/n_ok)
            assert abs(sum(w for (z, _), w in extension.items()
                           if z == y) - 1/7) < TOL

        def measure(law):
            info = conditional((r, tag(y), w) for (y, r), w in law.items())
            info -= conditional((r, y, w) for (y, r), w in law.items())
            err = sum(w*(pattern(y, group) ^ r).bit_count()
                      for (y, r), w in law.items()) / (len(group)*sum(law.values()))
            return info, err

        info, err = measure(joint)
        extended_info, extended_err = measure(extension)
        assert extended_err <= err + tv + TOL
        assert extended_info <= info + 2*binary_entropy(tv) + TOL
        sum_info += info
    assert sum_kl <= cost + TOL
    assert sum_info <= joint_info + cost + TOL  # (5)


def main():
    print("Paley 7, n=2, uniform stationary law, 49 ordered input pairs")
    print("Information in nats. Floating-point tolerance:", TOL)
    print("Ordered pairs covered out of 49 by two centers per label pair")
    for name, tag in (("constant", lambda y: 0),
                      ("beats zero", lambda y: beats(y, 0)),
                      ("residue mod 3", lambda y: y % 3)):
        charge, strict, checked = check_information(tag)
        print(f"\nLabels {name}, sum of charges {charge:.8f}")
        print(f"(2) checked for 127 groups, {strict} strict. (4) checked for {checked} rules.")
        values = defaultdict(list)
        for group in GROUPS:
            for errors in (0, 1):
                result = optimal_list(group, tag, errors)
                check_list(group, tag, result)
                values[len(group), errors].append(len(result))
        print("Group size   exact min-max   one bit min-max")
        for k in range(1, 8):
            row = [f"{min(v):2d}-{max(v):2d}" for v in (values[k, 0], values[k, 1])]
            print(f"{k:10d}   {row[0]:>13}   {row[1]:>15}")
        print("Checked (5) and the transfer of each row rule for 254 lists.")


if __name__ == "__main__":
    main()
