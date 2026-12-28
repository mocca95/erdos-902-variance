"""Finite checks for message.md, using the stationary Paley 7 experiment."""
from collections import Counter, defaultdict
from itertools import product
from math import log

from coding import EVENTS, PLAYERS, GROUPS, beats, binary_entropy, entropy, TOL

if not __debug__:
    raise RuntimeError("Run without -O")


def phi(a, b=1):
    return a*log(a/b)-a+b if a else b


def observations(mode):
    rows = defaultdict(Counter)
    for (_, n1, y, w), (_, n2, z, v) in product(EVENTS, repeat=2):
        if mode == "winner":
            labels = [r for r in PLAYERS if beats(r, y) and beats(r, z)]
        elif mode == "score":
            labels = [beats(y, z)-beats(z, y)]
        else:
            labels = [(y+z) % 7]
        for u in labels:
            rows[u][y, z, n1, n2] += w*v*(3//len(labels))
    assert sum(sum(row.values()) for row in rows.values()) == 3*147**2
    return rows


def cost(row, group, targets=None):
    """KL to independent Poisson(2/7) variables, optionally given past winners."""
    joint, past = Counter(), Counter()
    cross = 0
    for (y, z, a, b), w in row.items():
        prev = y if targets == 1 else None
        values = (a, b) if targets is None else ((a, b)[targets],)
        arr = tuple(c[x] for c in values for x in group)
        joint[prev, arr] += w
        past[prev] += w
        cross += w*(len(arr)*2/7 - sum(arr)*log(2/7) + arr.count(2)*log(2))
    return cross/sum(past.values())-entropy(joint)+entropy(past)

def check(row, winner):
    total = sum(row.values())
    pairs = Counter()
    mu = defaultdict(int)
    for (y, z, a, b), w in row.items():
        pairs[y, z] += w
        for i, count in enumerate([a, b]):
            for x in PLAYERS:
                mu[y, z, i, x] += w*count[x]
    # The normalized posterior mean of N_ix depends only on the i-th winner.
    for (y, z), w in pairs.items():
        for i, v in enumerate([y, z]):
            for x in PLAYERS:
                assert 3*mu[y, z, i, x] == 2*w*beats(v, x)
    prefix = [sum(cost(row, PLAYERS[:j], i) for i in [0, 1]) for j in range(8)]
    charge = [b-a for a, b in zip(prefix, prefix[1:])]
    assert min(charge) >= -TOL
    loss = []
    for x in PLAYERS:
        col = Counter()
        for (y, z), w in pairs.items():
            col[beats(y, x), beats(z, x)] += w
        penalty = sum(w*(a+b)*phi(7/3, 2) for (a, b), w in col.items())/(2*total)
        loss.append(7*charge[x]/4 + penalty)
        assert 2*log(2)-entropy(col) <= 24*loss[x]+TOL

    if winner is not None:
        assert abs(loss[winner]-1) <= TOL
    checks = 0
    for group in GROUPS:
        m = len(group)
        bound = sum(charge[x] for x in group)
        mid = sum(cost(row, group, i) for i in [0, 1])
        assert cost(row, group) <= mid+TOL and mid <= bound+TOL
        loss_avg = sum(loss[x] for x in group)/m
        # Offer two most probable signatures, with exact or one-error acceptance.
        true = Counter()
        for (y, z), w in pairs.items():
            true[tuple(beats(v, x) for v in [y, z] for x in group)] += w
        choices = [word for word, _ in true.most_common(2)]
        for allowed in [0, 1]:
            pred = Counter()
            for word, w in true.items():
                for option in choices:
                    if sum(x != y for x, y in zip(word, option)) <= allowed:
                        for x, y in zip(word, option):
                            pred[x, y] += w
                        break
            mass = sum(pred.values())
            alpha = mass/(2*m*total)
            avg = (7/3)*(pred[1, 0]+pred[1, 1])/mass
            flag_cost = binary_entropy(alpha)/(alpha*4*m/7)
            assert pred[0, 1]+pred[1, 0] <= allowed*mass/(2*m)+TOL
            assert phi(avg, 2*avg*3/7) <= loss_avg/alpha+TOL
            assert phi(avg) <= loss_avg/alpha+flag_cost+TOL
            proj = sum(phi((7/3)*pred[1, v]/mass,
                           (pred[1, v]+pred[0, v])/mass) for v in [0, 1])
            assert proj <= loss_avg/alpha+flag_cost+log(len(choices))/(4*m/7)+TOL
            checks += 1
    return sum(loss)/7, checks


if __name__ == "__main__":
    print("Stationary Paley 7, n = 2, tolerance", TOL)
    for name in ["score", "sum mod 7", "winner"]:
        data = observations(name)
        sizes = {u: sum(r.values()) for u, r in data.items()}
        budget = entropy(sizes)/4+(log(7/4)+2-log(2))/2
        spent = count = 0
        for u, r in data.items():
            value, number = check(r, u if name == "winner" else None)
            spent += sizes[u]*value/sum(sizes.values())
            count += number
        assert spent <= budget+TOL
        print(name, "messages", len(data), "tests", count,
              "loss %.9f budget %.9f" % (spent, budget))
