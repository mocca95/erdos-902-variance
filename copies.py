"""Finite checks for the prediction and row estimates. Python 3.10+."""

from fractions import Fraction as F
from itertools import combinations, product
from math import lcm

if not __debug__:
    raise RuntimeError("Enable assertions")


def div_bound(probs, refs, t, bound):
    """Check t D(probs || refs) <= ln(bound) after clearing denominators."""
    assert sum(probs) == sum(refs) == 1
    den = lcm(*(v.denominator for v in probs))
    lhs = F(1)
    for v, w in zip(probs, refs):
        if v:
            lhs *= (v/w)**(int(v*den)*t)
    assert lhs <= bound**den


def paley(m):
    return [sum(1 << ((y+d) % m) for d in {i*i % m for i in range(1, m)})
            for y in range(m)]


def experiment(rows, n):
    m = len(rows)
    indices = range(m)
    t = n-1
    for y, x in combinations(indices, 2):
        assert (rows[y] >> x ^ rows[x] >> y) & 1
    assert all(not (row >> y & 1) for y, row in enumerate(rows))
    inc = [sum(1 << y for y in indices if rows[y] >> x & 1) for x in indices]
    full = (1 << m)-1

    def winners(targets):
        v = full
        for x in targets:
            v &= inc[x]
        return v

    assert all(winners(T) for T in combinations(indices, n))
    # Uniform X. Calculate P(Y=y, X_1=x) exactly, including repetitions.
    counts = [[F(0)]*m for _ in indices]
    for targets in product(indices, repeat=t):
        mask = winners(targets)
        assert mask.bit_count() >= n+1
        val = F(1, m**t*mask.bit_count())
        while mask:
            y = (mask & -mask).bit_length()-1
            counts[y][targets[0]] += val
            mask &= mask-1
    q = list(map(sum, counts))
    assert sum(q) == 1
    assert all(sum(col) == F(1,m) for col in zip(*counts))
    for y, v in enumerate(q):
        if v:
            div_bound([w/v for w in counts[y]], [F(1,m)]*m, t, 1/((n+1)*v))
    return counts, q


def tests(rows, n):
    m, t = len(rows), n-1
    P, q = experiment(rows, n)
    fair = all(v == F(1,m) for v in q)
    if m == 8:
        assert not fair
    else:
        assert fair
    C = max(F(2*r.bit_count()+1,m) for r in rows)
    L = F(m,(n+1)*2**t)*C**t
    assert max(q) <= L/m
    a = sum(q[y]*F(2*r.bit_count()+1,2*m) for y,r in enumerate(rows))
    checks = balls = 0
    for parts in range(1, min(5,m)+1):
        for step in (1, 2, 3):
            label = [(y*step % m) % parts for y in range(m)]
            pairs = list(combinations(range(parts),2))
            for pattern in range(1 << len(pairs)):
                rule = [[F(1,2)]*parts for _ in range(parts)]
                for b,(i,j) in enumerate(pairs):
                    rule[i][j] = F(pattern >> b & 1)
                    rule[j][i] = 1-rule[i][j]
                if parts == 5 and pattern % 31:
                    continue
                e = z = bad = delta = F(0)
                for y,row in enumerate(rows):
                    for x in range(m):
                        actual = F(1,2) if x == y else F(row >> x & 1)
                        pred = rule[label[y]][label[x]]
                        e += P[y][x]*(1-pred)
                        z += q[y]*pred/m
                        bad += q[y]*actual*(1-pred)/m
                        delta += (actual*(1-pred)+(1-actual)*pred)/m**2
                assert bad <= L*delta/2 and abs(z-a) <= L*delta/2
                if fair:
                    assert 2*bad == delta and a == z == F(1,2)
                w = bad/a
                div_bound([e,1-e],[w,1-w],t,a**t*F(m,n+1))
                div_bound([1-e,e],[z,1-z],t,F(parts))
                checks += 1
    # Conditional density estimate for rows grouped by distance to a center.
    for center in range(1 << m) if m <= 8 else rows:
        for radius in range(m+1):
            close = [y for y,r in enumerate(rows) if (r^center).bit_count() <= radius]
            mass = sum(q[y] for y in close)
            if not mass:
                continue
            prob = sum(P[y][x] for y in close for x in range(m)
                       if center >> x & 1)/mass
            ref = F(center.bit_count(),m)
            div_bound([prob,1-prob],[ref,1-ref],t,1/mass)
            balls += 1
    print("order",m,"strength",n,"uniform fixed point",fair,
          "rules",checks,"nonempty balls",balls)


if __name__ == "__main__":
    tests(paley(7), 2)
    tests([r | ((1 << 7) if y else 0) for y,r in enumerate(paley(7))]+[1], 2)
    tests(paley(19), 3)
