"""Exact finite checks for traces.md and illustrative fixed-length constants."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import log, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def posterior_test(theta, k):
    # A rectangle with unequal column sums, unequal priors, and ordered samples.
    m, s = 5, 2
    W = ({0, 1}, {0, 1, 2}, {0, 3, 4}, {1, 2, 4}, {0, 1, 2, 3})
    q = [F(i, 15) for i in range(1, 6)]
    support = range(len(W))
    w = [F(len(A), m) for A in W]
    b = [[1 - theta + theta * (x in W[y]) / w[y] for x in range(m)]
         for y in support]
    likelihood = lambda y, X: prod(b[y][x] for x in X)
    mass = Counter()
    coverage = expected = sensitivity = first = second = F()
    count = 0
    for X in product(range(m), repeat=s):
        terms = [q[y] * likelihood(y, X) for y in support]
        R = sum(terms)
        if not R:
            continue
        posterior = [t / R for t in terms]
        prob = R / m**s
        p = [sum(posterior[y] for y in support if x in W[y])
             for x in range(m)]
        expected += prob * sum(u**k for u in p)
        first += prob * p[X[0]]
        second += prob * p[X[0]]**k
        for Y in product(support, repeat=k):
            H = set.intersection(*(W[y] for y in Y))
            actual = prob * prod(posterior[y] for y in Y)
            mass[Y] += actual
            coverage += actual * len(H)
            sensitivity += actual * (X[0] in H)
            if theta == 1:
                prediction = R**(1-k) * prod(q[y]/w[y]**s for y in Y)
                assert actual * m**s == prediction * set(X).issubset(H)
            count += 1
    assert sum(mass.values()) == 1
    assert coverage == expected and sensitivity == second >= first**k
    assert first == theta + (1-theta)*sum(q[y]*w[y] for y in support)
    assert all(sum(pr for Y, pr in mass.items() if Y[0] == y) == q[y]
               for y in support)
    print("posterior", theta, k, "pairs", count, "survival in parts per million",
          sensitivity*10**6 // 1)


def adaptive_test():
    # Paley 67. Every triple has at least five predecessors, so deleting
    # three players from the pool of witnesses leaves a level-three transversal.
    V = range(67)
    squares = {i*i % 67 for i in range(1, 67)}
    D = [sum(1 << x for x in V if (y-x) % 67 in squares) for y in V]
    for i, j, l in combinations(V, 3):
        triple = D[i] & D[j] & D[l]
        assert triple.bit_count() >= 5 and all(triple & d for d in D)
    B = (1 << 64)-1
    outside = range(64, 67)

    @lru_cache(None)
    def step(R):
        candidates = [i for i in V if R & (1 << i)]
        totals = Counter()
        for i, j, l in product(candidates, repeat=3):
            common = D[i] & D[j] & D[l]
            totals[common.bit_count(), common >> 64] += 1
        q0 = {y: sum(F(c, d * len(candidates)**3)
                     for (d, mask), c in totals.items() if mask & (1 << (y-64)))
              for y in outside}
        kept = {y: p for y, p in q0.items() if p >= F(1, 2*len(V))}
        retained = sum(kept.values())
        assert retained > 0
        return {y: p/retained for y, p in kept.items()}, retained

    finish = Counter()
    for y, p in step(B)[0].items():
        R = B & D[y]
        for z, r in step(R)[0].items():
            assert z != y
            finish[R & D[z]] += p*r
    assert sum(finish.values()) == 1
    cores = set()
    for H in finish:
        C = H
        for i in V:
            smaller = C & ~(1 << i)
            if all(smaller & d for d in D):
                C = smaller
        assert all(C & d for d in D)
        assert all(any((C & ~(1 << i)) & d == 0 for d in D)
                   for i in V if C & (1 << i))
        cores.add(C)
    checks = 0
    for C in cores:
        for R in [B] + [B & D[y] for y in step(B)[0]]:
            if C & R == C:
                q, retained = step(R)
                actual = sum(p for y, p in q.items() if D[y] & C == C)
                bound = F(R.bit_count()-C.bit_count(), R.bit_count())**3
                assert retained * actual <= bound
                checks += 1
    assert checks and len(finish) > 1
    print("Paley 67 adaptive traces", len(finish), "minimal subsets", len(cores),
          "conditional tests", checks)


def illustrate():
    # Illustrations only. These rounded values are not used in the proof.
    L = log(2)
    for k in range(1, 9):
        adaptive = sum(-log(1-2**(-i)) for i in range(1, k+1)) / (k*L)
        theta = 1 - 2**(-4*k)
        p, q = ((1+theta)/2)**k, 2**(-k)
        divergence = p * log(p/q) + (1-p)*log((1-p)/(1-q))
        J = theta + (1-theta)*log(1-theta)
        noisy = min(1, (2*L-1)/J)*divergence/(k*L)
        print(f"k {k} adaptive {adaptive:.9f} noisy {noisy:.9f}")


if __name__ == "__main__":
    for theta in (F(1), F(3, 4)):
        for k in (1, 2, 3):
            posterior_test(theta, k)
    adaptive_test()
    illustrate()
